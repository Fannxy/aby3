#!/usr/bin/env python3
"""Fit the 59 verified (1,2) measurements, including expansion points 18–22.

The final model uses every eligible row. Model comparison uses grouped five-fold
out-of-fold predictions, stratified by baseline/q0/expansion source.
"""
import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path
import sys
from zoneinfo import ZoneInfo

HERE = Path(__file__).resolve().parent
CANDIDATES = {
    'reference_power': ['a', 'b', 'c', 'd', 'e'],
    'power_log': ['a', 'b', 'c', 'd', 'e', 'g'],
    'linear_log': ['a', 'c', 'd', 'e', 'g'],
}
FORMULA = 'T_ms = a*M**b + c + d*(L**e + R**e) + g*log2(1+M)'
FIELDS = ['case_id', 'source', 'status', 'included', 'exclusion_reason', 'L', 'R', 'M',
          'key_cols', 'left_other_cols', 'right_other_cols', 'elapsed_ms', 'verified',
          'run_dir', 'validation_sha256']


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''): h.update(block)
    return h.hexdigest()


def save_json(path, data):
    Path(path).write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False)+'\n')


def write_csv(path, rows, fields):
    with Path(path).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction='ignore', lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)


def estimate_oblivious_join_ms(left_rows, right_rows, output_rows, model_path=None):
    """Predict (one key, left payload=1, right payload=2); positive sizes only.

    Matching left-key frequencies must be powers of two. Extrapolation outside
    the calibration range is not validated; no empty-join model is supplied.
    """
    l, r, m = map(float, (left_rows, right_rows, output_rows))
    if not all(math.isfinite(x) and x >= 1 for x in (l,r,m)) or m > l*r:
        raise ValueError('Require finite positive L/R/M and M <= L*R')
    document = json.loads(Path(model_path or HERE/'cost_model/cost_model.json').read_text())
    model = document['oblivious_join']
    if model['key_cols'] != 1 or model['left_other_cols'] != 1 or model['right_other_cols'] != 2:
        raise ValueError('This estimator requires the (1,2) single-key model')
    p = model['parameters']
    return p['a']*m**p['b'] + p['c'] + p['d']*(l**p['e']+r**p['e']) + p['g']*math.log2(1+m)


def collect(base):
    ledger, provenance = [], []
    binary_hashes = set()
    for label, folder in [('batches', base/'join_batches_results_20261202'),
                          ('expansion', base/'expansion_18_22_20261202/results')]:
        state_path = folder/'status.json'; state = json.loads(state_path.read_text())
        if state['status'] != 'complete': raise ValueError('Measurements not complete: '+str(folder))
        prepared = Path(state['prepared']); manifest_path = prepared/'manifest.json'
        if sha(manifest_path) != state['manifest_sha256']: raise ValueError('Manifest changed')
        manifest = json.loads(manifest_path.read_text())
        if manifest['warmup'] != 0 or manifest['repeat'] != 1: raise ValueError('Mixed timing protocol')
        if sha(manifest['binary']) != manifest['binary_sha256']: raise ValueError('Frozen binary changed')
        binary_hashes.add(manifest['binary_sha256'])
        provenance.append(dict(source=label, status_file=str(state_path), status_sha256=sha(state_path),
                               manifest=str(manifest_path), manifest_sha256=sha(manifest_path),
                               binary_sha256=manifest['binary_sha256'], environment=state['environment']))
        for c in state['cases']:
            source = 'expansion' if label == 'expansion' else ('baseline' if c['batch']=='first' else 'q0')
            reason = ''
            if c['status'] != 'passed' or c.get('verified') != 1:
                reason = c['status']
            elif (c['key_cols'], c['left_other_cols'], c['right_other_cols']) != (1,1,2):
                reason = 'column_width_1_1_reference_only'
            row = dict(case_id=c['case_id'], source=source, status=c['status'], included=int(not reason),
                       exclusion_reason=reason, L=c.get('L',c.get('historical_L')),
                       R=c.get('R',c.get('historical_R')), M=c.get('actual_M'),
                       key_cols=c.get('key_cols'), left_other_cols=c.get('left_other_cols'),
                       right_other_cols=c.get('right_other_cols'), elapsed_ms=c.get('elapsed_ms'),
                       verified=c.get('verified',0), run_dir='', validation_sha256='')
            if not reason:
                if c['exit_codes'] != [0,0,0] or c['nonpow2_left_keys']:
                    raise ValueError('Invalid successful case: '+c['case_id'])
                if any(not math.isfinite(float(row[k])) or row[k]<=0 for k in ['L','R','M','elapsed_ms']):
                    raise ValueError('Invalid cardinality/time')
                if row['M'] > row['L']*row['R']: raise ValueError('Impossible join cardinality')
                observed = max(c[f'role{i}_ms'] for i in range(3))
                if abs(observed-row['elapsed_ms']) > 1e-6: raise ValueError('Incorrect aggregation')
                run = folder/c['batch']/'runs'/c['case_id']; validation_path=run/'validation.json'
                validation = json.loads(validation_path.read_text())
                if not validation['passed'] or len(validation['checks'])!=3:
                    raise ValueError('Missing full validation')
                for check in validation['checks']:
                    actual = run/f'role{check["role"]}'/'actual.i64'
                    if not check['passed'] or check['rows'] != row['M'] or sha(actual) != check['sha256']:
                        raise ValueError('Validated output changed: '+str(actual))
                row.update(run_dir=str(run), validation_sha256=sha(validation_path))
            ledger.append(row)
    included = [r for r in ledger if r['included']]
    if (len(binary_hashes)!=1 or len(included)!=59 or len({r['case_id'] for r in ledger})!=len(ledger)
            or Counter(r['source'] for r in included) != {'baseline':41,'q0':13,'expansion':5}):
        raise ValueError('Unexpected calibration coverage or mixed binaries')
    return ledger, included, provenance


def metrics(actual, predicted):
    import numpy as np
    relative = np.abs(predicted/actual-1)*100
    denominator = np.sum((actual-np.mean(actual))**2)
    return dict(n_points=len(actual), r2=float(1-np.sum((predicted-actual)**2)/denominator) if denominator else None,
                mape_pct=float(np.mean(relative)), median_ape_pct=float(np.median(relative)),
                p95_ape_pct=float(np.percentile(relative,95)), max_ape_pct=float(np.max(relative)),
                rmse_ms=float(np.sqrt(np.mean((predicted-actual)**2))))


def predict(x, p):
    import numpy as np
    return p['a']*x[2]**p['b'] + p['c'] + p['d']*(x[0]**p['e']+x[1]**p['e']) + p['g']*np.log2(1+x[2])


def fit(x, y, kind):
    import numpy as np
    from scipy.optimize import least_squares
    names = CANDIDATES[kind]; scale=float(np.median(y)); xn=x/1000; yn=y/scale
    lower={'a':0,'b':.05,'c':0,'d':0,'e':.05,'g':0}
    upper={'a':np.inf,'b':2,'c':np.inf,'d':np.inf,'e':2,'g':np.inf}
    best = None
    for b in ([1.] if kind=='linear_log' else [.5,1.,1.5]):
        for e in [.5,1.,1.5]:
            initial={'a':.1,'b':b,'c':.2,'d':.1,'e':e,'g':.03}
            def unpack(values): return dict(dict(b=1.,g=0.), **dict(zip(names,values)))
            # log(1+M) uses actual row counts; only powers use normalized inputs.
            def residual(values):
                p=unpack(values)
                value=p['a']*xn[2]**p['b']+p['c']+p['d']*(xn[0]**p['e']+xn[1]**p['e'])+p['g']*np.log2(1+x[2])
                return (value-yn)/yn
            result=least_squares(residual,[initial[n] for n in names],
                                 bounds=([lower[n] for n in names],[upper[n] for n in names]),
                                 max_nfev=10000,xtol=1e-11,ftol=1e-11,gtol=1e-11)
            if result.success and (best is None or result.cost<best.cost): best=result
    if best is None: raise RuntimeError('No converged fit: '+kind)
    p=dict(b=1.,g=0.);p.update(zip(names,best.x))
    p['a']*=scale/1000**p['b'];p['c']*=scale;p['d']*=scale/1000**p['e'];p['g']*=scale
    return {k:float(p[k]) for k in ['a','b','c','d','e','g']},dict(
        converged=True,jacobian_rank=int(np.linalg.matrix_rank(best.jac)),n_parameters=len(names),
        relative_sum_squares=float(2*best.cost),message=best.message)


def folds_for(rows):
    import numpy as np
    strata=defaultdict(set)
    for r in rows: strata[r['source']].add((r['L'],r['R'],r['M']))
    # Never split identical cardinalities between train and validation folds.
    group_fold={};rng=np.random.default_rng(20261202)
    for source in ['baseline','q0','expansion']:
        groups=sorted(strata[source]);rng.shuffle(groups)
        for i,group in enumerate(groups): group_fold.setdefault(group,i%5)
    return np.array([group_fold[(r['L'],r['R'],r['M'])] for r in rows])


def plot(rows, x, y, predicted, oof, parameters, out):
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,3,figsize=(16,4.5))
    for source,color in [('baseline','#2878b5'),('q0','#e07b39'),('expansion','#229c69')]:
        mask=np.array([r['source']==source for r in rows])
        axes[0].scatter(y[mask]/1000,oof[mask]/1000,label=source,color=color)
        axes[1].scatter(x[2,mask],(oof[mask]/y[mask]-1)*100,label=source,color=color)
    lo=min(y.min(),oof.min())/1200;hi=max(y.max(),oof.max())/800
    axes[0].plot([lo,hi],[lo,hi],'k--',linewidth=1)
    axes[0].set(xscale='log',yscale='log',xlabel='Measured (s)',ylabel='Out-of-fold prediction (s)',title='Grouped 5-fold validation')
    axes[1].axhline(0,color='black',linewidth=1)
    axes[1].set(xscale='log',xlabel='Output rows M',ylabel='Out-of-fold error (%)',title='Validation residuals')
    sweep=np.geomspace(1,131072,200)
    axes[2].plot(sweep,predict(np.array([np.full_like(sweep,1024),np.full_like(sweep,1024),sweep]),parameters)/1000,label='Final model: L=R=1024')
    mask=(x[0]==1024)&(x[1]==1024)
    axes[2].scatter(x[2,mask],y[mask]/1000,color='#229c69',label='Measured: L=R=1024')
    axes[2].set(xscale='log',yscale='log',xlabel='Output rows M',ylabel='Join time (s)',title='Output expansion')
    for ax in axes:ax.grid(alpha=.2);ax.legend(fontsize=8)
    fig.suptitle('FedDB oblivious join: 1 key, left payload=1, right payload=2')
    fig.tight_layout();fig.savefig(out/'cost_model.png',dpi=180);plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=HERE/'cost_model')
    args=parser.parse_args();out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
    import numpy as np
    import scipy
    ledger,rows,provenance=collect(HERE)
    write_csv(out/'all_current_points.csv',ledger,FIELDS)
    write_csv(out/'excluded_current_points.csv',[r for r in ledger if not r['included']],FIELDS)
    write_csv(out/'timing.csv',rows,FIELDS)
    x=np.array([[r[k] for r in rows] for k in ['L','R','M']],float)
    y=np.array([r['elapsed_ms'] for r in rows],float);folds=folds_for(rows)
    evaluations={};all_oof={};cv_rows=[]
    for kind in CANDIDATES:
        oof=np.full(len(rows),np.nan);fold_records=[]
        for fold in range(5):
            held=folds==fold
            p,diagnostics=fit(x[:,~held],y[~held],kind);oof[held]=predict(x[:,held],p)
            fold_records.append(dict(fold=fold,train_points=int(sum(~held)),test_points=int(sum(held)),
                                     parameters=p,metrics=metrics(y[held],oof[held]),diagnostics=diagnostics))
        p,diagnostics=fit(x,y,kind);full=predict(x,p)
        evaluations[kind]=dict(parameters=p,diagnostics=diagnostics,training=metrics(y,full),
                               cross_validation=metrics(y,oof),folds=fold_records)
        all_oof[kind]=oof
        for i,r in enumerate(rows):cv_rows.append(dict(candidate=kind,case_id=r['case_id'],fold=int(folds[i]),
            actual_ms=float(y[i]),predicted_ms=float(oof[i]),ape_pct=float(abs(oof[i]/y[i]-1)*100)))
        print(kind,json.dumps(evaluations[kind]['cross_validation']),flush=True)
    selected=min(evaluations,key=lambda k:evaluations[k]['cross_validation']['mape_pct'])
    chosen=evaluations[selected];p=chosen['parameters'];predicted=predict(x,p);oof=all_oof[selected]
    predictions=[]
    for i,r in enumerate(rows):predictions.append(dict(r,fold=int(folds[i]),predicted_ms=float(predicted[i]),
        ape_pct=float(abs(predicted[i]/y[i]-1)*100),cv_predicted_ms=float(oof[i]),cv_ape_pct=float(abs(oof[i]/y[i]-1)*100)))
    write_csv(out/'predictions.csv',predictions,FIELDS+['fold','predicted_ms','ape_pct','cv_predicted_ms','cv_ape_pct'])
    write_csv(out/'cross_validation_predictions.csv',cv_rows,list(cv_rows[0]))
    grouped={}
    for source in ['baseline','q0','expansion']:
        mask=np.array([r['source']==source for r in rows])
        grouped[source]=dict(training=metrics(y[mask],predicted[mask]),cross_validation=metrics(y[mask],oof[mask]))
    model=dict(formula=FORMULA,unit='ms',selected_family=selected,parameters=p,
               key_cols=1,left_other_cols=1,right_other_cols=2,
               variables={'L':'left input rows','R':'right input rows','M':'actual output rows'},
               required_left_key_multiplicity='power_of_two_for_each_matched_key',
               aggregation='maximum join() call time across three parties; one repetition; zero warmup',
               fit_method='bounded multistart least squares of relative residuals; no outlier deletion',
               model_selection='lowest pooled out-of-fold MAPE among the three recorded candidates',
               validation_protocol='five folds grouped by (L,R,M), stratified by source; seed=20261202; refit final parameters on all 59 points',
               training=chosen['training'],cross_validation=chosen['cross_validation'],source_metrics=grouped,
               diagnostics=chosen['diagnostics'],
               measured_range={key:[int(a.min()),int(a.max())] for key,a in zip(['L','R','M'],x)},
               limitations=['Only this binary, recorded environment, one key, and payload widths (1,2)',
                            'Positive input/output sizes and power-of-two matched left frequencies only',
                            'Four content-validation failures are excluded; fitting does not fix operator correctness',
                            'Only one run per point; repeat variance and prediction intervals are unavailable',
                            'Cross-validation is also used for model selection, so it is not an untouched final test set',
                            'Few small-M and high-expansion cases; unmeasured distributions and extrapolation are unvalidated'],
               timing_csv_sha256=sha(out/'timing.csv'))
    coverage=dict(current_records=len(ledger),fitted_points=len(rows),fitted_sources=dict(Counter(r['source'] for r in rows)),
                  excluded_current=dict(Counter(r['exclusion_reason'] for r in ledger if not r['included'])),
                  historical_41='reference only: different operator version and repeat protocol',
                  screenshot_12='reference only: historical environment/version and correctness are not established')
    document=dict(created_at=datetime.now(ZoneInfo('Asia/Shanghai')).isoformat(),oblivious_join=model,coverage=coverage,
                  environment_sources=provenance,software=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__),
                  fitter_sha256=sha(Path(__file__)))
    save_json(out/'cost_model.json',document);save_json(out/'candidate_models.json',evaluations)
    diagnostics=[]
    for r in ledger:
        if r['status']!='failed_validation':continue
        estimate=float(predict(np.array([[r['L']],[r['R']],[r['M']]],float),p)[0])
        diagnostics.append(dict(r,predicted_ms=estimate,ape_pct=abs(estimate/r['elapsed_ms']-1)*100,
                                outside_M_range=r['M']>model['measured_range']['M'][1]))
    write_csv(out/'failed_point_diagnostics.csv',diagnostics,FIELDS+['predicted_ms','ape_pct','outside_M_range'])
    plot(rows,x,y,predicted,oof,p,out)
    report(out,document,evaluations,predictions)
    print('Selected:',selected,'parameters:',json.dumps(p),'output:',out,flush=True)


def report(out, document, evaluations, predictions):
    model=document['oblivious_join'];p=model['parameters'];train=model['training'];cv=model['cross_validation']
    lines=['# Oblivious join cost model：统一 (1,2) 列宽', '',
           '使用当前同一二进制、完整结果校验通过的 59 点：第一批 41 点、原 q0 13 点、膨胀补测 5 点。仅离线拟合，没有重新运行测试。', '',
           '## 模型与单位', '', '```text',model['formula'],'参数：'+json.dumps(p,ensure_ascii=False),'```','',
           'L/R/M 为行数，T_ms 为毫秒；除以 1000 得到秒。模型只适用于一个连接键、左侧一个非键列、右侧两个非键列。',
           'g=0 表示使用原参考式；b=1 表示输出项固定线性。log 项是为适配小输出量曲率增加的经验项，不是因果或复杂度证明。', '',
           '## 数据纳入规则', '',
           '- 使用 0 次预热、1 次正式调用的三方最大耗时；生成、分享、揭示、完整校验在计时之外。',
           '- 逐点检查三方成功退出、验证报告与三个完整输出文件的 SHA256。未删除任何满足规则的离群点。',
           '- `(1,1)` 的 41 点仅保留对照；4 个内容校验失败点、4 个未运行的非幂频次输入、1 个缺 schema 输入不参加拟合。',
           '- 旧版本的 41 点均值和截图中的 12 个历史数值不混入新模型。',
           '- 原状态、输入和输出文件保持原样；[timing.csv](timing.csv) 是实际拟合清单，[全部当前记录](all_current_points.csv) 和 [排除清单](excluded_current_points.csv) 可追溯纳入理由。', '',
           '## 模型比较与验证', '',
           '候选模型事先固定为原五参数幂函数、增加 log2(1+M) 的六参数式，以及 b=1 的五参数 log 式。用同一套五折按来源分层、按 (L,R,M) 分组的折分比较；每点只被其未参与训练的模型预测一次。',
           '按汇总交叉验证 MAPE 选择模型，再用全部 59 点重拟合最终系数。交叉验证同时用于模型选择，没有额外独立最终测试集。', '',
           '| 候选式 | 参数数 | 全量 MAPE (%) | 交叉验证 MAPE (%) | 交叉验证 R² |',
           '| --- | ---: | ---: | ---: | ---: |']
    for name,value in evaluations.items():
        lines.append(f'| {name} | {len(CANDIDATES[name])} | {value["training"]["mape_pct"]:.4f} | {value["cross_validation"]["mape_pct"]:.4f} | {value["cross_validation"]["r2"]:.6f} |')
    lines += ['',f'选中：**{model["selected_family"]}**。',
              f'全量拟合：R²={train["r2"]:.6f}，MAPE={train["mape_pct"]:.4f}%，最大误差={train["max_ape_pct"]:.4f}%。',
              f'交叉验证：R²={cv["r2"]:.6f}，MAPE={cv["mape_pct"]:.4f}%，P95={cv["p95_ape_pct"]:.4f}%，最大误差={cv["max_ape_pct"]:.4f}%。', '',
              '![校验预测及膨胀曲线](cost_model.png)', '',
              '### 按来源的留出预测误差', '', '| 来源 | 点数 | MAPE (%) | 最大误差 (%) |', '| --- | ---: | ---: | ---: |']
    for source,value in model['source_metrics'].items():
        m=value['cross_validation'];lines.append(f'| {source} | {m["n_points"]} | {m["mape_pct"]:.4f} | {m["max_ape_pct"]:.4f} |')
    lines += ['', '### 膨胀点拟合结果', '', '| 点 | L | R | M | 实测 (s) | 最终模型 (s) | 留出预测 (s) |', '| --- | ---: | ---: | ---: | ---: | ---: | ---: |']
    for r in predictions:
        if r['source']=='expansion':lines.append(f'| {r["case_id"]} | {r["L"]} | {r["R"]} | {r["M"]} | {r["elapsed_ms"]/1000:.6f} | {r["predicted_ms"]/1000:.6f} | {r["cv_predicted_ms"]/1000:.6f} |')
    lines += ['', '## 范围与限制', '', '有效数据范围：'+json.dumps(model['measured_range'],ensure_ascii=False)+'。范围包围盒不表示内部所有 L/R/M 组合都已测试。',
              '匹配键在左表的频次需为 2 的幂；空表、零输出及任意偏斜未校准。每点仅测一次，无法估计重复方差或可靠预测区间。',
              '4 个内容校验失败点保留在主结果表；[failed_point_diagnostics.csv](failed_point_diagnostics.csv) 给出诊断预测，未用于训练或验证评分。该文件中的超范围预测不表示正确执行已被验证。', '',
              '## 调用和复现', '', '在 aby3 仓库根目录执行：', '', '```python', 'import sys',
              'sys.path.insert(0, "Eval/oblivious_join")',
              'from join_combined_cost_model import estimate_oblivious_join_ms',
              'seconds = estimate_oblivious_join_ms(1024, 1024, 65536) / 1000', 'print(seconds)', '```', '',
              '```bash', '/usr/bin/python3.12 Eval/oblivious_join/join_combined_cost_model.py',
              'python3 Eval/oblivious_join/join_batches_markdown.py --outdir Eval/oblivious_join/join_batches_results_20261202', '```', '',
              '拟合依赖 NumPy、SciPy、Matplotlib；预测 helper 仅依赖 Python 标准库。JSON 记录二进制、原状态、输入清单、拟合脚本哈希及环境。',
              '候选式和每折参数见 [candidate_models.json](candidate_models.json)，逐点预测见 [predictions.csv](predictions.csv)。', '']
    (out/'report.md').write_text('\n'.join(lines))


if __name__=='__main__': main()
