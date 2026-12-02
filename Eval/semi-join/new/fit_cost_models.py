#!/usr/bin/env python3
"""Fit and validate independent semi_join / augment_table cost models; no MPC."""
import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np
import scipy
from scipy.optimize import nnls

from common import now, sha, save_json, write_csv

HERE = Path(__file__).resolve().parent
TARGETS = {'semi_join':'elapsed_ms','augment_table':'augment_ms'}
SEED = 20261202
CANDIDATES = {
    'linear':['intercept','N'],
    'sort_linear':['intercept','N','NlogN'],
    'log_linear':['intercept','logN','N'],
    'log_sort_linear':['intercept','logN','N','NlogN'],
    'log_linear_width':['intercept','logN','N','delta_width_N'],
    'log_sort_width':['intercept','logN','N','NlogN','delta_width_N'],
    'log_sort_width_rounds':['intercept','logN','N','NlogN','delta_width_N','delta_width_logN'],
    'log_sort_width_direction':['intercept','logN','N','NlogN','delta_width_N','delta_width_logN','L'],
}
SECTION_START = '<!-- semi-augment-cost-model:start -->'
SECTION_END = '<!-- semi-augment-cost-model:end -->'


def collect(folder):
    state = json.loads((folder/'status.json').read_text())
    if state['status'] != 'complete':raise ValueError('The measurement batch is not complete')
    prepared = Path(state['prepared'])
    manifest_path = prepared/'manifest.json'
    if sha(manifest_path) != state['manifest_sha256']:raise ValueError('Manifest hash changed')
    manifest = json.loads(manifest_path.read_text())
    if (manifest['format'],manifest['warmup'],manifest['repeat']) != ('semi_join_csv_v2',0,1):
        raise ValueError('Expected fixed-payload-offset, single-call, nested augment timings')
    if sha(manifest['binary']) != manifest['binary_sha256']:raise ValueError('Frozen binary changed')
    with (folder/'results.csv').open(newline='') as stream:csv_rows=list(csv.DictReader(stream))
    csv_cases = {c['case_id']:c for c in csv_rows}
    if len(csv_cases)!=len(csv_rows) or len(csv_cases)!=manifest['case_count']:
        raise ValueError('Missing or duplicate CSV cases')
    if len(state['cases'])!=len(csv_cases) or {c['case_id'] for c in state['cases']}!=set(csv_cases):
        raise ValueError('Status and CSV case coverage differ')
    rows=[]
    for c in state['cases']:
        if c['status'] not in ('passed','failed_validation') or c['exit_codes'] != [0,0,0]:
            raise ValueError('Incomplete execution cannot be used: '+c['case_id'])
        if (c['key_cols'],c['left_other_cols'],c['right_other_cols']) not in ((1,1,1),(1,1,2)):
            raise ValueError('Mixed or unsupported schema')
        if c['observed_rows']!=c['L']:raise ValueError('Unexpected physical output size')
        run=folder/c['batch']/'runs'/c['case_id']
        validation=json.loads((run/'validation.json').read_text())
        if validation['passed'] != (c['status']=='passed') or len(validation['checks'])!=3:
            raise ValueError('Validation status mismatch')
        record=csv_cases[c['case_id']]
        for k in ['L','R','join_M','semi_M']:
            if int(record[k])!=c[k]:raise ValueError('CSV cardinality mismatch')
        for operator,target in TARGETS.items():
            y=c[target]
            if not math.isfinite(y) or y<=0 or not math.isclose(float(record[target]),y,abs_tol=1e-6):
                raise ValueError('Invalid time: '+c['case_id'])
            metric='semi_join_ms' if operator=='semi_join' else 'augment_table_ms'
            raw=[]
            for role in range(3):
                m=json.loads((run/f'role{role}/metrics.json').read_text())
                if not m['revealed'] or m['observed_rows']!=c['L'] or m['role']!=role:
                    raise ValueError('Incomplete per-party measurement')
                raw.append(m[metric])
                if not 0<m['augment_table_ms']<=m['semi_join_ms']+0.001:
                    raise ValueError('Invalid nested time')
            if not math.isclose(max(raw),y,abs_tol=1e-6):raise ValueError('Incorrect three-party aggregation')
        for check in validation['checks']:
            if check['rows']!=c['L'] or sha(run/f'role{check["role"]}/actual.i64')!=check['sha256']:
                raise ValueError('Recorded output changed')
        row={k:c[k] for k in ['case_id','batch','variant','L','R','join_M','semi_M','status','note',
                             'left_other_cols','right_other_cols','elapsed_ms','augment_ms','verified']}
        row.update(N=c['L']+c['R'],validation_sha256=sha(run/'validation.json'),
                   group=f'{min(c["L"],c["R"])}:{max(c["L"],c["R"])}')
        rows.append(row)
    provenance=dict(status_path=str(folder/'status.json'),status_sha256=sha(folder/'status.json'),
                    csv_path=str(folder/'results.csv'),csv_sha256=sha(folder/'results.csv'),
                    manifest_path=str(manifest_path),manifest_sha256=sha(manifest_path),
                    binary_sha256=manifest['binary_sha256'],timing=state['timing'],
                    source_sha256={name:digest for name,digest in manifest['snapshot_sha256'].items()
                                   if name in ('source/aby3-Feddb-Core/feddb.cpp','source/aby3-Feddb-Core/feddb.h','source/aby3-GORAM-Core/BoolBasic.cpp')},
                    environment=state['environment'],measurement_finished_at=state['finished_at'])
    return rows,provenance


def feature_matrix(rows,names):
    n=np.array([r['N'] for r in rows],dtype=float)
    log=np.log2(n)
    width=np.array([r['right_other_cols']-1 for r in rows],dtype=float)
    features=dict(intercept=np.ones(len(rows)),N=n,logN=log,NlogN=n*log,
                  delta_width_N=width*n,delta_width_logN=width*log,
                  L=np.array([r['L'] for r in rows],dtype=float))
    return np.column_stack([features[name] for name in names])


def fit(x,y):
    # Minimize squared relative error, with nonnegative component costs.
    # Feature scaling is computed using only the current training subset.
    scale=np.maximum(np.max(np.abs(x),axis=0),1.)
    coefficients,_=nnls(x/scale/y[:,None],np.ones(len(y)),maxiter=10000)
    return coefficients/scale


def folds_for(rows):
    groups=sorted({tuple(sorted((r['L'],r['R']))) for r in rows})
    np.random.default_rng(SEED).shuffle(groups)
    assignment={g:i%5 for i,g in enumerate(groups)}
    return np.array([assignment[tuple(sorted((r['L'],r['R'])))] for r in rows])


def scores(y,pred,rows):
    rel=np.abs(pred/y-1)
    groups=np.array([r['group'] for r in rows])
    total=float(np.sum((y-y.mean())**2))
    return dict(r2=1-float(np.sum((pred-y)**2))/total if total else None,
                mape_pct=float(rel.mean()*100),p95_ape_pct=float(np.percentile(rel,95)*100),
                max_ape_pct=float(rel.max()*100),mae_ms=float(np.abs(pred-y).mean()),
                rmse_ms=float(np.sqrt(np.mean((pred-y)**2))),
                group_mape_pct=float(np.mean([rel[groups==g].mean() for g in sorted(set(groups))])*100))


def cross_validate(x,y,folds):
    pred=np.empty(len(y))
    for fold in range(5):
        test=folds==fold
        pred[test]=x[test]@fit(x[~test],y[~test])
    return pred


def domain_for(rows):
    def bounds(sub):
        return {k:[min(r[k] for r in sub),max(r[k] for r in sub)] for k in ['L','R','N']}
    return dict(key_cols=1,left_other_cols=1,right_other_cols=[1,2],**bounds(rows),
                by_right_other_cols={str(w):bounds([r for r in rows if r['right_other_cols']==w]) for w in [1,2]},
                network='h1/h2/h3, HTB 10 Gbit/s, netem delay 400 us per configured interface',
                caveat='Only measured schemas and this implementation/environment; rectangular size bounds are not an accuracy guarantee. Empty inputs and extrapolation are not calibrated.')


def select_and_fit(rows,operator,folds):
    y=np.array([r[TARGETS[operator]] for r in rows],dtype=float)
    candidates={}
    predictions={}
    for name,features in CANDIDATES.items():
        x=feature_matrix(rows,features)
        coefficient=fit(x,y)
        oof=cross_validate(x,y,folds)
        candidates[name]=dict(features=features,parameters=dict(zip(features,map(float,coefficient))),
                              train=scores(y,x@coefficient,rows),grouped_cv=scores(y,oof,rows))
        predictions[name]=oof
    best=min(c['grouped_cv']['group_mape_pct'] for c in candidates.values())
    eligible=[name for name,c in candidates.items() if c['grouped_cv']['group_mape_pct']<=best+0.1]
    selected=min(eligible,key=lambda name:(len(candidates[name]['features']),
                                         candidates[name]['grouped_cv']['group_mape_pct'],name))
    result=dict(candidates[selected],selected_candidate=selected,operator=operator,unit='ms',
                measurement_count=len(rows),validation_groups=len({r['group'] for r in rows}),
                selection='Fewest parameters within 0.1 percentage points of the lowest grouped-CV group-mean APE',
                domain=domain_for(rows))
    x=feature_matrix(rows,result['features'])
    coef=np.array(list(result['parameters'].values()))
    fitted=x@coef
    passed=np.array([r['status']=='passed' for r in rows])
    sensitivity=fit(x[passed],y[passed]);changed=x@sensitivity
    result['passed_only_sensitivity']=dict(count=int(passed.sum()),
        parameters=dict(zip(result['features'],map(float,sensitivity))),
        prediction_change_mean_pct=float(np.mean(np.abs(changed/fitted-1))*100),
        prediction_change_max_pct=float(np.max(np.abs(changed/fitted-1))*100))
    largest=max(r['N'] for r in rows)
    train=np.array([r['N']<largest for r in rows])
    stress=x[~train]@fit(x[train],y[train])
    result['largest_size_holdout']=dict(training_N_max=max(r['N'] for r in rows if r['N']<largest),
        rows=[dict(case_id=r['case_id'],actual_ms=float(actual),predicted_ms=float(pred),
                   ape_pct=float(abs(pred/actual-1)*100))
              for r,actual,pred in zip([r for r in rows if r['N']==largest],y[~train],stress)])
    result['metrics_by_width']={str(w):dict(
        count=sum(r['right_other_cols']==w for r in rows),
        train=scores(y[mask],fitted[mask],[r for r in rows if r['right_other_cols']==w]),
        grouped_cv=scores(y[mask],predictions[selected][mask],[r for r in rows if r['right_other_cols']==w]))
        for w in [1,2] for mask in [np.array([r['right_other_cols']==w for r in rows])]}
    return result,candidates,fitted,predictions[selected]


def formula(model,seconds=False):
    divisor=1000 if seconds else 1
    parts=[]
    symbols={'intercept':'','logN':'*log2(N)','N':'*N','NlogN':'*N*log2(N)',
             'delta_width_N':'*(W-1)*N','delta_width_logN':'*(W-1)*log2(N)','L':'*L'}
    for name,value in model['parameters'].items():
        if value:parts.append(f'{value/divisor:.10g}'+symbols[name])
    return ' + '.join(parts)


def make_plot(out,rows,models,predictions):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,2,figsize=(11,8))
    for column,(operator,model) in enumerate(models.items()):
        actual=np.array([r[TARGETS[operator]]/1000 for r in rows])
        predicted=predictions[operator]/1000
        for width,color in [(1,'#2869a8'),(2,'#d47c24')]:
            mask=np.array([r['right_other_cols']==width for r in rows])
            axes[0,column].scatter(actual[mask],predicted[mask],s=22,alpha=.7,color=color,label=f'other (1,{width})')
            axes[1,column].scatter(np.array([r['N'] for r in rows])[mask],
                                   (predicted[mask]/actual[mask]-1)*100,s=22,alpha=.7,color=color)
        low=min(actual.min(),predicted.min())*.9;high=max(actual.max(),predicted.max())*1.1
        axes[0,column].plot([low,high],[low,high],'k--',linewidth=1)
        axes[0,column].set(xscale='log',yscale='log',xlabel='Measured (s)',ylabel='Grouped-CV prediction (s)',title=operator)
        axes[0,column].legend()
        axes[1,column].axhline(0,color='black',linestyle='--',linewidth=1)
        axes[1,column].set(xscale='log',xlabel='N = L + R',ylabel='Grouped-CV signed error (%)')
        for ax in axes[:,column]:ax.grid(alpha=.2)
    fig.suptitle('Five-fold validation grouped by unordered input sizes (41 groups, 104 measurements)')
    fig.tight_layout()
    fig.savefig(out/'cost_model.png',dpi=170)
    fig.savefig(out/'cost_model.svg')
    plt.close(fig)


def write_docs(out,results,document,all_candidates,prediction_rows):
    models=document['models']
    summary=['## Semi-join 与 augment_table 的 cost model', '',
             '104 个配置的两项计时均已完成（102 个通过、2 个少量 key 错误）。按约定保留这 2 个完整执行的计时参与主拟合；仅通过点的敏感性检查另列。', '',
             '令 `N=L+R`。以下公式的时间单位为 **毫秒（ms）**；结果表中的秒数乘 1000 与之对应。', '']
    for name,model in models.items():summary += [f'`T_{name}_ms = {formula(model)}`', '']
    summary += ['| 模型 | 训练 R² | 训练 MAPE | 分组 CV MAPE | 分组 CV P95 相对误差 | 分组 CV 最大相对误差 |',
                '| --- | --- | --- | --- | --- | --- |']
    for name,m in models.items():
        a,b=m['train'],m['grouped_cv']
        summary.append(f'| {name} | {a["r2"]:.6f} | {a["mape_pct"]:.2f}% | {b["mape_pct"]:.2f}% | {b["p95_ape_pct"]:.2f}% | {b["max_ape_pct"]:.2f}% |')
    summary += ['', '- 两个模型分别拟合；augment 已包含在 semi-join 中，不能把两个估计相加。',
                '- 使用 41 个 `(min(L,R), max(L,R))` 规模组做五折验证；同规模的两种列宽、不同匹配率/输出大小及左右互换点不跨训练/验证组。CV 也用于选模，不是额外独立测试集。',
                '- 比较了 N、N·log₂N、log₂N、列宽和左右方向项。所选模型没有显式 M 项；这里的算子不按 inner join 的 M 展开结果。列宽项未带来足够的分组验证改善，故在测过的两种列宽内采用简化公式。',
                '- 适用范围：一个键、左 other=1、右 other=1/2；N=4–1048576，其中 `(1,1)` 仅实测 N=200–200000。环境为本轮 h1/h2/h3，HTB 10 Gbit/s、netem delay 400 µs。每点只有一次计时，外推未验证。',
                '- augment 模型仅估计已测 augment 阶段，不能直接当作完整 join on sample count 的实测成本。', '',
                '模型和调用接口：[cost_model.json](../cost_model/cost_model.json)、[estimate_cost.py](../estimate_cost.py)。',
                '完整选模、误差、敏感性及逐点预测：[拟合报告](../cost_model/report.md)。', '']
    # Relative paths in this snippet are interpreted from new/results/.
    section='\n'.join(summary)
    (out/'results_section.md').write_text(section)
    path=results/'results.md'
    text=path.read_text()
    if SECTION_START in text:text=text[:text.index(SECTION_START)].rstrip()+'\n'
    text=text.replace('此处没有实测完整 join on sample count，也没有拟合模型。',
                      '此处没有实测完整 join on sample count；已另行拟合两项成本模型，见文末。')
    path.write_text(text.rstrip()+'\n\n'+SECTION_START+'\n'+section+SECTION_END+'\n')
    lines=['# Semi-join 与 augment_table 拟合报告','',f'生成时间：{document["created_at"]}（北京时间）。', '',
           '数据为修复后的完整 104 次单次测量，各项分别取三方最大值。没有启动 MPC 或改写原始 CSV、status、metrics、validation。', '',
           '## 方法与选择', '',
           '每个模型独立最小化 Σ((预测−实测)/实测)²，系数约束为非负。使用 [SciPy nnls](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.nnls.html)；特征缩放只使用当前训练折。', '',
           '固定种子 20261202；以无序 (L,R) 分成 41 组，整组进入五折。候选选择以各规模组平均相对误差为准：距最优不超过 0.1 个百分点时选参数最少者。所有候选记录保存在 candidate_models.json。', '',
           '这是一组数据上的选模交叉验证；没有新的独立外部验证集。N·log₂N 系数为零只是当前样本内的拟合结果，不能据此断言算法的渐近复杂度为线性。', '',
           '| 模型 | 候选 | 参数数 | 训练 MAPE | CV MAPE | CV 各规模组平均 APE | 是否选择 |',
           '| --- | --- | --- | --- | --- | --- | --- |']
    for operator,candidates in all_candidates.items():
        for name,c in candidates.items():
            lines.append(f'| {operator} | {name} | {len(c["features"])} | {c["train"]["mape_pct"]:.3f}% | {c["grouped_cv"]["mape_pct"]:.3f}% | {c["grouped_cv"]["group_mape_pct"]:.3f}% | {"是" if name==models[operator]["selected_candidate"] else ""} |')
    lines += ['', '## 最终模型', '', 'N=L+R，时间为毫秒；最终参数使用所有 104 点重新拟合。', '']
    for name,m in models.items():
        lines += [f'`T_{name}_ms = {formula(m)}`', '',
                  f'训练 R²={m["train"]["r2"]:.6f}；CV MAPE={m["grouped_cv"]["mape_pct"]:.3f}%；CV 最大相对误差={m["grouped_cv"]["max_ape_pct"]:.3f}%。', '']
    lines += ['## 变量与适用范围', '',
              '模型只需 L 和 R，N=L+R；当前 semi-join 保留 L 个物理输出槽位，augment 在 L+R 行上处理，不按 inner join 的输出 M 展开。这里没有采用 join_M 或 semi_M 作为成本变量，也未实测完整 join on sample count。', '',
              '适用于本轮实现、一个键、左 other=1、右 other=1/2。右 other=1 时 L/R 各为 100–100000，N=200–200000；右 other=2 时 L/R 各为 2–524288，N=4–1048576。范围是实测边界，不代表边界内任意输入组合都已测过。', '',
              '环境为本轮 h1/h2/h3、HTB 10 Gbit/s、每个配置接口的 netem delay 400 µs。每配置仅一次计时，无法据此估计重复测量的方差。augment 为同一次 semi-join 内部调用，包含既有内部日志 I/O，两个预测不能相加。', '',
              '## 正确性与敏感性', '',
              '主模型包括 reference_09_symmetric（1 行 key 错误）和 reference_11_symmetric（2 行 key 错误）：三方正常退出，物理输出形状正确、计时完整。模型描述当前实现的运行成本，不构成输出正确性保证。', '',
              '| 模型 | 仅通过点数量 | 剔除失败点后预测平均变化 | 最大变化 |',
              '| --- | --- | --- | --- |']
    for name,m in models.items():
        s=m['passed_only_sensitivity']
        lines.append(f'| {name} | {s["count"]} | {s["prediction_change_mean_pct"]:.4f}% | {s["prediction_change_max_pct"]:.4f}% |')
    lines += ['', '## 最大规模留出检查', '',
              '额外从训练中拿掉最大 N=1048576 的点，用固定的所选模型形式训练；检查从最大训练 N=524288 向更大输入预测的表现。这只是单点压力检查，不是外推保证。', '',
              '| 模型 | 实测 (s) | 留出预测 (s) | 相对误差 |',
              '| --- | --- | --- | --- |']
    for name,m in models.items():
        for r in m['largest_size_holdout']['rows']:
            lines.append(f'| {name} | {r["actual_ms"]/1000:.6f} | {r["predicted_ms"]/1000:.6f} | {r["ape_pct"]:.3f}% |')
    lines += ['', '## 逐列宽验证', '',
              '| 模型 | other 左/右 | 点数 | CV MAPE | CV 最大相对误差 |',
              '| --- | --- | --- | --- | --- |']
    for name,m in models.items():
        for width,d in m['metrics_by_width'].items():
            lines.append(f'| {name} | 1/{width} | {d["count"]} | {d["grouped_cv"]["mape_pct"]:.3f}% | {d["grouped_cv"]["max_ape_pct"]:.3f}% |')
    lines += ['', '## 验证误差最大的点', '',
              '| 模型 | 测试点 | 实测 (s) | CV 预测 (s) | 相对误差 |',
              '| --- | --- | --- | --- | --- |']
    for operator in TARGETS:
        worst=sorted([r for r in prediction_rows if r['operator']==operator],key=lambda r:r['cv_ape_pct'],reverse=True)[:5]
        for r in worst:lines.append(f'| {operator} | {r["case_id"]} | {r["actual_ms"]/1000:.6f} | {r["cv_predicted_ms"]/1000:.6f} | {r["cv_ape_pct"]:.3f}% |')
    lines += ['', '## 使用与复现', '',
              '标准库估计接口（在 new 目录）：', '', '```python',
              'from estimate_cost import estimate_semi_join_ms, estimate_augment_table_ms',
              'semi_ms = estimate_semi_join_ms(10000, 10000, right_other_cols=2)',
              'augment_ms = estimate_augment_table_ms(10000, 10000, right_other_cols=2)',
              '```', '',
              '默认拒绝超出对应列宽实测 L/R/N 范围的输入；需要外推时显式传 `allow_extrapolation=True`。空表、多键、不同列宽和其他网络环境均未校准。', '',
              '重新拟合（只读测量数据）：`/usr/bin/python3.12 fit_cost_models.py`。', '',
              '文件：[完整模型](cost_model.json)、[semi_join 模型](semi_join_model.json)、[augment_table 模型](augment_table_model.json)、[候选比较](candidate_models.json)、[逐点预测](predictions.csv)、[数据与 fold](training_data.csv)、[来源记录](provenance.json)。', '',
              '![分组交叉验证](cost_model.png)', '']
    (out/'report.md').write_text('\n'.join(lines))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results-dir',type=Path,default=HERE/'results')
    parser.add_argument('--outdir',type=Path,default=HERE/'cost_model')
    args=parser.parse_args()
    results=args.results_dir.resolve();out=args.outdir.resolve();out.mkdir(parents=True,exist_ok=True)
    rows,provenance=collect(results)
    folds=folds_for(rows)
    for row,fold in zip(rows,folds):row['cv_fold']=int(fold)
    models={};candidates={};oof={};prediction_rows=[]
    for operator in TARGETS:
        model,comparison,fitted,pred=select_and_fit(rows,operator,folds)
        models[operator]=model;candidates[operator]=comparison;oof[operator]=pred
        for row,fit_value,cv_value in zip(rows,fitted,pred):
            actual=row[TARGETS[operator]]
            prediction_rows.append(dict(operator=operator,case_id=row['case_id'],variant=row['variant'],
                L=row['L'],R=row['R'],N=row['N'],join_M=row['join_M'],semi_M=row['semi_M'],status=row['status'],
                cv_fold=row['cv_fold'],actual_ms=actual,fitted_ms=float(fit_value),cv_predicted_ms=float(cv_value),
                fit_ape_pct=float(abs(fit_value/actual-1)*100),cv_ape_pct=float(abs(cv_value/actual-1)*100)))
        print(operator,model['selected_candidate'],model['parameters'],model['grouped_cv'],flush=True)
    document=dict(format='feddb_semi_augment_cost_models_v1',created_at=now(),unit='ms',models=models,
                  data_sha256=provenance['csv_sha256'],fit=dict(objective='sum of squared relative errors',
                  coefficient_constraints='nonnegative',group_key='unordered (L,R)',fold_count=5,seed=SEED,
                  include_failed_validation=True,failed_validation_count=sum(r['status']=='failed_validation' for r in rows),
                  repeat_per_configuration=1))
    save_json(out/'cost_model.json',document)
    for name,model in models.items():save_json(out/f'{name}_model.json',dict(model,data_sha256=document['data_sha256']))
    save_json(out/'candidate_models.json',candidates)
    provenance.update(fitter_sha256=sha(Path(__file__)),predictor_sha256=sha(HERE/'estimate_cost.py'),
                      software=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__),
                      row_count=len(rows),group_count=len({r['group'] for r in rows}),
                      validation_status_counts=dict(Counter(r['status'] for r in rows)))
    save_json(out/'provenance.json',provenance)
    write_csv(out/'training_data.csv',rows,list(rows[0]))
    write_csv(out/'predictions.csv',prediction_rows,list(prediction_rows[0]))
    make_plot(out,rows,models,oof)
    write_docs(out,results,document,candidates,prediction_rows)
    if sha(results/'results.csv')!=provenance['csv_sha256'] or sha(results/'status.json')!=provenance['status_sha256']:
        raise RuntimeError('Measurement data changed while fitting')
    print('Wrote models and integrated the model summary into '+str(results/'results.md'),flush=True)


if __name__=='__main__':main()
