#!/usr/bin/env python3
"""Fit and validate independent cost models for PublicJoin, PublicSemiJoin, HybridJoin, HybridSemiJoin."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np
import scipy
from scipy.optimize import nnls

from common import OPS, now, save_json, sha, write_csv

SEED = 20261203

FEATURE_SYMBOLS = {
    'intercept': '',
    'N': '*(L+R)',
    'L': '*L',
    'R': '*R',
    'M': '*M',
    'logN': '*log2(L+R)',
    'NlogN': '*(L+R)*log2(L+R)',
    'LlogL': '*L*log2(L)',
    'RlogR': '*R*log2(R)',
    'MlogM': '*M*log2(max(M,1))',
    'log_TL_TR': '*(log2(L+M)+log2(R+M))',
    'Tsum_log': '*((L+M)*log2(L+M)+(R+M)*log2(R+M))',
    'TL_logTL': '*(L+M)*log2(L+M)',
    'TR_logTR': '*(R+M)*log2(R+M)',
    'log_TL': '*log2(L+M)',
}

CANDIDATES_BY_TARGET = {
    'public_join': {
        'linear_NM': ['intercept', 'N', 'M'],
        'linear_LRM': ['intercept', 'L', 'R', 'M'],
        'log_linear_NM': ['intercept', 'logN', 'N', 'M'],
        'log_linear_LRM': ['intercept', 'logN', 'L', 'R', 'M'],
        'nlogn_NM': ['intercept', 'N', 'M', 'NlogN'],
        'nlogn_LRM': ['intercept', 'L', 'R', 'M', 'LlogL', 'RlogR', 'MlogM'],
        'full_public': ['intercept', 'logN', 'L', 'R', 'M', 'NlogN', 'MlogM'],
    },
    'public_semijoin': {
        'linear_NM': ['intercept', 'N', 'M'],
        'linear_LRM': ['intercept', 'L', 'R', 'M'],
        'log_linear_NM': ['intercept', 'logN', 'N', 'M'],
        'log_linear_LRM': ['intercept', 'logN', 'L', 'R', 'M'],
        'nlogn_NM': ['intercept', 'N', 'M', 'NlogN'],
        'nlogn_LRM': ['intercept', 'L', 'R', 'M', 'LlogL', 'RlogR', 'MlogM'],
        'full_public': ['intercept', 'logN', 'L', 'R', 'M', 'NlogN', 'MlogM'],
    },
    'hybrid_join': {
        'linear_NM': ['intercept', 'N', 'M'],
        'linear_LRM': ['intercept', 'L', 'R', 'M'],
        'log_linear_NM': ['intercept', 'log_TL_TR', 'N', 'M'],
        'log_linear_LRM': ['intercept', 'log_TL_TR', 'L', 'R', 'M'],
        'sort_NM': ['intercept', 'N', 'M', 'Tsum_log'],
        'log_sort_NM': ['intercept', 'log_TL_TR', 'N', 'M', 'Tsum_log'],
        'log_sort_LRM': ['intercept', 'log_TL_TR', 'L', 'R', 'M', 'TL_logTL', 'TR_logTR'],
    },
    'hybrid_semijoin': {
        'linear_NM': ['intercept', 'N', 'M'],
        'linear_LRM': ['intercept', 'L', 'R', 'M'],
        'log_linear_LRM': ['intercept', 'log_TL', 'L', 'R', 'M'],
        'sort_LRM': ['intercept', 'L', 'R', 'M', 'TL_logTL'],
        'log_sort_LRM': ['intercept', 'log_TL', 'L', 'R', 'M', 'TL_logTL'],
        'log_sort_LRM_RlogR': ['intercept', 'log_TL', 'L', 'R', 'M', 'TL_logTL', 'RlogR'],
    },
}
CANDIDATES_BY_TARGET['public_join_no_open'] = CANDIDATES_BY_TARGET['public_join']
CANDIDATES_BY_TARGET['public_semijoin_no_open'] = CANDIDATES_BY_TARGET['public_semijoin']


def feature_matrix(rows, names):
    L = np.array([r['L'] for r in rows], dtype=float)
    R = np.array([r['R'] for r in rows], dtype=float)
    M = np.array([r['M'] for r in rows], dtype=float)
    N = L + R
    TL = np.maximum(L + M, 1.0)
    TR = np.maximum(R + M, 1.0)
    M_safe = np.maximum(M, 1.0)
    features = dict(
        intercept=np.ones(len(rows)),
        N=N,
        L=L,
        R=R,
        M=M,
        logN=np.log2(np.maximum(N, 1.0)),
        NlogN=N * np.log2(np.maximum(N, 1.0)),
        LlogL=L * np.log2(np.maximum(L, 1.0)),
        RlogR=R * np.log2(np.maximum(R, 1.0)),
        MlogM=M * np.log2(M_safe),
        log_TL_TR=np.log2(TL) + np.log2(TR),
        TL_logTL=TL * np.log2(TL),
        TR_logTR=TR * np.log2(TR),
        Tsum_log=TL * np.log2(TL) + TR * np.log2(TR),
        log_TL=np.log2(TL),
    )
    return np.column_stack([features[name] for name in names])


def fit_nnls_rel(x, y):
    """Minimize squared relative error sum((x@c / y - 1)^2) subject to c >= 0."""
    scale = np.maximum(np.max(np.abs(x), axis=0), 1.0)
    coef, _ = nnls(x / scale / y[:, None], np.ones(len(y)), maxiter=20000)
    return coef / scale


def folds_for(rows):
    groups = sorted({tuple(sorted((r['L'], r['R']))) for r in rows})
    np.random.default_rng(SEED).shuffle(groups)
    assignment = {g: i % 5 for i, g in enumerate(groups)}
    return np.array([assignment[tuple(sorted((r['L'], r['R'])))] for r in rows])


def scores(y, pred, rows):
    rel = np.abs(pred / y - 1.0)
    groups = np.array([r['group'] for r in rows])
    total = float(np.sum((y - y.mean()) ** 2))
    return dict(
        r2=1.0 - float(np.sum((pred - y) ** 2)) / total if total > 0 else None,
        mape_pct=float(rel.mean() * 100.0),
        median_ape_pct=float(np.median(rel) * 100.0),
        p95_ape_pct=float(np.percentile(rel, 95) * 100.0),
        max_ape_pct=float(rel.max() * 100.0),
        mae_ms=float(np.abs(pred - y).mean()),
        rmse_ms=float(np.sqrt(np.mean((pred - y) ** 2))),
        group_mape_pct=float(np.mean([rel[groups == g].mean() for g in sorted(set(groups))]) * 100.0),
    )


def cross_validate(x, y, folds):
    pred = np.empty(len(y), dtype=float)
    for fold in range(5):
        test = (folds == fold)
        pred[test] = x[test] @ fit_nnls_rel(x[~test], y[~test])
    return pred


def format_formula(model, seconds=False):
    divisor = 1000.0 if seconds else 1.0
    parts = []
    for name, value in model['parameters'].items():
        if value > 0:
            parts.append(f'{value / divisor:.8g}{FEATURE_SYMBOLS[name]}')
    return ' + '.join(parts) if parts else '0'


def collect_records(results_dir: Path):
    state = json.loads((results_dir / 'status.json').read_text())
    if state['status'] != 'complete':
        raise ValueError(f"Measurement batch is not complete: status={state['status']}")
    records = state['records']
    by_op = {op: [] for op in OPS}
    for r in records:
        if r['status'] != 'passed' or not r.get('verified'):
            raise ValueError(f"Unverified or failed record: {r['case_id']} / {r['op']} ({r['status']})")
        y = float(r['total_op_ms'])
        if not math.isfinite(y) or y <= 0:
            raise ValueError(f"Invalid total_op_ms for {r['case_id']} / {r['op']}: {y}")
        by_op[r['op']].append(dict(
            case_id=r['case_id'],
            batch=r['batch'],
            op=r['op'],
            L=int(r['L']),
            R=int(r['R']),
            N=int(r['N']),
            M=int(r['expected_M']),
            join_M=int(r['join_M']),
            semi_M=int(r['semi_M']),
            y_ms=y,
            y_no_open_ms=max(1e-3, float(r['total_without_open_keys_ms'])),
            open_keys_ms=float(r['open_keys_ms']),
            local_compute_ms=float(r['local_compute_ms']),
            mpc_overhead_ms=float(r['mpc_overhead_ms']),
            shuffle_right_ms=float(r['shuffle_right_ms']),
            recover_left_ms=float(r['recover_left_ms']),
            recover_right_ms=float(r['recover_right_ms']),
            group=f"{min(int(r['L']), int(r['R']))}:{max(int(r['L']), int(r['R']))}",
        ))
    for op in OPS:
        if len(by_op[op]) == 0:
            raise ValueError(f'No records found for operator {op}')
    provenance = dict(
        status_path=str(results_dir / 'status.json'),
        status_sha256=sha(results_dir / 'status.json'),
        results_csv_sha256=sha(results_dir / 'results.csv'),
        manifest_path=str(Path(state['prepared']) / 'manifest.json'),
        manifest_sha256=state['manifest_sha256'],
        timing=state['timing'],
        measurement_finished_at=state['finished_at'],
    )
    return by_op, provenance


def fit_target(rows, target_name, y_key='y_ms'):
    folds = folds_for(rows)
    y = np.array([r[y_key] for r in rows], dtype=float)
    candidates = {}
    oof_preds = {}
    for cand_name, feats in CANDIDATES_BY_TARGET[target_name].items():
        x = feature_matrix(rows, feats)
        coef = fit_nnls_rel(x, y)
        oof = cross_validate(x, y, folds)
        candidates[cand_name] = dict(
            features=feats,
            parameters=dict(zip(feats, map(float, coef))),
            nonzero_params=int(np.sum(coef > 0)),
            train=scores(y, x @ coef, rows),
            grouped_cv=scores(y, oof, rows),
        )
        oof_preds[cand_name] = oof

    best_cv = min(c['grouped_cv']['group_mape_pct'] for c in candidates.values())
    eligible = [
        name for name, c in candidates.items()
        if c['grouped_cv']['group_mape_pct'] <= best_cv + 0.15
    ]
    selected = min(
        eligible,
        key=lambda n: (
            candidates[n]['nonzero_params'],
            len(candidates[n]['features']),
            candidates[n]['grouped_cv']['group_mape_pct'],
            n,
        ),
    )
    sel = candidates[selected]
    x_sel = feature_matrix(rows, sel['features'])
    coef_sel = np.array(list(sel['parameters'].values()))
    fitted = x_sel @ coef_sel

    # Largest-size holdout stress test
    largest_N = max(r['N'] for r in rows)
    train_mask = np.array([r['N'] < largest_N for r in rows])
    holdout_rows = []
    if train_mask.any() and (~train_mask).any():
        stress_pred = x_sel[~train_mask] @ fit_nnls_rel(x_sel[train_mask], y[train_mask])
        for r, act, pr in zip([r for r in rows if r['N'] == largest_N], y[~train_mask], stress_pred):
            holdout_rows.append(dict(
                case_id=r['case_id'], L=r['L'], R=r['R'], M=r['M'],
                actual_ms=float(act), predicted_ms=float(pr),
                ape_pct=float(abs(pr / act - 1.0) * 100.0),
            ))

    model = dict(
        target=target_name,
        unit='ms',
        measurement_count=len(rows),
        validation_groups=len({r['group'] for r in rows}),
        selected_candidate=selected,
        selection_rule='Fewest active (nonzero) parameters within 0.15 percentage points of lowest 5-fold grouped-CV group-MAPE',
        features=sel['features'],
        parameters=sel['parameters'],
        formula_ms=format_formula(sel, seconds=False),
        formula_s=format_formula(sel, seconds=True),
        train=sel['train'],
        grouped_cv=sel['grouped_cv'],
        largest_size_holdout=dict(
            training_N_max=max(r['N'] for r in rows if r['N'] < largest_N),
            rows=holdout_rows,
        ),
        domain=dict(
            key_cols=1, left_other_cols=1, right_other_cols=2,
            L=[min(r['L'] for r in rows), max(r['L'] for r in rows)],
            R=[min(r['R'] for r in rows), max(r['R'] for r in rows)],
            N=[min(r['N'] for r in rows), max(r['N'] for r in rows)],
            M=[min(r['M'] for r in rows), max(r['M'] for r in rows)],
            network='h1/h2/h3, HTB 10 Gbit/s, netem delay 400 us per interface',
        ),
    )
    return model, candidates, fitted, oof_preds[selected]


def make_plot(out_dir: Path, by_op: dict, models: dict, oof_by_op: dict):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 4, figsize=(18, 8.2))
    titles = {
        'public_join': 'PublicJoin',
        'public_semijoin': 'PublicSemiJoin',
        'hybrid_join': 'HybridJoin',
        'hybrid_semijoin': 'HybridSemiJoin',
    }
    colors = {
        'public_join': '#1f77b4',
        'public_semijoin': '#2ca02c',
        'hybrid_join': '#d62728',
        'hybrid_semijoin': '#9467bd',
    }

    for col, op in enumerate(OPS):
        rows = by_op[op]
        actual = np.array([r['y_ms'] for r in rows], dtype=float)
        pred = oof_by_op[op]
        N = np.array([r['N'] for r in rows], dtype=float)
        err_pct = (pred / actual - 1.0) * 100.0
        cv_mape = models[op]['grouped_cv']['mape_pct']
        cv_gmape = models[op]['grouped_cv']['group_mape_pct']

        ax_top = axes[0, col]
        ax_top.scatter(actual, pred, s=24, alpha=0.78, color=colors[op], edgecolors='white', linewidths=0.4)
        lo = min(actual.min(), pred.min()) * 0.8
        hi = max(actual.max(), pred.max()) * 1.25
        ax_top.plot([lo, hi], [lo, hi], 'k--', linewidth=1.0, alpha=0.7)
        ax_top.set(
            xscale='log', yscale='log',
            xlabel='Measured (ms)',
            ylabel='5-fold Grouped-CV Pred (ms)' if col == 0 else '',
            title=f"{titles[op]}\nCV MAPE={cv_mape:.2f}% (Grp={cv_gmape:.2f}%)",
        )
        ax_top.grid(alpha=0.22)

        ax_bot = axes[1, col]
        ax_bot.scatter(N, err_pct, s=24, alpha=0.78, color=colors[op], edgecolors='white', linewidths=0.4)
        ax_bot.axhline(0.0, color='black', linestyle='--', linewidth=1.0, alpha=0.7)
        ax_bot.axhline(10.0, color='gray', linestyle=':', linewidth=0.8, alpha=0.6)
        ax_bot.axhline(-10.0, color='gray', linestyle=':', linewidth=0.8, alpha=0.6)
        ax_bot.set(
            xscale='log',
            xlabel='N = L + R',
            ylabel='Grouped-CV Signed Error (%)' if col == 0 else '',
        )
        ax_bot.grid(alpha=0.22)

    fig.suptitle(
        'Public / Hybrid Join & Semi-Join Cost Models (63 (1,2)-schema cases, 5-fold grouped CV by unordered {L, R})',
        fontsize=12, fontweight='bold',
    )
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(out_dir / 'cost_model.png', dpi=170)
    fig.savefig(out_dir / 'cost_model.svg')
    plt.close(fig)


def write_report_md(out_dir: Path, document: dict, all_candidates: dict, by_op: dict):
    lines = [
        '# Public / Hybrid Join 与 Semi-Join Cost Model 拟合报告',
        '',
        f"- 生成时间：`{document['generated_at']}`",
        f"- 样本规模：每个算子 63 个 `(1,2)` 列宽测试点（`key_cols=1, left_other_cols=1, right_other_cols=2`），5 折分组交叉验证（按无序 `{{L, R}}` 分组，共 {document['models']['public_join']['validation_groups']} 组）。",
        '- 拟合方法：按 `1/y` 加权的非负最小二乘（NNLS），直接最小化平方相对误差 `sum((pred/y - 1)^2)` 且所有物理项系数非负。',
        '- 选型规则：在 5 折分组 CV 组均 MAPE 最低值 +0.15 个百分点容差内，选择有效非零参数最少的候选模型。',
        '',
        '## 一、四个主算子最终 Cost Model 汇总（含 `open_keys_ms`，单位：ms）',
        '',
        '| 算子 | 选中候选 | Cost Model 公式（ms） | Train MAPE (%) | 5-fold CV MAPE (%) | CV Group MAPE (%) | CV P95 APE (%) | CV Max APE (%) | Train R² |',
        '|---|---|---|---:|---:|---:|---:|---:|---:|',
    ]
    for op in OPS:
        m = document['models'][op]
        lines.append(
            f"| `{op}` | `{m['selected_candidate']}` | `{m['formula_ms']}` "
            f"| {m['train']['mape_pct']:.2f} | {m['grouped_cv']['mape_pct']:.2f} "
            f"| {m['grouped_cv']['group_mape_pct']:.2f} | {m['grouped_cv']['p95_ape_pct']:.2f} "
            f"| {m['grouped_cv']['max_ape_pct']:.2f} | {m['train']['r2']:.5f} |"
        )

    lines.extend([
        '',
        '## 二、Public 算子“基表刚 Close 明文键口径”（扣除 `open_keys_ms`，单位：ms）',
        '',
        '| 算子（扣除 `open_keys_ms`） | 选中候选 | Cost Model 公式（ms） | Train MAPE (%) | 5-fold CV MAPE (%) | CV Group MAPE (%) | CV P95 APE (%) |',
        '|---|---|---|---:|---:|---:|---:|',
    ])
    for op in ['public_join_no_open', 'public_semijoin_no_open']:
        m = document['supplementary_models'][op]
        lines.append(
            f"| `{op}` | `{m['selected_candidate']}` | `{m['formula_ms']}` "
            f"| {m['train']['mape_pct']:.2f} | {m['grouped_cv']['mape_pct']:.2f} "
            f"| {m['grouped_cv']['group_mape_pct']:.2f} | {m['grouped_cv']['p95_ape_pct']:.2f} |"
        )

    # Extra physics insights: HybridSemiJoin right-table shuffle redundancy
    hs_rows = by_op['hybrid_semijoin']
    shuf_ratios = [r['shuffle_right_ms'] / r['y_ms'] * 100.0 for r in hs_rows]
    pj_rows = by_op['public_join']
    ps_rows = by_op['public_semijoin']
    pj_open_ratios = [r['open_keys_ms'] / r['y_ms'] * 100.0 for r in pj_rows]
    ps_open_ratios = [r['open_keys_ms'] / r['y_ms'] * 100.0 for r in ps_rows]
    lines.extend([
        '',
        '## 三、关键物理分解洞察',
        '',
        f"- **`PublicJoin` 中 `open_keys_ms` 占比**：中位数 {np.median(pj_open_ratios):.2f}%（范围 {min(pj_open_ratios):.2f}% ~ {max(pj_open_ratios):.2f}%）；小表时由网络 RTT 主导，大表时由本地匹配与 `mixed_public_gather` 主导。",
        f"- **`PublicSemiJoin` 中 `open_keys_ms` 占比**：中位数 {np.median(ps_open_ratios):.2f}%（范围 {min(ps_open_ratios):.2f}% ~ {max(ps_open_ratios):.2f}%）。",
        f"- **`HybridSemiJoin` 中完整右表 `shuffle_right_ms` 占比**：中位数 {np.median(shuf_ratios):.2f}%（范围 {min(shuf_ratios):.2f}% ~ {max(shuf_ratios):.2f}%，最大 {max(r['shuffle_right_ms'] for r in hs_rows):.2f} ms）；主耗时来自 `oblivious_idx_select(L, M_semi)`（`recover_left_ms`）。",
        '',
        '## 四、候选模型对比（5 折分组交叉验证）',
    ])

    for op in OPS:
        lines.append('')
        lines.append(f'### `{op}`')
        lines.append('')
        lines.append('| 候选模型 | 特征数 (有效非零) | Train MAPE (%) | CV MAPE (%) | CV Group MAPE (%) | CV P95 APE (%) | CV Max APE (%) |')
        lines.append('|---|---:|---:|---:|---:|---:|---:|')
        sel_name = document['models'][op]['selected_candidate']
        for cname, c in all_candidates[op].items():
            mark = ' **← 选中**' if cname == sel_name else ''
            lines.append(
                f"| `{cname}`{mark} | {len(c['features'])} ({c['nonzero_params']}) "
                f"| {c['train']['mape_pct']:.2f} | {c['grouped_cv']['mape_pct']:.2f} "
                f"| {c['grouped_cv']['group_mape_pct']:.2f} | {c['grouped_cv']['p95_ape_pct']:.2f} "
                f"| {c['grouped_cv']['max_ape_pct']:.2f} |"
            )

        holdout = document['models'][op]['largest_size_holdout']
        if holdout['rows']:
            lines.append('')
            lines.append(f"- 最大规模外推压力测试（仅用 `N <= {holdout['training_N_max']}` 训练）：")
            for hr in holdout['rows']:
                lines.append(
                    f"  - `{hr['case_id']}` (L={hr['L']}, R={hr['R']}, M={hr['M']}): "
                    f"实测 {hr['actual_ms']:.2f} ms vs 预测 {hr['predicted_ms']:.2f} ms（APE = {hr['ape_pct']:.2f}%）"
                )

    (out_dir / 'report.md').write_text('\n'.join(lines) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, required=True, help='Results directory containing status.json and results.csv')
    parser.add_argument('--outdir', type=Path, default=None, help='Output directory (default: <results>/cost_model)')
    args = parser.parse_args()

    results_dir = args.results.resolve(strict=True)
    out_dir = (args.outdir if args.outdir else results_dir / 'cost_model').resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    by_op, provenance = collect_records(results_dir)

    models = {}
    all_candidates = {}
    oof_by_op = {}
    prediction_rows = []

    for op in OPS:
        rows = by_op[op]
        model, candidates, fitted, oof = fit_target(rows, op, y_key='y_ms')
        models[op] = model
        all_candidates[op] = candidates
        oof_by_op[op] = oof
        for r, f_val, o_val in zip(rows, fitted, oof):
            prediction_rows.append(dict(
                op=op,
                case_id=r['case_id'],
                batch=r['batch'],
                L=r['L'],
                R=r['R'],
                N=r['N'],
                M=r['M'],
                actual_ms=r['y_ms'],
                fitted_ms=float(f_val),
                cv_pred_ms=float(o_val),
                train_ape_pct=float(abs(f_val / r['y_ms'] - 1.0) * 100.0),
                cv_ape_pct=float(abs(o_val / r['y_ms'] - 1.0) * 100.0),
                cv_signed_err_pct=float((o_val / r['y_ms'] - 1.0) * 100.0),
            ))

    supplementary = {}
    for base_op, supp_name in [('public_join', 'public_join_no_open'),
                               ('public_semijoin', 'public_semijoin_no_open')]:
        model, _, _, _ = fit_target(by_op[base_op], supp_name, y_key='y_no_open_ms')
        supplementary[supp_name] = model

    document = dict(
        generated_at=now(),
        python=sys.version,
        numpy=np.__version__,
        scipy=scipy.__version__,
        seed=SEED,
        provenance=provenance,
        models=models,
        supplementary_models=supplementary,
    )
    save_json(out_dir / 'cost_model.json', document)
    write_csv(
        out_dir / 'predictions.csv',
        prediction_rows,
        ['op', 'case_id', 'batch', 'L', 'R', 'N', 'M', 'actual_ms', 'fitted_ms',
         'cv_pred_ms', 'train_ape_pct', 'cv_ape_pct', 'cv_signed_err_pct'],
    )
    make_plot(out_dir, by_op, models, oof_by_op)
    write_report_md(out_dir, document, all_candidates, by_op)

    print(f'[{now()}] Cost models saved to {out_dir}', flush=True)
    for op in OPS:
        m = models[op]
        print(
            f"  {op:16s}: {m['formula_ms']} | "
            f"Train MAPE={m['train']['mape_pct']:.2f}% | "
            f"CV MAPE={m['grouped_cv']['mape_pct']:.2f}% (Grp={m['grouped_cv']['group_mape_pct']:.2f}%)",
            flush=True,
        )


if __name__ == '__main__':
    main()
