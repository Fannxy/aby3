"""Generate CSV and Markdown reports with all 4 operators unified per test case."""
from pathlib import Path
from common import OPS, write_csv

FLAT_FIELDS = [
    'batch', 'case_id', 'op', 'L', 'R', 'N', 'join_M', 'semi_M', 'expected_M', 'observed_M',
    'left_cols', 'right_cols', 'output_cols', 'repeats', 'median_rep_idx',
    'status', 'verified', 'total_op_ms', 'total_without_open_keys_ms',
    'local_compute_ms', 'local_match_ms', 'local_convert_ms', 'mpc_overhead_ms',
    'open_keys_ms', 'shuffle_left_ms', 'shuffle_right_ms',
    'close_idx_ms', 'recover_left_ms', 'recover_right_ms', 'output_shuffle_ms',
    'role0_total_ms', 'role1_total_ms', 'role2_total_ms',
    'rep_min_total_ms', 'rep_max_total_ms', 'max_rss_kib', 'validation_s', 'note',
]

COMBINED_FIELDS = [
    'batch', 'case_id', 'L', 'R', 'N', 'join_M', 'semi_M',
    'public_join_ms', 'public_join_no_open_ms', 'public_join_local_ms', 'public_join_verified',
    'public_semijoin_ms', 'public_semijoin_no_open_ms', 'public_semijoin_local_ms', 'public_semijoin_verified',
    'hybrid_join_ms', 'hybrid_join_recL_ms', 'hybrid_join_recR_ms', 'hybrid_join_verified',
    'hybrid_semijoin_ms', 'hybrid_semijoin_shufR_ms', 'hybrid_semijoin_recL_ms', 'hybrid_semijoin_verified',
]


def fmt(value, digits=3):
    if value is None or value == '':
        return '—'
    return f'{float(value):.{digits}f}'


def write_report(out_dir: Path, state: dict):
    out_dir = Path(out_dir)
    records = state['records']
    write_csv(out_dir / 'results.csv', records, FLAT_FIELDS)

    by_case = {}
    case_order = []
    for c in state['cases']:
        cid = c['case_id']
        case_order.append(cid)
        by_case[cid] = dict(meta=c, ops={})
    for r in records:
        by_case[r['case_id']]['ops'][r['op']] = r

    combined_rows = []
    for cid in case_order:
        meta = by_case[cid]['meta']
        ops = by_case[cid]['ops']
        pj = ops.get('public_join', {})
        ps = ops.get('public_semijoin', {})
        hj = ops.get('hybrid_join', {})
        hs = ops.get('hybrid_semijoin', {})
        combined_rows.append(dict(
            batch=meta['batch'],
            case_id=cid,
            L=meta['L'],
            R=meta['R'],
            N=meta['N'],
            join_M=meta['join_M'],
            semi_M=meta['semi_M'],
            public_join_ms=pj.get('total_op_ms'),
            public_join_no_open_ms=pj.get('total_without_open_keys_ms'),
            public_join_local_ms=pj.get('local_compute_ms'),
            public_join_verified=pj.get('verified'),
            public_semijoin_ms=ps.get('total_op_ms'),
            public_semijoin_no_open_ms=ps.get('total_without_open_keys_ms'),
            public_semijoin_local_ms=ps.get('local_compute_ms'),
            public_semijoin_verified=ps.get('verified'),
            hybrid_join_ms=hj.get('total_op_ms'),
            hybrid_join_recL_ms=hj.get('recover_left_ms'),
            hybrid_join_recR_ms=hj.get('recover_right_ms'),
            hybrid_join_verified=hj.get('verified'),
            hybrid_semijoin_ms=hs.get('total_op_ms'),
            hybrid_semijoin_shufR_ms=hs.get('shuffle_right_ms'),
            hybrid_semijoin_recL_ms=hs.get('recover_left_ms'),
            hybrid_semijoin_verified=hs.get('verified'),
        ))
    write_csv(out_dir / 'combined_summary.csv', combined_rows, COMBINED_FIELDS)

    lines = [
        '# Public / Hybrid Join 与 Semi-Join 实测汇总',
        '',
        f"- 状态：`{state['status']}`（开始：`{state['started_at']}`，结束：`{state.get('finished_at', '运行中')}`）",
        f"- 测试规模：{len(case_order)} 个 `(1,2)` 列宽测试点 × {len(state['ops'])} 种算子 = {len(records)} 项实测",
        f"- 覆盖统计：`{state.get('coverage', {})}`",
        '- 重复策略：`public_join` / `public_semijoin` 重复 5 次取中位数；`hybrid_join` / `hybrid_semijoin` 0 预热 + 1 次正式测量。',
        '- 时间口径：`total_op_ms` 为三方最大端到端算子耗时（含 Phase 1 `open_keys_ms`）；`no_open` 为扣除 `open_keys_ms` 的基表刚 `Close` 后明文键口径。',
        '',
        '## 一、全部测试点 4 算子统一汇总表（单位：ms）',
        '',
        '| # | batch | case_id | L | R | join_M | semi_M | PublicJoin (ms) | PublicSemiJoin (ms) | HybridJoin (ms) | HybridSemiJoin (ms) | 校验 (PJ/PS/HJ/HS) |',
        '|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|',
    ]

    def badge(r):
        if not r:
            return '-'
        s = r.get('status')
        if s == 'passed':
            return 'OK'
        if s == 'running':
            return 'RUN'
        if s == 'pending':
            return '.'
        return 'FAIL'

    for idx, cid in enumerate(case_order, 1):
        meta = by_case[cid]['meta']
        ops = by_case[cid]['ops']
        pj = ops.get('public_join', {})
        ps = ops.get('public_semijoin', {})
        hj = ops.get('hybrid_join', {})
        hs = ops.get('hybrid_semijoin', {})
        status_str = '/'.join([badge(pj), badge(ps), badge(hj), badge(hs)])
        lines.append(
            f"| {idx} | {meta['batch']} | `{cid}` | {meta['L']} | {meta['R']} | {meta['join_M']} | {meta['semi_M']} "
            f"| {fmt(pj.get('total_op_ms'))} | {fmt(ps.get('total_op_ms'))} "
            f"| {fmt(hj.get('total_op_ms'))} | {fmt(hs.get('total_op_ms'))} | {status_str} |"
        )

    lines.extend([
        '',
        '## 二、分算子阶段耗时拆解（单位：ms）',
    ])

    for op in state['ops']:
        op_rows = [r for r in records if r['op'] == op]
        lines.append('')
        lines.append(f'### `{op}`')
        lines.append('')
        if op.startswith('public_'):
            lines.append('| case_id | L | R | M | total_op_ms | open_keys_ms | no_open_ms | local_match_ms | local_convert_ms | recover_left_ms | recover_right_ms | mpc_overhead_ms | status |')
            lines.append('|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|')
            for r in op_rows:
                lines.append(
                    f"| `{r['case_id']}` | {r['L']} | {r['R']} | {r['expected_M']} "
                    f"| {fmt(r.get('total_op_ms'))} | {fmt(r.get('open_keys_ms'))} "
                    f"| {fmt(r.get('total_without_open_keys_ms'))} | {fmt(r.get('local_match_ms'))} "
                    f"| {fmt(r.get('local_convert_ms'))} | {fmt(r.get('recover_left_ms'))} "
                    f"| {fmt(r.get('recover_right_ms'))} | {fmt(r.get('mpc_overhead_ms'))} | {r.get('status')} |"
                )
        else:
            lines.append('| case_id | L | R | M | total_op_ms | shuffle_left_ms | shuffle_right_ms | open_keys_ms | local_compute_ms | close_idx_ms | recover_left_ms | recover_right_ms | output_shuffle_ms | mpc_overhead_ms | status |')
            lines.append('|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|')
            for r in op_rows:
                lines.append(
                    f"| `{r['case_id']}` | {r['L']} | {r['R']} | {r['expected_M']} "
                    f"| {fmt(r.get('total_op_ms'))} | {fmt(r.get('shuffle_left_ms'))} "
                    f"| {fmt(r.get('shuffle_right_ms'))} | {fmt(r.get('open_keys_ms'))} "
                    f"| {fmt(r.get('local_compute_ms'))} | {fmt(r.get('close_idx_ms'))} "
                    f"| {fmt(r.get('recover_left_ms'))} | {fmt(r.get('recover_right_ms'))} "
                    f"| {fmt(r.get('output_shuffle_ms'))} | {fmt(r.get('mpc_overhead_ms'))} | {r.get('status')} |"
                )

    temp = out_dir / 'results.md.tmp'
    temp.write_text('\n'.join(lines) + '\n')
    temp.replace(out_dir / 'results.md')
