#!/usr/bin/env python3
"""Publish a Markdown result table from atomic status snapshots; no MPC or fitting."""
import argparse
from collections import Counter
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import struct
import time
from zoneinfo import ZoneInfo

from join_batches_report import table_rows, write_report

STATUS = {
    'passed': '通过', 'running': '运行中', 'pending': '待运行',
    'missing_schema': '缺 schema', 'skipped_nonpow2': '跳过：左频次非 2 的幂',
    'skipped_zero_output': '跳过：零输出', 'failed_validation': '校验失败',
    'failed_execution': '执行失败', 'interrupted': '已中断',
    'not_requested': '未安排', 'complete': '已结束', 'failed': '失败',
}

# Verbatim numeric transcription of the user's supplied screenshot, not new runs.
SCREENSHOT = [
    ['2', '2', '1', '0.042840', '4.995970', '30.176'],
    ['2^5', '2^5', '30', '0.028013', '5.016530', '33.704'],
    ['2^10', '2^10', '951', '0.032923', '5.522571', '56.279'],
    ['2^11', '2^11', '1889', '0.056353', '6.086882', '76.940'],
    ['2^12', '2^12', '3749', '0.076340', '6.780024', '117.610'],
    ['2^13', '2^13', '7679', '0.094205', '8.614048', '201.681'],
    ['2^14', '2^14', '14896', '0.132559', '11.990087', '355.062'],
    ['2^15', '2^15', '29869', '0.141637', '19.155681', '676.680'],
    ['2^16', '2^16', '61403', '0.234706', '32.639399', '1339.552'],
    ['2^17', '2^17', '122593', '0.371673', '54.499896', '2633.878'],
    ['2^18', '2^18', '254511', '0.728607', '111.783029', '5382.121'],
    ['2^19', '2^19', '518643', '1.3341', '207.335', '10962.355'],
]


def size(value):
    if value is None:
        return '—'
    value = int(value)
    if value >= 32 and value & (value - 1) == 0:
        return f'2^{value.bit_length()-1}'
    return str(value)


def number(value, places=6):
    return '—' if value is None else f'{value:.{places}f}'


def table(headers, rows):
    def cell(value):
        return str(value).replace('|', r'\|').replace('\n', ' ')
    return ['| ' + ' | '.join(headers) + ' |',
            '| ' + ' | '.join(['---'] * len(headers)) + ' |'] + [
                '| ' + ' | '.join(map(cell, row)) + ' |' for row in rows]


def difference_note(details):
    """Describe confirmed output differences, without inferring an operator bug."""
    expected, actual = details['expected_rows'], details['actual_rows']
    if expected != actual:
        return f'输出行数不符：应为 {expected}，实际 {actual}'
    missing = {tuple(r['row']): r['count'] for r in details['missing_rows']}
    extra = {tuple(r['row']): r['count'] for r in details['extra_rows']}
    mismatches = sum(missing.values())
    fallback = f'行数正确；{mismatches} 行内容或重复次数不符'
    # Only describe a field offset when each missing tuple has exactly one
    # possible single-field counterpart, with the same multiplicity, both ways.
    # Large/ambiguous differences retain the exact multiset discrepancy count.
    if not missing or len(missing) * len(extra) > 10000:
        return fallback
    candidates = {}
    reverse = Counter()
    for before, count in missing.items():
        matches = []
        for after, actual_count in extra.items():
            changed = [i for i, (a, b) in enumerate(zip(before, after)) if a != b]
            if len(changed) == 1 and count == actual_count:
                matches.append((after, changed[0]))
                reverse[after] += 1
        if len(matches) != 1:
            return fallback
        candidates[before] = matches[0]
    if set(reverse) != set(extra) or any(n != 1 for n in reverse.values()):
        return fallback
    offsets = Counter()
    for before, (after, column) in candidates.items():
        offsets[(details['columns'][column], after[column] - before[column])] += missing[before]
    labels = [f'{column} {count} 处 {delta:+d}'
              for (column, delta), count in sorted(offsets.items())]
    return f'行数正确；{mismatches} 行不符：' + '、'.join(labels)


def failure_note(out, state, case):
    folder = out/case['batch']/'runs'/case['case_id']
    validation_path = folder/'validation.json'
    if not validation_path.exists():
        return '结果校验未通过；缺少详细校验记录'
    validation = json.loads(validation_path.read_text())
    checks = validation.get('checks', [])
    if any(c.get('error') == 'Wrong binary output byte count' for c in checks):
        return '输出文件大小不符，行数或列数异常'
    if any(c.get('error') for c in checks):
        return '结果文件校验异常，详见 validation.json'
    observed = case.get('observed_M')
    if observed is not None and observed != case['actual_M']:
        return f'输出行数不符：应为 {case["actual_M"]}，实际 {observed}'
    hashes = [c.get('sha256') for c in checks]
    if len(hashes) != 3 or any(h is None for h in hashes):
        return '完整行内容或重复次数不符，详细记录不完整'
    if len(set(hashes)) != 1:
        return '输出与明文 join 不符；三方输出文件也不一致（含顺序）'
    details_path = folder/'failure_details.json'
    if details_path.exists():
        details = json.loads(details_path.read_text())
    else:
        # Analyze saved output once per failed case, outside the MPC runner.
        # Reuse the exact plaintext oracle; never launch another measurement.
        from q0_schema_run import expected_multiset
        inputs = Path(state['prepared'])/'inputs'/case['case_id']
        width = case['right_cols'] + 1
        expected = expected_multiset(inputs/'customer.csv', inputs/'orders.csv', case['right_cols'])
        data = (folder/'role0'/'actual.i64').read_bytes()
        if hashlib.sha256(data).hexdigest() != hashes[0]:
            return '结果文件与校验时记录的哈希不一致'
        actual = Counter(struct.iter_unpack('<' + 'q'*width, data))
        details = dict(
            case_id=case['case_id'],
            method='Exact plaintext join multiset versus saved role0 output; all three validated output hashes identical',
            columns=['custkey', 'address', 'orderkey', 'comment'][:width],
            expected_rows=sum(expected.values()), actual_rows=sum(actual.values()),
            matching_row_occurrences=sum((expected & actual).values()),
            missing_rows=[dict(row=r, count=n) for r,n in (expected-actual).items()],
            extra_rows=[dict(row=r, count=n) for r,n in (actual-expected).items()],
            all_three_outputs_identical=True,
            localization_status='Only final output differences confirmed; intermediate operator stages not traced.')
        temp = folder/f'failure_details.json.publisher-{os.getpid()}.tmp'
        temp.write_text(json.dumps(details, ensure_ascii=False, indent=2)+'\n')
        temp.replace(details_path)
    return difference_note(details)


def status_label(row, variant):
    code = row[f'status_{variant}']
    label = STATUS.get(code, code)
    note = row.get(f'note_{variant}')
    return f'{label}（{note}）' if note else label


def render(state, manifest, digest, expansion=None, model=None):
    rows = table_rows(state, manifest['old_baseline'])
    first = [r for r in rows if r['batch'] == 'first']
    second = [r for r in rows if r['batch'] == 'second']
    extra = expansion['cases'] if expansion else []
    counts = Counter(c['status'] for c in state['cases']+extra)
    updated = datetime.now(ZoneInfo('Asia/Shanghai')).isoformat(timespec='seconds')
    progress = '；'.join(f'{STATUS.get(k,k)} {v}' for k,v in counts.items())
    lines = [
        '# Oblivious join 测试结果', '',
        f'更新时间：{updated}（北京时间）。后台状态：**{STATUS.get(state["status"],state["status"])}**。', '',
        f'测量进度：{progress}。第一批 41 个点 × 2 种列宽，原第二批 17 次测量，另有 {len(extra)} 次构造补测，共 {99+len(extra)} 次正式测量；原 4 个跳过项和 1 个缺 schema 项保留为历史记录。', '',
        '## 计时口径', '',
        '- 所有时间单位均为 **秒（s）**，保留六位小数；截图附录保留原显示精度。',
        '- 本轮只测 `oblivious_join`。时间列保留完整调用的实际耗时，**校验失败也填写时间**，正确性另见状态列；`—` 表示尚未取得完整三方计时。',
        '- 校验失败的时间可用于观察此次执行；若输出大小或执行路径错误，耗时可能不能代表正确执行的成本。当前不因校验失败删除计时数据。',
        '- 校验失败的状态附简短说明，描述已确认的输出差异；具体错误行见各测试点目录的 `failure_details.json`，不将疑似算子原因写成定论。',
        '- 新测量为 0 次预热、1 次正式调用，取三方 `join()` 调用耗时最大值。生成、分享、输出揭示与校验在计时之外。',
        '- `(1,1)` / `(1,2)` 表示左右两侧 other 列数。第一批两组用相同的当前二进制，保持 L/R/M 和原有列不变。',
        '- 旧第一批时间为历史 1 次预热、5 次正式测量的均值；与新测量的算子版本、计时次数不同，单独列为参考。',
        '- 差值百分比为 `(新(1,2) / 新(1,1) - 1) × 100%`，只在两个结果均通过时计算；单次测量包含运行噪声。',
        '- 模型仅使用当前同一二进制、完整校验通过的 `(1,2)` 新测量；`(1,1)`、旧版本、截图和校验失败数据保留在表中作对照。', '',
        '## 第一批：41 个点的 other 列宽对比', '',
    ]
    first_rows = [[r['case_id'], size(r['L']), size(r['R']), '—' if r['M'] is None else str(r['M']),
                   number(r['old_11_s']), number(r['new_11_s']), number(r['new_12_s']),
                   number(r['delta_pct'], 3),
                   f'{status_label(r,"11")} / {status_label(r,"12")}']
                  for r in first]
    lines += table(['case_id','left_input_size','right_input_size','output_size',
                    '旧 oblivious_join (1,1)','新 oblivious_join (1,1)',
                    '新 oblivious_join (1,2)','变化 (%)','状态 (1,1) / (1,2)'], first_rows)
    lines += ['', '## 第二批：原 q0 schema 与 18–22 输出膨胀补测', '',
              '本批 other 列数均为 `(1,2)`。output_size 为实际输入的明文 join 行数；构造补测紧接原记录展示，使用独立的 `_pow2` case_id。',
              '19–22 保留原 q0 非键字段，仅重构键；18 新建输入，不是恢复缺失 schema。两侧每键频次均为 2 的幂。膨胀倍数定义为 M/max(L,R)。', '']
    second_rows = []
    for r in second:
        factor = r['M']/max(r['L'],r['R']) if r['M'] is not None else None
        second_rows.append([r['case_id'],size(r['L']),size(r['R']),'—' if r['M'] is None else str(r['M']),
                            '—' if factor is None else f'{factor:.4g}',number(r['new_12_s']),'原 schema',status_label(r,'12')])
        for c in extra:
            if c['replaces_case_id'] != r['case_id']: continue
            elapsed=c.get('elapsed_ms')
            second_rows.append([c['case_id'],size(c['L']),size(c['R']),str(c['actual_M']),
                                f'{c["actual_M"]/max(c["L"],c["R"]):.4g}',
                                number(elapsed/1000 if elapsed is not None else None),
                                f'构造补测：每侧每键 {c["left_frequency"]} 次',STATUS.get(c['status'],c['status'])])
    lines += table(['case_id','left_input_size','right_input_size','output_size','膨胀倍数','oblivious_join (s)','输入来源','状态'], second_rows)
    lines += ['', '`reference_18_explosion` 的历史记录为 L=32、R=32、M=338，原 schema 仍缺失；补测 M=1024 是新构造，其他补测也使用表中的新 M，不替代原 M。', '']
    if model:
        m=model['oblivious_join'];cv=m['cross_validation'];training=m['training']
        lines += ['## 综合 cost model', '',
                  f'统一使用 {training["n_points"]} 个 `(1,2)` 有效点：第一批 41 点、原 q0 13 点、膨胀补测 5 点。`(1,1)` 的 41 点只作对照；4 个校验失败点不参与拟合。原跳过/缺 schema 项无计时，旧 41 点和截图数据不与新版本混合。', '',
                  '```text',m['formula'],'参数：'+json.dumps(m['parameters'],ensure_ascii=False),'```','',
                  'L、R、M 为行数；模型输出单位为毫秒，表中耗时单位为秒。仅适用于一个键列、左侧一个非键列、右侧两个非键列。', '',
                  f'全量拟合：R²={training["r2"]:.6f}，MAPE={training["mape_pct"]:.3f}%。',
                  f'按相同 L/R/M 分组的五折交叉验证：R²={cv["r2"]:.6f}，MAPE={cv["mape_pct"]:.3f}%，最大相对误差={cv["max_ape_pct"]:.3f}%。按数据来源分层分配测试折；交叉验证后使用全部 59 点重新拟合最终参数。', '',
                  '模型、范围限制及复现方式：[cost_model.json](../cost_model/cost_model.json)、[模型报告](../cost_model/report.md)、[逐点预测](../cost_model/predictions.csv)。', '']
    lines += [
              '## 附录：用户截图中的历史对照', '',
              '以下 12 行按用户提供的截图转录，含 public / hybrid / oblivious 三种 join。它们是历史数值，不是上述后台任务的新测量；不用于本轮 other 列宽差值计算。', '']
    lines += table(['left_input_size','right_input_size','output_size','public_join','hybrid_join','oblivious_join'], SCREENSHOT)
    lines += ['', '## 数据来源与更新', '',
              '- 当前后台状态与逐点数据：[status.json](status.json)。',
              '- 新两批逐次原始计时：[results.csv](results.csv)。失败点已取得的原始耗时和错误记录也保存在这里及 `first/runs/`、`second/runs/`。',
              '- 全点比较数据：[all_points.csv](all_points.csv)。',
              '- 旧第一批：[timing.csv](../oblivious_join_results/timing.csv)。',
              '- 截图附录来源：本轮用户消息所附图片；未从其他文件补写或改动数值。',
              '- 构造补测：[expansion_results.txt](../expansion_18_22_20261202/expansion_results.txt)、[补测状态](../expansion_18_22_20261202/results/status.json)。',
              '- 运行 join_batches_markdown.py 可从两份状态文件和模型文件重新生成本表；原始 status.json 不改写。', '',
              f'<!-- combined_sources_sha256: {digest}; first_points: {len(first)}; original_second_points: {len(second)}; expansion_points: {len(extra)} -->', '']
    return '\n'.join(lines)


def publish(out, watch=False, expansion_dir=None, model_dir=None):
    out = out.resolve()
    expansion_dir = expansion_dir or out.parent/'expansion_18_22_20261202/results'
    model_dir = model_dir or out.parent/'cost_model'
    previous = None
    manifest = None
    published_csv_mtime = None
    failure_notes = {}
    while True:
        raw = (out/'status.json').read_bytes()
        state = json.loads(raw)
        expansion_path = expansion_dir/'status.json'
        model_path = model_dir/'cost_model.json'
        expansion_raw = expansion_path.read_bytes() if expansion_path.exists() else b''
        model_raw = model_path.read_bytes() if model_path.exists() else b''
        expansion = json.loads(expansion_raw) if expansion_raw else None
        model = json.loads(model_raw) if model_raw else None
        digest = hashlib.sha256(raw+expansion_raw+model_raw).hexdigest()
        if manifest is None:
            manifest = json.loads((Path(state['prepared'])/'manifest.json').read_text())
        csv_path = out/'all_points.csv'
        csv_mtime = csv_path.stat().st_mtime_ns if csv_path.exists() else None
        changed = digest != previous or csv_mtime != published_csv_mtime
        if changed:
            for case in state['cases']:
                if case['status'] == 'failed_validation':
                    key = case['case_id']
                    if key not in failure_notes:
                        try:
                            failure_notes[key] = failure_note(out, state, case)
                        except (OSError, ValueError, KeyError, struct.error) as exc:
                            # A missing diagnostic must not stop live reporting.
                            print(f'Cannot summarize {key}: {exc}', flush=True)
                            failure_notes[key] = '结果校验未通过；差异摘要暂不可用，详见 validation.json'
                    case['validation_note'] = failure_notes[key]
            combined = dict(state, cases=state['cases']+(expansion['cases'] if expansion else []))
            if expansion and expansion['status']!='complete': combined['status']=expansion['status']
            write_report(out, combined, manifest['old_baseline'], model_path if model else None)
            text = render(state, manifest, digest, expansion, model)
            temp = out/f'join_results.md.publisher-{os.getpid()}.tmp'
            temp.write_text(text)
            temp.replace(out/'join_results.md')
            previous = digest
            published_csv_mtime = csv_path.stat().st_mtime_ns
            print(f'Updated {out / "join_results.md"}: {dict(Counter(c["status"] for c in combined["cases"]))}',flush=True)
        # Allow one quiet polling interval after terminal status so the frozen
        # worker's last write cannot overwrite the final presentation afterward.
        if not watch or (state['status'] != 'running' and (not expansion or expansion['status']!='running') and not changed):
            break
        time.sleep(5)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--outdir',type=Path,required=True)
    parser.add_argument('--watch',action='store_true')
    parser.add_argument('--expansion-dir',type=Path)
    parser.add_argument('--model-dir',type=Path)
    args = parser.parse_args()
    publish(args.outdir,args.watch,args.expansion_dir,args.model_dir)
