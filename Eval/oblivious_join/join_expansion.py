#!/usr/bin/env python3
"""Construct and measure power-of-two expansion replacements for points 18–22."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import random
import shutil
import signal
import subprocess
import sys
import time

from q0_schema_prepare import WORK_DIR, ROOT, now, sha, save_json, write_csv, rows_csv, summarize_keys

PLAN = [(18, 32, 32), (19, 1024, 16), (20, 1024, 64),
        (21, 2048, 16), (22, 2048, 64)]
FIELDS = ['reference_index', 'case_id', 'L', 'R', 'distinct_keys',
          'left_frequency', 'right_frequency', 'actual_M',
          'expansion_over_larger_input', 'expansion_over_total_input',
          'status', 'elapsed_s', 'verified']


def emit_csv(path, rows):
    with path.open('w', newline='') as stream:
        csv.writer(stream, lineterminator='\n').writerows(rows)


def prepare(root, previous):
    root = root.resolve(); previous = previous.resolve()
    if root.exists():
        raise FileExistsError('Choose a fresh expansion directory')
    old = json.loads((previous/'manifest.json').read_text())
    if old['python'] != sys.version:
        raise ValueError('Use the same Python version as the previous batch')
    differences = []
    for name, digest in old['snapshot_sha256'].items():
        if sha(previous/'snapshot'/name) != digest:
            raise ValueError('Previous frozen snapshot changed: '+name)
        if name.startswith('source/'):
            live = ROOT/name[len('source/'):]
            if not live.exists() or sha(live) != digest:
                differences.append(name[len('source/'):])
    # The top-level build now also includes the relocated semi-join target.
    if set(differences) - {'CMakeLists.txt'}:
        raise ValueError('Operator sources changed: '+str(differences))
    prepared = root/'prepared'; prepared.mkdir(parents=True)
    snapshot = prepared/'snapshot'
    shutil.copytree(previous/'snapshot', snapshot, ignore=shutil.ignore_patterns('__pycache__'))
    shutil.copy2(Path(__file__), snapshot/'join_expansion.py')
    cases = []
    for index, size, frequency in PLAN:
        original = next(c for c in old['cases'] if c.get('reference_index') == index)
        if (original['historical_L'], original['historical_R']) != (size, size):
            raise ValueError('Reference input cardinality changed')
        case_id = f'reference_{index:02d}_explosion_pow2'
        folder = prepared/'inputs'/case_id; folder.mkdir(parents=True)
        if index == 18:
            # Missing original schema: explicitly new, q0-shaped synthetic input.
            schema = folder/'constructed_schema.txt'
            schema.write_text(f'{folder / "customer.csv"}\n32, 2\n0, 0, false\n1, 1000, false\n\n'
                              f'{folder / "orders.csv"}\n32, 3\n0, 0, false\n0, 20, false\n1, 5, false\n')
            with (folder/'generation.log').open('w') as stream:
                subprocess.run([sys.executable, str(snapshot/'generate_data.py'), str(schema), '--seed', '42'],
                               stdout=stream, stderr=subprocess.STDOUT, check=True)
            payload_policy = 'new q0-shaped constant-key schema; original point 18 schema was missing'
        else:
            origin = previous/'inputs'/original['case_id']
            saved = folder/'original'; saved.mkdir()
            for name in ['customer.csv', 'orders.csv', 'schema.original.txt']:
                if sha(origin/name) != original['files_sha256'][name]:
                    raise ValueError('Original q0 data changed: '+str(origin/name))
                shutil.copy2(origin/name, saved/name)
            payload_policy = 'original q0 payload columns and row order preserved; only keys replaced'
        input_base = folder if index == 18 else folder/'original'
        left = list(rows_csv(input_base/'customer.csv', 2))
        right = list(rows_csv(input_base/'orders.csv', 3))
        if len(left) != size or len(right) != size or size % frequency:
            raise ValueError('Input shape cannot support balanced groups')
        keys = [i // frequency for i in range(size)]
        seed = 2026120200 + index
        left_keys = keys.copy(); right_keys = keys.copy()
        random.Random(seed).shuffle(left_keys)
        random.Random(seed ^ 0x9e3779b97f4a7c15).shuffle(right_keys)
        new_left = [(k, *row[1:]) for k, row in zip(left_keys, left)]
        new_right = [(k, *row[1:]) for k, row in zip(right_keys, right)]
        emit_csv(folder/'customer.csv', new_left); emit_csv(folder/'orders.csv', new_right)
        if ([r[1:] for r in new_left] != [r[1:] for r in left]
                or [r[1:] for r in new_right] != [r[1:] for r in right]):
            raise ValueError('Payload columns changed')
        lc = Counter(r[0] for r in new_left); rc = Counter(r[0] for r in new_right)
        summary = summarize_keys(lc, rc)
        if (set(lc.values()) != {frequency} or set(rc.values()) != {frequency}
                or frequency & (frequency-1) or summary['nonpow2_left_keys']
                or summary['actual_M'] != size*frequency):
            raise ValueError('Power-of-two construction/cardinality check failed')
        emit_csv(folder/'key_frequencies.csv', [('key', 'left_count', 'right_count')] +
                 [(k, lc[k], rc[k]) for k in sorted(lc)])
        (folder/'metadata.txt').write_text(f'{size} {size} 2 3 {summary["actual_M"]} 0\n')
        # Exercise the actual binary's readers without starting a network session.
        with (folder/'parser_check.log').open('w') as stream:
            for role in range(3):
                subprocess.run([str(snapshot/'q0_schema_bench'), '-role', str(role),
                                '-metadata', str(folder/'metadata.txt'), '-left', str(folder/'customer.csv'),
                                '-right', str(folder/'orders.csv'), '-check-input-only'],
                               stdout=stream, stderr=subprocess.STDOUT, check=True, timeout=10)
        row = dict(summary, reference_index=index, case_id=case_id, base_case_id=case_id,
                   replaces_case_id=original['case_id'], original_status=original['status'],
                   historical_M=original['historical_M'], batch='second', variant='12', status='ready',
                   L=size, R=size, key_cols=1, left_cols=2, right_cols=3,
                   left_other_cols=1, right_other_cols=2, distinct_keys=size//frequency,
                   left_frequency=frequency, right_frequency=frequency,
                   expansion_over_larger_input=frequency, expansion_over_total_input=frequency/2,
                   construction='balanced shared key groups; both-side multiplicities are powers of two',
                   payload_policy=payload_policy, key_shuffle_seed=seed)
        row['files_sha256'] = {str(p.relative_to(folder)): sha(p) for p in sorted(folder.rglob('*')) if p.is_file()}
        cases.append(row)
    manifest = dict(format='join_batches_v1', created_at=now(), status='prepared_only',
                    python=sys.version, warmup=0, repeat=1, case_count=len(cases),
                    binary=str(snapshot/'q0_schema_bench'), binary_sha256=old['binary_sha256'],
                    old_baseline={}, coverage={'ready': len(cases)}, cases=cases,
                    constructed_supplement=True, previous_prepared=str(previous),
                    prior_manifest_sha256=sha(previous/'manifest.json'),
                    current_source_differences=differences, fitting=False)
    manifest['snapshot_sha256'] = {str(p.relative_to(snapshot)): sha(p) for p in sorted(snapshot.rglob('*')) if p.is_file()}
    save_json(prepared/'manifest.json', manifest)
    write_csv(prepared/'cases.csv', cases, FIELDS)
    report(root)
    print(json.dumps(manifest['coverage']), flush=True)


def report(root):
    root = root.resolve()
    manifest = json.loads((root/'prepared/manifest.json').read_text())
    status = root/'results/status.json'
    state = json.loads(status.read_text()) if status.exists() else dict(status='prepared', cases=manifest['cases'])
    rows = []
    for case in state['cases']:
        row = dict(case, elapsed_s=case['elapsed_ms']/1000 if case.get('elapsed_ms') is not None else None)
        rows.append(row)
    write_csv(root/'expansion_results.csv', rows, FIELDS)
    lines = ['Oblivious join：18–22 输出膨胀补测', '更新时间：'+now(),
             '状态：'+state['status']+'；'+json.dumps(dict(Counter(r['status'] for r in rows)), ensure_ascii=False),
             '', '构造条件：保留原 L/R 与 1/2 个非键列，左右相同的键集合，每键精确重复 d 次。',
             '因此 M=Σ_k f_left(k)*f_right(k)=L*d；膨胀倍数同时报告 M/max(L,R) 和 M/(L+R)。',
             '19–22 保留原 q0 非键字段及行顺序，仅重构键；18 为新建的 q0 列结构输入，不是恢复原缺失 schema。',
             '计时：0 次预热，每点 1 次正式调用，取三方 join() 耗时最大值；生成、分享、reveal 和校验不计时。',
             '沿用上轮冻结的算子二进制；不新增每方地址空间上限。完整四列多重集校验，保留重复行。',
             '原 skipped/missing_schema 历史记录不改写；此处使用新 case_id。仅测量，不拟合模型。',
             '', '| 点 | L | R | 键数 | 每侧重复数 | M | M/max(L,R) | M/(L+R) | 秒 | 状态 |',
             '| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |']
    for r in rows:
        duration = '—' if r['elapsed_s'] is None else f'{r["elapsed_s"]:.6f}'
        lines.append('| '+' | '.join(map(str, [r['reference_index'], r['L'], r['R'], r['distinct_keys'],
                     r['left_frequency'], r['actual_M'], r['expansion_over_larger_input'],
                     r['expansion_over_total_input'], duration, r['status']]))+' |')
    lines += ['', '同输入规模对比：19→20、21→22 保持 L/R 和列宽，M 增加 4 倍。每点只有一次测量，差值含运行噪声。',
              '原始输入/频次/哈希：prepared/；三方日志/完整输出/校验：results/second/runs/；状态：results/status.json。']
    temp = root/'expansion_results.txt.tmp'; temp.write_text('\n'.join(lines)+'\n'); temp.replace(root/'expansion_results.txt')


def run(root):
    root = root.resolve(); prepared = root/'prepared'
    command = [sys.executable, str(prepared/'snapshot/q0_schema_run.py'), 'run',
               '--prepared', str(prepared), '--outdir', str(root/'results'), '--execute']
    child = subprocess.Popen(command)
    try:
        while child.poll() is None:
            report(root)
            time.sleep(2)
    finally:
        if child.poll() is None:
            child.send_signal(signal.SIGTERM)
            child.wait(timeout=50)
        report(root)
    return child.returncode


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=['prepare', 'run', 'report'])
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--previous', type=Path, default=WORK_DIR/'join_batches_prepared_20261202')
    args = parser.parse_args()
    if args.command == 'prepare': prepare(args.root, args.previous)
    elif args.command == 'run': return run(args.root)
    else: report(args.root)
    return 0


if __name__ == '__main__':
    signal.signal(signal.SIGTERM, lambda signum, frame: (_ for _ in ()).throw(KeyboardInterrupt()))
    raise SystemExit(main())
