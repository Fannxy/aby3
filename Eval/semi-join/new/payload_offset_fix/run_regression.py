#!/usr/bin/env python3
"""Check the payload-offset fix on four existing inputs; preserve the full old run."""
import difflib
import fcntl
import json
from pathlib import Path
import shutil
import signal
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE))
from common import ROOT, now, sha, save_json
from run import run_case, environment, HOSTS

CASES = ['b1_input_100_100_other11', 'b1_input_100_100_other12',
         'reference_01_symmetric', 'reference_18_explosion_pow2']


def main():
    if (HERE/'results.json').exists():
        raise FileExistsError('Regression results already exist; do not overwrite')
    original = json.loads((BASE/'prepared/manifest.json').read_text())
    specs = {c['case_id']:c for c in original['cases']}
    snapshot = HERE/'snapshot'; snapshot.mkdir()
    for name in ['run.py','common.py','report.py']:
        shutil.copy2(BASE/name,snapshot/name)
    binary = snapshot/'semi_join_csv_bench'
    shutil.copy2(BASE/'bin/semi_join_csv_bench',binary)
    source = ROOT/'aby3-Feddb-Core/feddb.cpp'
    shutil.copy2(source,snapshot/'feddb.cpp')
    old_source = BASE/'prepared/snapshot/source/aby3-Feddb-Core/feddb.cpp'
    (HERE/'change.patch').write_text(''.join(difflib.unified_diff(
        old_source.read_text().splitlines(True),source.read_text().splitlines(True),
        fromfile='before/aby3-Feddb-Core/feddb.cpp',tofile='after/aby3-Feddb-Core/feddb.cpp')))
    cases = []
    for name in CASES:
        row = dict(specs[name],status='pending',verified=0)
        target = HERE/'inputs'/name; target.mkdir(parents=True)
        for filename,digest in row['files_sha256'].items():
            src = BASE/'prepared/inputs'/name/filename
            if sha(src) != digest:
                raise ValueError('Original input changed: '+str(src))
            shutil.copy2(src,target/filename)
        cases.append(row)
    state = dict(status='running',started_at=now(),warmup=0,repeat=1,cases=cases,
                 original_manifest_sha256=sha(BASE/'prepared/manifest.json'),
                 source_sha256=sha(source),original_source_sha256=sha(old_source),
                 binary_sha256=sha(binary),snapshot_sha256={p.name:sha(p) for p in snapshot.iterdir()},
                 scope='Four targeted correctness regressions, separate from the old 104-call timings')
    save_json(HERE/'results.json',state)
    with open('/tmp/feddb-q0-schema-mpc.lock','a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        state['environment']={host:environment(host,HERE) for host in HOSTS}
        for row in cases:
            row.update(status='running',started_at=now())
            save_json(HERE/'results.json',state)
            run_case(HERE,HERE/'runs'/row['case_id'],row,str(binary),120)
            row['finished_at']=now()
            save_json(HERE/'results.json',state)
            print(row['case_id'],row['status'],row.get('note',''),flush=True)
            if row.get('cleanup_errors'):
                raise RuntimeError('Party cleanup could not be confirmed')
    state.update(status='complete',finished_at=now())
    save_json(HERE/'results.json',state)
    lines = ['# Semi-join payload 列偏移修复回归', '',
             '仅验证修复：各点单次调用，三方完整行多重集校验。原 104 次计时和冻结二进制不改写。', '',
             '| 测试点 | other 左/右 | L | R | semi_M | 状态 |',
             '| --- | --- | --- | --- | --- | --- |']
    for row in cases:
        lines.append('| '+' | '.join(map(str,[row['case_id'],row['variant'][0]+'/'+row['variant'][1],
                    row['L'],row['R'],row['semi_M'],row['status']]))+' |')
    lines += ['', '覆盖等宽对照、右表多一列、未匹配行归零、重复左键和 key=0。', '',
              '源码改动：[change.patch](change.patch)；逐点证据：[results.json](results.json) 和 `runs/`。', '']
    (HERE/'results.md').write_text('\n'.join(lines))
    if not all(c['verified']==1 for c in cases):
        raise AssertionError('A focused regression did not pass; see results.json')


if __name__ == '__main__':
    signal.signal(signal.SIGTERM,lambda signum,frame:(_ for _ in ()).throw(KeyboardInterrupt()))
    main()
