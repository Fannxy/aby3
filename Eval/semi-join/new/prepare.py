#!/usr/bin/env python3
"""Build a standalone harness and copy the exact previously measured join CSVs."""
import argparse
from collections import Counter
import json
from pathlib import Path
import shutil
import subprocess
import sys

from common import WORK, ROOT, now, sha, save_json, write_csv, rows_csv

JOIN = ROOT/'Eval/oblivious_join'
BUILD = ROOT/'out/build/linux'


def source_paths():
    paths = [ROOT/'CMakeLists.txt', WORK.parent/'CMakeLists.txt', WORK/'CMakeLists.txt', WORK/'semi_join_bench.cpp']
    for directory in ['aby3','aby3-Feddb-Core','aby3-GORAM-Core','aby3-RTR','aby3-ML']:
        paths += [p for p in (ROOT/directory).rglob('*') if p.is_file() and
                  (p.suffix in ('.cpp','.h','.hpp','.c','.cc','.cmake') or p.name == 'CMakeLists.txt')]
    return sorted(set(paths))


def build():
    before = {str(p.relative_to(ROOT)):sha(p) for p in source_paths()}
    log = WORK/'build.log'
    with log.open('w') as stream:
        for command in [['cmake','-S',str(ROOT),'-B',str(BUILD),'-DCMAKE_BUILD_TYPE=Release'],
                        ['cmake','--build',str(BUILD),'--target','semi_join_csv_bench','-j2']]:
            subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)
    if before != {str(p.relative_to(ROOT)):sha(p) for p in source_paths()}:
        raise ValueError('Sources changed during compilation')
    target = BUILD/'Eval/semi-join/new/CMakeFiles/semi_join_csv_bench.dir'
    binary = WORK/'bin/semi_join_csv_bench'
    record = dict(built_at=now(),binary=str(binary),binary_sha256=sha(binary),source_sha256=before,
                  flags=(target/'flags.make').read_text(),link_command=(target/'link.txt').read_text(),
                  cmake_cache_sha256=sha(BUILD/'CMakeCache.txt'),build_log_sha256=sha(log),
                  compiler=subprocess.check_output(['/usr/bin/c++','--version'],text=True))
    save_json(WORK/'build.json',record)
    print('Built standalone semi_join_csv_bench',flush=True)


def prepare(outdir):
    prepared = outdir.resolve()
    if prepared.exists():
        raise FileExistsError('Prepared inputs already exist; do not overwrite a measured run')
    build_record = json.loads((WORK/'build.json').read_text())
    if build_record['source_sha256'] != {str(p.relative_to(ROOT)):sha(p) for p in source_paths()}:
        raise ValueError('Sources changed since build')
    if sha(build_record['binary']) != build_record['binary_sha256']:
        raise ValueError('Binary changed since build')
    sources = [JOIN/'join_batches_results_20261202/status.json',
               JOIN/'expansion_18_22_20261202/results/status.json']
    prepared.mkdir()
    snapshot = prepared/'snapshot'; snapshot.mkdir()
    for name in ['common.py','prepare.py','run.py','report.py','run_tmux.sh','README.md','build.json','build.log']:
        shutil.copy2(WORK/name,snapshot/name)
    shutil.copy2(build_record['binary'],snapshot/'semi_join_csv_bench')
    for relative in build_record['source_sha256']:
        dest = snapshot/'source'/relative; dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(ROOT/relative,dest)
    cases, excluded, provenance = [], [], []
    for source in sources:
        state = json.loads(source.read_text())
        if state['status'] != 'complete':
            raise ValueError('Original join batch is not complete: '+str(source))
        origin = Path(state['prepared'])
        original = json.loads((origin/'manifest.json').read_text())
        specs = {c['case_id']:c for c in original['cases']}
        provenance.append(dict(status_path=str(source),status_sha256=sha(source),
                               prepared=str(origin),manifest_sha256=sha(origin/'manifest.json')))
        for old in state['cases']:
            if old.get('elapsed_ms') is None:
                excluded.append(dict(case_id=old['case_id'],status=old['status'],source=str(source)))
                continue
            spec = specs[old['case_id']]
            folder = prepared/'inputs'/old['case_id']; folder.mkdir(parents=True)
            for name in ['customer.csv','orders.csv']:
                src = origin/'inputs'/old['case_id']/name
                if sha(src) != spec['files_sha256'][name]:
                    raise ValueError('Measured join input changed: '+str(src))
                shutil.copy2(src,folder/name)
            left = list(rows_csv(folder/'customer.csv',old['left_cols']))
            right = list(rows_csv(folder/'orders.csv',old['right_cols']))
            if (len(left),len(right)) != (old['L'],old['R']):
                raise ValueError('CSV shape changed')
            lc, rc = Counter(r[0] for r in left), Counter(r[0] for r in right)
            join_m = sum(n*rc[k] for k,n in lc.items())
            semi_m = sum(n for k,n in lc.items() if k in rc)
            if join_m != old['actual_M']:
                raise ValueError('Original join M does not match input CSVs')
            row = {k:old[k] for k in ['case_id','base_case_id','batch','variant','L','R',
                                      'left_cols','right_cols','left_other_cols','right_other_cols']}
            row.update(key_cols=1,join_M=join_m,semi_M=semi_m,physical_output_rows=old['L'],
                       status='ready',source_prepared=str(origin),source_join_status=old['status'],
                       source_join_s=old['elapsed_ms']/1000,
                       input_policy='byte-identical CSV copy from completed oblivious join measurement',
                       matched_all_zero_left_rows=sum(not any(r) for r in left if r[0] in rc))
            (folder/'metadata.txt').write_text(f'{row["L"]} {row["R"]} {row["left_cols"]} {row["right_cols"]} {semi_m} {join_m}\n')
            row['files_sha256'] = {p.name:sha(p) for p in folder.iterdir()}
            cases.append(row)
    if len(cases) != 104 or len({c['case_id'] for c in cases}) != 104:
        raise ValueError('Expected 82 paired first-batch measurements and 22 second-batch measurements')
    previous = json.loads((WORK/'prepared/manifest.json').read_text())
    previous_cases = {c['case_id']:c for c in previous['cases']}
    for row in cases:
        old = previous_cases[row['case_id']]
        if any(row[k] != old[k] for k in ['L','R','join_M','semi_M','left_cols','right_cols','files_sha256']):
            raise ValueError('Input differs from the previous semi-join run: '+row['case_id'])
    manifest = dict(format='semi_join_csv_v2',created_at=now(),python=sys.version,
                    warmup=0,repeat=1,case_count=len(cases),cases=cases,excluded=excluded,
                    sources=provenance,binary=str(snapshot/'semi_join_csv_bench'),
                    binary_sha256=build_record['binary_sha256'],fitting=False,
                    previous_prepared=str(WORK/'prepared'),
                    previous_manifest_sha256=sha(WORK/'prepared/manifest.json'),
                    timing=dict(clock='std::chrono::steady_clock',aggregation='maximum of three roles for each metric',
                                semi_join='one complete call, after input sharing and barrier',
                                augment_table='one nested call within the same semi_join call, including existing internal timing log I/O',
                                warmup=0,repeat=1,additional_augment_calls=0),
                    snapshot_sha256={str(p.relative_to(snapshot)):sha(p) for p in snapshot.rglob('*') if p.is_file()})
    save_json(prepared/'manifest.json',manifest)
    write_csv(prepared/'cases.csv',cases,['batch','case_id','variant','L','R','join_M','semi_M','physical_output_rows','source_join_s','source_join_status'])
    print(f'Prepared {len(cases)} single-call measurements; original skipped/missing points replaced by measured pow2 supplements.',flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command',choices=['build','prepare'])
    parser.add_argument('--outdir',type=Path,default=WORK/'prepared_augment_20261202')
    args = parser.parse_args()
    build() if args.command == 'build' else prepare(args.outdir)
