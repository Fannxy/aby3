#!/usr/bin/env python3
"""Build / prepare q0 inputs without starting MPC or tmux."""
import argparse
import ast
from collections import Counter
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time
from datetime import datetime
from zoneinfo import ZoneInfo

from paths import ROOT, WORK_DIR, BIN_DIR

PLANTEST = ROOT.parents[2]
SCHEMAS = PLANTEST / 'benchmarks/tpch_test/data_gen_schema'
GENERATOR = PLANTEST / 'src/datagen/generate_data.py'
BUILD = ROOT / 'out/build/linux'
HISTORY = Path('/root/.cursor-server.bak.1786974992/data/User/History')
MAPPING = {
    1: SCHEMAS/'q0_2_1.txt', 2: SCHEMAS/'q0_32_1.txt',
    3: SCHEMAS/'q0_1024.txt', 4: SCHEMAS/'q0_2048.txt',
    5: SCHEMAS/'q0_4096.txt', 6: SCHEMAS/'q0_8192.txt',
    7: SCHEMAS/'q0_16384.txt', 8: SCHEMAS/'q0_32768.txt',
    9: SCHEMAS/'q0_65536.txt', 10: SCHEMAS/'q0_131072.txt',
    11: SCHEMAS/'q0_262144.txt', 12: SCHEMAS/'q0_524288.txt',
    13: HISTORY/'4675fc2f/T3Pi.txt', 14: SCHEMAS/'q0_32.txt',
    15: SCHEMAS/'q0_32_2_1.txt', 16: SCHEMAS/'q0_1024_16384.txt',
    17: HISTORY/'-3fb8a181/tOjI.txt', 18: None,
    19: SCHEMAS/'q0_1024_20100.txt', 20: SCHEMAS/'q0_1024_33562.txt',
    21: SCHEMAS/'q0_2048_8281.txt', 22: SCHEMAS/'q0_2048_81979.txt',
}


def now():
    return datetime.now(ZoneInfo('Asia/Shanghai')).isoformat()


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def save_json(path, value):
    path = Path(path)
    temp = path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)+'\n')
    temp.replace(path)


def write_csv(path, rows, fields):
    with Path(path).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction='ignore', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def source_files():
    paths = [ROOT/'CMakeLists.txt', WORK_DIR/'CMakeLists.txt', WORK_DIR/'q0_schema_bench.cpp', WORK_DIR/'baseline_export.cpp']
    for folder in ['aby3', 'aby3-Feddb-Core', 'aby3-GORAM-Core', 'aby3-RTR', 'aby3-ML']:
        paths += [p for p in (ROOT/folder).rglob('*')
                  if p.is_file() and (p.suffix in ('.cpp', '.h', '.hpp', '.c', '.cc', '.cmake')
                                     or p.name=='CMakeLists.txt')]
    return sorted(set(paths))


def source_hashes():
    return {str(p.relative_to(ROOT)): sha(p) for p in source_files()}


def build():
    before = source_hashes()
    log = WORK_DIR/'q0_schema_build.log'
    with log.open('w') as stream:
        for cmd in [
            ['cmake', '-S', str(ROOT), '-B', str(BUILD), '-DCMAKE_BUILD_TYPE=Release'],
            ['cmake', '--build', str(BUILD), '--target', 'q0_schema_bench', 'baseline_export', '-j2'],
        ]:
            subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT, check=True)
    if before != source_hashes():
        raise RuntimeError('Sources changed during build; rebuild before preparing')
    flags = BUILD/'Eval/oblivious_join/CMakeFiles/q0_schema_bench.dir/flags.make'
    record = dict(built_at=now(), binary=str(BIN_DIR/'q0_schema_bench'),
                  binary_sha256=sha(BIN_DIR/'q0_schema_bench'), source_sha256=before,
                  build_flags=flags.read_text(), build_log_sha256=sha(log),
                  cmake_cache_sha256=sha(BUILD/'CMakeCache.txt'),
                  git_commit=subprocess.check_output(['git','-C',str(ROOT),'rev-parse','HEAD'],text=True).strip())
    save_json(WORK_DIR/'q0_schema_build.json', record)
    print('Built q0_schema_bench; no MPC was started.', flush=True)


def read_reference(source):
    tree = ast.parse(source.read_text())
    value = None
    for node in tree.body:
        if isinstance(node, ast.AnnAssign) and isinstance(node.target,ast.Name) and node.target.id=='GROUP_BENCHMARKS':
            value=node.value
        if isinstance(node, ast.Assign) and any(isinstance(t,ast.Name) and t.id=='GROUP_BENCHMARKS'
                                               for t in node.targets):
            value = node.value
    if not isinstance(value, ast.Dict):
        raise ValueError('Cannot locate GROUP_BENCHMARKS literal')
    group = next(v for k,v in zip(value.keys,value.values) if ast.literal_eval(k)=='group4')
    selected, excluded = [], []
    for index, node in enumerate(group.elts,1):
        l,r,m,public,hybrid,oblivious,scenario = ast.literal_eval(node)
        row = dict(case_id=f'reference_{index:02d}_{scenario}', reference_index=index,
                   historical_L=l, historical_R=r, historical_M=m, scenario=scenario,
                   source_line=node.lineno)
        if oblivious is None:
            row['reason']='historical oblivious time is None (public-only)'
            excluded.append(row)
        else:
            selected.append(row)
    if len(selected)!=22 or len(excluded)!=11:
        raise ValueError('Reference selection changed; review mapping before proceeding')
    return selected, excluded


def load_generator(path):
    spec = importlib.util.spec_from_file_location('frozen_q0_generator', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def rows_csv(path, cols):
    with Path(path).open(newline='') as stream:
        for number, row in enumerate(csv.reader(stream),1):
            if len(row)!=cols:
                raise ValueError(f'{path}:{number}: expected {cols} columns')
            values = tuple(map(int,row))
            if any(not -(1<<63)<=v<(1<<63) for v in values):
                raise ValueError('Value outside signed int64')
            yield values


def inspect_input(path, spec):
    _, n, width, configs = spec
    frequencies = Counter()
    unique_sets = {c:set() for c,config in enumerate(configs) if config[2]}
    count = 0
    for row in rows_csv(path,width):
        for c,v in enumerate(row):
            low,high,unique=configs[c]
            if not low<=v<=high:
                raise ValueError('Generated value outside schema range')
            if unique:
                if v in unique_sets[c]: raise ValueError('Duplicate in unique column')
                unique_sets[c].add(v)
        frequencies[row[0]]+=1
        count+=1
    if count!=n: raise ValueError('Generated row count differs from schema')
    return frequencies


def summarize_keys(left, right):
    common = left.keys() & right.keys()
    bad = {k:left[k] for k in common if left[k] & (left[k]-1)}
    return dict(actual_M=sum(left[k]*right[k] for k in common),
                matching_keys=len(common), nonpow2_left_keys=len(bad),
                matching_left_frequency_histogram=dict(sorted(Counter(left[k] for k in common).items())),
                invalid_left_frequency_histogram=dict(sorted(Counter(bad.values()).items())))


def prepare(out, source):
    out = out.resolve()
    if out.exists(): raise FileExistsError('Choose a fresh prepared directory')
    record = json.loads((WORK_DIR/'q0_schema_build.json').read_text())
    if record['source_sha256']!=source_hashes() or record['binary_sha256']!=sha(record['binary']):
        raise RuntimeError('Build provenance does not match current sources/binary; run build first')
    selected, excluded = read_reference(source)
    out.mkdir(parents=True)
    frozen = out/'snapshot'; frozen.mkdir()
    shutil.copy2(GENERATOR, frozen/'generate_data.py')
    shutil.copy2(source, frozen/'join_time_models.py')
    shutil.copy2(record['binary'], frozen/'q0_schema_bench')
    for relative in record['source_sha256']:
        dest=frozen/'source'/relative; dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(ROOT/relative,dest)
    for name in ['q0_schema_prepare.py','q0_schema_run.py','paths.py','oblivious_join_cost_model.py']:
        shutil.copy2(WORK_DIR/name, frozen/name)
    shutil.copy2(WORK_DIR/'q0_schema_build.log',frozen/'build.log')
    save_json(frozen/'build.json',record)
    generator=load_generator(frozen/'generate_data.py')
    manifest=dict(created_at=now(),status='prepared_only',seed=42,warmup=0,repeat=1,
                  source_group='group4', reference_sha256=sha(source),
                  python=sys.version, python_executable=sys.executable, platform=platform.platform(),
                  generator_sha256=sha(frozen/'generate_data.py'),
                  binary=str(frozen/'q0_schema_bench'),binary_sha256=record['binary_sha256'],
                  policy='skip non-power-of-two matched left multiplicities; never rewrite keys',
                  timing='max of 3 steady_clock join() call times; internal file writes included',
                  fit_policy='export only fully verified samples; do not combine historical synthetic runs',
                  excluded_public_only=excluded,cases=[])
    for row in selected:
        folder=out/'inputs'/row['case_id']; folder.mkdir(parents=True)
        schema=MAPPING[row['reference_index']]
        if schema is None:
            row.update(status='missing_schema',reason='Original 32x32 ->338 schema unresolved; not replaced')
            manifest['cases'].append(row)
            continue
        row.update(schema_origin=str(schema),schema_origin_kind='editor_history' if HISTORY in schema.parents else 'current_q0')
        original=folder/'schema.original.txt'; shutil.copy2(schema,original)
        row['schema_sha256']=sha(original)
        if row['schema_origin_kind']=='editor_history':
            entries=schema.parent/'entries.json'
            info=json.loads(entries.read_text())
            entry=next(e for e in info['entries'] if e['id']==schema.name)
            row['schema_history']=dict(original_resource=info['resource'],entry=entry)
        specs=generator.parse_schema(original)
        if len(specs)!=2 or [Path(s[0]).name for s in specs]!=['customer.csv','orders.csv']:
            raise ValueError('Expected customer then orders, preserving generator order')
        if [s[2] for s in specs]!=[2,3] or [s[1] for s in specs]!=[row['historical_L'],row['historical_R']]:
            raise ValueError(f'Schema shape mismatch: {schema}')
        text=original.read_text()
        for table in specs:
            text=text.replace(table[0],str(folder/Path(table[0]).name))
        runtime=folder/'schema.txt'; runtime.write_text(text)
        rewritten=generator.parse_schema(runtime)
        if [s[1:] for s in rewritten]!=[s[1:] for s in specs]:
            raise ValueError('Schema changed beyond output paths')
        started=time.monotonic()
        with (folder/'generation.log').open('w') as log:
            subprocess.run([sys.executable,str(frozen/'generate_data.py'),str(runtime),'--seed','42'],
                           check=True,stdout=log,stderr=subprocess.STDOUT)
        row['generation_s']=time.monotonic()-started
        started=time.monotonic()
        left=inspect_input(folder/'customer.csv',specs[0]); right=inspect_input(folder/'orders.csv',specs[1])
        row.update(summarize_keys(left,right))
        row.update(L=sum(left.values()),R=sum(right.values()),left_cols=2,right_cols=3,
                   left_other_cols=1,right_other_cols=2,key_cols=1,
                   historical_M_delta=row['actual_M']-row['historical_M'])
        with (folder/'key_frequencies.csv').open('w',newline='') as stream:
            writer=csv.writer(stream,lineterminator='\n'); writer.writerow(['key','left_count','right_count','output_rows'])
            for k in sorted(left.keys() | right.keys()): writer.writerow([k,left[k],right[k],left[k]*right[k]])
        row['preflight_s']=time.monotonic()-started
        row['status']='skipped_nonpow2' if row['nonpow2_left_keys'] else ('ready' if row['actual_M'] else 'skipped_zero_output')
        (folder/'metadata.txt').write_text(f"{row['L']} {row['R']} 2 3 {row['actual_M']} {row['nonpow2_left_keys']}\n")
        row['files_sha256']={name:sha(folder/name) for name in
                             ['customer.csv','orders.csv','schema.original.txt','schema.txt','metadata.txt','key_frequencies.csv']}
        manifest['cases'].append(row)
        print(f"{row['case_id']}: L={row['L']} R={row['R']} M={row['actual_M']} {row['status']}",flush=True)
    # Hash all frozen code and build metadata, not mutable run logs.
    manifest['snapshot_sha256']={str(p.relative_to(frozen)):sha(p) for p in sorted(frozen.rglob('*')) if p.is_file() and '__pycache__' not in p.parts}
    manifest['coverage']=dict(Counter(r['status'] for r in manifest['cases']))
    save_json(out/'manifest.json',manifest)
    fields=['case_id','status','L','R','actual_M','historical_M','historical_M_delta','left_other_cols','right_other_cols',
            'nonpow2_left_keys','schema_origin','schema_sha256']
    write_csv(out/'cases.csv',manifest['cases'],fields)
    write_csv(out/'excluded_public_only.csv',excluded,['case_id','historical_L','historical_R','historical_M','source_line','reason'])
    print('Prepared only (no SSH / MPC / tmux): '+json.dumps(manifest['coverage']),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest='command',required=True)
    commands.add_parser('build')
    prep=commands.add_parser('prepare')
    prep.add_argument('--outdir',type=Path,required=True)
    prep.add_argument('--reference',type=Path,default=Path('/root/join_time_models.py'))
    args=parser.parse_args()
    if args.command=='build': build()
    else: prepare(args.outdir,args.reference)


if __name__=='__main__':
    main()
