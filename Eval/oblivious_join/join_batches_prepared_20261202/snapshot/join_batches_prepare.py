#!/usr/bin/env python3
"""Prepare fixed-L/R/M first-batch width comparison plus the approved q0 batch."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys

from q0_schema_prepare import WORK_DIR, ROOT, BIN_DIR, sha, now, save_json, write_csv, rows_csv, source_hashes, summarize_keys


def freeze(out,record):
    snap=out/'snapshot';snap.mkdir()
    shutil.copy2(record['binary'],snap/'q0_schema_bench')
    shutil.copy2(BIN_DIR/'baseline_export',snap/'baseline_export')
    for relative in record['source_sha256']:
        dest=snap/'source'/relative;dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(ROOT/relative,dest)
    for name in ['q0_schema_prepare.py','q0_schema_run.py','paths.py','join_batches_report.py',
                 'join_batches_prepare.py','q0_schema_start_tmux.sh']:
        shutil.copy2(WORK_DIR/name,snap/name)
    save_json(snap/'build.json',record)
    shutil.copy2(WORK_DIR/'q0_schema_build.log',snap/'build.log')
    return snap


def prepare(out,q0_source,paired=True):
    out=out.resolve();q0_source=q0_source.resolve()
    if out.exists():raise FileExistsError('Choose a fresh prepared directory')
    record=json.loads((WORK_DIR/'q0_schema_build.json').read_text())
    if record['source_sha256']!=source_hashes() or sha(record['binary'])!=record['binary_sha256']:
        raise ValueError('Build/source changed: rebuild first')
    q0=json.loads((q0_source/'manifest.json').read_text())
    baseline=WORK_DIR/'oblivious_join_results'
    with (baseline/'timing.csv').open() as stream:
        old={r['case_id']:dict(r) for r in csv.DictReader(stream)}
    for row in old.values():row['elapsed_ms']=float(row['elapsed_ms'])
    with (baseline/'cases.csv').open() as stream:
        configs=sorted(csv.DictReader(stream),key=lambda r:int(r['seed']))
    if len(configs)!=41 or len(old)!=41 or len(q0['cases'])!=22:raise ValueError('Unexpected batch sizes')
    out.mkdir(parents=True)
    snapshot=freeze(out,record)
    shutil.copy2(q0_source/'snapshot/generate_data.py',snapshot/'generate_data.py')
    shutil.copy2(baseline/'cases.csv',snapshot/'baseline_cases.csv')
    shutil.copy2(baseline/'timing.csv',snapshot/'baseline_old_timing.csv')
    manifest=dict(format='join_batches_v1',created_at=now(),status='prepared_only',
        warmup=0,repeat=1,python=sys.version,platform=platform.platform(),
        binary=str(snapshot/'q0_schema_bench'),binary_sha256=record['binary_sha256'],
        old_baseline=old,baseline_cases_sha256=sha(baseline/'cases.csv'),
        paired_control=paired,fitting=False,excluded_public_only_count=11,cases=[])
    generated=out/'baseline_generated';generated.mkdir()
    for config in configs:(generated/config['case_id']).mkdir()
    with (out/'baseline_generation.log').open('w') as log:
        subprocess.run([str(snapshot/'baseline_export'),str(baseline/'cases.csv'),str(generated)],
                       stdout=log,stderr=subprocess.STDOUT,check=True)
    for index,c in enumerate(configs):
        name=c['case_id'];source=generated/name
        nl,nr,domain,matches,seed=(int(c[k]) for k in ['n1','n2','domain','match_keys','seed'])
        left=list(rows_csv(source/'customer.csv',2))
        right11=list(rows_csv(source/'orders_11.csv',2))
        right12=list(rows_csv(source/'orders_12.csv',3))
        if len(left)!=nl or len(right11)!=nr or [r[:2] for r in right12]!=right11:
            raise ValueError('Width change altered original input columns')
        if [r[1] for r in left]!=list(range(1,nl+1)) or [r[1] for r in right11]!=list(range(1,nr+1)):
            raise ValueError('Original row-ID payload changed')
        lc=Counter(r[0] for r in left);rc=Counter(r[0] for r in right11)
        summary=summarize_keys(lc,rc)
        if summary['actual_M']!=int(old[name]['output_rows']) or summary['nonpow2_left_keys']:
            raise ValueError('Baseline L/R/M or power-of-two policy changed')
        # Alternate which width goes first, reducing a systematic execution-order bias.
        variants=(['11','12'] if index%2==0 else ['12','11']) if paired else ['12']
        for variant in variants:
            case_id=f'b1_{name}_other{variant}'
            folder=out/'inputs'/case_id;folder.mkdir(parents=True)
            shutil.copy2(source/'customer.csv',folder/'customer.csv')
            shutil.copy2(source/f'orders_{variant}.csv',folder/'orders.csv')
            right_cols=2 if variant=='11' else 3
            row=dict(batch='first',base_case_id=name,variant=variant,case_id=case_id,status='ready',
                L=nl,R=nr,actual_M=summary['actual_M'],historical_M=int(old[name]['output_rows']),
                key_cols=1,left_cols=2,right_cols=right_cols,left_other_cols=1,right_other_cols=right_cols-1,
                seed=seed,domain=domain,match_keys=matches,nonpow2_left_keys=0,
                original_columns_sha256={'left':sha(source/'customer.csv'),'right':sha(source/'orders_11.csv')},
                extra_payload='1 + independent mt19937_64(seed XOR 0x9e3779b97f4a7c15) % 5' if variant=='12' else None)
            (folder/'metadata.txt').write_text(f'{nl} {nr} 2 {right_cols} {summary["actual_M"]} 0\n')
            row['files_sha256']={f:sha(folder/f) for f in ['customer.csv','orders.csv','metadata.txt']}
            manifest['cases'].append(row)
    # Generated projection files are preparation intermediates, not extra test runs.
    shutil.rmtree(generated)
    for original in q0['cases']:
        row=dict(original,batch='second',base_case_id=original['case_id'],variant='12')
        if row['status']!='missing_schema':
            source=q0_source/'inputs'/row['case_id'];folder=out/'inputs'/row['case_id']
            folder.mkdir(parents=True)
            for name,digest in row['files_sha256'].items():
                if sha(source/name)!=digest:raise ValueError('Previously approved q0 input changed')
                shutil.copy2(source/name,folder/name)
            for name in ['schema.txt']:
                text=(folder/name).read_text().replace(str(source),str(folder))
                (folder/name).write_text(text)
            if (source/'generation.log').exists():shutil.copy2(source/'generation.log',folder/'generation.log')
            row['files_sha256']={name:sha(folder/name) for name in row['files_sha256']}
            row['input_generation']='original generate_data.py seed=42; reused verified byte-identical CSV from approved preparation'
        manifest['cases'].append(row)
    manifest['case_count']=len(manifest['cases'])
    manifest['coverage']=dict(Counter(r['status'] for r in manifest['cases']))
    manifest['snapshot_sha256']={str(p.relative_to(snapshot)):sha(p) for p in sorted(snapshot.rglob('*')) if p.is_file()}
    save_json(out/'manifest.json',manifest)
    write_csv(out/'cases.csv',manifest['cases'],['batch','base_case_id','variant','case_id','status','L','R','actual_M',
              'historical_M','left_other_cols','right_other_cols','nonpow2_left_keys'])
    print(json.dumps(manifest['coverage'])+'; no model fitting',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--outdir',type=Path,required=True)
    p.add_argument('--q0-source',type=Path,required=True)
    p.add_argument('--without-paired-control',action='store_true')
    args=p.parse_args()
    prepare(args.outdir,args.q0_source,not args.without_paired_control)
