#!/usr/bin/env python3
"""Frozen, single-call native semi-join runner. No warmup, repeats, or fitting."""
import argparse
from collections import Counter
import fcntl
import json
import math
import os
from pathlib import Path
import platform
import resource
import shlex
import signal
import struct
import subprocess
import sys
import time

from common import now, sha, save_json, rows_csv
from report import write_report

SSH=['ssh','-o','BatchMode=yes','-o','ConnectTimeout=5','-o','ServerAliveInterval=10','-o','ServerAliveCountMax=3']
HOSTS=['h1','h2','h3']


def verify_prepared(folder):
    manifest=json.loads((folder/'manifest.json').read_text())
    if manifest['repeat']!=1 or manifest['warmup']!=0 or manifest['format']!='semi_join_csv_v2':
        raise ValueError('Unexpected measurement protocol')
    if platform.machine()!='x86_64' or sys.byteorder!='little' or manifest['python']!=sys.version:
        raise ValueError('Python or binary output environment changed')
    if len(manifest['cases'])!=manifest['case_count'] or len({c['case_id'] for c in manifest['cases']})!=manifest['case_count']:
        raise ValueError('Unexpected coverage')
    for name,digest in manifest['snapshot_sha256'].items():
        if sha(folder/'snapshot'/name)!=digest:raise ValueError('Frozen snapshot changed: '+name)
    for name in ['run.py','report.py','common.py']:
        if sha(Path(__file__).parent/name)!=manifest['snapshot_sha256'][name]:
            raise ValueError('Use the prepared snapshot runner: '+name)
    if sha(manifest['binary'])!=manifest['binary_sha256']:
        raise ValueError('Frozen binary changed')
    for row in manifest['cases']:
        base=folder/'inputs'/row['case_id']
        for name,digest in row['files_sha256'].items():
            if sha(base/name)!=digest:raise ValueError('Prepared input changed: '+str(base/name))
        meta=list(map(int,(base/'metadata.txt').read_text().split()))
        if meta!=[row['L'],row['R'],row['left_cols'],row['right_cols'],row['semi_M'],row['join_M']]:
            raise ValueError('Inconsistent input metadata')
    return manifest


def expected_multiset(input_folder,row):
    right_keys={r[0] for r in rows_csv(input_folder/'orders.csv',row['right_cols'])}
    expected=Counter()
    matched=0
    zero=(0,)*row['left_cols']
    for values in rows_csv(input_folder/'customer.csv',row['left_cols']):
        keep=values[0] in right_keys
        expected[values if keep else zero]+=1
        matched+=keep
    if sum(expected.values())!=row['L'] or matched!=row['semi_M']:
        raise ValueError('Plaintext semi-join cardinality differs from manifest')
    return expected


def describe_difference(expected,actual,width):
    if sum(expected.values())!=sum(actual.values()):
        return '输出行数不符'
    missing=expected-actual
    n=sum(missing.values())
    if not n:return ''
    if width==2:
        zero_payload=Counter()
        for values,count in expected.items():zero_payload[(values[0],0)]+=count
        if actual==zero_payload:
            return f'行数正确；{n} 行不符：左侧 address/payload 被置零'
    changed=[]
    for col in range(width):
        a,b=Counter(),Counter()
        for values,count in expected.items():a[values[col]]+=count
        for values,count in actual.items():b[values[col]]+=count
        if a!=b:changed.append(['key','address/payload'][col] if col<2 else f'列{col}')
    if changed:return f'行数正确；{n} 行不符：'+ '、'.join(changed)+' 列值或重复次数错误'
    return f'行数正确；{n} 行的字段配对或重复次数不符'


def validate_outputs(input_folder,run_folder,row):
    started=time.monotonic()
    width=row['left_cols'];bytes_per_row=width*8
    expected=expected_multiset(input_folder,row)
    checks=[]
    cached={}
    for role in range(3):
        path=run_folder/f'role{role}'/'actual.i64'
        if path.stat().st_size!=bytes_per_row*row['L']:
            checks.append(dict(role=role,passed=False,note='输出文件大小不符（行数或列数错误）'));continue
        digest=sha(path)
        if digest in cached:
            checks.append(dict(cached[digest],role=role));continue
        actual=Counter()
        with path.open('rb') as stream:
            for block in iter(lambda:stream.read(bytes_per_row*8192),b''):
                actual.update(struct.iter_unpack('<'+'q'*width,block))
        ok=actual==expected
        missing,extra=expected-actual,actual-expected
        check=dict(role=role,passed=ok,rows=sum(actual.values()),sha256=digest,
                   mismatching_rows=sum(missing.values()),note=describe_difference(expected,actual,width),
                   missing_rows_sample=[dict(row=r,count=n) for r,n in list(missing.items())[:20]],
                   extra_rows_sample=[dict(row=r,count=n) for r,n in list(extra.items())[:20]])
        checks.append(check);cached[digest]=check
    notes=list(dict.fromkeys(c['note'] for c in checks if c.get('note')))
    report=dict(passed=all(c['passed'] for c in checks),checks=checks,note='；'.join(notes),
                validation_s=time.monotonic()-started,
                method='Exact left semi-join multiset, including duplicate left rows and unmatched zero rows, on all three roles')
    save_json(run_folder/'validation.json',report)
    return report


def party(args):
    """Remote launcher, owns exactly one process group and retains child RSS."""
    work=args.work.resolve();os.chdir(work)
    (work/'launcher.pid').write_text(str(os.getpid()))
    (work/'limits.txt').write_text(Path('/proc/self/limits').read_text())
    command=[str(args.binary),
             '-role',str(args.role),'-metadata',str(args.input/'metadata.txt'),
             '-left',str(args.input/'customer.csv'),'-right',str(args.input/'orders.csv')]
    started=time.monotonic()
    process=subprocess.Popen(command,start_new_session=True)
    rc=3
    try:
        rc=process.wait(timeout=args.timeout)
    except subprocess.TimeoutExpired:
        print('[ERROR] Per-case timeout',flush=True);rc=124
    except KeyboardInterrupt:
        print('[ERROR] Party interrupted',flush=True);rc=130
    finally:
        if process.poll() is None:
            try:os.killpg(process.pid,signal.SIGTERM)
            except ProcessLookupError:pass
            try: process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                os.killpg(process.pid,signal.SIGKILL);process.wait(timeout=5)
        # Clean any descendants before allowing the controller to start another case.
        try:os.killpg(process.pid,signal.SIGKILL)
        except ProcessLookupError:pass
        usage=resource.getrusage(resource.RUSAGE_CHILDREN)
        save_json(work/'launcher_result.json',dict(returncode=rc,finished_at=now(),
                  wall_s=time.monotonic()-started,max_rss_kib=usage.ru_maxrss,
                  user_cpu_s=usage.ru_utime,system_cpu_s=usage.ru_stime))
    return rc if rc>=0 else 128-rc


def stop_party(host,work):
    pidfile=work/'launcher.pid'
    deadline=time.monotonic()+5
    while not pidfile.exists() and time.monotonic()<deadline:time.sleep(.1)
    if not pidfile.exists():raise RuntimeError('No remote launcher PID; cleanup unconfirmed: '+str(work))
    pid=int(pidfile.read_text())
    # Check the unique work path before signalling, to avoid a reused PID.
    script=('import os,signal,pathlib; p='+str(pid)+'; '
            'f=pathlib.Path("/proc")/str(p)/"cmdline"; '
            'data=f.read_bytes().split(bytes([0])) if f.exists() else []; '
            'os.kill(p,signal.SIGTERM) if '+repr(str(work).encode())+' in data else None')
    subprocess.run(SSH+[host,shlex.join([sys.executable,'-c',script])],timeout=15,check=True,
                   stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)


def run_case(prepared,folder,row,binary,timeout):
    folder.mkdir(parents=True)
    processes=[];logs=[]
    interrupted=False
    try:
        for role,host in enumerate(HOSTS):
            work=folder/f'role{role}';work.mkdir()
            args=[sys.executable,str(prepared/'snapshot/run.py'),'party',
                  '--work',str(work),'--input',str(prepared/'inputs'/row['case_id']),
                  '--binary',binary,'--role',str(role),'--timeout',str(timeout)]
            log=(folder/f'role{role}.log').open('w');logs.append(log)
            processes.append(subprocess.Popen(SSH+[host,shlex.join(args)],stdout=log,stderr=subprocess.STDOUT))
        deadline=time.monotonic()+timeout+45
        while True:
            codes=[p.poll() for p in processes]
            if all(c is not None for c in codes) or any(c not in (None,0) for c in codes):break
            if time.monotonic()>deadline:row['timeout']=True;break
            time.sleep(.5)
    except BaseException:
        interrupted=True
        raise
    finally:
        cleanup_errors=[]
        for role,p in enumerate(processes):
            if p.poll() is None:
                try: stop_party(HOSTS[role],folder/f'role{role}')
                except Exception as e:cleanup_errors.append(str(e))
                try:p.wait(timeout=12)
                except subprocess.TimeoutExpired:
                    p.terminate()
                    try:p.wait(timeout=3)
                    except subprocess.TimeoutExpired:p.kill();p.wait()
        for log in logs:log.close()
        row['exit_codes']=[p.poll() for p in processes]
        row['cleanup_errors']=cleanup_errors
        if interrupted:row['status']='interrupted'
    metrics=[]
    for role in range(3):
        path=folder/f'role{role}'/'metrics.json'
        if path.exists():
            metric=json.loads(path.read_text());metrics.append(metric)
            row[f'role{role}_ms']=metric.get('semi_join_ms')
            row[f'role{role}_augment_ms']=metric.get('augment_table_ms')
    row['party_metrics']=metrics
    times=[row.get(f'role{i}_ms') for i in range(3)]
    if all(isinstance(t,(int,float)) and math.isfinite(t) and t>=0 for t in times):
        row['elapsed_ms']=max(times)
    augment_times=[row.get(f'role{i}_augment_ms') for i in range(3)]
    if all(isinstance(t,(int,float)) and math.isfinite(t) and t>=0 for t in augment_times):
        row['augment_ms']=max(augment_times)
    if row.get('timeout') or 124 in row['exit_codes']:
        row.update(status='failed_execution',note='调用超时；仅保留已取得的完整三方计时');return
    if row['exit_codes']!=[0,0,0] or len(metrics)!=3:
        row.update(status='failed_execution',note='进程退出或计时记录不完整；见三方日志');return
    for role,metric in enumerate(metrics):
        augment_ms=metric.get('augment_table_ms')
        if (not isinstance(augment_ms,(int,float)) or not math.isfinite(augment_ms)
                or augment_ms<=0 or augment_ms>metric['semi_join_ms']+0.001):
            row.update(status='failed_execution',note='augment_table 子计时缺失或超出 semi_join 总时间');return
        if (metric['role']!=role or metric['L']!=row['L'] or metric['R']!=row['R']
                or metric['expected_semi_M']!=row['semi_M'] or metric['join_M']!=row['join_M']
                or metric['observed_rows']!=row['L'] or metric['output_cols']!=row['left_cols']
                or not metric['revealed'] or not math.isfinite(metric['semi_join_ms']) or metric['semi_join_ms']<=0):
            row.update(status='failed_validation',note='输出形状或测量元数据不符');return
    row['observed_rows']=metrics[0]['observed_rows']
    row['observed_nonzero_rows']=metrics[0]['observed_nonzero_rows']
    check=validate_outputs(prepared/'inputs'/row['case_id'],folder,row)
    row['validation_s']=check['validation_s']
    row['verified']=int(check['passed'])
    row['status']='passed' if check['passed'] else 'failed_validation'
    row['note']=check['note']


def environment(host,prepared):
    script='\n'.join([
        'import json,platform,pathlib,subprocess,resource',
        'def read(p):',
        '    q=pathlib.Path(p); return q.read_text() if q.exists() else None',
        'def capture(cmd):',
        '    r=subprocess.run(cmd,capture_output=True,text=True); return dict(code=r.returncode,stdout=r.stdout,stderr=r.stderr)',
        'print(json.dumps(dict(platform=platform.platform(),limits=read("/proc/self/limits"),',
        '  cgroup=read("/proc/self/cgroup"),memory_max=read("/sys/fs/cgroup/memory.max"),cpu_max=read("/sys/fs/cgroup/cpu.max"),',
        '  network=[capture(["ip","-brief","addr"]),capture(["tc","qdisc","show"]),',
        f'           capture(["tc","class","show","dev",{host!r}+"-eth0"])],',
        '  sockets=capture(["ss","-ltnp"]),',
        '  join_ports=capture(["ss","-H","-ltn","sport = :1213 or sport = :1214 or sport = :1215"]),',
        f'  snapshot_visible=pathlib.Path({str(prepared)!r}).is_dir())))',
    ])
    result=subprocess.run(SSH+[host,shlex.join([sys.executable,'-c',script])],
                          capture_output=True,text=True,timeout=20,check=True)
    value=json.loads(result.stdout)
    if not value['snapshot_visible']:raise ValueError('Prepared shared directory not visible on '+host)
    if value['join_ports']['code']!=0:raise ValueError('Cannot inspect join ports on '+host)
    if value['join_ports']['stdout'].strip():raise ValueError('Join ports already occupied on '+host)
    return value


def execute(args):
    prepared=args.prepared.resolve(strict=True)
    manifest=verify_prepared(prepared)
    print(f"Verified {manifest['case_count']} inputs; warmup=0 repeat=1",flush=True)
    if not args.execute:
        print('Inputs and frozen sources checked; no MPC started.');return 0
    if args.outdir is None:raise ValueError('--outdir is required with --execute')
    out=args.outdir.resolve()
    if out.exists():raise FileExistsError('Use a fresh output directory')
    out.mkdir(parents=True)
    state=dict(started_at=now(),status='waiting_for_lock',prepared=str(prepared),
               manifest_sha256=sha(prepared/'manifest.json'),timeout_seconds=args.timeout,
               operator='semi_join',warmup=0,repeat=1,per_party_added_memory_limit=None,cases=manifest['cases'])
    state['timing']=manifest['timing']
    state['historical_results']='../results_before_augment/results.md'
    for row in state['cases']:row.update(status='pending',verified=0,note='')
    def save():
        state['coverage']=dict(Counter(r['status'] for r in state['cases']))
        save_json(out/'status.json',state)
        write_report(out,state)
    save()
    lock=open('/tmp/feddb-q0-schema-mpc.lock','a')
    try:
        # Same lock as the join runs: no overlapping MPC timings or port use.
        while True:
            try:
                fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);break
            except BlockingIOError:time.sleep(5)
        state.update(status='running',measurement_started_at=now());save()
        state['environment']={host:environment(host,prepared) for host in HOSTS}
        save()
        for row in state['cases']:
            row.update(status='running',started_at=now());save()
            print(f"[{now()}] START {row['case_id']} L={row['L']} R={row['R']} join_M={row['join_M']} semi_M={row['semi_M']}",flush=True)
            try:
                run_case(prepared,out/row['batch']/'runs'/row['case_id'],row,manifest['binary'],args.timeout)
            except KeyboardInterrupt:
                row.update(status='interrupted',note='测量被中断');raise
            except Exception as e:
                row.update(status='failed_execution',error=f'{type(e).__name__}: {e}',note=str(e))
            finally:
                row['finished_at']=now();save()
            print(f"[{now()}] {row['status']} {row['case_id']} semi_join_ms={row.get('elapsed_ms')} augment_ms={row.get('augment_ms')} {row.get('note','')}",flush=True)
            if row.get('cleanup_errors'):
                raise RuntimeError('Could not confirm party cleanup; stop before the next case')
        state.update(status='complete',finished_at=now())
    except BaseException as e:
        state.update(status='interrupted' if isinstance(e,KeyboardInterrupt) else 'failed',
                     error=f'{type(e).__name__}: {e}',finished_at=now())
        raise
    finally:
        save();lock.close()
    print(json.dumps(state['coverage']),flush=True)
    return 1 if any(r['status'].startswith('failed') for r in state['cases']) else 0


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='command',required=True)
    run=sub.add_parser('run');run.add_argument('--prepared',type=Path,required=True)
    run.add_argument('--outdir',type=Path);run.add_argument('--execute',action='store_true')
    run.add_argument('--timeout',type=int,default=14400)
    remote=sub.add_parser('party')
    for flag in ['work','input','binary']:remote.add_argument('--'+flag,type=Path,required=True)
    remote.add_argument('--role',type=int,choices=range(3),required=True)
    remote.add_argument('--timeout',type=int,required=True)
    args=parser.parse_args()
    if args.timeout<=0:parser.error('timeout must be positive')
    return party(args) if args.command=='party' else execute(args)


if __name__=='__main__':
    signal.signal(signal.SIGTERM,lambda signum,frame:(_ for _ in ()).throw(KeyboardInterrupt()))
    raise SystemExit(main())
