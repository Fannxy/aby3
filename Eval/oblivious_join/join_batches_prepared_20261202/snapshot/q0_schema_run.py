#!/usr/bin/env python3
"""Run frozen first/second batches; exact output validation, no model fitting."""
import argparse
from collections import Counter, defaultdict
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

from q0_schema_prepare import now, sha, save_json, write_csv, rows_csv
from join_batches_report import write_report

SSH=['ssh','-o','BatchMode=yes','-o','ConnectTimeout=5','-o','ServerAliveInterval=10','-o','ServerAliveCountMax=3']
HOSTS=['h1','h2','h3']
RESULT_FIELDS=['batch','base_case_id','variant','case_id','status','L','R','actual_M','historical_M','observed_M',
               'key_cols','left_other_cols','right_other_cols','nonpow2_left_keys',
               'role0_ms','role1_ms','role2_ms','elapsed_ms','verified','validation_s']


def verify_prepared(folder):
    manifest=json.loads((folder/'manifest.json').read_text())
    if manifest['repeat']!=1 or manifest['warmup']!=0:
        raise ValueError('Unexpected measurement protocol')
    if platform.machine()!='x86_64' or sys.byteorder!='little':
        raise ValueError('Output encoding requires little-endian x86_64')
    if manifest['python']!=sys.version:
        raise ValueError('Python version changed since input preparation')
    if manifest.get('format')!='join_batches_v1' or len(manifest['cases'])!=manifest['case_count']:
        raise ValueError('Unexpected coverage')
    if len({c['case_id'] for c in manifest['cases']})!=manifest['case_count']:
        raise ValueError('Duplicate case ids')
    for name,digest in manifest['snapshot_sha256'].items():
        if sha(folder/'snapshot'/name)!=digest: raise ValueError('Frozen snapshot changed: '+name)
    for name in ['q0_schema_run.py','q0_schema_prepare.py','join_batches_report.py']:
        if sha(Path(__file__).parent/name)!=manifest['snapshot_sha256'][name]:
            raise ValueError('Runner differs from reviewed snapshot; use snapshot/q0_schema_run.py')
    if sha(manifest['binary'])!=manifest['binary_sha256']:
        raise ValueError('Frozen binary changed')
    for row in manifest['cases']:
        if row['status']=='missing_schema': continue
        base=folder/'inputs'/row['case_id']
        for name,digest in row['files_sha256'].items():
            if sha(base/name)!=digest: raise ValueError('Prepared input changed: '+str(base/name))
        meta=list(map(int,(base/'metadata.txt').read_text().split()))
        if meta!=[row['L'],row['R'],row['left_cols'],row['right_cols'],row['actual_M'],row['nonpow2_left_keys']]:
            raise ValueError('Inconsistent input metadata')
        if row['status']=='ready' and (row['nonpow2_left_keys'] or row['actual_M']<=0):
            raise ValueError('Ineligible case marked ready')
    return manifest


def expected_multiset(left_path,right_path,right_cols=3):
    # Count actual values, including identical payloads and duplicate tuples.
    # Unique row-id pair checks are not valid for these original q0 payloads.
    left=defaultdict(Counter)
    for key,payload in rows_csv(left_path,2): left[key][payload]+=1
    expected=Counter()
    for row in rows_csv(right_path,right_cols):
        for address,count in left.get(row[0],{}).items():
            expected[(row[0],address,*row[1:])]+=count
    return expected


def validate_outputs(input_folder,run_folder,row):
    started=time.monotonic()
    right_cols=row.get('right_cols',3)
    width=right_cols+1
    bytes_per_row=8*width
    expected=expected_multiset(input_folder/'customer.csv',input_folder/'orders.csv',right_cols)
    if sum(expected.values())!=row['actual_M']:
        raise ValueError('Plaintext join cardinality differs from input manifest')
    checks=[]
    for role in range(3):
        path=run_folder/f'role{role}'/'actual.i64'
        if path.stat().st_size!=bytes_per_row*row['actual_M']:
            checks.append(dict(role=role,passed=False,error='Wrong binary output byte count'))
            continue
        actual=Counter()
        with path.open('rb') as stream:
            for block in iter(lambda:stream.read(bytes_per_row*8192),b''):
                actual.update(struct.iter_unpack('<'+'q'*width,block))
        ok=actual==expected
        check=dict(role=role,passed=ok,rows=sum(actual.values()),sha256=sha(path))
        if not ok:
            # First exact multiset discrepancy, preserving duplicate counts.
            for values,count in expected.items():
                if actual[values]!=count:
                    check['difference']=dict(row=values,expected_count=count,actual_count=actual[values]);break
            if 'difference' not in check:
                for values,count in actual.items():
                    if expected[values]!=count:
                        check['difference']=dict(row=values,expected_count=expected[values],actual_count=count);break
        checks.append(check)
    report=dict(passed=all(c['passed'] for c in checks),checks=checks,
                validation_s=time.monotonic()-started,method=f'exact full {width}-column multiset comparison on all 3 roles')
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
            args=[sys.executable,str(prepared/'snapshot/q0_schema_run.py'),'party',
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
            row[f'role{role}_ms']=metric.get('join_ms')
    row['party_metrics']=metrics
    if row['exit_codes']!=[0,0,0] or len(metrics)!=3:
        row['status']='failed_execution';return
    for role,metric in enumerate(metrics):
        if (metric['role']!=role or metric['L']!=row['L'] or metric['R']!=row['R']
                or metric['expected_M']!=row['actual_M'] or metric['observed_M']!=row['actual_M']
                or metric['output_cols']!=row.get('right_cols',3)+1 or not metric['revealed']
                or not math.isfinite(metric['join_ms']) or metric['join_ms']<=0):
            raise ValueError('Invalid party measurement metadata')
    row['observed_M']=metrics[0]['observed_M']
    row['elapsed_ms']=max(m['join_ms'] for m in metrics)
    check=validate_outputs(prepared/'inputs'/row['case_id'],folder,row)
    row['validation_s']=check['validation_s']
    row['verified']=int(check['passed'])
    row['status']='passed' if check['passed'] else 'failed_validation'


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
    print(json.dumps(manifest['coverage'],ensure_ascii=False),flush=True)
    if not args.execute:
        print('Dry-run: input hashes and plan checked. No SSH, MPC, tmux, or fitting.');return 0
    if args.outdir is None:raise ValueError('--outdir is required with --execute')
    out=args.outdir.resolve()
    if out.exists():raise FileExistsError('Use a fresh run directory; prior results are never appended')
    # Shared lock covers every prepared version of this q0 runner.
    lock=open('/tmp/feddb-q0-schema-mpc.lock','w')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    out.mkdir(parents=True)
    state=dict(started_at=now(),status='running',prepared=str(prepared),
               manifest_sha256=sha(prepared/'manifest.json'),timeout_seconds=args.timeout,
               warmup=0,repeat=1,per_party_added_memory_limit=None,cases=manifest['cases'])
    for row in state['cases']:
        if row['status']=='ready':row['status']='pending'
        row['verified']=0
    def save():
        state['coverage']=dict(Counter(r['status'] for r in state['cases']))
        save_json(out/'status.json',state)
        write_csv(out/'results.csv',state['cases'],RESULT_FIELDS)
        for batch in ['first','second']:
            dest=out/batch;dest.mkdir(exist_ok=True)
            write_csv(dest/'results.csv',[r for r in state['cases'] if r['batch']==batch],RESULT_FIELDS)
        write_report(out,state,manifest['old_baseline'])
    save()
    try:
        state['environment']={host:environment(host,prepared) for host in HOSTS}
        save()
        for row in state['cases']:
            if row['status']!='pending':continue
            row.update(status='running',started_at=now());save()
            print(f"[{now()}] START {row['case_id']} L={row['L']} R={row['R']} M={row['actual_M']}",flush=True)
            try:
                run_case(prepared,out/row['batch']/'runs'/row['case_id'],row,manifest['binary'],args.timeout)
            except KeyboardInterrupt:
                row['status']='interrupted';raise
            except Exception as e:
                row.update(status='failed_execution',error=f'{type(e).__name__}: {e}')
            finally:
                row['finished_at']=now();save()
            print(f"[{now()}] {row['status']} {row['case_id']}",flush=True)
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
    if getattr(args,'timeout',1)<=0:parser.error('timeout must be positive')
    if args.command=='party':return party(args)
    return execute(args)


if __name__=='__main__':
    signal.signal(signal.SIGTERM,lambda signum,frame:(_ for _ in ()).throw(KeyboardInterrupt()))
    raise SystemExit(main())
