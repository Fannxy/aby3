#!/usr/bin/env python3
"""Frozen runner for PublicJoin, PublicSemiJoin, HybridJoin, and HybridSemiJoin."""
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

from common import OPS, OP_IS_SEMI, OP_REPEATS, now, rows_csv, save_json, sha
from report import write_report

SSH = [
    'ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=5',
    '-o', 'ServerAliveInterval=10', '-o', 'ServerAliveCountMax=3',
]
HOSTS = ['h1', 'h2', 'h3']


def verify_prepared(folder: Path):
    manifest = json.loads((folder / 'manifest.json').read_text())
    if manifest['format'] != 'hybrid_public_join_v1' or manifest['warmup'] != 0:
        raise ValueError('Unexpected measurement protocol')
    if platform.machine() != 'x86_64' or sys.byteorder != 'little':
        raise ValueError('Unexpected platform architecture or endianness')
    if len(manifest['cases']) != manifest['case_count']:
        raise ValueError('Manifest case count mismatch')
    for name, digest in manifest['snapshot_sha256'].items():
        if sha(folder / 'snapshot' / name) != digest:
            raise ValueError('Frozen snapshot changed: ' + name)
    if sha(manifest['binary']) != manifest['binary_sha256']:
        raise ValueError('Frozen binary changed')
    for row in manifest['cases']:
        base = folder / 'inputs' / row['case_id']
        for name, digest in row['files_sha256'].items():
            if sha(base / name) != digest:
                raise ValueError('Prepared input changed: ' + str(base / name))
        meta = list(map(int, (base / 'metadata.txt').read_text().split()))
        if meta != [row['L'], row['R'], row['left_cols'], row['right_cols'], row['semi_M'], row['join_M']]:
            raise ValueError('Inconsistent metadata for ' + row['case_id'])
    return manifest


def compute_expected_multisets(input_folder: Path, case_meta: dict):
    """Compute exact plaintext multisets for both join (4 cols) and semi-join (2 cols)."""
    right_by_key = {}
    for row in rows_csv(input_folder / 'orders.csv', case_meta['right_cols']):
        right_by_key.setdefault(row[0], []).append(row)

    expected_join = Counter()
    expected_semi = Counter()
    for lrow in rows_csv(input_folder / 'customer.csv', case_meta['left_cols']):
        matches = right_by_key.get(lrow[0])
        if matches:
            expected_semi[lrow] += 1
            for rrow in matches:
                expected_join[(lrow[0], lrow[1], rrow[1], rrow[2])] += 1

    if sum(expected_join.values()) != case_meta['join_M']:
        raise ValueError(
            f"Plaintext join cardinality mismatch for {case_meta['case_id']}: "
            f"{sum(expected_join.values())} != {case_meta['join_M']}"
        )
    if sum(expected_semi.values()) != case_meta['semi_M']:
        raise ValueError(
            f"Plaintext semi-join cardinality mismatch for {case_meta['case_id']}: "
            f"{sum(expected_semi.values())} != {case_meta['semi_M']}"
        )
    return expected_join, expected_semi


def validate_outputs(run_folder: Path, expected: Counter, expected_M: int, output_cols: int, op: str):
    started = time.monotonic()
    bytes_per_row = output_cols * 8
    checks = []
    cached = {}
    for role in range(3):
        path = run_folder / f'role{role}' / 'actual.i64'
        if not path.exists():
            checks.append(dict(role=role, passed=False, note='缺少 actual.i64'))
            continue
        if path.stat().st_size != bytes_per_row * expected_M:
            checks.append(dict(
                role=role, passed=False,
                note=f'输出文件大小不符: {path.stat().st_size} != {bytes_per_row * expected_M}',
            ))
            continue
        digest = sha(path)
        if digest in cached:
            checks.append(dict(cached[digest], role=role))
            continue
        actual = Counter()
        with path.open('rb') as stream:
            for block in iter(lambda: stream.read(bytes_per_row * 8192), b''):
                actual.update(struct.iter_unpack('<' + 'q' * output_cols, block))
        ok = (actual == expected)
        missing = expected - actual
        extra = actual - expected
        note = '' if ok else f'行数/值不符: missing={sum(missing.values())}, extra={sum(extra.values())}'
        check = dict(
            role=role, passed=ok, rows=sum(actual.values()), sha256=digest,
            mismatching_rows=sum(missing.values()), note=note,
            missing_rows_sample=[dict(row=r, count=n) for r, n in list(missing.items())[:10]],
            extra_rows_sample=[dict(row=r, count=n) for r, n in list(extra.items())[:10]],
        )
        checks.append(check)
        cached[digest] = check

    notes = list(dict.fromkeys(c['note'] for c in checks if c.get('note')))
    report = dict(
        op=op,
        passed=all(c['passed'] for c in checks),
        checks=checks,
        note='；'.join(notes),
        validation_s=time.monotonic() - started,
        method=f'Exact {op} multiset verification across all three roles ({output_cols} cols, {expected_M} rows)',
    )
    save_json(run_folder / 'validation.json', report)
    return report


def party(args):
    """Remote launcher owning one isolated process group."""
    work = args.work.resolve()
    os.chdir(work)
    (work / 'launcher.pid').write_text(str(os.getpid()))
    (work / 'limits.txt').write_text(Path('/proc/self/limits').read_text())
    command = [
        str(args.binary),
        '-role', str(args.role),
        '-op', args.op,
        '-repeats', str(args.repeats),
        '-metadata', str(args.input / 'metadata.txt'),
        '-left', str(args.input / 'customer.csv'),
        '-right', str(args.input / 'orders.csv'),
    ]
    started = time.monotonic()
    process = subprocess.Popen(command, start_new_session=True)
    rc = 3
    try:
        rc = process.wait(timeout=args.timeout)
    except subprocess.TimeoutExpired:
        print('[ERROR] Per-case timeout', flush=True)
        rc = 124
    except KeyboardInterrupt:
        print('[ERROR] Party interrupted', flush=True)
        rc = 130
    finally:
        if process.poll() is None:
            try:
                os.killpg(process.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                process.wait(timeout=5)
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        usage = resource.getrusage(resource.RUSAGE_CHILDREN)
        save_json(work / 'launcher_result.json', dict(
            returncode=rc,
            finished_at=now(),
            wall_s=time.monotonic() - started,
            max_rss_kib=usage.ru_maxrss,
            user_cpu_s=usage.ru_utime,
            system_cpu_s=usage.ru_stime,
        ))
    return rc if rc >= 0 else 128 - rc


def stop_party(host: str, work: Path):
    pidfile = work / 'launcher.pid'
    deadline = time.monotonic() + 5
    while not pidfile.exists() and time.monotonic() < deadline:
        time.sleep(0.1)
    if not pidfile.exists():
        raise RuntimeError('No remote launcher PID; cleanup unconfirmed: ' + str(work))
    pid = int(pidfile.read_text())
    script = (
        'import os,signal,pathlib; p=' + str(pid) + '; '
        'f=pathlib.Path("/proc")/str(p)/"cmdline"; '
        'data=f.read_bytes().split(bytes([0])) if f.exists() else []; '
        'os.kill(p,signal.SIGTERM) if ' + repr(str(work).encode()) + ' in data else None'
    )
    subprocess.run(
        SSH + [host, shlex.join([sys.executable, '-c', script])],
        timeout=15, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )


def aggregate_metrics(metrics_by_role: list, repeats: int):
    """Aggregate 3-party per-rep timings and pick the median repetition by max-role total_op_ms."""
    rep_summaries = []
    for rep_idx in range(repeats):
        r0 = metrics_by_role[0]['reps'][rep_idx]
        r1 = metrics_by_role[1]['reps'][rep_idx]
        r2 = metrics_by_role[2]['reps'][rep_idx]
        roles = [r0, r1, r2]
        total_op_ms = max(r['total_op_ms'] for r in roles)
        local_match_ms = r0['local_match_ms']
        local_convert_ms = r0['local_convert_ms']
        local_compute_ms = local_match_ms + local_convert_ms
        open_keys_ms = r0['open_keys_ms']
        mpc_overhead_ms = max(0.0, total_op_ms - local_compute_ms)
        total_without_open_keys_ms = max(0.0, total_op_ms - open_keys_ms)
        rep_summaries.append(dict(
            rep=rep_idx,
            observed_M=r0['observed_M'],
            total_op_ms=total_op_ms,
            total_without_open_keys_ms=total_without_open_keys_ms,
            local_compute_ms=local_compute_ms,
            local_match_ms=local_match_ms,
            local_convert_ms=local_convert_ms,
            mpc_overhead_ms=mpc_overhead_ms,
            open_keys_ms=open_keys_ms,
            shuffle_left_ms=max(r['shuffle_left_ms'] for r in roles),
            shuffle_right_ms=max(r['shuffle_right_ms'] for r in roles),
            close_idx_ms=max(r['close_idx_ms'] for r in roles),
            recover_left_ms=max(r['recover_left_ms'] for r in roles),
            recover_right_ms=max(r['recover_right_ms'] for r in roles),
            output_shuffle_ms=max(r['output_shuffle_ms'] for r in roles),
            role0_total_ms=r0['total_op_ms'],
            role1_total_ms=r1['total_op_ms'],
            role2_total_ms=r2['total_op_ms'],
        ))

    ordered = sorted(rep_summaries, key=lambda x: x['total_op_ms'])
    med = ordered[len(ordered) // 2]
    result = dict(med)
    result['median_rep_idx'] = med['rep']
    result['rep_min_total_ms'] = ordered[0]['total_op_ms']
    result['rep_max_total_ms'] = ordered[-1]['total_op_ms']
    result['max_rss_kib'] = max(m['max_rss_kib'] for m in metrics_by_role)
    result['all_reps'] = rep_summaries
    return result


def run_op_case(prepared: Path, folder: Path, record: dict, binary: str, timeout: int, expected: Counter):
    if folder.exists():
        import shutil
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    processes = []
    logs = []
    interrupted = False
    op = record['op']
    repeats = record['repeats']
    try:
        for role, host in enumerate(HOSTS):
            work = folder / f'role{role}'
            work.mkdir()
            args = [
                sys.executable, str(prepared / 'snapshot/run.py'), 'party',
                '--work', str(work),
                '--input', str(prepared / 'inputs' / record['case_id']),
                '--binary', binary,
                '--role', str(role),
                '--op', op,
                '--repeats', str(repeats),
                '--timeout', str(timeout),
            ]
            log = (folder / f'role{role}.log').open('w')
            logs.append(log)
            processes.append(subprocess.Popen(
                SSH + [host, shlex.join(args)], stdout=log, stderr=subprocess.STDOUT
            ))
        deadline = time.monotonic() + timeout + 45
        while True:
            codes = [p.poll() for p in processes]
            if all(c is not None for c in codes) or any(c not in (None, 0) for c in codes):
                break
            if time.monotonic() > deadline:
                record['timeout'] = True
                break
            time.sleep(0.25)
    except BaseException:
        interrupted = True
        raise
    finally:
        cleanup_errors = []
        for role, p in enumerate(processes):
            if p.poll() is None:
                try:
                    stop_party(HOSTS[role], folder / f'role{role}')
                except Exception as e:
                    cleanup_errors.append(str(e))
                try:
                    p.wait(timeout=12)
                except subprocess.TimeoutExpired:
                    p.terminate()
                    try:
                        p.wait(timeout=3)
                    except subprocess.TimeoutExpired:
                        p.kill()
                        p.wait()
        for log in logs:
            log.close()
        record['exit_codes'] = [p.poll() for p in processes]
        record['cleanup_errors'] = cleanup_errors
        if interrupted:
            record['status'] = 'interrupted'

    metrics = []
    for role in range(3):
        path = folder / f'role{role}' / 'metrics.json'
        if path.exists():
            metrics.append(json.loads(path.read_text()))

    if record.get('timeout') or 124 in record['exit_codes']:
        record.update(status='failed_execution', note='调用超时')
        return
    if record['exit_codes'] != [0, 0, 0] or len(metrics) != 3:
        record.update(status='failed_execution', note=f"进程退出异常 exit_codes={record['exit_codes']}")
        return

    expected_M = record['expected_M']
    expected_cols = record['output_cols']
    for role, m in enumerate(metrics):
        if (m['role'] != role or m['op'] != op or m['repeats'] != repeats
                or len(m['reps']) != repeats or not m['revealed']
                or m['observed_M'] != expected_M or m['output_cols'] != expected_cols):
            record.update(status='failed_validation', note=f'role{role} 元数据或输出形状不符')
            return
        for r in m['reps']:
            if not math.isfinite(r['total_op_ms']) or r['total_op_ms'] <= 0 or r['observed_M'] != expected_M:
                record.update(status='failed_validation', note=f'role{role} rep{r["rep"]} 计时或行数异常')
                return

    agg = aggregate_metrics(metrics, repeats)
    record.update(agg)
    check = validate_outputs(folder, expected, expected_M, expected_cols, op)
    record['validation_s'] = check['validation_s']
    record['verified'] = int(check['passed'])
    record['status'] = 'passed' if check['passed'] else 'failed_validation'
    record['note'] = check['note']


def environment(host: str, prepared: Path):
    script = '\n'.join([
        'import json,platform,pathlib,subprocess',
        'def read(p):',
        '    q=pathlib.Path(p); return q.read_text() if q.exists() else None',
        'def capture(cmd):',
        '    r=subprocess.run(cmd,capture_output=True,text=True); return dict(code=r.returncode,stdout=r.stdout,stderr=r.stderr)',
        'print(json.dumps(dict(platform=platform.platform(),limits=read("/proc/self/limits"),',
        '  network=[capture(["ip","-brief","addr"]),capture(["tc","qdisc","show"]),',
        f'           capture(["tc","class","show","dev",{host!r}+"-eth0"])],',
        '  join_ports=capture(["ss","-H","-ltn","sport = :1213 or sport = :1214 or sport = :1215"]),',
        f'  snapshot_visible=pathlib.Path({str(prepared)!r}).is_dir())))',
    ])
    result = subprocess.run(
        SSH + [host, shlex.join([sys.executable, '-c', script])],
        capture_output=True, text=True, timeout=20, check=True,
    )
    value = json.loads(result.stdout)
    if not value['snapshot_visible']:
        raise ValueError('Prepared shared directory not visible on ' + host)
    if value['join_ports']['code'] != 0:
        raise ValueError('Cannot inspect join ports on ' + host)
    if value['join_ports']['stdout'].strip():
        raise ValueError('Join ports already occupied on ' + host)
    return value


def execute(args):
    prepared = args.prepared.resolve(strict=True)
    manifest = verify_prepared(prepared)

    ops = args.ops if args.ops else list(OPS)
    for op in ops:
        if op not in OPS:
            raise ValueError(f'Unknown operator: {op}')

    selected_cases = manifest['cases']
    if args.cases:
        wanted = set(args.cases)
        selected_cases = [c for c in selected_cases if c['case_id'] in wanted]
        missing = wanted - {c['case_id'] for c in selected_cases}
        if missing:
            raise ValueError(f'Unknown cases: {sorted(missing)}')

    print(
        f"Verified {manifest['case_count']} inputs; selected {len(selected_cases)} cases × {len(ops)} ops",
        flush=True,
    )
    if not args.execute:
        print('Inputs and frozen sources checked; no MPC started.')
        return 0
    if args.outdir is None:
        raise ValueError('--outdir is required with --execute')

    out = args.outdir.resolve()
    if out.exists() and not args.resume:
        raise FileExistsError(f'Output directory exists (pass --resume to continue): {out}')

    if out.exists() and args.resume and (out / 'status.json').exists():
        state = json.loads((out / 'status.json').read_text())
        if state['manifest_sha256'] != sha(prepared / 'manifest.json'):
            raise ValueError('Cannot resume: manifest SHA256 differs')
        print(f"[{now()}] Resuming existing run in {out}", flush=True)
    else:
        out.mkdir(parents=True, exist_ok=True)
        records = []
        for c in selected_cases:
            for op in ops:
                is_semi = OP_IS_SEMI[op]
                records.append(dict(
                    case_id=c['case_id'],
                    batch=c['batch'],
                    op=op,
                    L=c['L'],
                    R=c['R'],
                    N=c['N'],
                    left_cols=c['left_cols'],
                    right_cols=c['right_cols'],
                    join_M=c['join_M'],
                    semi_M=c['semi_M'],
                    expected_M=c['semi_M'] if is_semi else c['join_M'],
                    output_cols=c['left_cols'] if is_semi else (c['left_cols'] + c['right_cols'] - 1),
                    repeats=OP_REPEATS[op],
                    status='pending',
                    verified=0,
                    note='',
                ))
        state = dict(
            started_at=now(),
            status='waiting_for_lock',
            prepared=str(prepared),
            manifest_sha256=sha(prepared / 'manifest.json'),
            timeout_seconds=args.timeout,
            ops=ops,
            warmup=0,
            repeats_by_op={op: OP_REPEATS[op] for op in ops},
            timing=manifest['timing'],
            cases=selected_cases,
            records=records,
        )

    def save():
        state['coverage'] = dict(Counter(r['status'] for r in state['records']))
        save_json(out / 'status.json', state)
        write_report(out, state)

    save()
    lock = open('/tmp/feddb-q0-schema-mpc.lock', 'a')
    try:
        while True:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except BlockingIOError:
                time.sleep(5)
        state.update(status='running', measurement_started_at=now())
        save()
        state['environment'] = {host: environment(host, prepared) for host in HOSTS}
        save()

        case_map = {c['case_id']: c for c in state['cases']}
        expected_cache = {}
        total_items = len(state['records'])

        for idx, rec in enumerate(state['records'], 1):
            if args.resume and rec['status'] == 'passed' and rec.get('verified') == 1:
                continue
            cid = rec['case_id']
            if cid not in expected_cache:
                expected_cache.clear()  # keep memory bounded to 1 case at a time
                expected_cache[cid] = compute_expected_multisets(
                    prepared / 'inputs' / cid, case_map[cid]
                )
            exp_join, exp_semi = expected_cache[cid]
            expected = exp_semi if OP_IS_SEMI[rec['op']] else exp_join

            rec.update(status='running', started_at=now())
            save()
            print(
                f"[{now()}] ({idx}/{total_items}) START {cid} op={rec['op']} "
                f"L={rec['L']} R={rec['R']} M={rec['expected_M']} reps={rec['repeats']}",
                flush=True,
            )
            run_folder = out / 'runs' / cid / rec['op']
            try:
                run_op_case(prepared, run_folder, rec, manifest['binary'], args.timeout, expected)
            except KeyboardInterrupt:
                rec.update(status='interrupted', note='测量被中断')
                raise
            except Exception as e:
                rec.update(status='failed_execution', error=f'{type(e).__name__}: {e}', note=str(e))
            finally:
                rec['finished_at'] = now()
                save()

            print(
                f"[{now()}] ({idx}/{total_items}) {rec['status']} {cid} op={rec['op']} "
                f"total_ms={rec.get('total_op_ms')} local_ms={rec.get('local_compute_ms')} "
                f"open_ms={rec.get('open_keys_ms')} recL_ms={rec.get('recover_left_ms')} "
                f"recR_ms={rec.get('recover_right_ms')} {rec.get('note', '')}",
                flush=True,
            )
            if rec.get('cleanup_errors'):
                raise RuntimeError('Could not confirm party cleanup; stopping before next case')

        state.update(status='complete', finished_at=now())
    except BaseException as e:
        state.update(
            status='interrupted' if isinstance(e, KeyboardInterrupt) else 'failed',
            error=f'{type(e).__name__}: {e}',
            finished_at=now(),
        )
        raise
    finally:
        save()
        lock.close()

    print(json.dumps(state['coverage']), flush=True)
    return 1 if any(r['status'].startswith('failed') for r in state['records']) else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)

    run = sub.add_parser('run')
    run.add_argument('--prepared', type=Path, required=True)
    run.add_argument('--outdir', type=Path)
    run.add_argument('--execute', action='store_true')
    run.add_argument('--resume', action='store_true')
    run.add_argument('--ops', nargs='+', choices=OPS)
    run.add_argument('--cases', nargs='+')
    run.add_argument('--timeout', type=int, default=3600)

    remote = sub.add_parser('party')
    for flag in ['work', 'input', 'binary']:
        remote.add_argument('--' + flag, type=Path, required=True)
    remote.add_argument('--role', type=int, choices=range(3), required=True)
    remote.add_argument('--op', choices=OPS, required=True)
    remote.add_argument('--repeats', type=int, required=True)
    remote.add_argument('--timeout', type=int, required=True)

    args = parser.parse_args()
    if args.timeout <= 0:
        parser.error('timeout must be positive')
    return party(args) if args.command == 'party' else execute(args)


if __name__ == '__main__':
    signal.signal(signal.SIGTERM, lambda signum, frame: (_ for _ in ()).throw(KeyboardInterrupt()))
    raise SystemExit(main())
