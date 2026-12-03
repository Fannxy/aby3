#!/usr/bin/env python3
"""Compile and run one generated FedDB job on Mininet h1/h2/h3.

Snapshots live in a fresh directory per invocation. Only the controller reads
them, after every role exits successfully; no role resets shared timing files.
"""
import json
import math
import os
from pathlib import Path
import shlex
import shutil
import signal
import subprocess
import tempfile
import time


ROOT = Path(__file__).resolve().parents[1]
SSH = ['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=5',
       '-o', 'ServerAliveInterval=5', '-o', 'ServerAliveCountMax=2']


def remote(host, command, **kwargs):
    return subprocess.run(SSH + [host, command], check=True, timeout=15, **kwargs)


def main():
    started = time.monotonic()
    timeout = float(os.environ.get('FEDDB_JOB_TIMEOUT', '120'))
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError('FEDDB_JOB_TIMEOUT must be positive seconds')
    timefile = os.environ.get('FEDDB_ABY3_TIME_FILE', '')
    if timefile:
        timefile = Path(timefile).resolve()
        timefile.parent.mkdir(parents=True, exist_ok=True)
        # Failed runs must not leave a successful timing result from an older run.
        for path in (timefile, Path(str(timefile) + '.json')):
            path.unlink(missing_ok=True)
        parent = timefile.parent
    else:
        parent = ROOT / 'Monitor' / 'dispatch-runs'
        parent.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix='aby3-run-', dir=parent))
    print('ABY3 run artifacts:', run, flush=True)
    prefix = run / 'timing'

    # Fail before compilation if another query owns the fixed MPC ports.
    for host in ('h1', 'h2', 'h3'):
        command = "ss -H -ltn '( sport = :1213 or sport = :1214 or sport = :1215 )'"
        ports = remote(host, command, capture_output=True, text=True).stdout.strip()
        if ports:
            raise RuntimeError(f'{host}: MPC ports already occupied:\n{ports}')

    source, target = ROOT / 'frontend/main.test', ROOT / 'frontend/main.cpp'
    if not target.exists() or source.read_bytes() != target.read_bytes():
        shutil.copyfile(source, target)
    build = ROOT / 'out/build/linux'
    build_start = time.monotonic()
    subprocess.run(['cmake', '-S', str(ROOT), '-B', str(build),
                    '-DCMAKE_BUILD_TYPE=Release'], check=True)
    subprocess.run(['cmake', '--build', str(build), '--target', 'frontend',
                    '--parallel', os.environ.get('ABY3_BUILD_JOBS', '4')], check=True)
    build_s = time.monotonic() - build_start
    processes = []
    logs = []
    run_start = time.monotonic()
    try:
        for role, host in enumerate(('h1', 'h2', 'h3')):
            env = ['env'] + [f'{key}={os.environ.get(key, "")}' for key in
                            ('PII_FEDDB_PATH_FROM', 'PII_FEDDB_PATH_TO')]
            command = env + ['timeout', '--kill-after=5s', f'{timeout}s',
                             str(build / 'frontend/frontend'), '-role', str(role),
                             '-timefile', str(prefix)]
            pidfile = run / f'role{role}.pid'
            body = (f'cd {shlex.quote(str(ROOT))} && '
                    f'echo $$ > {shlex.quote(str(pidfile))}; exec {shlex.join(command)}')
            log = (run / f'role{role}.log').open('w')
            logs.append(log)
            process = subprocess.Popen(SSH + [host, shlex.join(['setsid', '--wait', 'sh', '-c', body])],
                                       stdout=log, stderr=subprocess.STDOUT)
            processes.append((host, process, pidfile))
        while True:
            codes = [process.poll() for _, process, _ in processes]
            if any(code not in (None, 0) for code in codes):
                raise RuntimeError(f'ABY3 role failed: exit codes {codes}; see {run}')
            if all(code == 0 for code in codes):
                break
            if time.monotonic() - run_start > timeout + 20:
                raise TimeoutError(f'ABY3 exceeded {timeout}s; see {run}')
            time.sleep(0.1)
    finally:
        # Stop only this invocation's still-active remote process groups.
        # Each remote timeout also bounds its lifetime if SSH is interrupted.
        for host, process, pidfile in processes:
            if process.poll() is None:
                if pidfile.exists():
                    pid = int(pidfile.read_text())
                    try:
                        remote(host, shlex.join(['/bin/kill', '-TERM', '--', f'-{pid}']),
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                    except (subprocess.SubprocessError, OSError):
                        pass
                process.terminate()
                try:
                    process.wait(timeout=6)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait()
        for log in logs:
            log.close()
    roles = {}
    for role in range(3):
        timing = json.loads(Path(f'{prefix}.role{role}.json').read_text())
        if any(not math.isfinite(value) or value < 0 for value in timing.values()):
            raise ValueError(f'Invalid role {role} timing: {timing}')
        roles[str(role)] = timing
    result = {'backend': 'aby3', 'roles': roles,
              'compute_s': max(row['compute_s'] for row in roles.values()),
              'build_s': build_s, 'launch_wall_s': time.monotonic() - run_start,
              'dispatch_wall_s': time.monotonic() - started, 'artifacts': str(run)}
    (run / 'result.json').write_text(json.dumps(result, indent=2) + '\n')
    if timefile:
        Path(str(timefile) + '.json').write_text(json.dumps(result, indent=2) + '\n')
        lines = [f"Compute Time: {result['compute_s']:.9f} s"]
        for role, timing in roles.items():
            lines.extend(f'Role {role} {key}: {value:.9f} s' for key, value in timing.items())
        lines.extend([f'Build Time: {build_s:.9f} s',
                      f"Launch Wall Time: {result['launch_wall_s']:.9f} s",
                      f"Total Dispatch Time: {result['dispatch_wall_s']:.9f} s"])
        timefile.write_text('\n'.join(lines) + '\n')
    print(json.dumps(result, indent=2), flush=True)


if __name__ == '__main__':
    def interrupted(signum, frame):
        raise RuntimeError(f'Interrupted by signal {signum}')
    signal.signal(signal.SIGTERM, interrupted)
    main()
