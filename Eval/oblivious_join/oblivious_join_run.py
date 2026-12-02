#!/usr/bin/env python3
"""Run the real join on h1/h2/h3, retaining each party's measurements.

Requires the same shared filesystem and basic_setup addresses as semi_join_bench.
Each output directory is a new run; existing timing data is never appended to.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import shlex
import shutil
import signal
import statistics
import subprocess
import time
from datetime import datetime
from zoneinfo import ZoneInfo

from paths import ROOT, bench_source
from input_policy import require_power_of_two
SSH = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=5"]


def capture(args):
    return subprocess.check_output(args, text=True, stderr=subprocess.STDOUT).strip()


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def build_flags(binary):
    relative = Path('CMakeFiles/oblivious_join_bench.dir/flags.make')
    for directory in [binary.parent, ROOT/'out/build/linux/Eval/oblivious_join', ROOT/'out/build/linux']:
        path = directory / relative
        if path.exists():
            return path.read_text()
    raise FileNotFoundError('Cannot locate benchmark build flags')


def aggregate(outdir, repeat):
    all_rows = []
    for role in range(3):
        with (outdir / f"role{role}.csv").open() as f:
            rows = list(csv.DictReader(f))
        if not rows or any(int(r["role"]) != role or r["verified"] != "1" for r in rows):
            raise RuntimeError(f"Missing/unverified measurements for role {role}")
        all_rows.extend(rows)
    groups = {}
    for row in all_rows:
        groups.setdefault(row["case_id"], []).append(row)
    result = []
    for case, rows in groups.items():
        if len(rows) != 3 * repeat:
            raise RuntimeError(f"Incomplete repetitions: {case}")
        times = {}
        for row in rows:
            key = (int(row["role"]), int(row["iteration"]))
            if key in times:
                raise RuntimeError(f"Duplicate measurement: {case}, {key}")
            times[key] = float(row["elapsed_ms"])
        maxima = [max(times[role, it] for role in range(3)) for it in range(repeat)]
        base = {key: rows[0][key] for key in ("case_id", "split", "op", "n1", "n2", "output_rows",
                                                   "domain", "match_keys", "seed", "key_cols", "other_cols")}
        for row in rows:
            if any(row[key] != value for key, value in base.items()):
                raise RuntimeError(f"Party metadata mismatch: {case}")
        base.update(repeat=repeat, elapsed_ms=statistics.mean(maxima),
                    stddev_ms=statistics.stdev(maxima) if repeat > 1 else 0,
                    min_ms=min(maxima), max_ms=max(maxima), verified=1)
        for role in range(3):
            base[f"role{role}_mean_ms"] = statistics.mean(times[role, it] for it in range(repeat))
        result.append(base)
    with (outdir / "timing.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(result[0]))
        writer.writeheader()
        writer.writerows(result)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--binary", type=Path, required=True)
    p.add_argument("--cases", type=Path, required=True)
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--repeat", type=int, default=5)
    p.add_argument("--warmup", type=int, default=1)
    p.add_argument("--memory-gib", type=int, default=0,
                   help="Per-party virtual memory limit; 0 leaves it unchanged")
    p.add_argument("--source-root", type=Path, default=ROOT,
                   help="Source snapshot associated with the benchmark binary")
    p.add_argument("--timeout", type=int, default=7200)
    args = p.parse_args()
    if args.repeat < 1 or args.timeout < 1 or args.warmup < 0 or args.memory_gib < 0:
        p.error("repeat/timeout must be positive; warmup/memory-gib must be nonnegative")
    out = args.outdir.resolve()
    binary, cases = args.binary.resolve(strict=True), args.cases.resolve(strict=True)
    with cases.open() as stream:
        for case in csv.DictReader(stream):
            require_power_of_two(case)
    out.mkdir(parents=True, exist_ok=True)
    if any(out.glob("role*")) or (out / "timing.csv").exists():
        raise RuntimeError(f"Choose a fresh OUTDIR; run data already exists: {out}")
    shutil.copyfile(cases, out / "cases.csv")
    hosts = ["h1", "h2", "h3"]
    metadata = {
        "started_at": datetime.now(ZoneInfo("Asia/Shanghai")).isoformat(),
        "status": "running", "repeat": args.repeat, "warmup_per_case": args.warmup,
        "per_party_virtual_memory_limit_gib": args.memory_gib,
        "timer": "steady_clock; join() call only, including existing internal timing-file writes",
        "aggregation": "mean over iterations of max(role0_ms, role1_ms, role2_ms)",
        "excluded": ["setup", "data generation", "secret sharing", "input copies", "barriers", "output reveal and validation"],
        "correctness": "every output row and every repetition checked against plaintext keys and unique row-ID pairs",
        "binary": str(binary), "binary_sha256": digest(binary), "cases_sha256": digest(cases),
        "source_root": str(args.source_root.resolve()),
        "source_sha256": {name: digest(args.source_root / name) for name in (
            "aby3-Feddb-Core/feddb.cpp", "aby3-GORAM-Core/BoolBasic.cpp",
            "aby3-RTR/BuildingBlocks.cpp", bench_source(args.source_root))},
        "git_commit": capture(["git", "-C", str(ROOT), "rev-parse", "HEAD"]),
        "git_status": capture(["git", "-C", str(ROOT), "status", "--short"]),
        "platform": platform.platform(), "cpu": capture(["lscpu"]),
        "build_flags": build_flags(binary),
        "network": {},
    }
    for host in hosts:
        metadata["network"][host] = capture(SSH + [host,
            f"ip -brief addr; tc qdisc show; tc class show dev {host}-eth0"])
    meta_path = out / "environment.json"
    meta_path.write_text(json.dumps(metadata, indent=2) + "\n")
    processes, handles, pidfiles = [], [], []
    reader = None
    try:
        for role, host in enumerate(hosts):
            work = out / f"work_role{role}"
            work.mkdir()
            pidfile = work / "launcher.pid"
            pidfiles.append(pidfile)
            argv = ["timeout", "--signal=TERM", "--kill-after=5", str(args.timeout),
                str(binary), "-role", str(role), "-cases", str(out / "cases.csv"),
                "-repeat", str(args.repeat), "-warmup", str(args.warmup),
                "-outfile", str(out / f"role{role}.csv")]
            if args.memory_gib:
                argv = ["prlimit", f"--as={args.memory_gib * 1024**3}", "--"] + argv
            command = shlex.join(argv)
            remote = f"cd {shlex.quote(str(work))} && echo $$ > {shlex.quote(str(pidfile))} && exec {command}"
            log = (out / f"role{role}.log").open("w")
            handles.append(log)
            processes.append(subprocess.Popen(SSH + [host, remote], stdout=log, stderr=subprocess.STDOUT))
        reader = (out / "role0.log").open()
        while True:
            for line in reader.readlines():
                print(line, end="", flush=True)
            codes = [proc.poll() for proc in processes]
            if any(code not in (None, 0) for code in codes):
                raise RuntimeError(f"Party failure {codes}; inspect {out}/role*.log")
            if all(code == 0 for code in codes):
                break
            time.sleep(0.5)
        for line in reader.readlines():
            print(line, end="", flush=True)
        rows = aggregate(out, args.repeat)
        with (out / "cases.csv").open() as f:
            expected_ids = [r["case_id"] for r in csv.DictReader(f)]
        if len(set(expected_ids)) != len(expected_ids) or set(expected_ids) != {r["case_id"] for r in rows}:
            raise RuntimeError("Case coverage mismatch")
        metadata.update(status="complete", measured_cases=len(rows))
        print(f"Completed {len(rows)} cases x {args.repeat} repetitions: {out / 'timing.csv'}", flush=True)
    except BaseException as exc:
        metadata.update(status="aborted" if isinstance(exc, KeyboardInterrupt) else "failed",
                        error=type(exc).__name__ + ": " + str(exc))
        raise
    finally:
        for role, proc in enumerate(processes):
            if proc.poll() is None:
                if pidfiles[role].exists():
                    pid = int(pidfiles[role].read_text())
                    subprocess.run(SSH + [hosts[role], f"kill -TERM {pid}"], timeout=10, check=False)
                try:
                    proc.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    proc.terminate()
        for log in handles:
            log.close()
        if reader:
            reader.close()
        metadata["finished_at"] = datetime.now(ZoneInfo("Asia/Shanghai")).isoformat()
        meta_path.write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, lambda signum, frame: (_ for _ in ()).throw(KeyboardInterrupt()))
    main()
