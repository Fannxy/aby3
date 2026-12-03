#!/usr/bin/env python3
"""Build hybrid_public_bench and freeze the 63 (1,2)-schema benchmark inputs."""
import argparse
import csv
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

from common import (
    OPS,
    OP_REPEATS,
    PII_FEDDB_ROOT,
    SOURCE_PREPARED,
    WORK,
    now,
    save_json,
    sha,
    write_csv,
)

ABY3_SRC = WORK.parents[1]
ABY3_BUILD = Path('/root/plantest/include/external-lib/aby3/out/build/linux')
UNIX_LIB = Path('/root/plantest/include/external-lib/aby3/thirdparty/unix')

CXX_FLAGS = [
    '-Wall', '-maes', '-msse2', '-msse3', '-mssse3', '-msse4.1',
    '-mavx', '-mavx2', '-mpclmul', '-Wfatal-errors', '-pthread',
    '-Wno-ignored-attributes', '-Wno-int-in-bool-context',
    '-std=c++17', '-Ofast', '-DNDEBUG',
]

SNAPSHOT_FILES = [
    'hybrid_public_bench.cpp',
    'plain_match.h',
    'plain_match.cpp',
    'CMakeLists.txt',
    'common.py',
    'run.py',
    'report.py',
]


def build_binary(binary_path: Path):
    binary_path.parent.mkdir(parents=True, exist_ok=True)
    obj_bench = binary_path.parent / 'hybrid_public_bench.o'
    obj_plain = binary_path.parent / 'plain_match.o'

    cmd1 = [
        '/usr/bin/c++', *CXX_FLAGS,
        '-DBOOST_SYSTEM_NO_LIB', '-DBOOST_THREAD_NO_LIB',
        '-I/usr/include/jsoncpp', '-I/usr/include/mpich',
        f'-I{ABY3_SRC}',
        f'-I{PII_FEDDB_ROOT}/src/backend/aby3/runtime',
        f'-I{PII_FEDDB_ROOT}/src/backend/common',
        '-isystem', f'{UNIX_LIB}/include',
        '-c', str(WORK / 'hybrid_public_bench.cpp'),
        '-o', str(obj_bench),
    ]
    cmd2 = [
        '/usr/bin/c++', *CXX_FLAGS,
        f'-I{PII_FEDDB_ROOT}/src/backend/plain/libs',
        f'-I{PII_FEDDB_ROOT}/src/backend/common',
        '-c', str(WORK / 'plain_match.cpp'),
        '-o', str(obj_plain),
    ]
    cmd3 = [
        '/usr/bin/c++', *CXX_FLAGS,
        '-Wl,-rpath,/usr/local/lib', '-Wl,--enable-new-dtags',
        str(obj_bench), str(obj_plain),
        '-o', str(binary_path),
        str(ABY3_BUILD / 'aby3-Feddb-Core/libaby3-Feddb-Core.a'),
        str(ABY3_BUILD / 'aby3-RTR/libaby3-RTR.a'),
        str(ABY3_BUILD / 'aby3-GORAM-Core/libaby3-GORAM-Core.a'),
        str(ABY3_BUILD / 'aby3-ML/libaby3-ML.a'),
        str(ABY3_BUILD / 'aby3/libaby3.a'),
        '-ljsoncpp',
        str(UNIX_LIB / 'lib/liblibOTe.a'),
        str(UNIX_LIB / 'lib/libcryptoTools.a'),
        str(UNIX_LIB / 'lib/libcoproto.a'),
        str(UNIX_LIB / 'lib/libboost_system.a'),
        str(UNIX_LIB / 'lib/libboost_thread.a'),
        str(UNIX_LIB / 'lib/libmacoro.a'),
        str(UNIX_LIB / 'lib/libbitpolymul.a'),
        '/usr/local/lib/libmpicxx.so',
        '/usr/local/lib/libmpi.so',
    ]
    for label, cmd in [('compile hybrid_public_bench.cpp', cmd1),
                       ('compile plain_match.cpp', cmd2),
                       ('link hybrid_public_bench', cmd3)]:
        print(f'[{now()}] {label}...', flush=True)
        subprocess.run(cmd, check=True)
    return binary_path


def link_or_copy(src: Path, dst: Path):
    dst.parent.mkdir(parents=True, exist_ok=True)
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--outdir', type=Path, default=WORK / 'prepared_20261203')
    parser.add_argument('--source-prepared', type=Path, default=SOURCE_PREPARED)
    parser.add_argument('--no-build', action='store_true',
                        help='Reuse existing bin/hybrid_public_bench without recompiling')
    args = parser.parse_args()

    outdir = args.outdir.resolve()
    if outdir.exists():
        raise FileExistsError(f'Prepared directory already exists: {outdir}')
    source_prepared = args.source_prepared.resolve(strict=True)

    binary = WORK / 'bin' / 'hybrid_public_bench'
    if not args.no_build or not binary.exists():
        build_binary(binary)
    binary = binary.resolve(strict=True)

    cases_csv_path = source_prepared / 'cases.csv'
    with cases_csv_path.open(newline='') as stream:
        all_rows = list(csv.DictReader(stream))
    selected_cases = [c for c in all_rows if str(c['variant']) == '12']
    if len(selected_cases) != 63:
        raise ValueError(f'Expected 63 variant=12 cases, found {len(selected_cases)}')

    outdir.mkdir(parents=True)
    snap_dir = outdir / 'snapshot'
    snap_dir.mkdir()
    snapshot_sha = {}
    for name in SNAPSHOT_FILES:
        src = WORK / name
        dst = snap_dir / name
        shutil.copy2(src, dst)
        snapshot_sha[name] = sha(dst)

    # Record runtime / codegen headers for provenance
    provenance_headers = {
        'feddb_runtime.h': PII_FEDDB_ROOT / 'src/backend/aby3/runtime/feddb_runtime.h',
        'plainLib.cpp': PII_FEDDB_ROOT / 'src/backend/plain/libs/plainLib.cpp',
        'ExpandComposite.cpp': PII_FEDDB_ROOT / 'src/physical/ExpandComposite.cpp',
    }
    provenance_sha = {k: sha(p) for k, p in provenance_headers.items()}

    # Freeze binary copy inside prepared snapshot as well
    frozen_bin = outdir / 'bin' / 'hybrid_public_bench'
    frozen_bin.parent.mkdir()
    shutil.copy2(binary, frozen_bin)
    binary_sha = sha(frozen_bin)

    cases = []
    for row in selected_cases:
        cid = row['case_id']
        L = int(row['L'])
        R = int(row['R'])
        join_M = int(row['join_M'])
        semi_M = int(row['semi_M'])
        src_dir = source_prepared / 'inputs' / cid
        dst_dir = outdir / 'inputs' / cid
        files_sha = {}
        for fname in ['customer.csv', 'orders.csv', 'metadata.txt']:
            src_f = src_dir / fname
            actual_sha = sha(src_f)
            dst_f = dst_dir / fname
            link_or_copy(src_f, dst_f)
            files_sha[fname] = actual_sha
        meta = list(map(int, (dst_dir / 'metadata.txt').read_text().split()))
        if meta != [L, R, 2, 3, semi_M, join_M]:
            raise ValueError(f'Unexpected metadata for {cid}: {meta}')
        cases.append(dict(
            case_id=cid,
            batch=row['batch'],
            variant='12',
            L=L,
            R=R,
            N=L + R,
            key_cols=1,
            left_other_cols=1,
            right_other_cols=2,
            left_cols=2,
            right_cols=3,
            join_M=join_M,
            semi_M=semi_M,
            files_sha256=files_sha,
        ))

    manifest = dict(
        format='hybrid_public_join_v1',
        created_at=now(),
        python=sys.version,
        machine=platform.machine(),
        byteorder=sys.byteorder,
        source_prepared=str(source_prepared),
        source_cases_csv_sha256=sha(cases_csv_path),
        ops=OPS,
        warmup=0,
        repeats_by_op=OP_REPEATS,
        binary=str(frozen_bin),
        binary_sha256=binary_sha,
        snapshot_sha256=snapshot_sha,
        provenance_sha256=provenance_sha,
        timing=(
            'Per-rep wall time after three-party barrier(rt) strictly following ExpandComposite.cpp: '
            'PublicJoin/PublicSemiJoin run open_mixed(target=0) -> local plainLib match -> broadcast shape -> '
            'mixed_public_gather (repeats=5, median by max-role total_op_ms); '
            'HybridJoin/HybridSemiJoin run shuffle(left,2) + shuffle(right,3) + open_mixed(target=0) -> '
            'local plainLib match -> broadcast shape -> close_mixed(idx) -> oblivious_idx_select -> '
            'output shuffle (repeats=1). Excludes CSV read, basic_setup, input secret sharing, final reveal, and disk write.'
        ),
        case_count=len(cases),
        cases=cases,
    )
    save_json(outdir / 'manifest.json', manifest)
    write_csv(
        outdir / 'cases.csv',
        cases,
        ['batch', 'case_id', 'variant', 'L', 'R', 'N', 'left_cols', 'right_cols', 'join_M', 'semi_M'],
    )
    print(f'[{now()}] Prepared {len(cases)} cases in {outdir}', flush=True)
    print(f'  binary: {frozen_bin} (sha256={binary_sha[:16]}...)', flush=True)


if __name__ == '__main__':
    main()
