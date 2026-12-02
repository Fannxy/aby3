"""Locations for the retained first-batch harness and current batch tools."""
from pathlib import Path

WORK_DIR = Path(__file__).resolve().parent
ROOT = WORK_DIR.parents[1]
BIN_DIR = WORK_DIR / 'bin'
BENCH_SOURCE = 'Eval/oblivious_join/oblivious_join_bench.cpp'


def bench_source(source_root):
    return BENCH_SOURCE if (source_root / BENCH_SOURCE).exists() else 'Eval/oblivious_join_bench.cpp'
