"""Shared helpers and constants for hybrid/public join & semi-join measurements."""
import csv
from datetime import datetime
import hashlib
import json
from pathlib import Path
from zoneinfo import ZoneInfo

WORK = Path(__file__).resolve().parent
ROOT = WORK.parents[1]
PII_FEDDB_ROOT = WORK.parents[3]

OPS = [
    'public_join',
    'public_semijoin',
    'hybrid_join',
    'hybrid_semijoin',
]

OP_REPEATS = {
    'public_join': 5,
    'public_semijoin': 5,
    'hybrid_join': 1,
    'hybrid_semijoin': 1,
}

OP_IS_SEMI = {
    'public_join': False,
    'public_semijoin': True,
    'hybrid_join': False,
    'hybrid_semijoin': True,
}

OP_IS_HYBRID = {
    'public_join': False,
    'public_semijoin': False,
    'hybrid_join': True,
    'hybrid_semijoin': True,
}

SOURCE_PREPARED = WORK.parent / 'semi-join' / 'new' / 'prepared_augment_20261202'


def now():
    return datetime.now(ZoneInfo('Asia/Shanghai')).isoformat(timespec='seconds')


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def save_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + '.tmp')
    temp.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + '\n')
    temp.replace(path)


def write_csv(path, rows, fields):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + '.tmp')
    with temp.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction='ignore', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def rows_csv(path, cols):
    with Path(path).open(newline='') as stream:
        for number, row in enumerate(csv.reader(stream), 1):
            if len(row) != cols:
                raise ValueError(f'{path}:{number}: expected {cols} columns')
            values = tuple(map(int, row))
            if any(not -(1 << 63) <= v < (1 << 63) for v in values):
                raise ValueError('Value outside signed int64')
            yield values
