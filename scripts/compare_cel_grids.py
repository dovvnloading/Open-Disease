"""Offline pairwise CEL verification for legacy text-v3 and XDA-v4 means.

Not a cohort census, platform check, participant linkage, or independent parser.
Only use with reviewed designs and verified same-platform official sources.
Unsupported layouts fail closed. No source names, fingerprints or cell data emitted.
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
from pathlib import Path
import struct

MAX_BYTES = 128 * 1024 * 1024
MAX_CELLS = 2_000_000


def read_raw(path):
    with path.open('rb') as f:
        zipped = f.read(2) == b'\x1f\x8b'
    with (gzip.open(path, 'rb') if zipped else path.open('rb')) as f:
        raw = f.read(MAX_BYTES + 1)
    if not raw or len(raw) > MAX_BYTES:
        raise ValueError('Empty or oversized CEL')
    return raw


def mean_bytes(value):
    if not math.isfinite(value):
        raise ValueError('Nonfinite intensity')
    try:
        raw = struct.pack('<f', 0.0 if value == 0.0 else value)
    except OverflowError:
        raise ValueError('Intensity outside binary32 range') from None
    # Underflow to signed zero must also canonicalize to positive zero.
    return b'\0' * 4 if struct.unpack('<f', raw)[0] == 0.0 else raw


def shape(cols, rows):
    if min(cols, rows) <= 0 or cols * rows > MAX_CELLS:
        raise ValueError('Invalid grid size')
    return cols * rows


def fields(lines):
    out = {}
    for line in lines:
        k, sep, v = line.partition('=')
        if not sep or k in out:
            raise ValueError('Invalid or repeated header field')
        out[k] = v
    return out


def text_grid(raw):
    sections = {}
    for line in raw.decode('latin-1').split('\n'):
        line = line.strip(' \t\r')
        if not line:
            continue
        if line.startswith('[') and line.endswith(']'):
            if line in sections:
                raise ValueError('Repeated text section')
            sections[line] = []
        elif sections:
            sections[next(reversed(sections))].append(line)
        else:
            raise ValueError('Missing text section')
    if fields(sections['[CEL]']).get('Version') != '3':
        raise ValueError('Unsupported text version')
    h = fields(sections['[HEADER]'])
    cols, rows = int(h['Cols']), int(h['Rows'])
    n = shape(cols, rows)
    cells = sections['[INTENSITY]']
    if (int(fields(cells[:2])['NumberCells']) != n
            or fields(cells[:2])['CellHeader'].split() != ['X', 'Y', 'MEAN', 'STDV', 'NPIXELS']
            or len(cells) != n + 2):
        raise ValueError('Incomplete text grid')
    grid, seen = bytearray(4 * n), bytearray(n)
    for line in cells[2:]:
        x, y, mean, _, _ = line.split()
        x, y = int(x), int(y)
        if not (0 <= x < cols and 0 <= y < rows):
            raise ValueError('Out-of-range coordinate')
        i = y * cols + x
        if seen[i]:
            raise ValueError('Repeated coordinate')
        seen[i] = 1
        grid[4*i:4*i+4] = mean_bytes(float(mean))
    return (cols, rows), bytes(grid), 'text-v3'


def xda_grid(raw):
    magic, ver, cols, rows, n = struct.unpack_from('<5i', raw)
    if (magic, ver) != (64, 4) or n != shape(cols, rows):
        raise ValueError('Invalid XDA dimensions or version')
    off = 20
    for j in range(3):
        size, = struct.unpack_from('<i', raw, off)
        off += 4
        if not 0 <= size <= len(raw) - off:
            raise ValueError('Truncated XDA header')
        if j == 0:
            h = fields([l for l in raw[off:off+size].decode('latin-1').rstrip('\0').splitlines() if l])
            if (int(h['Cols']), int(h['Rows'])) != (cols, rows):
                raise ValueError('Inconsistent XDA dimensions')
        off += size
    _, outliers, masks, subgrids = struct.unpack_from('<iIIi', raw, off)
    off += 16
    if subgrids != 0 or max(outliers, masks) > n:
        raise ValueError('Unsupported XDA ancillary layout')
    end = off + n * 10
    if len(raw) != end + 4 * (outliers + masks):
        raise ValueError('Truncated or unsupported XDA payload')
    # XDA entries store mean, standard deviation and pixel count in row-major order.
    grid = b''.join(mean_bytes(mean) for mean, _, _ in struct.iter_unpack('<ffh', raw[off:end]))
    return (cols, rows), grid, 'xda-v4'


def parse(raw):
    if raw.startswith(b'[CEL]'):
        return text_grid(raw)
    if raw.startswith(b'@\0\0\0'):
        return xda_grid(raw)
    raise ValueError('Unsupported CEL format (including Calvin)')


def compare(left, right, cols, rows):
    a, b = read_raw(left), read_raw(right)
    da, ga, fa = parse(a)
    db, gb, fb = parse(b)
    if da != (cols, rows) or db != (cols, rows):
        raise ValueError('Unexpected verified dimensions')
    return {'formats': [fa, fb], 'cells_compared': cols * rows,
            'exact_decompressed_bytes_equal': a == b,
            'canonical_first_100_equal': ga[:400] == gb[:400],
            'complete_binary32_mean_grid_equal': ga == gb,
            'ancillary_fields_compared': False,
            'independent_parser_verified': False}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('left', type=Path)
    p.add_argument('right', type=Path)
    p.add_argument('--cols', type=int, required=True)
    p.add_argument('--rows', type=int, required=True)
    args = p.parse_args()
    try:
        print(json.dumps(compare(**vars(args)), indent=2))
    except (ValueError, OSError, EOFError, KeyError, struct.error) as exc:
        # No paths or native header contents in errors.
        p.exit(2, f'Unassessable CEL pair ({type(exc).__name__}); no negative inferred.\n')
