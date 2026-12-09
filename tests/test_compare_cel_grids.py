"""Synthetic nonhuman fixtures only."""
import gzip
from pathlib import Path
import struct
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from compare_cel_grids import compare, parse

COLS, ROWS = 11, 10
VALUES = [i + 0.25 for i in range(COLS * ROWS)]


def text(values, reverse=False):
    header = f'[CEL]\nVersion=3\n[HEADER]\nCols={COLS}\nRows={ROWS}\n[INTENSITY]\nNumberCells={len(values)}\nCellHeader=X Y MEAN STDV NPIXELS\n'
    entries = [f'{i%COLS} {i//COLS} {v} 0.5 9\n' for i, v in enumerate(values)]
    return (header + ''.join(reversed(entries) if reverse else entries)).encode()


def xda(values):
    header = f'Cols={COLS}\nRows={ROWS}\n'.encode()
    return (struct.pack('<5i', 64, 4, COLS, ROWS, len(values))
            + struct.pack('<i', len(header)) + header + struct.pack('<6i', 0, 0, 2, 0, 0, 0)
            + b''.join(struct.pack('<ffh', v, 0.5, 9) for v in values))


def check(tmp_path, a, b):
    left, right = tmp_path / 'left', tmp_path / 'right'
    left.write_bytes(a)
    right.write_bytes(b)
    return compare(left, right, COLS, ROWS)


def test_cross_format_equal_grid_different_bytes(tmp_path):
    r = check(tmp_path, text(VALUES), xda(VALUES))
    assert r['complete_binary32_mean_grid_equal'] and not r['exact_decompressed_bytes_equal']


def test_prefix_collision(tmp_path):
    changed = VALUES.copy()
    changed[-1] += 1
    r = check(tmp_path, text(VALUES), xda(changed))
    assert r['canonical_first_100_equal'] and not r['complete_binary32_mean_grid_equal']


def test_compression_and_coordinate_order(tmp_path):
    a = text(VALUES)
    assert check(tmp_path, gzip.compress(a, mtime=1), gzip.compress(a, mtime=2))['exact_decompressed_bytes_equal']
    assert check(tmp_path, text(VALUES, True), xda(VALUES))['complete_binary32_mean_grid_equal']


def test_signed_zero(tmp_path):
    a, b = VALUES.copy(), VALUES.copy()
    a[0], b[0] = -0.0, 0.0
    assert check(tmp_path, text(a), xda(b))['complete_binary32_mean_grid_equal']


@pytest.mark.parametrize('bad', [text(VALUES).replace(b'1 0 1.25', b'0 0 1.25'),
                                text(VALUES).replace(b'1 0 1.25', b'99 0 1.25'),
                                text(VALUES).replace(b'1 0 1.25', b'1 0 nan'),
                                text(VALUES).rsplit(b'\n', 2)[0], xda(VALUES)[:-1], b'\x3b\x01'])
def test_invalid_is_unassessable(bad):
    with pytest.raises((ValueError, KeyError, struct.error)):
        parse(bad)


def test_corrupt_gzip_and_wrong_dimensions(tmp_path):
    with pytest.raises((OSError, EOFError)):
        check(tmp_path, gzip.compress(text(VALUES))[:-5], xda(VALUES))
    left = tmp_path / 'left'
    left.write_bytes(text(VALUES))
    with pytest.raises(ValueError, match='dimensions'):
        compare(left, left, ROWS, COLS)


def test_optional_independent_parser_rectangular_fixture():
    import io
    cel = pytest.importorskip('Bio.Affy.CelFile')
    np = pytest.importorskip('numpy')
    header = (f'Cols={COLS}\nRows={ROWS}\nGridCornerUL=0 0\nGridCornerUR=10 0\n'
              'GridCornerLR=10 9\nGridCornerLL=0 9\nDatHeader=synthetic\nAlgorithm=Percentile\n'
              'AlgorithmParameters=CellMargin:4\nAxis-invertX=0\nAxisInvertY=0\nOffsetX=0\nOffsetY=0\n').encode()
    alg, param = b'Percentile', b'CellMargin:4'
    binary = (struct.pack('<5i',64,4,COLS,ROWS,len(VALUES)) + struct.pack('<i',len(header)) + header
              + struct.pack('<i',len(alg)) + alg + struct.pack('<i',len(param)) + param
              + struct.pack('<4i',4,0,0,0) + b''.join(struct.pack('<ffh',v,0.5,9) for v in VALUES))
    for raw in (text(VALUES,True),binary):
        handle = io.StringIO(raw.decode()) if raw.startswith(b'[CEL]') else io.BytesIO(raw)
        actual = np.asarray(cel.read(handle).intensities,dtype='<f4')
        assert actual.shape == (ROWS,COLS)
        assert actual.tobytes() == parse(raw)[1]
        assert np.array_equal(actual.flatten(), VALUES)
