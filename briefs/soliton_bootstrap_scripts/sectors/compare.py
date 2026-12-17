"""Compare one or several many.py outputs with the recorded sector dimensions."""
import csv
from pathlib import Path
import sys


def compare(files):
    expected = Path(__file__).resolve().parents[1] / 'data/f4_ranks.csv'
    with expected.open() as stream:
        header, *rows = csv.reader(stream)
    assert header == ['pair', 'contact', 'sector', 'dimension', 'multiplicity']
    measured = {}
    for path in files:
        for line in path.read_text().splitlines():
            if line.startswith(('FAIL', 'Traceback')):
                raise ValueError(f'{path}: {line}')
            if not line.startswith('PASS RANK '):
                continue
            fields = line.split()
            key = tuple(fields[2:5])
            assert key not in measured, ('duplicate', key)
            assert fields[8] == fields[10]
            assert float(fields[12]) > 1e-6 and float(fields[13]) < 1e-8, line
            measured[key] = [fields[6], fields[8]]
    assert len(measured) == len(rows) == 217
    for pair, contact, sector, dimension, multiplicity in rows:
        key = pair, contact, sector
        assert measured.pop(key) == [dimension, multiplicity], key
    assert not measured
    print('PASS 217 weight sectors with separated singular values')


if __name__ == '__main__':
    if not __debug__ or len(sys.argv) < 2:
        sys.exit('Use python3 -B compare.py LOG [LOG ...] with assertions enabled')
    compare(map(Path,sys.argv[1:]))
