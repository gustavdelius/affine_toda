"""Compare the exact open-strip inventory to the four columns used downstream."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import os

from classify import inventory

if __name__ == '__main__':
    with Path('sqrt11-poles.csv').open() as saved:
        keys, *expected = csv.reader(saved)
    here = Path.cwd()
    with TemporaryDirectory() as work:
        try:
            os.chdir(work)
            inventory(11)
            with Path('sqrt11-poles.csv').open() as fresh:
                actual = [[row[key] for key in keys] for row in csv.DictReader(fresh)]
            assert sorted(actual) == sorted(expected)
        finally:
            os.chdir(here)
    print('PASS reconstructed F4 crossing orbits',len(actual))
