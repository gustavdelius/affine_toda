"""Recompute the ADE comparison files by the KR sweep and adjacency recurrence."""
import csv
from itertools import combinations, product
from pathlib import Path

from sweep import head
from tropical import diagram


def rows(name, h):
    nodes, adj = diagram(name)
    # C_0=0, C_1=I. A denominator at gap d has coefficient C_(d-1).
    c = [{}, {(i, i): 1 for i in nodes}]
    for _ in range(2, h):
        c.append({(i, j): sum(c[-1].get((k, j), 0) for k in adj[i])
                  - c[-2].get((i, j), 0) for i in nodes for j in nodes})
    for i, j, d in product(nodes, nodes, range(2, h+1)):
        order = c[d-1].get((i, j), 0)
        if order:
            word = sorted(head(name, i, j, d).elements())
            label = '*'.join('%d[%d]' % u for u in word) or '1'
            linked = sum(bool(c[abs(t-s)-1].get((k, l), 0))
                         for (k, t), (l, s) in combinations(word, 2) if t != s)
            yield [str(i), str(j), str(d), str(order), label, str(linked)]


if __name__ == '__main__':
    for name, h in zip('A4 D4 D5 D8 E6 E7 E8'.split(), (5, 6, 8, 14, 12, 18, 30)):
        computed = list(rows(name, h))
        with Path(name+'.csv').open() as stream:
            header, *expected = csv.reader(stream)
        assert sorted(computed) == sorted(expected), name
        print('PASS KR sweep', name, len(computed))
