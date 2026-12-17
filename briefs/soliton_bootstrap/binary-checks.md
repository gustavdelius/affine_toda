# Stage 96 · Scattering of two resonant simples

> Use the `binary` group of the [runner](../soliton_bootstrap_scripts/README.md). Run code snippets from [the script directory](../soliton_bootstrap_scripts/binary).

15 December 2026 · Codex (GPT-6)

Start with [the report](binary.md). For a particular pair, look up the [F evidence table](../soliton_bootstrap_scripts/results/F-binary.csv) or [G evidence table](../soliton_bootstrap_scripts/results/G-binary.csv). The table gives the order and candidate highest labels for each ordered pair with a possible forward cross entry. The status columns distinguish an order checked via crossing from an image checked by graded multiplication. A `prediction` entry uses the incidence calculation alone. The symbol `1` as a label means the trivial module. An empty `extra` cell means only one predicted label. These are normalized results before an angular scalar is chosen.

## Use the binary calculation

Run in the script directory with Python 3. The ring itself uses only the standard library. Give each simple by its highest multiset on the cover. Slots may be negative. Keep a single parity component and common spectral origin. A word is a tuple of (vertex, slot) pairs, including repetitions. Standardize multisets with `word`, using `.elements()` first if the input is a Counter. For ordinary dimensions in another ADE diagram supply `R.dims` as the fundamental **affine** dimensions.

```python
from binary import exceptional, describe
from scan import extreme

R = exceptional("F")
X = ((6, 0), (3, 7))
Y = ((3, 3), (3, 7))
C = R.tensor(X, Y)
order, image = extreme(C)
print(order, [(describe(z), m, R.dimension(z)) for z, m in image.items()])
# 1 [('2[2]4[2]3[7]3[7]', 1, 1038666504681), ('3[3]3[5]3[7]', 1, 674794692)]
```

Each `C[z]` maps the normalized degree in $t$ to its multiplicity. `R.tensor(Y,X)` gives the opposite direction. [profiles.py](../soliton_bootstrap_scripts/binary/profiles.py) accepts the interval coordinates of [95](interval-checks.md) via `product(R,P,I,J)`, where `P` is the parity-aligned window and `I,J` are the two full interval counters.
