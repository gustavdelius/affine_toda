# Reproducing the soliton bootstrap calculations

[Research synthesis](../soliton_bootstrap.md) · [Report guide](../soliton_bootstrap/README.md) · [Review decisions](../soliton_bootstrap/review.md) · [Result tables](results)

These are research checks for the notes, outside the book build. Start at the repository root with Python 3.12 and a virtual environment. The [requirements](requirements.txt) pin the versions used on Linux with Python 3.12.3. The calculations need no network access once the packages are installed.

~~~bash
python3 -m venv /tmp/toda-env
source /tmp/toda-env/bin/activate
python3 -m pip install -r briefs/soliton_bootstrap_scripts/requirements.txt
python3 -B briefs/soliton_bootstrap_scripts/run.py quick
~~~

The default group is `quick`. To concentrate on the interpolation, run the standalone check first. To keep all results in a known place, give the runner a **new** directory. Here are three independent invocations.

~~~bash
python3 -B briefs/soliton_bootstrap_scripts/interpolation.py
python3 -B briefs/soliton_bootstrap_scripts/run.py foundations structure lattice first
python3 -B briefs/soliton_bootstrap_scripts/run.py --out /tmp/toda-full all
~~~

[run.py](run.py) is the ordered list of entry points and arguments. Each invocation copies the code and input tables into a fresh tree. It prints the output location, keeps logs in the corresponding subdirectories of `briefs/soliton_bootstrap_scripts/` there and leaves the checkout unchanged. The only input outside this directory is the versioned [printed 27 result](../../code/rmatrix/smatrix/out/f4breather_0,0.5,1,1.5.txt) used to diagnose the historical search. There are no downloaded papers, precomputed matrix caches or old worktrees to install.

Use normal Python with assertions enabled. The runner sets a fixed hash seed and single-threaded BLAS. It stops at a nonzero exit, missing `PASS`, or explicit `FAIL` or traceback. The binary scan sends its graded rows to JSON lines and diagnostics to the log. Full groups compare regenerated CSV rows to the six files in [results](results). Timing and floating-point digits in logs can vary. A passing numerical tolerance has the scope of the sampled channel and deformation.

## Choose a calculation

The aggregate `all` runs the groups below once each, omitting the redundant quick selection. Run the larger groups sequentially. The full matrix and character calculations can take a long time and use several GiB of RAM. The quick group is suitable for a first check. Some imported helpers are libraries or exploratory routines. Use the named entry points, since alphabetical execution of all Python files would miss dependencies between calculations.

| Group | What it checks | Where to look |
|---|---|---|
| `quick` | Classical endpoints, the 27 tree and lifts, mixed bootstrap, second orders, ground data, projected intervals, bracket dependence and split images | [Interpolation](interpolation.py), [tree](first/tree.py), [intervals](intervals/examples.py), [binary profiles](binary/profiles.py) |
| `lattice` | Regime-I spinor phase kernel from density inversion versus the Gamma product and the four exceptional graph ranks | [Report](../soliton_bootstrap/prior-art.md), [checks](lattice) |
| `first` | Tree amplitudes, mass corrections, signed blocks, lift search, independent generators, Gamma scalar, charged and singlet tests | [First report](../soliton_bootstrap/first.md), [code](first) |
| `structure` | The angular period, neutral exchanges, extension windows, local walls and negative selection controls | [Exchange](../soliton_bootstrap/exchange.md), [windows](../soliton_bootstrap/walls.md), [neutral](neutral), [stability](stability), [charge](charge), [threshold](threshold), [pairing](pairing), [probes](probes), [characters](characters) |
| `second` | Singlet coefficients and transport on the 27 and the three fused parents. The last computation tests all spectator columns | [Methods and errors](../soliton_bootstrap/second-checks.md), [code](second) |
| `quintic` | Four leading $ZZ$ maps, angular geometry, sign and two presentations of the self-angle. The audit reads logs from this run | [Methods](../soliton_bootstrap/quintic-checks.md), [code](quintic) |
| `foundations` | Cartan inverse, sheets, integral periods, Euler form, cluster and path calculations | [Cartan](cartan), [angular](angular), [cluster](cluster), [paths](paths) |
| `references` | Recompute 1,489 ADE cluster rows, the 60 parent orders and the $F_4$ inventory at $\sqrt{11}$ by separate calculations | [KR sweep](cluster/rebuild.py), [parent orders](sectors/orders.py), [inventory](divisors/rebuild.py) |
| `ground` | Two-ended order counts, reconstruction from tails, affine matrix tests in triality and $F_4$, then the 512 block | [Methods](../soliton_bootstrap/ground-checks.md), [rule and tests](ground), [8 generators](triality) |
| `intervals` | Tropical strings versus mesh ranks and graded products, four-order rectangles and matrix projection tests on $29^3,27^3,79^3$ | [Methods](../soliton_bootstrap/interval-checks.md), [code](intervals) |
| `binary` | Graded straightening, independent characters through span eight, symbolic incidence, the codimension-two counterexample, crossing and evidence classification | [Example](../soliton_bootstrap/binary-checks.md), [code](binary) |

## Reading and regenerating the data

* **Ground.** [G](results/G-ground.csv) and [F](results/F-ground.csv) contain 56 and 308 constant-order ranges. Intersect each arithmetic progression with $0<t<T$ at $t=d w/2+\ell/(2e)$. The integers `m,n` are tail orders. Each image is a word with offsets measured from the low leg. [predict.py](ground/predict.py) writes `G.csv` and `F.csv` in the output `ground` directory.
* **Intervals.** [G](results/G-intervals.csv) and [F](results/F-intervals.csv) give 90 and 1,545 triples. The three columns `naive,loss,normalized` record the constituent bound, loss on projection and actual normalised order. [examples.py](intervals/examples.py) writes the corresponding files in `intervals`.
* **Binary.** [G](results/G-binary.csv) and [F](results/F-binary.csv) are ordered placements with a possible forward cross entry. `generic` and `extra` are predicted simple labels. `1` denotes a singlet. A blank `extra` means one label. The fields `order_check` and `image_check` distinguish direct graded calculations from predictions. Crossing and an empty rotated source check only the order. See [verify.py](binary/verify.py) and the regenerated `G-evidence.csv` and `F-evidence.csv`. The 1,165 short-span F comparisons include 27 with no forward column, which therefore do not occur in the table. The 5,908 retained F positions include 3,114 orders based on geometry alone.
* **Reference data.** The seven [cluster](cluster) CSVs store the ordered KR heads. [The crossing orbits](divisors/sqrt11-poles.csv) retain the four columns actually used from 1,004 orbits. [The parent orders](data/f4_orders.csv) use the contact $(a w+\mathrm{intercept})/4$ and six successive translates. The [217 measured weight sectors](data/f4_ranks.csv) are a compact numerical comparison input to [check.py](ground/check.py). The prediction never uses these ranks to choose the image. The matrix tests in the main groups start from generators.

### Optional independent reconstruction of the 217 sectors

This earlier, memory-intensive comparison is separate from `all`. It is unnecessary for the prediction. Run it on a machine with ample RAM. It uses $w=3+\sqrt2/50$ and prints one row per contact and highest-weight sector. The ranges are half-open. One can split them into smaller jobs.

~~~bash
cd briefs/soliton_bootstrap_scripts/sectors
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -Bu many.py YY:0:14 UZ:0:16 ZY:0:19 ZZ:0:29 > /tmp/toda-sectors.log
python3 -B compare.py /tmp/toda-sectors.log
~~~

The additional check compares integer multiplicities and dimensions, rejects duplicate or missing sectors and checks the recorded singular-value separation. The original large exploratory logs, unsuccessful searches, and old draft claims are not computational inputs. The [integration record](../soliton_bootstrap/review.md) explains what was excluded.
