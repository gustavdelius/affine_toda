"""Item 3, check s3: exact rational arithmetic for the time sampling used in the
uniqueness test (Lean TimeSamples.sample, GridEvolution.ticks, CoherentTests.reciprocal_ext,
Schedule with a = dt(t_i) = 1/(t_i+1), N = t_i+1, M = w_i+2, M a = L).

  sample q t i = floor(t*(q_i+1)) + 1  ==  book k_i = floor(t/a_i)+1
Claims:
  S1  t < k a <= t + a for every mesh (so k a -> t, and k a < t+1 once a < 1)
  S2  for t = 1/(n+1), n >= 2: eventually k a <= 1/2 and k < N   (book proof of thm-full-vacuum)
  S3  for n = 1 (t = 1/2): k a > 1/2 at every mesh, so the density argument needs n >= 2;
      the Lean hypotheses are 'for all sufficiently large n', which is consistent
  S4  reciprocal approximation from below: floor(t(n+1))/(n+1) <= t and -> t (reciprocal_ext)
  S5  the explicit square meshes N_i = q(i+2), M_i = p(i+2) give M_i/N_i = p/q = L exactly,
      with w_i = M_i - 2 >= 0 and t_i = N_i - 1
"""
from fractions import Fraction as Fr
import math

ok_all = True
def rep(ok, msg):
    global ok_all; ok_all &= bool(ok); print(("PASS " if ok else "FAIL ") + msg)

p, q = 3, 2                      # L = 3/2
meshes = [q * (i + 2) for i in range(0, 400)]
ok1 = True; ok5 = True
for i, N in enumerate(meshes):
    Mx = p * (i + 2)
    ok5 &= Fr(Mx, N) == Fr(p, q) and Mx - 2 >= 0
    a = Fr(1, N)
    for t in [Fr(1, 3), Fr(2, 7), Fr(5, 11), Fr(13, 10), Fr(1, 2)]:
        k = math.floor(t * N) + 1
        ok1 &= (t < k * a <= t + a)
rep(ok1, "S1: t < k a <= t + a for 400 meshes and 5 rational times")
rep(ok5, "S5: N_i = q(i+2), M_i = p(i+2) give M a = L = p/q exactly")

ok2 = True; first = {}
for n in range(2, 30):
    t = Fr(1, n + 1)
    good = [N for N in meshes if (math.floor(t * N) + 1) * Fr(1, N) <= Fr(1, 2) and math.floor(t * N) + 1 < N]
    # eventually: all meshes beyond some index satisfy it
    idx = next(j for j in range(len(meshes)) if all(meshes[m] in good for m in range(j, len(meshes))))
    first[n] = meshes[idx]
    ok2 &= idx < len(meshes) - 10
rep(ok2, f"S2: for t=1/(n+1), n=2..29, eventually k a <= 1/2 and k < N (first good N for n=2,3,4: {first[2]},{first[3]},{first[4]})")
t = Fr(1, 2)
rep(all((math.floor(t * N) + 1) * Fr(1, N) > Fr(1, 2) for N in meshes), "S3: at t = 1/2 (n = 1) k a > 1/2 at every mesh, so n >= 2 is needed")

ok4 = True
for t in [Fr(0), Fr(1, 3), Fr(7, 5), Fr(22, 7)]:
    errs = []
    for n in range(1, 2000):
        s = Fr(math.floor(t * (n + 1)), n + 1)
        ok4 &= s <= t and t - s < Fr(1, n + 1) + Fr(0)
        errs.append(t - s)
    ok4 &= errs[-1] < Fr(1, 1000)
rep(ok4, "S4: floor(t(n+1))/(n+1) <= t, error < 1/(n+1)")
print("ALL PASS" if ok_all else "SOME FAIL")
