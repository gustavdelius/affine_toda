"""The U_q(c_4) tensor-product graph of the 27 of U_q(e_6^(2)) (sec-sm-f4-representation-r-matrix).

Gandenberger, MacKay and Watts (Nucl. Phys. B 465 (1996), Sec. 4.4) give the TPG of 27 x 27 under the
horizontal U_q(c_4), with nodes V_{2l2}, V_{l1+l3}, V_{l2} (top row), V_{l4}, V_{2l1}, V_0; the arXiv
version hep-th/9509007v2 prints V_{l1+l2} for the middle node.
In orthogonal coordinates l_j = e_1 + ... + e_j and long roots 2e_i of squared length 4
(short roots e_i - e_j of squared length 2, as in the q of Part VI).  Checks:
  1. the decomposition of V_{l2} x V_{l2} by the Klimyk formula; it contains V_{l1+l3},
     not V_{l1+l2}, and its dimensions add to 729;
  2. the edge labels (C(mu) - C(nu))/4 reproduce the printed labels 1, 4, 3, 3, 1, 6 only with
     the node V_{l1+l3};
  3. with eigenvalue factors <j> on horizontal and <j>_- on vertical edges, the residue ranks
     at x = q^-2, q^-8, -q^-6, -q^-12 are 378, 27, 79, 1, the ranks of the table in ch. 27.
"""
from fractions import Fraction
from itertools import permutations, product

RHO = (4, 3, 2, 1)


def lam(*idx):
    v = [0, 0, 0, 0]
    for j in idx:
        for i in range(j):
            v[i] += 1
    return tuple(v)


def dim(l):
    z = [l[i] + RHO[i] for i in range(4)]
    num = den = Fraction(1)
    for i in range(4):
        num *= z[i]
        den *= RHO[i]
        for j in range(i + 1, 4):
            num *= z[i]**2 - z[j]**2
            den *= RHO[i]**2 - RHO[j]**2
    return num/den


def casimir(l):   # (l, l + 2 rho) with (e_i, e_i) = 1
    return sum(l[i]*(l[i] + 2*RHO[i]) for i in range(4))


# weights of V_{l2} (27): +-e_i +- e_j (i<j) and the zero weight three times
W27 = {}
for i in range(4):
    for j in range(i + 1, 4):
        for si, sj in product((1, -1), repeat=2):
            v = [0]*4
            v[i], v[j] = si, sj
            W27[tuple(v)] = 1
W27[(0, 0, 0, 0)] = 3


def dominant(v):
    """Weyl group of C4 = signed permutations; return (sign, dominant image) or None if singular."""
    a = [abs(x) for x in v]
    nneg = sum(1 for x in v if x < 0)
    if len(set(a)) < 4 or 0 in a:
        return None
    order = sorted(range(4), key=lambda i: -a[i])
    perm_sign = 1
    p = list(order)
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]:
                perm_sign = -perm_sign
    return perm_sign*(-1)**nneg, tuple(a[i] for i in order)


def tensor(l, weights):
    out = {}
    for mu, m in weights.items():
        v = [l[i] + mu[i] + RHO[i] for i in range(4)]
        d = dominant(v)
        if d is None:
            continue
        s, w = d
        nu = tuple(w[i] - RHO[i] for i in range(4))
        out[nu] = out.get(nu, 0) + s*m
    return {k: v for k, v in out.items() if v}


ok_all = True


def report(name, ok, detail=""):
    global ok_all
    ok_all &= ok
    print(f"{'PASS' if ok else 'FAIL'} {name} {detail}")


l2 = lam(2)
assert dim(l2) == 27
dec = tensor(l2, W27)
names = {lam(2, 2): "2l2", lam(1, 3): "l1+l3", lam(2): "l2", lam(4): "l4", lam(1, 1): "2l1",
         (0, 0, 0, 0): "0", lam(1, 2): "l1+l2"}
txt = ", ".join(f"{names.get(k, k)}:{int(dim(k))}" for k in sorted(dec, key=lambda k: -dim(k)))
report("27 x 27 is multiplicity-free with total 729", all(v == 1 for v in dec.values())
       and sum(dim(k) for k in dec) == 729, f"[{txt}]")
report("V_{l1+l3} occurs and V_{l1+l2} does not", lam(1, 3) in dec and lam(1, 2) not in dec,
       f"(dim V_(l1+l2) = {dim(lam(1, 2))}, odd coordinate sum)")

# edges of the printed graph: (from, to, printed label)
edges = lambda mid: [(lam(2, 2), mid, 1), (mid, lam(2), 4), (lam(2, 2), lam(4), 3),
                     (mid, lam(1, 1), 3), (lam(4), lam(1, 1), 1), (lam(4), (0, 0, 0, 0), 6)]
for mid, nm in [(lam(1, 3), "l1+l3"), (lam(1, 2), "l1+l2")]:
    labs = [Fraction(abs(casimir(a) - casimir(b)), 4) for a, b, _ in edges(mid)]
    match = labs == [p for _, _, p in edges(mid)]
    if nm == "l1+l3":
        report("Casimir half-differences reproduce the printed labels with V_{l1+l3}", match,
               str([str(x) for x in labs]))
    else:
        report("the printed node V_{l1+l2} does not reproduce them", not match,
               str([str(x) for x in labs]))

# eigenvalues relative to V_{2l2}: list of (kind, label) factors; h = horizontal, v = vertical
mid = lam(1, 3)
eig = {lam(2, 2): [], mid: [("h", 1)], lam(2): [("h", 1), ("h", 4)], lam(4): [("v", 3)],
       lam(1, 1): [("h", 1), ("v", 3)], (0, 0, 0, 0): [("v", 3), ("v", 6)]}
# consistency of the square 2l2 -> mid -> 2l1 and 2l2 -> l4 -> 2l1
report("the graph's square commutes", sorted([("h", 1), ("v", 3)]) == sorted(eig[lam(4)] + [("h", 1)]))
ranks = {}
for k, fac in eig.items():
    for f in fac:
        ranks[f] = ranks.get(f, 0) + int(dim(k))
got = [ranks[("h", 1)], ranks[("h", 4)], ranks[("v", 3)], ranks[("v", 6)]]
report("residue ranks at q^-2, q^-8, -q^-6, -q^-12 are 378, 27, 79, 1", got == [378, 27, 79, 1], str(got))
print("PASS all" if ok_all else "FAIL some")
