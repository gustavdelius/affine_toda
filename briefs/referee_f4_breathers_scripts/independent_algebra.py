import sympy as s

w, j = s.symbols('w j')
T = 6*w + s.Rational(3, 2)
Hs = 2*T/w
Hb = 2*T/(w + s.Rational(1, 2))
checks = {
    'reciprocal CDS relation': s.factor(1/Hs + 1/Hb - s.Rational(1, 6)),
    'Hs closed form': s.factor(Hs - (12 + 3/w)),
    'Hb closed form': s.factor(Hb - (12 - 3/(w+s.Rational(1,2)))),
}
for name, value in checks.items():
    print(('PASS' if value == 0 else 'FAIL') + ': ' + name + ' = ' + str(value))

# General lift family reported in the chapter; test whether it leaves the
# self-fusion pole at 2pi/3 and whether the 27 singlet-derived breather shifts.
Tj = 6*w + s.Rational(3, 2) + 6*j
zero27j = 4*w + 1 + 4*j
print('self-fusion angle t/T =', s.factor(zero27j/Tj))
print('breather sine argument s/T for fixed t=T-1 =', s.factor(1/Tj))
