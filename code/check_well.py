"""Optional finite-difference check of Toda.Well.poschl_teller.

The Lean proof has no numerical inputs. Run with Python 3, NumPy and SciPy.
"""
from math import erf, exp, sqrt

import numpy as np
from scipy.linalg import eigvalsh_tridiagonal


def box_difference(mass, width, time, n):
    """Three-point Laplacian on n interior points with Dirichlet endpoints."""
    # Use a box extending through at least 16 decay lengths on each side.
    radius = 16 / width + 6 * sqrt(time)
    dx = 2 * radius / (n + 1)
    x = np.linspace(-radius, radius, n + 2)[1:-1]
    off = np.full(n - 1, -dx**-2)
    free = np.full(n, 2 * dx**-2 + mass**2)
    well = free - 2 * width**2 / np.cosh(width * x)**2
    # At most 2*n*exp(-40) from omitted eigenvalues of the two finite matrices.
    def heat(diagonal):
        vals = eigvalsh_tridiagonal(diagonal, off, select="v",
                                    select_range=(-np.inf, 40 / time))
        return np.exp(-time * vals).sum()
    return heat(well) - heat(free)


def check(mass, w, time):
    width = mass * w
    exact = exp(-time * mass**2 * (1 - w**2)) * erf(width * sqrt(time))
    values = [box_difference(mass, width, time, n) for n in (511, 1023, 2047)]
    errors = [abs(x - exact) for x in values]
    extrapolated = (4 * values[-1] - values[-2]) / 3
    delta = abs(extrapolated - exact)
    ok = all(b < 0.35 * a for a, b in zip(errors, errors[1:])) and delta < 2e-6
    print("PASS" if ok else "FAIL", f"M={mass} w={w} t={time}",
          f"exact={exact:.10f} extrapolated={extrapolated:.10f}",
          f"errors={errors[0]:.3g},{errors[1]:.3g},{errors[2]:.3g}",
          f"extrapolated error={delta:.3g}")
    return ok


if __name__ == "__main__":
    cases = [(1.0, 1.0, 1.0), (2.0, 0.5, 0.4), (1.25, 0.6, 1.6), (2.0, 0.9, 0.6)]
    results = [check(*args) for args in cases]
    raise SystemExit(0 if all(results) else 1)
