"""
Development (decides nothing): the Einstein-Hilbert density along the exponential metric
ds^2 = -e^{2L} dt^2 + e^{-2L} dx^2 (static, L = L(x, y, z)), symbolic. f81b_dev section 25.
Result: sqrt(-g) R = 2 lap L - 2 |grad L|^2 exactly, i.e. quadratic in L plus a total derivative: no cubic or higher
static term. Usage: python3 diag/eh_expmetric.py   (needs sympy; development only)
"""
import sympy as sp

t, x, y, z = sp.symbols("t x y z")
X = [t, x, y, z]
L = sp.Function("L")(x, y, z)
g = sp.diag(-sp.exp(2 * L), sp.exp(-2 * L), sp.exp(-2 * L), sp.exp(-2 * L))
gi = g.inv()
n = 4
Gam = [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                         for d in range(n)) / 2) for c in range(n)] for b in range(n)] for a in range(n)]


def ric(b, c):
    return sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
               + sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for d in range(n)) for a in range(n))


R = sum(gi[b, c] * ric(b, c) for b in range(n) for c in range(n))
sqrtg = sp.exp(-2 * L)          # sqrt(-det g) = sqrt(e^{2L} e^{-6L})
dens = sp.simplify(sp.expand(sqrtg * R))
grad2 = sum(sp.diff(L, v) ** 2 for v in (x, y, z))
lap = sum(sp.diff(L, v, 2) for v in (x, y, z))
print("sqrt(-g) R =", dens)
print("minus (2 lap L - 2 |grad L|^2):", sp.simplify(dens - (2 * lap - 2 * grad2)))
