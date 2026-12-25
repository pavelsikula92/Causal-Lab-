"""R0 (branch R, decides nothing): the 3+1 characteristic (diamond) identity in the continuum.
For a free massless field and any w < v, with the frame of the axis w -> v (tau = proper time, s the radius on the
future light cone of w), F(s) = s * M_s, M_s the mean of phi over the 2-sphere of radius s at time t_w + s around the
axis, gives
    phi(v) = dF/ds at s = tau/2        (data only near the equator sphere of the diamond D(w, v); the derivative is
                                        along the null generators, tangential to the data surface)
Checked here on an exact non-symmetric solution: a spherical pulse phi = [g(r - t) - g(r + t)] / r centred at c,
with w and v off that centre."""
import numpy as np

g = lambda x: np.exp(-x * x / 0.3)
c = np.array([0.7, -0.4, 0.2])


def phi(x, t):
    r = np.linalg.norm(x - c, axis=-1)
    return (g(r - t) - g(r + t)) / np.maximum(r, 1e-12)


# sphere quadrature (Fibonacci points)
n = 20000
k = np.arange(n) + 0.5
th = np.arccos(1 - 2 * k / n); ph = np.pi * (1 + 5 ** 0.5) * k
U = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], 1)


def F(s, xw, tw):
    return s * phi(xw + s * U, tw + s).mean()


for xw, tw, tau in ((np.array([0.0, 0.0, 0.0]), 0.5, 1.6), (np.array([1.1, 0.3, -0.5]), 0.2, 2.4),
                    (np.array([-0.6, 0.9, 0.4]), 1.0, 0.9)):
    s0, h = tau / 2, 1e-4
    lhs = (F(s0 + h, xw, tw) - F(s0 - h, xw, tw)) / (2 * h)
    rhs = phi(xw[None], tw + tau)[0]
    print(f"w at t {tw}, tau {tau}: dF/ds(tau/2) = {lhs:+.6f}, phi(v) = {rhs:+.6f}, diff {lhs - rhs:+.1e}")
