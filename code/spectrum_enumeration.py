"""Floating-point enumeration of the Maxwell spectrum of the unit ball for k <= KMAX.

Roots of x j_l(x) (TE) and of (x j_l(x))' (TM) are bracketed on a grid of step 1/2
(consecutive roots of one family are more than 2 apart), refined by bisection, and
checked against interlacing: first root TM, then strictly alternating TE, TM, ...
Evidence only: no interval arithmetic.
"""
import sys
import numpy as np
from scipy.special import spherical_jn as j

KMAX = float(sys.argv[1]) if len(sys.argv) > 1 else 400.0


def te(l, x):
    return j(l, x)


def tm(l, x):
    return j(l, x) + x * j(l, x, derivative=True)


def roots(f):
    ls, lo, hi = [], [], []
    for l in range(1, int(KMAX) + 1):
        a = np.sqrt(l * (l + 1.0))  # no root of either family below this point
        if a >= KMAX:
            break
        g = np.append(np.arange(a, KMAX, 0.5), KMAX)
        s = f(l, g) > 0
        i = np.nonzero(s[1:] != s[:-1])[0]
        ls += [l] * len(i)
        lo += list(g[i])
        hi += list(g[i + 1])
    ls, lo, hi = np.array(ls), np.array(lo), np.array(hi)
    s0 = f(ls, lo) > 0
    for _ in range(50):
        m = (lo + hi) / 2
        same = (f(ls, m) > 0) == s0
        lo, hi = np.where(same, m, lo), np.where(same, hi, m)
    return ls, (lo + hi) / 2


le, xe = roots(te)
lm, xm = roots(tm)
for l in range(1, int(KMAX) + 1):
    a, b = xm[lm == l], xe[le == l]
    assert len(a) - len(b) in (0, 1), l
    assert np.all(a[:len(b)] < b) and np.all(b[:len(a) - 1] < a[1:]), l

for c in (88.3, 220.0, KMAX):
    if c <= KMAX:
        e, m = int((xe < c).sum()), int((xm < c).sum())
        print(f"distinct roots below {c}: TE {e}, TM {m}, total {e + m}")

x = np.concatenate([xe, xm])
w = 2 * np.concatenate([le, lm]) + 1
o = np.argsort(x)
x, w = x[o], w[o]
N = np.cumsum(w)
W = 2 * x**3 / (9 * np.pi)            # W_3 for scalar functions; Maxwell uses 2 W
r = N / (2 * W)
i = int(np.argmax(r))
print(f"N(KMAX) = {N[-1]}, roots with N(k) > 2 W_3: {int((r > 1).sum())}")
print(f"max N/(2 W_3) = {r[i]:.8f} at k = {x[i]:.8f}, N = {N[i]}")

# On a gap [a, b) with N and S = sum of k_j^2 fixed, (N k^2 - S)/k^5 has its only
# critical point (a maximum) at k^2 = 5 S / (3 N).
S = np.cumsum(w * x**2)
a, b = x, np.append(x[1:], KMAX)
c = np.clip(np.sqrt(5 * S / (3 * N)), a, b)
q = (N * c**2 - S) / (8 * c**5 / (45 * np.pi))
for lim in (220.0, KMAX):
    if lim <= KMAX:
        t = np.where(a < lim, q, 0)
        n = int(np.argmax(t))
        print(f"max Riesz ratio for k <= {lim}: {t[n]:.6f} at k = {c[n]:.4f}")
