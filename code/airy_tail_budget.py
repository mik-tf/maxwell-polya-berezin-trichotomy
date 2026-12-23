"""Airy tail budget for the Maxwell Berezin bound on the unit ball.

Floating point throughout (no interval arithmetic): this evaluates the constants of
the written proof and spot checks its inequalities. It is evidence for the numbers,
not a rigorous certificate of them. Run: python3 airy_tail_budget.py
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ai_zeros, spherical_jn

PI = np.pi
Y1 = 60.0                      # finite Airy range / analytic tail split

a, ap, _, _ = ai_zeros(140)
yz = np.sort(np.concatenate([-a, -ap]))
CP, CQ = 8 / (15 * PI), 16 / (105 * PI)


def PQ(y):
    d = np.clip(y[:, None] - yz[None, :], 0, None)
    return d.sum(1) - CP * y**2.5, (d**2).sum(1) / 2 - CQ * y**3.5


# Tail constants for y >= Y1 (Lemma "Airy counting", explicit remainders)
fud = 1.001                    # covers the 1 + O(y^-3) factors at y >= 60
tail_p = PI / 48 - 1 / (12 * PI) + fud * (0.1584 + 0.125) / Y1**1.5 + 0.2 / Y1**3
tail_c = 1 / (6 * PI) + fud * (0.3167 + 0.1584) / Y1**1.5 + 0.2 / Y1**3

edges = np.concatenate([yz[yz < Y1], [Y1]])
pe, ce, qmax = [], [], -1.0
for lo, hi in zip(edges[:-1], edges[1:]):
    y = np.linspace(lo, hi, 400)
    P, Q = PQ(y)
    pe.append((np.sqrt(y) * P).max()); ce.append((-Q / np.sqrt(y)).max()); qmax = max(qmax, Q.max())
# decreasing step envelopes: value on y >= edges[i]
pe = np.maximum.accumulate(np.array(pe + [tail_p])[::-1])[::-1]
ce = np.maximum.accumulate(np.array(ce + [tail_c])[::-1])[::-1]
tau = 2 / 3 * edges**1.5


def B(al):
    T = np.tan(al)
    return 1 + 3 * (T - al) * (T * T - 1) / T**3 if T > 1e-2 else 1.6 * T * T


J = quad(lambda x: 2 * np.cos(x) * B(x), 0, PI / 2, epsabs=1e-12)[0]


def excess(k):
    """Upper bound for the sum over modes of (2l+1) D_l(k)."""
    tot = pe[-1] * 4 * k**3 + ce[-1] * (J * k**3 + 4 * k * k)
    for i in range(1, len(edges)):
        S = min((3 * tau[i] * k * k) ** (1 / 3), k)
        n2 = min(S * S + k + 0.25, k * k)
        tot += (pe[i - 1] - pe[i]) * 4 * k * k * np.sqrt(n2)
        cq = 4 * k**3 if S > 0.9 * k else min(1.6 * k * k * S * n2 / (k * k - S * S), 4 * k**3)
        tot += (ce[i - 1] - ce[i]) * cq
    return tot


def saving(k):
    return 8 / (9 * PI) * k**3 - 4 / (15 * PI) * k**2.5 - 0.55 * k * k


def margin(k):
    return (saving(k) - excess(k)) / k**3


def smooth(k):
    s = 0.0
    for l in range(1, int(k) + 1):
        L = l * (l + 1.0)
        if L >= k * k: break
        G = lambda t: np.sqrt(max(t * t - L, 0)) - np.sqrt(L) * np.arccos(min(1, np.sqrt(L) / t))
        s += (2 * l + 1) * quad(lambda t: 4 / PI * t * G(t), np.sqrt(L), k)[0]
    return s


def true_riesz(k):
    s, x = 0.0, np.arange(0.5, k + 0.02, 0.02)
    worst = -9.0
    for l in range(1, int(k) + 1):
        L = l * (l + 1.0)
        psi = lambda t: t * spherical_jn(l, t)
        dps = lambda t: spherical_jn(l, t) + t * spherical_jn(l, t, True)
        r = 0.0
        for f in (psi, dps):
            v = f(x)
            for i in np.nonzero(v[:-1] * v[1:] < 0)[0]:
                z = brentq(f, x[i], x[i + 1])
                if z < k and z * z > L * (1 - 1e-9): r += k * k - z * z
        s += (2 * l + 1) * r
        if r > 0:                                 # per mode check of the D bound
            G = lambda t: np.sqrt(t * t - L) - np.sqrt(L) * np.arccos(np.sqrt(L) / t)
            sm = quad(lambda t: 4 / PI * t * G(t), np.sqrt(L), k)[0]
            y = (1.5 * G(k)) ** (2 / 3)
            j = max(np.searchsorted(edges, y, "right") - 1, 0)
            w = 2 * k * k / np.sqrt(k * k - L)
            worst = max(worst, (r - sm) / (w * (pe[j] + ce[j] * B(np.arccos(np.sqrt(L) / k)) / 2)))
    return s, worst


if __name__ == "__main__":
    print("tail_p %.6f tail_c %.6f J %.8f max Q (y>=y_1) %.3e" % (tail_p, tail_c, J, qmax))
    print("limit margin %.6f" % (8 / (9 * PI) - 4 * tail_p - tail_c * J))
    K = brentq(margin, 20, 1e5)
    print("margin zero at k = %.3f" % K)
    for k in (np.ceil(K), 220, 300, 500, 1000, 1e4):
        print("  k=%7g margin/k^3 = %.6f" % (k, margin(k)))
    g = np.linspace(20, 5000, 1500); m = np.array([margin(k) for k in g])
    print("margin/k^3 increasing on grid:", bool((np.diff(m) >= -1e-12).all()))
    for k in (15.3, 30.7, 45.2):
        W = 8 * k**5 / (45 * PI); R, worst = true_riesz(k); sm = smooth(k)
        print("k=%g true deficit/k^3 %.4f; smooth ok %s; worst mode ratio D/bound %.4f; sum ok %s"
              % (k, (W - R) / k**3, sm <= W - saving(k), worst, R <= sm + excess(k)))
