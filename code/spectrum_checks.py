"""Light checks (floating point evidence only, not certificates).

C1  phase bounds on B^3: G_nu(z_s) >= (s-1/4)pi (TE, zeros of psi_l)
    and G_nu(t_s) >= (s-3/4)pi (TM, zeros of psi_l'), nu = l + 1/2.
C2  pseudo-spectral Riesz majorant M: sum_l (2l+1) (lam - g_{l,m}^2)_+ with
    G_nu(g_{l,m}) = (2m-1) pi / 4, compared with 8 lam^{5/2} / (45 pi).
C3  C_Max tail threshold: 1 + (9 pi/4)(1/k + 1/k^2) < N(k*)/2W(k*).
C4  unit-period cube (0,pi)^3: TE_z count versus W_3 = pi k^3 / 6.
Usage: python3 spectrum_checks.py
"""
import math
from scipy.special import spherical_jn
from scipy.optimize import brentq

def G(nu, x):
    if x <= nu:
        return 0.0
    return math.sqrt(x * x - nu * nu) - nu * math.acos(nu / x)

def psi(l, x):
    return x * spherical_jn(l, x)

def dpsi(l, x):
    return spherical_jn(l, x) + x * spherical_jn(l, x, derivative=True)

def roots(f, a, b, h=0.02):
    out, x0, f0 = [], a, f(a)
    x = a + h
    while x <= b:
        f1 = f(x)
        if f0 == 0.0:
            out.append(x0)
        elif f0 * f1 < 0:
            out.append(brentq(f, x0, x, xtol=1e-14))
        x0, f0 = x, f1
        x += h
    return out

def c1(K=60.0, L=55):
    worst_te, worst_tm = (1e9, None), (1e9, None)
    for l in range(1, L + 1):
        nu = l + 0.5
        start = max(1e-3, math.sqrt(l * (l + 1)) - 0.01)
        z = roots(lambda x: psi(l, x), start, K)
        t = roots(lambda x: dpsi(l, x), start, K)
        for s, zz in enumerate(z, 1):
            m = G(nu, zz) - (s - 0.25) * math.pi
            if m < worst_te[0]:
                worst_te = (m, (l, s, zz))
        for s, tt in enumerate(t, 1):
            m = G(nu, tt) - (s - 0.75) * math.pi
            if m < worst_tm[0]:
                worst_tm = (m, (l, s, tt))
    return worst_te, worst_tm

def pseudo(K):
    ev = []
    l = 1
    while l + 0.5 < K:
        nu = l + 0.5
        m = 1
        while True:
            target = (2 * m - 1) * math.pi / 4
            if G(nu, K) <= target:
                break
            g = brentq(lambda x: G(nu, x) - target, nu, K, xtol=1e-13)
            ev.append((g * g, 2 * l + 1))
            m += 1
        l += 1
    ev.sort()
    return ev

def c2(K=300.0):
    ev = pseudo(K)
    worst = (0.0, None)
    k = 1.0
    while k <= K:
        lam = k * k
        r = sum(w * (lam - e) for e, w in ev if e < lam)
        ber = 8 * lam ** 2.5 / (45 * math.pi)
        q = r / ber
        if q > worst[0]:
            worst = (q, k)
        k += 0.05 if k < 30 else 0.5
    return worst

def c3(target=1.0810236737853731):
    k = 1.0
    while 1 + (9 * math.pi / 4) * (1 / k + 1 / k ** 2) >= target:
        k += 0.01
    return k

def c4(K=40):
    best = (0.0, None)
    pts = []
    for m in range(K + 1):
        for n in range(K + 1):
            if m == 0 and n == 0:
                continue
            for p in range(1, K + 1):
                v = m * m + n * n + p * p
                if v < K * K:
                    pts.append(v)
    pts.sort()
    viol = 0
    for i, v in enumerate(pts):
        # just above eigenvalue v: count is i+1 (ties handled by last index)
        if i + 1 < len(pts) and pts[i + 1] == v:
            continue
        k = math.sqrt(v)
        w = math.pi * k ** 3 / 6
        if i + 1 > w:
            viol += 1
            if (i + 1) / w > best[0]:
                best = ((i + 1) / w, (v, i + 1, w))
    return viol, best, len(pts)

if __name__ == "__main__":
    print("C1 worst TE margin, worst TM margin:", c1())
    print("C2 max pseudo Riesz / Berezin on [1,300]:", c2())
    print("C3 tail threshold k:", c3())
    print("C4 cube TE_z violations (count, worst ratio, total):", c4())

def c5(K=150):
    """Cube (0,pi)^3 TE_z Riesz mean versus pi lam^{5/2} / 15 (exact integer sums)."""
    from collections import Counter
    cnt = Counter()
    for m in range(K + 1):
        for n in range(K + 1):
            if m == 0 and n == 0:
                continue
            for p in range(1, K + 1):
                v = m * m + n * n + p * p
                if v < K * K:
                    cnt[v] += 1
    vals = sorted(cnt)
    first, worst, N, S = None, (0.0, None), 0, 0
    for i, v in enumerate(vals):
        N += cnt[v]
        S += cnt[v] * v
        lam = vals[i + 1] if i + 1 < len(vals) else K * K
        r = N * lam - S          # R1 at lam (piecewise linear, max ratio checked at nodes)
        q = r / (math.pi * lam ** 2.5 / 15)
        if q > 1 and first is None:
            first = lam
        if q > worst[0]:
            worst = (q, lam)
    return first, worst

if __name__ == "__main__":
    print("C5 cube TE_z Riesz first violation lam, worst ratio:", c5())
