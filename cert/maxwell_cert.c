/* maxwell_cert.c: finite certificate for the Maxwell Berezin bound on the unit ball.
 *
 * Integer arithmetic only. Every real number is enclosed in [lo, hi], where lo and hi are 512-bit
 * two's complement integers scaled by 2^-256 and rounded outwards. There is no floating point and
 * no libm. Any overflow, undecided sign or failed check prints FAIL and exits with status 1.
 *
 * Part A  every zero of psi_l (TE) and psi_l' (TM), l >= 1, below K = 220, psi_l(x) = x j_l(x).
 *   Completeness. Let psi = rho sin(th), psi' = rho cos(th). Then th' = cos^2 + q sin^2 with
 *   q = 1 - l(l+1)/x^2 < 1, so th' <= 1. For x > sqrt(l(l+1)) also th' > 0. For x <= sqrt(l(l+1))
 *   psi and psi' are positive (Lemma 1), so th stays in (0, pi/2). On a cell of length 1 < pi/2
 *   the angle therefore meets at most one multiple of pi/2, always upwards. The signs of
 *   (psi, psi') at the integers l, l+1, ..., 220 give the quadrant of th, hence the exact number
 *   of zeros in each cell and the type of each. If l(l+1) >= 220^2 (l >= 220) there is no zero.
 * Part B  Riesz mean. With the lower ends a_i of the root brackets, R(lam) <= N lam - S between
 *   consecutive a_i^2. (N lam - S) / lam^{5/2} has one critical point, a maximum, at
 *   lam = 5S/(3N), so one evaluation per gap gives the maximum over the gap.
 * Part C  sup of N_Max / (2 W_3) below k = 88.3, and the elementary bound beyond.
 * Part D  Airy zeros below 60, the envelopes of Lemma 3, J = 29 - 30 G, and the tail budget.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64;
typedef unsigned __int128 u128;

#define W 8
typedef struct { u64 w[W]; } Z;
typedef struct { Z lo, hi; } I;

static void die(const char *m) { printf("FAIL: %s\n", m); exit(1); }

/* ---------- signed 512-bit integers ---------- */
static int neg(const Z *a) { return (int)(a->w[W - 1] >> 63); }
static int isz(const Z *a) { u64 o = 0; for (int i = 0; i < W; i++) o |= a->w[i]; return o == 0; }
static Z zero(void) { Z r; memset(&r, 0, sizeof r); return r; }
static Z addw(Z a, Z b) {
    Z r; u128 c = 0;
    for (int i = 0; i < W; i++) { c += (u128)a.w[i] + b.w[i]; r.w[i] = (u64)c; c >>= 64; }
    return r;
}
static Z add(Z a, Z b) {
    Z r = addw(a, b);
    if (neg(&a) == neg(&b) && neg(&r) != neg(&a)) die("add overflow");
    return r;
}
static Z ulp(void) { Z r = zero(); r.w[0] = 1; return r; }
static Z negz(Z a) {
    for (int i = 0; i < W; i++) a.w[i] = ~a.w[i];
    a = addw(a, ulp());
    return a;
}
static Z sub(Z a, Z b) { return add(a, negz(b)); }
static Z absz(Z a) { return neg(&a) ? negz(a) : a; }
static int cmp(Z a, Z b) { Z d = sub(a, b); return neg(&d) ? -1 : (isz(&d) ? 0 : 1); }
/* give a magnitude its sign and round it: rem says that the magnitude was truncated */
static Z fin(Z m, int ng, int rem, int up) {
    if (neg(&m)) die("magnitude overflow");
    if (ng) { if (rem && !up) m = add(m, ulp()); return negz(m); }
    if (rem && up) m = add(m, ulp());
    return m;
}
static void mul_full(const Z *a, const Z *b, u64 p[2 * W]) {
    memset(p, 0, 2 * W * sizeof(u64));
    for (int i = 0; i < W; i++) {
        u128 c = 0;
        if (!a->w[i]) continue;
        for (int j = 0; j < W; j++) {
            c += (u128)a->w[i] * b->w[j] + p[i + j];
            p[i + j] = (u64)c; c >>= 64;
        }
        p[i + W] = (u64)c;
    }
}
static Z mulz(Z a, Z b, int up) {
    int ng = neg(&a) ^ neg(&b);
    u64 p[2 * W]; Z r;
    a = absz(a); b = absz(b);
    mul_full(&a, &b, p);
    if (p[12] | p[13] | p[14] | p[15]) die("mul overflow");
    for (int i = 0; i < W; i++) r.w[i] = p[i + 4];
    return fin(r, ng, (p[0] | p[1] | p[2] | p[3]) != 0, up);
}
/* a * m / d for word-sized m, d */
static Z muldiv(Z a, u64 m, u64 d, int up) {
    int ng = neg(&a);
    u64 t[W + 1]; u128 c = 0; Z r;
    a = absz(a);
    for (int i = 0; i < W; i++) { c += (u128)a.w[i] * m; t[i] = (u64)c; c >>= 64; }
    t[W] = (u64)c;
    if (t[W] >= d) die("muldiv overflow");
    u64 rem = t[W];
    for (int i = W - 1; i >= 0; i--) {
        u128 n = ((u128)rem << 64) | t[i];
        r.w[i] = (u64)(n / d); rem = (u64)(n % d);
    }
    return fin(r, ng, rem != 0, up);
}
/* a / b by binary long division of |a| 2^256 by |b| */
static Z divz(Z a, Z b, int up) {
    int ng = neg(&a) ^ neg(&b);
    if (isz(&b)) die("division by zero");
    a = absz(a); b = absz(b);
    Z r = zero(), q = zero();
    for (int i = W * 64 + 255; i >= 0; i--) {
        int bit = i >= 256 ? (int)((a.w[(i - 256) / 64] >> ((i - 256) % 64)) & 1) : 0;
        r = addw(r, r); r.w[0] |= (u64)bit;            /* r < 2 b < 2^512, unsigned */
        int ge = 1;
        for (int j = W - 1; j >= 0; j--) if (r.w[j] != b.w[j]) { ge = r.w[j] > b.w[j]; break; }
        if (ge) {
            r = addw(r, negz(b));
            if (i >= W * 64 - 1) die("div overflow");
            q.w[i / 64] |= (u64)1 << (i % 64);
        }
    }
    return fin(q, ng, !isz(&r), up);
}
/* floor(sqrt) in the scaled sense: the largest r with r^2 <= a 2^256 */
static Z sqrtz(Z a, int up) {
    if (neg(&a)) die("sqrt of a negative number");
    Z r = zero(); u64 p[2 * W], t[2 * W];
    memset(t, 0, sizeof t);
    for (int i = 0; i < W; i++) t[i + 4] = a.w[i];
    int exact = 0;
    for (int i = 383; i >= 0; i--) {
        r.w[i / 64] |= (u64)1 << (i % 64);
        mul_full(&r, &r, p);
        int c = 0;
        for (int j = 2 * W - 1; j >= 0; j--) if (p[j] != t[j]) { c = p[j] > t[j] ? 1 : -1; break; }
        if (c > 0) r.w[i / 64] &= ~((u64)1 << (i % 64));
        if (c == 0) { exact = 1; break; }
    }
    return fin(r, 0, !exact && !isz(&a), up);
}

/* ---------- intervals ---------- */
static I mk(Z lo, Z hi) { I r; r.lo = lo; r.hi = hi; if (cmp(lo, hi) > 0) die("empty interval"); return r; }
static I ii(int64_t n) {
    Z r = zero(); r.w[4] = n < 0 ? (u64)(-n) : (u64)n;
    if (n < 0) r = negz(r);
    return mk(r, r);
}
/* v 2^-s with 0 <= s <= 128 */
static I dy(u128 v, int s) {
    Z r = zero(); int pos = 256 - s, q = pos / 64, b = pos % 64;
    u64 lo = (u64)v, hi = (u64)(v >> 64);
    r.w[q] = lo << b;
    r.w[q + 1] = (hi << b) | (b ? lo >> (64 - b) : 0);
    r.w[q + 2] = b ? hi >> (64 - b) : 0;
    return mk(r, r);
}
static I iadd(I a, I b) { return mk(add(a.lo, b.lo), add(a.hi, b.hi)); }
static I ineg(I a) { return mk(negz(a.hi), negz(a.lo)); }
static I isub(I a, I b) { return iadd(a, ineg(b)); }
static I imul(I a, I b) {
    if (!neg(&a.lo) && !neg(&b.lo)) return mk(mulz(a.lo, b.lo, 0), mulz(a.hi, b.hi, 1));
    Z x[2] = { a.lo, a.hi }, y[2] = { b.lo, b.hi }, lo = zero(), hi = zero();
    for (int i = 0; i < 4; i++) {
        Z d = mulz(x[i & 1], y[i >> 1], 0), u = mulz(x[i & 1], y[i >> 1], 1);
        if (!i || cmp(d, lo) < 0) lo = d;
        if (!i || cmp(u, hi) > 0) hi = u;
    }
    return mk(lo, hi);
}
static I imd(I a, u64 m, u64 d) { return mk(muldiv(a.lo, m, d, 0), muldiv(a.hi, m, d, 1)); }
static I idiv(I a, I b) {
    if (neg(&b.lo) || isz(&b.lo)) die("divisor not positive");
    return mk(divz(a.lo, neg(&a.lo) ? b.lo : b.hi, 0), divz(a.hi, neg(&a.hi) ? b.hi : b.lo, 1));
}
static I isqrt(I a) { return mk(sqrtz(a.lo, 0), sqrtz(a.hi, 1)); }
static I pm(Z m) { m = absz(m); return mk(negz(m), m); }
static I fr(int64_t n, u64 d) { return imd(ii(n), 1, d); }
static int sgn(I a) { /* 0 means undecided */
    if (!neg(&a.lo) && !isz(&a.lo)) return 1;
    if (neg(&a.hi)) return -1;
    return 0;
}
static int lt(I a, I b) { return cmp(a.hi, b.lo) < 0; }           /* certainly a < b */
static I pt(Z a) { return mk(a, a); }
static I iabs(I a) {
    int s = sgn(a);
    if (s > 0) return a;
    if (s < 0) return ineg(a);
    Z x = absz(a.lo), y = absz(a.hi);
    return mk(zero(), cmp(x, y) > 0 ? x : y);
}
/* decimal output, rounded down (up = 0) or up (up = 1) */
static void prz(Z a, int dig, int up) {
    int ng = neg(&a), away = ng ? !up : up;
    a = absz(a);
    Z half = zero();
    if (away) {                                       /* add 10^-dig - ulp, then truncate */
        half.w[4] = 1;
        for (int i = 0; i < dig; i++) half = muldiv(half, 1, 10, 1);
        a = add(a, sub(half, ulp()));
    }
    if (a.w[5] | a.w[6] | a.w[7]) die("print range");
    printf("%s%llu.", ng ? "-" : "", (unsigned long long)a.w[4]);
    for (int i = 0; i < dig; i++) {
        a.w[4] = 0; a = muldiv(a, 10, 1, 0);
        printf("%llu", (unsigned long long)a.w[4]);
    }
}
static void pr(const char *s, I a, int dig) {
    printf("%s [", s); prz(a.lo, dig, 0); printf(", "); prz(a.hi, dig, 1); printf("]\n");
}

/* ---------- constants and elementary functions ---------- */
static I PI;
static I atan_inv(u64 n) {                            /* arctan(1/n), alternating series */
    I t = fr(1, n), s = t;
    for (u64 j = 3; j < 400; j += 2) {
        t = imd(t, 1, n * n);
        I u = imd(t, 1, j);
        s = (j / 2) & 1 ? isub(s, u) : iadd(s, u);
    }
    return iadd(s, pm(t.hi));
}
static I catalan(void) {                              /* sum (-1)^n/(2n+1)^2, remainder < next term */
    I s = ii(0); const u64 M = 1000000;
    for (u64 n = 0; n < M; n++) {
        I u = fr(1, (2 * n + 1) * (2 * n + 1));
        s = n & 1 ? isub(s, u) : iadd(s, u);
    }
    return iadd(s, pm(fr(1, (2 * M + 1) * (2 * M + 1)).hi));
}
#define XB 32                                         /* abscissae are X 2^-32 */
static void sincos_x(u64 X, I *s, I *c) {
    I t = dy(X, XB + 10), T = t, S = t, C = ii(1);    /* argument / 1024 < 1/4 */
    for (int j = 2; j <= 56; j++) {
        T = imd(imul(T, t), 1, (u64)j);
        I *d = j & 1 ? &S : &C;
        *d = (j / 2) & 1 ? isub(*d, T) : iadd(*d, T);
    }
    S = iadd(S, pm(T.hi)); C = iadd(C, pm(T.hi));
    for (int i = 0; i < 10; i++) {
        I q = imul(S, S), p = imul(S, C);
        S = iadd(p, p); C = isub(ii(1), iadd(q, q));
    }
    *s = S; *c = C;
}
/* signs of psi_l and psi_l' at X 2^-32, by the forward recurrence */
static void bessel_signs(int l, u64 X, int *sp, int *sd) {
    I a, b;                                           /* a = psi_{m-1}, b = psi_m */
    sincos_x(X, &b, &a);
    for (int m = 0; m < l; m++) {
        I n = isub(imd(b, (u64)(2 * m + 1) << XB, X), a);
        a = b; b = n;
    }
    *sp = sgn(b);
    *sd = sgn(isub(a, imd(b, (u64)l << XB, X)));
    if (!*sp || !*sd) die("undecided Bessel sign");
}
static int quadrant(int sp, int sd) { return sp > 0 ? (sd > 0 ? 0 : 1) : (sd < 0 ? 2 : 3); }

/* ---------- Part A ---------- */
#define KMAX 220
typedef struct { u64 X; int l, s, tm; } Root;         /* zero in (X, X+1) 2^-32 */
static Root R[20000];
static int nR;
static int rcmp(const void *a, const void *b) {
    const Root *p = a, *q = b;
    if (p->X != q->X) return p->X < q->X ? -1 : 1;
    if (p->l != q->l) return p->l - q->l;
    return p->tm - q->tm;
}
static void part_a(void) {
    int te = 0, tm = 0;
    FILE *f = fopen("roots.tsv", "w");
    if (!f) die("roots.tsv");
    fprintf(f, "l\ttype\ts\tX_lo (zero in (X_lo, X_lo + 1) / 2^32)\n");
    for (int l = 1; l * (l + 1) < KMAX * KMAX; l++) {
        int sp, sd, cs[2] = { 0, 0 };
        bessel_signs(l, (u64)l << XB, &sp, &sd);
        int q = quadrant(sp, sd);
        if (q) die("start quadrant");
        for (int n = l; n < KMAX; n++) {
            u64 a = (u64)n << XB, b = (u64)(n + 1) << XB;
            bessel_signs(l, b, &sp, &sd);
            int q1 = quadrant(sp, sd);
            if (q1 == q) continue;
            if (q1 != ((q + 1) & 3)) die("quadrant jump");
            while (b - a > 1) {
                u64 m = a + (b - a) / 2;
                bessel_signs(l, m, &sp, &sd);
                int qm = quadrant(sp, sd);
                if (qm == q) a = m; else if (qm == q1) b = m; else die("bisection quadrant");
            }
            int istm = !(q & 1);                      /* leaving quadrant 0 or 2: psi' = 0 */
            Root r = { a, l, ++cs[istm], istm };
            R[nR++] = r;
            fprintf(f, "%d\t%s\t%d\t%llu\n", l, istm ? "TM" : "TE", r.s, (unsigned long long)a);
            q = q1;
        }
        te += cs[0]; tm += cs[1];
        if (cs[1] - cs[0] < 0 || cs[1] - cs[0] > 1) die("interlacing");
    }
    fclose(f);
    printf("A: zeros below %d: TE %d, TM %d, total %d; every zero bracketed in width 2^-32\n", KMAX, te, tm, nR);
    qsort(R, (size_t)nR, sizeof(Root), rcmp);
    pr("A: first eigenvalue k_1 in", iadd(dy(R[0].X, XB), mk(zero(), dy(1, XB).hi)), 9);
}

/* ---------- Part B ---------- */
static void part_b(void) {
    u128 S = 0, N = 0; Z worst = zero(); int wi = -1; I wl = ii(0), wk3 = ii(0);
    I c = idiv(ii(8), imul(ii(45), PI));
    for (int i = 0; i < nR; i++) {
        u128 A = (u128)R[i].X * R[i].X;               /* units 2^-64 */
        u64 m = (u64)(2 * R[i].l + 1);
        N += m; S += A * m;
        u128 E = i + 1 < nR ? (u128)R[i + 1].X * R[i + 1].X : ((u128)KMAX * KMAX) << 64;
        I lam;
        if (5 * S <= 3 * N * A) lam = dy(A, 64);
        else if (5 * S >= 3 * N * E) lam = dy(E, 64);
        else lam = idiv(imul(ii(5), dy(S, 64)), ii((int64_t)(3 * N)));
        I num = isub(imul(ii((int64_t)N), lam), dy(S, 64));
        I k3 = imul(lam, isqrt(lam)), w = imul(c, imul(k3, lam));
        I rho = idiv(num, w);
        if (!lt(rho, ii(1))) die("Berezin bound");
        if (wi < 0 || cmp(rho.hi, worst) > 0) { worst = rho.hi; wi = i; wl = lam; wk3 = idiv(isub(w, num), k3); }
    }
    printf("B: Riesz mean < 8 k^5/(45 pi) on (0, %d], %d gaps checked, N(%d) <= %llu\n", KMAX, nR, KMAX, (unsigned long long)N);
    pr("B: min relative margin 1 - R/bound >=", isub(ii(1), pt(worst)), 12);
    pr("B: attained at k =", isqrt(wl), 9);
    pr("B: there (bound - R)/k^3 =", wk3, 9);
    for (int K = 20; K <= KMAX; K += 40) {            /* sample values, deficit at k = K */
        u128 n = 0, s = 0, L = ((u128)K * K) << 64;
        for (int i = 0; i < nR; i++) {
            u128 A = (u128)R[i].X * R[i].X; u64 m = (u64)(2 * R[i].l + 1);
            if (A < L) { n += m; s += A * m; }
        }
        I num = isub(imul(ii((int64_t)n), ii(K * K)), dy(s, 64));
        I k5 = imul(ii((int64_t)K * K * K), ii(K * K));
        printf("B: k = %d", K);
        pr(" (bound - R)/k^3 >=", imd(isub(imul(c, k5), num), 1, (u64)K * K * K), 6);
    }
}

/* ---------- Part C ---------- */
static void part_c(void) {
    u128 N = 0; int at = -1; I best = ii(0), second = ii(0);
    I c = idiv(imul(ii(9), PI), ii(4));
    for (int i = 0; i < nR; i++) {
        N += (u128)(2 * R[i].l + 1);
        I k = dy(R[i].X, XB);
        if (cmp(k.lo, fr(883, 10).hi) > 0) break;
        I r = idiv(imul(c, ii((int64_t)N)), imul(k, imul(k, k)));
        if (at < 0 || cmp(r.hi, best.hi) > 0) { second = best; best = r; at = i; }
        else if (cmp(r.hi, second.hi) > 0) second = r;
    }
    I k = iadd(dy(R[at].X, XB), mk(zero(), dy(1, XB).hi));
    u64 n = 0; for (int i = 0; i <= at; i++) n += (u64)(2 * R[i].l + 1);
    I v = idiv(imul(c, ii((int64_t)n)), imul(k, imul(k, k)));
    I K = fr(883, 10), ik = idiv(ii(1), K), far = iadd(ii(1), imul(c, iadd(ik, imul(ik, ik))));
    if (!lt(second, pt(v.lo)) || !lt(far, pt(v.lo))) die("C_Max");
    printf("C: sup of N/(2W_3) at l = %d, %s, s = %d, N = %llu\n", R[at].l, R[at].tm ? "TM" : "TE", R[at].s, (unsigned long long)n);
    pr("C: k_* in", k, 9);
    pr("C: C_Max = 9 pi N/(4 k_*^3) in", v, 9);
    pr("C: next largest value below 88.3 <=", second, 9);
    pr("C: bound 1 + (9 pi/4)(1/k + 1/k^2) at 88.3 =", far, 9);
}

/* ---------- Part D ---------- */
/* Maclaurin solutions f, g of w'' = z w, with f(0) = g'(0) = 1, f'(0) = g(0) = 0 */
static void airy_fg(I z, I *f, I *g, I *fp, I *gp) {
    I z3 = imul(z, imul(z, z));
    I a = ii(1), b = z, d = imd(imul(z, z), 1, 2), e = ii(1);
    *f = a; *g = b; *fp = d; *gp = e;
    for (u64 k = 1; k <= 220; k++) {
        a = imd(imul(a, z3), 1, (3 * k - 1) * (3 * k)); *f = iadd(*f, a);
        b = imd(imul(b, z3), 1, (3 * k) * (3 * k + 1)); *g = iadd(*g, b);
        e = imd(imul(e, z3), 1, (3 * k) * (3 * k - 2)); *gp = iadd(*gp, e);
        if (k >= 2) { d = imd(imul(d, z3), 1, (3 * k - 1) * (3 * k - 3)); *fp = iadd(*fp, d); }
    }
    /* |z| <= 25: the ratio of later terms is below 25^3/(660*658) < 1/2, so the rest is <= last term */
    if (cmp(iabs(z).hi, ii(25).hi) > 0) die("Airy range");
    *f = iadd(*f, pm(iabs(a).hi)); *g = iadd(*g, pm(iabs(b).hi));
    *fp = iadd(*fp, pm(iabs(d).hi)); *gp = iadd(*gp, pm(iabs(e).hi));
}
static I rat;                                         /* -Ai'(0)/Ai(0) */
/* signs of Ai(-y), Ai'(-y); Ai(0) > 0 */
static void airy_signs(u64 Y, int *sa, int *sp) {
    I f, g, fp, gp;
    airy_fg(ineg(dy(Y, XB)), &f, &g, &fp, &gp);
    *sa = sgn(isub(f, imul(rat, g)));
    *sp = sgn(isub(fp, imul(rat, gp)));
    if (!*sa || !*sp) die("undecided Airy sign");
}
/* Enclosure of the phase beta_A (ab = 0) or beta_B (ab = 1) for y >= 20, from the two-sided bounds
 * for pi M^2 sqrt(y) and pi N^2 / sqrt(y) in Lemma 3 */
static I phase(I y, int ab) {
    if (cmp(y.lo, ii(20).lo) < 0) die("phase range");
    I h = isqrt(y), y32 = imul(y, h), i32 = idiv(ii(1), y32), i92 = imul(i32, imul(i32, i32));
    I b = imd(fr(10395, 18432), 2, 9);
    I main = imd(y32, 2, 3), e;
    if (!ab) {
        I u = imd(fr(25, 1023), 2, 9);
        e = iadd(imd(i32, 5, 48), imul(mk(negz(b.hi), u.hi), i92));
        return isub(main, e);
    }
    I u = imd(iadd(fr(945, 768), fr(49, 1024)), 2, 9);
    e = iadd(imd(i32, 7, 48), imul(mk(negz(u.hi), b.hi), i92));
    return iadd(main, e);
}
#define NY 400
typedef struct { u64 a, b; int ab; } Yz;              /* zero in [a, b] 2^-32 */
static Yz Y[NY];
static int nY;
static int ycmp(const void *a, const void *b) {
    const Yz *p = a, *q = b;
    return p->a < q->a ? -1 : p->a > q->a;
}
static const u64 Y60 = (u64)60 << XB, Y20 = (u64)20 << XB;
static void airy_zeros(void) {
    I f, g, fp, gp;
    /* Ai > 0 > Ai' on [0, inf): f'/g' < rat < f/g at z = 25 */
    airy_fg(ii(25), &f, &g, &fp, &gp);
    rat = mk(idiv(fp, gp).lo, idiv(f, g).hi);
    pr("D: -Ai'(0)/Ai(0) in", rat, 40);
    int cnt[2] = { 0, 0 }, s0[2], s1[2];
    airy_signs(0, &s0[0], &s0[1]);
    for (u64 a = 0; a < Y20; a += (u64)1 << (XB - 4)) {
        u64 b = a + ((u64)1 << (XB - 4));
        airy_signs(b, &s1[0], &s1[1]);
        for (int t = 0; t < 2; t++) if (s0[t] != s1[t]) {
            u64 x = a, y = b;
            while (y - x > 1) {
                u64 m = x + (y - x) / 2; int sm[2];
                airy_signs(m, &sm[0], &sm[1]);
                if (sm[t] == s0[t]) x = m; else y = m;
            }
            Yz z = { x, y, t }; Y[nY++] = z; cnt[t]++;
        }
        s0[0] = s1[0]; s0[1] = s1[1];
    }
    for (int t = 0; t < 2; t++) {
        /* zeros of Ai at (s - 1/4) pi, of Ai' at (s - 3/4) pi, s >= 1; the phases increase for y > 0,
         * so exactly cnt zeros lie below 20 if the phase at 20 is between those of cnt and cnt + 1 */
        I p20 = phase(ii(20), t), p60 = phase(ii(60), t);
        int64_t o = t ? 3 : 1;
        if (!lt(imul(PI, fr(4 * cnt[t] - o, 4)), p20) || !lt(p20, imul(PI, fr(4 * (cnt[t] + 1) - o, 4)))) die("Airy count");
        int low = cnt[t];
        for (int s = low + 1;; s++) {
            I th = imul(PI, fr(4 * s - o, 4));
            if (lt(p60, th)) break;
            if (!lt(th, p60)) die("Airy zero at 60");
            u64 lo = Y20, hi = Y60, a, b;
            while (hi - lo > 1) { u64 m = lo + (hi - lo) / 2; if (lt(phase(dy(m, XB), t), th)) lo = m; else hi = m; }
            a = lo; lo = Y20; hi = Y60;
            while (hi - lo > 1) { u64 m = lo + (hi - lo) / 2; if (lt(th, phase(dy(m, XB), t))) hi = m; else lo = m; }
            b = hi;
            Yz z = { a, b, t }; Y[nY++] = z; cnt[t]++;
        }
        printf("D: zeros of %s with |a| < 60: %d (%d below 20, by series)\n", t ? "Ai'" : "Ai", cnt[t], low);
    }
    qsort(Y, (size_t)nY, sizeof(Yz), ycmp);
    for (int i = 0; i + 1 < nY; i++) if (Y[i].b >= Y[i + 1].a || Y[i].ab == Y[i + 1].ab) die("Airy order");
    if (Y[0].ab != 1) die("first Airy zero");
}
static Z pe[NY + 1], ce[NY + 1];                      /* envelopes on [y_i, inf), last entry y >= 60 */
static I Jc;
static void envelopes(void) {
    I i32 = idiv(ii(1), imul(ii(60), isqrt(ii(60)))), i3 = fr(1, 216000);
    I pinf = iadd(isub(imd(PI, 1, 48), idiv(ii(1), imul(ii(12), PI))), iadd(imul(fr(2837, 10000), i32), imd(i3, 1, 5)));
    I cinf = iadd(idiv(ii(1), imul(ii(6), PI)), iadd(imul(fr(4756, 10000), i32), imd(i3, 1, 5)));
    pr("D: p_inf =", pinf, 9); pr("D: c_inf =", cinf, 9);
    I ip = idiv(ii(1), PI), cp = imd(ip, 8, 15), cq = imd(ip, 16, 105), c0 = imd(ip, 4, 3);
    I S1 = ii(0), S2 = ii(0); Z qmax = ii(-1000).lo;
    pe[nY] = pinf.hi; ce[nY] = cinf.hi;
    for (int i = 0; i < nY; i++) {
        I y = mk(dy(Y[i].a, XB).lo, dy(Y[i].b, XB).hi);
        S1 = iadd(S1, y); S2 = iadd(S2, imul(y, y));
        I n = ii(i + 1);
        u64 a = Y[i].a, b = i + 1 < nY ? Y[i + 1].b : Y60, M = 128;
        pe[i] = zero(); ce[i] = zero();
        for (u64 j = 0; j < M; j++) {
            u64 lo = a + (b - a) / M * j, hi = j + 1 < M ? a + (b - a) / M * (j + 1) : b;
            I m = dy((u128)lo + hi, XB + 1), h = dy((u128)(hi - lo), XB + 1), r = isqrt(m);
            I m32 = imul(m, r);
            I P = isub(isub(imul(n, m), S1), imul(cp, imul(m32, m)));
            I dP = isub(n, imul(c0, m32));
            I Q = isub(imd(iadd(isub(imul(n, imul(m, m)), imul(iadd(m, m), S1)), S2), 1, 2), imul(cq, imul(m32, imul(m, m))));
            /* P is concave between zeros: P <= P(m) + |P'(m)| h. Also |P''| <= (2/pi) sqrt(60) < 6 */
            Z Pu = iadd(P, imul(iabs(dP), h)).hi;
            I Pa = iadd(iadd(iabs(P), imul(iabs(dP), h)), imul(ii(3), imul(h, h)));
            if (!neg(&Pu)) { Z v = mulz(isqrt(dy(hi, XB)).hi, Pu, 1); if (cmp(v, pe[i]) > 0) pe[i] = v; }
            I dq = imul(pt(Pa.hi), h);
            Z qu = iadd(Q, dq).hi; if (cmp(qu, qmax) > 0) qmax = qu;
            I mq = iadd(ineg(Q), dq);
            if (!neg(&mq.hi)) { Z v = divz(mq.hi, isqrt(dy(lo, XB)).lo, 1); if (cmp(v, ce[i]) > 0) ce[i] = v; }
        }
    }
    if (!neg(&qmax)) die("Q sign");
    pr("D: max of Q on [y_1, 60] <=", pt(qmax), 6);
    for (int i = nY - 1; i >= 0; i--) {
        if (cmp(pe[i], pe[i + 1]) < 0) pe[i] = pe[i + 1];
        if (cmp(ce[i], ce[i + 1]) < 0) ce[i] = ce[i + 1];
    }
    pr("D: p envelope on [y_1, inf) =", pt(pe[0]), 6); pr("D: c envelope on [y_1, inf) =", pt(ce[0]), 6);
    I G = catalan();
    Jc = isub(ii(29), imul(ii(30), G));
    pr("D: Catalan G =", G, 11); pr("D: J = 29 - 30 G =", Jc, 9);
}
/* upper bound for the cube root, to 2^-80 */
static Z cbrt_up(Z t) {
    Z r = zero(), u = zero();
    for (int i = 256 + 12; i >= 256 - 80; i--) {
        Z s = r; s.w[i / 64] |= (u64)1 << (i % 64);
        if (cmp(mulz(mulz(s, s, 0), s, 0), t) <= 0) r = s;
    }
    u.w[(256 - 80) / 64] = (u64)1 << ((256 - 80) % 64);
    return add(r, u);
}
static I imin(I a, I b) { return mk(cmp(a.lo, b.lo) < 0 ? a.lo : b.lo, cmp(a.hi, b.hi) < 0 ? a.hi : b.hi); }
static I margin(int k) {                              /* (S(k) - E(k))/k^3; the lower end is certified */
    I K = ii(k), k2 = imul(K, K), ik = fr(1, (u64)k), rk = isqrt(K);
    I ip = idiv(ii(1), PI);
    I s = isub(isub(imd(ip, 8, 9), idiv(imd(ip, 4, 15), rk)), imul(fr(55, 100), ik));
    I cap = iadd(Jc, imul(ii(4), ik));                /* (J k^3 + 4 k^2)/k^3 */
    I e = iadd(imul(ii(4), pt(pe[nY])), imul(pt(ce[nY]), cap));
    for (int i = 1; i <= nY; i++) {
        I y = i < nY ? dy(Y[i].b, XB) : ii(60);
        I g = imul(ii(2), imul(imul(y, isqrt(y)), k2));
        I S = pt(cbrt_up(g.hi)), n2 = iadd(imul(S, S), iadd(K, fr(1, 4)));
        I wp = imul(imul(ii(4), ik), isqrt(imin(n2, k2))), wc = cap;
        if (lt(S, K)) wc = imin(imul(imd(ik, 8, 5), idiv(imul(S, n2), isub(k2, imul(S, S)))), cap);
        e = iadd(e, iadd(imul(pt(sub(pe[i - 1], pe[i])), wp), imul(pt(sub(ce[i - 1], ce[i])), wc)));
    }
    return isub(s, e);
}
static void part_d(void) {
    airy_zeros(); envelopes();
    int ks[] = { 150, 175, 200, 220, 300, 500, 1000, 10000 };
    for (unsigned i = 0; i < sizeof ks / sizeof *ks; i++) {
        I m = margin(ks[i]);
        printf("D: k = %d", ks[i]); pr(" (S - E)/k^3 >=", pt(m.lo), 6);
    }
    int k = KMAX;
    if (sgn(pt(margin(k).lo)) <= 0) die("tail margin at 220");
    while (sgn(pt(margin(k - 1).lo)) > 0) k--;
    printf("D: tail bound certified for every k >= %d\n", k);
    pr("D: limit of (S - E)/k^3 as k -> inf =", isub(idiv(ii(8), imul(ii(9), PI)), iadd(imul(ii(4), pt(pe[nY])), imul(pt(ce[nY]), Jc))), 6);
}

int main(void) {
    PI = isub(imul(ii(16), atan_inv(5)), imul(ii(4), atan_inv(239)));
    pr("pi in", PI, 60);
    part_a(); part_b(); part_c(); part_d();
    printf("CERTIFIED: R_1(k^2) < 8 k^5/(45 pi) for 0 < k <= %d, and the tail budget is positive at k = %d\n", KMAX, KMAX);
    return 0;
}
