---
title: "Pólya and Berezin Inequalities for Electromagnetic Cavities: Failure on Thin Pillboxes, a Polarization Split, and the Sharp Berezin Bound on the Ball"
description: "Pólya's eigenvalue inequality fails with every constant for general Maxwell cavities, as known thin-domain results imply and pillboxes show; on the unit ball electric-type modes satisfy it and violations come from magnetic-type ones. We prove the sharp Berezin mean inequality on the ball for every frequency, by a uniform Airy comparison for k at least 220 and integer interval computation below."
author: "Michaël Perreault"
date: "2026-12-23"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Pólya and Berezin inequalities for Maxwell cavities"
---

```{=latex}
\everymath{}
```

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We study Pólya-type inequalities for the Maxwell operator $\mathrm{curl}\,\mathrm{curl}$ on divergence-free fields in a perfectly conducting cavity, whose leading Weyl term is $2W_3(\lambda) = |\Omega|\lambda^{3/2}/(3\pi^2)$. Three facts emerge. First, no inequality $N_{\mathrm{Max}} \le C \cdot 2W_3$, and no inequality for a Riesz mean, holds over all bounded domains. This follows from the thin domains of Ferraresso and Provenzano [PF26]; thin circular pillboxes, which have an eigenvalue independent of their height, give a short explicit example. Second, on the unit ball the TE modes satisfy Pólya's inequality, so every violation is due to the TM modes; the first occurs at $k_1 = 2.7437\ldots$. On boxes and cylinders the corresponding split depends on the chosen axis. Third, the sharp Berezin mean inequality $\textstyle\sum_j (\lambda - \lambda_j)_+ \le \tfrac{8}{45\pi}\lambda^{5/2}$ holds on the unit ball for every $\lambda > 0$, with strict inequality. The proof is computer-assisted. For $\lambda \ge 220^2$ it compares the Riccati-Bessel functions with one Airy function, uniformly in the angular momentum, by an exact Langer transformation whose remainder has a sign. For $\lambda \le 220^2$ all $11{,}964$ distinct TE and TM frequencies are enclosed, with a proof that none is missed. The numerical evaluations in both ranges are done by one program in integer interval arithmetic, without floating point. Selected polynomial inequalities and the logical assembly are checked in Lean 4; the analysis and the numerical enclosures are not.

**Keywords.** Maxwell operator; electromagnetic cavity; Pólya's conjecture; Berezin inequality; Riesz means; Riccati-Bessel functions; Langer transformation; Airy functions; Lean 4.

*Version 1.0.1, 2026-12-23. DOI: [10.5281/zenodo.25569905](https://doi.org/10.5281/zenodo.25569905). CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

Let $\Omega \subset \mathbb{R}^3$ be a bounded cavity with perfectly conducting walls. Its electromagnetic eigenvalues are the numbers $\lambda = k^2 > 0$ for which
$$\mathrm{curl}\,\mathrm{curl} E = \lambda E, \qquad \mathrm{div} E = 0 \ \text{ in } \Omega, \qquad E \times n = 0 \ \text{ on } \partial\Omega$$
has a nonzero solution. Let $N_{\mathrm{Max}}(\Omega, \lambda)$ be the number of eigenvalues at most $\lambda$, with multiplicity, and let
$$R_\gamma(\Omega, \lambda) = \sum_j (\lambda - \lambda_j)_+^\gamma, \qquad \gamma > 0.$$
Write $W_3(\Omega, \lambda) = |\Omega| \lambda^{3/2}/(6\pi^2)$ for the Weyl term of the scalar Laplacian. The two polarizations give the Maxwell Weyl term $2W_3$; for the asymptotic law see [Saf84] for smooth boundaries and [Fil13] for Lipschitz domains.

For the scalar Dirichlet Laplacian, Pólya [Pol61] conjectured $N_{\mathrm{Dir}} \le W_3$ and proved the analogue for tiling domains; Filonov, Levitin, Polterovich and Sher [FLPS23] proved it for balls. Berezin [Ber72] and Li and Yau [LY83] proved the averaged form
$$\sum_j (\lambda - \lambda_j^{\mathrm{Dir}})_+ \le \tfrac{2}{5}\, W_3(\Omega, \lambda)\, \lambda \tag{1.1}$$
for every bounded domain. Laptev [Lap97] extended Pólya's inequality to a class of product domains and gave a short proof of (1.1) by coherent states; improved forms of (1.1) with lower-order terms are in [GLW11], and [FLW22] is a general reference. These results concern scalar operators. For the Maxwell operator, Rohleder [Roh25] compared the eigenvalues with those of the Dirichlet Laplacian on the same domain. That comparison bounds $N_{\mathrm{Max}}$ from below by $N_{\mathrm{Dir}}$ and does not involve the Weyl term. A search of arXiv, OpenAlex, Crossref, Zenodo, GitHub and Hexagon (22 December 2026) found no version of (1.1) for the Maxwell ball. We ask what survives for the Maxwell operator. The answer has three parts.

The first part is not new. Ferraresso and Provenzano [PF26, Corollary 1.2] proved that for every $N$ and every $\varepsilon > 0$ there is a domain of volume one, which can be chosen homeomorphic to a ball, whose first $N$ Maxwell eigenvalues do not exceed $\varepsilon$. This rules out every volume bound on $N_{\mathrm{Max}}$ and on the Riesz means. Domains homeomorphic to a ball with arbitrarily many eigenvalues close to zero can also be found arbitrarily close to a ball in the Hausdorff distance [LPS26]. An earlier note [KLZ24] treats the failure of the Faber-Krahn inequality for the vector Laplacian. We record a short explicit example, and the new content of this paper is on the ball.

1. *General domains.* Both inequalities fail, with every constant, as follows from [PF26] (Theorem 1 gives an explicit example).
2. *Polarization.* On the ball, one polarization satisfies both inequalities, and the other carries all violations (Theorem 2). On boxes the split depends on the axis (Section 4).
3. *Averaging on the ball.* The sharp Maxwell form of (1.1) holds on the unit ball for every $k > 0$ (Theorem 3).

For the unit ball $B^3$ we have $2W_3 = \frac{4}{9\pi}k^3$, and the Berezin bound under study is
$$R_1(B^3, \lambda) \le \tfrac{2}{5}\,\big(2W_3(B^3, \lambda)\big)\, \lambda = \frac{8}{45\pi}\, k^5, \qquad \lambda = k^2. \tag{1.2}$$

```{=latex}
\providecommand{\propositionname}{Proposition}
\makeatletter\@ifundefined{proposition}{\newtheorem{proposition}{Proposition}}{}\makeatother
```

```{=latex}
\begin{theorem}[Thin pillboxes; compare Ferraresso and Provenzano]
Let $\Omega_h = D \times (0, h)$, with $D$ the unit disk, let $\gamma > 0$ and let $\lambda > j_{0,1}^2$. Then $N_{\mathrm{Max}}(\Omega_h, \lambda) \ge 1$ and $R_\gamma(\Omega_h, \lambda) \ge (\lambda - j_{0,1}^2)^\gamma$ for every $h > 0$, while $|\Omega_h| = \pi h \to 0$. Hence no constant $C$ gives $N_{\mathrm{Max}}(\Omega, \lambda) \le C\, |\Omega| \lambda^{3/2}$, or $R_\gamma(\Omega, \lambda) \le C\, |\Omega| \lambda^{\gamma + 3/2}$, for all bounded domains.
\end{theorem}
```

<!-- statement
id: WP19-T1
label: PROVED
-->

```{=latex}
\begin{theorem}[Polarization split on the ball]
For every $k > 0$ the TE modes of $B^3$ satisfy
\[N_{\mathrm{TE}}(k) = N_{\mathrm{Dir}}(B^3, k^2) - \lfloor k/\pi \rfloor \le W_3, \qquad R_1^{\mathrm{TE}}(k) \le \tfrac{2}{5} W_3 k^2 .\]
Consequently $N_{\mathrm{Max}} > 2W_3$ implies $N_{\mathrm{TM}} > W_3$. The inequality $N_{\mathrm{Max}} \le 2W_3$ fails at $k = 2.75$, where $N_{\mathrm{Max}} \ge 3$ and $2W_3 < 2.95$. Moreover
\[N_{\mathrm{Max}}(B^3, k^2) \le 2W_3 + k^2 + k \qquad \text{for all } k > 0. \tag{1.3}\]
\end{theorem}
```

<!-- statement
id: WP19-T2
label: PROVED
-->

```{=latex}
\begin{theorem}[Sharp Berezin bound on the ball]
Inequality (1.2) holds, with strict inequality, for every $k > 0$.
\end{theorem}
```

<!-- statement
id: WP19-T3
label: PROVED
certificate: cert/cert.log
-->

The proof has two parts. For $k \ge 220$ it is analytic up to one evaluation of an explicit finite expression (Sections 5 to 8). For $0 < k \le 220$ it is a finite computation whose completeness is proved in Section 9. Both computations are done by one program in integer interval arithmetic, `maxwell_cert.c`. The part for $k \ge 220$ in fact applies from $k = 212$, so the two ranges overlap. The constant $\frac{8}{45\pi}$ is optimal by Weyl's law.

# Failure on general domains {#sec.pillbox}

*Proof of Theorem 1.* Let $u$ be a Dirichlet eigenfunction of the disk, $-\Delta u = \mu u$ on $D$ and $u = 0$ on $\partial D$. Put $E(x, y, z) = (0, 0, u(x, y))$. Then $\mathrm{div} E = \partial_z u = 0$ and $\mathrm{curl}\,\mathrm{curl} E = -\Delta E = \mu E$. On the lateral wall $E = 0$. On the caps $n = \pm e_3$ is parallel to $E$, so $E \times n = 0$. Thus $\mu$ is a Maxwell eigenvalue of $\Omega_h$ for every $h > 0$. Take $\mu = j_{0,1}^2$, the first eigenvalue of the disk. The bounds on $N_{\mathrm{Max}}$ and $R_\gamma$ follow, and they do not depend on $h$, while the right-hand sides tend to $0$ with $h$. $\square$

**Remark 1.** The eigenvalues of $\Omega_h$ are $\mu_j + (n\pi/h)^2$ with $n \ge 0$, and $\nu_j + (n\pi/h)^2$ with $n \ge 1$, where $\mu_j$ are the Dirichlet eigenvalues and $\nu_j$ the nonzero Neumann eigenvalues of $D$. For $h < \pi/\sqrt{\lambda}$ only $n = 0$ contributes, and $N_{\mathrm{Max}}(\Omega_h, \lambda) = N_{\mathrm{Dir}}(D, \lambda)$. A thin cavity therefore counts like a planar domain. The spectrum of general thin product domains $\Sigma \times (0, h)$ is described in [PF26, Theorem 1.4]; see also [CD19].

# Modes of the ball {#sec.ball}

For $l \ge 1$ let $\psi_l(x) = x j_l(x)$ be the Riccati-Bessel function. It is the solution, regular at $0$, of
$$\psi_l'' = -\Big(1 - \frac{L}{x^2}\Big) \psi_l, \qquad L = l(l+1). \tag{3.1}$$
Throughout, $\Lambda = \sqrt{L}$ and $\nu = l + \frac12$, so $L = \nu^2 - \frac14$. The Maxwell eigenvalues of $B^3$ are $k^2$ with $\psi_l(k) = 0$ (TE) or $\psi_l'(k) = 0$ (TM), $l \ge 1$, each with multiplicity $2l + 1 = 2\nu$ [CD19, Section 8]. Let $z_1 < z_2 < \cdots$ and $t_1 < t_2 < \cdots$ be the positive zeros of $\psi_l$ and $\psi_l'$ for fixed $l$.

```{=latex}
\begin{lemma}[Interlacing]
$\psi_l$ and $\psi_l'$ are positive on $(0, \Lambda]$, and $\Lambda < t_1 < z_1 < t_2 < z_2 < \cdots$.
\end{lemma}
```

<!-- statement
id: WP19-L1
label: PROVED
-->

*Proof of Lemma 1.* Near $0$ both functions are positive. By (3.1) $\psi_l'' \ge 0$ on $(0, \Lambda]$ as long as $\psi_l > 0$, so $\psi_l'$ increases and both stay positive. For $x > \Lambda$, $\psi_l''$ and $\psi_l$ have opposite signs, so $\psi_l'$ is strictly monotone between consecutive zeros of $\psi_l$. It vanishes exactly once in each such interval, and exactly once in $(\Lambda, z_1)$. $\square$

*Proof of Theorem 2.* The Dirichlet eigenvalues of $B^3$ are the squares of the zeros of $\psi_l$, $l \ge 0$, with multiplicity $2l + 1$. The terms $l = 0$ come from $\psi_0 = \sin x$ and number $\lfloor k/\pi \rfloor$. Removing them gives the formula for $N_{\mathrm{TE}}$, and the bounds follow from [FLPS23] and (1.1).

At $l = 1$, $\psi_1'(x) = (1 - x^{-2})\sin x + x^{-1}\cos x$ is positive at $2.74$ and negative at $2.75$. So a TM eigenvalue of multiplicity $3$ lies below $k = 2.75$, where $2W_3 = \frac{4}{9\pi}(2.75)^3 < 2.95$.

By Lemma 1, the number of $t_s \le k$ is at most one more than the number of $z_s \le k$, and it is zero if $\Lambda \ge k$. Let $m$ be the largest $l$ with $\Lambda < k$. Then
$$N_{\mathrm{TM}} \le N_{\mathrm{TE}} + \sum_{l=1}^{m} (2l+1) = N_{\mathrm{TE}} + m(m+1) + m \le N_{\mathrm{TE}} + k^2 + k .$$
With $N_{\mathrm{TE}} \le W_3$ this is (1.3). $\square$

By (1.3), $N_{\mathrm{Max}}/(2W_3) \le 1 + \frac{9\pi}{4}(k^{-1} + k^{-2})$, which is below $1.0810$ for $k \ge 88.3$.

# The split on boxes and cylinders depends on the axis {#sec.axis}

On $\Omega = D \times (0, h)$ the fields split into $\mathrm{TM}_z$ modes, with eigenvalues $\mu_j + (n\pi/h)^2$, $n \ge 0$, and $\mathrm{TE}_z$ modes, with eigenvalues $\nu_j + (n\pi/h)^2$, $n \ge 1$, as in Remark 1. If $D$ is not simply connected there are also finitely many TEM families, with eigenvalues $(n\pi/h)^2$, $n \ge 1$; they belong to neither list and play no role below.

```{=latex}
\begin{proposition}
For every cylinder $\Omega = D \times (0, h)$ over a bounded Lipschitz domain $D$, $N_{\mathrm{TE}_z}(\lambda) \ge N_{\mathrm{Dir}}(\Omega, \lambda)$ and $N_{\mathrm{TM}_z}(\lambda) \ge N_{\mathrm{Dir}}(\Omega, \lambda)$.
\end{proposition}
```

<!-- statement
id: WP19-P1
label: PROVED
-->

*Proof of Proposition 1.* The Dirichlet eigenvalues are $\mu_j + (n\pi/h)^2$, $n \ge 1$. They form a subset of the $\mathrm{TM}_z$ list. If $\nu_j$ is the $j$-th nonzero Neumann eigenvalue, then $\nu_j < \mu_j$ by Filonov's inequality [Fil05]. $\square$

So the argument used for the ball, that one polarization is a part of the Dirichlet spectrum, is reversed on cylinders. For the box $(0,a) \times (0,b) \times (0,c)$, counting lattice points in an ellipsoidal octant, with the faces included or excluded as the mode type requires, and using Hlawka's remainder $O(R^{3/2})$ for lattice points in the dilate by $R$ of a smooth convex body in $\mathbb{R}^3$ with positive curvature (Hlawka's theorem, as stated in the survey [IKKN06]), gives
$$N_{\mathrm{TE}_z}(\lambda) = W_3 + \frac{c(a+b) - ab}{8\pi}\,\lambda + O(\lambda^{3/4}), \qquad N_{\mathrm{TM}_z}(\lambda) = W_3 - \frac{c(a+b) - ab}{8\pi}\,\lambda + O(\lambda^{3/4}).$$
If $c > ab/(a+b)$, the $\mathrm{TE}_z$ modes violate $N \le W_3$ for all large $\lambda$; if $c < ab/(a+b)$, the $\mathrm{TM}_z$ modes do. For the cube $(0, \pi)^3$ the violation is visible at once: at $\lambda = 2$ the $\mathrm{TE}_z$ modes $(1,0,1)$ and $(0,1,1)$ give $N_{\mathrm{TE}_z} = 2 > W_3 = 1.4810\ldots$.

# A uniform Airy comparison {#sec.airy}

We now compare the zeros of $\psi_l$ and $\psi_l'$ with those of one Airy function, uniformly in $l$ and with a definite sign. Let
$$G_\Lambda(x) = \int_\Lambda^x \sqrt{1 - L/t^2}\, dt = \sqrt{x^2 - L} - \Lambda \arccos(\Lambda/x), \qquad x \ge \Lambda .$$
Let $a_s$ and $a_s'$ be the $s$-th negative zeros of $\mathrm{Ai}$ and $\mathrm{Ai}'$.

```{=latex}
\begin{lemma}[Airy comparison]
For all $l \ge 1$ and $s \ge 1$,
\[G_\Lambda(z_s) \ge \tfrac23 |a_s|^{3/2}, \qquad G_\Lambda(t_s) \ge \tfrac23 |a_s'|^{3/2}.\]
\end{lemma}
```

<!-- statement
id: WP19-L2
label: PROVED
-->

*Proof of Lemma 2.* Put $z = x/\Lambda$ and define the Langer variable $\zeta$, decreasing in $x$, by
$$\tfrac23 \zeta^{3/2} = \int_z^1 \frac{\sqrt{1 - t^2}}{t}\, dt \quad (z \le 1), \qquad \tfrac23 (-\zeta)^{3/2} = \int_1^z \frac{\sqrt{t^2 - 1}}{t}\, dt \quad (z \ge 1).$$
This is the change of variable of [DLMF, §2.8(iii)]. Because (3.1) is used with $\Lambda^2 = L$ itself, $\psi_l = |dx/d\zeta|^{1/2} w$ holds with the exact equation
$$w_{\zeta\zeta} = \big(\Lambda^2 \zeta + \tilde\psi(\zeta)\big) w, \qquad \tilde\psi = \frac{5}{16\zeta^2} + \frac{\zeta (6z^2 - 1)}{4 (z^2 - 1)^3}. \tag{5.1}$$

*Step 1: $\tilde\psi \ge 0$.* For $z > 1$ write $z = \sec\alpha$, $T = \tan\alpha$, $u = T^2$, so that $\frac23(-\zeta)^{3/2} = T - \alpha$. Then $\tilde\psi \ge 0$ is equivalent to
$$\sqrt5\, T^3 (6u + 5)^{-1/2} \ge 3(T - \alpha).$$
Both sides vanish at $\alpha = 0$. Comparing derivatives in $T$, it suffices that $\sqrt5\,(4u+5)(1+u) \ge (6u+5)^{3/2}$, and
$$5(4u+5)^2(1+u)^2 - (6u+5)^3 = 80u^4 + 144u^3 + 65u^2 \ge 0. \tag{5.2}$$
For $z < 1$ put $\tau = \sqrt{1 - z^2}$ and $v = \tau^2$, so that $\frac23 \zeta^{3/2} = \mathrm{artanh}\tau - \tau$. If $6v \ge 5$ both terms of $\tilde\psi$ are nonnegative. Otherwise the claim is $\sqrt5\, \tau^3 (5 - 6v)^{-1/2} \ge 3(\mathrm{artanh}\tau - \tau)$, and the same comparison reduces it to
$$5(5-4v)^2(1-v)^2 - (5-6v)^3 = v^2\big(80(v - \tfrac{9}{10})^2 + \tfrac15\big) \ge 0. \tag{5.3}$$

*Step 2: TE zeros.* Let $A(\zeta) = \mathrm{Ai}(\Lambda^{2/3}\zeta)$, which solves (5.1) with $\tilde\psi = 0$. Both $w$ and $A$ are recessive as $\zeta \to +\infty$, that is, as $x \to 0$. So the Wronskian $w_\zeta A - w A_\zeta$, whose derivative is $\tilde\psi w A$, tends to $0$ there. Use $y = -\Lambda^{2/3}\zeta$, which increases with $x$, and Prüfer angles defined by $w = \rho \sin\theta$, $w_y = \rho\cos\theta$, and likewise $\theta_A$ for $A$. By Step 1 and Sturm's comparison theorem $\theta \le \theta_A$. Each angle passes the multiples of $\pi$ upwards. Hence the $s$-th zero of $w$ is not before the $s$-th zero of $A$, so $y(z_s) \ge |a_s|$. Since $\frac23 y^{3/2} = G_\Lambda(x)$ for $y \ge 0$, the first claim follows.

*Step 3: TM zeros.* From $\psi_l = x_y^{1/2} w$ up to a constant, $\psi_l' = 0$ means $w_y/w = -\frac12 (\log x_y)_y$. The right side is at most $0$, because $x_{yy} \ge 0$: this is equivalent to $T^3 \ge 3(T - \alpha)$, which holds since $\frac{d}{dT}(T - \alpha) = \frac{T^2}{1+T^2} \le T^2$. By Lemma 1, $t_s$ lies between the zeros $s - 1$ and $s$ of $w$. There $w w_y \le 0$ forces $\theta(t_s) \ge (s - \frac12)\pi$. So $\theta_A \ge (s - \frac12)\pi$ at the same point. For $y > 0$ the angle $\theta_A$ is increasing, and it equals $(s - \frac12)\pi$ exactly at $y = |a_s'|$. Hence $y(t_s) \ge |a_s'|$. $\square$

The lemma is free of asymptotic error terms. It needs no lower bound on $l$ or $s$.

# The bound for one angular momentum {#sec.mode}

Merge the numbers $|a_s'|$ and $|a_s|$ into one increasing sequence $y_1 < y_2 < \cdots$, so $y_1 = |a_1'| = 1.01879\ldots$. Let $n(y)$ be the number of $y_m \le y$, let $n_0(y) = \frac{4}{3\pi} y^{3/2}$, and put
$$P(y) = \int_0^y (n - n_0), \qquad Q(y) = \int_0^y P .$$

```{=latex}
\begin{lemma}[Airy envelopes]
For $y > 0$, $Q(y) \le 0$. For $y \ge 60$,
\[\sqrt y\, P(y) \le \frac{\pi}{48} - \frac{1}{12\pi} + 0.2837\, y^{-3/2} + 0.2\, y^{-3}, \qquad \Big| \frac{Q(y)}{\sqrt y} + \frac{1}{6\pi} \Big| \le 0.4756\, y^{-3/2} + 0.2\, y^{-3}.\]
\end{lemma}
```

<!-- statement
id: WP19-L3
label: PROVED
-->

*Proof of Lemma 3.* Let $M^2 = \mathrm{Ai}^2(-y) + \mathrm{Bi}^2(-y)$ and $N^2 = \mathrm{Ai}'^2(-y) + \mathrm{Bi}'^2(-y)$, and let $\beta_A$, $\beta_B$ be the corresponding phases, with $\beta_A' = 1/(\pi M^2)$ and $\beta_B' = y/(\pi N^2)$. The zeros of $\mathrm{Ai}$ are at $\beta_A = (s - \frac14)\pi$ and those of $\mathrm{Ai}'$ at $\beta_B = (s - \frac34)\pi$. By [DLMF, 9.11.4],
$$\pi M^2(-y) = \frac{1}{\sqrt\pi} \int_0^\infty e^{-yt - t^3/12}\, t^{-1/2}\, dt .$$
Expanding $e^{-t^3/12}$ with alternating remainders, and using $N^2 = y M^2 + \frac12 (M^2)''$, we get
$$1 - \frac{5}{32y^3} \le \sqrt y\, \pi M^2 \le 1 - \frac{5}{32y^3} + \frac{0.564}{y^6}, \qquad 1 + \frac{7}{32y^3} - \frac{1.2305}{y^6} \le \frac{\pi N^2}{\sqrt y} \le 1 + \frac{7}{32y^3} + \frac{0.564}{y^6}.$$
Integrating from infinity, $\beta_A = \frac23 y^{3/2} - \varepsilon_A$ and $\beta_B = \frac23 y^{3/2} + \varepsilon_B$, where $\varepsilon_A = \frac{5}{48} y^{-3/2}$ and $\varepsilon_B = \frac{7}{48} y^{-3/2}$ up to $O(y^{-9/2})$. With $\sigma(x) = \frac12 - (x - \lfloor x \rfloor)$,
$$n - n_0 = \frac{\varepsilon_B - \varepsilon_A}{\pi} + \sigma\Big(\frac{\beta_A}{\pi} + \frac14\Big) + \sigma\Big(\frac{\beta_B}{\pi} + \frac34\Big). \tag{6.1}$$
The first term contributes $-\frac{1}{12\pi} y^{-1/2}$ to $P$, up to $O(y^{-7/2})$.

*The sawtooth terms.* Write $h_A = \pi M^2$ and $h_B = \pi N^2/y$, the reciprocals of $\beta_A'$ and $\beta_B'$. The integral above and $h_B = h_A + h_A''/(2y)$ show that both are completely monotone. Let $S = -\frac12 B_2$ and $C = -\frac16 B_3$ be the successive periodic antiderivatives of $\sigma$, with $B_2, B_3$ the Bernoulli polynomials made periodic. Then $S$ has slope at most $\frac12$ in absolute value, $S(x) + S(x + \frac12) \le \frac{1}{48}$ and $|C| \le \kappa := \frac{\sqrt3}{216} < 0.00802$. For $h = h_A$ or $h_B$, two integrations by parts give, with $x$ the argument of $\sigma$,
$$\int \sigma\, dy = \pi h\, S(x) - \int \pi^2 h h'\, dC(x).$$
Since $h h' = \frac12 (h^2)'$ is monotone, the last integral over $[y, \infty)$ is at most $2\pi^2 \kappa\, |h h'|(y)$. Dropping the factor $e^{-t^3/12} \le 1$ in the integral for $h_A$ and its derivatives gives $h_A \le y^{-1/2}$, $|h_A'| \le \frac12 y^{-3/2}$, $h_A'' \le \frac34 y^{-5/2}$ and $|h_A'''| \le \frac{15}{8} y^{-7/2}$. Then $h_B = h_A + h_A''/(2y)$ gives $h_B \le y^{-1/2}(1 + \frac38 y^{-3})$ and $|h_B'| \le \frac12 y^{-3/2}(1 + \frac{21}{8} y^{-3})$. So in both cases $|h h'| \le \frac12 y^{-2}(1 + 3.01\, y^{-3})$ for $y \ge 60$, and each of these integrals is at most $\pi^2 \kappa\, y^{-2}(1 + 3.01\, y^{-3})$.

*Remainders in $P$.* The arguments of the two sawtooth functions differ by $\frac12 + (\varepsilon_A + \varepsilon_B)/\pi$ up to an integer, and $(\varepsilon_A + \varepsilon_B)/\pi = \frac{1}{4\pi} y^{-3/2}$ at leading order. So the terms $\pi h S$ add up to at most $\frac{\pi}{48} y^{-1/2} + \pi y^{-1/2} \cdot \frac12 \cdot \frac{1}{4\pi} y^{-3/2}$. After multiplication by $\sqrt y$ the coefficient of $y^{-3/2}$ is at most $\frac18 + 2\pi^2\kappa < 0.2833$. The remaining terms, also after multiplication by $\sqrt y$ and for $y \ge 60$, are as follows. Since $|S| \le \frac{1}{12}$, replacing $h_A$ and $h_B$ by $y^{-1/2}$ costs at most $\frac{\pi}{12}\big(\frac{5}{32} + \frac{7}{32} + 0.001\big) y^{-3} < 0.099\, y^{-3}$. By the bounds on $h_A$ and $h_B$ above, $\varepsilon_A$ and $\varepsilon_B$ differ from their leading terms by at most $0.29\, y^{-9/2}$ each. In the first term of (6.1) this costs at most $\frac{0.58}{3.5\pi} y^{-3} < 0.053\, y^{-3}$, and in the difference of the arguments at most $0.29\, y^{-9/2} < 0.001\, y^{-3}$. The factor $1 + 3.01\, y^{-3}$ costs less than $0.002\, y^{-3}$. The sum is below $0.16\, y^{-3}$.

*Remainders in $Q$.* The first term of (6.1) contributes $-\frac{1}{6\pi}\sqrt y$. Its error is at most $0.053\, y^{-7/2}$ in $P$, hence at most $0.022\, y^{-5/2}$ in $Q$. Next, $\int \pi h\, S(x)\, dy = \int \pi^2 h^2\, dC(x)$, and $h^2$ is decreasing, so this integral over $[y, \infty)$ is at most $2\pi^2\kappa\, h^2(y)$. The integral over $[y, \infty)$ of the bound $2\pi^2\kappa\, |h h'|$ is $\pi^2\kappa\, h^2(y)$. The two sawtooth terms together give at most $3\pi^2\kappa\, (h_A^2 + h_B^2)(y) \le 6\pi^2\kappa\, y^{-1}(1 + y^{-3})$. So the coefficient of $y^{-3/2}$ after division by $\sqrt y$ is at most $6\pi^2\kappa < 0.4756$, and the rest is below $0.03\, y^{-3}$. This gives the two estimates, up to constants $P_\infty$ in $P$ and $q_\infty$ in $Q$.

*Both constants vanish.* The functions $\mathrm{Ai}$ and $\mathrm{Ai}'$ have order $\frac32$, so Hadamard's factorization and the expansion of $\log(\mathrm{Ai}\,\mathrm{Ai}')$ give, as $z \to +\infty$,
$$\sum_m \frac{1}{(z + y_m)^2} = -\big(\log \mathrm{Ai}\,\mathrm{Ai}'\big)''(z) = z^{-1/2} - \tfrac{5}{32} z^{-7/2} + O(z^{-5}).$$
The left side equals $z^{-1/2} + \int_0^\infty 6P(y)(z+y)^{-4} dy = z^{-1/2} + \int_0^\infty 24\, Q(y) (z+y)^{-5} dy$. Here $Q(y) = P_\infty y + q_\infty - \sqrt y/(6\pi) + O(y^{-1})$, and the last term contributes only $O(z^{-5} \log z)$. By the Beta integral, a constant $P_\infty$ would contribute $2P_\infty z^{-3}$, and a constant $q_\infty$ would contribute $6 q_\infty z^{-4}$. Neither power occurs. The term $-\sqrt y/(6\pi)$ in $Q$ contributes exactly $-\frac{5}{32} z^{-7/2}$, as it should.

*Sign of $Q$.* On $(0, y_1)$, $Q = -\frac{16}{105\pi} y^{7/2} < 0$. For $y \ge 60$ the second estimate gives $Q < 0$. On $[y_1, 60]$, $P$ and $Q$ are explicit between consecutive Airy zeros, and their evaluation gives $Q \le -0.0517$. $\square$

The evaluation on $[y_1, 60]$ is part D of the certificate described in Section 9.

For $k > \Lambda$ let $Y$ be defined by $\frac23 Y^{3/2} = G_\Lambda(k)$, write $\Lambda/k = \cos\alpha$ and $T = \tan\alpha$, and put
$$w = \frac{2k^2}{\sqrt{k^2 - L}}, \qquad B(T) = 1 + \frac{3(T - \alpha)(T^2 - 1)}{T^3}.$$

```{=latex}
\begin{lemma}[One mode]
Suppose $\sqrt Y P(Y) \le p$ and $-Q(Y) \le c \sqrt Y$ with $p, c \ge 0$. Then the zeros $x_j$ of $\psi_l \psi_l'$ satisfy
\[\sum_j (k^2 - x_j^2)_+ \le \int_\Lambda^k 2t \cdot \frac2\pi G_\Lambda(t)\, dt + w \Big( p + \frac{c}{2} B(T) \Big).\]
If $k < t_1$ the left side is $0$ and the bound holds without the last term.
\end{lemma}
```

<!-- statement
id: WP19-L4
label: PROVED
-->

*Proof of Lemma 4.* Let $F(y) = x^2$ when $\frac23 y^{3/2} = G_\Lambda(x)$; $F$ is increasing and $F(Y) = k^2$. By Lemma 2 the left side is at most $\sum_m (F(Y) - F(y_m))_+ = \int_0^Y F' n$. The integral on the right equals $\int_0^Y F' n_0$. Integrating by parts twice,
$$\int_0^Y F'(n - n_0) = F'(Y) P(Y) - F''(Y) Q(Y) + \int_0^Y F''' Q .$$
We show below that $F''' \ge 0$. Since $Q \le 0$, the last integral can be dropped. As $dx/dy = x\sqrt y/\sqrt{x^2 - L}$, we have $F'(Y) = w \sqrt Y$. Differentiating once more gives $F''(Y)\sqrt Y = \frac12 w B(T)$. The claim follows, because $F'' \ge 0$.

*Sign of $F'''$.* By scaling take $\Lambda = 1$, $F = 1 + u$ with $u = T^2$, and put $q = \frac32 (T - \alpha)$. A direct computation shows that $F''' \ge 0$ is equivalent to $16 p_0^2 + 6 p_0 (u - 1) - 1 \ge 0$ with $p_0 = q/T^3$, that is, to
$$q \ge \frac{T^3}{M}, \qquad M = R + 3(u - 1), \quad R = \sqrt{9(u-1)^2 + 16}.$$
Both sides vanish at $T = 0$. Since $dM/dT = 6TM/R$, comparison of derivatives reduces the claim to $MR \ge 2(1+u)(R - 2u)$, which is $13u^2 - 14u + 25 \ge (5 - u) R$. This is clear for $u \ge 5$. For $u < 5$ square both sides:
$$(13u^2 - 14u + 25)^2 - (5-u)^2 R^2 = 32u^2 (5u^2 - 8u + 13) \ge 0. \tag{6.2}$$
Finally $F''(0) > 0$, so $F'' \ge 0$ too. $\square$

```{=latex}
\begin{lemma}[Shape of $B$]
$0 \le B \le 4$, $B \le \frac85 T^2$, and $B/\sin\alpha$ is increasing in $\alpha \in (0, \pi/2)$.
\end{lemma}
```

<!-- statement
id: WP19-L5
label: PROVED
-->

*Proof of Lemma 5.* $B \ge 0$ since $F'' \ge 0$. For the upper bounds use $T - \alpha \le T^3/3$ and $T - \alpha \le T$: if $T \le 1$ then $B \le 1$; if $T > 1$ then $B \le 1 + 3(T^2-1)/T^2 \le 4$ and $B \le T^2$. For $T < 1$ use $T - \alpha \ge T^3/3 - T^5/5$, which gives $B \le \frac85 T^2 - \frac35 T^4$.

The derivative of $B/\sin\alpha$ has the sign of $3T^5 - 4T^3 + 3(T - \alpha)(4 + u - u^2)$. If $u \le \frac43$, insert $T - \alpha \ge T^3/3 - T^5/5$; the result is $\frac{T^5}{5}(8 - 8u + 3u^2) > 0$, as $3u^2 - 8u + 8$ has negative discriminant. If $u > \frac43$ and $4 + u - u^2 \ge 0$, both terms are nonnegative. If $4 + u - u^2 < 0$, we need $T - \alpha \le T^3 (3u-4)/(3(u^2 - u - 4))$. The right side minus $T$ is $T(12 - u)/(3(u^2 - u - 4))$. This is nonnegative for $u \le 12$. For $u > 12$ its absolute value is at most $0.13$, while $\alpha \ge \arctan\sqrt{12} > 1.28$. $\square$

# The smooth part {#sec.smooth}

```{=latex}
\begin{lemma}
For every $t > 0$, with $G_\Lambda(t) = 0$ for $t \le \Lambda$,
\[\sum_{l \ge 1} 2\nu \cdot \frac2\pi G_\Lambda(t) \le \frac{4}{9\pi} t^3 - \frac{4}{3\pi} t + \frac{\sqrt t}{3\pi} + 0.55 .\]
\end{lemma}
```

<!-- statement
id: WP19-L6
label: PROVED
-->

*Proof of Lemma 6.* For $t \le \sqrt2$ the left side is $0$ and the right side is positive. Let $t > \sqrt2$.

*Replacing $\Lambda$ by $\nu$.* Since $\partial G_\Lambda/\partial\Lambda = -\arccos(\Lambda/t)$, $G_\Lambda - G_\nu \le (\nu - \Lambda)\arccos(\Lambda/t)$. Also $4\nu(\nu - \Lambda) = \nu/(\nu + \Lambda) \le \frac12 + \frac{1}{32\Lambda^2}$. As $\Lambda > l$ and $\arccos$ is decreasing, $\sum_l \arccos(\Lambda/t) \le \int_0^t \arccos(x/t)\,dx = t$, and $\sum_l 1/L = 1$. The total cost is at most $\frac{t}{2\pi} + \frac{1}{64}$.

*Midpoint rule.* Let $f(\nu) = \nu G_\nu(t)$ on $[0, t]$ and $f = 0$ beyond. Then $\sum_{\nu = 1/2, 3/2, \ldots} f(\nu) - \int_0^t f = -\int_0^t K f''$, where $K(x)$ is half the squared distance from $x$ to the nearest integer. The mean of $K$ is $\frac{1}{24}$ and
$$f''(\nu) = -2\arccos(\nu/t) + \frac{\nu}{\sqrt{t^2 - \nu^2}} .$$
Replacing $K$ by its mean gives $\frac{t}{12} - \frac{t}{24} = \frac{t}{24}$. The periodic antiderivative of $K - \frac{1}{24}$ is bounded by $0.00802$. Hence the error in the first term is at most $2 \cdot 0.00802 \cdot \frac\pi2$. In the second term split at $t - \frac12$. Only an upper bound is needed, and $K - \frac{1}{24} \ge -\frac{1}{24}$, so the error is at most $2 \cdot 0.00802 \sqrt t + \frac{1}{24}\sqrt t$. After multiplication by $\frac4\pi$ the sum over $\nu \ge \frac12$ exceeds $\frac4\pi \int_0^t f = \frac{4}{9\pi} t^3$ by at most $\frac{t}{6\pi} + 0.0321 + 0.0735\sqrt t$.

*Removing $\nu = \frac12$.* The function $G_{1/2}(t) - t$ decreases to $-\frac\pi4$, so the term removed is at least $\frac2\pi (t - \frac\pi4) = \frac{2t}{\pi} - \frac12$. Adding up, the coefficient of $t$ is $\frac{1}{2\pi} + \frac{1}{6\pi} - \frac2\pi = -\frac{4}{3\pi}$, the constant is at most $0.5478$, and $0.0735 < \frac{1}{3\pi}$. $\square$

Multiplying by $2t$ and integrating over $(0, k)$, the smooth parts of all modes sum to at most
$$\frac{8}{45\pi} k^5 - \mathcal S(k), \qquad \mathcal S(k) = \frac{8}{9\pi} k^3 - \frac{4}{15\pi} k^{5/2} - 0.55\, k^2 . \tag{7.1}$$
The saving $\frac{8}{9\pi}k^3$ comes from the missing mode $l = 0$ and from the turning-point shift. It must pay for the last term in Lemma 4.

# Summation over angular momenta and the tail budget {#sec.budget}

Call $l$ active if $t_1 \le k$. Only active modes carry the last term of Lemma 4.

```{=latex}
\begin{lemma}[Weight sums]
Let $J = \int_0^{\pi/2} 2\cos\alpha\, B\, d\alpha$. Then $J = 29 - 30G = 1.52103\ldots$, with $G = \sum_n (-1)^n (2n+1)^{-2}$ Catalan's constant, and
\[\sum_{\text{active}} 2\nu w \le 4k^3, \qquad \sum_{\text{active}} 2\nu \cdot \tfrac12 w B \le J k^3 + 4k^2 .\]
For $g > 0$ put $S = (3 g k^2)^{1/3}$. Over the active modes with $G_\Lambda(k) \le g$, the first sum is at most $4k^2 \sqrt{S^2 + k + \frac14}$, and if $S < k$ the second is at most $\frac85\, k^2 S (S^2 + k + \frac14)/(k^2 - S^2)$.
\end{lemma}
```

<!-- statement
id: WP19-L7
label: PROVED
-->

*Proof of Lemma 7.* First, $t_1^2 \ge L + \nu + \frac14$. Indeed $G_\Lambda(\sqrt{L + a}) = \sqrt a - \Lambda \arctan(\sqrt a/\Lambda) \le a^{3/2}/(3L)$. With $a = \nu + \frac14$ this is largest at $l = 1$, where it is at most $0.386$. That is less than $\frac23 |a_1'|^{3/2} = 0.6855\ldots \le G_\Lambda(t_1)$. So active modes satisfy $(\nu + \frac12)^2 \le k^2 + \frac14$.

The function $\nu \mapsto \nu/\sqrt{k^2 + \frac14 - \nu^2}$ is convex, so its value at $\nu$ is at most its mean over $[\nu - \frac12, \nu + \frac12]$. Summing from $\nu_0$, and using $\nu_0 \le k$,
$$\sum 2\nu w \le 4k^2 \sqrt{k^2 + \tfrac14 - (\nu_0 - \tfrac12)^2} = 4k^2 \sqrt{k^2 - L_0 + \nu_0 - \tfrac14}.$$
For $\nu_0 = \frac32$ this is $4k^2\sqrt{k^2 - \frac34} \le 4k^3$.

If $G_\Lambda(k) \le g$, then $\frac13 k \sin^3\alpha \le G_\Lambda(k) \le g$, because $T - \alpha \ge \sin^3\alpha/(3\cos\alpha)$ by differentiation. So $\sqrt{k^2 - L} = k\sin\alpha \le S$, and the first layer bound follows. In the same way $\sum 2\nu \le S^2 + k + \frac14$ over the layer. By Lemma 5, $\frac12 wB \le \frac85 k^2 \sqrt{k^2 - L}/L \le \frac85 k^2 S/(k^2 - S^2)$ there.

For the second sum let $h(L) = \frac12 w B = kB/\sin\alpha$. By Lemma 5, $h$ is decreasing in $L$ and at most $4k$. Since $L_l - L_{l-1} = 2\nu - 1$,
$$2\nu\, h(L_l) \le \int_{L_{l-1}}^{L_l} h\, dL + h(L_l).$$
There are at most $k$ active modes, and with $L = k^2\cos^2\alpha$, $\int_0^{k^2} h\, dL = J k^3$.

*Value of $J$.* Write $s = \sin\alpha$, $c = \cos\alpha$. Then $B = 1 + 3(s - \alpha c)(s^2 - c^2)/s^3$, and expanding,
$$J = 2 + 6\int_0^{\pi/2} \Big[ 2c - \frac{c}{s^2} - \alpha\Big( \frac3s - \frac{1}{s^3} - 2s \Big) \Big] d\alpha .$$
We use $\int_0^{\pi/2} \alpha/s = 2G$ and $\int_0^{\pi/2} \alpha s = 1$. From $(\alpha c/s^2)' = c/s^2 + \alpha/s - 2\alpha/s^3$ we get $\int_\epsilon^{\pi/2} \alpha/s^3 = \frac1\epsilon - \frac12 + G + o(1)$, while $\int_\epsilon^{\pi/2} (2c - c/s^2) = 3 - \frac1\epsilon + o(1)$. The divergent terms cancel and the integral is $\frac92 - 5G$. $\square$

*Proof of Theorem 3 for $k \ge 220$.* Choose nonincreasing step functions $p(Y) \ge \sqrt Y P(Y)$ and $c(Y) \ge -Q(Y)/\sqrt Y$ on $[y_1, \infty)$, with values $p_i, c_i$ on successive intervals and final values $p_\infty, c_\infty$ for $Y \ge 60$. Lemma 3 allows
$$p_\infty = 0.0395354, \qquad c_\infty = 0.0540760 .$$
Write each step function as its final value plus a sum of nonnegative jumps, each supported on a layer $\{Y < Y_i\}$. An active mode has $Y \ge y_1$. Lemma 4, summed with multiplicity $2\nu$, and Lemma 7 bound the total excess by
$$\mathcal E(k) = 4p_\infty k^3 + c_\infty (J k^3 + 4k^2) + \sum_i (p_i - p_{i+1})\, 4k^2 \sqrt{S_i^2 + k + \tfrac14} + \sum_i (c_i - c_{i+1})\, \frac{8k^2 S_i (S_i^2 + k + \frac14)}{5(k^2 - S_i^2)},$$
with $S_i = (2 Y_i^{3/2} k^2)^{1/3}$. Two caps are allowed. All active modes together satisfy $\sum 2\nu \le k^2$, so $S_i^2 + k + \frac14$ may be replaced by $k^2$ when that is smaller. By Lemma 7 a factor $J k^3 + 4k^2$ may replace the last fraction, and must when $S_i \ge k$. By (7.1),
$$R_1(B^3, k^2) \le \frac{8}{45\pi} k^5 - \big(\mathcal S(k) - \mathcal E(k)\big).$$
After division by $k^3$ every term of $\mathcal E$ is constant or nonincreasing in $k$, with or without the caps, since $S_i/k$ is decreasing. The function $\mathcal S(k)/k^3$ is increasing in $k$. So $(\mathcal S - \mathcal E)/k^3$ is increasing, and one evaluation is enough. At $k = 220$ it is at least $0.000754 > 0$, by part D of the certificate. $\square$

| $k$ | 200 | 220 | 300 | 500 | 1000 | 10000 | $\infty$ |
|------------|---------|-------|-------|-------|-------|-------|-------|
| $(\mathcal S - \mathcal E)/k^3 \ge$ | $-0.001066$ | 0.000754 | 0.006043 | 0.013057 | 0.020156 | 0.032982 | 0.042549 |

: Certified lower bounds for the margin of the tail budget. They are positive for every $k \ge 212$.

The enclosures of the steps $p_i$, $c_i$ in the certificate are slightly wasteful. A double-precision evaluation with sharper steps gives $0.001072$ at $k = 220$; it is not used in the proof.

# The finite range and the certificate {#sec.finite}

This section completes the proof of Theorem 3. The program `maxwell_cert.c` represents every real number by an interval with 512-bit integer endpoints, in units of $2^{-256}$, rounded outwards. It uses no floating-point operation and no mathematical library. It stops with an error if a sign cannot be decided.

```{=latex}
\begin{lemma}[No zero is missed]
Let $l \ge 1$ and let $n \ge l$ be an integer. The number of zeros of $\psi_l \psi_l'$ in $(n, n+1)$ is $0$ or $1$ if neither endpoint is a zero, and it is determined, with its type, by the signs of $\psi_l$ and $\psi_l'$ at $n$ and $n + 1$. If $\Lambda \ge 220$, there is no zero in $(0, 220]$.
\end{lemma}
```

<!-- statement
id: WP19-L8
label: PROVED
-->

*Proof of Lemma 8.* Write $\psi_l = \rho\sin\theta$, $\psi_l' = \rho\cos\theta$. From $\psi_l'' = -(1 - L/x^2)\psi_l$,
$$\theta' = \cos^2\theta + \Big(1 - \frac{L}{x^2}\Big)\sin^2\theta \le 1 .$$
At a multiple of $\pi$ we have $\theta' = 1$. At an odd multiple of $\frac\pi2$ we have $\theta' = 1 - L/x^2$, which is positive because by Lemma 1 all zeros exceed $\Lambda$. So $\theta$ crosses the multiples of $\frac\pi2$ upwards only, once each. On an interval of length $1 < \frac\pi2$ it increases by at most $1$, so it crosses at most one of them. The signs at the endpoints give the quadrant of $\theta$, hence whether a crossing took place and which of $\psi_l, \psi_l'$ vanished. The last claim is Lemma 1. $\square$

*Proof of Theorem 3 for $0 < k \le 220$.* By Lemma 8 only $1 \le l \le 219$ matter. The program evaluates the signs of $\psi_l$, $\psi_l'$ at the integers $l, l+1, \ldots, 220$ by the recurrence in $l$ from $\psi_{-1} = \cos x$ and $\psi_0 = \sin x$, starting below $\Lambda$ where both are positive. Each crossing is then bisected to an interval $(X, X+1) \cdot 2^{-32}$. This gives $5929$ TE and $6035$ TM zeros, $11{,}964$ in all. For each $l$ the numbers of TM and TE zeros differ by $0$ or $1$, as Lemma 1 requires.

An upper bound for $R_1$ is needed, so each eigenvalue is replaced by the square of the lower end of its bracket. Between consecutive lower ends the resulting function of $\lambda$ is $N\lambda - \Sigma$, with $N$ and $\Sigma$ the exact weighted count and sum, weights $2l + 1$. The quotient $(N\lambda - \Sigma)/\lambda^{5/2}$ has a single critical point $\lambda = 5\Sigma/(3N)$, a maximum. So its maximum over each of the $11{,}964$ closed gaps, the last one ending at $220^2$, is found at that point or at an endpoint. In every gap it is below $\frac{8}{45\pi}$. Below the first eigenvalue $R_1 = 0$. $\square$

The smallest relative margin on $(0, 220]$ is
$$\min_{0 < k \le 220} \Big( 1 - \frac{45\pi R_1(B^3, k^2)}{8 k^5} \Big) \ge 0.0002051014, \tag{9.1}$$
where the bound is found at $k = 219.99338\ldots$; there the deficit in (1.2) is $0.5617\, k^3$. The margin is small only because the deficit has order $k^3$ and the bound has order $k^5$.

| $k$ | 20 | 60 | 100 | 140 | 180 | 220 |
|---|---|---|---|---|---|---|
| deficit$/k^3 \ge$ | 0.523304 | 0.546487 | 0.557900 | 0.559505 | 0.566376 | 0.561758 |

: Certified lower bounds for $\big(\frac{8}{45\pi}k^5 - R_1(B^3, k^2)\big)/k^3$.

For comparison, the two-term law for smooth cavities [BD77] predicts $\frac{16}{9\pi} = 0.5658\ldots$ in the mean.

```{=latex}
\begin{proposition}[The optimal constant in Pólya's inequality on the ball]
The supremum of $N_{\mathrm{Max}}(B^3, k^2)/(2W_3)$ over $k > 0$ is
\[\frac{315\pi}{4k_*^3} = 1.081023673\ldots, \qquad k_* = 6.116764264\ldots,\]
where $k_*$ is the second zero of $\psi_1'$. It is attained at $k_*$ only, where $N_{\mathrm{Max}} = 35$.
\end{proposition}
```

<!-- statement
id: WP19-P2
label: PROVED
certificate: cert/cert.log
-->

*Proof of Proposition 2.* On a gap the quotient decreases, so only the eigenvalues matter. For $k \ge 88.3$, (1.3) gives at most $1 + \frac{9\pi}{4}(k^{-1} + k^{-2}) < 1.080959$. Below $88.3$ the enclosures give the stated value at $k_*$, and at most $1.070311$ at every other eigenvalue. $\square$

*The constants of Section 8.* Part D of the program encloses the $98$ zeros of $\mathrm{Ai}(-y)$ and the $99$ zeros of $\mathrm{Ai}'(-y)$ below $60$. Below $y = 20$ it uses the Maclaurin series; from $20$ to $60$ it uses the two-sided phase bounds in the proof of Lemma 3, and the two methods agree on the count at $20$. From the zeros it computes the steps $p_i, c_i$ and the bound for $Q$ on $[y_1, 60]$, then $J$ from its closed form, and evaluates $(\mathcal S - \mathcal E)/k^3$.

*Reproducibility.* Builds with optimization levels 0 and 2 give byte-identical output. A disassembly of both shows no floating-point arithmetic. As in any computer-assisted proof, correctness rests on the source code, the compiler and the machine. The program has not been verified formally.

*Beyond the theorem.* A separate floating-point enumeration to $k = 400$ finds $17{,}086$ eigenvalues at which $N_{\mathrm{Max}} > 2W_3$, the last one at $k = 399.96$. At $k = 400$ the count is $9{,}052{,}992$, against $2W_3 = 9{,}054{,}147.9$. These numbers are observations and are not used.

# Lean 4 formalization {#sec.lean}

Selected algebraic steps, listed in the table below, are formalized in Lean 4 [dMU21], without Mathlib, over an arbitrary linearly ordered field. The five content modules `Basic`, `Pillbox`, `TESubset`, `Berezin` and `AiryTail`, and the module `AxiomCheck`, contain no `sorry`; the 20 theorems checked by `AxiomCheck` use no axioms beyond the standard `propext`, `Classical.choice` and `Quot.sound`. The table lists the 12 main ones. The other 8 are auxiliary: `pillbox_small`, the constant identities `berezin_constant`, `ball_weyl`, `ball_berezin` and `cmax_form`, and the lemmas `oddSum_eq`, `turning_bound` and `hermite_quarter`.

| Statement | Lean theorem |
|---|---|
| Inequality from (5.2), oscillatory side | `langer_osc` |
| Inequality from (5.3), evanescent side | `langer_evan` |
| Inequality from (6.2) | `third_deriv_poly` |
| $3u^2 - 8u + 8 > 0$ in Lemma 5 | `b_mono_quad` |
| Quadratic losses absorbed beyond a threshold | `loss_scaling`, `tail_budget` |
| Smooth part plus excess gives the tail bound | `airy_tail_assembly` |
| Tail and finite range together give all $k$ | `all_k_of_tail_and_certificate` |
| No uniform constant in Theorem 1 | `no_uniform_volume_bound` |
| Assembly of Theorem 2 and (1.3) | `te_le_weyl`, `te_riesz_le`, `max_tail` |

: Main formalized statements.

The formalization does not cover Bessel or Airy functions, Sturm comparison, Lemmas 3 and 6, or the decimal constants. Where the assembly theorems need these facts, they enter as hypotheses. It also does not cover the reductions of (5.2), (5.3) and (6.2) to the polynomial inequalities in the table, the value of $J$, or the calculus in Lemmas 5 and 7. Those are proved in the text only. In particular `all_k_of_tail_and_certificate` is an implication. Its finite-range hypothesis is supplied by the certificate of Section 9, which is a C program and is not checked in Lean.

# Code and data {#sec.code}

The following files accompany this paper.

- `maxwell_cert.c`: the interval program of Section 9, with its log `cert.log`, the list `roots.tsv` of all $11{,}964$ enclosures, checksums and build instructions. It runs in under a minute.
- `spot_check.py`: a floating-point comparison of `roots.tsv` with separately computed zeros. Its output is in `spot_check.log`.
- `airy_tail_budget.py`: a floating-point version of the tail budget, for comparison: the envelopes of Lemma 3, the constant $J$, the budget of Section 8, and the tests at three values of $k$. It runs in about one second.
- `spectrum_enumeration.py`: the enumeration of the ball modes with $k \le 400$ used for the last remark of Section 9. It runs in a few seconds.
- `spectrum_checks.py`: spot checks of phase bounds on the ball, the threshold in (1.3), and the mode counts for the cube.
- The Lean 4 (v4.36.0) development of Section 10.

What each of these checks, and what rests on the text alone, is stated in Sections 9 and 10.

The code and data are archived at https://github.com/mik-tf/maxwell-polya-berezin-trichotomy (DOI: 10.5281/zenodo.25569905).

# Concluding remarks {#sec.concluding}

For Maxwell cavities, Pólya's inequality and its Riesz means fail over general domains with every constant, because a thin cavity supports modes that do not see its height. That thin domains defeat every such bound is due to Ferraresso and Provenzano [PF26]. On the unit ball the TE modes satisfy both inequalities, and the TM modes carry every violation of the counting inequality. Averaging removes the violations: the sharp Berezin bound (1.2) holds for every $k > 0$. For large $k$ this follows from an Airy comparison that is uniform in the angular momentum and has a definite sign, and for $k \le 220$ from a finite computation in interval arithmetic.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to N. Filonov, M. Levitin, I. Polterovich and D. A. Sher, whose proof of Pólya's conjecture for balls in *Pólya's conjecture for Euclidean balls*, Invent. Math. 234 (2023) [FLPS23], is the starting point of the polarization split on the ball.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

[BD77] R. Balian, B. Duplantier, "Electromagnetic waves near perfect conductors. I. Multiple scattering expansions. Distribution of modes", Ann. Phys. (N.Y.) 104 (1977), 300-335. https://doi.org/10.1016/0003-4916(77)90334-7

[Ber72] F. A. Berezin, "Covariant and contravariant symbols of operators", Math. USSR Izv. 6 (1972), 1117-1151. https://doi.org/10.1070/IM1972v006n05ABEH001913

[CD19] M. Costabel and M. Dauge, "Maxwell eigenmodes in product domains", preprint (2018). https://arxiv.org/abs/1809.01509

[DLMF] NIST Digital Library of Mathematical Functions, Section 9.11. https://dlmf.nist.gov/9.11

[dMU21] L. de Moura, S. Ullrich, "The Lean 4 theorem prover and programming language", in: Automated Deduction, CADE 28, Lecture Notes in Computer Science 12699, Springer, 2021, 625-635. https://doi.org/10.1007/978-3-030-79876-5_37

[Fil05] N. Filonov, "On an inequality between Dirichlet and Neumann eigenvalues for the Laplace operator", St. Petersburg Math. J. 16 (2005), 413-416. https://doi.org/10.1090/S1061-0022-05-00857-5

[Fil13] N. Filonov, "Weyl asymptotics for the spectrum of the Maxwell operator in Lipschitz domains of arbitrary dimension", St. Petersburg Math. J. 25 (2013), 117-149. https://doi.org/10.1090/S1061-0022-2013-01282-9

[FLPS23] N. Filonov, M. Levitin, I. Polterovich, D. A. Sher, "Pólya's conjecture for Euclidean balls", Invent. Math. 234 (2023), 129-169. https://doi.org/10.1007/s00222-023-01198-1

[FLW22] R. L. Frank, A. Laptev, T. Weidl, "Schrödinger Operators: Eigenvalues and Lieb-Thirring Inequalities", Cambridge University Press, 2022. https://doi.org/10.1017/9781009218436

[GLW11] L. Geisinger, A. Laptev, T. Weidl, "Geometrical versions of improved Berezin-Li-Yau inequalities", J. Spectral Theory 1 (2011), 87-109. https://doi.org/10.4171/JST/4

[IKKN06] A. Ivić, E. Krätzel, M. Kühleitner and W. G. Nowak, "Lattice points in large regions and related arithmetic functions: recent developments in a very classic topic", preprint (2004). https://arxiv.org/abs/math/0410522

[KLZ24] D. Krejčiřík, P. D. Lamberti and M. Zaccaron, "A note on the failure of the Faber-Krahn inequality for the vector Laplacian", preprint (2024). https://arxiv.org/abs/2409.07206

[Lap97] A. Laptev, "Dirichlet and Neumann eigenvalue problems on domains in Euclidean spaces", J. Funct. Anal. 151 (1997), 531-545. https://doi.org/10.1006/jfan.1997.3155

[LPS26] P. D. Lamberti, L. Provenzano and R. Sempio, "On a shape optimisation problem for Maxwell's eigenvalues on cuboids", preprint (2026). https://arxiv.org/abs/2607.26983

[LY83] P. Li, S. T. Yau, "On the Schrödinger equation and the eigenvalue problem", Comm. Math. Phys. 88 (1983), 309-318. https://doi.org/10.1007/BF01213210

[PF26] F. Ferraresso and L. Provenzano, "A note on the Maxwell's eigenvalues on thin sets", preprint (2025; version 2, 2026). https://arxiv.org/abs/2510.01846

[Pol61] G. Pólya, "On the eigenvalues of vibrating membranes", Proc. London Math. Soc. (3) 11 (1961), 419-433. https://doi.org/10.1112/plms/s3-11.1.419

[Roh25] J. Rohleder, "Curl curl versus Dirichlet Laplacian eigenvalues", Bull. London Math. Soc. 57 (2025), 2738-2747. https://doi.org/10.1112/blms.70121

[Saf84] Yu. G. Safarov, "Asymptotic behavior of the spectrum of the Maxwell operator", J. Soviet Math. 27 (1984), 2655-2661. https://doi.org/10.1007/BF01103726
