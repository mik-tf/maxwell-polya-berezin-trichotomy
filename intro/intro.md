---
title: "How many waves fit in a metal box? An introduction to Pólya and Berezin inequalities for electromagnetic cavities"
description: "An introduction, in words, to counting the electromagnetic waves inside a closed metal cavity: what the count is compared with, why no universal bound holds for flat boxes, and what a computer-assisted proof shows for the ball."
author: "Michaël Perreault"
date: "2026-12-23"
format: "article"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "How many waves fit in a metal box?"
---

```{=latex}
\everymath{}
```

```{=latex}
\floatplacement{figure}{!ht}
```

**Abstract.** This companion introduction to the research paper explains, in plain terms, how the electromagnetic waves inside a closed metal cavity are counted, why no universal bound holds for flat boxes, and what a computer-assisted proof shows for the ball.

**Keywords.** Maxwell cavity, Weyl's law, Pólya conjecture, Berezin inequality, electromagnetic modes, ball.

*Version v1.0.1, 2026-12-23. DOI: [10.5281/zenodo.25569905](https://doi.org/10.5281/zenodo.25569905). CC BY 4.0.*

The research paper is *Pólya and Berezin Inequalities for Electromagnetic Cavities: Failure on Thin Pillboxes, a Polarization Split, and the Sharp Berezin Bound on the Ball* [Per26], by the same author. It has the proofs, the code and the data. This text has the idea, in words.

The code and data are archived at https://github.com/mik-tf/maxwell-polya-berezin-trichotomy; the archived DOI is added in version 1.0.1.

# Waves in a closed box {#waves}

A guitar string can only sound at certain pitches, because both of its ends are held fixed. An electromagnetic wave shut inside a metal box is in the same position. The walls conduct perfectly, so the electric field must meet them at a right angle, and only certain waves fit. Each one is called a **mode**. Its pitch is measured by a **wave number** k: the larger k is, the shorter the wave.

The question is a counting question. Given a box and a number k, how many modes have wave number at most k?

For large k there is a good estimate, Weyl's law. The number of modes is close to the volume of the box times k cubed, divided by 3 times pi squared. The shape does not matter, only the volume. We call this estimate the **Weyl value**. The paper asks whether the count can exceed it, and by how much.

# What is known for simpler waves {#scalar}

For sound-like waves that vanish on the walls, the mathematician George Pólya conjectured that the count never exceeds its Weyl value [Pol61]. This is still open for general shapes. It was proved for balls in 2023 [FLPS23].

There is a gentler version, in which one averages. Each mode below the threshold is weighted by how far below the threshold it lies: the threshold is k squared, and the weight is k squared minus the square of the wave number of the mode. A mode that has only just appeared weighs almost nothing. For sound-like waves this averaged sum never exceeds its own Weyl value, whatever the shape. Berezin [Ber72] and Li and Yau [LY83] proved this.

Electromagnetic waves have a direction as well as a size, and the walls treat the parts of the field along them and across them differently. So these results do not carry over by themselves.

# Flat boxes break every bound {#pillbox}

Take a round metal box, like a tin for shoe polish, and make it flatter and flatter. There is a mode whose electric field points straight from the bottom to the top and does not change with height. Its wave number depends only on the width of the tin. Flattening the tin does nothing to it.

The volume, and with it the Weyl value, shrinks to zero. The count stays at least one. So no bound of the form "count at most a constant times the Weyl value" can hold for all boxes. Averaging does not help, because the same mode stays in the averaged sum.

That such bounds fail is already known. Ferraresso and Provenzano showed that some domains of volume one have as many Maxwell eigenvalues as we like, all as close to zero as we like [PF26]. The flat tin is a short explicit example. What is new in the paper is the study of the ball.

# The ball {#ball}

For a ball the modes come in two families. In the first, the electric field runs along spheres around the center; these are the **TE** modes. In the second the magnetic field does so; these are the **TM** modes. The paper shows that the TE modes are a part of the sound-like modes of the same ball. By the known result, they never exceed their share of the Weyl value. So any excess comes from the TM modes.

A worked example, for a ball of radius 1. The first three modes share the wave number 2.7437. At k equal to 2.75 the count is therefore 3, all TM, while the Weyl value is about 2.942. The count is already too large, by 2 percent.

The worst case comes at k close to 6.1168. There are 35 modes there, 8 TE and 27 TM, against a Weyl value of about 32.38. The ratio is 1.0810. The paper proves that this is the largest value the ratio ever takes for the ball.

Now average. At the same k the averaged sum is about 369.3, and its Weyl value is about 484.5. The ratio is 0.762, well below 1. Figure 1 shows both ratios.

![Two ratios for the ball of radius 1, plotted against the wave number k from 2 to 30. The jagged curve is the number of modes divided by the Weyl value; it crosses the dashed line at 1 many times. The thick smooth curve is the averaged sum divided by its Weyl value; it rises toward 1, with small dips, and stays below it.](figures/fig1_ratios.png){width=80%}

The main theorem says that the thick curve in Figure 1 stays below 1 for every k, not only in the range drawn. The bound cannot be improved by any constant factor, because the ratio tends to 1 as k grows.

# How the proof goes {#proof}

The thick curve comes very close to 1. Near k equal to 220 it is only about two parts in ten thousand below. So rough estimates are not enough. The proof has two halves.

**Large k, from 220 on.** The waves in a ball are described by Bessel functions, one for each value of the angular momentum. The paper compares all of them with a single simpler function, the Airy function. The comparison is exact up to a remainder, and the remainder always has the sign that helps. This replaces infinitely many cases by one formula, which is then evaluated with controlled rounding.

**Small k, up to 220.** Here there are 11,964 distinct wave numbers, which stand for about one and a half million modes. A computer program traps each of them in a tiny interval. It works with whole numbers only and always rounds to the safe side. A short argument shows that no wave number is missed: between two neighboring whole numbers there is room for at most one for each angular momentum, and signs at the two ends reveal it.

The first half works from k equal to 212, so the two halves overlap.

# What is checked, and what is not {#limits}

The second half, and one evaluation in the first half, rely on a computer program. The program and its output come with the paper, so that others can run and inspect them. Some algebraic steps are also checked by the proof assistant Lean. Lean does not check the analysis, and it does not check the program.

The result is for the ball. For other shapes the paper does not say whether averaging repairs the count; the flat tins show that it cannot do so for all of them.

# Acknowledgements {-}

We are grateful to N. Filonov, M. Levitin, I. Polterovich and D. A. Sher, whose proof of Pólya's conjecture for balls in *Pólya's conjecture for Euclidean balls*, Invent. Math. 234 (2023), led us to the split into two families of modes on which the paper is built.

# Use of AI {-}

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#read}

*Pólya and Berezin Inequalities for Electromagnetic Cavities: Failure on Thin Pillboxes, a Polarization Split, and the Sharp Berezin Bound on the Ball*, by Michaël Perreault.

# References {#refs .unnumbered}

[Ber72] F. A. Berezin, "Covariant and contravariant symbols of operators", Math. USSR Izv. 6 (1972), 1117-1151. https://doi.org/10.1070/IM1972v006n05ABEH001913

[FLPS23] N. Filonov, M. Levitin, I. Polterovich, D. A. Sher, "Pólya's conjecture for Euclidean balls", Invent. Math. 234 (2023), 129-169. https://doi.org/10.1007/s00222-023-01198-1

[LY83] P. Li, S. T. Yau, "On the Schrödinger equation and the eigenvalue problem", Comm. Math. Phys. 88 (1983), 309-318. https://doi.org/10.1007/BF01213210

[Per26] M. Perreault, *Pólya and Berezin Inequalities for Electromagnetic Cavities: Failure on Thin Pillboxes, a Polarization Split, and the Sharp Berezin Bound on the Ball*, 2026.

[PF26] F. Ferraresso and L. Provenzano, "A note on the Maxwell's eigenvalues on thin sets", preprint (2025; version 2, 2026). https://arxiv.org/abs/2510.01846

[Pol61] G. Pólya, "On the eigenvalues of vibrating membranes", Proc. London Math. Soc. (3) 11 (1961), 419-433. https://doi.org/10.1112/plms/s3-11.1.419
