# Pólya and Berezin Inequalities for Electromagnetic Cavities: Failure on Thin Pillboxes, a Polarization Split, and the Sharp Berezin Bound on the Ball

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-23.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25569905.svg)](https://doi.org/10.5281/zenodo.25569905)
(DOI: [10.5281/zenodo.25569905](https://doi.org/10.5281/zenodo.25569905))

## Main results

The paper studies Pólya-type inequalities for the Maxwell operator in a perfectly conducting cavity.

- No inequality of this type, for the counting function or for a Riesz mean, holds over all bounded domains. This follows from thin domains of Ferraresso and Provenzano and is not new; thin circular pillboxes give a short explicit example.
- On the unit ball the TE modes satisfy Pólya's inequality, so every violation is due to the TM modes. The first violation is at k = 2.7437...
- On the unit ball the sharp Berezin mean inequality holds for every λ > 0, with strict inequality. The proof is computer-assisted.

The exact hypotheses are in the statements in the paper.

## Contents

- `paper.md`, `maxwell-polya-berezin-trichotomy.pdf`: the paper.
- `intro/`: a shorter introduction, with its figure and the program that draws it.
- `cert/`: the interval program, its log, the list of enclosures, checksums and a floating-point cross-check.
- `code/`: further floating-point checks, which are evidence only.
- `lean/`: Lean 4 development of selected polynomial inequalities and the logical assembly.
- `PROVENANCE.md`: how the work was done.

## Verification

On Linux with gcc, Lean 4.36.0 and, for the floating-point programs, Python 3 with NumPy and SciPy:

```
cd cert
F="-std=gnu11 -Wall -Wextra -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin"
gcc $F -O2 maxwell_cert.c -o cert_O2
./cert_O2 > cert.log
sha256sum -c SHA256SUMS
cd ../lean && lake build && lake env lean MaxwellTrichotomy/AxiomCheck.lean
```

The certificate runs in under a minute. It covers the numerical inputs named in the paper only. The Lean development does not cover the Bessel and Airy analysis or the C program.

## Licenses

The paper, introduction and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
