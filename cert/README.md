# Finite certificate for the Maxwell ball

`maxwell_cert.c` proves the numerical inputs of Sections 8 and 9 of `paper.md` in integer interval
arithmetic (512-bit integers scaled by 2^-256, rounded outwards; no floating point, no libm).
It exits with status 1 on any undecided sign, overflow or failed check.

    F="-std=gnu11 -Wall -Wextra -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin"
    gcc $F -O2 maxwell_cert.c -o cert_O2     # and again with -O0
    ./cert_O2 > cert.log                     # also writes roots.tsv; 41 s at -O2
    sha256sum -c SHA256SUMS

The committed output is byte-identical for `-O0` and `-O2` (gcc 13.3.0, x86-64).

- `replay.py`: builds and runs the program into a given folder and compares `roots.tsv`.
- `cert.log`: all certified constants and margins.
- `roots.tsv`: the 11,964 zeros below 220, each in (X_lo, X_lo + 1) / 2^32.
- `spot_check.py`: independent double-precision cross-check, evidence only. Run
  `python3 spot_check.py roots.tsv` (a few seconds). Its output is in `spot_check.log`.
