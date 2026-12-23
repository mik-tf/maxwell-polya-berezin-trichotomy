#!/usr/bin/env python3
"""Rebuild and rerun maxwell_cert.c, writing cert.log and roots.tsv into OUTDIR."""
import os
import subprocess
import sys

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.abspath(sys.argv[1])
os.makedirs(out, exist_ok=True)
exe = os.path.join(out, "cert_O2")
flags = ["-std=gnu11", "-Wall", "-Wextra", "-O2", "-ffp-contract=off",
         "-frounding-math", "-fno-fast-math", "-mno-fma", "-fno-builtin"]
subprocess.run(["gcc", *flags, os.path.join(here, "maxwell_cert.c"), "-o", exe], check=True)
with open(os.path.join(out, "cert.log"), "wb") as log:
    subprocess.run([exe], cwd=out, stdout=log, check=True)
with open(os.path.join(out, "roots.tsv"), "rb") as new, open(os.path.join(here, "roots.tsv"), "rb") as old:
    if new.read() != old.read():
        sys.exit("roots.tsv differs from the committed file")
