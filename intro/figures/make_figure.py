"""Figure 1 of the introductory text. Run from this directory: python3 make_figure.py
Reads the enclosed zeros from ../../cert/roots.tsv. Floating point, for illustration only."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

z, w, te = [], [], []
for line in open("../../cert/roots.tsv"):
    if line.startswith("#") or line.startswith("l"):
        continue
    l, typ, s, x = line.split()
    z.append((int(x) + 0.5) / 2**32); w.append(2 * int(l) + 1); te.append(typ == "TE")
i = np.argsort(z)
z, w, te = np.array(z)[i], np.array(w)[i], np.array(te)[i]

def count(k, m=slice(None)):
    return int(w[m][z[m] <= k].sum())

def total(k):
    j = z <= k
    return float((w[j] * (k * k - z[j]**2)).sum())

weyl = lambda k: 4 * k**3 / (9 * np.pi)
bound = lambda k: 8 * k**5 / (45 * np.pi)

for k in (2.75, 6.1167643, 20.0, 219.99338304):
    print(k, "N", count(k), "TE", count(k, te), "TM", count(k, ~te), "Weyl", round(weyl(k), 4),
          "N/Weyl", round(count(k) / weyl(k), 5), "R1", round(total(k), 5),
          "bound", round(bound(k), 5), "ratio", round(total(k) / bound(k), 6))

ks = np.sort(np.concatenate([np.linspace(2, 30, 3000), z[z < 30], z[z < 30] - 1e-9]))
fig, ax = plt.subplots(figsize=(6.0, 3.6), dpi=200)
ax.plot(ks, [count(k) / weyl(k) for k in ks], color="#c0392b", lw=0.9,
        label="number of modes / Weyl value")
ax.plot(ks, [total(k) / bound(k) for k in ks], color="#2874a6", lw=2,
        label="averaged sum / sharp bound")
ax.axhline(1, color="k", ls="--", lw=1)
ax.set_xlabel("wave number k"); ax.set_ylabel("ratio")
ax.set_xlim(2, 30); ax.set_ylim(0, 1.2)
ax.legend(frameon=False, loc="lower right"); ax.grid(alpha=0.25)
fig.tight_layout(); fig.savefig("fig1_ratios.png")
