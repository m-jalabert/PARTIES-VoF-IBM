"""Four-panel D = 3 mm column-20 outcomes for the ACCESS Discover main document.

    /home/mjalabert314/bire_james25_repro/.venv/bin/python3 make_columns_figure.py figures/columns_D3mm.pdf
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

STUDY = "/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY"
sys.path.insert(0, os.path.join(STUDY, "analysis/scripts"))
import wa_fields as F

OUT = sys.argv[1]
T_REL = 2.5
CASES = [("S6_stability/PB_D3mm_th020_s3j_liq", 65, r"$\theta=20^\circ$: stands"),
         ("S6_stability/PB_D3mm_th040_s3j_liq", 82, r"$\theta=40^\circ$: stands"),
         ("S5_moving/PB_D3mm_th060_s3j_liq", 116, r"$\theta=60^\circ$: collapses"),
         ("S6_stability/PB_D3mm_th075_s3j_liq", 73, r"$\theta=75^\circ$: collapses")]

plt.rcParams.update({"font.size": 8, "font.family": "serif", "mathtext.fontset": "stix"})
fig, axs = plt.subplots(1, 4, figsize=(6.5, 1.55))
for ax, (rel, n, lab) in zip(axs, CASES):
    d = F.load(os.path.join(STUDY, "runs", rel, f"Data_{n}.h5"), fields=("C_L", "C_S"))
    i0, i1 = np.searchsorted(d["x"], [4.0, 12.0])
    j1 = np.searchsorted(d["y"], 5.6)
    x, y = d["x"][i0:i1], d["y"][:j1]
    cl, cs = d["C_L"][:j1, i0:i1], d["C_S"][:j1, i0:i1]
    img = np.ones(cl.shape + (3,))
    img[cs >= 0.5] = (0.80, 0.70, 0.50)
    img[(cl >= 0.5) & (cs < 0.5)] = (0.15, 0.40, 0.85)
    ax.imshow(img, origin="lower", extent=(x[0], x[-1], y[0], y[-1]), interpolation="antialiased")
    ax.set_title(lab + rf" ($+{d['time'] - T_REL:.1f}\,t_g$)", fontsize=8, pad=2)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_linewidth(0.5)
fig.subplots_adjust(left=0.005, right=0.995, bottom=0.01, top=0.86, wspace=0.04)
fig.savefig(OUT, dpi=300)
print("wrote", OUT)
