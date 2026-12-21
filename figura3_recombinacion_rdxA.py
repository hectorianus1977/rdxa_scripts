#!/usr/bin/env python3
"""
figura3_recombinacion_rdxA.py
Figura 3: (a) puntaje de incompatibilidad entre sitios informativos; (b) distribucion de Phi_5 tras 5000
permutaciones; (c) distribucion del chi2 maximo (semiventana de 8 sitios) tras 1000 permutaciones.
Uso: python figura3_recombinacion_rdxA.py results/recombinacion/recomb_resultados.json --prefix Figure3_recombination
(el json lo escribe recombinacion_rdxA_v2.py con --save)
"""
import json, argparse, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ap = argparse.ArgumentParser(); ap.add_argument("json"); ap.add_argument("--prefix", default="Figure3_recombination"); a = ap.parse_args()
R = json.load(open(a.json)); M = np.array(R["M"]); pos = R["inf_pos"]; m = len(pos)
plt.rcParams.update({"font.size": 9})
fig, ax = plt.subplots(1, 3, figsize=(13, 4.2), gridspec_kw={"width_ratios": [1.15, 1, 1]})
im = ax[0].imshow(M, cmap="Greys", vmin=0, vmax=max(1, M.max()), origin="upper")
ax[0].set_xticks(range(m)); ax[0].set_yticks(range(m))
ax[0].set_xticklabels(pos, rotation=90, fontsize=7); ax[0].set_yticklabels(pos, fontsize=7)
ax[0].set_xlabel("Position in hpl CDS (nt)"); ax[0].set_title("(a)", loc="left", fontweight="bold")
cb = fig.colorbar(im, ax=ax[0], fraction=0.046, pad=0.03, ticks=[0, 1, 2]); cb.set_label("Incompatibility score")
obs, dist = R["phi5"]; ax[1].hist(dist, bins=30, color="#bbbbbb", edgecolor="white")
ax[1].axvline(obs, color="red", lw=1.8); ax[1].set_xlabel(r"$\Phi_5$ (permuted site order)"); ax[1].set_ylabel("Frequency")
ax[1].set_title("(b)", loc="left", fontweight="bold")
obs, dist = R["maxchi8"]; ax[2].hist(dist, bins=30, color="#bbbbbb", edgecolor="white")
ax[2].axvline(obs, color="red", lw=1.8); ax[2].set_xlabel(r"Maximum $\chi^2$ (half-window 8)"); ax[2].set_ylabel("Frequency")
ax[2].set_title("(c)", loc="left", fontweight="bold")
plt.tight_layout(pad=1.5); plt.savefig(a.prefix + ".png", dpi=300, bbox_inches="tight", pad_inches=0.25); plt.savefig(a.prefix + ".pdf", bbox_inches="tight", pad_inches=0.25)
print("figura guardada:", a.prefix)
