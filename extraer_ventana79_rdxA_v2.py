#!/usr/bin/env python3
"""
extraer_ventana79_rdxA_v2.py
Genera el alineamiento de los codones completos en todas las secuencias del escenario A
(13 aislados filtrados + hpb, hpd, hpl, hpv; 79 codones = 237 nt) a partir de las lecturas crudas.
Reutiliza la logica de mapeo de figura1_distancias_sitios_v2.py (complemento, Smith-Waterman contra hpl,
Needleman-Wunsch de las referencias a nivel de aminoacido).

Uso:
  python extraer_ventana79_rdxA_v2.py data/REFS_9.fasta data/HPL.fasta data/guerrero_16_crudo.fasta \
      --out results/rdxA_window_79codons_17seq.fasta
Salidas: FASTA de 17 secuencias x 237 nt, y en pantalla el indice (base 0) del codon 90 y los
aislados con Q50* dentro de la lista de codones completos (argumentos para red_haplotipos_rdxA.py).
"""
import argparse, sys, os, importlib.util, itertools, re
src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figura1_distancias_sitios_v2.py")
txt = open(src).read()
# se ejecuta solo la parte de definiciones y construccion de W de figura1 (hasta 'def pdist')
pre = txt.split("def pdist")[0]
ap = argparse.ArgumentParser(); ap.add_argument("refs"); ap.add_argument("hpl"); ap.add_argument("gro")
ap.add_argument("--out", default="rdxA_window_79codons_17seq.fasta")
ap.add_argument("--exclude", nargs="*", default=["10303", "10311", "10317"])
o = ap.parse_args()
sys.argv = ["figura1", o.refs, o.hpl, o.gro, "--exclude", *o.exclude]
g = {"__name__": "figura1_defs"}
exec(compile(pre, src, "exec"), g)
W, STOP, a, nc = g["W"], g["STOP"], g["a"], g["nc"]
ids = list(W)
full = [c for c in range(nc) if all("-" not in W[x][c] and W[x][c] not in STOP for x in ids)]
os.makedirs(os.path.dirname(os.path.abspath(o.out)), exist_ok=True)
with open(o.out, "w") as f:
    for k in ids: f.write(f">{k}\n{''.join(W[k][c] for c in full)}\n")
codons = [a.w0 + c for c in full]
i90 = codons.index(90)
k90 = [k for k in ids if W[k][full[i90]] in ("AAA", "AAG")]
q50 = [k for k in ids if W[k][49 - a.w0 + 1] == "TAA" or W[k][49 - a.w0 + 1] in ("TAG", "TGA")] if 50 in codons else []
print(f"secuencias={len(ids)} codones completos={len(full)} (nt={3*len(full)})")
print(f"indice (base 0) del codon 90: {i90}; secuencias con K90: {len(k90)}")
print("codones con Q50* (stop en codon 50):", ",".join(k.split('_')[0] for k in ids if W[k][50 - a.w0] in STOP))
