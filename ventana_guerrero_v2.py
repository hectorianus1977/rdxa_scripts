#!/usr/bin/env python3
"""
ventana_guerrero_v2.py
Complementa (NO reverso-complementa) las lecturas de Guerrero, las alinea localmente
(Smith-Waterman, +2/-3/-4) contra el CDS de hpl_HPB8_592, y escribe la ventana
(codones W0-W1, por defecto 45-146 = 306 nt) como una cadena por aislado, con '---'
en los codones que no estan completos y cubiertos.
Uso: python ventana_guerrero_v2.py HPL.fasta GUERRERO.fasta salida.fasta [--w0 45 --w1 146]
"""
import argparse, sys, numpy as np
C = str.maketrans("ACGT", "TGCA")
def rf(p):
    d, n = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): n = l[1:].split()[0].split("|")[0].replace(":", "_"); d[n] = ""
        elif n: d[n] += l.upper()
    return d
def sw(a, b, m=2, mm=-3, g=-4):
    n, k = len(a), len(b); H = np.zeros((n+1, k+1)); T = np.zeros((n+1, k+1), int); best = (0, 0, 0)
    for i in range(1, n+1):
        for j in range(1, k+1):
            c = [0, H[i-1, j-1]+(m if a[i-1] == b[j-1] else mm), H[i-1, j]+g, H[i, j-1]+g]
            t = int(np.argmax(c)); H[i, j] = c[t]; T[i, j] = t
            if H[i, j] > best[0]: best = (H[i, j], i, j)
    sc, i, j = best; mp = {}
    while i > 0 and j > 0 and T[i, j] != 0:
        t = T[i, j]
        if t == 1: mp[j-1] = i-1; i -= 1; j -= 1
        elif t == 2: i -= 1
        else: j -= 1
    return sc, mp
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("hpl"); ap.add_argument("gro"); ap.add_argument("out")
    ap.add_argument("--w0", type=int, default=45); ap.add_argument("--w1", type=int, default=146)
    a = ap.parse_args()
    h = list(rf(a.hpl).values())[0]; g = rf(a.gro); out = []
    for k, s in g.items():
        k = k.replace("_exp", ""); c = s.translate(C)
        sc, mp = sw(c, h)
        w = ""
        for cod in range(a.w0-1, a.w1):
            pos = [3*cod, 3*cod+1, 3*cod+2]
            w += "".join(c[mp[p]] if p in mp else "-" for p in pos) if all(p in mp for p in pos) else "---"
        ncov = sum(w[i:i+3] != "---" for i in range(0, len(w), 3))
        print(f"{k}: score {sc:.0f}, codones cubiertos {ncov}/{a.w1-a.w0+1}", file=sys.stderr)
        out.append(f">{k}\n{w}\n")
    open(a.out, "w").write("".join(out))
