#!/usr/bin/env python3
"""
phi_rdxA.py
Funciones auxiliares de recombinacion_rdxA.py (reescritas el 2026-12-21; el archivo original se extravio).

  read_fasta(path)            -> dict {primer_token_del_encabezado: secuencia en mayusculas}
  smith_waterman(a, b)        -> lista de pares (i, j) 0-based de posiciones alineadas (coincidencia +2,
                                 error -3, hueco lineal -4), alineamiento local de maximo puntaje
                                 (a = plantilla, b = consulta)
  incompat_score(s1, s2)      -> puntaje de incompatibilidad entre dos sitios (cadenas con el alelo de cada
                                 secuencia): (combinaciones alelicas distintas) - (alelos del sitio 1)
                                 - (alelos del sitio 2) + (componentes conexos del grafo bipartito que une
                                 los alelos observados juntos). Vale 1 para un par bialelico con las cuatro
                                 combinaciones y 0 para un par compatible.
  COMP, STOPS                 -> tabla de complemento y codones de paro
"""
import numpy as np

COMP = str.maketrans("ACGTacgt", "TGCAtgca")
STOPS = {"TAA", "TAG", "TGA"}


def read_fasta(path):
    d, k = {}, None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith(">"):
                k = line[1:].split()[0]; d[k] = []
            elif k is not None:
                d[k].append(line)
    return {k: "".join(v).upper() for k, v in d.items()}


def smith_waterman(a, b, match=2, mismatch=-3, gap=-4):
    n, m = len(a), len(b)
    A = np.frombuffer(a.encode(), dtype=np.uint8); B = np.frombuffer(b.encode(), dtype=np.uint8)
    H = np.zeros((n + 1, m + 1), dtype=np.int32)
    for i in range(1, n + 1):
        sub = np.where(A[i - 1] == B, match, mismatch)
        diag = H[i - 1, :-1] + sub
        up = H[i - 1, 1:] + gap
        row = np.maximum(0, np.maximum(diag, up))
        # hueco horizontal (en la fila): propagacion secuencial
        out = np.zeros(m + 1, dtype=np.int32)
        for j in range(1, m + 1):
            out[j] = max(row[j - 1], out[j - 1] + gap)
        H[i] = out
    i, j = np.unravel_index(int(np.argmax(H)), H.shape)
    pairs = []
    while i > 0 and j > 0 and H[i, j] > 0:
        h = H[i, j]
        if h == H[i - 1, j - 1] + (match if a[i - 1] == b[j - 1] else mismatch):
            pairs.append((i - 1, j - 1)); i -= 1; j -= 1
        elif h == H[i - 1, j] + gap:
            i -= 1
        else:
            j -= 1
    return pairs[::-1]


def incompat_score(s1, s2):
    combos = set(zip(s1, s2))
    al1 = set(s1); al2 = set(s2)
    parent = {("a", x): ("a", x) for x in al1}
    parent.update({("b", y): ("b", y) for y in al2})

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for x, y in combos:
        rx, ry = find(("a", x)), find(("b", y))
        if rx != ry: parent[rx] = ry
    comps = len({find(k) for k in parent})
    return len(combos) - len(al1) - len(al2) + comps
