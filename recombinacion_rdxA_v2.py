#!/usr/bin/env python3
"""recombinacion_rdxA_v2.py - (v2: igual que recombinacion_rdxA.py, y ademas guarda tablas y distribuciones de permutacion con --save) PHI-like test, four-gamete/R_m and Max-chi2 for the rdxA window (needs phi_rdxA.py in the same folder).
python recombinacion_rdxA.py --msa Alin_nucleotide_fig3Multiple_alignment.fa --template rdxA_hpl_HPB8_592_CDS.fna \
   --refs rdxA_nucs_referencia_3011.fasta --ref-ids hpl,hpv,hpb,hpd --exclude 10303,10317,10311 --skip-codons 47,48
"""
import argparse, collections, itertools, random
import numpy as np
from phi_rdxA import read_fasta, smith_waterman, incompat_score, COMP, STOPS

def build(a):
    tpl = list(read_fasta(a.template).values())[0]; allrefs = read_fasta(a.refs); seqs = {}
    for k, v in read_fasta(a.msa).items():
        name = k.split("|")[0]
        if name in a.exclude.split(","): continue
        q = v.replace("-", "").translate(COMP); row = ["-"] * (a.hi - a.lo + 1)
        for i, j in smith_waterman(tpl, q):
            if a.lo <= i + 1 <= a.hi: row[i + 1 - a.lo] = q[j]
        seqs[name] = "".join(row)
    for rid in a.ref_ids.split(","):
        if rid == "hpl": seqs[rid] = tpl[a.lo - 1:a.hi]
        else:
            key = [k for k in allrefs if k.startswith(rid + ":")][0]; seqs[rid] = allrefs[key][a.lo - 1:a.hi]
    return seqs

def main():
    ap = argparse.ArgumentParser()
    for x in ("msa", "template", "refs", "ref-ids"): ap.add_argument("--" + x, required=True)
    ap.add_argument("--exclude", default=""); ap.add_argument("--skip-codons", default="")
    ap.add_argument("--lo", type=int, default=133); ap.add_argument("--hi", type=int, default=438)
    ap.add_argument("--perm", type=int, default=5000); ap.add_argument("--save", default="")
    a = ap.parse_args(); seqs = build(a); names = list(seqs)
    skip = {int(x) - 45 for x in a.skip_codons.split(",") if x}
    cols = []; pos = []
    for c in range((a.hi - a.lo + 1) // 3):
        cs = [seqs[n][3*c:3*c+3] for n in names]
        if c in skip or any("-" in x or x in STOPS for x in cs): continue
        cols += ["".join(x[k] for x in cs) for k in range(3)]; pos += [a.lo + 3*c + k for k in range(3)]
    seg_i = [i for i, c in enumerate(cols) if len(set(c)) > 1]; seg = [cols[i] for i in seg_i]
    inf_i = [i for i in seg_i if sum(v >= 2 for v in collections.Counter(cols[i]).values()) >= 2]; inf = [cols[i] for i in inf_i]
    res = {"names": names, "inf_pos": [pos[i] for i in inf_i], "inf_alleles": [collections.Counter(cols[i]) for i in inf_i]}
    m = len(inf); M = np.zeros((m, m))
    for i in range(m):
        for j in range(i + 1, m): M[i, j] = M[j, i] = incompat_score(inf[i], inf[j])
    print(f"sequences={len(names)} sites={len(cols)} segregating={len(seg)} informative={m} incompatible_pairs={int((M>0).sum()//2)}/{m*(m-1)//2}")
    rng = random.Random(7)
    for w in (5, 10):
        f = lambda o: np.mean([M[o[x], o[y]] for x in range(m) for y in range(x+1, min(x+w+1, m))])
        obs = f(list(range(m))); cnt = 0; dist = []
        for _ in range(a.perm):
            o = list(range(m)); rng.shuffle(o); v = f(o); dist.append(v); cnt += v <= obs
        res[f"phi{w}"] = (obs, dist)
        print(f"PHI w={w}: Phi={obs:.3f} P={(cnt+1)/(a.perm+1):.3f}")
    bis = [c for c in seg if len(set(c)) == 2]
    iv = sorted([(i, j) for i in range(len(bis)) for j in range(i+1, len(bis)) if len(set(zip(bis[i], bis[j]))) == 4], key=lambda t: t[1])
    rm, last = 0, -1
    for x, y in iv:
        if x >= last: rm += 1; last = y
    print(f"four-gamete incompatible pairs={len(iv)} of {len([c for c in inf if len(set(c))==2])*(len([c for c in inf if len(set(c))==2])-1)//2} pairs of biallelic informative sites; R_m={rm}")
    S = np.array([[ord(ch) for ch in c] for c in seg]).T; pairs = list(itertools.combinations(range(len(names)), 2))
    def maxchi(X, h):
        D = np.array([(X[i] != X[j]) for i, j in pairs]).astype(int)
        cs = np.concatenate([np.zeros((D.shape[0], 1), int), np.cumsum(D, 1)], 1); best = 0
        for k in range(h, X.shape[1] - h + 1):
            mL = cs[:, k] - cs[:, k-h]; mR = cs[:, k+h] - cs[:, k]
            den = h * h * (mL + mR) * (2*h - mL - mR); num = (mL*(h-mR) - (h-mL)*mR)**2 * 2 * h
            best = max(best, np.where(den > 0, num / np.where(den > 0, den, 1), 0).max())
        return best
    rs = np.random.default_rng(3)
    for h in (6, 8, 10):
        obs = maxchi(S, h); dm = [maxchi(S[:, rs.permutation(S.shape[1])], h) for _ in range(1000)]; cnt = sum(v >= obs for v in dm); res[f"maxchi{h}"] = (obs, dm)
        print(f"MaxChi2 h={h}: {obs:.2f} P={(cnt+1)/1001:.3f}")
    if a.save:
        import json
        res["M"] = M.tolist(); res["Rm"] = rm; res["four_gamete_pairs"] = len(iv); res["n_bialelic_inf"] = len([c for c in inf if len(set(c)) == 2])
        res["inf_alleles"] = [dict(x) for x in res["inf_alleles"]]
        json.dump(res, open(a.save, "w"))
main()
