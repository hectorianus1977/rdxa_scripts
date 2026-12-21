#!/usr/bin/env python3
"""
analisis_escenarios.py
Uso: python analisis_escenarios.py REFS HPL GRO --refs-set {pylori,all} --gro-set {filtered,all} --tag A --boot 1000 --perm 5000 --seed 1
"""
import argparse, itertools, math
import numpy as np, pandas as pd
B="TCAG"; AAS="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CT={a+b+c:AAS[i] for i,(a,b,c) in enumerate(itertools.product(B,B,B))}; STOP={"TAA","TAG","TGA"}
def read_fasta(p):
    d={};n=None
    for l in open(p):
        l=l.strip()
        if l.startswith(">"): n=l[1:].split()[0].split("|")[0].replace(":","_"); d[n]=""
        elif n: d[n]+=l.upper()
    return d
tr=lambda s:"".join(CT.get(s[i:i+3],"X") for i in range(0,len(s)-2,3))
def nw(a,b,m=3,mm=-1,g=-5):
    n,k=len(a),len(b); H=np.zeros((n+1,k+1)); T=np.zeros((n+1,k+1),int)
    H[:,0]=np.arange(n+1)*g; H[0,:]=np.arange(k+1)*g; T[1:,0]=1; T[0,1:]=2
    for i in range(1,n+1):
        for j in range(1,k+1):
            c=[H[i-1,j-1]+(m if a[i-1]==b[j-1] else mm),H[i-1,j]+g,H[i,j-1]+g]; t=int(np.argmax(c)); H[i,j]=c[t]; T[i,j]=t
    i,j=n,k; mp={}
    while i>0 or j>0:
        t=T[i,j]
        if i>0 and j>0 and t==0: mp[j-1]=i-1; i-=1; j-=1
        elif i>0 and (j==0 or t==1): i-=1
        else: j-=1
    return mp
def csyn(c):
    s=0
    for p in range(3):
        for b in "ACGT":
            if b!=c[p]:
                m=c[:p]+b+c[p+1:]
                if m not in STOP and CT[m]==CT[c]: s+=1/3
    return s
_pc={}
def pcod(c1,c2):
    k=(c1,c2)
    if k in _pc: return _pc[k]
    if "-" in c1+c2 or c1 in STOP or c2 in STOP: r=(0,)*7
    else:
        s=(csyn(c1)+csyn(c2))/2; nd=sum(x!=y for x,y in zip(c1,c2)); Sd=Nd=0; v=0
        if c1!=c2:
            pos=[i for i in range(3) if c1[i]!=c2[i]]
            for pm in itertools.permutations(pos):
                cur=c1; sd=nn=0; ok=True
                for p in pm:
                    nx=cur[:p]+c2[p]+cur[p+1:]
                    if nx in STOP: ok=False; break
                    if CT[cur]==CT[nx]: sd+=1
                    else: nn+=1
                    cur=nx
                if ok: Sd+=sd; Nd+=nn; v+=1
            if v: Sd/=v; Nd/=v
        r=(1,nd,s,3-s,Sd,Nd,3)
    _pc[k]=r; return r
jc=lambda p:-0.75*math.log(1-4*p/3) if 0<=p<0.75 else float("nan")
def agg(T,pairs):
    t=sum(T[i,j] for i,j in pairs)
    if t[6]==0: return dict(p=np.nan,dS=np.nan,dN=np.nan,w=np.nan)
    dS=jc(t[4]/t[2]); dN=jc(t[5]/t[3])
    return dict(p=t[1]/t[6],dS=dS,dN=dN,w=dN/dS if dS>0 else np.nan)
def stats(A,g1,g2,cod=None):
    T=(A if cod is None else A[:,:,cod,:]).sum(2)
    a=agg(T,list(itertools.combinations(g1,2))); b=agg(T,list(itertools.combinations(g2,2))); c=agg(T,[(i,j) for i in g1 for j in g2])
    pw=(a["p"]+b["p"])/2
    return dict(pi_ref=a["p"],pi_gro=b["p"],Dxy=c["p"],Da=c["p"]-pw,Fst=1-pw/c["p"],
                dS_ref=a["dS"],dN_ref=a["dN"],w_ref=a["w"],dS_gro=b["dS"],dN_gro=b["dN"],w_gro=b["w"],
                dS_xy=c["dS"],dN_xy=c["dN"],w_xy=c["w"])
if __name__=="__main__":
    ap=argparse.ArgumentParser(); ap.add_argument("refs"); ap.add_argument("hpl"); ap.add_argument("gro")
    ap.add_argument("--refs-set",choices=["pylori","all"],default="pylori"); ap.add_argument("--gro-set",choices=["filtered","all"],default="filtered")
    ap.add_argument("--tag",default="A"); ap.add_argument("--w0",type=int,default=45); ap.add_argument("--w1",type=int,default=146)
    ap.add_argument("--boot",type=int,default=1000); ap.add_argument("--perm",type=int,default=5000); ap.add_argument("--seed",type=int,default=1)
    ap.add_argument("--exclude",nargs="*",default=["10303","10317","10311"])
    a=ap.parse_args()
    refs=read_fasta(a.refs); refs.update(read_fasta(a.hpl)); gro=read_fasta(a.gro)
    hp=tr([v for k,v in refs.items() if k.startswith("hpl")][0]); W={}
    for k,s in refs.items():
        s=s[:len(s)//3*3]; mp=nw(tr(s).rstrip("*"),hp)
        W[k]=[s[3*mp[c]:3*mp[c]+3] if c in mp else "---" for c in range(a.w0-1,a.w1)]
    for k,s in gro.items(): W[k]=[s[3*i:3*i+3] for i in range(len(s)//3)]
    g1n=sorted(k for k in refs if a.refs_set=="all" or k.startswith(("hpv","hpb","hpd","hpl")))
    g2n=sorted(k for k in gro if a.gro_set=="all" or k not in a.exclude)
    ids=g1n+g2n; n=len(ids); nc=len(W[ids[0]]); g1=list(range(len(g1n))); g2=list(range(len(g1n),n))
    A=np.zeros((n,n,nc,7))
    for i,j in itertools.combinations(range(n),2):
        for c in range(nc): r=pcod(W[ids[i]][c],W[ids[j]][c]); A[i,j,c]=r; A[j,i,c]=r
    obs=stats(A,g1,g2); rng=np.random.default_rng(a.seed)
    bs=pd.DataFrame([stats(A,g1,g2,rng.integers(0,nc,nc)) for _ in range(a.boot)])
    T=A.sum(2); P=T[:,:,1]/np.where(T[:,:,6]>0,T[:,:,6],1); iu=list(itertools.combinations(range(n),2))
    def fst(lab):
        # mismo estadistico que Hudson Fst reportado: 1 - ((pi1+pi2)/2)/Dxy
        p1=np.mean([P[i,j] for i,j in iu if lab[i]==lab[j]==0]); p2=np.mean([P[i,j] for i,j in iu if lab[i]==lab[j]==1])
        b=np.mean([P[i,j] for i,j in iu if lab[i]!=lab[j]]); return 1-((p1+p2)/2)/b
    lab=np.array([0]*len(g1)+[1]*len(g2)); f0=fst(lab)
    print(f"Fst observado (estadistico de permutacion) = {f0:.4f}; Fst reportado = {obs['Fst']:.4f}")
    nan_boot={k:int(bs[k].isna().sum()) for k in ["dS_ref","dN_ref","w_ref","dS_gro","dN_gro","w_gro","dS_xy","dN_xy","w_xy"]}
    print("Replicas bootstrap con valor indefinido (p>=0.75 en Jukes-Cantor, o dS=0):",nan_boot)
    ge=sum(fst(rng.permutation(lab))>=f0 for _ in range(a.perm))
    full=[c for c in range(nc) if all("-" not in W[x][c] and W[x][c] not in STOP for x in ids)]
    cats={"monomorphic":0,"fixed":0,"shared_polymorphic":0,"private_ref":0,"private_Guerrero":0}; S_ref=S_gro=0; nonsyn_seg=0; nsites=0
    for c in full:
        for t in range(3):
            b1=[W[ids[i]][c][t] for i in g1]; b2=[W[ids[i]][c][t] for i in g2]; s1,s2=set(b1),set(b2); nsites+=1
            if len(s1)>1: S_ref+=1
            if len(s2)>1: S_gro+=1
            if len(s1|s2)==1: cats["monomorphic"]+=1; continue
            if not(s1&s2): cats["fixed"]+=1
            elif len(s1)>1 and len(s2)>1: cats["shared_polymorphic"]+=1
            elif len(s1)>1: cats["private_ref"]+=1
            elif len(s2)>1: cats["private_Guerrero"]+=1
            else: cats["shared_polymorphic"]+=1
            if len({CT[W[x][c]] for x in ids})>1: nonsyn_seg+=1
    S=nsites-cats["monomorphic"]; an=lambda m:sum(1/k for k in range(1,m))
    def ci(k):
        v=bs[k].dropna(); return f"{v.quantile(.025):.4f}-{v.quantile(.975):.4f}" if len(v) else "NA"
    f=lambda x,d=3:"NA" if x!=x else f"{x:.{d}f}"
    rows=[("Sequences (reference / Guerrero)",f"{len(g1)} / {len(g2)}"),
          ("Codons complete in all sequences / sites",f"{len(full)} / {nsites}"),
          ("Segregating sites, S",S),("  private to reference",cats["private_ref"]),("  private to Guerrero",cats["private_Guerrero"]),
          ("  shared polymorphic",cats["shared_polymorphic"]),("  fixed differences",cats["fixed"]),
          ("S in codons with amino acid change",nonsyn_seg),
          ("theta_W per site (pooled)",f"{S/an(n)/nsites:.4f}"),
          ("pi reference [95% CI]",f"{obs['pi_ref']:.4f} [{ci('pi_ref')}]"),("pi Guerrero [95% CI]",f"{obs['pi_gro']:.4f} [{ci('pi_gro')}]"),
          ("Dxy [95% CI]",f"{obs['Dxy']:.4f} [{ci('Dxy')}]"),("Da [95% CI]",f"{obs['Da']:.4f} [{ci('Da')}]"),
          ("Hudson Fst [95% CI]",f"{obs['Fst']:.4f} [{ci('Fst')}]"),("Fst permutation P",f"{(ge+1)/(a.perm+1):.4f}"),
          ("dS / dN / omega, reference",f"{f(obs['dS_ref'])} / {f(obs['dN_ref'])} / {f(obs['w_ref'])}"),
          ("dS / dN / omega, Guerrero",f"{f(obs['dS_gro'])} / {f(obs['dN_gro'])} / {f(obs['w_gro'])}"),
          ("dS / dN / omega, between populations",f"{f(obs['dS_xy'])} / {f(obs['dN_xy'])} / {f(obs['w_xy'])}"),
          ("omega between [95% CI]",ci('w_xy')),
          ("Bootstrap replicates with undefined value (of %d)"%a.boot,"; ".join(f"{k}={v}" for k,v in nan_boot.items() if v) or "none")]
    pd.DataFrame(rows,columns=["Statistic",a.tag]).to_csv(f"tabla_{a.tag}.csv",index=False)
    pd.DataFrame(P,index=ids,columns=ids).to_csv(f"matriz_pdist_{a.tag}.csv")
