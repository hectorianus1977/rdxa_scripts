#!/usr/bin/env python3
"""
figura1_distancias_sitios_v2.py
Figura 1: (a) distancias p por pares; (b) sitios segregantes a lo largo de la ventana (escenario A, primario).
Cambio respecto a la version anterior: solo esta descripcion (antes decia escenario B por la nomenclatura previa).
Uso: python figura1_distancias_sitios_v2.py data/REFS_9.fasta data/HPL.fasta data/guerrero_16_crudo.fasta
Salida: Figure1_distances_and_sites.png / .pdf
"""
import sys, itertools, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
B="TCAG"; AAS="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CT={a+b+c:AAS[i] for i,(a,b,c) in enumerate(itertools.product(B,B,B))}; STOP={"TAA","TAG","TGA"}
tr=lambda s:"".join(CT.get(s[i:i+3],"X") for i in range(0,len(s)-2,3))
comp=lambda s:s.translate(str.maketrans("ACGT","TGCA"))
def rf(p):
    d={};n=None
    for l in open(p):
        l=l.strip()
        if l.startswith(">"): n=l[1:].split()[0].split("|")[0].replace(":","_"); d[n]=""
        elif n: d[n]+=l.upper()
    return d
def sw(a,b,m=2,mm=-3,g=-4):
    n,k=len(a),len(b); H=[[0]*(k+1) for _ in range(n+1)]; best=(0,0,0)
    for i in range(1,n+1):
        for j in range(1,k+1):
            s=max(0,H[i-1][j-1]+(m if a[i-1]==b[j-1] else mm),H[i-1][j]+g,H[i][j-1]+g); H[i][j]=s
            if s>best[0]: best=(s,i,j)
    _,i,j=best; o=[]
    while i>0 and j>0 and H[i][j]>0:
        h=H[i][j]
        if h==H[i-1][j-1]+(m if a[i-1]==b[j-1] else mm): o.append((i-1,j-1)); i-=1; j-=1
        elif h==H[i-1][j]+g: i-=1
        else: j-=1
    return o[::-1]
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
ap=argparse.ArgumentParser(); ap.add_argument("refs"); ap.add_argument("hpl"); ap.add_argument("gro")
ap.add_argument("--w0",type=int,default=45); ap.add_argument("--w1",type=int,default=146)
ap.add_argument("--exclude",nargs="*",default=["10303","10311","10317"]); ap.add_argument("--prefix",default="Figure1_distances_and_sites")
a=ap.parse_args()
nuc="".join(l.strip() for l in open(a.hpl) if not l.startswith(">")).upper(); hp=tr(nuc)
refs=rf(a.refs); refs["hpl_HPB8_592"]=nuc; G=rf(a.gro); nc=a.w1-a.w0+1; W={}
for k,s in G.items():
    if k in a.exclude: continue
    q=comp(s.replace("-","")); arr=["-"]*len(nuc)
    for qi,rj in sw(q,nuc): arr[rj]=q[qi]
    w="".join(arr)[3*(a.w0-1):3*a.w1]; W[k]=[w[3*i:3*i+3] for i in range(nc)]
for k,s in refs.items():
    if not k.startswith(("hpv","hpb","hpd","hpl")): continue
    s=s[:len(s)//3*3]; mp=nw(tr(s).rstrip("*"),hp)
    W[k]=[s[3*mp[c]:3*mp[c]+3] if c in mp else "---" for c in range(a.w0-1,a.w1)]
g1=[k for k in W if k.startswith(("hpv","hpb","hpd","hpl"))]; g2=[k for k in W if k not in g1]; ids=g1+g2
def pdist(x,y):
    d=n=0
    for c1,c2 in zip(W[x],W[y]):
        if "-" in c1+c2 or c1 in STOP or c2 in STOP: continue
        d+=sum(p!=q for p,q in zip(c1,c2)); n+=3
    return d/n
wi=[pdist(x,y) for x,y in itertools.combinations(g1,2)]; wg=[pdist(x,y) for x,y in itertools.combinations(g2,2)]; bw=[pdist(x,y) for x in g1 for y in g2]
full=[c for c in range(nc) if all("-" not in W[x][c] and W[x][c] not in STOP for x in ids)]
pos=[];cat=[]
for c in full:
    for t in range(3):
        b1={W[x][c][t] for x in g1}; b2={W[x][c][t] for x in g2}
        if len(b1|b2)==1: continue
        k=("fixed" if not(b1&b2) else "Shared polymorphic" if (len(b1)>1 and len(b2)>1) else "Private to reference" if len(b1)>1 else "Private to Guerrero" if len(b2)>1 else "Shared polymorphic")
        pos.append(3*(a.w0-1)+1+3*c+t); cat.append(k)
cols={"Private to Guerrero":"#d95f02","Private to reference":"#1b9e77","Shared polymorphic":"#7570b3"}
plt.rcParams.update({"font.size":9})
fig,ax=plt.subplots(1,2,figsize=(11,4.4),gridspec_kw={"width_ratios":[1,1.5]})
data=[wi,wg,bw]; labs=[f"Ref–Ref\n(n = {len(wi)})",f"Guerrero–Guerrero\n(n = {len(wg)})",f"Ref–Guerrero\n(n = {len(bw)})"]
ax[0].boxplot(data,tick_labels=labs,showfliers=False,widths=.5); rng=np.random.default_rng(1)
for i,d in enumerate(data,1): ax[0].scatter(i+rng.uniform(-.12,.12,len(d)),d,s=12,alpha=.6,color="k",zorder=3)
ax[0].set_ylabel("Pairwise p-distance (nt)",fontsize=10); ax[0].set_title("(a)",loc="left",fontweight="bold",fontsize=11)
used=set()
for p,k in zip(pos,cat): ax[1].vlines(p,0,1,color=cols[k],lw=1.6,label=None if k in used else k); used.add(k)
q50=3*49+1; ax[1].axvline(q50,color="red",ls="--",lw=1); ax[1].text(q50+3,1.03,"Q50*",color="red",fontsize=9)
ax[1].set_xlim(3*(a.w0-1)+1,3*a.w1); ax[1].set_ylim(0,1.12); ax[1].set_yticks([])
ax[1].set_xlabel("Position in hpl CDS (nt)",fontsize=10); ax[1].set_title("(b)",loc="left",fontweight="bold",fontsize=11)
ax[1].set_title("Segregating sites along the window",fontsize=9,loc="center")
ax[1].legend(loc="upper center",bbox_to_anchor=(.5,-.22),ncol=3,frameon=False,fontsize=9)
plt.tight_layout(); plt.savefig(a.prefix+".png",dpi=300,bbox_inches="tight"); plt.savefig(a.prefix+".pdf",bbox_inches="tight")
import collections; print("pairs",len(wi),len(wg),len(bw),dict(collections.Counter(cat)),"complete codons",len(full))
