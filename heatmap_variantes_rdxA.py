#!/usr/bin/env python3
"""
heatmap_variantes_rdxA.py
Mapa de variantes de aminoacidos (codones variables) por secuencia, con agrupamiento jerarquico.

Uso:
  python heatmap_variantes_rdxA.py rdxA_nucs_referencia_3011.fasta rdxA_hpl_HPB8_592_CDS.fna Alin_nucleotide_fig3Multiple_alignment.fa \
      [--exclude 10303 10311 10317] [--w0 45 --w1 146] [--prefix Figure2]

Metodo de agrupamiento (columnas):
  distancia = proporcion de codones variables con estado de aminoacido distinto entre dos secuencias
              (eliminacion por pares de codones con hueco); agrupamiento jerarquico aglomerativo
              con enlace promedio (UPGMA; scipy.cluster.hierarchy.linkage, method="average") y
              orden de hojas optimizado (optimal_leaf_ordering). Las filas (codones) se ordenan por posicion.
Salidas: <prefix>_heatmap.png/.pdf, <prefix>_matriz_aa.csv, <prefix>_distancias_aa.csv, <prefix>_linkage.csv
"""
import argparse, itertools
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import linkage, dendrogram, optimal_leaf_ordering
from scipy.spatial.distance import squareform

B="TCAG"; AAS="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CT={a+b+c:AAS[i] for i,(a,b,c) in enumerate(itertools.product(B,B,B))}
tr=lambda s:"".join(CT.get(s[i:i+3],"X") for i in range(0,len(s)-2,3))
comp=lambda s:s.translate(str.maketrans("ACGT","TGCA"))

def read_fasta(p):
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

# Evidencia bibliografica por codon (numeracion hpl_HPB8_592; verificar contra 26695)
LIT={50:("A","Premature stop (truncation) linked to resistance: Kwon 2001; Gong 2023"),
     67:("B","A67V/T associated with resistance: Gong 2023"),
     68:("B","A68V only in resistant strains (Zhou 2022); 7.4% in Huang 2024"),
     59:("B","Position with functional evidence (D59S raises resistance; Huang 2024); D59N widespread"),
     53:("C","H53R widespread (81.5%; Huang 2024)"),
     62:("C","L62V widespread (68.5%; Huang 2024); L62I raises resistance"),
     88:("C","S88P widespread (90.7%; Huang 2024)"),
     98:("C","G98S widespread (90.7%; Huang 2024)"),
     131:("C","R131K widespread (94.4%; Huang 2024)"),
     56:("D","M56I reported at 1.9% (Huang 2024)"),
     90:("D","R90K reported at 1.9% (Huang 2024)"),
     97:("D","H97Y reported at 3.7% (Huang 2024)"),
     118:("D","A118S 22.2%, A118T 1.9% (Huang 2024)")}
CATS={"A":("Premature stop","#b2182b"),"B":("Resistance evidence (substitution/position)","#ef8a62"),
      "C":("Widespread background (>68%)","#67a9cf"),"D":("Reported, low-moderate frequency","#a6d96a"),
      "E":("Not listed in sources consulted","#d9d9d9")}

if __name__=="__main__":
    ap=argparse.ArgumentParser(); ap.add_argument("refs"); ap.add_argument("hpl"); ap.add_argument("gro")
    ap.add_argument("--w0",type=int,default=45); ap.add_argument("--w1",type=int,default=146)
    ap.add_argument("--exclude",nargs="*",default=["10303","10311","10317"]); ap.add_argument("--prefix",default="Figure2")
    a=ap.parse_args()
    nuc="".join(l.strip() for l in open(a.hpl) if not l.startswith(">")).upper(); hp=tr(nuc)
    refs=read_fasta(a.refs); refs["hpl_HPB8_592"]=nuc; gro=read_fasta(a.gro)
    nc=a.w1-a.w0+1; W={}
    for k,s in gro.items():
        if k in a.exclude: continue
        q=comp(s.replace("-","")); arr=["-"]*len(nuc)
        for qi,rj in sw(q,nuc): arr[rj]=q[qi]
        w="".join(arr)[3*(a.w0-1):3*a.w1]; W[k]=[w[3*i:3*i+3] for i in range(nc)]
    for k,s in refs.items():
        if not k.startswith(("hpv","hpb","hpd","hpl")): continue
        s=s[:len(s)//3*3]; mp=nw(tr(s).rstrip("*"),hp)
        W[k]=[s[3*mp[c]:3*mp[c]+3] if c in mp else "---" for c in range(a.w0-1,a.w1)]
    ref_ids=[k for k in W if k.startswith(("hpv","hpb","hpd","hpl"))]; gro_ids=[k for k in W if k not in ref_ids]
    ids=ref_ids+gro_ids
    aa=lambda c:"-" if "-" in c else CT.get(c,"X")
    M={k:[aa(c) for c in W[k]] for k in ids}
    var=[i for i in range(nc) if len({M[k][i] for k in ids if M[k][i]!="-"})>1]
    pos=[a.w0+i for i in var]; hpl_aa={p:hp[p-1] for p in pos}
    df=pd.DataFrame({k:[M[k][i] for i in var] for k in ids},index=[f"{hpl_aa[p]}{p}" for p in pos])
    df.to_csv(f"{a.prefix}_matriz_aa.csv")
    # distancia entre secuencias: proporcion de codones variables distintos (eliminacion por pares)
    n=len(ids); D=np.zeros((n,n))
    for i,j in itertools.combinations(range(n),2):
        v=[(df.iloc[r,i],df.iloc[r,j]) for r in range(len(var)) if df.iloc[r,i]!="-" and df.iloc[r,j]!="-"]
        D[i,j]=D[j,i]=sum(x!=y for x,y in v)/len(v)
    pd.DataFrame(D,index=ids,columns=ids).to_csv(f"{a.prefix}_distancias_aa.csv")
    Z=linkage(squareform(D,checks=False),method="average"); Z=optimal_leaf_ordering(Z,squareform(D,checks=False))
    pd.DataFrame(Z,columns=["c1","c2","dist","n"]).to_csv(f"{a.prefix}_linkage.csv",index=False)
    fig=plt.figure(figsize=(11.5,8.2))
    gs=fig.add_gridspec(3,3,height_ratios=[1.3,0.18,6],width_ratios=[16,0.7,5.3],hspace=0.03,wspace=0.04)
    axd=fig.add_subplot(gs[0,0]); dn=dendrogram(Z,ax=axd,no_labels=True,color_threshold=0,above_threshold_color="k",orientation="top")
    order=dn["leaves"]; axd.axis("off")
    ids_o=[ids[i] for i in order]
    axg=fig.add_subplot(gs[1,0]); axg.imshow([[0 if k in ref_ids else 1 for k in ids_o]],aspect="auto",cmap=ListedColormap(["#1b9e77","#d95f02"])); axg.axis("off")
    ax=fig.add_subplot(gs[2,0])
    code=np.zeros((len(var),n))
    for r,p in enumerate(pos):
        for c,k in enumerate(ids_o):
            x=df.loc[df.index[r],k]
            code[r,c]=3 if x=="-" else 2 if x=="*" else 0 if x==hpl_aa[p] else 1
    ax.imshow(code,aspect="auto",cmap=ListedColormap(["#eeeeee","#fdb863","#b2182b","#ffffff"]),vmin=0,vmax=3)
    for r in range(len(var)):
        for c,k in enumerate(ids_o):
            x=df.iloc[r][k]
            if x!="-": ax.text(c,r,"stop" if x=="*" else x,ha="center",va="center",fontsize=7 if x=="*" else 8,color="white" if x=="*" else "black")
    ax.set_xticks(range(n)); ax.set_xticklabels([k.split("_")[0] if k in ref_ids else k for k in ids_o],rotation=90,fontsize=8)
    ax.set_yticks(range(len(var))); ax.set_yticklabels(df.index,fontsize=8)
    ax.set_xticks(np.arange(-.5,n),minor=True); ax.set_yticks(np.arange(-.5,len(var)),minor=True); ax.grid(which="minor",color="white",lw=1); ax.tick_params(which="minor",length=0)
    axa=fig.add_subplot(gs[2,1]); cat=[LIT.get(p,("E",""))[0] for p in pos]
    axa.imshow(np.array([[ "ABCDE".index(c)] for c in cat]),aspect="auto",cmap=ListedColormap([CATS[k][1] for k in "ABCDE"]),vmin=0,vmax=4); axa.axis("off")
    axl=fig.add_subplot(gs[2,2]); axl.axis("off")
    h=[Patch(color="#eeeeee",label="Same as hpl"),Patch(color="#fdb863",label="Amino-acid substitution"),Patch(color="#b2182b",label="Premature stop"),Patch(facecolor="white",edgecolor="grey",label="Gap / missing")]
    h2=[Patch(color=CATS[k][1],label=CATS[k][0]) for k in "ABCDE"]
    h3=[Patch(color="#1b9e77",label="Reference"),Patch(color="#d95f02",label="Guerrero")]
    l1=axl.legend(handles=h,title="Cell colour",loc="upper left",bbox_to_anchor=(0,1),fontsize=8,title_fontsize=9,frameon=False)
    axl.add_artist(l1)
    l2=axl.legend(handles=h2,title="Literature evidence (strip)",loc="upper left",bbox_to_anchor=(0,.68),fontsize=7.5,title_fontsize=9,frameon=False); axl.add_artist(l2)
    axl.legend(handles=h3,title="Group (top bar)",loc="upper left",bbox_to_anchor=(0,.30),fontsize=8,title_fontsize=9,frameon=False)
    fig.savefig(f"{a.prefix}_heatmap.png",dpi=300,bbox_inches="tight"); fig.savefig(f"{a.prefix}_heatmap.pdf",bbox_inches="tight")
    rows=[(f"{hpl_aa[p]}{p}",LIT.get(p,("E","Not listed in the sources consulted"))[0],LIT.get(p,("E","Not listed in the sources consulted"))[1]) for p in pos]
    pd.DataFrame(rows,columns=["codon_hpl","category","evidence"]).to_csv(f"{a.prefix}_tabla_literatura.csv",index=False)
    print("Variable codons:",len(var)); print("Column order:",ids_o)
