#!/usr/bin/env python3
"""Figura 4: arbol ML (consenso IQ-TREE, .contree) de la ventana de rdxA. Uso: python figura4_arbol_rdxA.py arbol.contree [salida_prefijo]"""
import sys, re
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
tf=open(sys.argv[1]).read().strip(); out=sys.argv[2] if len(sys.argv)>2 else "Figure4_tree"
class N:
    def __init__(s): s.ch=[]; s.name=None; s.bl=0.0; s.sup=None
def parse(t):
    pos=0
    def node():
        nonlocal pos
        n=N()
        if t[pos]=='(':
            pos+=1
            while True:
                n.ch.append(node())
                if t[pos]==',': pos+=1; continue
                pos+=1; break
        m=re.match(r'([^:,();]*)(?::([0-9.eE+-]+))?',t[pos:]); pos+=m.end()
        lab=m.group(1)
        if n.ch: n.sup=lab or None
        else: n.name=lab
        n.bl=float(m.group(2) or 0); return n
    return node()
root=parse(tf.rstrip(';'))
R90K={"10302","10314","10309","10316","10307","10308","10310","10312"}; Q50={"10306","10313"}
REFS={"hpl","hpb","hpv","hpd"}
leaves=[]
def order(n):
    if not n.ch: leaves.append(n)
    for c in n.ch: order(c)
order(root)
y={id(l):i for i,l in enumerate(reversed(leaves))}
def lay(n,x):
    n.x=x+n.bl
    for c in n.ch: lay(c,n.x)
    n.y=y[id(n)] if not n.ch else sum(c.y for c in n.ch)/len(n.ch)
lay(root,0); root.x=0
fig,ax=plt.subplots(figsize=(7,6.2))
def draw(n):
    if n.ch:
        ys=[c.y for c in n.ch]; ax.plot([n.x,n.x],[min(ys),max(ys)],'k',lw=1)
        for c in n.ch:
            ax.plot([n.x,c.x],[c.y,c.y],'k',lw=1); draw(c)
            if c.ch and c.sup:
                ax.text(c.x-0.0003,c.y+0.12,c.sup,fontsize=7,ha='right',va='bottom',color='#444')
    else:
        nm=n.name; col='#1f5fae' if nm in REFS else 'k'
        tag=' (R90K)' if nm in R90K else (' (Q50*)' if nm in Q50 else '')
        lab=nm if nm in REFS else nm
        ax.text(n.x+0.0004,n.y,lab+tag,va='center',fontsize=9,color=col,fontweight='bold' if nm in REFS else 'normal')
draw(root)
ax.plot([0,0.005],[-0.9,-0.9],'k',lw=2); ax.text(0.0025,-0.75,'0.005',ha='center',va='bottom',fontsize=8)
ax.set_ylim(-1.3,len(leaves)); ax.set_xlim(-0.0005,max(l.x for l in leaves)+0.0125); ax.axis('off')
plt.tight_layout(); plt.savefig(out+'.pdf'); plt.savefig(out+'.png',dpi=200)
