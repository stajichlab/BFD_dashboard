#!/usr/bin/env python3
"""Inspect the OG0006241 codon alignment: per-sequence gaps and amino-acid identity in the BEB block."""
import sys
from collections import Counter
D="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53/secretome"
names=dict(l.split()[:2] for l in open(f"{D}/aln/OG0006241.names"))
L=open(f"{D}/aln/OG0006241.codon.phy").read().split("\n")
n,ncol=map(int,L[0].split()[:2])
seqs={}
for l in L[1:]:
    if l.strip():
        p=l.split(None,1); seqs[p[0]]=p[1].replace(" ","")
code={}
b="TCAG"; aa="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
i=0
for x in b:
    for y in b:
        for z in b: code[x+y+z]=aa[i]; i+=1
def tr(s): return "".join(code.get(s[i:i+3],"-") if "-" not in s[i:i+3] else "-" for i in range(0,len(s),3))
P={k:tr(v) for k,v in seqs.items()}
ids=sorted(P)
print("ncodons",len(next(iter(P.values()))))
A,B=1356,1618
print("seq gene  gaps_total  gaps_in_block  first_nongap last_nongap")
for k in ids:
    p=P[k]; blk=p[A-1:B]
    ng=[i+1 for i,c in enumerate(p) if c!="-"]
    print(k,names[k],p.count("-"),blk.count("-"),ng[0],ng[-1])
# per column identity within block and window
def colid(i):
    c=Counter(P[k][i] for k in ids if P[k][i]!="-"); 
    return (max(c.values())/sum(c.values())) if c else 0
import statistics
for lo,hi,lab in [(1,500,"1-500"),(500,1000,"500-1000"),(1000,1355,"1000-1355"),(A,B,"block"),(B+1,len(P[ids[0]]),"after")]:
    v=[colid(i-1) for i in range(lo,hi+1) if sum(P[k][i-1]!="-" for k in ids)>=6]
    print(lab,"cols",len(v),"mean_major_freq",round(statistics.mean(v),3) if v else None)
for k in ids: print(">"+k); print(P[k][1340:1430])
