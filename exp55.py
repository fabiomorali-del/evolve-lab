"""EXP55: diagnostico do exp54 -- |C|=264 em TODOS os 4368 T, mas dmin < 5.
       Medir a distribuicao de dmin e LOCALIZAR a violacao.
"""
from __future__ import annotations
import sys, time
from itertools import combinations
from pathlib import Path
from collections import Counter
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp50 import (Q, N, uv_from_word, dmin_de, f_ciclico, CUBE, sum_f, csum)

def main():
    print("="*78)
    print("EXP55 -- onde o esquema ciclico quebra em n=16?")
    print("="*78)
    P, Ncod = [], []
    for w in range(1<<N):
        U,V = uv_from_word(w)
        pU,pV= len(U)%2, len(V)%2
        sU,sV = sum_f(U), sum_f(V)
        c = csum(U)^csum(V)
        if pU==0 and pV==0 and sU==sV:
            if c==CUBE[sU]: P.append(w)
            elif c==(CUBE[sU]^1): Ncod.append(w)
    Pset,Nset=set(P),set(Ncod)
    dist={}; piores=[]
    t0=time.time()
    for T in combinations(range(N),5):
        Tmask=sum(1<<x for x in T)
        E=[]; sig=[]; ok=True
        for w in Ncod:
            Aind={i for i,x in enumerate(T) if (w>>x)&1}
            if len(Aind)<=2:
                j=f_ciclico(frozenset(Aind))
                t=T[j]
                if (w>>t)&1: ok=False; break
                E.append(w); sig.append(w^(1<<t))
        if not ok: continue
        Dbar=[p for p in P if (p&Tmask)==0]
        C=(Nset-set(E))|set(sig)|set(Dbar)
        dm=dmin_de(C)
        dist[dm]=dist.get(dm,0)+1
        if dm<5 and len(piores)<3:
            piores.append((T,dm,len(C),len(set(sig)&set(Dbar)),
                           len(set(sig)&(Nset-set(E))),len(set(Dbar)&(Nset-set(E)))))
    print(f"tempo {time.time()-t0:.0f}s")
    print(f"distribuicao de dmin: {dict(sorted(dist.items()))}")
    print("casos maus (3 primeiros):")
    for x in piores: print("  ",x)
    # se dmin == 4: identificar par culpado
    return 0

if __name__=="__main__":
    raise SystemExit(main())
