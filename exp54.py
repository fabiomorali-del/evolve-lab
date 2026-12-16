"""EXP54: varredura EXAUSTIVA dos 5-subconjuntos T de 16 coordenadas
          (C(16,5) = 4368) com o mapa ciclico de 5 pontos.

MOTIVACAO
---------
exp50-53: a construcao five-coordinate exige K de peso 6 em kerH; em m=3
kerH = RM(1,4) tem peso minimo 8, logo NAO existe K. Mas nada impede testar
T (5 coordenadas quaisquer) diretamente e ver se o esquema ciclico produz
um codigo valido.

Para cada T:
  A(v) = {i in 0..4 : v_{t_i} = 1}
  E = {v in N : |A(v)| <= 2}
  sigma(v) = v xor e_{t_{f(A(v))}},  f ciclico
  Dbar = {p in P : p|_T = 0}
  C = (N \\ E) union sigma(E) union Dbar
  |C| = 256 - |E| + |sigma(E) union Dbar|

O paper, com K existindo, tem |E| = 16/32 M = 128, |Dbar| = 8, e |C| = 264
(disjunto). Em n=16 sem K, medimos o que acontece para cada T.

Se algum T der |C| >= 261 com dmin >= 5 -> A(16,5) >= 261 (SUPERA o recorde).
Se nenhum der -> resultado NEGATIVO EXAUSTIVO: com 5 coordenadas e o mapa
ciclico, 16 nao passa de 260 (e o teto e' medido em todos os 4368 casos).
"""
from __future__ import annotations
import sys, time, json
from itertools import combinations
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp50 import (Q, N, word_from_uv, uv_from_word, syndrome,
                   peso, dmin_de, f_ciclico, ADD, CUBE, sum_f, csum)

def main():
    print("="*78)
    print("EXP54 -- varredura exaustiva de T (4368 casos) no esquema ciclico")
    print("="*78)
    t0=time.time()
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
    print(f"|P|={len(P)} |N|={len(Ncod)} dmin(N)={dmin_de(Ncod)}")
    # cache: para cada par (padrao de 5 bits) listar E
    melhor=(0,None); validos=0; acima=[]
    dists={}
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
        n=len(C)
        dists[n]=dists.get(n,0)+1
        if n>melhor[0]:
            dm=dmin_de(C)
            if dm>=5:
                melhor=(n,T,dm,len(E),len(Dbar),len(set(sig)&set(Dbar)),
                        len(set(sig)&(Nset-set(E))),len(set(Dbar)&(Nset-set(E))))
            else:
                pass
        if n>=261:
            dm=dmin_de(C)
            if dm>=5: acima.append((n,T,dm))
    print(f"\ntempo: {time.time()-t0:.1f}s")
    print(f"distribuicao de |C|: {dict(sorted(dists.items()))}")
    print(f"casos com |C| >= 261 e dmin >= 5: {len(acima)}")
    print(f"MELHOR: {melhor[0] if melhor else 0}")
    if melhor and melhor[1]:
        n,T,dm,ne,nd,ov1,ov2,ov3=melhor
        print(f"  T={T} dmin={dm} |E|={ne} |Dbar|={nd}")
        print(f"  sobreposicoes: sig&Dbar={ov1} sig&(N\\E)={ov2} Dbar&(N\\E)={ov3}")
        if n>=261:
            print("  *** A(16,5) >= %d ***" % n)
    return 0 if (acima or (melhor and melhor[0]>=261)) else 2

if __name__=="__main__":
    raise SystemExit(main())
