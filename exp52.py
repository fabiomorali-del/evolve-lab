"""EXP52: em m=3, existe peso-6 em kerH (QUALQUER distribuicao entre metades)?
       E se existir, serve de K para five-coordinate switching em n=16?

exp51 provou: nao existe peso-6 em kerH TODA na primeira metade em m=3
(0 solucoes em F_8: nenhum 6-subconjunto com sum=0 E cubesum=0), mas existe
para m=4..7. Isso explica o limiar m>=5 do paper (tecnico seria outro).

A condicao do paper e' "entirely in the first half". Esse script testa:
  1. pesos em kerH para m=3 (forca bruta 2^16 palavras)
  2. se existe peso-6 com distribuicao (4,2) ou (2,4) ou (6,0)
  3. se tal K pode servir de T (cap + Lemma 4.1), a construcao five-coordinate
     daria |C| = 256 + 8 = 264.

Se NAO existir nenhum peso-6, o obstaculo e' ainda mais forte.
"""
from __future__ import annotations
import sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp50 import (word_from_uv, uv_from_word, syndrome, peso, dmin_de,
                   Q, N, f_ciclico)

def main():
    print("="*78)
    print("EXP52 -- peso-6 em kerH em m=3, qualquer metade; serve de K?")
    print("="*78)
    t0=time.time()
    ker = []
    for w in range(1<<N):
        if syndrome(w) == (0,0,0,0,0):
            ker.append(w)
    print(f"|kerH| = {len(ker)}  (esperado 2^(n-rank)=2^(16-11)=32)")
    from collections import Counter
    print("pesos em kerH:", dict(sorted(Counter(peso(w) for w in ker).items())))
    w6 = [w for w in ker if peso(w)==6]
    print(f"peso-6 em kerH: {len(w6)}")
    if not w6:
        print("=> NENHUM peso-6 em kerH em m=3 (nem cruzando metades).")
        print("   Obstaculo de exp51 e' mais forte que a condicao do paper.")
        return 0
    for w in w6[:10]:
        U,V = uv_from_word(w)
        print(f"  w={w:05x} U={U} V={V}  (|U|={len(U)},|V|={len(V)})")
    # reconstruir P,N
    P,Ncod = [],[]
    for w in range(1<<N):
        U,V = uv_from_word(w)
        pU,pV=len(U)%2,len(V)%2
        sU,sV=sum_f_local(U),sum_f_local(V)
        c = csum_local(U)^csum_local(V)
        if pU==0 and pV==0 and sU==sV and c == (CUBE[sU]): P.append(w)
        elif pU==0 and pV==0 and sU==sV and c == (CUBE[sU]^1): Ncod.append(w)
    print(f"|P|={len(P)} |N|={len(Ncod)} dmin(N)={dmin_de(Ncod)}")
    Nset=set(Ncod); Pset=set(P)
    w4N=[w for w in Ncod if peso(w)==4]
    print(f"peso-4 em N: {len(w4N)}")
    from itertools import combinations
    achou=None
    for K in w6:
        pts=[x for x in range(N) if (K>>x)&1]
        for T5 in combinations(pts,5):
            Tset=set(T5)
            T5mask=sum(1<<x for x in T5)
            # cap: peso-4 de N contem <=2 pontos de T
            if any(sum(1 for x in Tset if (w>>x)&1)>2 for w in w4N):
                continue
            # Lemma 4.1: nenhuma diferenca peso-6 entre palavras de N encontra T em 4
            Narr=np.array(Ncod,dtype=np.uint32)
            bad=0
            for i in range(len(Ncod)):
                d=np.bitwise_count(Narr[i]^Narr[i+1:])
                for off in np.nonzero(d==6)[0]:
                    ww=int(Narr[i]^Narr[i+1+off])
                    if bin(ww&T5mask).count('1')==4: bad+=1
            if bad: continue
            achou=(K,T5); break
        if achou: break
    print(f"T valido com K qualquer: {'SIM '+str(achou) if achou else 'NAO'}")
    if not achou:
        print("=> nenhum T satisfaz cap+Lemma 4.1 com K em qualquer metade.")
        return 0
    K,T5 = achou
    print("-> rodando o switching com esse T")
    def padr(w):
        return {i for i,x in enumerate(T5) if (w>>x)&1}
    E=[w for w in Ncod if len(padr(w))<=2]
    sig={}
    for w in E:
        Aind=frozenset(padr(w)); j=f_ciclico(Aind)
        if j in Aind: print("f(A) in A!",sorted(Aind)); return 2
        t=T5[j]
        if (w>>t)&1: print("coord nao-zero!",sorted(Aind),j); return 2
        sig[w]=w^(1<<t)
    T5mask=sum(1<<x for x in T5)
    Dbar=[p for p in P if (p&T5mask)==0]
    C=(Nset-set(E))|set(sig.values())|set(Dbar)
    dm=dmin_de(C)
    print(f"|E|={len(E)} |Dbar|={len(Dbar)} |C|={len(C)} dmin={dm}")
    if dm>=5 and len(C)>=264:
        import json
        out=Path(__file__).resolve().parent/'results'/'C264.json'
        out.write_text(json.dumps(sorted(C)))
        print(f"*** A(16,5) >= {len(C)} *** salvo em {out}")
    return 0 if (dm>=5 and len(C)>=264) else 2

def sum_f_local(xs): 
    s=0
    for x in xs: s^=x
    return s
def csum_local(xs):
    from exp50 import CUBE
    s=0
    for x in xs: s^=CUBE[x]
    return s

if __name__=="__main__":
    from exp50 import CUBE
    raise SystemExit(main())
