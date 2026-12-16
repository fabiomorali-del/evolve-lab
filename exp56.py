"""EXP56: identificar EXATAMENTE qual par viola dmin=5 em exp55, para cada T.
Classificar as violacoes por tipo (que condicao do Lemma 2.2 falhou):
  (1) u,v em E, d(u,v)=6, f(u)!=f(v) ambos em supp(u^v)   -> contraiu
  (2) u em E, p em Dbar, d(u,p)=4, u_f != p_f             -> cond 2 falhou
  (3) v em N\\E, p em Dbar, d(v,p)=4                       -> cond 3 falhou
  (0) outra (par novo com Dbar ou sigma x sigma)

Se TODAS as violacoes forem tipo (3), entao a CAP CONDITION e' o unico
obstaculo -- e ela existe para evitar exatamente isto. Isso confirmaria que o
esquema esta correto e que n=16 simplesmente nao admite cap em nenhum T.
"""
from __future__ import annotations
import sys
from itertools import combinations
from pathlib import Path
from collections import Counter
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp50 import Q, N, uv_from_word, f_ciclico, CUBE, sum_f, csum

def main():
    print("="*78)
    print("EXP56 -- classificacao das violacoes de dmin por tipo")
    print("="*78)
    P,Ncod=[],[]
    for w in range(1<<N):
        U,V=uv_from_word(w)
        if len(U)%2 or len(V)%2: continue
        sU,sV=sum_f(U),sum_f(V)
        if sU!=sV: continue
        c=csum(U)^csum(V)
        if c==CUBE[sU]: P.append(w)
        elif c==(CUBE[sU]^1): Ncod.append(w)
    Pset,Nset=set(P),set(Ncod)
    def p5(w,T): return frozenset(i for i,x in enumerate(T) if (w>>x)&1)
    tipos_global=Counter()
    sem_violacao=[]
    for T in combinations(range(N),5):
        Tmask=sum(1<<x for x in T)
        E=[]; sig={}
        for w in Ncod:
            A=p5(w,T)
            if len(A)<=2:
                j=f_ciclico(A); t=T[j]
                if (w>>t)&1: break
                E.append(w); sig[w]=w^(1<<t)
        else:
            Dbar=[p for p in P if (p&Tmask)==0]
            Eset=set(E); sigset=set(sig.values())
            C=list((Nset-Eset)|sigset|set(Dbar))
            dm = 99
            Arr=np.array(C,dtype=np.uint32)
            vi=[]; vj=[]
            for s in range(0,len(Arr),128):
                ch=Arr[s:s+128]
                D=np.bitwise_count(ch[:,None]^Arr[None,:])
                D[np.arange(ch.size),s+np.arange(ch.size)]=99
                mn=int(D.min())
                if mn<5:
                    pos=np.argwhere(D<5)
                    for (a,b) in pos:
                        ia, ib = s+int(a), int(b)
                        if ia < ib:
                            vi.append(ia); vj.append(ib)
                dm=min(dm,mn)
            if dm>=5:
                sem_violacao.append(T)
                continue
            # classificar ate 8 pares
            conta=Counter()
            for a,b in list(zip(vi,vj))[:8]:
                wa,wb=int(Arr[a]),int(Arr[b])
                origem=[]
                for z,nome in ((wa,'a'),(wb,'b')):
                    if z in sigset: origem.append(nome+':sigma')
                    elif z in Eset: origem.append(nome+':E?')
                    elif z in set(Dbar): origem.append(nome+':Dbar')
                    elif z in Nset: origem.append(nome+':N\\E')
                    else: origem.append(nome+':?')
                conta['+'.join(origem)]+=1
            for k,v in conta.items(): tipos_global[k]+=v
            if len(sem_violacao)==0 and not tipos_global:
                print("primeiro caso:",T,"dmin",dm)
    print(f"casos com dmin>=5: {len(sem_violacao)}")
    print("tipos de violacao (amostra dos 8 primeiros pares por T):")
    for k,v in tipos_global.most_common(): print(f"  {k}: {v}")
    return 0

if __name__=="__main__":
    raise SystemExit(main())
