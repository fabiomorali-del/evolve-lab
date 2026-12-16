"""EXP42: o kernel de traducao tem 30 buracos de peso 8 (= RM(1,4)).
O paper usou 2. Cada buraco adicionado vale +1 em |C|.

MEDIDO em exp41: |Ker_tr(N)| = 32, dim 5, todos os 30 nao-triviais de peso 8.
Como e um subespaco linear de dim 5 com dmin 8, e RM(1,4) = [16,5,8].
Logo QUALQUER subconjunto D tem dmin(D) >= 8 >= 6 (exigencia de Lemma 2.2).

E d(z,N) = 4 exatamente para todo z no kernel (pois N+z = N e min peso de N e 4).

SE as condicoes (1) e (2) forem satisfaziveis com |D| = 5, entao |C| = 261.
Com |D| = 30, |C| = 286.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp40 import constroi_N, dmin_de, FULL, Q, ALLW

def dvec_to(words):
    dv = np.full(Q, 99, dtype=np.int8)
    A = np.array(list(words), dtype=np.uint32)
    for s in range(0, A.size, 128):
        ch = A[s:s+128]
        dv = np.minimum(dv, np.bitwise_count(ALLW[None,:] ^ ch[:,None]).min(axis=0))
    return dv

def kernel_tr(Nset):
    """Ker_tr(N) por forca bruta."""
    Ns = sorted(Nset)
    return [z for z in range(1<<16) if {w^z for w in Ns} == Nset]

def main():
    print("="*76)
    print("EXP42 -- quantos buracos do kernel de traducao cabem?")
    print("="*76)
    T0=time.time()
    N,L = constroi_N(); Nset=set(N)
    print(f"|N|={len(Nset)} dmin={dmin_de(Nset)}")

    ker = kernel_tr(Nset)
    w8 = [z for z in ker if bin(z).count("1")==8]
    print(f"|Ker_tr(N)|={len(ker)}  de peso 8: {len(w8)}")
    print(f"dmin do conjunto dos 30: {dmin_de(w8)}")

    # d(z,N) para cada
    dvN = dvec_to(Nset)
    dists = [int(dvN[z]) for z in w8]
    print(f"d(z,N): min={min(dists)} max={max(dists)}")
    print(f"z em N? {sum(1 for z in w8 if z in Nset)} (esperado 0)")

    # quantos buracos o paper usou
    h = sum(1<<p for p in range(16) if (p>>2) in (0,1))
    Dpaper = [0,h,FULL^h,FULL]
    print(f"\nD do paper: {Dpaper}")
    print(f"  todos no kernel: {all(z in ker for z in Dpaper)}")

    # --- a pergunta: para |D| = k buracos, qual o |E4(D)| e intersecta? ---
    print("\n" + "="*76)
    print("|D| x |E4(D)| x interseccao dos conjuntos de acordo")
    print("="*76)
    Nsorted = np.array(sorted(Nset), dtype=np.uint32)
    for k in (4,5,6,8,12,16,20,30):
        if k > len(w8): continue
        Dk = w8[:k]
        E4 = set()
        for p in Dk:
            dp = np.bitwise_count(Nsorted ^ np.uint32(p))
            E4 |= {int(Nsorted[i]) for i in np.nonzero(dp==4)[0]}
        # para cada u em E4, interseccao dos Ag(u,p)
        vazios = 0
        for u in E4:
            inter = set(range(16))
            for p in Dk:
                if int(np.bitwise_count(np.uint32(u)^np.uint32(p)))==4:
                    ag = {c for c in range(16) if ((u>>c)&1)==((p>>c)&1)}
                    inter &= ag
            if not inter:
                vazios += 1
        print(f"  |D|={k:2d}: |E4|={len(E4):3d}  u com interseccao VAZIA: {vazios}")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
