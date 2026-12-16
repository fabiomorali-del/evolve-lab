"""EXP50: a construcao five-coordinate (Secoes 3-5 do paper) aplicada a m=3
          (n=16, q=8). O paper so enuncia m >= 5 (n >= 64); para n=16 usa uma
          construcao geometrica separada que da 260.

SE FUNCIONAR EM m=3:  |C| = M + M/32 = 256 + 8 = 264  ->  A(16,5) >= 264.
(E A(17,6) >= 264, ja que A(n,5) = A(n+1,6) por paridade/puncionamento.)

MODELO (Secao 3, transcricao literal)
-------------------------------------
Coordenadas (x,e) in F_q x F_2, q = 2^m, n = 2q.
Palavra = par de subconjuntos (U,V) de F_q  (U = half 0, V = half 1).
  p_U = |U| mod 2, s_U = sum_{x in U} x, c_U = sum_{x in U} x^3
  H(U,V) = (p_U, p_V, s_U, s_V, c_U + c_V)  in F_2^2 x F_q^3
  S = {(0,0,a,a,a^3) : a in F_q},  h = (0,0,0,0,1)
  P = H^{-1}(S),  N = H^{-1}(S+h)

GEOMETRIA (Secao 4)
-------------------
K = palavra de peso 6 em ker H, toda na primeira metade.
T = cinco pontos de K.
CAP CONDITION: nenhuma palavra de peso 4 de N contem 3 pontos de T.
Lemma 4.1: nenhuma diferenca de peso 6 entre duas palavras de N encontra T em
exatamente 4 pontos.

SWITCHING (Secao 5)
-------------------
A(v) = {i in Z/5 : v_{t_i} = 1},  |A(v)| <= 2
f(vazio)=0, f({a})=a+1, f({a,a+1})=a+2, f({a,a+2})=a+3   (mod 5)
E = {v in N : |A(v)| <= 2},  sigma(v) = v + e_{t_{f(A(v))}}
Dbar = {p in P : p|_T = 0}
C = (N \\ E) union sigma(E) union Dbar,  |C| = M + |Dbar| = 256 + 8 = 264

O QUE PODE FALHAR EM m=3: o paper escreve "m >= 5 odd". Ou e' limiar de
tecnica (s=2 e' direto demais), ou algo do argumento quebra. Eu MEDE.

VFERIFICACAO: tudo por forca bruta (65536 palavras; 264 palavras para dmin).
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict

M = 3
Q = 1 << M          # 8
N = 2 * Q           # 16
FULL = (1 << N) - 1


# ---------- F_q com q = 2^3, polinomio primitivo x^3 + x + 1 ----------

def monta_f8():
    add = [[a ^ b for b in range(Q)] for a in range(Q)]

    def mul(a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            b >>= 1
            a <<= 1
            if a & Q:
                a ^= 0b1011  # x^3 + x + 1
        return r & (Q - 1)

    mu = [[mul(a, b) for b in range(Q)] for a in range(Q)]
    cube = [mu[mu[a][a]][a] for a in range(Q)]
    return add, mu, cube


ADD, MUL, CUBE = monta_f8()


def sum_f(xs):
    s = 0
    for x in xs:
        s ^= x
    return s


def csum(xs):
    s = 0
    for x in xs:
        s ^= CUBE[x]
    return s


def word_from_uv(Uset, Vset):
    w = 0
    for x in Uset:
        w |= 1 << x
    for x in Vset:
        w |= 1 << (Q + x)
    return w


def uv_from_word(w):
    U = [x for x in range(Q) if (w >> x) & 1]
    V = [x for x in range(Q) if (w >> (Q + x)) & 1]
    return U, V


def syndrome(w):
    U, V = uv_from_word(w)
    return (len(U) % 2, len(V) % 2, sum_f(U), sum_f(V), csum(U) ^ csum(V))


def peso(w):
    return bin(w).count("1")


def dmin_de(words):
    words = sorted(set(words))
    if len(words) < 2:
        return -1
    A = np.array(words, dtype=np.uint32)
    best = 99
    for s in range(0, len(A), 128):
        ch = A[s:s + 128]
        D = np.bitwise_count(ch[:, None] ^ A[None, :])
        D[np.arange(ch.size), s + np.arange(ch.size)] = 99
        best = min(best, int(D.min()))
    return best


def f_ciclico(Aind: frozenset) -> int:
    if len(Aind) == 0:
        return 0
    if len(Aind) == 1:
        a = next(iter(Aind))
        return (a + 1) % 5
    assert len(Aind) == 2, f"|A| = {len(Aind)}"
    a, b = sorted(Aind)
    d = (b - a) % 5
    if d in (1, 2):
        return (a + d + 1) % 5
    # d in (3,4): 4 = adjacente na ordem invertida, 3 = salto 2 na ordem invertida
    d2 = (a - b) % 5
    return (b + d2 + 1) % 5


def main() -> int:
    print("=" * 78)
    print("EXP50 -- five-coordinate switching em m=3 (n=16, q=8)")
    print("=" * 78, flush=True)
    T0 = time.time()

    # ---------- codigos P e N ----------
    P, Ncod = [], []
    Hmap = {}
    for w in range(1 << N):
        U, V = uv_from_word(w)
        pU, pV = len(U) % 2, len(V) % 2
        sU, sV = sum_f(U), sum_f(V)
        c = csum(U) ^ csum(V)
        Hmap[w] = (pU, pV, sU, sV, c)
        if pU == 0 and pV == 0 and sU == sV:
            a = sU
            if c == CUBE[a]:
                P.append(w)
            if c == (CUBE[a] ^ 1):
                Ncod.append(w)
    print(f"|P| = {len(P)}   |N| = {len(Ncod)}   (esperado 256/256)", flush=True)
    print(f"dmin(P) = {dmin_de(P)}   dmin(N) = {dmin_de(Ncod)}  (esperado 6)",
          flush=True)
    Pset, Nset = set(P), set(Ncod)
    # distancia cruzada
    A = np.array(P, dtype=np.uint32)
    B = np.array(Ncod, dtype=np.uint32)
    cruz = 99
    for s in range(0, len(A), 64):
        ch = A[s:s + 64]
        cruz = min(cruz, int(np.bitwise_count(ch[:, None] ^ B[None, :]).min()))
    print(f"d(P,N) min = {cruz}  (esperado >= 4)", flush=True)

    # pesos
    from collections import Counter
    print("pesos de N:", dict(sorted(Counter(peso(w) for w in Ncod).items())),
          flush=True)
    print("pesos de P:", dict(sorted(Counter(peso(w) for w in P).items())),
          flush=True)

    # ---------- K de peso 6 em kerH, toda na primeira metade ----------
    from itertools import combinations
    Ks = []
    for comb in combinations(range(Q), 6):
        w = word_from_uv(comb, [])
        if syndrome(w) == (0, 0, 0, 0, 0):
            Ks.append(w)
    print(f"\npeso-6 em kerH (so primeira metade): {len(Ks)}", flush=True)
    if not Ks:
        print("nenhum K -- construcao nao existe em m=3")
        return 2

    weight4_N = [w for w in Ncod if peso(w) == 4]
    print(f"palavras de peso 4 em N: {len(weight4_N)} (esperado 140 = 16*15/12*7?)",
          flush=True)

    melhor = None
    for K in Ks:
        pts = [x for x in range(Q) if (K >> x) & 1]
        for Tpts in combinations(pts, 5):
            Tset = set(Tpts)
            # cap: nenhuma peso-4 de N contem 3 pontos de T
            cap = all(sum(1 for x in Tset if (w >> x) & 1) <= 2
                      for w in weight4_N)
            if not cap:
                continue
            # Lemma 4.1: nenhuma diferenca peso-6 encontra T em 4 pontos
            Tmask = sum(1 << x for x in Tset)
            Narr = np.array(Ncod, dtype=np.uint32)
            bad6 = 0
            for i in range(len(Ncod)):
                d = np.bitwise_count(Narr[i] ^ Narr[i + 1:])
                eq6 = np.nonzero(d == 6)[0]
                for off in eq6:
                    w = int(Narr[i] ^ Narr[i + 1 + off])
                    if bin(w & Tmask).count("1") == 4:
                        bad6 += 1
            if bad6:
                continue
            melhor = (K, sorted(Tpts), Tmask)
            break
        if melhor:
            break

    print(f"\nT valido (cap + Lemma 4.1): "
          f"{'SIM' if melhor else 'NAO'}", flush=True)
    if not melhor:
        print("=== O OBSTACULO DE SECAO 4 NAO EXISTE EM m=3 ===", flush=True)
        v = verdict({"existe T com cap e Lemma 4.1": False},
                    {"|P|": len(P), "|N|": len(Ncod), "T": None})
        print(v.render())
        return 2
    K, Tpts, Tmask = melhor
    print(f"  K = {K}  pontos = {[x for x in range(Q) if (K>>x)&1]}",
          flush=True)
    print(f"  T = {Tpts} (indices 0..4), mask={Tmask}", flush=True)

    # ---------- switching ----------
    def padrão(w):
        return {i for i, x in enumerate(Tpts) if (w >> x) & 1}

    E = [w for w in Ncod if len(padrão(w)) <= 2]
    print(f"\n|E| = {len(E)}  ({len(E)}/{len(Ncod)} = {len(E)/len(Ncod):.4f})",
          flush=True)

    sigma = {}
    for w in E:
        Aind = frozenset(padrão(w))
        j = f_ciclico(Aind)
        assert j not in Aind, f"f(A) in A for {sorted(Aind)}"
        t = Tpts[j]
        assert not ((w >> t) & 1), "coordenada escolhida nao e' zero!"
        sigma[w] = w ^ (1 << t)

    Dbar = [p for p in P if (p & Tmask) == 0]
    print(f"|Dbar| = {len(Dbar)}  (esperado M/32 = {256//32})", flush=True)

    C = (Nset - set(E)) | set(sigma.values()) | set(Dbar)
    print(f"\n|C| = {len(C)}   (esperado 264)", flush=True)
    dm = dmin_de(C)
    print(f"dmin(C) = {dm}  (alvo >= 5)", flush=True)

    # diagnostico: sobreposicoes
    sig = set(sigma.values())
    print(f"  |sigma(E)| = {len(sig)}  (esperado |E|={len(E)})", flush=True)
    print(f"  sigma(E) cap (N\\E) = {len(sig & (Nset - set(E)))}", flush=True)
    print(f"  sigma(E) cap Dbar  = {len(sig & set(Dbar))}", flush=True)
    print(f"  Dbar cap (N\\E)     = {len(set(Dbar) & (Nset - set(E)))}",
          flush=True)
    print(f"  E cap N = {len(set(E) & Nset)}", flush=True)

    v = verdict({
        "|P|=|N|=256 e dmin(N)=6": len(P) == 256 and len(Ncod) == 256
        and dmin_de(Ncod) == 6,
        "existe T com cap e Lemma 4.1": True,
        "|Dbar| = M/32 = 8": len(Dbar) == 8,
        "|C| = 264": len(C) == 264,
        "dmin(C) >= 5 (forca bruta)": dm >= 5,
        "A(16,5) >= 264 (SUPERA o 260 de Grauman)": len(C) >= 264 and dm >= 5,
    }, {"|C|": len(C), "dmin": dm, "|E|": len(E), "|Dbar|": len(Dbar),
        "T": Tpts, "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render(), flush=True)

    out = Path(__file__).resolve().parent / "results" / "five_coord.json"
    out.write_text(json.dumps({"|C|": len(C), "dmin": dm, "|E|": len(E),
                               "|Dbar|": len(Dbar), "T": Tpts,
                               "ok": bool(v.ok),
                               "C": sorted(C) if dm >= 5 else []}, indent=1))
    print(f"resultados: {out}", flush=True)
    return 0 if (len(C) >= 264 and dm >= 5) else 2


if __name__ == "__main__":
    raise SystemExit(main())
