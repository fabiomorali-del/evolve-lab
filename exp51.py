"""EXP51: por que o paper exige m >= 5? A condicao "K de peso 6 em kerH, toda na
          primeira metade" existe em F_{2^m}?

MEDIDO EM exp50 (m=3, q=8): ZERO palavras de peso 6 com V = vazio e H = 0.
Isso impediu a construcao five-coordinate em n=16 -- e pode ser exatamente a
razao pela qual o paper trata n=16 com uma construcao GEOMETRICA separada
(260) em vez da uniforme (que daria 264).

A condicao, com V = vazio (so primeira metade):
    |U| = 6,  sum_{x in U} x = 0,  sum_{x in U} x^3 = 0     em F_{2^m}
(o par de paridades e' automatico pois |U| = 6 e' par)

ESTE SCRIPT mede, para m = 3, 4, 5, 6, 7:
  - quantos 6-subconjuntos de F_{2^m} tem soma 0 E soma de cubos 0
  - se zero, o limiar m >= 5 do paper e' ESTRUTURAL (nao tecnico)
  - se > 0 em m=3, meu exp50 tem bug e a construcao pode dar 264

Para m=7 (q=128, C(128,6) = 5.4e9) a forca bruta nao cabe: uso contagem por
soma fixa com convolucao sobre os valores de (x, x^3), que e' exato.

CUBO EM F_{2^m}: x -> x^3 e' bijetivo porque gcd(3, 2^m - 1) = 1 sse m impar.
Para m par (4, 6) o cubo NAO e' bijetivo -- e' outro caso, reportado a parte.
"""

from __future__ import annotations

import sys
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))


def corpo(m: int):
    q = 1 << m
    # polinomio primitivo para cada m
    prim = {3: 0b1011, 4: 0b10011, 5: 0b100101, 6: 0b1000011, 7: 0b10000011}
    poly = prim[m]

    def mul(a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            b >>= 1
            a <<= 1
            if a & q:
                a ^= poly
        return r & (q - 1)

    cube = [mul(mul(a, a), a) for a in range(q)]
    return q, mul, cube


def conta_forca_bruta(m: int):
    q, mul, cube = corpo(m)
    if q > 64:
        return None
    n = 0
    exemplos = []
    for comb in combinations(range(q), 6):
        s = 0
        c = 0
        for x in comb:
            s ^= x
            c ^= cube[x]
        if s == 0 and c == 0:
            n += 1
            if len(exemplos) < 2:
                exemplos.append(comb)
    return n, exemplos


def conta_dp(m: int):
    """Contagem exata por DP sobre (soma, soma_de_cubos), escolhendo 6 elementos.
    dp[k][s][c] = numero de k-subconjuntos com soma s e cubosoma c."""
    q, mul, cube = corpo(m)
    from collections import defaultdict
    dp = [defaultdict(int) for _ in range(7)]
    dp[0][(0, 0)] = 1
    for x in range(q):
        cx = cube[x]
        for k in range(5, -1, -1):
            for (s, c), v in list(dp[k].items()):
                dp[k + 1][(s ^ x, c ^ cx)] += v
    return dp[6].get((0, 0), 0)


def main() -> int:
    print("=" * 78)
    print("EXP51 -- existe K de peso 6 em kerH, toda na primeira metade?")
    print("=" * 78)
    print(f"{'m':>3} {'q':>5} {'|U|=6, sum=0, cubesum=0':>26}  metodo")
    print("-" * 78)

    res = {}
    for m in (3, 4, 5, 6, 7):
        q = 1 << m
        fb = conta_forca_bruta(m)
        if fb is not None:
            n, ex = fb
            print(f"{m:3d} {q:5d} {n:26d}  forca bruta"
                  + (f"   ex: {ex[0]}" if ex else ""))
            res[m] = n
        else:
            n = conta_dp(m)
            print(f"{m:3d} {q:5d} {n:26d}  DP exata")
            res[m] = n

    print("\n" + "=" * 78)
    print("LEITURA")
    print("=" * 78)
    for m in (3, 4, 5, 6, 7):
        paridade = "impar" if m % 2 else "PAR (cubo nao bijetivo)"
        status = ("EXISTE" if res[m] > 0 else "NAO EXISTE")
        print(f"  m={m} ({paridade}): {status}  ({res[m]} solucoes)")

    zero3 = res.get(3, 0) == 0
    pos5 = res.get(5, 0) > 0
    print()
    if zero3 and pos5:
        print("=> O limiar m >= 5 do paper e' ESTRUTURAL, nao tecnico.")
        print("   Em F_8 nao existe 6-subconjunto com soma 0 e soma de cubos 0")
        print("   na primeira metade; em F_32 existe. Isso explica por que n=16")
        print("   recebeu construcao geometrica separada (260 em vez de 264).")
    elif not zero3:
        print("=> Em m=3 EXISTE K: meu exp50 tem bug. Reexaminar a condicao.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
