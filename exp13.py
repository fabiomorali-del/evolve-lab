"""EXP13: A2(16,6)=256 pelo codigo de Preparata de comprimento 32, encurtado.

CONSTRUCAO (extraida de en.wikipedia.org/wiki/Preparata_code, nao de memoria)
----------------------------------------------------------------------------
Para m impar, n = 2^m - 1. O codigo de Preparata ESTENDIDO tem comprimento
2n+2 = 2^(m+1). Para m=3: n=7, comprimento 16. E exatamente o caso que preciso.

Palavras = pares (X, Y) de subconjuntos de GF(2^m) = GF(8), com:
  (1) |X| e |Y| pares
  (2) sum_{x in X} x = sum_{y in Y} y            (em GF(8))
  (3) sum_{x in X} x^3 + (sum_{x in X} x)^3 = sum_{y in Y} y^3

Cada par (X,Y) vira uma palavra de 16 bits: 8 bits para X, 8 para Y
(bit i = 1 sse o elemento i pertence ao conjunto).

Quantidade esperada: 256 palavras (2^8). dmin esperado 6. AMBOS MEDIDOS por
`verify_code`, nao supostos.

Se der 256 com dmin 6, o controle de n=16 esta fechado por CONSTRUCAO
ALGEBRICA e nao-linear -- exatamente a classe que o teorema 2^k/4^k permite.
"""

from __future__ import annotations

import json
import sys
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.codes import verify_code

# ------------------------------------------------- GF(8) com x^3 + x + 1
EXP = [0] * 8      # EXP[i] = alpha^i
LOG = [0] * 8      # LOG[v] = i tal que alpha^i = v


def _build_gf8():
    v = 1
    for i in range(7):
        EXP[i] = v
        LOG[v] = i
        v <<= 1
        if v & 0x8:
            v ^= 0xB      # x^3 + x + 1
    EXP[7] = 1
    LOG[0] = -1


_build_gf8()


def gmul(a: int, b: int) -> int:
    if a == 0 or b == 0:
        return 0
    return EXP[(LOG[a] + LOG[b]) % 7]


def gadd(a: int, b: int) -> int:
    return a ^ b


def gpow3(a: int) -> int:
    return gmul(gmul(a, a), a)


def subsets_of_gf8():
    els = list(range(8))
    for r in range(0, 9):
        if r % 2:          # apenas cardinalidade PAR (condicao 1)
            continue
        for c in combinations(els, r):
            yield c


def trace_free_subsets():
    """Todos os subconjuntos de cardinalidade par, com soma e soma de cubos."""
    out = []
    for S in subsets_of_gf8():
        s1, s3 = 0, 0
        for a in S:
            s1 = gadd(s1, a)
            s3 = gadd(s3, gpow3(a))
        out.append((S, s1, s3))
    return out


def build():
    subs = trace_free_subsets()
    words = set()
    # condicao (3): s3(X) + s1(X)^3 == s3(Y)
    for X, x1, x3 in subs:
        rhs = gadd(x3, gpow3(x1))
        for Y, y1, y3 in subs:
            if y1 != x1:
                continue
            if y3 != rhs:
                continue
            w = 0
            for a in X:
                w |= 1 << a
            for b in Y:
                w |= 1 << (8 + b)
            words.add(w)
    return sorted(words)


def main() -> int:
    print("=" * 76)
    print("EXP13 -- Preparata estendido (m=3) de comprimento 16, via GF(8)")
    print("=" * 76)
    words = build()
    print(f"palavras construidas: {len(words)}")
    v = verify_code(words, 16, 6)
    print(f"verify_code: {v.size} palavras, dmin={v.min_distance}, {v.status}")
    print(f"controle A2(16,6) = 256 -> razao {v.size/256:.4f}")
    out = Path(__file__).resolve().parent / "results" / "preparata16.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({"size": v.size, "dmin": v.min_distance,
                               "status": v.status, "words": words}, indent=1))
    print(f"resultados: {out}")
    if v.status == "VALID" and len(words) == 256 and v.min_distance == 6:
        print("\nCONTROLE FECHADO POR CONSTRUCAO ALGEBRICA NAO-LINEAR.")
        return 0
    print("\nNAO fechou com os parametros acima; reportar como esta.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
