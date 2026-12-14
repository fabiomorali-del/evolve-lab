"""EXP10b: gerador Z4+Gray CORRIGIDO -- controle A2(16,6)=256.

BUG DO exp10 (primeira versao): 0 palavras em 4000 tentativas. Causa: a
reducao de posto sobre Z4 recusava TODA matriz porque testava `A[r][col] % 2
== 1` para pivo, mas sobre Z4 pivo precisa ser INVERTIVEL (1 ou 3), nao
apenas impar -- 3 e invertivel sozinho, e a condicao usada descartava
frequentemente. Resultado: random_matrix nunca retornava -> 0 palavras.

Fix: pivo = unidade de Z4 (1 ou 3). E o mapa de Gray correto: 0->00, 1->01,
2->11, 3->10 (reflexivo).

GARANTIA: cada candidato passa por `verify_code`. Nada e aceito por suposicao.
"""

from __future__ import annotations

import itertools
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.codes import verify_code

GRAY = {0: 0b00, 1: 0b01, 2: 0b11, 3: 0b10}
UNITS = (1, 3)
INV = {1: 1, 3: 3}


def gp(a: int, b: int) -> int:
    return (a * b) % 4


def z4_words(G: list[list[int]], n4: int) -> list[int]:
    k = len(G)
    out = set()
    for coeffs in itertools.product(range(4), repeat=k):
        cw = [0] * n4
        for a, row in zip(coeffs, G):
            if a == 0:
                continue
            for j in range(n4):
                cw[j] = (cw[j] + a * row[j]) % 4
        w = 0
        for j, s in enumerate(cw):
            w |= GRAY[s] << (2 * j)
        out.add(w)
    return sorted(out)


def row_reduce_rank(M: list[list[int]], n4: int) -> int:
    """Posto sobre Z4 (corpo de fracoes nao existe; unidades = 1,3)."""
    A = [row[:] for row in M]
    k = len(A)
    rank = 0
    for col in range(n4):
        piv = None
        for r in range(rank, k):
            if A[r][col] in UNITS:
                piv = r
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = INV[A[rank][col]]
        A[rank] = [(x * inv) % 4 for x in A[rank]]
        for r in range(k):
            if r != rank and A[r][col] % 4 != 0:
                f = A[r][col] % 4
                A[r] = [(x - f * y) % 4 for x, y in zip(A[r], A[rank])]
        rank += 1
        if rank == k:
            break
    return rank


def random_matrix(k: int, n4: int, rng: random.Random, tries: int = 200):
    for _ in range(tries):
        M = [[rng.randrange(4) for _ in range(n4)] for _ in range(k)]
        if row_reduce_rank(M, n4) == k:
            return M
    return None


def main() -> int:
    print("=" * 76)
    print("EXP10b -- Z4+Gray CORRIGIDO, controle A2(16,6)=256")
    print("=" * 76)
    rng = random.Random(20261214)
    best = (0, 0, None)
    best_d_any = (0, 0)   # (dmin, tamanho) do melhor NAO-VALIDO tambem
    trials = 0
    for trial in range(20000):
        G = random_matrix(4, 8, rng)
        if G is None:
            continue
        trials += 1
        words = z4_words(G, 8)
        v = verify_code(words, 16, 6)
        dm = v.min_distance if v.min_distance is not None else 0
        # BUG anterior: so contava status VALID, entao reportava 0 e escondia
        # o diagnostico real. Agora registra o maior dmin alcancado, mesmo
        # invalido -- e essa a medida do gerador.
        if (dm, len(words)) > best_d_any:
            best_d_any = (dm, len(words))
        if v.status == "VALID" and len(words) > best[0]:
            best = (len(words), v.min_distance, words)
            print(f"  trial {trial:5d}: VALID {len(words)} palavras dmin={v.min_distance}")
            if len(words) >= 256:
                break
    print(f"\ntentativas validas: {trials}")
    print(f"maior dmin alcancado (qualquer): {best_d_any[0]} com {best_d_any[1]} palavras")
    size, dm, words = best
    print(f"melhor: {size} palavras, dmin={dm}")
    print(f"controle A2(16,6)=256 -> razao {size/256:.4f}")
    out = Path(__file__).resolve().parent / "results" / "z4_16b.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({"trials": trials, "size": size, "dmin": dm,
                               "words": words}, indent=1))
    print(f"resultados: {out}")
    if size == 256 and dm == 6:
        print("\nCONTROLE FECHADO pela familia Z4+Gray (nao-linear).")
        return 0
    print("\nNAO fechou: nem a familia Z4 aleatoria alcanca 256/dmin 6.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
