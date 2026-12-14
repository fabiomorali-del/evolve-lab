"""EXP10: gerador NAO-LINEAR (codigos Z4 + Gray) contra o controle n=16.

POR QUE ESTA FAMILIA
--------------------
Fato verificado nesta sessao: um codigo LINEAR tem tamanho 2^k. Como
2^8 = 256 < 260, **nenhum codigo linear pode atingir A2(17,6) >= 260**. O teto
de todo o toolkit linear (lexicode, QR, BCH, [I|A]) e 256 por estrutura, nao por
esforco. Isso explica os 7 experimentos negativos de uma vez.

Logo a familia certa e a que produz binarios NAO-LINEARES: codigo Z4 com mapa
de Gray. Um Z4-codigo linear de dimensao k sobre Z4 tem 4^k palavras; o mapa de
Gray leva cada simbolo Z4 a 2 bits e dobra o comprimento. Para (16,256,6):
k=4 sobre Z4, comprimento 8 sobre Z4, 16 bits apos Gray. 4^4 = 256.

GARANTIA DE CORRECAO DO GABARITO
--------------------------------
`verify_code` arbitra cada candidato: nao ha suposicao de que a construcao
"deveria" funcionar. Se o Gray nao der dmin 6, e INVALID e descartado.

Busca: enumeracao aleatoria de matrizes geradoras 4x8 sobre Z4 (com pivos
garantidos para dimensao 4). Se achar 256 com dmin 6, o controle n=16 fecha
com a familia nao-linear e ela vai para n=17.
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


def gp(a: int, b: int, t: int) -> int:
    """Gerador combinacao Z4: soma de a completo o gerador b."""
    if a == 2:
        return 2 * b % 4
    if a == 3:
        return (-b) % 4
    return a * b % 4


def z4_words(G: list[list[int]], n4: int):
    """Todas as 4^k palavras Z4 do codigo gerado por G, e o mapa de Gray."""
    k = len(G)
    words = set()
    for coeffs in itertools.product(range(4), repeat=k):
        cw = [0] * n4
        for a, row in zip(coeffs, G):
            if a == 0:
                continue
            for j in range(n4):
                cw[j] = (cw[j] + gp(a, row[j], n4)) % 4
        w = 0
        for j, s in enumerate(cw):
            w |= GRAY[s] << (2 * j)
        words.add(w)
    return sorted(words)


def random_matrix(k: int, n4: int, rng: random.Random) -> list[list[int]]:
    """Matriz k x n4 sobre Z4 com colunas pivo (garante dimensao k)."""
    while True:
        M = [[rng.randrange(4) for _ in range(n4)] for _ in range(k)]
        # exigir posto cheio sobre Z4: tentar reducao inteira modulo 4
        A = [row[:] for row in M]
        rank = 0
        for col in range(n4):
            piv = None
            for r in range(rank, k):
                if A[r][col] % 2 == 1:
                    piv = r
                    break
            if piv is None:
                continue
            A[rank], A[piv] = A[piv], A[rank]
            inv = {1: 1, 3: 3}[A[rank][col] % 4]
            A[rank] = [(x * inv) % 4 for x in A[rank]]
            for r in range(k):
                if r != rank and A[r][col] % 4:
                    f = A[r][col] % 4
                    A[r] = [(x - f * y) % 4 for x, y in zip(A[r], A[rank])]
            rank += 1
        if rank == k:
            return M


def main() -> int:
    print("=" * 76)
    print("EXP10 -- gerador NAO-LINEAR Z4+Gray, controle A2(16,6)=256")
    print("=" * 76)
    rng = random.Random(20261214)
    best_size, best_d, best_words, trials = 0, 0, None, 0
    for trial in range(4000):
        G = random_matrix(4, 8, rng)
        words = z4_words(G, 8)
        trials += 1
        v = verify_code(words, 16, 6)
        if v.status == "VALID" and len(words) > best_size:
            best_size, best_d, best_words = len(words), v.min_distance, words
            print(f"  trial {trial:5d}: VALID {len(words)} palavras dmin={v.min_distance}")
            if len(words) == 256:
                break
    print(f"\ntentativas: {trials}")
    print(f"melhor: {best_size} palavras, dmin={best_d}")
    print(f"controle: A2(16,6) = 256  ->  razao = {best_size/256:.4f}")
    out = Path(__file__).resolve().parent / "results" / "z4_16.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({"trials": trials, "size": best_size,
                               "dmin": best_d, "words": best_words}, indent=1))
    print(f"resultados: {out}")
    if best_size == 256 and best_d == 6:
        print("\nCONTROLE FECHADO pela familia Z4+Gray (nao-linear).")
        return 0
    print("\nNAO fechou: o gerador Z4 aleatorio nao alcanca 256/dmin 6.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
