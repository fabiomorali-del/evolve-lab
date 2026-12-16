"""EXP30: A2(17,6) >= N  <=>  existe D em F2^16 com dmin >= 5 e grafo-5 bipartido.

O TEOREMA (equivalencia exata, nao heuristica)
----------------------------------------------
Seja D subconjunto de F2^16 com dmin(D) >= 5. Defina o grafo-5:

    G5(D): vertices D, aresta {u,v} quando d(u,v) == 5

Afirmacao: se G5(D) e bipartido com classes C0, C1, entao

    C = { (x, 0) : x em C0 } uniao { (x, 1) : x em C1 }  subconjunto de F2^17

tem tamanho |D| e distancia minima >= 6.

Prova:
  - u,v ambos em C0: d_C = d_D(u,v) + 0. Como G5 bipartido, d_D(u,v) != 5;
    como dmin(D) >= 5, d_D(u,v) >= 6. OK.
  - u,v ambos em C1: idem.
  - u em C0, v em C1: d_C = d_D(u,v) + 1 >= 5 + 1 = 6. OK.

Reciproca: se C tem |C| = N, dmin >= 6, puncione a ultima coordenada. O D
resultante tem dmin >= 5, e a coordenada removida da uma 2-coloracao de G5(D)
(pares a distancia 5 tem de diferir na coordenada removida, senao estariam a
distancia 5 em C, contra dmin 6).

LOGO:  A2(17,6) = max{ |D| : D subconjunto F2^16, dmin(D) >= 5,
                            G5(D) bipartido }

POR QUE ISSO IMPORTA
--------------------
Nao ha busca cega em F2^17 (131072 palavras). O problema vira construir um
codigo de distancia 5 em F2^16 que ADMITA 2-coloracao pelo grafo-5. A restricao
e exatamente a que os codigos lineares/Z4 violam (por isso davam no maximo 256).

METODO
------
Greedy incremental mantendo as duas classes explicitamente:
  w pode ir para C0  sse  d(w,C0) >= 6  e  d(w,C1) >= 5
  w pode ir para C1  sse  d(w,C1) >= 6  e  d(w,C0) >= 5
Isso mantem dmin>=5 dentro de D e garante que todo par a distancia 5 cai em
classes diferentes -- ou seja, constroi a biparticao junto com D.

VERIFICACAO FINAL: reconstruir as palavras de 17 bits e medir a distancia
minima por comparacao exaustiva, sem reutilizar os arrays incrementais.
"""

from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict

N16 = 16
N17 = 17
ALLW16 = np.arange(1 << N16, dtype=np.uint32)
Q = len(ALLW16)


def add_word(d: np.ndarray, w: int) -> np.ndarray:
    """Novo vetor de distancias minimas com w incluido."""
    return np.minimum(d, np.bitwise_count(ALLW16 ^ np.uint32(w)))


def greedy_split(seed: int, alvo: int = 400) -> tuple[list[int], list[int]]:
    rng = random.Random(seed)
    d0 = np.full(Q, 99, dtype=np.int8)
    d1 = np.full(Q, 99, dtype=np.int8)
    C0: list[int] = []
    C1: list[int] = []
    while len(C0) + len(C1) < alvo:
        can0 = np.nonzero((d0 >= 6) & (d1 >= 5))[0]
        can1 = np.nonzero((d1 >= 6) & (d0 >= 5))[0]
        if can0.size == 0 and can1.size == 0:
            break
        # escolhe lado com menos oportunidade (equilibra) e amostra k
        opcoes: list[tuple[int, int]] = []
        for lado, can in ((0, can0), (1, can1)):
            if can.size:
                k = min(24, can.size)
                for v in rng.sample(list(can), k):
                    opcoes.append((lado, int(v)))
        if not opcoes:
            break
        # heuristica: preferir o candidato que "mata" menos palavras
        melhor = None
        melhor_custo = None
        for lado, w in opcoes[:12]:
            dist = np.bitwise_count(ALLW16 ^ np.uint32(w))
            if lado == 0:
                custo = int(np.count_nonzero((np.minimum(d0, dist) >= 6) &
                                             (np.minimum(d1, dist) >= 5)))
            else:
                custo = int(np.count_nonzero((np.minimum(d1, dist) >= 6) &
                                             (np.minimum(d0, dist) >= 5)))
            if melhor_custo is None or custo > melhor_custo:
                melhor_custo = custo
                melhor = (lado, w)
        assert melhor is not None
        lado, w = melhor
        if lado == 0:
            C0.append(w)
            d0 = add_word(d0, w)
        else:
            C1.append(w)
            d1 = add_word(d1, w)
    return C0, C1


def verify_17(C0: list[int], C1: list[int]) -> tuple[int, str]:
    """Constroi as palavras de 17 bits e mede dmin exaustivamente."""
    words = [w << 1 for w in C0] + [(w << 1) | 1 for w in C1]
    A = np.array(words, dtype=np.uint32)
    best = 99
    for s in range(0, len(A), 512):
        chunk = A[s:s + 512]
        D = np.bitwise_count(chunk[:, None] ^ A[None, :])
        if s:
            m = int(D.min())
            if m < best:
                best = m
        else:
            np.fill_diagonal(D[:, :chunk.size], 99)
            m = int(D.min())
            if m < best:
                best = m
    return best, f"{len(words)} palavras, dmin={best}"


def main() -> int:
    print("=" * 76)
    print("EXP30 -- A2(17,6) via grafo-5 bipartido em F2^16")
    print("=" * 76)
    t0 = time.time()
    melhor: tuple[int, list[int], list[int], int, int] | None = None
    resultados = []
    for seed in range(24):
        C0, C1 = greedy_split(seed, alvo=420)
        total = len(C0) + len(C1)
        dm, msg = verify_17(C0, C1)
        resultados.append({"seed": seed, "total": total, "|C0|": len(C0),
                           "|C1|": len(C1), "dmin": dm})
        marca = "  <== dmin OK" if dm >= 6 else "  (dmin BAIXO)"
        print(f"  seed={seed:2d}: |C0|={len(C0):3d} |C1|={len(C1):3d} "
              f"total={total:3d} {msg}{marca}   ({time.time()-t0:.0f}s)")
        if dm >= 6 and (melhor is None or total > melhor[0]):
            melhor = (total, C0, C1, dm, seed)

    if melhor is None:
        print("\nnenhum split valido")
        return 2
    total, C0, C1, dm, seed = melhor
    print(f"\nMELHOR: total={total} (seed {seed}), dmin={dm}")

    v = verdict({
        "codigo de 17 bits verificado com dmin >= 6": dm >= 6,
        "tamanho >= 260 (lower bound de Brouwer)": total >= 260,
        "tamanho > 260 (SUPERA o lower bound publicado)": total > 260,
    }, {"total": total, "|C0|": len(C0), "|C1|": len(C1), "dmin": dm,
        "restarts": len(resultados)})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "split17.json"
    out.write_text(json.dumps({"melhor": {"total": total, "dmin": dm,
                                         "C0": C0, "C1": C1},
                               "restarts": resultados, "ok": v.ok}, indent=1))
    print(f"resultados: {out}")
    if total >= 260:
        print(f"\nA2(17,6) >= {total} CONSTRUIDO e verificado por dmin exaustivo.")
        if total > 260:
            print("Isso SUPERA o lower bound publicado de 260.")
    return 0 if total >= 260 else 2


if __name__ == "__main__":
    raise SystemExit(main())
