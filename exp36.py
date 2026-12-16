"""EXP36: SWITCHING de Preparata -- a construcao que da 260.

CORRECAO DO MEU ERRO CONCEITUAL
-------------------------------
Nas nove familias anteriores eu tratei os codewords de Preparata como IMOVEIS
e tentei apenas ACRESCENTAR palavras. Isso da no maximo 256, e a alavancagem
medida foi exatamente 1.0 (exp31).

A construcao conhecida (Five-coordinate switching of Preparata codes, e
A(16,5) >= 260 de Grauman) faz outra coisa: MOVE codewords.

  Comece com um codigo PAR de distancia minima 6 (Preparata, |P| = 256).
  Escolha uma coordenada i e um subconjunto S de P.
  Troque o bit i de cada palavra de S  (um "switch").
  Depois PREENCHA o espaco novo com palavras que ficaram admissiveis (holes).

POR QUE O SWITCH FUNCIONA
-------------------------
Seja P com dmin 6. Apos trocar a coordenada i num subconjunto S:
  - u,v ambos em S     : distancia NAO muda (ambos trocados) -> >= 6
  - u,v ambos fora de S: distancia NAO muda                 -> >= 6
  - u em S, v fora     : distancia muda em +-1. Se era 6, vira 5 ou 7.
Logo dmin >= 5, e o codigo passa a ter distancia 5 -- exatamente o regime que
A(16,5) quer. E o espaco que se abre admite palavras NOVAS que antes distavam
4 de algum codeword.

Note a assimetria: dmin cai de 6 para 5 (perda), mas o numero de palavras
admissiveis sobe (ganho). A construcao vive do ganho superar a perda.

ALVO
----
A(16,5) >= 260 (Grauman) e A(17,6) >= 260 (switching paper). Este script:
  1. aplica switching em 1..5 coordenadas com subconjuntos aleatorios,
  2. preenche holes com dmin >= 5,
  3. VERIFICA dmin por forca bruta (com a diagonal corrigida),
  4. para o melhor: tenta 2-colorir G5 e construir o codigo de 17 bits.
"""

from __future__ import annotations

import json
import random
import sys
import time
from collections import deque
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict

N = 16
Q = 1 << N
ALLW = np.arange(Q, dtype=np.uint32)
D_MIN = 5
ALVO = 260


def dmin_de(words) -> int:
    """dmin por forca bruta. Diagonal zerada POSICIONALMENTE (bug de exp35)."""
    if len(words) < 2:
        return -1
    A = np.array(sorted(words), dtype=np.uint32)
    best = 99
    for s in range(0, len(A), 128):
        ch = A[s:s + 128]
        D = np.bitwise_count(ch[:, None] ^ A[None, :])
        D[np.arange(ch.size), s + np.arange(ch.size)] = 99
        best = min(best, int(D.min()))
    return best


def dvec(words) -> np.ndarray:
    """dmin_vec[x] = min distancia de x a words."""
    dv = np.full(Q, 99, dtype=np.int8)
    A = np.array(list(words), dtype=np.uint32)
    for s in range(0, A.size, 128):
        ch = A[s:s + 128]
        dv = np.minimum(dv, np.bitwise_count(ALLW[None, :] ^ ch[:, None]).min(axis=0))
    return dv


def enche(words: set[int], rng: random.Random, max_add: int = 40) -> set[int]:
    """Adiciona palavras com dist >= D_MIN de todas (preenche holes)."""
    w = set(words)
    dv = dvec(w)
    for _ in range(max_add):
        livres = np.nonzero(dv >= D_MIN)[0]
        livres = np.array([x for x in livres if int(x) not in w], dtype=np.int64)
        if livres.size == 0:
            return w
        x = int(livres[rng.randrange(livres.size)])
        w.add(x)
        dv = np.minimum(dv, np.bitwise_count(ALLW ^ np.uint32(x)).astype(np.int8))
    return w


def switch(P: list[int], coords: list[int],
           fracao: float, rng: random.Random) -> list[int]:
    """Troca as coordenadas dadas num subconjunto aleatorio de P."""
    mascara = 0
    for c in coords:
        mascara |= 1 << c
    S = {int(w) for w in P if rng.random() < fracao}
    out = []
    for w in P:
        w = int(w)
        out.append(w ^ mascara if w in S else w)
    return out


def bipartido_g5(words: list[int]):
    A = np.array(sorted(words), dtype=np.uint32)
    n = A.size
    cor = np.full(n, -1, dtype=np.int8)
    for s in range(0, n, 128):
        ch = A[s:s + 128]
        Ds = np.bitwise_count(ch[:, None] ^ A[None, :])
        for i in range(ch.size):
            v = s + i
            if cor[v] != -1:
                continue
            cor[v] = 0
            fila = deque([v])
            while fila:
                u = fila.popleft()
                Du = np.bitwise_count(A[u] ^ A)
                viz = np.nonzero(Du == 5)[0]
                for z in viz:
                    z = int(z)
                    if cor[z] == -1:
                        cor[z] = 1 - cor[u]
                        fila.append(z)
                    elif cor[z] == cor[u]:
                        return False, [], []
    C0 = [int(A[i]) for i in range(n) if cor[i] == 0]
    C1 = [int(A[i]) for i in range(n) if cor[i] == 1]
    return True, C0, C1


def verifica_17(C0, C1):
    words = [w << 1 for w in C0] + [(w << 1) | 1 for w in C1]
    if len(words) < 2:
        return -1, len(words)
    return dmin_de(words), len(words)


def main() -> int:
    print("=" * 76)
    print("EXP36 -- switching de Preparata: alvo |D| >= 260 em F2^16")
    print("=" * 76)
    T0 = time.time()
    rng = random.Random(20261214)
    P = [int(w) for w in json.loads(
        (Path(__file__).resolve().parent / "results" /
         "preparata16.json").read_text())["words"]]
    print(f"Preparata: |P|={len(P)} dmin={dmin_de(P)}")

    melhor_D: list[int] = list(P)
    melhor_n = len(P)
    historico = []

    print("\nfase 1: switching 1..5 coordenadas x fracoes variadas")
    for n_coords in (1, 2, 3, 5):
        for fracao in (0.25, 0.5, 0.75):
            D = switch(P, list(range(n_coords)), fracao, rng)
            dm = dmin_de(D)
            if dm < D_MIN:
                continue
            D2 = enche(set(D), rng, 60)
            dm2 = dmin_de(D2)
            if dm2 < D_MIN:
                continue
            historico.append({"coords": n_coords, "fracao": fracao,
                              "n": len(D2), "dmin": dm2})
            marca = "  <== PASSOU DE 256" if len(D2) > 256 else ""
            print(f"  coords={n_coords} frac={fracao}: |D|={len(D2):3d} "
                  f"dmin={dm2}{marca}  ({time.time()-T0:.0f}s)")
            if len(D2) > melhor_n:
                melhor_D = sorted(D2)
                melhor_n = len(D2)

    print(f"\nfase 2: refinamento no melhor ({melhor_n})")
    for r in range(12):
        coords = rng.sample(range(N), rng.randint(1, 5))
        fracao = rng.uniform(0.2, 0.9)
        D = switch(P, coords, fracao, rng)
        if dmin_de(D) < D_MIN:
            continue
        D2 = enche(set(D), rng, 80)
        if dmin_de(D2) < D_MIN:
            continue
        if len(D2) > melhor_n:
            melhor_n = len(D2)
            melhor_D = sorted(D2)
            print(f"  rodada {r}: {melhor_n} palavras "
                  f"(coords={coords}, frac={fracao:.2f})  "
                  f"({time.time()-T0:.0f}s)")

    dm = dmin_de(melhor_D)
    print(f"\nMELHOR D: {melhor_n} palavras, dmin={dm}")

    bip, C0, C1 = bipartido_g5(melhor_D)
    print(f"G5 bipartido: {bip}")
    dm17, n17 = verifica_17(C0, C1) if bip else (-1, 0)
    if bip:
        print(f"codigo 17 bits: {n17} palavras, dmin={dm17} "
              f"(|C0|={len(C0)}, |C1|={len(C1)})")

    v = verdict({
        "D verificado dmin >= 5": dm >= D_MIN,
        "|D| > 256 (superou o teto recursivo da minha busca anterior)":
            melhor_n > 256,
        "A(16,5) >= 260": melhor_n >= 260,
        "G5 bipartido": bip,
        "codigo (17, >=260, 6) verificado": bip and dm17 >= 6 and n17 >= 260,
    }, {"|D|": melhor_n, "dmin": dm, "bipartido": bip, "n17": n17,
        "dmin17": dm17, "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "switching.json"
    out.write_text(json.dumps({"melhor": melhor_n, "dmin": dm, "bipartido": bip,
                               "n17": n17, "dmin17": dm17,
                               "historico": historico, "ok": bool(v.ok)},
                              indent=1))
    print(f"resultados: {out}")
    forar = Path(__file__).resolve().parent / "results" / "D_switching.json"
    forar.write_text(json.dumps(sorted(melhor_D)))
    print(f"D salvo em: {forar}")
    return 0 if (melhor_n >= 260) else 2


if __name__ == "__main__":
    raise SystemExit(main())
