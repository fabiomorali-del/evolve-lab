"""EXP37: switching POR PALAVRA -- f(w) individual, nao mascara global.

POR QUE O EXP36 FALHOU (medido)
-------------------------------
exp36 aplicou uma mascara UNICA a um subconjunto aleatorio S de Preparata:
  |D| = 256, dmin = 5, e `enche` adicionou ZERO palavras (nenhum buraco).
Com 5 coordenadas e S aleatorio, dmin caiu abaixo de 5 e o caso foi descartado.

Motivo estrutural: trocar a mesma mascara em S e uma ISOMETRIA PARCIAL. Os
pontos movidos e os fixos mantem a mesma geometria relativa, entao a cobertura
continua saturada -- nao ha buraco para preencher.

O QUE O PAPER FAZ
-----------------
Secao 8 do "Five-coordinate switching of Preparata codes":
  "The following construction instead uses all 16 positions and lets the
   switch depend on the individual word."

Ou seja: f: P -> F2^16 palavra a palavra, w |-> w xor f(w). Nao ha mascara
global; cada palavra recebe um deslocamento proprio. Isso QUEBRA a simetria e
permite que a cobertura deixe buracos.

Por que ainda preserva dmin >= 5 (potencialmente):
  - se u xor f(u) e v xor f(v) se movem de forma nao correlacionada, a
    distancia pode cair ate d - 2*maxpeso(f), mas com f de peso 1 pequeno e
    escolhas compatíveis a distancia cai no maximo 2.
  - onde a distancia cai a 5, ainda serve para A(16,5).
  - onde sobra buraco (palavra a distancia >= 5 de todas as movidas), preenche.

ESTE EXPERIMENTO
----------------
Testa varias familias de f (uma por "esquema"), mede dmin e o numero de
palavras admissiveis, e preenche. Verifica TUDO por forca bruta.

Esquemas:
  A. f(w) = e_{i(w)} com i(w) = peso(w) mod 16          (deterministico)
  B. f(w) = e_{i(w)} com i(w) = (w * 0x9E3779B1 >> 27) & 15  (hash)
  C. f(w) = e_{i(w)} com i(w) = popcount(w & 0xFFFF) & 15
  D. f(w) = e_a xor e_b (peso 2, preserva paridade) com (a,b) hash de w
  E. f(w) aleatorio de peso 1, por palavra, com semente fixa
  F. e. + tentativa de reparar conflitos (desfazer switch dos conflitantes)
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

N = 16
Q = 1 << N
ALLW = np.arange(Q, dtype=np.uint32)
D_MIN = 5
ALVO = 260


def dmin_de(words) -> int:
    if len(words) < 2:
        return -1
    A = np.array(sorted(set(int(x) for x in words)), dtype=np.uint32)
    best = 99
    for s in range(0, len(A), 128):
        ch = A[s:s + 128]
        D = np.bitwise_count(ch[:, None] ^ A[None, :])
        D[np.arange(ch.size), s + np.arange(ch.size)] = 99
        best = min(best, int(D.min()))
    return best


def dvec(words) -> np.ndarray:
    dv = np.full(Q, 99, dtype=np.int8)
    A = np.array(list(words), dtype=np.uint32)
    if A.size == 0:
        return dv
    for s in range(0, A.size, 128):
        ch = A[s:s + 128]
        dv = np.minimum(dv,
                        np.bitwise_count(ALLW[None, :] ^ ch[:, None]).min(axis=0))
    return dv


def buracos(words) -> int:
    """Quantas palavras distam >= 5 de TODAS e nao estao no conjunto."""
    dv = dvec(words)
    S = set(int(x) for x in words)
    livres = np.nonzero(dv >= D_MIN)[0]
    return sum(1 for x in livres if int(x) not in S)


def enche(words: set[int], rng: random.Random, max_add: int = 80) -> set[int]:
    w = set(words)
    for _ in range(max_add):
        dv = dvec(w)
        livres = [int(x) for x in np.nonzero(dv >= D_MIN)[0] if int(x) not in w]
        if not livres:
            return w
        x = livres[rng.randrange(len(livres))]
        w.add(x)
    return w


def esquemas(P: list[int], rng: random.Random):
    """Devolve dict nome -> lista de palavras apos o switch."""
    out = {}
    Pset = [int(w) for w in P]

    # A: coordenada = peso(w) mod 16
    out["A_peso"] = [w ^ (1 << (int(np.bitwise_count(np.uint32(w))) % N))
                     for w in Pset]
    # B: hash multiplicativo
    out["B_hash"] = [w ^ (1 << (((w * 0x9E3779B1) >> 27) & 15)) for w in Pset]
    # C: popcount do xor com constante
    out["C_pop"] = [w ^ (1 << ((int(np.bitwise_count(np.uint32(w ^ 0xBEEF))) - 1) % N))
                    if np.bitwise_count(np.uint32(w ^ 0xBEEF)) > 0 else w
                    for w in Pset]
    # D: peso 2 (preserva paridade) -- par de coordenadas por hash
    def par(w):
        h = (w * 0x9E3779B1) & 0xFFFFFFFF
        a = h & 15
        b = ((h >> 4) & 15)
        if a == b:
            b = (b + 1) % N
        return a, b
    out["D_peso2"] = []
    for w in Pset:
        a, b = par(w)
        out["D_peso2"].append(w ^ (1 << a) ^ (1 << b))
    # E: peso 1 aleatorio por palavra
    out["E_rand1"] = [w ^ (1 << rng.randrange(N)) for w in Pset]
    # F: peso 1 aleatorio, mas com deslocamento que depende so do peso de w
    out["F_peso_shift"] = [w ^ (1 << ((int(np.bitwise_count(np.uint32(w))) * 7) % N))
                           for w in Pset]
    return out


def main() -> int:
    print("=" * 76)
    print("EXP37 -- switching POR PALAVRA (f(w) individual)")
    print("=" * 76)
    T0 = time.time()
    rng = random.Random(20261214)
    P = [int(w) for w in json.loads(
        (Path(__file__).resolve().parent / "results" /
         "preparata16.json").read_text())["words"]]
    print(f"Preparata: |P|={len(P)} dmin={dmin_de(P)}")
    print(f"buraco no P original: {buracos(P)}")

    resultados = []
    melhor_D = list(P)
    melhor_n = len(P)
    for nome, D in esquemas(P, rng).items():
        unicos = len(set(D))
        dm = dmin_de(D)
        n_bur = buracos(D)
        linha = f"  {nome:12s}: |D|={unicos:3d} dmin={dm:2d} buracos={n_bur:5d}"
        if dm >= D_MIN:
            D2 = enche(set(D), rng, 80)
            dm2 = dmin_de(D2)
            dmarca = "" if dm2 >= D_MIN else " (dmin caiu ao encher)"
            linha += f"  -> depois de encher: {len(D2):3d} dmin={dm2}{dmarca}"
            if dm2 >= D_MIN and len(D2) > melhor_n:
                melhor_D = sorted(D2)
                melhor_n = len(D2)
                linha += "  <== MELHOR"
        else:
            linha += "  (dmin < 5, descartado)"
        print(linha)
        resultados.append({"esquema": nome, "n": unicos, "dmin": dm,
                           "buracos": n_bur})

    dm = dmin_de(melhor_D)
    print(f"\nMELHOR D: {melhor_n} palavras, dmin={dm}")
    v = verdict({
        "D verificado dmin >= 5": dm >= D_MIN,
        "|D| > 256": melhor_n > 256,
        "A(16,5) >= 260": melhor_n >= 260,
    }, {"|D|": melhor_n, "dmin": dm, "segundos": round(time.time() - T0, 1),
        "esquemas_testados": len(resultados)})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "switching_palavra.json"
    out.write_text(json.dumps({"melhor": melhor_n, "dmin": dm,
                               "esquemas": resultados, "ok": bool(v.ok)},
                              indent=1))
    print(f"resultados: {out}")
    return 0 if melhor_n >= ALVO else 2


if __name__ == "__main__":
    raise SystemExit(main())
