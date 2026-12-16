"""EXP35: A2(16,5) -- o espaco onde 260 pode viver.

POR QUE ESTE E O ALVO CERTO
---------------------------
A2(17,6) >= 260  <=>  existe D em F2^16 com dmin(D) >= 5, |D| >= 260, e G5(D)
bipartido (teorema de exp30/31).

E por PUNCIONAMENTO: se existe (17,260,6), entao puncionar uma coordenada da
(16,260,>=5). Logo A2(16,5) >= 260 NECESSARIAMENTE.

Teto de Delsarte medido nesta sessao: A2(16,5) <= 426.
Janela real:  260 <= A2(16,5) <= 426.

NOTA SOBRE d=5 vs d=6
---------------------
Para d=5 as bolas de raio 2 tem volume 1+16+120 = 137, entao a cota de Hamming
da apenas 65536/137 = 478 -- muito folgada. Para d=6 (raio 2 tambem, pois
d=6=2*3 cobre raio 2): 1+16+120=137, mesma. Mas a densidade alcancavel em d=5
e muito maior que em d=6 na pratica, porque o grafo de conflito e mais esparso.

ESTRATEGIA
----------
Greedy aleatorizado multi-restart em F2^16 com dmin >= 5, seguido de busca
local (troca 1-por-1 e 1-por-2). Alvo: passar de 260.
Depois, para o melhor D: testar se G5(D) e bipartido (BFS). Se for, A2(17,6)
>= |D| esta CONSTRUIDO.

VERIFICACAO: dmin de D por forca bruta e, se bipartido, o codigo de 17 bits
verificado por forca bruta também.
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


def greedy(rng: random.Random, ordem: np.ndarray | None = None) -> list[int]:
    """Greedy: percorre palavras, aceita se dista >= D_MIN de todas as aceitas."""
    if ordem is None:
        ordem = np.arange(Q)
        rng.shuffle(ordem)
    dmin_vec = np.full(Q, 99, dtype=np.int8)
    escolhidos: list[int] = []
    for w in ordem:
        w = int(w)
        if dmin_vec[w] >= D_MIN:
            escolhidos.append(w)
            dmin_vec = np.minimum(dmin_vec,
                                  np.bitwise_count(ALLW ^ np.uint32(w)))
    return escolhidos


def dmin_de(words: list[int]) -> int:
    """dmin por forca bruta. -1 se menos de 2 palavras.

    BUG corrigido: `np.fill_diagonal(D[:, :ch.size], 99)` so zera a diagonal do
    PRIMEIRO bloco; para s>0 a diagonal cai em D[i, s+i], nao em D[i,i] -- e
    D[i,i]=0 (d(x,x)=0) contaminava o minimo, dando dmin=0 para codigos
    PERFEITAMENTE VALIDOS (Preparata foi reportado com dmin=0).
    Correcao: zerar a diagonal posicionalmente: D[i, s+i] = 99.
    """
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


def melhora_local(words: list[int], rng: random.Random,
                  tentativas: int = 4000) -> list[int]:
    """Troca 1-por-2: remove UMA palavra, tenta inserir DUAS diferentes.

    BUG corrigido: nao excluia palavras ja presentes em `atual`, gerando
    duplicatas -> dmin=0 (medido). Duplicata no conjunto e distancia 0.
    """
    atual = list(words)
    presentes = set(atual)
    for _ in range(tentativas):
        if not atual:
            break
        i = rng.randrange(len(atual))
        w = atual[i]
        dv = np.full(Q, 99, dtype=np.int8)
        for v in atual:
            if v != w:
                dv = np.minimum(dv, np.bitwise_count(ALLW ^ np.uint32(v)))
        livres = [int(x) for x in np.nonzero(dv >= D_MIN)[0] if int(x) not in presentes]
        if len(livres) < 2:
            continue
        rng.shuffle(livres)
        achou = None
        for a in livres[:100]:
            da = np.bitwise_count(ALLW ^ np.uint32(a))
            for b in livres[:300]:
                if b != a and da[b] >= D_MIN:
                    achou = (a, b)
                    break
            if achou:
                break
        if achou:
            atual[i] = achou[0]
            atual.append(achou[1])
            presentes = set(atual)
    return atual


def bipartido_g5(words: list[int]) -> tuple[bool, list[int], list[int]]:
    """G5: aresta quando d == 5. BFS 2-coloracao."""
    idx = {w: i for i, w in enumerate(words)}
    n = len(words)
    A = np.array(words, dtype=np.uint32)
    adj = [[] for _ in range(n)]
    for s in range(0, n, 128):
        ch = A[s:s + 128]
        D = np.bitwise_count(ch[:, None] ^ A[None, :])
        for i in range(ch.size):
            js = np.nonzero(D[i] == 5)[0]
            for j in js:
                if j != s + i:
                    adj[s + i].append(int(j))
    cor = [-1] * n
    for ini in range(n):
        if cor[ini] != -1:
            continue
        cor[ini] = 0
        fila = deque([ini])
        while fila:
            v = fila.popleft()
            for u in adj[v]:
                if cor[u] == -1:
                    cor[u] = 1 - cor[v]
                    fila.append(u)
                elif cor[u] == cor[v]:
                    return False, [], []
    C0 = [words[i] for i in range(n) if cor[i] == 0]
    C1 = [words[i] for i in range(n) if cor[i] == 1]
    return True, C0, C1


def verifica_17(C0: list[int], C1: list[int]) -> tuple[int, int]:
    words = [w << 1 for w in C0] + [(w << 1) | 1 for w in C1]
    if len(words) < 2:
        return -1, len(words)
    A = np.array(words, dtype=np.uint32)
    best = 99
    for s in range(0, len(A), 128):
        ch = A[s:s + 128]
        D = np.bitwise_count(ch[:, None] ^ A[None, :])
        D[np.arange(ch.size), s + np.arange(ch.size)] = 99
        best = min(best, int(D.min()))
    return best, len(words)


def main() -> int:
    print("=" * 76)
    print("EXP35 -- A2(16,5): construir D com dmin>=5 e ver se passa de 260")
    print("=" * 76)
    T0 = time.time()
    rng = random.Random(20261214)

    melhor_D: list[int] = []
    print("\nfase 0: semente = Preparata (dmin 6 => tambem dmin >= 5)")
    P_PATH = Path(__file__).resolve().parent / "results" / "preparata16.json"
    P0 = [int(w) for w in json.loads(P_PATH.read_text())["words"]]
    melhor_D = list(P0)
    print(f"  |P| = {len(melhor_D)} (dmin={dmin_de(melhor_D)}) == A2(16,5) >= 256")

    print("\nfase 1: greedy multi-restart (referencia)")
    for r in range(4):
        D = greedy(rng)
        print(f"  restart {r}: {len(D)} palavras (dmin={dmin_de(D)})  "
              f"({time.time()-T0:.0f}s)")
        if len(D) > len(melhor_D):
            melhor_D = D

    print(f"\nfase 2: busca local 1-por-2 no melhor ({len(melhor_D)})")
    for r in range(6):
        cand = melhora_local(melhor_D, rng, 2000)
        dm = dmin_de(cand)
        unicos = len(set(cand))
        print(f"  rodada {r}: {len(cand)} palavras ({unicos} unicas, "
              f"dmin={dm})  ({time.time()-T0:.0f}s)")
        if dm >= D_MIN and unicos > len(melhor_D):
            melhor_D = list(set(cand))

    dm = dmin_de(melhor_D)
    print(f"\nMELHOR D: {len(melhor_D)} palavras, dmin={dm}")

    print("\nfase 3: G5(D) e bipartido?")
    bip, C0, C1 = bipartido_g5(melhor_D)
    print(f"  bipartido: {bip}")
    if not bip:
        print("  => este D NAO serve (G5 nao bipartido).")
        print("  Mas A2(16,5) >= %d foi MEDIDO." % len(melhor_D))

    dm17, n17 = (verifica_17(C0, C1) if bip else (-1, 0))
    if bip:
        print(f"  codigo de 17 bits: {n17} palavras, dmin={dm17} "
              f"(|C0|={len(C0)}, |C1|={len(C1)})")

    v = verdict({
        "D com dmin >= 5 verificado por forca bruta": dm >= D_MIN,
        "|D| > 256 (supera o teto da familia linear)": len(melhor_D) > 256,
        "A2(16,5) >= 260 confirmado": len(melhor_D) >= 260,
        "G5 bipartido neste D": bip,
        "codigo (17, >=260, 6) verificado":
            bip and dm17 >= 6 and n17 >= 260,
    }, {"|D|": len(melhor_D), "dmin_D": dm, "bipartido": bip,
        "|codigo_17|": n17, "dmin_17": dm17,
        "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "a2_16_5.json"
    payload = {"|D|": len(melhor_D), "dmin": dm, "bipartido": bip,
               "n17": n17, "dmin17": dm17, "ok": bool(v.ok)}
    out.write_text(json.dumps(payload, indent=1))
    print(f"resultados: {out}")
    return 0 if (bip and n17 >= 260) else 2


if __name__ == "__main__":
    raise SystemExit(main())