"""Busca de codigos binarios A2(n,d) com verificacao exata.

ESTRATEGIA
----------
A2(n,d) = maior numero de palavras binarias de comprimento n com distancia
de Hamming >= d entre quaisquer duas. E um problema de conjunto independente
no grafo onde palavras sao vertices e arestas ligam pares com distancia < d.

Por que este alvo vale a pena:
  - O espaco de construcoes e 2^n (131072 palavras para n=17).
  - A verificacao e EXATA e barata: dado o conjunto, calcular todos os pares
    e pegar o minimo. Para 261 palavras sao 33930 comparacoes. Instantaneo.
  - A verdade externa e publica e citavel (tabela de Brouwer).

VERIFICADOR
-----------
`verify_code` nao confia em nada: recebe as palavras como inteiros, recomputa
a distancia minima par a par, e confere que nao ha repeticao. Se a distancia
minima for < d, o codigo e INVALIDO independentemente do que o buscador diga.

BUSCADOR
--------
Destruicao/reparo iterado: constroi guloso, remove uma fracao aleatoria,
reconstroi. Com repeticao e sementes diferentes. Nao e sofisticado; e o
minimo que da para medir se ha espaco. O ponto do experimento e o controle:
reproduzir o valor conhecido antes de tentar supera-lo.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np


# ------------------------------------------------------------- verificador

@dataclass(frozen=True)
class CodeVerdict:
    status: str          # VALID | INVALID
    size: int
    min_distance: int | None
    reason: str

    def summary(self) -> str:
        return f"{self.status} size={self.size} dmin={self.min_distance} :: {self.reason}"


def verify_code(words: list[int], n: int, d: int) -> CodeVerdict:
    """Verifica um codigo binario de forma exata e completa.

    Nao usa heuristica, nao amostra pares: calcula TODAS as distancias.
    E o tipo de verificador que o projeto exige -- barato, deterministico,
    completo.
    """
    if words is None:
        return CodeVerdict("INVALID", 0, None, "codigo vazio")
    # aceita lista, tupla, set ou ndarray (seeds.lexicode devolve ndarray)
    if isinstance(words, np.ndarray):
        words = [int(x) for x in words.ravel().tolist()]
    else:
        words = [int(x) for x in words]
    if not words:
        return CodeVerdict("INVALID", 0, None, "codigo vazio")

    m = len(words)
    if len(set(words)) != m:
        return CodeVerdict("INVALID", m, None, "palavra repetida no codigo")

    mask = (1 << n) - 1
    for w in words:
        # int() antes da comparacao: se w for np.uint64, `w & ~mask` tenta
        # converter o negativo ~mask para uint64 e levanta OverflowError
        # (medido: lexicode(16,6) devolve uint64 -> crash em ~65536).
        wi = int(w)
        if wi < 0 or (wi & ~mask):
            return CodeVerdict("INVALID", m, None,
                               f"palavra {wi} nao cabe em {n} bits")

    arr = np.array(words, dtype=np.uint64)
    dmin = n
    # comparacao par a par em blocos, para nao estourar memoria
    block = 512
    for i in range(0, m, block):
        chunk = arr[i:i + block]
        # distancia de cada palavra do bloco contra todas
        xor = chunk[:, None] ^ arr[None, :]
        dist = np.bitwise_count(xor)
        # zera a diagonal (distancia 0 de si mesmo)
        for k in range(chunk.shape[0]):
            dist[k, i + k] = n
        dmin = min(dmin, int(dist.min()))
        if dmin < d:
            return CodeVerdict("INVALID", m, dmin,
                               f"distancia minima {dmin} < {d} exigido")

    return CodeVerdict("VALID", m, dmin, f"dmin={dmin} >= {d}")


# --------------------------------------------------------------- buscador

def compatible_mask(words: np.ndarray, candidate: int, d: int) -> np.ndarray:
    """Booleano: quais palavras existentes estao a distancia >= d do candidato."""
    return np.bitwise_count(words ^ np.uint64(candidate)) >= d


def greedy_add(words: np.ndarray, order: np.ndarray, d: int) -> np.ndarray:
    """Adiciona palavras na ordem dada, mantendo a distancia minima."""
    chosen: list[int] = []
    chosen_arr = np.empty(0, dtype=np.uint64)
    for idx in order:
        c = int(words[idx])
        if chosen_arr.size:
            if not bool((np.bitwise_count(chosen_arr ^ np.uint64(c)) >= d).all()):
                continue
        chosen.append(c)
        chosen_arr = np.append(chosen_arr, np.uint64(c))
    return np.array(chosen, dtype=np.uint64)


def search(n: int, d: int, restarts: int = 30, destroy_frac: float = 0.15,
           seed: int = 0, time_budget: float | None = None) -> list[int]:
    """Destruicao/reparo iterado sobre o conjunto independente."""
    import time as _time

    rng = np.random.default_rng(seed)
    words = np.arange(1 << n, dtype=np.uint64)
    best: np.ndarray = np.empty(0, dtype=np.uint64)
    deadline = (_time.time() + time_budget) if time_budget else None

    for r in range(restarts):
        if deadline and _time.time() > deadline:
            break
        order = rng.permutation(len(words))
        cur = greedy_add(words, order, d)
        # reparo iterado
        for _ in range(40):
            if deadline and _time.time() > deadline:
                break
            if cur.size > best.size:
                best = cur.copy()
            k = max(1, int(destroy_frac * cur.size))
            keep_idx = rng.choice(cur.size, size=cur.size - k, replace=False)
            cur = cur[np.sort(keep_idx)]
            # candidatos compativeis com o que sobrou
            ok = np.ones(len(words), dtype=bool)
            block = 256
            for i in range(0, cur.size, block):
                for w in cur[i:i + block]:
                    ok &= np.bitwise_count(words ^ w) >= d
            cand = words[ok]
            if cand.size:
                extra = greedy_add(cand, rng.permutation(cand.size), d)
                cur = np.concatenate([cur, extra])
                cur = np.unique(cur)
        if cur.size > best.size:
            best = cur.copy()

    return sorted(int(x) for x in best)


# ------------------------------------------------------------------ main

# Valores da tabela de Brouwer (https://aeb.win.tue.nl/codes/binary-1.html),
# extraidos em 2026-12-14. Formato: (n, d): (lower, upper).
BROUWER = {
    (17, 4): (3072, 3276),
    (17, 6): (260, 340),
    (18, 4): (6144, 6551),
    (18, 6): (512, 673),
    (19, 4): (12288, 13102),
    (19, 6): (1024, 1237),
    (20, 6): (2048, 2279),
}


def main() -> int:
    import sys
    import time

    print("=" * 78)
    print("A2(n,d): busca local com verificacao exata contra a tabela de Brouwer")
    print("=" * 78)
    print("Fonte dos bounds: https://aeb.win.tue.nl/codes/binary-1.html")
    print("(extraida em 2026-12-14; lower-upper como publicado)\n")

    targets = [(17, 6), (17, 4)]
    if len(sys.argv) > 1:
        targets = [(int(sys.argv[1]), int(sys.argv[2]))]

    results = []
    for (n, d) in targets:
        lo, hi = BROUWER[(n, d)]
        print(f"--- A2({n},{d}) : Brouwer [{lo}, {hi}] ---")
        t0 = time.time()
        words = search(n, d, restarts=8, seed=1, time_budget=180)
        dt = time.time() - t0
        v = verify_code(words, n, d)
        print(f"  busca: {dt:.1f}s  {v.status}  tamanho={v.size}  {v.reason}")
        if v.status != "VALID":
            print("  <-- codigo invalido, descartado")
            results.append({"n": n, "d": d, "size": 0, "valid": False,
                            "brouwer": [lo, hi], "seconds": round(dt, 1)})
            continue
        rel = "IGUAL ao lower bound" if v.size == lo else (
            "ACIMA do lower bound" if v.size > lo else "abaixo do lower bound")
        rec = "RECORDE (supera o lower bound publicado!)" if v.size > lo else (
            "empata" if v.size == lo else "nao alcanca")
        print(f"  {rel}; {rec}")
        results.append({"n": n, "d": d, "size": v.size, "valid": True,
                        "brouwer": [lo, hi], "seconds": round(dt, 1),
                        "min_distance": v.min_distance})
        print()

    out = Path(__file__).resolve().parent.parent / "results" / "codes.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(results, indent=2))
    print(f"resultados: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
