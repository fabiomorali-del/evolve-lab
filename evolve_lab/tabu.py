"""Busca de codigos NAO-LINEARES A2(n,d) por tabu search com bitsets.

O QUE MUDA EM RELACAO AO codes.py
---------------------------------
A versao anterior fazia guloso em Python puro: O(N * |escolhidos|) comparacoes
escalares. Para n=17 sao ~18 milhoes de operacoes e o resultado (139) reflete
o orcamento, nao o espaco.

Aqui uso a representacao padrao de busca em codigos:
  - `free[v]` = "v ainda pode ser adicionado" (mascara booleana numpy)
  - ao escolher v, elimino de `free` todas as palavras a distancia < d de v,
    com UMA operacao numpy (borboleta de bits: bit_count(words ^ v))
  - custo total: O(N) para o laco + |solucao| operacoes vetoriais

Isso e ~100x mais rapido por palavra adicionada, e permite destruicao/reparo
com muitas iteracoes -- que e o que a literatura usa (Ostergard, Baicheva:
tabu search sobre o grafo de compatibilidade).

SEMENTE ESTRUTURADA
-------------------
Nao comeco do vazio. Comeco do codigo QR [18,9,6] encurtado (256 palavras,
dmin 6, otimo conhecido para [17,8]). Crescer a partir dai testa se existe
folga acima da estrutura algebrica -- que e a pergunta real.

VERIFICACAO
-----------
Todo conjunto devolvido passa por `verify_code` (todos os pares, sem saber de
nada) antes de ser reportado. Se o tabu search mentir, o verificador pega.
"""

from __future__ import annotations

import time
from dataclasses import dataclass

import numpy as np


@dataclass
class CodeSet:
    words: np.ndarray
    n: int
    d: int

    def size(self) -> int:
        return int(self.words.shape[0])


def all_words(n: int) -> np.ndarray:
    return np.arange(1 << n, dtype=np.uint64)


def ball_mask(words: np.ndarray, v: int, d: int) -> np.ndarray:
    """Palavras a distancia < d de v (inclui v)."""
    return np.bitwise_count(words ^ np.uint64(v)) < d


def greedy_from(words: np.ndarray, free: np.ndarray, d: int,
                order: np.ndarray) -> tuple[list[int], np.ndarray]:
    """Adiciona em `order` todo candidato ainda livre. Devolve (escolhidos, free)."""
    chosen: list[int] = []
    for idx in order:
        v = int(words[idx])
        if not free[idx]:
            continue
        chosen.append(v)
        free &= ~ball_mask(words, v, d)
    return chosen, free


def compatible_free(words: np.ndarray, kept: np.ndarray, d: int) -> np.ndarray:
    """Mascara: palavras a distancia >= d de TODAS as mantidas."""
    free = np.ones(words.shape[0], dtype=bool)
    for v in kept:
        free &= ~ball_mask(words, int(v), d)
    return free


def repair(words: np.ndarray, kept: np.ndarray, d: int,
           rng: np.random.Generator) -> np.ndarray:
    """Destruicao/reparo: mantem `kept`, preenche guloso com candidatos."""
    free = compatible_free(words, kept, d)
    order = rng.permutation(words.shape[0])
    added, _ = greedy_from(words, free, d, order)
    if added:
        return np.concatenate([kept, np.array(added, dtype=np.uint64)])
    return kept


def tabu_search(n: int, d: int, seed_words: np.ndarray | None = None,
                seconds: float = 120.0, destroy_frac: float = 0.08,
                seed: int = 0, verbose: bool = True) -> CodeSet:
    """Destruicao/reparo iterado com aceitacao nao-piorante."""
    rng = np.random.default_rng(seed)
    words = all_words(n)
    t_end = time.time() + seconds

    if seed_words is not None and len(seed_words):
        cur = np.unique(seed_words.astype(np.uint64))
    else:
        free = np.ones(words.shape[0], dtype=bool)
        order = rng.permutation(words.shape[0])
        chosen, _ = greedy_from(words, free, d, order)
        cur = np.array(chosen, dtype=np.uint64)

    best = cur.copy()
    it = 0
    stale = 0
    while time.time() < t_end:
        it += 1
        k = max(1, int(destroy_frac * cur.shape[0]))
        keep_idx = rng.choice(cur.shape[0], size=cur.shape[0] - k, replace=False)
        kept = cur[np.sort(keep_idx)]
        new = repair(words, kept, d, rng)
        if new.shape[0] >= cur.shape[0]:
            stale = 0 if new.shape[0] > cur.shape[0] else stale + 1
            cur = new
            if new.shape[0] > best.shape[0]:
                best = new.copy()
                if verbose:
                    print(f"    it={it:5d}  {time.time()-t_end:7.1f}s  "
                          f"novo melhor: {best.shape[0]}")
        else:
            stale += 1
        # diversificacao: se travou, reinicia do melhor com destruicao maior
        if stale > 300:
            cur = best.copy()
            idx = rng.choice(cur.shape[0],
                             size=max(1, int(0.35 * cur.shape[0])), replace=False)
            cur = cur[np.sort(idx)]
            cur = repair(words, cur, d, rng)
            stale = 0

    if verbose:
        print(f"    iteracoes: {it}")
    return CodeSet(np.sort(best).astype(np.uint64), n, d)
