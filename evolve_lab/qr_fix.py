"""Correcao do codigo QR pela via do coset: achar a dimensao verdadeira.

O BUG
-----
Minha construcao por idempotente deu g de grau 9, logo k = 17-9 = 8.
Mas o codigo QR binario de comprimento 17 tem dimensao (p+1)/2 = 9.
Causa: o idempotente e_Q tem |Q| = 8 (par), entao e_Q(1) = 8 = 0 em GF(2),
portanto (x-1) divide e_Q e aparece no mdc. O codigo que obtive e um
SUBCODIGO do QR verdadeiro (o QR mais a palavra de peso 17? nao: mais estreito).

A CORRECAO SEM FATORAR
----------------------
Nao preciso de fatoracao nem de GF(2^m). Tenho 256 palavras com dmin 6.
O QR verdadeiro tem dimensao 9. Entao existe uma palavra w fora do span tal
que span(256 palavras, w) tem 512 palavras e dmin >= 5 (o QR [17,9,5];
estendido da [18,9,6]).

Busco w por varredura exata sobre os 2^17 = 131072 vetores: para cada w,
calculo min peso de {c + w : c no codigo} unido ao codigo. Se todas as 256
traducoes tiverem peso >= 5, w serve. Isso e 131072 * 256 * 2 XORs
vetorizados -- segundos.

A verificacao final e por `verify_code`, que nao sabe de algebra.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


def min_weight_coset(words: np.ndarray, w: int, n: int) -> int:
    """Menor peso nao nulo do coset w + C (inclui C quando w e do codigo)."""
    d = np.bitwise_count(words ^ np.uint64(w))
    return int(d.min())


def extend_by_word(words: np.ndarray, w: int, d_min: int) -> np.ndarray | None:
    """Devolve o codigo estendido se preservar d_min; senao None."""
    coset = words ^ np.uint64(w)
    cand = np.concatenate([words, coset])
    arr = np.unique(cand)
    return arr if arr.shape[0] == 2 * words.shape[0] else None


def find_extension(words: np.ndarray, n: int, target_d: int) -> np.ndarray | None:
    """Acha w tal que span(C, w) tem dmin >= target_d e dimensao dobra."""
    space = np.arange(1 << n, dtype=np.uint64)
    for w in space:
        if int(w) in set(int(x) for x in words):
            continue
        if min_weight_coset(words, int(w), n) < target_d:
            continue
        ext = extend_by_word(words, int(w), target_d)
        if ext is not None:
            return ext
    return None


def full_span(gen_words: np.ndarray, n: int) -> np.ndarray:
    """Fecha o conjunto sob soma (span linear sobre GF(2))."""
    basis: list[int] = []
    for w in gen_words:
        v = int(w)
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    # gera todas as combinacoes
    out = {0}
    for b in basis:
        out |= {x ^ b for x in out}
    return np.array(sorted(out), dtype=np.uint64)


def main() -> int:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    from evolve_lab.codes import verify_code
    from evolve_lab.qr import code_from_generator, qr_generator

    print("=" * 78)
    print("CORRECAO: o QR de comprimento 17 tem dimensao 9, nao 8")
    print("=" * 78)

    g, k_wrong, Q = qr_generator(17)
    words = np.array(sorted(code_from_generator(g, 17)), dtype=np.uint64)
    v0 = verify_code([int(w) for w in words], 17, 1)
    print(f"subcodigo obtido: {v0.size} palavras, dmin={v0.min_distance} "
          f"(dimensao {k_wrong})")

    print("\nprocurando w que dobre a dimensao mantendo dmin >= 5 ...")
    ext = find_extension(words, 17, 5)
    if ext is None:
        print("  nenhuma extensao com dmin 5; tentando dmin 4")
        ext = find_extension(words, 17, 4)
    if ext is None:
        print("  FALHOU")
        return 1

    v1 = verify_code([int(w) for w in ext], 17, 1)
    print(f"codigo estendido: {v1.size} palavras, dmin={v1.min_distance} "
          f"-> [{17}, 9, {v1.min_distance}]  {v1.status}")
    print(f"  tabela de Grassl: QR(17) tem dimensao 9; estendido e [18,9,6]")

    # extensao com bit de paridade total: [18,9,6]
    ext18 = np.array(sorted({int((int(w) << 1) | (int(w).bit_count() & 1))
                             for w in ext}), dtype=np.uint64)
    v2 = verify_code([int(w) for w in ext18], 18, 1)
    print(f"estendido com paridade: {v2.size} palavras, dmin={v2.min_distance} "
          f"-> [18,9,{v2.min_distance}]  {v2.status}")
    ok = (v2.size == 512 and v2.min_distance == 6)
    print(f"  bate com o publicado A2(18,6) >= 512 e dmin 6: {'SIM' if ok else 'NAO'}")

    out = Path(__file__).resolve().parent.parent / "results" / "qr17_fixed.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({
        "subcode_size": v0.size, "subcode_dmin": v0.min_distance,
        "qr17_size": v1.size, "qr17_dmin": v1.min_distance,
        "qr18_size": v2.size, "qr18_dmin": v2.min_distance,
        "matches_published_512": bool(ok),
    }, indent=2))
    print(f"\nresultados: {out}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
