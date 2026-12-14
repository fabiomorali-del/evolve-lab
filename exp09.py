"""Controle: construir A2(16,6) = 256 por algebra, nao por busca nem memoria.

POR QUE ESTE ARQUIVO EXISTE
---------------------------
Medi lexicode(16,6) = 128 palavras. A tabela de Brouwer diz 256 (extraida ao
vivo de aeb.win.tue.nl/codes/binary-1.html, coluna d=6: `16 2048 256 32 4 2 2 2`).

Razao gerador/otimo = 128/256 = 0.5. Pela regra 15a: se o gerador nao alcanca o
otimo conhecido numa dimensao onde ele E alcancavel, qualquer fracasso em n=17
diagnostica o GERADOR, nao o alvo. Entao fechar n=16 vem antes de n=17.

256 = 2^8 palavras de comprimento 16 com dmin 6 e o codigo de Preparata /
Nordstrom-Robinson -- NAO-LINEAR. Nenhuma construcao linear chega la sem violar
Griesmer (soma ceil(6/2^i) = 16 exige [16,8,6]; o fato de o otimo ser nao-linear
e o ponto).

CONSTRUCAO TESTADA (familia de traco sobre GF(2^4))
--------------------------------------------------
Para cada (a,b) em GF(16)^2, a palavra de comprimento 16 e

    w_{a,b}(x) = Tr( a*x + b*phi(x) )     para x = 0..15

com phi uma potencia/forma. Sao 256 palavras (2^8) por construcao. O dmin e
MEDIDO, nao suposto: testo phi = x^2, x^3, x^4, x^5, x^6, x^7, x^9 e reporto.
O verificador `verify_code` arbitra cada candidato.

Se alguma phi der 256 palavras com dmin 6, o controle de n=16 esta fechado por
construcao verificada, e ai a fatia por coordenada em n=17 tem sentido.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.codes import verify_code

# ---------------------------------------------------------------- GF(2^4)
# polinomio x^4 + x + 1 (primitivo). Elementos = inteiros 0..15 como bits.


def gmul(a: int, b: int) -> int:
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a & 0x10:
            a ^= 0x11
    return r & 0xF


def gpow(a: int, e: int) -> int:
    r = 1
    while e:
        if e & 1:
            r = gmul(r, a)
        a = gmul(a, a)
        e >>= 1
    return r


def trace(a: int) -> int:
    """Tr(a) = a + a^2 + a^4 + a^8 em GF(16), valor em {0,1}."""
    s, x = 0, a
    for _ in range(4):
        s ^= x
        x = gmul(x, x)
    return s & 1


def words_for_phi(phi, label: str, n: int = 16, d: int = 6):
    words = []
    for a in range(16):
        for b in range(16):
            w = 0
            for x in range(16):
                bit = trace(gmul(a, x) ^ gmul(b, phi(x)))
                if bit:
                    w |= 1 << x
            words.append(w)
    uniq = sorted(set(words))
    v = verify_code(uniq, n, d)
    print(f"  phi={label:8s}  palavras={len(uniq):3d}  dmin={v.min_distance}  {v.status}")
    return uniq, v


def main() -> int:
    print("=" * 74)
    print("CONTROLE n=16, d=6: tabela exige 256 palavras (medido na fonte)")
    print("=" * 74)
    pows = [2, 3, 4, 5, 6, 7, 9, 11, 13]
    best = None
    for e in pows:
        phi = (lambda e: (lambda x: gpow(x, e)))(e)
        uniq, v = words_for_phi(phi, f"x^{e}")
        if v.status == "VALID" and (best is None or len(uniq) > len(best[0])):
            best = (uniq, v, f"x^{e}")

    print()
    if best is None:
        print("NENHUMA phi da familia deu dmin >= 6.")
        print("-> familia errada; o controle de n=16 NAO esta fechado.")
        return 1

    words, v, label = best
    print(f"melhor: phi={label}, {len(words)} palavras, dmin={v.min_distance}")
    print(f"tabela A2(16,6) = 256  ->  razao = {len(words)/256:.4f}")
    if len(words) == 256 and v.min_distance == 6:
        print("\nCONTROLE FECHADO: 256 palavras com dmin 6, verificado.")
        out = Path(__file__).resolve().parent / "results" / "nr16.json"
        out.parent.mkdir(exist_ok=True)
        out.write_text(__import__("json").dumps(
            {"label": label, "size": len(words), "dmin": v.min_distance,
             "words": words}, indent=1))
        print(f"palavras salvas em {out}")
        return 0
    print(f"\nnao fecha: {len(words)} != 256 (ou dmin != 6). Reportar como limite do gerador.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
