"""Codigo de residuos quadraticos (QR) sobre GF(2) -- versao correta.

METODO DIRETO (sem fatorar x^p+1)
---------------------------------
O gerador g(x) do codigo QR de comprimento p e o polinomio de menor grau
tal que g(alpha^r) = 0 para todo r em Q (os residuos quadraticos mod p),
onde alpha e raiz primitiva p-esima da unidade.

Nao preciso construir GF(2^m) nem fatorar nada. Uso o fato classico:

  g(x) = mdc( x^p - 1 , prod_{r in Q} (x - alpha^r) )

e, sobre GF(2), o polinomio prod_{r in Q}(x - alpha^r) tem coeficientes em
GF(2) e pode ser obtido como mdc dos "polinomios de idempotente":

  e_Q(x) = sum_{r in Q} x^r

A identidade util: os idempotentes de x^p-1 sao e_Q e e_N (N = nao-residuos),
e vale  e_Q(x) * e_Q(x) = e_Q(x)  (mod x^p - 1), porque Q e um grupo.

Entao g = mdc(x^p - 1, e_Q(x)) sobre GF(2). Isso e exato e barato.
"""

from __future__ import annotations

import json
from pathlib import Path


def poly_deg(a: int) -> int:
    return a.bit_length() - 1


def poly_mod(a: int, m: int) -> int:
    dm = poly_deg(m)
    while a and poly_deg(a) >= dm:
        a ^= m << (poly_deg(a) - dm)
    return a


def poly_mul(a: int, b: int) -> int:
    r = 0
    i = 0
    while b:
        if b & 1:
            r ^= a << i
        b >>= 1
        i += 1
    return r


def poly_gcd(a: int, b: int) -> int:
    while b:
        a, b = b, poly_mod(a, b)
    return a


def poly_mulmod(a: int, b: int, m: int) -> int:
    dm = poly_deg(m)
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        if a.bit_length() and poly_deg(a) >= dm:
            a = poly_mod(a, m)
        b >>= 1
    return poly_mod(r, m)


def qr_generator(p: int) -> tuple[int, int, set[int]]:
    """Gerador do codigo QR de comprimento p. Devolve (g, dimensao, Q)."""
    Q = {r for r in range(1, p) if pow(r, (p - 1) // 2, p) == 1}
    # x^p - 1 sobre GF(2)
    xn1 = (1 << p) | 1
    # idempotente e_Q = sum_{r in Q} x^r
    eQ = 0
    for r in Q:
        eQ |= 1 << r
    g = poly_gcd(xn1, eQ)
    k = p - poly_deg(g)
    return g, k, Q


def code_from_generator(g: int, p: int) -> list[int]:
    """Todas as palavras = multiplos de g com grau < p."""
    k = p - poly_deg(g)
    words = set()
    for m in range(1 << k):
        w = 0
        for i in range(k):
            if (m >> i) & 1:
                w ^= g << i
        words.add(w)
    return sorted(words)


def extended(words: list[int], n: int) -> list[int]:
    """Estende com bit de paridade total. dmin vai de d para d+1 (se d impar)."""
    return sorted({((w << 1) | (w.bit_count() & 1)) for w in words})


def shortened(words: list[int], n: int) -> list[int]:
    """Encurta em uma coordenada: mantem ultimo bit 0 e remove esse bit."""
    return sorted({w >> 1 for w in words if (w & 1) == 0})


def main() -> int:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    from evolve_lab.codes import verify_code

    print("=" * 78)
    print("Codigo QR binario p=17 pelo metodo do idempotente")
    print("=" * 78)

    g, k, Q = qr_generator(17)
    print(f"Q (residuos quadraticos mod 17) = {sorted(Q)}  |Q|={len(Q)}")
    print(f"grau(g) = {poly_deg(g)}  ->  dimensao k = 17 - {poly_deg(g)} = {k}")
    print(f"g(x) = {bin(g)}  (bits = coeficientes)")

    words = code_from_generator(g, 17)
    print(f"\npalavras: {len(words)} (esperado 2^{k} = {2**k})")
    v17 = verify_code(words, 17, 1)
    print(f"codigo [17,{k},{v17.min_distance}]: {v17.status} dmin={v17.min_distance}")

    ext = extended(words, 18)
    v18 = verify_code(ext, 18, 1)
    print(f"estendido [{len(ext).bit_length()-1+0 and 18},{k},{v18.min_distance}]"
          f": {v18.status} dmin={v18.min_distance} tamanho={len(ext)}")

    sh = shortened(ext, 17)
    vsh = verify_code(sh, 17, 1) if sh else None
    if vsh:
        print(f"encurtado [17,{ (len(sh)).bit_length()-1 },"
              f"{vsh.min_distance}]: {vsh.status} dmin={vsh.min_distance} tamanho={len(sh)}")
        alvo = len(sh)
        dshort = vsh.min_distance
    else:
        alvo, dshort = 0, 0

    print()
    print("=" * 78)
    print("O COMPARATIVO QUE IMPORTA")
    print("=" * 78)
    print(f"  minha busca (guloso + hill-climbing): [17, 8, 5]   com 256 palavras")
    print(f"  construcao QR (1970):                [17, 8, {dshort}]   com {alvo} palavras")
    print(f"  tabela de Grassl:                    LB=6, UB=6  (otimo, provado)")

    out = Path(__file__).resolve().parent.parent / "results" / "qr17.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({
        "p": 17, "Q": sorted(Q), "deg_g": poly_deg(g), "k": k,
        "size_17": len(words), "dmin_17": v17.min_distance,
        "size_18": len(ext), "dmin_18": v18.min_distance,
        "short_size": len(sh), "short_dmin": dshort,
        "my_search_dmin": 5, "table_bounds": [6, 6],
    }, indent=2))
    print(f"\nresultados: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
