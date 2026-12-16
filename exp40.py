"""EXP40: reproduz a construcao de 260 palavras (Secao 8, Tabelas 3/4) e
          testa a pergunta que o paper deixa aberta: quantas palavras ainda
          cabem ao lado do codigo de 260?

FONTES (todas do PDF, verificadas por meu parsing):
  - Secao 8.1: coordenadas (x,y) em F4^2, label = x + 4y;
               N = translate geometrico do NR (256 palavras, dmin 6)
               h = {(x,y): y em {0,1}}  ("encoding 255")
               D = {0, J, h, J+h},  J = conjunto completo
  - Secao 8.2: E = {L + d : L em L, d em D}, |E| = 72
  - Secao 8.3: tau(x,y) = (x+1,y)  (XOR 1 no label);  g(w) = tau(w) + h
               B_L = L uniao {p_L};  O = B uniao (B+J) uniao (tau(B)+h)
                                         uniao (tau(B)+h+J)
               C = (N \\ E) uniao O uniao D
  - Secao 8.4: Tabela 3 da os coeficientes (c,u,v,q) para p(b) =
               c XOR b0*u XOR b1*v XOR b0*b1*q,  b = b0 + omega*b1
               Familias: y=b / x=b / y=x+b / y=omega x+b / y=omega^2 x+b
  - Secao 8.5: enumerador de pesos do C:
               1 + 20z^5 + 48z^6 + 16z^7 + 90z^8 + 16z^9 + 48z^10 + 20z^11 + z^16

O QUE EU ACRESCENTO (exp41 acopla depois): o paper diz "Nao ha afirmacao de
otimalidade global" e lista como questao aberta se outros buracos melhoram.
O passo mais direto: MONTAR o C de 260 e perguntar quantas palavras PARES
distam >= 5 de TODAS as 260. Se existir uma, A(16,5) >= 261, superando o
recorde publicado.

VERIFICACAO: tudo por forca bruta, diagonal zerada posicionalmente.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict

N16 = 16
Q = 1 << N16
ALLW = np.arange(Q, dtype=np.uint32)
FULL = 0xFFFF


# ---------- aritmetica de F4 (encodings: 0=0, 1=1, 2=omega, 3=omega^2) ------

def fmul(a: int, b: int) -> int:
    if a == 0 or b == 0:
        return 0
    if a == 1:
        return b
    if b == 1:
        return a
    return {(2, 2): 3, (2, 3): 1, (3, 2): 1, (3, 3): 2}[(a, b)]


def label(x: int, y: int) -> int:
    return x + 4 * y


def xy(lab: int) -> tuple[int, int]:
    return lab & 3, lab >> 2


# ---------- os 20 pontos das retas de AG(2,4) -------------------------------

def linhas() -> list[set[int]]:
    L = []
    for b in range(4):  # y = b
        L.append({label(x, b) for x in range(4)})
    for b in range(4):  # x = b
        L.append({label(b, y) for y in range(4)})
    for m in (1, 2, 3):  # y = m x + b
        for b in range(4):
            L.append({label(x, fmul(m, x) ^ b) for x in range(4)})
    return L


# ---------- construcao de N (Secao 8.1) --------------------------------------

def funcoes_afins() -> list[int]:
    """Suportes de funcoes booleanas afins em 4 bits: f(z) = a.z ^ c.
    Devolve os 32 suportes como mascaras de 16 bits (z in 0..15 = ponto)."""
    out = []
    for a in range(16):
        for c in (0, 1):
            mask = 0
            for z in range(16):
                if bin(a & z).count("1") % 2 ^ c:
                    mask |= 1 << z
            out.append(mask)
    return out


def constroi_N():
    L = linhas()
    Lset = {sum(1 << p for p in ln) for ln in L}
    # todas as palavras de peso 8 = L + A, A suporte afim, distintas
    w8 = set()
    for ln in L:
        lm = sum(1 << p for p in ln)
        for a in funcoes_afins():
            x = lm ^ a
            if bin(x).count("1") == 8:
                w8.add(x)
    # 48 seis-subconjuntos que encontram toda reta em no maximo 2 pontos
    from itertools import combinations
    seis = []
    Lm = sorted(Lset)
    for comb in combinations(range(16), 6):
        m = sum(1 << p for p in comb)
        if all(bin(m & ln).count("1") <= 2 for ln in Lm):
            seis.append(m)
    w6 = seis[:48]
    N = set()
    N |= Lset
    N |= {x ^ FULL for x in Lset}
    N |= set(w6)
    N |= {x ^ FULL for x in w6}
    N |= w8
    return N, L


# ---------- Tabela 3 --------------------------------------------------------

TAB3 = {
    "y=b": (15, 1, 8, 0),
    "x=b": (14, 12, 6, 0),
    "y=x+b": (11, 2, 15, 1),
    "y=wx+b": (15, 9, 4, 1),
    "y=w2x+b": (2, 8, 11, 14),
}


def p_do_b(b: int, coef) -> int:
    c, u, v, q = coef
    b0, b1 = b & 1, (b >> 1) & 1
    return c ^ (u if b0 else 0) ^ (v if b1 else 0) ^ (q if (b0 and b1) else 0)


def tau_word(w: int) -> int:
    """tau(x,y)=(x+1,y): XOR 1 nos labels pares."""
    out = 0
    for p in range(16):
        if (w >> p) & 1:
            out |= 1 << (p ^ 1)
    return out


def constroi_B():
    """B_L = L uniao {p_L} para as 20 retas, usando Tabela 3."""
    L = linhas()
    # ordem: 4 y=b, 4 x=b, 4 y=x+b, 4 y=wx+b, 4 y=w2x+b  (igual a linhas())
    nomes = (["y=b"] * 4 + ["x=b"] * 4 + ["y=x+b"] * 4 +
             ["y=wx+b"] * 4 + ["y=w2x+b"] * 4)
    B = []
    for i, ln in enumerate(L):
        coef = TAB3[nomes[i]]
        b = i % 4
        p = p_do_b(b, coef)
        assert p not in ln, f"p_L dentro da reta {i}"
        B.append((frozenset(ln), p, nomes[i], b))
    return B


def words_from_sets(sets) -> list[int]:
    return [sum(1 << p for p in s) for s in sets]


def dmin_de(words) -> int:
    words = sorted(set(int(x) for x in words))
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


def enumerador(words) -> dict[int, int]:
    A = np.array(sorted(words), dtype=np.uint32)
    out = {}
    for w in A:
        k = int(np.bitwise_count(w))
        out[k] = out.get(k, 0) + 1
    return dict(sorted(out.items()))


def main() -> int:
    print("=" * 76)
    print("EXP40 -- reproduzir o (16,260,5) de Grauman a partir da Tabela 3")
    print("=" * 76)

    N, L = constroi_N()
    print(f"\nN: |N|={len(N)}  dmin={dmin_de(N)}")
    print(f"  enumerador: {enumerador(N)}")
    esperado_N = {0: 0, 4: 20, 6: 48, 8: 120, 10: 48, 12: 20}
    en = enumerador(N)
    print(f"  esperado  : {esperado_N}")
    ok_N = (len(N) == 256 and dmin_de(N) == 6
            and all(en.get(k, 0) == v for k, v in esperado_N.items() if k > 0))

    h = sum(1 << p for p in range(16) if (p >> 2) in (0, 1))
    print(f"\nh = {h} (esperado 255)")
    D = {0, FULL, h, FULL ^ h}
    print(f"D = {sorted(D)}  dmin(D)={dmin_de(D)}")

    # E = {L + d : L em L, d em D}
    E = set()
    for ln in L:
        m = sum(1 << p for p in ln)
        for d in D:
            E.add(m ^ d)
    print(f"|E| = {len(E)}   (esperado 72)")

    # B_L = L uniao {p_L}; B = {B_L}
    B = constroi_B()
    B5 = [frozenset(set(ln) | {p}) for (ln, p, _, _) in B]
    print(f"|B| = {len(B5)} (esperado 20 cinco-conjuntos)")

    # O = B uniao (B+J) uniao (tau(B)+h) uniao (tau(B)+h+J)
    O = set()
    for w in words_from_sets(B5):
        O.add(w)
        O.add(w ^ FULL)
        tw = tau_word(w)
        O.add(tw ^ h)
        O.add(tw ^ h ^ FULL)
    print(f"|O| = {len(O)}   (esperado 72)")

    C = (set(N) - E) | O | D
    print(f"\n|C| = {len(C)}   (esperado 260)  dmin={dmin_de(C)}")
    ec = enumerador(C)
    esperado_C = {5: 20, 6: 48, 7: 16, 8: 90, 9: 16, 10: 48, 11: 20, 16: 1}
    print(f"  enumerador de C: {ec}")
    print(f"  esperado       : {esperado_C}")
    ok_C = (len(C) == 260 and dmin_de(C) == 5
            and all(ec.get(k, 0) == v for k, v in esperado_C.items()))

    # --- pergunta aberta: quantas palavras cabem ao lado de C? -------------
    print("\n--- PERGUNTA ABERTA: palavras a distancia >= 5 de TODAS as 260 ---")
    dv = np.full(Q, 99, dtype=np.int8)
    A = np.array(sorted(C), dtype=np.uint32)
    for s in range(0, A.size, 128):
        ch = A[s:s + 128]
        dv = np.minimum(dv, np.bitwise_count(ALLW[None, :] ^ ch[:, None]).min(axis=0))
    Cset = set(C)
    cand = [int(w) for w in np.nonzero(dv >= 5)[0] if int(w) not in Cset]
    print(f"  total de candidatos (qualquer peso): {len(cand)}")
    cand_par = [w for w in cand if int(np.bitwise_count(np.uint32(w))) % 2 == 0]
    print(f"  destes, PARES: {len(cand_par)}")
    print(f"  (o paper afirma que C e complement-closed e de 260; achar"
          f" qualquer candidato da >= 261)")

    v = verdict({
        "N tem 256 palavras e dmin 6 (NR)": ok_N,
        "|E| = 72 switches forcados": len(E) == 72,
        "|O| = 72 palavras resultantes": len(O) == 72,
        "|C| = 260 e dmin 5": ok_C,
        "C fecha exatamente o enumerador do paper": ok_C and len(ec) >= 7,
        "existe palavra a distancia >= 5 de C (daria >= 261)": len(cand) > 0,
    }, {"|N|": len(N), "|E|": len(E), "|O|": len(O), "|C|": len(C),
        "dmin_C": dmin_de(C), "candidatos_adjacentes": len(cand),
        "candidatos_pares": len(cand_par)})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "grauman260.json"
    payload = {"|N|": len(N), "|E|": len(E), "|O|": len(O), "|C|": len(C),
               "dmin": dmin_de(C), "enumerador": {str(k): v_ for k, v_ in ec.items()},
               "candidatos": len(cand), "candidatos_pares": len(cand_par),
               "ok": bool(v.ok)}
    out.write_text(json.dumps(payload, indent=1))
    print(f"resultados: {out}")
    if cand:
        cp = Path(__file__).resolve().parent / "results" / "C260_cands.json"
        cp.write_text(json.dumps({"C": sorted(C), "cands": cand}))
        print(f"candidatos salvos em: {cp}")
    return 0 if ok_C else 2


if __name__ == "__main__":
    raise SystemExit(main())
