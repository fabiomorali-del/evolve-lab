"""Teto de Delsarte (LP) para A2(n,d) -- o teto do verificador, barato e exato.

POR QUE ESTE ARQUIVO EXISTE
---------------------------
O skill (regra 11b) exige medir o teto do certificado ANTES de otimizar o
buscador. Para A2(n,d) o teto classico e o LP de Delsarte: se A_i = numero de
palavras de peso i no codigo, entao

    sum_i A_i = M                      (tamanho)
    A_i >= 0 para i < d, A_0 = 1
    sum_i A_i * K_k(i) >= 0  para k=1..n    (Krawtchouk; positividade)

e o maximo de M e um upper bound RACIONAL para A2(n,d). E um LP em n+1
variaveis com n+1 restricoes -- instantaneo. Nada aqui e heuristico.

Krawtchouk: K_k(i) = sum_j (-1)^j C(i,j) C(n-i,k-j).
"""

from __future__ import annotations

import json
import sys
from math import comb
from pathlib import Path

import numpy as np
from scipy.optimize import linprog


def krawtchouk(n: int, k: int, i: int) -> int:
    s = 0
    for j in range(max(0, k - (n - i)), min(k, i) + 1):
        s += (-1) ** j * comb(i, j) * comb(n - i, k - j)
    return s


def delsarte_bound(n: int, d: int) -> dict:
    """Maximiza sum A_i sujeito a LP de Delsarte. Devolve bound e solucao."""
    # variaveis A_0..A_n ; A_0 = 1 vem do bound, NAO de equacao
    # (o bug anterior forcava sum A_i = 1 e devolvia bound 1 -- impossivel,
    #  contradizia o lower bound conhecido; o LP se auto-denunciou por isso)
    c = -np.ones(n + 1)              # maximizar soma = minimizar -soma
    A_ub, b_ub = [], []
    for k in range(1, n + 1):
        row = np.array([krawtchouk(n, k, i) for i in range(n + 1)], dtype=float)
        A_ub.append(-row)           # -sum A_i K_k(i) <= 0
        b_ub.append(0.0)
    bounds = []
    for i in range(n + 1):
        if i == 0:
            bounds.append((1.0, 1.0))
        elif i < d:
            bounds.append((0.0, 0.0))   # nenhuma palavra com peso < d
        else:
            bounds.append((0.0, None))
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=bounds, method="highs")
    out = {"n": n, "d": d, "status": res.status, "message": res.message}
    if res.status == 0:
        out["bound"] = float(-res.fun)
        out["A"] = [round(float(x), 6) for x in res.x]
        out["integral_ceil"] = int(np.ceil(-res.fun - 1e-6))
    return out


def main() -> int:
    print("=" * 70)
    print("Teto de Delsarte (LP) -- upper bound racional para A2(n,d)")
    print("=" * 70)
    alvos = [(17, 6, 260, 340), (18, 6, 512, 673), (16, 6, 256, 256),
             (17, 4, 3072, 3276), (17, 8, 36, 36)]
    res = []
    for n, d, lo, hi in alvos:
        r = delsarte_bound(n, d)
        res.append(r)
        if r["status"] == 0:
            b = r["bound"]
            marca = ""
            if b < lo:
                marca = "  <-- CONTRADIZ o lower bound conhecido!"
            elif b < hi:
                marca = "  <-- MELHORA o upper bound publicado!"
            print(f"\nA2({n},{d}):   publicado [{lo}, {hi}]")
            print(f"  Delsarte LP = {b:.4f}  (ceil {r['integral_ceil']}){marca}")
            print(f"  A_i = {[a for a in r['A'] if a > 1e-9]}")
        else:
            print(f"\nA2({n},{d}): LP falhou: {r['message']}")
    out = Path(__file__).resolve().parent / "results" / "delsarte.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(res, indent=1))
    print(f"\nresultados: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
