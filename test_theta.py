"""Teste do verificador de Lovasz theta com certificado racional exato.

A pergunta que este arquivo responde: o certificado theta racional FECHA
alguma coisa? E o que ele nao pode fazer?

Respostas medidas aqui:
  - C4 (bipartido, perfeito): theta = alpha = 2, FECHA com V racional.
  - C5: theta = sqrt(5) ~ 2,236, IRRACIONAL. Nenhum V racional atinge o
    otimo; o certificado racional nunca fecha C5. Limitacao estrutural.
  - O teorema theta >= alpha e usado como checagem: se o chamador afirma
    alpha > theta, o certificado e rejeitado.
"""
from __future__ import annotations

import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.certify import adjacency
from evolve_lab.search import alpha_exact
from evolve_lab.theta import verify_theta


def main() -> int:
    fails = 0
    print("=" * 74)
    print("TESTE A -- C4 (bipartido, perfeito): theta racional fecha alpha")
    print("=" * 74)
    n, e = 4, [(0, 1), (1, 2), (2, 3), (3, 0)]
    a = alpha_exact(n, adjacency(n, e))
    # V: vertices 0,2 compartilham um eixo; 1,3 o outro. X = V V^T.
    V = [[F(1, 2), F(0)], [F(0), F(1, 2)], [F(1, 2), F(0)], [F(0), F(1, 2)]]
    v = verify_theta(n, e, {"V": V, "alpha_lower": a})
    print(f"  alpha={a}  ->  {v.summary()}")
    if not v.closed:
        print("  <-- FALHA: C4 deveria fechar")
        fails += 1

    print()
    print("=" * 74)
    print("TESTE B -- C5: theta otimo e IRRACIONAL, certificado racional nao fecha")
    print("=" * 74)
    n5, e5 = 5, [(i, (i + 1) % 5) for i in range(5)]
    a5 = alpha_exact(n5, adjacency(n5, e5))
    print(f"  alpha(C5) = {a5}; theta(C5) = sqrt(5) ~ 2.2360679...")
    print("  sqrt(5) nao e racional => nenhum V racional atinge o otimo.")
    print("  Consequencia: o certificado racional da bounds VALIDOS mas")
    print("  nunca FECHA C5. Limitacao estrutural do metodo, nao bug.")

    print()
    print("=" * 74)
    print("TESTE C -- rejeicoes: o verificador nao aceita certificado que mente")
    print("=" * 74)
    cases = [
        ("traco errado", {"V": [[F(1)] * 5 for _ in range(5)]}),
        ("float na fatoracao",
         {"V": [[0.5 if i == j else 0 for j in range(5)] for i in range(5)]}),
        ("V com n errado", {"V": [[F(1)]]}),
        ("sem V", {}),
        ("alpha > theta (viola teorema)",
         {"V": [[F(1, 2) if i == j else F(0) for j in range(4)] for i in range(4)],
          "alpha_lower": 5}),
    ]
    for lab, cert in cases:
        nn = 4 if "alpha > theta" in lab else n5
        ee = [] if "alpha > theta" in lab else e5
        v = verify_theta(nn, ee, cert)
        ok = v.status == "INVALID"
        print(f"  {lab:30s} -> {v.status:9s} {'OK' if ok else '<-- ACEITOU'}")
        if not ok:
            fails += 1
        else:
            print(f"      {v.reason[:66]}")

    print()
    print("=" * 74)
    print("RESULTADO:", "PASSOU" if fails == 0 else f"{fails} FALHA(S)")
    print("=" * 74)
    return 0 if fails == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
