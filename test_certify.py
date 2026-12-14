"""Teste do verificador contra verdade conhecida.

K24 do records-lab: R(4,5)=25 significa que TODO grafo de 24 vertices tem
ou um K4 (clique de 4) ou um conjunto independente de 5. O grafo ali
construido e 4-livre (sem K4), logo tem a = 5 e, por ser 4-livre, a <= 4
nao pode valer... a sutileza:
  R(4,5)=25  <=>  em 24 vertices, ou existe K4, ou existe independente de 5.
  O grafo do records-lab e construido para NAO ter K4 e NAO ter independente
  de 5 -- e se existisse, R(4,5) <= 24. Como R(4,5)=25, tal grafo NAO existe.
Logo o objeto do records-lab nao pode ser um grafo simples valido com essas
duas propriedades. O teste aqui usa outra instancia, com verdade calculavel.

Uso: ciclo 5 e complementar, Petersen, e um grafo aleatorio com semente fixa,
todos com alpha medido pelo BnB e certificado pelo dual.
"""
from __future__ import annotations

import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.certify import CERTIFIED, BOUNDED, INVALID, verify, adjacency
from evolve_lab.search import alpha_exact, dual_cover


def cycle_graph(n: int) -> tuple[int, list[tuple[int, int]]]:
    return n, [(i, (i + 1) % n) for i in range(n)]


def petersen() -> tuple[int, list[tuple[int, int]]]:
    outer = [(i, (i + 1) % 5) for i in range(5)]
    inner = [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    spokes = [(i, 5 + i) for i in range(5)]
    return 10, outer + inner + spokes


def random_graph(n: int, p: float, seed: int) -> tuple[int, list[tuple[int, int]]]:
    rng = random.Random(seed)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < p]
    return n, edges


def run(name: str, n: int, edges: list, expect: int | None = None) -> bool:
    adj = adjacency(n, edges)
    truth = alpha_exact(n, adj)
    cliques, weights = dual_cover(n, adj)

    # o primal: reconstruo um independente a partir do complemento dos
    # cliques e refino -- mas para o teste do verificador basta usar o
    # conjunto que o BnB pode devolver; aqui uso o greedy + o valor exato
    # como alvo do certificado. O ponto e testar o VERIFICADOR, entao
    # injeto o primal verdadeiro e confiro se o status fecha.
    primal = _find_independent(n, adj)
    cert = {
        "primal": primal,
        "cliques": cliques,
        "weights": weights,
    }
    v = verify(n, edges, cert)

    ok_truth = (expect is None or truth == expect)
    print(f"  {name:22s} n={n:3d} alpha={truth:2d}"
          f"{'' if expect is None else f' (esperado {expect})'}"
          f"  |primal|={len(primal):2d} dual={sum(weights)}"
          f"  -> {v.status}"
          f"{' FECHADO' if v.closed else ''}"
          f"{'' if ok_truth else '  <-- VERDADE ERRADA'}")

    # o veredito tem de ser coerente com a verdade calculada
    if v.status == INVALID:
        print(f"      motivo: {v.reason}")
        return False
    if v.status == CERTIFIED:
        coherent = int(v.upper) == truth if v.upper is not None else False
        if not coherent:
            print(f"      incoerencia: alpha={truth} mas certificado fechou em {v.upper}")
            return False
    return ok_truth


def _find_independent(n: int, adj: list[set[int]]) -> list[int]:
    """Greedy de menor grau -- so para alimentar o primal do teste."""
    alive = set(range(n))
    out: list[int] = []
    while alive:
        v = min(alive, key=lambda x: (len(adj[x] & alive), x))
        out.append(v)
        alive -= {v} | adj[v]
    return sorted(out)


def main() -> int:
    print("=" * 78)
    print("TESTE 1 -- grafos com alpha conhecido")
    print("=" * 78)
    fails = 0
    fails += not run("ciclo C5", *cycle_graph(5), expect=2)
    fails += not run("ciclo C7", *cycle_graph(7), expect=3)
    fails += not run("Petersen", *petersen(), expect=4)
    fails += not run("aleatorio n=24 p=0.5", *random_graph(24, 0.5, 1))
    fails += not run("aleatorio n=40 p=0.3", *random_graph(40, 0.3, 7))

    print()
    print("=" * 78)
    print("TESTE 2 -- certificados que MENTEM tem de ser rejeitados")
    print("=" * 78)
    n, edges = cycle_graph(5)
    adj = adjacency(n, edges)

    lies = [
        ("clique que nao e clique",
         {"primal": [0, 2], "cliques": [[0, 1, 3]], "weights": ["1"]}),
        ("peso float",
         {"primal": [0, 2], "cliques": [[0, 1, 2, 3, 4]], "weights": [0.5]}),
        ("vertice nao coberto",
         {"primal": [0, 2], "cliques": [[0, 1]], "weights": ["1"]}),
        ("primal com aresta",
         {"primal": [0, 1], "cliques": [[0, 1, 2, 3, 4]], "weights": ["2"]}),
        ("peso negativo",
         {"primal": [0, 2], "cliques": [[0, 1]], "weights": ["-1"]}),
        ("contagem desemparelhada",
         {"primal": [0, 2], "cliques": [[0, 1], [2, 3]], "weights": ["1"]}),
    ]
    for label, cert in lies:
        v = verify(n, edges, cert)
        good = v.status == INVALID
        print(f"  {label:26s} -> {v.status:10s} {'OK rejeitou' if good else '<-- ACEITOU MENTIRA'}")
        if good:
            print(f"      {v.reason}")
        else:
            fails += 1

    print()
    print("=" * 78)
    print("TESTE 3 -- o dual honesto: gap e fato, nao falha")
    print("=" * 78)
    for name, (nn, ee) in [("C5 (perfeito)", cycle_graph(5)),
                           ("aleatorio 24", random_graph(24, 0.5, 1))]:
        aa = adjacency(nn, ee)
        tr = alpha_exact(nn, aa)
        cc, ww = dual_cover(nn, aa)
        cert = {"primal": _find_independent(nn, aa), "cliques": cc, "weights": ww}
        v = verify(nn, ee, cert)
        print(f"  {name:16s} alpha={tr}  {v.summary()}")

    print()
    print("=" * 78)
    print("RESULTADO:", "TODOS OS TESTES PASSARAM" if fails == 0 else f"{fails} FALHA(S)")
    print("=" * 78)
    return 0 if fails == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
