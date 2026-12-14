"""Verificador exato de certificados para o numero de independencia.

REGRA CENTRAL DESTE MODULO
--------------------------
O verificador nao confia em NADA que o gerador diz. Ele recebe apenas
(n, arestas) e o certificado, e re-deriva tudo a partir da matriz de
adjacencia. Isso e a defesa contra o carimbo vazio descrito nas regras
de codigo: um "OK" produzido pelo mesmo parser que engoliu o erro nao
prova nada.

ARITMETICA
----------
fractions.Fraction. Zero float. Um peso escrito 0.1 em float e
3602879701896397/36028797018963968, e um bound que parece 2.5 pode nao
fechar. Quem propoe o certificado escreve "1/2" e o verificador usa o
racional exato. Float e REJEITADO com erro explicito.

O CERTIFICADO
-------------
Para provar alpha(G) = k sao necessarios DOIS lados:

  primal: um conjunto independente S com |S| = k   ->  alpha >= k
  dual:   pesos racionais w_C >= 0 em cliques C,
          com sum_{C contem v} w_C >= 1 para TODO vertice v
                                                    ->  alpha <= sum w_C

A desigualdade dual vale porque qualquer conjunto independente tem no
maximo um vertice por clique: |S| = sum_C w_C |S inter C| <= sum_C w_C.

Se |S| = sum w_C o problema esta FECHADO. Se nao, o certificado e um par
de bounds honesto e o gap e um fato sobre a estrutura do grafo, nao um
defeito do metodo.

CUSTO
-----
O(V + E + sum |C|^2). Barato, deterministico, completo -- nao amostra
nada. Este e o tipo de verificador onde um modelo parece ver alem.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Iterable, Sequence

# ---------------------------------------------------------------- status

CERTIFIED = "CERTIFIED"   # lower == upper: alpha provado exatamente
BOUNDED = "BOUNDED"       # lower <  upper: bounds validos, gap real
INVALID = "INVALID"       # o certificado nao e valido


@dataclass(frozen=True)
class Verdict:
    status: str
    lower: int
    upper: Fraction | None
    reason: str

    @property
    def value(self) -> Fraction:
        """O que pode ser afirmado com certeza. Sempre o lado primal."""
        return Fraction(self.lower)

    @property
    def closed(self) -> bool:
        return self.status == CERTIFIED

    def summary(self) -> str:
        if self.status == INVALID:
            return f"INVALID: {self.reason}"
        up = f"{self.upper}" if self.upper is not None else "-"
        tag = "FECHADO" if self.closed else "gap"
        return f"{self.status}[{tag}] {self.lower} <= alpha <= {up}"


# ------------------------------------------------------------- utilidades

def _as_fraction(x) -> Fraction:
    """Converte para Fraction, RECUSANDO float.

    Aceitar float destruiria a exatidao de forma silenciosa: 0.1 nao e 1/10.
    Se o chamador tem um float, ele precisa decidir explicitamente qual
    racional estava querendo.
    """
    if isinstance(x, Fraction):
        return x
    if isinstance(x, bool):
        raise TypeError("peso booleano nao e peso")
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        try:
            return Fraction(x)
        except (ValueError, ZeroDivisionError) as exc:
            raise ValueError(f"peso invalido {x!r}: {exc}") from exc
    if isinstance(x, float):
        raise TypeError(
            f"peso em float nao e aceito ({x!r}); use string racional como "
            f"'1/3' ou Fraction(1,3). Float quebra a exatidao do bound."
        )
    raise TypeError(f"tipo de peso nao suportado: {type(x).__name__}")


def adjacency(n: int, edges: Iterable[Sequence[int]]) -> list[set[int]]:
    adj: list[set[int]] = [set() for _ in range(n)]
    for e in edges:
        u, v = int(e[0]), int(e[1])
        if u == v:
            raise ValueError(f"laco em {u}: nao e grafo simples")
        if not (0 <= u < n and 0 <= v < n):
            raise ValueError(f"aresta ({u},{v}) fora do intervalo 0..{n-1}")
        adj[u].add(v)
        adj[v].add(u)
    return adj


# ------------------------------------------------------------- verificacao

def check_independent(adj: list[set[int]], verts: Sequence[int]) -> str | None:
    """Devolve None se independente, ou a aresta que viola."""
    S = set(verts)
    for u in S:
        for v in adj[u]:
            if v in S:
                return f"aresta ({min(u, v)},{max(u, v)}) dentro do conjunto"
    return None


def check_clique(adj: list[set[int]], verts: Sequence[int]) -> str | None:
    """Devolve None se for clique, ou o par faltante.

    Esta checagem e o que impede o certificado de mentir sobre a estrutura:
    o gerador pode chamar qualquer coisa de "clique"; aqui se re-deriva.
    """
    vs = list(verts)
    for i in range(len(vs)):
        for j in range(i + 1, len(vs)):
            if vs[j] not in adj[vs[i]]:
                return f"({min(vs[i], vs[j])},{max(vs[i], vs[j])}) nao e aresta"
    return None


def verify(n: int, edges: Iterable[Sequence[int]], cert: dict) -> Verdict:
    """Verifica o certificado e devolve o que ele realmente prova.

    `cert` = {"primal": [v...], "cliques": [[v...],...], "weights": ["1/2",...]}
    """
    edges = list(edges)
    adj = adjacency(n, edges)

    primal = [int(v) for v in cert.get("primal", [])]
    cliques = [[int(v) for v in c] for c in cert.get("cliques", [])]
    raw_w = cert.get("weights", [])

    # --- integridade estrutural ------------------------------------
    if len(primal) != len(set(primal)):
        return Verdict(INVALID, 0, None, "vertice repetido no primal")
    for v in primal:
        if not (0 <= v < n):
            return Verdict(INVALID, 0, None, f"primal fora do intervalo: {v}")

    if len(cliques) != len(raw_w):
        return Verdict(
            INVALID, 0, None,
            f"{len(cliques)} cliques para {len(raw_w)} pesos",
        )

    try:
        weights = [_as_fraction(w) for w in raw_w]
    except (TypeError, ValueError) as exc:
        return Verdict(INVALID, 0, None, str(exc))

    if len(edges) == 0 and n > 1 and cliques:
        # sem arestas, os unicos cliques sao singletons; ainda e valido.
        pass

    for i, c in enumerate(cliques):
        if len(c) == 0:
            return Verdict(INVALID, 0, None, f"clique {i} vazio")
        if len(c) != len(set(c)):
            return Verdict(INVALID, 0, None, f"clique {i} tem vertice repetido")
        for v in c:
            if not (0 <= v < n):
                return Verdict(INVALID, 0, None, f"clique {i}: {v} fora do intervalo")
        if weights[i] < 0:
            return Verdict(INVALID, 0, None, f"clique {i} com peso negativo")

    # --- lado primal ------------------------------------------------
    bad = check_independent(adj, primal)
    if bad is not None:
        return Verdict(INVALID, len(primal), None, f"primal nao e independente: {bad}")
    lower = len(primal)

    # --- lado dual --------------------------------------------------
    for i, c in enumerate(cliques):
        bad = check_clique(adj, c)
        if bad is not None:
            return Verdict(
                INVALID, lower, None,
                f"clique {i} nao e clique: {bad}",
            )

    cover = [Fraction(0)] * n
    for c, w in zip(cliques, weights):
        for v in c:
            cover[v] += w
    for v in range(n):
        if cover[v] < 1:
            return Verdict(
                INVALID, lower, None,
                f"vertice {v} coberto por {cover[v]}, precisa >= 1",
            )

    upper = sum(weights, Fraction(0))

    # --- consistencia interna --------------------------------------
    # lower <= upper vale por teorema. Se falhar, ha bug aqui, e prefiro
    # gritar a devolver um bound incoerente.
    if lower > upper:
        return Verdict(
            INVALID, lower, upper,
            f"contradicao: primal {lower} > dual {upper} (bug no verificador)",
        )

    if lower == upper:
        return Verdict(CERTIFIED, lower, upper, "primal e dual coincidem")
    return Verdict(
        BOUNDED, lower, upper,
        f"gap = {upper - lower}",
    )


def theorem_ok(n: int, edges: Iterable[Sequence[int]], cert: dict) -> bool:
    """Atalho booleano para uso dentro de loops evolutivos."""
    return verify(n, edges, cert).status in (CERTIFIED, BOUNDED)
