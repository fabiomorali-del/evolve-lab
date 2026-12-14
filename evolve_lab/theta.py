"""Certificado SDP/Lovasz com verificacao EXATA -- sem depender de solver.

POR QUE ESTE MODULO EXISTE
--------------------------
O exp01 mediu o teto do certificado por cliques e ele estava 2-7 unidades
acima de alpha. O gap era estrutural, nao de busca. Lovasz (theta) ataca
exatamente esse gap: theta(G) >= alpha(G), e em grafos perfeitos theta = alpha.

O PROBLEMA PRATICO
------------------
Um solver SDP devolve uma matriz em float com residuo ~1e-9. "PSD" afirmado
a partir de autovalores float NAO E PROVA: um autovalor de -1e-11 pode ser
+1e-11 na verdade, e o bound inteiro cai.

A SOLUCAO
---------
Nao peco PSD numerico. Peco a MATRIZ FATORADA: se o certificado e X = V V^T
com V racional, entao X e PSD por construcao -- nao ha o que checar, e
verdade algebrica. A verificacao vira:

  1. X_uv = sum_k V_uk V_vk, calculado em Fraction  -> exato
  2. traco(X) = 1                                    -> exato
  3. X_uv = 0 para toda aresta                       -> exato
  4. bound = 1 + <X, A_bar> com A_bar = J - I - A    -> exato

Para theta' (Lovasz-Schrijver) a condicao e X_uv = 0 nas arestas com
X >= 0, e o bound e diferente. Uso a forma mais simples e a mais util:
theta(G) = max <J, X> s.a. traco 1, X_uv=0 nas arestas, X >= 0 (PSD).

O QUE ESTE MODULO NAO FAZ
-------------------------
Nao resolve o SDP. Gerar V e trabalho do gerador (camada 1). Aqui so se
VERIFICA, que e o que o mandato pede: o gerador nunca e autoridade.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Sequence

from .certify import CERTIFIED, BOUNDED, INVALID, Verdict, adjacency


def _frac(x) -> Fraction:
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int) and not isinstance(x, bool):
        return Fraction(x)
    if isinstance(x, str):
        return Fraction(x)
    if isinstance(x, float):
        raise TypeError(
            f"valor float {x!r} nao e aceito: um certificado SDP so vale se "
            f"for exato. Use racional ('1/2') ou Fraction."
        )
    raise TypeError(f"tipo nao suportado: {type(x).__name__}")


def gram_matrix(V: Sequence[Sequence]) -> list[list[Fraction]]:
    """X = V V^T em aritmetica exata. X e PSD por construcao."""
    rows = [[_frac(x) for x in row] for row in V]
    n = len(rows)
    if n == 0:
        raise ValueError("V vazio")
    k = len(rows[0])
    for i, r in enumerate(rows):
        if len(r) != k:
            raise ValueError(f"linha {i} tem {len(r)} entradas, esperado {k}")
    # colunas de V = "features"; X_uv = dot(linha_u, linha_v)
    X = [[Fraction(0)] * n for _ in range(n)]
    for u in range(n):
        for v in range(u, n):
            s = sum((rows[u][t] * rows[v][t] for t in range(k)), Fraction(0))
            X[u][v] = s
            X[v][u] = s
    return X


def verify_theta(n: int, edges: Sequence[Sequence[int]], cert: dict) -> Verdict:
    """Verifica um certificado de Lovasz theta dado como fatoracao racional.

    `cert` = {"V": [[...racionais...], ...]}   (n linhas, k colunas)

    Prova theta(G) <= <J,X> desde que:
      traco X = 1 ; X_uv = 0 nas arestas ; X = V V^T (logo PSD).

    Devolve o bound em Fraction. O status e BOUNDED contra o alpha que o
    chamador informar; so fecha se o chamador passar cert["alpha_lower"].
    """
    edges = list(edges)
    if "V" not in cert:
        return Verdict(INVALID, 0, None, "certificado sem 'V'")

    try:
        V = cert["V"]
        if len(V) != n:
            return Verdict(INVALID, 0, None,
                           f"V tem {len(V)} linhas, esperado {n}")
        X = gram_matrix(V)
    except (TypeError, ValueError) as exc:
        return Verdict(INVALID, 0, None, str(exc))

    adj = adjacency(n, edges)

    # 1. traco = 1
    tr = sum((X[i][i] for i in range(n)), Fraction(0))
    if tr != 1:
        return Verdict(INVALID, 0, None, f"traco = {tr}, precisa ser 1")

    # 2. entradas nao-negativas (X e Gram, entao PSD; mas a forma de Lovasz
    #    para theta exige X >= 0 elemento a elemento)
    for u in range(n):
        for v in range(n):
            if X[u][v] < 0:
                return Verdict(INVALID, 0, None,
                               f"X[{u}][{v}] = {X[u][v]} < 0")

    # 3. zero nas arestas
    for u in range(n):
        for v in adj[u]:
            if u < v and X[u][v] != 0:
                return Verdict(INVALID, 0, None,
                               f"X[{u}][{v}] = {X[u][v]} != 0 mas ({u},{v}) e aresta")

    # 4. o bound: theta = max <J,X> = sum de todos os elementos
    bound = sum((X[u][v] for u in range(n) for v in range(n)), Fraction(0))

    alpha_lb = cert.get("alpha_lower")
    if alpha_lb is not None:
        try:
            al = int(alpha_lb)
        except (TypeError, ValueError):
            return Verdict(INVALID, 0, bound, "alpha_lower invalido")
        if al > bound:
            return Verdict(
                INVALID, al, bound,
                f"contradicao: alpha >= {al} mas theta <= {bound} "
                f"(theta >= alpha e teorema; se falha, o certificado mente)",
            )
        if Fraction(al) == bound:
            return Verdict(CERTIFIED, al, bound,
                           "theta = alpha: independente maxima provada")
        return Verdict(BOUNDED, al, bound, f"gap = {bound - al}")

    return Verdict(BOUNDED, 0, bound, "theta valido; sem alpha_lower para comparar")


def uniform_factor(n: int) -> list[list[Fraction]]:
    """Fatoracao canonica: X = (1/n) I  ->  theta <= 1.

    Serve de CONTROLE. Um certificado trivial que da theta=1 nao prova nada
    sobre alpha (alpha >= 1 sempre), mas valida o caminho de codigo. Se o
    verificador aceitar isto, aceita pelo menos o caso base.
    """
    # V = (1/sqrt(n)) I nao e racional; uso V com coluna unica e entradas
    # 1/sqrt(n)... que tambem nao e racional. Alternativa exata: X = diag(1/n)
    # nao e Gram de racionais com traco 1 a menos que n seja quadrado.
    # Entao para o controle uso n = 4: V = (1/2) I.
    if n != 4:
        raise ValueError("controle exato so para n=4 (1/2 e racional)")
    half = Fraction(1, 2)
    return [[half if i == j else Fraction(0) for j in range(n)] for i in range(n)]


def check_theta_against_exact(n: int, edges: Sequence[Sequence[int]],
                              V: Sequence[Sequence]) -> tuple[Verdict, Fraction]:
    """Conveniencia: verifica e devolve (veredito, theta)."""
    v = verify_theta(n, edges, {"V": V})
    return v, (v.upper if v.upper is not None else Fraction(0))
