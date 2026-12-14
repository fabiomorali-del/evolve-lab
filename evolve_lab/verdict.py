"""verdict.py -- a unica forma de o projeto declarar sucesso.

MOTIVACAO MEDIDA
----------------
Quatro vezes nesta sessao o calculo estava certo e a linha de conclusao era
falsa. Todas pelo mesmo mecanismo: o veredito era escrito a mao livre, comparando
uma metrica so, sem consultar o verificador nem as demais condicoes.

  1. exp07:  codigo final INVALID dmin=2, mas imprimiu "RECORDE! supera 260"
             -> comparava len(full) > lo sem olhar vv.status
  2. exp12:  hill-climb com dmin 6 mas 64 palavras (alvo 256), imprimiu
             "CONTROLE FECHADO" -> checava dmin e nao o tamanho
  3. exp15:  filtro por peso em vez de distancia ao codigo -> "248 compativeis"
             onde o correto dava 0
  4. exp18:  loop parou em r=9 por orcamento, imprimiu "sobrevive ate r=24"
             -> imprimia o limite do range, nao o ultimo valor medido

DESENHO
-------
Um veredito e uma lista nomeada de condicoes. `verdict()` so declara sucesso se
TODAS forem verdadeiras, e ecoa cada valor medido -- inclusive as que falharam.
Nao existe caminho na API para imprimir sucesso sem nomear as condicoes.

Regra: se voce escreveu `if x > alvo: print("RECORDE")`, use isto em vez disso.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class Veredito:
    condicoes: dict[str, bool]
    metricas: dict[str, object] = field(default_factory=dict)
    nota: str = ""

    @property
    def ok(self) -> bool:
        return bool(self.condicoes) and all(self.condicoes.values())

    def falhas(self) -> list[str]:
        return [k for k, v in self.condicoes.items() if not v]

    def render(self) -> str:
        linhas = []
        for k, v in self.condicoes.items():
            linhas.append(f"  [{'OK ' if v else 'FALHA'}] {k}")
        if self.metricas:
            linhas.append("  metricas medidas:")
            for k, v in self.metricas.items():
                linhas.append(f"    {k} = {v}")
        if self.nota:
            linhas.append(f"  nota: {self.nota}")
        if self.ok:
            linhas.append("  => FECHADO: todas as condicoes nomeadas passaram")
        else:
            linhas.append(f"  => NAO FECHADO: falhou em {', '.join(self.falhas())}")
        return "\n".join(linhas)


def verdict(condicoes: dict[str, bool], metricas: dict | None = None,
            nota: str = "") -> Veredito:
    if not condicoes:
        raise ValueError("veredito sem condicoes nomeadas nao e veredito")
    return Veredito(dict(condicoes), dict(metricas or {}), nota)


def code_verdict(v, *, n: int, d: int, alvo: int | None = None,
                 exige_igual: bool = False) -> Veredito:
    """Veredito padrao para codigos: status E dmin E tamanho, os tres juntos."""
    size = getattr(v, "size", 0)
    dmin = getattr(v, "min_distance", None)
    status = getattr(v, "status", "?")
    conds = {
        "verificador VALID": status == "VALID",
        "dmin >= d exigido": dmin is not None and dmin >= d,
    }
    if alvo is not None:
        conds[f"tamanho {'==' if exige_igual else '>='} {alvo}"] = (
            size == alvo if exige_igual else size >= alvo)
    return verdict(conds, {"size": size, "dmin": dmin, "status": status,
                           "alvo": alvo},
                   nota=f"n={n} d={d}")
