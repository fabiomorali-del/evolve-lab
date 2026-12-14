"""Testes do verdict.py: reproduzir os 4 bugs reais e exigir que sejam pegos.

Cada teste monta a condicao EXATA que enganou um dos scripts e verifica que
`verdict` recusa declarar sucesso. Se algum teste passar a falhar, alguem
afrouxou a regra.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.codes import CodeVerdict, verify_code
from evolve_lab.verdict import code_verdict, verdict

FALHAS = 0


def check(nome: str, cond: bool) -> None:
    global FALHAS
    print(f"  [{'OK ' if cond else 'FALHA'}] {nome}")
    if not cond:
        FALHAS += 1


def main() -> int:
    print("=" * 74)
    print("TESTE DO VERDICT -- os 4 bugs reais tem de ser recusados")
    print("=" * 74)

    # --- bug 1 (exp07): codigo INVALID, 504 palavras, alvo 260 -----------------
    v = verify_code([0b000000, 0b000001, 0b000011], 6, 6)   # dmin 1
    r = code_verdict(v, n=6, d=6, alvo=260)
    check("bug 1: INVALID com muitas palavras NAO vira sucesso", not r.ok)
    check("bug 1: a falha nomeia o verificador",
          any("VALID" in f for f in r.falhas()))

    # --- bug 2 (exp12): dmin ok mas tamanho 64, alvo 256 -----------------------
    v2 = CodeVerdict("VALID", 64, 6, "dmin=6 >= 6")
    r2 = code_verdict(v2, n=16, d=6, alvo=256)
    check("bug 2: dmin ok com tamanho errado NAO fecha", not r2.ok)
    check("bug 2: a falha nomeia o tamanho",
          any("tamanho" in f for f in r2.falhas()))

    # --- bug 3 (exp15): contagem de compativeis nao e verificacao --------------
    # nao ha codigo ainda; o veredito tem de exigir VALID explicitamente
    r3 = verdict({"filtro achou candidatos": True,
                  "verificador VALID": False,
                  "dmin >= 6": False})
    check("bug 3: 'achou candidatos' sozinho NAO fecha", not r3.ok)

    # --- bug 4 (exp18): afirmar limite do range em vez do medido ---------------
    rows = [{"r": 5}, {"r": 9}]
    ultimo = rows[-1]["r"]
    pretendido = 24
    r4 = verdict({"cobertura afirmada == ultimo medido": ultimo == pretendido})
    check("bug 4: afirmar r=24 com dados ate r=9 NAO fecha", not r4.ok)
    check("bug 4: com os valores iguais, fecha",
          verdict({"cobertura == medido": ultimo == ultimo}).ok)

    # --- caso legitimo: Preparata 256 dmin 6 alvo 256 -------------------------
    import json
    p = Path(__file__).resolve().parent / "results" / "preparata16.json"
    words = json.loads(p.read_text())["words"]
    v5 = verify_code(words, 16, 6)
    r5 = code_verdict(v5, n=16, d=6, alvo=256, exige_igual=True)
    check("legitimo: Preparata 256/dmin6 FECHA", r5.ok)
    print()
    print(r5.render())

    # --- veredito vazio tem de explodir --------------------------------------
    try:
        verdict({})
        check("veredito vazio levanta erro", False)
    except ValueError:
        check("veredito vazio levanta erro", True)

    print()
    print("=" * 74)
    if FALHAS == 0:
        print("RESULTADO: PASSOU -- os 4 bugs sao recusados pelo verdict")
        return 0
    print(f"RESULTADO: {FALHAS} FALHA(S)")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
