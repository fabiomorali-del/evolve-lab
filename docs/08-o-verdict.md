# 08 — O verdict: transformar quatro bugs em infraestrutura

**Data:** 2026-12-14 · Código em `evolve_lab/verdict.py`, testes em `test_verdict.py`.

---

## O diagnóstico

Quatro vezes nesta sessão o cálculo estava certo e a **linha de conclusão**
estava errada. O mesmo mecanismo nas quatro:

| # | Script | O que imprimiu | O que era verdade |
|---|---|---|---|
| 1 | `exp07` | `MELHOR: 504 -> RECORDE! supera 260` | `INVALID dmin=2` |
| 2 | `exp12` | `CONTROLE FECHADO por hill-climb` | dmin 6, mas **64 palavras** (alvo 256) |
| 3 | `exp15` | `248 compatíveis` | filtro por peso≠distância; correto era **0** |
| 4 | `exp18` | `A LEI SOBREVIVE ate r=24` | loop parou em **r=9** |

Em todos, o verificador estava certo. Quem mentiu foi o código que decidiu
agir sobre a verificação. **Ter um verificador não protege do erro; protege
apenas se o veredito consultar o verificador.**

E a causa é sempre a mesma forma:

```python
if len(full) > lo:                     # bug 1: não olha vv.status
    print("RECORDE!")

if d >= 6:                             # bug 2: não olha o tamanho
    print("CONTROLE FECHADO")

cand = coset[weights >= d]             # bug 3: critério errado
print(f"{len(cand)} compatíveis")

print(f"sobrevive ate r={max(r_range)}")   # bug 4: imprime o range, não o medido
```

Toda vez: **uma métrica isolada decidindo o veredito.**

---

## A solução

Um veredito é uma lista **nomeada** de condições. `verdict()` só declara
sucesso se todas forem verdadeiras, e ecoa cada valor medido — incluindo as
que falharam. Não existe caminho na API para imprimir sucesso sem nomear as
condições; `verdict({})` levanta `ValueError`.

```python
from evolve_lab.verdict import code_verdict

r = code_verdict(v, n=17, d=6, alvo=260)
print(r.render())
```

Saída real, de um código de 256 palavras em n=17:

```
  [OK ] verificador VALID
  [OK ] dmin >= d exigido
  [FALHA] tamanho >= 260
  metricas medidas:
    size = 256
    dmin = 6
    status = VALID
    alvo = 260
  => NAO FECHADO: falhou em tamanho >= 260
```

Antes eu escrevia `256 palavras, VALID` e a conclusão ficava ambígua — leitura
rápida podia tomar por sucesso. Agora a linha diz **NAO FECHADO** e nomeia
exatamente o que faltou.

E no caso legítimo:

```
  [OK ] verificador VALID
  [OK ] dmin >= d exigido
  [OK ] tamanho == 256
  => FECHADO: todas as condicoes nomeadas passaram
```

---

## Os testes recusam os bugs históricos

`test_verdict.py` reproduz a condição exata de cada um dos quatro bugs e exige
que `verdict` recuse declarar sucesso:

```
[OK ] bug 1: INVALID com muitas palavras NAO vira sucesso
[OK ] bug 1: a falha nomeia o verificador
[OK ] bug 2: dmin ok com tamanho errado NAO fecha
[OK ] bug 2: a falha nomeia o tamanho
[OK ] bug 3: 'achou candidatos' sozinho NAO fecha
[OK ] bug 4: afirmar r=24 com dados ate r=9 NAO fecha
[OK ] bug 4: com os valores iguais, fecha
[OK ] legitimo: Preparata 256/dmin6 FECHA
[OK ] veredito vazio levanta erro
RESULTADO: PASSOU
```

Se alguém afrouxar a regra, esses testes falham. A lição deixou de depender da
minha disciplina e passou a ser verificada por programa — o mesmo padrão que o
projeto usa para a matemática, aplicado ao próprio processo.

---

## Por que isto é a entrega mais útil da sessão

Os resultados matemáticos desta sessão são negativos: não superei 260. Mas o
`verdict` é positivo e transferível: qualquer experimento futuro do projeto
tem de passar por ele para declarar sucesso, e a classe de erro que quase me
fez anunciar um recorde de 504 num problema com upper bound 340 não volta.

Nenhum benchmark mostra isso. A camada que falta em FunSearch reconstruído não
é o gerador nem o verificador: é a **camada de decisão**, que os conecta e que
pode mentir mesmo quando os dois estão corretos.

---

## Estado do código nesta rodada

* `evolve_lab/verdict.py` — `Veredito`, `verdict()`, `code_verdict()`
* `test_verdict.py` — 9 asserções, todas passando
* `exp19.py` — teste de tautologia (B ≠ R em 18/18) usando `code_verdict`
* `docs/07` — lei |A|+|B| = 256, 292 casos, r=1..23, r=24 declarado não testado
