# 11 — A lei do 256 era otimalidade, e otimalidade gera um invariante novo

**Data:** 2026-12-14 · Todos os números medidos neste host.

---

## O erro de enquadramento que durou a sessão inteira

Passei a sessão tentando provar `|A| + |B| = 256` com maquinaria combinatória:
lema `N4` (refutado), função `C(x)`, certificados de cobertura por cliques,
ILP de absorção, Hill climbing. Tudo funcionou e tudo era **desnecessário**.

A lei tem prova de quatro linhas:

> Seja `C` um código de distância mínima `≥ d` com `|C| = A₂(n,d)` — isto é,
> `C` é **ótimo**. Seja `A ⊆ C` e `B` com `dmin(B) ≥ d` e `dist(B,A) ≥ d`.
>
> 1. `A ∪ B` é código com `dmin ≥ d`, logo `|A| + |B| ≤ A₂(n,d) = |C|`.
> 2. `R := C \ A` satisfaz as duas condições (pois `dmin(C) ≥ d`), logo
>    `|B| ≥ |R| = |C| − |A|`.
>
> Portanto `|A| + |B| = |C| = A₂(n,d)`, **para todo `A ⊆ C`**.

Nada de especial em 256, em Preparata ou em n=16. O conteúdo é:

> Num código ótimo, nenhum buraco pode ser preenchido melhor do que pela
> própria parte removida.

E o mecanismo é ainda mais simples do que parece, medido em `exp29`:

> Se `w` é admissível para `A ⊆ P` e `w ∉ P`, então `P ∪ {w}` seria código de
> tamanho `257 > A₂(16,6) = 256`. **Logo todo `w` admissível já está em `P`.**

Ou seja: `B ⊆ P \ A`, `|B| ≤ r`, e `B = P \ A` funciona. Medido: com `A` de 240
palavras, o número de candidatos admissíveis fora de `P` é **zero**. Não é
anomalia — é a lei inteira em uma linha.

---

## O que sobra de conteúdo: `f(A)`

A igualdade vale quando `A` está contido em **algum** código ótimo. Se não
está, sobra a desigualdade. Defina

    f(A) = A₂(n,d) − (|A| + |B|max)

**Propriedades (provadas, não conjecturadas):**

| Afirmação | Prova |
|---|---|
| `f(A) ≥ 0` sempre | `A ∪ B` é código |
| `f(A) = 0` se `A` cabe em código ótimo | esse código testemunha |
| `f(A) > 0` ⇒ `A` não cabe em nenhum ótimo | contrapositiva |

`f` é portanto um **certificado de não-extensibilidade**: prova que `A` não
está contido em nenhum código ótimo **sem enumerar códigos ótimos**.

---

## Medição de `f`

### A dentro de Preparata (`exp29`)

```
r= 1..8: |A|=255..248  |B|max=r  total=256  f(A)=0
A de 240 palavras:     |B|max=16 total=256  f(A)=0   candidatos fora de P: 0
```

Zero, sempre — como a prova exige.

### A contaminado com palavras fora de `exp29b`

```
k= 16, +3 de fora: |A|= 19  |B|max= 63  total= 82   f=+174
k= 16, +3 de fora: |A|= 19  |B|max= 58  total= 77   f=+179
k= 32, +3 de fora: |A|= 35  |B|max= 59  total= 94   f=+162
k= 64, +3 de fora: |A|= 67  |B|max=102  total=169   f= +87
k= 96, +3 de fora: |A|= 99  |B|max=106  total=205   f= +51
k=128, +1 de fora: |A|=129  |B|max=113  total=242   f= +14
```

`f > 0` em **14/14 casos**. Gradiente limpo: uma única palavra fora de `P`
destrói 14 unidades de extensibilidade; três destroem até 179. E `f` decresce
com `|A|` — quanto maior o conjunto, menos espaço há para perder.

### O teto que não é `|C'|`

`exp28` mediu o subcódigo próprio `C' ⊂ P` com `|C'| = 128` (ainda `dmin ≥ 6`,
mas não-ótimo):

```
|A|=127 |B|max=129 total=256 delta_vs_|C'| = +128
|A|=126 |B|max=130 total=256 delta_vs_|C'| = +128
|A|=125 |B|max=131 total=256 delta_vs_|C'| = +128
|A|=120 |B|max=136 total=256 delta_vs_|C'| = +128
```

O total é **256, não 128**: o teto é `A₂(16,6)`, não o tamanho do código que
contém `A`. A igualdade `|A| + |B| = 256` sobrevive porque `C' ⊂ P` e `P`
testemunha.

---

## Estado epistêmico

| Afirmação | Estado | Evidência |
|---|---|---|
| `|A| + |B| ≤ A₂(n,d)` sempre | **[FATO]** provado | `A ∪ B` é código |
| `= A₂` quando `A` cabe em ótimo | **[FATO]** provado | código testemunha |
| lei do 256 para `A ⊆ P` | **[FATO]** provado | corolário de otimalidade |
| todo `w` admissível está em `P` | **[FATO]** provado | `257 > A₂` |
| `f(A) > 0` ⇔ `A` fora de todo ótimo | **[FATO]** provado | contrapositiva |
| valores de `f` medidos | [FATO medido] | 14 casos, `exp29b` |

Nenhuma conjectura restante nesta cadeia. O que era "lei empírica com 292 casos
amostrados" virou **teorema com prova de quatro linhas** — e a tentativa de provar
por combinatória (cliques, absorção, ILP) era trabalho perdido, ainda que
correto.

### Os números de absorção, revisados

`exp26`/`exp27b` mediram absorção de extras até r=128 com 903 extras, 210 casos,
0 falhas. Sob a luz da prova, esses números **não provam a lei** — a lei é
consequência de otimalidade independentemente da absorção. O que eles medem é
outra coisa, mais fraca mas não vazia: que a construção explícita `{C(x)}` mais
atribuição dos extras **realiza** a igualdade. É um certificado construtivo do
teorema, útil como verificação, não como prova.

Registrar isso é obrigatório: um experimento que obtém o resultado certo pelo
motivo errado é um experimento que não valida a hipótese proposta.

---

## A lição metodológica

Os seis bugs de verificação da sessão (`docs/10`) e este erro de enquadramento
têm a mesma raiz: **eu não perguntei qual era o fato mais simples que explicava
os dados**. Construí máquina para provar o que um argumento de otimalidade
resolvia.

O sinal estava visível desde `exp17`: `|A| + |B| = 256` valia com `delta = 0`
**exato** em todos os 292 casos amostrados. Igualdade exata em dados ruidosos de
busca é assinatura de **identidade estrutural**, não de fenômeno empírico. Eu
devia ter perguntado "que identidade força isso?" antes de perguntar "como provo
isso?".

---

Código: `exp28.py`, `exp29.py`, `exp29b.py`.
Resultados: `results/{otimalidade,invariante_f,invariante_f2}.json`.
