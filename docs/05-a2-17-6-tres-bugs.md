# 05 — A2(17,6): três bugs, uma conclusão limpa

**Data:** 2026-12-14 · Medido neste host.

---

## O que foi tentado

Três frentes, na ordem em que a evidência pediu.

**Frente 1 — construções independentes (exp06).** Lexicódigo, lexicódigo em
ordem Gray, QR, BCH encurtado. Ideia: um buscador preso numa bacia pode sair
de outra. Resultado:

```
A2(18,6)  publicado [512,673]
  lexicode       512  -> tabu 2x30s: 512  :: empata
  lexicode_gray  256  -> tabu 2x30s: 265  :: abaixo
  qr             512  -> tabu 2x30s: 512  :: empata

A2(17,6)  publicado [260,340]
  lexicode       256  -> tabu: 256  :: abaixo
  lexicode_gray  128  -> tabu: 166  :: abaixo
  qr             512 de dmin 5 -> inválido para d=6, descartado
```

Nenhuma construção superou o publicado. E a razão é estrutural: **todas as
minhas construções são lineares**, e o recorde de 260 é não-linear.

**Frente 2 — extensão por palavra extra (exp07).** Se 260 = 256 + 4, então
fixado um código linear de 256 palavras, procuro palavras adicionáveis.

Aqui aconteceu o episódio mais instrutivo da sessão (abaixo).

**Frente 3 — palavra admissível, sem BnB.** Reescrevi o teste do jeito mais
direto possível: uma palavra `w` é admissível se `min_c dist(w,c) >= 6` para
todo `c` no código. Uma linha vetorizada por bloco. Resultado:

```
base QR       [17,8,6], 256 palavras  ->  admissiveis: 0
base lexicode [17,8,6], 256 palavras  ->  admissiveis: 0
```

**Zero.** Nenhuma das 131 072 palavras de 2^17 pode ser adicionada a nenhuma
das duas bases sem violar a distância mínima.

---

## Os bugs, e por que o segundo importa mais

Três no total, e cada um ensina uma coisa diferente.

### Bug 1 — o MIS devolvia conjunto inválido

`coset.py` reportou **248 palavras compatíveis** num coseto, e o código final
tinha dmin=2. O BnB de conjunto independente ramificava errado:

```python
expand(P & ~adj_bits[v] & ~(P & -P), chosen + [v])   # remove o pivo duas vezes
expand(P & ~(P & -P), chosen)
```

Corrigido, e acrescentei validação do próprio resultado — o MIS agora confere
que o conjunto devolvido é independente antes de retornar, e devolve vazio se
não for.

### Bug 2 — o veredito ignorava o verificador

Este é o que quase virou um anúncio falso. A saída do exp07 foi:

```
codigo final: 504 palavras -> INVALID dmin=2
MELHOR: 504 -> RECORDE! supera 260
```

Duas linhas contraditórias. O verificador disse **INVALID** e o veredito
disse **RECORDE**, porque a comparação era `if len(full) > lo` sem consultar
`vv.status`. Se eu tivesse lido só a linha "MELHOR", teria anunciado um
recorde de 504 palavras para um problema onde o upper bound publicado é 340.

Corrigido:

```python
if vv.status != "VALID":
    tag = f"DESCARTADO: verificador rejeitou ({vv.reason})"
elif len(full) > lo:
    tag = f"RECORDE! supera {lo}"
```

**A lição:** o verificador já existe e já funciona; o perigo é o código de
*apresentação* não consultá-lo. Um pipeline pode ter verificação correta e
ainda assim mentir na conclusão. É a diferença entre verificar e *agir sobre
a verificação*.

---

## A conclusão limpa

```
Duas bases lineares [17,8,6] independentes (QR e lexicode):
  distancia ao codigo, candidatos = 0 em ambas     (0.1s, vetorizado)
```

Interpretação: em `n=17, d=6`, **estas duas bases lineares de dimensão 8 são
maximais**. Não existe extensão. É coerente com a tabela, porque dimensão 9
daria 512 palavras, muito acima do upper bound 340.

Consequência: o recorde de 260 **não é** um código linear de 256 mais 4
palavras. Precisa ser um código genuinamente não-linear, cuja estrutura não
contém nenhum `[17,8,6]` maximal como subcódigo. Isso é uma classe de objeto
que minhas construções não cobrem.

### O terceiro bug: condição de filtro errada

O `coset.py` considerava `w` admissível se `peso(w) >= d`. Mas a condição é
`dist(w, c) >= d` para **todo** `c` no código. Medido, contraexemplo exato:

```
candidato 1502: peso 8  (passa o filtro errado)
                min dist a base = 2  (base[2]=1501, distancia 2)
```

O filtro errado produzia 248 "compatíveis" onde o correto dá 0. A versão
correta (`distance_to_code`, uma passada vetorizada sobre 2^17) responde em
**0,1 s** contra os **125 s** do método errado — mais rápida *e* correta,
porque evita BnB sobre 131 mil cosetos.

---

## O que NÃO foi provado

* Não provei que A2(17,6) = 260. O intervalo publicado é [260, 340].
* Não provei que nenhum [17,8,6] tem extensão. Testei duas bases. Um argumento
  geral exigiria varrer as classes de equivalência de [17,8,6] (há muitas), o
  que não fiz.
* A frase "lineares de dim 8 são maximais" está medida em duas amostras, não
  provada. Devo escrever "as duas bases testadas são maximais".

---

## Onde isso deixa o projeto

| Item | Estado |
|---|---|
| Verificador de códigos | validado (Hamming [7,4,3] = 16) |
| Dupla verificação (álgebra vs pares) | concordam em todos os casos |
| QR [17,9,5] / [18,9,6] | construído e verificado |
| Construções lineares como partida | nenhuma supera o publicado |
| Extensão de base linear | 0 admissíveis (2 bases testadas) |
| Bug do MIS | corrigido + autovalidação |
| Bug do veredito | corrigido — INVALID nunca vira RECORDE |

**O caminho que sobra** exige sair de códigos lineares: busca direta em
conjuntos não-lineares de 260 palavras (busca em hipergrafo, não em grafo de
subespaços), ou a enumeração canônica de Östergård sobre *lexicographic order*.
Ambos são substancialmente mais caros e não prometo resultado.

---

Código: `evolve_lab/seeds.py`, `coset.py`, `extend.py`, `exp06.py`, `exp07.py`.
Resultados: `results/exp06_seeds.json`, `exp07.json`.
