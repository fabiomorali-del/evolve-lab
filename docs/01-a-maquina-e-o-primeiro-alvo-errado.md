# 01 — A máquina, e por que o primeiro alvo estava errado

**Data:** 2026-12-14 · **Host:** 36 cores, 62 GB · `evolve-lab`

---

## A arquitetura que foi construída

Três camadas, exatamente como o mandato pediu.

**Camada 1 — Gerador.** Nunca propõe conclusões. Propõe *programas*: um
genoma é um vetor de 5 pesos sobre features de vértice (`resid`, `degree`,
`nondeg`, `cliquesize`, `centrality`). Dado um grafo, ele decide qual vértice
inicia a próxima clique. Isso determina toda a cobertura dual. O espaço de
programas é contínuo e grande.

**Camada 2 — Verificador determinístico.** `evolve_lab/certify.py`.
Re-deriva tudo da matriz de adjacência. Não confia em nada do gerador.
Aritmética `fractions.Fraction`, zero float — um peso `0.1` em float seria
`3602879701896397/36028797018963968`, e um bound que parece fechar não fecha.

O certificado tem dois lados:

$$\text{primal: } |S| = k,\ S \text{ independente} \ \Rightarrow\ \alpha \ge k$$
$$\text{dual: } w_C \ge 0,\ \textstyle\sum_{C \ni v} w_C \ge 1\ \forall v \ \Rightarrow\ \alpha \le \sum_C w_C$$

Se $|S| = \sum_C w_C$, o problema está **fechado**.

**Camada 3 — Ilhas.** 4 ilhas, taxas de mutação 0,15/0,35/0,60/0,90,
migração dos melhores a cada 4 gerações. Fitness = $-\sum\text{gap} - 5\cdot(\text{não fechados})$.
Certificado INVALID mata o indivíduo com fitness $-\infty$: não há como um
programa inválido sobreviver por parecer bom.

## Validação da Camada 2 (antes de confiar nela)

Bug encontrado e corrigido no primeiro uso: o branch-and-bound ramificava em
`P & nbr[v]` (vizinhos), que resolve o problema do **clique**, não do
independente. Sintoma: α(C7)=2 onde a resposta é 3. Corrigido para `P & ~nbr[v]`.

Depois da correção:

```
C5         bnb=2 brute=2
C7         bnb=3 brute=3
Petersen   bnb=4 brute=4
120 grafos aleatorios: 0 discordancia(s)
```

E seis certificados que mentem foram todos rejeitados:

```
clique que nao e clique    -> INVALID  (0,3) nao e aresta
peso float                 -> INVALID  0.5 nao e racional exato
vertice nao coberto        -> INVALID  vertice 2 coberto por 0
primal com aresta          -> INVALID  aresta (0,1) dentro do conjunto
peso negativo              -> INVALID
contagem desemparelhada    -> INVALID  2 cliques para 1 pesos
```

## O experimento e o seu resultado

12 grafos, $n \in [18,34]$, verdade por BnB. 24,4 s, 672 avaliações.

```
             fechados  gap_medio  gap_max
baseline       0/12      3.167     5.000
campeao        2/12      2.167     4.000
```

À primeira vista, "+2 fechados, gap −1,000". **Isso é generoso demais.** O
fitness está registrado por geração, então decomponho o ganho:

```
baseline (pick escrito a mao)   gap medio 3.167
gen 1 (pesos ALEATORIOS)        gap medio 2.500   fechados 2
gen 14 (campeao evoluido)       gap medio 2.167   fechados 2

ganho de existir um picker por features : +0.667  (67%)
ganho de evoluir de fato                : +0.333  (33%)
```

Os **2 fechados já existiam com pesos aleatórios na geração 1**. A evolução
não abriu nenhum caso novo; só apertou o gap médio em 10%. Dois terços do
"ganho" são trocar uma heurística à mão por uma parametrizada — o que não é
descoberta, é refatoração com passos extras.

E a partir da geração 6 o fitness fica travado em −76,000 até a 14: **nada
aconteceu nas últimas 8 gerações.** As quatro ilhas convergiram para o mesmo
ponto (`[-77,-77,-77,-77]` na geração 4).

Veredito honesto: o loop funciona mecanicamente, mas nesta bateria ele não
encontrou nada que a versão parametrizada não achasse por acaso.

## O achado que muda o alvo

Antes de "consertar" a convergência, medi o **teto do certificado**: qual o
melhor bound possível usando *qualquer* distribuição de pesos sobre cliques
(relaxação LP, resolvida com HiGHS)?

```
n=31 p=0.15    alpha=15   teto LP(dual cliques)=19.000   cliques=23
n=34 p=0.55    alpha= 7   teto LP(dual cliques)=14.000   cliques=28
n=19 p=0.25    alpha= 7   teto LP(dual cliques)= 8.000   cliques=16
```

O teto está **muito acima** de α. No grafo $n=34$, nenhum certificado de
cobertura por cliques — nem o ótimo exato, nem com pesos reais — pode provar
$\alpha < 14$. O gap que a evolução perseguia é **estrutural**, não de busca.

Consequência: eu estava otimizando o gerador quando o limite era o **tipo de
certificado**. Nenhuma quantidade de ilhas, gerações ou features fecha esse
gap, porque o objeto dual é fraco demais nesta classe de grafos.

## O que fica estabelecido

1. **A arquitetura está de pé e é honesta.** Verificador exato validado contra
   força bruta; certificados falsos rejeitados; fitness lê o certificado
   verificado, nunca uma estimativa interna.
2. **Ganho medido, mas quase todo trivial:** dos +1,000 de gap, +0,667 vêm
   de existir um picker parametrizado (pesos aleatórios já o obtêm) e +0,333
   da evolução. Zero casos novos abertos. Não é "ver além" — é busca local
   com platô na geração 6.
3. **O limite é o certificado, não o buscador.** Medido, não suposto: o teto LP
   está 2–7 unidades acima de α nos casos testados.
4. **Convergência prematura é real e mensurável:** 4 ilhas com fitness idêntico
   a partir da geração 4.

## O que NÃO fica estabelecido

* Nenhum recorde. Nenhuma melhora sobre o estado da arte em nada.
* Não sei se a convergência prematura é do meu operador de migração ou do
  espaço de genomas ser raso (5 features lineares).
* Não testei grafos onde o dual de cliques é apertado (perfeitos, cordais,
  comparabilidade) — ali o gap seria 0 por construção e a máquina pareceria
  brilhante sem ter feito nada.

## Próximo passo derivado deste resultado

O certificado precisa de uma classe de objetos mais forte que cliques. As opções
reais são: (a) SDP/Lovász com certificado racional de dual factível — é onde os
ganhos de 2026 vieram, exatamente como o mandato apontou; (b) hierarquia de
Sherali–Adams com nível k; (c) certificados de coloração para o complemento.

O caminho (a) é o que ataca o gap de integralidade diretamente. E ele exige o
mesmo que já está construído: um gerador propõe a matriz dual, o verificador
checa PSD por decomposição racional exata. **A máquina não muda; o objeto
muda.**

---

Código: `evolve_lab/certify.py`, `evolve_lab/search.py`,
`evolve_lab/islands.py`, `exp01.py`, `results/exp01.json`.