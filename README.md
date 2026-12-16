# evolve-lab

FunSearch/AlphaEvolve reconstruído localmente, sobre problemas cujo verificador
é **barato, determinístico e completo**.

## A tese

Um modelo parece "ver além" onde a verificação é barata e o espaço de
construções é grande. Onde a verificação é caríssima (juízo estético, teoria
física), ele só remixa o que leu.

Então a arquitetura correta separa três coisas que costumam ser misturadas:

| Camada | Papel | Regra |
|---|---|---|
| 1. Gerador | propõe **programas**, nunca conclusões | não tem acesso à verdade |
| 2. Verificador | checa o **certificado** re-derivando tudo | não confia no gerador |
| 3. Ilhas | evolui populações de programas | fitness lê o certificado verificado |

## Estado atual

**Camada 2 (verificador) validada.** Aritmética `fractions.Fraction`, zero
float. Rejeita 6 classes de certificado mentiroso. BnB de α validado contra
força bruta em 120 grafos aleatórios, 0 discordâncias.

**Exp01 rodado, medido — e o resultado NÃO sustenta "evolução funciona".**
Decompondo o ganho pelo fitness registrado por geração:

```
baseline (pick a mao)      gap 3.167   fechados 0
gen 1  (pesos ALEATORIOS)  gap 2.500   fechados 2
gen 14 (campeao)           gap 2.167   fechados 2

ganho de ter picker parametrizado : +0.667  (67%)
ganho de evoluir de fato          : +0.333  (33%)
```

Os casos "fechados" já apareciam com pesos aleatórios. A evolução não abriu
nenhum caso novo e fica em platô (−76.000) da geração 6 à 14. O loop funciona
mecanicamente; nesta bateria não superou o acaso parametrizado.

E o teto do certificado foi medido — este é o achado que importa:

```
n=31 p=0.15    alpha=15   teto LP(cliques)=19
n=34 p=0.55    alpha= 7   teto LP(cliques)=14
n=19 p=0.25    alpha= 7   teto LP(cliques)= 8
```

O gap é **estrutural**: nenhuma cobertura por cliques prova α < 14 no grafo
n=34. Evoluir melhor não fecha. O objeto do certificado é fraco demais.

Ver [`docs/01`](docs/01-a-maquina-e-o-primeiro-alvo-errado.md).

## O que existe

```
evolve_lab/certify.py   verificador exato (primal + dual, Fraction, re-deriva)
evolve_lab/search.py    construção dual factível por invariante; alpha_exact (BnB)
evolve_lab/islands.py   evolução com ilhas; fitness sobre certificado verificado
test_certify.py         verdade conhecida + 6 mentiras que devem ser rejeitadas
exp01.py                experimento 01, baseline vs campeão
```

## Rodar

```bash
python3 -m venv .venv && .venv/bin/pip install numpy scipy
.venv/bin/python test_certify.py
.venv/bin/python exp01.py
```

## Camada de códigos: o resultado honesto

Testamos o alvo que o critério indicava — `A2(n,d)` — e o resultado foi
negativo, medido:

| Pergunta | Resposta |
|---|---|
| Verificação barata e exata? | sim (todos os pares) |
| Minha busca alcança o ótimo? | **não**: [17,8,5] vs [17,8,6] provado |
| A construção clássica (QR, 1970) ganha? | **sim**, e é ótima (Griesmer) |
| Há buraco na tabela linear? | **não**: 105 pares (n,k), 0 buracos |

Ou seja: na região varrida **não existe recorde possível**, e minha busca fica
abaixo do estado da arte de 1970. Ver [`docs/03`](docs/03-tabela-de-codigos.md).

O que fica: verificador de código validado contra Hamming [7,4,3] (16
palavras), β-verificação dupla (dois algoritmos independentes concordam), e a
implementação correta do QR [17,8,6] pelo método do idempotente.

Ver também [`docs/02`](docs/02-como-auditar-um-verificador.md) — as cinco
perguntas para não ser enganado por um "PASSOU".

## Exp04/05: tabu search e o bug da semente

O tabu (bitsets, O(N) por palavra) sobe A2(17,6) de 139 para 155. Com a semente
QR **correta** ([18,9,6], 512 palavras) ele não acha 513 em 45 s × 3 sementes:

| alvo | achado | publicado |
|---|---|---|
| A2(17,6) do zero | 155 | ≥ 260 |
| A2(17,6) semente QR | 256 | ≥ 260 |
| A2(18,6) semente [18,9,6] | 512 (empatou) | ≥ 512, ≤ 673 |

**Bug corrigido e documentado**: o QR de comprimento 17 tem dimensão **9**, não
8. O idempotente `e_Q` inclui `(x-1)` indevidamente (|Q|=8 é par), e eu
trabalhava com um subcódigo de 256 palavras. Corrigido por busca de coset, sem
fatorar polinômios: `[17,9,5]` e estendido `[18,9,6]`, ambos verificados.

Ver [`docs/04`](docs/04-tabu-e-o-bug-da-semente.md) — R18: antes de concluir
que o buscador não melhora, verifique que o ponto de partida é o que você
pensa que é.

## Exp06/07: o veredito que quase mentiu

Três frentes contra `A2(17,6) ∈ [260,340]` e `A2(18,6) ∈ [512,673]`:

**Construções independentes** (lexicódigo, Gray, QR, BCH): nenhuma supera o
publicado. Todas são **lineares**, e o recorde de 260 é não-linear.

**Extensão por palavra extra**: fixado um `[17,8,6]`, procurei palavras
adicionáveis. Resultado exato, vetorizado:

```
base QR       [17,8,6]: admissiveis = 0
base lexicode [17,8,6]: admissiveis = 0
```

**Dois bugs corrigidos**, o segundo mais importante que o primeiro:

1. O MIS devolvia conjunto não-independente (248 palavras onde o máximo era
   ~4). Corrigido, com autovalidação do resultado.
2. **O veredito ignorava o verificador.** A saída foi literalmente:

```
codigo final: 504 palavras -> INVALID dmin=2
MELHOR: 504 -> RECORDE! supera 260
```

O verificador disse INVALID e a conclusão disse RECORDE, porque a comparação
não consultava `vv.status`. Um pipeline pode verificar corretamente e ainda
assim mentir na apresentação. Se eu tivesse lido só a segunda linha, teria
anunciado um recorde de 504 num problema cujo upper bound é 340.

Ver [`docs/05`](docs/05-a2-17-6-tres-bugs.md).

## Próximo

O certificado precisa de um objeto mais forte que cliques: SDP/Lovász com
dual racional factível, ou Sherali–Adams nível k. **A máquina não muda; o
objeto muda.**
## Por que n=16 fica em 260: o ingrediente não existe

O paper é **five-coordinate switching**: escolhe-se `K` de peso 6 em `ker H`
(na primeira metade), `T` = 5 pontos de `K`, e o mapa cíclico em `Z/5Z`

    f(∅)=0,  f({a})=a+1,  f({a,a+1})=a+2,  f({a,a+2})=a+3

isto dá `|C| = M + M/32`. Para n=16, `M = 256` ⇒ `|C| = 264`, se existisse `K`.

**Medido, exaustivo:** em m=3, `ker H = RM(1,4)` — linear, rank 5, espectro
`{0:1, 8:30, 16:1}`, Griesmer tight (`8+4+2+1+1 = 16`). Peso mínimo **8**.
Não existe palavra de peso 6 ⇒ **`K` não existe** ⇒ a família uniforme é vazia
em n=16. Medido também para m=4..7 (existe em todos, `48/992/20160/341376`), o
que localiza o limiar `m ≥ 5` do paper como **estrutural**.

### Mas "sem K" não basta: varri todos os 4368 T

Sem exigir `K`, testei todo `T ⊆ [16], |T|=5` no esquema cíclico, por força bruta:

```
4368 casos:  |C| = 264 em todos  ·  dmin = 4 em todos  ·  zero sobreposições
violações:   sigma×sigma (cond 1)   e   Dbar×N\E (cond 3)
```

Em n=16 os dois obstáculos que `K` e a *cap condition* existem para evitar estão
**ambos ativos em todo T**. A condição (2) do Lemma 2.2 nunca falha — coerente
com o argumento do IAS (`|∩Ag| = 8+c ≥ 9`).

### E com deleted ancestors? Custo 38, não 3

A pergunta que o paper **não** cobre (Seção A: *"do NOT cover additional optional
switches, deleted ancestors, or other hole sets"*): quantas palavras eu

    |C| = 264 − (deleções forçadas)

cenas. Precisa de ≤ 3. Medido em todos os 4368 T:

```
deleções mínimas:  {38: 1152,  40: 1680,  44: 1536}
melhor:  T = (0,1,2,5,8) → |A3| = 8, vertex cover = 30, união = 38
         |C| = 264 − 38 = 226
```

**38 ≫ 3. O esquema cíclico em n=16 é estruturalmente inviável, não um caso que
faltou orçamento.** Para comparação, o 260 do paper é uma construção geométrica
completamente diferente (72 switches + 4 buracos), não esta.

Ver [`docs/14`](docs/14-teto-do-modelo-de-grauman.md) e [`docs/15`](docs/15-five-coordinate-em-m3.md).

## O teto do modelo de Grauman é 260 — e a razão é exata

`Ker_tr(N)` (kernel de tradução do NR geométrico) tem **32 elementos, dim 5**:
`0`, `J`, e **30 de peso 8** — que são `RM(1,4)` menos as constantes, com
`dmin 8`. Grauman usou **dois** deles. Havia 30.

Medido: `|D| = 4` é o máximo.

```
|D| = 2  (0,J + 0 peso-8):  |E4| = 40   domínios vazios = 0
|D| = 3  (0,J + 1 peso-8):  |E4| = 56   domínios vazios = 0
|D| = 4  (0,J + 2 peso-8):  |E4| = 72   domínios vazios = 0   <-- o paper
|D| = 5  (0,J + 3 peso-8):  |E4| = 88   domínios vazios = 1   <-- morre
```

Um terceiro buraco esvazia o domínio de alguma palavra pela condição (2) do
Lemma 2.2: `f(u)` teria de estar na interseção de quatro conjuntos de 12
coordenadas com interseção vazia. **UNSAT trivial.**

Isso fecha o eixo "mais buracos no kernel" — que é uma das perguntas abertas
da Seção 9 do paper.

### O erro de método que quase custou o resultado

`exp38`/`exp41`/`exp43` concluíam "sem solução" a partir de **timeout**.
Timeout não é UNSAT. A separação veio ao rodar o solver com o `f` do paper
como *assumptions*:

```
Cadical153: SAT em 0.04 s     Glucose4: SAT em 0.03 s
```

Isso provou CNF correto e solver correto — o problema era puramente busca.
Sem esse teste eu teria reportado UNSAT para uma instância satisfatível.

> Valide a ferramenta de busca no caso de solução conhecida antes de usá-la
> para decidir o caso desconhecido.

Ver [`docs/14`](docs/14-teto-do-modelo-de-grauman.md).

## Reprodução do (16, 260, 5) de Grauman

Reconstruí o código de 260 palavras a partir da Seção 8 e da Tabela 3 do
paper (Zenodo 24542887), e o enumerador de pesos bate peso a peso:

```
|N| = 256  dmin 6   enums {4:20, 6:48, 8:120, 10:48, 12:20}      == paper
|E| = 72   |O| = 72   |C| = 260   dmin 5
enums de C: {5:20, 6:48, 7:16, 8:90, 9:16, 10:48, 11:20, 16:1}  == paper
```

**Medido: 0 palavras a distância ≥ 5 de todas as 260** — o código é
saturado. `A(16,5) ≥ 261` não sai por adição; só por troca.

### O caminho que não funcionou (e por quê)

| Exp | Método | Resultado |
|---|---|---|
| `exp36` | switching com máscara global | 256, zero buracos |
| `exp37` | switching por palavra (`f(w)` heurístico) | dmin 4, tudo descartado |
| `exp38` | SAT das condições (Lemma 2.2) | não terminou em 200 s |
| `exp39` | guloso + reparo | não convergiu |
| `exp40` | **Tabela 3 do paper** | **260, dmin 5, enumerador exato** |

A escolha de `f` depende de geometria finita (retas de AG(2,4), involução,
Tabela 3) — não de fórmula fechada. Ler o paper foi o ponto de virada.

Ver [`docs/13`](docs/13-grauman-260-reproduzido.md).

## A2(17,6) não cede a busca — e nove bugs de verificação

Nove famílias de busca distintas param em **256**:

| Experimento | Método | Melhor |
|---|---|---|
| `exp30` | grafo-5 bipartido, greedy | 147 |
| `exp31` | dois códigos, dmin 6 + cruzada 5 | 256 (alavancagem 1.0) |
| `exp32` | 10 operadores × 8 mundos × 84 gerações | 256 |
| `exp34` | tabu com contabilidade verificada | 81 |
| `exp35` | A₂(16,5) com semente Preparata | 256 |

**Álgebra bate busca** neste problema, por larga margem.

### A redução exata

> `A₂(17,6) ≥ N` ⟺ existe `D ⊆ F₂¹⁶` com `dmin(D) ≥ 5`, `|D| = N`, e o grafo
> dos pares a distância **exatamente 5** bipartido.

Simplifica para: maximizar `|C₀|+|C₁|` com `dmin(C₀), dmin(C₁) ≥ 6` e
`dist(C₀,C₁) ≥ 5`.

### Por que a família linear trava em 256 (teorema, não falha de busca)

Se `D` é **linear** com `dmin ≥ 5`, o grafo-5 é bipartido automaticamente
(`f(x) = peso(x) mod 2`). Então todo `[16,k,≥5]` linear dá `(17, 2^k, 6)`.
Griesmer **não** proíbe `[16,9,5]`: `5+3+2+1+1+1+1+1+1 = 16 = n`, exatamente no
limite (correção de 2026-12-16; a soma `17` escrita antes tinha o termo
`⌈5/4⌉ = 2` errado, quando `⌈5/8⌉ = 1` é o que entra em `i = 3`). O que Griesmer
exclui é `[16,9,6]` e `[16,10,5]`. Portanto **o teto `2⁸ = 256` da família linear
não está provado por Griesmer** — depende de `[16,9,5]` não existir, o que é
questão separada (ver `docs/12`).

Delsarte medido: `A₂(16,5) ≤ 426`, `A₂(17,6) ≤ 426`. O espaço entre 256 e 426
é onde 260 viveria.

### Os nove bugs e as três classes

### Estado da frente de cosets de RM(1,4) (medido 2026-12-16)

| Exp | O que mediu | Resultado |
|---|---|---|
| exp59 | 512 translacoes de N | todas `dmin=6`; **nenhuma** admite `|D|=5` |
| exp63 | `omega(Cay(F2^16/RM(1,4)))` exato (Tomita, 2135 nos, 1,2 s) | **`omega=8`** => `|C|<=32*8=256`, `dmin=5`; atinge 256 |
| exp64 | `|K(x)|` para toda palavra fora de C | `|K|>=2` em 65276 => **1-por-2 impossivel** |
| exp65 | k-por-(k+1) para k=2,3 | **impossivel** (30728 S, 0 com pool >=4) |
| exp67 | hierarquia de subcodigos j=5..1 (591 s) | 256, 256, 200, 256, 162; **nada supera 260** |

Detalhe do `exp67` (v2, todos os controles OK: `j=5` reproduz 256 e todo nivel da
`dmin>=5`; falha apenas em "supera 260", que e' o resultado honesto):

| j | cosets | \|D\| | densidade | omega | \|C\| | dmin |
|---|---|---|---|---|---|---|
| 5 | 2048 | 476 | 0,232 | 8 | 256 | 6 |
| 4 | 4096 | 2069 | 0,419 | 16 | 256 | 5 |
| 3 | 8192 | 5913 | 0,700 | 25 | 200 | 5 |
| 2 | 16384 | 13971 | 0,847 | 64 | 256 | 5 |
| 1 | 32768 | 30286 | 0,923 | 81 | 162 | 5 |

Densidade subindo de 0,232 a 0,923 enquanto `|C|` NAO sobe: o grafo adensa bem mais
rapido que o clique. Essa e' a razao estrutural do teto — nao e' falta de busca.

Teorema: **se `omega = 8`, nenhuma uniao de cosets de `RM(1,4)` passa de 256**.
A familia de cosets fecha em 256 e `A(16,5) >= 261` exige estrutura fora dela.

| Classe | Assinatura | Defesa |
|---|---|---|
| Sentinela colide com o teste | `dmin=99` (vazio) passa em `>= 6` | sentinela impossível de satisfazer a condição |
| Contabilidade sem autoteste | incremental diverge do real | `autoteste()` contra força bruta |
| Limite silencioso | "falhou" quando é "não testei" | separar infactível / timeout / truncado |

O mais instrutivo: `np.fill_diagonal(D[:, :ch.size], 99)` zerava a diagonal só
do primeiro bloco — para `s>0` a diagonal cai em `D[i, s+i]`, e `D[i,i]=0`
contaminava o mínimo. **Preparata (`dmin=6`) era reportado com `dmin=0`.**
Estava em quatro arquivos, mesma linha copiada.

Nenhum dos nove foi achado por revisão de código — todos por verificador
independente. E em três casos o verificador acusou **código correto como
errado**, o que foi o que revelou o bug no próprio verificador.

> Um verificador que nunca falha não é verificador, é decoração.

Ver [`docs/12`](docs/12-a2-17-6-nao-cede.md).

## A lei do 256 era otimalidade — e otimalidade gera um invariante novo

Passei a sessão provando `|A| + |B| = 256` com cliques, ILP e absorção. Tudo
funcionou e tudo era **desnecessário**. A prova tem quatro linhas:

> Seja `C` ótimo (`|C| = A₂(n,d)`), `A ⊆ C`, e `B` com `dmin(B) ≥ d` e
> `dist(B,A) ≥ d`. Então `A ∪ B` é código ⇒ `|A|+|B| ≤ A₂`. E `C \ A` é
> admissível ⇒ `|B| ≥ |C|−|A|`. Logo **`|A|+|B| = A₂(n,d)` para todo `A ⊆ C`**.

O conteúdo: *num código ótimo, nenhum buraco pode ser preenchido melhor do que
pela própria parte removida.* Nada especial em 256.

E o mecanismo em uma linha: se `w` é admissível para `A ⊆ P` e `w ∉ P`, então
`P ∪ {w}` teria 257 palavras `> A₂(16,6)`. **Todo admissível já está em `P`.**
Medido: com `A` de 240 palavras, candidatos fora de `P` = **0**.

### O invariante que sobra

    f(A) = A₂(n,d) − (|A| + |B|max)

  - `f(A) ≥ 0` sempre (pois `A ∪ B` é código) — **provado**
  - `f(A) = 0` ⇔ `A` cabe em algum código ótimo — **provado**
  - `f(A) > 0` ⇒ `A` não está em nenhum ótimo — **certificado sem enumeração**

Medido (`exp29b`, 14/14 casos com `f > 0`):

```
k= 16, +3 palavras fora de P: |A|=19  |B|max= 63  total= 82  f=+174
k= 32, +3 palavras fora de P: |A|=35  |B|max= 59  total= 94  f=+162
k= 64, +3 palavras fora de P: |A|=67  |B|max=102  total=169  f= +87
k= 96, +3 palavras fora de P: |A|=99  |B|max=106  total=205  f= +51
k=128, +1 palavra  fora de P: |A|=129 |B|max=113  total=242  f= +14
```

Uma palavra fora de `P` destrói 14 unidades de extensibilidade; três, até 179.

E o teto **não** é o tamanho do código que contém `A`: para `C' ⊂ P` com
`|C'|=128` (não-ótimo), o total é 256, não 128 — delta `+128` em todos os casos.

Ver [`docs/11`](docs/11-a-lei-era-otimalidade.md).

## Prova verificável: certificado de cliques

A lei do 256 passou de "medida" a **provada para r <= 16**, sem lema universal:

```
Se o grafo dos candidatos (aresta quando dist < 6) é coberto por r cliques,
então α <= r  — um independente usa no máximo 1 vértice por clique.
```

Certificado verificado por força bruta (todo bloco é clique, todos os vértices
cobertos):

```
r= 1:  17 cands,     1 cliques,  cobertura= 1 == r   OK
r= 2:  34 cands,     2 cliques,  cobertura= 2 == r   OK
r= 4:  68 cands,   256 cliques,  cobertura= 4 == r   OK
r= 8: 136 cands,  2123 cliques,  cobertura= 8 == r   OK
r=16: 272 cands,  6507 cliques,  cobertura=16 == r   OK
```

Com `B = R` (α >= r), segue α = r e |A|+|B| = 256. Para r=32 o gerador de
cliques foi truncado (cobertura 35) — declarado inconclusivo, não como falha.

Ver [`docs/10`](docs/10-certificado-de-cliques.md).

## Uma prova que caiu

Tentei transformar a lei do 256 em teorema. A cadeia de lemas parecia sólida e
o `exp20` passou nos três primeiros. Mas eu tinha deixado **um lema sem teste**:

```
L4. se dist(u,v) >= 6 então N4(u) ∩ N4(v) = ∅
```

Enumeração total (`exp22`): **falso**, 1280 grupos de diâmetro 8. Meus 1054
pares amostrados não viam a violação porque ela exige pares específicos —
amostra de 2^32 não valida lema universal.

O que sobrou é mais honesto e mais forte: **cobertura total** para os casos
viáveis (`exp23`):

```
r=1:    256/256 subconjuntos      alpha = 1  ·  candidatos == união C(x)
r=2:  32640/32640 subconjuntos    alpha = 2  ·  candidatos == união C(x)
```

`C(x) = {x} ∪ esfera-1(x)` tem 17 palavras e diâmetro 2, logo contribui no
máximo 1 para B. É o argumento certo — por elemento, não por conjunto N4.

Ver [`docs/09`](docs/09-uma-prova-que-caiu.md).

## O verdict: a camada que pode mentir mesmo com tudo certo

Quatro vezes nesta sessão o cálculo estava certo e a conclusão estava errada,
sempre por uma métrica isolada decidindo:

```
exp07: "RECORDE! 504"          -> era INVALID dmin=2
exp12: "CONTROLE FECHADO"      -> dmin 6 mas 64 palavras (alvo 256)
exp15: "248 compatíveis"       -> filtro errado; correto era 0
exp18: "sobrevive até r=24"    -> loop parou em r=9
```

O verificador estava certo nas quatro. Quem mentia era o código que decidia.
`evolve_lab/verdict.py` fecha isso: um veredito é uma lista nomeada de
condições, e só declara sucesso se **todas** passarem, ecoando cada valor medido.

```
[OK ] verificador VALID
[OK ] dmin >= d exigido
[FALHA] tamanho >= 260
=> NAO FECHADO: falhou em tamanho >= 260
```

`test_verdict.py` reproduz a condição exata dos quatro bugs e exige recusa.
Ver [`docs/08`](docs/08-o-verdict.md).

## A lei do 256: por que sete negativos eram um fato aritmético

`A2(17,6) >= 260` com dmin 6. Todo código linear tem tamanho `2^k`:

```
2^8 = 256  <  260  <  512 = 2^9
```

**Nenhum código linear de comprimento 17 atinge 260.** O teto de lexicódigo, QR,
BCH, `[I_k|A]` e de qualquer extensão deles é 256 — por estrutura, não por
esforço. Família Z4+Gray também não escapa: `4^k`, e `4^4 = 256 < 260 < 1024`.

**O controle de n=16 foi fechado por construção algébrica:**

```
Preparata estendido (m=3, GF(8), x^3+x+1):  256 palavras, dmin=6, VALID
razao gerador/otimo = 1.0000
```

Condições: |X|,|Y| pares, `sum X = sum Y`, `sum X^3 + (sum X)^3 = sum Y^3`.

**Teto do verificador (LP de Delsarte):**

```
A2(16,6)   [256,256]     LP = 256.0000   TIGHT
A2(17,6)   [260,340]     LP = 425.5584   folga 165
```

Em n=16 o certificado é exato; em n=17 o gargalo é o gerador, não o bound.

**A lei medida (exp17, 130 casos, zero violações):**

```
|A| + |B| = 256   para todo A contido em Preparata
r=1 -> |B|=1   r=2 -> |B|=2   r=3 -> |B|=3   r=4 -> |B|=4
```

Preparata tem raio de cobertura 4, então remover uma palavra libera exatamente
uma nova a distância >= 5. O total fica travado em 256. **A rota 260 exige um
A fora da órbita de Preparata** — não basta ser não-linear.

Ver [`docs/07`](docs/07-a-lei-do-256.md) e [`docs/06`](docs/06-o-teto-algebrico.md).

## Precedente histórico