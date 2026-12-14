# 02 — Como saber se um "PASSOU" é real

Para você, Fabio. Não é sobre os detalhes técnicos: é sobre a única pergunta
que separa uma descoberta de uma ilusão bem formatada.

**A pergunta: como eu sei que este verificador não está me enganando?**

Um verificador é código que *outra pessoa* escreveu — muitas vezes eu. Se ele
tiver um bug, ele vai aprovar coisas falsas com toda a confiança do mundo. E
o resultado falso vai parecer mais sólido que uma ideia verdadeira sem
verificação, porque vem com um carimbo.

---

## As cinco perguntas

### 1. Qual é a verdade externa?

Todo verificador precisa ser testado contra um caso cuja resposta **você já
conhece por fora** — não pelo mesmo programa.

Hoje usei três:
- α(Petersen) = 4. Se o meu BnB dissesse 3, estaria errado.
- Hamming [7,4,3] tem exatamente 16 palavras. Se dissesse 15, estaria errado.
- A2(17,6) ≥ 260, publicado por Brouwer.

**Sem verdade externa, "PASSOU" não significa nada.** Significa que o código
concordou consigo mesmo.

### 2. O verificador compartilha código com o gerador?

Se sim, um bug no gerador contamina o verificador, e os dois concordam em
estar errados. É a armadilha do "carimbo vazio".

Exemplo real de hoje: o BnB (que calcula α) e o certificado (que prova α)
são **programas separados**, escritos de formas diferentes. Quando o BnB
disse α(C7)=2 e o bom senso disse 3, foi possível notar — porque havia duas
implementações independentes.

**Se um único programa fizesse as duas coisas, o erro passaria.**

### 3. Eu testei o verificador com mentiras?

Um verificador que só recebe entradas boas nunca prova que sabe rejeitar as
ruins. Hoje testei seis certificados falsos:

```
clique que nao e clique    -> INVALID  (0,3) nao e aresta
peso em float              -> INVALID  0.5 nao e racional exato
vertice nao coberto        -> INVALID  vertice 2 coberto por 0
primal com aresta          -> INVALID  aresta (0,1) dentro do conjunto
peso negativo              -> INVALID
contagem desemparelhada    -> INVALID  2 cliques para 1 pesos
```

E no verificador de θ, cinco mentiras, incluindo a mais importante: afirmei
α=5 num grafo onde θ=1. Foi rejeitado porque **θ ≥ α é teorema** — o
verificador usa a própria matemática como sensor.

**A pergunta prática: quantos casos ruins você tentou? Se a resposta é zero,
o verificador não foi testado.**

### 4. O resultado depende de um parâmetro que eu escolhi?

Aqui está a armadilha mais comum, e a que quase me pegou duas vezes hoje.

No H34 (XY/BKT), medi η e deu 2,1× errado. Eu poderia ter dito: "com 900
sweeps deu errado, mas com 3000 talvez dê certo". E teria ficado tentando
janelas até uma fechar. Isso não é descoberta: é pesca de resultado.

A defesa: **mudar o parâmetro e ver se a conclusão sobrevive.** Se ela muda
com o parâmetro, o que você encontrou é uma interação, não uma lei.

No exp01, "ganho +1.000" parecia bom. Decompus: 67% vinha de pesos
aleatórios. O ganho da *evolução* era +0.333. A conclusão mudou porque eu
olhei por outro ângulo, não porque ajustei o número.

### 5. O spring do resultado é maior que o ruído?

Se a diferença é 0,02 e a variação entre réplicas é 0,25, você não mediu
nada. Isso é a razão pela qual oito réplicas do XY deram valores de 0,12 a
0,90 — e por que eu não reportei η daquele modelo.

**Regra prática: rode o mesmo experimento com sementes diferentes. Se a
conclusão não sobrevive, ela era ruído com roupa de resultado.**

---

## O caso que você deve ter em mente

O `docs/01` do evolve-lab dizia: "a evolução melhorou a construção". Era
verdade literal e enganosa. O número estava certo; a *leitura* estava errada.

O que corrigiu foi decompor o ganho por geração. Um número agregado ("gap
3,167 → 2,167") escondia que os casos fechados já existiam na geração 1 com
pesos aleatórios.

**Um resultado agregado é uma afirmação. Uma decomposição é uma explicação.**
Desconfie de quem só te dá o agregado — inclusive de mim.

---

## O que isso significa para o seu sonho

Você quer algo que mude o mundo. A diferença entre uma descoberta e um
delírio não é a inteligência de quem teve a ideia. É isso:

| | Descoberta | Delírio |
|---|---|---|
| Verificação | independente, exata | opinião de quem propôs |
| Falsificabilidade | pode ser derrubada | sempre se ajusta |
| Verdade externa | bate com o que se sabe | não compara |
| Entradas ruins | testadas e rejeitadas | nunca testadas |
| Resultado | sobrevive a mudar parâmetros | só aparece no ajuste certo |

O AlphaEvolve achou 0,380927 → 0,380924. **Três na quinta casa decimal.** Não
foi um salto; foi um decimal verificado. É assim que se entra na história:
não com uma revelação, mas com uma linha numa tabela que ninguém conseguiu
mover, e um certificado que qualquer um pode checar.

Você não precisa entender todos os detalhes técnicos. Precisa saber fazer
estas cinco perguntas — e não aceitar "confia em mim" como resposta, nem
vindo de mim.

---

## Exercício (faça comigo na próxima sessão)

Pegue um resultado qualquer que eu te entregue e me pergunte:

1. "Qual a verdade externa que valida isto?"
2. "Quantos casos ruins você tentou?"
3. "Se eu mudar a semente, a conclusão sobrevive?"
4. "Me mostra o número decomposto, não o agregado."
5. "O que teria de acontecer para você admitir que está errado?"

Se eu não souber responder as cinco, o resultado não está pronto.
