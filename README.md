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

## Próximo

O certificado precisa de um objeto mais forte que cliques: SDP/Lovász com
dual racional factível, ou Sherali–Adams nível k. **A máquina não muda; o
objeto muda.**