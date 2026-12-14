# Codificação binária das bases e filogenia por NCD (HEV)

Este repositório testa se **recodificar as bases do DNA antes de comprimir** muda a qualidade
das árvores filogenéticas obtidas pela distância de compressão normalizada (NCD).

- **Código purina-pirimidina (PP):** cada base vira 4 bits, de modo que as purinas (A, G) fiquem
  parecidas entre si e as pirimidinas (C, T) também: A=`0000`, G=`0001`, C=`1110`, T=`1111`.
- **Código neutro (controle):** também 4 bits por base, mas sem estrutura química:
  A=`0001`, C=`0010`, G=`0100`, T=`1000`. Qualquer troca de base muda 2 bits.
- Cada código é gravado de duas formas: **texto** (um caractere `0`/`1` por bit) e
  **bits** (bits reais, 2 bases por byte).

Dataset principal: os 48 genomas de referência do vírus da hepatite E (ICTV, Smith et al. 2020).
Conferência do pipeline: dengue-4 (17 sequências do gene E, mesmo conjunto do snacc).
Compressores e parâmetros iguais aos do artigo submetido ao BSB 2026 (bzip2, zstd, brotli e PPMd,
sem o IRR-C). Métodos de árvore: NJ, UPGMA e *complete linkage*.

**Relatório completo:** [`relatorio/relatorio_codificacao_ncd.pdf`](relatorio/relatorio_codificacao_ncd.pdf).
**Resumo dos números:** [`RESULTADOS.md`](RESULTADOS.md).

## Como rodar

Python 3.10 ou mais novo.

```
pip install -r requirements.txt
python rodar_tudo.py
```

Primeiro rodam os testes automáticos; se algum falhar, a análise para. Depois rodam os passos
0, 1, 2 e 4. As matrizes NCD já calculadas estão em `saidas/` e são reaproveitadas, então tudo leva
cerca de 1 minuto. Para recalcular do zero, apague a pasta `saidas/`: com 2 núcleos, leva uns 15 minutos.

Os passos de sensibilidade não estão no `rodar_tudo.py`. O passo 3 leva cerca de 40 minutos:

```
python scripts/passo3c_simetrizacao.py
python scripts/passo3_sensibilidade.py
```

Para regerar o relatório, rode `pip install -r requirements-relatorio.txt`, depois
`python relatorio/fig.py`, `python relatorio/tabelas.py` e `python relatorio/montar.py`,
e compile `relatorio/relatorio_codificacao_ncd.tex` com `pdflatex`. Todos os números do texto
vêm dos arquivos em `saidas/`; nenhum é digitado à mão.

## Passos

| Script | O que faz | Saída |
|---|---|---|
| `passo0_arvore_referencia_hev.py` | Árvore de referência do HEV: NJ com distância de Jukes-Cantor sobre o alinhamento do ICTV, com 1000 réplicas de *bootstrap* | `saidas/referencia_hev/` |
| `passo1_calibracao_dengue.py` | Conferência no dengue-4 contra os números do snacc com os rótulos corrigidos | `saidas/dengue/` |
| `passo2_hev.py` | 5 codificações × 4 compressores × 3 métodos = 60 árvores, mais o *jackknife* | `saidas/hev/` |
| `passo3_sensibilidade.py` | Refaz as árvores NJ mudando um item por vez: separador, nível dos compressores, genomas sem a cauda poli-A. Guarda RF e NCD(x,x) | `saidas/hev/sensibilidade_nj.json` |
| `passo3c_simetrizacao.py` | NJ com a matriz simetrizada pela média, em vez do mínimo | `saidas/hev/sensibilidade_simetrizacao_nj.json` |
| `passo4_verificacoes.py` | Conferências independentes (NCD recalculada do zero, RF com DendroPy, NJ próprio, rótulos, alinhamento), sensibilidade da referência, árvores sorteadas, k-mers tipo Mash, teste de deslocamento, NCD > 1 e assimetria | `saidas/verificacoes.json` |

Módulos usados pelos passos:

- `scripts/codificacao.py`: as cinco codificações (`original`, `pp_texto`, `pp_bits`, `neutro_texto`, `neutro_bits`).
- `scripts/ncd.py`: compressores e matriz NCD (separador `$` e simetrização por `min(d_ij, d_ji)`, como no BSB;
  nas formas em bits, o separador é o byte `0xAA`, porque `$` = `0x24` coincide com o par "CG" do código neutro).
- `scripts/experimento.py`: matriz em cache, árvore, métricas e *jackknife*.
- `scripts/ncdlib.py`: árvores, Newick, RF e quartetos. Reaproveitado da reanálise do artigo do BSB.

## Saídas principais

- `saidas/hev/resultados.csv`: uma linha por árvore, com estas colunas:
  - `RF`, `nRF`: ramos diferentes da referência; nRF = RF/90.
  - `RF_suporte`: quantos dos 35 ramos da referência com *bootstrap* ≥ 70% a árvore perdeu.
  - `quartetos`: fração dos grupos de 4 genomas com arranjo diferente da referência.
  - `nRF_jack_media`: nRF médio tirando um genoma de cada vez.
  - `NCD_xx`: NCD média de cada genoma contra ele mesmo.
- `saidas/hev/comparacoes_pareadas.csv`: duas codificações comparadas réplica a réplica do *jackknife*.
- `saidas/hev/arvores/*.nwk`: as 60 árvores em formato Newick.
- `saidas/hev/matrizes/`: as matrizes NCD, no formato `NCD(a.txt,b.txt)=valor`.
- `saidas/hev/fasta_codificado/`: os FASTA modificados (formas em texto).

## Dados

Ver [`dados/README.md`](dados/README.md).

## Testes

```
python -m pytest -q testes
```

São 14 testes. Eles conferem os códigos de cada base, o número de bits entre bases, as letras
ambíguas, o empacotamento em bits (inclusive o último byte de genomas de tamanho ímpar), o separador
das formas em bits e os tamanhos; que a NCD calculada em paralelo é igual à direta; os quartetos
contra uma implementação de referência (e a recusa de árvores não binárias); o NJ recuperando uma
árvore conhecida; e o efeito de deslocamento da forma em bits.
