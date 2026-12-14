# Dados

| Arquivo | O que é | Origem |
|---|---|---|
| `hev_ictv_resumo_download.csv` | Tabela gerada no download: tamanho e nº de letras fora de ACGT de cada genoma | `scripts_obtencao/baixar_hev.py` |
| `hev_ictv_48.fasta` | 48 genomas completos de referência de subtipos do HEV (7.083 a 7.318 nt) | GenBank, pelos acessos da Tabela 1 de Smith et al. (2020); baixados com `scripts_obtencao/baixar_hev.py` em 4 nov 2026 |
| `ictv_HEV_reference_seqs_May_2020.fst` | Alinhamento dos genomas de referência do HEV (51 sequências; usamos 48) | ICTV, grupo de estudo do *Hepeviridae*: https://ictv.global/node/3089 (baixado em 7 dez 2026) |
| `dengue4_17.fasta` | 17 sequências do gene E do dengue-4 (1.485 nt) | Pacote R `treespace` (`DengueSeqs`); exportado com `scripts_obtencao/dengue_treespace.R` |
| `dengue4_mcc.nwk` | Árvore de referência MCC (BEAST) do dengue-4 | Pacote R `treespace` (`DengueBEASTMCC`) |

Observações:

- Os nomes no FASTA do HEV seguem o padrão `<subtipo>_<acesso>`, por exemplo `1a_M73218`.
  Quando o subtipo não foi determinado, aparece como `-nd`, por exemplo `3-nd_LC260517`.
- A entrada 3d da tabela do ICTV ficou de fora porque só tem a ORF2, não o genoma completo.
- 16 dos 48 genomas têm letras ambíguas (fora de ACGT). O pior caso tem 28 em 7.242 posições.
  Na sequência original, essas letras ficaram como publicadas.
- As sequências foram usadas como publicadas, com as regiões não traduzidas das pontas. 35 dos 48
  genomas terminam em uma cauda poli-A de 5 ou mais adeninas (a maior tem 35), que não aparece no
  alinhamento do ICTV. O passo 3 testa o efeito de retirá-las.
- O GenBank guarda os vírus de RNA no alfabeto do DNA (cDNA), com T no lugar de U.
- O alinhamento do ICTV tem 3 sequências a mais que o nosso conjunto (`7_KT818608`, `8a_KX387866`
  e `8a_KX387867`). Elas são ignoradas.

Referências:

- Smith, D. B. et al. (2020). Update: proposed reference sequences for subtypes of hepatitis E virus
  (species *Orthohepevirus A*). *J. Gen. Virol.* 101(7):692–698.
- Lanciotti, R. S. et al. (1997). Molecular evolution and phylogeny of dengue-4 viruses. *J. Gen. Virol.* 78:2279–2286.
- Sweeten, A. (2019). *Accurate alignment-free inference of microbial phylogenies*. Dissertação de mestrado, Simon Fraser University.
