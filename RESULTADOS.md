# Resultados (HEV, 48 genomas)

O RF conta quantos ramos da árvore da NCD diferem da árvore de referência. 0 = topologia igual;
com 48 genomas o máximo é 90, e uma árvore sorteada dá em média 89,6.
Tabelas completas: `saidas/hev/resultados.csv` e o relatório em `relatorio/`.

## Conferência no dengue-4 (sequência original, NJ, máximo 28)

| | bzip2 | zstd | brotli | PPMd | lzma | gzip |
|---|---|---|---|---|---|---|
| este pipeline | 14 | 12 | 12 | 14 | 14 | 14 |
| snacc (rótulos corrigidos) | 14 | — | — | — | 10 | 12 |

## RF no HEV, NJ (entre parênteses: ramos com *bootstrap* ≥ 70% perdidos, de 35)

| codificação | bzip2 | zstd | brotli | PPMd |
|---|---|---|---|---|
| original | 30 (7) | 24 (5) | 34 (10) | 26 (4) |
| PP, texto | 30 (6) | 12 (2) | 32 (8) | 54 (17) |
| neutro, texto | 36 (10) | 20 (3) | 10 (0) | 56 (18) |
| PP, bits | 68 (25) | 68 (25) | 68 (25) | 68 (25) |
| neutro, bits | 70 (26) | 68 (25) | 68 (25) | 68 (25) |

## RF no HEV, UPGMA e complete linkage

| codificação | bzip2 | zstd | brotli | PPMd |
|---|---|---|---|---|
| **UPGMA** | | | | |
| original | 30 | 42 | 48 | 26 |
| PP, texto | 32 | 18 | 44 | 56 |
| neutro, texto | 40 | 26 | 26 | 64 |
| PP, bits | 68 | 68 | 68 | 68 |
| neutro, bits | 70 | 68 | 68 | 68 |
| **Complete** | | | | |
| original | 38 | 40 | 36 | 26 |
| PP, texto | 36 | 18 | 44 | 58 |
| neutro, texto | 46 | 24 | 22 | 68 |
| PP, bits | 66 | 66 | 68 | 66 |
| neutro, bits | 70 | 66 | 68 | 66 |

## Teste de deslocamento (forma em bits)

NCD entre o genoma 1a (M73218) e ele mesmo sem a primeira base:

| | bzip2 | zstd | brotli | PPMd |
|---|---|---|---|---|
| PP, texto | 0,36 | 0,01 | 0,10 | 0,87 |
| PP, bits | 0,96 | 1,01 | 1,00 | 0,97 |

Sem as duas primeiras bases, a forma em bits volta a 0,39 / 0,02 / 0,01 / 0,02.

## Sensibilidade (HEV, NJ; cada linha muda um item da configuração do BSB)

| variação | original | PP, texto | neutro, texto |
|---|---|---|---|
| bzip2, configuração do BSB | 30 | 30 | 36 |
| bzip2, simetrização pela média | 28 | 28 | 28 |
| zstd, configuração do BSB | 24 | 12 | 20 |
| zstd, sem separador | 40 | 16 | 20 |
| zstd, simetrização pela média | 26 | 12 | 14 |
| zstd, nível 19 | 24 | 14 | 20 |
| brotli, configuração do BSB (qualidade 11) | 34 | 32 | 10 |
| brotli, sem separador | 44 | 42 | 36 |
| brotli, simetrização pela média | 36 | 34 | 12 |
| brotli, qualidade 10 | 22 | 44 | 30 |
| brotli, qualidade 9 | 12 | 90 | 90 |
| PPMd, configuração do BSB (ordem 16) | 26 | 54 | 56 |
| PPMd, simetrização pela média | 26 | 48 | 46 |
| PPMd, ordem 8 | 26 | 88 | 88 |
| PPMd, ordem 32 | 26 | 54 | 56 |

Trocar o caractere separador (`$`, `#` ou quebra de linha) não mudou nenhum RF na sequência original.
O bzip2 nível 1 deu os mesmos valores do nível 9.

## Referência sem compressão

Distância de *k*-mers do tipo Mash com NJ, na sequência original: RF entre 18 e 28 (k de 8 a 16).
