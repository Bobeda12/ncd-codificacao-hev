# Resultados (HEV, 48 genomas)

O RF conta quantos ramos da árvore da NCD diferem da árvore de referência. 0 = topologia igual;
com 48 genomas o máximo é 90, e uma árvore sorteada dá em média 89,5 (200 sorteios).
Tudo aqui sai dos arquivos em `saidas/`. O relatório completo está em `relatorio/`.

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
| neutro, bits | 68 (25) | 66 (25) | 68 (25) | 68 (25) |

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
| neutro, bits | 68 | 66 | 68 | 66 |

## Teste de deslocamento

NCD entre o genoma 1a (M73218) e ele mesmo sem a primeira base / sem as duas primeiras:

| | bzip2 | zstd | brotli | PPMd |
|---|---|---|---|---|
| original | 0,475 / 0,474 | 0,085 / 0,085 | 0,09 / 0,09 | 0,013 / 0,013 |
| PP, texto | 0,361 / 0,36 | 0,01 / 0,01 | 0,103 / 0,103 | 0,871 / 0,87 |
| neutro, texto | 0,508 / 0,508 | 0,008 / 0,01 | 0,037 / 0,039 | 0,881 / 0,88 |
| PP, bits | 0,961 / 0,383 | 1,0 / 0,009 | 1,005 / 0,01 | 0,97 / 0,022 |
| neutro, bits | 0,954 / 0,376 | 1,002 / 0,009 | 0,999 / 0,006 | 0,97 / 0,022 |

## Sensibilidade (HEV, NJ; cada linha muda um item da configuração do BSB)

Entre parênteses, a NCD média de cada genoma contra ele mesmo (ideal: 0).

| variação | original | PP, texto | neutro, texto |
|---|---|---|---|
| **bzip2**, configuração do BSB | 30 (0,47) | 30 (0,36) | 36 (0,51) |
| bzip2, separador `#` | 30 (0,47) | — | — |
| bzip2, separador quebra de linha | 30 (0,47) | — | — |
| bzip2, sem separador | 24 (0,47) | 30 (0,36) | 34 (0,5) |
| bzip2, sem a cauda poli-A | 24 (0,48) | 24 (0,36) | 28 (0,51) |
| bzip2, nível 1 | 30 (0,47) | 30 (0,36) | 36 (0,51) |
| bzip2, simetrização pela média | 28 | 28 | 28 |
| **zstd**, configuração do BSB | 24 (0,06) | 12 (0,01) | 20 (0,01) |
| zstd, separador `#` | 24 (0,06) | — | — |
| zstd, separador quebra de linha | 24 (0,06) | — | — |
| zstd, sem separador | 40 (0,0) | 16 (0,0) | 20 (0,0) |
| zstd, sem a cauda poli-A | 24 (0,06) | 12 (0,01) | 20 (0,01) |
| zstd, nível 19 | 24 (0,06) | 14 (0,01) | 20 (0,01) |
| zstd, simetrização pela média | 26 | 12 | 14 |
| **brotli**, configuração do BSB | 34 (0,06) | 32 (0,08) | 10 (0,03) |
| brotli, separador `#` | 34 (0,06) | — | — |
| brotli, separador quebra de linha | 34 (0,06) | — | — |
| brotli, sem separador | 44 (0,0) | 42 (0,0) | 36 (0,0) |
| brotli, sem a cauda poli-A | 40 (0,06) | 28 (0,07) | 10 (0,02) |
| brotli, qualidade 10 | 22 (0,06) | 44 (0,11) | 30 (0,07) |
| brotli, qualidade 9 | 12 (0,01) | 90 (0,76) | 90 (0,76) |
| brotli, simetrização pela média | 36 | 34 | 12 |
| **ppmd**, configuração do BSB | 26 (0,01) | 54 (0,87) | 56 (0,88) |
| ppmd, separador `#` | 26 (0,01) | — | — |
| ppmd, separador quebra de linha | 26 (0,01) | — | — |
| ppmd, sem separador | 26 (0,01) | 54 (0,87) | 46 (0,88) |
| ppmd, sem a cauda poli-A | 26 (0,01) | 52 (0,87) | 62 (0,88) |
| ppmd, ordem 8 | 26 (0,15) | 88 (0,98) | 88 (0,98) |
| ppmd, ordem 32 | 26 (0,01) | 54 (0,87) | 56 (0,88) |
| ppmd, ordem 64 | 26 (0,01) | 54 (0,87) | 56 (0,88) |
| ppmd, simetrização pela média | 26 | 48 | 46 |

Trocar o caractere separador não mudou nenhum RF. No PPMd, ordens acima de 16 produzem exatamente o mesmo
arquivo comprimido que a ordem 16 (pyppmd 1.3.3).

## NCD acima de 1 e assimetria

O brotli com PP em texto produz NCD de até 1,1651 e diferença de até 0,4301
entre NCD(x,y) e NCD(y,x). Detalhes em `saidas/verificacoes.json` (item 11).

## Referência sem compressão

Distância de *k*-mers do tipo Mash com NJ, na sequência original: 26 (k=8), 18 (k=10), 18 (k=12), 26 (k=14), 28 (k=16).
