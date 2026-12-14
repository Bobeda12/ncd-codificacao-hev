"""codificacao.py — transforma a sequência de DNA antes de comprimir.

Código purina-pirimidina (PP)
-----------------------------
Cada base vira um código de 4 bits em que as purinas (A, G) ficam parecidas
entre si e as pirimidinas (C, T) também:

    A = 0000   G = 0001   (purinas: diferem só no último bit)
    C = 1110   T = 1111   (pirimidinas: idem)

Assim uma transição (A<->G ou C<->T, a mutação mais frequente) muda 1 bit e
uma transversão muda 3 ou 4 bits: G<->T e C<->A mudam 3 (as transversões mais
comuns) e A<->T, G<->C mudam 4.

Letras ambíguas no código PP (forma texto):
    R (A ou G) = 000X     Y (C ou T) = 111X
    K (G ou T) = XXX1     M (A ou C) = XXX0
    qualquer outra (N, W, S, B, D, H, V) = XXXX

Código neutro (controle)
------------------------
Também 4 bits por base, mas toda troca de base muda exatamente 2 bits
(A=0001, C=0010, G=0100, T=1000). O arquivo cresce do mesmo jeito, mas
transição e transversão ficam iguais. Se o código PP melhorar a árvore e o
neutro não, a melhora vem da informação química; se os dois melhorarem, vem
da mudança de formato. No código neutro em texto, toda letra ambígua vira XXXX.

Duas formas de gravar cada código
---------------------------------
    "texto"   cada bit vira um caractere ASCII '0' ou '1' (4 bytes por base)
    "bits"    os bits viram bits de verdade (2 bases por byte)

Na forma "bits" não existe o símbolo X: qualquer letra fora de ACGT vira um
código de 4 bits que nenhuma base usa (0110 no PP, 0000 no neutro). Isso afeta
no máximo 28 de ~7.200 posições (0,4%) no HEV. O mesmo código completa o último
byte quando o número de bases é ímpar.
"""
from __future__ import annotations

PP = {"A": "0000", "G": "0001", "C": "1110", "T": "1111"}
PP_AMBIG = {"R": "000X", "Y": "111X", "K": "XXX1", "M": "XXX0"}
PP_N_BINARIO = "0110"

NEUTRO = {"A": "0001", "C": "0010", "G": "0100", "T": "1000"}
NEUTRO_N_BINARIO = "0000"

# nome curto -> descrição (ordem em que aparecem nas tabelas)
CODIFICACOES = {
    "original": "sequência como publicada (A, C, G, T e ambíguas)",
    "pp_texto": "código purina-pirimidina, cada bit como caractere '0'/'1'",
    "pp_bits": "código purina-pirimidina, bits reais (2 bases por byte)",
    "neutro_texto": "código neutro (controle), cada bit como caractere",
    "neutro_bits": "código neutro (controle), bits reais",
}


def _codigo_texto(base: str, tabela: dict, ambig: dict) -> str:
    if base in tabela:
        return tabela[base]
    if base in ambig:
        return ambig[base]
    return "XXXX"


def para_texto(seq: str, tabela: dict, ambig: dict | None = None) -> bytes:
    ambig = ambig or {}
    return "".join(_codigo_texto(b, tabela, ambig) for b in seq.upper()).encode("ascii")


def para_bits(seq: str, tabela: dict, codigo_n: str) -> bytes:
    """Empacota 4 bits por base, 2 bases por byte (a primeira base no meio byte alto).

    Se o número de bases for ímpar, o último meio byte recebe o código das letras
    ambíguas (codigo_n), para não virar uma base de verdade (0000 é A no código PP).
    """
    nibbles = [int(tabela.get(b, codigo_n), 2) for b in seq.upper()]
    if len(nibbles) % 2:
        nibbles.append(int(codigo_n, 2))
    return bytes((nibbles[i] << 4) | nibbles[i + 1] for i in range(0, len(nibbles), 2))


def codificar(seq: str, nome: str) -> bytes:
    """Devolve os bytes que vão para o compressor, para cada codificação."""
    seq = seq.upper()
    if nome == "original":
        return seq.encode("ascii")
    if nome == "pp_texto":
        return para_texto(seq, PP, PP_AMBIG)
    if nome == "pp_bits":
        return para_bits(seq, PP, PP_N_BINARIO)
    if nome == "neutro_texto":
        return para_texto(seq, NEUTRO)
    if nome == "neutro_bits":
        return para_bits(seq, NEUTRO, NEUTRO_N_BINARIO)
    raise ValueError(f"codificação desconhecida: {nome}")


def escrever_fasta_codificado(seqs: dict, nome: str, caminho: str) -> None:
    """Grava o FASTA modificado (só faz sentido para as codificações em texto)."""
    assert nome in ("original", "pp_texto", "neutro_texto")
    with open(caminho, "w", encoding="ascii", newline="\n") as f:
        for k, s in seqs.items():
            f.write(f">{k}\n{codificar(s, nome).decode('ascii')}\n")
