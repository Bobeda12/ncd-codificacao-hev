"""Testes do pipeline de codificação. Rodar: python -m pytest -q testes"""
import itertools
import os
import random
import sys

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(AQUI, "..", "scripts"))
import codificacao as COD  # noqa: E402
import experimento as E  # noqa: E402
import ncd as NCD  # noqa: E402
import ncdlib as L  # noqa: E402


# ---------------- codificação ----------------
def test_codigo_pp_literal():
    assert COD.codificar("AGCT", "pp_texto") == b"0000000111101111"


def test_transicao_muda_1_bit_transversao_muda_3_ou_4():
    def bits(a, b):
        return sum(x != y for x, y in zip(COD.PP[a], COD.PP[b]))
    assert bits("A", "G") == 1 and bits("C", "T") == 1          # transições
    assert bits("G", "T") == 3 and bits("C", "A") == 3          # transversões comuns
    assert bits("A", "T") == 4 and bits("G", "C") == 4          # transversões raras


def test_codigo_neutro_toda_troca_muda_2_bits():
    for a, b in itertools.combinations("ACGT", 2):
        assert sum(x != y for x, y in zip(COD.NEUTRO[a], COD.NEUTRO[b])) == 2


def test_ambiguas_pp():
    assert COD.codificar("RYKMN", "pp_texto") == b"000X111XXXX1XXX0XXXX"
    assert COD.codificar("RN", "neutro_texto") == b"XXXXXXXX"


def test_empacotado():
    # A=0000 G=0001 -> 0x01 ; C=1110 T=1111 -> 0xEF
    assert COD.codificar("AGCT", "pp_bits") == bytes([0x01, 0xEF])
    # ímpar: o último meio byte recebe o código de ambígua (0110 no PP, 0000 no neutro)
    assert COD.codificar("T", "pp_bits") == bytes([0xF6])
    assert COD.codificar("T", "neutro_bits") == bytes([0x80])
    # N vira 0110 no PP e 0000 no neutro
    assert COD.codificar("NA", "pp_bits") == bytes([0x60])
    assert COD.codificar("AN", "neutro_bits") == bytes([0x10])


def test_tamanhos():
    s = "".join(random.Random(1).choice("ACGT") for _ in range(1001))
    assert len(COD.codificar(s, "original")) == 1001
    assert len(COD.codificar(s, "pp_texto")) == 4004
    assert len(COD.codificar(s, "pp_bits")) == 501


def test_texto_e_inversivel():
    inv = {v: k for k, v in COD.PP.items()}
    s = "".join(random.Random(2).choice("ACGT") for _ in range(400))
    t = COD.codificar(s, "pp_texto").decode()
    assert "".join(inv[t[i:i + 4]] for i in range(0, len(t), 4)) == s


# ---------------- NCD ----------------
def test_ncd_identica_menor_que_aleatoria():
    # NCD(x,x) não é 0 na prática (o bzip2 dá ~0,5 em 5 kb de DNA aleatório,
    # efeito conhecido do bloco do BWT; ver Cebrián et al. 2005). Só exigimos a ordem.
    rng = random.Random(3)
    x = "".join(rng.choice("ACGT") for _ in range(5000)).encode()
    y = "".join(rng.choice("ACGT") for _ in range(5000)).encode()
    for comp in NCD.DO_BSB:
        f = NCD.COMPRESSORES[comp]
        assert NCD.ncd(f(x), f(x), f(x + NCD.SEP + x)) < 0.6, comp
        assert NCD.ncd(f(x), f(y), f(x + NCD.SEP + y)) > 0.9, comp


def test_matriz_ncd_paralela_igual_a_direta():
    rng = random.Random(4)
    base = "".join(rng.choice("ACGT") for _ in range(2000))
    seqs = [base] + ["".join(c if rng.random() > 0.05 * k else rng.choice("ACGT") for c in base)
                     for k in range(1, 4)]
    dados = [s.encode() for s in seqs]
    M, _ = NCD.matriz_ncd(dados, "zstd", processos=2)
    f = NCD.COMPRESSORES["zstd"]
    for i, j in [(0, 1), (2, 3), (3, 0)]:
        assert abs(M[i, j] - NCD.ncd(f(dados[i]), f(dados[j]), f(dados[i] + b"$" + dados[j]))) < 1e-12
    S = NCD.simetrizar(M)
    assert np.allclose(S, S.T) and np.all(np.diag(S) == 0)
    # mais mutação -> mais distante da base
    assert S[0, 1] < S[0, 2] < S[0, 3]


# ---------------- métricas ----------------
def arvore_aleatoria(taxa, rng):
    nos = [L.No(t, 1.0, []) for t in taxa]
    while len(nos) > 1:
        a, b = rng.sample(range(len(nos)), 2)
        x, y = nos[a], nos[b]
        nos = [n for k, n in enumerate(nos) if k not in (a, b)]
        nos.append(L.No(None, 1.0, [x, y]))
    return nos[0]


def test_quartetos_vetorizado_igual_ao_ncdlib():
    rng = random.Random(5)
    taxa = [f"t{i:02d}" for i in range(11)]
    for _ in range(15):
        t1, t2 = arvore_aleatoria(taxa, rng), arvore_aleatoria(taxa, rng)
        assert abs(E.distancia_quartetos(t1, t2, sorted(taxa)) - L.distancia_quartetos(t1, t2)) < 1e-12


def test_arvore_recupera_matriz_aditiva():
    rng = random.Random(6)
    taxa = [f"t{i:02d}" for i in range(10)]
    t = arvore_aleatoria(taxa, rng)
    D = L.patristicas(t, taxa)
    for metodo in ("nj",):
        assert L.rf(t, L.construir(taxa, D, metodo))[0] == 0


def test_bits_empacotados_perdem_a_fase_quando_falta_uma_base():
    """Documenta o achado do HEV: com 2 bases por byte, tirar UMA base desloca
    todos os bytes seguintes e o compressor deixa de reconhecer a sequência
    (NCD perto de 1); tirar DUAS bases mantém a fase. No texto isso não ocorre."""
    rng = random.Random(7)
    s = "".join(rng.choice("ACGT") for _ in range(4000))
    f = NCD.COMPRESSORES["zstd"]
    def d(cod, k):
        x, y = COD.codificar(s, cod), COD.codificar(s[k:], cod)
        return NCD.ncd(f(x), f(y), f(x + NCD.SEP + y))
    assert d("pp_bits", 1) > 0.9 and d("pp_bits", 2) < 0.2
    assert d("pp_texto", 1) < 0.2


def test_separador_das_formas_em_bits_nao_e_uma_base():
    # '$' = 0x24 = "CG" no código neutro; nas formas em bits usamos 0xAA
    assert COD.codificar("CG", "neutro_bits") == b"$"
    assert NCD.separador("neutro_bits") == NCD.separador("pp_bits") == b"\xaa"
    assert NCD.separador("original") == NCD.separador("pp_texto") == b"$"
    pares = {COD.codificar(a + b, c) for a in "ACGTN" for b in "ACGTN" for c in ("pp_bits", "neutro_bits")}
    assert b"\xaa" not in pares


def test_quartetos_recusa_arvore_nao_binaria():
    import pytest
    estrela = L.No(None, None, [L.No(t, 1.0, []) for t in "abcde"])
    binaria = arvore_aleatoria(list("abcde"), random.Random(9))
    with pytest.raises(AssertionError):
        E.distancia_quartetos(estrela, binaria, list("abcde"))
