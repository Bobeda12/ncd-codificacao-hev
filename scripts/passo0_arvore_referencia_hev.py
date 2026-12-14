"""Passo 0 — árvore de referência ("gabarito") do HEV.

O ICTV não publica a árvore dos 48 genomas de referência como arquivo: a
figura de Smith et al. (2020, J Gen Virol 101:692) está dividida em painéis e
com pontas colapsadas. O que o ICTV publica é o ALINHAMENTO desses genomas
(HEV_reference_seqs_May_2020.fst, página do grupo de estudo do Hepeviridae).

Então refazemos a árvore com o MESMO método descrito na figura do artigo:
neighbour-joining sobre distâncias de Jukes-Cantor, região codificante
completa, com a região hipervariável compartilhada retirada (posições
2119-2329 de M73218) e 1000 réplicas de bootstrap.

Detalhes que o artigo não especifica e que escolhemos:
  - lacunas, N e letras ambíguas: deleção par a par (cada par usa as colunas
    em que os dois têm A/C/G/T);
  - o artigo diz "posições 2119-2329 de ORF1 de M73218"; interpretamos como
    posições de nucleotídeo no genoma de M73218, que caem na região
    hipervariável (onde o alinhamento tem uma lacuna de 72 colunas em M73218).
Saídas: saidas/referencia_hev/{arvore_ictv_nj_jc.nwk, suporte.json, conferencia.md}
"""
import json
import os
import sys

import numpy as np
from Bio import SeqIO

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import ncdlib as L  # noqa: E402

RAIZ = os.path.dirname(AQUI)
ALN = os.path.join(RAIZ, "dados", "ictv_HEV_reference_seqs_May_2020.fst")
FASTA = os.path.join(RAIZ, "dados", "hev_ictv_48.fasta")
SAIDA = os.path.join(RAIZ, "saidas", "referencia_hev")
HVR_M73218 = (2119, 2329)  # 1-based, inclusivo
N_BOOT = 1000
SEMENTE = 2026


def carregar():
    nossos = [r.id for r in SeqIO.parse(FASTA, "fasta")]
    por_acesso = {n.split("_", 1)[1]: n for n in nossos}
    aln = {}
    for r in SeqIO.parse(ALN, "fasta"):
        a = r.id.split("_", 1)[1]
        if a in por_acesso:
            aln[por_acesso[a]] = str(r.seq).upper()
    faltam = set(nossos) - set(aln)
    assert not faltam, f"genomas sem alinhamento no ICTV: {faltam}"
    return nossos, aln


def colunas_hvr(seq_m73218: str):
    """Colunas do alinhamento entre as posições 2119 e 2329 do genoma de M73218.

    O alinhamento do ICTV preenche as pontas com N (e poderia ter -); não são bases.
    """
    inicio = len(seq_m73218) - len(seq_m73218.lstrip("N-"))
    pos = 0
    ini = fim = None
    for col in range(inicio, len(seq_m73218)):
        if seq_m73218[col] != "-":
            pos += 1
            if pos == HVR_M73218[0]:
                ini = col
            if pos == HVR_M73218[1]:
                fim = col
    return ini, fim


def para_matriz(nomes, aln, remover):
    cod = {"A": 0, "C": 1, "G": 2, "T": 3}
    X = np.full((len(nomes), len(aln[nomes[0]])), -1, dtype=np.int8)
    for i, n in enumerate(nomes):
        X[i] = [cod.get(c, -1) for c in aln[n]]
    manter = np.ones(X.shape[1], bool)
    manter[remover[0]: remover[1] + 1] = False
    return X[:, manter]


def distancias_jc(X, peso=None):
    """Jukes-Cantor com deleção par a par; peso = nº de vezes que cada coluna entra."""
    peso = np.ones(X.shape[1]) if peso is None else peso
    V = (X >= 0).astype(float)
    validos = (V * peso) @ V.T
    iguais = sum(((X == b) * peso).astype(float) @ (X == b).astype(float).T for b in range(4))
    p = 1 - iguais / validos
    np.fill_diagonal(p, 0)
    p = np.minimum(p, 0.7499)
    return -0.75 * np.log(1 - 4 * p / 3), validos


def main():
    os.makedirs(SAIDA, exist_ok=True)
    nomes, aln = carregar()
    ini, fim = colunas_hvr(aln["1a_M73218"])
    X = para_matriz(nomes, aln, (ini, fim))
    D, validos = distancias_jc(X)
    rotulos = [L.nome_limpo(n) for n in nomes]
    ref = L.arvore_nj_propria(rotulos, D)
    bip_ref = L.bipartições(ref)

    rng = np.random.default_rng(SEMENTE)
    contagem = {b: 0 for b in bip_ref}
    for _ in range(N_BOOT):
        peso = np.bincount(rng.integers(0, X.shape[1], X.shape[1]), minlength=X.shape[1])
        Db, _ = distancias_jc(X, peso)
        for b in L.bipartições(L.arvore_nj_propria(rotulos, Db)):
            if b in contagem:
                contagem[b] += 1
    suporte = {"|".join(sorted(b)): contagem[b] / N_BOOT for b in bip_ref}

    # conferência: NJ do Biopython deve dar a mesma topologia
    rf_bio, _ = L.rf(ref, L.arvore_nj_biopython(rotulos, D))

    # conferência: cada genótipo forma um grupo (clado) na árvore?
    genotipo = {r: r[0] for r in rotulos}
    taxa = frozenset(rotulos)
    ancora = min(taxa)
    clados = {}
    for g in sorted(set(genotipo.values())):
        membros = frozenset(r for r in rotulos if genotipo[r] == g)
        if len(membros) < 2:
            clados[g] = "1 genoma só"
            continue
        lado = membros if ancora not in membros else taxa - membros
        ok = lado in bip_ref or len(membros) >= len(taxa) - 1
        sup = contagem.get(lado)
        clados[g] = f"{'sim' if ok else 'NÃO'} ({len(membros)} genomas" + (
            f", bootstrap {sup / N_BOOT:.0%})" if sup is not None else ")")

    with open(os.path.join(SAIDA, "arvore_ictv_nj_jc.nwk"), "w", encoding="utf-8") as f:
        f.write(L.escrever_newick(ref, com_comp=True) + "\n")
    with open(os.path.join(SAIDA, "suporte.json"), "w", encoding="utf-8") as f:
        json.dump(suporte, f, indent=1)
    with open(os.path.join(SAIDA, "distancias_jc.json"), "w", encoding="utf-8") as f:
        json.dump({"nomes": rotulos, "D": D.round(6).tolist()}, f)

    s = np.array(list(suporte.values()))
    linhas = [
        "# Conferência da árvore de referência do HEV",
        "",
        f"- Genomas: {len(nomes)}; colunas do alinhamento do ICTV: {len(aln[nomes[0]])}; "
        f"retiradas (região hipervariável): {fim - ini + 1} (colunas {ini + 1}-{fim + 1}); usadas: {X.shape[1]}.",
        f"- Colunas válidas por par: mín {int(validos[np.triu_indices(len(nomes), 1)].min())}, "
        f"máx {int(validos.max())}.",
        f"- Distância JC: mín {D[np.triu_indices(len(nomes), 1)].min():.4f}, máx {D.max():.4f}.",
        f"- NJ próprio x NJ do Biopython: RF = {rf_bio} (0 = mesma topologia).",
        f"- Ramos internos: {len(bip_ref)} (máximo para 48 táxons: 45).",
        f"- Bootstrap ({N_BOOT} réplicas): {int((s >= 0.7).sum())} ramos com suporte >= 70%, "
        f"{int((s < 0.5).sum())} com suporte < 50%.",
        "",
        "## Cada genótipo forma um grupo?",
        "",
    ] + [f"- Genótipo {g}: {v}" for g, v in clados.items()]
    with open(os.path.join(SAIDA, "conferencia.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(linhas) + "\n")
    print("\n".join(linhas))


if __name__ == "__main__":
    main()
