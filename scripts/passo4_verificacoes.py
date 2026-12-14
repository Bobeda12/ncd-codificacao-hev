"""Passo 4 — verificações independentes e referências de comparação.

Gera todos os números do relatório que não saem dos passos 0 a 3:
  1. tamanhos das 48 sequências contra a tabela do download;
  2. correspondência entre o alinhamento do ICTV e os nossos genomas (trechos de 30 bases);
  3. sensibilidade da árvore de referência (deleção completa; com e sem a região hipervariável);
  4. NCD recalculada do zero, SEM usar ncd.py nem codificacao.py, em 3 pares sorteados por matriz;
  5. rótulos: o vizinho mais próximo na NCD pertence ao mesmo genótipo?
  6. RF das 60 árvores recalculado com outra biblioteca (DendroPy);
  7. NJ do Biopython contra uma implementação própria de NJ, nas 20 matrizes;
  8. RF de 200 árvores sorteadas (o que é um RF "de acaso" com 48 genomas);
  9. referência sem compressão: distância de k-mers do tipo Mash + NJ (k = 8 a 16);
 10. teste de deslocamento: NCD de um genoma contra ele mesmo sem 1 e sem 2 bases;
 11. NCD maior que 1 e assimetria NCD(x,y) x NCD(y,x) em cada matriz;
 12. PPMd: tamanho comprimido de um genoma (original e PP em texto) para várias ordens máximas,
     para saber até que ordem a biblioteca pyppmd realmente usa.
Saída: saidas/verificacoes.json
"""
import bz2
import csv
import glob
import io
import json
import os
import random
import re
import sys

import brotli
import dendropy
import numpy as np
import pyppmd
import zstandard
from Bio import Phylo, SeqIO
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import codificacao as C  # noqa: E402
import experimento as E  # noqa: E402
import ncd as N  # noqa: E402
import ncdlib as L  # noqa: E402
import passo0_arvore_referencia_hev as P0  # noqa: E402

RAIZ = os.path.dirname(AQUI)
SAIDA_HEV = os.path.join(RAIZ, "saidas", "hev")
SEMENTE = 2026


def arvore_aleatoria(taxa, rng):
    nos = [L.No(t, 1.0, []) for t in taxa]
    while len(nos) > 1:
        a, b = rng.sample(range(len(nos)), 2)
        x, y = nos[a], nos[b]
        nos = [n for k, n in enumerate(nos) if k not in (a, b)]
        nos.append(L.No(None, 1.0, [x, y]))
    return nos[0]


# --- implementação independente da codificação e da NCD (para o item 4) ---
TAB = {"pp": {"A": "0000", "G": "0001", "C": "1110", "T": "1111"},
       "neutro": {"A": "0001", "C": "0010", "G": "0100", "T": "1000"}}
AMB_PP = {"R": "000X", "Y": "111X", "K": "XXX1", "M": "XXX0"}
TAM = {"bzip2": lambda d: len(bz2.compress(d, 9)),
       "zstd": lambda d: len(zstandard.ZstdCompressor(level=22).compress(d)),
       "brotli": lambda d: len(brotli.compress(d, quality=11)),
       "ppmd": lambda d: len(pyppmd.compress(d, max_order=16, mem_size=64 << 20))}


def codifica_independente(s, cod):
    if cod == "original":
        return s.encode()
    cod_nome, forma = cod.split("_")
    tab = TAB[cod_nome]
    if forma == "texto":
        amb = AMB_PP if cod_nome == "pp" else {}
        return "".join(tab.get(b, amb.get(b, "XXXX")) for b in s).encode()
    n = "0110" if cod_nome == "pp" else "0000"
    bits = "".join(tab.get(b, n) for b in s) + (n if len(s) % 2 else "")
    return bytes(int(bits[i:i + 8], 2) for i in range(0, len(bits), 8))


def main():
    out = {}
    seqs = E.ler_fasta(os.path.join(RAIZ, "dados", "hev_ictv_48.fasta"))
    low = {L.nome_limpo(k): v for k, v in seqs.items()}
    ref = L.ler_newick_arquivo(os.path.join(RAIZ, "saidas", "referencia_hev", "arvore_ictv_nj_jc.nwk"))
    with open(os.path.join(RAIZ, "saidas", "referencia_hev", "suporte.json"), encoding="utf-8") as f:
        suporte = {frozenset(k.split("|")): v for k, v in json.load(f).items()}

    # 1. tamanhos contra a tabela gerada no download (dados/hev_ictv_resumo_download.csv)
    tam = [len(s) for s in seqs.values()]
    with open(os.path.join(RAIZ, "dados", "hev_ictv_resumo_download.csv"), encoding="utf-8") as f:
        esperado = {r["acesso"]: int(r["tamanho"]) for r in csv.DictReader(f)}
    iguais = sum(len(s) == esperado[k.split("_", 1)[1]] for k, s in seqs.items())
    out["1_tamanhos"] = {"n": len(tam), "iguais_a_tabela_do_download": iguais, "min": min(tam), "max": max(tam), "media": round(float(np.mean(tam)), 1),
                         "com_letras_ambiguas": sum(bool(re.search("[^ACGT]", s)) for s in seqs.values()),
                         "com_cauda_poliA_5_ou_mais": sum(bool(re.search("A{5,}$", s)) for s in seqs.values()),
                         "maior_cauda_poliA": max(len(s) - len(s.rstrip("A")) for s in seqs.values())}

    # 2. alinhamento x genomas
    aln = {r.id.split("_", 1)[1]: str(r.seq).upper()
           for r in SeqIO.parse(os.path.join(RAIZ, "dados", "ictv_HEV_reference_seqs_May_2020.fst"), "fasta")}
    fr = []
    for k, s in seqs.items():
        u = re.sub("[-N]", "", aln[k.split("_", 1)[1]])
        km = [u[i:i + 30] for i in range(0, len(u) - 30, 30)]
        fr.append(float(np.mean([x in s for x in km])))
    out["2_alinhamento_x_genomas"] = {"min": round(min(fr), 3), "max": round(max(fr), 3)}

    # 3. sensibilidade da referência
    nomes, al = P0.carregar()
    ini, fim = P0.colunas_hvr(al["1a_M73218"])
    rot = [L.nome_limpo(n) for n in nomes]
    X = P0.para_matriz(nomes, al, (ini, fim))
    Xc = X[:, (X >= 0).all(0)]
    alt = L.arvore_nj_propria(rot, P0.distancias_jc(Xc)[0])
    dif = L.bipartições(ref) - L.bipartições(alt)
    Xh = P0.para_matriz(nomes, al, (0, -1))   # nada retirado
    out["3_referencia"] = {
        "delecao_completa_ramos_diferentes": len(dif),
        "delecao_completa_maior_bootstrap_dos_diferentes": round(max(suporte[b] for b in dif), 3) if dif else None,
        "colunas_sem_lacuna": int(Xc.shape[1]),
        "sem_retirar_hvr_RF": L.rf(ref, L.arvore_nj_propria(rot, P0.distancias_jc(Xh)[0]))[0],
    }

    # 4 a 7 e 11, matriz por matriz
    rng = random.Random(SEMENTE)
    maior_dif_ncd = 0.0
    viz = {}
    rf_dendropy_diverge = []
    nj_diverge = []
    ncd_maior_1 = {}
    tns = dendropy.TaxonNamespace()
    ref_d = dendropy.Tree.get(path=os.path.join(RAIZ, "saidas", "referencia_hev", "arvore_ictv_nj_jc.nwk"),
                              schema="newick", taxon_namespace=tns, preserve_underscores=True)
    ref_d.is_rooted = False
    ref_d.encode_bipartitions()
    with open(os.path.join(SAIDA_HEV, "resultados.csv"), encoding="utf-8") as f:
        rf_pipeline = {(r["codificacao"], r["compressor"], r["metodo"]): int(r["RF"]) for r in csv.DictReader(f)}
    for arq in sorted(glob.glob(os.path.join(SAIDA_HEV, "matrizes", "ncd-*.txt"))):
        comp, cod = os.path.basename(arq)[4:-4].split("-")
        rot_m, M = L.ler_matriz(arq)
        S = N.simetrizar(M)
        sep = b"\xaa" if cod.endswith("_bits") else b"$"
        for _ in range(3):
            i, j = rng.sample(range(len(rot_m)), 2)
            x, y = codifica_independente(low[rot_m[i]], cod), codifica_independente(low[rot_m[j]], cod)
            f = TAM[comp]
            v = (f(x + sep + y) - min(f(x), f(y))) / max(f(x), f(y))
            maior_dif_ncd = max(maior_dif_ncd, abs(v - M[i, j]))
        D = S.copy()
        np.fill_diagonal(D, np.inf)
        viz[f"{comp}|{cod}"] = round(float(np.mean([rot_m[i][0] == rot_m[int(np.argmin(D[i]))][0]
                                                    for i in range(len(rot_m)) if rot_m[i][0] != "5"])), 3)
        t = DistanceTreeConstructor().nj(DistanceMatrix(rot_m, [S[i, :i + 1].tolist() for i in range(len(rot_m))]))
        h = io.StringIO()
        Phylo.write(t, h, "newick")
        nwk = {"nj": h.getvalue()}
        for met in ("upgma", "complete"):
            with open(os.path.join(SAIDA_HEV, "arvores", f"{cod}-{comp}-{met}.nwk"), encoding="utf-8") as fa:
                nwk[met] = fa.read()
        for met, s in nwk.items():
            b = dendropy.Tree.get(data=s, schema="newick", taxon_namespace=tns, preserve_underscores=True)
            b.is_rooted = False
            b.encode_bipartitions()
            r = dendropy.calculate.treecompare.symmetric_difference(ref_d, b)
            if r != rf_pipeline[(cod, comp, met)]:
                rf_dendropy_diverge.append([cod, comp, met, r, rf_pipeline[(cod, comp, met)]])
        if L.rf(L.arvore_nj_propria(rot_m, S), L.arvore_nj_biopython(rot_m, S))[0] != 0:
            nj_diverge.append(f"{comp}|{cod}")
        fora = M[~np.eye(len(rot_m), dtype=bool)]
        iu = np.triu_indices(len(rot_m), 1)
        ass = np.abs(M - M.T)[iu]
        ncd_maior_1[f"{comp}|{cod}"] = {"dirigidos_maior_1": int((fora > 1).sum()), "maximo": round(float(fora.max()), 4),
                                        "simetrizados_maior_1": int((S[iu] > 1).sum()),
                                        "assimetria_media": round(float(ass.mean()), 4),
                                        "assimetria_max": round(float(ass.max()), 4)}
    out["4_ncd_recalculada_maior_diferenca"] = maior_dif_ncd
    out["5_vizinho_mesmo_genotipo"] = viz
    out["6_rf_dendropy_divergencias"] = rf_dendropy_diverge
    out["7_nj_proprio_x_biopython_divergencias"] = nj_diverge
    out["11_ncd_maior_1_e_assimetria"] = ncd_maior_1

    # 8. árvores sorteadas
    rng2 = random.Random(SEMENTE)
    taxa = sorted(ref.folhas())
    v = [L.rf(ref, arvore_aleatoria(taxa, rng2))[0] for _ in range(200)]
    out["8_arvores_sorteadas"] = {"n": 200, "media": round(float(np.mean(v)), 1), "min": int(min(v)), "max": int(max(v))}

    # 9. k-mers tipo Mash
    nomes_o = sorted(seqs, key=L.nome_limpo)
    rot_o = [L.nome_limpo(n) for n in nomes_o]
    mash = {}
    for k in (8, 10, 12, 14, 16):
        K = [set(seqs[n][i:i + k] for i in range(len(seqs[n]) - k + 1)) for n in nomes_o]
        D = np.zeros((len(K), len(K)))
        for i in range(len(K)):
            for j in range(i + 1, len(K)):
                J = len(K[i] & K[j]) / len(K[i] | K[j])
                D[i, j] = D[j, i] = -np.log(2 * J / (1 + J)) / k
        mash[f"k{k}"] = L.rf(ref, L.construir(rot_o, D, "nj"))[0]
    out["9_kmers_mash_nj"] = mash

    # 10. deslocamento
    s = seqs["1a_M73218"]
    desl = {}
    for cod in C.CODIFICACOES:
        sep = N.separador(cod)
        for comp in N.DO_BSB:
            f = N.COMPRESSORES[comp]
            x = C.codificar(s, cod)
            desl[f"{cod}|{comp}"] = [round(N.ncd(f(x), f(y), f(x + sep + y)), 3)
                                     for y in (C.codificar(s[1:], cod), C.codificar(s[2:], cod))]
    out["10_deslocamento_sem1_sem2"] = desl

    # 12. ordem efetiva do PPMd
    ordens = (8, 12, 16, 20, 32, 64)
    t = C.codificar(s, "pp_texto")
    out["12_ppmd_tamanho_por_ordem"] = {
        "versao_pyppmd": pyppmd.__version__,
        "original": {o: len(pyppmd.compress(s.encode(), max_order=o, mem_size=64 << 20)) for o in ordens},
        "pp_texto": {o: len(pyppmd.compress(t, max_order=o, mem_size=64 << 20)) for o in ordens},
        "pp_texto_x$x": {o: len(pyppmd.compress(t + b"$" + t, max_order=o, mem_size=64 << 20)) for o in ordens},
    }

    with open(os.path.join(RAIZ, "saidas", "verificacoes.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    for k, v in out.items():
        if k not in ("5_vizinho_mesmo_genotipo", "10_deslocamento_sem1_sem2", "11_ncd_maior_1_e_assimetria"):
            print(k, v)


if __name__ == "__main__":
    main()
