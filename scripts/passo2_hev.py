"""Passo 2 — experimento principal no HEV (48 genomas de referência do ICTV).

5 codificações x 4 compressores do BSB x 3 métodos = 60 árvores, todas
comparadas com o gabarito do passo 0. Depois, para cada compressor e método,
compara cada codificação com a sequência original réplica a réplica do
jackknife (tirando um genoma por vez): em quantas réplicas a codificação
ficou melhor, igual ou pior.
Saídas: saidas/hev/{resultados.csv, fasta_codificado/, comparacoes_pareadas.csv, arvores/, matrizes/}
"""
import json
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import codificacao as COD  # noqa: E402
import experimento as E  # noqa: E402
import ncd as NCD  # noqa: E402
import ncdlib as L  # noqa: E402

RAIZ = os.path.dirname(AQUI)
REF = os.path.join(RAIZ, "saidas", "referencia_hev")
SAIDA = os.path.join(RAIZ, "saidas", "hev")


def main():
    os.makedirs(os.path.join(SAIDA, "arvores"), exist_ok=True)
    seqs = E.ler_fasta(os.path.join(RAIZ, "dados", "hev_ictv_48.fasta"))
    ref = L.ler_newick_arquivo(os.path.join(REF, "arvore_ictv_nj_jc.nwk"))
    with open(os.path.join(REF, "suporte.json")) as f:
        suporte = {frozenset(k.split("|")): v for k, v in json.load(f).items()}
    with open(os.path.join(REF, "distancias_jc.json")) as f:
        jc = json.load(f)

    # FASTA modificados, para quem quiser abrir ou usar em outro programa
    os.makedirs(os.path.join(SAIDA, "fasta_codificado"), exist_ok=True)
    for cod in ("pp_texto", "neutro_texto"):
        COD.escrever_fasta_codificado(seqs, cod, os.path.join(SAIDA, "fasta_codificado", f"hev_{cod}.fasta"))

    linhas = []
    for cod in COD.CODIFICACOES:
        for comp in NCD.DO_BSB:
            rot, S, auto = E.matriz("hev", seqs, cod, comp, os.path.join(SAIDA, "matrizes"))
            idx = [jc["nomes"].index(n) for n in rot]
            dref = np.array(jc["D"])[np.ix_(idx, idx)]
            for met in E.METODOS:
                arv, r = E.avaliar(rot, S, ref, met, dist_ref=dref, suporte=suporte)
                with open(os.path.join(SAIDA, "arvores", f"{cod}-{comp}-{met}.nwk"), "w") as f:
                    f.write(L.escrever_newick(arv, com_comp=True) + "\n")
                linhas.append({"codificacao": cod, "compressor": comp, "metodo": met,
                               "NCD_xx": round(auto, 4), **r})
                print(f"  {cod:15s} {comp:7s} {met:8s} RF {r['RF']:2d}  fortes perdidos "
                      f"{r['RF_suporte']:2d}/{r['n_fortes']}  quartetos {r['quartetos']:.3f}  "
                      f"spearman {r['spearman']:.3f}", flush=True)

    E.salvar_csv(os.path.join(SAIDA, "resultados.csv"), linhas,
                 ["codificacao", "compressor", "metodo", "RF", "nRF", "RF_suporte", "n_fortes",
                  "quartetos", "spearman", "nRF_jack_media", "NCD_xx"])

    # comparação pareada réplica a réplica do jackknife:
    #  - cada codificação contra a sequência original
    #  - código PP contra o código neutro (mesma forma de gravação)
    pares = [(c, "original") for c in list(COD.CODIFICACOES)[1:]] + [
        ("pp_texto", "neutro_texto"), ("pp_bits", "neutro_bits")]
    por = {(l["codificacao"], l["compressor"], l["metodo"]): l for l in linhas}
    comp_linhas = []
    for cod, base in pares:
        for comp in NCD.DO_BSB:
            for met in E.METODOS:
                a = np.array(por[(cod, comp, met)]["nRF_jack"])
                b = np.array(por[(base, comp, met)]["nRF_jack"])
                comp_linhas.append({
                    "codificacao": cod, "contra": base, "compressor": comp, "metodo": met,
                    "RF_codificacao": por[(cod, comp, met)]["RF"],
                    "RF_contra": por[(base, comp, met)]["RF"],
                    "dif_nRF_jack_media": round(float(np.mean(a - b)), 4),
                    "replicas_melhor": int((a < b).sum()),
                    "replicas_igual": int((a == b).sum()),
                    "replicas_pior": int((a > b).sum()),
                })
    E.salvar_csv(os.path.join(SAIDA, "comparacoes_pareadas.csv"), comp_linhas,
                 list(comp_linhas[0].keys()))

if __name__ == "__main__":
    main()
