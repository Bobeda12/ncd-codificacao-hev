"""Passo 1 — conferência no dengue-4 (17 sequências do gene E).

Em nov/2026 reanalisamos as matrizes do snacc nesse dataset e achamos, com
os rótulos corrigidos, RF entre 10 e 18 (NJ, não enraizado; máximo 28):
bzip2 14, gzip 12, lz4 18, lzma 10, zlib 12, Mash 10.
Se o nosso script der valores nessa faixa com os mesmos compressores, ele não
tem bug grosseiro. Rodamos também as 5 codificações, só por curiosidade.
Saída: saidas/dengue/{resultados.csv, matrizes/}
"""
import os
import sys

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import codificacao as COD  # noqa: E402
import experimento as E  # noqa: E402
import ncdlib as L  # noqa: E402

RAIZ = os.path.dirname(AQUI)
SAIDA = os.path.join(RAIZ, "saidas", "dengue")
SNACC = {"bzip2": 14, "gzip": 12, "lzma": 10}  # RF com rótulos corrigidos


def main():
    seqs = E.ler_fasta(os.path.join(RAIZ, "dados", "dengue4_17.fasta"))
    ref = L.ler_newick_arquivo(os.path.join(RAIZ, "dados", "dengue4_mcc.nwk"))
    linhas = []
    for cod in COD.CODIFICACOES:
        comps = ["bzip2", "zstd", "brotli", "ppmd"] + (["lzma", "gzip"] if cod == "original" else [])
        for comp in comps:
            rot, S, auto = E.matriz("dengue", seqs, cod, comp, os.path.join(SAIDA, "matrizes"))
            dref = L.patristicas(ref, rot)
            for met in E.METODOS:
                _, r = E.avaliar(rot, S, ref, met, dist_ref=dref)
                linhas.append({"codificacao": cod, "compressor": comp, "metodo": met,
                               "NCD_xx": round(auto, 4), **r,
                               "RF_snacc": SNACC.get(comp, "") if (met == "nj" and cod == "original") else ""})
    E.salvar_csv(os.path.join(SAIDA, "resultados.csv"), linhas,
                 ["codificacao", "compressor", "metodo", "RF", "nRF", "quartetos", "spearman",
                  "nRF_jack_media", "NCD_xx", "RF_snacc"])
    print("\nNJ, sequência original (RF máximo = 28; snacc corrigido: 10 a 18)")
    for l in linhas:
        if l["codificacao"] == "original" and l["metodo"] == "nj":
            print(f"  {l['compressor']:7s} RF {l['RF']:2d}   snacc {l['RF_snacc'] or '-'}   "
                  f"spearman {l['spearman']:.3f}")


if __name__ == "__main__":
    main()
