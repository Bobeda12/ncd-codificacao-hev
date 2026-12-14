"""
Baixa as 48 sequências de referência do HEV (ICTV, Smith et al. 2020, Tabela 1)
do GenBank e salva em dois formatos:

  hev_ictv/fasta/<subtipo>_<acesso>.fasta  -> FASTA original (com cabeçalho)
  hev_ictv/limpo/<subtipo>_<acesso>.txt    -> só a sequência, maiúscula, uma linha,
                                              sem cabeçalho e sem quebras (formato
                                              usado pelo pipeline dos mitogenomas)
  hev_ictv/hev_ictv_48.fasta               -> todas juntas, um FASTA só
  hev_ictv/resumo.csv                      -> tamanho e nº de letras fora de ACGT

Fica de fora a entrada 3d, que não tem genoma completo (só ORF2).

Uso:
  pip install biopython
  python baixar_hev.py
"""

import csv
import time
from pathlib import Path

from Bio import Entrez, SeqIO

# O NCBI exige um e-mail de contato em cada requisição.
Entrez.email = "seu.email@exemplo.com"  # troque pelo seu e-mail

# (rótulo, acesso GenBank) - Smith et al. 2020, J Gen Virol 101(7):692-698, Tabela 1
HEV_ICTV = [
    ("1a", "M73218"), ("1b", "L08816"), ("1c", "X98292"), ("1d", "AY230202"),
    ("1e", "AY204877"), ("1f", "JF443721"), ("1g", "LC225387"),
    ("1-nd", "FJ457024"), ("1-nd", "MH918640"),
    ("2a", "KX578717"), ("2b", "MH809516"),
    ("3a", "AF082843"), ("3b", "AP003430"), ("3c", "FJ705359"), ("3e", "AB248521"),
    ("3f", "AB369687"), ("3g", "AF455784"), ("3h", "JQ013794"), ("3i", "FJ998008"),
    ("3j", "AY115488"), ("3k", "AB369689"), ("3l", "JQ953664"), ("3m", "KU513561"),
    ("3-nd", "AB290313"), ("3-nd", "MF959765"), ("3-nd", "LC260517"),
    ("3-nd", "MK390971"), ("3-nd", "MF959764"), ("3-nd", "KP294371"),
    ("3ra", "FJ906895"),
    ("4a", "AB197673"), ("4b", "DQ279091"), ("4c", "AB074915"), ("4d", "AJ272108"),
    ("4e", "AY723745"), ("4f", "AB220974"), ("4g", "AB108537"), ("4h", "GU119961"),
    ("4i", "AB369690"), ("4-nd", "AB369688"), ("4-nd", "MK410048"),
    ("5a", "AB573435"),
    ("6a", "AB602441"), ("6-nd", "AB856243"),
    ("7a", "KJ496143"), ("7-nd", "KJ496144"),
    ("8a", "KX387865"), ("8-nd", "MH410174"),
]
assert len(HEV_ICTV) == 48

SAIDA = Path("hev_ictv")
(SAIDA / "fasta").mkdir(parents=True, exist_ok=True)
(SAIDA / "limpo").mkdir(parents=True, exist_ok=True)


def baixar(acesso):
    """Baixa um registro do GenBank (até 3 tentativas)."""
    for tentativa in range(3):
        try:
            with Entrez.efetch(db="nucleotide", id=acesso,
                               rettype="fasta", retmode="text") as h:
                return SeqIO.read(h, "fasta")
        except Exception as erro:
            print(f"  tentativa {tentativa + 1} falhou para {acesso}: {erro}")
            time.sleep(3)
    raise RuntimeError(f"não consegui baixar {acesso}")


def main():
    registros, linhas = [], []
    for rotulo, acesso in HEV_ICTV:
        nome = f"{rotulo}_{acesso}"
        destino = SAIDA / "fasta" / f"{nome}.fasta"
        if destino.exists():                      # retomável
            reg = SeqIO.read(destino, "fasta")
        else:
            print(f"baixando {nome} ...")
            reg = baixar(acesso)
            SeqIO.write(reg, destino, "fasta")
            time.sleep(0.4)                       # limite do NCBI: 3 req/s sem chave

        seq = str(reg.seq).upper()
        (SAIDA / "limpo" / f"{nome}.txt").write_text(seq, encoding="ascii")
        fora_acgt = sum(1 for c in seq if c not in "ACGT")

        reg.id = nome
        registros.append(reg)
        linhas.append({"rotulo": rotulo, "acesso": acesso, "versao": reg.description.split()[0],
                       "tamanho": len(seq), "fora_ACGT": fora_acgt})

    SeqIO.write(registros, SAIDA / "hev_ictv_48.fasta", "fasta")
    with open(SAIDA / "resumo.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=linhas[0].keys())
        w.writeheader()
        w.writerows(linhas)

    tamanhos = [l["tamanho"] for l in linhas]
    print(f"\nOK: {len(linhas)} sequências em {SAIDA}/")
    print(f"tamanho mín/máx: {min(tamanhos)} / {max(tamanhos)}")
    com_ambiguidade = [l["acesso"] for l in linhas if l["fora_ACGT"] > 0]
    if com_ambiguidade:
        print(f"com letras fora de ACGT (N, R, Y...): {', '.join(com_ambiguidade)}")


if __name__ == "__main__":
    main()
