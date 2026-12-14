# Exporta o dataset de calibração (17 sequências de dengue-4, gene E, 1.485 b)
# e a árvore de referência (MCC bayesiana do BEAST) do pacote R "treespace".
# É o mesmo dataset usado pelo snacc (CompareDengue.R).
#
# Uso (no R ou RStudio):
#   source("dengue_treespace.R")
#
# Saída na pasta dengue4/:
#   dengue4_17.fasta          sequências (FASTA)
#   limpo/<nome>.txt          só a sequência, maiúscula, uma linha, sem lacunas
#   dengue4_mcc.nwk           árvore de referência (Newick, já enraizada)

if (!requireNamespace("treespace", quietly = TRUE)) install.packages("treespace")
library(ape)
library(treespace)

data(DengueSeqs)      # DNAbin, 17 x 1485
data(DengueBEASTMCC)  # phylo

dir.create("dengue4/limpo", recursive = TRUE, showWarnings = FALSE)

write.dna(DengueSeqs, "dengue4/dengue4_17.fasta", format = "fasta", nbcol = -1, colsep = "")
write.tree(DengueBEASTMCC, "dengue4/dengue4_mcc.nwk")

# versão limpa: as sequências vêm alinhadas; retiramos as lacunas ("-")
# para a NCD comprimir a sequência real, não o alinhamento
seqs <- as.character(DengueSeqs)
for (i in seq_len(nrow(seqs))) {
  s <- toupper(paste(seqs[i, ], collapse = ""))
  s <- gsub("-", "", s, fixed = TRUE)
  writeLines(s, file.path("dengue4/limpo", paste0(rownames(seqs)[i], ".txt")), sep = "")
}

cat("Táxons:", paste(rownames(seqs), collapse = ", "), "\n")
cat("Árvore com", length(DengueBEASTMCC$tip.label), "folhas. Grupo externo usado pelo snacc: D4Thai63\n")
