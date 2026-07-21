### Testing constraint monophyly in SSU and psbC single-gene ML phylogenies
### working directory: D:/Maja/Entomoneis/R
### SSU

#first input ML tree from single-gene phylogeny performed in IQ-TREE
library(ape)
#SSU
tree <- read.tree("D:/Maja/Entomoneis/ML/SSU/single_gene_ML/March2026_Entomoneis_aligned_89seq_SSU_masked_U-T.fasta.treefile")
entomoneis <- grep("^Entomoneis", tree$tip.label, value = TRUE)
# pogledaj ih
entomoneis
length(entomoneis)
constraint_string <- paste0("((", paste(entomoneis, collapse=","), "));")
constraint_string
writeLines(constraint_string, "Entomoneis_SSU_constraint.tre")

#psbC
tree_psbC <- read.tree("D:/Maja/Entomoneis/ML/psbC/single_gene_ML/March2026_Entomoneis_psbC_ALIGNED_92seqs.fasta.treefile")
entomoneis_psbC <- grep("^Entomoneis", tree_psbC$tip.label, value = TRUE)
# pogledaj ih
entomoneis_psbC
length(entomoneis_psbC)
constraint_string_psbC <- paste0("((", paste(entomoneis_psbC, collapse=","), "));")
constraint_string_psbC
writeLines(constraint_string_psbC, "Entomoneis_psbC_constraint.tre")

