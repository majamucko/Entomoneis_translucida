Entomoneis translucida script - pooling rbcL,psbC,SSU data in table

install.packages("BiocManager")
BiocManager::install("Biostrings")
library(Biostrings)
setwd("D:/Maja/Entomoneis/")
  getwd()

seqs_rbcL<- readDNAStringSet("rbcL/March2026_Entomoneis_rbcL_ALIGNED_104seqs.fasta")    
names(seqs_rbcL)
table_seqs_Entomoneis<- data.frame(sample = names(seqs_rbcL))

seqs_psbC<- readDNAStringSet("psbC/March2026_Entomoneis_psbC_ALIGNED_93seqs.fasta")
names(seqs_psbC)

seqs_SSU<- readDNAStringSet("SSU/March2026_Entomoneis_aligned_91seq_SSU_masked_U-T.fasta")
names(seqs_SSU)

clean_names <- function(x) {
  x <- trimws(x)                # makni razmake
  x <- sub("\\s.*", "", x)      # makni sve nakon prvog razmaka
  return(x)
}

names(seqs_rbcL) <- clean_names(names(seqs_rbcL))
names(seqs_psbC) <- clean_names(names(seqs_psbC))
names(seqs_SSU)  <- clean_names(names(seqs_SSU))

table_all_seqs <- Reduce(union, list(
  names(seqs_rbcL),
  names(seqs_psbC),
  names(seqs_SSU)
))

presence_table <- data.frame(
  sample = table_all_seqs,
  rbcL = table_all_seqs %in% names(seqs_rbcL),
  psbC = table_all_seqs %in% names(seqs_psbC),
  SSU = table_all_seqs %in% names(seqs_SSU)
)
write.csv(presence_table, "presence_table_rbcL_psbC_SSU.csv", row.names = FALSE)

#Concatenation of alignments:
unique(width(seqs_rbcL)) #Check how many characters are in alignments
unique(width(seqs_psbC))
unique(width(seqs_SSU))
#Check how many names are in union? 106!
all_taxa <- Reduce(union, list(
  names(seqs_rbcL),
  names(seqs_psbC),
  names(seqs_SSU)
))
#Function to fill alignments with gaps when there is no gene present!
fill_alignment <- function(seqs, taxa, aln_length) {
  # napravi prazne sekvence (gapovi)
  empty <- paste(rep("-", aln_length), collapse = "")
  out <- DNAStringSet(rep(empty, length(taxa)))
  names(out) <- taxa
  
  # ubaci postojeće sekvence na prava mjesta
  idx <- match(names(seqs), taxa)
  out[idx] <- seqs
  
  return(out)
}
len_rbcL <- width(seqs_rbcL)[1]
len_psbC <- width(seqs_psbC)[1]
len_SSU  <- width(seqs_SSU)[1]

head(names(rbcL_full))
head(names(psbC_full))
head(names(SSU_full))

rbcL_full <- fill_alignment(seqs_rbcL, all_taxa, len_rbcL)
psbC_full <- fill_alignment(seqs_psbC, all_taxa, len_psbC)
SSU_full  <- fill_alignment(seqs_SSU,  all_taxa, len_SSU)
concat <- xscat(rbcL_full, psbC_full, SSU_full)
names(concat) <- names(rbcL_full)
writeXStringSet(concat, "March2026_Entomoneis_106seqs_concatenated.fasta")

common_all3 <- Reduce(intersect, list(
  names(seqs_rbcL),
  names(seqs_psbC),
  names(seqs_SSU)
))
concat_all3 <- concat[names(concat) %in% common_all3]
writeXStringSet(concat_all3, "Marck2026_Entomoneis_3genes_82taxa.fasta")

common_cp <- intersect(names(seqs_rbcL), names(seqs_psbC))
concat_cp <- DNAStringSet(
  paste0(
    as.character(rbcL_full[common_cp]),
    as.character(psbC_full[common_cp])
  )
)

names(concat_cp) <- common_cp
writeXStringSet(concat_cp, "March2026_Entomoneis_cp_92taxa.fasta")
