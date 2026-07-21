##################Consensus Bayesian tree extraction of node labels and export as .tre file############
#####################3gene tree#######################
library(ape)

bayes_file <- "March2026_Entomoneis_105seqs_concatenated.nex.con.tre"
x <- readLines(bayes_file, warn = FALSE)

## ---------------------------------------------------------
## 1. Izvuci taxlabels iz taxa bloka
## ---------------------------------------------------------
taxa_start <- grep("^\\s*taxlabels\\s*$", x, ignore.case = TRUE)
taxa_end   <- grep("^\\s*;\\s*$", x)

taxa_start <- taxa_start[1]
taxa_end <- taxa_end[taxa_end > taxa_start][1]

tip_names <- x[(taxa_start + 1):(taxa_end - 1)]
tip_names <- trimws(tip_names)
tip_names <- gsub("^['\"]|['\"]$", "", tip_names)

# mapa: 1 -> prvi taxlabel, 2 -> drugi taxlabel, ...
tip_map <- setNames(tip_names, as.character(seq_along(tip_names)))

## ---------------------------------------------------------
## 2. Nađi tree line i uzmi puni tree string
## ---------------------------------------------------------
tree_idx <- grep("^\\s*tree\\s+", x, ignore.case = TRUE)
tree_line <- x[tree_idx[1]]

parts <- strsplit(tree_line, "=", fixed = TRUE)[[1]]
tree_txt <- paste(parts[-1], collapse = "=")
tree_txt <- trimws(tree_txt)

## ---------------------------------------------------------
## 3. Pretvori interni [&prob=...] u node labels
##    i makni ostale annotacije
## ---------------------------------------------------------
extract_prob_label <- function(annot) {
  m <- regmatches(annot, regexpr("prob=([0-9eE\\.\\+\\-]+)", annot, perl = TRUE))
  if (length(m) == 0 || m == "") return("")
  sub("^prob=", "", m)
}

convert_bayes_annotated_tree <- function(tree_txt) {
  chars <- strsplit(tree_txt, "")[[1]]
  out <- character(0)
  i <- 1
  n <- length(chars)
  
  while (i <= n) {
    ch <- chars[i]
    
    if (ch == "[" && i < n && chars[i + 1] == "&") {
      j <- i + 2
      depth <- 1
      
      while (j <= n && depth > 0) {
        if (chars[j] == "[") depth <- depth + 1
        if (chars[j] == "]") depth <- depth - 1
        j <- j + 1
      }
      
      annot <- paste(chars[i:(j - 1)], collapse = "")
      prev_char <- if (length(out) == 0) "" else tail(out, 1)
      prob_val <- extract_prob_label(annot)
      
      # interni čvor: annotation dolazi odmah nakon ")"
      if (prev_char == ")" && prob_val != "") {
        out <- c(out, prob_val)
      }
      
      # tip annotation preskoči
      i <- j
      next
    }
    
    out <- c(out, ch)
    i <- i + 1
  }
  
  paste(out, collapse = "")
}

tree_txt_clean <- convert_bayes_annotated_tree(tree_txt)

## makni početni [&U] ako je ostao
tree_txt_clean <- sub("^\\s*\\[&U\\]\\s*", "", tree_txt_clean, perl = TRUE)

## ---------------------------------------------------------
## 4. Zamijeni numeričke tipove pravim imenima
## ---------------------------------------------------------
# zamjena samo za tip broj neposredno prije ":" , "," ili ")"
for (i in rev(seq_along(tip_map))) {
  num <- names(tip_map)[i]
  lab <- tip_map[[i]]
  lab_safe <- paste0("'", lab, "'")
  
  tree_txt_clean <- gsub(
    paste0("([\\(,])", num, "(:)"),
    paste0("\\1", lab_safe, "\\2"),
    tree_txt_clean,
    perl = TRUE
  )
}

## ---------------------------------------------------------
## 5. Učitaj kao obično stablo
## ---------------------------------------------------------
bayes_tree <- read.tree(text = tree_txt_clean)

## ---------------------------------------------------------
## 6. Standardiziraj tip labels za usporedbu s ML stablom
## ---------------------------------------------------------
normalize_tips <- function(x) {
  x <- trimws(x)
  x <- gsub("^['\"]|['\"]$", "", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

bayes_tree$tip.label <- normalize_tips(bayes_tree$tip.label)

## ---------------------------------------------------------
## 7. Provjere
## ---------------------------------------------------------
cat("Broj tipova:", length(bayes_tree$tip.label), "\n")
cat("Broj internih čvorova:", bayes_tree$Nnode, "\n")
cat("Broj node labela:", length(bayes_tree$node.label), "\n")
cat("Prvih 20 node labela:\n")
print(head(bayes_tree$node.label, 20))
cat("\nSažetak BPP:\n")
print(summary(as.numeric(bayes_tree$node.label)))

## ---------------------------------------------------------
## 8. Spremi plain Bayes tree s BPP kao node.label
## ---------------------------------------------------------
write.tree(bayes_tree, file = "Bayes_consensus_prob_as_nodelabels.tree")

#####################cp_gene tree#######################
library(ape)

bayes_file <- "consensus_trees/cp_genes/March2026_Entomoneis_cp_91taxa.nex.con.tre"
x <- readLines(bayes_file, warn = FALSE)

## ---------------------------------------------------------
## 1. Izvuci taxlabels iz taxa bloka
## ---------------------------------------------------------
taxa_start <- grep("^\\s*taxlabels\\s*$", x, ignore.case = TRUE)
taxa_end   <- grep("^\\s*;\\s*$", x)

taxa_start <- taxa_start[1]
taxa_end <- taxa_end[taxa_end > taxa_start][1]

tip_names <- x[(taxa_start + 1):(taxa_end - 1)]
tip_names <- trimws(tip_names)
tip_names <- gsub("^['\"]|['\"]$", "", tip_names)

# mapa: 1 -> prvi taxlabel, 2 -> drugi taxlabel, ...
tip_map <- setNames(tip_names, as.character(seq_along(tip_names)))

## ---------------------------------------------------------
## 2. Nađi tree line i uzmi puni tree string
## ---------------------------------------------------------
tree_idx <- grep("^\\s*tree\\s+", x, ignore.case = TRUE)
tree_line <- x[tree_idx[1]]

parts <- strsplit(tree_line, "=", fixed = TRUE)[[1]]
tree_txt <- paste(parts[-1], collapse = "=")
tree_txt <- trimws(tree_txt)

## ---------------------------------------------------------
## 3. Pretvori interni [&prob=...] u node labels
##    i makni ostale annotacije
## ---------------------------------------------------------
extract_prob_label <- function(annot) {
  m <- regmatches(annot, regexpr("prob=([0-9eE\\.\\+\\-]+)", annot, perl = TRUE))
  if (length(m) == 0 || m == "") return("")
  sub("^prob=", "", m)
}

convert_bayes_annotated_tree <- function(tree_txt) {
  chars <- strsplit(tree_txt, "")[[1]]
  out <- character(0)
  i <- 1
  n <- length(chars)
  
  while (i <= n) {
    ch <- chars[i]
    
    if (ch == "[" && i < n && chars[i + 1] == "&") {
      j <- i + 2
      depth <- 1
      
      while (j <= n && depth > 0) {
        if (chars[j] == "[") depth <- depth + 1
        if (chars[j] == "]") depth <- depth - 1
        j <- j + 1
      }
      
      annot <- paste(chars[i:(j - 1)], collapse = "")
      prev_char <- if (length(out) == 0) "" else tail(out, 1)
      prob_val <- extract_prob_label(annot)
      
      # interni čvor: annotation dolazi odmah nakon ")"
      if (prev_char == ")" && prob_val != "") {
        out <- c(out, prob_val)
      }
      
      # tip annotation preskoči
      i <- j
      next
    }
    
    out <- c(out, ch)
    i <- i + 1
  }
  
  paste(out, collapse = "")
}

tree_txt_clean <- convert_bayes_annotated_tree(tree_txt)

## makni početni [&U] ako je ostao
tree_txt_clean <- sub("^\\s*\\[&U\\]\\s*", "", tree_txt_clean, perl = TRUE)

## ---------------------------------------------------------
## 4. Zamijeni numeričke tipove pravim imenima
## ---------------------------------------------------------
# zamjena samo za tip broj neposredno prije ":" , "," ili ")"
for (i in rev(seq_along(tip_map))) {
  num <- names(tip_map)[i]
  lab <- tip_map[[i]]
  lab_safe <- paste0("'", lab, "'")
  
  tree_txt_clean <- gsub(
    paste0("([\\(,])", num, "(:)"),
    paste0("\\1", lab_safe, "\\2"),
    tree_txt_clean,
    perl = TRUE
  )
}

## ---------------------------------------------------------
## 5. Učitaj kao obično stablo
## ---------------------------------------------------------
bayes_tree <- read.tree(text = tree_txt_clean)

## ---------------------------------------------------------
## 6. Standardiziraj tip labels za usporedbu s ML stablom
## ---------------------------------------------------------
normalize_tips <- function(x) {
  x <- trimws(x)
  x <- gsub("^['\"]|['\"]$", "", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

bayes_tree$tip.label <- normalize_tips(bayes_tree$tip.label)

## ---------------------------------------------------------
## 7. Provjere
## ---------------------------------------------------------
cat("Broj tipova:", length(bayes_tree$tip.label), "\n")
cat("Broj internih čvorova:", bayes_tree$Nnode, "\n")
cat("Broj node labela:", length(bayes_tree$node.label), "\n")
cat("Prvih 20 node labela:\n")
print(head(bayes_tree$node.label, 20))
cat("\nSažetak BPP:\n")
print(summary(as.numeric(bayes_tree$node.label)))

## ---------------------------------------------------------
## 8. Spremi plain Bayes tree s BPP kao node.label
## ---------------------------------------------------------
write.tree(bayes_tree, file = "consensus_trees/cp_genes/cp_bayes_consensus_prob_as_nodelabels.tree")

#####################SSU tree#######################
library(ape)

bayes_file <- "consensus_trees/SSU/March2026_Entomoneis_aligned_89seq_SSU_masked_U-T.nex.con.tre"
x <- readLines(bayes_file, warn = FALSE)

## ---------------------------------------------------------
## 1. Izvuci taxlabels iz taxa bloka
## ---------------------------------------------------------
taxa_start <- grep("^\\s*taxlabels\\s*$", x, ignore.case = TRUE)
taxa_end   <- grep("^\\s*;\\s*$", x)

taxa_start <- taxa_start[1]
taxa_end <- taxa_end[taxa_end > taxa_start][1]

tip_names <- x[(taxa_start + 1):(taxa_end - 1)]
tip_names <- trimws(tip_names)
tip_names <- gsub("^['\"]|['\"]$", "", tip_names)

# mapa: 1 -> prvi taxlabel, 2 -> drugi taxlabel, ...
tip_map <- setNames(tip_names, as.character(seq_along(tip_names)))

## ---------------------------------------------------------
## 2. Nađi tree line i uzmi puni tree string
## ---------------------------------------------------------
tree_idx <- grep("^\\s*tree\\s+", x, ignore.case = TRUE)
tree_line <- x[tree_idx[1]]

parts <- strsplit(tree_line, "=", fixed = TRUE)[[1]]
tree_txt <- paste(parts[-1], collapse = "=")
tree_txt <- trimws(tree_txt)

## ---------------------------------------------------------
## 3. Pretvori interni [&prob=...] u node labels
##    i makni ostale annotacije
## ---------------------------------------------------------
extract_prob_label <- function(annot) {
  m <- regmatches(annot, regexpr("prob=([0-9eE\\.\\+\\-]+)", annot, perl = TRUE))
  if (length(m) == 0 || m == "") return("")
  sub("^prob=", "", m)
}

convert_bayes_annotated_tree <- function(tree_txt) {
  chars <- strsplit(tree_txt, "")[[1]]
  out <- character(0)
  i <- 1
  n <- length(chars)
  
  while (i <= n) {
    ch <- chars[i]
    
    if (ch == "[" && i < n && chars[i + 1] == "&") {
      j <- i + 2
      depth <- 1
      
      while (j <= n && depth > 0) {
        if (chars[j] == "[") depth <- depth + 1
        if (chars[j] == "]") depth <- depth - 1
        j <- j + 1
      }
      
      annot <- paste(chars[i:(j - 1)], collapse = "")
      prev_char <- if (length(out) == 0) "" else tail(out, 1)
      prob_val <- extract_prob_label(annot)
      
      # interni čvor: annotation dolazi odmah nakon ")"
      if (prev_char == ")" && prob_val != "") {
        out <- c(out, prob_val)
      }
      
      # tip annotation preskoči
      i <- j
      next
    }
    
    out <- c(out, ch)
    i <- i + 1
  }
  
  paste(out, collapse = "")
}

tree_txt_clean <- convert_bayes_annotated_tree(tree_txt)

## makni početni [&U] ako je ostao
tree_txt_clean <- sub("^\\s*\\[&U\\]\\s*", "", tree_txt_clean, perl = TRUE)

## ---------------------------------------------------------
## 4. Zamijeni numeričke tipove pravim imenima
## ---------------------------------------------------------
# zamjena samo za tip broj neposredno prije ":" , "," ili ")"
for (i in rev(seq_along(tip_map))) {
  num <- names(tip_map)[i]
  lab <- tip_map[[i]]
  lab_safe <- paste0("'", lab, "'")
  
  tree_txt_clean <- gsub(
    paste0("([\\(,])", num, "(:)"),
    paste0("\\1", lab_safe, "\\2"),
    tree_txt_clean,
    perl = TRUE
  )
}

## ---------------------------------------------------------
## 5. Učitaj kao obično stablo
## ---------------------------------------------------------
bayes_tree <- read.tree(text = tree_txt_clean)

## ---------------------------------------------------------
## 6. Standardiziraj tip labels za usporedbu s ML stablom
## ---------------------------------------------------------
normalize_tips <- function(x) {
  x <- trimws(x)
  x <- gsub("^['\"]|['\"]$", "", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

bayes_tree$tip.label <- normalize_tips(bayes_tree$tip.label)

## ---------------------------------------------------------
## 7. Provjere
## ---------------------------------------------------------
cat("Broj tipova:", length(bayes_tree$tip.label), "\n")
cat("Broj internih čvorova:", bayes_tree$Nnode, "\n")
cat("Broj node labela:", length(bayes_tree$node.label), "\n")
cat("Prvih 20 node labela:\n")
print(head(bayes_tree$node.label, 20))
cat("\nSažetak BPP:\n")
print(summary(as.numeric(bayes_tree$node.label)))

## ---------------------------------------------------------
## 8. Spremi plain Bayes tree s BPP kao node.label
## ---------------------------------------------------------
write.tree(bayes_tree, file = "consensus_trees/SSU/SSU_bayes_consensus_prob_as_nodelables.tree")

#####################rbcL tree#######################
library(ape)

bayes_file <- "consensus_trees/rbcL/March2026_Entomoneis_rbcL_ALIGNED_103seqs.nex.con.tre"
x <- readLines(bayes_file, warn = FALSE)

## ---------------------------------------------------------
## 1. Izvuci taxlabels iz taxa bloka
## ---------------------------------------------------------
taxa_start <- grep("^\\s*taxlabels\\s*$", x, ignore.case = TRUE)
taxa_end   <- grep("^\\s*;\\s*$", x)

taxa_start <- taxa_start[1]
taxa_end <- taxa_end[taxa_end > taxa_start][1]

tip_names <- x[(taxa_start + 1):(taxa_end - 1)]
tip_names <- trimws(tip_names)
tip_names <- gsub("^['\"]|['\"]$", "", tip_names)

# mapa: 1 -> prvi taxlabel, 2 -> drugi taxlabel, ...
tip_map <- setNames(tip_names, as.character(seq_along(tip_names)))

## ---------------------------------------------------------
## 2. Nađi tree line i uzmi puni tree string
## ---------------------------------------------------------
tree_idx <- grep("^\\s*tree\\s+", x, ignore.case = TRUE)
tree_line <- x[tree_idx[1]]

parts <- strsplit(tree_line, "=", fixed = TRUE)[[1]]
tree_txt <- paste(parts[-1], collapse = "=")
tree_txt <- trimws(tree_txt)

## ---------------------------------------------------------
## 3. Pretvori interni [&prob=...] u node labels
##    i makni ostale annotacije
## ---------------------------------------------------------
extract_prob_label <- function(annot) {
  m <- regmatches(annot, regexpr("prob=([0-9eE\\.\\+\\-]+)", annot, perl = TRUE))
  if (length(m) == 0 || m == "") return("")
  sub("^prob=", "", m)
}

convert_bayes_annotated_tree <- function(tree_txt) {
  chars <- strsplit(tree_txt, "")[[1]]
  out <- character(0)
  i <- 1
  n <- length(chars)
  
  while (i <= n) {
    ch <- chars[i]
    
    if (ch == "[" && i < n && chars[i + 1] == "&") {
      j <- i + 2
      depth <- 1
      
      while (j <= n && depth > 0) {
        if (chars[j] == "[") depth <- depth + 1
        if (chars[j] == "]") depth <- depth - 1
        j <- j + 1
      }
      
      annot <- paste(chars[i:(j - 1)], collapse = "")
      prev_char <- if (length(out) == 0) "" else tail(out, 1)
      prob_val <- extract_prob_label(annot)
      
      # interni čvor: annotation dolazi odmah nakon ")"
      if (prev_char == ")" && prob_val != "") {
        out <- c(out, prob_val)
      }
      
      # tip annotation preskoči
      i <- j
      next
    }
    
    out <- c(out, ch)
    i <- i + 1
  }
  
  paste(out, collapse = "")
}

tree_txt_clean <- convert_bayes_annotated_tree(tree_txt)

## makni početni [&U] ako je ostao
tree_txt_clean <- sub("^\\s*\\[&U\\]\\s*", "", tree_txt_clean, perl = TRUE)

## ---------------------------------------------------------
## 4. Zamijeni numeričke tipove pravim imenima
## ---------------------------------------------------------
# zamjena samo za tip broj neposredno prije ":" , "," ili ")"
for (i in rev(seq_along(tip_map))) {
  num <- names(tip_map)[i]
  lab <- tip_map[[i]]
  lab_safe <- paste0("'", lab, "'")
  
  tree_txt_clean <- gsub(
    paste0("([\\(,])", num, "(:)"),
    paste0("\\1", lab_safe, "\\2"),
    tree_txt_clean,
    perl = TRUE
  )
}

## ---------------------------------------------------------
## 5. Učitaj kao obično stablo
## ---------------------------------------------------------
bayes_tree <- read.tree(text = tree_txt_clean)

## ---------------------------------------------------------
## 6. Standardiziraj tip labels za usporedbu s ML stablom
## ---------------------------------------------------------
normalize_tips <- function(x) {
  x <- trimws(x)
  x <- gsub("^['\"]|['\"]$", "", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

bayes_tree$tip.label <- normalize_tips(bayes_tree$tip.label)

## ---------------------------------------------------------
## 7. Provjere
## ---------------------------------------------------------
cat("Broj tipova:", length(bayes_tree$tip.label), "\n")
cat("Broj internih čvorova:", bayes_tree$Nnode, "\n")
cat("Broj node labela:", length(bayes_tree$node.label), "\n")
cat("Prvih 20 node labela:\n")
print(head(bayes_tree$node.label, 20))
cat("\nSažetak BPP:\n")
print(summary(as.numeric(bayes_tree$node.label)))

## ---------------------------------------------------------
## 8. Spremi plain Bayes tree s BPP kao node.label
## ---------------------------------------------------------
write.tree(bayes_tree, file = "consensus_trees/rbcL/rbcL_bayes_consensus_prob_as_nodelables.tree")


#####################psbC tree#######################
library(ape)

bayes_file <- "consensus_trees/psbC/March2026_Entomoneis_psbC_ALIGNED_92seqs.nex.con.tre"
x <- readLines(bayes_file, warn = FALSE)

## ---------------------------------------------------------
## 1. Izvuci taxlabels iz taxa bloka
## ---------------------------------------------------------
taxa_start <- grep("^\\s*taxlabels\\s*$", x, ignore.case = TRUE)
taxa_end   <- grep("^\\s*;\\s*$", x)

taxa_start <- taxa_start[1]
taxa_end <- taxa_end[taxa_end > taxa_start][1]

tip_names <- x[(taxa_start + 1):(taxa_end - 1)]
tip_names <- trimws(tip_names)
tip_names <- gsub("^['\"]|['\"]$", "", tip_names)

# mapa: 1 -> prvi taxlabel, 2 -> drugi taxlabel, ...
tip_map <- setNames(tip_names, as.character(seq_along(tip_names)))

## ---------------------------------------------------------
## 2. Nađi tree line i uzmi puni tree string
## ---------------------------------------------------------
tree_idx <- grep("^\\s*tree\\s+", x, ignore.case = TRUE)
tree_line <- x[tree_idx[1]]

parts <- strsplit(tree_line, "=", fixed = TRUE)[[1]]
tree_txt <- paste(parts[-1], collapse = "=")
tree_txt <- trimws(tree_txt)

## ---------------------------------------------------------
## 3. Pretvori interni [&prob=...] u node labels
##    i makni ostale annotacije
## ---------------------------------------------------------
extract_prob_label <- function(annot) {
  m <- regmatches(annot, regexpr("prob=([0-9eE\\.\\+\\-]+)", annot, perl = TRUE))
  if (length(m) == 0 || m == "") return("")
  sub("^prob=", "", m)
}

convert_bayes_annotated_tree <- function(tree_txt) {
  chars <- strsplit(tree_txt, "")[[1]]
  out <- character(0)
  i <- 1
  n <- length(chars)
  
  while (i <= n) {
    ch <- chars[i]
    
    if (ch == "[" && i < n && chars[i + 1] == "&") {
      j <- i + 2
      depth <- 1
      
      while (j <= n && depth > 0) {
        if (chars[j] == "[") depth <- depth + 1
        if (chars[j] == "]") depth <- depth - 1
        j <- j + 1
      }
      
      annot <- paste(chars[i:(j - 1)], collapse = "")
      prev_char <- if (length(out) == 0) "" else tail(out, 1)
      prob_val <- extract_prob_label(annot)
      
      # interni čvor: annotation dolazi odmah nakon ")"
      if (prev_char == ")" && prob_val != "") {
        out <- c(out, prob_val)
      }
      
      # tip annotation preskoči
      i <- j
      next
    }
    
    out <- c(out, ch)
    i <- i + 1
  }
  
  paste(out, collapse = "")
}

tree_txt_clean <- convert_bayes_annotated_tree(tree_txt)

## makni početni [&U] ako je ostao
tree_txt_clean <- sub("^\\s*\\[&U\\]\\s*", "", tree_txt_clean, perl = TRUE)

## ---------------------------------------------------------
## 4. Zamijeni numeričke tipove pravim imenima
## ---------------------------------------------------------
# zamjena samo za tip broj neposredno prije ":" , "," ili ")"
for (i in rev(seq_along(tip_map))) {
  num <- names(tip_map)[i]
  lab <- tip_map[[i]]
  lab_safe <- paste0("'", lab, "'")
  
  tree_txt_clean <- gsub(
    paste0("([\\(,])", num, "(:)"),
    paste0("\\1", lab_safe, "\\2"),
    tree_txt_clean,
    perl = TRUE
  )
}

## ---------------------------------------------------------
## 5. Učitaj kao obično stablo
## ---------------------------------------------------------
bayes_tree <- read.tree(text = tree_txt_clean)

## ---------------------------------------------------------
## 6. Standardiziraj tip labels za usporedbu s ML stablom
## ---------------------------------------------------------
normalize_tips <- function(x) {
  x <- trimws(x)
  x <- gsub("^['\"]|['\"]$", "", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

bayes_tree$tip.label <- normalize_tips(bayes_tree$tip.label)

## ---------------------------------------------------------
## 7. Provjere
## ---------------------------------------------------------
cat("Broj tipova:", length(bayes_tree$tip.label), "\n")
cat("Broj internih čvorova:", bayes_tree$Nnode, "\n")
cat("Broj node labela:", length(bayes_tree$node.label), "\n")
cat("Prvih 20 node labela:\n")
print(head(bayes_tree$node.label, 20))
cat("\nSažetak BPP:\n")
print(summary(as.numeric(bayes_tree$node.label)))

## ---------------------------------------------------------
## 8. Spremi plain Bayes tree s BPP kao node.label
## ---------------------------------------------------------
write.tree(bayes_tree, file = "consensus_trees/psbC/psbCL_bayes_consensus_prob_as_nodelables.tree")
