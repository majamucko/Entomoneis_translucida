## ==========================================================
## ML + Bayes consensus support mapping and publication plots
## ==========================================================

setwd("D:/Maja/Entomoneis/R/consensus_trees/")

###################################################################################
####################################3gene dataset##################################
###################################################################################
## ---------------------------------------------------------
## 0. Packages
## ---------------------------------------------------------
packages <- c("ape", "phangorn", "ggplot2", "dplyr")
to_install <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(to_install) > 0) install.packages(to_install)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("ggtree", quietly = TRUE)) BiocManager::install("ggtree")

library(ape)
library(phangorn)
library(ggplot2)
library(dplyr)
library(ggtree)

## ---------------------------------------------------------
## 1. Input files
## ---------------------------------------------------------
ml_file <- "consensus_trees/3gene/ML_three_gene_105seq_partitions.txt.treefile"
bayes_file <- "consensus_trees/3gene/Bayes_consensus_prob_as_nodelabels.tree"

ml_tree <- read.tree(ml_file)
bayes_tree <- read.tree(bayes_file)

if (inherits(bayes_tree, "multiPhylo")) {
  bayes_tree <- bayes_tree[[1]]
}

## ---------------------------------------------------------
## 2. Normalize tip labels
## ---------------------------------------------------------
normalize_tips <- function(x) {
  x <- trimws(x)
  x <- gsub("^['\"]|['\"]$", "", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

ml_tree$tip.label <- normalize_tips(ml_tree$tip.label)
bayes_tree$tip.label <- normalize_tips(bayes_tree$tip.label)

cat("U ML, a nema ih u Bayes:\n")
print(setdiff(ml_tree$tip.label, bayes_tree$tip.label))
cat("U Bayes, a nema ih u ML:\n")
print(setdiff(bayes_tree$tip.label, ml_tree$tip.label))

if (!setequal(ml_tree$tip.label, bayes_tree$tip.label)) {
  stop("ML and Bayes trees still do not contain the same normalized tip labels.")
}

if (anyDuplicated(ml_tree$tip.label) > 0) stop("Duplicated tip labels in ML tree.")
if (anyDuplicated(bayes_tree$tip.label) > 0) stop("Duplicated tip labels in Bayes tree.")

## ---------------------------------------------------------
## 3. Root BOTH trees first on Eunotia
## ---------------------------------------------------------
outgroup_taxa <- c(
  "Eunotia_pectinalis_NIES461",
  "Eunotia_glacialis_UTEX_FD46",
  "Eunotia_bilunaris_UTEX_FD412"
)

missing_out_ml <- setdiff(outgroup_taxa, ml_tree$tip.label)
missing_out_bayes <- setdiff(outgroup_taxa, bayes_tree$tip.label)

if (length(missing_out_ml) > 0) stop(paste("Missing outgroup in ML:", paste(missing_out_ml, collapse=", ")))
if (length(missing_out_bayes) > 0) stop(paste("Missing outgroup in Bayes:", paste(missing_out_bayes, collapse=", ")))

ml_tree <- root(ml_tree, outgroup = outgroup_taxa, resolve.root = TRUE)
bayes_tree <- root(bayes_tree, outgroup = outgroup_taxa, resolve.root = TRUE)

## Optional but useful for plotting order
ml_tree <- ladderize(ml_tree, right = TRUE)
bayes_tree <- ladderize(bayes_tree, right = TRUE)

## ---------------------------------------------------------
## 4. Helper functions
## ---------------------------------------------------------
get_clade_list <- function(tr) {
  n_tips <- length(tr$tip.label)
  n_nodes <- tr$Nnode
  out <- vector("list", n_nodes)
  names(out) <- as.character((n_tips + 1):(n_tips + n_nodes))
  
  for (node in (n_tips + 1):(n_tips + n_nodes)) {
    desc <- Descendants(tr, node, type = "tips")[[1]]
    out[[as.character(node)]] <- sort(tr$tip.label[desc])
  }
  out
}

clade_key <- function(x) paste(sort(x), collapse = "||")

fmt_bs <- function(x) {
  if (is.null(x) || is.na(x) || x == "") return(NA_character_)
  x_num <- suppressWarnings(as.numeric(x))
  if (is.na(x_num)) return(as.character(x))
  if (x_num <= 1) {
    as.character(round(100 * x_num, 0))
  } else {
    as.character(round(x_num, 0))
  }
}

fmt_bpp <- function(x) {
  if (is.null(x) || is.na(x) || x == "") return(NA_character_)
  x_num <- suppressWarnings(as.numeric(x))
  if (is.na(x_num)) return(as.character(x))
  if (x_num > 1) x_num <- x_num / 100
  sprintf("%.2f", x_num)
}

## ---------------------------------------------------------
## 5. Read support values
## ---------------------------------------------------------
ml_bs_raw <- ml_tree$node.label
bayes_bpp_raw <- bayes_tree$node.label

if (is.null(ml_bs_raw)) ml_bs_raw <- rep(NA_character_, ml_tree$Nnode)
if (is.null(bayes_bpp_raw)) bayes_bpp_raw <- rep(NA_character_, bayes_tree$Nnode)

length(ml_bs_raw) <- ml_tree$Nnode
length(bayes_bpp_raw) <- bayes_tree$Nnode

## ---------------------------------------------------------
## 6. Map Bayes BPP to ML by clade identity
## ---------------------------------------------------------
ml_clades <- get_clade_list(ml_tree)
bayes_clades <- get_clade_list(bayes_tree)

ml_keys <- sapply(ml_clades, clade_key)
bayes_keys <- sapply(bayes_clades, clade_key)

ml_lookup <- setNames(as.integer(names(ml_clades)), ml_keys)

mapped_bpp <- rep(NA_character_, ml_tree$Nnode)

for (i in seq_along(bayes_clades)) {
  key <- bayes_keys[i]
  bayes_node_number <- as.integer(names(bayes_clades)[i])
  
  if (key %in% names(ml_lookup)) {
    ml_node_number <- ml_lookup[[key]]
    
    ml_internal_idx <- ml_node_number - length(ml_tree$tip.label)
    bayes_internal_idx <- bayes_node_number - length(bayes_tree$tip.label)
    
    mapped_bpp[ml_internal_idx] <- bayes_bpp_raw[bayes_internal_idx]
  }
}

## ---------------------------------------------------------
## 7. Build BS/BPP labels
## ---------------------------------------------------------
ml_bs_fmt <- vapply(ml_bs_raw, fmt_bs, character(1))
mapped_bpp_fmt <- vapply(mapped_bpp, fmt_bpp, character(1))

combined_labels <- character(ml_tree$Nnode)

for (i in seq_len(ml_tree$Nnode)) {
  bs <- ml_bs_fmt[i]
  bpp <- mapped_bpp_fmt[i]
  
  if (!is.na(bs) && !is.na(bpp)) {
    combined_labels[i] <- paste0(bs, "/", bpp)
  } else if (!is.na(bs) && is.na(bpp)) {
    combined_labels[i] <- paste0(bs, "/")
  } else if (is.na(bs) && !is.na(bpp)) {
    combined_labels[i] <- paste0("/", bpp)
  } else {
    combined_labels[i] <- ""
  }
}

ml_tree_combined <- ml_tree
ml_tree_combined$node.label <- combined_labels

## ---------------------------------------------------------
## 8. Save table and tree
## ---------------------------------------------------------
node_table <- data.frame(
  ml_node = (length(ml_tree$tip.label) + 1):(length(ml_tree$tip.label) + ml_tree$Nnode),
  BS_raw = ml_bs_raw,
  BS = ml_bs_fmt,
  BPP_raw = mapped_bpp,
  BPP = mapped_bpp_fmt,
  BS_BPP = combined_labels,
  stringsAsFactors = FALSE
)

write.csv(node_table, "consensus_trees/3gene/ML_Bayes_node_support_mapping_rooted.csv", row.names = FALSE)
write.tree(ml_tree_combined, file = "consensus_trees/3gene/3gene_ML_tree_with_BS_BPP_labels_rooted.newick")
write.nexus(ml_tree_combined, file = "consensus_trees/3gene/3gene_ML_tree_with_BS_BPP_labels_rooted.nex")

## ---------------------------------------------------------
## 9. Prepare plotting data for strong support only
##    Show only nodes with BS >= 50 AND BPP >= 0.5
## ---------------------------------------------------------
bs_num <- suppressWarnings(as.numeric(ml_bs_fmt))
bpp_num <- suppressWarnings(as.numeric(mapped_bpp_fmt))

plot_df <- data.frame(
  node = (length(ml_tree_combined$tip.label) + 1):(length(ml_tree_combined$tip.label) + ml_tree_combined$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

## ---------------------------------------------------------
## 10. Plot with ggtree
## ---------------------------------------------------------
plot_df <- data.frame(
  node = (length(ml_tree_combined$tip.label) + 1):(length(ml_tree_combined$tip.label) + ml_tree_combined$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  bs_bpp_label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

p <- ggtree(ml_tree_combined)

tree_data <- as.data.frame(p$data)

label_data <- merge(
  tree_data,
  plot_df[, c("node", "bs_bpp_label", "strong_node")],
  by = "node",
  all.x = TRUE,
  sort = FALSE
)

p_final <- ggtree(ml_tree_combined) +
  geom_tiplab(size = 3.6, align = FALSE) +
  geom_text(
    data = subset(label_data, !isTip & !is.na(bs_bpp_label)),
    aes(x = x, y = y, label = bs_bpp_label),
    size = 3.2,
    hjust = -0.15,
    vjust = -0.3,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & strong_node %in% TRUE),
    aes(x = x, y = y),
    shape = 21,
    size = 2.8,
    fill = "white",
    color = "black",
    stroke = 0.5,
    inherit.aes = FALSE
  ) +
  theme_tree2()

print(p_final)


## =========================================================
## FINAL TREE FOR PAPER
## Requires in workspace:
##   ml_tree_combined
##   ml_bs_fmt
##   mapped_bpp_fmt
## =========================================================

## Packages
packages <- c("ape", "ggplot2", "dplyr")
to_install <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(to_install) > 0) install.packages(to_install)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("ggtree", quietly = TRUE)) BiocManager::install("ggtree")

library(ape)
library(ggplot2)
library(dplyr)
library(ggtree)

## ---------------------------------------------------------
## 1. Root on Eunotia clade as outgroup
## ---------------------------------------------------------
eunotia_taxa <- c(
  "Eunotia_pectinalis_NIES461",
  "Eunotia_glacialis_UTEX_FD46",
  "Eunotia_bilunaris_UTEX_FD412"
)

tree_plot <- root(
  ml_tree_combined,
  outgroup = eunotia_taxa,
  resolve.root = TRUE
)

tree_plot <- ladderize(tree_plot, right = TRUE)

## ---------------------------------------------------------
## 2. Numeric BS and BPP
## ---------------------------------------------------------
bs_num  <- suppressWarnings(as.numeric(ml_bs_fmt))
bpp_num <- suppressWarnings(as.numeric(mapped_bpp_fmt))

## ---------------------------------------------------------
## 3. Node support table
## Show only BS >= 50 AND BPP >= 0.5
## ---------------------------------------------------------
plot_df <- data.frame(
  node = (length(tree_plot$tip.label) + 1):(length(tree_plot$tip.label) + tree_plot$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  bs_bpp_label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  perfect_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num == 100 & round(bpp_num, 2) == 1.00,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

## ---------------------------------------------------------
## 4. Tip label formatting
## Italic genus + species, rest plain
## ---------------------------------------------------------
tip_df <- data.frame(
  label = tree_plot$tip.label,
  stringsAsFactors = FALSE
)

make_mixed_label <- function(x) {
  parts <- unlist(strsplit(x, "_"))
  
  if (length(parts) >= 2) {
    latin <- paste(parts[1:2], collapse = " ")
    rest <- if (length(parts) > 2) paste(parts[3:length(parts)], collapse = " ") else ""
    
    if (nzchar(rest)) {
      return(paste0("italic('", latin, "')~'", rest, "'"))
    } else {
      return(paste0("italic('", latin, "')"))
    }
  } else {
    return(paste0("'", x, "'"))
  }
}

tip_df$tip_label_parsed <- vapply(tip_df$label, make_mixed_label, character(1))

## ---------------------------------------------------------
## 5. Get tree coordinates and merge plotting data
## ---------------------------------------------------------
p0 <- ggtree(tree_plot, linewidth = 0.9)
tree_data <- as.data.frame(p0$data)

label_data <- merge(tree_data, plot_df, by = "node", all.x = TRUE, sort = FALSE)
label_data <- merge(label_data, tip_df, by = "label", all.x = TRUE, sort = FALSE)

xmax <- max(tree_data$x, na.rm = TRUE)

## ---------------------------------------------------------
## 6. Final plot
## ---------------------------------------------------------
p_final <- ggtree(tree_plot, linewidth = 0.9) +
  geom_tiplab(
    data = subset(label_data, isTip),
    aes(label = tip_label_parsed),
    parse = TRUE,
    align = TRUE,
    linetype = "dotted",
    linesize = 0.45,
    offset = 0.03,
    size = 3.8
  ) +
  geom_text(
    data = subset(label_data, !isTip & !is.na(bs_bpp_label)),
    aes(x = x + 0.004, y = y + 0.7, label = bs_bpp_label),
    size = 3.3,
    hjust = 0,
    vjust = 0,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & strong_node %in% TRUE & !perfect_node %in% TRUE),
    aes(x = x, y = y),
    shape = 21,
    size = 2.8,
    fill = "white",
    color = "black",
    stroke = 0.55,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & perfect_node %in% TRUE),
    aes(x = x, y = y),
    shape = 16,
    size = 2.4,
    color = "black",
    inherit.aes = FALSE
  ) +
  xlim(0, xmax + 0.35) +
  scale_y_continuous(expand = expansion(add = 1.0)) +
  theme_tree2() +
  theme(
    plot.margin = margin(10, 80, 10, 10)
  )

print(p_final)

## ---------------------------------------------------------
## 7. Export
## ---------------------------------------------------------
ggsave(
  filename = "consensus_trees/3gene/3gene_ML_BS_BPP_final_rooted_Eunotia.pdf",
  plot = p_final,
  width = 14,
  height = 24,
  units = "in"
)

ggsave(
  filename = "consensus_trees/3gene/3gene_ML_BS_BPP_final_rooted_Eunotia.png",
  plot = p_final,
  width = 14,
  height = 24,
  units = "in",
  dpi = 300
)


###################################################################################
####################################cp_gene dataset##################################
###################################################################################

library(ape)
library(phangorn)
library(ggplot2)
library(dplyr)
library(ggtree)

## ---------------------------------------------------------
## 1. Input files
## ---------------------------------------------------------
ml_file <- "consensus_trees/cp_genes/cp_partitions.txt.treefile"
bayes_file <- "consensus_trees/cp_genes/cp_bayes_consensus_prob_as_nodelabels.tree"

ml_tree <- read.tree(ml_file)
bayes_tree <- read.tree(bayes_file)

if (inherits(bayes_tree, "multiPhylo")) {
  bayes_tree <- bayes_tree[[1]]
}

## ---------------------------------------------------------
## 2. Normalize tip labels
## ---------------------------------------------------------
normalize_tips <- function(x) {
  x <- trimws(x)
  x <- gsub("^['\"]|['\"]$", "", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

ml_tree$tip.label <- normalize_tips(ml_tree$tip.label)
bayes_tree$tip.label <- normalize_tips(bayes_tree$tip.label)

cat("U ML, a nema ih u Bayes:\n")
print(setdiff(ml_tree$tip.label, bayes_tree$tip.label))
cat("U Bayes, a nema ih u ML:\n")
print(setdiff(bayes_tree$tip.label, ml_tree$tip.label))

if (!setequal(ml_tree$tip.label, bayes_tree$tip.label)) {
  stop("ML and Bayes trees still do not contain the same normalized tip labels.")
}

if (anyDuplicated(ml_tree$tip.label) > 0) stop("Duplicated tip labels in ML tree.")
if (anyDuplicated(bayes_tree$tip.label) > 0) stop("Duplicated tip labels in Bayes tree.")

## ---------------------------------------------------------
## 3. Root BOTH trees first on Eunotia
## ---------------------------------------------------------
outgroup_taxa <- c(
  "Eunotia_pectinalis_NIES461",
  "Eunotia_glacialis_UTEX_FD46",
  "Eunotia_bilunaris_UTEX_FD412"
)

missing_out_ml <- setdiff(outgroup_taxa, ml_tree$tip.label)
missing_out_bayes <- setdiff(outgroup_taxa, bayes_tree$tip.label)

if (length(missing_out_ml) > 0) stop(paste("Missing outgroup in ML:", paste(missing_out_ml, collapse=", ")))
if (length(missing_out_bayes) > 0) stop(paste("Missing outgroup in Bayes:", paste(missing_out_bayes, collapse=", ")))

ml_tree <- root(ml_tree, outgroup = outgroup_taxa, resolve.root = TRUE)
bayes_tree <- root(bayes_tree, outgroup = outgroup_taxa, resolve.root = TRUE)

## Optional but useful for plotting order
ml_tree <- ladderize(ml_tree, right = TRUE)
bayes_tree <- ladderize(bayes_tree, right = TRUE)

## ---------------------------------------------------------
## 4. Helper functions
## ---------------------------------------------------------
get_clade_list <- function(tr) {
  n_tips <- length(tr$tip.label)
  n_nodes <- tr$Nnode
  out <- vector("list", n_nodes)
  names(out) <- as.character((n_tips + 1):(n_tips + n_nodes))
  
  for (node in (n_tips + 1):(n_tips + n_nodes)) {
    desc <- Descendants(tr, node, type = "tips")[[1]]
    out[[as.character(node)]] <- sort(tr$tip.label[desc])
  }
  out
}

clade_key <- function(x) paste(sort(x), collapse = "||")

fmt_bs <- function(x) {
  if (is.null(x) || is.na(x) || x == "") return(NA_character_)
  x_num <- suppressWarnings(as.numeric(x))
  if (is.na(x_num)) return(as.character(x))
  if (x_num <= 1) {
    as.character(round(100 * x_num, 0))
  } else {
    as.character(round(x_num, 0))
  }
}

fmt_bpp <- function(x) {
  if (is.null(x) || is.na(x) || x == "") return(NA_character_)
  x_num <- suppressWarnings(as.numeric(x))
  if (is.na(x_num)) return(as.character(x))
  if (x_num > 1) x_num <- x_num / 100
  sprintf("%.2f", x_num)
}

## ---------------------------------------------------------
## 5. Read support values
## ---------------------------------------------------------
ml_bs_raw <- ml_tree$node.label
bayes_bpp_raw <- bayes_tree$node.label

if (is.null(ml_bs_raw)) ml_bs_raw <- rep(NA_character_, ml_tree$Nnode)
if (is.null(bayes_bpp_raw)) bayes_bpp_raw <- rep(NA_character_, bayes_tree$Nnode)

length(ml_bs_raw) <- ml_tree$Nnode
length(bayes_bpp_raw) <- bayes_tree$Nnode

## ---------------------------------------------------------
## 6. Map Bayes BPP to ML by clade identity
## ---------------------------------------------------------
ml_clades <- get_clade_list(ml_tree)
bayes_clades <- get_clade_list(bayes_tree)

ml_keys <- sapply(ml_clades, clade_key)
bayes_keys <- sapply(bayes_clades, clade_key)

ml_lookup <- setNames(as.integer(names(ml_clades)), ml_keys)

mapped_bpp <- rep(NA_character_, ml_tree$Nnode)

for (i in seq_along(bayes_clades)) {
  key <- bayes_keys[i]
  bayes_node_number <- as.integer(names(bayes_clades)[i])
  
  if (key %in% names(ml_lookup)) {
    ml_node_number <- ml_lookup[[key]]
    
    ml_internal_idx <- ml_node_number - length(ml_tree$tip.label)
    bayes_internal_idx <- bayes_node_number - length(bayes_tree$tip.label)
    
    mapped_bpp[ml_internal_idx] <- bayes_bpp_raw[bayes_internal_idx]
  }
}

## ---------------------------------------------------------
## 7. Build BS/BPP labels
## ---------------------------------------------------------
ml_bs_fmt <- vapply(ml_bs_raw, fmt_bs, character(1))
mapped_bpp_fmt <- vapply(mapped_bpp, fmt_bpp, character(1))

combined_labels <- character(ml_tree$Nnode)

for (i in seq_len(ml_tree$Nnode)) {
  bs <- ml_bs_fmt[i]
  bpp <- mapped_bpp_fmt[i]
  
  if (!is.na(bs) && !is.na(bpp)) {
    combined_labels[i] <- paste0(bs, "/", bpp)
  } else if (!is.na(bs) && is.na(bpp)) {
    combined_labels[i] <- paste0(bs, "/")
  } else if (is.na(bs) && !is.na(bpp)) {
    combined_labels[i] <- paste0("/", bpp)
  } else {
    combined_labels[i] <- ""
  }
}

ml_tree_combined <- ml_tree
ml_tree_combined$node.label <- combined_labels

## ---------------------------------------------------------
## 8. Save table and tree
## ---------------------------------------------------------
node_table <- data.frame(
  ml_node = (length(ml_tree$tip.label) + 1):(length(ml_tree$tip.label) + ml_tree$Nnode),
  BS_raw = ml_bs_raw,
  BS = ml_bs_fmt,
  BPP_raw = mapped_bpp,
  BPP = mapped_bpp_fmt,
  BS_BPP = combined_labels,
  stringsAsFactors = FALSE
)

write.csv(node_table, "consensus_trees/cp_genes/ML_Bayes_node_support_mapping_rooted.csv", row.names = FALSE)
write.tree(ml_tree_combined, file = "consensus_trees/cp_genes/cp_gene_ML_tree_with_BS_BPP_labels_rooted.newick")
write.nexus(ml_tree_combined, file = "consensus_trees/cp_genes/cp_gene_ML_tree_with_BS_BPP_labels_rooted.nex")

## ---------------------------------------------------------
## 9. Prepare plotting data for strong support only
##    Show only nodes with BS >= 50 AND BPP >= 0.5
## ---------------------------------------------------------
bs_num <- suppressWarnings(as.numeric(ml_bs_fmt))
bpp_num <- suppressWarnings(as.numeric(mapped_bpp_fmt))

plot_df <- data.frame(
  node = (length(ml_tree_combined$tip.label) + 1):(length(ml_tree_combined$tip.label) + ml_tree_combined$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

## ---------------------------------------------------------
## 10. Plot with ggtree
## ---------------------------------------------------------
plot_df <- data.frame(
  node = (length(ml_tree_combined$tip.label) + 1):(length(ml_tree_combined$tip.label) + ml_tree_combined$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  bs_bpp_label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

p <- ggtree(ml_tree_combined)

tree_data <- as.data.frame(p$data)

label_data <- merge(
  tree_data,
  plot_df[, c("node", "bs_bpp_label", "strong_node")],
  by = "node",
  all.x = TRUE,
  sort = FALSE
)

p_final <- ggtree(ml_tree_combined) +
  geom_tiplab(size = 3.6, align = FALSE) +
  geom_text(
    data = subset(label_data, !isTip & !is.na(bs_bpp_label)),
    aes(x = x, y = y, label = bs_bpp_label),
    size = 3.2,
    hjust = -0.15,
    vjust = -0.3,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & strong_node %in% TRUE),
    aes(x = x, y = y),
    shape = 21,
    size = 2.8,
    fill = "white",
    color = "black",
    stroke = 0.5,
    inherit.aes = FALSE
  ) +
  theme_tree2()

print(p_final)


## =========================================================
## FINAL TREE FOR PAPER
## Requires in workspace:
##   ml_tree_combined
##   ml_bs_fmt
##   mapped_bpp_fmt
## =========================================================

library(ape)
library(ggplot2)
library(dplyr)
library(ggtree)

## ---------------------------------------------------------
## 1. Root on Eunotia clade as outgroup
## ---------------------------------------------------------
eunotia_taxa <- c(
  "Eunotia_pectinalis_NIES461",
  "Eunotia_glacialis_UTEX_FD46",
  "Eunotia_bilunaris_UTEX_FD412"
)

tree_plot <- root(
  ml_tree_combined,
  outgroup = eunotia_taxa,
  resolve.root = TRUE
)

tree_plot <- ladderize(tree_plot, right = TRUE)

## ---------------------------------------------------------
## 2. Numeric BS and BPP
## ---------------------------------------------------------
bs_num  <- suppressWarnings(as.numeric(ml_bs_fmt))
bpp_num <- suppressWarnings(as.numeric(mapped_bpp_fmt))

## ---------------------------------------------------------
## 3. Node support table
## Show only BS >= 50 AND BPP >= 0.5
## ---------------------------------------------------------
plot_df <- data.frame(
  node = (length(tree_plot$tip.label) + 1):(length(tree_plot$tip.label) + tree_plot$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  bs_bpp_label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  perfect_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num == 100 & round(bpp_num, 2) == 1.00,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

## ---------------------------------------------------------
## 4. Tip label formatting
## Italic genus + species, rest plain
## ---------------------------------------------------------
tip_df <- data.frame(
  label = tree_plot$tip.label,
  stringsAsFactors = FALSE
)

make_mixed_label <- function(x) {
  parts <- unlist(strsplit(x, "_"))
  
  if (length(parts) >= 2) {
    latin <- paste(parts[1:2], collapse = " ")
    rest <- if (length(parts) > 2) paste(parts[3:length(parts)], collapse = " ") else ""
    
    if (nzchar(rest)) {
      return(paste0("italic('", latin, "')~'", rest, "'"))
    } else {
      return(paste0("italic('", latin, "')"))
    }
  } else {
    return(paste0("'", x, "'"))
  }
}

tip_df$tip_label_parsed <- vapply(tip_df$label, make_mixed_label, character(1))

## ---------------------------------------------------------
## 5. Get tree coordinates and merge plotting data
## ---------------------------------------------------------
p0 <- ggtree(tree_plot, linewidth = 0.9)
tree_data <- as.data.frame(p0$data)

label_data <- merge(tree_data, plot_df, by = "node", all.x = TRUE, sort = FALSE)
label_data <- merge(label_data, tip_df, by = "label", all.x = TRUE, sort = FALSE)

xmax <- max(tree_data$x, na.rm = TRUE)

## ---------------------------------------------------------
## 6. Final plot
## ---------------------------------------------------------
p_final <- ggtree(tree_plot, linewidth = 0.9) +
  geom_tiplab(
    data = subset(label_data, isTip),
    aes(label = tip_label_parsed),
    parse = TRUE,
    align = TRUE,
    linetype = "dotted",
    linesize = 0.45,
    offset = 0.03,
    size = 3.8
  ) +
  geom_text(
    data = subset(label_data, !isTip & !is.na(bs_bpp_label)),
    aes(x = x + 0.004, y = y + 0.7, label = bs_bpp_label),
    size = 3.3,
    hjust = 0,
    vjust = 0,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & strong_node %in% TRUE & !perfect_node %in% TRUE),
    aes(x = x, y = y),
    shape = 21,
    size = 2.8,
    fill = "white",
    color = "black",
    stroke = 0.55,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & perfect_node %in% TRUE),
    aes(x = x, y = y),
    shape = 16,
    size = 2.4,
    color = "black",
    inherit.aes = FALSE
  ) +
  xlim(0, xmax + 0.35) +
  scale_y_continuous(expand = expansion(add = 1.0)) +
  theme_tree2() +
  theme(
    plot.margin = margin(10, 80, 10, 10)
  )

print(p_final)

## ---------------------------------------------------------
## 7. Export
## ---------------------------------------------------------
ggsave(
  filename = "consensus_trees/cp_genes/cp_gene_ML_BS_BPP_final_rooted_Eunotia.pdf",
  plot = p_final,
  width = 14,
  height = 24,
  units = "in"
)

ggsave(
  filename = "consensus_trees/cp_genes/cp_gene_ML_BS_BPP_final_rooted_Eunotia.png",
  plot = p_final,
  width = 14,
  height = 24,
  units = "in",
  dpi = 300
)

###################################################################################
####################################SSU dataset##################################
###################################################################################

library(ape)
library(phangorn)
library(ggplot2)
library(dplyr)
library(ggtree)

## ---------------------------------------------------------
## 1. Input files
## ---------------------------------------------------------
ml_file <- "consensus_trees/SSU/March2026_Entomoneis_aligned_89seq_SSU_masked_U-T.fasta.treefile"
bayes_file <- "consensus_trees/SSU/SSU_bayes_consensus_prob_as_nodelables.tree"

ml_tree <- read.tree(ml_file)
bayes_tree <- read.tree(bayes_file)

if (inherits(bayes_tree, "multiPhylo")) {
  bayes_tree <- bayes_tree[[1]]
}

## ---------------------------------------------------------
## 2. Normalize tip labels
## ---------------------------------------------------------
normalize_tips <- function(x) {
  x <- trimws(x)
  x <- gsub("^['\"]|['\"]$", "", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

ml_tree$tip.label <- normalize_tips(ml_tree$tip.label)
bayes_tree$tip.label <- normalize_tips(bayes_tree$tip.label)

cat("U ML, a nema ih u Bayes:\n")
print(setdiff(ml_tree$tip.label, bayes_tree$tip.label))
cat("U Bayes, a nema ih u ML:\n")
print(setdiff(bayes_tree$tip.label, ml_tree$tip.label))

if (!setequal(ml_tree$tip.label, bayes_tree$tip.label)) {
  stop("ML and Bayes trees still do not contain the same normalized tip labels.")
}

if (anyDuplicated(ml_tree$tip.label) > 0) stop("Duplicated tip labels in ML tree.")
if (anyDuplicated(bayes_tree$tip.label) > 0) stop("Duplicated tip labels in Bayes tree.")

## ---------------------------------------------------------
## 3. Root BOTH trees first on Eunotia
## ---------------------------------------------------------
outgroup_taxa <- c(
  "Eunotia_pectinalis_NIES461",
  "Eunotia_glacialis_UTEX_FD46",
  "Eunotia_bilunaris_UTEX_FD412"
)

missing_out_ml <- setdiff(outgroup_taxa, ml_tree$tip.label)
missing_out_bayes <- setdiff(outgroup_taxa, bayes_tree$tip.label)

if (length(missing_out_ml) > 0) stop(paste("Missing outgroup in ML:", paste(missing_out_ml, collapse=", ")))
if (length(missing_out_bayes) > 0) stop(paste("Missing outgroup in Bayes:", paste(missing_out_bayes, collapse=", ")))

ml_tree <- root(ml_tree, outgroup = outgroup_taxa, resolve.root = TRUE)
bayes_tree <- root(bayes_tree, outgroup = outgroup_taxa, resolve.root = TRUE)

## Optional but useful for plotting order
ml_tree <- ladderize(ml_tree, right = TRUE)
bayes_tree <- ladderize(bayes_tree, right = TRUE)

## ---------------------------------------------------------
## 4. Helper functions
## ---------------------------------------------------------
get_clade_list <- function(tr) {
  n_tips <- length(tr$tip.label)
  n_nodes <- tr$Nnode
  out <- vector("list", n_nodes)
  names(out) <- as.character((n_tips + 1):(n_tips + n_nodes))
  
  for (node in (n_tips + 1):(n_tips + n_nodes)) {
    desc <- Descendants(tr, node, type = "tips")[[1]]
    out[[as.character(node)]] <- sort(tr$tip.label[desc])
  }
  out
}

clade_key <- function(x) paste(sort(x), collapse = "||")

fmt_bs <- function(x) {
  if (is.null(x) || is.na(x) || x == "") return(NA_character_)
  x_num <- suppressWarnings(as.numeric(x))
  if (is.na(x_num)) return(as.character(x))
  if (x_num <= 1) {
    as.character(round(100 * x_num, 0))
  } else {
    as.character(round(x_num, 0))
  }
}

fmt_bpp <- function(x) {
  if (is.null(x) || is.na(x) || x == "") return(NA_character_)
  x_num <- suppressWarnings(as.numeric(x))
  if (is.na(x_num)) return(as.character(x))
  if (x_num > 1) x_num <- x_num / 100
  sprintf("%.2f", x_num)
}

## ---------------------------------------------------------
## 5. Read support values
## ---------------------------------------------------------
ml_bs_raw <- ml_tree$node.label
bayes_bpp_raw <- bayes_tree$node.label

if (is.null(ml_bs_raw)) ml_bs_raw <- rep(NA_character_, ml_tree$Nnode)
if (is.null(bayes_bpp_raw)) bayes_bpp_raw <- rep(NA_character_, bayes_tree$Nnode)

length(ml_bs_raw) <- ml_tree$Nnode
length(bayes_bpp_raw) <- bayes_tree$Nnode

## ---------------------------------------------------------
## 6. Map Bayes BPP to ML by clade identity
## ---------------------------------------------------------
ml_clades <- get_clade_list(ml_tree)
bayes_clades <- get_clade_list(bayes_tree)

ml_keys <- sapply(ml_clades, clade_key)
bayes_keys <- sapply(bayes_clades, clade_key)

ml_lookup <- setNames(as.integer(names(ml_clades)), ml_keys)

mapped_bpp <- rep(NA_character_, ml_tree$Nnode)

for (i in seq_along(bayes_clades)) {
  key <- bayes_keys[i]
  bayes_node_number <- as.integer(names(bayes_clades)[i])
  
  if (key %in% names(ml_lookup)) {
    ml_node_number <- ml_lookup[[key]]
    
    ml_internal_idx <- ml_node_number - length(ml_tree$tip.label)
    bayes_internal_idx <- bayes_node_number - length(bayes_tree$tip.label)
    
    mapped_bpp[ml_internal_idx] <- bayes_bpp_raw[bayes_internal_idx]
  }
}

## ---------------------------------------------------------
## 7. Build BS/BPP labels
## ---------------------------------------------------------
ml_bs_fmt <- vapply(ml_bs_raw, fmt_bs, character(1))
mapped_bpp_fmt <- vapply(mapped_bpp, fmt_bpp, character(1))

combined_labels <- character(ml_tree$Nnode)

for (i in seq_len(ml_tree$Nnode)) {
  bs <- ml_bs_fmt[i]
  bpp <- mapped_bpp_fmt[i]
  
  if (!is.na(bs) && !is.na(bpp)) {
    combined_labels[i] <- paste0(bs, "/", bpp)
  } else if (!is.na(bs) && is.na(bpp)) {
    combined_labels[i] <- paste0(bs, "/")
  } else if (is.na(bs) && !is.na(bpp)) {
    combined_labels[i] <- paste0("/", bpp)
  } else {
    combined_labels[i] <- ""
  }
}

ml_tree_combined <- ml_tree
ml_tree_combined$node.label <- combined_labels

## ---------------------------------------------------------
## 8. Save table and tree
## ---------------------------------------------------------
node_table <- data.frame(
  ml_node = (length(ml_tree$tip.label) + 1):(length(ml_tree$tip.label) + ml_tree$Nnode),
  BS_raw = ml_bs_raw,
  BS = ml_bs_fmt,
  BPP_raw = mapped_bpp,
  BPP = mapped_bpp_fmt,
  BS_BPP = combined_labels,
  stringsAsFactors = FALSE
)

write.csv(node_table, "consensus_trees/SSU/ML_Bayes_node_support_mapping_rooted.csv", row.names = FALSE)
write.tree(ml_tree_combined, file = "consensus_trees/SSU/SSU_ML_tree_with_BS_BPP_labels_rooted.newick")
write.nexus(ml_tree_combined, file = "consensus_trees/SSU/SSU_ML_tree_with_BS_BPP_labels_rooted.nex")

## ---------------------------------------------------------
## 9. Prepare plotting data for strong support only
##    Show only nodes with BS >= 50 AND BPP >= 0.5
## ---------------------------------------------------------
bs_num <- suppressWarnings(as.numeric(ml_bs_fmt))
bpp_num <- suppressWarnings(as.numeric(mapped_bpp_fmt))

plot_df <- data.frame(
  node = (length(ml_tree_combined$tip.label) + 1):(length(ml_tree_combined$tip.label) + ml_tree_combined$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

## ---------------------------------------------------------
## 10. Plot with ggtree
## ---------------------------------------------------------
plot_df <- data.frame(
  node = (length(ml_tree_combined$tip.label) + 1):(length(ml_tree_combined$tip.label) + ml_tree_combined$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  bs_bpp_label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

p <- ggtree(ml_tree_combined)

tree_data <- as.data.frame(p$data)

label_data <- merge(
  tree_data,
  plot_df[, c("node", "bs_bpp_label", "strong_node")],
  by = "node",
  all.x = TRUE,
  sort = FALSE
)

p_final <- ggtree(ml_tree_combined) +
  geom_tiplab(size = 3.6, align = FALSE) +
  geom_text(
    data = subset(label_data, !isTip & !is.na(bs_bpp_label)),
    aes(x = x, y = y, label = bs_bpp_label),
    size = 3.2,
    hjust = -0.15,
    vjust = -0.3,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & strong_node %in% TRUE),
    aes(x = x, y = y),
    shape = 21,
    size = 2.8,
    fill = "white",
    color = "black",
    stroke = 0.5,
    inherit.aes = FALSE
  ) +
  theme_tree2()

print(p_final)


## =========================================================
## FINAL TREE FOR PAPER
## Requires in workspace:
##   ml_tree_combined
##   ml_bs_fmt
##   mapped_bpp_fmt
## =========================================================

library(ape)
library(ggplot2)
library(dplyr)
library(ggtree)

## ---------------------------------------------------------
## 1. Root on Eunotia clade as outgroup
## ---------------------------------------------------------
eunotia_taxa <- c(
  "Eunotia_pectinalis_NIES461",
  "Eunotia_glacialis_UTEX_FD46",
  "Eunotia_bilunaris_UTEX_FD412"
)

tree_plot <- root(
  ml_tree_combined,
  outgroup = eunotia_taxa,
  resolve.root = TRUE
)

tree_plot <- ladderize(tree_plot, right = TRUE)

## ---------------------------------------------------------
## 2. Numeric BS and BPP
## ---------------------------------------------------------
bs_num  <- suppressWarnings(as.numeric(ml_bs_fmt))
bpp_num <- suppressWarnings(as.numeric(mapped_bpp_fmt))

## ---------------------------------------------------------
## 3. Node support table
## Show only BS >= 50 AND BPP >= 0.5
## ---------------------------------------------------------
plot_df <- data.frame(
  node = (length(tree_plot$tip.label) + 1):(length(tree_plot$tip.label) + tree_plot$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  bs_bpp_label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  perfect_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num == 100 & round(bpp_num, 2) == 1.00,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

## ---------------------------------------------------------
## 4. Tip label formatting
## Italic genus + species, rest plain
## ---------------------------------------------------------
tip_df <- data.frame(
  label = tree_plot$tip.label,
  stringsAsFactors = FALSE
)

make_mixed_label <- function(x) {
  parts <- unlist(strsplit(x, "_"))
  
  if (length(parts) >= 2) {
    latin <- paste(parts[1:2], collapse = " ")
    rest <- if (length(parts) > 2) paste(parts[3:length(parts)], collapse = " ") else ""
    
    if (nzchar(rest)) {
      return(paste0("italic('", latin, "')~'", rest, "'"))
    } else {
      return(paste0("italic('", latin, "')"))
    }
  } else {
    return(paste0("'", x, "'"))
  }
}

tip_df$tip_label_parsed <- vapply(tip_df$label, make_mixed_label, character(1))

## ---------------------------------------------------------
## 5. Get tree coordinates and merge plotting data
## ---------------------------------------------------------
p0 <- ggtree(tree_plot, linewidth = 0.9)
tree_data <- as.data.frame(p0$data)

label_data <- merge(tree_data, plot_df, by = "node", all.x = TRUE, sort = FALSE)
label_data <- merge(label_data, tip_df, by = "label", all.x = TRUE, sort = FALSE)

xmax <- max(tree_data$x, na.rm = TRUE)

## ---------------------------------------------------------
## 6. Final plot
## ---------------------------------------------------------
p_final <- ggtree(tree_plot, linewidth = 0.9) +
  geom_tiplab(
    data = subset(label_data, isTip),
    aes(label = tip_label_parsed),
    parse = TRUE,
    align = TRUE,
    linetype = "dotted",
    linesize = 0.45,
    offset = 0.03,
    size = 3.8
  ) +
  geom_text(
    data = subset(label_data, !isTip & !is.na(bs_bpp_label)),
    aes(x = x + 0.004, y = y + 0.7, label = bs_bpp_label),
    size = 3.3,
    hjust = 0,
    vjust = 0,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & strong_node %in% TRUE & !perfect_node %in% TRUE),
    aes(x = x, y = y),
    shape = 21,
    size = 2.8,
    fill = "white",
    color = "black",
    stroke = 0.55,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & perfect_node %in% TRUE),
    aes(x = x, y = y),
    shape = 16,
    size = 2.4,
    color = "black",
    inherit.aes = FALSE
  ) +
  xlim(0, xmax + 0.35) +
  scale_y_continuous(expand = expansion(add = 1.0)) +
  theme_tree2() +
  theme(
    plot.margin = margin(10, 80, 10, 10)
  )

print(p_final)

## ---------------------------------------------------------
## 7. Export
## ---------------------------------------------------------
ggsave(
  filename = "consensus_trees/SSU/SSU_ML_BS_BPP_final_rooted_Eunotia.pdf",
  plot = p_final,
  width = 14,
  height = 24,
  units = "in"
)

ggsave(
  filename = "consensus_trees/SSU/SSU_ML_BS_BPP_final_rooted_Eunotia.png",
  plot = p_final,
  width = 14,
  height = 24,
  units = "in",
  dpi = 300
)


###################################################################################
####################################rbcL dataset##################################
###################################################################################

library(ape)
library(phangorn)
library(ggplot2)
library(dplyr)
library(ggtree)

## ---------------------------------------------------------
## 1. Input files
## ---------------------------------------------------------
library(ape)
library(phangorn)

ml_file <- "consensus_trees/rbcL/March2026_Entomoneis_rbcL_ALIGNED_103seqs.fasta.contree"
bayes_file <- "consensus_trees/rbcL/rbcL_bayes_consensus_prob_as_nodelables.tree"

# ML file izgleda kao NEXUS -> read.nexus
ml_tree <- read.tree(ml_file)
ml_tree$node.label
cat(readLines(ml_file, n = 50), sep = "\n")
# Bayes finalni export je plain Newick -> read.tree
bayes_tree <- read.tree(bayes_file)

if (inherits(ml_tree, "multiPhylo")) {
  ml_tree <- ml_tree[[1]]
}

if (inherits(bayes_tree, "multiPhylo")) {
  bayes_tree <- bayes_tree[[1]]
}

class(ml_tree)
class(bayes_tree)
length(ml_tree$tip.label)
length(bayes_tree$tip.label)
head(ml_tree$tip.label)
head(bayes_tree$tip.label)

## ---------------------------------------------------------
## 2. Normalize tip labels
## ---------------------------------------------------------
normalize_tips <- function(x) {
  x <- trimws(x)
  x <- gsub("^['\"]|['\"]$", "", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

ml_tree$tip.label <- normalize_tips(ml_tree$tip.label)
bayes_tree$tip.label <- normalize_tips(bayes_tree$tip.label)

cat("U ML, a nema ih u Bayes:\n")
print(setdiff(ml_tree$tip.label, bayes_tree$tip.label))
cat("U Bayes, a nema ih u ML:\n")
print(setdiff(bayes_tree$tip.label, ml_tree$tip.label))

if (!setequal(ml_tree$tip.label, bayes_tree$tip.label)) {
  stop("ML and Bayes trees still do not contain the same normalized tip labels.")
}

if (anyDuplicated(ml_tree$tip.label) > 0) stop("Duplicated tip labels in ML tree.")
if (anyDuplicated(bayes_tree$tip.label) > 0) stop("Duplicated tip labels in Bayes tree.")

## ---------------------------------------------------------
## 3. Root BOTH trees first on Eunotia
## ---------------------------------------------------------
outgroup_taxa <- c(
  "Eunotia_pectinalis_NIES461",
  "Eunotia_glacialis_UTEX_FD46",
  "Eunotia_bilunaris_UTEX_FD412"
)

missing_out_ml <- setdiff(outgroup_taxa, ml_tree$tip.label)
missing_out_bayes <- setdiff(outgroup_taxa, bayes_tree$tip.label)

if (length(missing_out_ml) > 0) stop(paste("Missing outgroup in ML:", paste(missing_out_ml, collapse=", ")))
if (length(missing_out_bayes) > 0) stop(paste("Missing outgroup in Bayes:", paste(missing_out_bayes, collapse=", ")))

ml_tree <- root(ml_tree, outgroup = outgroup_taxa, resolve.root = TRUE)
bayes_tree <- root(bayes_tree, outgroup = outgroup_taxa, resolve.root = TRUE)

## Optional but useful for plotting order
ml_tree <- ladderize(ml_tree, right = TRUE)
bayes_tree <- ladderize(bayes_tree, right = TRUE)

## ---------------------------------------------------------
## 4. Helper functions
## ---------------------------------------------------------
get_clade_list <- function(tr) {
  n_tips <- length(tr$tip.label)
  n_nodes <- tr$Nnode
  out <- vector("list", n_nodes)
  names(out) <- as.character((n_tips + 1):(n_tips + n_nodes))
  
  for (node in (n_tips + 1):(n_tips + n_nodes)) {
    desc <- Descendants(tr, node, type = "tips")[[1]]
    out[[as.character(node)]] <- sort(tr$tip.label[desc])
  }
  out
}

clade_key <- function(x) paste(sort(x), collapse = "||")

fmt_bs <- function(x) {
  if (is.null(x) || is.na(x) || x == "") return(NA_character_)
  x_num <- suppressWarnings(as.numeric(x))
  if (is.na(x_num)) return(as.character(x))
  if (x_num <= 1) {
    as.character(round(100 * x_num, 0))
  } else {
    as.character(round(x_num, 0))
  }
}

fmt_bpp <- function(x) {
  if (is.null(x) || is.na(x) || x == "") return(NA_character_)
  x_num <- suppressWarnings(as.numeric(x))
  if (is.na(x_num)) return(as.character(x))
  if (x_num > 1) x_num <- x_num / 100
  sprintf("%.2f", x_num)
}

## ---------------------------------------------------------
## 5. Read support values
## ---------------------------------------------------------
ml_bs_raw <- ml_tree$node.label
bayes_bpp_raw <- bayes_tree$node.label

if (is.null(ml_bs_raw)) ml_bs_raw <- rep(NA_character_, ml_tree$Nnode)
if (is.null(bayes_bpp_raw)) bayes_bpp_raw <- rep(NA_character_, bayes_tree$Nnode)

length(ml_bs_raw) <- ml_tree$Nnode
length(bayes_bpp_raw) <- bayes_tree$Nnode

## ---------------------------------------------------------
## 6. Map Bayes BPP to ML by clade identity
## ---------------------------------------------------------
ml_clades <- get_clade_list(ml_tree)
bayes_clades <- get_clade_list(bayes_tree)

ml_keys <- sapply(ml_clades, clade_key)
bayes_keys <- sapply(bayes_clades, clade_key)

ml_lookup <- setNames(as.integer(names(ml_clades)), ml_keys)

mapped_bpp <- rep(NA_character_, ml_tree$Nnode)

for (i in seq_along(bayes_clades)) {
  key <- bayes_keys[i]
  bayes_node_number <- as.integer(names(bayes_clades)[i])
  
  if (key %in% names(ml_lookup)) {
    ml_node_number <- ml_lookup[[key]]
    
    ml_internal_idx <- ml_node_number - length(ml_tree$tip.label)
    bayes_internal_idx <- bayes_node_number - length(bayes_tree$tip.label)
    
    mapped_bpp[ml_internal_idx] <- bayes_bpp_raw[bayes_internal_idx]
  }
}

## ---------------------------------------------------------
## 7. Build BS/BPP labels
## ---------------------------------------------------------
ml_bs_fmt <- vapply(ml_bs_raw, fmt_bs, character(1))
mapped_bpp_fmt <- vapply(mapped_bpp, fmt_bpp, character(1))

combined_labels <- character(ml_tree$Nnode)

for (i in seq_len(ml_tree$Nnode)) {
  bs <- ml_bs_fmt[i]
  bpp <- mapped_bpp_fmt[i]
  
  if (!is.na(bs) && !is.na(bpp)) {
    combined_labels[i] <- paste0(bs, "/", bpp)
  } else if (!is.na(bs) && is.na(bpp)) {
    combined_labels[i] <- paste0(bs, "/")
  } else if (is.na(bs) && !is.na(bpp)) {
    combined_labels[i] <- paste0("/", bpp)
  } else {
    combined_labels[i] <- ""
  }
}

ml_tree_combined <- ml_tree
ml_tree_combined$node.label <- combined_labels

## ---------------------------------------------------------
## 8. Save table and tree
## ---------------------------------------------------------
node_table <- data.frame(
  ml_node = (length(ml_tree$tip.label) + 1):(length(ml_tree$tip.label) + ml_tree$Nnode),
  BS_raw = ml_bs_raw,
  BS = ml_bs_fmt,
  BPP_raw = mapped_bpp,
  BPP = mapped_bpp_fmt,
  BS_BPP = combined_labels,
  stringsAsFactors = FALSE
)

write.csv(node_table, "consensus_trees/rbcL/ML_Bayes_node_support_mapping_rooted.csv", row.names = FALSE)
write.tree(ml_tree_combined, file = "consensus_trees/rbcL/rbcL_ML_tree_with_BS_BPP_labels_rooted.newick")
write.nexus(ml_tree_combined, file = "consensus_trees/rbcL/rbcL_ML_tree_with_BS_BPP_labels_rooted.nex")

## ---------------------------------------------------------
## 9. Prepare plotting data for strong support only
##    Show only nodes with BS >= 50 AND BPP >= 0.5
## ---------------------------------------------------------
bs_num <- suppressWarnings(as.numeric(ml_bs_fmt))
bpp_num <- suppressWarnings(as.numeric(mapped_bpp_fmt))

plot_df <- data.frame(
  node = (length(ml_tree_combined$tip.label) + 1):(length(ml_tree_combined$tip.label) + ml_tree_combined$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

## ---------------------------------------------------------
## 10. Plot with ggtree
## ---------------------------------------------------------
plot_df <- data.frame(
  node = (length(ml_tree_combined$tip.label) + 1):(length(ml_tree_combined$tip.label) + ml_tree_combined$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  bs_bpp_label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

p <- ggtree(ml_tree_combined)

tree_data <- as.data.frame(p$data)

label_data <- merge(
  tree_data,
  plot_df[, c("node", "bs_bpp_label", "strong_node")],
  by = "node",
  all.x = TRUE,
  sort = FALSE
)

p_final <- ggtree(ml_tree_combined) +
  geom_tiplab(size = 3.6, align = FALSE) +
  geom_text(
    data = subset(label_data, !isTip & !is.na(bs_bpp_label)),
    aes(x = x, y = y, label = bs_bpp_label),
    size = 3.2,
    hjust = -0.15,
    vjust = -0.3,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & strong_node %in% TRUE),
    aes(x = x, y = y),
    shape = 21,
    size = 2.8,
    fill = "white",
    color = "black",
    stroke = 0.5,
    inherit.aes = FALSE
  ) +
  theme_tree2()

print(p_final)


## =========================================================
## FINAL TREE FOR PAPER
## Requires in workspace:
##   ml_tree_combined
##   ml_bs_fmt
##   mapped_bpp_fmt
## =========================================================

library(ape)
library(ggplot2)
library(dplyr)
library(ggtree)

## ---------------------------------------------------------
## 1. Root on Eunotia clade as outgroup
## ---------------------------------------------------------
eunotia_taxa <- c(
  "Eunotia_pectinalis_NIES461",
  "Eunotia_glacialis_UTEX_FD46",
  "Eunotia_bilunaris_UTEX_FD412"
)

tree_plot <- root(
  ml_tree_combined,
  outgroup = eunotia_taxa,
  resolve.root = TRUE
)

tree_plot <- ladderize(tree_plot, right = TRUE)

## ---------------------------------------------------------
## 2. Numeric BS and BPP
## ---------------------------------------------------------
bs_num  <- suppressWarnings(as.numeric(ml_bs_fmt))
bpp_num <- suppressWarnings(as.numeric(mapped_bpp_fmt))

## ---------------------------------------------------------
## 3. Node support table
## Show only BS >= 50 AND BPP >= 0.5
## ---------------------------------------------------------
plot_df <- data.frame(
  node = (length(tree_plot$tip.label) + 1):(length(tree_plot$tip.label) + tree_plot$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  bs_bpp_label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  perfect_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num == 100 & round(bpp_num, 2) == 1.00,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

## ---------------------------------------------------------
## 4. Tip label formatting
## Italic genus + species, rest plain
## ---------------------------------------------------------
tip_df <- data.frame(
  label = tree_plot$tip.label,
  stringsAsFactors = FALSE
)

make_mixed_label <- function(x) {
  parts <- unlist(strsplit(x, "_"))
  
  if (length(parts) >= 2) {
    latin <- paste(parts[1:2], collapse = " ")
    rest <- if (length(parts) > 2) paste(parts[3:length(parts)], collapse = " ") else ""
    
    if (nzchar(rest)) {
      return(paste0("italic('", latin, "')~'", rest, "'"))
    } else {
      return(paste0("italic('", latin, "')"))
    }
  } else {
    return(paste0("'", x, "'"))
  }
}

tip_df$tip_label_parsed <- vapply(tip_df$label, make_mixed_label, character(1))

## ---------------------------------------------------------
## 5. Get tree coordinates and merge plotting data
## ---------------------------------------------------------
p0 <- ggtree(tree_plot, linewidth = 0.9)
tree_data <- as.data.frame(p0$data)

label_data <- merge(tree_data, plot_df, by = "node", all.x = TRUE, sort = FALSE)
label_data <- merge(label_data, tip_df, by = "label", all.x = TRUE, sort = FALSE)

xmax <- max(tree_data$x, na.rm = TRUE)

## ---------------------------------------------------------
## 6. Final plot
## ---------------------------------------------------------
p_final <- ggtree(tree_plot, linewidth = 0.9) +
  geom_tiplab(
    data = subset(label_data, isTip),
    aes(label = tip_label_parsed),
    parse = TRUE,
    align = TRUE,
    linetype = "dotted",
    linesize = 0.45,
    offset = 0.03,
    size = 3.8
  ) +
  geom_text(
    data = subset(label_data, !isTip & !is.na(bs_bpp_label)),
    aes(x = x + 0.004, y = y + 0.7, label = bs_bpp_label),
    size = 3.3,
    hjust = 0,
    vjust = 0,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & strong_node %in% TRUE & !perfect_node %in% TRUE),
    aes(x = x, y = y),
    shape = 21,
    size = 2.8,
    fill = "white",
    color = "black",
    stroke = 0.55,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & perfect_node %in% TRUE),
    aes(x = x, y = y),
    shape = 16,
    size = 2.4,
    color = "black",
    inherit.aes = FALSE
  ) +
  xlim(0, xmax + 0.35) +
  scale_y_continuous(expand = expansion(add = 1.0)) +
  theme_tree2() +
  theme(
    plot.margin = margin(10, 80, 10, 10)
  )

print(p_final)

## ---------------------------------------------------------
## 7. Export
## ---------------------------------------------------------
ggsave(
  filename = "consensus_trees/rbcL/rbcL_ML_BS_BPP_final_rooted_Eunotia.pdf",
  plot = p_final,
  width = 14,
  height = 24,
  units = "in"
)

ggsave(
  filename = "consensus_trees/rbcL/rbcL_ML_BS_BPP_final_rooted_Eunotia.png",
  plot = p_final,
  width = 14,
  height = 24,
  units = "in",
  dpi = 300
)


###################################################################################
####################################rbcL dataset##################################
###################################################################################

library(ape)
library(phangorn)
library(ggplot2)
library(dplyr)
library(ggtree)

## ---------------------------------------------------------
## 1. Input files
## ---------------------------------------------------------
library(ape)
library(phangorn)

ml_file <- "consensus_trees/psbC/March2026_Entomoneis_psbC_ALIGNED_92seqs.fasta.treefile"
bayes_file <- "consensus_trees/psbC/psbCL_bayes_consensus_prob_as_nodelables.tree"

# ML file izgleda kao NEXUS -> read.nexus
ml_tree <- read.tree(ml_file)
ml_tree$node.label
cat(readLines(ml_file, n = 50), sep = "\n")
# Bayes finalni export je plain Newick -> read.tree
bayes_tree <- read.tree(bayes_file)

if (inherits(ml_tree, "multiPhylo")) {
  ml_tree <- ml_tree[[1]]
}

if (inherits(bayes_tree, "multiPhylo")) {
  bayes_tree <- bayes_tree[[1]]
}

class(ml_tree)
class(bayes_tree)
length(ml_tree$tip.label)
length(bayes_tree$tip.label)
head(ml_tree$tip.label)
head(bayes_tree$tip.label)

## ---------------------------------------------------------
## 2. Normalize tip labels
## ---------------------------------------------------------
normalize_tips <- function(x) {
  x <- trimws(x)
  x <- gsub("^['\"]|['\"]$", "", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

ml_tree$tip.label <- normalize_tips(ml_tree$tip.label)
bayes_tree$tip.label <- normalize_tips(bayes_tree$tip.label)

cat("U ML, a nema ih u Bayes:\n")
print(setdiff(ml_tree$tip.label, bayes_tree$tip.label))
cat("U Bayes, a nema ih u ML:\n")
print(setdiff(bayes_tree$tip.label, ml_tree$tip.label))

if (!setequal(ml_tree$tip.label, bayes_tree$tip.label)) {
  stop("ML and Bayes trees still do not contain the same normalized tip labels.")
}

if (anyDuplicated(ml_tree$tip.label) > 0) stop("Duplicated tip labels in ML tree.")
if (anyDuplicated(bayes_tree$tip.label) > 0) stop("Duplicated tip labels in Bayes tree.")

## ---------------------------------------------------------
## 3. Root BOTH trees first on Eunotia
## ---------------------------------------------------------
outgroup_taxa <- c(
  "Eunotia_pectinalis_NIES461",
  "Eunotia_glacialis_UTEX_FD46",
  "Eunotia_bilunaris_UTEX_FD412"
)

missing_out_ml <- setdiff(outgroup_taxa, ml_tree$tip.label)
missing_out_bayes <- setdiff(outgroup_taxa, bayes_tree$tip.label)

if (length(missing_out_ml) > 0) stop(paste("Missing outgroup in ML:", paste(missing_out_ml, collapse=", ")))
if (length(missing_out_bayes) > 0) stop(paste("Missing outgroup in Bayes:", paste(missing_out_bayes, collapse=", ")))

ml_tree <- root(ml_tree, outgroup = outgroup_taxa, resolve.root = TRUE)
bayes_tree <- root(bayes_tree, outgroup = outgroup_taxa, resolve.root = TRUE)

## Optional but useful for plotting order
ml_tree <- ladderize(ml_tree, right = TRUE)
bayes_tree <- ladderize(bayes_tree, right = TRUE)

## ---------------------------------------------------------
## 4. Helper functions
## ---------------------------------------------------------
get_clade_list <- function(tr) {
  n_tips <- length(tr$tip.label)
  n_nodes <- tr$Nnode
  out <- vector("list", n_nodes)
  names(out) <- as.character((n_tips + 1):(n_tips + n_nodes))
  
  for (node in (n_tips + 1):(n_tips + n_nodes)) {
    desc <- Descendants(tr, node, type = "tips")[[1]]
    out[[as.character(node)]] <- sort(tr$tip.label[desc])
  }
  out
}

clade_key <- function(x) paste(sort(x), collapse = "||")

fmt_bs <- function(x) {
  if (is.null(x) || is.na(x) || x == "") return(NA_character_)
  x_num <- suppressWarnings(as.numeric(x))
  if (is.na(x_num)) return(as.character(x))
  if (x_num <= 1) {
    as.character(round(100 * x_num, 0))
  } else {
    as.character(round(x_num, 0))
  }
}

fmt_bpp <- function(x) {
  if (is.null(x) || is.na(x) || x == "") return(NA_character_)
  x_num <- suppressWarnings(as.numeric(x))
  if (is.na(x_num)) return(as.character(x))
  if (x_num > 1) x_num <- x_num / 100
  sprintf("%.2f", x_num)
}

## ---------------------------------------------------------
## 5. Read support values
## ---------------------------------------------------------
ml_bs_raw <- ml_tree$node.label
bayes_bpp_raw <- bayes_tree$node.label

if (is.null(ml_bs_raw)) ml_bs_raw <- rep(NA_character_, ml_tree$Nnode)
if (is.null(bayes_bpp_raw)) bayes_bpp_raw <- rep(NA_character_, bayes_tree$Nnode)

length(ml_bs_raw) <- ml_tree$Nnode
length(bayes_bpp_raw) <- bayes_tree$Nnode

## ---------------------------------------------------------
## 6. Map Bayes BPP to ML by clade identity
## ---------------------------------------------------------
ml_clades <- get_clade_list(ml_tree)
bayes_clades <- get_clade_list(bayes_tree)

ml_keys <- sapply(ml_clades, clade_key)
bayes_keys <- sapply(bayes_clades, clade_key)

ml_lookup <- setNames(as.integer(names(ml_clades)), ml_keys)

mapped_bpp <- rep(NA_character_, ml_tree$Nnode)

for (i in seq_along(bayes_clades)) {
  key <- bayes_keys[i]
  bayes_node_number <- as.integer(names(bayes_clades)[i])
  
  if (key %in% names(ml_lookup)) {
    ml_node_number <- ml_lookup[[key]]
    
    ml_internal_idx <- ml_node_number - length(ml_tree$tip.label)
    bayes_internal_idx <- bayes_node_number - length(bayes_tree$tip.label)
    
    mapped_bpp[ml_internal_idx] <- bayes_bpp_raw[bayes_internal_idx]
  }
}

## ---------------------------------------------------------
## 7. Build BS/BPP labels
## ---------------------------------------------------------
ml_bs_fmt <- vapply(ml_bs_raw, fmt_bs, character(1))
mapped_bpp_fmt <- vapply(mapped_bpp, fmt_bpp, character(1))

combined_labels <- character(ml_tree$Nnode)

for (i in seq_len(ml_tree$Nnode)) {
  bs <- ml_bs_fmt[i]
  bpp <- mapped_bpp_fmt[i]
  
  if (!is.na(bs) && !is.na(bpp)) {
    combined_labels[i] <- paste0(bs, "/", bpp)
  } else if (!is.na(bs) && is.na(bpp)) {
    combined_labels[i] <- paste0(bs, "/")
  } else if (is.na(bs) && !is.na(bpp)) {
    combined_labels[i] <- paste0("/", bpp)
  } else {
    combined_labels[i] <- ""
  }
}

ml_tree_combined <- ml_tree
ml_tree_combined$node.label <- combined_labels

## ---------------------------------------------------------
## 8. Save table and tree
## ---------------------------------------------------------
node_table <- data.frame(
  ml_node = (length(ml_tree$tip.label) + 1):(length(ml_tree$tip.label) + ml_tree$Nnode),
  BS_raw = ml_bs_raw,
  BS = ml_bs_fmt,
  BPP_raw = mapped_bpp,
  BPP = mapped_bpp_fmt,
  BS_BPP = combined_labels,
  stringsAsFactors = FALSE
)

write.csv(node_table, "consensus_trees/psbC/ML_Bayes_node_support_mapping_rooted.csv", row.names = FALSE)
write.tree(ml_tree_combined, file = "consensus_trees/psbC/psbC_ML_tree_with_BS_BPP_labels_rooted.newick")
write.nexus(ml_tree_combined, file = "consensus_trees/psbC/psbC_ML_tree_with_BS_BPP_labels_rooted.nex")

## ---------------------------------------------------------
## 9. Prepare plotting data for strong support only
##    Show only nodes with BS >= 50 AND BPP >= 0.5
## ---------------------------------------------------------
bs_num <- suppressWarnings(as.numeric(ml_bs_fmt))
bpp_num <- suppressWarnings(as.numeric(mapped_bpp_fmt))

plot_df <- data.frame(
  node = (length(ml_tree_combined$tip.label) + 1):(length(ml_tree_combined$tip.label) + ml_tree_combined$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

## ---------------------------------------------------------
## 10. Plot with ggtree
## ---------------------------------------------------------
plot_df <- data.frame(
  node = (length(ml_tree_combined$tip.label) + 1):(length(ml_tree_combined$tip.label) + ml_tree_combined$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  bs_bpp_label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

p <- ggtree(ml_tree_combined)

tree_data <- as.data.frame(p$data)

label_data <- merge(
  tree_data,
  plot_df[, c("node", "bs_bpp_label", "strong_node")],
  by = "node",
  all.x = TRUE,
  sort = FALSE
)

p_final <- ggtree(ml_tree_combined) +
  geom_tiplab(size = 3.6, align = FALSE) +
  geom_text(
    data = subset(label_data, !isTip & !is.na(bs_bpp_label)),
    aes(x = x, y = y, label = bs_bpp_label),
    size = 3.2,
    hjust = -0.15,
    vjust = -0.3,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & strong_node %in% TRUE),
    aes(x = x, y = y),
    shape = 21,
    size = 2.8,
    fill = "white",
    color = "black",
    stroke = 0.5,
    inherit.aes = FALSE
  ) +
  theme_tree2()

print(p_final)


## =========================================================
## FINAL TREE FOR PAPER
## Requires in workspace:
##   ml_tree_combined
##   ml_bs_fmt
##   mapped_bpp_fmt
## =========================================================

library(ape)
library(ggplot2)
library(dplyr)
library(ggtree)

## ---------------------------------------------------------
## 1. Root on Eunotia clade as outgroup
## ---------------------------------------------------------
eunotia_taxa <- c(
  "Eunotia_pectinalis_NIES461",
  "Eunotia_glacialis_UTEX_FD46",
  "Eunotia_bilunaris_UTEX_FD412"
)

tree_plot <- root(
  ml_tree_combined,
  outgroup = eunotia_taxa,
  resolve.root = TRUE
)

tree_plot <- ladderize(tree_plot, right = TRUE)

## ---------------------------------------------------------
## 2. Numeric BS and BPP
## ---------------------------------------------------------
bs_num  <- suppressWarnings(as.numeric(ml_bs_fmt))
bpp_num <- suppressWarnings(as.numeric(mapped_bpp_fmt))

## ---------------------------------------------------------
## 3. Node support table
## Show only BS >= 50 AND BPP >= 0.5
## ---------------------------------------------------------
plot_df <- data.frame(
  node = (length(tree_plot$tip.label) + 1):(length(tree_plot$tip.label) + tree_plot$Nnode),
  BS = bs_num,
  BPP = bpp_num,
  bs_bpp_label = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    paste0(bs_num, "/", sprintf("%.2f", bpp_num)),
    NA
  ),
  strong_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num >= 50 & bpp_num >= 0.5,
    TRUE, FALSE
  ),
  perfect_node = ifelse(
    !is.na(bs_num) & !is.na(bpp_num) & bs_num == 100 & round(bpp_num, 2) == 1.00,
    TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

## ---------------------------------------------------------
## 4. Tip label formatting
## Italic genus + species, rest plain
## ---------------------------------------------------------
tip_df <- data.frame(
  label = tree_plot$tip.label,
  stringsAsFactors = FALSE
)

make_mixed_label <- function(x) {
  parts <- unlist(strsplit(x, "_"))
  
  if (length(parts) >= 2) {
    latin <- paste(parts[1:2], collapse = " ")
    rest <- if (length(parts) > 2) paste(parts[3:length(parts)], collapse = " ") else ""
    
    if (nzchar(rest)) {
      return(paste0("italic('", latin, "')~'", rest, "'"))
    } else {
      return(paste0("italic('", latin, "')"))
    }
  } else {
    return(paste0("'", x, "'"))
  }
}

tip_df$tip_label_parsed <- vapply(tip_df$label, make_mixed_label, character(1))

## ---------------------------------------------------------
## 5. Get tree coordinates and merge plotting data
## ---------------------------------------------------------
p0 <- ggtree(tree_plot, linewidth = 0.9)
tree_data <- as.data.frame(p0$data)

label_data <- merge(tree_data, plot_df, by = "node", all.x = TRUE, sort = FALSE)
label_data <- merge(label_data, tip_df, by = "label", all.x = TRUE, sort = FALSE)

xmax <- max(tree_data$x, na.rm = TRUE)

## ---------------------------------------------------------
## 6. Final plot
## ---------------------------------------------------------
p_final <- ggtree(tree_plot, linewidth = 0.9) +
  geom_tiplab(
    data = subset(label_data, isTip),
    aes(label = tip_label_parsed),
    parse = TRUE,
    align = TRUE,
    linetype = "dotted",
    linesize = 0.45,
    offset = 0.03,
    size = 3.8
  ) +
  geom_text(
    data = subset(label_data, !isTip & !is.na(bs_bpp_label)),
    aes(x = x + 0.004, y = y + 0.7, label = bs_bpp_label),
    size = 3.3,
    hjust = 0,
    vjust = 0,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & strong_node %in% TRUE & !perfect_node %in% TRUE),
    aes(x = x, y = y),
    shape = 21,
    size = 2.8,
    fill = "white",
    color = "black",
    stroke = 0.55,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = subset(label_data, !isTip & perfect_node %in% TRUE),
    aes(x = x, y = y),
    shape = 16,
    size = 2.4,
    color = "black",
    inherit.aes = FALSE
  ) +
  xlim(0, xmax + 0.35) +
  scale_y_continuous(expand = expansion(add = 1.0)) +
  theme_tree2() +
  theme(
    plot.margin = margin(10, 80, 10, 10)
  )

print(p_final)

## ---------------------------------------------------------
## 7. Export
## ---------------------------------------------------------
ggsave(
  filename = "consensus_trees/psbC/psbC_ML_BS_BPP_final_rooted_Eunotia.pdf",
  plot = p_final,
  width = 14,
  height = 24,
  units = "in"
)

ggsave(
  filename = "consensus_trees/psbC/psbC_ML_BS_BPP_final_rooted_Eunotia.png",
  plot = p_final,
  width = 14,
  height = 24,
  units = "in",
  dpi = 300
)
