#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DESeq2)
  library(SummarizedExperiment)
  library(dplyr)
  library(tibble)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(cluster)
})

outdir <- "32_best_unbiased_top500_corravg_k6_DMTS"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# =========================
# Best clustering parameters from sweep
# =========================
top_variable_n <- 500
k_clusters <- 6
baseMean_min <- 10
distance_method <- "correlation"
linkage_method <- "average"

# =========================
# Input files
# =========================
vsd_file <- "03_deseq2_noPC/vsd_noPC.rds"
res_dmts_nc_file <- "03_deseq2_noPC/DESeq2_DMTS_vs_NC.csv"
res_dmts_paba_file <- "03_deseq2_noPC/DESeq2_DMTS_vs_PABA.csv"
res_paba_nc_file <- "03_deseq2_noPC/DESeq2_PABA_vs_NC.csv"

# =========================
# Load data
# =========================
vsd <- readRDS(vsd_file)
vst_mat <- assay(vsd)

meta <- as.data.frame(colData(vsd))
meta$sample <- rownames(meta)
meta$group <- factor(meta$group, levels = c("NC", "PABA", "DMTS"))

meta <- meta %>%
  arrange(group, sample) %>%
  group_by(group) %>%
  mutate(sample_label = paste0(as.character(group), "_", row_number())) %>%
  ungroup()

group_order_samples <- meta$sample
names(group_order_samples) <- meta$sample_label

res_dmts_nc <- read_csv(res_dmts_nc_file, show_col_types = FALSE) %>%
  mutate(comparison = "DMTS_vs_NC")

res_dmts_paba <- read_csv(res_dmts_paba_file, show_col_types = FALSE) %>%
  mutate(comparison = "DMTS_vs_PABA")

res_paba_nc <- read_csv(res_paba_nc_file, show_col_types = FALSE) %>%
  mutate(comparison = "PABA_vs_NC")

# =========================
# Gene annotation and noise filter
# =========================
gene_table <- res_dmts_nc %>%
  select(gene_id, GENENAME, baseMean, log2FoldChange, pvalue, padj) %>%
  filter(gene_id %in% rownames(vst_mat)) %>%
  filter(!is.na(GENENAME), GENENAME != "") %>%
  group_by(GENENAME) %>%
  slice_max(order_by = baseMean, n = 1, with_ties = FALSE) %>%
  ungroup()

is_noise_gene <- function(x) {
  grepl("^Gm[0-9]+", x) |
    grepl("Rik$", x) |
    grepl("-ps", x) |
    grepl("^Snhg", x) |
    grepl("^Speer", x) |
    grepl("^Olfr", x) |
    grepl("^Vmn", x) |
    grepl("^Mir", x) |
    grepl("^Rpl", x) |
    grepl("^Rps", x) |
    grepl("^mt-", x, ignore.case = TRUE) |
    grepl("^Hist[0-9h]", x, ignore.case = TRUE) |
    grepl("^Gm", x)
}

filtered_genes <- gene_table %>%
  filter(baseMean >= baseMean_min) %>%
  mutate(noise_gene = is_noise_gene(GENENAME)) %>%
  filter(!noise_gene)

write_csv(
  filtered_genes,
  file.path(outdir, "noise_filtered_gene_universe.csv")
)

if (nrow(filtered_genes) < top_variable_n) {
  warning("Fewer genes passed filtering than requested top_variable_n. Using all filtered genes.")
}

filtered_ids <- filtered_genes$gene_id
vst_filtered <- vst_mat[filtered_ids, meta$sample, drop = FALSE]

# variance across samples
row_var <- apply(vst_filtered, 1, var, na.rm = TRUE)

var_table <- tibble(
  gene_id = names(row_var),
  vst_variance = as.numeric(row_var)
) %>%
  left_join(filtered_genes, by = "gene_id") %>%
  arrange(desc(vst_variance))

selected_genes <- var_table %>%
  slice_head(n = min(top_variable_n, nrow(var_table)))

write_csv(
  selected_genes,
  file.path(outdir, "selected_top_variable_genes.csv")
)

# =========================
# Z-score matrix
# =========================
sel_ids <- selected_genes$gene_id
vst_sub <- vst_mat[sel_ids, meta$sample, drop = FALSE]

z_mat <- t(scale(t(vst_sub)))
z_mat[is.na(z_mat)] <- 0

# =========================
# Correlation distance + average linkage
# =========================
gene_cor <- cor(t(z_mat), method = "pearson", use = "pairwise.complete.obs")
gene_cor[is.na(gene_cor)] <- 0
gene_dist <- as.dist(1 - gene_cor)

row_hc <- hclust(gene_dist, method = linkage_method)
row_clusters <- cutree(row_hc, k = k_clusters)

# Column clustering also by correlation for unbiased sample structure
sample_cor <- cor(z_mat, method = "pearson", use = "pairwise.complete.obs")
sample_cor[is.na(sample_cor)] <- 0
sample_dist <- as.dist(1 - sample_cor)
col_hc <- hclust(sample_dist, method = linkage_method)

row_order <- row_hc$order
col_order <- col_hc$order

z_mat_rowclustered_grouporder <- z_mat[row_order, meta$sample, drop = FALSE]
z_mat_rowclustered_colclustered <- z_mat[row_order, col_order, drop = FALSE]

# =========================
# Cluster membership
# =========================
cluster_membership <- tibble(
  gene_id = names(row_clusters),
  cluster_raw = paste0("Cluster_", row_clusters)
) %>%
  left_join(selected_genes, by = "gene_id") %>%
  left_join(
    res_dmts_paba %>%
      select(gene_id, log2FC_DMTS_vs_PABA = log2FoldChange, pvalue_DMTS_vs_PABA = pvalue, padj_DMTS_vs_PABA = padj),
    by = "gene_id"
  ) %>%
  left_join(
    res_paba_nc %>%
      select(gene_id, log2FC_PABA_vs_NC = log2FoldChange, pvalue_PABA_vs_NC = pvalue, padj_PABA_vs_NC = padj),
    by = "gene_id"
  ) %>%
  rename(
    log2FC_DMTS_vs_NC = log2FoldChange,
    pvalue_DMTS_vs_NC = pvalue,
    padj_DMTS_vs_NC = padj
  )

write_csv(
  cluster_membership,
  file.path(outdir, "best_k6_cluster_membership.csv")
)

# =========================
# Plot data helper
# =========================
make_plot_df <- function(mat, sample_vector, filename) {
  row_info <- tibble(gene_id = rownames(mat)) %>%
    left_join(cluster_membership, by = "gene_id") %>%
    mutate(
      gene_label_raw = ifelse(is.na(GENENAME) | GENENAME == "", gene_id, GENENAME),
      gene_label = make.unique(gene_label_raw),
      cluster_raw = factor(cluster_raw, levels = paste0("Cluster_", seq_len(k_clusters)))
    )

  sample_info <- tibble(sample = colnames(mat)) %>%
    left_join(meta %>% select(sample, group, sample_label), by = "sample")

  plot_df <- as.data.frame(mat) %>%
    rownames_to_column("gene_id") %>%
    pivot_longer(
      cols = all_of(colnames(mat)),
      names_to = "sample",
      values_to = "z_vst"
    ) %>%
    left_join(row_info %>% select(gene_id, gene_label, cluster_raw, GENENAME, log2FC_DMTS_vs_NC, padj_DMTS_vs_NC), by = "gene_id") %>%
    left_join(sample_info, by = "sample") %>%
    mutate(
      gene_label = factor(gene_label, levels = rev(row_info$gene_label)),
      sample_label = factor(sample_label, levels = sample_info$sample_label),
      cluster_raw = factor(cluster_raw, levels = paste0("Cluster_", seq_len(k_clusters)))
    )

  write_csv(plot_df, file.path(outdir, filename))
  plot_df
}

plot_grouporder <- make_plot_df(
  z_mat_rowclustered_grouporder,
  meta$sample,
  "heatmap_source_data_group_order.csv"
)

plot_colclustered <- make_plot_df(
  z_mat_rowclustered_colclustered,
  colnames(z_mat_rowclustered_colclustered),
  "heatmap_source_data_column_clustered.csv"
)

# =========================
# Cluster group mean summary
# =========================
cluster_summary <- plot_grouporder %>%
  group_by(cluster_raw, group) %>%
  summarise(
    mean_z = mean(z_vst, na.rm = TRUE),
    sd_z = sd(z_vst, na.rm = TRUE),
    n_values = n(),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = group,
    values_from = c(mean_z, sd_z, n_values)
  ) %>%
  mutate(
    DMTS_vs_NC_mean_z = mean_z_DMTS - mean_z_NC,
    DMTS_vs_PABA_mean_z = mean_z_DMTS - mean_z_PABA,
    PABA_vs_NC_mean_z = mean_z_PABA - mean_z_NC,
    pattern_hint = case_when(
      DMTS_vs_NC_mean_z > 0.35 & DMTS_vs_PABA_mean_z > 0.35 ~ "DMTS-high",
      DMTS_vs_NC_mean_z < -0.35 & DMTS_vs_PABA_mean_z < -0.35 ~ "DMTS-low",
      abs(DMTS_vs_NC_mean_z) < 0.25 & abs(DMTS_vs_PABA_mean_z) < 0.25 ~ "weak/mixed",
      TRUE ~ "intermediate/mixed"
    )
  )

write_csv(
  cluster_summary,
  file.path(outdir, "cluster_group_mean_z_summary.csv")
)

# =========================
# Manual functional hints
# =========================
gene_sets_manual <- list(
  Cell_cycle_mitosis = c(
    "Mki67", "Ccna2", "Ccnb2", "Cdc20", "Cdc25c", "Plk1",
    "Birc5", "Cenpf", "Cenpe", "Nusap1", "Ckap2l", "Top2a",
    "Mcm2", "Mcm3", "Mcm4", "Mcm5", "Mcm6", "Mcm7",
    "Foxm1", "E2f7", "E2f8", "Kif14", "Kif20a", "Kif23",
    "Bub1", "Bub1b", "Dlgap5", "Aspm", "Pclaf", "Pimreg",
    "Nek2", "Nuf2", "Knl1", "Stmn1", "Depdc1a", "Depdc1b",
    "Hmmr", "Cenpa", "Cenpb"
  ),
  Cytotoxic_effector = c(
    "Prf1", "Gzma", "Gzmb", "Gzmk", "Gzmm", "Nkg7",
    "Ccl3", "Ccl4", "Ccl5", "Tnf", "Tnfsf8", "Tnfsf14",
    "Fasl", "Tnfsf10", "Ifng"
  ),
  ERK_MAPK_immediate = c(
    "Egr1", "Egr2", "Egr3", "Dusp1", "Dusp2", "Dusp4",
    "Dusp5", "Dusp6", "Nr4a1", "Nr4a2", "Nr4a3",
    "Fos", "Jun", "Junb", "Jund", "Ier2", "Ier3",
    "Etv4", "Etv5", "Spry1", "Spry2", "Spry4"
  ),
  Type_I_IFN_ISG = c(
    "Ifit1", "Ifit2", "Ifit3", "Isg15", "Mx1", "Mx2",
    "Oas1a", "Oas2", "Oas3", "Irf7", "Stat1", "Stat2",
    "Usp18", "Rsad2", "Ifi204", "Rtp4", "Iigp1", "Gvin1"
  ),
  Metabolism_growth_readiness = c(
    "Slc7a5", "Slc7a3", "Slc4a7", "Slc2a8", "Slc28a2",
    "Slc6a9", "Slc18a1", "Ak1", "Enpp6", "Pkm", "Ldha",
    "Hk2", "Asns", "Psat1", "Phgdh", "Myc", "Mtor", "Rheb",
    "Rps6kb1", "Eif4ebp1", "Chac1"
  ),
  Immune_activation_cytokine = c(
    "Il2ra", "Il2rb", "Il15ra", "Il18r1", "Il18rap",
    "Ly9", "P2ry14", "Tnfrsf11b", "C5ar1", "Csf1",
    "Scimp", "Clec12a", "Btnl9", "Gimap3", "Gimap5",
    "Lck", "Syk", "Ptprc", "Nckap1l", "Stat4", "Stat5a", "Stat5b",
    "Irf4", "Irf8"
  ),
  MHC_antigen_presentation = c(
    "B2m", "H2-K1", "H2-D1", "H2-Q6", "H2-Q7", "H2-K2",
    "H2-Ab1", "H2-Eb1", "Tap1", "Tap2", "Tapbp",
    "Psmb8", "Psmb9", "Psmb10", "Nlrc5", "Ciita", "H2-T22"
  ),
  Cytoskeleton_synapse = c(
    "Vav1", "Vav2", "Vav3", "Nck1", "Nck2", "Nckap1l",
    "Was", "Wipf1", "Cdc42", "Rac1", "Rhoa",
    "Arpc1b", "Arpc2", "Actr2", "Actr3", "Coro1a", "Dock2",
    "Flna", "Rras", "Arhgef4"
  ),
  Redox_stress_UPR = c(
    "Nfe2l2", "Hmox1", "Nqo1", "Srxn1", "Txn1", "Txnrd1",
    "Gpx1", "Gpx4", "Prdx1", "Prdx2", "Xbp1", "Ddit3",
    "Hspa5", "Hsp90b1", "Chac1"
  ),
  RNA_translation_processing = c(
    "Eif4a2", "Tars1", "Nolc1", "Snrnp48", "Hnrnpdl",
    "Rps26", "Rpl12", "Tent5c", "Khnyn"
  ),
  Secreted_ECM_growth = c(
    "Hbegf", "Ccn3", "Serpine2", "Serpina3g", "Sulf2",
    "Plxdc2", "Scin", "Crisp1", "Prag1"
  ),
  Transcription_chromatin = c(
    "Hdac11", "Zfp341", "Zfp579", "Pbx4", "Myc", "Mycn",
    "Etv5", "Irf4", "Irf8"
  )
)

annotate_manual <- function(gene) {
  hit <- names(gene_sets_manual)[vapply(gene_sets_manual, function(gs) gene %in% gs, logical(1))]
  if (length(hit) == 0) return("Other")
  hit[1]
}

manual_hints <- cluster_membership %>%
  mutate(functional_hint = vapply(GENENAME, annotate_manual, character(1))) %>%
  count(cluster_raw, functional_hint, name = "n_genes") %>%
  group_by(cluster_raw) %>%
  mutate(freq = n_genes / sum(n_genes)) %>%
  ungroup() %>%
  arrange(cluster_raw, desc(n_genes))

write_csv(
  manual_hints,
  file.path(outdir, "cluster_manual_functional_hint_counts.csv")
)

manual_top <- manual_hints %>%
  filter(functional_hint != "Other") %>%
  group_by(cluster_raw) %>%
  slice_max(order_by = n_genes, n = 3, with_ties = FALSE) %>%
  summarise(
    manual_top_hints = paste0(functional_hint, "(", n_genes, ")", collapse = "; "),
    .groups = "drop"
  )

# =========================
# MSigDB ORA using msigdbr if available
# =========================
ora_all <- tibble()

run_ora <- function(cluster_symbols, universe_symbols, pathways_df, collection_label) {
  pathways <- pathways_df %>%
    filter(!is.na(gs_name), !is.na(gene_symbol)) %>%
    split(x = .$gene_symbol, f = .$gs_name)

  N <- length(unique(universe_symbols))
  n <- length(unique(cluster_symbols))

  res <- lapply(names(pathways), function(term) {
    set_genes <- unique(pathways[[term]])
    set_genes <- intersect(set_genes, universe_symbols)
    K <- length(set_genes)
    overlap_genes <- intersect(cluster_symbols, set_genes)
    k <- length(overlap_genes)

    if (K < 5 || n < 3 || k < 2) return(NULL)

    p <- phyper(k - 1, K, N - K, n, lower.tail = FALSE)

    tibble(
      collection = collection_label,
      pathway = term,
      overlap_n = k,
      pathway_size = K,
      cluster_size = n,
      pvalue = p,
      overlap_genes = paste(overlap_genes, collapse = ";")
    )
  }) %>%
    bind_rows()

  if (nrow(res) == 0) return(tibble())

  res %>%
    mutate(padj = p.adjust(pvalue, method = "BH")) %>%
    arrange(padj, pvalue)
}

load_msig_collection <- function(candidates, label) {
  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    message("msigdbr is not installed; skipping ", label)
    return(tibble())
  }

  for (coll in candidates) {
    x <- tryCatch(
      msigdbr::msigdbr(
        db_species = "MM",
        species = "Mus musculus",
        collection = coll
      ),
      error = function(e) NULL
    )
    if (!is.null(x) && nrow(x) > 0) {
      message("Loaded mouse-native MSigDB collection: ", coll, " for ", label)
      return(x)
    }
  }

  for (coll in candidates) {
    x <- tryCatch(
      msigdbr::msigdbr(
        species = "Mus musculus",
        collection = coll
      ),
      error = function(e) NULL
    )
    if (!is.null(x) && nrow(x) > 0) {
      message("Loaded MSigDB collection: ", coll, " for ", label)
      return(x)
    }
  }

  for (coll in candidates) {
    x <- tryCatch(
      suppressWarnings(msigdbr::msigdbr(
        species = "Mus musculus",
        category = coll
      )),
      error = function(e) NULL
    )
    if (!is.null(x) && nrow(x) > 0) {
      message("Loaded deprecated category: ", coll, " for ", label)
      return(x)
    }
  }

  message("Could not load MSigDB collection for ", label)
  tibble()
}

msig_collections <- list(
  Hallmark = c("MH", "H"),
  C2 = c("M2", "C2"),
  C5_GO = c("M5", "C5"),
  C7_Immune = c("M7", "C7")
)

universe_symbols <- unique(filtered_genes$GENENAME)

if (requireNamespace("msigdbr", quietly = TRUE)) {
  for (collection_label in names(msig_collections)) {
    msig_df <- load_msig_collection(msig_collections[[collection_label]], collection_label)
    if (nrow(msig_df) == 0) next

    for (cl in sort(unique(cluster_membership$cluster_raw))) {
      cl_symbols <- cluster_membership %>%
        filter(cluster_raw == cl) %>%
        pull(GENENAME) %>%
        unique()

      ora <- run_ora(cl_symbols, universe_symbols, msig_df, collection_label)
      if (nrow(ora) > 0) {
        ora <- ora %>% mutate(cluster_raw = cl)
        ora_all <- bind_rows(ora_all, ora)
      }
    }
  }
}

if (nrow(ora_all) > 0) {
  ora_all <- ora_all %>%
    arrange(cluster_raw, padj, pvalue)

  write_csv(
    ora_all,
    file.path(outdir, "cluster_MSigDB_ORA_all_results.csv")
  )

  ora_top <- ora_all %>%
    group_by(cluster_raw, collection) %>%
    slice_head(n = 10) %>%
    ungroup()

  write_csv(
    ora_top,
    file.path(outdir, "cluster_MSigDB_ORA_top10_per_collection.csv")
  )

  enrichment_top_label <- ora_all %>%
    group_by(cluster_raw) %>%
    slice_min(order_by = padj, n = 5, with_ties = FALSE) %>%
    summarise(
      top_enrichment_terms = paste0(collection, ":", pathway, " (padj=", signif(padj, 3), ")", collapse = " | "),
      best_pathway = pathway[1],
      best_collection = collection[1],
      best_padj = padj[1],
      .groups = "drop"
    )
} else {
  write_csv(
    tibble(message = "No MSigDB ORA results generated. Check msigdbr installation/collection names."),
    file.path(outdir, "cluster_MSigDB_ORA_all_results.csv")
  )
  enrichment_top_label <- tibble(
    cluster_raw = sort(unique(cluster_membership$cluster_raw)),
    top_enrichment_terms = NA_character_,
    best_pathway = NA_character_,
    best_collection = NA_character_,
    best_padj = NA_real_
  )
}

# =========================
# Suggested functional labels
# =========================
label_from_terms <- function(pattern_hint, manual_hints, best_terms) {
  terms <- paste(c(manual_hints, best_terms), collapse = " ")
  terms_upper <- toupper(terms)

  if (grepl("G2M|E2F|MITOTIC|CELL_CYCLE|DNA_REPLICATION|M_PHASE|CELL CYCLE", terms_upper)) {
    if (grepl("MAPK|ERK|EGR|AP1|AP_1|CYTOTOX|T_CELL|IL2|STAT5|MTOR|MYC", terms_upper)) {
      return("Activated cycling effector / growth program")
    }
    return("Cell-cycle / mitotic program")
  }

  if (grepl("CYTOTOX|GRANZYME|KILLING|NKG7|PRF1|T_CELL|IL2|STAT5|T CELL ACTIVATION", terms_upper)) {
    return("Immune activation / cytotoxic effector program")
  }

  if (grepl("MAPK|ERK|EGR|FOS|JUN|AP1|AP_1|RAS", terms_upper)) {
    return("ERK-MAPK immediate-response program")
  }

  if (grepl("INTERFERON|IFN|ISG|ANTIVIRAL", terms_upper)) {
    return("Type I IFN / ISG program")
  }

  if (grepl("MHC|ANTIGEN|PROCESSING|PRESENTATION", terms_upper)) {
    return("MHC / antigen-presentation program")
  }

  if (grepl("MTOR|MYC|AMINO|METABOL|NUTRIENT|TRANSPORT|CHOLESTEROL", terms_upper)) {
    return("Metabolism / growth-readiness program")
  }

  if (grepl("OXIDATIVE|REDOX|ROS|UNFOLDED|UPR|STRESS|NRF2|NFE2L2", terms_upper)) {
    return("Stress / redox / UPR program")
  }

  if (grepl("TRANSLATION|RIBOSOME|RNA", terms_upper)) {
    return("RNA processing / translation program")
  }

  if (grepl("ECM|EXTRACELLULAR|SECRETED|MATRIX|GROWTH_FACTOR", terms_upper)) {
    return("Secreted / ECM / growth-factor program")
  }

  if (pattern_hint == "DMTS-high") return("DMTS-high unresolved program")
  if (pattern_hint == "DMTS-low") return("DMTS-low unresolved program")
  return("Mixed or unresolved program")
}

identity_labels <- cluster_summary %>%
  select(cluster_raw, pattern_hint, DMTS_vs_NC_mean_z, DMTS_vs_PABA_mean_z) %>%
  left_join(manual_top, by = "cluster_raw") %>%
  left_join(enrichment_top_label, by = "cluster_raw") %>%
  mutate(
    manual_top_hints = ifelse(is.na(manual_top_hints), "", manual_top_hints),
    top_enrichment_terms = ifelse(is.na(top_enrichment_terms), "", top_enrichment_terms),
    suggested_functional_label = mapply(
      label_from_terms,
      pattern_hint,
      manual_top_hints,
      top_enrichment_terms
    )
  ) %>%
  arrange(cluster_raw)

write_csv(
  identity_labels,
  file.path(outdir, "cluster_functional_identity_labels.csv")
)

# add labels to plot data
cluster_label_map <- identity_labels %>%
  transmute(
    cluster_raw,
    cluster_label = paste0(cluster_raw, ": ", suggested_functional_label)
  )

plot_grouporder <- plot_grouporder %>%
  left_join(cluster_label_map, by = "cluster_raw") %>%
  mutate(cluster_label = factor(cluster_label, levels = cluster_label_map$cluster_label))

plot_colclustered <- plot_colclustered %>%
  left_join(cluster_label_map, by = "cluster_raw") %>%
  mutate(cluster_label = factor(cluster_label, levels = cluster_label_map$cluster_label))

# =========================
# Heatmap plotting function
# =========================
plot_heatmap <- function(df, title, subtitle, outfile_prefix, width = 10, height = 14, show_gene_text_size = 4.5) {
  p <- ggplot(df, aes(x = sample_label, y = gene_label, fill = z_vst)) +
    geom_tile(color = "white", linewidth = 0.12) +
    facet_grid(
      cluster_label ~ .,
      scales = "free_y",
      space = "free_y"
    ) +
    scale_fill_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 0,
      limits = c(-2.5, 2.5),
      oob = scales::squish
    ) +
    theme_classic() +
    labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = NULL,
      fill = "VST\nz-score"
    ) +
    theme(
      plot.title = element_text(size = 16, face = "bold"),
      plot.subtitle = element_text(size = 10.5),
      axis.text.x = element_text(size = 9, angle = 45, hjust = 1),
      axis.text.y = element_text(size = show_gene_text_size),
      strip.text.y = element_text(size = 7, angle = 0, face = "bold"),
      strip.background = element_rect(fill = "gray92", color = "gray70"),
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9)
    )

  ggsave(file.path(outdir, paste0(outfile_prefix, ".pdf")), p, width = width, height = height)
  ggsave(file.path(outdir, paste0(outfile_prefix, ".png")), p, width = width, height = height, dpi = 300)
}

plot_heatmap(
  plot_grouporder,
  title = "Best unbiased clustering: top 500 variable genes",
  subtitle = "Noise-filtered genes; correlation distance; average linkage; k = 6; samples shown by group order",
  outfile_prefix = "best_top500_corravg_k6_heatmap_group_order",
  width = 10,
  height = 15,
  show_gene_text_size = 3.8
)

plot_heatmap(
  plot_colclustered,
  title = "Best unbiased clustering: top 500 variable genes",
  subtitle = "Noise-filtered genes; correlation distance; average linkage; k = 6; columns also clustered",
  outfile_prefix = "best_top500_corravg_k6_heatmap_column_clustered",
  width = 10,
  height = 15,
  show_gene_text_size = 3.8
)

# =========================
# Representative gene heatmap
# =========================
representative_genes <- cluster_membership %>%
  group_by(cluster_raw) %>%
  arrange(desc(vst_variance), desc(abs(log2FC_DMTS_vs_NC)), .by_group = TRUE) %>%
  slice_head(n = 15) %>%
  ungroup()

write_csv(
  representative_genes,
  file.path(outdir, "representative_genes_per_cluster.csv")
)

rep_ids <- representative_genes$gene_id
rep_mat <- z_mat[rep_ids, meta$sample, drop = FALSE]

rep_order <- cluster_membership %>%
  filter(gene_id %in% rep_ids) %>%
  arrange(cluster_raw, desc(vst_variance), desc(abs(log2FC_DMTS_vs_NC))) %>%
  pull(gene_id)

rep_mat <- rep_mat[rep_order, meta$sample, drop = FALSE]

rep_row_info <- tibble(gene_id = rownames(rep_mat)) %>%
  left_join(cluster_membership, by = "gene_id") %>%
  left_join(cluster_label_map, by = "cluster_raw") %>%
  mutate(
    gene_label_raw = ifelse(is.na(GENENAME) | GENENAME == "", gene_id, GENENAME),
    gene_label = make.unique(gene_label_raw),
    cluster_label = factor(cluster_label, levels = cluster_label_map$cluster_label)
  )

rep_plot_df <- as.data.frame(rep_mat) %>%
  rownames_to_column("gene_id") %>%
  pivot_longer(
    cols = all_of(meta$sample),
    names_to = "sample",
    values_to = "z_vst"
  ) %>%
  left_join(rep_row_info %>% select(gene_id, gene_label, cluster_label, GENENAME, log2FC_DMTS_vs_NC, padj_DMTS_vs_NC), by = "gene_id") %>%
  left_join(meta %>% select(sample, group, sample_label), by = "sample") %>%
  mutate(
    gene_label = factor(gene_label, levels = rev(rep_row_info$gene_label)),
    sample_label = factor(sample_label, levels = meta$sample_label),
    cluster_label = factor(cluster_label, levels = cluster_label_map$cluster_label)
  )

write_csv(
  rep_plot_df,
  file.path(outdir, "representative_heatmap_source_data.csv")
)

plot_heatmap(
  rep_plot_df,
  title = "Representative genes from best k=6 clusters",
  subtitle = "Top 15 variable genes per cluster; functional labels are post hoc suggestions",
  outfile_prefix = "best_top500_corravg_k6_representative_gene_heatmap",
  width = 10,
  height = 10,
  show_gene_text_size = 7
)

# =========================
# Cluster-level mean z-score heatmap
# =========================
cluster_score_long <- plot_grouporder %>%
  group_by(cluster_label, sample_label, group) %>%
  summarise(
    cluster_mean_z = mean(z_vst, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(
  cluster_score_long,
  file.path(outdir, "cluster_mean_score_by_sample.csv")
)

p_score <- ggplot(cluster_score_long, aes(x = sample_label, y = cluster_label, fill = cluster_mean_z)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    limits = c(-1.5, 1.5),
    oob = scales::squish
  ) +
  theme_classic() +
  labs(
    title = "Cluster-level mean expression scores",
    subtitle = "Mean z-scored VST expression per cluster and sample",
    x = NULL,
    y = NULL,
    fill = "Mean\nz-score"
  ) +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 10.5),
    axis.text.x = element_text(size = 9, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 9),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )

ggsave(file.path(outdir, "best_top500_corravg_k6_cluster_mean_score_heatmap.pdf"), p_score, width = 10, height = 5.5)
ggsave(file.path(outdir, "best_top500_corravg_k6_cluster_mean_score_heatmap.png"), p_score, width = 10, height = 5.5, dpi = 300)

# =========================
# Save methods note
# =========================
methods_note <- tibble(
  item = c(
    "Filtering",
    "Gene selection",
    "Distance",
    "Linkage",
    "k",
    "Expression scale",
    "Cluster annotation"
  ),
  description = c(
    paste0("Removed low-expression genes with baseMean < ", baseMean_min, " and poorly annotated/noise-prone symbols including Gm*, Rik, pseudogenes, Snhg, Speer, Olfr, Vmn, Mir, Rpl/Rps, mitochondrial, and histone-like genes."),
    paste0("Top ", top_variable_n, " most variable genes by VST variance among noise-filtered expressed genes."),
    "Pearson correlation distance, defined as 1 - correlation across samples.",
    "Average linkage hierarchical clustering.",
    paste0("Row dendrogram cut into k = ", k_clusters, " clusters."),
    "DESeq2 VST expression transformed into gene-wise z-scores across samples.",
    "Functional labels are post hoc suggestions based on group-wise cluster patterns, manual functional hints, and MSigDB over-representation analysis when available."
  )
)

write_csv(
  methods_note,
  file.path(outdir, "methods_note.csv")
)

cat("\nDone.\n")
cat("Output directory:\n")
cat(outdir, "\n\n")

cat("Key files:\n")
cat("cluster_functional_identity_labels.csv\n")
cat("best_top500_corravg_k6_cluster_mean_score_heatmap.png\n")
cat("best_top500_corravg_k6_representative_gene_heatmap.png\n")
cat("best_top500_corravg_k6_heatmap_group_order.png\n")
cat("cluster_MSigDB_ORA_top10_per_collection.csv\n")
