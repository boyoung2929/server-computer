# Clustering parameter sweep for bulk RNA-seq heatmap
# Goal: compare genome-wide unbiased clustering settings before choosing final heatmap/clusters.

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

outdir <- "31_clustering_parameter_sweep_DMTS"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

vsd_file <- "03_deseq2_noPC/vsd_noPC.rds"
res_file <- "03_deseq2_noPC/DESeq2_DMTS_vs_NC.csv"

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

sample_order <- meta$sample

res <- read_csv(res_file, show_col_types = FALSE) %>%
  filter(!is.na(GENENAME), GENENAME != "") %>%
  filter(gene_id %in% rownames(vst_mat))

# Keep one row per gene symbol, using highest baseMean when duplicate symbols exist.
gene_map <- res %>%
  group_by(GENENAME) %>%
  slice_max(order_by = baseMean, n = 1, with_ties = FALSE) %>%
  ungroup()

# Noise filters
is_noise_gene <- function(g) {
  grepl("^Gm[0-9]", g) |
    grepl("Rik$", g) |
    grepl("-ps", g) |
    grepl("^Snhg", g) |
    grepl("^Speer", g) |
    grepl("^Olfr", g) |
    grepl("^Vmn", g) |
    grepl("^Mir", g) |
    grepl("^Rpl", g) |
    grepl("^Rps", g) |
    grepl("^mt-", g, ignore.case = TRUE) |
    grepl("^Hist", g, ignore.case = TRUE)
}

gene_map <- gene_map %>%
  mutate(noise_gene = is_noise_gene(GENENAME))

# Broad manual annotation hints only for quick diagnostics, not final pathway identity.
cell_cycle <- c("Mki67","Ccna2","Ccnb2","Cdc20","Cdc25c","Plk1","Birc5","Cenpf","Cenpe","Nusap1","Ckap2l","Top2a","Mcm2","Mcm3","Mcm4","Mcm5","Mcm6","Mcm7","Foxm1","E2f7","E2f8","Kif14","Kif20a","Kif23","Bub1","Bub1b","Dlgap5","Aspm","Pclaf","Pimreg","Nek2","Nuf2","Knl1","Stmn1","Depdc1a","Depdc1b","Hmmr")
cytotoxic <- c("Prf1","Gzma","Gzmb","Gzmk","Gzmm","Nkg7","Ccl3","Ccl4","Ccl5","Tnf","Tnfsf8","Tnfsf14","Fasl","Tnfsf10","Ifng")
erk_mapk <- c("Egr1","Egr2","Egr3","Dusp1","Dusp2","Dusp4","Dusp5","Dusp6","Nr4a1","Nr4a2","Nr4a3","Fos","Jun","Junb","Jund","Etv4","Etv5")
isg <- c("Ifit1","Ifit2","Ifit3","Isg15","Mx1","Mx2","Oas1a","Oas2","Oas3","Irf7","Stat1","Stat2","Usp18","Rsad2","Ifi204","Rtp4","Iigp1","Gvin1")
metabolism <- c("Slc7a5","Slc7a3","Slc4a7","Slc2a8","Slc28a2","Slc6a9","Slc18a1","Ak1","Enpp6","Pkm","Ldha","Hk2","Asns","Psat1","Phgdh","Chac1","Myc")
immune <- c("Il2ra","Il2rb","Il15ra","Il18r1","Il18rap","Ly9","P2ry14","Tnfrsf11b","C5ar1","Csf1","Scimp","Clec12a","Btnl9","Gimap3","Gimap5","Lck","Syk","Ptprc","Nckap1l","Stat4","Stat5a","Stat5b")
mhc <- c("B2m","H2-K1","H2-D1","H2-Q6","H2-Q7","H2-K2","H2-T22","H2-Ab1","H2-Eb1","Tap1","Tap2","Tapbp","Psmb8","Psmb9","Psmb10","Nlrc5","Ciita")

annotate_hint <- function(g) {
  case_when(
    g %in% cell_cycle ~ "Cell_cycle_mitosis",
    g %in% cytotoxic ~ "Cytotoxic_effector",
    g %in% erk_mapk ~ "ERK_MAPK_immediate",
    g %in% isg ~ "Type_I_IFN_ISG",
    g %in% metabolism ~ "Metabolism_growth",
    g %in% immune ~ "Immune_activation",
    g %in% mhc ~ "MHC_antigen",
    TRUE ~ "Other"
  )
}

make_z <- function(mat) {
  z <- t(scale(t(mat)))
  z[is.na(z)] <- 0
  z
}

get_dist <- function(z, distance_type) {
  if (distance_type == "euclidean") {
    dist(z, method = "euclidean")
  } else if (distance_type == "correlation") {
    as.dist(1 - cor(t(z), method = "pearson"))
  } else {
    stop("Unknown distance_type")
  }
}

summarize_one_config <- function(base_mean_cutoff, top_n, distance_type, linkage_method, k) {
  gm <- gene_map %>%
    filter(!noise_gene) %>%
    filter(!is.na(baseMean), baseMean >= base_mean_cutoff)

  mat <- vst_mat[gm$gene_id, sample_order, drop = FALSE]
  vars <- apply(mat, 1, var, na.rm = TRUE)
  gm$variance <- vars[gm$gene_id]
  gm <- gm %>% filter(!is.na(variance), variance > 0)

  if (nrow(gm) > top_n) {
    gm <- gm %>% arrange(desc(variance)) %>% slice_head(n = top_n)
  }

  if (nrow(gm) < k * 5) {
    return(NULL)
  }

  z <- make_z(vst_mat[gm$gene_id, sample_order, drop = FALSE])
  d <- get_dist(z, distance_type)

  if (linkage_method == "ward.D2" && distance_type != "euclidean") {
    return(NULL)
  }

  hc <- hclust(d, method = linkage_method)
  cl <- cutree(hc, k = k)

  sil <- tryCatch({
    mean(cluster::silhouette(cl, d)[, "sil_width"], na.rm = TRUE)
  }, error = function(e) NA_real_)

  cluster_df <- tibble(
    gene_id = names(cl),
    cluster_raw = paste0("Cluster_", cl)
  ) %>%
    left_join(gm %>% select(gene_id, GENENAME, baseMean, log2FoldChange, padj, variance), by = "gene_id") %>%
    mutate(functional_hint = annotate_hint(GENENAME))

  size_df <- cluster_df %>% count(cluster_raw, name = "cluster_size")
  min_size <- min(size_df$cluster_size)
  max_size <- max(size_df$cluster_size)
  max_frac <- max(size_df$cluster_size) / sum(size_df$cluster_size)
  small_clusters <- sum(size_df$cluster_size < 20)

  z_df <- as.data.frame(z) %>%
    rownames_to_column("gene_id") %>%
    pivot_longer(cols = all_of(sample_order), names_to = "sample", values_to = "z") %>%
    left_join(cluster_df %>% select(gene_id, cluster_raw), by = "gene_id") %>%
    left_join(meta %>% select(sample, group), by = "sample")

  group_summary <- z_df %>%
    group_by(cluster_raw, group) %>%
    summarise(mean_z = mean(z, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = group, values_from = mean_z) %>%
    mutate(
      DMTS_vs_NC = DMTS - NC,
      DMTS_vs_PABA = DMTS - PABA,
      pattern_hint = case_when(
        DMTS_vs_NC > 0.5 & DMTS_vs_PABA > 0.5 ~ "DMTS_high",
        DMTS_vs_NC < -0.5 & DMTS_vs_PABA < -0.5 ~ "DMTS_low",
        TRUE ~ "mixed"
      )
    )

  n_dmts_high <- sum(group_summary$pattern_hint == "DMTS_high")
  n_dmts_low <- sum(group_summary$pattern_hint == "DMTS_low")

  func_counts <- cluster_df %>%
    filter(functional_hint != "Other") %>%
    count(cluster_raw, functional_hint, name = "n_hint") %>%
    group_by(cluster_raw) %>%
    summarise(
      n_non_other = sum(n_hint),
      top_hint = functional_hint[which.max(n_hint)],
      top_hint_n = max(n_hint),
      .groups = "drop"
    )

  clusters_with_hint <- nrow(func_counts)
  total_non_other <- sum(func_counts$n_non_other, na.rm = TRUE)

  # A pragmatic score for selecting settings: prefer stable-ish clusters, fewer tiny clusters,
  # and clusters that separate DMTS while retaining interpretable hints.
  score <- 0
  score <- score + ifelse(is.na(sil), 0, sil)
  score <- score + 0.05 * n_dmts_high + 0.03 * n_dmts_low
  score <- score + 0.002 * total_non_other
  score <- score - 0.05 * small_clusters
  score <- score - 0.5 * max(0, max_frac - 0.60)

  tibble(
    baseMean_cutoff = base_mean_cutoff,
    top_n = top_n,
    distance = distance_type,
    linkage = linkage_method,
    k = k,
    n_genes = nrow(gm),
    avg_silhouette = sil,
    min_cluster_size = min_size,
    max_cluster_size = max_size,
    max_cluster_fraction = max_frac,
    small_clusters_lt20 = small_clusters,
    n_DMTS_high_clusters = n_dmts_high,
    n_DMTS_low_clusters = n_dmts_low,
    clusters_with_manual_hint = clusters_with_hint,
    total_non_other_hints = total_non_other,
    selection_score = score
  )
}

# Parameter grid. Adjust if needed.
grid <- expand.grid(
  baseMean_cutoff = c(10, 20, 50),
  top_n = c(500, 1000, 1500, 2000),
  distance = c("euclidean", "correlation"),
  linkage = c("complete", "average", "ward.D2"),
  k = c(5, 6, 7, 8, 9, 10),
  stringsAsFactors = FALSE
) %>%
  filter(!(distance == "correlation" & linkage == "ward.D2"))

message("Running parameter sweep: ", nrow(grid), " configurations")

res_list <- vector("list", nrow(grid))
for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  message("Config ", i, "/", nrow(grid), ": baseMean=", g$baseMean_cutoff,
          ", top_n=", g$top_n, ", dist=", g$distance,
          ", link=", g$linkage, ", k=", g$k)
  res_list[[i]] <- tryCatch(
    summarize_one_config(g$baseMean_cutoff, g$top_n, g$distance, g$linkage, g$k),
    error = function(e) {
      message("  Failed: ", conditionMessage(e))
      NULL
    }
  )
}

sweep_results <- bind_rows(res_list) %>%
  arrange(desc(selection_score), desc(avg_silhouette))

write_csv(sweep_results, file.path(outdir, "clustering_parameter_sweep_summary.csv"))
write_csv(head(sweep_results, 20), file.path(outdir, "top20_clustering_settings.csv"))

# Plot diagnostics
p1 <- ggplot(sweep_results, aes(x = factor(k), y = avg_silhouette, color = distance)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.2) +
  geom_jitter(width = 0.15, size = 1.4, alpha = 0.7) +
  facet_grid(linkage ~ top_n) +
  theme_classic() +
  labs(
    title = "Clustering parameter sweep: silhouette by k",
    x = "k clusters",
    y = "Mean silhouette",
    color = "Distance"
  )

ggsave(file.path(outdir, "diagnostic_silhouette_by_k.png"), p1, width = 12, height = 7, dpi = 300)
ggsave(file.path(outdir, "diagnostic_silhouette_by_k.pdf"), p1, width = 12, height = 7)

p2 <- ggplot(sweep_results, aes(x = avg_silhouette, y = total_non_other_hints, size = n_genes, color = n_DMTS_high_clusters)) +
  geom_point(alpha = 0.75) +
  theme_classic() +
  labs(
    title = "Clustering settings: stability vs manual interpretability",
    x = "Mean silhouette",
    y = "Non-other manual hint count",
    color = "DMTS-high clusters",
    size = "Genes"
  )

ggsave(file.path(outdir, "diagnostic_stability_vs_interpretability.png"), p2, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(outdir, "diagnostic_stability_vs_interpretability.pdf"), p2, width = 7, height = 5.5)

cat("\nTop clustering settings:\n")
print(head(sweep_results, 20))
cat("\nOutput directory:\n")
cat(outdir, "\n")
