###############################################################################
# Figure 2 integrated plotting script
# Panels: A, B, C, and D
# Update the input/output paths in each section before running.
###############################################################################
# Relative paths
# Put this script in the project root directory before running.
# Expected folders:
#   data/raw
#   data/processed
#   data/permanova
#   figures/draft
###############################################################################

project_dir <- "."
raw_dir <- file.path(project_dir, "data", "raw")
processed_dir <- file.path(project_dir, "data", "processed")
permanova_data_dir <- file.path(project_dir, "data", "permanova")
figure_dir <- file.path(project_dir, "figures", "draft")
out_dir <- figure_dir

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ps_rds_file <- file.path(raw_dir, "ps.16s_1112_new6.rds")
diff_taxa_all_disease_file <- file.path(processed_dir, "diff_taxa_domain_all_disease.csv")
diff_taxa_file <- file.path(processed_dir, "diff_taxa_domain.csv")
count_file <- file.path(processed_dir, "Phenotype_bodysite_Run_count.csv")
top_taxa_by_site_file <- file.path(processed_dir, "top_taxa_by_site.csv")
metadata_file <- file.path(permanova_data_dir, "metadata_16s_v5.csv")
dist_matrix_file <- file.path(permanova_data_dir, "dist_matrix2.tsv")
adonis2_result_file <- file.path(out_dir, "adonis2_full_multifactor_new.csv")


###############################################################################
# Figure 2A
###############################################################################

library(phyloseq)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(dplyr)
library(tidyr)
library(tibble)
library(grid)
library(vegan)

ps.meta <- read_rds(ps_rds_file) |>
  subset_samples(!is.na(Phenotype))

sam <- ps.meta@sam_data
sam2 <- sam[sam$Phenotype == "Health", ]

unique(sam2$Body_Site)

ps <- phyloseq::prune_samples(sam2$Run, ps.meta)

ps.rela <- microbiome::transform(ps, "compositional")

otu_df <- as.data.frame(otu_table(ps.rela))

if (taxa_are_rows(ps.rela)) {
  otu_df <- otu_df %>%
    rownames_to_column("Taxa")
} else {
  otu_df <- t(otu_df) %>%
    as.data.frame() %>%
    rownames_to_column("Taxa")
}

meta_df <- as.data.frame(sample_data(ps.rela))
meta_df$SampleID <- meta_df$Run

otu_long <- otu_df %>%
  pivot_longer(
    cols = -Taxa,
    names_to = "SampleID",
    values_to = "Abundance"
  )

df_long <- otu_long %>%
  left_join(meta_df, by = "SampleID")

site_project_count <- df_long %>%
  group_by(Body_Site) %>%
  summarise(
    unique_projects = n_distinct(Project_ID),
    .groups = "drop"
  ) %>%
  arrange(desc(unique_projects))

site_Run_count <- df_long %>%
  group_by(Body_Site) %>%
  summarise(
    unique_projects = n_distinct(Run),
    .groups = "drop"
  ) %>%
  arrange(desc(unique_projects))

mean_abundance <- df_long %>%
  group_by(Body_Site, Taxa) %>%
  summarise(
    mean_abundance = median(Abundance, na.rm = TRUE),
    .groups = "drop"
  )

topN <- 5

top_taxa_by_site <- mean_abundance %>%
  group_by(Body_Site) %>%
  arrange(desc(mean_abundance), .by_group = TRUE) %>%
  slice_head(n = topN) %>%
  ungroup()

top_taxa_all <- unique(top_taxa_by_site$Taxa)

heatmap_df <- mean_abundance %>%
  filter(Taxa %in% top_taxa_all) %>%
  complete(
    Taxa,
    Body_Site,
    fill = list(mean_abundance = 0)
  )

heatmap_matrix <- heatmap_df %>%
  pivot_wider(
    names_from = Body_Site,
    values_from = mean_abundance
  ) %>%
  column_to_rownames("Taxa") %>%
  as.matrix()

heatmap_matrix[is.na(heatmap_matrix)] <- 0

taxa_df <- as.data.frame(top_taxa_by_site)
taxa_df$Taxa <- as.character(taxa_df$Taxa)

unique_taxa <- unique(taxa_df[, c("Body_Site", "Taxa")])

taxa_frequency <- as.data.frame(table(unique_taxa$Taxa))
colnames(taxa_frequency) <- c("Taxa", "Freq")

taxa_frequency <- taxa_frequency %>%
  mutate(Taxa = as.character(Taxa))

taxa_frequency_use <- taxa_frequency %>%
  filter(Taxa %in% rownames(heatmap_matrix))

row_order_by_freq <- taxa_frequency_use %>%
  arrange(desc(Freq)) %>%
  pull(Taxa)

row_order <- match(row_order_by_freq, rownames(heatmap_matrix))
row_order <- row_order[!is.na(row_order)]

data_min <- min(heatmap_matrix, na.rm = TRUE)
data_max <- max(heatmap_matrix, na.rm = TRUE)

font_size <- 9

rank_df <- top_taxa_by_site %>%
  group_by(Body_Site) %>%
  arrange(desc(mean_abundance), .by_group = TRUE) %>%
  mutate(rank = row_number()) %>%
  filter(rank <= 5) %>%
  ungroup() %>%
  select(Taxa, Body_Site, rank)

rank_matrix <- rank_df %>%
  complete(
    Taxa = rownames(heatmap_matrix),
    Body_Site = colnames(heatmap_matrix)
  ) %>%
  pivot_wider(
    names_from = Body_Site,
    values_from = rank
  ) %>%
  column_to_rownames("Taxa") %>%
  as.matrix()

rank_matrix <- rank_matrix[
  rownames(heatmap_matrix),
  colnames(heatmap_matrix),
  drop = FALSE
]

Phenotype_Project_ID_count2 <- merge(
  site_project_count,
  site_Run_count,
  by = "Body_Site"
)

pheno_label_df <- Phenotype_Project_ID_count2 %>%
  distinct(Body_Site, unique_projects.x, unique_projects.y) %>%
  mutate(
    new_label = paste0(
      Body_Site,
      " (", unique_projects.x, ") ",
      unique_projects.y
    )
  )

format_label_number <- function(x) {
  sapply(x, function(s) {
    nums <- gregexpr("\\b\\d{4,}\\b", s, perl = TRUE)

    if (nums[[1]][1] == -1) {
      return(s)
    }

    matches <- regmatches(s, nums)[[1]]

    for (m in matches) {
      s <- sub(
        m,
        formatC(as.numeric(m), format = "d", big.mark = ","),
        s,
        fixed = TRUE
      )
    }

    s
  }, USE.NAMES = FALSE)
}

pheno_label_df$new_label <- format_label_number(pheno_label_df$new_label)

new_colnames <- pheno_label_df$new_label[
  match(colnames(heatmap_matrix), pheno_label_df$Body_Site)
]

new_colnames <- ifelse(
  is.na(new_colnames),
  colnames(heatmap_matrix),
  new_colnames
)

colnames(heatmap_matrix) <- new_colnames
colnames(rank_matrix) <- new_colnames

col_cor <- cor(
  heatmap_matrix,
  method = "spearman",
  use = "pairwise.complete.obs"
)

col_cor[is.na(col_cor)] <- 0

diag(col_cor) <- 1

col_dist <- as.dist(1 - col_cor)

col_hclust <- hclust(
  col_dist,
  method = "average"
)

col_dend <- as.dendrogram(col_hclust)

ht <- Heatmap(
  heatmap_matrix,
  name = "Relative \nAbundance",

  row_names_side = "left",
  row_order = row_order,

  col = colorRamp2(
    seq(data_min, data_max, length.out = 100),
    colorRampPalette(
      c("white", "#c5e1c9", "#8ec392", "#5a9e66", "#3d7b46")
    )(100)
  ),

  cluster_rows = FALSE,

  cluster_columns = col_dend,

  column_split = 2,
  column_gap = unit(3, "mm"),
  cluster_column_slices = FALSE,

  column_dend_height = unit(5, "cm"),

  column_title = "Cluster %s",
  column_title_gp = gpar(
    fontsize = font_size + 1,
    fontface = "bold"
  ),

  show_row_names = TRUE,
  show_column_names = TRUE,
  column_names_rot = 90,

  row_names_gp = gpar(
    fontsize = font_size,
    fontface = "italic"
  ),

  column_names_gp = gpar(
    fontsize = font_size
  ),

  rect_gp = gpar(
    col = "#333333",
    lwd = 0.5
  ),

  border = TRUE,

  heatmap_legend_param = list(
    title_gp = gpar(
      fontsize = font_size + 1,
      fontface = "bold"
    ),
    labels_gp = gpar(
      fontsize = font_size
    ),
    grid_height = unit(0.5, "cm"),
    grid_width = unit(5, "mm"),
    legend_width = unit(1, "cm"),
    legend_height = unit(3, "cm"),
    border = "black",
    title_position = "topcenter"
  ),

  cell_fun = function(j, i, x, y, width, height, fill) {
    if (!is.na(rank_matrix[i, j])) {
      grid.text(
        rank_matrix[i, j],
        x = x,
        y = y,
        gp = gpar(
          fontsize = 8,
          fontface = "bold",
          col = "black"
        )
      )
    }
  }
)

draw(ht)
draw(ht, heatmap_legend_side = "right",padding = unit(c(5, 5, 5, 5), "mm"))
pdf(file.path(out_dir, "top_genus_disease_balf_new6.pdf"), width = 3.725, height =8.76, useDingbats = FALSE)
draw(ht, heatmap_legend_side = "bottom")
dev.off()

library(ComplexHeatmap)
tb=read.csv(diff_taxa_all_disease_file,header = F)
colnames(tb)=c("Taxa", "lfc", "se", "W", "pval", "qval", "diff","body_site","median_abundance")
Phenotype_Project_ID_count=read.csv(count_file)
colnames(Phenotype_Project_ID_count)
q=Phenotype_Project_ID_count[Phenotype_Project_ID_count$unique_Run>100 & Phenotype_Project_ID_count$unique_projects>=3,]
Phenotype_Project_ID_count=Phenotype_Project_ID_count[Phenotype_Project_ID_count$unique_Run>100 & Phenotype_Project_ID_count$unique_projects>=3,]
result_q <- q %>%
  group_by(Phenotype) %>%
  summarise(total_unique_runs = sum(unique_Run, na.rm = TRUE))
top_taxa_by_site=read.csv(top_taxa_by_site_file,header = F)
colnames(top_taxa_by_site)=c("body_site","Taxa","abundance")

tb1=tb
tb1$lfc=-tb1$lfc
site_all=unique(tb1$body_site)
taxa_all=unique(top_taxa_by_site$Taxa)
taxa_order1=c("Streptococcus","Prevotella","Veillonella","Fusobacterium","Moraxella","Neisseria","Staphylococcus","Actinomyces","Dolosigranulum","Gemella","Alloprevotella","Corynebacterium","Haemophilus","Leptotrichia")
site_total_abundance <- top_taxa_by_site %>%
  group_by(body_site) %>%
  summarise(total_abundance = sum(abundance, na.rm = TRUE)) %>%
  ungroup()
library(tidyverse)
taxa_by_site <- top_taxa_by_site %>%
  group_by(body_site) %>%
  summarise(taxa_list = list(Taxa))

tb1_sum <- tb1 %>%
  inner_join(top_taxa_by_site, by = c("body_site", "Taxa")) %>%
  group_by(body_site, Taxa)
result <- tb1_sum %>%
  group_by(body_site) %>%
  summarise(
    total_median_abundance = sum(median_abundance, na.rm = TRUE),
    taxa_count = n_distinct(Taxa)
  ) %>%
  ungroup()
print(result)
library(dplyr)

combined_result <- result %>%
  left_join(site_total_abundance, by = "body_site") %>%
  mutate(ratio = total_median_abundance / total_abundance) %>%
  select(body_site, total_abundance, total_median_abundance, ratio, taxa_count)

print(combined_result)
library(tidyr)

one_row_result <- combined_result %>%
  select(body_site, ratio) %>%
  pivot_wider(
    names_from = body_site,
    values_from = ratio
  )

print(one_row_result)
taxa_order=c(taxa_order1)

tb_use=tb1[tb1$Taxa %in% taxa_order  ,]
colnames(tb_use)
library(dplyr)
library(tidyr)

tb_plot <- tb_use %>%
  select(Taxa, body_site, lfc, qval)
colnames(tb_plot)

lfc_mat <- tb_plot %>%
  pivot_wider(
    id_cols = Taxa,
    names_from = body_site,
    values_from = lfc,
    values_fill = 0
  ) %>%
  as.data.frame() %>%
  tibble::column_to_rownames(var = "Taxa") %>%
  as.matrix()

lfc_mat <- lfc_mat[taxa_order, , drop = FALSE]
sig_mat <- tb_plot %>%
  mutate(sig = ifelse(qval < 0.05, "*", "")) %>%
  pivot_wider(
    names_from = body_site,
    values_from = sig,
    values_fill = "",
    id_cols = Taxa,
  ) %>%
  as.matrix()
rownames(sig_mat)=sig_mat[,1]
sig_mat <- sig_mat[,(2:dim(sig_mat)[2]),  drop = FALSE]

sig_mat <- sig_mat[rownames(lfc_mat), colnames(lfc_mat), drop = FALSE]
col_value=one_row_result
library(circlize)
ratio_value <- as.numeric(col_value)
log2_value <- log2(ratio_value)
names(log2_value)=colnames(col_value)

log2_value  <- log2_value[colnames(lfc_mat)]
ratio_value <-col_value[colnames(lfc_mat)]
library(circlize)
font_size=9
col_fun_ratio <- colorRamp2(
  c(-3.028031, 0, 1.234869),
  c("#2166AC", "white", "#cc6e6e")
)

top_anno <- HeatmapAnnotation(
  spacer = anno_empty(height = unit(2, "mm"), border = FALSE),
  Ratio = anno_simple(
    log2_value,
    col = col_fun_ratio,
    border = TRUE,
    gp = gpar(col = "black")
  ),
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = font_size, fontface = "bold")
)
top_mat <- top_taxa_by_site %>%
  mutate(flag = TRUE) %>%
  pivot_wider(
    id_cols = Taxa,
    names_from = body_site,
    values_from = flag,
    values_fill = FALSE
  ) %>%
  column_to_rownames("Taxa") %>%
  as.matrix()

top_mat <- top_mat[
  rownames(lfc_mat),
  colnames(lfc_mat),
  drop = FALSE
]
lfc_mat_plot <- lfc_mat
lfc_mat_plot[!top_mat] <- NA
sig_mat_plot <- sig_mat
sig_mat_plot[!top_mat] <- ""
library(circlize)
lfc_max <- max(abs(lfc_mat), na.rm = TRUE)
col_fun <- colorRamp2(
  c(-5.170775, 0, 5.170775),
  c("#0e5080", "white", "#B2182B")
)
library(ComplexHeatmap)
library(grid)
font_size=9
library(dplyr)
library(tidyr)
Phenotype_Project_ID_count1= Phenotype_Project_ID_count
Phenotype_Project_ID_count1=Phenotype_Project_ID_count1[Phenotype_Project_ID_count1$Body_Site!="Lung",]
pheno_label_df <- Phenotype_Project_ID_count1 %>%
  group_by(Body_Site) %>%
  summarise(
    total_unique_Run = sum(unique_Run, na.rm = TRUE),
    total_unique_projects = sum(unique_projects, na.rm = TRUE)
  )
pheno_label_df <-pheno_label_df %>%
  distinct(Body_Site, total_unique_projects,total_unique_Run) %>%
  mutate(
    new_label = paste0(
      Body_Site, " (", total_unique_projects, ")"," ",total_unique_Run
    )
  )
format_label_number <- function(x) {
  sapply(x, function(s) {
    nums <- gregexpr("\\b\\d{4,}\\b", s, perl = TRUE)
    if (nums[[1]][1] == -1) return(s)
    matches <- regmatches(s, nums)[[1]]
    for (m in matches) {
      s <- sub(
        m,
        formatC(as.numeric(m), format = "d", big.mark = ","),
        s,
        fixed = TRUE
      )
    }
    s
  }, USE.NAMES = FALSE)
}
pheno_label_df$new_label= format_label_number(unlist(pheno_label_df$new_label))
new_colnames <- pheno_label_df$new_label[
  match(colnames(lfc_mat_plot), pheno_label_df$Body_Site)
]
colnames(lfc_mat_plot) <- new_colnames
colnames(sig_mat_plot)    <- new_colnames
new_colnames2 <- pheno_label_df$new_label[
  match(colnames(one_row_result), pheno_label_df$Body_Site)
]
colnames(one_row_result) <- new_colnames2
cell_fun = function(j, i, x, y, width, height, fill) {
  if (sig_mat_plot[i, j] == "*") {
    grid.text(
      "*",
      x, y,
      gp = gpar(
        fontsize = 12,
        fontface = "bold",
        col = "black"
      )
    )
  }
}
legend_height <- unit(2, "cm")
legend_width <- unit(3, "cm")
colorbar_height <- unit(0.5, "cm")
ht <- Heatmap(
  lfc_mat_plot,
  name = "log2FC",
  row_names_side = "left",
  row_order = taxa_order,
  col = col_fun,
  na_col = "white",
  cluster_rows = FALSE,
  cluster_columns = TRUE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_names_rot = 90,
  row_names_gp = gpar(fontsize = font_size, fontface = "italic"),
  column_names_gp = gpar(fontsize = font_size),
  rect_gp = gpar(col = "#333333", lwd = 0.4),
  border = TRUE,
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = font_size + 1, fontface = "bold"),
    labels_gp = gpar(fontsize = font_size),
    grid_height = colorbar_height,
    grid_width = unit(0.8, "npc"),
    legend_width = legend_width,
    legend_height = legend_height,
    direction = "horizontal",
    border = "black",
    title_position = "topcenter"
  ),
  cell_fun = cell_fun
)
ht

ht <- Heatmap(
  lfc_mat_plot,
  name = "log2FC",
  column_title_gp = gpar(fontsize = font_size, fontface = "bold"),
  column_title_side = "top",

  top_annotation = top_anno,
  row_names_side = "left",
  row_order = taxa_order,
  col = col_fun,
  na_col = "white",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_names_rot = 90,
  row_names_gp = gpar(fontsize = font_size, fontface = "italic"),
  column_names_gp = gpar(fontsize = font_size),
  row_gap = unit(10, "mm"),
  rect_gp = gpar(type = "none"),
  border = TRUE,
  row_title = NULL,
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = font_size + 1, fontface = "bold"),
    labels_gp = gpar(fontsize = font_size),
    legend_direction = "horizontal",
    border = "black",
    grid_height = colorbar_height,
    grid_width = unit(0.8, "npc"),
    legend_width = legend_width,
    legend_height = legend_height,
    title_position = "topcenter"
  ),
  cell_fun = function(j, i, x, y, w, h, fill) {

    if (!is.na(lfc_mat_plot[i, j])) {

      grid.rect(
        x, y,
        w * 0.9, h * 0.9,
        gp = gpar(
          fill = col_fun(lfc_mat_plot[i, j]),
          col  = NA
        )
      )

      grid.rect(
        x, y,
        w * 0.9, h * 0.9,
        gp = gpar(
          fill = NA,
          col  = "black",
          lwd  = 0.6
        )
      )
    }

    if (!is.na(sig_mat_plot[i, j]) && sig_mat_plot[i, j] == "*") {
      grid.text(
        "*",
        x, y,
        gp = gpar(
          fontsize = 12,
          fontface = "bold",
          col = "black"
        )
      )
    }
  }
)
ht

add_bg_and_border <- function(ht_name, ht_obj) {
  decorate_heatmap_body(
    ht_name,
    {
      nr <- nrow(ht_obj@matrix)
      nc <- ncol(ht_obj@matrix)

      for (i in seq_len(nr)) {
        for (j in seq_len(nc)) {
          grid.rect(
            x = (j - 0.5) / nc,
            y = 1 - (i - 0.5) / nr,
            width  = 1 / nc,
            height = 1 / nr,
            gp = gpar(
              fill = NA,
              col  = "grey70",
              lwd  = 0.4
            )
          )
        }
      }

      grid.rect(
        gp = gpar(fill = NA, col = "black", lwd = 0.75)
      )
    }
  )
}

pdf(file.path(out_dir, "domian_genus_diff_disease_all_disease_tmp.pdf"), width =5, height =6 , useDingbats = FALSE)
draw(
  ht,
  heatmap_legend_side = "bottom"
)

add_bg_and_border("log2FC", ht)

dev.off()


###############################################################################
# Figure 2B
###############################################################################

tb=read.csv(diff_taxa_file,header = F)
colnames(tb)=c("Taxa", "lfc", "se", "W", "pval", "qval", "diff","body_site","disease","median_abundance")
Phenotype_Project_ID_count=read.csv(count_file)
Phenotype_Project_ID_count=Phenotype_Project_ID_count[Phenotype_Project_ID_count$unique_Run>100 & Phenotype_Project_ID_count$unique_projects>=3,]
colnames(Phenotype_Project_ID_count)
q=Phenotype_Project_ID_count[Phenotype_Project_ID_count$unique_Run>100 & Phenotype_Project_ID_count$unique_Run>=3,]
result_q <- q %>%
  group_by(Phenotype) %>%
  summarise(total_unique_runs = sum(unique_Run, na.rm = TRUE))
top_taxa_by_site=read.csv(top_taxa_by_site_file,header = F)
colnames(top_taxa_by_site)=c("body_site","Taxa","abundance")
one_row_result_all=NULL
for(disease_i in unique(tb$disease)){
  tb1=tb[tb$disease==disease_i,]
  tb1$lfc=-tb1$lfc
  site_all=unique(tb1$body_site)
  taxa_all=unique(top_taxa_by_site$Taxa)
  taxa_order1=c("Streptococcus","Prevotella","Veillonella","Fusobacterium","Moraxella","Neisseria","Staphylococcus","Actinomyces","Dolosigranulum","Gemella","Alloprevotella","Corynebacterium","Haemophilus","Leptotrichia")
  site_total_abundance <- top_taxa_by_site %>%
    group_by(body_site) %>%
    summarise(total_abundance = sum(abundance, na.rm = TRUE)) %>%
    ungroup()
  library(tidyverse)
  taxa_by_site <- top_taxa_by_site %>%
    group_by(body_site) %>%
    summarise(taxa_list = list(Taxa))

  tb1_sum <- tb1 %>%
    inner_join(top_taxa_by_site, by = c("body_site", "Taxa")) %>%
    group_by(body_site, Taxa)
  result <- tb1_sum %>%
    group_by(body_site) %>%
    summarise(
      total_median_abundance = sum(median_abundance, na.rm = TRUE),
      taxa_count = n_distinct(Taxa)
    ) %>%
    ungroup()
  print(result)
  library(dplyr)

  combined_result <- result %>%
    left_join(site_total_abundance, by = "body_site") %>%
    mutate(ratio = total_median_abundance / total_abundance) %>%
    select(body_site, total_abundance, total_median_abundance, ratio, taxa_count)

  print(combined_result)
  library(tidyr)

  one_row_result <- combined_result %>%
    select(body_site, ratio) %>%
    pivot_wider(
      names_from = body_site,
      values_from = ratio
    )

  print(one_row_result)
  one_row_result = as.data.frame(one_row_result)
  one_row_result=melt(one_row_result)
  one_row_result$disease=disease_i
  one_row_result_all=rbind(one_row_result_all,one_row_result)
}
library(dplyr)
library(tidyr)
df_long <- one_row_result_all %>%
  mutate(log2_value = log2(value))

df_wide <- df_long %>%
  select(disease, variable, log2_value) %>%
  complete(disease, variable)
library(tibble)
mat <- df_wide %>%
  pivot_wider(
    names_from = variable,
    values_from = log2_value
  ) %>%
  column_to_rownames("disease") %>%
  as.matrix()
Phenotype_Project_ID_count= Phenotype_Project_ID_count[ Phenotype_Project_ID_count$Phenotype %in% unique(tb$disease),]
Phenotype_Project_ID_count=Phenotype_Project_ID_count[Phenotype_Project_ID_count$Body_Site!="Lung",]
pheno_label_df <- Phenotype_Project_ID_count %>%
  group_by(Body_Site) %>%
  summarise(
    total_unique_Run = sum(unique_Run, na.rm = TRUE),
    total_unique_projects = sum(unique_projects, na.rm = TRUE)
  )
pheno_label_df=pheno_label_df[pheno_label_df$Body_Site!="Lung",]
pheno_label_df <-pheno_label_df %>%
  distinct(Body_Site, total_unique_projects,total_unique_Run) %>%
  mutate(
    new_label = paste0(
      Body_Site, " (", total_unique_projects, ")"," ",total_unique_Run
    )
  )
format_label_number <- function(x) {
  sapply(x, function(s) {
    nums <- gregexpr("\\b\\d{4,}\\b", s, perl = TRUE)
    if (nums[[1]][1] == -1) return(s)
    matches <- regmatches(s, nums)[[1]]
    for (m in matches) {
      s <- sub(
        m,
        formatC(as.numeric(m), format = "d", big.mark = ","),
        s,
        fixed = TRUE
      )
    }
    s
  }, USE.NAMES = FALSE)
}
pheno_label_df$new_label= format_label_number(unlist(pheno_label_df$new_label))
new_colnames <- pheno_label_df$new_label[
  match(colnames(mat), pheno_label_df$Body_Site)
]
colnames(mat) =new_colnames
column_order=new_colnames[c(3,9,8,4,6,1,7,2,5)]
pheno_label_df2 <- Phenotype_Project_ID_count %>%
  group_by(Phenotype) %>%
  summarise(
    total_unique_Run = sum(unique_Run, na.rm = TRUE),
    total_unique_projects = sum(unique_projects, na.rm = TRUE)
  )
pheno_label_df2 <-pheno_label_df2 %>%
  distinct(Phenotype, total_unique_projects,total_unique_Run) %>%
  mutate(
    new_label = paste0(
      Phenotype, " (", total_unique_projects, ")"," ",total_unique_Run
    )
  )
format_label_number <- function(x) {
  sapply(x, function(s) {
    nums <- gregexpr("\\b\\d{4,}\\b", s, perl = TRUE)
    if (nums[[1]][1] == -1) return(s)
    matches <- regmatches(s, nums)[[1]]
    for (m in matches) {
      s <- sub(
        m,
        formatC(as.numeric(m), format = "d", big.mark = ","),
        s,
        fixed = TRUE
      )
    }
    s
  }, USE.NAMES = FALSE)
}
pheno_label_df2$new_label= format_label_number(unlist(pheno_label_df2$new_label))
new_rownames<- pheno_label_df2$new_label[
  match(rownames(mat), pheno_label_df2$Phenotype)
]
sum(pheno_label_df2$total_unique_projects)
sum(pheno_label_df2$total_unique_Run)
rownames(mat) =new_rownames
row_order=new_rownames[c(6,3,5,1,2,4,11,12,7,8,9,10)]
library(ComplexHeatmap)
library(circlize)
log_min <- min(mat, na.rm = TRUE)
log_max <- max(mat, na.rm = TRUE)
col_fun <- colorRamp2(
  c(log_min, 0, log_max),
  c("#2166AC", "white", "#cc6e6e")
)
legend_at <- c(log_min, 0, log_max)
legend_labels <- c(
  as.numeric(formatC(2^log_min, format = "f", digits = 2))-0.01,
  "1",
  as.numeric(formatC(2^log_max, format = "f", digits = 2))+0.01
)
legend_labels <- c(
  0.1,
  "1",
  2.4
)
legend_height <- unit(2, "cm")
legend_width <- unit(3, "cm")
ht <- Heatmap(
  mat,
  name = "Disease/Healthy ratio",
  col = col_fun,
  na_col = "white",
  column_order = column_order,
  row_order = row_order,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_dend = FALSE,
  show_column_dend = FALSE,
  row_gap = unit(10, "mm"),
  rect_gp = gpar(type = "none"),
  row_names_side = "left",
  row_names_gp   = gpar(fontsize = 9),
  heatmap_legend_param = list(
    title = "Disease/Healthy ratio",
    at = legend_at,
    legend_width = legend_width,
    legend_height =legend_height,
    labels = legend_labels,
    direction = "horizontal",
    title_position = "topcenter"
  ),
  cell_fun = function(j, i, x, y, w, h, fill) {
    if (!is.na(mat[i, j])) {

      grid.rect(
        x, y,
        w * 0.9, h * 0.9,
        gp = gpar(fill = col_fun(mat[i, j]), col = NA)
      )

      grid.rect(
        x, y,
        w * 0.9, h * 0.9,
        gp = gpar(fill = NA, col = "black", lwd = 0.6)
      )
    }
  }
)
pdf(file.path(out_dir, "proportion_diff_disease_tmp.pdf"), width =5.17, height =5.98 , useDingbats = FALSE)
draw(ht, heatmap_legend_side = "bottom")
decorate_heatmap_body(
  "Disease/Healthy ratio",
  {
    nr <- nrow(mat)
    nc <- ncol(mat)

    for (i in seq_len(nr + 1)) {
      grid.lines(
        x = unit(c(0, 1), "npc"),
        y = unit(rep((i - 1) / nr, 2), "npc"),
        gp = gpar(col = "grey70", lwd = 0.4)
      )
    }

    for (j in seq_len(nc + 1)) {
      grid.lines(
        x = unit(rep((j - 1) / nc, 2), "npc"),
        y = unit(c(0, 1), "npc"),
        gp = gpar(col = "grey70", lwd = 0.4)
      )
    }
  }
)
decorate_heatmap_body(
  "Disease/Healthy ratio",
  {
    grid.rect(
      gp = gpar(
        fill = NA,
        col = "black",
        lwd = 0.75
      )
    )
  }
)
dev.off()


###############################################################################
# Figure 2C
###############################################################################

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(tidyverse)
  library(circlize)
  library(grid)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

diff_taxa_file <- file.path(processed_dir, "diff_taxa_domain.csv")
count_file     <- file.path(processed_dir, "Phenotype_bodysite_Run_count.csv")
out_dir        <- figure_dir

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

qval_cutoff <- 0.1
top_n <- 3

tb <- read.csv(diff_taxa_file, header = FALSE)
colnames(tb) <- c(
  "Taxa", "lfc", "se", "W", "pval", "qval", "diff",
  "body_site", "phenotype", "median_abundance"
)

tb$lfc <- -1 * tb$lfc

Phenotype_Project_ID_count <- read.csv(count_file)
Phenotype_Project_ID_count <- Phenotype_Project_ID_count[
  Phenotype_Project_ID_count$unique_Run > 100 &
    Phenotype_Project_ID_count$unique_projects >= 3,
]

pheno_abbr <- c(
  "COVID-19" = "COVID-19",
  "Cystic Fibrosis" = "CF",
  "Asthma" = "AS",
  "Bronchiectasis" = "BE",
  "Chronic Obstructive Pulmonary Disease" = "COPD",
  "Pulmonary Non-tuberculous Mycobacterial Infection" = "PNTM",
  "Tuberculosis" = "TB",
  "Lung Cancer" = "LC",
  "Pneumonia" = "PNA",
  "Chronic Rhinosinusitis" = "CRS",
  "Influenza" = "FLU",
  "Respiratory Tract Infectious Disorder" = "RTID"
)

abbr_fun <- function(x) {
  x_chr <- as.character(x)
  out <- unname(pheno_abbr[x_chr])
  out[is.na(out)] <- x_chr[is.na(out)]
  out
}

site_colors <- c(
  "Sputum"      = "#F3D155",
  "Throat"      = "#AE6924",
  "Nasal"       = "#72859F",
  "Bronchus"    = "#B7A47D",
  "Nasopharynx" = "#467139",
  "Oropharynx"  = "#C87A5E",
  "Pharynx"     = "#92748B",
  "BALF"        = "#4B858B",
  "Trachea"     = "#9E9AC8"
)

all_sites_in_data <- unique(tb$body_site)
missing_sites <- setdiff(all_sites_in_data, names(site_colors))

if (length(missing_sites) > 0) {
  extra_cols <- rep("#D9D9D9", length(missing_sites))
  names(extra_cols) <- missing_sites
  site_colors <- c(site_colors, extra_cols)
}

site_order <- c(
  "Oropharynx", "Trachea", "Throat", "Sputum",
  "Bronchus", "BALF", "Pharynx", "Nasal", "Nasopharynx"
)

available_sites <- unique(tb$body_site)
site_order <- site_order[site_order %in% available_sites]
other_sites <- setdiff(available_sites, site_order)
site_order <- c(site_order, other_sites)

specified_phenotype_order <- c(
  "Cystic Fibrosis",
  "Chronic Obstructive Pulmonary Disease",
  "COVID-19",
  "Asthma",
  "Bronchiectasis",
  "Chronic Rhinosinusitis",
  "Respiratory Tract Infectious Disorder",
  "Tuberculosis",
  "Influenza",
  "Lung Cancer",
  "Pneumonia",
  "Pulmonary Non-tuberculous Mycobacterial Infection"
)

available_phenotypes <- unique(tb$phenotype)
phenotype_order <- specified_phenotype_order[specified_phenotype_order %in% available_phenotypes]
other_phenotypes <- setdiff(available_phenotypes, phenotype_order)
phenotype_order <- c(phenotype_order, other_phenotypes)

phenotype_colors <- setNames(
  grDevices::hcl.colors(length(phenotype_order), palette = "Dark 3"),
  phenotype_order
)

tb_one <- tb %>%
  mutate(
    abs_lfc = abs(lfc),
    sig_bool = !is.na(qval) &
      qval < qval_cutoff &
      !is.na(median_abundance) &
      median_abundance > 0,
    sig_flag = if_else(sig_bool, "*", "")
  ) %>%
  group_by(Taxa, body_site, phenotype) %>%
  arrange(desc(abs_lfc), .by_group = TRUE) %>%
  slice_head(n = 1) %>%
  ungroup()

top_taxa_by_disease_site <- tb_one %>%
  filter(sig_bool) %>%
  group_by(phenotype, body_site) %>%
  arrange(desc(abs_lfc), .by_group = TRUE) %>%
  slice_head(n = top_n) %>%
  mutate(top_rank = row_number()) %>%
  ungroup() %>%
  dplyr::select(
    phenotype, body_site, Taxa, top_rank,
    lfc, qval, median_abundance, abs_lfc
  )

if (nrow(top_taxa_by_disease_site) == 0) {
  stop("No top taxa passed qval < qval_cutoff and median_abundance > 0. Please check the threshold or input data.")
}

selected_taxa <- unique(top_taxa_by_disease_site$Taxa)

site_group_order_df <- top_taxa_by_disease_site %>%
  distinct(body_site, phenotype) %>%
  count(body_site, name = "disease_n") %>%
  mutate(
    original_order = match(body_site, site_order),
    original_order = if_else(is.na(original_order), 9999L, original_order)
  ) %>%
  arrange(desc(disease_n), original_order, body_site)

site_order_for_site_heatmap <- site_group_order_df$body_site

phenotype_group_order_df <- top_taxa_by_disease_site %>%
  distinct(phenotype, body_site) %>%
  count(phenotype, name = "site_n") %>%
  mutate(
    original_order = match(phenotype, phenotype_order),
    original_order = if_else(is.na(original_order), 9999L, original_order)
  ) %>%
  arrange(desc(site_n), original_order, phenotype)

phenotype_order_for_disease_heatmap <- phenotype_group_order_df$phenotype

cat("\n===== Heatmap group ordering =====\n")
cat("Body site order for site-grouped heatmap:\n")
print(site_group_order_df)

cat("\nPhenotype order for disease-grouped heatmap:\n")
print(phenotype_group_order_df)

write.csv(
  top_taxa_by_disease_site,
  file = file.path(out_dir, "top3_taxa_by_disease_site.csv"),
  row.names = FALSE
)

prepare_block_lfc_heatmap_data <- function(
    full_data,
    top_data,
    selected_taxa,
    all_phenotypes,
    all_sites,
    group_by = c("site", "disease")
) {

  group_by <- match.arg(group_by)
  all_taxa <- unique(selected_taxa)

  col_names <- c()

  if (group_by == "site") {
    for (s in all_sites) {
      for (p in all_phenotypes) {
        col_names <- c(col_names, paste0(s, "|", p))
      }
    }
  } else {
    for (p in all_phenotypes) {
      for (s in all_sites) {
        col_names <- c(col_names, paste0(s, "|", p))
      }
    }
  }

  lfc_raw <- matrix(
    NA_real_,
    nrow = length(all_taxa),
    ncol = length(col_names),
    dimnames = list(all_taxa, col_names)
  )

  sig_raw <- matrix(
    "",
    nrow = length(all_taxa),
    ncol = length(col_names),
    dimnames = list(all_taxa, col_names)
  )

  rank_raw <- matrix(
    "",
    nrow = length(all_taxa),
    ncol = length(col_names),
    dimnames = list(all_taxa, col_names)
  )

  draw_mask <- matrix(
    FALSE,
    nrow = length(all_taxa),
    ncol = length(col_names),
    dimnames = list(all_taxa, col_names)
  )

  plot_data <- full_data %>%
    filter(
      Taxa %in% all_taxa,
      phenotype %in% all_phenotypes,
      body_site %in% all_sites
    )

  for (i in seq_len(nrow(plot_data))) {
    taxon <- plot_data$Taxa[i]
    col_name <- paste0(plot_data$body_site[i], "|", plot_data$phenotype[i])

    if (taxon %in% rownames(lfc_raw) && col_name %in% colnames(lfc_raw)) {
      lfc_raw[taxon, col_name] <- plot_data$lfc[i]
      sig_raw[taxon, col_name] <- plot_data$sig_flag[i]
    }
  }

  rank_data <- top_data %>%
    filter(
      Taxa %in% all_taxa,
      phenotype %in% all_phenotypes,
      body_site %in% all_sites
    )

  for (i in seq_len(nrow(rank_data))) {
    taxon <- rank_data$Taxa[i]
    col_name <- paste0(rank_data$body_site[i], "|", rank_data$phenotype[i])

    if (taxon %in% rownames(rank_raw) && col_name %in% colnames(rank_raw)) {
      rank_raw[taxon, col_name] <- as.character(rank_data$top_rank[i])
    }
  }

  if (group_by == "site") {

    allowed_df <- top_data %>%
      group_by(body_site) %>%
      summarise(allowed_taxa = list(unique(Taxa)), .groups = "drop")

    allowed_list <- allowed_df$allowed_taxa
    names(allowed_list) <- allowed_df$body_site

    for (s in all_sites) {
      allowed_taxa <- allowed_list[[s]]
      allowed_taxa <- intersect(allowed_taxa, rownames(draw_mask))

      if (length(allowed_taxa) == 0) next

      for (p in all_phenotypes) {
        col_name <- paste0(s, "|", p)
        if (col_name %in% colnames(draw_mask)) {
          draw_mask[allowed_taxa, col_name] <- TRUE
        }
      }
    }

  } else {

    allowed_df <- top_data %>%
      group_by(phenotype) %>%
      summarise(allowed_taxa = list(unique(Taxa)), .groups = "drop")

    allowed_list <- allowed_df$allowed_taxa
    names(allowed_list) <- allowed_df$phenotype

    for (p in all_phenotypes) {
      allowed_taxa <- allowed_list[[p]]
      allowed_taxa <- intersect(allowed_taxa, rownames(draw_mask))

      if (length(allowed_taxa) == 0) next

      for (s in all_sites) {
        col_name <- paste0(s, "|", p)
        if (col_name %in% colnames(draw_mask)) {
          draw_mask[allowed_taxa, col_name] <- TRUE
        }
      }
    }
  }

  lfc_plot <- lfc_raw
  lfc_plot[!draw_mask] <- NA_real_

  sig_plot <- sig_raw
  sig_plot[!draw_mask | is.na(lfc_plot)] <- ""

  rank_plot <- rank_raw
  rank_plot[!draw_mask | is.na(lfc_plot)] <- ""

  keep_rows <- rowSums(!is.na(lfc_plot)) > 0
  lfc_plot <- lfc_plot[keep_rows, , drop = FALSE]
  sig_plot <- sig_plot[rownames(lfc_plot), colnames(lfc_plot), drop = FALSE]
  rank_plot <- rank_plot[rownames(lfc_plot), colnames(lfc_plot), drop = FALSE]
  draw_mask <- draw_mask[rownames(lfc_plot), colnames(lfc_plot), drop = FALSE]

  keep_cols <- colSums(!is.na(lfc_plot)) > 0
  lfc_plot <- lfc_plot[, keep_cols, drop = FALSE]
  sig_plot <- sig_plot[rownames(lfc_plot), colnames(lfc_plot), drop = FALSE]
  rank_plot <- rank_plot[rownames(lfc_plot), colnames(lfc_plot), drop = FALSE]
  draw_mask <- draw_mask[rownames(lfc_plot), colnames(lfc_plot), drop = FALSE]

  if (nrow(lfc_plot) == 0 || ncol(lfc_plot) == 0) {
    stop("The heatmap matrix is empty after restricted coloring. Please check top taxa filtering conditions.")
  }

  current_cols <- strsplit(colnames(lfc_plot), "\\|")
  column_site_groups <- vapply(current_cols, `[`, character(1), 1)
  column_pheno_labels <- vapply(current_cols, `[`, character(1), 2)
  column_pheno_labels_abbr <- abbr_fun(column_pheno_labels)

  max_abs_by_taxa <- apply(abs(lfc_plot), 1, max, na.rm = TRUE)

  taxa_order_df <- tibble(
    Taxa = rownames(lfc_plot),
    colored_cell_n = rowSums(!is.na(lfc_plot)),
    max_abs_lfc = max_abs_by_taxa
  ) %>%
    arrange(desc(colored_cell_n), desc(max_abs_lfc), Taxa)

  lfc_plot <- lfc_plot[taxa_order_df$Taxa, , drop = FALSE]
  sig_plot <- sig_plot[taxa_order_df$Taxa, , drop = FALSE]
  rank_plot <- rank_plot[taxa_order_df$Taxa, , drop = FALSE]
  draw_mask <- draw_mask[taxa_order_df$Taxa, , drop = FALSE]

  return(list(
    lfc_matrix = lfc_plot,
    sig_matrix = sig_plot,
    rank_matrix = rank_plot,
    draw_mask = draw_mask,
    column_site_groups = column_site_groups,
    column_pheno_labels = column_pheno_labels,
    column_pheno_labels_abbr = column_pheno_labels_abbr
  ))
}

build_lfc_heatmap <- function(
    heatmap_data,
    group_by = c("site", "disease"),
    site_colors,
    phenotype_colors,
    site_order,
    phenotype_order,
    site_consistency_df = NULL,
    disease_consistency_df = NULL
) {

  group_by <- match.arg(group_by)

  lfc_mat <- heatmap_data$lfc_matrix
  sig_mat <- heatmap_data$sig_matrix
  rank_mat <- heatmap_data$rank_matrix

  column_site_groups <- heatmap_data$column_site_groups
  column_pheno_labels <- heatmap_data$column_pheno_labels
  column_pheno_labels_abbr <- heatmap_data$column_pheno_labels_abbr

  max_abs_lfc <- max(abs(lfc_mat), na.rm = TRUE)

  if (!is.finite(max_abs_lfc) || max_abs_lfc == 0) {
    max_abs_lfc <- 1
  }

  col_fun <- colorRamp2(
    c(-max_abs_lfc, 0, max_abs_lfc),
    c("#0e5080", "white", "#B2182B")
  )

  if (group_by == "site") {

    colnames(lfc_mat) <- column_pheno_labels_abbr
    colnames(sig_mat) <- column_pheno_labels_abbr
    colnames(rank_mat) <- column_pheno_labels_abbr

    present_site_levels <- site_order[site_order %in% unique(column_site_groups)]
    column_split_vec <- factor(column_site_groups, levels = present_site_levels)

    if (!is.null(site_consistency_df)) {
      site_score_map <- setNames(site_consistency_df$consistency, as.character(site_consistency_df$body_site))
      site_score_label <- site_score_map[present_site_levels]
      site_score_label <- ifelse(
        is.na(site_score_label),
        "",
        paste0("\n", sprintf("%.2f", site_score_label))
      )
      column_title_text <- paste0(present_site_levels, site_score_label)
    } else {
      column_title_text <- present_site_levels
    }

    top_anno <- HeatmapAnnotation(
      Site = column_site_groups,
      col = list(Site = site_colors),
      show_annotation_name = TRUE,
      annotation_name_gp = gpar(fontsize = 9, fontface = "bold"),
      simple_anno_size = unit(0.35, "cm")
    )

    row_title_text <- paste0("Top ", top_n, " taxa")

  } else {

    colnames(lfc_mat) <- column_site_groups
    colnames(sig_mat) <- column_site_groups
    colnames(rank_mat) <- column_site_groups

    present_phenotype_levels <- phenotype_order[phenotype_order %in% unique(column_pheno_labels)]
    column_split_vec <- factor(
      abbr_fun(column_pheno_labels),
      levels = abbr_fun(present_phenotype_levels)
    )

    if (!is.null(disease_consistency_df)) {
      disease_score_map <- setNames(disease_consistency_df$consistency, as.character(disease_consistency_df$phenotype))
      disease_score_label <- disease_score_map[present_phenotype_levels]
      disease_score_label <- ifelse(
        is.na(disease_score_label),
        "",
        paste0("\n", sprintf("%.2f", disease_score_label))
      )
      column_title_text <- paste0(abbr_fun(present_phenotype_levels), disease_score_label)
    } else {
      column_title_text <- abbr_fun(present_phenotype_levels)
    }

    top_anno <- HeatmapAnnotation(
      Disease = column_pheno_labels,
      col = list(Disease = phenotype_colors),
      show_annotation_name = TRUE,
      annotation_name_gp = gpar(fontsize = 9, fontface = "bold"),
      simple_anno_size = unit(0.35, "cm")
    )

    row_title_text <- paste0("Top ", top_n, " taxa")
  }

  cell_fun <- function(j, i, x, y, w, h, fill) {

    grid.rect(
      x, y, w, h,
      gp = gpar(fill = NA, col = "grey70", lwd = 0.4)
    )

    if (!is.na(lfc_mat[i, j])) {

      grid.rect(
        x, y, w * 0.9, h * 0.9,
        gp = gpar(
          fill = col_fun(lfc_mat[i, j]),
          col = "black",
          lwd = 0.6
        )
      )

      if (!is.na(rank_mat[i, j]) && rank_mat[i, j] != "") {
        grid.text(
          rank_mat[i, j],
          x, y,
          gp = gpar(fontsize = 9, fontface = "bold", col = "black")
        )
      }
    }
  }

  ht <- Heatmap(
    lfc_mat,
    name = "log2FC",
    col = col_fun,
    na_col = "white",

    cluster_rows = FALSE,
    cluster_columns = FALSE,

    show_row_names = TRUE,
    show_column_names = TRUE,

    row_names_side = "left",
    row_names_gp = gpar(fontsize = 7, fontface = "italic"),
    column_names_gp = gpar(fontsize = 8),
    column_names_rot = 45,

    column_split = column_split_vec,
    top_annotation = top_anno,

    rect_gp = gpar(type = "none"),
    border = TRUE,
    cell_fun = cell_fun,

    heatmap_legend_param = list(
      title = "log2FC",
      title_gp = gpar(fontsize = 10, fontface = "bold"),
      labels_gp = gpar(fontsize = 10),
      legend_direction = "horizontal",
      border = "black",
      at = c(-max_abs_lfc, 0, max_abs_lfc),
      labels = round(c(-max_abs_lfc, 0, max_abs_lfc), 2)
    ),

    row_title = row_title_text,
    row_title_gp = gpar(fontsize = 10, fontface = "bold"),

    column_title = column_title_text,
    column_title_gp = gpar(fontsize = 10, fontface = "bold")
  )

  return(ht)
}

site_heatmap_data <- prepare_block_lfc_heatmap_data(
  full_data = tb_one,
  top_data = top_taxa_by_disease_site,
  selected_taxa = selected_taxa,
  all_phenotypes = phenotype_order,
  all_sites = site_order_for_site_heatmap,
  group_by = "site"
)

disease_heatmap_data <- prepare_block_lfc_heatmap_data(
  full_data = tb_one,
  top_data = top_taxa_by_disease_site,
  selected_taxa = selected_taxa,
  all_phenotypes = phenotype_order_for_disease_heatmap,
  all_sites = site_order,
  group_by = "disease"
)

site_ht <- build_lfc_heatmap(
  heatmap_data = site_heatmap_data,
  group_by = "site",
  site_colors = site_colors,
  phenotype_colors = phenotype_colors,
  site_order = site_order_for_site_heatmap,
  phenotype_order = phenotype_order
)

disease_ht <- build_lfc_heatmap(
  heatmap_data = disease_heatmap_data,
  group_by = "disease",
  site_colors = site_colors,
  phenotype_colors = phenotype_colors,
  site_order = site_order,
  phenotype_order = phenotype_order_for_disease_heatmap
)

write.csv(
  site_heatmap_data$lfc_matrix,
  file = file.path(out_dir, "top3_site_grouped_limited_coloring_lfc_matrix.csv")
)

write.csv(
  disease_heatmap_data$lfc_matrix,
  file = file.path(out_dir, "top3_disease_grouped_limited_coloring_lfc_matrix.csv")
)

write.csv(
  site_heatmap_data$rank_matrix,
  file = file.path(out_dir, "top3_site_grouped_rank_matrix.csv")
)

write.csv(
  disease_heatmap_data$rank_matrix,
  file = file.path(out_dir, "top3_disease_grouped_rank_matrix.csv")
)

cat("\n===== Top 3 taxa filtering summary =====\n")
cat("1. Number of phenotype-site-taxon records from top 3 filtering:", nrow(top_taxa_by_disease_site), "\n")
cat("2. Number of unique taxa from top 3 filtering:", length(selected_taxa), "\n")
cat("3. Number of rows in site-grouped heatmap:", nrow(site_heatmap_data$lfc_matrix), "\n")
cat("4. Number of columns in site-grouped heatmap:", ncol(site_heatmap_data$lfc_matrix), "\n")
cat("5. Number of rows in disease-grouped heatmap:", nrow(disease_heatmap_data$lfc_matrix), "\n")
cat("6. Number of columns in disease-grouped heatmap:", ncol(disease_heatmap_data$lfc_matrix), "\n")

cat("\nTop 3 taxa selected for each phenotype-site combination:\n")
print(top_taxa_by_disease_site)

cat("\nPhenotype abbreviation table:\n")
print(data.frame(
  phenotype = names(pheno_abbr),
  abbr = unname(pheno_abbr)
))

tb_dir <- tb_one %>%
  mutate(
    direction = case_when(
      lfc > 0 ~ 1L,
      lfc < 0 ~ -1L,
      TRUE ~ 0L
    )
  )

calc_taxa_binary_consistency <- function(direction_vec, expected_n) {

  direction_vec <- direction_vec[!is.na(direction_vec)]
  direction_nonzero <- direction_vec[direction_vec != 0]

  if (length(direction_nonzero) != expected_n) {
    return(0)
  }

  if (length(unique(direction_nonzero)) == 1) {
    return(1)
  } else {
    return(0)
  }
}

calc_site_consistency <- function(site_name, top_df, full_dir_df) {

  top_sub <- top_df %>%
    filter(body_site == site_name)

  disease_set <- unique(top_sub$phenotype)
  taxa_set <- unique(top_sub$Taxa)

  total_disease_n <- length(disease_set)

  detail_df <- map_dfr(taxa_set, function(taxon_name) {

    direction_vec <- full_dir_df %>%
      filter(
        body_site == site_name,
        phenotype %in% disease_set,
        Taxa == taxon_name
      ) %>%
      pull(direction)

    direction_nonzero <- direction_vec[!is.na(direction_vec) & direction_vec != 0]

    taxa_consistency <- calc_taxa_binary_consistency(
      direction_vec = direction_vec,
      expected_n = total_disease_n
    )

    tibble(
      body_site = site_name,
      Taxa = taxon_name,
      total_disease_n = total_disease_n,
      observed_n = length(direction_vec),
      nonzero_direction_n = length(direction_nonzero),
      positive_n = sum(direction_nonzero > 0),
      negative_n = sum(direction_nonzero < 0),
      zero_n = sum(direction_vec == 0, na.rm = TRUE),
      direction_pattern = if_else(
        length(direction_nonzero) == 0,
        "none",
        paste(if_else(direction_nonzero > 0, "+", "-"), collapse = "")
      ),
      taxa_consistency = taxa_consistency
    )
  })

  selected_taxa_n <- n_distinct(detail_df$Taxa)
  consistent_taxa_n <- sum(detail_df$taxa_consistency == 1, na.rm = TRUE)
  inconsistent_taxa_n <- selected_taxa_n - consistent_taxa_n

  overall_df <- tibble(
    body_site = site_name,
    total_disease_n = total_disease_n,
    selected_taxa_n = selected_taxa_n,
    consistent_taxa_n = consistent_taxa_n,
    inconsistent_taxa_n = inconsistent_taxa_n,
    consistency = consistent_taxa_n / selected_taxa_n
  )

  return(list(
    summary = overall_df,
    detail = detail_df
  ))
}

site_result_list <- map(
  site_order[site_order %in% unique(top_taxa_by_disease_site$body_site)],
  ~ calc_site_consistency(
    site_name = .x,
    top_df = top_taxa_by_disease_site,
    full_dir_df = tb_dir
  )
)

site_consistency_df <- map_dfr(site_result_list, "summary")
site_consistency_detail_df <- map_dfr(site_result_list, "detail")

site_consistency_df <- site_consistency_df %>%
  mutate(
    body_site = factor(
      body_site,
      levels = site_order[site_order %in% as.character(body_site)]
    )
  )

calc_disease_consistency <- function(disease_name, top_df, full_dir_df) {

  top_sub <- top_df %>%
    filter(phenotype == disease_name)

  site_set <- unique(top_sub$body_site)
  taxa_set <- unique(top_sub$Taxa)

  total_site_n <- length(site_set)

  detail_df <- map_dfr(taxa_set, function(taxon_name) {

    direction_vec <- full_dir_df %>%
      filter(
        phenotype == disease_name,
        body_site %in% site_set,
        Taxa == taxon_name
      ) %>%
      pull(direction)

    direction_nonzero <- direction_vec[!is.na(direction_vec) & direction_vec != 0]

    taxa_consistency <- calc_taxa_binary_consistency(
      direction_vec = direction_vec,
      expected_n = total_site_n
    )

    tibble(
      phenotype = disease_name,
      phenotype_abbr = abbr_fun(disease_name),
      Taxa = taxon_name,
      total_site_n = total_site_n,
      observed_n = length(direction_vec),
      nonzero_direction_n = length(direction_nonzero),
      positive_n = sum(direction_nonzero > 0),
      negative_n = sum(direction_nonzero < 0),
      zero_n = sum(direction_vec == 0, na.rm = TRUE),
      direction_pattern = if_else(
        length(direction_nonzero) == 0,
        "none",
        paste(if_else(direction_nonzero > 0, "+", "-"), collapse = "")
      ),
      taxa_consistency = taxa_consistency
    )
  })

  selected_taxa_n <- n_distinct(detail_df$Taxa)
  consistent_taxa_n <- sum(detail_df$taxa_consistency == 1, na.rm = TRUE)
  inconsistent_taxa_n <- selected_taxa_n - consistent_taxa_n

  overall_df <- tibble(
    phenotype = disease_name,
    phenotype_abbr = abbr_fun(disease_name),
    total_site_n = total_site_n,
    selected_taxa_n = selected_taxa_n,
    consistent_taxa_n = consistent_taxa_n,
    inconsistent_taxa_n = inconsistent_taxa_n,
    consistency = consistent_taxa_n / selected_taxa_n
  )

  return(list(
    summary = overall_df,
    detail = detail_df
  ))
}

disease_result_list <- map(
  phenotype_order[phenotype_order %in% unique(top_taxa_by_disease_site$phenotype)],
  ~ calc_disease_consistency(
    disease_name = .x,
    top_df = top_taxa_by_disease_site,
    full_dir_df = tb_dir
  )
)

disease_consistency_df <- map_dfr(disease_result_list, "summary")
disease_consistency_detail_df <- map_dfr(disease_result_list, "detail")

disease_consistency_df <- disease_consistency_df %>%
  mutate(
    phenotype = factor(
      phenotype,
      levels = phenotype_order[phenotype_order %in% as.character(phenotype)]
    )
  )

site_ht <- build_lfc_heatmap(
  heatmap_data = site_heatmap_data,
  group_by = "site",
  site_colors = site_colors,
  phenotype_colors = phenotype_colors,
  site_order = site_order_for_site_heatmap,
  phenotype_order = phenotype_order,
  site_consistency_df = site_consistency_df,
  disease_consistency_df = disease_consistency_df
)

disease_ht <- build_lfc_heatmap(
  heatmap_data = disease_heatmap_data,
  group_by = "disease",
  site_colors = site_colors,
  phenotype_colors = phenotype_colors,
  site_order = site_order,
  phenotype_order = phenotype_order_for_disease_heatmap,
  site_consistency_df = site_consistency_df,
  disease_consistency_df = disease_consistency_df
)

write.csv(
  site_consistency_df,
  file = file.path(out_dir, "site_direction_consistency_ratio_top3_strict_complete_summary.csv"),
  row.names = FALSE
)

write.csv(
  site_consistency_detail_df,
  file = file.path(out_dir, "site_direction_consistency_ratio_top3_strict_complete_detail.csv"),
  row.names = FALSE
)

write.csv(
  disease_consistency_df,
  file = file.path(out_dir, "disease_direction_consistency_ratio_top3_strict_complete_summary.csv"),
  row.names = FALSE
)

write.csv(
  disease_consistency_detail_df,
  file = file.path(out_dir, "disease_direction_consistency_ratio_top3_strict_complete_detail.csv"),
  row.names = FALSE
)

site_plot_df <- site_consistency_df %>%
  filter(!is.na(consistency)) %>%

  filter(total_disease_n > 1) %>%
  arrange(consistency, body_site) %>%
  mutate(
    consistency_ratio = consistency,
    body_site = factor(body_site, levels = body_site),
    percent_label = paste0(round(consistency_ratio * 100), "%"),
    info_label = paste0("disease=", total_disease_n),

    info_y = pmax(pmin(consistency_ratio * 0.38, 0.42), 0.18)
  )

disease_plot_df <- disease_consistency_df %>%
  filter(!is.na(consistency)) %>%

  filter(total_site_n > 1) %>%
  arrange(consistency, phenotype_abbr) %>%
  mutate(
    consistency_ratio = consistency,
    phenotype_abbr = factor(phenotype_abbr, levels = phenotype_abbr),
    percent_label = paste0(round(consistency_ratio * 100), "%"),
    info_label = paste0("site=", total_site_n),

    info_y = pmax(pmin(consistency_ratio * 0.38, 0.42), 0.18)
  )

theme_consistency <- theme_classic(base_size = 9) +
  theme(
    axis.text.y = element_text(size = 9, face = "bold", color = "black"),
    axis.text.x = element_text(size = 9, color = "black"),
    axis.title.x = element_text(size = 9, face = "bold", color = "black"),
    axis.title.y = element_blank(),

    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.x = element_line(color = "black", linewidth = 0.35),
    axis.ticks.x = element_line(color = "black", linewidth = 0.3),

    panel.grid.major.x = element_line(color = "grey88", linewidth = 0.3),
    panel.grid.minor = element_blank(),

    panel.background = element_rect(fill = "white", colour = NA),

    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.7
    ),

    plot.background = element_rect(
      fill = "white",
      colour = NA,
      linewidth = 0
    ),

    legend.position = "none",

    plot.margin = ggplot2::margin(6, 6, 6, 6)
  )

consistency_y_scale <- scale_y_continuous(
  limits = c(0, 1.12),
  breaks = seq(0, 1, 0.2),
  labels = function(x) x * 100,
  expand = expansion(mult = c(0, 0.02))
)

p_site_consistency <- ggplot(
  site_plot_df,
  aes(x = body_site, y = consistency_ratio)
) +
  geom_col(
    fill = "#6F9DB0",
    width = 0.68,
    color = "black",
    linewidth = 0.35
  ) +

  geom_text(
    aes(
      y = consistency_ratio + 0.02,
      label = percent_label
    ),
    hjust = 0,
    size = 9 / 2.845,
    color = "black"
  ) +

  geom_text(
    aes(
      y = info_y,
      label = info_label
    ),
    hjust = 1,
    size = 8 / 2.845,
    color = "black"
  ) +
  coord_flip(clip = "off") +
  consistency_y_scale +
  labs(
    x = NULL,
    y = "Consistency ratio (%)"
  ) +
  theme_consistency

p_disease_consistency <- ggplot(
  disease_plot_df,
  aes(x = phenotype_abbr, y = consistency_ratio)
) +
  geom_col(
    fill = "#DDA1AA",
    width = 0.68,
    color = "black",
    linewidth = 0.35
  ) +

  geom_text(
    aes(
      y = consistency_ratio + 0.02,
      label = percent_label
    ),
    hjust = 0,
    size = 9 / 2.845,
    color = "black"
  ) +

  geom_text(
    aes(
      y = info_y,
      label = info_label
    ),
    hjust = 1,
    size = 8 / 2.845,
    color = "black"
  ) +
  coord_flip(clip = "off") +
  consistency_y_scale +
  labs(
    x = NULL,
    y = "Consistency ratio (%)"
  ) +
  theme_consistency

p_combined_consistency <-
  p_site_consistency +
  p_disease_consistency +
  plot_layout(
    ncol = 2,
    widths = c(1, 1.15)
  )

p_combined_consistency <- p_combined_consistency +
  plot_annotation(
    theme = theme(

      plot.background = element_rect(
        fill = "white",
        colour = NA,
        linewidth = 0
      ),
      plot.margin = ggplot2::margin(6, 6, 6, 6)
    )
  )

cat("\n===== Directional consistency ratio by body site =====\n")
print(site_plot_df)

cat("\n===== Directional consistency ratio by disease =====\n")
print(disease_plot_df)

cat("\nConsistency CSV files saved:\n")
cat(file.path(out_dir, "site_direction_consistency_ratio_top3_strict_complete_summary.csv"), "\n")
cat(file.path(out_dir, "site_direction_consistency_ratio_top3_strict_complete_detail.csv"), "\n")
cat(file.path(out_dir, "disease_direction_consistency_ratio_top3_strict_complete_summary.csv"), "\n")
cat(file.path(out_dir, "disease_direction_consistency_ratio_top3_strict_complete_detail.csv"), "\n")

site_heatmap_pdf <- file.path(
  out_dir,
  "top3_taxa_lfc_heatmap_grouped_by_body_site_limited_coloring_rank_rawscore_sorted.pdf"
)

site_heatmap_pdf_width  <- 12
site_heatmap_pdf_height <- 8

pdf(
  file = site_heatmap_pdf,
  width = site_heatmap_pdf_width,
  height = site_heatmap_pdf_height,
  useDingbats = FALSE
)

draw(
  site_ht,
  heatmap_legend_side = "bottom",
  padding = unit(c(2, 2, 8, 2), "mm")
)

dev.off()

cat("\nSite-grouped heatmap saved:", site_heatmap_pdf, "\n")

disease_heatmap_pdf <- file.path(
  out_dir,
  "top3_taxa_lfc_heatmap_grouped_by_disease_limited_coloring_rank_rawscore_sorted.pdf"
)

disease_heatmap_pdf_width  <- 14
disease_heatmap_pdf_height <- 8

pdf(
  file = disease_heatmap_pdf,
  width = disease_heatmap_pdf_width,
  height = disease_heatmap_pdf_height,
  useDingbats = FALSE
)

draw(
  disease_ht,
  heatmap_legend_side = "bottom",
  padding = unit(c(2, 2, 8, 2), "mm")
)

dev.off()

cat("Disease-grouped heatmap saved:", disease_heatmap_pdf, "\n")

consistency_pdf <- file.path(
  out_dir,
  "combined_direction_consistency_ratio_top3_strict_complete_style_no_outer_box.pdf"
)

consistency_pdf_width  <- 7
consistency_pdf_height <- 4.1

ggsave(
  filename = consistency_pdf,
  plot = p_combined_consistency,
  width = consistency_pdf_width,
  height = consistency_pdf_height,
  useDingbats = FALSE
)

cat("Consistency PDF saved:", consistency_pdf, "\n")

consistency_png <- file.path(
  out_dir,
  "combined_direction_consistency_ratio_top3_strict_complete_style_no_outer_box.png"
)

consistency_png_width  <- 5
consistency_png_height <- 3

ggsave(
  filename = consistency_png,
  plot = p_combined_consistency,
  width = consistency_png_width,
  height = consistency_png_height,
  dpi = 300
)

cat("Consistency PNG saved:", consistency_png, "\n")


###############################################################################
# Figure 2D PERMANOVA
###############################################################################

library(vegan)
library(data.table)
library(dplyr)
library(RhpcBLASctl)

blas_set_num_threads(30)
omp_set_num_threads(30)

cat("Reading data...\n")

meta <- read.table(metadata_file, sep = ",", header = TRUE)

system.time({
  dist_mat <- fread(dist_matrix_file,
                    sep = "\t",
                    header = TRUE,
                    nThread = 20,
                    showProgress = TRUE)
})

rownames(dist_mat) <- colnames(dist_mat)
rownames(meta)=meta[,1]
suppressPackageStartupMessages({
  library(vegan)
  library(data.table)
})

out_file  <- adonis2_result_file

factor_cols <- c("Phenotype", "Body_Site", "Project_ID", "Age",
                 "Continent", "Sex","X16sV")
meta[factor_cols] <- lapply(meta[factor_cols], as.factor)
common_ids <- intersect(rownames(meta), rownames(dist_mat))
cat("Common samples:", length(common_ids), "\n")

cat("Sub choose data...\n")
meta <- meta[common_ids, ]
dist_obj <- as.matrix(dist_mat)
rownames(dist_obj) <- colnames(dist_obj) <- rownames(dist_mat)
dist_obj <- dist_obj[common_ids, common_ids]

rm(dist_mat); gc()

cat("Converting to dist object...\n")
dist_obj <- as.dist(dist_obj)

cat("Running adonis2...\n")

t0 <- Sys.time()

res <- adonis2(
  dist_obj ~ Phenotype + Body_Site + Project_ID +
    Age + Continent + Sex+X16sV,
  data = meta,
  permutations = 99,
  by="margin"
)

t1 <- Sys.time()
cat("Finished in:", difftime(t1, t0, units = "mins"), "minutes\n")

res_df <- as.data.frame(res)
res_df$Term <- rownames(res_df)

fwrite(
  res_df,
  file = out_file
)

cat("Results written to:", out_file, "\n")


###############################################################################
# Figure 2D plotting code for the PERMANOVA result
###############################################################################

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(data.table)
  library(grid)
})

plot_figure2D_permanova <- function(
    in_file = out_file,
    out_pdf = file.path(out_dir, "figure2D_permanova_barplot.pdf"),
    width = 3.1,
    height = 2.5
) {
  if (!file.exists(in_file)) {
    stop(paste0("Cannot find PERMANOVA result file: ", in_file))
  }

  res_df <- fread(in_file) |> as.data.frame()

  if (!"Term" %in% colnames(res_df)) {
    res_df$Term <- rownames(res_df)
  }

  p_col <- intersect(c("Pr(>F)", "Pr..F.", "p.value", "pval", "P"), colnames(res_df))[1]
  if (is.na(p_col)) {
    res_df$p_value_for_plot <- NA_real_
  } else {
    res_df$p_value_for_plot <- as.numeric(res_df[[p_col]])
  }

  if (!"R2" %in% colnames(res_df)) {
    stop("The PERMANOVA result file must contain an R2 column.")
  }

  term_label_map <- c(
    "Project_ID" = "Project",
    "Body_Site" = "Site",
    "Phenotype" = "Phenotype",
    "Age" = "Age",
    "Continent" = "Continent",
    "Sex" = "Sex"
  )

  term_order <- c("Project", "Site", "Phenotype", "Age", "Continent", "Sex")

  plot_df <- res_df |>
    filter(Term %in% names(term_label_map)) |>
    mutate(
      Term_label = unname(term_label_map[Term]),
      R2_percent = as.numeric(R2) * 100,
      sig_label = case_when(
        is.na(p_value_for_plot) ~ "",
        p_value_for_plot < 0.001 ~ "***",
        p_value_for_plot < 0.01 ~ "**",
        p_value_for_plot < 0.05 ~ "*",
        TRUE ~ ""
      ),
      Term_label = factor(Term_label, levels = rev(term_order))
    ) |>
    arrange(Term_label)

  if (nrow(plot_df) == 0) {
    stop("No matching PERMANOVA terms were found for Figure 2D.")
  }

  x_max <- max(plot_df$R2_percent, na.rm = TRUE) * 1.16
  if (!is.finite(x_max) || x_max <= 0) {
    x_max <- 1
  }

  p <- ggplot(plot_df, aes(x = R2_percent, y = Term_label)) +
    geom_col(width = 0.72, fill = "#6E99B8", color = NA) +
    geom_text(
      aes(label = sprintf("%.2f", R2_percent)),
      hjust = -0.08,
      size = 3.4
    ) +
    geom_text(
      aes(x = 0, label = sig_label),
      hjust = 1.15,
      size = 3.7
    ) +
    coord_cartesian(xlim = c(0, x_max), clip = "off") +
    labs(
      x = expression(Explained~Variance~(R^2~"%")),
      y = NULL
    ) +
    theme_classic(base_size = 10) +
    theme(
      axis.text.y = element_text(size = 10),
      axis.text.x = element_text(size = 9),
      axis.title.x = element_text(size = 10),
      axis.line.y = element_line(linewidth = 0.3),
      axis.line.x = element_line(linewidth = 0.3),
      axis.ticks.y = element_blank(),
      panel.grid.major.x = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      plot.margin = margin(5.5, 22, 5.5, 14)
    )

  ggsave(out_pdf, p, width = width, height = height, useDingbats = FALSE)
  return(p)
}

if (exists("out_file") && file.exists(out_file)) {
  plot_figure2D_permanova(
    in_file = out_file,
    out_pdf = file.path(out_dir, "figure2D_permanova_barplot.pdf")
  )
}
