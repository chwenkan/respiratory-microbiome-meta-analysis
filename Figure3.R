
###############################################################################
# Global setup
###############################################################################


suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(scales)
  library(readr)
  library(data.table)
  library(phyloseq)
  library(microbiome)
  library(vegan)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(patchwork)
})

set.seed(1234)

project_root <- Sys.getenv("FIG3_PROJECT_ROOT", unset = ".")

path_from_root <- function(...) {
  file.path(project_root, ...)
}

paths <- list(
  output_dir = path_from_root("figures", "draft"),
  permanova_results = path_from_root("data", "processed", "main_effect_permanova_results.csv"),
  phyloseq_main = path_from_root("data", "raw", "ps.16s_0105_new7.rds"),
  phyloseq_matched = path_from_root("data", "raw", "ps.16s_1112_new6.rds"),
  region_table = path_from_root("data", "raw", "16S_rigion.csv"),
  study_table = path_from_root("data", "marker", "case_control_study_1112.txt"),
  marker_results = path_from_root("data", "marker", "5_methos_10_prelevence_disease_correct_new2")
)

if (!dir.exists(paths$output_dir)) {
  dir.create(paths$output_dir, recursive = TRUE)
}

input_paths <- paths[names(paths) != "output_dir"]
missing_input_paths <- unlist(input_paths)[!file.exists(unlist(input_paths))]

if (length(missing_input_paths) > 0) {
  stop(
    paste0(
      "Missing input file(s). Please run this script from the project root, ",
      "or set FIG3_PROJECT_ROOT to the folder containing data/ and figures/.\n\n",
      paste(missing_input_paths, collapse = "\n")
    )
  )
}

GLOBAL_BASE_SIZE <- 10
GLOBAL_AXIS_SIZE <- 8
GLOBAL_AXIS_ANGLE <- 45

panel_combo_order <- c(
  "AS-Sputum",
  "TB-Sputum",
  "COPD-Bronchus",
  "CRS-Nasal",
  "COVID-19-Throat",
  "RSV-Nasopharynx"
)

comparison_levels <- c(
  "Case-Control (within study)",
  "Case-Case (between studies)",
  "Control-Control (between studies)"
)

comparison_labels <- c(
  "Case-Control (within study)" = "Case-Control",
  "Case-Case (between studies)" = "Case-Case",
  "Control-Control (between studies)" = "Control-Control"
)

comparison_colors <- c(
  "Case-Control (within study)" = "#6C7BD0",
  "Case-Case (between studies)" = "#E8733A",
  "Control-Control (between studies)" = "#3C9E8F"
)

comparison_offsets <- c(
  "Case-Control (within study)" = -0.25,
  "Case-Case (between studies)" = 0,
  "Control-Control (between studies)" = 0.25
)

pal_panel_a <- c(
  "Project" = "#2E6EA5",
  "Case_Or_Control" = "#9CC4DD"
)

pal_consistency <- c(
  "Consistent" = "#3C9E8F",
  "Inconsistent" = "#E8973A",
  "Missing" = "#B0B7BF"
)

make_short_disease <- function(disease) {
  dplyr::case_when(
    disease %in% c("Asthma", "AS") ~ "AS",
    disease %in% c("Tuberculosis", "TB") ~ "TB",
    disease %in% c("Chronic Obstructive Pulmonary Disease", "COPD") ~ "COPD",
    disease %in% c("Chronic Rhinosinusitis", "Chronic Rhinosinusitis without Nasal Polyps", "Rhinosinusitis", "CRS") ~ "CRS",
    disease %in% c("COVID-19", "covid") ~ "COVID-19",
    disease %in% c("Respiratory Syncytial Virus Infection", "RSV") ~ "RSV",
    TRUE ~ as.character(disease)
  )
}

make_combo_label <- function(disease, body_site) {
  paste(make_short_disease(disease), body_site, sep = "-")
}

require_columns <- function(df, cols, label) {
  missing_cols <- setdiff(cols, colnames(df))
  if (length(missing_cols) > 0) {
    stop(label, " is missing required columns: ", paste(missing_cols, collapse = ", "))
  }
}

build_valid_studies <- function(cc.study) {
  valid_studies_list <- list()

  st_tb <- cc.study %>%
    filter(Case == "Tuberculosis", Sequencing_Type == "16S") %>%
    pull(study)
  valid_studies_list[["Tuberculosis"]] <- data.frame(
    study = setdiff(st_tb, c("cc.study45", "cc.study67", "cc.study11")),
    Disease = "Tuberculosis"
  )

  st_cov <- cc.study %>%
    filter(Case == "COVID-19", Sequencing_Type == "16S") %>%
    pull(study)
  valid_studies_list[["COVID-19"]] <- data.frame(
    study = setdiff(st_cov, "cc.study48"),
    Disease = "COVID-19"
  )

  st_ast <- cc.study %>%
    filter(Case == "Asthma", Sequencing_Type == "16S") %>%
    pull(study)
  valid_studies_list[["Asthma"]] <- data.frame(
    study = setdiff(st_ast, "cc.study45"),
    Disease = "Asthma"
  )

  st_copd <- cc.study %>%
    filter(Case == "Chronic Obstructive Pulmonary Disease", Sequencing_Type == "16S") %>%
    pull(study)
  valid_studies_list[["COPD"]] <- data.frame(
    study = setdiff(st_copd, c("cc.study5", "cc.study19")),
    Disease = "COPD"
  )

  st_crs <- cc.study %>%
    filter(
      Case %in% c("Chronic Rhinosinusitis", "Chronic Rhinosinusitis without Nasal Polyps"),
      Sequencing_Type == "16S"
    ) %>%
    pull(study)
  valid_studies_list[["CRS"]] <- data.frame(
    study = st_crs,
    Disease = "CRS"
  )

  st_rsv <- cc.study %>%
    filter(Case == "Respiratory Syncytial Virus Infection", Sequencing_Type == "16S") %>%
    pull(study)
  valid_studies_list[["RSV"]] <- data.frame(
    study = setdiff(st_rsv, "cc.study999"),
    Disease = "RSV"
  )

  bind_rows(valid_studies_list) %>% distinct(study, .keep_all = TRUE)
}

load_study_resources <- function(paths) {
  cc.study <- read_tsv(paths$study_table, show_col_types = FALSE)
  valid_study_df <- build_valid_studies(cc.study)
  valid_meta <- valid_study_df %>% inner_join(cc.study, by = "study")
  valid_combos <- valid_meta %>%
    group_by(Disease, Body_Site) %>%
    summarise(n_studies = n_distinct(study), .groups = "drop") %>%
    filter(n_studies >= 3) %>%
    mutate(Combo = make_combo_label(Disease, Body_Site)) %>%
    filter(Combo %in% panel_combo_order)

  list(
    cc.study = cc.study,
    valid_study_df = valid_study_df,
    valid_meta = valid_meta,
    valid_combos = valid_combos
  )
}

prepare_marker_results <- function(cc.study, valid_study_df, marker_path) {
  cc.study2 <- cc.study %>% filter(Sequencing_Type == "16S")
  marker_data <- read_rds(marker_path)

  df_marker <- merge(cc.study2, marker_data, by = "study")
  df_marker$lfc <- -1 * df_marker$lfc

  df_marker %>%
    group_by(Taxa, study) %>%
    filter(qvalue_BH == min(qvalue_BH, na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(
      lfc = as.numeric(lfc),
      qvalue_BH = as.numeric(qvalue_BH)
    ) %>%
    inner_join(valid_study_df, by = "study") %>%
    mutate(
      Disease_short = make_short_disease(Disease),
      Combo = make_combo_label(Disease, Body_Site)
    ) %>%
    filter(Combo %in% panel_combo_order)
}


###############################################################################
# Figure 3A
###############################################################################

build_panel_a <- function(paths) {
  final_adonis_df <- read.csv(paths$permanova_results, check.names = FALSE)
  require_columns(final_adonis_df, c("Analysis", "term", "R2", "Body_Site", "Disease", "FDR"), "PERMANOVA table")

  plot_data_r2 <- final_adonis_df %>%
    filter(Analysis == "Before_MMUPHin") %>%
    mutate(
      Term = ifelse(term == "Project_ID", "Project", term),
      Group = make_combo_label(Disease, Body_Site),
      R2_Percent = R2 * 100
    ) %>%
    filter(Term %in% c("Project", "Case_Or_Control"), Group %in% panel_combo_order) %>%
    mutate(
      Group = factor(Group, levels = panel_combo_order),
      Term = factor(Term, levels = c("Project", "Case_Or_Control")),
      sig_label = case_when(
        FDR < 0.001 ~ "***",
        FDR < 0.01 ~ "**",
        FDR < 0.05 ~ "*",
        TRUE ~ ""
      )
    )

  if (nrow(plot_data_r2) == 0) {
    stop("No rows remain for panel A after filtering.")
  }

  ggplot(plot_data_r2, aes(x = Group, y = R2_Percent, fill = Term)) +
    geom_col(
      position = position_dodge(width = 0.75),
      width = 0.65,
      color = "black",
      linewidth = 0.25
    ) +
    geom_text(
      aes(label = sig_label),
      position = position_dodge(width = 0.75),
      vjust = -0.35,
      size = 3.6,
      fontface = "bold"
    ) +
    scale_fill_manual(
      values = pal_panel_a,
      breaks = c("Case_Or_Control", "Project"),
      labels = c("Case Or Control", "Project")
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    coord_cartesian(ylim = c(0, max(plot_data_r2$R2_Percent, na.rm = TRUE) * 1.18)) +
    labs(x = NULL, y = expression(R^2 ~ "(%)"), fill = NULL) +
    theme_bw(base_size = GLOBAL_BASE_SIZE) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1, size = GLOBAL_AXIS_SIZE),
      axis.text.y = element_text(size = GLOBAL_AXIS_SIZE),
      axis.title.y = element_text(size = GLOBAL_BASE_SIZE),
      legend.position = "bottom",
      legend.text = element_text(size = GLOBAL_AXIS_SIZE),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(4, 4, 4, 4)
    )
}


###############################################################################
# Figure 3B and Figure 3C
###############################################################################

calc_top_jaccard <- function(df1, df2, top_n = 5) {
  taxa1 <- df1 %>% arrange(desc(mean_abundance)) %>% slice_head(n = top_n) %>% pull(Taxa) %>% unique()
  taxa2 <- df2 %>% arrange(desc(mean_abundance)) %>% slice_head(n = top_n) %>% pull(Taxa) %>% unique()
  union_n <- length(union(taxa1, taxa2))
  if (union_n == 0) return(NA_real_)
  length(intersect(taxa1, taxa2)) / union_n
}

calc_all_spearman <- function(df1, df2) {
  merged <- full_join(
    df1 %>% dplyr::select(Taxa, mean_abundance),
    df2 %>% dplyr::select(Taxa, mean_abundance),
    by = "Taxa",
    suffix = c(".x", ".y")
  )

  merged$mean_abundance.x[is.na(merged$mean_abundance.x)] <- 0
  merged$mean_abundance.y[is.na(merged$mean_abundance.y)] <- 0

  merged_filtered <- merged %>% filter(!(mean_abundance.x == 0 & mean_abundance.y == 0))
  if (nrow(merged_filtered) < 5) return(NA_real_)
  if (sd(merged_filtered$mean_abundance.x) == 0 || sd(merged_filtered$mean_abundance.y) == 0) return(NA_real_)

  cor(merged_filtered$mean_abundance.x, merged_filtered$mean_abundance.y, method = "spearman")
}

get_star_label <- function(p) {
  case_when(
    is.na(p) ~ NA_character_,
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    TRUE ~ NA_character_
  )
}

build_pairwise_values <- function(abund_df, combo_df) {
  res_list <- list()

  for (k in seq_len(nrow(combo_df))) {
    t_dis <- combo_df$Disease[k]
    t_sit <- combo_df$Body_Site[k]

    df_curr <- abund_df %>% filter(Disease == t_dis, Body_Site == t_sit)
    studies <- sort(unique(df_curr$study))
    if (length(studies) < 1) next

    combo_label <- make_combo_label(t_dis, t_sit)

    for (s in studies) {
      df_case <- df_curr %>% filter(study == s, Group == "Case")
      df_ctrl <- df_curr %>% filter(study == s, Group == "Control")
      res_list[[length(res_list) + 1]] <- data.frame(
        Disease = t_dis,
        Body_Site = t_sit,
        Combo = combo_label,
        study_1 = s,
        study_2 = s,
        Comparison = "Case-Control (within study)",
        Jaccard = calc_top_jaccard(df_case, df_ctrl, top_n = 5),
        Spearman = calc_all_spearman(df_case, df_ctrl)
      )
    }

    if (length(studies) >= 2) {
      for (pair in combn(studies, 2, simplify = FALSE)) {
        s1 <- pair[1]
        s2 <- pair[2]
        df_case_1 <- df_curr %>% filter(study == s1, Group == "Case")
        df_case_2 <- df_curr %>% filter(study == s2, Group == "Case")
        df_ctrl_1 <- df_curr %>% filter(study == s1, Group == "Control")
        df_ctrl_2 <- df_curr %>% filter(study == s2, Group == "Control")

        res_list[[length(res_list) + 1]] <- data.frame(
          Disease = t_dis,
          Body_Site = t_sit,
          Combo = combo_label,
          study_1 = s1,
          study_2 = s2,
          Comparison = "Case-Case (between studies)",
          Jaccard = calc_top_jaccard(df_case_1, df_case_2, top_n = 5),
          Spearman = calc_all_spearman(df_case_1, df_case_2)
        )

        res_list[[length(res_list) + 1]] <- data.frame(
          Disease = t_dis,
          Body_Site = t_sit,
          Combo = combo_label,
          study_1 = s1,
          study_2 = s2,
          Comparison = "Control-Control (between studies)",
          Jaccard = calc_top_jaccard(df_ctrl_1, df_ctrl_2, top_n = 5),
          Spearman = calc_all_spearman(df_ctrl_1, df_ctrl_2)
        )
      }
    }
  }

  bind_rows(res_list)
}

build_sig_annotations_ttest <- function(value_col, raw_df, summary_df, y_upper = 1, step_increase = 0.07, text_increase = 0.015) {
  combos <- unique(as.character(raw_df$Combo))
  res_list <- list()

  for (cmb in combos) {
    df_sub <- raw_df %>%
      filter(as.character(Combo) == cmb, !is.na(.data[[value_col]])) %>%
      mutate(Comparison = factor(as.character(Comparison), levels = comparison_levels))

    if (nrow(df_sub) == 0) next

    present_groups <- df_sub %>%
      filter(!is.na(Comparison)) %>%
      count(Comparison) %>%
      filter(n >= 2) %>%
      pull(Comparison) %>%
      as.character()

    if (length(present_groups) < 2) next

    for (pair in combn(present_groups, 2, simplify = FALSE)) {
      g1 <- pair[1]
      g2 <- pair[2]
      x1 <- df_sub %>% filter(as.character(Comparison) == g1) %>% pull(.data[[value_col]])
      x2 <- df_sub %>% filter(as.character(Comparison) == g2) %>% pull(.data[[value_col]])
      x1 <- x1[!is.na(x1)]
      x2 <- x2[!is.na(x2)]

      if (length(x1) < 2 || length(x2) < 2) next
      if (sd(x1) == 0 && sd(x2) == 0) next

      pval <- tryCatch(t.test(x1, x2, var.equal = FALSE)$p.value, error = function(e) NA_real_)
      res_list[[length(res_list) + 1]] <- data.frame(Combo = cmb, group1 = g1, group2 = g2, p = pval)
    }
  }

  stat_df <- bind_rows(res_list)
  if (nrow(stat_df) == 0) return(data.frame())

  stat_df <- stat_df %>% mutate(label = get_star_label(p)) %>% filter(!is.na(label))
  if (nrow(stat_df) == 0) return(data.frame())

  y_ref <- summary_df %>%
    group_by(Combo) %>%
    summarise(y_base = suppressWarnings(max(Mean_Value + SD, na.rm = TRUE)), .groups = "drop") %>%
    mutate(
      y_base = ifelse(is.infinite(y_base) | is.na(y_base), 0.80, y_base),
      y_base = pmin(y_base, y_upper - 0.22)
    )

  combo_index_df <- data.frame(Combo = panel_combo_order, x_center = seq_along(panel_combo_order))

  stat_df %>%
    left_join(y_ref, by = "Combo") %>%
    left_join(combo_index_df, by = "Combo") %>%
    mutate(
      group1 = factor(group1, levels = comparison_levels),
      group2 = factor(group2, levels = comparison_levels)
    ) %>%
    group_by(Combo) %>%
    arrange(p, .by_group = TRUE) %>%
    mutate(
      bracket_id = row_number(),
      y = y_base + bracket_id * step_increase,
      xstart = x_center + comparison_offsets[as.character(group1)],
      xend = x_center + comparison_offsets[as.character(group2)],
      xtext = (xstart + xend) / 2,
      ytext = y + text_increase
    ) %>%
    ungroup()
}

plot_grouped_errorbar <- function(plot_df, sig_df = NULL, y_label, show_legend = TRUE) {
  p <- ggplot(plot_df, aes(x = Combo, y = Mean_Value, color = Comparison)) +
    geom_errorbar(
      aes(ymin = pmax(Mean_Value - SD, 0), ymax = pmin(Mean_Value + SD, 1)),
      width = 0.18,
      linewidth = 0.55,
      position = position_dodge(width = 0.5)
    ) +
    geom_point(size = 2.6, position = position_dodge(width = 0.5)) +
    scale_color_manual(values = comparison_colors, breaks = comparison_levels, labels = comparison_labels, drop = FALSE) +
    coord_cartesian(ylim = c(0, 1), clip = "off") +
    labs(x = NULL, y = y_label, color = NULL) +
    theme_bw(base_size = GLOBAL_BASE_SIZE) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1, size = GLOBAL_AXIS_SIZE),
      axis.text.y = element_text(size = GLOBAL_AXIS_SIZE),
      axis.title.y = element_text(size = GLOBAL_BASE_SIZE),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = if (show_legend) "bottom" else "none",
      legend.text = element_text(size = 7),
      legend.key.width = unit(0.45, "cm"),
      plot.margin = margin(4, 4, 4, 4)
    )

  if (!is.null(sig_df) && nrow(sig_df) > 0) {
    p <- p +
      geom_segment(data = sig_df, aes(x = xstart, xend = xend, y = y, yend = y), inherit.aes = FALSE, color = "black", linewidth = 0.45) +
      geom_segment(data = sig_df, aes(x = xstart, xend = xstart, y = y - 0.012, yend = y), inherit.aes = FALSE, color = "black", linewidth = 0.45) +
      geom_segment(data = sig_df, aes(x = xend, xend = xend, y = y - 0.012, yend = y), inherit.aes = FALSE, color = "black", linewidth = 0.45) +
      geom_text(data = sig_df, aes(x = xtext, y = ytext, label = label), inherit.aes = FALSE, color = "black", size = 3.4)
  }

  p
}

build_panels_bc <- function(paths, resources) {
  ps.16s <- read_rds(paths$phyloseq_main) %>% subset_samples(!is.na(Phenotype))
  ps.rela <- microbiome::transform(ps.16s, "compositional")

  otu_df <- as.data.frame(otu_table(ps.rela))
  if (taxa_are_rows(ps.rela)) {
    otu_df <- otu_df %>% rownames_to_column("Taxa")
  } else {
    otu_df <- t(otu_df) %>% as.data.frame() %>% rownames_to_column("Taxa")
  }

  meta_df <- microbiome::meta(ps.rela) %>% mutate(SampleID = Run)
  otu_long <- otu_df %>% pivot_longer(cols = -Taxa, names_to = "SampleID", values_to = "Abundance")
  df_long_all <- otu_long %>% left_join(meta_df, by = "SampleID")

  study_abundance_list <- list()
  valid_meta <- resources$valid_meta %>% filter(make_combo_label(Disease, Body_Site) %in% panel_combo_order)

  for (i in seq_len(nrow(valid_meta))) {
    sid <- valid_meta$study[i]
    dis <- valid_meta$Disease[i]
    sit <- valid_meta$Body_Site[i]
    t_case <- valid_meta$Case[i]
    t_ctrl <- valid_meta$Control[i]
    pid <- valid_meta$Project_ID[i]

    df_sub <- df_long_all %>% filter(Project_ID == pid, Body_Site == sit)
    if (nrow(df_sub) == 0) next

    study_abund <- df_sub %>%
      filter(Phenotype %in% c(t_case, t_ctrl)) %>%
      mutate(Group = ifelse(Phenotype == t_case, "Case", "Control")) %>%
      group_by(Taxa, Group) %>%
      summarise(mean_abundance = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
      mutate(study = sid, Disease = dis, Body_Site = sit)

    study_abundance_list[[sid]] <- study_abund
  }

  all_study_abundance <- bind_rows(study_abundance_list) %>%
    mutate(Group = factor(Group, levels = c("Case", "Control"))) %>%
    inner_join(resources$valid_combos %>% dplyr::select(Disease, Body_Site), by = c("Disease", "Body_Site"))

  pairwise_values_df <- build_pairwise_values(all_study_abundance, resources$valid_combos) %>%
    filter(Combo %in% panel_combo_order) %>%
    mutate(
      Comparison = factor(Comparison, levels = comparison_levels),
      Combo = factor(Combo, levels = panel_combo_order)
    )

  combo_summary_by_comp <- pairwise_values_df %>%
    group_by(Disease, Body_Site, Combo, Comparison) %>%
    summarise(
      n_jaccard = sum(!is.na(Jaccard)),
      mean_jaccard = mean(Jaccard, na.rm = TRUE),
      sd_jaccard = sd(Jaccard, na.rm = TRUE),
      n_spearman = sum(!is.na(Spearman)),
      mean_spearman = mean(Spearman, na.rm = TRUE),
      sd_spearman = sd(Spearman, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      mean_jaccard = ifelse(is.nan(mean_jaccard), NA_real_, mean_jaccard),
      sd_jaccard = ifelse(is.nan(sd_jaccard), NA_real_, sd_jaccard),
      mean_spearman = ifelse(is.nan(mean_spearman), NA_real_, mean_spearman),
      sd_spearman = ifelse(is.nan(sd_spearman), NA_real_, sd_spearman),
      Combo = factor(as.character(Combo), levels = panel_combo_order),
      Comparison = factor(as.character(Comparison), levels = comparison_levels)
    )

  plot_df_jaccard <- combo_summary_by_comp %>%
    transmute(Disease, Body_Site, Combo, Comparison, Mean_Value = mean_jaccard, SD = sd_jaccard, N = n_jaccard)

  plot_df_spearman <- combo_summary_by_comp %>%
    transmute(Disease, Body_Site, Combo, Comparison, Mean_Value = mean_spearman, SD = sd_spearman, N = n_spearman)

  sig_anno_jaccard <- build_sig_annotations_ttest("Jaccard", pairwise_values_df, plot_df_jaccard, y_upper = 1)
  sig_anno_spearman <- build_sig_annotations_ttest("Spearman", pairwise_values_df, plot_df_spearman, y_upper = 1)

  pB <- plot_grouped_errorbar(plot_df_jaccard, sig_anno_jaccard, "Mean Jaccard similarity (Top 5 taxa)", show_legend = TRUE)
  pC <- plot_grouped_errorbar(plot_df_spearman, sig_anno_spearman, "Mean Spearman correlation", show_legend = FALSE)

  write_tsv(pairwise_values_df, file.path(paths$output_dir, "Figure3_BC_pairwise_values.tsv"))
  write_tsv(combo_summary_by_comp, file.path(paths$output_dir, "Figure3_BC_summary.tsv"))

  list(B = pB, C = pC)
}


###############################################################################
# Figure 3D
###############################################################################

build_panel_d <- function(marker_df, paths) {
  df_all <- marker_df %>%
    mutate(
      Disease_Body_Site = paste(Disease_short, Body_Site, sep = " | "),
      Study_ID = paste(Disease_short, Body_Site, study, sep = " | ")
    ) %>%
    group_by(Disease, Body_Site, Combo) %>%
    filter(n_distinct(study) >= 3) %>%
    ungroup() %>%
    filter(Combo %in% panel_combo_order)

  df_sig_all <- df_all %>% filter(qvalue_BH < 0.1)

  taxa_freq <- df_sig_all %>%
    distinct(Taxa, Study_ID) %>%
    count(Taxa, name = "freq") %>%
    arrange(desc(freq))

  if (nrow(taxa_freq) == 0) {
    stop("No significant taxa are available for panel D.")
  }

  top_taxa <- taxa_freq %>% slice_head(n = 50) %>% pull(Taxa)

  lfc_mat <- df_all %>%
    filter(Taxa %in% top_taxa) %>%
    dplyr::select(Taxa, Study_ID, lfc) %>%
    distinct(Taxa, Study_ID, .keep_all = TRUE) %>%
    pivot_wider(names_from = Study_ID, values_from = lfc) %>%
    column_to_rownames("Taxa") %>%
    as.matrix()

  sig_mat <- df_sig_all %>%
    filter(Taxa %in% top_taxa) %>%
    mutate(sig = ifelse(qvalue_BH < 0.1, 1, NA)) %>%
    dplyr::select(Taxa, Study_ID, sig) %>%
    distinct(Taxa, Study_ID, .keep_all = TRUE) %>%
    pivot_wider(names_from = Study_ID, values_from = sig) %>%
    column_to_rownames("Taxa") %>%
    as.matrix()

  missing_cols <- setdiff(colnames(lfc_mat), colnames(sig_mat))
  if (length(missing_cols) > 0) {
    add_mat <- matrix(NA, nrow = nrow(sig_mat), ncol = length(missing_cols))
    rownames(add_mat) <- rownames(sig_mat)
    colnames(add_mat) <- missing_cols
    sig_mat <- cbind(sig_mat, add_mat)
  }
  sig_mat <- sig_mat[, colnames(lfc_mat), drop = FALSE]

  missing_rows <- setdiff(rownames(lfc_mat), rownames(sig_mat))
  if (length(missing_rows) > 0) {
    add_mat <- matrix(NA, nrow = length(missing_rows), ncol = ncol(sig_mat))
    rownames(add_mat) <- missing_rows
    colnames(add_mat) <- colnames(sig_mat)
    sig_mat <- rbind(sig_mat, add_mat)
  }
  sig_mat <- sig_mat[rownames(lfc_mat), , drop = FALSE]

  study_anno <- tibble(Study_ID = colnames(lfc_mat)) %>%
    separate(Study_ID, into = c("Disease", "Body_Site", "Study"), sep = " \\| ", remove = FALSE) %>%
    mutate(
      Combo = paste(Disease, Body_Site, sep = "-"),
      Combo = factor(Combo, levels = panel_combo_order)
    )

  study_order <- study_anno %>% arrange(Combo, Study) %>% pull(Study_ID)
  lfc_mat <- lfc_mat[, study_order, drop = FALSE]
  sig_mat <- sig_mat[, study_order, drop = FALSE]
  study_anno <- study_anno %>% arrange(Combo, Study)

  taxa_order <- taxa_freq %>% filter(Taxa %in% rownames(lfc_mat)) %>% arrange(desc(freq)) %>% pull(Taxa)
  lfc_mat <- lfc_mat[taxa_order, , drop = FALSE]
  sig_mat <- sig_mat[taxa_order, , drop = FALSE]

  lfc_max <- max(abs(lfc_mat), na.rm = TRUE)
  if (!is.finite(lfc_max) || lfc_max == 0) lfc_max <- 1

  col_fun <- colorRamp2(c(-lfc_max, 0, lfc_max), c("#0E5080", "white", "#B2182B"))
  column_split <- study_anno$Combo
  column_labels <- study_anno$Study

  ht <- Heatmap(
    lfc_mat,
    name = "Log fold change",
    col = col_fun,
    na_col = "white",
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_names_side = "left",
    column_names_side = "bottom",
    show_row_names = TRUE,
    show_column_names = TRUE,
    row_names_gp = gpar(fontsize = 5.5, fontface = "italic"),
    column_names_gp = gpar(fontsize = 5.5),
    column_names_rot = 45,
    column_labels = column_labels,
    column_split = column_split,
    column_title_gp = gpar(fontsize = 7, fontface = "bold"),
    column_gap = unit(1.4, "mm"),
    border = "black",
    rect_gp = gpar(col = "grey92", lwd = 0.35),
    heatmap_legend_param = list(
      direction = "horizontal",
      title_position = "topcenter",
      border = "black",
      legend_width = unit(3.0, "cm")
    ),
    cell_fun = function(j, i, x, y, w, h, fill) {
      if (is.na(lfc_mat[i, j])) {
        grid.segments(x0 = x - 0.33 * w, y0 = y - 0.33 * h, x1 = x + 0.33 * w, y1 = y + 0.33 * h, gp = gpar(col = "grey60", lwd = 0.55))
        grid.segments(x0 = x - 0.33 * w, y0 = y + 0.33 * h, x1 = x + 0.33 * w, y1 = y - 0.33 * h, gp = gpar(col = "grey60", lwd = 0.55))
      }
      if (!is.na(sig_mat[i, j]) && sig_mat[i, j] == 1) {
        grid.circle(x = x, y = y, r = unit(0.23, "mm"), gp = gpar(fill = "black", col = NA))
      }
    }
  )

  ht_grob <- grid.grabExpr(draw(ht, heatmap_legend_side = "bottom", newpage = TRUE))
  wrap_elements(full = ht_grob)
}


###############################################################################
# Figure 3E
###############################################################################

build_panel_e <- function(marker_df) {
  df_filtered <- marker_df %>%
    group_by(Disease, Body_Site, Combo) %>%
    mutate(study_count = as.integer(n_distinct(study))) %>%
    ungroup() %>%
    filter(study_count >= 3, Combo %in% panel_combo_order)

  df_state <- df_filtered %>%
    mutate(State = case_when(
      qvalue_BH < 0.05 & lfc > 0 ~ "SU",
      qvalue_BH < 0.05 & lfc < 0 ~ "SD",
      qvalue_BH >= 0.05 & lfc > 0 ~ "NU",
      qvalue_BH >= 0.05 & lfc < 0 ~ "ND",
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(State))

  df_all_wide <- df_state %>%
    group_by(Taxa, Disease, Body_Site, Combo) %>%
    summarise(
      SU = any(State == "SU"),
      SD = any(State == "SD"),
      NU = any(State == "NU"),
      ND = any(State == "ND"),
      obs_count = n_distinct(study),
      total_studies = study_count[1],
      .groups = "drop"
    ) %>%
    filter(SU | SD | NU | ND) %>%
    mutate(
      Missing = obs_count < total_studies,
      Category = case_when(
        (SU | NU) & (SD | ND) ~ "Inconsistent",
        Missing ~ "Missing",
        TRUE ~ "Consistent"
      ),
      Category = factor(Category, levels = names(pal_consistency)),
      Combo = factor(Combo, levels = panel_combo_order)
    )

  df_bar <- df_all_wide %>%
    count(Combo, Category) %>%
    group_by(Combo) %>%
    mutate(Proportion = n / sum(n)) %>%
    ungroup()

  ggplot(df_bar, aes(x = Combo, y = Proportion, fill = Category)) +
    geom_col(position = "fill", width = 0.72, color = "white", linewidth = 0.25) +
    scale_fill_manual(values = pal_consistency, drop = FALSE) +
    scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Proportion (%)", fill = NULL) +
    theme_bw(base_size = GLOBAL_BASE_SIZE) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1, size = GLOBAL_AXIS_SIZE),
      axis.text.y = element_text(size = GLOBAL_AXIS_SIZE),
      axis.title.y = element_text(size = GLOBAL_BASE_SIZE),
      legend.position = "bottom",
      legend.text = element_text(size = 7),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(4, 4, 4, 4)
    )
}


###############################################################################
# Figure 3F
###############################################################################

build_panel_f <- function(paths) {
  ps.meta <- read_rds(paths$phyloseq_matched) %>% subset_samples(!is.na(Phenotype))
  sam <- as(sample_data(ps.meta), "data.frame")
  sam$Sample_ID <- rownames(sam)

  region_df <- read.csv(paths$region_table, check.names = FALSE)
  sam <- left_join(sam, region_df[, c("BioSample", "X16sV")], by = c("BioSample" = "BioSample"))

  sam <- sam %>%
    mutate(
      Age_Group = case_when(
        Age_Group %in% c("0-3") ~ "0-3",
        Age_Group %in% c("3-18") ~ "3-18",
        Age_Group %in% c("18-35", "35-45", "45-60") ~ "18-60",
        Age_Group %in% c("65-75", "75+") ~ "60+",
        TRUE ~ as.character(Age_Group)
      ),
      Age_Group = factor(Age_Group, levels = c("0-3", "3-18", "18-60", "60+"))
    )

  covariates_to_control <- c("Phenotype", "Body_Site", "Sex", "X16sV", "Country", "Age_Group")

  sam_clean <- sam %>%
    drop_na(all_of(covariates_to_control), Project_ID) %>%
    unite("Strata", all_of(covariates_to_control), remove = FALSE, sep = "_")

  valid_combinations <- sam_clean %>%
    group_by(Strata, Project_ID) %>%
    summarise(Sample_Count = n(), .groups = "drop") %>%
    filter(Sample_Count >= 10)

  valid_strata <- valid_combinations %>%
    group_by(Strata) %>%
    summarise(Project_Count = n_distinct(Project_ID), .groups = "drop") %>%
    filter(Project_Count >= 2) %>%
    pull(Strata)

  sam_matched <- sam_clean %>%
    inner_join(
      valid_combinations %>% filter(Strata %in% valid_strata) %>% dplyr::select(Strata, Project_ID),
      by = c("Strata", "Project_ID")
    ) %>%
    group_by(Strata, Project_ID) %>%
    slice_sample(n = 10) %>%
    ungroup() %>%
    droplevels()

  adonis_results_list <- list()
  strata_to_test <- unique(sam_matched$Strata)

  for (current_strata in strata_to_test) {
    sub_meta <- sam_matched %>% filter(Strata == current_strata)
    n_projects <- n_distinct(sub_meta$Project_ID)
    n_samples <- nrow(sub_meta)

    if (n_projects < 2 || n_samples < 6) next

    ps_sub <- prune_samples(unique(sub_meta$Sample_ID), ps.meta)
    ps_sub <- filter_taxa(ps_sub, function(x) sum(x) > 0, TRUE)

    actual_samples <- sample_names(ps_sub)
    sub_meta_aligned <- sub_meta %>%
      filter(Sample_ID %in% actual_samples) %>%
      distinct(Sample_ID, .keep_all = TRUE) %>%
      as.data.frame()

    rownames(sub_meta_aligned) <- sub_meta_aligned$Sample_ID
    sub_meta_aligned <- sub_meta_aligned[actual_samples, ]

    n_projects_aligned <- n_distinct(sub_meta_aligned$Project_ID)
    if (n_projects_aligned < 2) next

    dist_bray <- phyloseq::distance(ps_sub, method = "bray")
    set.seed(123)
    ad_res <- adonis2(dist_bray ~ Project_ID, data = sub_meta_aligned, permutations = 999)

    adonis_results_list[[current_strata]] <- data.frame(
      Strata = current_strata,
      Sample_Size = n_samples,
      Project_Count = n_projects,
      Projects_Included = paste(unique(sub_meta$Project_ID), collapse = ", "),
      Adonis_R2 = ad_res$R2[1],
      P_value = ad_res$`Pr(>F)`[1]
    )
  }

  final_adonis_summary <- bind_rows(adonis_results_list)
  if (nrow(final_adonis_summary) == 0) {
    stop("No matched subgroups are available for panel F.")
  }

  final_adonis_summary <- final_adonis_summary %>%
    mutate(P_adj_BH = p.adjust(P_value, method = "BH")) %>%
    arrange(P_value)

  strata_key <- sam_matched %>%
    distinct(Strata, Phenotype, Body_Site, Sex, X16sV, Country, Age_Group) %>%
    mutate(across(c(Phenotype, Body_Site, Sex, X16sV, Country, Age_Group), as.character))

  plot_data <- final_adonis_summary %>%
    arrange(desc(Adonis_R2), P_value) %>%
    mutate(
      Group_ID = paste0("G", row_number()),
      R2_Percent = Adonis_R2 * 100,
      Significance = case_when(
        P_adj_BH < 0.01 ~ "p.adj < 0.01",
        P_adj_BH < 0.05 ~ "p.adj < 0.05",
        TRUE ~ "Not significant"
      ),
      Significance = factor(Significance, levels = c("p.adj < 0.01", "p.adj < 0.05", "Not significant")),
      Project_Label = as.character(Project_Count)
    ) %>%
    left_join(strata_key, by = "Strata")

  plot_data$Group_ID <- factor(plot_data$Group_ID, levels = plot_data$Group_ID)

  group_caption_table <- plot_data %>%
    transmute(
      Group_ID = as.character(Group_ID),
      Disease_status = Phenotype,
      Site = Body_Site,
      Sex = Sex,
      Sequencing_region = X16sV,
      Country = Country,
      Age_category = Age_Group,
      R2 = round(Adonis_R2, 4),
      R2_Percent = round(R2_Percent, 2),
      P_value = signif(P_value, 4),
      P_adj_BH = signif(P_adj_BH, 4),
      Project_Count = Project_Count,
      Projects_Included = Projects_Included
    )

  write_csv(group_caption_table, file.path(paths$output_dir, "Figure3F_matched_subgroup_mapping.csv"))

  y_upper <- max(plot_data$R2_Percent, na.rm = TRUE) * 1.2
  if (!is.finite(y_upper) || y_upper <= 0) y_upper <- 10

  ggplot(plot_data, aes(x = Group_ID, y = R2_Percent)) +
    geom_segment(aes(x = Group_ID, xend = Group_ID, y = 0, yend = R2_Percent), color = "gray75", linewidth = 0.65) +
    geom_point(aes(fill = Significance), shape = 21, size = 3.2, stroke = 0.55, color = "black", alpha = 1) +
    geom_text(aes(label = Project_Label), vjust = -0.8, size = 2.4) +
    scale_fill_manual(
      values = c("p.adj < 0.01" = "#D73027", "p.adj < 0.05" = "#FC8D59", "Not significant" = "#91BFDB"),
      drop = FALSE
    ) +
    scale_y_continuous(limits = c(0, y_upper), labels = number_format(accuracy = 1), expand = expansion(mult = c(0, 0.04))) +
    labs(
      x = "Matched subgroups (controlled for disease status, site, sex, sequencing region, country and age category)",
      y = expression(R^2 ~ "(%)"),
      fill = "Significance"
    ) +
    theme_classic(base_size = GLOBAL_BASE_SIZE) +
    theme(
      axis.text.x = element_text(size = 7.5, color = "black"),
      axis.text.y = element_text(size = GLOBAL_AXIS_SIZE, color = "black"),
      axis.title.x = element_text(size = 8.5, margin = margin(t = 8)),
      axis.title.y = element_text(size = GLOBAL_BASE_SIZE),
      legend.position = c(0.88, 0.78),
      legend.background = element_rect(fill = alpha("white", 0.85), color = "grey70", linewidth = 0.25),
      legend.title = element_text(size = 7.5),
      legend.text = element_text(size = 7),
      panel.grid.major.y = element_line(color = "gray92", linetype = "dashed"),
      panel.grid.minor.y = element_line(color = "gray96", linewidth = 0.2, linetype = "dotted"),
      axis.line = element_blank(),
      axis.ticks = element_line(color = "grey80", linewidth = 0.35),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.55),
      plot.margin = margin(4, 4, 4, 4)
    ) +
    guides(fill = guide_legend(override.aes = list(size = 3.2)))
}


###############################################################################
# Build and save combined Figure 3
###############################################################################

message("Loading shared resources")
resources <- load_study_resources(paths)
marker_df <- prepare_marker_results(resources$cc.study, resources$valid_study_df, paths$marker_results)

message("Building panel A")
pA <- build_panel_a(paths)

message("Building panels B and C")
panels_bc <- build_panels_bc(paths, resources)
pB <- panels_bc$B
pC <- panels_bc$C

message("Building panel D")
pD <- build_panel_d(marker_df, paths)

message("Building panel E")
pE <- build_panel_e(marker_df)

message("Building panel F")
pF <- build_panel_f(paths)

figure3_design <- "
AABB
CCDD
EEDD
FFFF
"

figure3 <- pA + pB + pC + pD + pE + pF +
  plot_layout(design = figure3_design, widths = c(1, 1, 1, 1), heights = c(1.02, 1.0, 0.86, 1.05)) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(face = "bold", size = 15),
    plot.tag.position = c(0, 1)
  )

print(figure3)

ggsave(
  filename = file.path(paths$output_dir, "Figure3_combined.pdf"),
  plot = figure3,
  width = 8.2,
  height = 10.8,
  units = "in"
)

ggsave(
  filename = file.path(paths$output_dir, "Figure3_combined.png"),
  plot = figure3,
  width = 8.2,
  height = 10.8,
  units = "in",
  dpi = 600
)

message("Saved Figure 3 to: ", file.path(paths$output_dir, "Figure3_combined.pdf"))
