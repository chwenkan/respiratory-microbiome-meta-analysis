if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  tidyverse, microbiome, phyloseq,
  randomForest, pROC,
  readr, tibble, purrr, data.table, ggplot2,
  RobustRankAggreg,
  scales
)

#ps: Meta_Prob_Square/Prob_Square is WeDiCS
# Meta_Mean_LFC/Mean_LFC is Mean ES

######### marker select of WeDiCS, Mean ES, RRA #########
##randomforest of all methods
data_marker <- read_rds("5_methos_10_prelevence_disease_correct_new2")
cc.study <- read_tsv("case_control_study_1112.txt")
ps.16s <- read_rds("ps.16s_0105_new7.rds") |>
  subset_samples(!is.na(Phenotype))
cc.study2 <- cc.study[cc.study$Sequencing_Type == "16S", ]
df_indiv <- merge(cc.study2, data_marker, by = "study")
df_indiv$lfc <- -1 * df_indiv$lfc
df_unique <- df_indiv %>%
  arrange(qvalue_BH) %>%
  distinct(Taxa, study, .keep_all = TRUE)
prepare_clr <- function(counts, pseudocount = 0.5) {
  counts <- as.matrix(counts)
  storage.mode(counts) <- "double"
  counts <- counts + pseudocount
  gm <- exp(rowMeans(log(counts)))
  log(counts / gm)
}
prepare_rel <- function(counts) {
  counts <- as.matrix(counts)
  row_sums <- rowSums(counts)
  counts[row_sums == 0, ] <- 0
  counts[row_sums > 0, ] <- counts[row_sums > 0, ] / row_sums[row_sums > 0]
  counts
}
get_ps_data <- function(studies_vec) {
  data_list <- lapply(studies_vec, function(sid) {
    idx <- which(cc.study$study == sid)[1]
    if (is.na(idx)) return(NULL)
    runs <- microbiome::meta(ps.16s) %>%
      filter(
        Body_Site == cc.study$Body_Site[idx],
        Project_ID == cc.study$Project_ID[idx],
        Phenotype %in% c(cc.study$Case[idx], cc.study$Control[idx])
      ) %>%
      pull(Run)
    if (length(runs) == 0) return(NULL)
    ps_sub <- prune_samples(intersect(runs, sample_names(ps.16s)), ps.16s)
    otu <- t(otu_table(ps_sub))
    meta <- as.data.frame(sample_data(ps_sub))
    df <- as.data.frame(otu)
    df$Run_ID <- rownames(otu)
    df$Y_label <- ifelse(meta$Case_Or_Control == "case", 1, 0)
    df$Study_ID <- sid
    df
  })
  data_list <- Filter(Negate(is.null), data_list)
  if (length(data_list) == 0) return(NULL)
  combined_df <- dplyr::bind_rows(data_list)
  combined_df[is.na(combined_df)] <- 0
  rownames(combined_df) <- combined_df$Run_ID
  y <- combined_df$Y_label
  study_id <- combined_df$Study_ID
  otu <- combined_df %>%
    dplyr::select(-Run_ID, -Y_label, -Study_ID) %>%
    as.matrix()
  meta <- data.frame(Y = y, Study_ID = study_id)
  rownames(meta) <- rownames(otu)
  list(otu = otu, meta = meta)
}

get_rra_markers <- function(df_train) {
  if (nrow(df_train) == 0) return(character(0))
  df_up <- df_train %>% filter(lfc > 0)
  df_down <- df_train %>% filter(lfc < 0)
  glist_up <- split(df_up, df_up$study) %>%
    lapply(function(x) x$Taxa[order(x$qvalue_BH)])
  glist_down <- split(df_down, df_down$study) %>%
    lapply(function(x) x$Taxa[order(x$qvalue_BH)])
  markers <- character(0)
  glist_up <- glist_up[lengths(glist_up) > 0]
  if (length(glist_up) > 0) {
    rra_up <- aggregateRanks(glist = glist_up)
    markers <- c(markers, rownames(rra_up)[rra_up$Score < 0.05])
  }
  glist_down <- glist_down[lengths(glist_down) > 0]
  if (length(glist_down) > 0) {
    rra_down <- aggregateRanks(glist = glist_down)
    markers <- c(markers, rownames(rra_down)[rra_down$Score < 0.05])
  }
  unique(markers)
}
get_lfc_markers <- function(df_train, top_n = 50) {
  if (nrow(df_train) == 0) return(character(0))
  df_train %>%
    group_by(Taxa) %>%
    summarise(
      mean_lfc = mean(lfc, na.rm = TRUE),
      has_pos = any(lfc > 0, na.rm = TRUE),
      has_neg = any(lfc < 0, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(!(has_pos & has_neg)) %>%
    arrange(desc(abs(mean_lfc))) %>%
    slice_head(n = top_n) %>%
    pull(Taxa)
}

calc_weights <- function(qvalues, method, p0 = 0.1) {
  qvalues <- ifelse(is.na(qvalues), 1, qvalues)
  qvalues <- pmin(pmax(qvalues, .Machine$double.eps), 1)
  
  logq <- pmin(-log10(qvalues), 10)
  
  switch(
    method,
    "Prob_Square" = (1 - qvalues)^2,
    "LogP" = logq,
    "Original" = ifelse(qvalues <= p0, 1, pmax(0, logq / (-log10(p0)))),
    stop("Unknown weighting method: ", method)
  )
}

get_train_markers <- function(df_train, n_study, weight_method, quantile_prob = 0.95) {
  if (nrow(df_train) == 0 || n_study < 1) return(character(0))
  df_proc <- df_train %>%
    mutate(
      w_val = calc_weights(qvalue_BH, weight_method),
      d_val = ifelse(lfc > 0, 1, -1)
    )
  real_res <- df_proc %>%
    group_by(Taxa) %>%
    summarise(
      P = sum(w_val[d_val > 0], na.rm = TRUE),
      Q = sum(w_val[d_val < 0], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      W_total = P + Q,
      Score = ifelse(
        W_total > 0,
        sqrt((W_total / n_study) * (abs(P - Q) / W_total)),
        NA_real_
      )
    )
  n_sims <- 1000
  mat_p <- matrix(runif(n_sims * n_study), nrow = n_sims)
  mat_logq <- pmin(-log10(mat_p), 10)
  mat_w <- switch(
    weight_method,
    "Prob_Square" = (1 - mat_p)^2,
    "LogP" = mat_logq,
    "Original" = ifelse(mat_p <= 0.1, 1, pmax(0, mat_logq / (-log10(0.1)))),
    stop("Unknown weighting method: ", weight_method)
  )
  mat_d <- matrix(sample(c(1, -1), n_sims * n_study, replace = TRUE), nrow = n_sims)
  p_vec <- rowSums(mat_w * (mat_d == 1))
  q_vec <- rowSums(mat_w * (mat_d == -1))
  w_vec <- p_vec + q_vec
  sim_scores <- sqrt((w_vec / n_study) * (abs(p_vec - q_vec) / w_vec))
  cutoff <- quantile(sim_scores, quantile_prob, na.rm = TRUE)
  real_res %>%
    filter(!is.na(Score), Score > cutoff) %>%
    pull(Taxa)
}

run_random_forest_auc <- function(X_train, Y_train, X_test, Y_test, ntree = 300) {
  if (length(unique(Y_train)) < 2 || length(unique(Y_test)) < 2) return(NA_real_)
  tryCatch({
    y_train_f <- factor(Y_train, levels = c(0, 1))
    
    rf_model <- randomForest(
      x = X_train,
      y = y_train_f,
      ntree = ntree
    )
    preds <- predict(rf_model, X_test, type = "prob")[, "1"]
    as.numeric(pROC::auc(Y_test, preds, quiet = TRUE))
  }, error = function(e) {
    NA_real_
  })
}

disease_all <- c("Tuberculosis", "covid", "Asthma", "COPD", "Rhinosinusitis", "RSV")
feature_strategies <- c(
  "Meta_Prob_Square",
  "Meta_RRA",
  "Meta_Mean_LFC",
  "All_Taxa"
)
ml_method <- "RandomForest"
benchmark_results <- list()
set.seed(42)

for (disease_i in disease_all) {
  message("\n>> [Cross-study validation] Processing disease: ", disease_i)
  study_num <- NULL
  if (disease_i == "Tuberculosis") {
    study_num <- cc.study %>%
      filter(Case == "Tuberculosis", Sequencing_Type == "16S") %>%
      pull(study)
    study_num <- setdiff(study_num, c("cc.study45", "cc.study67", "cc.study11"))
  } else if (disease_i == "covid") {
    study_num <- cc.study %>%
      filter(Case == "COVID-19", Sequencing_Type == "16S") %>%
      pull(study)
    study_num <- setdiff(study_num, "cc.study48")
  } else if (disease_i == "Asthma") {
    study_num <- cc.study %>%
      filter(Case == "Asthma", Sequencing_Type == "16S") %>%
      pull(study)
    study_num <- setdiff(study_num, c("cc.study45"))
  } else if (disease_i == "COPD") {
    study_num <- cc.study %>%
      filter(Case == "Chronic Obstructive Pulmonary Disease", Sequencing_Type == "16S") %>%
      pull(study)
    study_num <- setdiff(study_num, c("cc.study5", "cc.study19"))
  } else if (disease_i == "Rhinosinusitis") {
    study_num <- cc.study %>%
      filter(
        (Case == "Chronic Rhinosinusitis" |
           Case == "Chronic Rhinosinusitis without Nasal Polyps") &
          Sequencing_Type == "16S"
      ) %>%
      pull(study)
  } else if (disease_i == "RSV") {
    study_num <- cc.study %>%
      filter(Case == "Respiratory Syncytial Virus Infection", Sequencing_Type == "16S") %>%
      pull(study)
  }
  if (length(study_num) == 0) next
  df_test_base <- cc.study2 %>% filter(study %in% study_num)
  for (site in unique(df_test_base$Body_Site)) {
    df_site <- df_test_base %>% filter(Body_Site == site)
    site_studies <- unique(df_site$study)
    if (length(site_studies) < 3) next
    message("  -> Site: ", site, " (Studies: ", length(site_studies), ")")
    df_global_stats <- df_unique %>% filter(study %in% site_studies)
    global_marker_map <- list(
      Meta_Prob_Square = get_train_markers(
        df_train = df_global_stats,
        n_study = length(site_studies),
        weight_method = "Prob_Square"
      ),
      Meta_RRA = get_rra_markers(df_global_stats),
      Meta_Mean_LFC = get_lfc_markers(df_global_stats, top_n = 50)
    )
    for (test_study in site_studies) {
      train_studies <- setdiff(site_studies, test_study)
      train_data <- get_ps_data(train_studies)
      test_data <- get_ps_data(test_study)
      if (is.null(train_data) || is.null(test_data)) next
      X_train_clr <- prepare_clr(train_data$otu)
      X_test_clr <- prepare_clr(test_data$otu)
      y_train <- train_data$meta$Y
      y_test <- test_data$meta$Y
      for (strategy in feature_strategies) {
        if (strategy == "All_Taxa") {
          marker_list <- colnames(X_train_clr)[colSums(abs(X_train_clr)) > 0]
        } else {
          marker_list <- global_marker_map[[strategy]]
        }
        valid_feats <- intersect(
          marker_list,
          intersect(colnames(X_train_clr), colnames(X_test_clr))
        )
        if (length(valid_feats) < 2) next
        X_train_sub <- X_train_clr[, valid_feats, drop = FALSE]
        X_test_sub <- X_test_clr[, valid_feats, drop = FALSE]
        auc_value <- run_random_forest_auc(
          X_train = X_train_sub,
          Y_train = y_train,
          X_test = X_test_sub,
          Y_test = y_test
        )
        benchmark_results[[length(benchmark_results) + 1]] <- data.frame(
          Disease = disease_i,
          Body_Site = site,
          Feature_Strategy = strategy,
          ML_Method = ml_method,
          Test_Study = test_study,
          N_Markers = length(valid_feats),
          AUC = auc_value
        )
      }
    }
  }
}

final_res <- bind_rows(benchmark_results) %>%
  drop_na(AUC)
summary_stats <- final_res %>%
  group_by(Disease, Body_Site, Feature_Strategy, ML_Method) %>%
  summarise(
    Avg_AUC = mean(AUC, na.rm = TRUE),
    Avg_Markers = mean(N_Markers, na.rm = TRUE),
    N_Test_Studies = n_distinct(Test_Study),
    .groups = "drop"
  )
out_dir <- "E:/ccstudy/outputs/AUC"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(
  final_res,
  file.path(out_dir, "figure4B_cross_study_randomforest_auc_detail_0625.csv"),
  row.names = FALSE
)

write.csv(
  summary_stats,
  file.path(out_dir, "figure4B_cross_study_randomforest_auc_summary_0625.csv"),
  row.names = FALSE
)

#########Fig4B################
custom_colors <- c("white", "#f0f7f2", "#c5e1c9", "#8ec392", "#5a9e66", "#3d7b46")
draw_figure4b_heatmap <- function(data) {
  ggplot(data, aes(x = Feature_Strategy, y = Row_Label, fill = AUC)) +
    geom_tile(color = "grey80", linewidth = 0.3) +
    geom_text(
      aes(
        label = ifelse(is.na(AUC), "", sprintf("%.2f", AUC)),
        fontface = ifelse(!is.na(AUC) & AUC > 0.7, "bold", "plain")
      ),
      size = 3.5
    ) +
    scale_fill_gradientn(
      colors = custom_colors,
      name = "Avg AUC",
      limits = c(0.5, 0.85),
      na.value = "white",
      oob = scales::squish
    ) +
    labs(
      title = "Figure 4B. RandomForest cross-study AUC",
      x = NULL,
      y = NULL
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
      axis.text.y = element_text(color = "black", face = "italic"),
      panel.grid = element_blank(),
      plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
      legend.position = "right"
    )
}

df_plot <- summary_stats %>%
  filter(ML_Method == "RandomForest") %>%
  mutate(
    Disease = ifelse(tolower(Disease) == "covid", "COVID-19", Disease),
    Row_Label = paste0(Disease, "\n(", Body_Site, ")"),
    Feature_Strategy = factor(Feature_Strategy, levels = feature_strategies)
  ) %>%
  group_by(Row_Label, Feature_Strategy) %>%
  summarise(
    AUC = mean(Avg_AUC, na.rm = TRUE),
    Avg_Markers = mean(Avg_Markers, na.rm = TRUE),
    .groups = "drop"
  )

if (nrow(df_plot) > 0) {
  row_levels <- df_plot %>%
    distinct(Row_Label) %>%
    pull(Row_Label)
  
  df_plot <- df_plot %>%
    mutate(Row_Label = factor(Row_Label, levels = rev(row_levels))) %>%
    tidyr::complete(Row_Label, Feature_Strategy)
  
  p_figure4b <- draw_figure4b_heatmap(df_plot)
  
  print(p_figure4b)
  
  ggsave(
    filename = file.path(out_dir, "figure4B_randomforest_auc_heatmap.pdf"),
    plot = p_figure4b,
    width = max(7, length(feature_strategies) * 1.4),
    height = max(4, length(row_levels) * 0.45 + 2),
    units = "in"
  )
  
  ggsave(
    filename = file.path(out_dir, "figure4B_randomforest_auc_heatmap.png"),
    plot = p_figure4b,
    width = max(7, length(feature_strategies) * 1.4),
    height = max(4, length(row_levels) * 0.45 + 2),
    units = "in",
    dpi = 300
  )
} else {
  warning("No valid RandomForest AUC results were available for Figure 4B.")
}


######Fig4A###########
####marker compare of WeDiCS, RRA and Mean ES
data <- read.table("marker_compare.csv",header=T,sep = ",",stringsAsFactors = FALSE,check.names = F)
data$ID <- paste0(data$Disease,"_",data$Body_Site)
library(ggplot2)
data$method <- factor(data$method,levels = c("Prob_Square","RRA","Mean_LFC"))
data$group2 <- factor(data$group2,levels = c("complete","part","other"))
data$ID <- factor(data$ID,levels = c("AS_Sputum","TB_Sputum","COPD_Bronchus","CRS_Nasal","COVID-19_Throat","RSV_Nasopharynx"))
data_mean <- data %>%
  group_by(method, group2) %>%
  summarise(ratio_mean = mean(Ratio, na.rm = TRUE), .groups = "drop")
data_mean$method <- factor(data_mean$method,levels = c("Prob_Square","RRA","Mean_LFC"))
data_mean$group2 <- factor(data_mean$group2,levels = c("complete","part","other"))

ggplot(data_mean, aes(x = method, y = ratio_mean, fill = group2)) +
  geom_bar(stat = "identity", width = 0.55, color = "white", linewidth = 0.5) + 
  geom_text(aes(label = round(ratio_mean, 2)), 
            position = position_stack(vjust = 0.5), 
            color = "white", size = 4, fontface = "bold") +
  scale_fill_manual(name = "Category", 
                    values = c("complete" = "#16a085", "part" = "#7f8c8d", "other"="#f39c12")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) + 
  ylab("Proportion") +
  xlab("") +
  theme_bw(base_size = 14) + 
  theme(
    panel.border = element_rect(color = "black", linewidth = 1), 
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    aspect.ratio = 1, 
    axis.text = element_text(color = "black"),
    legend.position = "right"
  )

######################
### Calculate batch effects before and after correction(MMUPHin) using Bray-Curtis distance
library(phyloseq)
library(dplyr)
library(vegan)
library(MMUPHin)
library(ggplot2)
library(stringr)
library(tibble)
library(tidyr)     
library(patchwork) 

apply_mmuphin_rel <- function(rel_mat_taxa_by_samples, meta_df) {
  batch_col <- "Project_ID"
  if (length(unique(meta_df[[batch_col]])) < 2) {
    return(rel_mat_taxa_by_samples)
  }
  tryCatch({
    control_params <- list(verbose = FALSE, maxit = 100, zero_inflation = FALSE)
    fit <- adjust_batch(
      feature_abd = rel_mat_taxa_by_samples,
      batch = batch_col,
      covariates = "Case_Or_Control",
      data = meta_df,
      control = control_params
    )
    return(fit$feature_abd_adj)   
  }, error = function(e) {
    message("MMUPHin failed: ", e$message)
    return(rel_mat_taxa_by_samples)
  })
}

get_pcoa_elements <- function(dist_obj, meta_df) {
  pcoa_res <- cmdscale(dist_obj, k = 2, eig = TRUE)
  eig_pct  <- pcoa_res$eig / sum(pcoa_res$eig[pcoa_res$eig > 0]) * 100
  
  df_pcoa <- data.frame(
    SampleID = rownames(pcoa_res$points),
    PC1 = pcoa_res$points[, 1],
    PC2 = pcoa_res$points[, 2]
  ) %>% left_join(meta_df %>% rownames_to_column("SampleID"), by = "SampleID")
  centroids <- df_pcoa %>%
    group_by(Project_ID, Case_Or_Control) %>%
    summarise(mean_PC1 = mean(PC1), mean_PC2 = mean(PC2), .groups = "drop")
  arrows <- centroids %>%
    pivot_wider(names_from = Case_Or_Control, values_from = c(mean_PC1, mean_PC2)) %>%
    filter(!is.na(mean_PC1_control) & !is.na(mean_PC1_case))
  
  return(list(df = df_pcoa, centroids = centroids, arrows = arrows, eig = eig_pct))
}

run_one_group <- function(ps, study_df, body_site, disease, nperm = 999, outdir = "PCoA_MMUPHin") {
  sub_study <- study_df %>% filter(Body_Site == body_site, Disease == disease)
  if (nrow(sub_study) == 0) return(NULL)
  run_list <- list()
  for (sid in seq_len(nrow(sub_study))) {
    runs <- microbiome::meta(ps) %>%
      filter(
        Body_Site == sub_study$Body_Site[sid],
        Project_ID == sub_study$Project_ID[sid],
        Phenotype %in% c(sub_study$Case[sid], sub_study$Control[sid])
      ) %>% pull(Run)
    if (length(runs) > 0) run_list[[sid]] <- runs
  }
  all_runs <- unique(unlist(run_list))
  if (length(all_runs) < 10) return(NULL)
  ps_sub <- prune_samples(sample_names(ps) %in% all_runs, ps)
  ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)
  if (nsamples(ps_sub) < 10) return(NULL)
  meta <- data.frame(sample_data(ps_sub), stringsAsFactors = FALSE)
  meta$Case_Or_Control <- factor(meta$Case_Or_Control, levels = c("control", "case"))
  meta$Project_ID <- factor(meta$Project_ID)
  if (length(unique(meta$Case_Or_Control)) < 2) return(NULL)
  otu_mat <- as(otu_table(ps_sub), "matrix")
  if (taxa_are_rows(ps_sub)) otu_mat <- t(otu_mat)
  otu_mat <- otu_mat[, colSums(otu_mat) > 0, drop = FALSE]
  rel_mat <- sweep(otu_mat, 1, rowSums(otu_mat), "/")
  shape_pool <- c(16, 17, 15, 3, 7, 8, 1, 2, 4, 5, 6, 9, 10, 11, 12, 13, 14, 18, 19, 20)
  dist_before <- vegdist(rel_mat, method = "bray")
  
  res_before <- NULL
  tryCatch({
    if (length(unique(meta$Project_ID)) > 1) {
      fit_bef <- adonis2(dist_before ~ Project_ID + Case_Or_Control, data = meta, permutations = nperm, by = "margin")
    } else {
      fit_bef <- adonis2(dist_before ~ Case_Or_Control, data = meta, permutations = nperm, by = "margin")
    }
    res_before <- as.data.frame(fit_bef) %>% rownames_to_column("term") %>% mutate(Analysis = "Before_MMUPHin", Body_Site = body_site, Disease = disease)
  }, error = function(e) {})
  
  pcoa_bef <- get_pcoa_elements(dist_before, meta)
  p_before <- ggplot(pcoa_bef$df, aes(x = PC1, y = PC2)) +
    geom_point(aes(color = Case_Or_Control, shape = Project_ID), size = 2, alpha = 0.4) + # 散点
    geom_segment(data = pcoa_bef$arrows, aes(x = mean_PC1_control, y = mean_PC2_control, xend = mean_PC1_case, yend = mean_PC2_case, group = Project_ID), arrow = arrow(length = unit(0.2, "cm"), type = "closed"), color = "black", size = 0.8) + # 箭头
    geom_point(data = pcoa_bef$centroids, aes(x = mean_PC1, y = mean_PC2, color = Case_Or_Control, shape = Project_ID), size = 4) + # 质心
    scale_shape_manual(values = shape_pool) + theme_bw() +
    labs(title = "Before MMUPHin", x = sprintf("PC1 (%.1f%%)", pcoa_bef$eig[1]), y = sprintf("PC2 (%.1f%%)", pcoa_bef$eig[2]))
  
 
  ## MMUPHin correct
  rel_mat_t <- t(rel_mat) 
  rel_adj_t <- apply_mmuphin_rel(rel_mat_t, meta)
  rel_adj_t[rel_adj_t < 0] <- 0 
  rel_adj <- t(rel_adj_t)
  keep_samples <- rowSums(rel_adj) > 0
  rel_adj <- rel_adj[keep_samples, , drop = FALSE]
  meta_adj <- meta[rownames(rel_adj), , drop = FALSE]
  rel_adj <- sweep(rel_adj, 1, rowSums(rel_adj), "/")
  dist_after <- vegdist(rel_adj, method = "bray")
  res_after <- NULL
  tryCatch({
    if (length(unique(meta_adj$Project_ID)) > 1) {
      fit_aft <- adonis2(dist_after ~ Project_ID + Case_Or_Control, data = meta_adj, permutations = nperm, by = "margin")
    } else {
      fit_aft <- adonis2(dist_after ~ Case_Or_Control, data = meta_adj, permutations = nperm, by = "margin")
    }
    res_after <- as.data.frame(fit_aft) %>% rownames_to_column("term") %>% mutate(Analysis = "After_MMUPHin", Body_Site = body_site, Disease = disease)
  }, error = function(e) {})
  
  pcoa_aft <- get_pcoa_elements(dist_after, meta_adj)
  
  p_after <- ggplot(pcoa_aft$df, aes(x = PC1, y = PC2)) +
    geom_point(aes(color = Case_Or_Control, shape = Project_ID), size = 2, alpha = 0.4) + 
    geom_segment(data = pcoa_aft$arrows, aes(x = mean_PC1_control, y = mean_PC2_control, xend = mean_PC1_case, yend = mean_PC2_case, group = Project_ID), arrow = arrow(length = unit(0.2, "cm"), type = "closed"), color = "black", size = 0.8) +
    geom_point(data = pcoa_aft$centroids, aes(x = mean_PC1, y = mean_PC2, color = Case_Or_Control, shape = Project_ID), size = 4) +
    scale_shape_manual(values = shape_pool) + theme_bw() +
    labs(title = "After MMUPHin", x = sprintf("PC1 (%.1f%%)", pcoa_aft$eig[1]), y = sprintf("PC2 (%.1f%%)", pcoa_aft$eig[2]))
  
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  safe_name <- paste(body_site, disease, sep = "_") %>% str_replace_all("[^A-Za-z0-9_\\-]", "_")
  
  combined_plot <- p_before + p_after + 
    plot_layout(guides = 'collect') + 
    plot_annotation(title = paste0("PCoA: ", body_site, " | ", disease), theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16)))
  
  ggsave(filename = file.path(outdir, paste0(safe_name, "_PCoA.pdf")), plot = combined_plot, width = 12, height = 5.5)
  ggsave(filename = file.path(outdir, paste0(safe_name, "_PCoA.png")), plot = combined_plot, width = 12, height = 5.5, dpi = 300)
  
  return(list(
    stats = bind_rows(res_before, res_after),
    pcoa_before_data = pcoa_bef,
    pcoa_after_data = pcoa_aft
  ))
}

groups <- cc.study_use %>% distinct(Body_Site, Disease) %>% filter(!is.na(Body_Site), !is.na(Disease))
result_list <- vector("list", nrow(groups))
for (i in seq_len(nrow(groups))) {
  current_site <- groups$Body_Site[i]
  current_disease <- groups$Disease[i]
  message(sprintf("\n--- [%d/%d] Running: %s | %s ---", i, nrow(groups), current_site, current_disease))
  result_list[[i]] <- run_one_group(ps.16s, cc.study_use, current_site, current_disease, 999, "PCoA_MMUPHin_Results")
}
result_list <- result_list[!sapply(result_list, is.null)]

if (length(result_list) > 0) {
  all_permanova_res <- bind_rows(lapply(result_list, function(x) x$stats))
  
  main_effect_res <- all_permanova_res %>%
    filter(term %in% c("Case_Or_Control", "Project_ID")) %>%
    group_by(Analysis, term) %>%
    mutate(FDR = p.adjust(`Pr(>F)`, method = "BH")) %>%
    ungroup()
  case_only_res <- main_effect_res %>% filter(term == "Case_Or_Control") %>% arrange(Analysis, `Pr(>F)`)
  write.csv(main_effect_res, "main_effect_permanova_results_BC.csv", row.names = FALSE)
  print(head(case_only_res))
}


######Fig4C###########
df_res <- read.csv("main_effect_permanova_results_BC.csv", stringsAsFactors = FALSE) %>%
  filter(term == "Project_ID") %>%
  mutate(Combo = paste0(Disease, " - ", Body_Site))

plot_data_long <- df_res %>%
  mutate(Analysis = factor(Analysis, 
                           levels = c("Before_MMUPHin", "After_MMUPHin"),
                           labels = c("Before Correction", "MMUPHin Corrected")))

plot_data_wide <- plot_data_long %>%
  select(Combo, Analysis, R2) %>%
  pivot_wider(names_from = Analysis, values_from = R2) %>%
  arrange(`Before Correction`) %>%
  mutate(Combo = factor(Combo, levels = Combo))

plot_data_long$Combo <- factor(plot_data_long$Combo, levels = levels(plot_data_wide$Combo))

ggplot() +
  geom_vline(xintercept = 0.1681142, linetype = "dashed", color = "#E15759", size = 0.35)+
  geom_vline(xintercept = 0.01540852, linetype = "dashed", color = "#4E79A7", size = 0.35)+
  geom_segment(data = plot_data_wide, 
               aes(x = `Before Correction`, xend = `MMUPHin Corrected`, 
                   y = Combo, yend = Combo), 
               color = "grey60", size = 1.2) +
  geom_point(data = plot_data_long, 
             aes(x = R2, y = Combo, color = Analysis, shape = Analysis), 
             size = 5, alpha = 1) +
  scale_color_manual(values = c("Before Correction" = "#E15759", 
                                "MMUPHin Corrected" = "#4E79A7")) +
  
  scale_shape_manual(values = c("Before Correction" = 16, 
                                "MMUPHin Corrected" = 17)) +
  
  scale_x_continuous(limits = c(0, NA), breaks = scales::pretty_breaks(n = 3)) +
  
  theme_bw(base_size = 14) +
  labs(
    x = bquote("Adonis " * R^2), 
    y = "", 
    color = "", shape = "" 
  ) +
  theme(
    panel.grid.major.y = element_blank(), 
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
  )




################################
## Differential taxa obtained after MMUPHin batch correction and validation of the taxa
library(readr)
library(phyloseq)
library(dplyr)
library(vegan)
library(MMUPHin)
library(ggplot2)
library(stringr)
library(tibble)
library(tidyr)
library(patchwork)
library(randomForest)
library(pROC)
library(ANCOMBC)
library(microbiome)
data <- read_rds("5_methos_10_prelevence_disease_correct_new2")
cc.study <- read_tsv("case_control_study_1112.txt")
df <- merge(cc.study, data, by = "study")
df$lfc <- -1 * df$lfc
ps.16s <- read_rds("ps.16s_0105_new7.rds") %>%
  subset_samples(!is.na(Phenotype))
score_line <- read.csv(
  "num_permutation_score_0128.csv",
  header = TRUE
)
df_unique <- df %>%
  group_by(Taxa, study) %>%
  filter(qvalue_BH == min(qvalue_BH, na.rm = TRUE)) %>%
  ungroup()
study_use <- c(
  "cc.study110", "cc.study111", "cc.study112",
  "cc.study95", "cc.study96", "cc.study97", "cc.study98",
  "cc.study17", "cc.study18", "cc.study20",
  "cc.study113", "cc.study114", "cc.study115",
  "cc.study28", "cc.study29", "cc.study33",
  "cc.study27", "cc.study34",
  "cc.study62", "cc.study63",
  "cc.study42"
)
cc.study_use <- cc.study[cc.study$study %in% study_use, ]
cc.study_use <- cc.study_use %>%
  mutate(
    Disease = case_when(
      Case == "Tuberculosis" ~ "TB",
      Case == "COVID-19" ~ "COVID-19",
      Case == "Asthma" ~ "AS",
      Case == "Chronic Obstructive Pulmonary Disease" ~ "COPD",
      Case == "Respiratory Syncytial Virus Infection" ~ "RSV",
      TRUE ~ "CRS"
    )
  )
apply_mmuphin_rel <- function(rel_mat_taxa_by_samples, meta_df) {
  batch_col <- "Project_ID"
  if (length(unique(meta_df[[batch_col]])) < 2) {
    return(rel_mat_taxa_by_samples)
  }
  tryCatch({
    control_params <- list(
      verbose = FALSE,
      maxit = 100,
      zero_inflation = FALSE
    )
    fit <- adjust_batch(
      feature_abd = rel_mat_taxa_by_samples,
      batch = batch_col,
      covariates = "Case_Or_Control",
      data = meta_df,
      control = control_params
    )
    return(fit$feature_abd_adj)
    
  }, error = function(e) {
    message("MMUPHin failed: ", e$message)
    return(rel_mat_taxa_by_samples)
  })
}

##  ANCOMBC2 
get_diff_taxa_ancombc2 <- function(rel_adj,
                                   meta_df,
                                   fdr_cutoff = 0.05,
                                   lfc_cutoff = 0,
                                   group_col = "Case_Or_Control",
                                   pseudo_depth = 1e6) {
  
  common_samples <- intersect(rownames(rel_adj), rownames(meta_df))
  
  rel_adj <- rel_adj[common_samples, , drop = FALSE]
  meta_df <- meta_df[common_samples, , drop = FALSE]
  
  rel_adj <- rel_adj[, colSums(rel_adj, na.rm = TRUE) > 0, drop = FALSE]
  
  if (nrow(rel_adj) < 10) {
    message("ANCOMBC2 skipped: fewer than 10 samples.")
    return(NULL)
  }
  
  if (ncol(rel_adj) < 1) {
    message("ANCOMBC2 skipped: no taxa after filtering.")
    return(NULL)
  }
  
  if (!group_col %in% colnames(meta_df)) {
    message("ANCOMBC2 skipped: group column not found.")
    return(NULL)
  }
  
  if (length(unique(meta_df[[group_col]])) < 2) {
    message("ANCOMBC2 skipped: only one phenotype group.")
    return(NULL)
  }
  
  meta_df[[group_col]] <- factor(meta_df[[group_col]], levels = c("control", "case"))
  
  pseudo_count <- round(rel_adj * pseudo_depth)
  pseudo_count[pseudo_count < 0] <- 0
  
  pseudo_count <- pseudo_count[, colSums(pseudo_count, na.rm = TRUE) > 0, drop = FALSE]
  
  if (ncol(pseudo_count) < 1) {
    message("ANCOMBC2 skipped: no taxa after pseudo-count conversion.")
    return(NULL)
  }
  
  otu <- otu_table(t(pseudo_count), taxa_are_rows = TRUE)
  sam <- sample_data(meta_df)
  ps_tmp <- phyloseq(otu, sam)
  
  res <- tryCatch({
    
    ancombc2(
      data = ps_tmp,
      assay_name = "counts",
      tax_level = NULL,
      fix_formula = group_col,
      rand_formula = NULL,
      p_adj_method = "BH",
      prv_cut = 0,
      lib_cut = 0,
      s0_perc = 0.05,
      group = group_col,
      struc_zero = FALSE,
      neg_lb = FALSE,
      alpha = fdr_cutoff,
      n_cl = 1,
      verbose = FALSE,
      global = FALSE,
      pairwise = FALSE,
      dunnet = FALSE,
      trend = FALSE
    )
    
  }, error = function(e) {
    
    message("ANCOMBC2 failed: ", e$message)
    return(NULL)
    
  })
  
  if (is.null(res)) {
    return(NULL)
  }
  
  ancom_res <- as.data.frame(res$res)
  
  lfc_col <- paste0("lfc_", group_col, "case")
  se_col <- paste0("se_", group_col, "case")
  w_col <- paste0("W_", group_col, "case")
  p_col <- paste0("p_", group_col, "case")
  q_col <- paste0("q_", group_col, "case")
  diff_col <- paste0("diff_", group_col, "case")
  
  if (!lfc_col %in% colnames(ancom_res)) {
    lfc_col <- grep("^lfc_.*case$", colnames(ancom_res), value = TRUE)[1]
  }
  
  if (!se_col %in% colnames(ancom_res)) {
    se_col <- grep("^se_.*case$", colnames(ancom_res), value = TRUE)[1]
  }
  
  if (!w_col %in% colnames(ancom_res)) {
    w_col <- grep("^W_.*case$", colnames(ancom_res), value = TRUE)[1]
  }
  
  if (!p_col %in% colnames(ancom_res)) {
    p_col <- grep("^p_.*case$", colnames(ancom_res), value = TRUE)[1]
  }
  
  if (!q_col %in% colnames(ancom_res)) {
    q_col <- grep("^q_.*case$", colnames(ancom_res), value = TRUE)[1]
  }
  
  if (!diff_col %in% colnames(ancom_res)) {
    diff_col <- grep("^diff_.*case$", colnames(ancom_res), value = TRUE)[1]
  }
  
  if (is.na(lfc_col) || is.na(q_col)) {
    message("Cannot find lfc or qvalue columns in ANCOMBC2 result.")
    message("Available columns are:")
    print(colnames(ancom_res))
    return(NULL)
  }
  
  if ("taxon" %in% colnames(ancom_res)) {
    taxa_col <- "taxon"
  } else {
    ancom_res$taxon_tmp <- rownames(ancom_res)
    taxa_col <- "taxon_tmp"
  }
  
  marker_df <- ancom_res %>%
    mutate(
      Taxa = .data[[taxa_col]],
      lfc = .data[[lfc_col]],
      se = if (!is.na(se_col)) .data[[se_col]] else NA_real_,
      W = if (!is.na(w_col)) .data[[w_col]] else NA_real_,
      pvalue = if (!is.na(p_col)) .data[[p_col]] else NA_real_,
      qvalue_BH = .data[[q_col]],
      diff_abn = if (!is.na(diff_col)) .data[[diff_col]] else qvalue_BH < fdr_cutoff
    ) %>%
    select(Taxa, lfc, se, W, pvalue, qvalue_BH, diff_abn) %>%
    filter(
      !is.na(qvalue_BH),
      qvalue_BH < fdr_cutoff,
      abs(lfc) >= lfc_cutoff
    ) %>%
    arrange(qvalue_BH, desc(abs(lfc)))
  
  return(marker_df)
}

## randomforest
run_lodo_rf <- function(rel_mat_uncorrected,
                        meta_df,
                        features,
                        study_run_list) {
  
  batches <- names(study_run_list)
  
  if (length(features) == 0 || length(batches) < 2) {
    return(NULL)
  }
  
  features <- intersect(features, colnames(rel_mat_uncorrected))
  
  if (length(features) == 0) {
    return(NULL)
  }
  
  clean_features <- make.names(features)
  
  X <- rel_mat_uncorrected[, features, drop = FALSE]
  colnames(X) <- clean_features
  
  Y <- meta_df$Case_Or_Control
  names(Y) <- rownames(meta_df)
  
  study_results <- list()
  
  for (b in batches) {
    
    test_runs <- study_run_list[[b]]
    test_runs <- intersect(test_runs, rownames(meta_df))
    
    if (length(test_runs) == 0) {
      next
    }
    
    train_runs <- setdiff(rownames(meta_df), test_runs)
    
    X_train <- X[train_runs, , drop = FALSE]
    Y_train <- Y[train_runs]
    
    X_test <- X[test_runs, , drop = FALSE]
    Y_test <- Y[test_runs]
    
    if (length(unique(Y_train)) < 2) {
      next
    }
    
    rf_model <- randomForest(
      x = X_train,
      y = Y_train,
      ntree = 500
    )
    
    preds_prob <- predict(
      rf_model,
      newdata = X_test,
      type = "prob"
    )[, "case"]
    
    preds_class <- predict(
      rf_model,
      newdata = X_test,
      type = "response"
    )
    
    acc_val <- sum(preds_class == Y_test) / length(Y_test)
    
    auc_val <- NA
    
    if (length(unique(Y_test)) == 2) {
      tryCatch({
        
        roc_obj <- roc(
          response = Y_test,
          predictor = preds_prob,
          levels = c("control", "case"),
          direction = "<",
          quiet = TRUE
        )
        
        auc_val <- roc_obj$auc
        
      }, error = function(e) {
        auc_val <- NA
      })
    }
    
    study_results[[b]] <- data.frame(
      Test_Study = b,
      Num_Test_Samples = length(Y_test),
      AUC = ifelse(is.na(auc_val), NA, round(as.numeric(auc_val), 4)),
      ACC = round(acc_val, 4),
      stringsAsFactors = FALSE
    )
  }
  
  if (length(study_results) == 0) {
    return(NULL)
  }
  
  return(bind_rows(study_results))
}

run_one_group <- function(ps,
                          study_df,
                          body_site,
                          disease,
                          fdr_cutoff = 0.05,
                          lfc_cutoff = 0,
                          outdir = "PCoA_MMUPHin_ANCOMBC2") {
  
  message("Processing group: ", body_site, " | ", disease)
  sub_study <- study_df %>%
    filter(
      Body_Site == body_site,
      Disease == disease
    )
  
  if (nrow(sub_study) == 0) {
    return(NULL)
  }
  run_list <- list()
  
  for (sid in seq_len(nrow(sub_study))) {
    
    runs <- microbiome::meta(ps) %>%
      filter(
        Body_Site == sub_study$Body_Site[sid],
        Project_ID == sub_study$Project_ID[sid],
        Phenotype %in% c(sub_study$Case[sid], sub_study$Control[sid])
      ) %>%
      pull(Run)
    
    if (length(runs) > 0) {
      run_list[[sid]] <- runs
    }
  }
  
  all_runs <- unique(unlist(run_list))
  
  if (length(all_runs) < 10) {
    message("Skipped: fewer than 10 runs.")
    return(NULL)
  }
  ps_sub <- prune_samples(sample_names(ps) %in% all_runs, ps)
  ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)
  
  if (nsamples(ps_sub) < 10) {
    message("Skipped: fewer than 10 samples after pruning.")
    return(NULL)
  }
  meta <- data.frame(sample_data(ps_sub), stringsAsFactors = FALSE)
  
  meta$Case_Or_Control <- factor(
    meta$Case_Or_Control,
    levels = c("control", "case")
  )
  
  meta$Project_ID <- factor(meta$Project_ID)
  
  if (length(unique(meta$Case_Or_Control)) < 2) {
    message("Skipped: only one phenotype group.")
    return(NULL)
  }
  
  study_run_list <- list()
  
  for (sid in seq_len(nrow(sub_study))) {
    
    matched_runs <- meta %>%
      filter(
        Body_Site == sub_study$Body_Site[sid],
        Project_ID == sub_study$Project_ID[sid],
        Phenotype %in% c(sub_study$Case[sid], sub_study$Control[sid])
      ) %>%
      rownames()
    
    if (length(matched_runs) > 0) {
      study_run_list[[sub_study$study[sid]]] <- matched_runs
    }
  }
  
  otu_mat <- as(otu_table(ps_sub), "matrix")
  
  if (taxa_are_rows(ps_sub)) {
    otu_mat <- t(otu_mat)
  }
  
  otu_mat <- otu_mat[, colSums(otu_mat) > 0, drop = FALSE]
  
  rel_mat_uncorrected <- sweep(
    otu_mat,
    1,
    rowSums(otu_mat),
    "/"
  )
  
  rel_mat_uncorrected[is.na(rel_mat_uncorrected)] <- 0
  
  rel_mat_t <- t(rel_mat_uncorrected)
  
  rel_adj_t <- apply_mmuphin_rel(
    rel_mat_taxa_by_samples = rel_mat_t,
    meta_df = meta
  )
  
  rel_adj_t[rel_adj_t < 0] <- 0
  
  rel_adj_tmp <- t(rel_adj_t)
  
  rel_adj_tmp <- rel_adj_tmp[rowSums(rel_adj_tmp) > 0, , drop = FALSE]
  
  rel_adj_corrected <- sweep(
    rel_adj_tmp,
    1,
    rowSums(rel_adj_tmp),
    "/"
  )
  
  rel_adj_corrected[is.na(rel_adj_corrected)] <- 0
  
  rel_adj_corrected <- rel_adj_corrected[
    ,
    colSums(rel_adj_corrected, na.rm = TRUE) > 0,
    drop = FALSE
  ]
  
  meta_adj <- meta[rownames(rel_adj_corrected), , drop = FALSE]
  
  rel_mat_uncorrected <- rel_mat_uncorrected[
    rownames(meta_adj),
    ,
    drop = FALSE
  ]
  rel_mat_uncorrected <- rel_mat_uncorrected[
    ,
    colSums(rel_mat_uncorrected, na.rm = TRUE) > 0,
    drop = FALSE
  ]
  
  taxa_before <- colnames(rel_mat_uncorrected)[
    colSums(rel_mat_uncorrected, na.rm = TRUE) > 0
  ]
  
  taxa_after <- colnames(rel_adj_corrected)[
    colSums(rel_adj_corrected, na.rm = TRUE) > 0
  ]
  
  taxa_count_df <- data.frame(
    Body_Site = body_site,
    Disease = disease,
    Num_Samples_Before_Correction = nrow(rel_mat_uncorrected),
    Num_Samples_After_Correction = nrow(rel_adj_corrected),
    Num_Taxa_Before_Correction = length(unique(taxa_before)),
    Num_Taxa_After_Correction = length(unique(taxa_after)),
    Num_Taxa_Both = length(intersect(taxa_before, taxa_after)),
    Num_Taxa_Only_Before = length(setdiff(taxa_before, taxa_after)),
    Num_Taxa_Only_After = length(setdiff(taxa_after, taxa_before)),
    stringsAsFactors = FALSE
  )
  
  taxa_detail_df <- full_join(
    data.frame(
      Body_Site = body_site,
      Disease = disease,
      Taxa = taxa_before,
      Before_Correction = TRUE,
      stringsAsFactors = FALSE
    ),
    data.frame(
      Body_Site = body_site,
      Disease = disease,
      Taxa = taxa_after,
      After_Correction = TRUE,
      stringsAsFactors = FALSE
    ),
    by = c("Body_Site", "Disease", "Taxa")
  ) %>%
    mutate(
      Before_Correction = ifelse(is.na(Before_Correction), FALSE, Before_Correction),
      After_Correction = ifelse(is.na(After_Correction), FALSE, After_Correction),
      Taxa_Status = case_when(
        Before_Correction & After_Correction ~ "Both",
        Before_Correction & !After_Correction ~ "Only_Before",
        !Before_Correction & After_Correction ~ "Only_After"
      )
    )
  
  marker_df <- get_diff_taxa_ancombc2(
    rel_adj = rel_adj_corrected,
    meta_df = meta_adj,
    fdr_cutoff = fdr_cutoff,
    lfc_cutoff = lfc_cutoff,
    group_col = "Case_Or_Control",
    pseudo_depth = 1e6
  )
  
  if (is.null(marker_df) || nrow(marker_df) == 0) {
    
    message("No significant ANCOMBC2 markers found.")
    
    return(
      list(
        detailed_summary = NULL,
        features = character(0),
        marker_lfc = NULL,
        taxa_count = taxa_count_df,
        taxa_detail = taxa_detail_df
      )
    )
  }
  
  diff_features <- marker_df$Taxa
  num_features <- length(diff_features)
  
  message("Number of ANCOMBC2 markers: ", num_features)
  lodo_res_df <- NULL
  
  if (length(study_run_list) >= 2) {
    
    lodo_res_df <- run_lodo_rf(
      rel_mat_uncorrected = rel_mat_uncorrected,
      meta_df = meta_adj,
      features = diff_features,
      study_run_list = study_run_list
    )
    
  } else {
    
    message("LODO-RF skipped: fewer than 2 studies.")
    
  }
  
  if (!is.null(lodo_res_df)) {
    
    lodo_res_df$Body_Site <- body_site
    lodo_res_df$Disease <- disease
    lodo_res_df$Num_Sig_Features <- num_features
    
    lodo_res_df <- lodo_res_df %>%
      select(
        Body_Site,
        Disease,
        Num_Sig_Features,
        Test_Study,
        Num_Test_Samples,
        AUC,
        ACC
      )
  }
  marker_df$Body_Site <- body_site
  marker_df$Disease <- disease
  marker_df$Num_Sig_Features <- num_features
  
  marker_df <- marker_df %>%
    select(
      Body_Site,
      Disease,
      Num_Sig_Features,
      Taxa,
      lfc,
      se,
      W,
      pvalue,
      qvalue_BH,
      diff_abn
    )
  
  return(
    list(
      detailed_summary = lodo_res_df,
      features = diff_features,
      marker_lfc = marker_df,
      taxa_count = taxa_count_df,
      taxa_detail = taxa_detail_df
    )
  )
}

groups <- cc.study_use %>%
  distinct(Body_Site, Disease) %>%
  filter(
    !is.na(Body_Site),
    !is.na(Disease)
  )

result_list <- vector("list", nrow(groups))

for (i in seq_len(nrow(groups))) {
  
  current_site <- groups$Body_Site[i]
  current_disease <- groups$Disease[i]
  
  message(
    sprintf(
      "\n--- [%d/%d] Running MMUPHin + ANCOMBC2 + LODO-RF: %s | %s ---",
      i,
      nrow(groups),
      current_site,
      current_disease
    )
  )
  
  result_list[[i]] <- run_one_group(
    ps = ps.16s,
    study_df = cc.study_use,
    body_site = current_site,
    disease = current_disease,
    fdr_cutoff = 0.05,
    lfc_cutoff = 0
  )
}

result_list <- result_list[!sapply(result_list, is.null)]


if (length(result_list) > 0) {
  
  ml_detailed_df <- bind_rows(
    lapply(result_list, function(x) x$detailed_summary)
  )
  
  marker_lfc_df <- bind_rows(
    lapply(result_list, function(x) x$marker_lfc)
  )
  
  taxa_count_df <- bind_rows(
    lapply(result_list, function(x) x$taxa_count)
  )
  
  taxa_detail_df <- bind_rows(
    lapply(result_list, function(x) x$taxa_detail)
  )
  if (!is.null(ml_detailed_df) && nrow(ml_detailed_df) > 0) {
    
    ml_summary_df <- ml_detailed_df %>%
      group_by(Body_Site, Disease) %>%
      summarise(
        Num_Studies_Tested = n(),
        Num_Sig_Features = mean(Num_Sig_Features, na.rm = TRUE),
        Mean_AUC = round(mean(AUC, na.rm = TRUE), 4),
        Median_AUC = round(median(AUC, na.rm = TRUE), 4),
        Mean_ACC = round(mean(ACC, na.rm = TRUE), 4),
        Median_ACC = round(median(ACC, na.rm = TRUE), 4),
        .groups = "drop"
      ) %>%
      arrange(desc(Mean_AUC))
    
  } else {
    
    ml_summary_df <- data.frame()
    
  }
  
  
  if (!is.null(ml_detailed_df) && nrow(ml_detailed_df) > 0) {
    write.csv(
      ml_detailed_df,
      "LODO_Detailed_Machine_Learning_Results_ANCOMBC2.csv",
      row.names = FALSE
    )
  }
  
  if (!is.null(ml_summary_df) && nrow(ml_summary_df) > 0) {
    write.csv(
      ml_summary_df,
      "LODO_Mean_Machine_Learning_Results_ANCOMBC2.csv",
      row.names = FALSE
    )
  }
  
  if (!is.null(marker_lfc_df) && nrow(marker_lfc_df) > 0) {
    write.csv(
      marker_lfc_df,
      "MMUPHin_ANCOMBC2_Markers_LFC.csv",
      row.names = FALSE
    )
  }
  
  write.csv(
    taxa_count_df,
    "Taxa_Count_Before_After_MMUPHin_By_BodySite_Disease.csv",
    row.names = FALSE
  )
  
  write.csv(
    taxa_detail_df,
    "Taxa_Detail_Before_After_MMUPHin_By_BodySite_Disease.csv",
    row.names = FALSE
  )
  
  message("\n============= Results Exported =============")
  
  if (!is.null(ml_detailed_df) && nrow(ml_detailed_df) > 0) {
    message("Saved to: LODO_Detailed_Machine_Learning_Results_ANCOMBC2.csv")
  }
  
  if (!is.null(ml_summary_df) && nrow(ml_summary_df) > 0) {
    message("Saved to: LODO_Mean_Machine_Learning_Results_ANCOMBC2.csv")
  }
  
  if (!is.null(marker_lfc_df) && nrow(marker_lfc_df) > 0) {
    message("Saved to: MMUPHin_ANCOMBC2_Markers_LFC.csv")
  }
  
  message("Saved to: Taxa_Count_Before_After_MMUPHin_By_BodySite_Disease.csv")
  message("Saved to: Taxa_Detail_Before_After_MMUPHin_By_BodySite_Disease.csv")
  
  message("\n============= Taxa count before and after MMUPHin =============")
  print(taxa_count_df)
  
  message("\n============= Taxa detail status summary =============")
  print(
    taxa_detail_df %>%
      group_by(Body_Site, Disease, Taxa_Status) %>%
      summarise(
        Num_Taxa = n_distinct(Taxa),
        .groups = "drop"
      )
  )
  
  if (!is.null(ml_detailed_df) && nrow(ml_detailed_df) > 0) {
    message("\n============= Head of LODO detailed results =============")
    print(head(ml_detailed_df, 10))
  }
  
  if (!is.null(ml_summary_df) && nrow(ml_summary_df) > 0) {
    message("\n============= Head of LODO mean results =============")
    print(head(ml_summary_df, 10))
  }
  
  if (!is.null(marker_lfc_df) && nrow(marker_lfc_df) > 0) {
    message("\n============= Head of ANCOMBC2 marker lfc results =============")
    print(head(marker_lfc_df, 10))
  }
  
} else {
  
  message("No valid groups to process.")
  
}


###########Fig4D#########
data <- read_rds("5_methos_10_prelevence_disease_correct_new2")
cc.study <- read_tsv("case_control_study_1112.txt")
study_use <- c(
  "cc.study110", "cc.study111", "cc.study112",
  "cc.study95", "cc.study96", "cc.study97", "cc.study98",
  "cc.study17", "cc.study18", "cc.study20",
  "cc.study113", "cc.study114", "cc.study115",
  "cc.study28", "cc.study29", "cc.study33",
  "cc.study27", "cc.study34",
  "cc.study62", "cc.study63",
  "cc.study42"
)
cc.study_use <- cc.study[cc.study$study %in% study_use, ]
cc.study_use <- cc.study_use %>%
  mutate(
    Disease = case_when(
      Case == "Tuberculosis" ~ "TB",
      Case == "COVID-19" ~ "COVID-19",
      Case == "Asthma" ~ "AS",
      Case == "Chronic Obstructive Pulmonary Disease" ~ "COPD",
      Case == "Respiratory Syncytial Virus Infection" ~ "RSV",
      TRUE ~ "CRS"
    )
  )
df <- merge(cc.study_use, data, by = "study")
df$lfc <- -1 * df$lfc
df_unique <- df %>%
  group_by(Taxa, study) %>%
  filter(qvalue_BH == min(qvalue_BH, na.rm = TRUE)) %>%
  ungroup()
df_correct <- read.csv("MMUPHin_ANCOMBC2_Markers_LFC.csv")
library(dplyr)
library(ggplot2)
library(tidyr)
library(forcats)
total_study_df <- df_unique %>%
  distinct(Body_Site, Disease, study) %>%
  count(Body_Site, Disease, name = "n_total_studies")
direction_check_df <- df_unique %>%
  inner_join(
    df_correct %>%
      select(
        Body_Site,
        Disease,
        Taxa,
        corrected_lfc = lfc,
        corrected_qvalue = qvalue_BH
      ),
    by = c("Body_Site", "Disease", "Taxa")
  ) %>%
  mutate(
    raw_sign = sign(lfc),
    corrected_sign = sign(corrected_lfc),
    same_direction = raw_sign == corrected_sign
  ) %>%
  group_by(Body_Site, Disease, Taxa) %>%
  summarise(
    corrected_lfc = first(corrected_lfc),
    corrected_qvalue = first(corrected_qvalue),
    
    n_detected_studies = n_distinct(study),
    n_same_direction = sum(same_direction, na.rm = TRUE),
    n_opposite_direction = sum(!same_direction, na.rm = TRUE),
    
    sign_consistency_detected = n_same_direction / n_detected_studies,
    
    mean_raw_lfc = mean(lfc, na.rm = TRUE),
    median_raw_lfc = median(lfc, na.rm = TRUE),
    sd_raw_lfc = sd(lfc, na.rm = TRUE),
    
    .groups = "drop"
  ) %>%
  left_join(
    total_study_df,
    by = c("Body_Site", "Disease")
  ) %>%
  mutate(
    detection_rate = n_detected_studies / n_total_studies,
    sign_consistency_all = n_same_direction / n_total_studies,
    
    corrected_lfc_z = ifelse(
      !is.na(sd_raw_lfc) & sd_raw_lfc > 0,
      (corrected_lfc - mean_raw_lfc) / sd_raw_lfc,
      NA_real_
    ),
    
    group_label = paste(Body_Site, Disease, sep = " | ")
  )

write.csv(
  direction_check_df,
  "Direction_Consistency_All_Markers.csv",
  row.names = FALSE
)

consistency_summary_df <- direction_check_df %>%
  group_by(Body_Site, Disease) %>%
  summarise(
    n_markers = n(),
    mean_sign_consistency_all = mean(sign_consistency_all, na.rm = TRUE),
    median_sign_consistency_all = median(sign_consistency_all, na.rm = TRUE),
    q25_sign_consistency_all = quantile(sign_consistency_all, 0.25, na.rm = TRUE),
    q75_sign_consistency_all = quantile(sign_consistency_all, 0.75, na.rm = TRUE),
    min_sign_consistency_all = min(sign_consistency_all, na.rm = TRUE),
    max_sign_consistency_all = max(sign_consistency_all, na.rm = TRUE),
    mean_detection_rate = mean(detection_rate, na.rm = TRUE),
    median_detection_rate = median(detection_rate, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(median_sign_consistency_all)

write.csv(
  consistency_summary_df,
  "Sign_Consistency_Distribution_Summary_By_BodySite_Disease.csv",
  row.names = FALSE
)

library(dplyr)
library(ggplot2)
library(forcats)
library(scales)
direction_check_df <- read.csv("Direction_Consistency_All_Markers.csv")
support_class_df <- direction_check_df %>%
  mutate(
    group_label = paste(Disease,Body_Site,  sep = " - "),
    support_class = case_when(
      n_same_direction == 0 ~ "No study supports",
      n_same_direction == n_total_studies ~ "All studies support",
      n_same_direction > n_total_studies / 2 ~ "Majority supports",
      n_same_direction == n_total_studies / 2 ~ "Half supports",
      TRUE ~ "Minority supports"
    ),
    support_class = factor(
      support_class,
      levels = rev(c(
        "No study supports",
        "Minority supports",
        "Half supports",
        "Majority supports",
        "All studies support"
      ))
    )
  ) %>%
  count(group_label, support_class, name = "n_markers") %>%
  group_by(group_label) %>%
  mutate(
    prop_markers = n_markers / sum(n_markers),
    label_text = ifelse(
      prop_markers >= 0.04,
      paste0(n_markers),
      ""
    )
  ) %>%
  ungroup()

group_order_df <- support_class_df %>%
  mutate(
    support_score = as.numeric(support_class)
  ) %>%
  group_by(group_label) %>%
  summarise(
    mean_support_score = weighted.mean(
      support_score,
      w = prop_markers,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  arrange(mean_support_score)

support_class_df <- support_class_df %>%
  mutate(
    group_label = factor(group_label, levels = group_order_df$group_label)
  )

ggplot(
  support_class_df,
  aes(
    x = group_label,
    y = prop_markers,
    fill = support_class
  )
) +
  geom_col(
    width = 0.75,
    color = "white",
    linewidth = 0.2
  ) +
  # geom_text(
  #  aes(label = n_markers),
  # position = position_stack(vjust = 0.5),
  #  size = 3
  #) +
  coord_flip() +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_fill_manual(
    values = c(
      "No study supports" = "#D95F02",
      "Minority supports" = "#F4A261",
      "Half supports" = "#F6D55C",
      "Majority supports" = "#7BC96F",
      "All studies support" = "#1A9850"
    )
  ) +
  labs(
    x = "",
    y = "Proportion of markers",
    fill = "Directional support",
    # title = "Categorized directional support of batch-corrected markers",
    #  subtitle = "Numbers inside bars indicate marker counts"
  ) +
  theme_bw() +
  theme(
    aspect.ratio = 1,
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10),
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10)
  )

#########Fig4E############
library(dplyr)
library(tidyr)
library(ggplot2)

df_correct <- data.frame(
  Combo = rep(c("TB-Sputum", "CRS-Nasal", "COPD-Bronchus", 
                "AS-Sputum", "COVID-19-Throat", "RSV-Nasopharynx"), each = 2),
  Metric = rep(c("Mean AUC", "Mean ACC"), times = 6),
  Value = c(0.77, 0.63,
            0.72, 0.64,
            0.71, 0.62,
            0.67, 0.71,
            0.67, 0.64,
            0.63, 0.62)
)

df_WeDiCS <- data.frame(
  Combo = rep(c("TB-Sputum", "CRS-Nasal", "COPD-Bronchus", 
                "AS-Sputum", "COVID-19-Throat", "RSV-Nasopharynx"), each = 2),
  Metric = rep(c("Mean AUC", "Mean ACC"), times = 6),
  Prob_Value = c(0.80, 0.65,
                 0.71, 0.63,
                 0.74, 0.69,
                 0.82, 0.76,
                 0.74, 0.63,
                 0.72, 0.70)
)

combo_order <- c("TB-Sputum", "CRS-Nasal", "COPD-Bronchus", 
                 "AS-Sputum", "COVID-19-Throat", "RSV-Nasopharynx")

plot_df <- bind_rows(
  df_WeDiCS %>%
    transmute(
      Combo,
      Metric,
      Group = "WeDiCS",
      Value = Prob_Value
    ),
  df_correct %>%
    transmute(
      Combo,
      Metric,
      Group = "Batch correction",
      Value = Value
    )
) %>%
  mutate(
    Combo = factor(Combo, levels = combo_order),
    Group = factor(Group, levels = c("WeDiCS", "Batch correction"))
  )

segment_df <- plot_df %>%
  pivot_wider(
    names_from = Group,
    values_from = Value
  )

ggplot() +
  geom_segment(
    data = segment_df,
    aes(
      x = Combo,
      xend = Combo,
      y = `Batch correction`,
      yend = WeDiCS
    ),
    color = "grey60",
    linewidth = 0.6
  ) +
  geom_point(
    data = plot_df,
    aes(x = Combo, y = Value, color = Group),
    size = 2.2
  ) +
  facet_wrap(~ Metric, nrow = 1, scales = "free_y") +
  scale_color_manual(
    values = c(
      "WeDiCS" = "#E6862A",
      "Batch correction" = "#355C8A"
    )
  ) +
  labs(
    x = NULL,
    y = NULL,
    color = "Group"
  ) +
  theme_bw(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 12),
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      vjust = 1
    ),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "right"
  )
