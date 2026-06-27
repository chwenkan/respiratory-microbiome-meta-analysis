###############################################################################
# Figure 6 plotting script
###############################################################################

set.seed(42)

# ------------------------------ Configuration -------------------------------
cc_study_tsv <- file.path("data", "case_control_study_1112.txt")
ps16s_rds <- file.path("data", "ps.16s_0105_new7.rds")
maintaxa_csv <- file.path("data", "top_taxa_by_site_5.csv")
panel_c_summary_csv <- file.path(
  "data",
  "AllSites_index_GLM_LOPO_summary_by_site.csv"
)
feature_number_csv <- file.path("data", "feature_number.csv")
output_dir <- "output"

output_pdf <- file.path(output_dir, "Figure6.pdf")
output_png <- file.path(output_dir, "Figure6.png")

prevalence_cutoff <- 0.01
minimum_disease_n <- 3

site_display_order <- c(
  "Sputum", "Bronchus", "Throat", "Oropharynx",
  "Nasopharynx", "Nasal", "BALF", "Pharynx"
)

# ---------------------------- Package management ----------------------------
cran_packages <- c(
  "readr", "dplyr", "tidyr", "tibble", "ggplot2", "effsize",
  "patchwork", "scales"
)
bioc_packages <- c("phyloseq", "microbiome")

missing_cran <- cran_packages[
  !vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_cran) > 0) {
  install.packages(missing_cran, dependencies = TRUE)
}

missing_bioc <- bioc_packages[
  !vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_bioc) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(effsize)
  library(patchwork)
  library(scales)
  library(phyloseq)
  library(microbiome)
})

required_files <- c(
  cc_study_tsv,
  ps16s_rds,
  maintaxa_csv,
  panel_c_summary_csv,
  feature_number_csv
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop(
    "The following input files were not found:\n",
    paste(missing_files, collapse = "\n"),
    call. = FALSE
  )
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------- Color palette -------------------------------
status_colors <- c(
  "Healthy" = "#2C6BA0",
  "Non-healthy" = "#B22234"
)

feature_colors <- c(
  "GMWI2" = "#5E70B5",
  "Shannon" = "#E36C2D",
  "sRMHI" = "#349487"
)

# ----------------------------- Helper functions ------------------------------
prepare_clr <- function(counts, pseudocount = 0.5) {
  log_counts <- log(as.matrix(counts) + pseudocount)
  sweep(log_counts, 1, rowMeans(log_counts), FUN = "-")
}

significance_label <- function(p_value) {
  dplyr::case_when(
    is.na(p_value) ~ "ns",
    p_value < 0.001 ~ "***",
    p_value < 0.01 ~ "**",
    p_value < 0.05 ~ "*",
    TRUE ~ "ns"
  )
}

safe_cliff_delta <- function(x, y) {
  tryCatch(
    as.numeric(effsize::cliff.delta(x, y)$estimate),
    error = function(e) NA_real_
  )
}

safe_wilcox <- function(x, y) {
  tryCatch(
    stats::wilcox.test(x, y)$p.value,
    error = function(e) NA_real_
  )
}

normalize_case_control <- function(x) {
  x <- tolower(as.character(x))
  dplyr::case_when(
    x %in% c("control", "healthy", "health") ~ "control",
    x %in% c("case", "non-healthy", "nonhealthy", "disease") ~ "case",
    TRUE ~ NA_character_
  )
}

build_panel_ab <- function(summary_df, stats_df, method_name, x_label, panel_tag) {
  method_summary <- summary_df %>%
    filter(Method == method_name)

  method_stats <- stats_df %>%
    filter(Method == method_name)

  x_min <- min(method_summary$q25, na.rm = TRUE)
  x_max <- max(method_summary$q75, na.rm = TRUE)
  x_range <- x_max - x_min
  if (!is.finite(x_range) || x_range == 0) x_range <- 1

  method_stats <- method_stats %>%
    mutate(
      star_x = x_max + 0.08 * x_range,
      delta_x = x_max + 0.31 * x_range,
      delta_text = sprintf("d=%.2f", Cliff_delta)
    )

  ggplot(
    method_summary,
    aes(y = Body_Site, color = Status, group = Status)
  ) +
    geom_errorbarh(
      aes(xmin = q25, xmax = q75),
      height = 0.16,
      linewidth = 0.75,
      position = position_dodge(width = 0.48)
    ) +
    geom_point(
      aes(x = Median),
      size = 2.4,
      position = position_dodge(width = 0.48)
    ) +
    geom_text(
      data = method_stats,
      aes(x = star_x, y = Body_Site, label = Significance),
      inherit.aes = FALSE,
      size = 3.2,
      fontface = "bold",
      hjust = 0
    ) +
    geom_text(
      data = method_stats,
      aes(x = delta_x, y = Body_Site, label = delta_text),
      inherit.aes = FALSE,
      size = 3.0,
      hjust = 0
    ) +
    scale_color_manual(values = status_colors, drop = FALSE) +
    scale_x_continuous(
      expand = expansion(mult = c(0.04, 0.38))
    ) +
    labs(
      x = x_label,
      y = NULL,
      color = NULL,
      tag = panel_tag
    ) +
    coord_cartesian(clip = "off") +
    theme_bw(base_size = 10.5) +
    theme(
      legend.position = "top",
      legend.justification = "center",
      legend.key.width = grid::unit(0.9, "cm"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 9.5),
      axis.text.x = element_text(size = 9),
      axis.title.x = element_text(size = 10.5),
      plot.margin = margin(5.5, 39, 5.5, 5.5),
      plot.tag = element_text(face = "bold", size = 16),
      plot.tag.position = c(-0.12, 1.07)
    )
}

make_heatmap_panel <- function(data, metric, title, show_x_labels = TRUE, tag = NULL) {
  plot_data <- data %>%
    mutate(
      Value = .data[[metric]]
    ) %>%
    group_by(Site) %>%
    mutate(
      Is_best = !is.na(Value) & abs(Value - max(Value, na.rm = TRUE)) < 1e-12
    ) %>%
    ungroup()

  p <- ggplot(plot_data, aes(x = Site, y = Method, fill = Value)) +
    geom_tile(color = "#5A5A5A", linewidth = 0.45) +
    geom_text(
      aes(
        label = ifelse(is.na(Value), "", sprintf("%.2f", Value)),
        color = Is_best
      ),
      size = 3.15
    ) +
    scale_color_manual(
      values = c("TRUE" = "#FF2A2A", "FALSE" = "#111111"),
      guide = "none"
    ) +
    scale_fill_gradientn(
      colors = c("#FFFFFF", "#E4EFE4", "#A8CFA8", "#4C9655"),
      limits = c(0.4, 0.9),
      oob = scales::squish,
      na.value = "#F3F3F3",
      name = "Score"
    ) +
    labs(
      x = NULL,
      y = NULL,
      title = title,
      tag = tag
    ) +
    coord_fixed(ratio = 0.72) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, size = 11),
      axis.text.y = element_text(size = 9.5, color = "#111111"),
      axis.text.x = if (show_x_labels) {
        element_text(angle = 45, hjust = 1, vjust = 1, size = 8.5, color = "#111111")
      } else {
        element_blank()
      },
      axis.ticks = element_blank(),
      legend.position = "right",
      legend.key.height = grid::unit(1.25, "cm"),
      plot.margin = margin(2, 2, 2, 2),
      plot.tag = element_text(face = "bold", size = 16),
      plot.tag.position = c(-0.14, 1.16)
    )

  p
}

# --------------------------- Shared data processing --------------------------
cc_study <- readr::read_tsv(cc_study_tsv, show_col_types = FALSE)
ps_16s <- readr::read_rds(ps16s_rds) %>%
  phyloseq::subset_samples(!is.na(Phenotype))

exclude_studies <- c(
  "cc.study67", "cc.study11", "cc.study48", "cc.study5", "cc.study19"
)

exclude_diseases_base <- c(
  "Alcohol Abuse", "HIV Infection", "Granulomatosis with Polyangiitis",
  "Parkinsonian Disorder", "Rheumatoid Arthritis", "Heart Failure",
  "IGA Glomerulonephritis", "Membranous Glomerulonephritis",
  "Atopic Dermatitis", "Laryngopharyngeal Reflux",
  "Extremely Preterm Infant", "Immunoglobulin A Nephropathy",
  "Otitis Media", "Otitis Media With Effusion", "Atopy",
  "Diabetic Nephropathy", "Common Variable Immunodeficiency",
  "Gastroesophageal Reflux Disease"
)

exclude_diseases <- unique(c(
  exclude_diseases_base,
  "Acinar Cell Carcinoma", "Adenocarcinoma",
  "Admission To Intensive Care Unit",
  "Anti-neutrophil Cytoplasmic Antibody-associated Vasculitis",
  "Athletes", "Brain Injury", "Cervical Spinal Canal Stenosis",
  "Crohn's Disease", "Environmental Tobacco Smoke Exposure Measurement",
  "Event Death", "Hematologic Disease", "Homosexuality", "Tonsillectomy",
  "Preterm Premature Rupture of the Membranes", "Signet Ring Cell Carcinoma",
  "Solid Carcinoma", "Squamous Cell Carcinoma",
  "Systemic Inflammatory Response Syndrome", "Type 2 Diabetes Mellitus",
  "Unprotected Sexual Intercourse"
))

bad_projects <- c(
  "PRJNA407725", "PRJNA656590", "PRJNA338893", "PRJNA707350",
  "PRJNA660327", "PRJNA831445", "PRJNA663902", "PRJNA647539",
  "PRJNA1102510", "PRJEB61078", "PRJNA780512"
)

cc_study_use <- cc_study %>%
  filter(
    Sequencing_Type == "16S",
    !study %in% exclude_studies,
    !Case %in% exclude_diseases_base,
    !Project_ID %in% bad_projects,
    Body_Site %in% c(
      "Nasopharynx", "Oropharynx", "Sputum",
      "Nasal", "Bronchus", "BALF"
    )
  )

meta <- microbiome::meta(ps_16s) %>%
  as.data.frame()

if (!"Run" %in% colnames(meta)) {
  meta$Run <- rownames(meta)
}

meta <- meta %>%
  filter(
    Sequencing_Type == "16S",
    !Phenotype %in% exclude_diseases,
    Phenotype != "Control"
  ) %>%
  mutate(
    Run = as.character(Run),
    Case_Or_Control = ifelse(Phenotype == "Health", "control", "case")
  )

for (study_id in exclude_studies) {
  exclusion_row <- cc_study_use %>%
    filter(study == study_id)

  if (nrow(exclusion_row) != 1) next

  meta <- meta %>%
    filter(!(
      Body_Site == exclusion_row$Body_Site[1] &
        Project_ID == exclusion_row$Project_ID[1] &
        Sequencing_Type == exclusion_row$Sequencing_Type[1] &
        Phenotype %in% c(exclusion_row$Case[1], exclusion_row$Control[1])
    ))
}

meta <- meta %>%
  filter(Run %in% phyloseq::sample_names(ps_16s))

ps_clean <- phyloseq::prune_samples(meta$Run, ps_16s)

otu <- as(phyloseq::otu_table(ps_clean), "matrix")
if (phyloseq::taxa_are_rows(ps_clean)) otu <- t(otu)
rownames(otu) <- phyloseq::sample_names(ps_clean)

meta <- meta %>%
  filter(Run %in% rownames(otu)) %>%
  arrange(match(Run, rownames(otu)))

otu <- otu[meta$Run, , drop = FALSE]

maintaxa <- read.csv(maintaxa_csv, stringsAsFactors = FALSE)
if (!all(c("Body_Site", "Taxa") %in% colnames(maintaxa))) {
  if (ncol(maintaxa) < 3) {
    stop("The dominant-taxa file must contain Body_Site and Taxa columns.", call. = FALSE)
  }
  colnames(maintaxa)[1:3] <- c("X", "Body_Site", "Taxa")
}

dominant_taxa_by_site <- maintaxa %>%
  filter(!is.na(Body_Site), !is.na(Taxa)) %>%
  group_by(Body_Site) %>%
  summarise(Taxa = list(unique(Taxa)), .groups = "drop") %>%
  tibble::deframe()

###############################################################################
# Shared score calculation for Figure 6A, Figure 6B, and Figure 6E
###############################################################################
plot_sites <- intersect(names(dominant_taxa_by_site), unique(meta$Body_Site))
plot_sites <- setdiff(plot_sites, "Trachea")

site_score_list <- list()

for (current_site in plot_sites) {
  site_meta <- meta %>%
    filter(Body_Site == current_site)

  if (nrow(site_meta) == 0) next

  site_counts <- otu[site_meta$Run, , drop = FALSE]
  prevalence <- colSums(site_counts > 0) / nrow(site_counts)
  keep_taxa <- names(prevalence[prevalence >= prevalence_cutoff])
  if (length(keep_taxa) == 0) next

  site_counts <- site_counts[, keep_taxa, drop = FALSE]
  target_taxa <- intersect(dominant_taxa_by_site[[current_site]], colnames(site_counts))
  if (length(target_taxa) == 0) next

  site_clr <- prepare_clr(site_counts)
  model_data <- as.data.frame(site_clr[, target_taxa, drop = FALSE], check.names = TRUE)
  colnames(model_data) <- make.names(colnames(model_data), unique = TRUE)
  model_data$Outcome <- ifelse(site_meta$Case_Or_Control == "control", 1, 0)

  if (length(unique(model_data$Outcome)) < 2) next

  wli_model <- suppressWarnings(tryCatch(
    glm(Outcome ~ ., data = model_data, family = binomial()),
    error = function(e) NULL
  ))
  if (is.null(wli_model)) next

  srmhi_values <- tryCatch(
    as.numeric(predict(wli_model, newdata = model_data, type = "link")),
    error = function(e) rep(NA_real_, nrow(model_data))
  )
  if (all(!is.finite(srmhi_values))) next

  site_score_list[[current_site]] <- data.frame(
    Run = site_meta$Run,
    Body_Site = current_site,
    Phenotype = site_meta$Phenotype,
    Status = factor(
      ifelse(site_meta$Phenotype == "Health", "Healthy", "Non-healthy"),
      levels = c("Healthy", "Non-healthy")
    ),
    Shannon = as.numeric(site_meta$Shannon),
    sRMHI = srmhi_values,
    stringsAsFactors = FALSE
  )
}

score_data <- bind_rows(site_score_list)
if (nrow(score_data) == 0) {
  stop("No valid site-level scores were generated for panels A, B, and E.", call. = FALSE)
}

score_long <- score_data %>%
  pivot_longer(
    cols = c(Shannon, sRMHI),
    names_to = "Method",
    values_to = "Value"
  ) %>%
  filter(is.finite(Value))

shannon_site_order <- score_long %>%
  filter(Method == "Shannon") %>%
  group_by(Body_Site) %>%
  summarise(
    Cliff_delta = safe_cliff_delta(
      Value[Status == "Non-healthy"],
      Value[Status == "Healthy"]
    ),
    .groups = "drop"
  ) %>%
  arrange(is.na(Cliff_delta), Cliff_delta) %>%
  pull(Body_Site)

score_long <- score_long %>%
  mutate(
    Body_Site = factor(Body_Site, levels = rev(shannon_site_order)),
    Status = factor(Status, levels = c("Healthy", "Non-healthy"))
  )

ab_summary <- score_long %>%
  group_by(Method, Body_Site, Status) %>%
  summarise(
    q25 = quantile(Value, 0.25, na.rm = TRUE),
    Median = median(Value, na.rm = TRUE),
    q75 = quantile(Value, 0.75, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )

ab_stats <- score_long %>%
  group_by(Method, Body_Site) %>%
  summarise(
    P_value = safe_wilcox(
      Value[Status == "Non-healthy"],
      Value[Status == "Healthy"]
    ),
    Cliff_delta = safe_cliff_delta(
      Value[Status == "Non-healthy"],
      Value[Status == "Healthy"]
    ),
    .groups = "drop"
  ) %>%
  mutate(Significance = significance_label(P_value))

###############################################################################
# Figure 6A
###############################################################################

panel_a <- build_panel_ab(
  summary_df = ab_summary,
  stats_df = ab_stats,
  method_name = "Shannon",
  x_label = "Shannon index",
  panel_tag = "A"
)

###############################################################################
# Figure 6B
###############################################################################

panel_b <- build_panel_ab(
  summary_df = ab_summary,
  stats_df = ab_stats,
  method_name = "sRMHI",
  x_label = "sRMHI",
  panel_tag = "B"
)

###############################################################################
# Figure 6C
###############################################################################
panel_c_summary <- read.csv(panel_c_summary_csv, stringsAsFactors = FALSE)

required_panel_c_columns <- c("Site", "Method", "Mean_AUC", "Mean_ACC")
missing_panel_c_columns <- setdiff(required_panel_c_columns, colnames(panel_c_summary))
if (length(missing_panel_c_columns) > 0) {
  stop(
    "Panel C summary is missing columns: ",
    paste(missing_panel_c_columns, collapse = ", "),
    call. = FALSE
  )
}

panel_c_data <- panel_c_summary %>%
  mutate(
    Method = case_when(
      grepl("WLI|sRMHI", Method, ignore.case = TRUE) ~ "sRMHI",
      grepl("Shannon", Method, ignore.case = TRUE) ~ "Shannon index",
      grepl("GMWI", Method, ignore.case = TRUE) ~ "GMWI",
      TRUE ~ Method
    )
  ) %>%
  filter(
    Site %in% site_display_order,
    Method %in% c("sRMHI", "Shannon index", "GMWI")
  ) %>%
  group_by(Site, Method) %>%
  summarise(
    Mean_AUC = mean(Mean_AUC, na.rm = TRUE),
    Mean_ACC = mean(Mean_ACC, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  complete(
    Site = site_display_order,
    Method = c("sRMHI", "Shannon index", "GMWI")
  ) %>%
  mutate(
    Site = factor(Site, levels = site_display_order),
    Method = factor(Method, levels = rev(c("sRMHI", "Shannon index", "GMWI")))
  )

panel_c_auc <- make_heatmap_panel(
  data = panel_c_data,
  metric = "Mean_AUC",
  title = "Mean AUC",
  show_x_labels = TRUE,
  tag = "C"
)

panel_c_acc <- make_heatmap_panel(
  data = panel_c_data,
  metric = "Mean_ACC",
  title = "Mean ACC",
  show_x_labels = TRUE
)

panel_c <- (panel_c_auc / panel_c_acc) +
  plot_layout(heights = c(1, 1), guides = "collect") &
  theme(legend.position = "right")

###############################################################################
# Figure 6D
###############################################################################
feature_data <- read.csv(feature_number_csv, stringsAsFactors = FALSE)

required_feature_columns <- c("site", "group", "mean_Features")
missing_feature_columns <- setdiff(required_feature_columns, colnames(feature_data))
if (length(missing_feature_columns) > 0) {
  stop(
    "Feature-number data are missing columns: ",
    paste(missing_feature_columns, collapse = ", "),
    call. = FALSE
  )
}

feature_data <- feature_data %>%
  mutate(
    group = case_when(
      grepl("GMWI", group, ignore.case = TRUE) ~ "GMWI2",
      grepl("Shannon", group, ignore.case = TRUE) ~ "Shannon",
      grepl("WLI|sRMHI", group, ignore.case = TRUE) ~ "sRMHI",
      TRUE ~ group
    ),
    site = factor(site, levels = site_display_order),
    group = factor(group, levels = c("GMWI2", "Shannon", "sRMHI"))
  ) %>%
  filter(!is.na(site), !is.na(group))

panel_d <- ggplot(
  feature_data,
  aes(x = site, y = mean_Features, group = group, color = group)
) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2.5) +
  scale_color_manual(values = feature_colors, drop = FALSE) +
  labs(
    x = NULL,
    y = "Number of features",
    color = NULL,
    tag = "D"
  ) +
  theme_bw(base_size = 10.5) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    panel.grid.minor = element_blank(),
    plot.tag = element_text(face = "bold", size = 16),
    plot.tag.position = c(-0.11, 1.08)
  )

###############################################################################
# Figure 6E
###############################################################################
panel_e_lookup <- tibble::tribble(
  ~Phenotype, ~Disease,
  "Health", "Healthy",
  "COVID-19", "COVID-19",
  "Coronavirus Disease 2019", "COVID-19",
  "Respiratory Tract Infectious Disorder", "RTID",
  "Cystic Fibrosis", "CF",
  "Latent Tuberculosis Infection", "LTBI",
  "Pneumonia", "Pneu",
  "Bronchiectasis", "BE",
  "Chronic Obstructive Pulmonary Disease", "COPD",
  "Asthma", "AS",
  "Tuberculosis", "TB",
  "Lung Cancer", "LC",
  "Laryngeal Carcinoma", "LC",
  "Non-small Cell Lung Carcinoma", "NSCLC",
  "Primary Ciliary Dyskinesia", "PCD",
  "Pulmonary Non-tuberculous Mycobacterial Infection", "NTM",
  "Atopic Asthma", "AA"
)

panel_e_order <- c(
  "Healthy", "COVID-19", "RTID", "CF", "LTBI", "Pneu", "BE", "COPD",
  "AS", "TB", "LC", "NSCLC", "PCD", "NTM", "AA"
)

panel_e_data <- score_data %>%
  filter(Body_Site == "Sputum") %>%
  left_join(panel_e_lookup, by = "Phenotype") %>%
  filter(!is.na(Disease)) %>%
  group_by(Run, Disease) %>%
  summarise(sRMHI = mean(sRMHI, na.rm = TRUE), .groups = "drop")

panel_e_counts <- panel_e_data %>%
  count(Disease, name = "N") %>%
  filter(N >= minimum_disease_n | Disease == "Healthy") %>%
  mutate(
    Order = match(Disease, panel_e_order),
    X_label = paste0(Disease, "\n(", N, ")")
  ) %>%
  filter(!is.na(Order)) %>%
  arrange(Order)

panel_e_data <- panel_e_data %>%
  semi_join(panel_e_counts, by = "Disease") %>%
  left_join(panel_e_counts %>% select(Disease, X_label, Order), by = "Disease")

present_e_order <- panel_e_counts %>%
  arrange(Order) %>%
  pull(X_label)

panel_e_data <- panel_e_data %>%
  mutate(
    Disease = factor(Disease, levels = panel_e_order),
    X_label = factor(X_label, levels = present_e_order)
  )

healthy_values <- panel_e_data %>%
  filter(Disease == "Healthy") %>%
  pull(sRMHI)

if (length(healthy_values) == 0) {
  stop("Healthy Sputum samples are required for panel E.", call. = FALSE)
}

panel_e_stats <- panel_e_data %>%
  filter(Disease != "Healthy") %>%
  group_by(Disease, X_label) %>%
  summarise(
    P_value = safe_wilcox(sRMHI, healthy_values),
    .groups = "drop"
  ) %>%
  mutate(Significance = significance_label(P_value))

e_y_min <- min(panel_e_data$sRMHI, na.rm = TRUE)
e_y_max <- max(panel_e_data$sRMHI, na.rm = TRUE)
e_y_range <- e_y_max - e_y_min
if (!is.finite(e_y_range) || e_y_range == 0) e_y_range <- 1

panel_e_stats <- panel_e_stats %>%
  mutate(y_position = e_y_max + 0.09 * e_y_range)

panel_e_fill <- setNames(
  ifelse(grepl("^Healthy", present_e_order), status_colors["Healthy"], status_colors["Non-healthy"]),
  present_e_order
)

panel_e <- ggplot(
  panel_e_data,
  aes(x = X_label, y = sRMHI, fill = X_label)
) +
  geom_hline(
    yintercept = median(healthy_values, na.rm = TRUE),
    linetype = "dashed",
    linewidth = 0.65,
    color = "#777777"
  ) +
  geom_violin(
    trim = FALSE,
    scale = "width",
    color = "black",
    linewidth = 0.45,
    alpha = 0.82
  ) +
  geom_boxplot(
    width = 0.15,
    fill = "white",
    color = "black",
    linewidth = 0.42,
    outlier.shape = NA
  ) +
  geom_text(
    data = panel_e_stats,
    aes(x = X_label, y = y_position, label = Significance),
    inherit.aes = FALSE,
    size = 3.2,
    fontface = "bold"
  ) +
  scale_fill_manual(values = panel_e_fill) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.16))) +
  labs(
    x = NULL,
    y = "sRMHI",
    tag = "E"
  ) +
  coord_cartesian(clip = "off") +
  theme_bw(base_size = 10.5) +
  theme(
    legend.position = "none",
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 8.4, color = "#111111"),
    axis.text.y = element_text(size = 9),
    axis.title.y = element_text(size = 10.5),
    plot.margin = margin(14, 5.5, 5.5, 5.5),
    plot.tag = element_text(face = "bold", size = 16),
    plot.tag.position = c(-0.055, 1.06)
  )

###############################################################################
# Figure 6 assembly and export
###############################################################################
top_row <- panel_a + panel_b + plot_layout(widths = c(1, 1))
middle_row <- panel_c + panel_d + plot_layout(widths = c(1.08, 1))

figure_6 <- top_row / middle_row / panel_e +
  plot_layout(heights = c(1.0, 1.18, 1.18))

print(figure_6)

ggsave(
  filename = output_pdf,
  plot = figure_6,
  width = 14,
  height = 14,
  units = "in"
)

ggsave(
  filename = output_png,
  plot = figure_6,
  width = 14,
  height = 14,
  units = "in",
  dpi = 600,
  bg = "white"
)

message("Figure 6 was saved to:")
message(output_pdf)
message(output_png)
