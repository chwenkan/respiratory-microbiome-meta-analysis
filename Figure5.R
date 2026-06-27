library(UpSetR)
library(VennDiagram) 
library(ggplot2)
library(dplyr)

###Fig5A
###upset-plot
all_merge_upset <- read.table("sputum_marker_upset2.csv",header = T,sep = ",",stringsAsFactors = FALSE,quote = "",check.names=FALSE,na.strings="")
all_merge_upset_list <- list(na.omit(all_merge_upset[,1]), na.omit(all_merge_upset[,2]), na.omit(all_merge_upset[,3]), na.omit(all_merge_upset[,4]), na.omit(all_merge_upset[,5]))   
names(all_merge_upset_list) <- colnames(all_merge_upset[1:5])    
upset(fromList(all_merge_upset_list),  
      nsets = 100,     
      nintersects = 40, 
      order.by = "freq", 
      keep.order = F, 
      mb.ratio = c(0.6,0.4)
)

##pie-plot
sales <- c(25, 31, 2)
brands <- c("Inconsistent","Consistent","Missing")
pct <- round(sales / sum(sales) * 100)
labels <- paste(brands, pct, "%", sep=" ")
"complete" = "#16a085",
"part"     = "grey60",
"other"    = "#f39c12"
my_colors <- c("#f39c12", "#16a085", "grey60")
pie(sales, 
    labels = labels,               
    col = my_colors,
    clockwise = TRUE,              
    radius = 1      
)


###Fig5B
df <- read.table("AUC_ACC_compare_paint.csv",header = T,sep = ",",stringsAsFactors = FALSE,quote = "",check.names=FALSE,na.strings="")

df$type <- factor(
  df$type,
  levels = c("Tuberculosis_Asthma",
             "Tuberculosis_Asthma_Control",
             "Disease_Control")
)

df$group <- factor(
  df$group,
  levels = c("Mean AUC", "Mean ACC")
)
p <- ggplot(df, aes(x = type, y = value, fill = group)) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65,
    #   color = "black",
    linewidth = 0.2
  ) +
  geom_text(
    aes(label = sprintf("%.2f", value)),
    position = position_dodge(width = 0.75),
    vjust = -0.35,
    size = 4
  ) +
  scale_fill_manual(
    values = c("Mean AUC" = "#3C5488", "Mean ACC" = "#B55D60")
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    expand = expansion(mult = c(0, 0.03))
  ) +
  labs(
    x = NULL,
    y = "Value",
    fill = NULL
  ) +
  theme_bw() +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.text.x = element_text(
      angle = 15,
      hjust = 1,
      color = "black"
    ),
    axis.text.y = element_text(color = "black"),
    axis.title.y = element_text(),
    legend.background = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  )

ggsave("AUC_ACC_paint_new2.pdf", p, width = 4.5, height = 3.5)

############TB vs AS################
###TB vs AS   random forest
#load package
library(readr)
library(dplyr)
library(phyloseq)
library(microbiome)
library(randomForest)
library(pROC)
ps.16s <- read_rds("ps.16s_0105_new7.rds") |>
  subset_samples(!is.na(Phenotype))
cc.study <- read_tsv("case_control_study_1112.txt")
cc.study1 <- cc.study[cc.study$Sequencing_Type == "16S", ]
##delect bad control(Table S2)
cc.study2 <- cc.study1[!cc.study1$study %in% c(
  "cc.study67", "cc.study11", "cc.study48", "cc.study5", "cc.study19"
), ]
## delect non-respiratory diseases
cc.study3 <- cc.study2[!cc.study2$Case %in% c(
  "Alcohol Abuse", "HIV Infection", "Granulomatosis with Polyangiitis",
  "Parkinsonian Disorder", "Rheumatoid Arthritis", "Heart Failure",
  "IGA Glomerulonephritis", "Membranous Glomerulonephritis",
  "Atopic Dermatitis", "Laryngopharyngeal Reflux",
  "Extremely Preterm Infant", "Immunoglobulin A Nephropathy",
  "Otitis Media", "Otitis Media With Effusion", "Atopy",
  "Diabetic Nephropathy", "Common Variable Immunodeficiency",
  "Gastroesophageal Reflux Disease"
), ]

marker_tab <- read.csv("marker_list_95_confirm_0129_LASSO.csv")

site <- "Sputum"
disease1 <- "Tuberculosis"
disease2 <- "Asthma"
RF_NTREE <- 500

prepare_clr <- function(counts, pseudocount = 0.5) {
  counts <- as.matrix(counts)
  storage.mode(counts) <- "double"
  counts <- counts + pseudocount
  gm <- exp(rowMeans(log(counts)))
  log(counts / gm)
}

## union of marker
marker_d1 <- marker_tab %>%
  filter(Disease == disease1, Body_Site == site) %>%
  pull(Taxa) %>%
  unique()

marker_d2 <- marker_tab %>%
  filter(Disease == disease2, Body_Site == site) %>%
  pull(Taxa) %>%
  unique()

marker_union <- union(marker_d1, marker_d2)

cat("N marker", disease1, "=", length(marker_d1), "\n")
cat("N marker", disease2, "=", length(marker_d2), "\n")
cat("N union markers =", length(marker_union), "\n")

if (length(marker_union) < 2) {
  stop("Marker union < 2 ")
}

cc.study_use <- cc.study3 %>%
  filter(
    Body_Site == site,
    Case %in% c(disease1, disease2)
  )

study_d1 <- cc.study_use %>%
  filter(Case == disease1) %>%
  pull(study) %>%
  unique()

study_d2 <- cc.study_use %>%
  filter(Case == disease2) %>%
  pull(study) %>%
  unique()

cat("N studies", disease1, "=", length(study_d1), "\n")
cat("N studies", disease2, "=", length(study_d2), "\n")

if (length(study_d1) < 1 || length(study_d2) < 1) {
  stop("no study")
}

build_two_disease_case_dataset <- function(
    disease1,
    disease2,
    site,
    ps.16s,
    cc.study_sub
) {
  list_otu <- list()
  study_all <- cc.study_sub %>%
    filter(Case %in% c(disease1, disease2), Body_Site == site) %>%
    pull(study) %>%
    unique()
  for (sid in study_all) {
    row_info <- cc.study_sub %>% filter(study == sid)
    if (nrow(row_info) == 0) next
    current_case <- row_info$Case[1]
    current_project <- row_info$Project_ID[1]
    runs <- microbiome::meta(ps.16s) %>%
      filter(
        Body_Site == site,
        Project_ID == current_project,
        Phenotype == current_case
      ) %>%
      pull(Run)
    if (length(runs) == 0) next
    ps_sub <- prune_samples(runs, ps.16s)
    otu_sub <- as.data.frame(t(as.matrix(otu_table(ps_sub))))
    meta_sub <- data.frame(sample_data(ps_sub), check.names = FALSE)
    otu_sub$StudyID <- sid
    otu_sub$Disease <- current_case
    otu_sub$Y <- ifelse(current_case == disease1, 1, 0)
    list_otu[[sid]] <- otu_sub
  }
  if (length(list_otu) == 0) {
    return(NULL)
  }
  full_data <- bind_rows(list_otu) %>% tidyr::replace_na(as.list(rep(0, ncol(bind_rows(list_otu)))))
  if (!all(c("StudyID", "Disease", "Y") %in% colnames(full_data))) {
    return(NULL)
  }
  X_counts <- full_data %>% select(-StudyID, -Disease, -Y)
  X_counts <- X_counts[, colSums(X_counts) > 0, drop = FALSE]
  if (ncol(X_counts) < 2) {
    return(NULL)
  }
  list(
    X_counts = X_counts,
    Y = full_data$Y,
    Disease = full_data$Disease,
    StudyID = full_data$StudyID,
    SampleInfo = full_data %>% select(StudyID, Disease, Y)
  )
}
dataset_obj <- build_two_disease_case_dataset(
  disease1 = disease1,
  disease2 = disease2,
  site = site,
  ps.16s = ps.16s,
  cc.study_sub = cc.study_use
)
if (is.null(dataset_obj)) {
  stop("Failed to construct the TB vs Asthma dataset")
}
X_counts_all <- dataset_obj$X_counts
Y_all <- dataset_obj$Y
Study_all <- dataset_obj$StudyID
Disease_all <- dataset_obj$Disease
cat("Total samples =", nrow(X_counts_all), "\n")
print(table(Disease_all))
print(table(Study_all, Disease_all))

features_use <- intersect(marker_union, colnames(X_counts_all))
cat("N usable union markers =", length(features_use), "\n")
if (length(features_use) < 2) {
  stop("marker < 2")
}
X_clr_all <- prepare_clr(X_counts_all)

##  Pairwise leave-one-out:
##  Each time, leave out 1 TB study + 1 Asthma study
study_pairs <- expand.grid(
  TB_Study = study_d1,
  Asthma_Study = study_d2,
  stringsAsFactors = FALSE
)

print(study_pairs)

##random forest
run_pair_loso_simple_rf <- function(
    X_clr_all,
    Y_all,
    Study_all,
    features,
    tb_study,
    asthma_study,
    ntree = 500
) {
  test_studies <- c(tb_study, asthma_study)
  test_idx <- which(Study_all %in% test_studies)
  train_idx <- which(!(Study_all %in% test_studies))
  X_train <- X_clr_all[train_idx, features, drop = FALSE]
  Y_train <- Y_all[train_idx]
  X_test <- X_clr_all[test_idx, features, drop = FALSE]
  Y_test <- Y_all[test_idx]
  Study_test <- Study_all[test_idx]
  if (length(unique(Y_train)) < 2 || length(unique(Y_test)) < 2) {
    return(data.frame(
      TB_Study = tb_study,
      Asthma_Study = asthma_study,
      N_Features = length(features),
      N_Train = length(Y_train),
      N_Test = length(Y_test),
      N_Test_TB = sum(Y_test == 1),
      N_Test_Asthma = sum(Y_test == 0),
      AUC = NA,
      Accuracy = NA,
      Balanced_Accuracy = NA
    ))
  }
  rf_model <- randomForest(
    x = X_train,
    y = factor(Y_train, levels = c("0", "1")),
    ntree = ntree
  )
  prob <- predict(rf_model, X_test, type = "prob")[, "1"]
  pred <- ifelse(prob >= 0.5, 1, 0)
  auc_val <- as.numeric(pROC::auc(Y_test, prob))
  acc_val <- mean(pred == Y_test)
  cm <- table(
    factor(pred, levels = c(0, 1)),
    factor(Y_test, levels = c(0, 1))
  )
  sens <- ifelse(cm[2, 2] + cm[1, 2] > 0,
                 cm[2, 2] / (cm[2, 2] + cm[1, 2]), NA)
  spec <- ifelse(cm[1, 1] + cm[2, 1] > 0,
                 cm[1, 1] / (cm[1, 1] + cm[2, 1]), NA)
  bal_acc <- mean(c(sens, spec), na.rm = TRUE)
  data.frame(
    TB_Study = tb_study,
    Asthma_Study = asthma_study,
    N_Features = length(features),
    N_Train = length(Y_train),
    N_Test = length(Y_test),
    N_Test_TB = sum(Y_test == 1),
    N_Test_Asthma = sum(Y_test == 0),
    AUC = auc_val,
    Accuracy = acc_val,
    Balanced_Accuracy = bal_acc
  )
}

pair_results <- vector("list", nrow(study_pairs))

for (i in seq_len(nrow(study_pairs))) {
  tb_study_i <- study_pairs$TB_Study[i]
  asthma_study_i <- study_pairs$Asthma_Study[i]
  
  cat("Running pair:", tb_study_i, "vs", asthma_study_i, "\n")
  
  pair_results[[i]] <- run_pair_loso_simple_rf(
    X_clr_all = X_clr_all,
    Y_all = Y_all,
    Study_all = Study_all,
    features = features_use,
    tb_study = tb_study_i,
    asthma_study = asthma_study_i,
    ntree = RF_NTREE
  )
}
pair_results_df <- bind_rows(pair_results)
print(pair_results_df)

summary_result <- pair_results_df %>%
  summarise(
    Disease_1 = disease1,
    Disease_2 = disease2,
    Body_Site = site,
    N_TB_Studies = length(unique(study_pairs$TB_Study)),
    N_Asthma_Studies = length(unique(study_pairs$Asthma_Study)),
    N_Pairs = n(),
    N_Features = first(N_Features),
    Mean_AUC = mean(AUC, na.rm = TRUE),
    SD_AUC = sd(AUC, na.rm = TRUE),
    Mean_Accuracy = mean(Accuracy, na.rm = TRUE),
    SD_Accuracy = sd(Accuracy, na.rm = TRUE),
    Mean_Balanced_Accuracy = mean(Balanced_Accuracy, na.rm = TRUE),
    SD_Balanced_Accuracy = sd(Balanced_Accuracy, na.rm = TRUE)
  )

print(summary_result)

write.csv(
  pair_results_df,
  "TB_vs_Asthma_Sputum_pair_leave_one_study_results.csv",
  row.names = FALSE
)
write.csv(
  summary_result,
  "TB_vs_Asthma_Sputum_pair_leave_one_study_summary.csv",
  row.names = FALSE
)
message("Done!")



################TB vs AS  vs Control############
######### TB vs AS  vs Control     random forest
set.seed(123)
target_site <- "Sputum"

## target study
get_target_studies <- function(disease_name, target_site = "Sputum") {
  if (disease_name == "Tuberculosis") {
    study_ids <- cc.study %>%
      filter(
        Case == "Tuberculosis",
        Sequencing_Type == "16S",
        Body_Site == target_site
      ) %>%
      pull(study)
    study_ids <- setdiff(study_ids, c("cc.study45", "cc.study67", "cc.study11"))
    
  } else if (disease_name == "Asthma") {
    study_ids <- cc.study %>%
      filter(
        Case == "Asthma",
        Sequencing_Type == "16S",
        Body_Site == target_site
      ) %>%
      pull(study)
    study_ids <- setdiff(study_ids, c("cc.study45"))
    
  } else {
    study_ids <- character(0)
  }
  
  unique(study_ids)
}

tb_studies <- get_target_studies("Tuberculosis", target_site)
asthma_studies <- get_target_studies("Asthma", target_site)
all_target_studies <- unique(c(tb_studies, asthma_studies))

cat("TB studies:", length(tb_studies), "\n")
print(tb_studies)
cat("Asthma studies:", length(asthma_studies), "\n")
print(asthma_studies)
cat("All target studies:", length(all_target_studies), "\n")

if (length(tb_studies) < 2 || length(asthma_studies) < 2) {
  stop("Insufficient number of sputum studies for TB or Asthma; pairwise pseudo-LOSO cannot be performed")
}

fixed_markers_tb <- marker_tab %>%
  filter(Disease == "Tuberculosis", Body_Site == target_site) %>%
  pull(Taxa) %>%
  unique()

fixed_markers_asthma <- marker_tab %>%
  filter(Disease == "Asthma", Body_Site == target_site) %>%
  pull(Taxa) %>%
  unique()

fixed_markers <- unique(c(fixed_markers_tb, fixed_markers_asthma))

cat("Fixed TB markers:", length(fixed_markers_tb), "\n")
cat("Fixed Asthma markers:", length(fixed_markers_asthma), "\n")
cat("Fixed union markers:", length(fixed_markers), "\n")

if (length(fixed_markers) < 5) {
  stop("Too few fixed markers; unable to continue the analysis")
}

fixed_marker_df <- data.frame(
  Taxa = fixed_markers,
  Marker_Source = ifelse(
    fixed_markers %in% fixed_markers_tb & fixed_markers %in% fixed_markers_asthma, "Both",
    ifelse(fixed_markers %in% fixed_markers_tb, "TB", "Asthma")
  )
)

test_pairs <- expand.grid(
  TB_Study = tb_studies,
  Asthma_Study = asthma_studies,
  stringsAsFactors = FALSE
)

cat("Total test pairs:", nrow(test_pairs), "\n")


get_ps_data <- function(study_ids) {
  if (length(study_ids) == 0) return(NULL)
  
  run_list <- list()
  
  for (sid in study_ids) {
    row_info <- cc.study %>% filter(study == sid)
    if (nrow(row_info) == 0) next
    
    current_case <- row_info$Case[1]
    current_control <- row_info$Control[1]
    current_project <- row_info$Project_ID[1]
    current_site <- row_info$Body_Site[1]
    
    runs <- microbiome::meta(ps.16s) %>%
      filter(
        Body_Site == current_site,
        Project_ID == current_project,
        Phenotype %in% c(current_case, current_control)
      ) %>%
      pull(Run)
    
    if (length(runs) == 0) next
    run_list[[sid]] <- runs
  }
  
  all_runs <- unique(unlist(run_list))
  if (length(all_runs) == 0) return(NULL)
  
  ps_sub <- prune_samples(all_runs, ps.16s)
  otu <- as.data.frame(t(as.matrix(otu_table(ps_sub))))
  
  return(list(
    otu = otu,
    runs = rownames(otu)
  ))
}


## Control / TB / Asthma
build_multiclass_label <- function(sample_ids, ps_obj) {
  meta_raw <- microbiome::meta(ps_obj) %>%
    filter(Run %in% sample_ids) %>%
    select(Run, Disease = Phenotype)
  
  meta_raw <- meta_raw[match(sample_ids, meta_raw$Run), ]
  
  y <- ifelse(meta_raw$Disease == "Tuberculosis", "TB",
              ifelse(meta_raw$Disease == "Asthma", "Asthma", "Control"))
  
  factor(y, levels = c("Control", "TB", "Asthma"))
}

calc_multiclass_metrics <- function(pred, truth) {
  pred <- factor(pred, levels = c("Control", "TB", "Asthma"))
  truth <- factor(truth, levels = c("Control", "TB", "Asthma"))
  
  cm <- table(Pred = pred, Truth = truth)
  all_classes <- c("Control", "TB", "Asthma")
  
  if (!all(all_classes %in% rownames(cm))) {
    missing_rows <- setdiff(all_classes, rownames(cm))
    for (mr in missing_rows) {
      cm <- rbind(cm, setNames(rep(0, ncol(cm)), colnames(cm)))
      rownames(cm)[nrow(cm)] <- mr
    }
  }
  
  if (!all(all_classes %in% colnames(cm))) {
    missing_cols <- setdiff(all_classes, colnames(cm))
    for (mc in missing_cols) {
      cm <- cbind(cm, rep(0, nrow(cm)))
      colnames(cm)[ncol(cm)] <- mc
    }
  }
  
  cm <- cm[all_classes, all_classes, drop = FALSE]
  
  overall_acc <- sum(diag(cm)) / sum(cm)
  
  recall_vec <- c()
  precision_vec <- c()
  f1_vec <- c()
  class_acc_vec <- c()
  
  for (cls in all_classes) {
    tp <- cm[cls, cls]
    fn <- sum(cm[, cls]) - tp
    fp <- sum(cm[cls, ]) - tp
    
    recall_i <- ifelse((tp + fn) == 0, NA, tp / (tp + fn))
    precision_i <- ifelse((tp + fp) == 0, NA, tp / (tp + fp))
    f1_i <- ifelse(
      is.na(recall_i) || is.na(precision_i) || (recall_i + precision_i) == 0,
      NA,
      2 * recall_i * precision_i / (recall_i + precision_i)
    )
    
    class_acc_i <- recall_i
    
    recall_vec[cls] <- recall_i
    precision_vec[cls] <- precision_i
    f1_vec[cls] <- f1_i
    class_acc_vec[cls] <- class_acc_i
  }
  
  list(
    confusion_matrix = cm,
    accuracy = overall_acc,
    macro_recall = mean(recall_vec, na.rm = TRUE),
    macro_precision = mean(precision_vec, na.rm = TRUE),
    macro_f1 = mean(f1_vec, na.rm = TRUE),
    class_accuracy_by_class = class_acc_vec,
    recall_by_class = recall_vec,
    precision_by_class = precision_vec,
    f1_by_class = f1_vec
  )
}

##pairwise pseudo-LOSO
pair_results_fixed <- list()
pair_confusions_fixed <- list()

for (i in seq_len(nrow(test_pairs))) {
  
  tb_test <- test_pairs$TB_Study[i]
  asthma_test <- test_pairs$Asthma_Study[i]
  
  test_studies <- c(tb_test, asthma_test)
  train_studies <- setdiff(all_target_studies, test_studies)
  
  cat("\n====================================================\n")
  cat("Pair", i, "\n")
  cat("Test TB study:", tb_test, "\n")
  cat("Test Asthma study:", asthma_test, "\n")
  cat("Train studies:", length(train_studies), "\n")
  
  train_data <- get_ps_data(train_studies)
  test_data  <- get_ps_data(test_studies)
  
  if (is.null(train_data) || is.null(test_data)) {
    cat("Skip: failed to load train/test data.\n")
    next
  }
  
  X_train_all <- prepare_clr(train_data$otu)
  X_test_all  <- prepare_clr(test_data$otu)
  
  valid_feats <- intersect(fixed_markers, intersect(colnames(X_train_all), colnames(X_test_all)))
  
  cat("Fixed valid markers:", length(valid_feats), "\n")
  
  if (length(valid_feats) < 5) {
    cat("Skip: too few valid markers after intersection.\n")
    next
  }
  
  X_train <- X_train_all[, valid_feats, drop = FALSE]
  X_test  <- X_test_all[, valid_feats, drop = FALSE]
  
  Y_train <- build_multiclass_label(rownames(X_train), ps.16s)
  Y_test  <- build_multiclass_label(rownames(X_test), ps.16s)
  
  cat("Train label counts:\n")
  print(table(Y_train))
  cat("Test label counts:\n")
  print(table(Y_test))
  
  if (length(unique(Y_train)) < 3) {
    cat("Skip: training set does not contain all 3 classes.\n")
    next
  }
  
  if (!all(c("TB", "Asthma") %in% unique(as.character(Y_test)))) {
    cat("Skip: test set missing TB or Asthma.\n")
    next
  }
  
 
  ## random forest
  rf_model <- randomForest(
    x = X_train,
    y = Y_train,
    ntree = 500,
    importance = TRUE
  )
  
  pred_test <- predict(rf_model, X_test, type = "class")
  prob_test <- predict(rf_model, X_test, type = "prob")
  
  prob_test <- prob_test[, levels(Y_test), drop = FALSE]
  
  metric_res <- calc_multiclass_metrics(pred_test, Y_test)
  
  roc_test <- pROC::multiclass.roc(
    response = Y_test,
    predictor = prob_test
  )
  
  multi_auc <- as.numeric(roc_test$auc)
  
  cat("Multiclass AUC:", round(multi_auc, 4), "\n")
  cat("Overall Accuracy:", round(metric_res$accuracy, 4), "\n")
  cat("Macro Recall:", round(metric_res$macro_recall, 4), "\n")
  cat("Macro Precision:", round(metric_res$macro_precision, 4), "\n")
  cat("Macro F1:", round(metric_res$macro_f1, 4), "\n")
  
  cat("Class Accuracy - Control:", round(metric_res$class_accuracy_by_class["Control"], 4), "\n")
  cat("Class Accuracy - TB:", round(metric_res$class_accuracy_by_class["TB"], 4), "\n")
  cat("Class Accuracy - Asthma:", round(metric_res$class_accuracy_by_class["Asthma"], 4), "\n")
  
  print(metric_res$confusion_matrix)
  pair_results_fixed[[length(pair_results_fixed) + 1]] <- data.frame(
    Pair_ID = i,
    Body_Site = target_site,
    TB_Test_Study = tb_test,
    Asthma_Test_Study = asthma_test,
    N_Train_Studies = length(train_studies),
    N_Test_Studies = length(test_studies),
    N_Fixed_Markers = length(valid_feats),
    
    Multiclass_AUC = multi_auc,
    Accuracy = metric_res$accuracy,
    Macro_Recall = metric_res$macro_recall,
    Macro_Precision = metric_res$macro_precision,
    Macro_F1 = metric_res$macro_f1,
    
    Class_Accuracy_Control = unname(metric_res$class_accuracy_by_class["Control"]),
    Class_Accuracy_TB = unname(metric_res$class_accuracy_by_class["TB"]),
    Class_Accuracy_Asthma = unname(metric_res$class_accuracy_by_class["Asthma"]),
    
    Recall_Control = unname(metric_res$recall_by_class["Control"]),
    Recall_TB = unname(metric_res$recall_by_class["TB"]),
    Recall_Asthma = unname(metric_res$recall_by_class["Asthma"]),
    
    Precision_Control = unname(metric_res$precision_by_class["Control"]),
    Precision_TB = unname(metric_res$precision_by_class["TB"]),
    Precision_Asthma = unname(metric_res$precision_by_class["Asthma"]),
    
    F1_Control = unname(metric_res$f1_by_class["Control"]),
    F1_TB = unname(metric_res$f1_by_class["TB"]),
    F1_Asthma = unname(metric_res$f1_by_class["Asthma"])
  )
  
  cm_df <- as.data.frame(metric_res$confusion_matrix)
  cm_df$Pair_ID <- i
  cm_df$TB_Test_Study <- tb_test
  cm_df$Asthma_Test_Study <- asthma_test
  pair_confusions_fixed[[length(pair_confusions_fixed) + 1]] <- cm_df
}

pair_result_fixed_df <- bind_rows(pair_results_fixed)
pair_confusion_fixed_df <- bind_rows(pair_confusions_fixed)

summary_pair_fixed_result <- pair_result_fixed_df %>%
  summarise(
    N_Pairs = n(),
    
    Mean_Fixed_Markers = mean(N_Fixed_Markers, na.rm = TRUE),
    SD_Fixed_Markers = sd(N_Fixed_Markers, na.rm = TRUE),
    
    Mean_Multiclass_AUC = mean(Multiclass_AUC, na.rm = TRUE),
    SD_Multiclass_AUC = sd(Multiclass_AUC, na.rm = TRUE),
    
    Mean_Accuracy = mean(Accuracy, na.rm = TRUE),
    SD_Accuracy = sd(Accuracy, na.rm = TRUE),
    
    Mean_Macro_Recall = mean(Macro_Recall, na.rm = TRUE),
    SD_Macro_Recall = sd(Macro_Recall, na.rm = TRUE),
    
    Mean_Macro_Precision = mean(Macro_Precision, na.rm = TRUE),
    SD_Macro_Precision = sd(Macro_Precision, na.rm = TRUE),
    
    Mean_Macro_F1 = mean(Macro_F1, na.rm = TRUE),
    SD_Macro_F1 = sd(Macro_F1, na.rm = TRUE),
    
    Mean_Class_Accuracy_Control = mean(Class_Accuracy_Control, na.rm = TRUE),
    SD_Class_Accuracy_Control = sd(Class_Accuracy_Control, na.rm = TRUE),
    
    Mean_Class_Accuracy_TB = mean(Class_Accuracy_TB, na.rm = TRUE),
    SD_Class_Accuracy_TB = sd(Class_Accuracy_TB, na.rm = TRUE),
    
    Mean_Class_Accuracy_Asthma = mean(Class_Accuracy_Asthma, na.rm = TRUE),
    SD_Class_Accuracy_Asthma = sd(Class_Accuracy_Asthma, na.rm = TRUE),
    
    Mean_F1_Control = mean(F1_Control, na.rm = TRUE),
    Mean_F1_TB = mean(F1_TB, na.rm = TRUE),
    Mean_F1_Asthma = mean(F1_Asthma, na.rm = TRUE)
  )

cat("\n================ Final Fixed-Marker Pseudo-LOSO Summary ================\n")
print(summary_pair_fixed_result)

write.csv(
  pair_result_fixed_df,
  "sputum_tb_asthma_pairwise_pseudo_loso_fixed_marker_detail.csv",
  row.names = FALSE
)

write.csv(
  summary_pair_fixed_result,
  "sputum_tb_asthma_pairwise_pseudo_loso_fixed_marker_summary.csv",
  row.names = FALSE
)
message("Done!")




############Disease vs Control################
######## Disease vs Control     random forest
site <- "Sputum"
disease_vec <- c("Tuberculosis", "Asthma")
RF_NTREE <- 500

marker_union <- marker_tab %>%
  filter(Disease %in% disease_vec, Body_Site == site) %>%
  pull(Taxa) %>%
  unique()
cat("N union markers =", length(marker_union), "\n")
if (length(marker_union) < 2) {
  stop("marker < 2")
}

cc.study_use <- cc.study3 %>%
  filter(
    Body_Site == site,
    Case %in% disease_vec
  )

tb_studies <- cc.study_use %>%
  filter(Case == "Tuberculosis") %>%
  pull(study) %>%
  unique()

asthma_studies <- cc.study_use %>%
  filter(Case == "Asthma") %>%
  pull(study) %>%
  unique()

cat("N TB studies =", length(tb_studies), "\n")
cat("N Asthma studies =", length(asthma_studies), "\n")

if (length(tb_studies) < 1 || length(asthma_studies) < 1) {
  stop("Insufficient number of TB or Asthma studies")
}

build_disease_vs_health_dataset <- function(
    disease_vec,
    site,
    ps.16s,
    cc.study_sub
) {
  list_otu <- list()
  study_all <- cc.study_sub %>%
    filter(Case %in% disease_vec, Body_Site == site) %>%
    pull(study) %>%
    unique()
  for (sid in study_all) {
    row_info <- cc.study_sub %>% filter(study == sid)
    if (nrow(row_info) == 0) next
    current_case <- row_info$Case[1]
    current_control <- row_info$Control[1]
    current_project <- row_info$Project_ID[1]
    runs <- microbiome::meta(ps.16s) %>%
      filter(
        Body_Site == site,
        Project_ID == current_project,
        Phenotype %in% c(current_case, current_control)
      ) %>%
      pull(Run)
    if (length(runs) == 0) next
    ps_sub <- prune_samples(runs, ps.16s)
    otu_sub <- as.data.frame(t(as.matrix(otu_table(ps_sub))))
    meta_sub <- data.frame(sample_data(ps_sub), check.names = FALSE)
    otu_sub$StudyID <- sid
    otu_sub$Project_ID <- current_project
    otu_sub$Phenotype <- meta_sub$Phenotype
    otu_sub$Disease_Group <- ifelse(meta_sub$Phenotype == current_case, "Disease", "Health")
    otu_sub$Y <- ifelse(meta_sub$Phenotype == current_case, 1, 0)
    list_otu[[sid]] <- otu_sub
  }
  if (length(list_otu) == 0) {
    return(NULL)
  }
  full_data <- bind_rows(list_otu) %>% replace(is.na(.), 0)
  if (!all(c("StudyID", "Project_ID", "Phenotype", "Disease_Group", "Y") %in% colnames(full_data))) {
    return(NULL)
  }
  X_counts <- full_data %>%
    select(-StudyID, -Project_ID, -Phenotype, -Disease_Group, -Y)
  X_counts <- X_counts[, colSums(X_counts) > 0, drop = FALSE]
  if (ncol(X_counts) < 2) {
    return(NULL)
  }
  list(
    X_counts = X_counts,
    Y = full_data$Y,
    StudyID = full_data$StudyID,
    Project_ID = full_data$Project_ID,
    Phenotype = full_data$Phenotype,
    Disease_Group = full_data$Disease_Group,
    SampleInfo = full_data %>%
      select(StudyID, Project_ID, Phenotype, Disease_Group, Y)
  )
}
dataset_obj <- build_disease_vs_health_dataset(
  disease_vec = disease_vec,
  site = site,
  ps.16s = ps.16s,
  cc.study_sub = cc.study_use
)
if (is.null(dataset_obj)) {
  stop("Failed to construct the TB vs Asthma dataset")
}
X_counts_all <- dataset_obj$X_counts
Y_all <- dataset_obj$Y
Study_all <- dataset_obj$StudyID
Project_all <- dataset_obj$Project_ID
Disease_group_all <- dataset_obj$Disease_Group
cat("Total samples =", nrow(X_counts_all), "\n")
print(table(Disease_group_all))
print(table(Study_all, Disease_group_all))

features_use <- intersect(marker_union, colnames(X_counts_all))
cat("N usable markers =", length(features_use), "\n")

if (length(features_use) < 2) {
  stop("marker < 2")
}

X_clr_all <- prepare_clr(X_counts_all)

## Each time, leave out:
## - 1 TB study
## - 1 Asthma study
## The Healthy samples in the test set are from the projects corresponding to these two studies
study_pairs <- expand.grid(
  TB_Study = tb_studies,
  Asthma_Study = asthma_studies,
  stringsAsFactors = FALSE
)
print(study_pairs)

## random forest
run_pair_leaveout_disease_vs_health <- function(
    X_clr_all,
    Y_all,
    Study_all,
    Project_all,
    cc.study_sub,
    features,
    tb_study,
    asthma_study,
    ntree = 500
) {
  test_studies <- c(tb_study, asthma_study)
  test_projects <- cc.study_sub %>%
    filter(study %in% test_studies) %>%
    pull(Project_ID) %>%
    unique()
  test_idx <- which(
    (Study_all %in% test_studies) |
      (Y_all == 0 & Project_all %in% test_projects)
  )
  train_idx <- setdiff(seq_len(nrow(X_clr_all)), test_idx)
  X_train <- X_clr_all[train_idx, features, drop = FALSE]
  Y_train <- Y_all[train_idx]
  X_test <- X_clr_all[test_idx, features, drop = FALSE]
  Y_test <- Y_all[test_idx]
  if (length(unique(Y_train)) < 2 || length(unique(Y_test)) < 2) {
    return(data.frame(
      TB_Study = tb_study,
      Asthma_Study = asthma_study,
      N_Features = length(features),
      N_Train = length(Y_train),
      N_Test = length(Y_test),
      N_Test_Disease = sum(Y_test == 1),
      N_Test_Health = sum(Y_test == 0),
      AUC = NA,
      Accuracy = NA,
      Balanced_Accuracy = NA
    ))
  }
  rf_model <- randomForest(
    x = X_train,
    y = factor(Y_train, levels = c("0", "1")),
    ntree = ntree
  )
  prob <- predict(rf_model, X_test, type = "prob")[, "1"]
  pred <- ifelse(prob >= 0.5, 1, 0)
  auc_val <- as.numeric(pROC::auc(Y_test, prob))
  acc_val <- mean(pred == Y_test)
  cm <- table(
    factor(pred, levels = c(0, 1)),
    factor(Y_test, levels = c(0, 1))
  )
  sens <- ifelse(cm[2, 2] + cm[1, 2] > 0,
                 cm[2, 2] / (cm[2, 2] + cm[1, 2]), NA)
  spec <- ifelse(cm[1, 1] + cm[2, 1] > 0,
                 cm[1, 1] / (cm[1, 1] + cm[2, 1]), NA)
  bal_acc <- mean(c(sens, spec), na.rm = TRUE)
  data.frame(
    TB_Study = tb_study,
    Asthma_Study = asthma_study,
    N_Features = length(features),
    N_Train = length(Y_train),
    N_Test = length(Y_test),
    N_Test_Disease = sum(Y_test == 1),
    N_Test_Health = sum(Y_test == 0),
    AUC = auc_val,
    Accuracy = acc_val,
    Balanced_Accuracy = bal_acc
  )
}

pair_results <- vector("list", nrow(study_pairs))

for (i in seq_len(nrow(study_pairs))) {
  tb_study_i <- study_pairs$TB_Study[i]
  asthma_study_i <- study_pairs$Asthma_Study[i]
  
  cat("Running pair:", tb_study_i, "+", asthma_study_i, "\n")
  
  pair_results[[i]] <- run_pair_leaveout_disease_vs_health(
    X_clr_all = X_clr_all,
    Y_all = Y_all,
    Study_all = Study_all,
    Project_all = Project_all,
    cc.study_sub = cc.study_use,
    features = features_use,
    tb_study = tb_study_i,
    asthma_study = asthma_study_i,
    ntree = RF_NTREE
  )
}

pair_results_df <- bind_rows(pair_results)

print(pair_results_df)

summary_result <- pair_results_df %>%
  summarise(
    Body_Site = site,
    Disease_Set = paste(disease_vec, collapse = "_plus_"),
    N_TB_Studies = length(unique(study_pairs$TB_Study)),
    N_Asthma_Studies = length(unique(study_pairs$Asthma_Study)),
    N_Pairs = n(),
    N_Features = first(N_Features),
    Mean_AUC = mean(AUC, na.rm = TRUE),
    SD_AUC = sd(AUC, na.rm = TRUE),
    Mean_Accuracy = mean(Accuracy, na.rm = TRUE),
    SD_Accuracy = sd(Accuracy, na.rm = TRUE),
    Mean_Balanced_Accuracy = mean(Balanced_Accuracy, na.rm = TRUE),
    SD_Balanced_Accuracy = sd(Balanced_Accuracy, na.rm = TRUE)
  )

print(summary_result)

write.csv(
  pair_results_df,
  "TB_Asthma_vs_Health_Sputum_pair_leaveout_results.csv",
  row.names = FALSE
)
write.csv(
  summary_result,
  "TB_Asthma_vs_Health_Sputum_pair_leaveout_summary.csv",
  row.names = FALSE
)
message("Done!")




