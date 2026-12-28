# Figure 3
# Packages referenced (including embedded helpers): ANCOMBC, dplyr, pROC, phyloseq, scales, tibble, tidyr, tidyverse, vegan.

options(stringsAsFactors = FALSE)
Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
RAW_DIR <- normalizePath("data/raw", mustWork=FALSE)
PROCESSED_DIR <- "data/processed"
FIGURE_DIR <- "figures"
for (d in c(PROCESSED_DIR, FIGURE_DIR, "data/models", "logs"))
  dir.create(d, recursive=TRUE, showWarnings=FALSE)
raw_file <- function(name) {
  p <- file.path(RAW_DIR,name)
  if(!file.exists(p)) stop("Required original input missing: ",p,call.=FALSE)
  normalizePath(p,mustWork=TRUE)
}
write_table <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  utils::write.csv(as.data.frame(x),path,row.names=FALSE,na="")
}
mean_finite <- function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
read_final_ps <- function(path=raw_file("ps.16s_261029.rds"), genus=TRUE) {
  ps <- readRDS(path)
  if(!inherits(ps,"phyloseq")) stop("Expected a phyloseq object: ",path)
  m <- as(phyloseq::sample_data(ps),"data.frame")
  needed <- c("Project_ID","Body_Site","Phenotype")
  if(!all(needed %in% names(m))) stop("Missing metadata: ",paste(setdiff(needed,names(m)),collapse=", "))
  if(phyloseq::nsamples(ps)!=39841L || length(unique(na.omit(m$Project_ID)))!=325L)
    stop("Wrong final dataset snapshot: expected 39,841 samples and 325 projects. Check the cleaned, deduplicated RDS.")
  if(!genus) return(ps)
  x <- as(phyloseq::otu_table(ps),"matrix")
  if(!phyloseq::taxa_are_rows(ps)) x <- t(x)
  if(any(!is.finite(x)) || any(x<0) || any(abs(x-round(x))>1e-6))
    stop("The final input must contain nonnegative integer counts")
  if(!"Genus" %in% phyloseq::rank_names(ps))
    stop("Genus taxonomy is required for this workflow")
  tx <- as(phyloseq::tax_table(ps),"matrix")
  g <- trimws(as.character(tx[rownames(x),"Genus"]))
  ok <- !is.na(g)&nzchar(g)&!tolower(g)%in%c("na","unknown","unclassified")
  if(!all(ok)) message("Excluding ",sum(!ok)," rows without identifiable genus labels")
  if(all(ok)&&!anyDuplicated(g)&&identical(rownames(x),g)) return(ps)
  x <- rowsum(x[ok,,drop=FALSE],g[ok],reorder=FALSE)
  if(!nrow(x)||any(colSums(x)<=0)) stop("Empty genus profiles after genus aggregation")
  tt <- matrix(rownames(x),ncol=1,dimnames=list(rownames(x),"Genus"))
  phyloseq::phyloseq(phyloseq::otu_table(x,taxa_are_rows=TRUE),
    phyloseq::tax_table(tt),phyloseq::sample_data(m[colnames(x),,drop=FALSE]))
}
counts_metadata <- function(ps) {
  x <- as(phyloseq::otu_table(ps),"matrix")
  if(!phyloseq::taxa_are_rows(ps)) x <- t(x)
  m <- as(phyloseq::sample_data(ps),"data.frame")
  m$sample_id <- rownames(m)
  stopifnot(!anyDuplicated(m$sample_id),all(m$sample_id%in%colnames(x)),!anyDuplicated(rownames(x)))
  list(counts=x,meta=m)
}
read_project_classification <- function(path=raw_file("nine_combos_project_classification_261029.csv")) {
  needed <- c("Combo","Disease","Body_Site","Project_ID","control_phenotypes")
  for(enc in c("UTF-8-BOM","GB18030")) {
    tab <- tryCatch(suppressWarnings(utils::read.csv(path,check.names=FALSE,
                       fileEncoding=enc,colClasses="character")),error=function(e) NULL)
    if(!is.null(tab)&&all(needed%in%names(tab))&&nrow(tab)>0&&all(stats::complete.cases(tab[,needed])))
      return(tab[,needed,drop=FALSE])
  }
  lines <- readLines(path,encoding="bytes",warn=FALSE)
  fields <- strsplit(lines,",",fixed=TRUE)
  if(any(lengths(fields)<12L)) stop("Cannot parse classification CSV; export its five required fields as a clean UTF-8 CSV")
  txt <- paste(vapply(fields,function(x) paste(x[seq_len(12)],collapse=","),character(1)),collapse="\n")
  tab <- utils::read.csv(text=txt,check.names=FALSE,colClasses="character")
  if(!all(needed%in%names(tab))) stop("Missing required classification fields")
  tab[,needed,drop=FALSE]
}
load_case_control_cohorts <- function(ps=read_final_ps()) {
  obj <- counts_metadata(ps); m <- obj$meta; x <- obj$counts
  final <- utils::read.csv(raw_file("final_disease_site_counts_261029.csv"),
             check.names=FALSE,fileEncoding="UTF-8-BOM")
  needed <- c("Combo","Disease","Body_Site","retained_projects","include_3plus","projects_remaining")
  if(!all(needed%in%names(final))) stop("Missing fields in final disease-site inventory: ",paste(setdiff(needed,names(final)),collapse=", "))
  final <- final[as.logical(final$include_3plus)&final$projects_remaining>=3,,drop=FALSE]
  if(nrow(final)!=6L) stop("Expected exactly six eligible disease-site combinations")
  retained <- dplyr::bind_rows(lapply(seq_len(nrow(final)),function(i) {
    z <- final[i,]; data.frame(Combo=z$Combo,Disease=z$Disease,Body_Site=z$Body_Site,
      Project_ID=trimws(strsplit(as.character(z$retained_projects),";",fixed=TRUE)[[1]]))
  }))
  cl <- read_project_classification()
  projects <- dplyr::inner_join(retained,cl,by=c("Combo","Disease","Body_Site","Project_ID"))
  stopifnot(nrow(projects)==nrow(retained),!anyDuplicated(projects[c("Combo","Project_ID")]))
  cases <- list(Asthma="Asthma",COPD="Chronic Obstructive Pulmonary Disease",
    `COVID-19`="COVID-19",CRS=c("Chronic Rhinosinusitis","Chronic Rhinosinusitis without Nasal Polyps"),
    Rhinosinusitis=c("Chronic Rhinosinusitis","Chronic Rhinosinusitis without Nasal Polyps"),Tuberculosis="Tuberculosis")
  samples <- dplyr::bind_rows(lapply(seq_len(nrow(projects)),function(i) {
    z<-projects[i,]; ca<-cases[[as.character(z$Disease)]]
    co<-trimws(strsplit(as.character(z$control_phenotypes),";",fixed=TRUE)[[1]])
    if(!length(ca)||!length(co)||anyNA(co)||any(!nzchar(co))||length(intersect(ca,co)))
      stop("Ambiguous case/control definitions: ",z$Combo," / ",z$Project_ID)
    ix <- which(m$Project_ID==z$Project_ID & m$Body_Site==z$Body_Site & m$Phenotype%in%c(ca,co))
    a <- m[ix,,drop=FALSE]
    a$Combo <- as.character(z$Combo); a$disease <- if(z$Disease=="CRS") "Rhinosinusitis" else as.character(z$Disease)
    a$study <- as.character(z$Project_ID); a$group <- ifelse(a$Phenotype%in%ca,"case","control")
    if(!setequal(unique(a$group),c("case","control"))) stop("No complete case-control group: ",z$Combo," / ",z$Project_ID)
    a
  }))
  samples <- dplyr::distinct(samples,Combo,study,sample_id,.keep_all=TRUE)
  stopifnot(all(samples$sample_id%in%colnames(x)),!anyDuplicated(samples[c("Combo","study","sample_id")]))
  plan <- dplyr::summarise(dplyr::group_by(samples,Combo,disease,Body_Site),
    studies=list(sort(unique(study),method="radix")),n_studies=dplyr::n_distinct(study),n_samples=dplyr::n(),.groups="drop")
  plan <- dplyr::arrange(plan,disease,Body_Site)
  stopifnot(nrow(plan)==6L,all(plan$n_studies>=3L))
  list(counts=x,meta=m,samples=samples,plan=plan,projects=projects)
}
ANCOM_STRUCTURAL_ZERO <- identical(Sys.getenv("ANCOM_STRUCTURAL_ZERO","FALSE"),"TRUE")
MIN_MEAN_RA <- as.numeric(Sys.getenv("ANCOM_MIN_MEAN_RA","0.00001"))
if(!is.finite(MIN_MEAN_RA)||MIN_MEAN_RA<0) stop("Invalid ANCOM_MIN_MEAN_RA")
ancom_effects <- function(x,group,min_ra=MIN_MEAN_RA) {
  x <- round(as.matrix(x)); group <- factor(group,levels=c("control","case"))
  empty <- tibble::tibble(taxon=character(),effect=numeric(),p_value=numeric(),q_value=numeric())
  if(ncol(x)!=length(group)||anyNA(group)||length(unique(group))<2L) stop("Invalid case-control comparison")
  if(any(!is.finite(x))||any(x<0)||any(colSums(x)<=0)) stop("Invalid ANCOM-BC2 input counts")
  keep <- rowMeans(x>0)>=.10 & rowMeans(sweep(x,2,colSums(x),"/"))>=min_ra
  x <- x[keep,,drop=FALSE]
  if(nrow(x)) x<-x[apply(x,1,stats::var)>0,,drop=FALSE]
  if(nrow(x)<2L) return(empty)
  md <- data.frame(group=group,row.names=colnames(x))
  fit <- ANCOMBC::ancombc2(phyloseq::phyloseq(phyloseq::otu_table(x,taxa_are_rows=TRUE),phyloseq::sample_data(md)),
    tax_level=NULL,assay_name="counts",fix_formula="group",p_adj_method="BH",prv_cut=.10,lib_cut=0,s0_perc=.05,
    group="group",struc_zero=ANCOM_STRUCTURAL_ZERO,pseudo_sens=TRUE,neg_lb=TRUE,alpha=.05,n_cl=1,
    global=FALSE,pairwise=FALSE,dunnet=FALSE,trend=FALSE,verbose=FALSE)
  r <- as.data.frame(fit$res,check.names=FALSE)
  col <- function(pre) {
    v <- grep(paste0("^",pre,"_.*groupcase$"),names(r),value=TRUE)
    if(length(v)!=1L) stop("Unexpected ANCOM-BC2 coefficient: ",pre)
    v[[1]]
  }
  tibble::tibble(taxon=as.character(r$taxon),effect=as.numeric(r[[col("lfc")]]),
    p_value=as.numeric(r[[col("p")]]),q_value=as.numeric(r[[col("q")]]))
}
clr_profiles <- function(counts,ids,reference=rownames(counts)) {
  stopifnot(all(ids%in%colnames(counts)),all(reference%in%rownames(counts)),length(reference)>0)
  z<-log(counts[,ids,drop=FALSE]+.5)
  t(sweep(z,2,colMeans(z[reference,,drop=FALSE]),"-"))
}
auc_binary <- function(y,p) {
  if(length(unique(y))!=2L||any(!is.finite(p))) return(NA_real_)
  as.numeric(pROC::auc(pROC::roc(as.integer(y),p,levels=c(0,1),direction="<",quiet=TRUE)))
}
pstar <- function(p) ifelse(is.na(p),"NA",ifelse(p<.001,"***",ifelse(p<.01,"**",ifelse(p<.05,"*","ns"))))
###Fig3A
library(phyloseq)
library(ANCOMBC)
library(tidyverse)
library(vegan)
library(scales)
set.seed(20261106)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)

ps3 <- read_final_ps()
stopifnot(inherits(ps3, "phyloseq"), phyloseq::nsamples(ps3) == 39841L)
stopifnot("Project_ID" %in% colnames(as(phyloseq::sample_data(ps3), "data.frame")))
stopifnot(dplyr::n_distinct(as(phyloseq::sample_data(ps3), "data.frame")$Project_ID) == 325L)
if ("Genus" %in% phyloseq::rank_names(ps3)) {
  tmp_genus <- as.character(phyloseq::tax_table(ps3)[, "Genus"])
  if (anyDuplicated(tmp_genus)) {
    ps3 <- phyloseq::subset_taxa(ps3, !is.na(Genus) & Genus != "")
    ps3 <- phyloseq::tax_glom(ps3, taxrank = "Genus", NArm = TRUE)
    phyloseq::taxa_names(ps3) <- make.unique(as.character(phyloseq::tax_table(ps3)[, "Genus"]))
  }
}
counts3 <- as(phyloseq::otu_table(ps3), "matrix")
if (!phyloseq::taxa_are_rows(ps3)) counts3 <- t(counts3)
meta3 <- data.frame(as(phyloseq::sample_data(ps3), "data.frame"), check.names = FALSE) %>%
  tibble::rownames_to_column("sample_id")
if ("Run" %in% names(meta3)) {
  meta3$sample_id <- ifelse(meta3$Run %in% colnames(counts3),
                           as.character(meta3$Run), meta3$sample_id)
}
cohort3 <- load_case_control_cohorts(ps3)
samples3 <- cohort3$samples
plan3 <- cohort3$plan %>% select(Combo,disease,Body_Site,n_studies,n_samples)
write_table(plan3,"data/processed/Figure3_analysis_plan.csv")

r2_list3 <- list()
for (cmb in unique(samples3$Combo)) {
  sm <- samples3 %>% filter(Combo == cmb) %>% arrange(sample_id)
  if (n_distinct(sm$study) < 3 || n_distinct(sm$group) < 2) next
  x <- counts3[, sm$sample_id, drop = FALSE]
  depth <- colSums(x)
  if (any(depth <= 0)) stop("Zero-depth samples in ", cmb)
  x <- sweep(x, 2, depth, "/")
  x <- x[rowSums(x) > 0, , drop = FALSE]
  md <- data.frame(study = factor(sm$study), group = factor(sm$group, levels = c("control", "case")),
                   row.names = sm$sample_id)
  d <- vegan::vegdist(t(x), method = "bray")
  fit <- vegan::adonis2(d ~ study + group, data = md, by = "margin", permutations = 999)
  r2_list3[[cmb]] <- tibble(Combo = cmb, Effect = c("Project", "Case-Control"),
    R2 = as.numeric(fit[c("study", "group"), "R2"]),
    P_value = as.numeric(fit[c("study", "group"), "Pr(>F)"]))
}
a <- bind_rows(r2_list3) %>% mutate(Q = p.adjust(P_value, method = "BH"))
stopifnot(nrow(a) > 0)
write.csv(a, "data/processed/Figure3A_computed_PERMANOVA.csv", row.names = FALSE)
a$Effect <- factor(a$Effect, levels = c("Project", "Case-Control"))
pA <- ggplot(a, aes(x = Combo, y = 100 * R2, fill = Effect)) +
  geom_col(position = position_dodge(0.72), width = 0.63) +
  scale_fill_manual(values = c("Project" = "#2E6EA5", "Case-Control" = "#3C9E8F")) +
  labs(x = NULL, y = expression(R^2 ~ "(%)"), fill = NULL) +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom")
print(pA)
ggsave("figures/Figure3A.pdf", pA, width = 9, height = 4.5)

###Fig3B
studies3 <- samples3 %>% distinct(Combo, study)
profile_list3 <- list()
for (i in seq_len(nrow(studies3))) {
  z <- studies3[i, ]
  for (grp in c("case", "control")) {
    ids <- samples3$sample_id[samples3$Combo == z$Combo & samples3$study == z$study & samples3$group == grp]
    if (!length(ids)) next
    x <- counts3[, ids, drop = FALSE]
    x <- sweep(x, 2, colSums(x), "/")
    profile_list3[[length(profile_list3) + 1]] <- tibble(
      Combo = as.character(z$Combo), study = as.character(z$study), Group = grp,
      Taxa = rownames(x), mean_abundance = rowMeans(x))
  }
}
profiles3 <- bind_rows(profile_list3)
write.csv(profiles3, "data/processed/Figure3_BC_study_group_mean_abundance.csv", row.names = FALSE)
pair_list3 <- list()
for (cmb in unique(studies3$Combo)) {
  study_ids <- sort(unique(studies3$study[studies3$Combo == cmb]))
  pairs <- list()
  for (sid in study_ids) pairs[[length(pairs) + 1]] <- list(sid, sid, "Case-Control", "case", "control")
  if (length(study_ids) >= 2) {
    for (p in combn(study_ids, 2, simplify = FALSE)) {
      pairs[[length(pairs) + 1]] <- list(p[1], p[2], "Case-Case", "case", "case")
      pairs[[length(pairs) + 1]] <- list(p[1], p[2], "Control-Control", "control", "control")
    }
  }
  for (j in seq_along(pairs)) {
    z <- pairs[[j]]
    x <- profiles3 %>% filter(Combo == cmb, study == z[[1]], Group == z[[4]]) %>%
      select(Taxa, x = mean_abundance)
    y <- profiles3 %>% filter(Combo == cmb, study == z[[2]], Group == z[[5]]) %>%
      select(Taxa, y = mean_abundance)
    if (!nrow(x) || !nrow(y)) next
    x5 <- x %>% arrange(desc(x), Taxa) %>% slice_head(n = 5) %>% pull(Taxa)
    y5 <- y %>% arrange(desc(y), Taxa) %>% slice_head(n = 5) %>% pull(Taxa)
    J <- length(intersect(x5, y5)) / length(union(x5, y5))
    xy <- full_join(x, y, by = "Taxa") %>% mutate(x = replace_na(x, 0), y = replace_na(y, 0)) %>%
      filter(x > 0 | y > 0)
    rho <- if (nrow(xy) >= 5 && sd(xy$x) > 0 && sd(xy$y) > 0)
      cor(xy$x, xy$y, method = "spearman") else NA_real_
    pair_list3[[length(pair_list3) + 1]] <- tibble(Combo = cmb,
      Study_1 = as.character(z[[1]]), Study_2 = as.character(z[[2]]),
      Comparison = z[[3]], Jaccard = J, Spearman = rho)
  }
}
pairs3 <- bind_rows(pair_list3)
write.csv(pairs3, "data/processed/Figure3_BC_pairwise_values.csv", row.names = FALSE)
comparison_levels3 <- c("Case-Control", "Case-Case", "Control-Control")
pB <- ggplot(pairs3, aes(x = Combo, y = Jaccard, color = Comparison)) +
  stat_summary(fun = mean, geom = "point", position = position_dodge(0.6), size = 2.6) +
  stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1), geom = "errorbar",
               position = position_dodge(0.6), width = 0.15) +
  scale_color_manual(values = c("Case-Control" = "#6C7BD0", "Case-Case" = "#E8733A",
                                "Control-Control" = "#3C9E8F")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = NULL, y = "Mean Jaccard similarity (top 5 genera)", color = NULL) +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom")
print(pB)
ggsave("figures/Figure3B.pdf", pB, width = 9, height = 4.5)

###Fig3C
pC <- ggplot(pairs3, aes(x = Combo, y = Spearman, color = Comparison)) +
  stat_summary(fun = mean, geom = "point", position = position_dodge(0.6), size = 2.6, na.rm = TRUE) +
  stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1), geom = "errorbar",
               position = position_dodge(0.6), width = 0.15, na.rm = TRUE) +
  scale_color_manual(values = c("Case-Control" = "#6C7BD0", "Case-Case" = "#E8733A",
                                "Control-Control" = "#3C9E8F")) +
  coord_cartesian(ylim = c(-1, 1)) +
  labs(x = NULL, y = "Mean Spearman correlation", color = NULL) +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom")
print(pC)
ggsave("figures/Figure3C.pdf", pC, width = 9, height = 4.5)

###Fig3D
marker_results3 <- list()
for (i in seq_len(nrow(studies3))) {
  z <- studies3[i, ]
  sm <- samples3 %>% filter(Combo == z$Combo, study == z$study) %>% arrange(sample_id)
  if (n_distinct(sm$group) < 2) next
  rr <- ancom_effects(counts3[,sm$sample_id,drop=FALSE],sm$group)
  marker_results3[[length(marker_results3)+1L]] <- tibble(
    Combo=as.character(z$Combo),study=as.character(z$study),Taxa=rr$taxon,
    lfc=rr$effect,p_value=rr$p_value,qvalue_BH=rr$q_value)
}
marker3 <- bind_rows(marker_results3)
stopifnot(nrow(marker3) > 0, !anyDuplicated(marker3[c("Combo", "study", "Taxa")]))
write.csv(marker3, "data/processed/Figure3_study_ANCOMBC2_all.csv", row.names = FALSE)

freq3 <- marker3 %>% filter(is.finite(qvalue_BH), qvalue_BH < 0.1) %>%
  distinct(Combo, study, Taxa) %>% count(Taxa, name = "N_sig") %>%
  arrange(desc(N_sig), Taxa) %>% slice_head(n = 50)
stopifnot(nrow(freq3) > 0)
top_taxa3 <- freq3$Taxa
study_key3 <- samples3 %>% distinct(Combo, study)
d_grid3 <- tidyr::crossing(study_key3, Taxa = top_taxa3) %>%
  left_join(marker3, by = c("Combo", "study", "Taxa"))
det3 <- list()
for (i in seq_len(nrow(study_key3))) {
  z <- study_key3[i, ]
  ids <- samples3$sample_id[samples3$Combo == z$Combo & samples3$study == z$study]
  present <- top_taxa3 %in% rownames(counts3)
  observed <- rep(FALSE, length(top_taxa3))
  observed[present] <- rowSums(counts3[top_taxa3[present], ids, drop = FALSE] > 0) > 0
  det3[[i]] <- tibble(Combo = as.character(z$Combo), study = as.character(z$study),
                      Taxa = top_taxa3, Detected = observed)
}
d_grid3 <- d_grid3 %>% left_join(bind_rows(det3), by = c("Combo", "study", "Taxa")) %>%
  mutate(Significant = Detected & is.finite(qvalue_BH) & qvalue_BH < 0.1,
         study_label = paste(Combo, study, sep = " | "),
         Taxa = factor(Taxa, levels = rev(top_taxa3)))
write.csv(d_grid3, "data/processed/Figure3D_marker_directions.csv", row.names = FALSE)
pD <- ggplot(d_grid3, aes(x = study_label, y = Taxa, fill = lfc)) +
  geom_tile(color = "#F2F2F2", linewidth = 0.25) +
  geom_point(data = d_grid3 %>% filter(Significant), color = "black", size = 0.45) +
  geom_text(data = d_grid3 %>% filter(!Detected), aes(label = "×"), size = 2.8) +
  facet_grid(~ Combo, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#0E5080", mid = "white", high = "#B2182B", midpoint = 0,
                       na.value = "white") +
  labs(x = NULL, y = NULL, fill = "ANCOM-BC2\nlog fold change") +
  theme_bw(base_size = 8) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_text(face = "italic", size = 6), panel.grid = element_blank())
print(pD)
ggsave("figures/Figure3D.pdf", pD, width = 16, height = 10)

###Fig3E
n_studies3 <- samples3 %>% distinct(Combo, study) %>% count(Combo, name = "N_studies")
candidate3 <- marker3 %>% filter(is.finite(qvalue_BH),qvalue_BH < .10,is.finite(lfc),lfc!=0) %>% distinct(Combo,Taxa)
e_detail3 <- marker3 %>% semi_join(candidate3,by=c("Combo","Taxa")) %>% filter(is.finite(lfc), lfc != 0) %>%
  group_by(Combo, Taxa) %>% summarise(
    N_present = n_distinct(study), N_positive = sum(lfc > 0),
    N_negative = sum(lfc < 0), .groups = "drop") %>%
  left_join(n_studies3, by = "Combo") %>%
  mutate(Category = case_when(
    N_positive > 0 & N_negative > 0 ~ "Inconsistent",
    N_present < N_studies ~ "Missing",
    TRUE ~ "Consistent"))
write.csv(e_detail3, "data/processed/Figure3E_marker_consistency_detail.csv", row.names = FALSE)
strict3 <- marker3 %>% semi_join(candidate3,by=c("Combo","Taxa")) %>% group_by(Combo,Taxa) %>%
  summarise(N_significant_positive=sum(is.finite(lfc)&lfc>0&is.finite(qvalue_BH)&qvalue_BH<.10),
            N_significant_negative=sum(is.finite(lfc)&lfc<0&is.finite(qvalue_BH)&qvalue_BH<.10),.groups="drop") %>%
  left_join(n_studies3,by="Combo") %>% mutate(Strict_consistent=N_significant_positive==N_studies|N_significant_negative==N_studies)
write_table(strict3,"data/processed/Figure3E_strict_significant_consistency.csv")
write_table(e_detail3 %>% group_by(Combo) %>% summarise(N=n(),Proportion_consistent=mean(Category=="Consistent"),.groups="drop"),
  "data/processed/Figure3E_consistency_summary.csv")
e <- e_detail3 %>% count(Combo, Category, name = "N") %>%
  tidyr::complete(Combo, Category = c("Consistent", "Missing", "Inconsistent"), fill = list(N = 0)) %>%
  group_by(Combo) %>% mutate(Fraction = N / sum(N)) %>% ungroup() %>%
  mutate(Category = factor(Category, levels = c("Consistent", "Missing", "Inconsistent")))
pE <- ggplot(e, aes(x = Combo, y = Fraction, fill = Category)) +
  geom_col(width = 0.7, color = "white") +
  scale_fill_manual(values = c("Consistent" = "#3C9E8F", "Missing" = "#B0B7BF",
                               "Inconsistent" = "#E8973A")) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(x = NULL, y = "Proportion of markers", fill = NULL) +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom")
print(pE)
ggsave("figures/Figure3E.pdf", pE, width = 9, height = 4.5)

###Fig3F
library(vegan)
set.seed(20261129)
required3f <- c("sample_id", "Project_ID", "Body_Site", "Phenotype", "Sex", "Country", "Age_Group")
if (!all(required3f %in% colnames(meta3))) stop("Figure 3F requires Country, Age_Group, Sex and other matching fields in the 261029 RDS")
match3 <- meta3 %>% mutate(
  Age_Match = case_when(
    Age_Group == "0-3" ~ "0-3",
    Age_Group == "3-18" ~ "3-18",
    Age_Group %in% c("18-35", "35-45", "45-60", "18-60") ~ "18-60",
    Age_Group %in% c("60+", "65-75", "75+", "60-65") ~ "60+",
    TRUE ~ NA_character_),
  across(c(Project_ID, Body_Site, Phenotype, Sex, Country), as.character)) %>%
  filter(!is.na(Age_Match), !is.na(Body_Site), !is.na(Phenotype),
         !is.na(Project_ID), !is.na(Sex), !is.na(Country),
         nzchar(trimws(Sex)), nzchar(trimws(Country)),
         sample_id %in% colnames(counts3))
if (!nrow(match3)) stop("No eligible matched samples for Figure 3F")
case_groups3 <- list()
job3 <- 0L
for (proj3 in unique(match3$Project_ID)) {
  one_project3 <- match3 %>% filter(Project_ID == proj3)
  for (case_disease3 in setdiff(unique(one_project3$Phenotype), c("Health", "Control", "", NA_character_))) {
    one_disease3 <- one_project3 %>% filter(Phenotype %in% c("Health", case_disease3)) %>%
      mutate(TestGroup = factor(if_else(Phenotype == "Health", "Control", "Case"),
                                levels = c("Control", "Case")))
    candidate_keys3 <- one_disease3 %>%
      distinct(Body_Site, Sex, Country, Age_Match)
    for (kk3 in seq_len(nrow(candidate_keys3))) {
      key3 <- candidate_keys3[kk3, ]
      sub3 <- one_disease3 %>% filter(Body_Site == key3$Body_Site,
          Sex == key3$Sex, Country == key3$Country, Age_Match == key3$Age_Match)
      if (n_distinct(sub3$TestGroup) < 2 || nrow(sub3) < 10 || min(table(sub3$TestGroup)) < 2) next
      if (anyDuplicated(sub3$sample_id)) stop("Non-independent samples in matched within-project subgroup")
      ids3 <- sub3$sample_id
      xrel3 <- counts3[, ids3, drop = FALSE]
      if (any(colSums(xrel3) <= 0)) stop("Invalid sequencing depth in matched subgroup")
      xrel3 <- sweep(xrel3, 2, colSums(xrel3), "/")
      distance3 <- vegan::vegdist(t(xrel3), method = "bray")
      model3 <- vegan::adonis2(distance3 ~ TestGroup,
                               data = data.frame(TestGroup = sub3$TestGroup, row.names = ids3),
                               permutations = 999)
      job3 <- job3 + 1L
      case_groups3[[job3]] <- tibble(Body_Site = as.character(key3$Body_Site),
        Project_ID = proj3, Disease = case_disease3, Sex = as.character(key3$Sex),
        Country = as.character(key3$Country), Age_Group = as.character(key3$Age_Match),
        N = nrow(sub3), R2 = as.numeric(model3$R2[1]),
        P = as.numeric(model3$`Pr(>F)`[1]))
    }
  }
}
case3 <- bind_rows(case_groups3)
if (!nrow(case3)) stop("No within-project case-control PERMANOVA results generated")
case3$BH_q <- p.adjust(case3$P, method = "BH")
write.csv(case3, "data/processed/Figure3F_within_project_261029.csv", row.names = FALSE)
project_groups3 <- list()
job3 <- 0L
keys3 <- match3 %>% distinct(Phenotype, Body_Site, Sex, Country, Age_Match)
for (kk3 in seq_len(nrow(keys3))) {
  key3 <- keys3[kk3, ]
  sub3 <- match3 %>% filter(Phenotype == key3$Phenotype,
     Body_Site == key3$Body_Site, Sex == key3$Sex,
     Country == key3$Country, Age_Match == key3$Age_Match)
  projects_ok3 <- sub3 %>% count(Project_ID) %>% filter(n >= 10) %>% pull(Project_ID)
  if (length(projects_ok3) < 2L) next
  sub3 <- sub3 %>% filter(Project_ID %in% projects_ok3) %>%
    group_by(Project_ID) %>% slice_sample(n = 10) %>% ungroup() %>%
    arrange(Project_ID, sample_id)
  if (anyDuplicated(sub3$sample_id)) stop("Duplicated sample in between-project subgroup")
  ids3 <- sub3$sample_id
  xrel3 <- counts3[, ids3, drop = FALSE]
  if (any(colSums(xrel3) <= 0)) stop("Invalid sequencing depth in between-project subgroup")
  xrel3 <- sweep(xrel3, 2, colSums(xrel3), "/")
  distance3 <- vegan::vegdist(t(xrel3), method = "bray")
  pm3 <- data.frame(Project_ID = factor(sub3$Project_ID), row.names = ids3)
  model3 <- vegan::adonis2(distance3 ~ Project_ID, data = pm3, permutations = 999)
  job3 <- job3 + 1L
  project_groups3[[job3]] <- tibble(Body_Site = as.character(key3$Body_Site),
    Disease = as.character(key3$Phenotype), Sex = as.character(key3$Sex),
    Country = as.character(key3$Country), Age_Group = as.character(key3$Age_Match),
    NProjects = length(projects_ok3), N = nrow(sub3),
    R2 = as.numeric(model3$R2[1]), P = as.numeric(model3$`Pr(>F)`[1]))
}
project3 <- bind_rows(project_groups3)
if (!nrow(project3)) stop("No between-project PERMANOVA results generated")
project3$BH_q <- p.adjust(project3$P, method = "BH")
write.csv(project3, "data/processed/Figure3F_between_project_261029.csv", row.names = FALSE)
if (nrow(case3) != 56L || nrow(project3) != 24L) {
  stop("Figure 3F matched subgroup count differs from final analysis (within=",
       nrow(case3), ", between=", nrow(project3), "). Confirm the exact original inclusion/matching criteria")
}
f3 <- bind_rows(
  case3 %>% transmute(Site = Body_Site, Effect = "Case-Control", R2, BH_q),
  project3 %>% transmute(Site = Body_Site, Effect = "Project", R2, BH_q)) %>%
  mutate(Effect = factor(Effect, levels = c("Case-Control", "Project")))
summary3f <- f3 %>% group_by(Site, Effect) %>%
  summarise(Median = median(R2), Q25 = quantile(R2, .25), Q75 = quantile(R2, .75),
            Nsig = sum(BH_q < 0.05), Total = n(), .groups = "drop") %>%
  mutate(Label = paste0(Nsig, "/", Total))
tests3f <- list()
for (site3 in sort(unique(f3$Site))) {
  x3 <- f3$R2[f3$Site == site3 & f3$Effect == "Case-Control"]
  y3 <- f3$R2[f3$Site == site3 & f3$Effect == "Project"]
  tests3f[[site3]] <- tibble(Site = site3, P = if (length(x3) >= 2 && length(y3) >= 2)
    wilcox.test(x3, y3, exact = TRUE, alternative = "two.sided")$p.value else NA_real_)
}
tests3f <- bind_rows(tests3f) %>% mutate(Q = p.adjust(P, method = "BH"),
          Star = case_when(Q < .001 ~ "***", Q < .01 ~ "**", Q < .05 ~ "*", TRUE ~ ""))
write.csv(summary3f, "data/processed/Figure3F_subgroup_summary_261029.csv", row.names = FALSE)
write.csv(tests3f, "data/processed/Figure3F_Wilcoxon_261029.csv", row.names = FALSE)
site_order3f <- sort(unique(f3$Site))
summary3f <- summary3f %>% mutate(Site = factor(Site, levels = site_order3f))
tests3f <- tests3f %>% left_join(summary3f %>% group_by(Site) %>%
     summarise(Y = max(100 * Q75) + 8, .groups = "drop"), by = "Site") %>%
  mutate(Site = factor(Site, levels = site_order3f))
pF <- ggplot(summary3f, aes(x = Site, y = 100 * Median, color = Effect)) +
  geom_errorbar(aes(ymin = 100 * Q25, ymax = 100 * Q75),
                position = position_dodge(width = 0.5), width = 0.15) +
  geom_point(position = position_dodge(width = 0.5), size = 2.7) +
  geom_text(aes(y = 100 * Q75 + 3, label = Label),
            position = position_dodge(width = 0.5), size = 3, show.legend = FALSE) +
  geom_text(data = tests3f %>% filter(Star != ""),
            aes(x = Site, y = Y, label = Star), inherit.aes = FALSE, size = 5) +
  scale_color_manual(values = c("Case-Control" = "#4D9D88", "Project" = "#3976A0")) +
  labs(x = NULL, y = expression("PERMANOVA " * R^2 * " (%)"), color = NULL) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "top")
print(pF)
ggsave("figures/Figure3F.pdf", pF, width = 10, height = 6)
