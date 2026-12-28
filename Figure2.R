# Figure 2
# Packages referenced (including embedded helpers): ANCOMBC, dplyr, forcats, pROC, patchwork, phyloseq, scales, tibble, tidyverse, vegan.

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
###Fig2A
library(phyloseq)
library(tidyverse)
library(scales)
library(patchwork)
library(vegan)
library(ANCOMBC)
set.seed(1234)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
ps2 <- read_final_ps()
stopifnot(inherits(ps2, "phyloseq"), phyloseq::nsamples(ps2) == 39841L)
stopifnot("Project_ID" %in% colnames(as(phyloseq::sample_data(ps2), "data.frame")))
stopifnot(dplyr::n_distinct(as(phyloseq::sample_data(ps2), "data.frame")$Project_ID) == 325L)
if ("Genus" %in% phyloseq::rank_names(ps2)) {
  gen2 <- as.character(phyloseq::tax_table(ps2)[, "Genus"])
  if (anyDuplicated(gen2)) {
    ps2 <- phyloseq::subset_taxa(ps2, !is.na(Genus) & Genus != "")
    ps2 <- phyloseq::tax_glom(ps2, taxrank = "Genus", NArm = TRUE)
    phyloseq::taxa_names(ps2) <- make.unique(as.character(phyloseq::tax_table(ps2)[, "Genus"]))
  }
}
counts2 <- as(phyloseq::otu_table(ps2), "matrix")
if (!phyloseq::taxa_are_rows(ps2)) counts2 <- t(counts2)
meta2 <- data.frame(as(phyloseq::sample_data(ps2), "data.frame"), check.names = FALSE) %>%
  tibble::rownames_to_column("SampleID")
if ("Run" %in% names(meta2)) {
  meta2$SampleID <- ifelse(meta2$Run %in% colnames(counts2),
                           as.character(meta2$Run), meta2$SampleID)
}
meta2 <- meta2 %>% filter(!is.na(Phenotype), SampleID %in% colnames(counts2))
counts2 <- counts2[, meta2$SampleID, drop = FALSE]
if (any(colSums(counts2) <= 0)) stop("At least one 16S sample has zero sequencing depth")
rel2 <- sweep(counts2, 2, colSums(counts2), "/")
healthy2 <- meta2 %>% filter(Phenotype == "Health")
top_list2 <- list()
for (site in sort(unique(healthy2$Body_Site))) {
  ids <- healthy2$SampleID[healthy2$Body_Site == site]
  if (!length(ids)) next
  med <- apply(rel2[, ids, drop = FALSE], 1, stats::median, na.rm = TRUE)
  top_list2[[site]] <- tibble(Body_Site = site, Genus = names(med), MedianRelativeAbundance = as.numeric(med)) %>%
    arrange(desc(MedianRelativeAbundance), Genus) %>% slice_head(n = 5) %>%
    mutate(Rank = row_number())
}
dom <- bind_rows(top_list2)
write.csv(dom, "data/processed/Figure2_top5_healthy_genera.csv", row.names = FALSE)
dom$Body_Site <- factor(dom$Body_Site, levels = unique(dom$Body_Site))
pA1 <- ggplot(dom, aes(x = Genus, y = Body_Site, fill = MedianRelativeAbundance)) +
  geom_tile(color = "white") + geom_text(aes(label = Rank), size = 3) +
  scale_fill_gradient(low = "#F6FAF7", high = "#438878") +
  labs(x = NULL, y = NULL, fill = "Median relative\nabundance") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 55, hjust = 1), panel.grid = element_blank())
dom_n <- dom %>% distinct(Body_Site, Genus) %>% count(Genus, name = "N")
pA2 <- ggplot(dom_n, aes(x = N, y = forcats::fct_reorder(Genus, N))) +
  geom_col(fill = "#6C85A3") + labs(x = "Number of sites", y = NULL) +
  theme_bw(base_size = 10) + theme(panel.grid = element_blank())

all_da2_rows <- list()
for (site2 in sort(unique(as.character(meta2$Body_Site)))) {
  site_ids2 <- meta2$SampleID[meta2$Body_Site == site2 & !is.na(meta2$Phenotype) &
    meta2$Phenotype != "Control"]
  md2 <- meta2[match(site_ids2, meta2$SampleID), , drop = FALSE]
  md2$group <- factor(ifelse(md2$Phenotype == "Health", "Health", "Disease"),
                      levels = c("Health", "Disease"))
  if (n_distinct(md2$group) != 2 || min(table(md2$group)) < 3) next
  x2 <- round(counts2[, site_ids2, drop = FALSE])
  x2 <- x2[rowSums(x2 > 0) >= max(2, ceiling(.1 * ncol(x2))), , drop = FALSE]
  if (nrow(x2)) x2 <- x2[apply(x2, 1, stats::var) > 0, , drop = FALSE]
  if (nrow(x2) < 2) next
  sm2 <- data.frame(group = md2$group, row.names = site_ids2)
  fit2 <- ANCOMBC::ancombc2(
    phyloseq::phyloseq(phyloseq::otu_table(x2, taxa_are_rows = TRUE),
                      phyloseq::sample_data(sm2)),
    tax_level = NULL, assay_name = "counts", fix_formula = "group",
    p_adj_method = "BH", prv_cut = .10, lib_cut = 0, s0_perc = .05,
    group = "group", struc_zero = FALSE, pseudo_sens = TRUE, neg_lb = TRUE, alpha = 0.05,
    n_cl = 1, global = FALSE, pairwise = FALSE,
    dunnet = FALSE, trend = FALSE, verbose = FALSE)
  rr2 <- as.data.frame(fit2$res, check.names = FALSE)
  lfc2 <- grep("^lfc_.*groupDisease$", names(rr2), value = TRUE)[1]
  qq2 <- grep("^q_.*groupDisease$", names(rr2), value = TRUE)[1]
  if (anyNA(c(lfc2, qq2))) stop("ANCOM-BC2 case/health coefficient missing in Figure 2A")
  all_da2_rows[[site2]] <- tibble(Body_Site = site2, Genus = as.character(rr2$taxon),
    LogFoldChange = as.numeric(rr2[[lfc2]]), Q = as.numeric(rr2[[qq2]]))
}
all_da2 <- dplyr::bind_rows(all_da2_rows)
if (!nrow(all_da2)) stop("Site-level differential abundance results were not generated")
write.csv(all_da2, "data/processed/Figure2A_ANCOMBC2_from261029.csv", row.names = FALSE)
change <- all_da2 %>% inner_join(
  dom %>% transmute(Body_Site = as.character(Body_Site), Genus),
  by = c("Body_Site", "Genus")) %>%
  mutate(Disease = "All diseases", Signif = if_else(is.finite(Q) & Q < .1, "*", ""))
write.csv(change, "data/processed/Figure2A_disease_effects.csv", row.names = FALSE)
pA3 <- ggplot(change, aes(x = Body_Site, y = Genus, fill = LogFoldChange)) +
  geom_tile(color = "white") + geom_text(aes(label = Signif), size = 3) +
  scale_fill_gradient2(low = "#5790C9", mid = "white", high = "#CB5C61", midpoint = 0) +
  labs(x = NULL, y = NULL, fill = "ANCOM-BC2\nlog fold change") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 55, hjust = 1), panel.grid = element_blank())
site_ratio2 <- bind_rows(lapply(sort(unique(as.character(dom$Body_Site))),function(site) {
  genera <- as.character(dom$Genus[dom$Body_Site==site]); h <- meta2$SampleID[meta2$Body_Site==site & meta2$Phenotype=="Health"]
  d <- meta2$SampleID[meta2$Body_Site==site & !is.na(meta2$Phenotype) & !meta2$Phenotype%in%c("Health","Control")]
  if(!length(h)||!length(d)) return(NULL)
  hh <- sum(apply(rel2[genera,h,drop=FALSE],1,median)); dd <- sum(apply(rel2[genera,d,drop=FALSE],1,median))
  tibble(Body_Site=site,Ratio=if(hh>0) dd/hh else NA_real_)
}))
write_table(site_ratio2,"data/processed/Figure2A_top5_site_ratio.csv")
site_matrix2 <- sapply(sort(unique(as.character(dom$Body_Site))),function(site) {
  ids <- meta2$SampleID[meta2$Body_Site==site & meta2$Phenotype=="Health"]
  apply(rel2[unique(as.character(dom$Genus)),ids,drop=FALSE],1,median)
})
site_order2 <- colnames(site_matrix2)[hclust(dist(t(site_matrix2)))$order]
write_table(data.frame(Body_Site=site_order2),"data/processed/Figure2A_site_clustering_order.csv")
pA1 <- pA1 + scale_y_discrete(limits=site_order2)
pA3 <- pA3 + scale_x_discrete(limits=site_order2,labels=function(x) {
  a <- site_ratio2$Ratio[match(x,site_ratio2$Body_Site)]
  paste0(x,"\n",ifelse(is.finite(a),sprintf("%.2f",a),"NA"))
},position="top")
pA <- pA1 | pA2 | pA3
print(pA)
ggsave("figures/Figure2A.pdf", pA, width = 18, height = 7)

###Fig2B
count_by_combo2 <- meta2 %>% count(Body_Site, Phenotype, name = "N_samples")
project_by_combo2 <- meta2 %>% group_by(Body_Site, Phenotype) %>%
  summarise(N_projects = n_distinct(Project_ID), .groups = "drop")
eligible2 <- left_join(count_by_combo2, project_by_combo2,
  by = c("Body_Site", "Phenotype")) %>%
  filter(N_samples > 100, N_projects >= 3, !Phenotype %in% c("Health","Control"))
ratio_list2 <- list()
for (i in seq_len(nrow(eligible2))) {
  z <- eligible2[i, ]
  genera <- dom$Genus[dom$Body_Site == z$Body_Site]
  genera <- intersect(as.character(genera), rownames(rel2))
  if (!length(genera)) next
  hids <- meta2$SampleID[meta2$Body_Site == z$Body_Site & meta2$Phenotype == "Health"]
  dids <- meta2$SampleID[meta2$Body_Site == z$Body_Site & meta2$Phenotype == z$Phenotype]
  if (!length(hids) || !length(dids)) next
  healthy_sum <- sum(apply(rel2[genera, hids, drop = FALSE], 1, median))
  disease_sum <- sum(apply(rel2[genera, dids, drop = FALSE], 1, median))
  ratio_list2[[i]] <- tibble(Disease = z$Phenotype, Body_Site = z$Body_Site,
    Ratio = if (healthy_sum > 0) disease_sum / healthy_sum else NA_real_,
    Healthy_sum = healthy_sum, Disease_sum = disease_sum)
}
ratio <- bind_rows(ratio_list2)
stopifnot(nrow(ratio) > 0)
write.csv(ratio, "data/processed/Figure2B_dominant_genus_ratios.csv", row.names = FALSE)
pB <- ggplot(ratio, aes(x = Disease, y = Body_Site, fill = Ratio)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(is.finite(Ratio), sprintf("%.2f", Ratio), "NA")), size = 2.8) +
  scale_fill_gradient2(low = "#467DA8", mid = "white", high = "#C96565", midpoint = 1) +
  labs(x = NULL, y = NULL, fill = "Disease / healthy") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
print(pB)
ggsave("figures/Figure2B.pdf", pB, width = 11, height = 6)

###Fig2C
da2_rows <- list()
for (i in seq_len(nrow(eligible2))) {
  z2 <- eligible2[i, ]
  ids2 <- meta2$SampleID[meta2$Body_Site == z2$Body_Site &
          meta2$Phenotype %in% c("Health", z2$Phenotype)]
  md2 <- meta2[match(ids2, meta2$SampleID), , drop = FALSE]
  md2$group <- factor(ifelse(md2$Phenotype == "Health", "Health", "Disease"),
                      levels = c("Health", "Disease"))
  if (n_distinct(md2$group) != 2 || min(table(md2$group)) < 3) next
  xx2 <- round(counts2[, ids2, drop = FALSE])
  xx2 <- xx2[rowSums(xx2 > 0) >= max(2, ceiling(.1 * ncol(xx2))), , drop = FALSE]
  if (nrow(xx2)) xx2 <- xx2[apply(xx2, 1, var) > 0, , drop = FALSE]
  if (nrow(xx2) < 2) next
  sm2 <- data.frame(group = md2$group, row.names = ids2)
  fit2 <- ANCOMBC::ancombc2(
    phyloseq::phyloseq(phyloseq::otu_table(xx2, taxa_are_rows = TRUE),
                      phyloseq::sample_data(sm2)),
    tax_level = NULL, assay_name = "counts", fix_formula = "group",
    p_adj_method = "BH", prv_cut = .10, lib_cut = 0, s0_perc = .05,
    group = "group", struc_zero = FALSE, pseudo_sens = TRUE, neg_lb = TRUE, alpha = 0.05,
    n_cl = 1, global = FALSE, pairwise = FALSE,
    dunnet = FALSE, trend = FALSE, verbose = FALSE)
  rr2 <- as.data.frame(fit2$res, check.names = FALSE)
  lfc2 <- grep("^lfc_.*groupDisease$", names(rr2), value = TRUE)[1]
  qcol2 <- grep("^q_.*groupDisease$", names(rr2), value = TRUE)[1]
  if (anyNA(c(lfc2, qcol2))) stop("ANCOM-BC2 coefficient missing in Figure 2C")
  da2_rows[[i]] <- tibble(Disease = as.character(z2$Phenotype),
    Body_Site = as.character(z2$Body_Site), Genus = as.character(rr2$taxon),
    LogFoldChange = as.numeric(rr2[[lfc2]]), Q = as.numeric(rr2[[qcol2]]))
}
da2 <- bind_rows(da2_rows)
if (!nrow(da2)) stop("No Figure 2C disease-site differential abundance results")
write.csv(da2, "data/processed/Figure2C_ANCOMBC2_from261029.csv", row.names = FALSE)
assoc <- da2 %>% filter(is.finite(LogFoldChange), is.finite(Q), Q < .1) %>%
  group_by(Disease, Body_Site) %>% arrange(desc(abs(LogFoldChange)), Genus, .by_group = TRUE) %>%
  slice_head(n = 3) %>% mutate(Rank = row_number()) %>% ungroup() %>%
  mutate(DiseaseSite = paste(Disease, Body_Site, sep = " / "), Label = paste0(Rank, "*"))
write.csv(assoc, "data/processed/Figure2C_top_disease_genera.csv", row.names = FALSE)
pC <- ggplot(assoc, aes(x = DiseaseSite, y = Genus, fill = LogFoldChange)) +
  geom_tile(color = "white") + geom_text(aes(label = Label), size = 2.7) +
  scale_fill_gradient2(low = "#477FB5", mid = "white", high = "#C65C63", midpoint = 0) +
  labs(x = NULL, y = NULL, fill = "ANCOM-BC2\nlog fold change") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 55, hjust = 1), panel.grid = element_blank())
print(pC)
ggsave("figures/Figure2C.pdf", pC, width = 14, height = 8)

###Fig2D
required_perma2 <- c("SampleID", "Phenotype", "Body_Site", "Project_ID", "Age_Group",
                     "Continent", "Sex", "Region_16S")
if (!all(required_perma2 %in% names(meta2))) {
  stop("Latest RDS is missing one or more metadata fields required for Figure 2D")
}
meta_perma2 <- meta2[, required_perma2, drop = FALSE]
for (nm in required_perma2[-1]) {
  v <- as.character(meta_perma2[[nm]])
  v[trimws(v) %in% c("", "NA", "N/A", "Unknown", "Not available")] <- NA_character_
  meta_perma2[[nm]] <- factor(v)
}
meta_perma2 <- meta_perma2[complete.cases(meta_perma2), , drop = FALSE]
stopifnot(nrow(meta_perma2) > 10, !anyDuplicated(meta_perma2$SampleID),
          all(meta_perma2$SampleID %in% colnames(rel2)))
rownames(meta_perma2) <- meta_perma2$SampleID
x_perma2 <- t(rel2[, meta_perma2$SampleID, drop = FALSE])
d_perma2 <- vegan::vegdist(x_perma2, method = "bray")
res_perma2 <- vegan::adonis2(
  d_perma2 ~ Phenotype + Body_Site + Project_ID + Age_Group + Continent + Sex + Region_16S,
  data = meta_perma2, permutations = 999, by = "margin"
)
write_table(tibble::rownames_to_column(as.data.frame(res_perma2), "Term"),
  "data/processed/Figure2D_full_PERMANOVA_table.csv")
perma <- tibble::tibble(
  Term = rownames(res_perma2),
  R2 = as.numeric(res_perma2$R2),
  P_value = as.numeric(res_perma2$`Pr(>F)`)
) %>%
  dplyr::filter(Term %in% c("Project_ID", "Body_Site", "Phenotype", "Age_Group", "Continent", "Sex"))
write.csv(perma, "data/processed/Figure2D_permanova_results.csv", row.names = FALSE)
term_names2 <- c(Project_ID = "Project", Body_Site = "Site", Phenotype = "Phenotype",
                 Age_Group = "Age", Continent = "Continent", Sex = "Sex")
perma <- perma %>%
  dplyr::mutate(Variable = unname(term_names2[Term]),
                Variable = factor(Variable, levels = rev(c("Project", "Site", "Phenotype",
                                                          "Age", "Continent", "Sex"))),
                R2_percent = 100 * R2)
pD <- ggplot(perma, aes(x = R2_percent, y = Variable)) +
  geom_col(fill = "#6E99B8", width = 0.72) +
  geom_text(aes(label = sprintf("%.2f", R2_percent)), hjust = -0.15, size = 3.4) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.3))) +
  labs(x = expression("Explained variance (" * R^2 * " %)"), y = NULL) +
  theme_classic(base_size = 11)
print(pD)
ggsave("figures/Figure2D.pdf", pD, width = 5, height = 3.5)
