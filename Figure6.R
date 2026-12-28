# Figure 6
# Packages referenced (including embedded helpers): ANCOMBC, dplyr, effsize, ggplot2, glmnet, jsonlite, pROC, patchwork, phyloseq, scales, tibble, tidyr, vegan.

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
###Fig6A
library(phyloseq)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(vegan)
library(patchwork)
library(effsize)
library(scales)
library(jsonlite)
set.seed(20261116)
dir.create("figures", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
ps6 <- read_final_ps()
stopifnot(inherits(ps6, "phyloseq"), nsamples(ps6) == 39841L)
stopifnot("Project_ID" %in% colnames(as(sample_data(ps6), "data.frame")))
stopifnot(dplyr::n_distinct(as(sample_data(ps6), "data.frame")$Project_ID) == 325L)
if ("Genus" %in% rank_names(ps6)) {
  genus_names6 <- as.character(tax_table(ps6)[, "Genus"])
  if (anyNA(genus_names6) || any(!nzchar(trimws(genus_names6)))) {
    ps6 <- subset_taxa(ps6, !is.na(Genus) & Genus != "")
  }
  ps6 <- tax_glom(ps6, taxrank = "Genus", NArm = TRUE)
  taxa_names(ps6) <- make.unique(as.character(tax_table(ps6)[, "Genus"]))
} else if (anyDuplicated(taxa_names(ps6))) {
  stop("The RDS lacks genus taxonomy and has duplicate feature names; genus aggregation cannot be verified")
}
count6 <- as(otu_table(ps6), "matrix")
if (!taxa_are_rows(ps6)) count6 <- t(count6)
meta6 <- data.frame(as(sample_data(ps6), "data.frame"), check.names = FALSE)
meta6$Sample_ID <- rownames(meta6)
if (!all(c("Project_ID", "Body_Site", "Phenotype", "Sample_ID") %in% names(meta6))) {
  stop("Required columns Project_ID, Body_Site, Phenotype, and Sample_ID were not found")
}
stopifnot(!anyDuplicated(meta6$Sample_ID), all(meta6$Sample_ID %in% colnames(count6)))
count6 <- count6[, meta6$Sample_ID, drop = FALSE]
if (any(!is.finite(count6)) || any(count6 < 0) || any(colSums(count6) <= 0)) stop("Invalid counts in current RDS")
meta6$Group <- ifelse(meta6$Phenotype == "Health", "Healthy", "Non-healthy")
meta6$Group[meta6$Phenotype %in% c("Control", "", NA_character_)] <- NA_character_
meta6$Group <- factor(meta6$Group, levels = c("Healthy", "Non-healthy"))
site_order6 <- c("Sputum", "Bronchus", "Throat", "Oropharynx", "Nasopharynx", "BALF", "Nasal", "Pharynx")
meta6$Body_Site <- as.character(meta6$Body_Site)
rel6 <- sweep(count6, 2, colSums(count6), "/")
shannon6 <- vegan::diversity(t(rel6), index = "shannon")
meta6$Shannon <- as.numeric(shannon6[meta6$Sample_ID])
plot6a <- meta6 %>% filter(Body_Site %in% site_order6, !is.na(Group), is.finite(Shannon)) %>%
  mutate(Body_Site = factor(Body_Site, levels = site_order6))
if (!nrow(plot6a)) stop("No valid Shannon observations from ps.16s_261029.rds")
pA <- ggplot(plot6a, aes(x = Body_Site, y = Shannon, fill = Group)) +
  geom_violin(position = position_dodge(width = 0.75), trim = FALSE, linewidth = 0.4) +
  geom_boxplot(position = position_dodge(width = 0.75), width = 0.15, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = c("Healthy" = "#6D9FBA", "Non-healthy" = "#C15366")) +
  labs(x = NULL, y = "Shannon diversity", fill = NULL) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
site_wilcox6 <- function(df,value) {
  bind_rows(lapply(site_order6,function(site) {
    z <- df[as.character(df$Body_Site)==site,,drop=FALSE]
    h <- z[[value]][z$Group=="Healthy"]; dd <- z[[value]][z$Group=="Non-healthy"]
    h<-h[is.finite(h)];dd<-dd[is.finite(dd)]
    if(!length(h)||!length(dd)) return(NULL)
    tibble(Body_Site=factor(site,levels=site_order6),P=wilcox.test(dd,h,exact=FALSE)$p.value,
      Delta=as.numeric(effsize::cliff.delta(dd,h)$estimate),Y=max(c(h,dd)),N_healthy=length(h),N_nonhealthy=length(dd))
  }))
}
shannon_effect6 <- site_wilcox6(plot6a,"Shannon")
write_table(shannon_effect6,"data/processed/Figure6A_Shannon_tests.csv")
pA <- pA + geom_text(data=shannon_effect6,aes(x=Body_Site,y=Y,label=pstar(P)),inherit.aes=FALSE,vjust=-.5) + scale_y_continuous(expand=expansion(mult=c(.05,.12)))
print(pA)
ggsave("figures/Figure6A.pdf", pA, width = 11, height = 5)

###Fig6B
library(glmnet)
library(pROC)
prepare_w1_6 <- function(path) {
  ps <- read_final_ps(path)
  m <- as.data.frame(sample_data(ps), check.names = FALSE)
  m$Sample_ID <- rownames(m)
  required <- c("Phenotype", "Body_Site", "Project_ID", "Reads")
  absent <- setdiff(required, names(m))
  if(length(absent)) stop("Missing sample_data fields: ", paste(absent,collapse=", "),
    ". W1 uses Reads as the original relative-abundance denominator; do not replace it without verification.")
  x <- as(otu_table(ps), "matrix")
  if (!taxa_are_rows(ps)) x <- t(x)
  tax <- as.data.frame(tax_table(ps), check.names = FALSE)
  g <- trimws(as.character(tax[rownames(x), "Genus"]))
  valid <- !is.na(g) & nzchar(g) & !tolower(g) %in% c("na", "unknown", "unclassified")
  x <- rowsum(x[valid, , drop = FALSE], g[valid], reorder = TRUE)
  ph <- tolower(trimws(as.character(m$Phenotype)))
  depth <- suppressWarnings(as.numeric(as.character(m$Reads)))
  if (any(!is.finite(depth))) warning("Missing or nonnumeric Reads values will be excluded by the depth filter")
  keep <- !is.na(ph) & nzchar(ph) & !ph %in% c("control", "na", "n/a") &
    !is.na(m$Project_ID) & nzchar(as.character(m$Project_ID)) &
    m$Body_Site %in% site_order6 & is.finite(depth) & depth >= 1000
  m <- m[keep, , drop = FALSE]
  x <- t(x[, m$Sample_ID, drop = FALSE])
  stopifnot(!anyDuplicated(m$Sample_ID), all(is.finite(x)), all(x >= 0),
    all(abs(x - round(x)) < 1e-6), all(rowSums(x) > 0))
  bio <- if ("BioSample" %in% names(m)) as.character(m$BioSample) else m$Sample_ID
  missing <- is.na(bio) | !nzchar(bio)
  bio[missing] <- paste0("UNKNOWN:", m$Sample_ID[missing])
  p <- x / rowSums(x)
  info <- -p * log(pmax(p, .Machine$double.xmin))
  list(m = m, counts = x, g = as.character(m$Project_ID),
    y = as.integer(tolower(trimws(as.character(m$Phenotype))) != "health"),
    bio = bio, rel = x / depth[keep],
    log = log(x + 0.5), p = p, info = info, shannon = rowSums(info))
}
w1_weights6 <- function(y, g) {
  w <- numeric(length(y))
  for (q in unique(g)) {
    ix <- which(g == q)
    labs <- unique(y[ix])
    for (lab in labs) {
      z <- ix[y[ix] == lab]
      w[z] <- 1 / (length(unique(g)) * length(labs) * length(z))
    }
  }
  w * length(w) / sum(w)
}
w1_training6 <- function(d, scope, excluded) {
  te <- scope[d$g[scope] %in% excluded]
  scope[!d$g[scope] %in% excluded & !d$bio[scope] %in% d$bio[te]]
}
w1_fit6 <- function(d, tr, C) {
  stopifnot(length(unique(d$y[tr])) == 2L)
  ref <- which(colSums(d$counts[tr, , drop = FALSE] > 0) > 0)
  top5_rule <- "sample_median"
  med <- apply(d$rel[tr[d$y[tr]==0L],,drop=FALSE],2,median)
  eligible <- ref
  j <- head(eligible[order(-med[eligible], colnames(d$counts)[eligible])], 5L)
  if (length(j) < 5L) stop("Fewer than five eligible W1 genera")
  x <- d$log[tr, j, drop = FALSE] - rowMeans(d$log[tr, ref, drop = FALSE])
  w <- w1_weights6(d$y[tr], d$g[tr])
  mu <- colSums(x * w) / sum(w)
  sd <- sqrt(colSums(sweep(x, 2, mu, "-")^2 * w) / sum(w))
  sd[sd < 1e-12] <- 1
  z <- sweep(sweep(x, 2, mu, "-"), 2, sd, "/")
  fit <- glmnet::glmnet(z, d$y[tr], weights = w, family = "binomial",
    alpha = 0.5, lambda = 1/(length(tr)*C), standardize = FALSE,
    thresh = 1e-12, maxit = 1000000)
  cf <- as.numeric(coef(fit))
  bs <- cf[-1] / sd
  list(taxa = colnames(d$counts)[j], reference_taxa = colnames(d$counts)[ref],
    coefficients_CLR = unname(bs), intercept_CLR = unname(cf[1] - sum(bs*mu)),
    scaler_mean = unname(mu), scaler_sd = unname(sd),
    coefficients_standardized = cf[-1], C = C, alpha = 0.5,
    lambda = 1/(length(tr)*C), top5_rule=top5_rule,
    coefficients_sRMHAS=-unname(bs), intercept_sRMHAS=-unname(cf[1]-sum(bs*mu)),
    nonzero_taxa = sum(abs(cf[-1]) > 1e-10))
}
w1_predict6 <- function(model, d, ix) {
  stopifnot(all(c(model$taxa, model$reference_taxa) %in% colnames(d$counts)))
  x <- d$log[ix, model$taxa, drop = FALSE] -
    rowMeans(d$log[ix, model$reference_taxa, drop = FALSE])
  as.numeric(model$intercept_CLR + x %*% model$coefficients_CLR)
}
w1_threshold6 <- function(y, p, g) {
  stopifnot(length(unique(y)) == 2L, all(is.finite(p)))
  w <- numeric(length(y))
  for (lab in 0:1) {
    ps <- unique(g[y == lab])
    for (q in ps) {
      ix <- which(g == q & y == lab)
      w[ix] <- ifelse(lab == 0L, 1, -1)/(2*length(ps)*length(ix))
    }
  }
  o <- order(p)
  z <- p[o]
  starts <- !duplicated(z)
  u <- z[starts]
  delta <- as.numeric(rowsum(matrix(w[o], ncol=1), cumsum(starts), reorder = FALSE))
  scores <- c(.5, .5 + cumsum(delta))
  t <- c(-Inf, if(length(u)>1L) (head(u,-1)+tail(u,-1))/2 else numeric(), Inf)
  k <- which(scores >= max(scores)-1e-12)[1]
  t[!is.finite(t)] <- c(-1, 2)
  c(threshold = t[k], macro = scores[k])
}
w1_metrics6 <- function(y, p, t) {
  pred <- as.integer(p >= t)
  sp <- if (any(y==0L)) mean(pred[y==0L]==0L) else NA_real_
  se <- if (any(y==1L)) mean(pred[y==1L]==1L) else NA_real_
  c(AUC = if (length(unique(y))==2L)
      as.numeric(pROC::auc(pROC::roc(y,p,levels=c(0,1),direction="<",quiet=TRUE))) else NA_real_,
    ACC = mean(pred==y), BACC = mean(c(sp,se)),
    mixed_BACC = mean(c(sp,se),na.rm=TRUE), Sensitivity=se, Specificity=sp)
}
w1_select6 <- function(d, scope, excluded = character()) {
  tr <- w1_training6(d, scope, excluded)
  grid <- c(.01,.1)
  oof <- matrix(NA_real_, length(tr), length(grid))
  for (q in sort(unique(d$g[tr]))) {
    it <- w1_training6(d, scope, c(excluded,q))
    iv <- which(d$g[tr]==q)
    if (length(unique(d$y[it])) < 2L) next
    for (i in seq_along(grid)) {
      fit <- tryCatch(w1_fit6(d,it,grid[i]),error=function(e) NULL)
      if (!is.null(fit)) oof[iv,i] <- w1_predict6(fit,d,tr[iv])
    }
  }
  yy <- d$y[tr]; gg <- d$g[tr]
  mixed <- names(Filter(function(z) length(unique(z))==2L, split(yy,gg)))
  if (length(mixed)<4L) {
    k <- 2L
    reason <- "frozen_insufficient_mixed_studies"
  } else {
    valid <- which(colSums(!is.finite(oof))==0)
    if (!length(valid)) stop("No complete W1 inner OOF candidate")
    ranks <- lapply(valid, function(i) {
      p <- plogis(oof[,i])
      m <- vapply(mixed,function(q) w1_metrics6(yy[gg==q],p[gg==q],.5),numeric(6))
      au <- m["AUC",]
      c(-(mean(au)-.1*IQR(au)), mean(p[yy==0]>=.5),
        -mean(m["BACC",]), mean((p-yy)^2), grid[i])
    })
    rank <- do.call(rbind,ranks)
    k <- valid[do.call(order,as.data.frame(rank))[1]]
    reason <- "inner_AUROC_minus_point1_IQR_then_FPR_BACC_Brier"
  }
  model <- w1_fit6(d,tr,grid[k])
  complete <- all(is.finite(oof[,k]))
  model$threshold <- if (complete) unname(w1_threshold6(yy,plogis(oof[,k]),gg)["threshold"]) else .5
  model$selection_reason <- reason
  model$complete_inner_OOF <- complete
  model$training_samples <- length(tr)
  model$training_projects <- length(unique(gg))
  list(model=model,train=tr,oof=oof[,k])
}

full_training_path6 <- raw_file("ps.16s_261029.rds")
d_full6 <- prepare_w1_6(full_training_path6)
dir.create("data/models/sRMHAS_W1_refit", recursive=TRUE, showWarnings=FALSE)
full_models6 <- list()
full_scores6 <- list()
for (site6 in site_order6) {
  ix <- which(d_full6$m$Body_Site == site6)
  if (!length(ix)) stop("Missing W1 site: ",site6)
  obj <- w1_select6(d_full6,ix)
  if(!isTRUE(obj$model$complete_inner_OOF))
    stop("Incomplete inner OOF predictions for full model: ",site6)
  model <- obj$model
  model$site <- site6
  model$training_source <- full_training_path6
  model$score_formula <- "negative disease logit"
  model$zero_signal <- model$nonzero_taxa == 0
  model$score_origin <- "W1_fixed_alpha_full_development_refit"
  jsonlite::write_json(model,file.path("data/models/sRMHAS_W1_refit",paste0(site6,".json")),
    auto_unbox=TRUE,pretty=TRUE,digits=NA)
  full_models6[[site6]] <- model
  full_scores6[[site6]] <- data.frame(Sample_ID=d_full6$m$Sample_ID[ix],
    Body_Site=site6,sRMHAS=-w1_predict6(model,d_full6,ix),
    Training_source=full_training_path6,Score_Origin=model$score_origin,
    Training_sample_overlap=TRUE,Zero_signal=model$zero_signal)
}
full_development_scores6 <- bind_rows(full_scores6)
write.csv(full_development_scores6,"data/processed/Figure6_full_development_W1_scores.csv",row.names=FALSE)
jsonlite::write_json(full_models6,"data/processed/Figure6B_model_audit.json",
  auto_unbox=TRUE,pretty=TRUE,digits=NA)
score_plot6 <- meta6 %>% inner_join(full_development_scores6,by=c("Sample_ID","Body_Site")) %>%
  filter(Body_Site %in% site_order6,!is.na(Group)) %>%
  mutate(Body_Site=factor(Body_Site,levels=site_order6))
pB1 <- ggplot(score_plot6,aes(x=Body_Site,y=sRMHAS,fill=Group)) +
  geom_violin(position=position_dodge(width=.75),trim=FALSE,linewidth=.4) +
  geom_boxplot(position=position_dodge(width=.75),width=.15,fill="white",outlier.shape=NA) +
  scale_fill_manual(values=c("Healthy"="#6D9FBA","Non-healthy"="#C15366")) +
  labs(x=NULL,y="sRMHAS",fill=NULL)+theme_classic(base_size=10)+
  theme(axis.text.x=element_text(angle=45,hjust=1),legend.position="top")
sr_effect6 <- site_wilcox6(score_plot6,"sRMHAS")
site_effect6 <- bind_rows(mutate(sr_effect6,Method="sRMHAS"),mutate(shannon_effect6,Method="Shannon diversity"))
write_table(site_effect6,"data/processed/Figure6B_site_effects_261029.csv")
pB1 <- pB1 + geom_text(data=sr_effect6,aes(x=Body_Site,y=Y,label=pstar(P)),inherit.aes=FALSE,vjust=-.5)+scale_y_continuous(expand=expansion(mult=c(.05,.12)))
site_effect6$Body_Site <- factor(site_effect6$Body_Site,levels=rev(site_order6))
pB2 <- ggplot(site_effect6,aes(x=Delta,y=Body_Site,fill=Method))+
  geom_col(position="dodge")+geom_vline(xintercept=0,linetype="dashed")+
  coord_cartesian(xlim=c(-1,1))+labs(x="Cliff's delta",y=NULL)+theme_classic(base_size=10)
pB <- pB1 | pB2
print(pB)
ggsave("figures/Figure6B.pdf",pB,width=14,height=5)

###Fig6C
w1_grouped6 <- function(d,tr) {
  ps <- sort(unique(d$g[tr]), method="radix")
  if(length(ps)<2L) stop("Fewer than two training projects")
  tie_stream <- c(
    0.77395604855596334, 0.43887843975205232, 0.85859791991138246, 0.6973680290593639, 0.094177347887649532,
    0.97562235163675592, 0.76113970199035297, 0.78606430527695381, 0.12811363267554587, 0.45038593789556713,
    0.37079802423258124, 0.92676498884860181, 0.64386512008066454, 0.82276161327082997, 0.44341419882733113,
    0.22723872178477689, 0.5545847870158348, 0.063817256104175324, 0.82763117199258207, 0.63166439912206485,
    0.75808774008537383, 0.35452596812986836, 0.97069802439490327, 0.89312112132219768, 0.77838349707376187,
    0.19463870785196757, 0.46672100372703418, 0.043803765787228777, 0.15428949206754783, 0.68304895324245463,
    0.74476215590781714, 0.96750973243421001, 0.32582535813815194, 0.37045970603486889, 0.46955581127580792,
    0.1894713590842857, 0.12992150533547164, 0.47570492622593374, 0.22690934905088411, 0.66981399468251035,
    0.43715191887233074, 0.83267819605783744, 0.70026510200224912, 0.31236664138204107, 0.83225980139520106,
    0.80476435749680186, 0.38747837903017446, 0.28832810393024411, 0.68249550397497549, 0.13975248360930981,
    0.19990820247510832, 0.0073622697510055124, 0.78692437750213839, 0.66485085659203214, 0.7051653786263351,
    0.78072903102196789, 0.45891577553833995, 0.56874119595289374, 0.13979699812765745, 0.11453007353597344,
    0.66840296179047165, 0.47109620614313252, 0.56523610648118883, 0.76499885741602558, 0.63471832000059081,
    0.55357940065799582, 0.55920716074541355, 0.3039500980626122, 0.030817834567939406, 0.43671738923236236,
    0.2145846728195292, 0.40852864372463615, 0.85340307326816611, 0.23393948586534075, 0.058302741689066018,
    0.28138389202199654, 0.29359375776668362, 0.66191651472689506, 0.55703215234127834, 0.7838982091064135,
    0.66431354032738754, 0.40638686144007052, 0.81402038466603466, 0.16697291990770391, 0.022712073133860478,
    0.090047860775641753, 0.72235935059645029, 0.46187723025138738, 0.16127177903360179, 0.50104477510336354,
    0.15231210271316842, 0.69632037507773603, 0.4461562755740307, 0.38102122609648248, 0.30151208914787653,
    0.63028259311888846, 0.36181261055339042, 0.087649919316100999, 0.11800590212051532, 0.96189766454951453,
    0.90858069070760705, 0.69970713381074956, 0.26586996145951958, 0.96917637734772388, 0.77875090396579461,
    0.71689018915899561, 0.44936150214378867, 0.27224156184515902, 0.096390962153499293, 0.90260239654384167,
    0.45577628983361107, 0.20236336479523032, 0.3059566241506525, 0.57921956894189597, 0.17677278293923171,
    0.8566142840923755, 0.75851952983521009, 0.71946295595093679, 0.43209303977510372, 0.62730884070244319,
    0.58409796891273558, 0.64984660155481999, 0.084444321139889089, 0.41580740217060963, 0.041614173861892478,
    0.49399081924451893, 0.32986121233278531, 0.1445241888660469, 0.10340296772255164, 0.58764457217771204,
    0.1705929685368861, 0.9251201183767972, 0.58106113970039497, 0.34686980453483707, 0.59091549148141675,
    0.022803871029697498, 0.95855921324144533, 0.48230343694290023, 0.78273522725028621, 0.082729999922438568,
    0.48665833083816035, 0.49070699435452092, 0.93782645497498285, 0.57172805237607538, 0.47348940105695381,
    0.26697566309189358, 0.33156899734255219, 0.52067240247153779, 0.43891146030504669, 0.021612079880330426,
    0.82629192419435782, 0.89616077183976672, 0.14024908899861077, 0.5540361435390494, 0.10857574113544355,
    0.67224009303981169, 0.28123378383900832, 0.65942263469190177, 0.72699461428688261, 0.76864749191765702,
    0.10774094595589656, 0.91601184513760792, 0.23021399089488082, 0.037412556176179779, 0.55485246939148336,
    0.37092228386243875, 0.82978974313241316, 0.80825147206430181, 0.31713889282271535, 0.95289939506974497,
    0.29091783814011862, 0.51505712923171454, 0.25596509056760275, 0.93604357004896332, 0.16460781758201815,
    0.044910619392328988, 0.43509706000303794, 0.99237556405583704, 0.89167726625491395, 0.74860801945694921,
    0.89079249087852486, 0.8934466396978632, 0.51885836038644906, 0.31592905183079301, 0.77201243211098802,
    0.66166126316776108, 0.37365772887371007, 0.094466668061515269, 0.74678961134902599, 0.26246051592286468,
    0.93681315053377923, 0.24097057500568475, 0.12275793241148603, 0.83111267212490614, 0.15328431662449404,
    0.17926830815773909, 0.59938279152084351, 0.87456204083746447, 0.19643466571457324, 0.31032367290009477,
    0.77740483824117756, 0.97182642606096736, 0.50074118620234231, 0.14389750255125078, 0.013936287708201545,
    0.22965602999885526, 0.13182221778652103, 0.67765867361285748, 0.12183250462853112, 0.506329931620633,
    0.69426243564288648, 0.58111660922090236, 0.19977565166005762, 0.80412452618226271, 0.71540712961580166,
    0.73898400391554175, 0.13105775155731325, 0.12375380365034461, 0.92756255100650764, 0.39757819382494064,
    0.30094869178093975, 0.48858404535153332, 0.66286421276358243, 0.95562325704696993, 0.28644622688205501,
    0.92480842931202711, 0.024859491386256316, 0.55519804232682468, 0.63397511168108511, 0.10589740375075329,
    0.14033959706391264, 0.41911431931630383, 0.96623191214318171, 0.59604255323437283, 0.93302322160021123,
    0.80436091561297074, 0.46738160155529151, 0.78476344925218744, 0.017836783976987736, 0.10914399676573494,
    0.82942861488273634, 0.79681708832516174, 0.2326407419664337, 0.53076959059905349, 0.60601582070001092,
    0.86773895377601118, 0.60310715733872566, 0.41257156927368033, 0.3741840434071827, 0.42588208637350988,
    0.65193102557997418, 0.86749063175232488, 0.45389688207629975, 0.24783956295135812, 0.23666236299758114,
    0.7460142802434464, 0.81656876342391038, 0.10527807985412496, 0.066558856955178158, 0.59443366375645179,
    0.14617324419269828, 0.82466419045634132, 0.31033467392407443, 0.14387193297114265, 0.92097047248745023,
    0.16553172273527816, 0.28472008233793555, 0.15361339519205863, 0.11549006366535497, 0.021148016336440034,
    0.055395409164260112, 0.17464147093585269, 0.053381932627175388, 0.59114381611097122, 0.68071452679950639,
    0.39363045683202824, 0.31799109695204941, 0.5045262370222301, 0.87500494223460856, 0.851131626822206,
    0.043475062012791943, 0.18149840959652408, 0.23674487110439602, 0.24938757583221183, 0.57123265174277271,
    0.41626242570319227, 0.049254119927593987, 0.37361413845957159, 0.52375294871763722, 0.10167190290371597,
    0.83345855378855971, 0.051961866465104256, 0.92484186901806209, 0.099113141579875497, 0.84357495159775275,
    0.90265314392761709, 0.97957068058659269, 0.80202588027359356, 0.77947754077132891, 0.64248327599554766,
    0.77899635457812899, 0.13455220841314708, 0.5360680359476373, 0.51422287019041446, 0.85757214412255756,
    0.46279936559351587, 0.38508949610035348, 0.6395632712371101, 0.26646331750084606, 0.13976841095395687,
    0.4778772740237458, 0.41688936859488501, 0.2325699405288737, 0.36751181011512801, 0.36639244982624741,
    0.32749556441254546, 0.37946407972692897, 0.6857433454559454, 0.2968764745712853, 0.94885792671534042,
    0.9163480195381779, 0.48091042830007857, 0.32836120500468879, 0.53543478983000314, 0.84856048877362455
  )
  if(length(ps)>length(tie_stream)) stop("NumPy PCG64 tie-break stream needs extension")
  tie <- tie_stream[seq_along(ps)]
  tab <- t(vapply(ps,function(q) c(sum(d$g[tr]==q & d$y[tr]==0L),
    sum(d$g[tr]==q & d$y[tr]==1L)),numeric(2)))
  for(k in seq(min(5L,length(ps)),2L)) {
    load <- matrix(0,k,2); assignment <- integer(length(ps))
    for(j in order(-apply(tab,1,max),-rowSums(tab),tie)) {
      f <- which.min(rowSums(sweep(load,2,tab[j,],"+")^2)-rowSums(load^2))
      assignment[j] <- f; load[f,] <- load[f,]+tab[j,]
    }
    folds <- lapply(seq_len(k),function(f) {
      va <- tr[d$g[tr] %in% ps[assignment==f]]
      it <- tr[!d$g[tr] %in% ps[assignment==f] & !d$bio[tr] %in% d$bio[va]]
      list(train=it,validation=va)
    })
    if(all(vapply(folds,function(z) length(z$validation)>0 &&
      length(unique(d$y[z$train]))==2L,logical(1)))) return(folds)
  }
  stop("No legal project-grouped comparator inner CV")
}
w1_prior6 <- function(d,tr) {
  w <- w1_weights6(d$y[tr],d$g[tr])
  qlogis(pmin(1-1e-12,pmax(1e-12,sum(w*d$y[tr])/sum(w))))
}
w1_shannon6 <- function(d,tr,te) {
  w <- w1_weights6(d$y[tr],d$g[tr])
  x <- d$shannon[tr]; mu <- sum(w*x)/sum(w)
  sd <- max(sqrt(sum(w*(x-mu)^2)/sum(w)),1e-12)
  z <- (x-mu)/sd; y <- d$y[tr]
  softplus <- function(v) pmax(v,0)+log1p(exp(-abs(v)))
  fn <- function(b) sum(w*(softplus(b[1]+b[2]*z)-y*(b[1]+b[2]*z)))+0.5e-8*b[2]^2
  gr <- function(b) { e <- w*(plogis(b[1]+b[2]*z)-y); c(sum(e),sum(e*z)+1e-8*b[2]) }
  fit <- optim(c(w1_prior6(d,tr),0),fn,gr,method="BFGS",control=list(maxit=3000,reltol=1e-12))
  if(max(abs(gr(fit$par)))/length(tr)>=1e-5) stop("Shannon optimization failed")
  fit$par[1]+fit$par[2]*(d$shannon[te]-mu)/sd
}
w1_amhi6 <- function(d,tr,te) {
  grid <- seq(0,5,by=.05)
  elig <- colMeans(d$counts[tr,,drop=FALSE]>0)>=.01
  fc <- log2((colMeans(d$p[tr[d$y[tr]==1L],,drop=FALSE])+1e-6)/
    (colMeans(d$p[tr[d$y[tr]==0L],,drop=FALSE])+1e-6))
  score <- matrix(w1_prior6(d,tr),length(te),length(grid))
  raw <- matrix(NA_real_,length(te),length(grid))
  valid <- logical(length(grid)); counts <- integer(length(grid))
  phi <- function(j) rowMeans(d$p[te,j,drop=FALSE]>0)*rowSums(d$info[te,j,drop=FALSE])
  for(k in seq_along(grid)) {
    h <- which(elig & fc<0 & abs(fc)>=grid[k])
    dd <- which(elig & fc>0 & abs(fc)>=grid[k])
    counts[k] <- length(h)+length(dd)
    if(!length(h)||!length(dd)) next
    valid[k] <- TRUE
    raw[,k] <- log10((phi(h)+1e-6)/(phi(dd)+1e-6))
    score[,k] <- -raw[,k]
  }
  list(score=score,raw=raw,valid=valid,counts=counts,grid=grid)
}
w1_outer_fold6 <- function(d,q,site) {
  scope <- if(site=="Pooled") seq_along(d$y) else which(d$m$Body_Site==site)
  te <- scope[d$g[scope]==q]
  analysis <- if(site=="Pooled") "Pooled" else "Site-specific"
  en <- w1_select6(d,scope,q)
  tr <- en$train; y <- d$y[tr]; g <- d$g[tr]
  stopifnot(!any(g==q), !any(d$bio[tr] %in% d$bio[te]))
  folds <- w1_grouped6(d,tr)
  am <- matrix(NA_real_,length(tr),101)
  sh <- rep(NA_real_,length(tr)); valid <- rep(TRUE,101)
  for(f in folds) {
    pos <- match(f$validation,tr)
    z <- w1_amhi6(d,f$train,f$validation)
    am[pos,] <- z$score; valid <- valid & z$valid
    sh[pos] <- w1_shannon6(d,f$train,f$validation)
  }
  stopifnot(all(is.finite(am)),all(is.finite(sh)))
  candidates <- which(valid)
  if(length(candidates)) {
    vals <- vapply(candidates,function(k)
      w1_threshold6(y,plogis(am[,k]),g)["macro"],numeric(1))
    k <- max(candidates[vals>=max(vals)-1e-12])
    at <- unname(w1_threshold6(y,plogis(am[,k]),g)["threshold"])
  } else { k <- 1L; at <- .5 }
  st <- unname(w1_threshold6(y,plogis(sh),g)["threshold"])
  out <- w1_amhi6(d,tr,te)
  methods <- c("sRMHAS","Shannon index","AMHI-derived index")
  scores <- list(w1_predict6(en$model,d,te),w1_shannon6(d,tr,te),out$score[,k])
  raw <- list(-scores[[1]],d$shannon[te],out$raw[,k])
  thresholds <- c(en$model$threshold,st,at)
  nf <- c(en$model$nonzero_taxa,sum(colSums(d$counts[tr,,drop=FALSE]>0)>0),out$counts[k])
  ni <- c(length(en$model$taxa),1L,out$counts[k])
  records <- lapply(seq_along(methods),function(i) {
    p <- plogis(scores[[i]])
    data.frame(Analysis=analysis,Site=site,Project_ID=q,Method=methods[i],
      n_train=length(tr),n_test=length(te),NFeatures=nf[i],NInputFeatures=ni[i],
      Threshold=thresholds[i],Degenerate=if(i==1L) en$model$nonzero_taxa==0L else
        if(i==3L) !out$valid[k] else FALSE,
      as.list(w1_metrics6(d$y[te],p,thresholds[i])),
      check.names=FALSE)
  })
  predictions <- lapply(seq_along(methods),function(i) data.frame(
    Analysis=analysis,Site=site,Project_ID=q,Method=methods[i],
    Sample_ID=d$m$Sample_ID[te],Body_Site=d$m$Body_Site[te],Phenotype=d$m$Phenotype[te],
    Healthy=1L-d$y[te],Score=raw[[i]],Disease_score=scores[[i]],
    Threshold=thresholds[i],Predicted_healthy=as.integer(plogis(scores[[i]])<thresholds[i])))
  list(performance=bind_rows(records),predictions=bind_rows(predictions),
       audit=list(site=site,project=q,model=en$model,AMHI_cutoff=out$grid[k],
                  AMHI_valid=out$valid[k],AMHI_inner_fallback=!length(candidates),
                  Comparator_inner_projects=lapply(folds,function(f)
                    sort(unique(d$g[f$validation]),method="radix"))))
}

dir.create("data/processed/Figure6_LOSO",recursive=TRUE,showWarnings=FALSE)
jobs6 <- bind_rows(lapply(site_order6,function(site) {
  q <- sort(unique(d_full6$g[d_full6$m$Body_Site==site]))
  if(length(q)<3L) return(NULL)
  data.frame(Site=site,Project_ID=q)
}))
if(Sys.getenv("FIG6_RUN_POOLED","1")=="1") {
  jobs6 <- bind_rows(jobs6,data.frame(Site="Pooled",Project_ID=sort(unique(d_full6$g))))
}
workers6 <- as.integer(Sys.getenv("FIG6_WORKERS","20"))
stopifnot(is.finite(workers6),workers6>=1L,nrow(jobs6)>0L)
run_job6 <- function(i) {
  site <- jobs6$Site[i]; q <- jobs6$Project_ID[i]
  message(site," / ",q)
  tryCatch(w1_outer_fold6(d_full6,q,site),
    error=function(e) list(error=conditionMessage(e),site=site,project=q))
}
results6 <- if(.Platform$OS.type=="unix" && workers6>1L)
  parallel::mclapply(seq_len(nrow(jobs6)),run_job6,
    mc.cores=min(workers6,nrow(jobs6)),mc.preschedule=FALSE)
  else lapply(seq_len(nrow(jobs6)),run_job6)
failed6 <- vapply(results6,function(z) !is.list(z)||!is.null(z$error),logical(1))
if(any(failed6)) {
  failed_table6 <- bind_rows(lapply(which(failed6),function(i) data.frame(
    Site=jobs6$Site[i],Project_ID=jobs6$Project_ID[i],
    Reason=if(is.list(results6[[i]])) results6[[i]]$error else as.character(results6[[i]]))))
  write.csv(failed_table6,"data/processed/Figure6_LOSO/failed_folds.csv",row.names=FALSE)
  stop("Incomplete W1 LOSO; inspect failed_folds.csv")
}
index_folds6 <- bind_rows(lapply(results6,`[[`,"performance"))
predictions6 <- bind_rows(lapply(results6,`[[`,"predictions"))
stopifnot(!anyDuplicated(index_folds6[c("Analysis","Site","Project_ID","Method")]),
  !anyDuplicated(predictions6[c("Analysis","Site","Project_ID","Method","Sample_ID")]))
write.csv(jobs6,"data/processed/Figure6_LOSO/planned_folds.csv",row.names=FALSE)
write.csv(predictions6,"data/processed/Figure6_LOSO/LOSO_sample_predictions.csv",row.names=FALSE)
write.csv(index_folds6,"data/processed/Figure6_LOSO/LOSO_fold_performance.csv",row.names=FALSE)
jsonlite::write_json(lapply(results6,`[[`,"audit"),
  "data/processed/Figure6_LOSO/LOSO_models.json",pretty=TRUE,auto_unbox=TRUE,digits=NA)
mean_valid6 <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
index_summary6 <- index_folds6 %>% group_by(Analysis, Site, Method) %>%
  summarise(AUC = mean_valid6(AUC), ACC = mean_valid6(ACC),
    BACC = mean_valid6(BACC), mixed_BACC = mean_valid6(mixed_BACC),
    NProjects = n(), NTwoClass = sum(is.finite(BACC)),
    MeanFeatures = mean_valid6(NFeatures), MeanInputFeatures = mean_valid6(NInputFeatures),
    .groups = "drop")
write.csv(index_folds6, "data/processed/Figure6C_index_LOPO_folds_261029.csv", row.names = FALSE)
write.csv(index_summary6, "data/processed/Figure6C_index_LOPO_summary_261029.csv", row.names = FALSE)
overall6 <- index_summary6 %>% group_by(Analysis, Method) %>%
  summarise(Mean_mixed_BACC = mean_valid6(mixed_BACC),
    Mean_BACC = mean_valid6(BACC), Mean_AUC = mean_valid6(AUC),
    NGroups = n_distinct(Site), NProjectSiteFolds = sum(NProjects), .groups = "drop")
write.csv(overall6, "data/processed/Figure6C_site_specific_and_pooled_summary.csv", row.names = FALSE)
required_methods6 <- c("sRMHAS", "Shannon index", "AMHI-derived index")
plot6c <- bind_rows(index_summary6 %>% filter(Analysis == "Site-specific") %>% select(Site,Method,mixed_BACC),
  overall6 %>% filter(Analysis=="Site-specific") %>% transmute(Site="Overall mean",Method,mixed_BACC=Mean_mixed_BACC)) %>%
  mutate(Site = factor(Site, levels = c(site_order6,"Overall mean")),
    Method = factor(Method, levels = rev(required_methods6)), Score = mixed_BACC) %>%
  group_by(Site) %>% mutate(IsBest = is.finite(Score) &
    Score == max(Score, na.rm = TRUE)) %>% ungroup()
if (!nrow(plot6c)) stop("No site-specific performance available for Figure 6C")
pC <- ggplot(plot6c, aes(x = Site, y = Method, fill = Score)) +
  geom_tile(color = "#657B69", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", Score),
    fontface = ifelse(IsBest, "bold", "plain")), size = 3.6) +
  scale_fill_gradient(low = "white", high = "#5A9566", limits = c(0, 1),
    oob = scales::squish) +
  labs(x = NULL, y = NULL, fill = "Mixed BACC") + theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
print(pC)
ggsave("figures/Figure6C.pdf", pC, width = 10, height = 4)

###Fig6D
if (exists("index_folds6") && nrow(index_folds6)) {
  feature_summary6 <- index_folds6 %>% filter(Analysis == "Site-specific") %>% group_by(Site, Method) %>%
    summarise(NFeatures = mean(NFeatures, na.rm = TRUE), NInputFeatures = mean(NInputFeatures, na.rm = TRUE), NProjects = n(), .groups = "drop") %>%
    mutate(Site = factor(Site, levels = site_order6))
  write.csv(feature_summary6, "data/processed/Figure6D_feature_counts_261029.csv", row.names = FALSE)
  pD <- ggplot(feature_summary6, aes(x = Site, y = NFeatures, group = Method, color = Method)) +
    geom_line(linewidth = 0.8) + geom_point(size = 2.5) +
    scale_color_manual(values = c("sRMHAS" = "#6277BA", "Shannon index" = "#DD844C",
                                  "AMHI-derived index" = "#4F9F82")) +
    labs(x = NULL, y = "Mean number of contributing genera across LOSO folds", color = NULL) +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
  print(pD)
  ggsave("figures/Figure6D.pdf", pD, width = 10, height = 5)
}

###Fig6E
if (exists("score_plot6") && nrow(score_plot6)) {
  groups6 <- c("Healthy", "COVID-19", "RTID", "CF", "LTBI", "NTM", "Pneu", "LTx", "BE", "PTB", "TB", "LC", "CF-2", "PCD", "LRTI", "AS", "COPD", "NSCLC", "CAP", "AnS", "Tons", "AA")
  clinical_name6 <- c("Coronavirus Disease 2019" = "COVID-19", "Respiratory Tract Infectious Disorder" = "RTID", "Cystic Fibrosis" = "CF", "Cystic fibrosis" = "CF-2", "Latent Tuberculosis Infection" = "LTBI", "Pulmonary Non-tuberculous Mycobacterial Infection" = "NTM", "Pneumonia" = "Pneu", "Lung Transplantation" = "LTx", "Bronchiectasis" = "BE", "Pulmonary Tuberculosis" = "PTB", "Tuberculosis" = "TB", "Lung Cancer" = "LC", "Primary Ciliary Dyskinesia" = "PCD", "Lower Respiratory Tract Infection" = "LRTI", "Asthma" = "AS", "Chronic Obstructive Pulmonary Disease" = "COPD", "Non-small Cell Lung Carcinoma" = "NSCLC", "Community-Acquired Pneumonia" = "CAP", "Anthracosilicosis" = "AnS", "Tonsillectomy" = "Tons", "Atopic Asthma" = "AA")
  e6 <- score_plot6 %>% filter(Body_Site == "Sputum") %>%
    mutate(Disease_Group = ifelse(Phenotype == "Health", "Healthy", as.character(Phenotype)),
           Disease_Group = ifelse(Disease_Group %in% names(clinical_name6), clinical_name6[Disease_Group], Disease_Group)) %>%
    { 
      unmapped <- setdiff(unique(.$Disease_Group),groups6)
      if(length(unmapped)) message("Figure 6E: phenotypes outside the existing plot list: ",paste(unmapped,collapse="; "))
      filter(.,Disease_Group %in% groups6)
    }
  e6_count <- e6 %>% count(Disease_Group, name = "n")
  e6 <- e6 %>% left_join(e6_count, by = "Disease_Group") %>%
    mutate(Label = factor(paste0(Disease_Group, " (", n, ")"),
                          levels = paste0(groups6[groups6 %in% e6_count$Disease_Group], " (", e6_count$n[match(groups6[groups6 %in% e6_count$Disease_Group], e6_count$Disease_Group)], ")")))
  if (!any(e6$Disease_Group == "Healthy")) stop("Figure 6E has no full-model healthy sputum samples")
  med6 <- median(e6$sRMHAS[e6$Disease_Group == "Healthy"])
  pE <- ggplot(e6, aes(x = Label, y = sRMHAS, fill = Group)) +
    geom_hline(yintercept = med6, color = "#777777", linetype = "dashed") +
    geom_violin(scale = "width", trim = FALSE, color = "#36454E", linewidth = 0.4) +
    geom_boxplot(width = 0.17, fill = "white", outlier.shape = NA) +
    scale_fill_manual(values = c("Healthy" = "#6D9FBA", "Non-healthy" = "#C15366")) +
    labs(x = NULL, y = "sRMHAS") + theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 65, hjust = 1), legend.position = "none")
  e_tests6 <- bind_rows(lapply(setdiff(unique(as.character(e6$Disease_Group)),"Healthy"),function(g) {
    z<-e6[e6$Disease_Group==g,,drop=FALSE]
    tibble(Label=z$Label[1],P=wilcox.test(z$sRMHAS,e6$sRMHAS[e6$Disease_Group=="Healthy"],exact=FALSE)$p.value,Y=max(z$sRMHAS))
  }))
  write_table(e_tests6,"data/processed/Figure6E_Wilcoxon.csv")
  write_table(e6,"data/processed/Figure6E_scores.csv")
  pE <- pE + geom_text(data=e_tests6,aes(x=Label,y=Y,label=pstar(P)),inherit.aes=FALSE,vjust=-.5)+scale_y_continuous(expand=expansion(mult=c(.05,.12)))
  print(pE)
  ggsave("figures/Figure6E.pdf", pE, width = 16, height = 5.5)
}
