# Figure 5
# Packages referenced (including embedded helpers): ANCOMBC, dplyr, ggplot2, pROC, patchwork, phyloseq, randomForest, tibble, tidyr.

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
options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(randomForest)
  library(pROC)
  library(patchwork)
})
DATA_DIR <- normalizePath(Sys.getenv("FIG4_WORK_DIR","data/processed/Figure4"),mustWork=TRUE)
OUT_DIR <- "data/processed/Figure5"
dir.create(OUT_DIR,recursive=TRUE,showWarnings=FALSE)
MARKER_DIR <- file.path(DATA_DIR,"marker_consistency_all_studies_V2")
DISEASES <- c("Asthma","COPD","Tuberculosis")
set.seed(20261118)
save_csv <- function(x,name) {
  write.csv(as.data.frame(x),file.path(OUT_DIR,name),row.names=FALSE,na="")
}
read_csv <- function(path) {
  if(!file.exists(path)) stop("Missing input: ",path)
  read.csv(path,check.names=FALSE)
}
save_figure <- function(p,name,width,height) {
  ggsave(file.path(FIGURE_DIR,paste0(name,".png")),p,
         width=width,height=height,dpi=300,bg="white")
  ggsave(file.path(FIGURE_DIR,paste0(name,".pdf")),p,
         width=width,height=height,bg="white")
}
selected <- read_csv(file.path(MARKER_DIR,"full_cohort_selected_markers.csv")) |>
  filter(method=="WeDiCS (90% null)",Body_Site=="Sputum",
         disease %in% DISEASES) |>
  distinct(disease,taxon)
stopifnot(setequal(unique(selected$disease),DISEASES),
          !anyDuplicated(selected[c("disease","taxon")]))
sets <- split(selected$taxon,selected$disease)
membership <- data.frame(taxon=sort(unique(selected$taxon))) |>
  mutate(Asthma=taxon %in% sets$Asthma,
         COPD=taxon %in% sets$COPD,
         Tuberculosis=taxon %in% sets$Tuberculosis,
         n_diseases=as.integer(Asthma)+as.integer(COPD)+as.integer(Tuberculosis),
         region=case_when(
           Asthma & COPD & Tuberculosis ~ "Asthma + COPD + Tuberculosis",
           Asthma & COPD ~ "Asthma + COPD",
           Asthma & Tuberculosis ~ "Asthma + Tuberculosis",
           COPD & Tuberculosis ~ "COPD + Tuberculosis",
           Asthma ~ "Asthma",COPD ~ "COPD",TRUE ~ "Tuberculosis"))
observed_counts <- data.frame(Disease=DISEASES,Observed=as.integer(lengths(sets)[DISEASES]),Manuscript=c(36L,54L,51L))
save_csv(observed_counts,"Figure5_manuscript_marker_count_check.csv")
if(any(observed_counts$Observed!=observed_counts$Manuscript)||nrow(membership)!=100L) warning("Figure 5 marker counts differ from manuscript; rerun/reconcile before submission")
save_csv(membership,"Figure5_marker_membership.csv")
score_file <- function(d) file.path(MARKER_DIR,
  paste0("full_WEDICS_q90_",d,"__Sputum.csv"))
scores <- bind_rows(lapply(DISEASES,function(d) {
  read_csv(score_file(d)) |>
    filter(taxon %in% membership$taxon) |>
    transmute(disease=d,taxon,selected=as.logical(selected),
              direction=case_when(P>Q ~ "Increase",P<Q ~ "Decrease",
                                  TRUE ~ NA_character_))
}))
stopifnot(!anyDuplicated(scores[c("disease","taxon")]),
          all(selected$taxon %in% scores$taxon))
selected_directions <- scores |>
  filter(selected,!is.na(direction)) |>
  select(disease,taxon,direction)
stopifnot(nrow(selected_directions)==nrow(selected))
direction_by_taxon <- selected_directions |>
  group_by(taxon) |>
  summarise(n_selected=n(),n_directions=n_distinct(direction),.groups="drop")
venn_detail <- membership |>
  left_join(direction_by_taxon,by="taxon") |>
  mutate(direction_class=case_when(
    n_diseases==1 ~ "Not applicable",
    n_directions==1 ~ "Same enrichment direction",
    TRUE ~ "Opposite enrichment direction"))
venn_counts <- venn_detail |>
  group_by(region) |>
  summarise(n=n(),same_direction=sum(direction_class=="Same enrichment direction"),
            opposite_direction=sum(direction_class=="Opposite enrichment direction"),
            .groups="drop")
if(sum(venn_counts$n)!=100L||sum(venn_counts$same_direction)!=24L||sum(venn_counts$opposite_direction)!=10L)
  warning("Figure 5A overlaps differ from manuscript")
save_csv(venn_detail,"Figure5A_marker_direction_detail.csv")
save_csv(venn_counts,"Figure5A_venn_region_counts.csv")
pair_spec <- data.frame(a=c("Asthma","Asthma","COPD"),
                        b=c("COPD","Tuberculosis","Tuberculosis"))
pair_detail <- bind_rows(lapply(seq_len(nrow(pair_spec)),function(i) {
  a <- pair_spec$a[i]; b <- pair_spec$b[i]
  data.frame(taxon=sort(union(sets[[a]],sets[[b]]))) |>
    left_join(scores |> filter(disease==a) |>
      select(taxon,direction_a=direction,selected_a=selected),by="taxon") |>
    left_join(scores |> filter(disease==b) |>
      select(taxon,direction_b=direction,selected_b=selected),by="taxon") |>
    mutate(pair=paste(a,b,sep=" vs "),
           both_markers=coalesce(selected_a,FALSE)&coalesce(selected_b,FALSE),
           category=case_when(
             is.na(direction_a)|is.na(direction_b) ~ "Missing",
             both_markers & direction_a!=direction_b ~ "Inconsistent (all markers)",
             both_markers & direction_a==direction_b ~ "Consistent (all markers)",
             direction_a!=direction_b ~ "Inconsistent (some markers)",
             TRUE ~ "Consistent (some markers)"))
}))
three_detail <- data.frame(taxon=membership$taxon) |>
  left_join(scores |> filter(disease=="Asthma") |>
    select(taxon,AS_direction=direction,AS_selected=selected),by="taxon") |>
  left_join(scores |> filter(disease=="COPD") |>
    select(taxon,COPD_direction=direction,COPD_selected=selected),by="taxon") |>
  left_join(scores |> filter(disease=="Tuberculosis") |>
    select(taxon,TB_direction=direction,TB_selected=selected),by="taxon") |>
  mutate(across(ends_with("_selected"),~coalesce(.x,FALSE)))
classify_three <- function(dirs,selected) {
  if(anyNA(dirs)) return("Missing")
  if(length(unique(dirs))==1L) {
    if(all(selected)) return("Consistent (all markers)")
    return("Consistent (some markers)")
  }
  if(all(selected)) "Inconsistent (all markers)" else "Inconsistent (some markers)"
}
three_detail$category <- vapply(seq_len(nrow(three_detail)),function(i) {
  z <- three_detail[i,]
  classify_three(c(z$AS_direction,z$COPD_direction,z$TB_direction),
                 as.logical(c(z$AS_selected,z$COPD_selected,z$TB_selected)))
},character(1))
three_detail$pair <- "Asthma vs COPD vs Tuberculosis"
categories <- c("Inconsistent (all markers)",
                "Inconsistent (some markers)","Missing",
                "Consistent (some markers)",
                "Consistent (all markers)")
summary_counts <- bind_rows(
  pair_detail |> count(pair,category,name="n"),
  three_detail |> count(pair,category,name="n")) |>
  complete(pair,category=categories,fill=list(n=0L)) |>
  group_by(pair) |>
  mutate(total_markers=sum(n),proportion=n/total_markers) |>
  ungroup()
stopifnot(all(abs((summary_counts |> group_by(pair) |> summarise(total=sum(proportion),.groups="drop") |> pull(total))-1)<1e-10))
if(sum(three_detail$category%in%categories[1:2])!=43L||sum(three_detail$category%in%categories[4:5])!=30L||sum(three_detail$category=="Missing")!=27L)
  warning("Figure 5B three-disease proportions differ from manuscript")
save_csv(pair_detail,"Figure5B_pairwise_marker_detail.csv")
save_csv(three_detail,"Figure5B_three_disease_marker_detail.csv")
save_csv(summary_counts,"Figure5B_direction_category_counts.csv")

cohort <- load_case_control_cohorts()
counts <- cohort$counts
samples <- cohort$samples |> filter(Body_Site=="Sputum",disease%in%DISEASES)
stopifnot(setequal(unique(samples$disease),DISEASES))
save_csv(samples |> count(disease,study,group,name="n_samples"),"Figure5C_cohort_counts.csv")

warning("Figure 5C uses full-cohort WeDiCS features; it is an exploratory classification analysis")
study_sets <- lapply(DISEASES,function(d) sort(unique(samples$study[samples$disease==d])))
names(study_sets) <- DISEASES
stopifnot(all(lengths(study_sets)>=2L))
folds <- expand.grid(study_sets,stringsAsFactors=FALSE)
names(folds) <- DISEASES
features <- intersect(membership$taxon,rownames(counts))
stopifnot(length(features)>=2L)
save_csv(data.frame(taxon=features),"Figure5C_fixed_WeDiCS_features.csv")
clr <- log(counts+0.5)
clr <- sweep(clr,2,colMeans(clr),"-")
tasks <- c("AS vs COPD vs TB","Disease vs Control")
make_labels <- function(sm,task) {
  if(task==tasks[1]) sm <- sm |> filter(group=="case")
  sm <- sm |> mutate(label=case_when(
    task==tasks[2] & group=="case" ~ "Disease",
    group=="control" ~ "Control",TRUE ~ disease))
  sm |> distinct(sample_id,.keep_all=TRUE)
}
auc_ovr <- function(truth,prob,classes) {
  mean(vapply(classes,function(k) {
    yy <- truth==k
    if(length(unique(yy))<2L) return(NA_real_)
    as.numeric(pROC::auc(pROC::roc(yy,prob[,k],direction="<",quiet=TRUE)))
  },numeric(1)))
}
fit_fold <- function(i,task) {
  held <- unique(as.character(unlist(folds[i,,drop=FALSE],use.names=FALSE)))
  sm <- make_labels(samples,task)
  tr <- sm |> filter(!study %in% held)
  te <- sm |> filter(study %in% held)
  classes <- if(task==tasks[2]) c("Disease","Control") else DISEASES
  out <- data.frame(task=task,fold=i,held_out=paste(held,collapse=";"),
                    n_train=nrow(tr),n_test=nrow(te),n_features=length(features),
                    AUC=NA_real_,ACC=NA_real_,reason=NA_character_)
  if(!setequal(unique(tr$label),classes) || !setequal(unique(te$label),classes)) {
    out$reason <- "At least one class absent in train or test"
    return(out)
  }
  xtr <- data.frame(t(clr[features,tr$sample_id,drop=FALSE]),check.names=FALSE)
  xte <- data.frame(t(clr[features,te$sample_id,drop=FALSE]),check.names=FALSE)
  colnames(xtr) <- colnames(xte) <- make.names(features,unique=TRUE)
  model <- randomForest::randomForest(x=xtr,y=factor(tr$label,levels=classes),ntree=500)
  prob <- predict(model,newdata=xte,type="prob")[,classes,drop=FALSE]
  pred <- classes[max.col(prob,ties.method="first")]
  out$AUC <- auc_ovr(te$label,prob,classes)
  out$ACC <- mean(pred==te$label)
  out
}
performance <- bind_rows(lapply(tasks,function(task)
  bind_rows(lapply(seq_len(nrow(folds)),fit_fold,task=task))))
performance_summary <- performance |>
  group_by(task) |>
  summarise(mean_AUC=mean(AUC,na.rm=TRUE),mean_ACC=mean(ACC,na.rm=TRUE),
            n_valid=sum(is.finite(AUC)),.groups="drop") |>
  mutate(across(c(mean_AUC,mean_ACC),~ifelse(is.nan(.x),NA_real_,.x)))
save_csv(performance,"Figure5C_pseudo_LOSO_folds.csv")
save_csv(performance_summary,"Figure5C_pseudo_LOSO_summary.csv")
theta <- seq(0,2*pi,length.out=500)
centers <- data.frame(disease=DISEASES,
                      cx=c(-0.9,0.9,0),cy=c(0.5,0.5,-0.8))
circles <- bind_rows(lapply(seq_len(nrow(centers)),function(i) {
  data.frame(disease=centers$disease[i],
             x=centers$cx[i]+1.55*cos(theta),
             y=centers$cy[i]+1.55*sin(theta))
}))
positions <- data.frame(
  region=c("Asthma","COPD","Tuberculosis","Asthma + COPD",
           "Asthma + Tuberculosis","COPD + Tuberculosis",
           "Asthma + COPD + Tuberculosis"),
  x=c(-1.43,1.43,0,0,-0.96,0.96,0),
  y=c(1.08,1.08,-1.80,1.37,-0.49,-0.49,0.10)) |>
  left_join(venn_counts,by="region") |>
  mutate(n=coalesce(n,0L),same_direction=coalesce(same_direction,0L),total_label=paste(n,"markers"),
         same_label=ifelse(same_direction>0,
                           paste(same_direction,"same direction"),""))
venn_palette <- c(Asthma="#C85C54",COPD="#E99B25",Tuberculosis="#168A75")

###Fig5A
pA <- ggplot() +
  geom_polygon(data=circles,aes(x,y,group=disease,fill=disease),
               alpha=.14,colour=NA) +
  geom_path(data=circles,aes(x,y,group=disease,colour=disease),linewidth=1.2) +
  geom_text(data=positions,aes(x,y,label=total_label),fontface="bold",size=4.6) +
  geom_text(data=positions |> filter(same_direction>0),
            aes(x,y=y-.26,label=same_label),size=4.1) +
  annotate("text",x=-2.34,y=1.76,label="Asthma",fontface="bold",size=5.7) +
  annotate("text",x=2.34,y=1.76,label="COPD",fontface="bold",size=5.7) +
  annotate("text",x=0,y=-2.38,label="Tuberculosis",fontface="bold",size=5.7) +
  scale_fill_manual(values=venn_palette) +
  scale_colour_manual(values=venn_palette) +
  coord_equal(xlim=c(-2.65,2.65),ylim=c(-2.55,2.25),expand=FALSE) +
  labs(tag="A") + theme_void(base_size=13) +
  theme(legend.position="none",plot.tag=element_text(face="bold",size=22),
        plot.margin=margin(8,8,8,8))

category_colors <- c("Inconsistent (all markers)"="#C85C54",
                     "Inconsistent (some markers)"="#E99B25",
                     "Missing"="#B9C2C0",
                     "Consistent (some markers)"="#82BFA4",
                     "Consistent (all markers)"="#168A75")
pair_labels <- c("Asthma vs COPD"="AS vs COPD",
                 "Asthma vs Tuberculosis"="AS vs TB",
                 "COPD vs Tuberculosis"="COPD vs TB",
                 "Asthma vs COPD vs Tuberculosis"="AS vs COPD vs TB")
bar_data <- summary_counts |>
  mutate(category=factor(category,levels=rev(categories)),
         pair=factor(pair,levels=rev(names(pair_labels)),
                     labels=rev(unname(pair_labels))))

###Fig5B
pB <- ggplot(bar_data,aes(x=proportion,y=pair,fill=category)) +
  geom_col(width=.46) +
  scale_fill_manual(values=category_colors,breaks=categories,drop=FALSE) +
  scale_x_continuous(labels=function(x)sprintf("%.0f",100*x),
                     breaks=seq(0,1,.25),limits=c(0,1),expand=c(0,0)) +
  labs(tag="B",x="Proportion (%)",y=NULL,fill=NULL) +
  theme_bw(base_size=13) +
  theme(panel.grid.major.y=element_blank(),
        plot.tag=element_text(face="bold",size=22),
        legend.position="bottom") +
  guides(fill=guide_legend(nrow=3,byrow=TRUE))

perf_plot <- performance_summary |>
  mutate(task=factor(task,levels=tasks)) |>
  pivot_longer(c(mean_AUC,mean_ACC),names_to="metric",values_to="value")

###Fig5C
pC <- ggplot(perf_plot,aes(x=task,y=value,fill=metric)) +
  geom_col(position=position_dodge(.7),width=.5,na.rm=TRUE) +
  geom_text(aes(label=ifelse(is.finite(value),sprintf("%.2f",value),"NA")),
            position=position_dodge(.7),vjust=-.2,size=4.4,na.rm=TRUE) +
  scale_fill_manual(values=c(mean_AUC="#385B91",mean_ACC="#B65F63"),
                    labels=c(mean_AUC="Mean AUC",mean_ACC="Mean ACC")) +
  coord_cartesian(ylim=c(0,1.05)) +
  labs(tag="C",x=NULL,y="Performance score",fill=NULL) +
  theme_bw(base_size=13) +
  theme(axis.text.x=element_text(angle=18,hjust=1),
        plot.tag=element_text(face="bold",size=22),legend.position="bottom")

save_figure(pA,"Figure5_A",10,7)
save_figure(pB,"Figure5_B",8,8)
save_figure(pC,"Figure5_C_pseudo_LOSO",8,8)
save_figure(pA/(pB+pC),"Figure5_ABC_pseudo_LOSO",14,12)
