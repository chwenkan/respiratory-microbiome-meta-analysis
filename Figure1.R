# Figure 1
# Packages referenced (including embedded helpers): ANCOMBC, dplyr, forcats, ggplot2, ggsci, pROC, phyloseq, readr, tibble.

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
###Fig1A
library(readr)
library(phyloseq)
library(ggsci)
library(ggplot2)
library(dplyr)
library(forcats)

ps.16s <- read_final_ps(genus=FALSE)
stopifnot(inherits(ps.16s, "phyloseq"), phyloseq::nsamples(ps.16s) == 39841L)
meta1 <- as(phyloseq::sample_data(ps.16s), "data.frame")
stopifnot(nrow(meta1) == 39841L, "Project_ID" %in% names(meta1),
          dplyr::n_distinct(meta1$Project_ID) == 325L)
meta1_dataframe <- meta1
final1 <- data.frame(N_samples = nrow(meta1_dataframe),
                     N_projects = dplyr::n_distinct(meta1_dataframe$Project_ID))
write.csv(final1, "data/processed/Figure1_final_sample_project_counts.csv", row.names = FALSE)
flow_path1 <- "data/raw/collection_flow_counts.csv"
if (file.exists(flow_path1)) {
  flow <- read.csv(flow_path1, check.names = FALSE)
  stopifnot(nrow(flow)>0,all(c("Stage", "N") %in% names(flow)),all(is.finite(flow$N)),all(flow$N>=0))
  flow$Stage <- factor(flow$Stage, levels = rev(flow$Stage))
  flow$Label <- paste0(as.character(flow$Stage), "\n(n=", format(flow$N,big.mark=","), ")")
  pA <- ggplot(flow,aes(x=0,y=Stage,label=Label)) +
    geom_label(fill="#E9F0F4",color="#24485D",size=4,label.size=.3,
               label.padding=grid::unit(.45,"lines")) + theme_void() + xlim(-.8,.8)
  ggsave("figures/Figure1A.pdf",pA,width=5,height=6)
} else warning("Figure 1A skipped: supply the original collection_flow_counts.csv; historical screening counts cannot be inferred from the final RDS.")

###Fig1B
meta1$Age_Group_new <- dplyr::case_when(
  meta1$Age_Group %in% c("0-3") ~ "0-3",
  meta1$Age_Group %in% c("3-18") ~ "3-18",
  meta1$Age_Group %in% c("18-35", "35-45", "45-60") ~ "18-60",
  meta1$Age_Group %in% c("65-75", "75+") ~ "60+",
  TRUE ~ NA_character_
)
data <- as.data.frame(table(meta1$Age_Group_new,useNA = "ifany"))
names(data) <- c("Age", "Count")
data$Age <- as.character(data$Age) 
data$Age[is.na(data$Age)] <- "NA"
data$Age <- fct_explicit_na(data$Age, na_level = "NA")
data$Age <- factor(data$Age, levels = c("NA", "0-3", "3-18", "18-60", "60+"))
data <- data %>%
  arrange(Age) %>%
  mutate(
    Fraction = Count / sum(Count),
    ymax = cumsum(Fraction),
    ymin = lag(ymax, default = 0),
    Percent = paste0(round(Fraction*100,1), "%")
  )
pB <- ggplot(data, aes(ymax=ymax, ymin=ymin, xmax=4, xmin=3, fill=Age)) +
  geom_rect() +
  coord_polar(theta="y") +
  xlim(c(2, 4)) +
  theme_void() +
  geom_text(aes(x=3.5, y=(ymin+ymax)/2, label=paste0(Age, "\n(", Count, ")\n", Percent)),
            color="black", size=4) +
  scale_fill_manual(values=c("#D7DBDD","#E7EAF6FF","#C5CAE9FF","#9FA7D9FF", "#7985cbff")) +
  theme(legend.position = "none") +
  annotate("text", x=2, y=0.5, label="Age", size=5, fontface="bold")
write_table(data,"data/processed/Figure1B_metadata_summary.csv")
print(pB)
ggsave("figures/Figure1B.pdf", pB, width = 6, height = 5)

###Fig1C
library(ggplot2)
library(dplyr)
data <- as.data.frame(table(meta1$Sex,useNA = "ifany"))
names(data) <- c("Sex", "Count")
data$Sex <- as.character(data$Sex) 
data$Sex[is.na(data$Sex)] <- "N/A"
data <- data %>%
  mutate(
    Fraction = Count / sum(Count),
    Percent = paste0(round(Fraction * 100, 1), "%"),
    ymax = cumsum(Fraction),
    ymin = c(0, head(ymax, n=-1))
  )
pC <- ggplot(data, aes(ymax=ymax, ymin=ymin, xmax=4, xmin=3, fill=Sex)) +
  geom_rect() +
  coord_polar(theta="y") +
  xlim(c(2, 4)) +
  theme_void() +
  geom_text(aes(x=3.5, y=(ymin+ymax)/2, label=paste0(Sex, "\n(", Count, ")\n", Percent)),
            color="black", size=4) +
  scale_fill_manual(values=c("#5DADE2", "#F5B041", "#D7DBDD")) +
  theme(legend.position = "none") +
  annotate("text", x=2, y=0.5, label="Sex", size=5, fontface="bold")
write_table(data,"data/processed/Figure1C_metadata_summary.csv")
print(pC)
ggsave("figures/Figure1C.pdf", pC, width = 6, height = 5)

###Fig1D
library(ggplot2)
library(dplyr)
data <- as.data.frame(table(meta1$Continent,useNA = "ifany"))
names(data) <- c("Area", "Count")
data$Area <- as.character(data$Area) 
data$Area[is.na(data$Area)] <- "N/A"
data <- data %>%
  mutate(
    Fraction = Count / sum(Count),
    Percent = paste0(round(Fraction * 100, 1), "%"),
    ymax = cumsum(Fraction),
    ymin = c(0, head(ymax, n=-1))
  )
pD <- ggplot(data, aes(ymax=ymax, ymin=ymin, xmax=4, xmin=3, fill=Area)) +
  geom_rect() +
  coord_polar(theta="y") +
  xlim(c(2, 4)) +
  theme_void() +
  geom_text(aes(x=3.5, y=(ymin+ymax)/2,
                label=paste0(Area, "\n(", Count, ")\n", Percent)),
            color="black", size=4) +
  scale_fill_manual(values=c("Africa"="#CC0C0099", "Asia"="#5C88DA99","Europe"="#84BD0099","North America"="#FFCD0099","Oceania"="#00B5E299","South America"="#00AF6699", "N/A"="#D7DBDD")) +
  theme(legend.position = "none") +
  annotate("text", x=2, y=0.5, label="Continent", size=5, fontface="bold")
write_table(data,"data/processed/Figure1D_metadata_summary.csv")
print(pD)
ggsave("figures/Figure1D.pdf", pD, width = 6, height = 5)

###Fig1E
data <- as.data.frame(table(meta1$Body_Site,useNA = "ifany"))
names(data) <- c("Site", "Count")
data <- data %>%
  mutate(
    Fraction = Count / sum(Count),
    Percent = paste0(round(Fraction * 100, 1), "%"),
    ymax = cumsum(Fraction),
    ymin = c(0, head(ymax, n=-1))
  )
data$Site <- fct_reorder(data$Site, data$Fraction)
pE <- ggplot(data, aes(x = Fraction, y = Site)) +
  geom_col(fill = "#6C85A3", width = 0.8) +
  geom_text(aes(label = Percent), 
            hjust = -0.1, size = 3.5, color = "black") +
  labs(x = "Proportion", y = NULL) +
  theme_bw() + 
  theme(
    plot.tag = element_text(size = 12, face = "bold"),
    plot.tag.position = c(0.02, 0.98), 
    axis.text = element_text(color = "black", size = 11),
    axis.title.x = element_text(color = "black", size = 13, vjust = -1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.ticks = element_line(color = "black")
  ) +
  theme(aspect.ratio = 1)
write_table(data,"data/processed/Figure1E_metadata_summary.csv")
print(pE)
ggsave("figures/Figure1E.pdf", pE, width = 6, height = 5)

###Fig1F
data <- as.data.frame(table(meta1$Phenotype,useNA = "ifany"))
names(data) <- c("Phenotype", "Count")
data <- data %>%
  mutate(
    Fraction = Count / sum(Count),
    Percent = paste0(round(Fraction * 100, 1), "%"),
    ymax = cumsum(Fraction),
    ymin = c(0, head(ymax, n=-1))
  )
data$Phenotype <- as.character(data$Phenotype)
data_new <- data %>%
  mutate(Phenotype = ifelse(Fraction < 0.02, "Other",Phenotype)) %>%
  group_by(Phenotype) %>%
  summarise(
    Count = sum(Count),
    Fraction = sum(Fraction),
    .groups = "drop"
  ) %>%
  arrange(desc(Fraction)) %>%
  mutate(
    Percent = paste0(round(Fraction * 100, 1), "%"),
    ymax = cumsum(Fraction),
    ymin = lag(ymax, default = 0)
  ) %>%
  as.data.frame()
data_new$Phenotype <- fct_reorder(data_new$Phenotype, data_new$Fraction)
pF <- ggplot(data_new, aes(x = Fraction, y = Phenotype)) +
  geom_col(fill = "#6C85A3", width = 0.8) +
  geom_text(aes(label = Percent), 
            hjust = -0.1, size = 3.5, color = "black") +
  labs(x = "Proportion", y = NULL) +
  theme_bw() + 
  theme(
    plot.tag = element_text(size = 12, face = "bold"),
    plot.tag.position = c(0.02, 0.98), 
    axis.text = element_text(color = "black", size = 11),
    axis.title.x = element_text(color = "black", size = 13, vjust = -1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.ticks = element_line(color = "black")
  ) +
  theme(aspect.ratio = 1)
write_table(data_new,"data/processed/Figure1F_metadata_summary.csv")
print(pF)
ggsave("figures/Figure1F.pdf", pF, width = 6, height = 5)

###Fig1G
if (!"Region_16S" %in% names(meta1)) {
  stop("Region_16S metadata are absent from ps.16s_261029.rds; provide region metadata linked to the same 261029 RDS snapshot")
}
meta2_df <- meta1
data <- as.data.frame(table(meta2_df$Region_16S,useNA = "ifany"))
names(data) <- c("region", "Count")
data$region <- as.character(data$region) 
data$region[is.na(data$region)] <- "NA"
data <- data %>%
  mutate(
    Fraction = Count / sum(Count),
    Percent = paste0(round(Fraction * 100, 1), "%"),
    ymax = cumsum(Fraction),
    ymin = c(0, head(ymax, n=-1))
  )
data_new <- data %>%
  mutate(region = ifelse(Fraction < 0.006, "Other", region)) %>%
  group_by(region) %>%
  summarise(
    Count = sum(Count),
    Fraction = sum(Fraction),
    .groups = "drop"
  ) %>%
  arrange(desc(Fraction)) %>%
  mutate(
    Percent = paste0(round(Fraction * 100, 1), "%"),
    ymax = cumsum(Fraction),
    ymin = lag(ymax, default = 0)
  ) %>%
  as.data.frame()
data_new$region <- fct_reorder(data_new$region, data_new$Fraction)
pG <- ggplot(data_new, aes(x = Fraction, y = region)) +
  geom_col(fill = "#6C85A3", width = 0.8) +
  geom_text(aes(label = Percent), 
            hjust = -0.1, size = 3.5, color = "black") +
  labs(x = "Proportion", y = NULL) +
  theme_bw() + 
  theme(
    plot.tag = element_text(size = 12, face = "bold"),
    plot.tag.position = c(0.02, 0.98), 
    axis.text = element_text(color = "black", size = 11),
    axis.title.x = element_text(color = "black", size = 13, vjust = -1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.ticks = element_line(color = "black")
  ) +
  theme(aspect.ratio = 1)
write_table(data_new,"data/processed/Figure1G_metadata_summary.csv")
print(pG)
ggsave("figures/Figure1G.pdf", pG, width = 6, height = 5)
