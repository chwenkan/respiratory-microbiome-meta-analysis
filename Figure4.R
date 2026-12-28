# Figure 4
# Packages referenced (including embedded helpers): ANCOMBC, Boruta, MMUPHin, RobustRankAggreg, dplyr, e1071, ggplot2, glmnet, pROC, patchwork, phyloseq, purrr, randomForest, scales, tibble, tidyr, tools, vegan, xgboost.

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
suppressPackageStartupMessages({
  library(phyloseq);library(dplyr);library(tidyr);library(tibble);library(purrr)
  library(ANCOMBC);library(MMUPHin);library(RobustRankAggreg);library(glmnet)
  library(xgboost);library(e1071);library(randomForest);library(Boruta);library(pROC)
  library(ggplot2);library(vegan);library(patchwork)
})
METHODS <- c("LASSO","Elastic net","XGBoost","Linear SVM",
             "Random Forest","Boruta")

fit_ranker <- function(method,x,y) {
  if(method=="XGBoost") {
    set.seed(20261208)
    model <- xgboost::xgb.train(
      data=xgboost::xgb.DMatrix(data=x,label=y),
      params=list(objective="binary:logistic",max_depth=2,eta=0.05,
        subsample=0.8,colsample_bytree=0.8,nthread=1),
      nrounds=100,verbose=0)
    imp <- xgboost::xgb.importance(feature_names=colnames(x),model=model)
    return(as.character(imp$Feature))
  }
  if(method=="Random Forest") {
    set.seed(20261208)
    model <- randomForest::randomForest(x=x,y=factor(y,levels=c(0,1)),
      ntree=500,importance=TRUE)
    imp <- randomForest::importance(model,type=1,scale=FALSE)[,1]
    return(names(sort(imp,decreasing=TRUE)))
  }
  model <- e1071::svm(x=x,y=factor(y,levels=c(0,1)),
    type="C-classification",kernel="linear",cost=1,
    scale=TRUE,probability=TRUE)
  w <- as.numeric(crossprod(model$coefs,model$SV))
  colnames(x)[order(abs(w),decreasing=TRUE)]
}

fit_classifier <- function(method,x,y) {
  if(method=="XGBoost") {
    set.seed(20261208)
    model <- xgboost::xgb.train(
      data=xgboost::xgb.DMatrix(data=x,label=y),
      params=list(objective="binary:logistic",max_depth=2,eta=0.05,
        subsample=0.8,colsample_bytree=0.8,nthread=1),
      nrounds=100,verbose=0)
    return(function(newx) as.numeric(stats::predict(
      model,newdata=xgboost::xgb.DMatrix(data=newx))))
  }
  if(method %in% c("Random Forest","Boruta")) {
    set.seed(20261208)
    model <- randomForest::randomForest(x=x,y=factor(y,levels=c(0,1)),
      ntree=500)
    return(function(newx) as.numeric(stats::predict(
      model,newdata=newx,type="prob")[,"1"]))
  }
  model <- e1071::svm(x=x,y=factor(y,levels=c(0,1)),
    type="C-classification",kernel="linear",cost=1,
    scale=TRUE,probability=TRUE)
  function(newx) {
    p <- stats::predict(model,newdata=newx,probability=TRUE)
    as.numeric(attr(p,"probabilities")[,"1"])
  }
}

choose_feature_count <- function(method,x,y,study) {
  candidates <- unique(pmin(c(5L,10L,20L,40L,80L,ncol(x)),ncol(x)))
  candidates <- sort(candidates[candidates>0L])
  failures <- character()
  inner <- lapply(unique(study),function(held) {
    tr <- which(study!=held); te <- which(study==held)
    if(length(unique(y[tr]))<2L || length(unique(y[te]))<2L) {
      failures <<- c(failures,paste0(held,": one class in inner train/test"))
      return(rep(NA_real_,length(candidates)))
    }
    tryCatch({
      inner_x <- x[tr,,drop=FALSE]
      inner_keep <- apply(inner_x,2,stats::sd)>0 & colSums(!is.finite(inner_x))==0
      if(sum(inner_keep)<2L) stop("Insufficient variable inner-training features")
      ranked <- fit_ranker(method,inner_x[,inner_keep,drop=FALSE],y[tr])
      vapply(candidates,function(k) {
        tryCatch({
          features <- head(ranked,k)
          if(!length(features)) stop("No ranked features")
          predict_prob <- fit_classifier(method,
            x[tr,features,drop=FALSE],y[tr])
          prob <- predict_prob(x[te,features,drop=FALSE])
          as.numeric(pROC::auc(pROC::roc(y[te],prob,
            direction="<",quiet=TRUE)))
        },error=function(e) {
          failures <<- c(failures,paste0(held," (k=",k,"): ",
                                         conditionMessage(e)))
          NA_real_
        })
      },numeric(1))
    },error=function(e) {
      failures <<- c(failures,paste0(held," (ranking): ",
                                     conditionMessage(e)))
      rep(NA_real_,length(candidates))
    })
  })
  cv <- do.call(rbind,inner)
  mean_auc <- apply(cv,2,function(z)
    if(any(!is.finite(z))) NA_real_ else mean(z))
  if(all(!is.finite(mean_auc))) {
    detail <- if(length(failures)) paste(unique(failures),collapse=" | ")
              else "No finite AUC in all inner study folds"
    stop("Inner study validation failed: ",detail)
  }
  candidates[which.max(replace(mean_auc,!is.finite(mean_auc),-Inf))]
}

fit_one <- function(method,x,y,study) {
  if(method %in% c("LASSO","Elastic net")) {
    alpha <- if(method=="LASSO") 1 else 0.5
    nfolds <- min(5L,as.integer(min(table(y))))
    if(nfolds<3L) stop("Too few samples per class for inner CV")
    set.seed(20261208)
    fit <- glmnet::cv.glmnet(x,y,family="binomial",alpha=alpha,
                             nfolds=nfolds,standardize=TRUE)
    beta <- as.matrix(stats::coef(fit,s="lambda.1se"))
    selected <- setdiff(rownames(beta)[beta[,1]!=0],"(Intercept)")
    predict_prob <- function(newx) as.numeric(stats::predict(
      fit,newx=newx,s="lambda.1se",type="response"))
    return(list(markers=selected,predict_prob=predict_prob))
  }
  if(method=="XGBoost") {
    k <- choose_feature_count(method,x,y,study)
    selected <- head(fit_ranker(method,x,y),k)
    if(!length(selected)) return(list(markers=character(),predict_prob=NULL))
    classifier <- fit_classifier(method,x[,selected,drop=FALSE],y)
    predict_prob <- function(newx) classifier(newx[,selected,drop=FALSE])
    return(list(markers=selected,predict_prob=predict_prob))
  }
  if(method=="Linear SVM") {
    k <- choose_feature_count(method,x,y,study)
    selected <- head(fit_ranker(method,x,y),k)
    classifier <- fit_classifier(method,x[,selected,drop=FALSE],y)
    predict_prob <- function(newx) classifier(newx[,selected,drop=FALSE])
    return(list(markers=selected,predict_prob=predict_prob))
  }
  if(method=="Random Forest") {
    k <- choose_feature_count(method,x,y,study)
    selected <- head(fit_ranker(method,x,y),k)
    classifier <- fit_classifier(method,x[,selected,drop=FALSE],y)
    predict_prob <- function(newx) classifier(newx[,selected,drop=FALSE])
    return(list(markers=selected,predict_prob=predict_prob))
  }
  if(method=="Boruta") {
    set.seed(20261208)
    boruta_x <- as.data.frame(x)
    colnames(boruta_x) <- colnames(x)
    boruta_fit <- tryCatch(
      Boruta::Boruta(x=boruta_x,
        y=factor(y,levels=c(0,1)),doTrace=0,maxRuns=100),
      error=function(e) stop("Boruta fitting failed: ",
                             conditionMessage(e),call.=FALSE))
    selected <- tryCatch(
      Boruta::getSelectedAttributes(boruta_fit,withTentative=FALSE),
      error=function(e) stop("Boruta feature extraction failed: ",
                             conditionMessage(e),call.=FALSE))
    if(!length(selected)) return(list(markers=character(),predict_prob=NULL))
    classifier <- fit_classifier(method,x[,selected,drop=FALSE],y)
    predict_prob <- function(newx) classifier(newx[,selected,drop=FALSE])
    return(list(markers=selected,predict_prob=predict_prob))
  }
  stop("Unknown method: ",method)
}

score <- function(y,prob) {
  if(length(unique(y))<2L || any(!is.finite(prob)))
    return(c(AUC=NA_real_,ACC=NA_real_,BACC=NA_real_))
  pred <- as.integer(prob>=0.5)
  c(AUC=as.numeric(pROC::auc(pROC::roc(y,prob,direction="<",quiet=TRUE))),
    ACC=mean(pred==y),
    BACC=mean(c(mean(pred[y==0]==0),mean(pred[y==1]==1))))
}
wd_scores <- function(da,studies) {
  da |>
    dplyr::mutate(weight=ifelse(is.finite(effect)&effect!=0&is.finite(q_value),
                    (1-pmin(pmax(q_value,0),1))^2,0)) |>
    dplyr::group_by(taxon) |>
    dplyr::summarise(N=length(studies),
      P=sum(weight[is.finite(effect)&effect>0]),Q=sum(weight[is.finite(effect)&effect<0]),.groups="drop") |>
    dplyr::mutate(W=P+Q,Freq=W/N,Consistency=ifelse(W>0,abs(P-Q)/W,0),Score=sqrt(Freq*Consistency)) |>
    dplyr::arrange(taxon)
}
study_effects <- function(sm,counts) {
  dplyr::bind_rows(lapply(split(sm,sm$study),function(z) {
    a <- ancom_effects(counts[,z$sample_id,drop=FALSE],z$group)
    if(nrow(a)) a$study <- unique(z$study) else a$study <- character()
    a
  }))
}
atomic_rds <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp <- paste0(path,".tmp")
  saveRDS(x,tmp)
  if(!file.rename(tmp,path)) { if(!file.copy(tmp,path,overwrite=TRUE)) stop("Cannot save ",path); unlink(tmp) }
}
permutation_one <- function(b,sm_split,counts,taxa,studies,combo_i,full) {
  last <- ""
  for(attempt in 1:4) {
    seed <- if(full) 20261106L+combo_i*100000L+b+attempt*10000000L else
      100000L+(b-1L)*10000L+(attempt-1L)
    set.seed(seed)
    a <- tryCatch({
      effects <- dplyr::bind_rows(lapply(sm_split,function(z) {
        z$group <- sample(z$group)
        da <- ancom_effects(counts[,z$sample_id,drop=FALSE],z$group)
        da$study <- rep(unique(z$study),nrow(da)); da
      }))
      wd_scores(effects,studies)
    },error=function(e)e)
    if(!inherits(a,"error")) {
      v <- setNames(rep(NA_real_,length(taxa)),taxa)
      hit <- intersect(taxa,a$taxon); v[hit] <- a$Score[match(hit,a$taxon)]
      return(v[taxa])
    }
    last <- conditionMessage(a)
  }
  stop("Permutation ",b," failed after four attempts: ",last)
}
select_wedics <- function(sm,counts,da,combo_i,full,cache_file,signature,n_perm=1000L,workers=1L) {
  studies <- sort(unique(sm$study),method="radix")
  stopifnot(setequal(studies,unique(da$study)),n_perm>=1L,workers>=1L)
  observed <- wd_scores(da,studies)
  taxa <- observed$taxon
  if(!length(taxa)) stop("No ANCOM-BC2 taxa for WeDiCS")
  null <- matrix(NA_real_,nrow=length(taxa),ncol=0L,dimnames=list(taxa,NULL))
  if(file.exists(cache_file)) {
    old <- readRDS(cache_file)
    if(!identical(old$signature,signature)||!identical(old$taxa,taxa)||!identical(old$n_perm,n_perm))
      stop("Incompatible permutation checkpoint: ",cache_file,". Remove it or choose a new FIG4_WORK_DIR.")
    null <- old$null
    stopifnot(identical(rownames(null),taxa),ncol(null)<=n_perm)
  }
  sm_split <- split(sm,sm$study)
  batch_size <- max(1L,workers)
  while(ncol(null)<n_perm) {
    ids <- seq.int(ncol(null)+1L,min(n_perm,ncol(null)+batch_size))
    run <- function(b) permutation_one(b,sm_split,counts,taxa,studies,combo_i,full)
    vals <- if(.Platform$OS.type=="unix"&&workers>1L)
      parallel::mclapply(ids,run,mc.cores=min(workers,length(ids)),mc.preschedule=FALSE,mc.set.seed=FALSE) else lapply(ids,run)
    if(any(vapply(vals,inherits,logical(1),"try-error"))) stop("At least one permutation worker failed; inspect the last output")
    block <- do.call(cbind,vals); stopifnot(identical(rownames(block),taxa))
    null <- cbind(null,block)
    atomic_rds(list(signature=signature,taxa=taxa,n_perm=n_perm,null=null),cache_file)
    if(ncol(null)%%max(25L,batch_size)==0L||ncol(null)==n_perm)
      message(basename(cache_file),": ",ncol(null),"/",n_perm," permutations")
  }
  cutoff <- apply(null,1,function(v) {
    v<-v[is.finite(v)]; if(!length(v)) NA_real_ else as.numeric(quantile(v,.90,names=FALSE))
  })
  observed |>
    dplyr::mutate(null_q90=cutoff[match(taxon,taxa)],n_perm_valid=rowSums(is.finite(null))[match(taxon,taxa)],
      n_perm_requested=n_perm,selected=is.finite(Score)&is.finite(null_q90)&Score>null_q90)
}
mean_es_markers <- function(da) da |>
  dplyr::filter(is.finite(effect)) |>
  dplyr::group_by(taxon) |>
  dplyr::summarise(pos=any(effect>0),neg=any(effect<0),score=mean(effect),.groups="drop") |>
  dplyr::filter(!(pos&neg),score!=0) |>
  dplyr::arrange(dplyr::desc(abs(score)),taxon) |> dplyr::pull(taxon) |> head(50)
rra_markers <- function(da,studies) {
  tab <- lapply(c(1,-1),function(sgn) {
    ranked <- lapply(studies,function(s) da |>
      dplyr::filter(study==s,is.finite(effect),sign(effect)==sgn,is.finite(q_value)) |>
      dplyr::arrange(q_value,taxon) |> dplyr::pull(taxon))
    ranked <- ranked[lengths(ranked)>0L]
    if(length(ranked)<2L) return(tibble::tibble(taxon=character(),rra_p=numeric()))
    a <- RobustRankAggreg::aggregateRanks(glist=ranked)
    tibble::tibble(taxon=as.character(a$Name),rra_p=as.numeric(a$Score))
  }) |> dplyr::bind_rows()
  tab |> dplyr::filter(is.finite(rra_p),rra_p<.10) |> dplyr::distinct(taxon) |> dplyr::pull(taxon)
}
vote_markers <- function(da,studies) da |>
  dplyr::filter(study%in%studies,is.finite(effect)) |>
  dplyr::group_by(taxon) |>
  dplyr::summarise(pos=sum(effect>0),neg=sum(effect<0),.groups="drop") |>
  dplyr::filter(pmax(pos,neg)>=ceiling(length(studies)/2),pos!=neg) |>
  dplyr::pull(taxon)
mmuphin_correct <- function(sm,counts) {
  x <- counts[,sm$sample_id,drop=FALSE]; depth <- colSums(x)
  if(any(depth<=0)||any(!is.finite(depth))) stop("Invalid library size for MMUPHin")
  rel <- sweep(x,2,depth,"/"); rel <- rel[rowSums(rel)>0,,drop=FALSE]
  md <- data.frame(study=factor(sm$study),group=factor(sm$group,levels=c("control","case")),row.names=sm$sample_id)
  fit <- MMUPHin::adjust_batch(feature_abd=rel,batch="study",covariates="group",data=md,
             control=list(verbose=FALSE,maxit=100,zero_inflation=FALSE))
  adj <- as.matrix(fit$feature_abd_adj)[rownames(rel),sm$sample_id,drop=FALSE]
  if(any(!is.finite(adj))||any(colSums(adj)<=0)) stop("Invalid MMUPHin adjusted profile")
  adj <- pmax(adj,0); adj <- sweep(adj,2,colSums(adj),"/")
  list(before=rel,after=adj,md=md)
}
batch_r2 <- function(x,md) {
  set.seed(20261116)
  a <- vegan::adonis2(vegan::vegdist(t(x),method="bray")~group+study,data=md,by="margin",permutations=999)
  c(R2=as.numeric(a["study","R2"]),p_value=as.numeric(a["study","Pr(>F)"]))
}
mmuphin_markers <- function(sm,counts,corrected=NULL) {
  if(is.null(corrected)) corrected <- mmuphin_correct(sm,counts)
  da <- ancom_effects(round(corrected$after*1e6),sm$group)
  dplyr::filter(da,is.finite(q_value),q_value<.05,is.finite(effect),effect!=0)
}
common_rf <- function(train,test,markers,method,counts) {
  train_taxa <- rownames(counts)[rowSums(counts[,train$sample_id,drop=FALSE]>0)>0]
  test_taxa <- rownames(counts)[rowSums(counts[,test$sample_id,drop=FALSE]>0)>0]
  markers <- Reduce(intersect,list(unique(as.character(markers)),train_taxa,test_taxa))
  result <- tibble::tibble(method=method,n_markers=length(markers),markers=paste(markers,collapse=";"),
    AUC=NA_real_,ACC=NA_real_,BACC=NA_real_,reason=NA_character_)
  if(!length(markers)) { result$reason<-"No markers selected"; return(result) }
  if(length(unique(train$group))<2L||length(unique(test$group))<2L) {
    result$reason<-"Single-class training or test set"; return(result)
  }
  tryCatch({
    ref <- if(method=="All taxa") train_taxa else rownames(counts)
    xtr <- clr_profiles(counts,train$sample_id,ref)[,markers,drop=FALSE]
    xte <- clr_profiles(counts,test$sample_id,ref)[,markers,drop=FALSE]
    set.seed(if(method%in%METHODS) 20261208 else 20261106)
    fit <- randomForest::randomForest(x=xtr,y=factor(train$group,levels=c("control","case")),ntree=500)
    p <- as.numeric(predict(fit,xte,type="prob")[,"case"])
    y <- as.integer(test$group=="case"); pred<-as.integer(p>=.5)
    result$AUC<-auc_binary(y,p); result$ACC<-mean(pred==y)
    result$BACC<-mean(c(mean(pred[y==0]==0),mean(pred[y==1]==1)))
    result
  },error=function(e) { result$reason<-conditionMessage(e);result })
}
select_ml <- function(method,sm,counts) {
  x <- clr_profiles(counts,sm$sample_id)
  y <- as.integer(sm$group=="case")
  keep <- colSums(!is.finite(x))==0&apply(x,2,stats::sd)>0
  x <- x[,keep,drop=FALSE]
  if(ncol(x)<2L||length(unique(y))<2L||min(table(y))<3L) stop("Insufficient variable features or class samples")
  fit_one(method,x,y,sm$study)
}
classify_consistency <- function(markers,da,studies) {
  if(!length(markers)) return(tibble::tibble(taxon=character(),n_studies=integer(),n_positive=integer(),n_negative=integer(),n_zero=integer(),n_missing=integer(),status=character()))
  tab <- tidyr::crossing(taxon=unique(markers),study=studies) |>
    dplyr::left_join(dplyr::select(da,taxon,study,effect),by=c("taxon","study"))
  tab |> dplyr::group_by(taxon) |>
    dplyr::summarise(n_studies=dplyr::n(),n_positive=sum(is.finite(effect)&effect>0),
      n_negative=sum(is.finite(effect)&effect<0),n_zero=sum(is.finite(effect)&effect==0),
      n_missing=sum(!is.finite(effect)),.groups="drop") |>
    dplyr::mutate(status=dplyr::case_when(
      n_positive>0&n_negative>0~"Inconsistent",
      n_positive+n_negative==0~"Not evaluable",
      n_positive+n_negative==n_studies~"Consistent",
      TRUE~"Missing"))
}
fig4_root <- Sys.getenv("FIG4_WORK_DIR","data/processed/Figure4")
dir.create(fig4_root,recursive=TRUE,showWarnings=FALSE)
fig4_root <- normalizePath(fig4_root,mustWork=TRUE)
full_dir <- file.path(fig4_root,"marker_consistency_all_studies_V2")
for(d in c(full_dir,file.path(fig4_root,"checkpoints"))) dir.create(d,recursive=TRUE,showWarnings=FALSE)
n_perm <- as.integer(Sys.getenv("WEDICS_N_PERM","1000")); workers <- as.integer(Sys.getenv("WEDICS_N_WORKERS","1"))
stopifnot(is.finite(n_perm),n_perm>=1L,is.finite(workers),workers>=1L)
if(n_perm!=1000L) warning("Non-publication permutation count: outputs are a pilot only")
input_paths <- vapply(c("ps.16s_261029.rds","final_disease_site_counts_261029.csv","nine_combos_project_classification_261029.csv"),raw_file,character(1))
signature <- list(md5=unname(tools::md5sum(input_paths)),
                  code=unname(tools::md5sum("Figure4.R")),
                  struc_zero=ANCOM_STRUCTURAL_ZERO,min_mean_ra=MIN_MEAN_RA,n_perm=n_perm,
                  ANCOMBC=as.character(packageVersion("ANCOMBC")))
writeLines(c(capture.output(str(signature)),capture.output(sessionInfo())),file.path(fig4_root,"analysis_provenance.txt"))
cohort <- load_case_control_cohorts(); counts <- cohort$counts; samples <- cohort$samples; plan <- cohort$plan
write_table(plan |> mutate(studies=vapply(studies,paste,character(1),collapse=";")),file.path(fig4_root,"analysis_plan.csv"))
write_table(samples |> count(Combo,disease,Body_Site,study,group,name="N"),file.path(fig4_root,"cohort_counts.csv"))
full_markers <- list(); full_support <- list(); full_da <- list(); batch_tables <- list(); batch_support <- list(); folds <- list(); ml_errors <- list()
non_ml <- c("WeDiCS (90% null)","MMUPHin + ANCOM-BC2 (q < 0.05)","Mean ES (top 50)","RRA (p < 0.10)","Voting (>=50%)","All taxa")
main_methods <- c(non_ml,"LASSO")
for(i in seq_len(nrow(plan))) {
  z <- plan[i,]; key <- paste(z$disease,z$Body_Site,sep="__")
  message("Figure 4: ",key)
  sm <- samples |> filter(Combo==z$Combo) |> arrange(study,sample_id)
  studies <- z$studies[[1]]
  da <- study_effects(sm,counts)
  if(!setequal(unique(da$study),studies)) stop("Missing original ANCOM-BC2 study effects: ",key)
  full_da[[key]] <- da |> mutate(disease=z$disease,Body_Site=z$Body_Site,site_key=key)
  ###Fig4A/B
  corrected <- mmuphin_correct(sm,counts)
  a <- batch_r2(corrected$before,corrected$md); b <- batch_r2(corrected$after,corrected$md)
  batch_tables[[key]] <- tibble(disease=z$disease,Body_Site=z$Body_Site,n_studies=length(studies),n_samples=nrow(sm),
    R2_before=a[["R2"]],R2_after=b[["R2"]],p_before=a[["p_value"]],p_after=b[["p_value"]])
  mm <- mmuphin_markers(sm,counts,corrected)
  bs <- crossing(taxon=mm$taxon,study=studies) |> left_join(select(mm,taxon,corrected_effect=effect,corrected_q=q_value),by="taxon") |>
    left_join(select(da,taxon,study,raw_effect=effect),by=c("taxon","study")) |>
    mutate(supported=is.finite(raw_effect)&raw_effect!=0&sign(raw_effect)==sign(corrected_effect))
  batch_support[[key]] <- bs |> group_by(taxon) |> summarise(n_studies=n(),n_support=sum(supported),
    support_proportion=n_support/n_studies,corrected_effect=first(corrected_effect),corrected_q=first(corrected_q),.groups="drop") |>
    mutate(disease=z$disease,Body_Site=z$Body_Site,support_class=case_when(n_support==0~"0",n_support==n_studies~"100%",
      support_proportion<.5~"<50%",support_proportion==.5~"50%",TRUE~">50%"))
  wd <- select_wedics(sm,counts,da,i,TRUE,file.path(fig4_root,"checkpoints",paste0("full_",key,".rds")),signature,n_perm,workers)
  write_table(wd,file.path(full_dir,paste0("full_WEDICS_q90_",key,".csv")))
  full_sel <- setNames(list(wd$taxon[wd$selected],mm$taxon,mean_es_markers(da),rra_markers(da,studies),
    vote_markers(da,studies),rownames(counts)[rowSums(counts[,sm$sample_id,drop=FALSE]>0)>0]),non_ml)
  ###Fig4D
  full_lasso <- tryCatch(select_ml("LASSO",sm,counts),error=function(e)e)
  if(inherits(full_lasso,"error")) { ml_errors[[paste0(key,"_full")]] <- tibble(key=key,held_out="FULL",method="LASSO",reason=conditionMessage(full_lasso)); full_sel[["LASSO"]]<-character() }
  else full_sel[["LASSO"]]<-full_lasso$markers
  for(m in names(full_sel)) {
    ids <- unique(full_sel[[m]])
    full_markers[[paste(key,m)]] <- tibble(disease=rep(z$disease,length(ids)),Body_Site=rep(z$Body_Site,length(ids)),method=rep(m,length(ids)),taxon=ids)
    support <- classify_consistency(ids,da,studies)
    if(nrow(support)) full_support[[paste(key,m)]] <- support |> mutate(disease=z$disease,Body_Site=z$Body_Site,method=m)
  }
  ###Fig4C / FigS5A/B
  for(held in studies) {
    message("  Held out: ",held)
    train <- sm |> filter(study!=held); test <- sm |> filter(study==held)
    stopifnot(length(intersect(train$sample_id,test$sample_id))==0L,!held%in%unique(train$study))
    if("BioSample"%in%names(sm)) {
      btr<-train$BioSample[!is.na(train$BioSample)&nzchar(train$BioSample)]
      bte<-test$BioSample[!is.na(test$BioSample)&nzchar(test$BioSample)]
      if(length(intersect(btr,bte))) stop("Repeated BioSample across outer folds: ",key," / ",held,". Use the deduplicated final dataset.")
    }
    tr_studies <- setdiff(studies,held); dtrain <- da |> filter(study%in%tr_studies)
    safeheld <- gsub("[^A-Za-z0-9_.-]+","_",held)
    wdtr <- select_wedics(train,counts,dtrain,i,FALSE,file.path(fig4_root,"checkpoints",paste0("outer_",key,"__",safeheld,".rds")),signature,n_perm,workers)
    write_table(wdtr,file.path(fig4_root,"outer_wedics",paste0(key,"__",safeheld,".csv")))
    mmtr <- tryCatch(mmuphin_markers(train,counts),error=function(e)e)
    selections <- setNames(list(wdtr$taxon[wdtr$selected],if(inherits(mmtr,"error")) character() else mmtr$taxon,
       mean_es_markers(dtrain),rra_markers(dtrain,tr_studies),vote_markers(dtrain,tr_studies),
       rownames(counts)[rowSums(counts[,train$sample_id,drop=FALSE]>0)>0]),non_ml)
    error_map <- list()
    if(inherits(mmtr,"error")) error_map[[non_ml[2]]] <- conditionMessage(mmtr)
    for(m in METHODS) {
      ft <- tryCatch(select_ml(m,train,counts),error=function(e)e)
      if(inherits(ft,"error")) { selections[[m]]<-character(); error_map[[m]]<-conditionMessage(ft) }
      else selections[[m]]<-ft$markers
    }
    res <- bind_rows(lapply(names(selections),function(m) {
      v <- common_rf(train,test,selections[[m]],m,counts)
      if(!is.null(error_map[[m]])) v$reason <- error_map[[m]]
      v
    })) |> mutate(disease=z$disease,Body_Site=z$Body_Site,test_study=held,n_train=nrow(train),n_test=nrow(test),
      n_train_studies=length(tr_studies),evaluator="Common random forest",.before=1)
    folds[[paste(key,held)]] <- res
  }
  rm(corrected);gc(FALSE)
}

full_marker_table <- bind_rows(full_markers); support <- bind_rows(full_support)
write_table(bind_rows(full_da),file.path(full_dir,"original_study_ANCOMBC2_all.csv"))
write_table(full_marker_table,file.path(full_dir,"full_cohort_selected_markers.csv"))
write_table(support,file.path(full_dir,"marker_consistency_detail.csv"))
write_table(bind_rows(batch_tables),file.path(fig4_root,"batch_R2_before_after.csv"))
write_table(bind_rows(batch_support),file.path(fig4_root,"marker_directional_support.csv"))
if(length(ml_errors)) write_table(bind_rows(ml_errors),file.path(fig4_root,"full_model_selection_failures.csv"))
detail <- bind_rows(folds)
stopifnot(!anyDuplicated(detail[c("disease","Body_Site","test_study","method")]),
          nrow(detail)==sum(plan$n_studies)*(length(non_ml)+length(METHODS)))
write_table(detail,file.path(fig4_root,"LOSO_all_methods_folds.csv"))
summary <- detail |> group_by(disease,Body_Site,method) |>
  summarise(n_folds=n(),n_valid=sum(is.finite(AUC)),n_no_markers=sum(!is.finite(AUC)&reason=="No markers selected",na.rm=TRUE),
    n_other_failures=sum(!is.finite(AUC))-n_no_markers,mean_AUC=mean_finite(AUC),mean_ACC=mean_finite(ACC),
    mean_BACC=mean_finite(BACC),mean_markers=mean(n_markers),.groups="drop")
write_table(summary,file.path(fig4_root,"LOSO_all_methods_summary.csv"))
overall <- summary |> group_by(method) |> summarise(n_valid_combinations=sum(is.finite(mean_AUC)),
  overall_mean_AUC=mean_finite(mean_AUC),.groups="drop")
write_table(overall,file.path(fig4_root,"LOSO_all_methods_overall.csv"))
ml_overall <- overall |> filter(method%in%METHODS) |> arrange(desc(overall_mean_AUC),method)
if(nrow(ml_overall)&&ml_overall$method[1]!="LASSO") warning("Recalculated best ML method is not LASSO; manuscript/figure require review")
status_counts <- crossing(plan |> select(disease,Body_Site),method=main_methods,status=c("Consistent","Inconsistent","Missing")) |>
  left_join(support |> filter(status!="Not evaluable") |> count(disease,Body_Site,method,status,name="n"),
    by=c("disease","Body_Site","method","status")) |>
  mutate(n=replace_na(n,0L)) |> group_by(disease,Body_Site,method) |>
  mutate(n_markers=sum(n),proportion=ifelse(n_markers>0,n/n_markers,NA_real_)) |> ungroup()
write_table(status_counts,file.path(full_dir,"marker_consistency_by_disease_site.csv"))
method_summary <- status_counts |> group_by(method,status) |> summarise(mean_proportion=mean_finite(proportion),
  n_valid_combos=sum(is.finite(proportion)),.groups="drop")
write_table(method_summary,file.path(full_dir,"marker_consistency_method_means.csv"))
marker_counts <- crossing(plan |> select(disease,Body_Site),method=main_methods) |>
  left_join(full_marker_table |> count(disease,Body_Site,method,name="n_markers"),by=c("disease","Body_Site","method")) |>
  mutate(n_markers=replace_na(n_markers,0L))
write_table(marker_counts,file.path(full_dir,"full_cohort_marker_counts.csv"))
count_tests <- bind_rows(lapply(combn(main_methods,2,simplify=FALSE),function(m) {
  a <- marker_counts |> filter(method==m[1]) |> arrange(disease,Body_Site)
  b <- marker_counts |> filter(method==m[2]) |> arrange(disease,Body_Site)
  p <- if(all(a$n_markers==b$n_markers)) 1 else wilcox.test(a$n_markers,b$n_markers,paired=TRUE,exact=FALSE)$p.value
  tibble(method1=m[1],method2=m[2],P=p)
})) |> mutate(Q_BH=p.adjust(P,method="BH"))
write_table(count_tests,file.path(fig4_root,"TableS2_marker_count_pairwise_Wilcoxon.csv"))
out <- FIGURE_DIR
save_panel <- function(p,name,w,h) {
  ggsave(file.path(out,paste0(name,".pdf")),p,width=w,height=h,bg="white",limitsize=FALSE)
  ggsave(file.path(out,paste0(name,".png")),p,width=w,height=h,dpi=300,bg="white",limitsize=FALSE)
}
site_order <- c("Asthma / Sputum","Tuberculosis / Sputum","COPD / Bronchus","COPD / Sputum","Rhinosinusitis / Nasal","COVID-19 / Throat")
site_labels <- setNames(c("AS-Sputum","TB-Sputum","COPD-Bronchus","COPD-Sputum","CRS-Nasal","COVID-19-Throat"),site_order)
short_site <- function(x) ifelse(x%in%names(site_labels),site_labels[x],x)
###Fig4A
a <- bind_rows(batch_tables) |> mutate(site=factor(paste(disease,Body_Site,sep=" / "),levels=rev(site_order)))
pA <- ggplot(a,aes(y=site)) + geom_segment(aes(x=100*R2_after,xend=100*R2_before,yend=site),colour="#9F9F9F",linewidth=1) +
  geom_point(aes(x=100*R2_before,colour="Before correction",shape="Before correction"),size=3.5) +
  geom_point(aes(x=100*R2_after,colour="MMUPHin corrected",shape="MMUPHin corrected"),size=4) +
  scale_colour_manual(values=c("Before correction"="#D9535A","MMUPHin corrected"="#477FB5")) +
  scale_shape_manual(values=c("Before correction"=16,"MMUPHin corrected"=17)) + scale_y_discrete(labels=short_site) +
  labs(x="Study batch R² (%)",y=NULL,colour=NULL,shape=NULL)+theme_bw(base_size=13)+theme(legend.position="bottom",panel.grid.minor=element_blank())
###Fig4B
b <- bind_rows(batch_support) |> mutate(site=paste(disease,Body_Site,sep=" / ")) |> count(site,support_class,name="n") |>
  complete(site=site_order,support_class=c("0","<50%","50%",">50%","100%"),fill=list(n=0L)) |>
  group_by(site) |> mutate(proportion=if(sum(n)>0)n/sum(n) else NA_real_) |> ungroup() |>
  mutate(site=factor(site,levels=rev(site_order)),support_class=factor(support_class,levels=c("100%",">50%","50%","<50%","0")))
write_table(b,file.path(fig4_root,"Figure4B_values.csv"))
pB <- ggplot(b,aes(x=proportion,y=site,fill=support_class))+geom_col(width=.76,na.rm=TRUE)+
  scale_fill_manual(values=c("0"="#C45C2C","<50%"="#E9A168","50%"="#E8D667",">50%"="#78BA7B","100%"="#238A60"),breaks=c("0","<50%","50%",">50%","100%"))+
  scale_x_continuous(labels=scales::percent_format(),breaks=seq(0,1,.25),limits=c(0,1),expand=c(0,0))+scale_y_discrete(labels=short_site)+
  labs(x="Proportion of corrected markers",y=NULL,fill="Directional support")+theme_bw(base_size=13)+theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank())
heatmap_values <- function(methods) {
  c <- summary |> filter(method%in%methods) |> mutate(site=paste(disease,Body_Site,sep=" / "))
  overall_rows <- c |> group_by(method) |> summarise(mean_AUC=mean_finite(mean_AUC),.groups="drop") |> mutate(site="Overall mean")
  order <- overall_rows |> arrange(desc(mean_AUC),method) |> pull(method)
  bind_rows(c,overall_rows) |> mutate(method=factor(method,levels=rev(order)),site=factor(site,levels=c(site_order,"Overall mean"))) |>
    group_by(site) |> mutate(is_max=is.finite(mean_AUC)&mean_AUC==max(mean_AUC,na.rm=TRUE)) |> ungroup() |>
    mutate(label=ifelse(is.finite(mean_AUC),sprintf("%.2f",mean_AUC),"NA"),
      label=paste0(label,ifelse(!is.na(n_no_markers)&n_no_markers>0,"*",""),ifelse(!is.na(n_other_failures)&n_other_failures>0,"†","")),
      fill_value=ifelse(is.finite(mean_AUC)&mean_AUC>=.5,mean_AUC,NA_real_))
}
heatmap_plot <- function(c) ggplot(c,aes(x=site,y=method))+geom_tile(aes(fill=fill_value),colour="white",linewidth=1.2)+
  geom_text(aes(label=label,colour=ifelse(is_max,"#D21F2A","#20323D"),fontface=ifelse(is.finite(mean_AUC)&mean_AUC>=.70,"bold","plain")),size=4.2,show.legend=FALSE)+
  scale_colour_identity()+scale_fill_gradient(low="#FFFFFF",high="#85BC95",limits=c(.5,1),na.value="white")+
  scale_x_discrete(drop=FALSE,labels=short_site)+labs(x=NULL,y=NULL,fill="Mean AUC")+theme_minimal(base_size=13)+
  theme(axis.text.x=element_text(angle=38,hjust=1),panel.grid=element_blank())
###Fig4C
c <- heatmap_values(main_methods);write_table(c,file.path(fig4_root,"Figure4C_values.csv"));pC<-heatmap_plot(c)
###FigS5A
cs <- heatmap_values(METHODS);write_table(cs,file.path(fig4_root,"FigureS5A_six_ML_values.csv"));ps5a<-heatmap_plot(cs)
###Fig4D
d <- method_summary |> mutate(method=factor(method,levels=rev(levels(c$method))),status=factor(status,levels=c("Consistent","Missing","Inconsistent")))
write_table(d,file.path(fig4_root,"Figure4D_values.csv"))
pD<-ggplot(d,aes(x=method,y=mean_proportion,fill=status))+geom_col(width=.68,colour="white",linewidth=.5,na.rm=TRUE)+
  geom_text(aes(label=ifelse(is.finite(mean_proportion)&mean_proportion>=.065,sprintf("%.2f",mean_proportion),"")),position=position_stack(vjust=.5),colour="white",fontface="bold",size=3.4,na.rm=TRUE)+
  scale_fill_manual(values=c("Consistent"="#1D9E89","Missing"="#929D9D","Inconsistent"="#F0A122"),breaks=c("Consistent","Inconsistent","Missing"))+
  scale_y_continuous(breaks=seq(0,1,.25),expand=c(0,0))+coord_cartesian(ylim=c(0,1))+labs(x=NULL,y="Mean proportion of selected markers",fill=NULL)+
  theme_bw(base_size=13)+theme(axis.text.x=element_text(angle=35,hjust=1),legend.position="bottom",panel.grid.minor=element_blank())
save_panel(pA,"Figure4A",8,5.3);save_panel(pB,"Figure4B",8,5.3);save_panel(pC,"Figure4C",11,6.4);save_panel(pD,"Figure4D",11,6)
###Fig4A-D
save_panel((pA+pB)/(pC+pD)+plot_annotation(tag_levels="A"),"Figure4_ABCD",20,15)
save_panel(ps5a,"FigureS5A_six_ML_common_RF",11,6)
###FigS5B
s5b <- detail |> filter(method=="WeDiCS (90% null)",is.finite(AUC))
write_table(s5b,file.path(fig4_root,"FigureS5B_WeDiCS_sample_size_AUC.csv"))
if(nrow(s5b)>2L&&length(unique(s5b$n_test))>1L&&length(unique(s5b$AUC))>1L) {
  tst <- cor.test(s5b$n_test,s5b$AUC,method="spearman",exact=FALSE)
  write_table(data.frame(rho=unname(tst$estimate),P=tst$p.value,N=nrow(s5b)),file.path(fig4_root,"FigureS5B_Spearman.csv"))
  p <- ggplot(s5b,aes(x=n_test,y=AUC,colour=Body_Site))+geom_point(size=2.5)+theme_classic()+labs(x="Held-out study sample size",y="AUC")
  save_panel(p,"FigureS5B_exploratory",7,4.5)
}
