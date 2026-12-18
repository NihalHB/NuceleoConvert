# User-selected cutoffs are intersected. Empty previews have no defined Nx.
lab_records <- function(s,a,m=evidence_matrix(s)){
  keys <- intersect(names(a),setdiff(names(formals(filter_set)),"d"))
  d <- do.call(filter_set,c(list(d=m),a[keys]))
  keep <- rep(TRUE,nrow(d))
  if(!is.null(a$annotation) && a$annotation!="Any"){
    check(has_terms(s),"Import functional terms before using annotation filters.")
    keep <- keep & d$annotated==(a$annotation=="Annotated")
  }
  if(!is.null(a$tpm)) check(is.finite(a$tpm) && a$tpm>=0,"Enter a nonnegative TPM threshold.")
  if(!is.null(a$tpm) && a$tpm>0){
    check(any(is.finite(m$TPM)),"Import a Salmon file before filtering on TPM.")
    keep <- keep & d$TPM>=a$tpm
  }
  if(isTRUE(a$unique_only)) keep <- keep & !duplicated(dataset(s)$sequence[d$record])
  d[which(keep),setdiff(names(d),"retained"),drop=FALSE]
}
summary_metrics <- function(d){
  n <- nrow(d)
  data.frame(records=n,nucleotides=sum(d$nt),N50=if(n) nx(d$nt)[1] else NA_real_,
             GC=100*ratio(sum(d$G+d$C),sum(d$canonical)),
             annotated=sum(d$annotated),coverage_pct=100*ratio(sum(d$annotated),n),
             with_ORF=if("orf_count" %in% names(d)) sum(d$orf_count>0,na.rm=TRUE) else NA_integer_)
}
nx_curve <- function(d,label){
  lens <- sort(as.numeric(d$nt),decreasing=TRUE)
  q <- seq(1,100)
  totals <- cumsum(lens)
  i <- findInterval(q*sum(lens)/100,totals,left.open=TRUE)+1L
  data.frame(dataset=label,percent=q,Nx=lens[i],Lx=i)
}
assembly_lab <- function(s,include=TRUE){
  sets <- s$sets
  data <- lapply(sets,"[[","data")
  if(include && nrow_or_zero(s$jobs$filter$filtered)>0){
    name <- make.unique(c(names(data),paste(s$active,"· retained")))
    data[[tail(name,1)]] <- dataset(s)[s$jobs$filter$filtered$record,,drop=FALSE]
  }
  bind <- function(f) do.call(rbind,Map(function(d,n) f(d,n),data,names(data)))
  list(metrics=bind(function(d,n){
    a <- assembly(d)
    data.frame(dataset=n,a,auN=sum(as.numeric(d$nt)^2)/sum(d$nt),redundancy_pct=100*a$extra_copies/nrow(d),
               canonical_pct=100*sum(d$canonical)/sum(d$nt))
  }),curves=bind(nx_curve),bins=bind(function(d,n)data.frame(dataset=n,length_bins(d))))
}
atlas_frame <- function(m,axes="Length and GC"){
  d <- m
  if(axes=="PCA"){
    z <- data.frame(log_nt=log10(m$nt),GC=m$GC,entropy=m$entropy,ambiguous_pct=m$ambiguous_pct,
                    GC_skew=m$GC_skew,AU_skew=m$AU_skew)
    ok <- complete.cases(z)
    z <- z[ok,,drop=FALSE]
    check(nrow(z)>=3,"PCA needs three records with defined GC, entropy and both skews.")
    variable <- vapply(z,sd,numeric(1))>0
    check(sum(variable)>=2,"PCA requires at least two variable features.")
    fit <- prcomp(z[variable],center=TRUE,scale.=TRUE)
    check(fit$sdev[2]>1e-8,"The PCA input has only one independent dimension.")
    frac <- 100*fit$sdev^2/sum(fit$sdev^2)
    d <- d[ok,]
    d$x <- fit$x[,1]
    d$y <- fit$x[,2]
    labels <- sprintf("PC%d (%.1f%%)",1:2,frac[1:2])
    loadings <- data.frame(feature=rownames(fit$rotation),center=fit$center,scale=fit$scale,fit$rotation)
  } else {
    d$x <- log10(d$nt)
    key <- switch(axes,"Length and entropy"="entropy","Length and TPM"="TPM","Length and ORF"="longest_aa","GC")
    check(key %in% names(d) && any(is.finite(d[[key]])),"No values available. Import expression or run the assembly scan as needed.")
    d$y <- if(key=="TPM") log10(1+d$TPM) else d[[key]]
    d <- d[is.finite(d$y),]
    labels <- c("log10 length (nt)",switch(key,GC="GC (%)",entropy="Entropy (bits)",TPM="log10 (1 + TPM)",longest_aa="Longest ORF (aa)"))
    loadings <- NULL
  }
  list(points=d,labels=labels,loadings=loadings)
}
workflow_steps <- c(qc="Sequence QC",composition="Composition",orfs="ORF discovery",codons="ORF codons",
                    features="RNA features",scan="Assembly scan",filter="Filtering",compare="Compare datasets",audit="Consistency check")
workflow_plan <- function(order,args){
  check(is.character(order) && is.list(args) && length(order)>0 && !anyDuplicated(order) && all(order %in% names(workflow_steps)),"Use each available step at most once.")
  before <- function(x,y) if(y %in% order)
    check(x %in% order && match(x,order)<match(y,order),paste(workflow_steps[x],"must precede",workflow_steps[y]))
  before("orfs","codons")
  if("features" %in% order && "orfs" %in% order) before("orfs","features")
  if("filter" %in% order && ("scan" %in% order || isTRUE(args$filter$hit) ||
      isTRUE(args$filter$aa>0) || isTRUE(args$filter$cov>0))) before("scan","filter")
  if("audit" %in% order) check(tail(order,1)=="audit","Place the consistency check last.")
  list(steps=as.list(order),options=args[order])
}
run_plan <- function(s,plan,progress=function(...)NULL){
  steps <- unlist(plan$steps,use.names=FALSE)
  plan <- workflow_plan(steps,plan$options)
  for(i in seq_along(steps)){
    key <- steps[i]
    progress((i-1)/length(steps))
    if(key=="audit") {
      plan$review <- sum(consistency(s)$status=="Review")
    } else {
      a <- plan$options[[key]]
      check(is.list(a),paste("Missing settings for",key))
      s <- tryCatch(do_job(s,key,a,function(x) progress((i-1+x)/length(steps))),
        error=function(e) stop(paste(workflow_steps[key],"failed.",conditionMessage(e)),call.=FALSE))
    }
  }
  plan$active <- s$active
  plan$record <- s$index
  plan$completed <- timestamp()
  s$workflow <- plan
  s
}
