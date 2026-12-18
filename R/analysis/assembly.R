nx <- function(lengths,p=.5) {
  check(length(lengths)>0 && sum(lengths)>0 && all(lengths>=0),"No nucleotide lengths to summarize.")
  z <- sort(as.numeric(lengths),decreasing=TRUE)
  i <- which(cumsum(z)>=p*sum(z))[1]
  c(z[i],i)
}
assembly <- function(d) {
  z <- d$nt
  a <- nx(z)
  b <- nx(z,.9)
  q <- quantile(z,c(.25,.5,.75),names=FALSE)
  data.frame(records=nrow(d),nucleotides=sum(z),min=min(z),Q1=q[1],median=q[2],mean=mean(z),
             Q3=q[3],max=max(z),N50=a[1],L50=a[2],N90=b[1],L90=b[2],
             GC=100*ratio(sum(d$G+d$C),sum(d$canonical)),ambiguous=sum(d$ambiguous),
             extra_copies=sum(duplicated(d$sequence)),duplicate_ids=sum(duplicated(d$id)),
             mean_entropy=if(all(is.na(d$entropy))) NA_real_ else mean(d$entropy,na.rm=TRUE))
}
length_bins <- function(d){
  groups <- cut(d$nt,c(0,200,500,1000,2000,Inf),right=FALSE,
                labels=c("<200","200-499","500-999","1000-1999",">=2000"))
  data.frame(range_nt=levels(groups),records=as.integer(table(groups)),pct=100*as.numeric(table(groups))/length(groups))
}
public_stats <- function(d) d[setdiff(names(d),c("original","sequence","header"))]
scan_dataset <- function(d,p,motif,iupac=TRUE,progress=function(...)NULL){
  pattern <- motif_regex(motif,iupac)
  eligible <- d$gaps+d$invalid==0
  n <- nrow(d)
  ans <- matrix(NA_real_,n,3,dimnames=list(NULL,c("orf_count","longest_aa","max_coverage")))
  for(i in which(eligible)){
    if(i%%500==1) progress(i/n)
    x <- d$sequence[i]
    a <- scan_strand(x,p)
    if(p$both) a <- rbind(a,scan_strand(revcomp(x),p))
    ans[i,] <- if(is.null(a)) c(0,0,0) else c(nrow(a),max(a[,"aa"]),100*max(a[,"last"]-a[,"first"]+1)/nchar(x))
  }
  data.frame(record=d$record,eligible,ans,hits=stringi::stri_count_regex(d$sequence,pattern))
}
scan_summary <- function(s){
  data.frame(scanned=sum(s$eligible),excluded=sum(!s$eligible),
             with_ORF=sum(s$orf_count>0,na.rm=TRUE),
             orf_pct=100*ratio(sum(s$orf_count>0,na.rm=TRUE),sum(s$eligible)),
             motif_hits=sum(s$hits),records_with_hit=sum(s$hits>0))
}
filter_set <- function(d,low=0,high=1e9,gmin=0,gmax=100,amb=100,id="",aa=0,cov=0,hit=FALSE){
  check(all(is.finite(c(low,high,gmin,gmax,amb,aa,cov))) && low>=0 && high>=low &&
          gmin>=0 && gmax>=gmin && gmax<=100 && amb>=0 && amb<=100 &&
          aa>=0 && cov>=0 && cov<=100,"Check the bounds of all filters.")
  keep <- d$nt>=low & d$nt<=high & d$ambiguous_pct<=amb
  if(gmin>0 || gmax<100) keep <- keep & d$GC>=gmin & d$GC<=gmax
  if(nzchar(id)) keep <- keep & grepl(id,d$id,fixed=TRUE)
  if(aa>0 || cov>0 || hit) check("hits" %in% names(d),"Run the dataset scan before filtering on ORFs or motifs.")
  if(aa>0) keep <- keep & d$longest_aa>=aa
  if(cov>0) keep <- keep & d$max_coverage>=cov
  if(hit) keep <- keep & d$hits>0
  d[which(keep),,drop=FALSE]
}
compare_sets <- function(sets,p,motif,k,iupac,cds=FALSE,cluster=FALSE,progress=function(...)NULL){
  check(length(sets)>=2,"Add at least two named datasets in Sequence Manager.")
  stack <- function(f) do.call(rbind,lapply(names(sets),function(nm) data.frame(dataset=nm,f(sets[[nm]]))))
  scans <- lapply(seq_along(sets),function(i) {
    progress((i-1)/length(sets))
    scan_dataset(sets[[i]],p,motif,iupac,function(x) progress((i-1+x)/length(sets)))
  })
  names(scans) <- names(sets)
  summaries <- stack(assembly)
  summaries <- cbind(summaries,do.call(rbind,lapply(scans,scan_summary)))
  summaries$hits_per_kb <- 1000*summaries$motif_hits/summaries$nucleotides
  measures <- stack(function(d) d[c("record","id","nt","GC","entropy")])
  measures$longest_aa <- unlist(lapply(scans,"[[","longest_aa"))
  overlap <- do.call(rbind,combn(names(sets),2,function(n){
    a <- unique(sets[[n[1]]]$sequence)
    b <- unique(sets[[n[2]]]$sequence)
    shared <- length(intersect(a,b))
    data.frame(left=n[1],right=n[2],shared,Jaccard=shared/(length(a)+length(b)-shared))
  },simplify=FALSE))
  out <- list(comparison=summaries,distributions=measures,overlap=overlap,
              words=stack(function(d) kmers(d$sequence,k)))
  if(cds) out$cds_codons <- stack(function(d) calculate_codon_usage(d$sequence,1,p$code)$codons)
  if(cluster){
    mat <- matrix(out$words$pct,nrow=length(sets),byrow=TRUE,dimnames=list(names(sets),NULL))
    valid <- apply(mat,2,function(v) all(is.finite(v)) && sd(v)>0)
    check(any(valid),"No variable complete k-mer columns. Disable clustering or change k.")
    tree <- hclust(dist(scale(mat[,valid,drop=FALSE])),method="average")
    out$clusters <- data.frame(step=seq_along(tree$height),node_a=tree$merge[,1],node_b=tree$merge[,2],height=tree$height)
    out$leaf_key <- data.frame(node=-seq_along(sets),dataset=names(sets),order=order(tree$order))
  }
  out
}
