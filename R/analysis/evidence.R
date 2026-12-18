# Evidence is keyed to one assembly at a time. Never expand the transcript table.
FORMATS <- c("Annotation TSV"="custom","DIAMOND / BLAST · 12 or 14 fields"="blast",
             "InterProScan TSV"="ipr","eggNOG-mapper .annotations"="eggnog",
             "Salmon quant.sf"="salmon")
has_terms <- function(s) any(names(s$sets[[s$active]]$evidence) %in% c("custom","ipr","eggnog"))
nonempty <- function(v) !is.na(v) & nzchar(v) & !v %in% c("-",".")
numeric_field <- function(z,label,minimum=0,maximum=Inf){
  v <- suppressWarnings(as.numeric(z))
  check(all(is.finite(v) & v>=minimum & v<=maximum),paste("Check numeric values in",label))
  v
}
read_evidence <- function(text,format){
  check(format %in% FORMATS,"Unknown evidence format.")
  lines <- stringi::stri_split_lines1(sub("^\ufeff","",text))
  lines <- lines[nzchar(lines)]
  if(format=="eggnog") lines <- sub("^#query\t","query\t",lines)
  lines <- lines[!startsWith(lines,"#")]
  check(length(lines)>0,"No data rows in this table.")
  n <- stringi::stri_count_fixed(lines,"\t")+1
  check(length(unique(n))==1 && n[1]>=2,"Supply a rectangular, tab-separated file. Check the column count.")
  t <- read.delim(text=lines,header=!format %in% c("blast","ipr"),quote="",comment.char="",
                  colClasses="character",na.strings=character(),check.names=FALSE,strip.white=TRUE)
  check(nrow(t)>0 && !anyDuplicated(names(t)),"Empty table or duplicate column names.")
  need_fields <- function(x) check(all(x %in% names(t)),paste("Required columns",paste(x,collapse=", ")))
  f <- function(name) if(name %in% names(t)) t[[name]] else rep("",nrow(t))
  z <- data.frame(id=t[[1]],annotation="",domain="",GO="",pathway="",target="",identity=NA_real_,
                  bitscore=NA_real_,evalue=NA_real_,qlen=NA_real_,TPM=NA_real_)
  if(format=="custom"){
    need_fields("id")
    check(any(c("annotation","domain","GO","pathway") %in% names(t)),"Add annotation, domain, GO or pathway columns.")
    z$id <- t$id
    for(k in c("annotation","domain","GO","pathway")) z[[k]] <- f(k)
  } else if(format=="blast"){
    check(ncol(t) %in% c(12,14),"Use standard 12 fields, optionally followed by qlen and slen.")
    z$target <- t[[2]]
    check(all(nonempty(z$target)),"Missing target identifier.")
    z$identity <- numeric_field(t[[3]],"pident",0,100)
    z$evalue <- numeric_field(t[[11]],"evalue")
    z$bitscore <- numeric_field(t[[12]],"bitscore")
    if(ncol(t)==14) z$qlen <- numeric_field(t[[13]],"qlen",1)
  } else if(format=="ipr"){
    check(ncol(t)>=11,"Expected at least 11 InterProScan fields.")
    z$domain <- t[[5]]
    z$annotation <- if(ncol(t)>=13) ifelse(nonempty(t[[13]]),t[[13]],t[[6]]) else t[[6]]
    if(ncol(t)>=14) z$GO <- t[[14]]
    if(ncol(t)>=15) z$pathway <- t[[15]]
  } else if(format=="eggnog"){
    need_fields(c("query","Description"))
    z$id <- t$query
    z$annotation <- t$Description
    z$GO <- f("GOs")
    z$pathway <- f("KEGG_Pathway")
    z$domain <- f("PFAMs")
  } else {
    need_fields(c("Name","Length","TPM"))
    z$id <- t$Name
    z$TPM <- numeric_field(t$TPM,"TPM")
    z$qlen <- numeric_field(t$Length,"Length",1)
    check(!anyDuplicated(z$id),"Duplicate Salmon IDs. Supply one row per transcript.")
  }
  check(all(nonempty(z$id)),"Missing transcript identifier.")
  for(k in c("annotation","domain","GO","pathway","target")) z[[k]][!nonempty(z[[k]])] <- ""
  z
}
attach_evidence <- function(s,format,text,filename,release="",checksum=hash(text)){
  set <- s$sets[[s$active]]
  tab <- read_evidence(text,format)
  idx <- match(tab$id,set$data$id)
  repeated <- !is.na(idx) & set$data$duplicate_id[idx]
  tab$join <- ifelse(is.na(idx),"Unmatched",ifelse(repeated,"Repeated FASTA ID","Matched"))
  idx[repeated] <- NA_integer_
  tab$record <- idx
  tab$source <- format
  tab$length_mismatch <- !is.na(idx) & is.finite(tab$qlen) & tab$qlen!=set$data$nt[idx]
  check(any(!is.na(idx)),"No unique identifiers match. Use transcript IDs exactly as supplied in FASTA. Map protein identifiers first.")
  set$evidence[[format]] <- list(text=text,rows=tab)
  set$info$evidence[[format]] <- list(format=format,filename=filename,release=release,
    sha256=checksum,text_sha256=hash(text),rows=nrow(tab),matched=sum(!is.na(idx)))
  s$sets[[s$active]] <- set
  s$jobs$filter <- s$params$filter <- NULL
  s
}
source_rows <- function(set){
  parts <- lapply(set$evidence,"[[","rows")
  if(!length(parts)) return(data.frame())
  do.call(rbind,unname(parts))
}
join_text <- function(v) paste(unique(v[nonempty(v)]),collapse=" | ")
summarize_evidence <- function(set){
  d <- set$data
  m <- data.frame(record=d$record,annotation="",domain="",GO="",pathway="",best_target="",
                  best_bitscore=NA_real_,tied_targets=0L,TPM=NA_real_,support="",n_labels=0L)
  raw <- source_rows(set)
  if(nrow(raw)){
    a <- raw[!is.na(raw$record),]
    q <- a$source=="salmon"
    m$TPM[a$record[q]] <- a$TPM[q]
    for(k in c("annotation","domain","GO","pathway","source")){
      idx <- nonempty(a[[k]])
      if(!any(idx)) next
      parts <- split(a[[k]][idx],a$record[idx])
      ix <- as.integer(names(parts))
      m[[if(k=="source") "support" else k]][ix] <- vapply(parts,join_text,"")
      if(k=="annotation") m$n_labels[ix] <- vapply(parts,function(v) length(unique(v)),integer(1))
    }
    b <- a[a$source=="blast",]
    if(nrow(b)){
      top <- b[b$bitscore==ave(b$bitscore,b$record,FUN=max),]
      m$best_bitscore[top$record] <- top$bitscore
      ids <- lapply(split(top$target,top$record),unique)
      ix <- as.integer(names(ids))
      m$tied_targets[ix] <- lengths(ids)
      m$best_target[ix] <- vapply(ids,join_text,"")
    }
  }
  m$annotated <- nonempty(m$annotation)|nonempty(m$domain)|nonempty(m$GO)|nonempty(m$pathway)
  m
}
evidence_matrix <- function(s){
  d <- annotated(s)
  m <- summarize_evidence(s$sets[[s$active]])
  d <- cbind(public_stats(d),m[-1])
  if(!is.null(s$jobs$filter)) d$retained <- d$record %in% s$jobs$filter$filtered$record
  primary <- intersect(c("record","id","nt","GC","entropy","annotated","annotation","domain","TPM",
                         "longest_aa","max_coverage","hits","best_target","GO","pathway","retained","support"),names(d))
  d[c(primary,setdiff(names(d),primary))]
}
coverage_bins <- function(d){
  z <- length_bins(d)
  b <- cut(d$nt,c(0,200,500,1000,2000,Inf),right=FALSE,labels=FALSE)
  z$annotated <- tabulate(b[d$annotated],5)
  z$coverage_pct <- 100*ratio(z$annotated,z$records)
  z
}
consistency <- function(s,m=evidence_matrix(s)){
  d <- dataset(s)
  z <- source_rows(s$sets[[s$active]])
  rows <- list()
  add <- function(label,flag,detail,ids=d$id,scope="FASTA",available=TRUE){
    ii <- if(available) which(flag) else integer()
    rows[[length(rows)+1]] <<- data.frame(scope,check=label,
      status=if(!available) "Unavailable" else if(length(ii)) "Review" else "Clear",
      count=if(available) length(ii) else NA_integer_,examples=paste(head(unique(ids[ii]),4),collapse=", "),detail)
  }
  add("Repeated identifiers",d$duplicate_id,"Ambiguous joins are withheld.")
  add("Repeated sequences",d$duplicate_sequence,"All copies are counted. Review before removing records.")
  add("Retained invalid symbols",d$invalid>0,"See the original record before cleaning.")
  add("Gaps",d$gaps>0,"Gapped records are excluded from ORF scans.")
  add("No canonical denominator",d$canonical==0,"GC and entropy are undefined.")
  add("Count reconciliation",d$nt+d$gaps+d$invalid!=d$width,"Width must equal nucleotide, gap and invalid counts combined.")
  add("Unmatched IDs",z$join=="Unmatched","Evidence rows lacking a FASTA ID.",z$id,"Import",nrow(z)>0)
  add("Ambiguous mappings",z$join=="Repeated FASTA ID","Multiple records share a key.",z$id,"Import",nrow(z)>0)
  add("Length disagreements",z$length_mismatch,"Check references and preprocessing before interpreting TPM or hits.",z$id,"Import",any(is.finite(z$qlen)))
  add("Multiple descriptions",m$n_labels>1,"Different labels may describe complementary functions.",scope="Import",available=any(z$source %in% c("custom","ipr","eggnog")))
  add("Tied top targets",m$tied_targets>1,"Multiple targets share the highest bit score.",scope="Import",available=any(z$source=="blast"))
  add("Missing TPM",is.na(m$TPM),"An absent measurement is distinct from zero.",scope="Import",available=any(z$source=="salmon"))
  sources <- s$sets[[s$active]]$info$evidence
  add("Unspecified provenance",vapply(sources,function(a)!nzchar(trimws(a$release)),logical(1)),
      "Record the reference release or sample name.",names(sources),"Import",length(sources)>0)
  o <- s$jobs$orfs$candidates
  add("ORF span and translation",if(nrow_or_zero(o)) o$first<1 | o$last>record(s)$width |
       (o$last-o$first+1)!=o$nt | o$nt!=3*(o$aa+o$complete) else logical(),
      "Check candidate coordinates and stop handling.",as.character(o$candidate),"Record",!is.null(o))
  a <- s$jobs$scan$per_record
  add("Assembly scan coverage",a$max_coverage>100 | a$max_coverage<0,"Coverage must fall within 0–100%.",scope="Scan",available=!is.null(a))
  do.call(rbind,rows)
}
nrow_or_zero <- function(z) if(is.null(z)) 0L else nrow(z)
