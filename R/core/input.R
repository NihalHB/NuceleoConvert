VERSION <- "2.0.0-dev"
AMB <- "[RYSWKMBDHVN]"
BAD <- "[^ACGTURYSWKMBDHVN.\\-]"
TYPES <- c("Automatic"="auto", "RNA"="rna", "DNA coding strand"="dna",
           "DNA template 5' to 3'"="template5", "DNA template 3' to 5'"="template3",
           "Generic nucleotide"="generic")
check <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call.=FALSE)
whole <- function(x, lo=1, hi=1e9) {
  check(is.numeric(x) && length(x)==1 && is.finite(x) && x==floor(x) && x>=lo && x<=hi,
        sprintf("Enter an integer between %s and %s.",lo,hi))
  as.integer(x)
}
ratio <- function(x,n) ifelse(n>0,x/n,NA_real_)
rna <- function(x) chartr("T","U",x)
dna <- function(x) chartr("U","T",x)
comp <- function(x) chartr("ACGURYSWKMBDHVN","UGCAYRSWMKVHDBN",rna(x))
revcomp <- function(x) stringi::stri_reverse(comp(x))
hash <- function(x) digest::digest(x,algo="sha256",serialize=FALSE)
read_input <- function(path,limit=300*1024^2) {
  con <- gzfile(path,"rb")
  on.exit(close(con))
  chunks <- list()
  used <- 0
  repeat {
    part <- readBin(con,"raw",n=min(limit-used+1,8*1024^2))
    if(!length(part)) break
    used <- used+length(part)
    check(used<=limit,"Expanded input exceeds its size limit. Split the dataset.")
    chunks[[length(chunks)+1L]] <- part
  }
  check(used>0,"Empty input file.")
  b <- do.call(c,chunks)
  check(!any(b==as.raw(0)),"Binary or damaged input. Supply UTF-8 text.")
  s <- rawToChar(b)
  check(validUTF8(s),"Input must be UTF-8.")
  Encoding(s) <- "UTF-8"
  s
}
parse_sequences <- function(text) {
  check(length(text)==1 && !is.na(text) && nzchar(text),"Supply a sequence or FASTA file.")
  lines <- stringi::stri_split_lines1(sub("^\ufeff","",text))
  lines <- lines[!grepl("^[[:space:]]*$",lines)]
  check(length(lines)>0,"Empty sequence.")
  heads <- startsWith(lines,">")
  if (any(heads)) {
    check(heads[1],"Unexpected text before the first FASTA header.")
    header <- substring(lines[heads],2)
    check(all(nzchar(trimws(header))),"Each FASTA header needs an identifier.")
    check(all(diff(c(which(heads),length(lines)+1))>1),"A FASTA record has no sequence.")
    seqs <- lines[!heads]
    if(length(seqs)!=length(header)){
      # Collapse wrapped records in a single pass over line offsets.
      ends <- cumsum(nchar(seqs))[cumsum(diff(c(which(heads),length(lines)+1))-1)]
      if(all(nchar(seqs)==nchar(seqs,"bytes"))) {
        seqs <- stringi::stri_sub(paste0(seqs,collapse=""),c(1,head(ends,-1)+1),ends)
      } else seqs <- unname(vapply(split(seqs,cumsum(heads)[!heads]),paste0,"",collapse=""))
    }
  } else {
    check(!startsWith(lines[1],"@"),"FASTQ is unsupported. Supply raw nucleotides or FASTA.")
    header <- "sequence_1"
    seqs <- paste0(lines,collapse="")
  }
  id <- sub("\\s.*","",trimws(header))
  data.frame(record=seq_along(id),id,description=trimws(sub("^\\S+","",trimws(header))),
             header,original=seqs,original_length=nchar(seqs),duplicate_id=duplicated(id)|duplicated(id,fromLast=TRUE))
}
prepare <- function(text,type="auto",clean=character()) {
  check(type %in% TYPES && all(clean %in% c("gaps","invalid","ambiguity","N")),"Unknown input settings.")
  d <- parse_sequences(text)
  x <- chartr("abcdefghijklmnopqrstuvwxyz","ABCDEFGHIJKLMNOPQRSTUVWXYZ",gsub("[[:space:]]","",d$original))
  d$spaces <- d$original_length-nchar(x)
  t <- grepl("T",x,fixed=TRUE)
  u <- grepl("U",x,fixed=TRUE)
  d$alphabet <- ifelse(t&u,"mixed",ifelse(t,"DNA",ifelse(u,"RNA","undetermined")))
  check(type!="auto" || !any(t&u),"Mixed T and U in one record. Choose Generic to normalize both to U.")
  check(type!="rna" || !any(t),"T in RNA input. Use Generic or correct the input.")
  check(!type %in% c("dna","template3","template5") || !any(u),"U in DNA input. Check strand settings.")
  d$original_invalid <- stringi::stri_count_regex(x,BAD)
  d$original_gaps <- stringi::stri_count_regex(x,"[-.]")
  d$original_N <- stringi::stri_count_fixed(x,"N")
  d$original_ambiguous <- stringi::stri_count_regex(x,AMB)
  if("gaps" %in% clean) x <- gsub("[-.]","",x)
  if("invalid" %in% clean) x <- gsub(BAD,"",x)
  if("N" %in% clean) x <- gsub("N","",x,fixed=TRUE)
  if("ambiguity" %in% clean) x <- gsub(AMB,"",x)
  check(all(nzchar(x)),"At least one record is empty after cleaning.")
  d$sequence <- switch(type,template5=revcomp(x),template3=comp(x),rna(x))
  check(all(grepl("[ACGURYSWKMBDHVN]",d$sequence)),"A record contains no nucleotide symbols.")
  d$removed <- d$original_length-nchar(x)-d$spaces
  d$duplicate_sequence <- duplicated(d$sequence)|duplicated(d$sequence,fromLast=TRUE)
  cbind(d,statistics(d$sequence))
}
statistics <- function(x){
  count <- function(b) stringi::stri_count_fixed(x,b)
  m <- cbind(A=count("A"),C=count("C"),G=count("G"),U=count("U"))
  n <- rowSums(m)
  w <- nchar(x)
  p <- m/n
  ent <- -rowSums(ifelse(p>0,p*log2(p),0))
  ent[n==0] <- NA_real_
  colnames(p) <- paste0(colnames(m),"_pct")
  gc <- m[,2]+m[,3]
  amb <- stringi::stri_count_regex(x,AMB)
  gaps <- stringi::stri_count_regex(x,"[-.]")
  bad <- w-n-amb-gaps
  data.frame(width=w,nt=n+amb,canonical=n,m,p*100,GC=100*ratio(gc,n),AU=100*ratio(n-gc,n),
             GC_skew=ratio(m[,3]-m[,2],gc),AU_skew=ratio(m[,1]-m[,4],n-gc),entropy=ent,
             ambiguous=amb,ambiguous_pct=amb/w*100,gaps,gap_pct=gaps/w*100,invalid=bad,invalid_pct=bad/w*100)
}
convert <- function(x,operation="RNA",left=0,right=0,first=1,last=1,tail_min=8,confirm=FALSE,frame=1,code="1") {
  out <- switch(operation,RNA=x,DNA=dna(x),Reverse=stringi::stri_reverse(x),Complement=comp(x),
    "DNA complement"=dna(comp(x)),"RNA reverse complement"=revcomp(x),
    "DNA reverse complement"=dna(revcomp(x)),
    Trim=substring(x,whole(left,0)+1,nchar(x)-whole(right,0)),
    Extract={
      check(whole(first)<=whole(last) && all(nchar(x)>=last),"Range must fit every selected record.")
      substring(x,first,last)
    },
    "Trim terminal A"={
      check(confirm,"Confirm terminal A removal before proceeding.")
      sub(sprintf("A{%d,}$",whole(tail_min)),"",x)
    },
    Translate=translate_frame(x,frame,code),stop("Choose a conversion."))
  check(all(nzchar(out)),"Operation would leave an empty record.")
  out
}
write_fasta <- function(headers,x,path){
  check(length(headers)==length(x) && length(x)>0 && all(nzchar(x)),"No complete records to export.")
  check(!any(grepl("[\r\n]",headers)) && !any(grepl("(^>|[\r\n])",x)),"A sequence would create a spurious FASTA header. Clean invalid characters.")
  writeLines(as.vector(rbind(paste0(">",headers),x)),path,useBytes=TRUE)
}
