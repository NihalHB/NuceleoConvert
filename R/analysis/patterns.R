kmers <- function(x,k=2){
  k <- whole(k,1,6)
  z <- Biostrings::DNAStringSet(dna(gsub("[^ACGU]","N",x)))
  m <- Biostrings::oligonucleotideFrequency(z,width=k,simplify.as="collapsed")
  data.frame(word=rna(names(m)),count=as.numeric(m),pct=100*ratio(as.numeric(m),rep(sum(m),length(m))))
}
windows <- function(x,width=30,step=1){
  width <- whole(width)
  step <- whole(step)
  if(nchar(x)<width) return(data.frame())
  first <- seq.int(1,nchar(x)-width+1,step)
  check(length(first)<=250000,"Increase window step to stay within 250,000 windows.")
  last <- first+width-1
  bases <- strsplit(x,"",fixed=TRUE)[[1]]
  m <- vapply(c("A","C","G","U"),function(b) {
    cs <- c(0,cumsum(bases==b))
    cs[last+1]-cs[first]
  },numeric(length(first)))
  m <- matrix(m,ncol=4,dimnames=list(NULL,c("A","C","G","U")))
  n <- rowSums(m)
  p <- m/n
  ent <- -rowSums(ifelse(p>0,p*log2(p),0))
  ent[n==0] <- NA_real_
  data.frame(first,last,canonical=n,GC=100*ratio(m[,2]+m[,3],n),AU=100*ratio(m[,1]+m[,4],n),
             entropy=ent,distinct=rowSums(m>0),m)
}
regions <- function(x,first,last,label,strand="+"){
  if(!length(first)) return(data.frame())
  data.frame(feature=label,strand,first,last,length=last-first+1,
             match=substring(x,first,last),context=substring(x,pmax(1,first-6),last+6))
}
runs <- function(x,pattern,label){
  h <- gregexpr(pattern,x,perl=TRUE)[[1]]
  if(h[1]<0) return(data.frame())
  regions(x,as.integer(h),as.integer(h+attr(h,"match.length")-1L),label)
}
homopolymers <- function(x,min_run=5){
  a <- runs(x,sprintf("([ACGU])\\1{%d,}",whole(min_run,2)-1),"Homopolymer")
  if(nrow(a)) a$base <- substr(a$match,1,1)
  a
}
detect_polyA_tail <- function(x,min_run=8) runs(x,sprintf("A{%d,}$",whole(min_run)),"Terminal A")
motif_regex <- function(motif,iupac=TRUE){
  z <- dna(toupper(trimws(motif)))
  check(grepl("^[ACGTRYSWKMBDHVN]{1,128}$",z),"Use a nucleotide motif of 1–128 IUPAC symbols.")
  if(iupac){
    chars <- strsplit(z,"")[[1]]
    z <- paste0("[",Biostrings::IUPAC_CODE_MAP[chars],"]",collapse="")
  }
  paste0("(?=",rna(z),")")
}
motif_hits <- function(x,motif,iupac=TRUE,both=FALSE){
  pattern <- motif_regex(motif,iupac)
  do.call(rbind,lapply(if(both)c("+","-") else "+",function(s){
    z <- if(s=="+") x else revcomp(x)
    h <- gregexpr(pattern,z,perl=TRUE)[[1]]
    if(h[1]<0) return(data.frame())
    check(length(h)<=100000,"Over 100,000 hits. Choose a more specific motif.")
    a <- as.integer(h)
    b <- a+nchar(trimws(motif))-1
    hit <- if(s=="+") regions(x,a,b,motif) else regions(x,nchar(x)-b+1,nchar(x)-a+1,motif,s)
    hit$oriented <- substring(z,a,b)
    hit
  }))
}
features <- function(x,w,min_a,rich,motif,iupac,orf=NULL,all_orfs=NULL){
  check(is.finite(rich) && rich>=0 && rich<=100,"Choose a percentage from 0 to 100.")
  a <- detect_polyA_tail(x,min_a)
  parts <- list(a)
  if(nrow(w)){
    # Return actual qualifying windows, without inferring intervening bases.
    for(kind in c("GC","AU","A")){
      v <- if(kind=="A") 100*ratio(w$A,w$canonical) else w[[kind]]
      i <- which(v>=rich & w$canonical==w$last-w$first+1)
      if(kind=="A") i <- i[w$first[i]>1 & w$last[i]<nchar(x)]
      check(length(i)*max(w$last-w$first+1)<1e7,"Use a larger step for rich regions.")
      parts[[length(parts)+1]] <- regions(x,w$first[i],w$last[i],paste(kind,"rich"))
    }
  }
  for(m in unique(c("AAUAAA","AUUAAA","AUUUA",motif))){
    hit <- motif_hits(x,m,iupac)
    if(nrow(hit)){
      hit$oriented <- NULL
      parts[[length(parts)+1]] <- hit
    }
  }
  if(!is.null(orf) && nrow(orf)>0 && orf$strand=="+"){
    if(orf$first>1) parts[[length(parts)+1]] <- regions(x,1,orf$first-1,"Candidate 5' UTR")
    if(orf$complete && orf$last<nchar(x)) parts[[length(parts)+1]] <- regions(x,orf$last+1,nchar(x),"Candidate 3' UTR")
    up <- subset(all_orfs,strand=="+" & complete & last<orf$first)
    parts[[length(parts)+1]] <- regions(x,up$first,up$last,"Candidate uORF")
  }
  do.call(rbind,parts)
}
