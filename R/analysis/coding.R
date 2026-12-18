CODES <- c("1 · Standard"="1","2 · Vertebrate mitochondrial"="2",
           "4 · Mold mitochondrial / Mycoplasma"="4","11 · Bacterial / plastid"="11")
genetic <- function(code) {
  check(code %in% CODES,"Unsupported genetic code.")
  Biostrings::getGeneticCode(as.character(code))
}
coding_options <- function(code="1",starts="AUG",min_aa=1,both=FALSE,partial=FALSE) {
  g <- genetic(code)
  s <- unique(rna(strsplit(toupper(trimws(starts)),"[,[:space:]]+")[[1]]))
  stopset <- rna(names(g)[g=="*"])
  check(length(s)>0 && all(grepl("^[ACGU]{3}$",s)) && !any(s %in% stopset),
        "Provide comma-separated sense triplets for the selected code.")
  list(code=code,starts=s,stops=stopset,min_aa=whole(min_aa),both=both,partial=partial)
}
translate_frame <- function(x,frame=1,code="1"){
  frame <- whole(frame,1,3)
  check(all(grepl("^[ACGURYSWKMBDHVN]+$",x)),"Translation requires gap-free IUPAC nucleotides.")
  check(all(nchar(x)>=frame+2),"A sequence has no full codon in this frame.")
  z <- substring(x,frame,frame-1+3*((nchar(x)-frame+1)%/%3))
  as.character(Biostrings::translate(Biostrings::DNAStringSet(dna(z)),genetic.code=genetic(code),
                                     no.init.codon=TRUE,if.fuzzy.codon="X"))
}
# A start is paired only with the next in-frame stop. Ambiguities are barriers.
orf_frame <- function(x,f,p){
  n <- (nchar(x)-f+1L)%/%3L
  if(n<p$min_aa) return(NULL)
  pos <- f+3L*(seq_len(n)-1L)
  trip <- substring(x,pos,pos+2L)
  begins <- which(trip %in% p$starts)
  if(!length(begins)) return(NULL)
  barriers <- which(trip %in% p$stops | grepl("[^ACGU]",trip))
  ends <- c(barriers,n+1L)[findInterval(begins,barriers)+1L]
  complete <- trip[ends] %in% p$stops
  keep <- (complete | (p$partial & ends==n+1L)) & (ends-begins>=p$min_aa)
  if(!any(keep)) return(NULL)
  cbind(first=pos[begins],last=f+3*(ends-1L+complete)-1L,aa=ends-begins,
        complete=as.integer(complete),frame=f)[keep,,drop=FALSE]
}
scan_strand <- function(x,p) do.call(rbind,lapply(1:3,function(f) orf_frame(x,f,p)))
find_orfs <- function(x,p=coding_options()){
  check(!grepl(BAD,x) && !grepl("[-.]",x),"ORF scans require gap-free IUPAC input.")
  n <- nchar(x)
  rows <- lapply(if(p$both)c("+","-") else "+",function(strand){
    z <- scan_strand(if(strand=="+") x else revcomp(x),p)
    if(is.null(z)) return(NULL)
    r <- as.data.frame(z)
    if(strand=="-") r[c("first","last")] <- list(n-r$last+1,n-r$first+1)
    transform(r,strand=strand,complete=as.logical(complete),nt=last-first+1,
              coverage=100*(last-first+1)/n)
  })
  out <- do.call(rbind,rows)
  if(is.null(out)) return(data.frame())
  out <- out[order(-out$aa,-out$complete,out$first),]
  rownames(out) <- NULL
  data.frame(candidate=seq_len(nrow(out)),out,longest=out$aa==max(out$aa),code=p$code)
}
orf_sequence <- function(x,row,peptide=FALSE){
  z <- substring(x,row$first,row$last)
  z[row$strand=="-"] <- revcomp(z[row$strand=="-"])
  if(!peptide) return(z)
  aa <- sub("\\*$","",translate_frame(z,1,row$code[1]))
  # An explicitly selected initiation triplet is interpreted as initiator Met.
  substr(aa,1,1) <- "M"
  aa
}
calculate_codon_usage <- function(x,frame=1,code="1"){
  frame <- whole(frame,1,3)
  check(all(grepl("^[ACGURYSWKMBDHVN]+$",x)),"Codon analysis requires gap-free IUPAC input.")
  z <- substring(x,frame)
  g <- genetic(code)
  m <- Biostrings::trinucleotideFrequency(Biostrings::DNAStringSet(dna(z)),step=3,simplify.as="collapsed")
  aa <- unname(g[names(m)])
  counts <- as.numeric(m)
  totals <- ave(counts,aa,FUN=sum)
  freq <- data.frame(codon=rna(names(m)),aa,count=counts,pct=100*ratio(counts,rep(sum(counts),64)),
                     RSCU=ratio(counts*ave(counts,aa,FUN=length),totals))
  freq$RSCU[aa=="*"] <- NA_real_
  a <- aggregate(count~aa,freq,sum)
  a <- subset(a,aa!="*")
  a$pct <- 100*ratio(a$count,rep(sum(a$count),nrow(a)))
  gc <- sapply(1:3,function(i) 100*ratio(sum(m[substr(names(m),i,i) %in% c("G","C")]),sum(m)))
  list(codons=freq,amino_acids=a,stops=subset(freq,aa=="*"),
       coding_summary=data.frame(code,frame,used=sum(m),excluded=sum(nchar(z)%/%3)-sum(m),
                                 trailing=sum(nchar(z)%%3),GC1=gc[1],GC2=gc[2],GC3=gc[3]))
}
