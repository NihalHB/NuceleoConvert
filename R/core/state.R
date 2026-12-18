timestamp <- function() format(Sys.time(),"%Y-%m-%dT%H:%M:%SZ",tz="UTC")
packages <- c("shiny","bslib","DT","ggplot2","Biostrings","stringi","digest","htmltools","jsonlite","zip","ragg","svglite","testthat","withr")
versions <- function() vapply(packages,function(pkg) tryCatch(as.character(packageVersion(pkg)),error=function(e)"unavailable"),"")
new_state <- function() list(sets=list(),active=NULL,index=1L,jobs=list(),params=list(),candidate=NULL)
dataset <- function(s) s$sets[[s$active]]$data
record <- function(s) dataset(s)[s$index,,drop=FALSE]
input_set <- function(text,name,filename,metadata="",type="auto",clean=character(),checksum=hash(text)){
  check(is.character(name) && length(name)==1 && nzchar(trimws(name)) && nchar(name)<=80,
        "Use a unique name of 1–80 characters.")
  d <- prepare(text,type,clean)
  list(info=list(name=name,filename=filename,metadata=metadata,sha256=checksum,
                 text_sha256=hash(text),type=type,clean=as.list(clean),loaded=timestamp()),
       text=text,data=d,summary=assembly(d))
}
activate <- function(s,name,index=1L){
  check(name %in% names(s$sets),"Choose a loaded dataset.")
  if(!identical(name,s$active)){
    s$jobs <- s$jobs[intersect(names(s$jobs),"compare")]
    s$params <- s$params[intersect(names(s$params),"compare")]
  } else {
    keep <- intersect(names(s$jobs),c("scan","filter","compare"))
    s$jobs <- s$jobs[keep]
    s$params <- s$params[keep]
  }
  s$active <- name
  s$index <- whole(index,1,nrow(dataset(s)))
  s$candidate <- NULL
  s
}
add_set <- function(s,set){
  name <- set$info$name
  check(!name %in% names(s$sets),"That name already exists. Choose a new dataset name.")
  s$sets[[name]] <- set
  s$jobs$compare <- s$params$compare <- NULL
  activate(s,name)
}
annotated <- function(s){
  d <- dataset(s)
  if(!is.null(s$jobs$scan)) d <- cbind(d,s$jobs$scan$per_record[-1])
  d
}
select_candidate <- function(s,i){
  s$candidate <- whole(i,1,nrow(s$jobs$orfs$candidates))
  for(n in c("features","codons")) s$jobs[[n]] <- s$params[[n]] <- NULL
  s
}
chosen <- function(s){
  if(!is.null(s$candidate)) s$jobs$orfs$candidates[s$candidate,,drop=FALSE]
}
do_job <- function(s,job,a,progress=function(...)NULL){
  d <- dataset(s)
  r <- record(s)
  x <- r$sequence
  if(job %in% c("orfs","composition","features","qc"))
    check(nchar(x)<=1000000,"Detailed inspection is limited to one million symbols per record. Extract a smaller region.")
  coding <- function() do.call(coding_options,a$coding)
  result <- switch(job,
    convert={
      target <- if(a$batch) d else r
      y <- do.call(convert,c(list(x=target$sequence),a$options))
      list(converted=data.frame(record=target$record,header=target$header,sequence=y,width=nchar(y)))
    },
    qc={
      hp <- homopolymers(x,a$run)
      w <- windows(x,a$width,a$step)
      check(a$low>=0 && a$low<=2,"Entropy threshold must be within 0–2 bits.")
      bad <- stringi::stri_extract_all_regex(chartr("abcdefghijklmnopqrstuvwxyz","ABCDEFGHIJKLMNOPQRSTUVWXYZ",gsub("[[:space:]]","",r$original)),BAD,omit_no_match=TRUE)[[1]]
      tab <- table(bad)
      list(QC=transform(public_stats(r),runs=nrow(hp)),homopolymers=hp,
           invalid_symbols=data.frame(symbol=names(tab),count=as.integer(tab)),
           low_entropy=if(nrow(w)) subset(w,!is.na(entropy) & entropy<a$low) else data.frame(),
           windows=w,stages=data.frame(stage=c("Original","Processed"),width=c(r$original_length,r$width)))
    },
    composition={
      hits <- motif_hits(x,a$motif,a$iupac,a$both)
      bases <- strsplit(substr(x,1,500),"")[[1]]
      list(bases=kmers(x,1),dinucleotides=kmers(x,2),trinucleotides=kmers(x,3),words=kmers(x,a$k),
           windows=windows(x,a$width,a$step),motifs=hits,
           positions=data.frame(position=seq_along(bases),base=ifelse(bases %in% c("A","U","G","C"),bases,"Other")),
           fractions=data.frame(class=c("GC","AU"),pct=c(r$GC,r$AU)))
    },
    orfs={
      t <- find_orfs(x,coding())
      s$candidate <- if(nrow(t)) 1L else NULL
      for(n in c("codons","features")) s$jobs[[n]] <- s$params[[n]] <- NULL
      list(candidates=t)
    },
    codons={
      if(a$source=="Selected ORF"){
        check(!is.null(chosen(s)),"Find and select an ORF first.")
        z <- orf_sequence(x,chosen(s))
        a$frame <- 1
        a$code <- chosen(s)$code
        a$candidate <- s$candidate
        a$strand <- chosen(s)$strand
        a$transcript_frame <- chosen(s)$frame
      } else {
        z <- if(a$source=="Dataset of CDSs") d$sequence else x
        if(a$source!="Exploratory frame") a$frame <- 1
      }
      calculate_codon_usage(z,a$frame,a$code)
    },
    features={
      a$candidate <- s$candidate
      w <- windows(x,a$width,a$step)
      list(features=features(x,w,a$tail_min,a$rich,a$motif,a$iupac,chosen(s),s$jobs$orfs$candidates))
    },
    scan={
      m <- scan_dataset(d,coding(),a$motif,a$iupac,progress)
      s$jobs$filter <- s$params$filter <- NULL
      list(summary=scan_summary(m),per_record=m)
    },
    structure=structure_tables(x,a),
    filter={
      keep <- lab_records(s,a)
      list(filtered=keep)
    },
    compare=compare_sets(lapply(s$sets,"[[","data"),coding(),a$motif,a$k,a$iupac,a$cds,a$cluster,progress),
    stop("Unknown analysis."))
  s$params[[job]] <- a
  s$jobs[[job]] <- result
  s
}
manifest <- function(s,project,events){
  list(version=VERSION,created=timestamp(),project=project,R=R.version.string,packages=as.list(versions()),
       inputs=unname(lapply(s$sets,"[[","info")),active=s$active,record=s$index,candidate=s$candidate,
       analyses=s$params,workflow=s$workflow,events=events)
}
as_json <- function(z) jsonlite::toJSON(z,auto_unbox=TRUE,pretty=TRUE,null="null",digits=NA,na="null")
save_session <- function(path,s,config){
  con <- gzfile(path,"wt",encoding="UTF-8")
  on.exit(close(con))
  doc <- as_json(session_data(s,config))
  check(nchar(doc,"bytes")<320*1024^2,"Session exceeds the replay size limit. Export the ZIP instead.")
  writeLines(doc,con)
}
session_data <- function(s,config){
  list(config=config,texts=unname(lapply(s$sets,"[[","text")),
       evidence=unname(lapply(s$sets,function(z) lapply(z$evidence,"[[","text"))))
}
restore_session <- function(path,progress=function(...)NULL){
  restore_data(jsonlite::parse_json(read_input(path,limit=320*1024^2),simplifyVector=FALSE),progress)
}
restore_data <- function(obj,progress=function(...)NULL){
  cfg <- obj$config
  check(cfg$version %in% c("2.0.0-dev",VERSION) && length(cfg$inputs)>0,"Incompatible session version or missing inputs.")
  s <- new_state()
  check(length(cfg$inputs)==length(obj$texts),"Session is missing input text.")
  for(i in seq_along(cfg$inputs)){
    a <- cfg$inputs[[i]]
    text <- obj$texts[[i]]
    check(identical(hash(text),a$text_sha256),"Session text checksum mismatch.")
    set <- input_set(text,a$name,a$filename,a$metadata,a$type,unlist(a$clean),a$sha256)
    set$info$loaded <- a$loaded
    s <- add_set(s,set)
    for(fmt in names(a$evidence)){
      meta <- a$evidence[[fmt]]
      content <- obj$evidence[[i]][[fmt]]
      check(is.character(content) && identical(hash(content),meta$text_sha256),"Evidence checksum mismatch.")
      s <- attach_evidence(s,fmt,content,meta$filename,meta$release,meta$sha256)
    }
  }
  s <- activate(s,cfg$active,cfg$record)
  for(job in c("convert","qc","composition","orfs","codons","features","structure","scan","filter","compare")){
    if(is.null(cfg$analyses[[job]])) next
    s <- do_job(s,job,cfg$analyses[[job]],progress)
    if(job=="orfs" && !is.null(cfg$candidate)) s <- select_candidate(s,cfg$candidate)
  }
  check(all(names(cfg$analyses) %in% names(s$jobs)),"Unknown analysis in session.")
  s$jobs <- s$jobs[names(cfg$analyses)]
  s$params <- s$params[names(cfg$analyses)]
  s$workflow <- cfg$workflow
  list(state=s,config=cfg)
}
