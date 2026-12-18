passport_html <- function(path,s,row=evidence_matrix(s)[s$index,]){
  r <- record(s)
  set <- s$sets[[s$active]]
  details <- function(d) tags$dl(lapply(names(d),function(k){
    value <- as.character(d[[k]][1])
    tagList(tags$dt(k),tags$dd(if(is.na(value)||!nzchar(value)) "—" else value))
  }))
  d <- source_rows(set)
  if(nrow(d)) d <- d[which(d$record==s$index),]
  page <- tags$html(lang="en",tags$head(tags$meta(charset="utf-8"),tags$title(paste("Passport",r$id)),
    tags$style("body{font:15px/1.5 system-ui;max-width:850px;margin:3% auto;padding:16px;color:#17384d;overflow-wrap:anywhere} h2{color:#08736e;break-after:avoid}dl{display:grid;grid-template-columns:1fr 2fr}dt,dd{margin:0;border-bottom:1px solid #cee0e4;padding:5px 10px}dt{font-weight:bold;background:#ecf7f6}pre{white-space:pre-wrap;word-break:break-all}article{background:#12334b;color:white;padding:1em 2em;border-radius:12px}@media print{body{font-size:11px}article{color:#12334b;background:white;padding:0}}")),
    tags$body(tags$article(tags$p("NUCLEOCONVERT  /  TRANSCRIPT PASSPORT"),tags$h1(r$id),tags$p(r$description),
      tags$p(s$active," · record ",s$index," · ",r$nt," nt · ",timestamp())),
      tags$h2("Properties and linked evidence"),tags$p("A dash indicates a missing value. Terms are imported. Candidate ORFs and modelled structures require independent verification."),
      details(row),if(!is.null(chosen(s))) tagList(tags$h2("Selected ORF"),details(chosen(s))),
      if(!is.null(s$jobs$structure)) tagList(tags$h2("Secondary structure"),details(s$jobs$structure$folding)),
      tags$h2("Processed sequence"),tags$pre(r$sequence),tags$p("SHA-256 · ",hash(r$sequence)),
      if(nrow(d)) tagList(tags$h2("Source rows"),tags$p("Showing up to 25 of ",nrow(d),". See the project archive for full inputs."),
        lapply(seq_len(min(25,nrow(d))),function(i)details(d[i,]))),
      tags$h2("Provenance"),tags$pre(as_json(list(version=VERSION,input=set$info,settings=s$params)))))
  writeLines(c("<!doctype html>",as.character(page)),path,useBytes=TRUE)
}
# Snapshot the trusted analytical sources loaded with this application.
script_sources <- function(){
  src <- c("R/core/input.R",list.files("R/analysis",pattern="\\.R$",full.names=TRUE),
           "R/core/state.R",list.files("R/visualization",pattern="\\.R$",full.names=TRUE))
  setNames(lapply(src,readLines,encoding="UTF-8"),src)
}
# Trusted project code and user data are kept separate. User text never becomes R code.
write_script <- function(path,s,cfg,archive_mode=FALSE){
  src <- if(exists("analysis_sources",inherits=TRUE)) analysis_sources else script_sources()
  con <- file(path,"wt",encoding="UTF-8")
  on.exit(close(con))
  emit <- function(...) writeLines(c(...),con)
  emit("# NucleoConvert | reproducible analysis",paste("#",VERSION),
       "# Run with Rscript reproduce.R after installing the app's R dependencies.",
       "# The input may be confidential. This script does not start Shiny.",
       "# Saved folds are replayed as notation. RNAfold is not invoked.",
       "library(ggplot2)","")
  for(f in names(src)) emit(paste("#",f),src[[f]],"")
  for(n in c("plot_tables","available_plots","result_tables","write_table","all_tables","export_results")){
    emit(paste0(n," <- "),deparse(get(n),width.cutoff=108,control=c("keepInteger","keepNA","niceNames")),"")
  }
  if(archive_mode){
    emit("# Run in the extracted ZIP directory containing the original inputs.",
         'cfg <- jsonlite::read_json("configuration.json",simplifyVector=FALSE)',
         'read_text <- function(path) rawToChar(readBin(path,"raw",n=file.size(path)))',
         'obj <- list(config=cfg,texts=list(),evidence=list())',
         'for(i in seq_along(cfg$inputs)){',
         '  obj$texts[[i]] <- read_text(sprintf("input-%d.txt",i))',
         '  formats <- names(cfg$inputs[[i]]$evidence)',
         '  stopifnot(all(formats %in% FORMATS))',
         '  obj$evidence[[i]] <- setNames(lapply(formats,function(k) read_text(sprintf("evidence-%d-%s.tsv",i,k))),formats)',
         '}')
  } else {
    doc <- as_json(session_data(s,cfg))
    check(nchar(doc,"bytes")<320*1024^2,"Use the project ZIP for large inputs.")
    data <- gsub("[\r\n]","",jsonlite::base64_enc(memCompress(charToRaw(doc),"gzip")))
    i <- seq(1,nchar(data),by=4096)
    emit("# Compressed JSON with inputs, original settings and provenance.",
         'payload <- paste0(c(',paste0('"',substring(data,i,i+4095),'",'),'""),collapse="")',
         'doc <- rawToChar(memDecompress(jsonlite::base64_dec(payload),"gzip"))',
         'obj <- jsonlite::parse_json(doc,simplifyVector=FALSE)','rm(payload,doc)')
  }
  emit('','print(obj$config$analyses)','state <- restore_data(obj)$state',
       'out <- tempfile("NucleoConvert-results-",tmpdir=getwd())','stopifnot(dir.create(out))',
       'export_results(state,function(name) file.path(out,name))',
       'if(!is.null(obj$config$figure)){',
       '  fig <- obj$config$figure',
       '  stopifnot(length(fig$format)==1,fig$format %in% c("png","pdf","svg"))',
       '  fig$layout$items <- unlist(fig$layout$items,use.names=FALSE)',
       '  target <- file.path(out,paste0("publication.",fig$format))',
       '  figure_device(target,fig$format,fig$width,fig$height,fig$dpi,function() do.call(draw_panels,c(list(s=state),fig$layout)))',
       '  writeLines(fig$caption,file.path(out,"caption.txt"))',
       '}',
       'writeLines(as_json(obj$config),file.path(out,"configuration.json"))',
       'writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))',
       'message("Results written to ",out)')
}
