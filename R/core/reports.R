write_orf <- function(s,path,peptide=FALSE){
  o <- chosen(s)
  check(!is.null(o),"Select a candidate first.")
  r <- record(s)
  write_fasta(sprintf("%s|record%d|ORF%d|%s%d|%d-%d|code%s",r$id,r$record,o$candidate,o$strand,o$frame,
                      o$first,o$last,o$code),orf_sequence(r$sequence,o,peptide),path)
}
all_tables <- function(s){
  out <- list(record=public_stats(record(s)),assembly=result_tables(s,"assembly"))
  out$record <- list(properties=out$record)
  m <- evidence_matrix(s)
  out$matrix <- list(evidence=m)
  out$audit <- list(checks=consistency(s,m))
  out$assemblies <- assembly_lab(s)
  c(out,s$jobs[setdiff(names(s$jobs),c("scan","filter"))])
}
report_table <- function(d){
  if(!nrow(d)) return(tags$p("No observations."))
  v <- head(d,10)
  for(k in names(v)){
    if(is.numeric(v[[k]])) v[[k]] <- round(v[[k]],4)
    if(is.character(v[[k]])) v[[k]] <- substr(v[[k]],1,100)
  }
  if(ncol(v)>9){
    return(tagList(lapply(split(seq_len(ncol(v)),ceiling(seq_len(ncol(v))/8)),function(i)report_table(v[i]))))
  }
  tags$table(tags$thead(tags$tr(lapply(names(v),tags$th))),tags$tbody(lapply(seq_len(nrow(v)),function(i)
    tags$tr(lapply(v,function(z) tags$td(as.character(z[i])))))))
}
report_html <- function(path,s,cfg){
  all <- all_tables(s)
  tmp <- tempfile(fileext=".png")
  on.exit(unlink(tmp))
  parts <- lapply(names(all),function(key){
    tables <- all[[key]]
    plots <- available_plots(tables,key)
    tagList(tags$h2(switch(key,record="Sequence properties",assembly="Transcriptome",PAGES[[key]])),
      if(length(plots)){
        n <- plots[1]
        save_plot(chart(n,tables[[plot_tables[[key]][[n]]]],record(s)$width),tmp,"png",120)
        tags$img(src=paste0("data:image/png;base64,",jsonlite::base64_enc(readBin(tmp,"raw",file.info(tmp)$size))),alt=n)
      },
      lapply(names(tables),function(k)tagList(tags$h3(paste(gsub("_"," ",k),"·",nrow(tables[[k]]),"rows")),report_table(tables[[k]]))))
  })
  doc <- tags$html(lang="en",tags$head(tags$meta(charset="utf-8"),tags$title(cfg$project),
    tags$style("body{font:15px/1.6 system-ui;color:#16334b;max-width:960px;margin:4% auto;padding:0 24px}h2{color:#00746f;border-top:1px solid #a9cecf;padding-top:14px}img{display:block;width:86%;margin:auto}table{width:100%;font-size:12px;border-collapse:collapse;table-layout:fixed;margin:8px 0}td,th{text-align:left;padding:5px;border:1px solid #cde1e1;overflow-wrap:anywhere}th{background:#e9f6f3}pre{font:13px/1.55 monospace;white-space:pre-wrap;overflow-wrap:anywhere}h2,h3{break-after:avoid}tr,img{break-inside:avoid}@media print{body{margin:0}table{font-size:9px}}")),
    tags$body(tags$p("NucleoConvert 2.1 · Nihal Habib · ",cfg$created),tags$h1(cfg$project),
      tags$p("Dataset ",s$active," · Record ",s$index," · ",record(s)$header),
      tags$p(s$sets[[s$active]]$info$metadata),
      tags$p("Tables show up to 10 rows and 100 characters per cell. Full tables are in the ZIP. Results describe processed sequences. All coordinates are 1-based and inclusive."),
      parts,tags$h2("Methods, interpretation and limitations"),tags$pre(paste(readLines("docs/METHODS.md"),collapse="\n")),
      tags$h2("Parameters and provenance"),tags$pre(as_json(cfg))))
  writeLines(c("<!doctype html>",as.character(doc)),path,useBytes=TRUE)
}
archive <- function(path,s,cfg){
  path <- file.path(normalizePath(dirname(path)),basename(path))
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir,recursive=TRUE))
  at <- function(name) file.path(dir,name)
  writeLines(as_json(cfg),at("configuration.json"))
  writeLines(as_json(cfg$events),at("log.json"))
  passport_html(at("passport.html"),s)
  write_script(at("reproduce.R"),s,cfg,TRUE)
  report_html(at("report.html"),s,cfg)
  if(capabilities("cairo")) report_pdf(at("report.pdf"),s,cfg)
  for(i in seq_along(s$sets)){
    z <- s$sets[[i]]
    for(k in names(z$evidence)) writeBin(charToRaw(z$evidence[[k]]$text),at(sprintf("evidence-%d-%s.tsv",i,k)))
    writeBin(charToRaw(z$text),at(paste0("input-",i,".txt")))
    write_fasta(z$data$header,z$data$sequence,at(paste0("processed-",i,".fasta")))
    write_table(public_stats(z$data),at(paste0("statistics-",i,".csv")))
  }
  if(!is.null(chosen(s))){
    write_orf(s,at("selected-orf.fasta"))
    write_orf(s,at("selected-peptide.faa"),TRUE)
  }
  y <- s$jobs$convert$converted
  if(!is.null(y)) write_fasta(y$header,y$sequence,at("converted.fasta"))
  f <- s$jobs$filter$filtered
  if(!is.null(f) && nrow(f)){
    d <- dataset(s)[f$record,]
    write_fasta(d$header,d$sequence,at("filtered.fasta"))
  }
  export_results(s,at)
  zip::zipr(path,list.files(dir),root=dir)
}
export_results <- function(s,at){
  tables <- all_tables(s)
  for(key in names(tables)){
    lst <- tables[[key]]
    for(k in names(lst)) write_table(lst[[k]],at(paste0(key,"-",k,".csv")))
    for(n in available_plots(lst,key)){
      p <- chart(n,lst[[plot_tables[[key]][[n]]]],record(s)$width)
      save_plot(p,at(paste0(key,"-",gsub(" ","-",n),".pdf")),"pdf")
    }
  }
  save_plot(nx_plot(tables$assemblies$curves),at("assembly-Nx.pdf"),"pdf")
  if(!is.null(s$jobs$structure)) save_plot(structure_plot(s$jobs$structure),at("structure.pdf"),"pdf")
}

# Compact, printable companion to the HTML report. Cairo embeds local fonts.
report_pdf <- function(path,s,cfg){
  grDevices::cairo_pdf(path,width=8.27,height=11.69,onefile=TRUE)
  on.exit(grDevices::dev.off())
  pos <- 0
  page <- 0
  ink <- "#153449"
  teal <- "#00746f"
  label <- function(x,y,value,size=10,col=ink,bold=FALSE){
    grid::grid.text(value,x,y,just=c("left","top"),
        gp=grid::gpar(fontsize=size,col=col,fontface=if(bold)"bold" else "plain"))
  }
  fresh <- function(){
    grid::grid.newpage()
    page <<- page+1
    label(.07,.96,"NucleoConvert 2.1    /    RNA Sequence Intelligence",11,teal,TRUE)
    label(.07,.046,paste("Nihal Habib    ·   ",cfg$created,"    ·   ",page),9)
    pos <<- .91
  }
  para <- function(v,size=10,col=ink,bold=FALSE){
    for(part in strsplit(paste(v,collapse=" "), "\n",fixed=TRUE)[[1]]){
      wrapped <- strwrap(part,width=floor(760/size))
      for(line in wrapped){
        # Split uninterrupted headers, hashes and sequences as well.
        start <- seq(1,max(1,nchar(line)),by=floor(760/size))
        for(text in substring(line,start,start+floor(760/size)-1)){
          if(pos<.1) fresh()
          label(.07,pos,text,size,col,bold)
          pos <<- pos-size*.00185
        }
      }
    }
    pos <<- pos-.007
  }
  fresh()
  para(cfg$project,19,ink,TRUE)
  para(paste(s$active," · ",record(s)$id," · record",s$index),12,teal)
  para("Summary tables show up to five rows per result and 50 characters per field. Consult the ZIP for full precision and complete results.")
  sections <- all_tables(s)
  for(key in names(sections)){
    if(pos<.27) fresh()
    para(switch(key,record="Sequence properties",assembly="Transcriptome",PAGES[[key]]),15,teal,TRUE)
    tbl <- sections[[key]]
    plots <- available_plots(tbl,key)
    if(length(plots)){
      if(pos<.44) fresh()
      n <- plots[1]
      p <- chart(n,tbl[[plot_tables[[key]][[n]]]],record(s)$width)
      print(p,newpage=FALSE,vp=grid::viewport(x=.5,y=pos-.16,width=.88,height=.32))
      pos <- pos-.34
    }
    for(n in names(tbl)){
      d <- tbl[[n]]
      para(paste(gsub("_"," ",n)," · ",nrow(d),"rows"),11,ink,TRUE)
      for(i in seq_len(min(5,nrow(d)))){
        vals <- vapply(d,function(v) if(is.numeric(v)) format(v[i],digits=6) else substr(as.character(v[i]),1,50),"")
        para(paste(names(vals),vals,sep=" = ",collapse="    |    "),9)
      }
    }
  }
  fresh()
  para("Methods and limitations",15,teal,TRUE)
  for(line in readLines("docs/METHODS.md",encoding="UTF-8")) if(nzchar(line)) para(line)
  para("Parameters and provenance",15,teal,TRUE)
  para(as.character(as_json(cfg)),9)
}
