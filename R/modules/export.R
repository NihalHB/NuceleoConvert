export_handlers <- function(input,output,session,state,sync,events,execute,log){
  observeEvent(input$restore,execute("Replaying saved analyses",function(progress){
    check(!is.null(input$restorefile),"Select a saved .json.gz session.")
    z <- restore_session(input$restorefile$datapath,progress)
    sync(z$state)
    events(z$config$events)
    updateTextInput(session,"project",value=z$config$project)
    log("restore",z$config$created)
    showNotification("Session restored. Results show saved settings. Controls are for new runs.",duration=8)
  }))
  files <- c(script="reproduce.R",individual="record.fasta",all="dataset.fasta",statistics="statistics.csv",filtered="filtered.fasta",
             converted="converted.fasta",orfnt="candidate.fasta",orfaa="candidate.faa",report="report.html",pdf="report.pdf",
             archive="analysis.zip",config="configuration.json",session="session.json.gz")
  for(i in names(files)) local({
    key <- i
    output[[key]] <- downloadHandler(files[[key]],function(path){
      s <- state()
      req(s$active)
      d <- dataset(s)
      r <- record(s)
      cfg <- manifest(s,input$project,events())
      tryCatch(withProgress(message=paste("Preparing",files[[key]]),value=.2,{
        switch(key,
          script=write_script(path,s,cfg),
          individual=write_fasta(r$header,r$sequence,path),
          all=write_fasta(d$header,d$sequence,path),
          statistics=write_table(public_stats(d),path),
          filtered={
            z <- s$jobs$filter$filtered$record
            write_fasta(d$header[z],d$sequence[z],path)
          },
          converted={
            v <- s$jobs$convert$converted
            write_fasta(v$header,v$sequence,path)
          },
          orfnt=write_orf(s,path),orfaa=write_orf(s,path,TRUE),
          pdf=report_pdf(path,s,cfg),report=report_html(path,s,cfg),archive=archive(path,s,cfg),
          config=writeLines(as_json(cfg),path,useBytes=TRUE),
          session=save_session(path,s,cfg))
        log("export",files[[key]])
      }),error=function(e){
        log("export error",conditionMessage(e))
        showNotification(conditionMessage(e),type="error",duration=10)
        stop(e)
      })
    })
  })
}
