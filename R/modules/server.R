nav_button <- function(key,label,primary=FALSE) tags$button(type="button","data-page"=key,
  class=if(primary)"btn btn-primary" else "linkcard",if(!primary) icon(ICONS[match(key,names(PAGES))]),label)
formatted <- function(x) format(x,big.mark=",",scientific=FALSE,trim=TRUE)
tile <- function(i,title,value,caption) div(class="stat",div(icon(i),title),strong(value),tags$small(caption))
overview <- function(s){
  if(is.null(s$active)) return(div(class="welcome",div(class="kicker","NucleoConvert 2.1"),
    h2("Explore an RNA sequence or an assembly"),
    p("Paste a sequence, open a FASTA file or explore a synthetic transcript panel. Your analysis runs in this local R session."),
    div(class="buttons",nav_button("manage","Add sequences",TRUE),actionButton("example","Load example panel")),
    hr(),hint("DNA and RNA · Single or multiple records · FASTA and gzip")))
  a <- s$sets[[s$active]]$summary
  tagList(div(class="hero",div(div(class="kicker","Active assembly"),h2(s$active),
      span(s$sets[[s$active]]$info$filename," · ",length(s$sets[[s$active]]$evidence)," evidence sources")),
      div(class="buttons",nav_button("atlas","Explore atlas",TRUE),nav_button("manage","Add data"))),
    div(class="stats",tile("layer-group","Transcripts",formatted(a$records),paste(formatted(a$extra_copies),"extra exact copies")),
     tile("ruler-horizontal","Nucleotides",formatted(a$nucleotides),paste("Median",formatted(a$median),"nt")),
     tile("chart-simple","N50",paste(formatted(a$N50),"nt"),paste("L50 ·",formatted(a$L50),"records")),
     tile("percent","GC content",if(is.na(a$GC)) "Undefined" else sprintf("%.2f%%",a$GC),paste(formatted(a$ambiguous),"ambiguous symbols"))),
    two(panel("Transcript lengths",plotOutput("length_plot",height=250),hint("Lengths include ambiguous nucleotides and exclude gaps and invalid characters.")),
        panel("GC distribution",plotOutput("gc_plot",height=250),hint("GC uses canonical bases only. Records without canonical bases have undefined GC."))),
    div(class="split",h3("Explore this dataset"),span(class="pill","Loaded · ",s$active)),
    div(class="links",nav_button("matrix","Evidence matrix"),nav_button("passport","View passport"),
        nav_button("lab","Filter transcripts"),nav_button("workflow","Design workflow")))
}
job_args <- function(input,job){
  coding <- list(code=input$code,starts=input$starts,min_aa=input$minaa,both=input$both,partial=input$partial)
  win <- list(width=input$width,step=input$step)
  motif <- list(motif=input$motif,iupac=input$iupac)
  switch(job,
    convert=list(batch=input$batch,options=list(operation=input$operation,left=input$left,right=input$right,
      first=input$first,last=input$last,tail_min=input$trimA,confirm=input$confirm,frame=as.numeric(input$frame),code=input$code)),
    qc=c(win,list(run=input$run,low=input$low)),
    composition=c(win,motif,list(both=input$reverse_motif,k=input$k)),
    orfs=list(coding=coding),
    codons=list(source=input$region,frame=as.numeric(input$frame),code=input$code),
    features=c(win,motif,list(tail_min=input$tail,rich=input$rich)),
    scan=c(motif,list(coding=coding)),
    filter=list(low=input$minlen,high=input$maxlen,gmin=input$gmin,gmax=input$gmax,amb=input$amb,
                id=input$id,aa=input$aa,cov=input$cov,hit=input$hit),
    compare=c(motif,list(coding=coding,k=input$k,cds=input$cds,cluster=input$cluster)))
}
settings_note <- function(a) {
  v <- unlist(a)
  hint("Last run · ",paste(sub("^coding[.]|^options[.]","",names(v)),v,sep=" = ",collapse="   ·   "))
}
work_server <- function(input,output,session){
  state <- reactiveVal(new_state())
  events <- reactiveVal(list())
  notice <- reactiveVal(NULL)
  log <- function(event,message){
    s <- isolate(state())
    e <- list(time=timestamp(),event=event,dataset=if(is.null(s$active))"" else s$active,
              record=s$index,message=as.character(message))
    events(append(isolate(events()),list(e)))
  }
  execute <- function(label,fun){
    notice(NULL)
    tryCatch(withCallingHandlers(withProgress(message=label,value=.05,{
      fun(function(x) setProgress(value=.05+.94*x))
    }),warning=function(w){log("warning",conditionMessage(w));invokeRestart("muffleWarning")}),
    error=function(e){msg <- conditionMessage(e);log("error",msg);notice(msg)})
  }
  output$notice <- renderUI(if(!is.null(notice())) div(class="notice error",role="alert",notice()))
  output$ready <- reactive(!is.null(state()$active))
  outputOptions(output,"ready",suspendWhenHidden=FALSE)
  output$heading <- renderText(PAGES[[req(input$page)]])
  output$subtitle <- renderUI({
    s <- state()
    if(is.null(s$active)) return(hint("RNA Sequence Intelligence · Local workspace"))
    if(input$page %in% c("home","assembly","compare","export","guide","atlas","matrix","lab","audit","annotations","assemblies","workflow","studio"))
      hint(paste(length(s$sets),if(length(s$sets)==1) "dataset loaded  · " else "datasets loaded  · ",s$sets[[s$active]]$info$filename))
    else hint("Record ",s$index," · ",record(s)$id," · ",record(s)$nt," nt · ",record(s)$alphabet)
  })
  output$empty <- renderUI({
    if(is.null(state()$active) && !input$page %in% c("home","manage","export","guide"))
      div(class="welcome",h2("Start with a sequence"),p("Add raw text, FASTA or an example panel."),nav_button("manage","Open Sequence Manager",TRUE))
  })
  observeEvent(input$nav,{notice(NULL);updateTabsetPanel(session,"page",selected=input$nav)})
  sync <- function(s){
    state(s)
    updateSelectInput(session,"active",choices=names(s$sets),selected=s$active)
    d <- dataset(s)
    keys <- setNames(as.character(d$record),paste0(d$record," · ",substr(d$id,1,100)))
    updateSelectizeInput(session,"record",choices=keys,selected=as.character(s$index),server=TRUE)
  }
  observeEvent(input$active,{
    s <- state()
    if(input$active %in% names(s$sets) && !identical(input$active,s$active)){
      sync(activate(s,input$active));notice(NULL);log("select",input$active)
    }
  })
  observeEvent(input$record,{
    s <- state()
    i <- suppressWarnings(as.integer(input$record))
    if(!is.null(s$active) && is.finite(i) && i!=s$index && i>0 && i<=nrow(dataset(s))){
      state(activate(s,s$active,i));notice(NULL);log("select",record(state())$id)
    }
  })
  load_data <- function(example=0){
    execute("Reading and characterizing sequences",function(progress){
      if(example>0){
        file <- paste0("examples/panel-",example,".fasta")
        set <- input_set(read_input(file),paste("Synthetic panel",LETTERS[example]),basename(file),
                         "Deterministic synthetic examples",checksum=digest::digest(file=file,algo="sha256"))
      } else {
        pasted <- input$source=="paste"
        check(pasted || !is.null(input$file),"Choose a FASTA or text file.")
        filename <- if(pasted) "Paste" else input$file$name
        text <- if(pasted) input$paste else read_input(input$file$datapath)
        checksum <- if(pasted) hash(text) else digest::digest(file=input$file$datapath,algo="sha256")
        set <- input_set(text,if(nzchar(trimws(input$setname))) trimws(input$setname) else filename,
                         filename,input$metadata,input$type,input$clean,checksum)
      }
      progress(.9)
      sync(add_set(state(),set))
      log("import",paste(set$info$filename,set$info$type,paste(unlist(set$info$clean),collapse=" "),sum(set$data$removed),"symbols removed"))
      updateTextInput(session,"setname",value="")
      showNotification(paste("Loaded",nrow(set$data),"records"),type="message",duration=2)
    })
  }
  observeEvent(input$load,load_data())
  observeEvent(input$example,load_data(1),ignoreInit=TRUE)
  observeEvent(input$demo,load_data(1))
  observeEvent(input$demo2,load_data(2))
  output$overview <- renderUI(overview(state()))
  output$length_plot <- renderPlot(print(chart("Length",dataset(req_state()))+labs(title=NULL)),res=100)
  output$gc_plot <- renderPlot({
    d <- dataset(req_state())
    validate(need(any(is.finite(d$GC)),"No canonical nucleotides."))
    print(chart("GC distribution",d)+labs(title=NULL))
  },res=100)
  req_state <- reactive({req(state()$active);state()})
  output$preview <- renderUI({
    s <- req_state()
    r <- record(s)
    panel("Submitted record",p(r$header),
      hint("Before · ",r$original_length," symbols"),tags$pre(substr(r$original,1,500)),
      hint("Processed 5′ to 3′ · ",r$width," symbols"),tags$pre(substr(r$sequence,1,500)),
      hint("First 500 symbols · ",r$spaces," whitespace removed · ",r$removed," deliberate deletions · ",
           r$ambiguous," ambiguous · ",r$gaps," gaps · ",r$invalid," invalid · ",r$alphabet),
      if(r$duplicate_id || r$duplicate_sequence) div(class="notice",if(r$duplicate_id)"Repeated ID. ",if(r$duplicate_sequence)"Repeated sequence."),
      div(class="buttons",downloadButton("individual","Record FASTA"),downloadButton("all","Dataset FASTA"),
          downloadButton("statistics","Statistics CSV"),nav_button("home","Overview",TRUE)))
  })
  output$inventory <- renderUI({
    s <- req_state()
    panel("Input log",lapply(s$sets,function(z){
      a <- z$info
      tags$details(tags$summary(a$name," · ",nrow(z$data)," records"),
        p(a$filename," · ",a$metadata),tags$pre(as_json(a)),
        p(sum(z$data$removed)," deletions · ",sum(z$data$duplicate_id)," records with repeated IDs · ",
          sum(z$data$duplicate_sequence)," records with repeated sequences"))
    }))
  })
  choose <- function(i){
    if(is.null(i) || identical(i,state()$candidate)) return()
    state(select_candidate(state(),i));log("ORF",i)
  }
  jobs <- c("convert","qc","composition","orfs","codons","features","compare","scan","filter")
  for(j in jobs) local({
    key <- j
    observeEvent(input[[key]],execute(paste("Running",key),function(progress){
      s <- do_job(state(),key,job_args(input,key),progress)
      state(s)
      log(key,as_json(s$params[[key]]))
      if(key=="orfs" && !is.null(s$candidate)) updateNumericInput(session,"candidate",value=1)
    }))
  })
  for(j in c("convert","qc","composition","orfs","codons","features","compare","assembly")) local({
    key <- j
    id <- paste0(key,"_view")
    view_server(id,key,state,log,choose)
    if(key!="assembly"){
      box <- if(key=="convert") "converted_box" else paste0(key,"_box")
      output[[box]] <- renderUI({
        s <- state()
        z <- s$jobs[[key]]
        if(is.null(z)) return(NULL)
        tagList(settings_note(s$params[[key]]),
          if(key=="qc"){
            q <- z$QC
            div(class="stats",
              tile("ruler","Length",q$nt,"nucleotides"),
              tile("percent","GC",if(is.na(q$GC)) "Undefined" else sprintf("%.2f%%",q$GC),paste(q$canonical,"canonical bases")),
              tile("wave-square","Entropy",if(is.na(q$entropy)) "Undefined" else sprintf("%.3f",q$entropy),"bits per canonical base"),
              tile("bars","Runs",q$runs,paste(nrow(z$low_entropy),"low-entropy windows")))
          },
          if(key=="convert")panel("Conversion result",tags$pre(substr(z$converted$sequence[1],1,500)),
            hint("Preview of first result · ",nrow(z$converted)," records"),downloadButton("converted","Converted FASTA")),
          if(key=="codons")panel("Coding summary",tags$pre(paste(capture.output(print(z$coding_summary,row.names=FALSE)),collapse="\n"))),
          if(key=="features") hint(nrow(z$features)," candidate features."))
      })
    }
  })
  output$inspect <- renderUI({
    s <- state()
    z <- s$jobs$composition
    if(is.null(z)) return(NULL)
    panel("Motif inspection",hint(nrow(z$motifs)," occurrences · showing up to 400 symbols from the chosen position."),
      num("offset","Start position",if(nrow(z$motifs)) max(1,z$motifs$first[1]-20) else 1,1,record(s)$width),
      uiOutput("highlight"))
  })
  output$highlight <- renderUI({
    s <- req_state()
    r <- record(s)
    b <- req(input$offset)
    validate(need(b>=1 && b<=r$width && b==floor(b),"Start outside this record."))
    h <- s$jobs$composition$motifs
    pos <- b:min(b+399,r$width)
    in_hit <- if(nrow(h)) findInterval(pos,sort(h$first))>findInterval(pos,sort(h$last+1)) else rep(FALSE,length(pos))
    letters <- substring(r$sequence,pos,pos)
    groups <- split(seq_along(pos),cumsum(c(TRUE,diff(in_hit)!=0)))
    tags$pre(lapply(groups,function(i){
      z <- paste0(letters[i],collapse="")
      if(in_hit[i[1]]) tags$mark(z) else z
    }))
  })
  output$peptide <- renderUI({
    s <- state()
    o <- chosen(s)
    if(is.null(o)) return(NULL)
    x <- record(s)$sequence
    panel(paste(nrow(s$jobs$orfs$candidates),if(nrow(s$jobs$orfs$candidates)==1)"candidate" else "candidates"),
      hint("Sorted by peptide length. #1 is a longest candidate. Selected #",s$candidate,
           " · strand ",o$strand," · frame ",o$frame," · ",o$first,"–",o$last," nt · ",o$aa," aa"),
      fields(num("candidate","Candidate number",s$candidate,1,nrow(s$jobs$orfs$candidates)),go("pick","Translate selected")),
      tags$pre(substr(orf_sequence(x,o,TRUE),1,500)),hint("First 500 amino acids. FASTA downloads contain the full selected candidate."),
      downloadButton("orfnt","ORF FASTA"),downloadButton("orfaa","Peptide FASTA"))
  })
  observeEvent(input$pick,execute("Selecting candidate",function(...) choose(input$candidate)))
  output$scan_box <- renderUI({
    s <- state()
    a <- s$jobs$scan$summary
    if(!is.null(a)) tagList(div(class="notice",a$with_ORF," of ",a$scanned," eligible records have ORFs · ",a$excluded,
                              " excluded · ",a$motif_hits," motif hits"),settings_note(s$params$scan))
  })
  output$filter_note <- renderUI({
    s <- state()
    f <- s$jobs$filter$filtered
    if(!is.null(f)) tagList(hint(nrow(f)," records retained"),settings_note(s$params$filter),
                            if(nrow(f))downloadButton("filtered","Filtered FASTA"))
  })
  output$events <- DT::renderDT({req(length(events()));grid_table(do.call(rbind,lapply(events(),as.data.frame)))})
  output$versions <- renderPrint({print(R.version.string);print(versions())})
  studio_server(input,output,session,state,log,execute)
  export_handlers(input,output,session,state,sync,events,execute,log)
}
