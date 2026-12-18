display_num <- function(x,digits=2,unit=""){
  if(!length(x) || !is.finite(x)) return("—")
  paste0(formatted(round(x,digits)),unit)
}
prop <- function(title,value){
  if(!length(value) || is.na(value) || !nzchar(value)) value <- "—"
  div(class="prop",span(title),strong(value))
}
lab_inputs <- function(input) list(low=input$lab_min,high=input$lab_max,gmin=input$lab_gc[1],gmax=input$lab_gc[2],
    amb=input$lab_amb,aa=input$lab_aa,cov=input$lab_cov,id=input$lab_id,hit=input$lab_hit,
    tpm=input$lab_tpm,annotation=input$lab_annotation,unique_only=input$lab_unique)
studio_server <- function(input,output,session,state,log,execute){
  current <- reactive({req(state()$active);state()})
  set <- reactive({s <- current();s$sets[[s$active]]})
  # Cache dataset-level material separately from the selected transcript.
  matrix_data <- reactive(evidence_matrix(current())) |>
    bindCache(current()$active,set()$info$text_sha256,set()$info$type,set()$info$clean,
              set()$info$evidence,current()$params$scan,current()$params$filter,cache="session")
  active_row <- reactive(matrix_data()[current()$index,,drop=FALSE])
  rows <- reactive(source_rows(set()))
  readout <- function(id,expr) output[[id]] <- DT::renderDT({
    d <- expr()
    validate(need(nrow_or_zero(d)>0,"No records here yet."))
    grid_table(d)
  },server=TRUE)
  download <- function(id,filename,fun){
    output[[id]] <- downloadHandler(filename,function(path){
      tryCatch({fun(path);log("export",if(is.function(filename)) filename() else filename)},
        error=function(e){log("error",conditionMessage(e));showNotification(conditionMessage(e),type="error");stop(e)})
    })
  }
  csv <- function(id,fun) download(id,paste0(id,".csv"),function(path) write_table(fun(),path))
  fasta <- function(id,fun) download(id,paste0(id,".fasta"),function(path){
    d <- dataset(current())[fun(),,drop=FALSE]
    write_fasta(d$header,d$sequence,path)
  })
  focus <- function(i,jump=FALSE){
    s <- isolate(current())
    if(!length(i) || !is.finite(i)) return()
    if(i!=s$index){
      state(activate(s,s$active,i))
      if(i>1000L){
        d <- dataset(s)
        keys <- setNames(as.character(d$record),paste0(d$record," · ",substr(d$id,1,100)))
        updateSelectizeInput(session,"record",choices=keys,selected=as.character(i),server=TRUE)
      } else updateSelectizeInput(session,"record",selected=as.character(i))
      log("select",dataset(s)$id[i])
    }
    if(jump) updateTabsetPanel(session,"page",selected="passport")
  }
  output$passport_card <- renderUI({
    s <- current()
    r <- active_row()
    div(class="passport",div(class="hero",div(div(class="kicker",s$active,"  /  Record ",r$record),h2(r$id),
       span(if(nzchar(r$description))r$description else "No FASTA description")),
       div(class="buttons",downloadButton("individual_pass","FASTA"),nav_button("atlas","Open atlas"))),
       div(class="stats",tile("ruler-horizontal","Length",display_num(r$nt,0),"nucleotides"),
           tile("percent","GC content",display_num(r$GC,2,"%"),paste(r$ambiguous,"ambiguous")),
           tile("wave-square","Entropy",display_num(r$entropy,3),"bits per canonical base"),
           tile("chart-column","TPM",display_num(r$TPM,3),if(is.na(r$TPM)) "No linked abundance" else "Imported abundance")))
  })
  fasta("individual_pass",function()current()$index)
  output$record_sources <- renderUI({
    s <- current()
    r <- active_row()
    o <- chosen(s)
    tagList(prop("Description",r$annotation),prop("Domain",r$domain),prop("GO terms",r$GO),prop("Pathway",r$pathway),
      prop("Best target(s)",r$best_target),prop("Imported sources",r$support),
      prop("Scan · longest ORF",display_num(r$longest_aa,0," aa")),
      prop("Selected candidate",if(!is.null(o)) sprintf("#%s · %s%s · %s–%s nt",o$candidate,o$strand,o$frame,o$first,o$last)),
      prop("RNA structure",s$jobs$structure$folding$method),
      prop("Saved subset",if(length(r$retained)) if(r$retained)"Retained" else "Excluded"),
      if(r$duplicate_id || r$invalid>0 || r$gaps>0 || r$tied_targets>1) hint("Review flagged evidence in Consistency checks."),
      hint("A dash means unavailable. Imported descriptions and computational candidates require verification."))
  })
  last_record <- reactiveVal(NULL)
  observeEvent(list(current()$index,current()$active),{
    key <- list(current()$index,current()$active,set()$info$text_sha256,set()$info$type,set()$info$clean)
    if(identical(last_record(),key)) return()
    last_record(key)
    updateNumericInput(session,"viewer_at",value=1,max=record(current())$width)
    updateNumericInput(session,"fold_pos",value=1,max=record(current())$width)
    updateTextAreaInput(session,"dot",value="")
  })
  output$sequence_strip <- renderUI({
    x <- record(current())$sequence
    a <- input$viewer_at
    len <- input$viewer_len
    validate(need(isTRUE(a>=1 && a<=nchar(x) && a==floor(a) && len>=10 && len<=600 && len==floor(len)),"Choose a valid range of 10–600 symbols."))
    b <- min(a+len-1,nchar(x))
    div(class="bases",lapply(seq(a,b,by=24),function(i){
      pos <- i:min(i+23,b)
      div(tags$small(i),lapply(pos,function(j){
        base <- substr(x,j,j)
        span(class=if(base %in% c("A","U","C","G"))paste0("nt-",base) else "nt-X",title=paste(j,base),base)
      }))
    }))
  })
  output$passport_profile <- renderPlot({
    x <- record(current())$sequence
    validate(need(nchar(x)<=1000000,"Use a shorter region for window analysis."))
    w <- windows(x,min(nchar(x),30),max(1,ceiling(nchar(x)/1500)))
    validate(need(any(is.finite(w$GC)),"No canonical bases."))
    print(chart("GC profile",w)+labs(title=NULL,x=paste("Window start ·",min(nchar(x),30),"symbols")))
  },res=105)
  download("passport_file","transcript-passport.html",function(path) passport_html(path,current(),active_row()))
  output$matrix_summary <- renderUI({
    d <- matrix_data()
    div(class="stats",tile("layer-group","Records",formatted(nrow(d)),"active dataset"),
      tile("tags","Functional terms",formatted(sum(d$annotated)),"linked records"),
      tile("chart-column","TPM",formatted(sum(!is.na(d$TPM))),"records with abundance"),
      tile("list-check","Top-hit ties",formatted(sum(d$tied_targets>1)),"multiple targets"))
  })
  group <- reactive({
    d <- matrix_data()
    mode <- input$matrix_scope
    if(mode %in% c("Retained","Excluded")) validate(need("retained" %in% names(d),"Save a subset in the filtering lab first."))
    keep <- switch(mode,Annotated=d$annotated,"No functional terms"=!d$annotated,Retained=d$retained,Excluded=!d$retained,"With top-hit ties"=d$tied_targets>1,rep(TRUE,nrow(d)))
    d[which(keep),]
  })
  output$matrix_table <- DT::renderDT({
    d <- group()
    validate(need(nrow(d)>0,"No records match this group."))
    fields <- switch(input$matrix_mode,"Overview"=c("nt","GC","entropy","annotated","annotation","TPM","longest_aa","retained"),
      "Coding and motifs"=c("nt","eligible","orf_count","longest_aa","max_coverage","hits"),
      "Functional annotation"=c("annotated","annotation","domain","GO","pathway","best_target","best_bitscore","tied_targets","TPM","support"),
      "QC"=c("nt","GC","entropy","ambiguous_pct","invalid","gaps","duplicate_id","duplicate_sequence"),names(d))
    if(input$matrix_mode=="Coding and motifs") validate(need("eligible" %in% names(d),"Run a transcriptome scan first."))
    grid_table(d[intersect(c("record","id",fields),names(d))],"single")
  },server=TRUE)
  observeEvent(input$matrix_table_rows_selected,focus(group()$record[input$matrix_table_rows_selected],TRUE))
  csv("matrix_csv",group)
  fasta("matrix_fasta",function() group()$record)
  output$ev_format_note <- renderUI(hint(switch(input$format_ev,
      custom="Header required. Use id plus one or more of annotation, domain, GO, pathway. Each transcript can have multiple rows.",
      blast="Standard 12-column BLAST tabular output, optionally followed by qlen and slen. All highest bit score targets are retained. Query IDs must be transcript IDs.",
      ipr="Standard InterProScan TSV. Signature, description, InterPro description, GO and pathway fields are read when available.",
      eggnog="Keep the #query header and Description field. GO, KEGG_Pathway and PFAMs are read when available.",
      salmon="Use one Salmon quant.sf with Name, Length and TPM. Use the sample name for provenance. Missing measurements remain missing.")))
  output$linked_sources <- renderUI({
    e <- set()$info$evidence
    if(!length(e)) return(hint("No files linked yet."))
    lapply(e,function(a) prop(a$filename,paste(a$matched,"/",a$rows,"rows matched ·",a$release)))
  })
  output$example_ev <- renderUI({
    if(identical(set()$info$filename,"panel-1.fasta") && identical(set()$info$text_sha256,hash(read_input("examples/panel-1.fasta"))))
      actionButton("demo_terms","Load synthetic annotations")
  })
  attach <- function(demo=FALSE) execute("Linking transcript IDs",function(progress){
    s <- state()
    fmt <- if(demo)"custom" else input$format_ev
    check(!fmt %in% names(s$sets[[s$active]]$evidence) || isTRUE(input$ev_replace),"Confirm replacement of this evidence source.")
    f <- input$evidence_file
    check(demo || !is.null(f),"Choose an evidence file.")
    path <- if(demo) "examples/terms.tsv" else f$datapath
    s <- attach_evidence(s,fmt,read_input(path),if(demo)"terms.tsv" else f$name,
                         if(demo)"Synthetic demonstration only" else input$ev_release,digest::digest(file=path,algo="sha256"))
    state(s)
    log("evidence",as_json(s$sets[[s$active]]$info$evidence[[fmt]]))
    updateCheckboxInput(session,"ev_replace",value=FALSE)
    showNotification("Linked evidence. Review the consistency checks before interpreting it.")
  })
  observeEvent(input$attach,attach())
  observeEvent(input$demo_terms,attach(TRUE))
  output$terms_plot <- renderPlot({
    validate(need(any(names(set()$evidence) %in% c("custom","ipr","eggnog")),"Link a functional annotation table to view coverage."))
    print(coverage_plot(matrix_data()))
  },res=108)
  readout("source_table",rows)
  csv("annotation_csv",rows)
  csv("coverage_csv",function() coverage_bins(matrix_data()))
  checks <- reactive(consistency(current(),matrix_data()))
  output$audit_summary <- renderUI({
    a <- checks()
    div(class="stats",lapply(c("Clear","Review","Unavailable"),function(k)
      tile("circle-check",k,sum(a$status==k),"checks")),tile("tags","Evidence files",length(set()$evidence),"linked to this dataset"))
  })
  readout("audit_rows",checks)
  csv("checks_csv",checks)
  atlas_server(input,output,session,current,matrix_data,focus,download,csv,fasta)
  lab_server(input,output,session,current,state,matrix_data,log,execute,download,csv,readout,fasta)
  publishing_server(input,output,session,current,state,log,execute,download,csv,readout)
}
