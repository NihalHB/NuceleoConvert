plot_tables <- list(
  qc=c("Entropy"="windows","Homopolymers"="homopolymers","Invalid symbols"="invalid_symbols","Original and processed"="stages"),
  composition=c("Base composition"="bases","GC and AU"="fractions","Dinucleotides"="dinucleotides",
                "K-mers"="words","GC profile"="windows","Entropy"="windows","Positions"="positions","Motif map"="motifs"),
  orfs=c("ORF track"="candidates"),codons=c("Codons"="codons"),
  assembly=c("Length"="transcripts","Density"="transcripts","GC distribution"="transcripts",
             "Ambiguity"="transcripts","GC vs length"="transcripts","Longest ORF"="per_record"),
  compare=c("Compare length"="distributions","Compare GC"="distributions","Compare entropy"="distributions",
            "Compare ORFs"="distributions","Compare words"="words","Compare codons"="cds_codons"))
result_tables <- function(s,key){
  if(key!="assembly") return(s$jobs[[key]])
  d <- dataset(s)
  c(list(assembly=s$sets[[s$active]]$summary,length_categories=length_bins(d),transcripts=public_stats(d)),
    s$jobs$scan,s$jobs$filter)
}
available_plots <- function(tables,key){
  v <- plot_tables[[key]]
  if(!length(v)) return(character())
  names(v)[vapply(names(v),function(n){
    d <- tables[[v[[n]]]]
    !is.null(d) && nrow(d)>0 && switch(n,
      Density=length(unique(d$nt))>1,
      "GC distribution"=,"GC vs length"=,"Compare GC"=,"GC profile"=any(is.finite(d$GC)),
      Entropy=,"Compare entropy"=any(is.finite(d$entropy)),
      "Compare ORFs"=,"Longest ORF"=any(is.finite(d$longest_aa)),TRUE)
  },logical(1))]
}
grid_table <- function(d,selection="none"){
  # Bound long cells before serializing table pages. Downloads retain full strings.
  for(k in names(d)) if(is.character(d[[k]])) d[[k]] <- substr(d[[k]],1,180)
  t <- DT::datatable(d,style="default",rownames=FALSE,escape=TRUE,selection=selection,
          options=list(scrollX=TRUE,pageLength=6,lengthMenu=c(6,15,50,100),autoWidth=TRUE))
  nums <- names(d)[vapply(d,function(x) is.double(x) && any(x!=trunc(x),na.rm=TRUE),logical(1))]
  if(length(nums)) t <- DT::formatRound(t,nums,3)
  t
}
write_table <- function(d,path,sep=",") write.table(d,path,sep=sep,row.names=FALSE,na="NA",qmethod="double",fileEncoding="UTF-8")
view_server <- function(id,key,state,log,choose){
  moduleServer(id,function(input,output,session){
    tables <- reactive({
      s <- state()
      req(s$active)
      result_tables(s,key)
    })
    plots <- reactive(available_plots(tables(),key))
    output$hasresults <- reactive(!is.null(state()$active) && length(tables())>0)
    outputOptions(output,"hasresults",suspendWhenHidden=FALSE)
    output$hasplots <- reactive(length(plots())>0)
    outputOptions(output,"hasplots",suspendWhenHidden=FALSE)
    observe({
      t <- tables()
      if(!length(t)) return()
      choices <- names(t)
      if(key=="assembly" && "filtered" %in% choices) choices <- c("filtered",setdiff(choices,"filtered"))
      selected <- isolate(input$table)
      if(!length(selected) || !selected %in% choices || (key=="assembly" && "filtered" %in% choices)) selected <- choices[1]
      updateSelectInput(session,"table",choices=setNames(choices,gsub("_"," ",choices)),selected=selected)
      p <- plots()
      previous <- isolate(input$plot)
      if(length(p)) updateSelectInput(session,"plot",choices=p,selected=if(length(previous) && previous %in% p) previous else p[1])
    })
    current <- reactive({
      req(input$table %in% names(tables()))
      tables()[[input$table]]
    })
    output$rows <- DT::renderDT({
      validate(need(nrow(current())>0,"No observations for these settings."))
      grid_table(current())
    },server=TRUE)
    output$hidden_note <- renderUI(hint("Preview cells are capped at 180 characters. Tables export all rows at full precision."))
    data <- reactive({
      req(input$plot %in% plots())
      tables()[[plot_tables[[key]][[input$plot]]]]
    })
    figure <- reactive(chart(input$plot,data(),record(state())$width))
    output$image <- renderPlot({req(figure());print(figure())},res=105)
    locate <- function(e){
      if(is.null(e) || !identical(input$plot,"ORF track")) return(NULL)
      z <- data()
      i <- min(100,nrow(z))-round(e$y)+1
      if(i>=1 && i<=nrow(z)) z[i,]
    }
    observeEvent(input$click,{
      z <- locate(input$click)
      if(!is.null(z)) choose(z$candidate)
    })
    output$tooltip <- renderText({
      req(input$plot)
      if(input$plot=="ORF track"){
        z <- locate(input$hover)
        if(is.null(z)) return("Click a lane to translate the candidate. Up to 100 candidates are drawn.")
        return(sprintf("#%d · %s%d · %d–%d nt · %d aa",z$candidate,z$strand,z$frame,z$first,z$last,z$aa))
      }
      if(input$plot %in% c("GC profile","Entropy") && !is.null(input$hover)){
        z <- data()
        i <- which.min(abs(z$first-input$hover$x))
        return(sprintf("Window %d–%d · GC %.2f%% · %.3f bits",z$first[i],z$last[i],z$GC[i],z$entropy[i]))
      }
      "Scatter, motif and window plots show at most 15,000 evenly spaced rows."
    })
    for(ext in c("csv","tsv")) local({
      e <- ext
      output[[e]] <- downloadHandler(function() paste0(key,"-",input$table,".",e),function(path){
        write_table(current(),path,if(e=="csv") "," else "\t")
        log("export",paste(key,input$table,e))
      })
    })
    output$figure <- downloadHandler(function() paste0(key,"-figure.",input$format),function(path){
      save_plot(figure(),path,input$format,input$dpi)
      log("export",paste(key,input$plot,input$format,input$dpi))
    })
    output$data <- downloadHandler(function() paste0(key,"-plot.csv"),function(path){
      write_table(data(),path)
      log("export",paste(key,input$plot,"CSV"))
    })
  })
}
