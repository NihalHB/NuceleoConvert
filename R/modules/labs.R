atlas_server <- function(input,output,session,current,matrix_data,focus,download,csv,fasta){
  frame <- reactive({
    d <- matrix_data()
    if(isTRUE(input$map_limit)){
      validate(need(any(d$retained),"Save a nonempty subset in the filtering lab."))
      d <- d[d$retained,]
    }
    a <- tryCatch(atlas_frame(d,input$map_axes),error=function(e) conditionMessage(e))
    validate(need(is.list(a),if(is.character(a))a else "Select a projection."))
    if(input$map_colour=="annotated") validate(need(has_terms(current()),"Import functional annotations first."))
    validate(need(input$map_colour %in% names(a$points),"Run an assembly scan for ORF values."),
             need(any(!is.na(a$points[[input$map_colour]])),"No defined values for this colour. Choose a different field."))
    a
  })
  nearby <- function(e){
    if(is.null(e)) return(NULL)
    a <- frame()
    z <- sparse(a$points,25000)
    if(!current()$index %in% z$record) z <- rbind(z,a$points[a$points$record==current()$index,])
    nearPoints(z,e,xvar="x",yvar="y",threshold=14,maxpoints=1)
  }
  selected <- reactive({
    z <- frame()$points
    if(is.null(input$map_brush)) return(z[0,])
    brushedPoints(z,input$map_brush,xvar="x",yvar="y")
  })
  output$map <- renderPlot({
    a <- frame()
    atlas_plot(a,input$map_colour,current()$index)
  },res=105)
  output$point_info <- renderText({
    p <- nearby(input$map_hover)
    if(!nrow_or_zero(p)) return("Click a point to inspect it. Drag a rectangle to select records.")
    paste(p$id," · ",p$nt,"nt · GC",display_num(p$GC,2,"%")," · ",display_num(p$entropy,3),"bits")
  })
  observeEvent(input$map_click,{
    d <- nearby(input$map_click)
    if(nrow_or_zero(d)) focus(d$record[1])
  })
  output$atlas_side <- renderUI({
    d <- matrix_data()[current()$index,]
    div(class="inspector",div(class="kicker","Selected transcript"),h3(d$id),hint(d$description),
        prop("Length",paste(formatted(d$nt),"nt")),prop("GC",display_num(d$GC,2,"%")),
        prop("Entropy",display_num(d$entropy,3)),prop("TPM",display_num(d$TPM)),prop("Longest ORF",display_num(d$longest_aa,0," aa")),
        prop("Terms",if(d$annotated)"Linked" else "None linked"),
        if(nzchar(d$annotation)) hint(substr(d$annotation,1,140)),
        nav_button("passport","Open passport",TRUE))
  })
  output$atlas_note <- renderUI({
    a <- frame()
    hint(formatted(nrow(a$points))," eligible · ",nrow(selected())," selected",if(nrow(a$points)>25000 || input$map_axes=="PCA")" · ",
         if(nrow(a$points)>25000) "Up to 25,000 points plus current record displayed. Brush uses all eligible records. ",
         if(input$map_axes=="PCA") "Centered and scaled log length, GC, entropy, ambiguity and both skews. Complete records and nonconstant features only.")
  })
  output$selection_rows <- DT::renderDT({
    d <- selected()
    req(nrow(d)>0)
    grid_table(d[c("record","id","nt","GC","entropy","annotation","TPM")],"single")
  })
  observeEvent(input$selection_rows_rows_selected,focus(selected()$record[input$selection_rows_rows_selected],TRUE))
  csv("map_table",function()frame()$points)
  csv("loadings",function()frame()$loadings)
  fasta("selection_fasta",function()selected()$record)
  download("map_file","atlas.pdf",function(path)
    save_plot(atlas_plot(frame(),input$map_colour,current()$index,selected()$record),path,"pdf"))
}
lab_server <- function(input,output,session,current,state,matrix_data,log,execute,download,csv,readout,fasta){
  params <- debounce(reactive(lab_inputs(input)),300)
  keep <- reactive({
    d <- tryCatch(lab_records(current(),params(),matrix_data()),error=function(e)conditionMessage(e))
    validate(need(is.data.frame(d),if(is.character(d))d else "Choose filter settings."))
    d
  })
  output$retention_summary <- renderUI({
    all <- matrix_data()
    d <- keep()
    pct <- nrow(d)/nrow(all)*100
    div(class="retention",h2(formatted(nrow(d))," of ",formatted(nrow(all))," records"),
        div(class="meter",div(style=paste0("width:",pct,"%"))),
        hint(display_num(pct,1,"%")," of transcripts · ",display_num(100*sum(d$nt)/sum(all$nt),1,"%")," of nucleotides"))
  })
  output$retention <- renderPlot(print(retention_plot(matrix_data(),keep())),res=106)
  output$lab_changes <- renderUI({
    a <- summary_metrics(matrix_data())
    b <- summary_metrics(keep())
    tagList(lapply(c("N50","GC",if(has_terms(current())) "coverage_pct","with_ORF"),function(k)
      prop(switch(k,N50="N50 (nt)",GC="GC (%)",coverage_pct="Terms (%)",with_ORF="Records with ORFs"),paste(display_num(a[[k]]),"→",display_num(b[[k]])))))
  })
  cuts <- reactive({
    a <- params()
    thresholds <- sort(unique(c(0,100,200,500,1000,2000,a$low)))
    req(keep())
    a$low <- 0
    m <- lab_records(current(),a,matrix_data())
    do.call(rbind,lapply(thresholds[thresholds<=a$high],function(v) data.frame(minimum_nt=v,summary_metrics(m[m$nt>=v,]))))
  })
  readout("sensitivity",cuts)
  csv("sensitivity_csv",cuts)
  observeEvent(input$lab_reset,{
    for(k in c("lab_min","lab_max","lab_aa","lab_cov","lab_tpm")) updateNumericInput(session,k,value=if(k=="lab_max")1e9 else 0)
    updateSliderInput(session,"lab_gc",value=c(0,100))
    updateSliderInput(session,"lab_amb",value=100)
    updateSelectInput(session,"lab_annotation",selected="Any")
    updateCheckboxInput(session,"lab_hit",value=FALSE)
    updateCheckboxInput(session,"lab_unique",value=FALSE)
    updateTextInput(session,"lab_id",value="")
  })
  observeEvent(input$commit_lab,execute("Saving subset",function(progress){
    a <- lab_inputs(input)
    s <- do_job(current(),"filter",a)
    state(s)
    log("filter",as_json(a))
  }))
  output$saved_lab <- renderUI({
    d <- current()$jobs$filter$filtered
    if(!is.null(d)) tagList(hint("Saved · ",nrow(d)," records · independent of further preview edits"),
        if(nrow(d)) downloadButton("lab_fasta","Saved FASTA"),
        downloadButton("lab_table","Saved CSV"),nav_button("assemblies","Compare assemblies"))
  })
  fasta("lab_fasta",function() current()$jobs$filter$filtered$record)
  csv("lab_table",function() current()$jobs$filter$filtered)
  comparison <- reactive(assembly_lab(current(),isTRUE(input$include_kept)))
  output$nxchart <- renderPlot(print(nx_plot(comparison()$curves)),res=110)
  readout("lab_metrics",function()comparison()$metrics)
  readout("lab_bins",function()comparison()$bins)
  csv("metrics_csv",function()comparison()$metrics)
  csv("curves_csv",function()comparison()$curves)
  download("nx_pdf","assembly-curves.pdf",function(path) save_plot(nx_plot(comparison()$curves),path,"pdf"))
}
