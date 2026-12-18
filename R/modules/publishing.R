publishing_server <- function(input,output,session,current,state,log,execute,download,csv,readout){
  observeEvent(input$fold,execute("Preparing structure",function(progress){
    s <- current()
    x <- record(s)$sequence
    a <- if(input$fold_mode=="predict") fold_local(x,input$temperature) else {
      check(nzchar(trimws(input$fold_label)),"Specify the source of your imported structure.")
      list(dot=gsub("[[:space:]]","",input$dot),method=paste("Imported ·",input$fold_label),input_sha256=hash(x))
    }
    state(do_job(s,"structure",a))
    log("structure",a$method)
  }))
  output$has_structure <- reactive(!is.null(state()$jobs$structure))
  outputOptions(output,"has_structure",suspendWhenHidden=FALSE)
  fold <- reactive(req(current()$jobs$structure))
  output$fold_readout <- renderUI({
    z <- current()$jobs$structure$folding
    if(is.null(z)) return(hint("Provide notation matching the selected sequence or calculate a local prediction when available."))
    tagList(prop("Source",z$method),prop("Base pairs",z$pairs),prop("Paired bases",display_num(z$paired_pct,1,"%")),
            if(is.finite(z$MFE_kcal_mol)) prop("Predicted MFE",paste(z$MFE_kcal_mol,"kcal/mol at",z$temperature_C,"°C")),
            tags$pre(substr(z$dot_bracket,1,180)))
  })
  pos <- reactive({
    i <- input$fold_pos
    validate(need(isTRUE(i>=1 && i<=nrow(fold()$positions) && i==floor(i)),"Position outside this sequence."))
    i
  })
  output$pair_detail <- renderUI({
    d <- fold()$positions
    i <- pos()
    j <- d$partner[i]
    div(class="notice",paste0(d$base[i],i),if(is.na(j)) " · Unpaired" else paste0(" pairs with ",d$base[j],j))
  })
  output$fold_plot <- renderPlot(print(structure_plot(fold(),input$fold_style,pos())),res=112)
  readout("pair_table",function()fold()$pairs)
  csv("pair_csv",function()fold()$pairs)
  download("fold_pdf","structure.pdf",function(path) save_plot(structure_plot(fold(),input$fold_style,pos())+
        labs(title=record(current())$id,subtitle=fold()$folding$method),path,"pdf"))
  download("dbn","structure.dbn",function(path) writeLines(c(paste0(">",record(current())$id),
          record(current())$sequence,fold()$folding$dot_bracket),path))
  observe({
    choices <- names(catalog(current()))
    old <- intersect(isolate(input$panels),choices)
    updateSelectizeInput(session,"panels",choices=choices,
      selected=if(length(old))old else intersect(c("Length","GC distribution","GC vs length","Nx curve"),choices))
  })
  figures <- reactive({
    req(length(input$panels)>0)
    check(all(input$panels %in% names(catalog(current()))),"Select available panels.")
    list(s=current(),items=input$panels,cols=as.numeric(input$columns),heading=input$figure_title,
         size=whole(input$type_size,8,18),theme_name=input$paper_theme)
  })
  output$composite <- renderPlot({
    do.call(draw_panels,figures())
  },height=function()max(325,310*ceiling(length(input$panels)/as.numeric(input$columns))),res=96)
  caption <- reactive({
    items <- figures()$items
    paste0(current()$active," · selected record ",record(current())$id,". ",
      paste(sprintf("(%s) %s",LETTERS[seq_along(items)],items),collapse=". "),".")
  })
  output$caption <- renderUI(hint(caption()))
  download("caption_file","figure-settings.json",function(path){
    writeLines(as_json(list(caption=caption(),layout=figures()[-1],width=input$fig_w,height=input$fig_h,
                   dpi=input$fig_dpi,format=input$fig_format,analyses=current()$params)),path)
  })
  download("figure_script","reproduce-figure.R",function(path){
    cfg <- manifest(current(),input$project,list())
    cfg$figure <- list(layout=figures()[-1],width=input$fig_w,height=input$fig_h,
                       dpi=input$fig_dpi,format=input$fig_format,caption=caption())
    write_script(path,current(),cfg)
  })
  download("publication",function()paste0("NucleoConvert-figure.",input$fig_format),function(path)
    figure_device(path,input$fig_format,input$fig_w,input$fig_h,input$fig_dpi,function()do.call(draw_panels,figures())))
  templates <- list(c("qc","composition","orfs","features","audit"),c("scan","filter","audit"),
                    c("compare","audit"),c("orfs","codons","features","audit"))
  order <- reactiveVal(templates[[1]])
  observeEvent(input$use_recipe,order(templates[[match(input$recipe,c("Explore one transcript","Characterize assembly","Compare assemblies","Coding and features"))]]))
  observeEvent(input$append_step,{
    if(input$step_add %in% order()) return(showNotification("This step is already in the workflow."))
    old <- order()
    order(append(old,input$step_add,after=length(old)-as.integer("audit" %in% old)))
  })
  observeEvent(order(),{
    z <- order()
    updateSelectInput(session,"step_select",choices=setNames(z,workflow_steps[z]),selected=if(length(intersect(input$step_select,z))) input$step_select else head(z,1))
  },ignoreNULL=FALSE)
  move <- function(offset){
    z <- order()
    i <- match(input$step_select,z)
    if(length(i) && !is.na(i) && i+offset>=1 && i+offset<=length(z)){
      z[c(i,i+offset)] <- z[c(i+offset,i)]
      order(z)
    }
  }
  observeEvent(input$drag_step,{
    z <- order()
    src <- match(input$drag_step$source,z)
    dst <- match(input$drag_step$target,z)
    req(!is.na(src),!is.na(dst),src!=dst)
    order(append(z[-src],z[src],after=dst-1))
  })
  observeEvent(input$earlier,move(-1))
  observeEvent(input$later,move(1))
  observeEvent(input$remove_step,order(setdiff(order(),input$step_select)))
  route_plan <- reactive({
    z <- order()
    args <- lapply(z,function(key){
      if(key=="filter") return(lab_inputs(input))
      if(key=="audit") return(list())
      a <- job_args(input,key)
      if(key=="codons") a$source <- "Selected ORF"
      a
    })
    workflow_plan(z,setNames(args,z))
  })
  output$route <- renderUI({
    tagList(div(class="route",lapply(seq_along(order()),function(i){
      key <- order()[i]
      tags$button(type="button",draggable="true",`data-step`=key,class=if(identical(key,input$step_select))"step chosen" else "step",icon("grip-vertical"),span(sprintf("%02d",i)),
          strong(workflow_steps[[key]]),tags$small(if(key %in% c("scan","filter","audit"))"Dataset" else if(key=="compare")"All datasets" else "Record"))
    })),tryCatch({route_plan();NULL},error=function(e) div(class="notice error",conditionMessage(e))))
  })
  output$step_settings <- renderUI({
    k <- req(input$step_select)
    nav_button(switch(k,scan="assembly",filter="lab",k),paste("Open",workflow_steps[[k]]))
  })
  output$plan_preview <- renderText(tryCatch(as_json(route_plan()),error=function(e)conditionMessage(e)))
  run <- function(plan,progress){
    z <- run_plan(current(),plan,progress)
    state(z)
    log("workflow",as_json(z$workflow))
    showNotification("Workflow complete. Open the corresponding pages for the results.")
  }
  observeEvent(input$run_workflow,execute("Running workflow",function(progress) run(route_plan(),progress)))
  observeEvent(input$run_saved,execute("Applying saved workflow",function(progress){
    check(!is.null(input$plan_file),"Choose an exported workflow first.")
    plan <- jsonlite::parse_json(read_input(input$plan_file$datapath,1024^2),simplifyVector=FALSE)
    run(plan,progress)
  }))
  output$workflow_status <- renderUI({
    z <- current()$workflow
    if(!is.null(z)) div(class="notice",strong("Last completed run"),p(z$completed," · ",z$active," · record ",z$record),
        paste(workflow_steps[unlist(z$steps)],collapse=" → "),if(!is.null(z$review))p(z$review,if(z$review==1)" check to review." else " checks to review."))
  })
  download("plan_json","workflow.json",function(path) writeLines(as_json(route_plan()),path))
  download("script_plan","reproduce.R",function(path) write_script(path,current(),manifest(current(),input$project,list())))
}
