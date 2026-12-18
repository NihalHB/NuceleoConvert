atlas_plot <- function(a,colour="GC",current=NULL,selection=NULL){
  z <- sparse(a$points,25000)
  if(!is.null(current) && !current %in% z$record) z <- rbind(z,a$points[a$points$record==current,])
  check(colour %in% names(z),"Choose an available colour field.")
  v <- z[[colour]]
  if(is.logical(v)) v <- ifelse(v,"Yes","No")
  z$shade <- v
  p <- ggplot(z,aes(x,y))+geom_point(aes(colour=shade),alpha=.78,size=if(nrow(z)>2000) 1.3 else 3.3)+
    labs(x=a$labels[1],y=a$labels[2],colour=switch(colour,GC="GC (%)",nt="Length (nt)",
         longest_aa="ORF (aa)",ambiguous_pct="Ambiguity (%)",annotated="Annotated",colour))
  p <- if(is.numeric(v)) p+scale_colour_gradientn(guide=guide_colourbar(theme=theme(legend.key.width=grid::unit(5,"cm"))),colours=c("#41468a","#247fa0","#10a58f","#e2ae39"),na.value="#c1ccd5")
       else p+scale_colour_manual(values=c("No"="#8599ae","Yes"="#008678"),na.value="#c1ccd5")
  if(length(selection)) p <- p+geom_point(data=z[z$record %in% selection,],shape=1,colour="#16354d",size=4)
  if(!is.null(current)) p <- p+geom_point(data=z[z$record==current,],shape=21,stroke=2,colour="#c46012",fill=NA,size=6)
  paper(p)+theme(panel.grid.major.x=element_line(colour="#edf2f6"))
}
nx_plot <- function(curves){
  paper(ggplot(curves,aes(percent,Nx,colour=dataset))+
    geom_vline(xintercept=c(50,90),colour="#b3c4d0",linetype=2)+
    geom_step(linewidth=1.1,direction="vh")+scale_colour_manual(values=rep(pal,length.out=length(unique(curves$dataset))))+
    scale_x_continuous(breaks=c(1,25,50,75,90,100))+labs(x="Cumulative nucleotides (%)",y="Nx (nt)",colour=NULL))
}
retention_plot <- function(m,selected){
  bins <- length_bins(m)
  bins$retained <- length_bins(selected)$records
  bins$range_nt <- factor(bins$range_nt,levels=bins$range_nt)
  paper(ggplot(bins,aes(range_nt))+geom_col(aes(y=records,fill="All"),width=.68)+
    geom_col(aes(y=retained,fill="Retained"),width=.68)+
    scale_fill_manual(values=c(All="#c9dbe5",Retained="#09847b"))+labs(x="Length (nt)",y="Transcripts",fill=NULL))
}
coverage_plot <- function(m){
  d <- coverage_bins(m)
  d$range_nt <- factor(d$range_nt,levels=d$range_nt)
  paper(ggplot(d,aes(range_nt,coverage_pct))+geom_col(fill="#13877e",width=.65,na.rm=TRUE)+
          geom_text(aes(label=paste0(annotated," / ",records)),vjust=-.4,na.rm=TRUE,colour="#173b57",size=3.1)+
          scale_y_continuous(limits=c(0,110),breaks=seq(0,100,25))+labs(x="Length (nt)",y="Annotation coverage (%)"))
}
structure_plot <- function(tab,style="Arc",focus=NULL){
  d <- tab$positions
  n <- nrow(d)
  links <- tab$pairs
  if(style=="Circle"){
    angle <- 2*pi*(d$position-1)/n
    d$x <- sin(angle)
    d$y <- cos(angle)
  } else {
    d$x <- d$position
    d$y <- 0
  }
  p <- ggplot(d,aes(x,y))
  if(nrow(links)){
    links$x1 <- d$x[links$first]
    links$x2 <- d$x[links$last]
    links$y1 <- d$y[links$first]
    links$y2 <- d$y[links$last]
    links$selected <- if(length(focus)) links$first==focus | links$last==focus else FALSE
    if(style=="Circle"){
      p <- p+geom_segment(data=links,aes(x=x1,xend=x2,y=y1,yend=y2,colour=kind,linewidth=selected),alpha=.85)
    } else {
      # A semicircular arc connects each pair. Height is a display coordinate.
      ids <- rep(seq_len(nrow(links)),each=45)
      theta <- rep(seq(0,pi,length.out=45),nrow(links))
      arc <- links[ids,]
      arc$x <- (arc$first+arc$last)/2 - cos(theta)*(arc$last-arc$first)/2
      arc$y <- sin(theta)*(arc$last-arc$first)/2
      p <- p+geom_path(data=arc,aes(x,y,group=first,colour=kind,linewidth=selected),alpha=.85)
    }
    p <- p+scale_colour_manual(values=c(Canonical="#09847b",Wobble="#d58512",Other="#9b557f"))+
      scale_linewidth_manual(values=c("FALSE"=.55,"TRUE"=2.3),guide="none")
  }
  p <- p+geom_path(colour="#7c96aa",linewidth=.6)+geom_point(colour="#193851",size=if(n<100)1.7 else .55)
  if(length(focus)) p <- p+geom_point(data=d[d$position %in% c(focus,d$partner[focus]),],colour="#dc7522",size=3.2)
  if(n<=65){
    p <- if(style=="Circle") p+geom_text(aes(x=x*1.12,y=y*1.12,label=base),size=3) else
      p+geom_text(aes(label=base),vjust=1.8,size=3)
  }
  p <- p+labs(x="Processed position (nt)",y=NULL,colour="Base pair")
  if(style=="Circle") paper(p+coord_equal(xlim=c(-1.2,1.2),ylim=c(-1.2,1.2)))+
    theme(axis.title=element_blank(),axis.text=element_blank(),panel.grid=element_blank())
  else paper(p+scale_y_continuous(expand=expansion(mult=c(.16,.08),add=c(.8,1))))+
    theme(axis.text.y=element_blank(),panel.grid=element_blank())
}
catalog <- function(s){
  out <- list()
  for(key in c("assembly","composition","qc","orfs","codons","compare")){
    tab <- result_tables(s,key)
    for(title in available_plots(tab,key)) out[[title]] <- key
  }
  out[["Nx curve"]] <- "nx"
  if(has_terms(s)) out[["Annotation coverage"]] <- "terms"
  if(!is.null(s$jobs$structure)) out[["Base pairs"]] <- "structure"
  if(!is.null(s$jobs$filter)) out[["Filter retention"]] <- "retention"
  out
}
make_panel <- function(s,title){
  key <- catalog(s)[[title]]
  check(!is.null(key),"A selected panel is no longer available. Select another plot.")
  switch(key,nx=nx_plot(assembly_lab(s)$curves),
    terms=coverage_plot(evidence_matrix(s)),
    structure=structure_plot(s$jobs$structure),
    retention=retention_plot(evidence_matrix(s),s$jobs$filter$filtered),
    chart(title,result_tables(s,key)[[plot_tables[[key]][[title]]]],record(s)$width))
}
draw_panels <- function(s,items,cols=2,heading="",size=11,theme_name="Light"){
  check(length(items)>0 && length(items)<=6,"Choose one to six panels.")
  cols <- min(whole(cols,1,3),length(items))
  rows <- ceiling(length(items)/cols)
  grid::grid.newpage()
  grid::grid.rect(gp=grid::gpar(fill="white",col=NA))
  if(nzchar(heading)) grid::grid.text(heading,.035,.972,just=c("left","top"),
      gp=grid::gpar(fontsize=size+5,col="#14364f",fontface="bold"))
  height <- if(nzchar(heading)) .89 else .98
  for(i in seq_along(items)){
    p <- make_panel(s,items[i])
    if(theme_name=="Classic") p <- p+theme_classic(base_size=size)
    p <- p+labs(title=paste(LETTERS[i],"  ",items[i]))+
      theme(text=element_text(size=size),axis.text=element_text(size=size*.8),
            plot.title=element_text(face="bold",size=size+1,colour="#16384f"),legend.position="bottom")
    vp <- grid::viewport(x=((i-1)%%cols+.5)/cols,y=.01+height*(1-((i-1)%/%cols+.5)/rows),
                         width=.98/cols,height=height/rows)
    print(p,newpage=FALSE,vp=vp)
  }
}
figure_device <- function(path,format,w,h,dpi,draw){
  check(all(is.finite(c(w,h))) && min(w,h)>=3 && max(w,h)<=24,"Figure dimensions must be 3–24 inches.")
  dpi <- whole(dpi,72,600)
  if(format=="png") check(w*h*dpi^2<=6e7,"Keep PNG below 60 megapixels. Reduce DPI or dimensions.")
  switch(format,pdf=if(capabilities("cairo")) grDevices::cairo_pdf(path,w,h) else grDevices::pdf(path,w,h),
      png=if(requireNamespace("ragg",quietly=TRUE)) ragg::agg_png(path,w,h,units="in",res=dpi) else grDevices::png(path,w,h,units="in",res=dpi),
      svg=svglite::svglite(path,w,h),stop("Unsupported export."))
  on.exit(grDevices::dev.off())
  draw()
}
