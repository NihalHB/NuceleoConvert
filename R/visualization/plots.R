pal <- c("#087e86","#4164a7","#d48318","#ae4b77","#22864c","#6755ad")
paper <- function(p) p + theme_minimal(base_size=12) +
  theme(panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
        text=element_text(colour="#193551"),axis.text=element_text(colour="#415974"),
        plot.background=element_rect(fill="white",colour=NA),legend.position="bottom",
        plot.title=element_text(face="bold",size=13),plot.margin=margin(12,18,12,12))
bars <- function(d,x,y,ylab=NULL) {
  paper(ggplot(d,aes(x=.data[[x]],y=.data[[y]],fill=.data[[x]]))+
      geom_col(width=.72,show.legend=FALSE)+scale_fill_manual(values=rep(pal,length.out=nrow(d)))+
      labs(x=NULL,y=ylab))
}
histogram <- function(d,x,label) paper(ggplot(d,aes(x=.data[[x]]))+
      geom_histogram(bins=32,fill=pal[1],colour="white",linewidth=.25,na.rm=TRUE)+labs(x=label,y="Records"))
heat <- function(d,word) {
  z <- d[[word]]
  d$prefix <- substr(z,1,nchar(z)-1)
  d$suffix <- substring(z,nchar(z))
  paper(ggplot(d,aes(suffix,prefix,fill=count))+geom_tile(colour="white")+
          geom_text(aes(label=count),size=3)+scale_fill_gradient(low="#f1f8fb",high="#53bbbd")+
          labs(x="Final nucleotide",y="Prefix",fill="Count"))
}
sparse <- function(d,n=15000) if(nrow(d)>n) d[unique(round(seq(1,nrow(d),length.out=n))),] else d
chart <- function(title,d,n=NULL){
  if(!nrow(d)) return(NULL)
  p <- switch(title,
    "Base composition"=bars(d,"word","pct","Canonical bases (%)"),
    "GC and AU"=bars(d,"class","pct","Canonical bases (%)"),
    "Original and processed"=bars(d,"stage","width","Symbols"),
    "Invalid symbols"=bars(head(d,30),"symbol","count","Original occurrences"),
    "Homopolymers"=paper(ggplot(d,aes(first,length,colour=base))+geom_point(size=3)+
                            scale_colour_manual(values=pal)+labs(x="Start position",y="Run (nt)")),
    "Dinucleotides"=heat(d,"word"),
    "Codons"=heat(d,"codon"),
    "K-mers"=paper(ggplot(head(d[order(-d$count),],20),aes(reorder(word,count),count))+
                     geom_col(fill=pal[1])+coord_flip()+labs(x="Most frequent words",y="Occurrences")),
    "GC profile"=paper(ggplot(sparse(d),aes(first,GC))+geom_line(colour=pal[1],linewidth=.7,na.rm=TRUE)+
                         geom_point(size=.6,colour=pal[1],na.rm=TRUE)+labs(x="Window start",y="GC (%)")),
    "Entropy"=paper(ggplot(sparse(d),aes(first,entropy))+geom_line(colour=pal[2],na.rm=TRUE)+
                     geom_point(size=.6,colour=pal[2],na.rm=TRUE)+labs(x="Window start",y="Entropy (bits)")),
    "Positions"=paper(ggplot(head(d,500),aes(position,1,fill=base))+geom_tile()+
                        scale_fill_manual(values=c(A=pal[1],C=pal[2],G=pal[3],U=pal[4],Other="grey80"))+
                        labs(x="Position (first 500 symbols)",y=NULL)+theme(axis.text.y=element_blank())),
    "Motif map"=paper(ggplot(sparse(d),aes(x=first,xend=last,y=strand,yend=strand))+
                       geom_segment(colour=pal[2],linewidth=4,lineend="round")+coord_cartesian(xlim=c(1,n))+
                       labs(x="Processed coordinate",y="Strand")),
    "ORF track"={
      z <- head(d,100)
      z$lane <- paste0(z$strand,z$frame,"  ·  #",z$candidate)
      paper(ggplot(z,aes(x=first,xend=last,y=factor(lane,levels=rev(lane)),yend=lane,colour=complete))+
              geom_segment(linewidth=4,lineend="round")+scale_colour_manual(values=c("TRUE"=pal[1],"FALSE"=pal[3]))+
              coord_cartesian(xlim=c(1,n))+labs(x="Transcript coordinate (nt)",y="Frame · candidate",colour="Complete"))
    },
    "Length"=histogram(d,"nt","Length (nt)"),
    "Density"={if(nrow(d)<2 || length(unique(d$nt))<2) return(NULL)
      paper(ggplot(d,aes(nt))+geom_density(fill="#c7ede9",colour=pal[1])+labs(x="Length (nt)",y="Density"))},
    "GC distribution"=histogram(d,"GC","GC (%)"),
    "Ambiguity"=histogram(d,"ambiguous_pct","Ambiguous symbols (%)"),
    "GC vs length"=paper(ggplot(sparse(d),aes(nt,GC))+geom_point(colour=pal[2],alpha=.55,na.rm=TRUE)+
                           labs(x="Length (nt)",y="GC (%)")),
    "Longest ORF"=histogram(d,"longest_aa","Longest candidate (aa)"),
    "Compare words"={
      top <- head(names(sort(tapply(d$pct,d$word,mean,na.rm=TRUE),decreasing=TRUE)),12)
      paper(ggplot(subset(d,word %in% top),aes(word,pct,fill=dataset))+geom_col(position="dodge")+
            scale_fill_viridis_d(end=.85)+labs(x="Top words by mean frequency",y="Frequency (%)"))
    },
    "Compare codons"=paper(ggplot(d,aes(codon,dataset,fill=pct))+geom_tile()+
              scale_fill_viridis_c()+labs(x=NULL,y=NULL)+theme(axis.text.x=element_text(angle=90,size=7))),
    {
      key <- switch(title,"Compare length"="nt","Compare GC"="GC","Compare entropy"="entropy","Compare ORFs"="longest_aa")
      if(is.null(key)) return(NULL)
      paper(ggplot(d,aes(dataset,.data[[key]],fill=dataset))+geom_boxplot(show.legend=FALSE,na.rm=TRUE,outlier.alpha=.25)+
              scale_fill_viridis_d(end=.85)+labs(x=NULL,y=switch(key,nt="Length (nt)",GC="GC (%)",entropy="Entropy (bits)",longest_aa="Longest ORF (aa)")))
    })
  p+labs(title=title)
}
save_plot <- function(p,path,fmt,dpi=300){
  check(!is.null(p),"Select a populated figure.")
  dev <- switch(fmt,png=if(requireNamespace("ragg",quietly=TRUE)) ragg::agg_png else "png",
                pdf=if(capabilities("cairo")) grDevices::cairo_pdf else "pdf",svg=svglite::svglite)
  ggsave(path,p,device=dev,width=9,height=5.4,units="in",dpi=whole(as.numeric(dpi),72,600),bg="white")
}
