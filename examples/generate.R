set.seed(18)
for(j in 1:2){
  out <- unlist(lapply(1:(if(j==1) 96 else 68),function(i){
    n <- if(i==1) 340 else round(rlnorm(1,6.25+j*.17,.58))
    bases <- sample(c("A","C","G","U"),n,TRUE,prob=c(.35,.15,.18,.32)+c(-1,1,1,-1)*j*.05)
    x <- paste0(bases,collapse="")
    if(i==1) x <- paste0("GGAUGCAGUAGUCC", "AUG",paste(rep(c("AGG","CCU","ACC","UUU","CAG","GGA","UUA","AGU","GUU"),7),collapse=""),"UAA",substr(x,1,78),"AAUAAACCGU",strrep("A",14))
    if(i%%11==0) substr(x,10,15)<-"NNNNNN"
    c(sprintf(">syn_%s%03d Synthetic transcript %d",LETTERS[j],i,i),x)
  }))
  writeLines(out,paste0("examples/panel-",j,".fasta"))
}
