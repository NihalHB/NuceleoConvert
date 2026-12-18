fold_binary <- function() unname(Sys.which("RNAfold"))
fold_local <- function(x,temperature=37){
  bin <- fold_binary()
  check(nzchar(bin),"Install ViennaRNA locally and restart R with RNAfold on PATH, or import dot-bracket notation.")
  check(nchar(x)<=1500 && grepl("^[ACGU]+$",x),"Local prediction accepts up to 1,500 canonical RNA bases.")
  check(is.numeric(temperature) && length(temperature)==1 && is.finite(temperature) &&
          temperature>=0 && temperature<=100,"Enter a temperature between 0 and 100 °C.")
  version <- system2(bin,"--version",stdout=TRUE,timeout=10)[1]
  args <- c("--noPS",sprintf("--temp=%.6f",temperature))
  res <- system2(bin,args,input=x,stdout=TRUE,timeout=120)
  check(is.null(attr(res,"status")) && length(res)>=2 && identical(res[1],x),"RNAfold returned no compatible result.")
  fields <- regmatches(res[2],regexec("^([.()]+)\\s+\\(\\s*(-?[0-9.]+)\\s*\\)",res[2],perl=TRUE))[[1]]
  check(length(fields)==3 && is.finite(as.numeric(fields[3])),"Could not read the predicted structure and free energy.")
  list(dot=fields[2],method=version,temperature=temperature,energy=as.numeric(fields[3]),input_sha256=hash(x))
}
parse_pairs <- function(x,dot){
  check(nchar(x)<=5000 && grepl("^[ACGURYSWKMBDHVN]+$",x),"Use a gap-free record of up to 5,000 nt for structure visualization.")
  dot <- gsub("[[:space:]]","",dot)
  check(length(dot)==1 && nchar(dot)==nchar(x) && grepl("^[.()]+$",dot),
        "Provide one dot or parenthesis per processed nucleotide. Pseudoknots are unsupported.")
  symbols <- strsplit(dot,"")[[1]]
  b <- strsplit(x,"")[[1]]
  n <- length(b)
  stack <- integer(n)
  partner <- rep(NA_integer_,n)
  depth <- 0L
  for(i in seq_len(n)){
    if(symbols[i]=="("){
      depth <- depth+1L
      stack[depth] <- i
    } else if(symbols[i]==")"){
      check(depth>0,"Unbalanced closing parenthesis.")
      j <- stack[depth]
      depth <- depth-1L
      partner[i] <- j
      partner[j] <- i
    }
  }
  check(depth==0,"Unclosed base pair.")
  first <- which(symbols=="(")
  last <- partner[first]
  type <- paste0(b[first],b[last])
  if(!length(first)) type <- character()
  kind <- ifelse(type %in% c("AU","UA","GC","CG"),"Canonical",ifelse(type %in% c("GU","UG"),"Wobble","Other"))
  list(pairs=data.frame(first,last,type,kind),positions=data.frame(position=seq_len(n),base=b,symbol=symbols,partner))
}
structure_tables <- function(x,a){
  check(identical(a$input_sha256,hash(x)),"The structure belongs to another processed sequence.")
  z <- parse_pairs(x,a$dot)
  energy <- if(is.null(a$energy)) NA_real_ else a$energy
  temp <- if(is.null(a$temperature)) NA_real_ else a$temperature
  c(list(folding=data.frame(method=a$method,temperature_C=temp,MFE_kcal_mol=energy,
                             pairs=nrow(z$pairs),paired_pct=200*nrow(z$pairs)/nchar(x),
                             dot_bracket=a$dot)),z)
}
