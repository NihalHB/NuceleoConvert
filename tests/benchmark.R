# Run from the repository root, e.g. Rscript tests/benchmark.R 100000 600 100000
for(f in list.files("R",pattern="\\.R$",full.names=TRUE,recursive=TRUE)) source(f)
args <- as.integer(commandArgs(TRUE))
n <- args[1]
w <- args[2]
set.seed(209)
# Reuse up to 2,000 random templates and attach a deterministic base-4 identifier.
labels <- vapply(seq_len(n),function(i) paste0(c("A","U","C","G")[1+(i%/%4^(0:9))%%4],collapse=""),"")
pool <- replicate(min(n,2000),paste(sample(c("A","U","C","G"),w-10,TRUE),collapse=""))
text <- paste0(">synthetic_",seq_len(n),"\n",labels,rep_len(pool,n),collapse="\n")
print(sessionInfo())
print(system.time(d <- prepare(text)))
print(system.time(a <- assembly(d)))
print(a)
print(object.size(d),units="MiB")
print(system.time(s <- scan_dataset(head(d,if(length(args)>2) args[3] else 1000),coding_options(min_aa=10),"AAUAAA")))
print(scan_summary(s))
