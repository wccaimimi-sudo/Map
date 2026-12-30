library(optparse)
library(dplyr)
library(tidyr)
option_list <- list(
  make_option(c("--hmm_res","-m"),type = "character",default = F,
              help = "Please set the hmm result"),
  make_option(c("--dia_res","-d"),type = "character",default = F,
              help = "Please set the diamond result"),
  make_option(c("--sub_res","-s"),type = "character",default = F,
              help = "Please set the sub result"),
  make_option(c("--output","-o"),type = "character",default = F,
              help = "Please set the name of output result"))
opt_parser = OptionParser(
  usage = "usage: Rscript %prog [options] ...",
  option_list = option_list,
  add_help_option = TRUE,
  prog=NULL,
  description = "This Script is to combine the result of run_dbcan.")
opt <- parse_args(opt_parser)
hmm <- opt$hmm_res
dia <- opt$dia_res
sub <- opt$sub_res
out <- opt$output
t1 <- read.table(dia,sep = "\t")%>%
  filter(V2 != "-")
t1 <- t1[!grepl("\\.", t1$V2), ]
t2 <- read.table(hmm,sep = "\t")%>%
  filter(V2 != "-")
t2 <- t2[!grepl("\\.", t2$V2), ]
t3 <- read.table(sub,sep = "\t")%>%
  filter(V2 != "-")
t3 <- t3[!grepl("\\.", t3$V2), ]
t1$V2 <- gsub("_.*","",t1$V2)
t2$V2 <- gsub("\\(.*","",t2$V2)
t2$V2 <- gsub("_.*","",t2$V2)
t3$V2 <- gsub("_.*","",t3$V2)
t1 <- unique(t1)
t2 <- unique(t2)
t3 <- unique(t3)
t <- rbind(t1,t2,t3)
t <- t%>%
  group_by_all()%>%
  count()
t_tmp <- filter(t,n == 3)
t_tmp <- t_tmp[,-3]
colnames(t_tmp)[c(1,2)] <- c("gene_id","CAZy_name")
write.table(t_tmp,out,quote = F,sep = "\t",row.names = F)
