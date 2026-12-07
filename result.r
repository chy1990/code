require(tidyverse)


library(DESeq2)
norm.data <- vst(dds)
c <- c[rownames(c) %in% a$names,]
norm.data <- readRDS("datanormal.RDS")




write.csv(norm.data, "result_T.csv",row.names = T)




