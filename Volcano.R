
require(ggplot2,quietly = T)

library(ggrepel)

aa <-read.csv("all_A.annotation.csv")


# 1. 修改：将 pvalue < 0.01 改为 padj < 0.01
res_FD1_p005<-aa%>% as_tibble() %>% 
  dplyr::mutate(regulate=ifelse(abs(log2FoldChange)>0.35 & padj <0.01, ifelse(log2FoldChange>0,"up","down"), "no"))

res_FD1_p005 %>% unite(peak, seqnames, start,end ) -> res_FD1_p005

regions <- read.csv("marker.annotation.csv")
regions %>% unite(peak, seqnames, start,end ) -> regions

position <- match(regions$peak, res_FD1_p005$peak)

res_FD1_p005$NAME <-NA
res_FD1_p005<- as.data.frame(res_FD1_p005)

res_FD1_p005[position,c("NAME")] <- as.character(res_FD1_p005[position,c("SYMBOL")])

# 统计数量
up_gene_numbers <- dim(res_FD1_p005%>% dplyr::filter(regulate =="up"))[1]
down_gene_numbers <- dim(res_FD1_p005 %>% dplyr::filter(regulate =="down"))[1]

# 2. 修改：这里筛选特定基因(PCDH7)的条件也同步改为 padj
change <- res_FD1_p005[ res_FD1_p005$SYMBOL=="HDAC9" &  abs(res_FD1_p005$log2FoldChange)>0.35 &   res_FD1_p005$padj <0.01,]

res_FD1_p005[res_FD1_p005$peak %in% change$peak,"regulate"] <- "HDAC9"

res_FD1_p005$regulate %>%table()

# 3. 修改：Y轴映射由 -log10(pvalue) 改为 -log10(padj)
p <- res_FD1_p005 %>% ggplot(aes(log2FoldChange, -log10(padj), color=regulate))+
  geom_point()+coord_cartesian(xlim=c(min(res_FD1_p005$log2FoldChange),max(res_FD1_p005$log2FoldChange)))+
  scale_color_manual(values = c("down"="#99cc99","no"="#666666","up"="#f08080","HDAC9"="#99cc99")) +theme_minimal() + theme_bw(base_size = 12) +
  geom_text_repel(aes(label = NAME),
                  size = 3,box.padding = unit(1.5, "lines"),
                  point.padding = unit(2.5, "lines"), 
                  segment.color = "black", 
                  show.legend = FALSE, col="black")+
  geom_vline(xintercept=c(-0.35,0.35),lty=4,col="grey",lwd=0.6)+
  # 4. 修改：Y轴截距线同步改为 -log10(0.01)
  geom_hline(yintercept = -log10(0.01),lty=4,col="grey",lwd=0.6)+
  theme(legend.position="right",
        panel.grid=element_blank(),
        legend.title = element_blank(),
        legend.text= element_text(face="bold", color="black", size=10),
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(face="bold", color="black", size=8),
        axis.text.y = element_text(face="bold", color="black", size=8),
        axis.title.x = element_text(face="bold", color="black", size=8),
        # 5. 修改：坐标轴标题也跟着改一下更严谨
        axis.title.y = element_text(face="bold",color="black", size=8))+
  labs(x="log2 (Fold Change)",y="-log10 (adjusted P-value)",title="Volcano Plot") +theme_classic()

# 6. 注意：这里标注位置的 y=69，如果改为了 padj，Y轴数值范围可能会变小，如果点挡住了，可能需要调整这个 69
p1 <- p + 
  annotate('text', size = 3 ,label = paste0("Up genes: ", up_gene_numbers), 0.5,18) +
  annotate('text', size = 3, label = paste0("Down genes: ", down_gene_numbers), -0.5,18)

print(p1)
dir.create("plots1")
ggsave(p1, filename ="plot.pdf"  ,width =4.2 , height = 3.2)
