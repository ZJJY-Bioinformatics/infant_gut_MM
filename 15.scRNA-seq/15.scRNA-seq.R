setwd("15.scRNA-seq")
Spat::load_spat_env()
rm(list = ls())
sic@active.ident = sic$group
DimPlot(sic,group.by = "seurat_clusters")
current.cluster.ids <- seq(0,4,1)
name1  = c("C1","C2","C3","C4","C5")
sic$group1 <- plyr::mapvalues(x = sic$seurat_clusters, from = current.cluster.ids, to = name1)
sic@active.ident = sic$group1
deg <- FindAllMarkers(sic, only.pos = T, 
                      test.use = "LR",
                      min.pct = 0.2, 
                      logfc.threshold = 0.15,
                      assay = "RNA",slot = "data")
write.csv(deg %>% filter(p_val_adj < 0.05),"WT_MDP_C15.csv")
saveRDS(sic,"./analysis/rds//macro.rds")

#------------------
c1 = readRDS("./analysis/rds//macro.rds")
deg1 <- FindMarkers(c1, only.pos = F, 
                   ident.1 = "NOD_MDP",
                   ident.2 = "NOD_CON",
                   min.pct = 0.01, 
                   logfc.threshold = 0.01,
                   assay = "RNA",slot = "data")
deg2 <- FindMarkers(c1, only.pos = F, 
                    ident.1 = "NOD_MDP",
                    ident.2 = "WT_CON",
                    min.pct = 0.01, 
                    logfc.threshold = 0.01,
                    assay = "RNA",slot = "data")
deg3 <- FindMarkers(c1, only.pos = F, 
                    ident.1 = "WT_CON",
                    ident.2 = "NOD_CON",
                    min.pct = 0.01, 
                    logfc.threshold = 0.01,
                    assay = "RNA",slot = "data")
deg <- FindMarkers(c1, only.pos = F, 
                   ident.1 = "WT_MDP",
                   ident.2 = "WT_CON",
                   min.pct = 0.01, 
                   logfc.threshold = 0.01,
                   assay = "RNA",slot = "data")

deg1$type = "NOD_MDP-vs-NOD_CON"
deg1 = deg1 %>% rownames_to_column("Symbols")
deg2$type = "NOD_MDP-vs-WT_CON"
deg2 = deg2 %>% rownames_to_column("Symbols")
deg3$type = "WT_CON-vs-NOD_CON"
deg3 = deg3 %>% rownames_to_column("Symbols")
deg_nosig = rbind(deg1,deg2,deg3) %>% filter(Symbols %in% nod12)
deg_nosig = read.csv("deg_nosig.csv",row.names = 1)
degplot = read.csv("degplot.csv",row.names = 1)

deg_nosig %>% 
  filter(Symbols %in% nod12) %>% 
  filter(p_val < 0.05) %>% 
  pull(Symbols) %>% unique() -> diff_wrong
deg[nod12,] %>% 
  rownames_to_column("Symbols") %>% 
  drop_na() %>% 
  filter(p_val_adj < 0.05) %>% 
  pull(Symbols) %>% unique() -> diff_right
setdiff(diff_right,diff_wrong)

degplot = deg[nod12,] %>%
  rownames_to_column("Symbols") %>%
  drop_na()

write.csv(degplot,"degplot.csv")
write.csv(deg_nosig,"degplot.csv")

require(tidyverse)
setwd("./r2-scRNA-seq/enrichment/")
rm(list = ls())
degplot = read.csv("degplot.csv")%>% mutate(type = "WT-MDP-vs-WT-CON")
deg_nosig = read.csv("./deg_nosig_1.csv")

deg_nosig = rbind(degplot,deg_nosig)

ggplot(deg_nosig %>% 
        filter(type == "NOD_MDP-vs-NOD_CON") %>% 
        mutate(updown = case_when(
          avg_log2FC >0 ~ "up",
          avg_log2FC <0 ~ "down"
        )),
      aes(x = avg_log2FC,
          y = -log10(p_val)))+
  geom_point(aes(size = -log10(p_val),color = updown))+
  geom_text(data = deg_nosig %>% 
              filter(type == "NOD_MDP-vs-NOD_CON") %>% 
              mutate(updown = case_when(
                avg_log2FC >0 ~ "up",
                avg_log2FC <0 ~ "down"
              )) %>% filter(p_val < 0.05),aes(label = Symbols),size = 4)+
  geom_hline(yintercept = -log10(0.05))+
  scale_color_manual(values  = c("#49c8cb","orange","#cd1c57"))+
  theme_bw()->p1

ggplot(deg_nosig %>% 
         filter(type == "WT-MDP-vs-WT-CON") %>% 
         mutate(updown = case_when(
           avg_log2FC >0 ~ "up",
           avg_log2FC <0 ~ "down"
         )),
       aes(x = avg_log2FC,
           y = -log10(p_val_adj)))+
  geom_point(aes(size = -log10(p_val_adj),color = updown))+
  geom_text(data = deg_nosig %>% 
              filter(type == "WT-MDP-vs-WT-CON") %>% 
              mutate(updown = case_when(
                avg_log2FC >0 ~ "up",
                avg_log2FC <0 ~ "down"
              )) %>% filter(p_val_adj < 0.05),aes(label = Symbols),size = 4)+
  geom_hline(yintercept = -log10(0.05))+
  scale_color_manual(values  = c("#49c8cb","orange","#cd1c57"))+
  theme_bw()->p2
require(patchwork)
p1+p2
ggsave("diff_gene_vcoplot.pdf",width = 8,height = 5)

# qq plot ------------
require(Seurat)
rm(list = ls())
c1@active.ident = c1$group
DefaultAssay(c1) = "SCT"
wc = subset(c1,idents = "WT_CON")
wm = subset(c1,idents = "WT_MDP")

glist = c("Cyld","Il1b","Nlrp3")
for(gid in glist){
  wc_exp = FetchData(wc,vars = gid,slot = "scale.data")
  wm_exp = FetchData(wm,vars = gid,slot = "scale.data")
  
  groupA_exp <- wc_exp[wc_exp > 0]
  groupB_exp <- wm_exp[wm_exp > 0]
  
  re = round(t.test(groupA_exp,groupB_exp)[["p.value"]],4)
  
  
  qq_data <- data.frame(
    GroupA_Quantiles = quantile(groupA_exp, probs = seq(0, 1, length.out = 1000)),
    GroupB_Quantiles = quantile(groupB_exp, probs = seq(0, 1, length.out =1000))
  )
  
  ggplot(qq_data, aes(x = GroupA_Quantiles, y = GroupB_Quantiles)) +
    geom_point(color = "#49c8cb", alpha = 1,size = 0.5) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red") +
    annotate("text", 
             x = 0.3,  
             y = max(qq_data$GroupB_Quantiles) * 0.7,  
             size = 5, color = "black") +
    labs(
      x = "WT_CON",
      y = "WT_MDP",
    ) +
    theme_bw()+
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())+
    ggtitle(gid) -> p1
  p1
  
  ggsave(paste0("qqplot_",gid,".pdf"),width = 6,height = 3)
  
}