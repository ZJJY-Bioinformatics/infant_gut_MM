xbox::chdir("../8.NOD2_analysis")
require(tidyverse)
rm(list = ls())
set.seed("20240724")
#c1------------------
kegg_c1 = read_tsv("CALM05_1_KEGG.Pathway/KEGG.Pathway.raw.xls")
#c2------------------
kegg_c2 = read_tsv("CALM05_2_KEGG.Pathway/KEGG.Pathway.raw.xls")
kegg_m =  kegg_c1 %>% inner_join(kegg_c2,by = "Pathway")
#meta----------
library(tidyverse)
library(lmerTest)
library(broom.mixed)

data = all_meta %>% filter(Age_DOL <=42)
all_gene = read_tsv("../all_gene_result_out.tsv")
ko_s = read.csv("../peptidog_s.csv")

sgene = all_gene %>% 
  inner_join(ko_s, by = c("KO" = "KO.Number"))
rm(all_gene)

write.csv(sgene,"peptidog_kegg_pathway.csv")

sgene$Gene = sub("[;,].*","",sgene$Gene.Name)

sgene %>% 
  dplyr::group_by(Family,Calss,taxonomy) %>%
  summarize(across(starts_with("S"),sum,.names = "{col}")) -> gene_sum

heat_data = gene_sum %>% mutate(gene = Family) %>%
  column_to_rownames("gene")

heat_data %>% group_by(gene,type) %>%
  summarise(exp = mean(exp,na.rm =T)) -> ball_data

ball_data %>% 
  pivot_wider(names_from = type,values_from = exp) %>%
  group_by(gene) %>%
  summarise(fc = fast/slow) %>%
  mutate(type =  case_when(
    fc >= 1 ~ "fast",
    fc < 1 ~ "slow"
  ))-> ball_data

ggplot(ball_data %>% mutate(fc = 
                              case_when(
                                fc >= 1 ~ fc + 0.1,
                                fc < 1 ~ fc - 0.1
                              )
),aes(x = gene, y = fc)) + 
  geom_linerange(aes(color = type,ymin = 1,ymax= fc),
                 size = 1,alpha = 0.8) +
  geom_point(aes(color = type),size = 5,alpha = 1) +
  scale_fill_gradient2(low = "#8d0202",high = "white",midpoint = 0.1)+
  scale_y_continuous(breaks = c(seq(1,1.8,0.2)+0.1,seq(0.2,1,0.2)-0.1),
                     labels = c(seq(1,1.8,0.2),seq(0.2,1,0.2)))+
  scale_color_manual(values = c("#ff8bbf","#a0a5e1"))+
  ggthemes::theme_few()+
  theme(axis.text.x = element_text(angle = 90))

ggsave("gene_ball_plot_merge.pdf",width = 6,height = 6)