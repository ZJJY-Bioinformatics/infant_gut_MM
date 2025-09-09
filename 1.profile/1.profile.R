xbox::chdir("../1.batch_effect")

rm(list = ls())

combined_df = read.csv("../1.data_tidy/all_cohort_sample_num_8cohort_0905.csv",
                       row.names = 1)

combined_df = combined_df[(apply(combined_df[,2:48] > 0, 1,sum) >= 2),]

colnames(combined_df )[1] = "Sample_ID"
write.csv(combined_df,"before_adjust_8cohort.csv")

# combat------
library(sva)

renorm_df_fix = combined_df[,2:48]
modcombat =combined_df[,50:51]
combat_edata = ComBat_seq(t(renorm_df_fix),
                      batch=combined_df$cohort,
                      group=combined_df$Age_DOL)
taxa = t(combat_edata)
combat_edata = taxa/apply(taxa, 1, sum)
renorm_df_model_adjust_bathc = cbind(combined_df$Sample_ID,
                                     combat_edata,
                                     combined_df[,49:ncol(combined_df)])
colnames(renorm_df_model_adjust_bathc)[1] = "Sample_ID"
write.csv(renorm_df_model_adjust_bathc,"after_adjust_8cohort.csv")

require(patchwork)
library(vegan)
require(tidyverse)
xbox::chdir("../1.profile")
rm(list = ls())
xbox::chdir("batch_remove")
merge_sum = read.csv("../../1.batch_effect/after_adjust_8cohort.csv",row.names = 1)

# add DOL group----
merge_sum %>% mutate(
  Age_Group = case_when(
    Age_DOL <= 3 ~ "0d-3d",
    Age_DOL <= 7 ~ "4d-7d",
    Age_DOL <= 14 ~ "8d-14d",
    Age_DOL <= 21 ~ "15d-21d",
    Age_DOL <= 28 ~ "22d-28d",
    Age_DOL >= 29 ~ "29d-42d",
  )
) -> merge_sum

merge_sum = read.csv("1.profile_plot_data.csv",row.names = 1)

top10 <- names(rev(sort(apply(merge_sum[,2:48],2,sum))))[1:11]

meta_name = colnames(merge_sum)[49:ncol(merge_sum)]

top10_data = merge_sum[,c("Sample_ID",top10,meta_name)]

top10_data$Other = 1-apply(top10_data[2:11],1, sum)

colnames(top10_data)[ncol(top10_data)] = "Others"

dodge_pdata = top10_data %>% 
  pivot_longer(-c(Sample_ID,Age_DOL,cohort,Age_Group,
                  PatientID,Sepsis_style,NEC,
                  Day_Group), values_to = "Abundance", names_to = "Bac")

palette =  readRDS("../../colpal.rds")

dodge_pdata_p <- dodge_pdata %>%
  group_by(Age_DOL, Bac) %>%
  summarise(Abundance = mean(Abundance))

ggplot(dodge_pdata_p %>% filter(Age_DOL <= 42 & Age_DOL != 0) ,aes(x = Age_DOL,y  = Abundance, fill =  Bac))+
  geom_bar(stat = "identity", position = "fill")+
  scale_fill_manual(values = palette) +
  labs(y = "relative abundance", x = "Time (Days)")+
  coord_cartesian(xlim = c(0,42)) +
  scale_x_continuous(breaks = c(1,7,14,21,28,35,42),
                     labels = c(1,7,14,21,28,35,42))+
  ggthemes::theme_clean()+
  ggthemes::theme_clean()+
  theme(panel.grid.major.y = element_blank())
ggsave("all_cohort_top10_bac_lineplot_42.pdf",width = 8,height = 4)

dodge_pdata %>%
  filter(grepl("CALM",cohort)) %>% 
  group_by(Age_DOL, Bac) %>%
  summarise(Abundance = mean(Abundance))-> dodge_pdata_p_c12

ggplot(dodge_pdata_p_c12 %>% 
         filter(Age_DOL <= 42 & Age_DOL != 0),aes(x = Age_DOL,y  = Abundance, fill =  Bac))+
  geom_bar(stat = "identity", position = "fill")+
  scale_fill_manual(values = palette) +
  labs(y = "relative abundance", x = "Time (Days)")+
  coord_cartesian(xlim = c(0,42)) +
  scale_x_continuous(breaks = c(1,7,14,21,28,35,42),
                     labels = c(1,7,14,21,28,35,42))+
  ggthemes::theme_clean()+
  ggthemes::theme_clean()+
  theme(panel.grid.major.y = element_blank())
ggsave("all_cohort_top10_bac_lineplot_42_c1c2.pdf",width = 8,height = 4)

mod_top10_data = top10_data
dodge_pdata = mod_top10_data %>% 
  pivot_longer(-c(Sample_ID,Age_DOL,cohort,Age_Group,
                  PatientID,Sepsis_style,NEC,
                  Day_Group), values_to = "Abundance", names_to = "Bac")

# b diversity-----------
meio.mdf <- as.matrix.data.frame(merge_sum[,2:48])
rownames(meio.mdf) <- merge_sum$Sample_ID

meio.mdf[meio.mdf < 0.00001] = 0.00001
require(vegan)
meio.bray <- vegdist(meio.mdf, method = "bray")
pcoa.meio.bray <- cmdscale(meio.bray, k = 2, eig = T)

pcoa.meio.bray.plotting <- as.data.frame(pcoa.meio.bray$points)
colnames(pcoa.meio.bray.plotting) <- c("axis_1", "axis_2")

table(top10_p$rep_genus)

pcoa.meio.bray.plotting$rep_genus <- top10_p$rep_genus
pcoa.meio.bray.plotting$PatientID <- top10_p$PatientID

write.csv(pcoa.meio.bray.plotting,"pcao_meio.bray.data.csv")

anova_data = data.frame()

for(i in c("Age_DOL","Age_Group","cohort","rep_genus")){
  anova_result = adonis(as.formula(paste("meio.bray","~",i)),
                         data = pcoa.meio.bray.plotting,
                         permutations = 999,
                         na.action=na.omit)
  anova_temp = data.frame(factor = i , Pvalue = anova_result[1,5],R2 = round(anova_result[1,3], 3))
  anova_data = rbind(anova_data,anova_temp)
}
write.csv(anova_data,"bdiversity_adonis.csv")