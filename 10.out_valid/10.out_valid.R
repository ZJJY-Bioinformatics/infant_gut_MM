xbox::chdir("./10.out_valid")
rm(list = ls())
#wwowowowoowowoowowowowoowowoowowowoowowoowoowowoowowowo

require(tidyverse)
library(mlr3verse)
library(mlr3extralearners)
library(mlr3tuning)
library(data.table)
library(pROC)
library(mlr3viz)
library(future)

merge_sum = read.csv("../1.data_tidy/robert_2024.csv",row.names = 1)
merge_sum = merge_sum %>% filter(Age_DOL <= 42)
top10 = readRDS("../top10.rds")
meta_name = colnames(merge_sum)[49:ncol(merge_sum)]
top10_data = merge_sum[,c("Sample_ID",top10,meta_name)]
top10_data$Other = 1-apply(top10_data[2:11],1, sum) 
top10_data$Other[top10_data$Other < 0] = 0
colnames(top10_data)[ncol(top10_data)] = "Others"

dodge_pdata = top10_data %>% 
  pivot_longer(-c(Sample_ID,Age_DOL,cohort,
                  PatientID,Sepsis_style,NEC), values_to = "Abundance", names_to = "Bac")

top10_data %>%  
  arrange(Age_DOL) -> temp1

palette =  readRDS("../../colpal.rds")

dodge_pdata_p <- dodge_pdata %>%
  group_by(Age_DOL, Bac) %>%
  summarise(Abundance = mean(Abundance))

ggplot(dodge_pdata_p %>% filter(Age_DOL <= 42 & Age_DOL != 0) ,aes(x = Age_DOL,y  = Abundance, fill =  Bac))+
  geom_bar(stat = "identity", position = "fill")+
  scale_fill_manual(values = palette) +
  labs(y = "relative abundance", x = "Time (Days)")+
  coord_cartesian(xlim = c(0,42)) +
  scale_x_continuous(breaks = c(seq(1,42,3),42),
                     labels = c(seq(1,42,3),42))+
  ggthemes::theme_clean()+
  ggthemes::theme_clean()+
  theme(panel.grid.major.y = element_blank())

# dir.create("model_vaild")

learner = readRDS("../model_pridict_learner.rds")
feature = all_data[,-c(49,51,52,53)] %>% filter(Age_DOL <=  42)

c_task = as_task_regr(feature, target = "Age_DOL", id = "regression")
c_task$set_col_roles("Sample_ID", roles = "name")
c_prediction = learner$predict(c_task)

c_prediction$score(msr("regr.mse"))
c_prediction$score(msr("regr.rmse"))
c_prediction$score(msr("regr.srho"))
c_prediction$score(msr("regr.rsq"))
c_prediction$score(msr("regr.mae"))
data.frame(regr.mse = c_prediction$score(msr("regr.mse")),
           regr.rmse = c_prediction$score(msr("regr.rmse")),
           regr.srho = c_prediction$score(msr("regr.srho")),
           regr.mae = c_prediction$score(msr("regr.mae")),
           regr.rsq = c_prediction$score(msr("regr.rsq"))) -> regr.result
write.csv(regr.result,"model_vaild/regr.result_test.csv")

best_tuned_pred <- data.frame(c_prediction$print())
age_prd = best_tuned_pred

colpal = readRDS("../colpal.rds")
require(ggpmisc)
ggplot(best_tuned_pred,aes(x = truth, y = response))+
  geom_jitter(fill = "#E0B794",alpha = 0.5,size = 3,color = "white",shape = 21)+
  geom_smooth(method = 'lm',formula = y~x,color = "#ff8bbf",se = T)+
  stat_poly_eq(
    aes(label =  paste(..eq.label..,..rr.label..,..p.value.label.., sep = "~~~~")),
    formula = y~x, parse = TRUE,position = "identity",
    label.x.npc = 0.1)+
  ggthemes::theme_clean()+
  theme(panel.grid.major.y = element_blank())+
  labs(x = "Actual day of life", y = "Predicted day of life")

ggsave("model_vaild/mix_cohort_predict_model.pdf", width = 3.5,height = 3)

# dir.create("slow_fast")
pre_age_pdata = best_tuned_pred
colnames(pre_age_pdata)

data  = best_tuned_pred
patients <- unique(data$PatientID)

lm_results <- data.frame(patient = character(),
                         slope = numeric(),
                         intercept = numeric(),
                         stringsAsFactors = FALSE)

for (p in patients) {
  data_subset <- data[data$PatientID == p, ]
  linear_model <- lm(response ~ truth, data = data_subset)
  slope <- coef(linear_model)[2]
  intercept <- coef(linear_model)[1]
  lm_results <- rbind(lm_results, data.frame(patient = p, slope = slope, intercept = intercept))
}

print(lm_results)

slop_data = data %>% left_join(lm_results,by = c("PatientID" = "patient"))
slop_data_unique = slop_data %>% select(slope,PatientID) %>% distinct()
sv = slop_data_unique$slope[!is.na(slop_data_unique$slope)]
slope_th  = median(round(sv,2))
slop_data %>% mutate(type = case_when(
  slope >= slope_th  ~ "fast",
  slope < slope_th ~ "slow",
)) -> slop_data

# dir.create("DLpeptiase")

mnod = read_tsv("robert_NOD2.shortbred.count.txt")
mnod = mnod[apply(mnod[,-1],1,sum) != 0,]
ndata = data.frame(apply(mnod[,-1],2,sum)) 
ndata = ndata %>% rownames_to_column("SampleID")
colnames(ndata) = c("SampleID","nod2")

slop_data = read.csv("Sepsis_add_trend_cluster.meta.csv",row.names = 1)
m_meta = read_csv("robert_metegenome_meta.txt")
m_meta = m_meta %>% select(Run,`Sample Name`)

ndata1 = ndata %>% inner_join(m_meta,by = c("SampleID" = "Run")) %>%
  select(-SampleID)
colnames(ndata1) = c("nod2","Sample_ID")


data = ndata1 %>% 
  inner_join( slop_data %>% select(Sample_ID,PatientID,Age_DOL,type),by = "Sample_ID")

write.csv(data,"./DLpeptiase/DLpepiase_metagenome_sample.csv")

mnod = read_tsv("robert_NOD2.shortbred.count.txt")

mnod = mnod[apply(mnod[,-1],1,sum) != 0,]

nod_info = read_csv("../DLendo_class_new.csv")

mnod_sum = data.frame(mnod[,1],apply(mnod[,-1],1,sum))
colnames(mnod_sum) = c("ID","sum")

mnod_sum = mnod_sum %>% left_join(nod_info,by = "ID")

mnod_sum = mnod_sum %>% arrange(sum)

mnod_sum$ID = factor(mnod_sum$ID,levels = mnod_sum$ID)
require(patchwork)

colpal = readRDS("../colpal.rds")

mnod_sum %>% filter(!is.na(genus)) %>% 
  mutate(r = sum/sum(mnod_sum$sum)) %>% 
  write.csv("./DLpeptiase/NOD2_source_bac.csv")

vdata = read.csv("./DLpeptiase/NOD2_source_bac.csv",row.names = 1)

colnames(vdata)

vdata_plot = vdata %>% select(ID,genus,r) %>%
  mutate(lab = paste0(genus,".sp...","(",round(r*100,1),"%)","-",ID)) %>%
  arrange(desc(r))
vdata_plot$lab = factor(vdata_plot$lab,levels = vdata_plot$lab)
ggplot(vdata_plot,
       aes(x = "", y = r, fill = lab)) +
  geom_bar(width = 1, stat = "identity") +
  coord_polar("y", start = 0) + 
  scale_fill_manual(values = xbox::need_colors(32)) + 
  theme_classic() +
  theme(axis.line = element_blank(),  
        axis.text = element_blank(),  
        axis.ticks = element_blank(), 
        axis.title = element_blank()) +  
  labs(fill = "DL-endopeptidase Source")  
ggsave("./DLpeptiase/NOD2_source_bac.pdf",width = 10,height = 10)

# Veilonella --------
setwd("10.out_vaild/")
require(tidyverse)

data_robert = read.csv("../1.data_tidy/Robert_2024_M.sum.csv",row.names = 1) %>% filter(Age_DOL <= 42)
data_calm =  read.csv("../1.data_tidy/CALM2005.sum.csv") %>% filter(Age_DOL <= 42)

data_ve <- cbind.na(data_robert[, "Veillonella"], data_calm[, "Veillonella"])
colnames(data_ve) <- c("Veillonella_robert", "Veillonella_calm")

data_ve_plot = as.data.frame(data_ve) %>% 
  rowid_to_column() %>%
  pivot_longer(-rowid,names_to = "group",values_to = "exp")
require(ggstatsplot)
ggbetweenstats(
  data  = data_ve_plot ,
  x     = group,
  y     = exp,
  title = "Distribution of Veillonella Genus Abundance"
)

ggsave("Veillonella_diff_robert_calm.pdf",width = 6,height = 6)
