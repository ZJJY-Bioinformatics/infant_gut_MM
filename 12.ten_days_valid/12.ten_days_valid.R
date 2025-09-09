xbox::chdir("../12.ten_days_valid")

#以所有队列的的数据建模-------------
library(tidyverse)
library(mlr3verse)
library(mlr3extralearners)
library(mlr3tuning)
library(data.table)
library(pROC)
library(mlr3viz)
library(future)

rm(list = ls())
set.seed(202410)
colpal = readRDS("../colpal.rds")

data_onset = data %>% 
  filter(Age_DOL <= Onset_Day | is.na(Onset_Day)) %>%
  rename("Sample_ID" = "SampleID")

data_onset1 = data_onset %>% 
  filter(Age_DOL <= 10) %>% 
  filter(!Onset_Day < 10| is.na(Onset_Day))

all_data = data_onset1[,colnames(alldata)]


# load model-----
learner = readRDS("./model_pridict_learner.rds")

test_c = all_data[,-c(49,51,52,53)]
c_task = as_task_regr(test_c, target = "Age_DOL", id = "regression")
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
write.csv(regr.result,"regr.result_test.csv")

best_tuned_pred <- data.frame(c_prediction$print())
age_prd = best_tuned_pred

best_tuned_pred$PatientID = all_data$PatientID
best_tuned_pred$Sample_ID =  all_data$Sample_ID
best_tuned_pred$Age_DOL =  all_data$Age_DOL
best_tuned_pred$Sepsis_style =  all_data$Sepsis_style
best_tuned_pred$NEC =  all_data$NEC
best_tuned_pred$cohort =  all_data$cohort

colnames(pre_age_pdata)

ggplot(data = pre_age_pdata %>% filter(!is.na(NEC)), aes(x = truth, y = response,
                                                         color = status,fill = status)) +
  geom_point(aes(color = status),size = 0.7, alpha = .2) +
  stat_smooth(method = "lm", formula = y ~ x, 
              linewidth = 0.5, aes(group = PatientID),se = F,
              alpha = 0.1,color = "#E4E4E3") +
  stat_smooth(method = "lm", formula = y ~ x, 
              linewidth = 1.5, aes(color = status),se = T) +
  theme_bw() +
  labs(x = "Actual day of life", y = "Predicted day of life")+
  stat_poly_eq(
    aes(label =  paste(..eq.label..,..rr.label..,..p.value.label.., sep = "~~~~")),
    formula = y~x, parse = TRUE,position = "identity",
    label.x.npc = 0.1) + 
  coord_cartesian(ylim= c(3,28))+
  scale_fill_manual(values = c("#a0a5e1","#ff8bbf"))+
  scale_color_manual(values = c("#a0a5e1","#ff8bbf"))+
  ggthemes::theme_clean()+
  theme(panel.grid.major.y = element_blank())
ggsave("Heathy_every_patient_sepsis_line.pdf",width = 4.5,height = 2.8)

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
slope_th = median(vs,2)
slop_data %>% mutate(type = case_when(
  slope >= slope_th  ~ "fast",
  slope < slope_th ~ "slow",
)) -> slop_data
slop_data = slop_data %>% rename("group" = "Sepsis_style")
