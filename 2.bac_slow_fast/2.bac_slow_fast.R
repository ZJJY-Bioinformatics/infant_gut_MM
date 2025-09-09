xbox::chdir("./2.bac_slow_fast")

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
set.seed(2022)
colpal = readRDS("../colpal.rds")
all_data = all_data %>% filter(Age_DOL <=  42 )

all_data$cohort = factor(all_data$cohort,levels = unique(all_data$cohort))

all_data %>% select(Sepsis_style,cohort,PatientID) -> test
test = unique(test)
write.csv(as.data.frame(table(test$Sepsis_style,test$cohort)),"Sepsis_style_cohort.patient.table.csv")

model_data = all_data %>%
  group_by(cohort) %>%
  sample_frac(1/3, replace = FALSE)

feature = model_data[,-c(49,51,52,53)] %>% filter(Age_DOL <=  42 )

task <- as_task_regr(feature, target = "Age_DOL", id = "regression")
task$set_col_roles("Sample_ID", roles = "name")
saveRDS(task,"model_pridict_task.rds")

learner <- lrn("regr.ranger", num.threads = 5, importance = "impurity")
search_space <- ps(
  mtry = p_int(lower = 10, upper = length(task$feature_names))
)
resampling <- rsmp("cv", folds = 10)
measure = msr("regr.mse")
none <- trm("none")
tuner <- tnr("grid_search", resolution=10)
at <- AutoTuner$new(
  learner = learner,
  resampling = resampling,
  measure = measure,
  search_space = search_space,
  terminator = none,
  tuner = tuner
)
set.seed(2022)


at$train(task)

at$tuning_result


learner$param_set$values = at$tuning_result$learner_param_vals[[1]]

learner$train(task)

best_nr <- at$archive$best()$batch_nr

best_pred <- at$archive$predictions(best_nr)

best_tuned_pred <- map_dfr(best_pred, ~ bind_rows(as.data.table(.x)))

model_predict_result  = best_tuned_pred
aid = model_predict_result$row_ids
model_predict_result$PatientID = model_data$PatientID[aid]
model_predict_result$Sample_ID = model_data$Sample_ID[aid]
model_predict_result$Age_DOL = model_data$Age_DOL[aid]
model_predict_result$Sepsis_style = model_data$Sepsis_style[aid]
model_predict_result$NEC = model_data$NEC[aid]
model_predict_result$cohort = model_data$cohort[aid]

source("../addin.r")
regr.result = calculate_metrics(model_predict_result$truth,model_predict_result$response)
write.csv(regr.result,"regr.result_train.csv")
saveRDS(learner,"model_pridict_learner.rds")

library(ggpmisc)

age_prd = best_tuned_pred

rid = model_data %>% select(Sample_ID) %>% pull

test_pre = all_data %>% filter(!Sample_ID %in% rid)

test_c = test_pre[,colnames(feature)]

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

best_tuned_pred$PatientID = test_pre$PatientID
best_tuned_pred$Sample_ID = test_pre$Sample_ID
best_tuned_pred$Age_DOL = test_pre$Age_DOL
best_tuned_pred$Sepsis_style = test_pre$Sepsis_style
best_tuned_pred$NEC = test_pre$NEC
best_tuned_pred$cohort = test_pre$cohort

model_predict_result$model = "Predict"
best_tuned_pred$model = "Validation"

best_tuned_pred = bind_rows(model_predict_result,best_tuned_pred)

pre_age_pdata = best_tuned_pred %>% filter(Sepsis_style != "EOS")

annot_dat = data.frame(table(best_tuned_pred$model))
colnames(annot_dat) = c("model","n")
test_d = best_tuned_pred %>% filter(model == "Validation")
pred_d = best_tuned_pred %>% filter(model == "Predict")
annot_dat$mae = c(mean(abs(pred_d$truth - pred_d$response)),mean(abs(test_d$truth - test_d$response)))
write.csv(annot_dat,"MIX_Age_DOL_predict_corplot.0d-42d.csv")

colnames(pre_age_pdata)
source("../addin.r")
diff_slope_data = data.frame()
table(pre_age_pdata$status)
for(i in c("Sepsis_style","NEC","status")){
  data  = pre_age_pdata %>% rename(group = all_of(i))
  group_ls = unique(data$group)
  group_ls = group_ls[!is.na(group_ls)]
  if(i == "status"){
    group_ls= c("Apparent Health", "Diseased")
  }
  
  healthy_df <- subset(data,group==group_ls[2])
  dis_df <- subset(data,group==group_ls[1])
  
  model_healthy <- lm(response ~ truth,data = healthy_df)
  model_disease <- lm(response ~ truth,data = dis_df)
  
  resid_healthy <- residuals(model_healthy)
  resid_disease <- residuals(model_disease)
  
  healthy_df$residuals <- resid_healthy
  dis_df$residuals <- resid_disease
  
  test <- wilcox.test(healthy_df$residuals,dis_df$residuals)
  stat_df <- data.frame("wilcox.test",
                        statistic = test$statistic,
                        p.value = test$p.value,
                        i)
  #slope difference test
  diff_k <- diffslope(x1 = healthy_df$truth,y1 = healthy_df$response,
                      x2 = dis_df$truth,y2 = dis_df$response,permutations = 1000)
  dif_df <- data.frame(group_name = "slope_diff",
                       diff = diff_k$slope.diff,
                       p.value = diff_k$signif,
                       i)
  diff_slope_data = bind_rows(diff_slope_data,as.data.frame(dif_df),
                              as.data.frame(stat_df))
}

write.csv(diff_slope_data,"Sepsis_nec_heathy_slope_diff.csv")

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
sv = slop_data$slope

sv = slop_data_unique$slope[!is.na(slop_data_unique$slope)]
slope_th  = median(round(sv,2))
slop_data %>% mutate(type = case_when(
  slope >= slope_th  ~ "fast",
  slope < slope_th ~ "slow",
)) -> slop_data
save.image("Sepsis_env_var_240410.rdata")
write.csv(slop_data,"Sepsis_add_trend_cluster.meta.csv")