xbox::chdir("./6.shap_value")

library(tidyverse)
library(mlr3verse)
library(mlr3extralearners)
library(mlr3tuning)
library(data.table)
library(pROC)
#-------
rm(list = ls())


load("../Sepsis_env_var_240410.rdata")

task_input = task
learner = learner
library(iml)
credit_x = task_input$data(rows = NULL,
                            cols = task_input$feature_names)
credit_y = task_input$data(rows = NULL,
                            cols = task_input$target_names)
row_names = task_input$row_names$row_name
predictor = Predictor$new(learner, data = credit_x, y = credit_y)
shapley_results <- data.frame()
for (i in 1:nrow(credit_x)) {
  print(i)
  sample_row = credit_x[i,]
  shapley = Shapley$new(predictor, x.interest = sample_row,
                        sample.size = nrow(credit_x))

  shapley_row <- data.frame(shap_values = shapley$results$phi,
                            row.names = shapley$results$feature)
  gc()
  colnames(shapley_row) = row_names[i]
  if (i == 1) {
    shapley_results <- shapley_row
  } else {
    shapley_results <- cbind(shapley_results, shapley_row)
  }
}

write.csv(shapley_results,"shapley_result.csv")