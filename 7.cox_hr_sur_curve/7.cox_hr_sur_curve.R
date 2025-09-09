xbox::chdir("../7.cox_hr_sur_curve")

require(tidyverse)
library(survival)
library(ggsurvfit)
library(survminer)
require(survminer)
library(gridExtra)
rm(list = ls())

surv_data <- with(sur_data, Surv(OS.time.y, OS))
fit <- survfit2(surv_data ~ group, data = sur_data)

ggsurvplot(fit, data = sur_data,
           fun = "event",
           pval = TRUE, conf.int = TRUE,
           conf.int.style="step",
           surv.scale = "percent",
           palette = c("#ff8bbf","#a0a5e1"),
           censor = F,
           censor.size = 10,
           ylim = c(0,0.3),
           risk.table = TRUE,
           risk.table.title = "Note the risk set sizes",
           risk.table.subtitle = "and remember about censoring.",
           risk.table.caption = "source code: website.com",
           risk.table.height = 0.45) -> p1

cox_model <- coxph(Surv(OS.time.y, OS) ~ group, data = sur_data)
model_summary <- summary(cox_model)
hazard_ratios <- exp(coef(cox_model))
conf_intervals <- confint(cox_model,level = 0.95)
p_values <- model_summary$coefficients[, "Pr(>|z|)"]
results_df <- data.frame(
  Variable = rownames(model_summary$coefficients),
  Hazard_Ratio = round(hazard_ratios, 2),
  Lower_CI = hazard_ratios + round(conf_intervals[,1], 2),
  Upper_CI = hazard_ratios +  round(conf_intervals[,2], 2),
  P_Value = round(p_values, 4),
  Class = "OS"
)

write_csv(results_df,"cox_p_HR_result_single.csv")


# muti var cox-----------

cox_model = coxph(Surv(OS.time.y, OS) ~ group+
                    Gender+
                    GA_daily+
                    Natural_delivery+
                    Feeding+
                    Antibiotics_Duration_2w+
                    Intrauterine_infection+
                    PE+
                    GDM, data = as.data.frame(sur_data))

ggforest(cox_model,data = as.data.frame(sur_data))

ggsave("cox_test_muti_forest.pdf",width = 8,height = 4)