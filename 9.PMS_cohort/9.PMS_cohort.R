setwd("../9.PMS_cohort")
require(tidyverse)
rm(list = ls())
set.seed("20240724")
library("MatchIt")

mode_feeding <- as.character(names(sort(table(all_meta$Feeding), decreasing = TRUE)[1]))
all_meta$Feeding[is.na(all_meta$Feeding)] <- mode_feeding

mode_Weight <- mean(all_meta$Weight, na.rm = TRUE)
all_meta$Weight[is.na(all_meta$Weight)] <- mode_Weight

colnames(all_meta)
f = "type"

# 循环
all_meta3 = all_meta[!is.na(all_meta[f]),]

all_meta3$temp <- ifelse(all_meta3[[f]]  == "fast",1,0)

# 缺失值
all_meta3$Intrauterine_infection[is.na(all_meta3$Intrauterine_infection)]  = "Y"
all_meta3 = all_meta3 %>% filter(!is.na(type))

m.out <- matchit(temp ~ GA_daily + 
                   Natural_delivery + 
                   Feeding + 
                   Gender +
                   Weight + 
                   Intrauterine_infection, 
                 data = all_meta3, method = "nearest", 
                 caliper = 0.2,replace = F)
re = (summary(m.out))

data.frame(re[["sum.matched"]]) -> pms_data
write.csv(pms_data,'pms_data.csv')

library(cobalt)
love.plot(m.out, 
          stats = c("mean.diffs", "var.ratios"),
          abs = TRUE, 
          thresholds = c(m = 0.2, v = 2),
          var.order = "unadjusted")
ggsave("pms_data.pdf",width = 5,height = 3.5)

m.data <- match.data(m.out)

#----------
data = m.data