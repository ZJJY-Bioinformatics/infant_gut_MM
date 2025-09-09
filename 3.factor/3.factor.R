xbox::chdir("../3.factor")
require(tidyverse)
require(ggstatsplot)
library(lme4)
library(tidyverse)
library(lmerTest)
library(broom.mixed)
rm(list = ls())

glm_model <- glm(trend_cluster ~ 
                   Antibiotics_Duration_2w+
                   Natural_delivery + 
                   Gender + 
                   Feeding+
                   PE+
                   Weight+
                   GA_daily+
                   Intrauterine_infection+
                   cohort, data = df,family = "binomial")

summary_glm <- summary(glm_model)
summary_glm = tidy(glm_model)
summary_glm = summary_glm %>% mutate(OR = exp(estimate))

write.csv(summary_glm,"glm_mix_mutivar_stat_addALL.csv")

require(ggcor)
quickcor(df[,c(4,6,7,12,13,14,15,16,20,21,22)],cor.test = TRUE, use = "complete.obs",) +
  geom_square(data = get_data(type = "lower", show.diag = FALSE)) +
  geom_mark(data = get_data(type = "upper", show.diag = FALSE), size = 2.5) +
  geom_abline(slope = -1, intercept = 12)+
  scale_fill_gradient2(low = "#41ab5d",mid = "#f1fb67",high = "#e4007c") ->cordata

ggsave(plot = cordata,"mutivar_cor_spearman.pdf",width = 8,height = 6)

write.csv(cordata[["data"]],"mutivar_cor_spearman.csv")

require(car)
fit <- lm(Sepsis_styleLOS ~ ., data = as.data.frame(df_m_numeric))
vif_values <- vif(fit)
write.csv(vif_values,"mutivar_vif_matrix.csv")

library(phyloseq)
require(microbiomeutilities)
require(ggpubr)
require(microbiome)
require(vegan)

meio.mdf <- as.matrix.data.frame(otu_exp1)
rownames(meio.mdf) <- rownames(otu_exp1)
meio.mdf_clean <- meio.mdf[rowSums(meio.mdf) != 0, ]
arg_distance <- vegdist(meio.mdf_clean, method = "bray")

s_id = attributes(arg_distance)$Labels
results=NULL

for(i in colnames(phe)){
  adonis_re <- tryCatch(
    {
      adonis(arg_distance ~ phe[s_id, ][[i]], permutations = 1000, na.action = na.omit)
    },
    error = function(e) {
      message(paste("Error occurred in adonis3 function for column", i, ":", e))
      return(NULL)
    }
  )
  
  if (!is.null(adonis_re)) {
    summary(adonis_re)
    rownames(adonis_re)[1] = i
    results <- rbind(results, adonis_re[1, ])
  }
}



