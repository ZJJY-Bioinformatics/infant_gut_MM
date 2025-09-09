require(tidyverse)
require(ggstatsplot)
library(mediation)
library(tidyverse)
library(lmerTest)
library(broom.mixed)

set.seed(123)
rm(list = ls())

medi_result = data.frame()

iv_fct_name = "Antibiotics_Duration_2w"
mv_fct_name = "slope"
dv_fct_name = "Sepsis_style"

cor_iv_mv = cor.test(m[[iv_fct_name]],m[[mv_fct_name]],method = "spearman")[["estimate"]][["rho"]]
p_iv_mv = cor.test(m[[iv_fct_name]],m[[mv_fct_name]],method = "spearman")[["p.value"]]
cor_mv_dv = cor.test(m[[mv_fct_name]],m[[dv_fct_name]],method = "spearman")[["estimate"]][["rho"]]
p_mv_dv = cor.test(m[[mv_fct_name]],m[[dv_fct_name]],method = "spearman")[["p.value"]]


mData <- m[,c(iv_fct_name,mv_fct_name,dv_fct_name)] 

colnames(mData)[1]=iv_fct_name
colnames(mData)[2]=mv_fct_name
colnames(mData)[3]=dv_fct_name
colnames(mData) = gsub(" ","_",colnames(mData))
colnames(mData) = gsub("^\\d-","",colnames(mData))
colnames(mData) = make.names(colnames(mData))

id = colnames(mData)

iv = id[1]
mv = id[2]
dv = id[3]

set.seed("20240131")

fitM = lm(as.formula(paste(mv,"~",iv)), data = mData)
fitY <- lm(as.formula(paste(dv,"~",iv,"+",mv)), data=mData)


fitMedBoot <- mediate(fitM, fitY, boot=TRUE, sims=999, treat=iv, mediator=mv)
summary(fitMedBoot)-> summ_fit
summ_fit

fit1 = lm(as.formula(paste(mv,"~",dv)), data = mData)
fit2 = lm(as.formula(paste(iv,"~",mv)), data = mData)
fit3 = lm(as.formula(paste(iv,"~",dv)), data = mData)
