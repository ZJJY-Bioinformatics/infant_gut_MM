xbox::chdir("../5.slope_diversity")
rm(list = ls())
library(tidyverse)
library(vegan)

normal_data =  read.csv("../1.data_tidy/vmt_infant_stools_A.sum.csv",row.names = 1)
normal_data$Age_DOL= as.numeric(sub(".*\\.BSD","",normal_data$SampleID))

normal_data = normal_data %>%
  rename("Sample_ID" = "SampleID")

all_data = bind_rows(all_data,normal_data1)

all_data %>% mutate(
  Age_Group = case_when(
    Age_DOL <= 3 ~ "0d-3d",
    Age_DOL <= 7 ~ "4d-7d",
    Age_DOL <= 14 ~ "8d-14d",
    Age_DOL <= 21 ~ "15d-21d",
    Age_DOL <= 28 ~ "22d-28d",
    Age_DOL <= 35 ~ "29d-35d",
    Age_DOL >= 36 ~ "36d-42d",
  )
) -> all_data

meio.mdf <- as.matrix.data.frame(all_data[,2:48])
rownames(meio.mdf) <- all_data$Sample_ID
meio.mdf[meio.mdf < 0.00001] = 0.00001
require(reshape2)
meio.bray <- vegdist(meio.mdf, method = "bray")
meio_bray_b = melt(as.matrix(meio.bray))
meio_bray_b =  meio_bray_b %>% filter(Var1!=Var2)
meio_bray_b = meio_bray_b %>% left_join(all_data %>% select("Sample_ID","type","Age_Group"),by = c("Var1" = "Sample_ID"))
meio_bray_b = meio_bray_b %>% left_join(all_data %>% select("Sample_ID","type","Age_Group"),by = c("Var2" = "Sample_ID"))

meio_bray_b %>% 
  filter(Var1 != Var2) %>%
  filter(Age_Group.x == Age_Group.y) %>%
  filter(type.x == "Control"& type.y %in% c("fast","slow")) %>%
  filter(!is.na(value)) %>%
  select(type.y,value,Age_Group.y) %>%
  rename("target"="type.y","dis" = "value","time"="Age_Group.y") %>%
  mutate(method = "Bray–Curtis") -> mdplot_b

meio.bray_k <- vegdist(meio.mdf, method = "kulczynski")
meio_bray_k = melt(as.matrix(meio.bray_k))
meio_bray_k =  meio_bray_k %>% filter(Var1!=Var2)
meio_bray_k = meio_bray_k %>% left_join(all_data %>% select("Sample_ID","type","Age_Group"),by = c("Var1" = "Sample_ID"))
meio_bray_k = meio_bray_k %>% left_join(all_data %>% select("Sample_ID","type","Age_Group"),by = c("Var2" = "Sample_ID"))

meio_bray_k %>% 
  filter(Var1 != Var2) %>%
  filter(Age_Group.x == Age_Group.y) %>%
  filter(type.x == "Control"& type.y %in% c("fast","slow")) %>%
  filter(!is.na(value)) %>%
  select(type.y,value,Age_Group.y) %>%
  rename("target"="type.y","dis" = "value","time"="Age_Group.y") %>%
  mutate(method = "kulczynski") -> mdplot_k

library(phyloseq)
library(reshape2)
physeq = readRDS("../1.data_tidy/phylose.rds")
W.unifrac = readRDS("weight.unifrac_distance.rds")
meio_bray_wu = melt(as.matrix(W.unifrac))
meio_bray_wu =  meio_bray_wu %>% filter(Var1!=Var2)
meio_bray_wu = meio_bray_wu %>% left_join(all_data %>% select("Sample_ID","type","Age_Group"),by = c("Var1" = "Sample_ID"))
meio_bray_wu = meio_bray_wu %>% left_join(all_data %>% select("Sample_ID","type","Age_Group"),by = c("Var2" = "Sample_ID"))

meio_bray_wu %>% 
  filter(Var1 != Var2) %>%
  filter(Age_Group.x == Age_Group.y) %>%
  filter(type.x == "Control"& type.y %in% c("fast","slow")) %>%
  filter(!is.na(value)) %>%
  select(type.y,value,Age_Group.y) %>%
  rename("target"="type.y","dis" = "value","time"="Age_Group.y") %>%
  mutate(method = "weight Unifrac") -> mdplot_w

U.unifrac = readRDS("unweight.unifrac_distance.rds")
meio_bray_uu = melt(as.matrix(U.unifrac))
meio_bray_uu =  meio_bray_uu %>% filter(Var1!=Var2)
meio_bray_uu = meio_bray_uu %>% left_join(all_data %>% select("Sample_ID","type","Age_Group"),by = c("Var1" = "Sample_ID"))
meio_bray_uu = meio_bray_uu %>% left_join(all_data %>% select("Sample_ID","type","Age_Group"),by = c("Var2" = "Sample_ID"))

meio_bray_uu %>% 
  filter(Var1 != Var2) %>%
  filter(Age_Group.x == Age_Group.y) %>%
  filter(type.x == "Control"& type.y %in% c("fast","slow")) %>%
  filter(!is.na(value)) %>%
  select(type.y,value,Age_Group.y) %>%
  rename("target"="type.y","dis" = "value","time"="Age_Group.y") %>%
  mutate(method = "Unweight Unifrac") -> mdplot_u

mdplot  = bind_rows(mdplot_b,mdplot_k,mdplot_w,mdplot_u)

unique(mdplot$time)
mdplot$time = factor(mdplot$time,levels = c("0d-3d","4d-7d","29d-35d","36d-42d"))