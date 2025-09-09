require(tidyverse)
require(ggprism)
require(rstatix)
setwd("./13.Pilot_metagenome/")
rm(list = ls())
meta = read_csv("./meta_poilt_metagenome.csv")

# DL-endo profile--------------
dl_exp = read_tsv("NOD2.shortbred.count.txt")
mnod = dl_exp
nod_info = read_csv("../DLendo_class_new.csv")
mnod_sum = data.frame(mnod[,1],apply(mnod[,-1],1,sum))
colnames(mnod_sum) = c("ID","sum")

mnod_sum %>% slice_max(order_by = sum,n = 10) %>% pull(ID) -> top10
mnod_top10 = mnod %>% filter(Family %in% top10)
mnod_top10 %>% sjmisc::rotate_df(rn = "Family",cn = T) -> mnod_top10
colnames(mnod_top10)[1] = "Sample_ID"
mnod_top10$Others = apply(mnod[,-1],2,sum) - apply(mnod_top10[,-1],1,sum)

top10_data = mnod_top10 %>% left_join(meta,by = "Sample_ID") %>%
  mutate(on = case_when(
    adjust_time >= 0 ~ "during",
    adjust_time < 0 ~ "before"
  )) %>% 
  select(Sample_ID,top10,Group,on)

dodge_pdata = top10_data %>% 
  pivot_longer(-c(Sample_ID,Group,on), values_to = "Abundance", names_to = "Bac")


dodge_pdata_pc1c2 <- dodge_pdata %>%
  group_by(Group,Bac,on) %>%
  summarise(Abundance = mean(Abundance))

# lr dl---------------
dl_exp %>% 
  filter(Family %in% c("WP_003669787","WP_003671744","WP_003670888","WP_003670601")) %>%
  summarise(across(-Family, sum)) %>% 
  xbox::t_dat() %>% as.data.frame()-> dl_exp

dl_exp$Sample_ID = rownames(dl_exp)
colnames(dl_exp) = c("DLendo","Sample_ID")
meta %>% 
  inner_join(dl_exp,by = "Sample_ID") -> dl_plot

dl_plot$DLendo = as.numeric(dl_plot$DLendo)

dl_plot  %>%
  mutate(on = case_when(
    adjust_time >= 0 ~ "during",
    adjust_time < 0 ~ "before"
  )) %>%
  group_by(on) %>% 
  wilcox_test(DLendo ~ Group) %>%
  mutate(stars = case_when(
    p <= 0.001 ~ "***", 
    p <= 0.01  ~ "**",  
    p <= 0.05  ~ "*",   
    TRUE       ~ "ns"  
  )) -> test.data

write.csv(test.data,"DL_exp.test.csv")


ggplot(dl_plot  %>% 
    
         mutate(on = case_when(
           adjust_time > 14 ~ "after",
           adjust_time >= 0 ~ "during",
           adjust_time < 0 ~ "before"
         )))+
  geom_boxplot(aes(x = on, y = DLendo,fill = Group))+
  scale_fill_manual(values = c("Untreated Control" = "#F4C573","Probiotic Intervention" = "#49c8cb"))+
  scale_color_manual(values = c("Untreated Control" = "#F4C573","Probiotic Intervention" = "#49c8cb"))+
  theme_prism(base_size = 20,base_fontface = "plain",
              base_line_size = 0.5) +
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
  labs(y = "RPKM of DL-endopeptidasefrom\n(from L.reuteri DSM 17938)",
       x = "Days relative to intervention")
ggsave("DL_exp_boxplot.pdf",width = 11,height = 6)


ggplot(dl_plot 
       %>% filter(adjust_time <= 14 & adjust_time >= -2)
) +
  geom_jitter(aes(color = Group,x = adjust_time,y = DLendo),size = 3)+
  geom_smooth(aes(x = adjust_time,y = DLendo,
                  fill = Group,color = Group),span = 0.9)+
  scale_fill_manual(values = c("Untreated Control" = "#F4C573","Probiotic Intervention" = "#49c8cb"))+
  scale_color_manual(values = c("Untreated Control" = "#F4C573","Probiotic Intervention" = "#49c8cb"))+
  theme_prism(base_size = 20,base_fontface = "plain",
              base_line_size = 0.5) +
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
  scale_x_continuous(
    breaks = seq(-10, 22, 2),
    guide = "prism_offset"
  )+ 
  labs(y = "RPKM of DL-endopeptidasefrom\n(from L.reuteri DSM 17938)",
       x = "Days relative to intervention")+
  coord_cartesian(xlim = c(-2,14))
ggsave("DL_exp.pdf",width = 11,height = 6)