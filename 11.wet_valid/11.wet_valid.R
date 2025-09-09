require(readxl)
setwd("../28.Poilt_metagenome/")
rm(list = ls())
colpal=readRDS("../colpal.rds")
data <- read_excel("huidi.xlsx", sheet = "Poilt")

table(data$Patient_ID,data$group)

require(rstatix)

data  %>% 
  filter(adjust_time >= -2) %>%
  mutate(on = case_when(
    adjust_time > 14 ~ "after",
    adjust_time >= 0 ~ "during",
    adjust_time < 0 ~ "before"
  )) %>%
  group_by(on) %>% 
  wilcox_test(deltaOD635 ~ group) %>%
  mutate(stars = case_when(
    p <= 0.001 ~ "***", # p值 ≤ 0.001 添加 ***
    p <= 0.01  ~ "**",  # p值 ≤ 0.01 添加 **
    p <= 0.05  ~ "*",   # p值 ≤ 0.05 添加 *
    TRUE       ~ "ns"     # 其他情况不添加星号
  )) -> test.data

write.csv(test.data,"f6o_test.csv")


err_data_summary <- data %>%
  filter(adjust_time <= 14 & adjust_time >= -2) %>%
  group_by(group,adjust_time) %>%
  summarise(
    mean_n = mean(deltaOD635, na.rm = TRUE),
    sem_n = sd(deltaOD635, na.rm = TRUE) / sqrt(n())
  )


ggplot(data %>% dplyr::filter(adjust_time <= 14 & adjust_time >= -2)) +
  geom_point(aes(color = group,x = adjust_time,y = deltaOD635),size = 3)+
  geom_smooth(aes(x = adjust_time,y = deltaOD635,
                  fill = group,color = group),span = 0.8)+
  scale_fill_manual(values = c("con" = "#F4C573","interv" = "#49c8cb"))+
  scale_color_manual(values = c("con" = "#F4C573","interv" = "#49c8cb"))+
  theme_prism(base_size = 20,base_fontface = "plain",
              base_line_size = 0.5)+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
  scale_y_continuous(
    breaks = seq(0, 2.5, 0.3),
    guide = "prism_offset"
  )+ 
  scale_x_continuous(
    breaks = seq(-10, 22, 2),
    guide = "prism_offset"
  )+ 
  labs(y = "NOD2 activation (OD value)",
       x = "Days relative to intervention")+
  coord_cartesian(xlim = c(-2,14))
ggsave("nod2_dol_smooth.pdf",width = 8.5,height = 6)


# Instrain------------
inst = read_tsv("instrain_output.xls")
inst$sample = sub("_vs_DSM17938_genome_info.tsv","",inst$sample)

data_plot = data %>% dplyr::filter(adjust_time <= 14 & adjust_time >= -2)

inst$sample %in% data_plot$Sample_ID
 
inst %>% 
  mutate(Negative.log.SNS = 
           case_when(SNS_count == 0 ~ 7,
                     SNS_count != 0 ~ -log10(SNS_count/length))) %>%
  mutate(Negative.log.breadth = 
           case_when(breadth == 1 ~ 7,
                     breadth != 0 ~ -log10(1-breadth))) %>%
  mutate(SNS_ratio = SNS_count/length) %>%
  select(sample,
         Negative.log.breadth,
         Negative.log.SNS,
         popANI_reference,
         breadth,
         SNS_ratio,
         SNS_count) -> inst_sum

meta %>% 
  inner_join(inst_sum,by = c("Sample_ID" = "sample")) -> inst_plot

ggplot(inst_plot %>% 
         filter(adjust_time <= 14 & adjust_time >= -2) %>%
         mutate(DSM = case_when(popANI_reference >= 0.999 ~ "Yes",
                                popANI_reference < 0.999 ~ "No")))+
  geom_point(aes(x = Negative.log.SNS,
                 y = Negative.log.breadth,
                 fill = Group,color = DSM),shape = 21,size = 3)+
  scale_fill_manual(values = c("Untreated Control" = "#F4C573","Probiotic Intervention" = "#49c8cb"))+
  scale_color_manual(values = c("Yes" = "red","No" = "white"))+
  theme_prism(base_size = 20,base_fontface = "plain",
              base_line_size = 0.5) +
  theme(axis.text.x = element_text(vjust = 1,hjust = 1))+
  scale_y_continuous(
    breaks = seq(0, 7, 1),
  )+ 
  scale_x_continuous(
    breaks = seq(0, 7, 1),
  )+ 
  coord_cartesian(xlim = c(4,7))+
  labs(y = "-log10(1-Breadth)",
       x = "-log10(SNS Rate)")
ggsave("instarin.pdf",width = 8,height = 5.5)

inst_plot %>% 
  filter(adjust_time <= 14 & adjust_time >= -2) %>%
  mutate(DSM = case_when(popANI_reference >= 0.999 ~ "Yes",
                         popANI_reference < 0.999 ~ "No")) %>%
  mutate(on = case_when(
    adjust_time > 14 ~ "after",
    adjust_time >= 0 ~ "during",
    adjust_time < 0 ~ "before"
  )) -> inst_plot2

ggplot(inst_plot2)+
  geom_point(aes(x = adjust_time,y = -log(1-popANI_reference),color = Group))+
  geom_hline(yintercept = -log(1-0.95))+
  geom_hline(yintercept = -log(1-0.9))+
  geom_hline(yintercept = -log(1-0.98))+
  geom_hline(yintercept = -log(1-0.99))+
  geom_hline(yintercept = -log(1-0.999))+
  geom_hline(yintercept = -log(1-0.9999))+
  geom_hline(yintercept = -log(1-0.99999))+
  geom_hline(yintercept = -log(1-0.999999))+
  geom_hline(yintercept = -log(1-0.9999999))+
  scale_color_manual(values = c("Untreated Control" = "#F4C573","Probiotic Intervention" = "#49c8cb"))+
  theme_prism(base_size = 20,base_fontface = "plain",
              base_line_size = 0.5) +
  theme(axis.text.x = element_text(vjust = 1,hjust = 1))+
  labs(y = "-log10(1-ANI)",
       x = "Days relative to intervention") ->p2

ggsave(plot = p2,"instarin2.pdf",width = 8,height = 5.5)

data.frame(table(inst_plot2$Group,inst_plot2$DSM,inst_plot2$on)) ->  pro_rdata

ggplot(pro_rdata %>% filter(Var2 == "Yes"),
       aes(x = Var1,y = Freq,fill = Var1))+
  geom_col(width = 0.4)+
  facet_wrap(".~Var3")+
  scale_fill_manual(values = c("Untreated Control" = "#F4C573","Probiotic Intervention" = "#49c8cb"))+
  theme_prism(base_size = 20,base_fontface = "plain",
              base_line_size = 0.5) +
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
  labs(y = "Sample Number",
       x = "") -> p1
require(patchwork)
p2+p1
ggsave("instarin3.pdf",width =16,height = 8)
