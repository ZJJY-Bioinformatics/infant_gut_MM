xbox::chdir("../14.abs_abundance_poilt")
require(tidyverse)
require(ggprism)

rm(list = ls())
meta = read.csv("../28.Poilt_metagenome/meta_poilt_metagenome.csv",
                row.names = 1)


# DSM17938-------
dsm_exp = read_csv("Q2286.csv")

setdiff(dsm_exp$Sample_ID,meta$Sample_ID)
setdiff(meta$Sample_ID,dsm_exp$Sample_ID)

dsm_exp = dsm_exp %>% left_join(meta,by = "Sample_ID")


ggplot(dsm_exp) +
  geom_jitter(aes(color = Group,x = adjust_time,y = `Concentration (copies/mL)`),size = 3)+
  geom_smooth(aes(x = adjust_time,y = `Concentration (copies/?L)`,
                  fill = Group,color = Group),span = 1)+
  scale_fill_manual(values = c("Untreated Control" = "#F4C573","Probiotic Intervention" = "#49c8cb"))+
  scale_color_manual(values = c("Untreated Control" = "#F4C573","Probiotic Intervention" = "#49c8cb"))+
  ggprism::theme_prism(base_size = 20,base_fontface = "plain",
              base_line_size = 0.5) +
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
  scale_x_continuous(
    breaks = seq(-10, 22, 2),
    guide = "prism_offset"
  )+ 
  labs(y = "Absolute abundance of L. reuteri DSM 17938\n(copies/uL)",
       x = "Days relative to intervention")+
  coord_cartesian(xlim = c(-2,14))
ggsave("ab_DSM17938_exp.pdf",width = 11,height = 6)
