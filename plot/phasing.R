library(tidyverse)

dnm <- read_csv("mutation.csv",
                col_types = cols(`Sample ID` = col_character()))

poo_df <- dnm %>%
  group_by(Pedigree, `Parent of origin`) %>%
  summarise(Count = n(), .groups = "drop") %>%
  mutate(
    Origin = case_when(
      `Parent of origin` == "M" ~ "Maternal",
      `Parent of origin` == "P" ~ "Paternal",
      `Parent of origin` == "U" ~ "Unphased"
    ),
    Origin = factor(Origin, levels = c("Maternal", "Paternal", "Unphased")),
    Pedigree = factor(Pedigree, levels = c("1","2"), labels = c("Pedigree 1","Pedigree 2"))
  )

p <- ggplot(poo_df, aes(x = Origin, y = Count, fill = Pedigree)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = Count), position = position_dodge(width = 0.8), vjust = -0.25, size = 6.5) +
  scale_fill_manual(values = c("Pedigree 1"="#c82423", "Pedigree 2"="#1f4e96")) +
  scale_y_continuous(limits = c(0, 55), expand = c(0,0)) +
  labs(x = "", y = "Count") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0, size = 20, face="bold"),
    axis.text.x = element_text(angle = 0, hjust = 1, size =13),
    axis.text.y = element_text(size =13),
    axis.title.y = element_text(size =14),
    legend.position = "top",
    plot.margin = unit(c(1.6, 0.8, 0.8, 0.8), "cm")
  )

ggsave("Phasing.pdf", plot = p, width = 6, height = 6, device = "pdf")

