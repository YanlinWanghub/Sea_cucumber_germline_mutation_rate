library(tidyverse)
library(ggpattern)

dnm <- read_csv("mutation_type.csv",
                col_types = cols(`Sample ID` = col_character()))

region_df <- dnm %>%
  group_by(Pedigree, `Genomic region`) %>%
  summarise(Count = n(), .groups = "drop") %>%
  mutate(
    Pedigree = factor(Pedigree, levels = c("1","2"), labels = c("Pedigree 1","Pedigree 2")),
    `Genomic region` = factor(`Genomic region`,
                              levels = c("Exonic", "Intronic", "Intergenic"))
  )

p_region_count <- ggplot(region_df, aes(x = `Genomic region`, y = Count, fill = Pedigree)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = Count), position = position_dodge(width = 0.8), vjust = -0.25, size = 6.5) +
  scale_fill_manual(values = c("Pedigree 1"="#c82423", "Pedigree 2"="#1f4e96")) +
  scale_y_continuous(limits = c(0, 55), expand = c(0,0)) +
  labs(x = "", y = "Count") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size =13),
    axis.text.y = element_text(size =13),
    axis.title.y = element_text(size =14),
    legend.position = "top",
    plot.margin = unit(c(1.6, 0.8, 0.8, 0.8), "cm")
  )

ggsave("GenomicRegion.pdf", plot = p_region_count, width = 5.2, height = 5.8, device = "pdf")


region_pct_df <- dnm %>%
  group_by(Pedigree, `Genomic region`) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(Pedigree) %>%
  mutate(
    Total = sum(Count),
    Percent = Count / Total * 100
  ) %>%
  ungroup() %>%
  mutate(
    Pedigree = factor(Pedigree, levels = c("1","2"), labels = c("Pedigree 1","Pedigree 2")),
    `Genomic region` = factor(`Genomic region`, levels = c("Exonic", "Intronic", "Intergenic"))
  )

p_region_pct <- ggplot(region_pct_df, aes(x = `Genomic region`, y = Percent, fill = Pedigree)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%", Percent)),
            position = position_dodge(width = 0.8), vjust = -0.25, size = 6.5) +
  scale_fill_manual(values = c("Pedigree 1"="#c82423", "Pedigree 2"="#1f4e96")) +
  scale_y_continuous(limits = c(0, 100), expand = c(0,0), labels = ~paste0(.x,"%")) +
  labs(x = "", y = "Proportion of DNM (%)") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size =13),
    axis.text.y = element_text(size =13),
    axis.title.y = element_text(size =14),
    legend.position = "top",
    plot.margin = unit(c(1.6, 0.8, 0.8, 0.8), "cm")
  )

ggsave("GenomicRegion_percent.pdf", plot = p_region_pct, width = 5.2, height = 5.8, device = "pdf")


dnm_mut <- dnm %>%
  mutate(
    raw_mut = `Mutation type`,
    Mut_class = case_when(
      `Mutation type` %in% c("CpG C>T", "nonCpG C>T") ~ "C>T",
      TRUE ~ `Mutation type`
    ),
    Mut_class = factor(Mut_class,
                       levels = c("C>T", "T>C", "C>A", "C>G", "T>G", "T>A"))
  )

mut_all <- dnm_mut %>%
  group_by(Pedigree, Mut_class, raw_mut) %>%
  summarise(Count = n(), .groups = "drop") %>%
  complete(Pedigree, Mut_class, raw_mut, fill = list(Count = 0)) %>%
  ungroup() %>%
  mutate(
    Pedigree = factor(Pedigree, levels = c("1", "2"),
                      labels = c("Pedigree 1", "Pedigree 2")),
    pattern_type = ifelse(raw_mut == "nonCpG C>T", "stripe", "none"),
    mut_num = as.numeric(Mut_class),
    x_pos = case_when(
      Pedigree == "Pedigree 1" ~ mut_num - 0.22,
      Pedigree == "Pedigree 2" ~ mut_num + 0.22
    )
  )

stack_data <- mut_all %>% filter(Mut_class == "C>T")
dodge_data <- mut_all %>% filter(Mut_class != "C>T")

stack_text_dat <- stack_data %>%
  arrange(Pedigree, raw_mut) %>%
  group_by(Pedigree, x_pos) %>%
  mutate(
    y_cum = cumsum(Count),
    y_mid = y_cum - Count / 2
  ) %>%
  ungroup()

p_count_mix <- ggplot() +
  geom_col_pattern(
    data = stack_data,
    aes(x = x_pos,
        y = Count,
        fill = Pedigree,
        pattern = pattern_type,
        group = interaction(x_pos, Pedigree)),
    color = "black",
    linewidth = 0.25,
    position = position_stack(),
    width = 0.36
  ) +
  geom_col(
    data = dodge_data,
    aes(x = x_pos,
        y = Count,
        fill = Pedigree),
    color = "black",
    linewidth = 0.25,
    width = 0.36
  ) +
  geom_text(
    data = filter(stack_text_dat, Count > 0),
    aes(x = x_pos,
        y = y_mid,
        label = Count),
    size = 6.5
  ) +
  geom_text(
    data = filter(dodge_data, Count > 0),
    aes(x = x_pos,
        y = Count,
        label = Count),
    vjust = -0.3,
    size = 6.5
  ) +
  scale_fill_manual(
    name = "Pedigree",
    values = c("Pedigree 1" = "#c82423",
               "Pedigree 2" = "#1f4e96")
  ) +
  scale_pattern_manual(
    name = "C>T subtype",
    values = c("none" = "none", "stripe" = "stripe"),
    labels = c("CpG C>T", "nonCpG C>T")
  ) +
  scale_y_continuous(limits = c(0, 25), expand = c(0, 0)) +
  scale_x_continuous(breaks = 1:6,
                     labels = levels(mut_all$Mut_class)) +
  labs(x = "Mutation type",
       y = "Count") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 13),
    axis.text.y = element_text(size = 13),
    axis.title.y = element_text(size = 14),
    axis.title.x = element_text(size = 14),
    legend.position = "top",
    plot.margin = unit(c(1.6, 0.8, 0.8, 0.8), "cm")
  )

ggsave("MutationSpectrum_count.pdf",
       plot = p_count_mix,
       width = 6.5,
       height = 5.8,
       device = "pdf")


mut_pct_all <- dnm_mut %>%
  group_by(Pedigree, Mut_class, raw_mut) %>%
  summarise(Count = n(), .groups = "drop") %>%
  complete(Pedigree, Mut_class, raw_mut, fill = list(Count = 0)) %>%
  group_by(Pedigree) %>%
  mutate(
    Total = sum(Count),
    Percent = Count / Total * 100
  ) %>%
  ungroup() %>%
  mutate(
    Pedigree = factor(Pedigree, levels = c("1", "2"),
                      labels = c("Pedigree 1", "Pedigree 2")),
    pattern_type = ifelse(raw_mut == "nonCpG C>T", "stripe", "none"),
    mut_num = as.numeric(Mut_class),
    x_pos = case_when(
      Pedigree == "Pedigree 1" ~ mut_num - 0.22,
      Pedigree == "Pedigree 2" ~ mut_num + 0.22
    )
  )

stack_pct <- mut_pct_all %>% filter(Mut_class == "C>T")
stack_text_dat_pct <- stack_pct %>%
  arrange(Pedigree, raw_mut) %>%
  group_by(Pedigree, x_pos) %>%
  mutate(
    y_cum = cumsum(Percent),
    y_mid = y_cum - Percent / 2
  ) %>%
  ungroup()

dodge_pct <- mut_pct_all %>% filter(Mut_class != "C>T")

p_percent_mix <- ggplot() +
  geom_col_pattern(
    data = stack_pct,
    aes(x = x_pos,
        y = Percent,
        fill = Pedigree,
        pattern = pattern_type,
        group = interaction(x_pos, Pedigree)),
    color = "black",
    linewidth = 0.25,
    position = position_stack(),
    width = 0.36
  ) +
  geom_col(
    data = dodge_pct,
    aes(x = x_pos,
        y = Percent,
        fill = Pedigree),
    color = "black",
    linewidth = 0.25,
    width = 0.36
  ) +
  geom_text(
    data = filter(stack_text_dat_pct, Percent > 0.1),
    aes(x = x_pos,
        y = y_mid,
        label = sprintf("%.1f%%", Percent)),
    size = 6.5
  ) +
  geom_text(
    data = filter(dodge_pct, Percent > 0.1),
    aes(x = x_pos,
        y = Percent,
        label = sprintf("%.1f%%", Percent)),
    vjust = -0.3,
    size = 6.5
  ) +
  scale_fill_manual(
    name = "Pedigree",
    values = c("Pedigree 1" = "#c82423",
               "Pedigree 2" = "#1f4e96")
  ) +
  scale_pattern_manual(
    name = "C>T subtype",
    values = c("none" = "none", "stripe" = "stripe"),
    labels = c("CpG C>T", "nonCpG C>T")
  ) +
  scale_y_continuous(limits = c(0, 50),
                     expand = c(0, 0),
                     labels = ~paste0(.x, "%")) +
  scale_x_continuous(breaks = 1:6,
                     labels = levels(mut_pct_all$Mut_class)) +
  labs(x = "Mutation type",
       y = "Proportion of DNM (%)") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 13),
    axis.text.y = element_text(size = 13),
    axis.title.y = element_text(size = 14),
    axis.title.x = element_text(size = 14),
    legend.position = "top",
    plot.margin = unit(c(1.6, 0.8, 0.8, 0.8), "cm")
  )

ggsave("MutationSpectrum_percent_singlebar_CpG_hatch.pdf",
       plot = p_percent_mix,
       width = 6.5,
       height = 5.8,
       device = "pdf")

