library(tidyverse)

dnm <- read_csv("mutation_type.csv",
                col_types = cols(.default = col_character()))

dnm_event <- dnm %>%
  mutate(site_key = str_c(Chromosome, Position, REF, ALT, sep = ":")) %>%
  group_by(Pedigree, site_key) %>%
  mutate(
    n_ind = n_distinct(`Sample ID`)
  ) %>%
  ungroup() %>%
  mutate(
    share_cat = ifelse(n_ind == 1, "Unique", "Shared"),
    share_cat = factor(share_cat, levels = c("Unique", "Shared"))
  )

summary_df <- dnm_event %>%
  count(Pedigree, share_cat, name = "n_events") %>%
  group_by(Pedigree) %>%
  mutate(pct = n_events / sum(n_events) * 100) %>%
  ungroup()

print(summary_df)

p <- ggplot(summary_df, aes(x = share_cat, y = n_events, fill = Pedigree)) +
  geom_col(position = position_dodge(width = 0.7),
           width = 0.6, color = "black", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%d\n(%.1f%%)", n_events, pct)),
            position = position_dodge(width = 0.7),
            vjust = -0.3, size = 4.2) +
  scale_fill_manual(values = c("1" = "#c82423", "2" = "#1f4e96"),
                    labels = c("Pedigree 1", "Pedigree 2"),
                    name = "Pedigree") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "Site category",
       y = "Number of DNM events") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0, size = 20, face = "bold"),
    axis.text = element_text(size = 13),
    axis.title = element_text(size = 14),
    legend.position = "top"
  )

ggsave("DNM_unique_shared_eventCount.pdf",
       plot = p, width = 6, height = 5, device = "pdf")


site_count_df <- dnm %>%
  mutate(site_key = str_c(Chromosome, Position, REF, ALT, sep = ":")) %>%
  group_by(Pedigree, site_key) %>%
  summarise(
    n_ind = n_distinct(`Sample ID`),
    .groups = "drop"
  )

summary_site <- site_count_df %>%
  count(Pedigree, n_ind, name = "n_sites") %>%
  group_by(Pedigree) %>%
  mutate(pct = n_sites / sum(n_sites)*100) %>%
  ungroup()

all_nind <- c(1,2,3,4,5,6,7,8)
summary_site_complete <- summary_site %>%
  complete(Pedigree, n_ind = all_nind, fill = list(n_sites = 0, pct = 0))

print(summary_site_complete)

p_site_dodge_complete <- ggplot(summary_site_complete, aes(x = n_ind, y = n_sites, fill = Pedigree)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, color = "black", linewidth = 0.25) +
  geom_text(data = filter(summary_site_complete, n_sites>0),
            aes(label = sprintf("%d\n(%.1f%%)", n_sites, pct)),
            position = position_dodge(width = 0.7),
            vjust = -0.3, size = 4.0) +
  scale_fill_manual(values = c("1" = "#c82423", "2" = "#1f4e96"),
                    labels = c("Pedigree 1", "Pedigree 2"),
                    name = "Pedigree") +
  scale_x_continuous(breaks = all_nind) +
  scale_y_continuous(expand = expansion(mult = c(0,0.15))) +
  labs(x = "Number of individuals carrying the site",
       y = "Number of distinct DNM sites") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0, size = 20, face = "bold"),
    axis.text = element_text(size =13),
    axis.title = element_text(size =14),
    legend.position = "top"
  )

ggsave("DNM_site_dist_complete_1to8.pdf", p_site_dodge_complete,
       width = 8, height =5, device = "pdf")


site_count_df <- dnm %>%
  mutate(site_key = str_c(Chromosome, Position, REF, ALT, sep = ":")) %>%
  group_by(Pedigree, site_key) %>%
  summarise(
    n_ind = n_distinct(`Sample ID`),
    .groups = "drop"
  ) %>%
  mutate(
    n_ind_group = case_when(
      n_ind == 1 ~ "1",
      n_ind == 2 ~ "2",
      n_ind == 3 ~ "3",
      n_ind > 3 ~ ">3"
    ),
    n_ind_group = factor(n_ind_group, levels = c("1","2","3",">3"))
  )

summary_site <- site_count_df %>%
  count(Pedigree, n_ind_group, name = "n_sites") %>%
  group_by(Pedigree) %>%
  mutate(pct = n_sites / sum(n_sites)*100) %>%
  ungroup()

all_groups <- factor(c("1","2","3",">3"), levels = c("1","2","3",">3"))
summary_site_complete <- summary_site %>%
  complete(Pedigree, n_ind_group = all_groups, fill = list(n_sites = 0, pct = 0))

p_site_grouped <- ggplot(summary_site_complete, aes(x = n_ind_group, y = n_sites, fill = Pedigree)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, color = "black", linewidth = 0.25) +
  geom_text(data = filter(summary_site_complete, n_sites>0),
            aes(label = sprintf("%d\n(%.1f%%)", n_sites, pct)),
            position = position_dodge(width = 0.7),
            vjust = -0.3, size = 4.0) +
  scale_fill_manual(values = c("1" = "#c82423", "2" = "#1f4e96"),
                    labels = c("Pedigree 1", "Pedigree 2"),
                    name = "Pedigree") +
  scale_y_continuous(expand = expansion(mult = c(0,0.15))) +
  labs(x = "Number of individuals carrying the site",
       y = "Number of distinct DNM sites") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0, size = 20, face = "bold"),
    axis.text = element_text(size =13),
    axis.title = element_text(size =14),
    legend.position = "top"
  )

ggsave("DNM_site_dist_grouped.pdf", p_site_grouped,
       width = 6, height =5, device = "pdf")


