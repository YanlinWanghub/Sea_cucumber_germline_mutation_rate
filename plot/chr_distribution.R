library(tidyverse)
library(patchwork)

chr_len <- tribble(
  ~chrom, ~length,
  "NC_092561.1", 21652200,
  "NC_092562.1", 32564002,
  "NC_092563.1", 31432100,
  "NC_092564.1", 29647521,
  "NC_092565.1", 24479007,
  "NC_092566.1", 18957574,
  "NC_092567.1", 26897543,
  "NC_092568.1", 43016746,
  "NC_092569.1", 37464776,
  "NC_092570.1", 20008199,
  "NC_092571.1", 28441223,
  "NC_092572.1", 34621101,
  "NC_092573.1", 26785162,
  "NC_092574.1", 27981011,
  "NC_092575.1", 29313318,
  "NC_092576.1", 46042199,
  "NC_092577.1", 37207079,
  "NC_092578.1", 20397903,
  "NC_092579.1", 32433329,
  "NC_092580.1", 35493775,
  "NC_092581.1", 21377983,
  "NC_092582.1", 26795855,
  "NC_092583.1", 18212455
) %>%
  mutate(
    chrom = str_trim(chrom),
    len_Mb = length / 1e6
  )

chr_order <- rev(chr_len$chrom)

dnm_raw <- read_tsv("dnm_table.txt")

dnm <- dnm_raw %>%
  separate(Sample, into = c("family_id", "offspring_id"), sep = "-", remove = FALSE) %>%
  mutate(
    family_id = str_trim(family_id),
    Family = case_when(
      family_id == "1" ~ "Family1",
      family_id == "2" ~ "Family2"
    ),
    chromosome = str_trim(chromosome),
    pos_Mb = position / 1e6
  ) %>%
  filter(chromosome %in% chr_order) %>%
  mutate(chromosome = factor(chromosome, levels = chr_order))

dnm_count_family <- dnm %>%
  count(chromosome, Family, name = "n_dnm") %>%
  complete(chromosome, Family, fill = list(n_dnm = 0))

p_left <- ggplot(dnm_count_family, aes(x = n_dnm, y = chromosome, fill = Family)) +
  geom_col(position = position_stack(), width = 0.8) +
  scale_x_reverse() +
  scale_fill_manual(values = c("Family1" = "#6699CC", "Family2" = "#E69F00")) +
  labs(x = "Number of DNMs", y = "") +
  theme_bw() +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    legend.position = "none"
  )

p_right <- ggplot() +
  geom_rect(
    data = chr_len %>% mutate(chrom = factor(chrom, levels = chr_order)),
    aes(xmin = 0, xmax = len_Mb,
        ymin = as.numeric(chrom) - 0.35,
        ymax = as.numeric(chrom) + 0.35),
    fill = "#F2F2F2", color = "black", linewidth = 1
  ) +
  geom_point(
    data = dnm,
    aes(x = pos_Mb, y = chromosome, shape = Family, color = Family),
    size = 2.2, alpha = 0.7
  ) +
  scale_shape_manual(values = c("Family1" = 16, "Family2" = 17)) +
  scale_color_manual(values = c("Family1" = "#6699CC", "Family2" = "#E69F00")) +
  scale_y_discrete(limits = chr_order) +
  labs(x = "Chromosome position (Mb)", y = "") +
  theme_bw() +
  theme(panel.grid = element_blank())

p_final <- p_left + p_right +
  plot_layout(widths = c(1, 4)) +
  theme(legend.position = "right")

ggsave("dnm_chrom_dist.pdf", p_final, width = 10, height = 6)

