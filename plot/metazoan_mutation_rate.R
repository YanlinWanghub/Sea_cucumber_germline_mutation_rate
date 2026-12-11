library(tidyverse)

df <- read_csv("mutation_table.csv")

plot_df <- df %>%
  mutate(
    mu_mean = MutationRateMean * 1e9,
    mu_lower = MutationRateLower95CI * 1e9,
    mu_upper = MutationRateUpper95CI * 1e9
  ) %>%
  mutate(
    mu_lower = ifelse(is.na(mu_lower), mu_mean, mu_lower),
    mu_upper = ifelse(is.na(mu_upper), mu_mean, mu_upper)
  ) %>%
  mutate(ScientificName = factor(ScientificName, levels = rev(unique(ScientificName))))

p <- ggplot(plot_df, aes(x = mu_mean, y = ScientificName, color = OrganismalClassification)) +
  geom_errorbarh(aes(xmin = mu_lower, xmax = mu_upper), height = 0.8, linewidth = 0.5) +
  geom_point(shape = 15, size = 2.2) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
  labs(
    x = "Mutation rate per site per generation (×10⁻⁹)",
    y = NULL,
    color = "Taxonomic group"
  ) +
  scale_color_manual(values = c(
    "Fishes" = "#E64B35",
    "Reptiles" = "#4DBBD5",
    "Birds" = "#F39C12",
    "Non-Primate mammals" = "#91CF60",
    "Primates" = "#40AD69",
    "Echinoderms" = "#374E9F",
    "Arthropods" = "#9467bd",
    "Nematodes" = "#8c564b",
    "Molluscs" = "#e327c1",
    "Amphioxus" = "#B8A98F"
  )) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 8, face = "italic"),
    axis.text.x = element_text(size = 9),
    axis.title.x = element_text(size = 10),
    panel.grid.major.y = element_blank(),
    legend.position = "none"
  )

ggsave("mutation_rate_plot_1e9.pdf", p, width = 7, height = 14, dpi = 300)

