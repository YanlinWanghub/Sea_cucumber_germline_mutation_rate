library(tidyverse)
library(ggsignif)

fam1_mu <- c(1.7732E-09, 8.9058E-09, 7.0738E-09, 3.5457E-09, 7.1050E-09,
             1.7700E-09, 0.0000E+00, 3.5350E-09, 5.3128E-09, 1.7720E-09,
             1.7555E-09, 0.0000E+00, 0.0000E+00, 3.5672E-09, 0.0000E+00,
             0.0000E+00, 2.1427E-09, 1.7632E-09, 0.0000E+00, 3.5480E-09)

fam2_mu <- c(8.8073E-09, 3.6718E-09, 1.7702E-09, 1.0641E-08, 8.9085E-09,
             5.3188E-09, 1.0609E-08, 5.2881E-09, 1.7674E-09, 8.9153E-09,
             5.2842E-09, 3.5369E-09, 5.3276E-09, 5.3351E-09, 1.2409E-08,
             5.3132E-09, 1.0573E-08, 5.3004E-09, 5.2959E-09, 7.0815E-09)

df_long <- bind_rows(
  tibble(family = "Fam1", mu = fam1_mu),
  tibble(family = "Fam2", mu = fam2_mu)
) %>% mutate(mu_plot = mu / 1e-9)

wt_ranksum <- wilcox.test(mu ~ family, data = df_long, exact = FALSE)
p_val <- wt_ranksum$p.value

sig_label <- case_when(
  p_val < 0.001 ~ "***",
  p_val < 0.01 ~ "**",
  p_val < 0.05 ~ "*",
  TRUE ~ "NS"
)

col_fam <- c("Fam1"="#C4624C", "Fam2"="#426A90")

p <- ggplot(df_long, aes(x = family, y = mu_plot, fill = family)) +
  geom_violin(width = 0.6, alpha = 0.8, adjust = 1) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fatten = 3) +
  geom_jitter(width = 0.2, size = 2, color = "#333333", alpha = 0.7) +
  geom_hline(yintercept = 4.62, color = "red", linetype = "dashed", linewidth = 1) +
  scale_fill_manual(values = col_fam) +
  labs(
    x = "Families",
    y = expression(Mutation~rate~(mu / 10^-9))
  ) +
  geom_signif(
    comparisons = list(c("Fam1", "Fam2")),
    annotations = sig_label,
    y_position = 15,
    textsize = 4
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0, size = 16, face = "bold"),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 13)
  )

p
ggsave("mutation_rate_violin_Fam1_Fam2.pdf", p, width = 5, height = 5, dpi = 300)

