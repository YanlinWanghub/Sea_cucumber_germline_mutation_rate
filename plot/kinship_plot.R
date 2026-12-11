library(ggplot2)
library(tidyr)

id_df <- read.table(
  "Family1_2_king.king.id",
  skip = 1,
  col.names = c("FID", "IID"),
  stringsAsFactors = FALSE
)
orig_sample_order <- id_df$IID
n <- length(orig_sample_order)

kin_vals <- scan("Family1_2_king.king")
if (length(kin_vals) != n * n) {
  stop("Kinship vector length does not match sample count.")
}
kin_mat <- matrix(kin_vals, nrow = n, ncol = n, byrow = TRUE)
rownames(kin_mat) <- orig_sample_order
colnames(kin_mat) <- orig_sample_order

new_sample_order <- c(
  "F1","M1","1-1","1-2","1-3","1-4","1-5","1-6","1-7","1-8","1-9","1-10",
  "1-11","1-12","1-13","1-14","1-15","1-16","1-17","1-18","1-19","1-20",
  "F2","M2","2-1","2-2","2-3","2-4","2-5","2-6","2-7","2-8","2-9","2-10",
  "2-11","2-12","2-13","2-14","2-15","2-16","2-17","2-18","2-19","2-20")

stopifnot(all(new_sample_order %in% rownames(kin_mat)))
stopifnot(length(new_sample_order) == length(unique(new_sample_order)))

kin_mat_reord <- kin_mat[new_sample_order, new_sample_order]

kin_long <- as.data.frame(kin_mat_reord, check.names = FALSE)
kin_long$Row <- new_sample_order
kin_long <- pivot_longer(
  kin_long,
  cols = -Row,
  names_to = "Column",
  values_to = "Kinship"
)
kin_long$Row <- factor(kin_long$Row, levels = new_sample_order)
kin_long$Column <- factor(kin_long$Column, levels = new_sample_order)

ggplot(kin_long, aes(x = Column, y = Row, fill = Kinship)) +
  geom_tile(color = "gray80", linewidth = 0.2) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0.125,
    limits = c(-0.05, 0.5),
    name = "Kinship"
  ) +
  geom_vline(xintercept = 22.5, color = "black", linewidth = 0.4) +
  geom_hline(yintercept = 22.5, color = "black", linewidth = 0.4) +
  labs(title = "Kinship Matrix (KING)") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 14),
    legend.position = "right"
  )

ggsave("kinship_heatmap.pdf", p, width = 9, height = 9, dpi = 300)
