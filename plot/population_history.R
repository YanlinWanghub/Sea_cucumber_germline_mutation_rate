library(data.table)

mu <- 4.64e-9
gen <- 2.5

pop_list <- list(
  c("BCD", "LS2"),
  c("NHC", "DZD"),
  c("LGD", "LZ"),
  c("LSD", "RZ")
)

col_main_all <- c(
  "#C0392B",
  "#2F6FB5",
  "#2E8B57",
  "#7B4FBA",
  "#E67E22",
  "#17A589",
  "#8B4513",
  "#CB43B0"
)

col_boot_all <- c(
  "#E2A8A1",
  "#A7C4E0",
  "#A7D3B4",
  "#C9B1E4",
  "#F3C898",
  "#9CDBD1",
  "#C6A589",
  "#E5A9DC"
)

read_main <- function(pop_vec) {
  out <- list()
  for (p in pop_vec) {
    fn <- paste0(p, "_main.final.txt")
    d <- fread(fn, header = TRUE)
    d <- d[left_time_boundary > 0]
    out[[p]] <- d
  }
  return(out)
}

read_boot <- function(pop_vec) {
  out <- list()
  for (p in pop_vec) {
    pat <- paste0("^", p, "_boot_[0-9]+_result\\.final\\.txt$")
    boot_files <- list.files(pattern = pat)
    out[[p]] <- boot_files
  }
  return(out)
}

plot_smc_group <- function(pop_vec, c_main, c_boot, title_text = "") {
  main_list <- read_main(pop_vec)
  boot_list <- read_boot(pop_vec)
  
  xlim <- c(1e3, 2e7)
  ylim <- c(0, 450000)
  
  plot(
    x = NULL,
    y = NULL,
    log = "x",
    ylim = ylim,
    xlim = xlim,
    type = "n",
    xlab = "Years before present (log)",
    ylab = "Effective population size (Ne)",
    xaxt = "n",
    yaxt = "n",
    main = title_text,
    cex.lab = 1.15,
    cex.main = 1.15
  )
  
  major_at <- c(1e3, 1e4, 1e5, 1e6, 1e7)
  major_lab <- c("1 kya", "10 kya", "100 kya", "1 mya", "10 mya")
  axis(side = 1, at = major_at, labels = major_lab, lwd = 1.2, cex.axis = 1.15)
  
  log_minor_ticks <- function(at_major) {
    for (m in at_major) {
      minor_at <- m * 2:9
      axis(side = 1, at = minor_at, labels = NA, tcl = -0.25, lwd = 0.7)
    }
  }
  log_minor_ticks(major_at)
  
  y_ticks <- c(100000, 200000, 300000, 400000)
  y_labels <- c("100000", "200000", "300000", "400000")
  axis(side = 2, at = y_ticks, labels = y_labels, lwd = 1.2, cex.axis = 1.15)
  
  for (i in seq_along(pop_vec)) {
    p <- pop_vec[i]
    c_b <- c_boot[i]
    c_m <- c_main[i]
    d_main <- main_list[[p]]
    bf <- boot_list[[p]]
    
    for (f in bf) {
      db <- fread(f, header = TRUE)
      db <- db[left_time_boundary > 0]
      lines(
        db$left_time_boundary / mu * gen,
        (1 / db$lambda) / (2 * mu),
        type = "s",
        col = c_b,
        lwd = 1.1
      )
    }
    
    lines(
      d_main$left_time_boundary / mu * gen,
      (1 / d_main$lambda) / (2 * mu),
      type = "s",
      col = c_m,
      lwd = 2.5
    )
  }
  
  legend_labels <- c()
  legend_col    <- c()
  legend_lwd    <- c()
  
  for (i in seq_along(pop_vec)) {
    legend_labels <- c(legend_labels, pop_vec[i])
    legend_col    <- c(legend_col,    c_main[i])
    legend_lwd    <- c(legend_lwd,    2.5)
    
    legend_labels <- c(legend_labels, paste0(pop_vec[i], " bootstrap"))
    legend_col    <- c(legend_col,    c_boot[i])
    legend_lwd    <- c(legend_lwd,    1.1)
  }
  
  legend(
    "topleft",
    legend = legend_labels,
    col = legend_col,
    lwd = legend_lwd,
    bty = "n",
    cex = 0.95,
    ncol = 1,
    x.intersp = 1.0,
    y.intersp = 1.1
  )
}

pdf("population_history_4panel.pdf", width = 12, height = 10)
par(mfrow = c(2, 2), mar = c(4.8, 4.2, 2.4, 1.8))

plot_smc_group(pop_list[[1]], col_main_all[1:2], col_boot_all[1:2], title_text = "BCD & LS2")
plot_smc_group(pop_list[[2]], col_main_all[3:4], col_boot_all[3:4], title_text = "NHC & DZD")
plot_smc_group(pop_list[[3]], col_main_all[5:6], col_boot_all[5:6], title_text = "LGD & LZ")
plot_smc_group(pop_list[[4]], col_main_all[7:8], col_boot_all[7:8], title_text = "LSD & RZ")

dev.off()

