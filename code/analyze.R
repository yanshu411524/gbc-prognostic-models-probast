# Meta-analysis of discrimination (C-index / AUC) for prognostic models of
# gallbladder cancer after curative-intent resection.
#
# Reproduces Table 2 / forest plots from the pooled logit-transformed
# discrimination estimates using a random-effects model (REML) with the
# Hartung-Knapp-Sidik-Jonkman (HKSJ) adjustment.
#
# Input:  data/analysis_set.csv   (models eligible for each pool)
# Output: outputs/pooled_results.csv, outputs/forest_*.pdf
#
# Run: Rscript code/analyze.R

suppressPackageStartupMessages(library(metafor))

base <- "."
data_dir <- file.path(base, "data")
out_dir <- file.path(base, "outputs")
dir.create(out_dir, showWarnings = FALSE)

d <- read.csv(file.path(data_dir, "analysis_set.csv"),
              fileEncoding = "UTF-8", stringsAsFactors = FALSE)

# Only models that actually enter a pool
d <- d[d$可进入该池 == "是", ]

logit <- function(p) log(p / (1 - p))
ilogit <- function(x) 1 / (1 + exp(-x))

# GBC0234 reports AUC on a percentage scale (78.22 -> 0.7822)
pct <- d$编号 == "GBC0234" & grepl("^[0-9]+(\\.[0-9]+)?$", d$估计值) & as.numeric(d$估计值) > 1
d$估计值[pct] <- as.numeric(d$估计值[pct]) / 100

d$est <- as.numeric(d$估计值)
d$lo  <- as.numeric(d$CI下限)
d$hi  <- as.numeric(d$CI上限)

d$yi  <- logit(d$est)
d$sei <- (logit(d$hi) - logit(d$lo)) / (2 * 1.96)

# --- define pools ---------------------------------------------------------
pool_def <- list(
  list(池 = "训练", 结局 = "OS",   name = "训练 OS"),
  list(池 = "内部", 结局 = "OS",   name = "内部 OS"),
  list(池 = "外部", 结局 = "OS",   name = "外部 OS"),
  list(池 = "训练", 结局 = "早期复发", name = "训练 早期复发")
)

run_pool <- function(pd) {
  x <- d[d$池 == pd$池 & d$结局 == pd$结局, ]
  x <- x[order(x$年份, x$编号), ]
  fit <- rma(yi, sei = sei, data = x, method = "REML", test = "knha")
  pi <- predict(fit)
  data.frame(
    池 = pd$name, k = nrow(x),
    C = round(ilogit(as.numeric(fit$b)), 3),
    CI下限 = round(ilogit(as.numeric(fit$ci.lb)), 3),
    CI上限 = round(ilogit(as.numeric(fit$ci.ub)), 3),
    预测区间下限 = round(ilogit(as.numeric(pi$pi.lb)), 3),
    预测区间上限 = round(ilogit(as.numeric(pi$pi.ub)), 3),
    I2 = round(fit$I2, 1),
    tau2 = round(fit$tau2, 5),
    stringsAsFactors = FALSE
  )
}

results <- do.call(rbind, lapply(pool_def, run_pool))

# sensitivity pools
sens_english <- d[d$池 == "训练" & d$结局 == "OS" & d$正文语言 == "英文", ]
sens_eng_fit <- rma(yi, sei = sei, data = sens_english, method = "REML", test = "knha")
pi_eng <- predict(sens_eng_fit)
results <- rbind(results, data.frame(
  池 = "训练 OS_英文", k = nrow(sens_english),
  C = round(ilogit(as.numeric(sens_eng_fit$b)), 3),
  CI下限 = round(ilogit(as.numeric(sens_eng_fit$ci.lb)), 3),
  CI上限 = round(ilogit(as.numeric(sens_eng_fit$ci.ub)), 3),
  预测区间下限 = round(ilogit(as.numeric(pi_eng$pi.lb)), 3),
  预测区间上限 = round(ilogit(as.numeric(pi_eng$pi.ub)), 3),
  I2 = round(sens_eng_fit$I2, 1),
  tau2 = round(sens_eng_fit$tau2, 5),
  stringsAsFactors = FALSE
))

sens_ext <- d[d$池 == "训练" & d$结局 == "OS" &
              d$编号 %in% d$编号[d$池 == "外部" & d$结局 == "OS"], ]
sens_ext_fit <- rma(yi, sei = sei, data = sens_ext, method = "REML", test = "knha")
pi_ext <- predict(sens_ext_fit)
results <- rbind(results, data.frame(
  池 = "训练 OS_仅有外部验证", k = nrow(sens_ext),
  C = round(ilogit(as.numeric(sens_ext_fit$b)), 3),
  CI下限 = round(ilogit(as.numeric(sens_ext_fit$ci.lb)), 3),
  CI上限 = round(ilogit(as.numeric(sens_ext_fit$ci.ub)), 3),
  预测区间下限 = round(ilogit(as.numeric(pi_ext$pi.lb)), 3),
  预测区间上限 = round(ilogit(as.numeric(pi_ext$pi.ub)), 3),
  I2 = round(sens_ext_fit$I2, 1),
  tau2 = round(sens_ext_fit$tau2, 5),
  stringsAsFactors = FALSE
))

# GBC0488 sensitivity: the same-centre report whose accrual rate was several
# times that of GBC0086; excluding it tests the influence of that one model.
sens_0488 <- d[d$池 == "训练" & d$结局 == "OS" & d$编号 != "GBC0488", ]
sens_0488_fit <- rma(yi, sei = sei, data = sens_0488, method = "REML", test = "knha")
pi_0488 <- predict(sens_0488_fit)
results <- rbind(results, data.frame(
  池 = "训练 OS_排除GBC0488", k = nrow(sens_0488),
  C = round(ilogit(as.numeric(sens_0488_fit$b)), 3),
  CI下限 = round(ilogit(as.numeric(sens_0488_fit$ci.lb)), 3),
  CI上限 = round(ilogit(as.numeric(sens_0488_fit$ci.ub)), 3),
  预测区间下限 = round(ilogit(as.numeric(pi_0488$pi.lb)), 3),
  预测区间上限 = round(ilogit(as.numeric(pi_0488$pi.ub)), 3),
  I2 = round(sens_0488_fit$I2, 1),
  tau2 = round(sens_0488_fit$tau2, 5),
  stringsAsFactors = FALSE
))

write.csv(results, file.path(out_dir, "pooled_results.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# --- forest plots ---------------------------------------------------------
draw_forest <- function(pd, fn) {
  x <- d[d$池 == pd$池 & d$结局 == pd$结局, ]
  x <- x[order(x$年份, x$编号), ]
  fit <- rma(yi, sei = sei, data = x, method = "REML", test = "knha")
  k <- nrow(x)
  h <- max(4.4, 0.38 * k + 2.4)
  pdf(file.path(out_dir, fn), width = 8.6, height = h)
  par(mar = c(4, 1, 2, 1))
  forest(x$est, ci.lb = x$lo, ci.ub = x$hi,
         slab = paste(x$编号, x$年份),
         xlim = c(0.30, 1.35), alim = c(0.50, 1.00),
         at = seq(0.5, 1, 0.1), ylim = c(-3, k + 3), rows = k:1,
         xlab = "C-index or AUC", cex = 0.85,
         header = c("Model", "Estimate [95% CI]"))
  addpoly(fit, row = -1, transf = transf.ilogit, mlab = "Pooled")
  dev.off()
  invisible(NULL)
}

draw_forest(list(池 = "训练", 结局 = "OS"), "forest_training_OS.pdf")
draw_forest(list(池 = "内部", 结局 = "OS"), "forest_internal_OS.pdf")
draw_forest(list(池 = "外部", 结局 = "OS"), "forest_external_OS.pdf")
draw_forest(list(池 = "训练", 结局 = "早期复发"), "forest_training_early_recurrence.pdf")

cat("Done. Pooled results written to outputs/pooled_results.csv\n")
