library(survival)

d <- as.data.frame(readRDS("~/Desktop/HDA/Stats & DA (ISTDA)/Projects/metabric-analytical/metabric-analytical.rds"))   # edit the path if needed
n_start <- nrow(d)

OUT <- "output"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
sink(file.path(OUT, "results_aim1.txt"), split = TRUE)   # everything printed below is also saved


# =====================================================================
# 0 · HELPERS
# =====================================================================

section <- function(x) cat("\n\n==================== ", x, " ====================\n", sep = "")


# =====================================================================
# 1 · VARIABLES (coded once)
# =====================================================================

d$time_m <- d$surv_months                                # follow-up in months
d$time_y <- d$surv_months / 12                           # follow-up in years
d$ev_bc  <- ifelse(is.na(d$vital_status), NA,
                   as.integer(d$vital_status == "died of disease"))   # 1 = breast cancer death
d$ev_os  <- as.integer(d$surv_status == "deceased")      # 1 = death from any cause

d$ht <- factor(ifelse(d$hormone_therapy == "yes", "HT+", "HT-"), levels = c("HT-", "HT+"))
d$hr <- factor(ifelse(d$er_status == "positive" | d$pr_status == "positive", "HR+", "HR-"),
               levels = c("HR+", "HR-"))

d$age_y   <- d$age_diagnosis
d$size_mm <- d$tumor_size
d$age10   <- d$age_diagnosis / 10
d$size10  <- d$tumor_size / 10
d$grade_f <- factor(d$grade, levels = c("I", "II", "III"))
d$nodes   <- cut(d$node_status, c(-Inf, 0, 3, Inf),
                 labels = c("0", "1-3", "4+"))
d$her2    <- factor(d$her2_status, levels = c("negative", "positive"))
d$chemo   <- factor(d$chemotherapy, levels = c("no", "yes"))
d$cell_f  <- factor(d$cellularity, levels = c("high", "moderate", "low"))


# =====================================================================
# 2 · UNIFIED ANALYTIC SAMPLE (same cohort as flowchart / Aim 3)
# =====================================================================
section("ANALYTIC SAMPLE")

step1 <- d[!is.na(d$ev_bc), ]
core_vars <- c("time_m", "ev_bc", "ht", "hr", "age10", "size10",
               "grade_f", "nodes", "her2", "chemo", "cell_f")
dat <- step1[complete.cases(step1[, core_vars]), ]
d_aim1 <- dat

cat("Aim 1 analytic sample n =", nrow(d_aim1),
    "| BC deaths =", sum(d_aim1$ev_bc),
    "| All-cause deaths =", sum(d_aim1$ev_os), "\n")


# =====================================================================
# 3 · AIM 1 SURVIVAL METRICS (BC-specific & All-cause)
# =====================================================================
section("AIM 1 SURVIVAL METRICS")

km_bc <- survfit(Surv(time_y, ev_bc) ~ 1, data = d_aim1)
km_os <- survfit(Surv(time_y, ev_os) ~ 1, data = d_aim1)

med_bc <- summary(km_bc)$table["median"]
med_os <- summary(km_os)$table["median"]
cat(sprintf("Median BC-specific survival: %.1f years\n", med_bc))
cat(sprintf("Median all-cause (OS) survival: %.1f years\n", med_os))

cat("\nMedians with 95% CI (upper NA = not reached):\n")
print(km_bc)                                             # breast cancer specific median and its CI
print(km_os)                                             # all cause median and its CI

cat("\nMedian follow-up (reverse Kaplan-Meier: being alive is the 'event'):\n")
print(survfit(Surv(time_y, 1 - ev_os) ~ 1, data = d_aim1))

mile_yrs  <- c(5, 10, 15, 20)
s_bc_mile <- summary(km_bc, times = mile_yrs, extend = TRUE)

bc_milestone_tbl <- data.frame(
  Years                = mile_yrs,
  BC_survival_pct_95CI = sprintf("%.1f (%.1f–%.1f)",
                                 100 * s_bc_mile$surv,
                                 100 * s_bc_mile$lower,
                                 100 * s_bc_mile$upper),
  At_risk              = s_bc_mile$n.risk,
  stringsAsFactors     = FALSE
)

cat("\n--- BC-specific survival milestone table ---\n")
print(bc_milestone_tbl, row.names = FALSE)
write.csv(bc_milestone_tbl, file.path(OUT, "aim1_bc_milestones.csv"), row.names = FALSE)

s_os_mile <- summary(km_os, times = c(5, 10), extend = TRUE)
cat(sprintf("\nAll-cause survival: %.1f%% at 5 y, %.1f%% at 10 y\n",
            100 * s_os_mile$surv[1], 100 * s_os_mile$surv[2]))

tot_deaths   <- sum(d_aim1$ev_os == 1, na.rm = TRUE)
bc_deaths    <- sum(d_aim1$ev_bc == 1, na.rm = TRUE)
other_deaths <- tot_deaths - bc_deaths
cat(sprintf("Total deaths: %d | BC deaths: %d | Other cause deaths: %d (%.1f%% of all deaths)\n",
            tot_deaths, bc_deaths, other_deaths, 100 * other_deaths / tot_deaths))


# =====================================================================
# 4 · AIM 1 KM CURVE (0–30 years) WITH NUMBER AT RISK
# =====================================================================
section("AIM 1 KM CURVE")

max_yr     <- 30
risk_times <- seq(0, max_yr, by = 5)

op <- par(no.readonly = TRUE)
on.exit(par(op), add = TRUE)

par(mar = c(10.5, 7.8, 2.0, 1.5),
    cex.axis = 1.15,
    cex.lab  = 1.25,
    xpd = FALSE)

plot(km_bc,
     col      = NA,
     conf.int = FALSE,
     xlim     = c(0, max_yr),
     xaxt     = "n",
     ylim     = c(0.0, 1.0),
     yaxt     = "n",
     xlab     = "",
     ylab     = "")

axis(1, at = risk_times, labels = risk_times)
axis(2, at = seq(0.0, 1.0, by = 0.25),
     labels = sprintf("%.2f", seq(0.0, 1.0, by = 0.25)),
     las = 1)
mtext("Survival probability", side = 2, line = 4.2, cex = 1.25)

# 95% CI shaded band
keep    <- !is.na(km_bc$time) & !is.na(km_bc$lower) & !is.na(km_bc$upper) & (km_bc$time <= max_yr)
t_full  <- c(0, km_bc$time[keep], max_yr)
lo_full <- c(1, km_bc$lower[keep], tail(km_bc$lower[keep], 1))
hi_full <- c(1, km_bc$upper[keep], tail(km_bc$upper[keep], 1))

n_pt      <- length(t_full)
x_step_hi <- rep(t_full, each = 2)[-1]
y_step_hi <- rep(hi_full, each = 2)[-(2 * n_pt)]
x_step_lo <- rep(t_full, each = 2)[-1]
y_step_lo <- rep(lo_full, each = 2)[-(2 * n_pt)]

polygon(
  x      = c(x_step_hi, rev(x_step_lo)),
  y      = c(y_step_hi, rev(y_step_lo)),
  col    = adjustcolor("#1f3fd4", alpha.f = 0.18),
  border = NA
)

# KM curve
lines(km_bc, col = "#1f3fd4", lwd = 2.8, conf.int = FALSE, mark.time = TRUE)

# 5-year reference lines & label
s5 <- summary(km_bc, times = 5, extend = TRUE)
y5 <- s5$surv[1]
segments(x0 = 0, y0 = y5, x1 = 5, y1 = y5, col = "#1f3fd4", lty = 3, lwd = 1.3)
segments(x0 = 5, y0 = 0, x1 = 5, y1 = y5, col = "#1f3fd4", lty = 3, lwd = 1.3)
text(x = 5.4, y = y5 + 0.08,
     labels = sprintf("5-y Survival: %.1f%%", 100 * y5),
     pos = 4, col = "#0b25a8", font = 2, cex = 1.1)

# Median survival (0.50) reference lines & label
if (!is.na(med_bc) && med_bc <= max_yr) {
  segments(x0 = 0, y0 = 0.5, x1 = med_bc, y1 = 0.5, col = "#1f3fd4", lty = 3, lwd = 1.3)
  segments(x0 = med_bc, y0 = 0, x1 = med_bc, y1 = 0.5, col = "#1f3fd4", lty = 3, lwd = 1.3)
  text(x = med_bc, y = 0.68,
       labels = sprintf("Median Survival: %.1f y", med_bc),
       pos = 4, col = "#0b25a8", font = 2, cex = 1.1)
}

# X-axis label & Number at risk below X-axis
par(xpd = NA)
mtext("Years since diagnosis", side = 1, line = 2.3, cex = 1.25)

s_risk <- summary(km_bc, times = risk_times, extend = TRUE)
y_min  <- par("usr")[3]
y_lbl  <- y_min - 0.14
y_num  <- y_min - 0.21

text(x = -1.2, y = y_lbl, labels = "Number at risk",
     pos = 2, offset = 0, font = 2, cex = 1.1)
text(x = -1.2, y = y_num, labels = "All patients",
     pos = 2, offset = 0, col = "#1f3fd4", font = 2, cex = 1.05)
text(x = risk_times, y = y_num, labels = s_risk$n.risk,
     adj = c(0.5, 0.5), cex = 1.05)

par(op)
sink()

library(survival)

d <- as.data.frame(readRDS("metabric-analytical.rds"))   # edit the path if needed
n_start <- nrow(d)

OUT <- "output"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
sink(file.path(OUT, "results_aim2.txt"), split = TRUE)


# =====================================================================
# 0 · HELPERS
# =====================================================================

section <- function(x) cat("\n\n==================== ", x, " ====================\n", sep = "")


# =====================================================================
# 1 · VARIABLES (coded once)
# =====================================================================

d$time_m <- d$surv_months
d$time_y <- d$surv_months / 12
d$ev_bc  <- ifelse(is.na(d$vital_status), NA,
                   as.integer(d$vital_status == "died of disease"))
d$ev_os  <- as.integer(d$surv_status == "deceased")

d$ht <- factor(ifelse(d$hormone_therapy == "yes", "HT+", "HT-"), levels = c("HT-", "HT+"))
d$hr <- factor(ifelse(d$er_status == "positive" | d$pr_status == "positive", "HR+", "HR-"),
               levels = c("HR+", "HR-"))

d$age_y   <- d$age_diagnosis
d$size_mm <- d$tumor_size
d$age10   <- d$age_diagnosis / 10
d$size10  <- d$tumor_size / 10
d$grade_f <- factor(d$grade, levels = c("I", "II", "III"))
d$nodes   <- cut(d$node_status, c(-Inf, 0, 3, Inf),
                 labels = c("0", "1-3", "4+"))
d$her2    <- factor(d$her2_status, levels = c("negative", "positive"))
d$chemo   <- factor(d$chemotherapy, levels = c("no", "yes"))
d$cell_f  <- factor(d$cellularity, levels = c("high", "moderate", "low"))


# =====================================================================
# 2 · UNIFIED ANALYTIC SAMPLE (same cohort as Aim 1 / flowchart)
# =====================================================================
section("ANALYTIC SAMPLE")

step1 <- d[!is.na(d$ev_bc), ]
core_vars <- c("time_m", "ev_bc", "ht", "hr", "age10", "size10",
               "grade_f", "nodes", "her2", "chemo", "cell_f")
dat <- step1[complete.cases(step1[, core_vars]), ]
d_aim2 <- dat

cat("Aim 2 analytic sample n =", nrow(d_aim2),
    "| BC deaths =", sum(d_aim2$ev_bc), "\n")


# =====================================================================
# 3 · AIM 2 MUTUALLY ADJUSTED COX MODEL & TABLE
# =====================================================================
section("AIM 2 PROGNOSTIC INDICATORS")
m_aim2 <- coxph(
  Surv(time_m, ev_bc) ~ cell_f + nodes + size10 + grade_f,   # size per 10 mm, same units as Aim 3
  data = d_aim2
)

s_aim2 <- summary(m_aim2)
ci_mat <- s_aim2$conf.int

aim2_tbl <- data.frame(
  Term    = rownames(ci_mat),
  HR      = ci_mat[, "exp(coef)"],
  CI_low  = ci_mat[, "lower .95"],
  CI_high = ci_mat[, "upper .95"],
  HR_95CI = sprintf("%.2f (%.2f–%.2f)",
                    ci_mat[, "exp(coef)"],
                    ci_mat[, "lower .95"],
                    ci_mat[, "upper .95"]),
  stringsAsFactors = FALSE
)

print(aim2_tbl, row.names = FALSE)
write.csv(aim2_tbl, file.path(OUT, "aim2_prognostic_hr.csv"), row.names = FALSE)

cat("\nOne likelihood ratio test per feature (all levels together):\n")
print(drop1(m_aim2, test = "Chisq"))                     # e.g. cellularity as a whole, 2 df

cat("\nProportional hazards check (Schoenfeld residuals):\n")
zph_m_aim2 <- cox.zph(m_aim2)
print(zph_m_aim2)                                          # grade expected to vary over time


# =====================================================================
# 4 · AIM 2 FOREST PLOT (log scale)
# =====================================================================
section("AIM 2 FOREST PLOT")
plot_df <- data.frame(
  label   = c("Grade III (vs I)",
              "Grade II (vs I)",
              "Nodes 4+ (vs 0)",
              "Nodes 1-3 (vs 0)",
              "Tumour size (per 10 mm)",
              "Cellularity: Low (vs High)",
              "Cellularity: Moderate (vs High)"),
  hr      = c(aim2_tbl$HR[aim2_tbl$Term == "grade_fIII"],
              aim2_tbl$HR[aim2_tbl$Term == "grade_fII"],
              aim2_tbl$HR[aim2_tbl$Term == "nodes4+"],
              aim2_tbl$HR[aim2_tbl$Term == "nodes1-3"],
              aim2_tbl$HR[aim2_tbl$Term == "size10"],
              aim2_tbl$HR[aim2_tbl$Term == "cell_flow"],
              aim2_tbl$HR[aim2_tbl$Term == "cell_fmoderate"]),
  ci_low  = c(aim2_tbl$CI_low[aim2_tbl$Term == "grade_fIII"],
              aim2_tbl$CI_low[aim2_tbl$Term == "grade_fII"],
              aim2_tbl$CI_low[aim2_tbl$Term == "nodes4+"],
              aim2_tbl$CI_low[aim2_tbl$Term == "nodes1-3"],
              aim2_tbl$CI_low[aim2_tbl$Term == "size10"],
              aim2_tbl$CI_low[aim2_tbl$Term == "cell_flow"],
              aim2_tbl$CI_low[aim2_tbl$Term == "cell_fmoderate"]),
  ci_high = c(aim2_tbl$CI_high[aim2_tbl$Term == "grade_fIII"],
              aim2_tbl$CI_high[aim2_tbl$Term == "grade_fII"],
              aim2_tbl$CI_high[aim2_tbl$Term == "nodes4+"],
              aim2_tbl$CI_high[aim2_tbl$Term == "nodes1-3"],
              aim2_tbl$CI_high[aim2_tbl$Term == "size10"],
              aim2_tbl$CI_high[aim2_tbl$Term == "cell_flow"],
              aim2_tbl$CI_high[aim2_tbl$Term == "cell_fmoderate"]),
  stringsAsFactors = FALSE
)

op <- par(no.readonly = TRUE)
on.exit(par(op), add = TRUE)

par(mar = c(4.8, 15, 1.5, 1.5), las = 1, cex.lab = 1.2, cex.axis = 1.15)

y_pos  <- seq_len(nrow(plot_df))
x_min  <- min(plot_df$ci_low, 0.5, na.rm = TRUE)
x_max  <- max(plot_df$ci_high, 3.5, na.rm = TRUE)
x_ticks <- c(0.5, 1.0, 1.5, 2.0, 3.0)
x_ticks <- x_ticks[x_ticks >= x_min * 0.9 & x_ticks <= x_max * 1.05]

plot(x = plot_df$hr,
     y = y_pos,
     log = "x",
     xlim = range(c(x_min, x_max, x_ticks)),
     ylim = c(0.5, nrow(plot_df) + 0.5),
     yaxt = "n",
     xaxt = "n",
     xlab = "Hazard ratio / exp(coef) (log scale)",
     ylab = "",
     pch  = 19,
     col  = "#1f3fd4",
     cex  = 1.2)

abline(v = 1.0, lty = 2, col = "grey45")
axis(1, at = x_ticks, labels = sprintf("%.1f", x_ticks))
axis(2, at = y_pos, labels = plot_df$label, cex.axis = 1.15)   # larger text for slides

segments(x0 = plot_df$ci_low, y0 = y_pos,
         x1 = plot_df$ci_high, y1 = y_pos,
         col = "grey25", lwd = 1.4)
points(x = plot_df$hr, y = y_pos, pch = 19, col = "#1f3fd4", cex = 1.2)

par(op)


# =====================================================================
# 5 · STAGE (separately, because stage is built from size and nodes)
# =====================================================================
section("AIM 2 STAGE: 5-YEAR KAPLAN-MEIER SURVIVAL BY STAGE")
cat("Stage known:", sum(!is.na(d_aim2$tumor_stage)), "of", nrow(d_aim2),
    "| stage 0 (not shown):", sum(d_aim2$tumor_stage == 0, na.rm = TRUE), "\n")     # numbers for the slide footnote
d_stage <- subset(d_aim2, !is.na(tumor_stage) & tumor_stage >= 1)                   # known stage, stage 0 left out
d_stage$stage_f <- factor(ifelse(d_stage$tumor_stage >= 3, "3-4", d_stage$tumor_stage),
                          levels = c("1", "2", "3-4"))                              # 3 and 4 merged, stage 4 is tiny
print(table(Stage = d_stage$stage_f, BC_death = d_stage$ev_bc))                    # deaths per stage
km_stage <- survfit(Surv(time_y, ev_bc) ~ stage_f, data = d_stage)                  # one KM curve per stage
s5_stage <- summary(km_stage, times = 5, extend = TRUE)                             # survival at 5 years
print(data.frame(stage   = levels(d_stage$stage_f),
                 n       = km_stage$n,
                 surv_5y = sprintf("%.1f (%.1f to %.1f)", 100 * s5_stage$surv,
                                   100 * s5_stage$lower, 100 * s5_stage$upper)))
sink()

# Schoenfeld plots for the appendix
par(mfrow = c(1, 4))
plot(zph_m_aim2)
par(mfrow = c(1, 1))

library(survival)

# =====================================================================
# 0 · SETUP & HELPERS
# =====================================================================
d <- as.data.frame(readRDS("metabric-analytical.rds"))
dir.create("output", showWarnings = FALSE)
sink("output/results_aim3.txt", split = TRUE)            # everything printed below is also saved

med_iqr <- function(x, dp = 1) {
  q <- quantile(x, c(0.25, 0.50, 0.75), na.rm = TRUE)
  f <- paste0("%.", dp, "f")
  sprintf(paste0(f, " (", f, "–", f, ")"), q[2], q[1], q[3])
}
pct <- function(cond, dp = 1) sprintf(paste0("%.", dp, "f"), 100 * mean(cond, na.rm = TRUE))

ht_hr_ests <- function(m) {
  b <- coef(m); v <- vcov(m); z <- qnorm(0.975)
  ests <- c(b["htHT+"], b["htHT+"] + b["htHT+:hrHR-"], b["htHT+:hrHR-"])
  ses  <- c(
    sqrt(v["htHT+", "htHT+"]),
    sqrt(v["htHT+", "htHT+"] + v["htHT+:hrHR-", "htHT+:hrHR-"] + 2 * v["htHT+", "htHT+:hrHR-"]),
    sqrt(v["htHT+:hrHR-", "htHT+:hrHR-"])
  )
  data.frame(
    Estimate = c("HT+ vs HT- within HR+", "HT+ vs HT- within HR-", "Ratio of HRs (HR- / HR+)"),
    hr       = exp(ests),
    lo       = exp(ests - z * ses),
    hi       = exp(ests + z * ses),
    HR_95CI  = sprintf("%.2f (%.2f–%.2f)", exp(ests), exp(ests - z * ses), exp(ests + z * ses)),
    p_wald   = 2 * pnorm(-abs(ests / ses)),
    stringsAsFactors = FALSE
  )
}

run_aim3_block <- function(df, rhs, time_expr = "Surv(time_m, ev_bc)") {
  m_c0 <- coxph(as.formula(paste(time_expr, "~ ht + hr")), data = df)
  m_c1 <- coxph(as.formula(paste(time_expr, "~ ht * hr")), data = df)
  m_a0 <- coxph(as.formula(paste(time_expr, "~ ht + hr +", rhs)), data = df)
  m_a1 <- coxph(as.formula(paste(time_expr, "~ ht * hr +", rhs)), data = df)
  
  tc <- ht_hr_ests(m_c1)
  ta <- ht_hr_ests(m_a1)
  lrt_c <- anova(m_c0, m_c1)
  lrt_a <- anova(m_a0, m_a1)
  
  out <- data.frame(
    Estimate       = ta$Estimate,
    Crude_HR_CI    = tc$HR_95CI,
    Crude_p        = sprintf("%.3f", c(tc$p_wald[1:2], lrt_c[2, "Pr(>|Chi|)"])),
    Adjusted_HR_CI = ta$HR_95CI,
    Adjusted_p     = sprintf("%.3f", c(ta$p_wald[1:2], lrt_a[2, "Pr(>|Chi|)"])),
    stringsAsFactors = FALSE
  )
  list(
    table      = out,
    adj_num    = ta,
    lrt_c      = lrt_c,
    lrt_a      = lrt_a,
    chi2_int_a = lrt_a[2, "Chisq"],
    df_int_a   = lrt_a[2, "Df"],
    p_int_a    = lrt_a[2, "Pr(>|Chi|)"],
    n          = m_a1$n,
    nevent     = m_a1$nevent
  )
}

plot_period_forest <- function(res_ov, res_05, res_gt, title_txt) {
  blocks <- list(
    list(res = res_ov, label = "Overall", y_mid = 6.25),
    list(res = res_05, label = "0-5y",    y_mid = 4.15),
    list(res = res_gt, label = ">5y",     y_mid = 2.10)
  )
  
  y_bot_line <- 1.45
  y_top_line <- 6.70
  col_hrp    <- "#0033a0"
  col_hrn    <- "#d95f02"
  xlim_v     <- c(0.3, 4.5)
  xticks     <- c(0.3, 0.5, 1, 2, 4)                   # 4 added: HR- CI after 5 years goes past 2
  
  op <- par(no.readonly = TRUE); on.exit(par(op), add = TRUE)
  par(mar = c(3.8, 4.2, 3.5, 9.8), xpd = FALSE, bg = "white")
  
  plot(NA, log = "x", xlim = xlim_v, ylim = c(0.95, 7.95),
       xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "n", main = "")
  
  par(xpd = NA)
  x_left  <- 10^(par("usr")[1] - 0.03 * diff(par("usr")[1:2]))
  x_right <- 10^(par("usr")[2] + 0.02 * diff(par("usr")[1:2]))
  
  text(x_left, 8.15, title_txt, adj = 0, font = 2, col = "grey10", cex = 1.0)
  
  segments(xticks, y_bot_line, xticks, y_top_line, col = "grey88", lwd = 1)
  segments(1, y_bot_line, 1, y_top_line, col = "grey35", lwd = 1.3)
  
  y_axis <- 1.15
  segments(0.3, y_axis, max(xticks), y_axis, col = "grey40", lwd = 1.1)
  for (xt in xticks) {
    segments(xt, y_axis, xt, y_axis - 0.10, col = "grey40", lwd = 1.1)
    text(xt, y_axis - 0.30, labels = xt, col = "grey35", cex = 0.95)
  }
  
  for (b in blocks) {
    dat <- b$res$adj_num[1:2, ]
    y1 <- b$y_mid + 0.24
    y2 <- b$y_mid - 0.24
    
    segments(dat$lo[1], y1, dat$hi[1], y1, col = col_hrp, lwd = 2.2)
    points(dat$hr[1], y1, pch = 15, col = col_hrp, cex = 1.25)
    
    segments(dat$lo[2], y2, dat$hi[2], y2, col = col_hrn, lwd = 2.2)
    points(dat$hr[2], y2, pch = 19, col = col_hrn, cex = 1.25)
    
    text(x_left, b$y_mid, b$label, adj = 1, col = "grey15",
         font = ifelse(b$label == "Overall", 2, 1), cex = 0.95)
    
    txt_r <- sprintf("Interaction LRT:\nchi2 = %.2f (df = %d)\np = %.3f",
                     b$res$chi2_int_a, b$res$df_int_a, b$res$p_int_a)
    text(x_right, b$y_mid, txt_r, adj = 0, col = "grey15", cex = 0.78)
  }
  
  segments(0.3, 5.20, 2.2, 5.20, col = "grey80", lty = 3, lwd = 1)
  text(0.30, 1.56, "<- HT lower risk", adj = 0, col = "grey40", cex = 0.82)
  
  legend("top", inset = c(0, 0.07), horiz = TRUE, bty = "n",
         legend = c("HT+ vs HT- within HR+", "HT+ vs HT- within HR-"),
         col = c(col_hrp, col_hrn), pch = c(15, 19), pt.cex = 1.05, cex = 0.82)
  par(op)
}

# =====================================================================
# 1 · VARIABLES, ANALYTIC COHORT & TOTAL N CHECK
# =====================================================================
n_raw <- nrow(d)
d$time_m  <- d$surv_months
d$time_y  <- d$surv_months / 12
d$ev_bc   <- ifelse(is.na(d$vital_status), NA, as.integer(d$vital_status == "died of disease"))
d$ht      <- factor(ifelse(d$hormone_therapy == "yes", "HT+", "HT-"), levels = c("HT-", "HT+"))
d$hr      <- factor(ifelse(d$er_status == "positive" | d$pr_status == "positive", "HR+", "HR-"), levels = c("HR+", "HR-"))
d$age_y   <- d$age_diagnosis
d$size_mm <- d$tumor_size
d$age10   <- d$age_diagnosis / 10
d$size10  <- d$tumor_size / 10
d$grade_f <- factor(d$grade, levels = c("I", "II", "III"))
d$nodes   <- cut(d$node_status, c(-Inf, 0, 3, Inf), labels = c("0", "1-3", "4+"))
d$her2    <- factor(d$her2_status, levels = c("negative", "positive"))
d$chemo   <- factor(d$chemotherapy, levels = c("no", "yes"))
d$cell_f  <- factor(d$cellularity, levels = c("high", "moderate", "low"))

d_known_vs <- d[!is.na(d$ev_bc), ]
core_vars <- c("time_m", "ev_bc", "ht", "hr", "age10", "size10", "grade_f", "nodes", "her2", "chemo", "cell_f")
d_aim3 <- d_known_vs[complete.cases(d_known_vs[, core_vars]), ]
d_aim3$subj_id <- seq_len(nrow(d_aim3))
d_aim3$group4 <- factor(paste(d_aim3$hr, d_aim3$ht), levels = c("HR+ HT-", "HR+ HT+", "HR- HT-", "HR- HT+"))
n_analytic <- nrow(d_aim3)

cat("\n=== 0. TOTAL N & SAMPLE FLOW CHECK ===\n")
cat(sprintf("Raw rows: %d -> Known vital_status: %d (dropped %d) -> Complete core_vars (Aim 3 n): %d (dropped %d)\n",
            n_raw, nrow(d_known_vs), n_raw - nrow(d_known_vs), n_analytic, nrow(d_known_vs) - n_analytic))
print(colSums(is.na(d_known_vs[, core_vars])))

# =====================================================================
# 2 · SLIDE 1: GROUP SUMMARY TABLE
# =====================================================================
grp_spec <- list(c("HR+", "HT-", "No HT"), c("HR+", "HT+", "HT"),
                 c("HR-", "HT-", "No HT"), c("HR-", "HT+", "HT"))

tbl_summary <- do.call(rbind, lapply(grp_spec, function(g) {
  s <- d_aim3[d_aim3$hr == g[1] & d_aim3$ht == g[2], , drop = FALSE]
  data.frame(
    HR_status = g[1], Group = g[3], n = nrow(s),
    Age_med_IQR = med_iqr(s$age_y, 1), Size_mm_med_IQR = med_iqr(s$size_mm, 0),
    Grade_III_pct = pct(s$grade_f == "III"), Nodes_4plus_pct = pct(s$nodes == "4+"),
    HER2_pos_pct = pct(s$her2 == "positive"), Chemo_pct = pct(s$chemo == "yes"),
    BC_death_pct = pct(s$ev_bc == 1), stringsAsFactors = FALSE
  )
}))
cat("\n=== 1. GROUP SUMMARY TABLE ===\n")
print(tbl_summary, row.names = FALSE)
cat(sprintf("Check group4 sum: sum(n) = %d vs Aim 3 total n = %d | Match: %s\n",
            sum(tbl_summary$n), n_analytic, identical(as.integer(sum(tbl_summary$n)), as.integer(n_analytic))))

# =====================================================================
# 3 · SLIDE 2: KM CURVE FOR FOUR GROUPS
# =====================================================================
max_yr <- 30; risk_times <- seq(0, max_yr, by = 5); lvls <- levels(d_aim3$group4)
sty_cols <- c("HR+ HT-" = "#6b9ed4", "HR+ HT+" = "#0033a0", "HR- HT-" = "#f4a261", "HR- HT+" = "#d95f02")
sty_ltys <- c("HR+ HT-" = 2, "HR+ HT+" = 1, "HR- HT-" = 2, "HR- HT+" = 1)
use_cols <- unname(sty_cols[lvls]); use_ltys <- unname(sty_ltys[lvls])

op <- par(no.readonly = TRUE); on.exit(par(op), add = TRUE)
par(mar = c(11.5, 9.0, 2.0, 1.5), cex.axis = 1.3, cex.lab = 1.4, xpd = FALSE)

f4 <- survfit(Surv(time_y, ev_bc) ~ group4, data = d_aim3)
plot(f4, col = NA, conf.int = FALSE, xlim = c(0, max_yr), xaxt = "n", ylim = c(0, 1), yaxt = "n", xlab = "", ylab = "")
axis(1, at = risk_times, labels = risk_times, cex.axis = 1.3)
axis(2, at = seq(0, 1, by = 0.2), labels = sprintf("%.1f", seq(0, 1, by = 0.2)), las = 1, cex.axis = 1.3)
mtext("Breast cancer survival", side = 2, line = 3.8, cex = 1.4)

idx_end <- cumsum(f4$strata); idx_start <- c(1, head(idx_end, -1) + 1)
for (i in seq_along(f4$strata)) {
  rng <- idx_start[i]:idx_end[i]
  keep <- !is.na(f4$time[rng]) & !is.na(f4$lower[rng]) & !is.na(f4$upper[rng]) & (f4$time[rng] <= max_yr)
  tf <- c(0, f4$time[rng][keep], max_yr)
  lf <- c(1, f4$lower[rng][keep], if (any(keep)) tail(f4$lower[rng][keep], 1) else 1)
  hf <- c(1, f4$upper[rng][keep], if (any(keep)) tail(f4$upper[rng][keep], 1) else 1)
  np <- length(tf)
  polygon(c(rep(tf, each = 2)[-1], rev(rep(tf, each = 2)[-1])),
          c(rep(hf, each = 2)[-(2 * np)], rev(rep(lf, each = 2)[-(2 * np)])),
          col = adjustcolor(use_cols[i], alpha.f = 0.16), border = NA)
}
lines(f4, col = use_cols, lty = use_ltys, lwd = 3.5, conf.int = FALSE)
legend("bottomleft", bty = "n", ncol = 2, lwd = 3.5, col = use_cols, lty = use_ltys, legend = lvls, cex = 1.2)

par(xpd = NA)
mtext("Years since diagnosis", side = 1, line = 2.4, cex = 1.4)
risk_mat <- matrix(summary(f4, times = risk_times, extend = TRUE)$n.risk, nrow = length(lvls), byrow = TRUE)
y_base <- par("usr")[3] - 0.18; row_gap <- 0.052
text(-1.3, y_base + row_gap * 1.25, "Number at risk", pos = 2, offset = 0, font = 2, cex = 1.2)
for (i in seq_along(lvls)) {
  yp <- y_base - (i - 1) * row_gap
  text(-1.3, yp, lvls[i], pos = 2, offset = 0, col = use_cols[i], font = 2, cex = 1.15)
  text(risk_times, yp, risk_mat[i, ], adj = c(0.5, 0.5), cex = 1.15)
}
par(op)

# =====================================================================
# 4 · OVERALL (BEFORE SPLIT) & 5-YEAR TIME-SPLIT + LRT (INCL. CHEMO)
# =====================================================================
rhs_main <- "age10 + size10 + grade_f + nodes + her2 + chemo"
rhs_h2   <- "age10 + size10 + grade_f + nodes + chemo"

d_h2 <- subset(d_aim3, her2 == "negative")
d_h2$hr <- droplevels(d_h2$hr); d_h2$ht <- droplevels(d_h2$ht)

ov_main <- run_aim3_block(d_aim3, rhs_main)
ov_h2   <- run_aim3_block(d_h2, rhs_h2)

cat("\n=== OVERALL MAIN (BEFORE SPLIT) ===\n")
print(ov_main$table, row.names = FALSE)
cat(sprintf("Overall Main Crude Interaction LRT:    chi2 = %.2f, df = %d, p = %.4f\n",
            ov_main$lrt_c[2, "Chisq"], ov_main$lrt_c[2, "Df"], ov_main$lrt_c[2, "Pr(>|Chi|)"]))
cat(sprintf("Overall Main Adjusted Interaction LRT: chi2 = %.2f, df = %d, p = %.4f\n",
            ov_main$chi2_int_a, ov_main$df_int_a, ov_main$p_int_a))

cat("\n=== OVERALL HER2- (BEFORE SPLIT) ===\n")
print(ov_h2$table, row.names = FALSE)
cat(sprintf("Overall HER2- Crude Interaction LRT:    chi2 = %.2f, df = %d, p = %.4f\n",
            ov_h2$lrt_c[2, "Chisq"], ov_h2$lrt_c[2, "Df"], ov_h2$lrt_c[2, "Pr(>|Chi|)"]))
cat(sprintf("Overall HER2- Adjusted Interaction LRT: chi2 = %.2f, df = %d, p = %.4f\n",
            ov_h2$chi2_int_a, ov_h2$df_int_a, ov_h2$p_int_a))

d_split <- survSplit(Surv(time_m, ev_bc) ~ ., data = d_aim3, cut = 60, episode = "ep")
d_split$period <- factor(d_split$ep, levels = 1:2, labels = c("0-5", ">5"))

sp_h2 <- subset(d_split, her2 == "negative")
sp_h2$hr <- droplevels(sp_h2$hr); sp_h2$ht <- droplevels(sp_h2$ht)
cat("\nBreast cancer deaths per period and group (main):\n")
print(with(subset(d_split, ev_bc == 1), table(period, group4)))   # how thin the later estimates are
cat("\nBreast cancer deaths per period and group (HER2-):\n")
print(with(subset(sp_h2, ev_bc == 1), table(period, group4)))

m_05 <- run_aim3_block(subset(d_split, period == "0-5"), rhs_main, "Surv(tstart, time_m, ev_bc)")
m_gt <- run_aim3_block(subset(d_split, period == ">5"),  rhs_main, "Surv(tstart, time_m, ev_bc)")
h_05 <- run_aim3_block(subset(sp_h2,   period == "0-5"), rhs_h2,   "Surv(tstart, time_m, ev_bc)")
h_gt <- run_aim3_block(subset(sp_h2,   period == ">5"),  rhs_h2,   "Surv(tstart, time_m, ev_bc)")

cat("\n--- Slide 3: Main 0-5 ---\n");  print(m_05$table, row.names = FALSE)
cat(sprintf("Interaction LRT within 0-5: chi2 = %.2f, p = %.3f\n", m_05$chi2_int_a, m_05$p_int_a))
cat("\n--- Slide 3: Main >5 ---\n");   print(m_gt$table, row.names = FALSE)
cat(sprintf("Interaction LRT after 5: chi2 = %.2f, p = %.3f\n", m_gt$chi2_int_a, m_gt$p_int_a))
cat("\n--- Slide 4: HER2- 0-5 ---\n"); print(h_05$table, row.names = FALSE)
cat("\n--- Slide 4: HER2- >5 ---\n");  print(h_gt$table, row.names = FALSE)

cat("\n=== MODEL N & EVENTS AUDIT ===\n")
audit_df <- data.frame(
  Block        = c("Overall_Main", "Overall_HER2-", "Main_0-5", "Main_>5", "HER2-_0-5", "HER2-_>5"),
  Model_rows_n = c(ov_main$n, ov_h2$n, m_05$n, m_gt$n, h_05$n, h_gt$n),
  Unique_subj  = c(length(unique(d_aim3$subj_id)), length(unique(d_h2$subj_id)),
                   length(unique(subset(d_split, period == "0-5")$subj_id)),
                   length(unique(subset(d_split, period == ">5")$subj_id)),
                   length(unique(subset(sp_h2, period == "0-5")$subj_id)),
                   length(unique(subset(sp_h2, period == ">5")$subj_id))),
  Events       = c(ov_main$nevent, ov_h2$nevent, m_05$nevent, m_gt$nevent, h_05$nevent, h_gt$nevent),
  stringsAsFactors = FALSE
)
print(audit_df, row.names = FALSE)

# =====================================================================
# 5 · TWO FOREST PLOTS (OVERALL + 5-YEAR TIME-SPLIT: MAIN & HER2-)
# =====================================================================
plot_period_forest(ov_main, m_05, m_gt, "Main model: adjusted HRs, overall and split at 5 years")
plot_period_forest(ov_h2,   h_05, h_gt, "HER2- only: adjusted HRs, overall and split at 5 years")

# =====================================================================
# 6 · PROPORTIONAL HAZARDS (PH) ASSUMPTION CHECK (MAIN OVERALL)
# =====================================================================
m_overall_main <- coxph(
  as.formula(paste("Surv(time_m, ev_bc) ~ ht * hr +", rhs_main)),
  data = d_aim3
)
zph_main <- cox.zph(m_overall_main)

cat("\n=== 6. PROPORTIONAL HAZARDS CHECK (MAIN OVERALL, SCHOENFELD RESIDUALS) ===\n")
print(zph_main)                                           # the "ht" row is the formal check that the HT effect changes over time
cat("\nFull adjusted main model (appendix table):\n")
print(round(exp(cbind(HR = coef(m_overall_main), confint(m_overall_main))), 2))
x60 <- approx(zph_main$time, zph_main$x, xout = 60)$y    # where 60 months sits on cox.zph's transformed time axis
sink()

