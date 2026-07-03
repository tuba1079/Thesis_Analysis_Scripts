#  Yeh script IPe aur doosre variables ka
# statistical analysis karta hai. lmerTest library use hui
# hai jo Kenward-Roger method se degrees of freedom calculate
# karay ga  — zyada accurate results ke liye.

library(lmerTest)   # Linear Mixed Model ANOVA |  Mixed model ke liye
library(emmeans)    # Post-hoc analysis        | Baad mein groups compare karne ke liye
library(ggplot2)    # Graphs banana             |  Publication ke liye graphs

# ── Helper: partial eta squared from F, numerator df, denominator df ──
eta_p_from_F <- function(F_value, df_effect, df_error) {
  (F_value * df_effect) / ((F_value * df_effect) + df_error)
}

# Optional for assumption checks
if(!require(car, quietly = TRUE)) {
  message("Package 'car' not found. Install it for Levene's test: install.packages('car')")
}

#  SET THIS PATH to your results_IPe.csv location
DATA_FILE <- "results_IPe.csv"   # ya csv path

# ── 1. LOAD DATA ─
#  CSV file load ki
data        <- read.csv(DATA_FILE, stringsAsFactors = FALSE, check.names = FALSE)
names(data)[1] <- "id"
names(data)    <- trimws(names(data))

cat("=== DATA LOADED ===\n")
cat("Rows        :", nrow(data), "\n")
cat("Participants:", length(unique(data$id)), "\n")
cat("Groups      :", paste(unique(data$group), collapse=", "), "\n")
cat("Hands       :", paste(unique(data$hand),  collapse=", "), "\n\n")

#  Agar 84 rows nahi hon gi toh warning dikhaye ga
if (nrow(data) != 84) {
  warning(paste("Expected 84 rows but got", nrow(data), nrow(data) ))
}

# ── 2. RECODE VARIABLES 
# 'nonparetic' ko 'better' aur 'paretic' ko 'weaker' kar do
# isse paper ke terminology se match hoga
# to avoid confusion and easy understanding. labels will be reverted in figures to actual.
data$hand <- ifelse(data$hand == "nonparetic", "better", "weaker")

# Agar "time_per_lap" variable nahi hai toh "speed_time_per_lap" ko use karo
if (!"time_per_lap" %in% names(data))
  data$time_per_lap <- data$speed_time_per_lap

#  Sab grouping variables ko factors banaye ga
data$id    <- factor(data$id)
data$group <- factor(data$group, levels = c("control", "stroke"))
data$hand  <- factor(data$hand,  levels = c("better",  "weaker"))

# Sirf woh participants rakho jinke dono haathon ka data hai
complete_ids <- names(which(table(data$id) == 2))
dc <- data[data$id %in% complete_ids, ]
dc_ipe <- dc

# Display labels only for plots
dc$group_label <- ifelse(dc$group == "control", "Healthy Controls", "Stroke Patients")

dc$hand_plot <- factor(
  dc$hand,
  levels = c("better", "weaker"),
  labels = c("Dominant / Non-paretic", "Non-dominant / Paretic")
)

cat("Participants with both hands:", length(complete_ids), "\n")
cat("Rows in analysis            :", nrow(dc), "\n")
if (nrow(dc) == 84) cat("STATUS: COMPLETE (84 rows) ✓\n\n") else
  cat(sprintf("STATUS: INCOMPLETE — missing %d rows \n\n",
              84 - nrow(dc), 84 - nrow(dc)))

cat("Cell counts:\n")
print(table(dc$group, dc$hand))
cat("\n")

# ── 3. DESCRIPTIVE STATISTICS 
#  Yahan saare variables ke mean, SD, SE print hote hain
cat("=== DESCRIPTIVES (Sab Variables ka Summary) ===\n")

desc_fn <- function(var, label) {
  cat("--", label, "--\n")
  out <- aggregate(dc[[var]] ~ group + hand, data = dc,
                   FUN = function(x) c(n     = length(x),
                                       mean  = round(mean(x), 3),
                                       sd    = round(sd(x),   3),
                                       se    = round(sd(x)/sqrt(length(x)), 3),
                                       CI_lo = round(mean(x) - qt(0.975, length(x)-1) * sd(x)/sqrt(length(x)), 3),
                                       CI_hi = round(mean(x) + qt(0.975, length(x)-1) * sd(x)/sqrt(length(x)), 3)))
  out2        <- do.call(data.frame, out)
  names(out2) <- c("group","hand","n","mean","sd","se","CI_lo","CI_hi")
  print(out2)
  cat("\n")
  invisible(out2)
}

desc_IPe  <- desc_fn("IPe",          "IPe (bits/s)                     — Performance index")
desc_bias <- desc_fn("bias",         "Bias (We/W ×100, %)              — Track mein kitna spread tha")
desc_tpl  <- desc_fn("time_per_lap", "Time per Lap (s/lap) [Speed]     — Har chakkar mein laga waqt")


# ── 5. IPe ANOVA USING LINEAR MIXED MODEL (Kenward-Roger) ────
# Why LMM: same participant measures both hands (within-subject
# correlation). Random intercept (1|id) accounts for individual
# baseline differences. Kenward-Roger df gives accurate small-
# sample inference for unbalanced / mixed designs.

cat("ANOVA: IPe (bits/s) — lmerTest with Kenward-Roger df\n")
m_ipe <- lmer(IPe ~ group * hand + (1 | id), data = dc_ipe)
anova_ipe <- anova(m_ipe, ddf = "Kenward-Roger")
print(anova_ipe)


# Partial eta squared for IPe
eta_group_ipe <- eta_p_from_F(
  anova_ipe["group", "F value"],
  anova_ipe["group", "NumDF"],
  anova_ipe["group", "DenDF"]
)

eta_hand_ipe <- eta_p_from_F(
  anova_ipe["hand", "F value"],
  anova_ipe["hand", "NumDF"],
  anova_ipe["hand", "DenDF"]
)

eta_int_ipe <- eta_p_from_F(
  anova_ipe["group:hand", "F value"],
  anova_ipe["group:hand", "NumDF"],
  anova_ipe["group:hand", "DenDF"]
)

cat(sprintf("  η²p — Group=%.3f | Hand=%.3f | G×H=%.3f\n",
            eta_group_ipe, eta_hand_ipe, eta_int_ipe))

F_group <- anova_ipe["group", "F value"]
F_hand  <- anova_ipe["hand", "F value"]
F_int   <- anova_ipe["group:hand", "F value"]
p_group <- anova_ipe["group", "Pr(>F)"]
p_hand  <- anova_ipe["hand", "Pr(>F)"]
p_int   <- anova_ipe["group:hand", "Pr(>F)"]

cat(sprintf("\n  Group:      F(1,40) = %6.2f, p %s\n", F_group, ifelse(p_group<.001,"< .001",sprintf("%.3f",p_group))))
cat(sprintf("  Hand:       F(1,40) = %6.2f, p %s\n", F_hand,  ifelse(p_hand<.001,"< .001",sprintf("%.3f",p_hand))))
cat(sprintf("  Group×Hand: F(1,40) = %6.2f, p %s\n", F_int,   ifelse(p_int<.001,"< .001",sprintf("%.3f",p_int))))

# ASSUMPTION CHECKS FOR IPe MIXED MODEL 
cat("\n=== DIAGNOSTICS FOR IPe LINEAR MIXED MODEL ===\n")

# Save diagnostic plots to PDF
pdf("diagnostics_IPe_mixed.pdf", width = 7, height = 5)
par(mfrow = c(1,2))

# 1. Residuals vs fitted (homoscedasticity)
res_vals <- resid(m_ipe)
fit_vals <- fitted(m_ipe)
plot(fit_vals, res_vals, 
     main = "Residuals vs Fitted", 
     xlab = "Fitted values", ylab = "Residuals",
     col = "blue", pch = 16)
abline(h = 0, lty = 2, col = "red")

# 2. Normal Q-Q plot of residuals
qqnorm(res_vals, main = "Normal Q-Q Plot of Residuals", col = "blue", pch = 16)
qqline(res_vals, col = "red", lwd = 2)

dev.off()
cat("Saved diagnostic plots to diagnostics_IPe_mixed.pdf\n")

# Shapiro-Wilk normality test
shap <- shapiro.test(res_vals)
cat("Shapiro-Wilk normality test: W =", round(shap$statistic, 4), 
    ", p =", format(shap$p.value, digits = 4), "\n")
if(shap$p.value < 0.05) {
  cat("  Residuals deviate significantly from normality.\n")
} else {
  cat("  Residuals appear normally distributed.\n")
}

# Levene's test for homogeneity of variances (using group*hand)
if(require(car, quietly = TRUE)) {
  dc_ipe$.resid <- res_vals
  levene_res <- car::leveneTest(.resid ~ group * hand, data = dc_ipe)
  print(levene_res)
  if(!is.na(levene_res$`Pr(>F)`[1]) && levene_res$`Pr(>F)`[1] < 0.05) {
    cat("  ⚠ Variances are not homogeneous across groups.\n")
  } else {
    cat("  ✓ Homogeneity of variance assumption satisfied.\n")
  }
  dc_ipe$.resid <- NULL   # clean up
} else {
  cat("Install 'car' package for Levene's test: install.packages('car')\n")
}

# Check random intercepts normality
if(require(lme4, quietly = TRUE)) {
  rand_int <- ranef(m_ipe)$id[,1]
  cat("\nShapiro-Wilk test for random intercepts: W =", 
      round(shapiro.test(rand_int)$statistic, 4),
      ", p =", format(shapiro.test(rand_int)$p.value, digits = 4), "\n")
}


# ── 6. POST-HOC FOR IPe USING emmeans ─
cat("\n-- Post-hoc: hand within each group (BH correction) --\n")

cat("\nHand within each group (paired):\n")
emm_h <- emmeans::emmeans(m_ipe, ~ hand | group)
ph_h  <- as.data.frame(pairs(emm_h, adjust = "none"))
ph_h$p.BH <- p.adjust(ph_h$p.value, method = "BH")
print(ph_h[, c("group", "contrast", "estimate", "p.value", "p.BH")])

cat("\n-- Post-hoc: group within each hand (BH correction) --\n")
emm_g <- emmeans::emmeans(m_ipe, ~ group | hand)
ph_g  <- as.data.frame(pairs(emm_g, adjust = "none"))
ph_g$p.BH <- p.adjust(ph_g$p.value, method = "BH")
print(ph_g[, c("hand", "contrast", "estimate", "p.value", "p.BH")])

# ── 7. OTHER VARIABLES ANOVA ──
run_lmer <- function(var, label) {
  
  cat("\n\n==========================================\n")
  cat("MIXED MODEL ANOVA:", label, "\n")
  cat("==========================================\n")
  
  m   <- lmer(as.formula(paste0(var, " ~ group * hand + (1|id)")), data = dc)
  tbl <- anova(m, ddf = "Kenward-Roger")
  print(tbl)
  
  # Effect sizes (partial eta squared)
  ss <- as.data.frame(tbl)
  cat(sprintf("\n  η²p — Group=%.3f | Hand=%.3f | G×H=%.3f\n",
              eta_p_from_F(ss["group",     "F value"], ss["group",     "NumDF"], ss["group",     "DenDF"]),
              eta_p_from_F(ss["hand",      "F value"], ss["hand",      "NumDF"], ss["hand",      "DenDF"]),
              eta_p_from_F(ss["group:hand","F value"], ss["group:hand","NumDF"], ss["group:hand","DenDF"])))
  
  # Shapiro-Wilk
  sh <- shapiro.test(resid(m))
  cat(sprintf("  Shapiro-Wilk: W=%.4f  p=%.4f  %s\n",
              sh$statistic, sh$p.value,
              ifelse(sh$p.value >= .05, "✓ normal", "! non-normal — use ART")))
  
  # Levene
  tmp <- dc; tmp$.y <- tmp[[var]]
  lev <- car::leveneTest(.y ~ group * hand, data = tmp)
  cat(sprintf("  Levene's:     F=%.3f   p=%.4f  %s\n",
              lev$`F value`[1], lev$`Pr(>F)`[1],
              ifelse(lev$`Pr(>F)`[1] >= .05, "✓ homogeneous", "! heterogeneous")))
}

run_lmer("time_per_lap", "Speed: Time per Lap (s/lap)")
run_lmer("bias",         "Bias (We/W)")

# ── 7. ART NON-PARAMETRIC ────────────────────────────────────
# Used when normality assumption is violated (speed, bias).
# ART supports full factorial design including interaction terms.
# Reference: Wobbrock et al. (2011), CHI

cat("\n\n=== ART NON-PARAMETRIC ===\n")

# Install/load ARTool if needed
if (!require(ARTool, quietly = TRUE)) {
  install.packages("ARTool")
  library(ARTool)
} else {
  library(ARTool)
}

run_art <- function(var, label) {
  cat("\n--", label, "--\n")
  m_art <- ARTool::art(as.formula(paste0(var," ~ group * hand + (1|id)")), data=dc)
  print(anova(m_art))
  invisible(m_art)
}

# Full factorial non-parametric tests
art_time <- run_art("time_per_lap", "Time per Lap")
art_bias <- run_art("bias",         "Bias")


# ── 8. WILCOXON FOLLOW-UPS ───────────────────────────────────
run_wilcox <- function(var, label) {
  cat("\n-- Wilcoxon follow-ups:", label, "--\n")
  cat("Within-group (paired):\n")
  for (g in levels(dc$group)) {
    d_g     <- dc[dc$group==g,]
    bv      <- d_g[d_g$hand=="better", c("id",var)]
    wv      <- d_g[d_g$hand=="weaker", c("id",var)]
    names(bv)[2] <- "b"; names(wv)[2] <- "w"
    pd      <- merge(bv, wv, by="id")
    t       <- wilcox.test(pd$b, pd$w, paired=TRUE, exact=FALSE)
    cat(sprintf("  %s: V=%.0f  p=%.4f\n", g, t$statistic, t$p.value))
  }
  cat("Between-group (independent):\n")
  for (h in levels(dc$hand)) {
    d_h <- dc[dc$hand==h,]
    t   <- wilcox.test(as.formula(paste0(var,"~group")), data=d_h, exact=FALSE)
    cat(sprintf("  %s: W=%.0f  p=%.4f\n", h, t$statistic, t$p.value))
  }
}

run_wilcox("time_per_lap", "Time per Lap")
run_wilcox("bias",         "Bias")


# ── 9. FIGURES ─
# ── 9. FIGURES ─
OUT_DIR <- dirname(DATA_FILE)

# Function for hand × group line plots
make_plot <- function(var, title, ylab, fname) {
  
  agg <- aggregate(dc[[var]] ~ group_label + hand_plot, data = dc,
                   FUN = function(x) c(mean = mean(x), sd = sd(x)))
  agg <- do.call(data.frame, agg)
  names(agg) <- c("group_label", "hand_plot", "mean", "sd")
  
  p <- ggplot(agg, aes(x = hand_plot, y = mean,
                       colour = group_label, group = group_label)) +
    geom_line(linewidth = 1, position = position_dodge(0.2)) +
    geom_point(size = 4, position = position_dodge(0.2)) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                  width = 0.1, linewidth = 0.8,
                  position = position_dodge(0.2)) +
    geom_jitter(data = dc,
                aes(x = hand_plot, y = .data[[var]], colour = group_label),
                width = 0.08, alpha = 0.35, size = 1.5,
                inherit.aes = FALSE) +
    scale_colour_manual(values = c("Healthy Controls" = "#2166AC",
                                   "Stroke Patients" = "#D6604D"),
                        name = NULL) +
    labs(title = title, x = NULL, y = ylab,
         caption = "Points = mean ± SD | dots = participant × hand values") +
    theme_bw(base_size = 12) +
    theme(legend.position = "top",
          panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", hjust = 0.5))
  
  ggsave(file.path(OUT_DIR, fname), p, width = 5.5, height = 5, dpi = 300)
  cat("Saved figure:", file.path(OUT_DIR, fname), "\n")
}

# Existing plots with corrected labels
make_plot("IPe",          "Index of Effective Performance", "IPe (bits/s)", "fig_IPe.png")
make_plot("time_per_lap", "Speed: Time per Lap",            "Time/lap (s)", "fig_speed.png")
make_plot("bias",         "Bias (We/W ×100)",               "Bias (%)",     "fig_bias.png")


# Extra plot: Stroke vs Healthy IPe comparison
# Uses participant × hand rows from results_IPe.csv.
# These values are already median-aggregated across three trials.

p_group_plot <- ggplot(dc, aes(x = group_label, y = IPe, fill = group_label)) +
  geom_boxplot(alpha = 0.75, outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.45, color = "gray30", size = 1.7) +
  stat_summary(fun = mean, geom = "point",
               shape = 23, size = 4, fill = "green", color = "black") +
  scale_fill_manual(values = c("Healthy Controls" = "#7FBF7B",
                               "Stroke Patients" = "#F8766D")) +
  labs(title = "IPe Comparison: Stroke vs Healthy Controls",
       x = NULL,
       y = "IPe (bits/s)",
       caption = "Each point = participant × hand value; values are median-aggregated across three trials") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none",
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(file.path(OUT_DIR, "fig_IPe_stroke_vs_healthy.png"),
       p_group_plot, width = 6, height = 5, dpi = 300)

cat("Saved figure:", file.path(OUT_DIR, "fig_IPe_stroke_vs_healthy.png"), "\n")
# ── 9. SAVE RESULTS ─
results_tbl <- data.frame(
  Variable = c("IPe","IPe","IPe"),
  Effect   = c("Group","Hand","Group×Hand"),
  F        = round(c(F_group, F_hand, F_int), 2),
  p        = round(c(p_group, p_hand, p_int), 4)
)

write.csv(results_tbl, file.path(OUT_DIR, "ANOVA_results.csv"), row.names = FALSE)
write.csv(desc_IPe,    file.path(OUT_DIR, "descriptives_IPe.csv"),  row.names = FALSE)
write.csv(desc_bias,   file.path(OUT_DIR, "descriptives_bias.csv"), row.names = FALSE)
write.csv(desc_tpl,    file.path(OUT_DIR, "descriptives_speed.csv"),row.names = FALSE)

cat("\nSaved: ANOVA_results.csv\n")
cat("Saved: descriptives_IPe.csv\n")
cat("Saved: descriptives_bias.csv\n")
cat("Saved: descriptives_speed.csv\n")
cat("ANOVA_results, descriptives (IPe, bias, speed)\n")

cat("DONE\n")