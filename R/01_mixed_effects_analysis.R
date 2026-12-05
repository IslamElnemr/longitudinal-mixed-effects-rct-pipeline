# ==============================================================================
# 01_mixed_effects_analysis.R
# Baseline-adjusted Longitudinal Linear Mixed-Effects Models (REML, Satterthwaite)
# for Perioperative RCTs: ANI, HR, MAP, and Postoperative VAS.
# Generates Type III ANOVA tables, Holm-adjusted emmeans contrasts, covariate-
# adjusted sensitivity analyses, and 300-dpi publication figures (solid white bg).
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(lme4)
  library(lmerTest)
  library(emmeans)
})

tables_dir <- file.path("output", "tables")
fig_dir    <- file.path("output", "figures")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir,    recursive = TRUE, showWarnings = FALSE)

dat <- read.csv(file.path("data", "synthetic_perioperative_rct.csv"), stringsAsFactors = FALSE) %>%
  mutate(
    patient_id = factor(patient_id),
    group      = factor(group, levels = c("Control", "Intervention")),
    sex        = factor(sex)
  )

# Helper to run baseline-adjusted LMM + Holm-adjusted contrasts
fit_longitudinal_lmm <- function(data, prefix, tps, has_baseline = TRUE, adjust_covs = FALSE) {
  cols <- paste0(prefix, "_", tps)
  if (has_baseline) {
    base_col  <- cols[1]
    post_cols <- cols[-1]
    post_tps  <- tps[-1]
    long <- data %>%
      mutate(baseline_val = .data[[base_col]]) %>%
      select(patient_id, group, age, sex, bmi, baseline_val, all_of(post_cols)) %>%
      pivot_longer(cols = all_of(post_cols), names_to = "timepoint", values_to = "outcome") %>%
      mutate(timepoint = factor(timepoint, levels = post_cols, labels = post_tps))
    rhs <- if (adjust_covs) {
      "group * timepoint + baseline_val + age + sex + bmi + (1 | patient_id)"
    } else {
      "group * timepoint + baseline_val + (1 | patient_id)"
    }
  } else {
    long <- data %>%
      select(patient_id, group, age, sex, bmi, all_of(cols)) %>%
      pivot_longer(cols = all_of(cols), names_to = "timepoint", values_to = "outcome") %>%
      mutate(timepoint = factor(timepoint, levels = cols, labels = tps))
    rhs <- if (adjust_covs) {
      "group * timepoint + age + sex + bmi + (1 | patient_id)"
    } else {
      "group * timepoint + (1 | patient_id)"
    }
  }

  mod <- lmerTest::lmer(as.formula(paste("outcome ~", rhs)), data = long, REML = TRUE)
  aov_tab <- as.data.frame(anova(mod, type = 3, ddf = "Satterthwaite")) %>%
    rownames_to_column("Term")
  emm <- emmeans::emmeans(mod, ~ group | timepoint)
  con <- summary(emmeans::contrast(emm, method = "revpairwise", adjust = "holm"), infer = c(TRUE, TRUE)) %>%
    as.data.frame()
  sw  <- shapiro.test(residuals(mod))

  list(model = mod, anova = aov_tab, emm = as.data.frame(emm), contrasts = con, shapiro = sw)
}

ani_tps <- c("Baseline", "Post_Ind", "Block_10m", "Incision", "Intra_15m",
             "Intra_30m", "Intra_45m", "Intra_60m", "Intra_75m", "Intra_90m",
             "Intra_105m", "Intra_120m")
hr_tps  <- c("Baseline", "Post_Ind", "Block_10m", "Incision", "Intra_15m",
             "Intra_30m", "Intra_45m", "Intra_60m", "Post_15m", "Post_2h",
             "Post_6h", "Post_12h", "Post_18h", "Post_24h")
vas_tps <- c("Post_0h", "Post_2h", "Post_6h", "Post_12h", "Post_18h", "Post_24h")

res_ani     <- fit_longitudinal_lmm(dat, "ANI", ani_tps, has_baseline = TRUE,  adjust_covs = FALSE)
res_ani_adj <- fit_longitudinal_lmm(dat, "ANI", ani_tps, has_baseline = TRUE,  adjust_covs = TRUE)
res_hr      <- fit_longitudinal_lmm(dat, "HR",  hr_tps,  has_baseline = TRUE,  adjust_covs = FALSE)
res_map     <- fit_longitudinal_lmm(dat, "MAP", hr_tps,  has_baseline = TRUE,  adjust_covs = FALSE)
res_vas     <- fit_longitudinal_lmm(dat, "VAS", vas_tps, has_baseline = FALSE, adjust_covs = FALSE)

# Export CSV tables
write.csv(res_ani$anova,         file.path(tables_dir, "Table1_ANI_LMM_ANOVA.csv"), row.names = FALSE)
write.csv(res_ani$contrasts,     file.path(tables_dir, "Table2_ANI_Holm_Contrasts.csv"), row.names = FALSE)
write.csv(res_ani_adj$anova,     file.path(tables_dir, "Table3_ANI_Adjusted_Sensitivity_ANOVA.csv"), row.names = FALSE)
write.csv(res_hr$contrasts,      file.path(tables_dir, "Table4_HR_Holm_Contrasts.csv"), row.names = FALSE)
write.csv(res_map$contrasts,     file.path(tables_dir, "Table5_MAP_Holm_Contrasts.csv"), row.names = FALSE)
write.csv(res_vas$contrasts,     file.path(tables_dir, "Table6_VAS_Holm_Contrasts.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# Publication-Ready 300-dpi Figures (Solid White Background)
# ------------------------------------------------------------------------------
grp_cols <- c("Control" = "#D55E00", "Intervention" = "#0072B2")
clean_theme <- theme_classic(base_size = 11) +
  theme(
    plot.background  = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 12, color = "#1B365D"),
    axis.text.x      = element_text(angle = 40, hjust = 1, size = 9)
  )

make_traj_plot <- function(data, prefix, tps, ylab, title_txt) {
  cols <- paste0(prefix, "_", tps)
  summ <- data %>%
    select(group, all_of(cols)) %>%
    pivot_longer(-group, names_to = "tp", values_to = "val") %>%
    mutate(tp = factor(tp, levels = cols, labels = gsub("_", " ", tps))) %>%
    group_by(group, tp) %>%
    summarise(
      n_obs = sum(!is.na(val)),
      m     = mean(val, na.rm = TRUE),
      ci    = qt(0.975, df = pmax(1, n_obs - 1)) * sd(val, na.rm = TRUE) / sqrt(n_obs),
      .groups = "drop"
    )
  ggplot(summ, aes(x = tp, y = m, color = group, group = group, shape = group)) +
    geom_line(linewidth = 1.1, position = position_dodge(width = 0.18)) +
    geom_errorbar(aes(ymin = m - ci, ymax = m + ci), width = 0.15, linewidth = 0.7,
                  position = position_dodge(width = 0.18)) +
    geom_point(size = 2.4, position = position_dodge(width = 0.18)) +
    scale_color_manual(values = grp_cols, name = NULL) +
    scale_shape_manual(values = c(16, 17), name = NULL) +
    labs(x = NULL, y = ylab, title = title_txt) +
    clean_theme
}

p_ani <- make_traj_plot(dat, "ANI", ani_tps, "ANI (Mean +/- 95% CI)", "A. Analgesia Nociception Index (ANI)")
p_hr  <- make_traj_plot(dat, "HR",  hr_tps,  "Heart Rate, bpm (Mean +/- 95% CI)", "B. Heart Rate (HR)")
p_map <- make_traj_plot(dat, "MAP", hr_tps,  "MAP, mmHg (Mean +/- 95% CI)", "C. Mean Arterial Pressure (MAP)")
p_vas <- make_traj_plot(dat, "VAS", vas_tps, "Pain VAS, 0-10 (Mean +/- 95% CI)", "D. Postoperative Pain (VAS)")

fig1 <- ((p_ani | p_vas) / (p_hr | p_map)) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")

ggsave(file.path(fig_dir, "Figure1_longitudinal_trajectories.png"), fig1, width = 13.0, height = 8.6, dpi = 300, bg = "white")

# Figure 2: Primary ANI LMM Residual Diagnostics (Fitted vs Residuals + Q-Q Plot)
diag_df <- tibble(fitted = fitted(res_ani$model), resid = residuals(res_ani$model))

p_d1 <- ggplot(diag_df, aes(x = fitted, y = resid)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
  geom_point(alpha = 0.45, color = "#0072B2", size = 1.6) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, color = "#D55E00", linewidth = 0.9) +
  labs(x = "Fitted Values", y = "Residuals", title = "Residuals vs. Fitted (ANI LMM)") +
  clean_theme + theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

p_d2 <- ggplot(diag_df, aes(sample = resid)) +
  stat_qq(alpha = 0.45, color = "#0072B2", size = 1.6) +
  stat_qq_line(color = "#D55E00", linewidth = 0.9) +
  labs(x = "Theoretical Quantiles", y = "Sample Quantiles",
       title = sprintf("Normal Q-Q Plot (Shapiro-Wilk p = %.3f)", res_ani$shapiro$p.value)) +
  clean_theme + theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

fig2 <- p_d1 | p_d2
ggsave(file.path(fig_dir, "Figure2_LMM_residual_diagnostics.png"), fig2, width = 10.5, height = 4.6, dpi = 300, bg = "white")

cat("Mixed-effects analysis & figures completed! Outputs saved to output/\n")
cat(sprintf("Primary ANI interaction F = %.2f, p = %.4g\n",
            res_ani$anova$`F value`[res_ani$anova$Term == "group:timepoint"],
            res_ani$anova$`Pr(>F)`[res_ani$anova$Term == "group:timepoint"]))
