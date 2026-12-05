# ==============================================================================
# 00_generate_synthetic_rct.R
# Generates a 100% synthetic randomized controlled trial dataset (n = 80;
# 40 Control vs 40 Intervention) with longitudinal repeated measurements of
# ANI (12 timepoints), HR (14 timepoints), MAP (14 timepoints), and VAS (6
# postoperative timepoints). Zero real patient or client data are used.
# ==============================================================================

set.seed(2026)

n_per_arm <- 40
n <- 2 * n_per_arm
dir.create("data", recursive = TRUE, showWarnings = FALSE)

patient_id <- sprintf("RCT-%03d", seq_len(n))
group      <- rep(c("Control", "Intervention"), each = n_per_arm)
is_trt     <- as.integer(group == "Intervention")
age        <- round(pmin(72, pmax(20, rnorm(n, 43, 11))), 0)
sex        <- sample(c("Male", "Female"), n, replace = TRUE, prob = c(0.45, 0.55))
bmi        <- round(pmin(38, pmax(19, rnorm(n, 27.2, 4.1))), 1)

# Random patient-level intercepts
u_ani <- rnorm(n, 0, 5.5)
u_hr  <- rnorm(n, 0, 7.0)
u_map <- rnorm(n, 0, 6.5)
u_vas <- rnorm(n, 0, 0.7)

# ---- 1) ANI (12 timepoints; higher = better analgesia / parasympathetic tone) ----
ani_tps <- c("Baseline", "Post_Ind", "Block_10m", "Incision", "Intra_15m",
             "Intra_30m", "Intra_45m", "Intra_60m", "Intra_75m", "Intra_90m",
             "Intra_105m", "Intra_120m")
ani_ctrl_mean <- c(62, 65, 64, 48, 51, 53, 54, 55, 56, 57, 58, 59)
ani_trt_diff  <- c( 0,  1,  8, 16, 15, 14, 13, 12, 11, 10,  9,  8)

ani_mat <- sapply(seq_along(ani_tps), function(j) {
  round(pmin(98, pmax(20, ani_ctrl_mean[j] + ani_trt_diff[j] * is_trt + u_ani + rnorm(n, 0, 4.5))), 1)
})
colnames(ani_mat) <- paste0("ANI_", ani_tps)

# ---- 2) HR (14 timepoints; lower blunted stress response in Intervention) ----
hr_tps <- c("Baseline", "Post_Ind", "Block_10m", "Incision", "Intra_15m",
            "Intra_30m", "Intra_45m", "Intra_60m", "Post_15m", "Post_2h",
            "Post_6h", "Post_12h", "Post_18h", "Post_24h")
hr_ctrl_mean <- c(80, 76, 77, 94, 91, 88, 86, 85, 89, 87, 85, 83, 81, 80)
hr_trt_diff  <- c( 0, -1, -4,-13,-12,-10, -9, -8,-10, -8, -6, -4, -3, -2)

hr_mat <- sapply(seq_along(hr_tps), function(j) {
  round(pmin(130, pmax(52, hr_ctrl_mean[j] + hr_trt_diff[j] * is_trt + u_hr + rnorm(n, 0, 4.2))), 0)
})
colnames(hr_mat) <- paste0("HR_", hr_tps)

# ---- 3) MAP (14 timepoints) ----
map_ctrl_mean <- c(88, 80, 81, 98, 94, 91, 89, 88, 93, 91, 89, 88, 87, 86)
map_trt_diff  <- c( 0, -1, -3,-11,-10, -8, -7, -6, -8, -6, -5, -3, -2, -1)

map_mat <- sapply(seq_along(hr_tps), function(j) {
  round(pmin(125, pmax(60, map_ctrl_mean[j] + map_trt_diff[j] * is_trt + u_map + rnorm(n, 0, 4.0))), 0)
})
colnames(map_mat) <- paste0("MAP_", hr_tps)

# ---- 4) Postoperative VAS (6 timepoints; 0-10 pain scale) ----
vas_tps <- c("Post_0h", "Post_2h", "Post_6h", "Post_12h", "Post_18h", "Post_24h")
vas_ctrl_mean <- c(5.6, 5.2, 4.8, 4.2, 3.6, 3.1)
vas_trt_diff  <- c(-2.6, -2.3, -1.9, -1.3, -0.8, -0.5)

vas_mat <- sapply(seq_along(vas_tps), function(j) {
  round(pmin(10, pmax(0, vas_ctrl_mean[j] + vas_trt_diff[j] * is_trt + u_vas + rnorm(n, 0, 0.85))), 1)
})
colnames(vas_mat) <- paste0("VAS_", vas_tps)

rct_df <- cbind(
  data.frame(patient_id, group, age, sex, bmi, stringsAsFactors = FALSE),
  as.data.frame(ani_mat),
  as.data.frame(hr_mat),
  as.data.frame(map_mat),
  as.data.frame(vas_mat)
)

out_path <- file.path("data", "synthetic_perioperative_rct.csv")
write.csv(rct_df, out_path, row.names = FALSE)
cat(sprintf("Synthetic perioperative RCT (n = %d; Control = %d, Intervention = %d) saved to: %s\n",
            n, sum(group == "Control"), sum(group == "Intervention"), out_path))
