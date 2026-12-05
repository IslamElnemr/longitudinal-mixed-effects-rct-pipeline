# ==============================================================================
# run_all.R
# One-click runner for the Longitudinal Mixed-Effects RCT Pipeline.
# ==============================================================================

message("Step 1/2: Generating synthetic perioperative RCT dataset (n = 80)...")
source(file.path("R", "00_generate_synthetic_rct.R"))

message("Step 2/2: Fitting baseline-adjusted LMMs, Holm contrasts & 300-dpi figures...")
source(file.path("R", "01_mixed_effects_analysis.R"))

message("Pipeline finished successfully!")
