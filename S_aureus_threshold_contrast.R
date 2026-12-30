#!/usr/bin/env Rscript
# ============================================================================
# S_aureus_threshold_contrast.R
# Threshold vs. conditioned-mechanism quantitative contrast — S. aureus
# pre-formed-toxin QMRA. Mirrors the Salmonellla-paper QMRA_selection_diagram.R
# conventions.
#
# Goal: quantify the error of the "matrix- and type-blind 10^5 CFU/g threshold"
#   Threshold model  : illness <=> N >= 10^5 CFU/g (regardless of matrix or type)
#   Conditioned model: illness <=> production gate(M) x [toxin(N) >= type-specific dose]
#
# Honest boundaries (carried into the paper's Discussion):
#   1) Production gate = Ding et al. 2016 original logistic (Table 3, full 10
#      coefficients; full text obtained). The model is P(SEA detected >= 0.25
#      ng/ml | aw, pH, T), calibrated in TSB broth and validated in UHT milk;
#      applying it to cooked meat/salad is an extrapolation — itself evidence of
#      the matrix mismatch.
#   2) "toxin ∝ cell count" linear scaling: 10^5 -> 0.1 μg, a magnitude assumption.
#   3) SEA dose uses the ICMSF 0.1–1 μg lower bound (0.1 μg), consistent with the
#      threshold's own premise so the comparison stays fair; SEB 25 μg (≈250× the
#      SEA dose threshold).
# ============================================================================

## 0. Model specification ----------------------------------------------------

dose_threshold <- c(SEA = 0.1, SEB = 25)   # μg; no reliable SEC dose, so quantify SEA/SEB only

# Production gate = Ding et al. 2016 (J. Food Prot. 79(1):148-152, doi:10.4315/0362-028X.JFP-15-161)
# Table 3 full 10 coefficients (a0-a9), bw = sqrt(1 - aw):
#   Logit(p) = a0 + a1·bw + a2·pH + a3·T + a4·bw·pH + a5·bw·T + a6·pH·T + a7·bw^2 + a8·pH^2 + a9·T^2
# Verified against the paper's Table 1 (24 observed points, incl. its self-reported
# over-/under-estimate points); the full 10-term form reproduces them.
# Note: the "6 significant terms" equation printed in the paper body is a typesetting
# truncation; the full 10 terms must be used in practice.
prod_gate <- function(pH, aw, T) {
  bw <- sqrt(1 - aw)
  logit <- -146.9 + 575.3*bw + 21.3353*pH - 0.2442*T -
            54.7167*bw*pH - 9.0328*bw*T + 0.5187*pH*T -
            232.8*bw^2 - 1.2628*pH^2 + 0.0126*T^2
  1 / (1 + exp(-logit))
}

# Toxin–cell linear scaling: 10^5 -> 0.1 μg (the ICMSF/FDA threshold's own premise)
toxin_ug <- function(N) 0.1 * (N / 1e5)

# Threshold model: N >= 10^5 -> illness (10^5 judged as poisoning; the Chinese QMRA convention)
threshold_illness <- function(N) as.numeric(N >= 1e5)

# Conditioned model: production gate x toxin dose meeting the type-specific threshold
conditioned_illness <- function(N, pH, aw, T, type) {
  prod_gate(pH, aw, T) * as.numeric(toxin_ug(N) >= dose_threshold[type])
}

## 1. Grid contrast (matrix regime x toxin type) -----------------------------

# Note: the Ding model is valid only within calibration range pH 5.0–7.0 / a_W 0.86–0.99 /
# T 10–30°C; polynomial extrapolation outside it is unstable (e.g. a spurious P≈0.96 at
# pH 4.5). The grid therefore uses in-range points only.
grid <- expand.grid(
  pH   = c(5.0, 6.0, 7.0),
  aw   = c(0.86, 0.93, 0.99),
  T    = c(10, 20, 30),
  type = c("SEA", "SEB"),
  stringsAsFactors = FALSE
)
N_fixed <- 1e5

grid$P_threshold   <- threshold_illness(N_fixed)          # always 1 (N fixed at 10^5 exactly triggers the threshold)
grid$P_conditioned <- mapply(function(p, a, t, ty) conditioned_illness(N_fixed, p, a, t, ty),
                             grid$pH, grid$aw, grid$T, grid$type)
grid$regime <- with(grid, ifelse(T < 15, "cold T=10",
                          ifelse(aw <= 0.86, "boundary a_W=0.86",
                          ifelse(pH <= 5.0 & T <= 20, "boundary pH=5.0 (T=20)", "permissive"))))
grid$overestimate <- grid$P_threshold > grid$P_conditioned + 1e-9

cat("=== Grid contrast (N=10^5, threshold always judges 'ill') ===\n")
print(grid[, c("regime","pH","aw","T","type","P_threshold","P_conditioned","overestimate")],
      row.names = FALSE)

## 2. SEB magnitude offset ---------------------------------------------------

# SEB needs 25/0.1 = 250x the toxin -> if toxin ∝ cell count, SEB illness count = 10^5 x 250
N_SEB_need <- 1e5 * (dose_threshold["SEB"] / dose_threshold["SEA"])
seb_offset_log <- log10(N_SEB_need / 1e5)
cat("\n=== SEB offset ===\n")
cat(sprintf("SEB illness cell count ≈ %.2e CFU/g; %.2f log above 10^5\n", N_SEB_need, seb_offset_log))

## 3. Shanghai salad single point (conditional sensitivity: risk vs pH) ------

# Shanghai 2018: 0.04%/meal, 518,100 cases/yr, based on the 10^5 threshold, no pH/a_W measured
# Conditional re-analysis: at a given pH, threshold risk x production gate ≈ true risk (SEA-dominated)
pH_seq <- seq(5.0, 7.0, by = 0.1)   # within calibration range pH 5.0–7.0 only
aw_salad <- 0.99   # high-water-activity salad assumption
T_salad  <- 25     # temperature-abuse (room temperature) assumption

gate_sea <- sapply(pH_seq, function(p) prod_gate(p, aw_salad, T_salad))
shanghai_risk_threshold <- 4e-4            # 0.04%/meal
shanghai_risk_cond     <- shanghai_risk_threshold * gate_sea   # conditional re-estimate

cat("\n=== Shanghai salad conditional sensitivity (Ding model, within pH 5.0–7.0 calibration) ===\n")
for (p in c(5.0, 5.5, 6.0, 7.0)) {
  g <- prod_gate(p, aw_salad, T_salad)
  cat(sprintf("pH=%.1f  gate=%.3f -> risk %.2e/meal (threshold 4.0e-4), ~%.0fx lower\n",
              p, g, shanghai_risk_threshold * g, 1/g))
}
cat("pH<5.0 (e.g. vinegar-dressed salad): out of model range, not quantified; Ding's own conclusion = no SEA production below pH 5.0 -> threshold overestimates by orders of magnitude (qualitative).\n")

## 4. Figures ---------------------------------------------------------------

outdir <- "."   # repository root; run from the repo root, or set an absolute path

# Fig 3: production gate (P(SEA) vs pH, three a_W levels, T=25)
# English labels (Food Control submission; no Chinese inside figures); vector PDF preferred + 300 dpi PNG fallback
figA_ylab <- "P(SEA production)"
figA_main <- "Reconstructed production gate (Ding et al., 2016; T = 25 °C)"
figA_leg  <- c("a_W = 0.99", "a_W = 0.93", "a_W = 0.86")
figB_ylab <- "P(illness | N = 10^5)"
figB_main <- "Threshold (10^5) vs. conditioned mechanism, by toxin type"
figB_leg  <- c("Threshold (10^5)", "Conditioned SEA", "Conditioned SEB")

draw_figA <- function() {
  plot(pH_seq, sapply(pH_seq, function(p) prod_gate(p, 0.99, 25)),
       type = "l", lwd = 2, col = "black", ylim = c(0, 1),
       xlab = "pH", ylab = figA_ylab, main = figA_main)
  lines(pH_seq, sapply(pH_seq, function(p) prod_gate(p, 0.93, 25)), lwd = 2, col = "darkorange")
  lines(pH_seq, sapply(pH_seq, function(p) prod_gate(p, 0.86, 25)), lwd = 2, col = "firebrick")
  abline(v = 5.0, lty = 2, col = "grey50")
  legend("topleft", legend = figA_leg, col = c("black", "darkorange", "firebrick"), lwd = 2, bty = "n")
}

draw_figB <- function() {
  plot(pH_seq, rep(threshold_illness(1e5), length(pH_seq)),
       type = "l", lwd = 3, col = "grey40", lty = 2, ylim = c(0, 1),
       xlab = "pH", ylab = figB_ylab, main = figB_main)
  lines(pH_seq, sapply(pH_seq, function(p) conditioned_illness(1e5, p, aw_salad, T_salad, "SEA")),
        lwd = 2, col = "steelblue")
  lines(pH_seq, sapply(pH_seq, function(p) conditioned_illness(1e5, p, aw_salad, T_salad, "SEB")),
        lwd = 2, col = "firebrick")
  abline(v = 5.0, lty = 2, col = "grey70")
  legend("topleft", legend = figB_leg, col = c("grey40", "steelblue", "firebrick"),
         lwd = c(3, 2, 2), lty = c(2, 1, 1), bty = "n")
}

# Fig 3: vector PDF + 300 dpi PNG
cairo_pdf(file.path(outdir, "fig_sa_prod_gate.pdf"), width = 7, height = 5.5)
par(mar = c(4.5, 4.5, 3, 1)); draw_figA(); dev.off()
png(file.path(outdir, "fig_sa_prod_gate.png"), width = 1800, height = 1400, res = 300)
par(mar = c(4.5, 4.5, 3, 1)); draw_figA(); dev.off()

# Fig 4: vector PDF + 300 dpi PNG
cairo_pdf(file.path(outdir, "fig_sa_threshold_vs_conditioned.pdf"), width = 7, height = 5.5)
par(mar = c(4.5, 4.5, 3, 1)); draw_figB(); dev.off()
png(file.path(outdir, "fig_sa_threshold_vs_conditioned.png"), width = 1800, height = 1400, res = 300)
par(mar = c(4.5, 4.5, 3, 1)); draw_figB(); dev.off()

# Write grid table to CSV (for the paper's Table)
write.csv(grid, file.path(outdir, "sa_threshold_grid.csv"), row.names = FALSE)

cat("\nFigures and table written to: ", outdir, "\n")
cat("  fig_sa_prod_gate.pdf/.png (vector + 300dpi) / fig_sa_threshold_vs_conditioned.pdf/.png / sa_threshold_grid.csv\n")

# ============================================================================
# Robustness check: hard-step boundary (pH>5 & aw>0.86 & T>15) vs Ding's model
# ============================================================================
prod_gate_hard <- function(pH, aw, T) as.numeric(pH > 5.0 & aw > 0.86 & T > 15)
cat("\n=== Robustness: hard-step boundary vs Ding model (Shanghai salad, SEA) ===\n")
for (p in c(5.0, 5.5, 6.0)) {
  cat(sprintf("pH=%.1f  Ding model=%.3f  hard-step=%.1f\n", p,
              prod_gate(p, aw_salad, T_salad), prod_gate_hard(p, aw_salad, T_salad)))
}
