###############################################################################
## revision_03_heritability_power.R
##
## Reproduces the heritability and power products of the major revision of
## MEPS-2026-05-036 (Vinton et al., Acropora cervicornis reproductive
## trade-offs):
##
##   - Table S11  Per-genotype raw breakage rates with Clopper-Pearson
##                exact binomial 95% CIs
##   - Broad-sense heritability: breakage (liability scale) and SA:V
##                morphology, with parametric-bootstrap CIs
##   - Power analysis: probability the ten-genotype design detects
##                H2 = 0.05 for breakage (as cited in the Discussion and
##                the supplementary power write-up)
##
## Data: acropora_cervicornis_monitoring_2018_2021_pub.csv (this repo).
##
## Environment (validated): R 4.3.3, lme4 1.1-35.1, dplyr, tidyr.
## Run:  Rscript revision_03_heritability_power.R      (full, ~3-4 min)
##       SMOKE_TEST=1 ... (bootstraps at 50, power at 100 sims)
##
## Notes on specifications (identified by exact reproduction; see the
## reproduction-check block at the end):
##   * Table S11 uses the died-or-reached-T42 cohort (n = 263 colonies), on
##     which the minimum genotype rate is 73.1% (Genotype 50) as stated in
##     the manuscript. On all 267 colonies the same minimum is 70.4% -- the
##     source of an earlier manuscript-text discrepancy, resolved in favor
##     of the cohort value.
##   * Breakage H2: glmer(HadBreak ~ T0_TLE + (1|Genotype) + (1|Site)),
##     binomial, bobyqa, ALL 267 colonies; latent-scale residual pi^2/3.
##     Primary H2 = VG / (VG + VSite + pi^2/3) = 0.045 with parametric-
##     bootstrap 95% CI [0.000, 0.153] (bootMer nsim = 200, seed = 1) --
##     this reproduces the reported values BIT-EXACTLY. The site-excluded
##     convention VG / (VG + pi^2/3) = 0.052 (the value tabulated in the
##     response letter) is also reported.
##   * SA:V H2, repo-primary spec: lmer(log(SA:V) ~ (1|Genotype) + (1|Site)
##     + (1|ColonyID)) on T6-T12 records with V > 0.1 cm^3 (window matching
##     the plasticity metric); H2 = VG / (VG + VSite + VColony + Vres);
##     bootMer nsim = 200, seed = 1.
##   * SA:V H2, response-letter spec (cross-check): SA:V ~ assessment +
##     (1|Genotype) + (1|Site) + (1|ColonyID) on the T0-T12 pool (V > 0)
##     with the top 1% of SA:V values trimmed; point estimate reproduces
##     the reported 0.126 EXACTLY. Its bootstrap interval (nsim = 200,
##     seed = 11) reproduces the reported [0.036, 0.263] within percentile-
##     quantile Monte-Carlo error only; the original bootstrap draw is not
##     recoverable, so those two checks carry a wider "boot" tolerance.
##   * Power: colony-level ever-broke on the died-or-T42 cohort. Simulate
##     genotype effects with VG = (0.05/0.95) * pi^2/3 (latent H2 = 0.05)
##     on the observed design (fitted intercept + site conditional modes),
##     refit glmer with vs without the genotype term, boundary-corrected
##     LRT p = 0.5 * P(chi2_1 > X) (Self & Liang 1987), alpha = 0.05.
##     Published value 24% at 400 simulations; Monte-Carlo tolerance
##     applies (any seed lands within ~+/-5% at N = 400).
###############################################################################

suppressMessages({library(dplyr); library(tidyr); library(lme4)})

SMOKE_TEST <- identical(Sys.getenv("SMOKE_TEST"), "1")
N_BOOT <- if (SMOKE_TEST) 50L else 200L
N_SIMS <- if (SMOKE_TEST) 100L else 400L
POWER_SEED <- 20260817

cat(sprintf("revision_03_heritability_power.R | %s | lme4 %s | N_BOOT = %d, N_SIMS = %d%s\n\n",
            R.version.string, packageVersion("lme4"), N_BOOT, N_SIMS,
            if (SMOKE_TEST) "  [SMOKE_TEST]" else ""))

Data <- read.csv("acropora_cervicornis_monitoring_2018_2021_pub.csv",
                 header = TRUE, sep = ",")

###############################################################################
## 1. Colony-level breakage data and cohorts
###############################################################################
tps <- c(0, 3, 6, 9, 12, 15, 18, 24, 30, 42)
BK <- suppressWarnings(matrix(as.numeric(as.matrix(Data[paste0("T", tps, "_Break")])),
                              nrow(Data)))
Data$HadBreak <- as.integer(rowSums(BK == 1, na.rm = TRUE) > 0)
died   <- apply(as.matrix(Data[paste0("T", tps, "_Survival")]), 1,
                function(x) any(x == "D", na.rm = TRUE))
hasT42 <- !is.na(Data$T42_Survival) & Data$T42_Survival != ""
cohort <- Data[died | hasT42, ]          # died-or-reached-T42, n = 263
cat(sprintf("colonies: all %d | died-or-T42 cohort %d\n\n", nrow(Data), nrow(cohort)))

###############################################################################
## 2. Table S11 -- per-genotype raw breakage rates (Clopper-Pearson 95% CI)
###############################################################################
cat("== Table S11: per-genotype breakage rates (died-or-T42 cohort) ==\n")
gbr <- cohort %>%
  group_by(Genotype) %>%
  summarize(n = n(), broke = sum(HadBreak), .groups = "drop") %>%
  rowwise() %>%
  mutate(rate = broke / n,
         ci_lo = binom.test(broke, n)$conf.int[1],
         ci_hi = binom.test(broke, n)$conf.int[2]) %>%
  ungroup() %>% arrange(rate)
for (i in seq_len(nrow(gbr))) with(gbr[i, ], cat(sprintf(
  "  Genotype %-3s n %2d  broke %2d  rate %5.1f%%  (95%% CI %5.1f-%5.1f%%)\n",
  Genotype, n, broke, 100 * rate, 100 * ci_lo, 100 * ci_hi)))
gbr_min_rate <- min(gbr$rate)
gbr_all_n <- sum(gbr$n); gbr_all_broke <- sum(gbr$broke)
gbr_all_rate <- gbr_all_broke / gbr_all_n
gbr_all_ci <- binom.test(gbr_all_broke, gbr_all_n)$conf.int
cat(sprintf("  All          n %d broke %d  rate %5.1f%%  (95%% CI %5.1f-%5.1f%%)\n",
            gbr_all_n, gbr_all_broke, 100 * gbr_all_rate,
            100 * gbr_all_ci[1], 100 * gbr_all_ci[2]))
## initial-size context reported with Table S11: genotype means of T0_TLE + ANOVA
tle_means <- cohort %>% group_by(Genotype) %>%
  summarize(m = mean(T0_TLE), .groups = "drop")
tle_aov_p <- anova(lm(T0_TLE ~ factor(Genotype), data = cohort))$`Pr(>F)`[1]
cat(sprintf("  initial TLE genotype means %.1f-%.1f cm; ANOVA p = %.2g\n",
            min(tle_means$m), max(tle_means$m), tle_aov_p))
## all-267 contrast (source of the earlier 70.4% figure in draft text)
gbr_all_min <- Data %>% group_by(Genotype) %>%
  summarize(r = sum(HadBreak) / n(), .groups = "drop") %>% pull(r) %>% min()
cat(sprintf("  minimum rate: %.1f%% (all-267 contrast: %.1f%%)\n\n",
            100 * gbr_min_rate, 100 * gbr_all_min))

###############################################################################
## 3. Breakage heritability (liability scale)
###############################################################################
cat("== Breakage H2 (liability scale) ==\n")
gb <- suppressWarnings(glmer(HadBreak ~ T0_TLE + (1 | Genotype) + (1 | Site),
        family = binomial, data = Data,
        control = glmerControl(optimizer = "bobyqa")))
vg <- as.numeric(VarCorr(gb)$Genotype); vs <- as.numeric(VarCorr(gb)$Site)
h2_brk    <- vg / (vg + vs + pi^2 / 3)     # primary (site in denominator)
h2_brk_ns <- vg / (vg + pi^2 / 3)          # site-excluded convention
cat(sprintf("  VG %.4f  VSite %.4f  Vres(logit) %.4f\n", vg, vs, pi^2 / 3))
cat(sprintf("  H2 = %.4f (site in denom.) | %.4f (site excluded)\n", h2_brk, h2_brk_ns))
bfun_gsr <- function(m) { v <- VarCorr(m); g <- as.numeric(v$Genotype)
  s <- as.numeric(v$Site); g / (g + s + pi^2 / 3) }
bfun_gr  <- function(m) { v <- VarCorr(m); g <- as.numeric(v$Genotype)
  g / (g + pi^2 / 3) }
bb_brk  <- suppressWarnings(bootMer(gb, bfun_gsr, nsim = N_BOOT, seed = 1, .progress = "none"))
ci_brk  <- quantile(bb_brk$t, c(.025, .975), na.rm = TRUE)
bb_brk2 <- suppressWarnings(bootMer(gb, bfun_gr,  nsim = N_BOOT, seed = 1, .progress = "none"))
ci_brk2 <- quantile(bb_brk2$t, c(.025, .975), na.rm = TRUE)
cat(sprintf("  bootstrap 95%% CI: [%.3f, %.3f] (site in denom.) | [%.3f, %.3f] (excl.)\n\n",
            ci_brk[1], ci_brk[2], ci_brk2[1], ci_brk2[2]))

###############################################################################
## 4. SA:V morphology heritability
###############################################################################
cat("== SA:V H2 ==\n")
sav_all <- Data %>%
  select(Site, Tag, Genotype, matches("^T\\d+_SA$"), matches("^T\\d+_V$")) %>%
  pivot_longer(cols = matches("^T\\d+_(SA|V)$"),
               names_to = c("Time", "Var"), names_pattern = "T(\\d+)_(SA|V)") %>%
  pivot_wider(names_from = Var, values_from = value) %>%
  filter(!is.na(SA), !is.na(V)) %>% mutate(Time = as.numeric(Time))

## 4a. repo-primary spec: log(SA:V), T6-T12, V > 0.1 (plasticity window)
h_long <- sav_all %>% filter(Time >= 6, Time <= 12, SA > 0, V > 0.1) %>%
  mutate(lS = log(SA / V), ColonyID = interaction(Site, Tag, drop = TRUE))
h_m <- suppressWarnings(lmer(lS ~ (1 | Genotype) + (1 | Site) + (1 | ColonyID),
                             data = h_long))
h2fun <- function(f) { vv <- as.data.frame(VarCorr(f)); ss <- setNames(vv$vcov, vv$grp)
  ss[["Genotype"]] / sum(ss) }
h2_sav <- h2fun(h_m)
bb_sav <- suppressWarnings(bootMer(h_m, h2fun, nsim = N_BOOT, seed = 1, .progress = "none"))
ci_sav <- quantile(bb_sav$t, c(.025, .975), na.rm = TRUE)
cat(sprintf("  log(SA:V), T6-12, V>0.1 (n %d): H2 %.4f  CI [%.3f, %.3f]\n",
            nrow(h_long), h2_sav, ci_sav[1], ci_sav[2]))

## 4b. response-letter spec (cross-check): SA:V ~ assessment + RIs,
##     T0-T12 pool (V > 0), top 1% of SA:V trimmed
rl <- sav_all %>% filter(Time <= 12, V > 0) %>% mutate(SAtoV = SA / V)
rl <- rl %>% filter(SAtoV <= quantile(SAtoV, 0.99)) %>%
  mutate(Time = factor(Time), ColonyID = interaction(Site, Tag, drop = TRUE))
m_rl <- suppressWarnings(lmer(SAtoV ~ Time + (1 | Genotype) + (1 | Site) + (1 | ColonyID),
          data = rl, REML = TRUE, control = lmerControl(optimizer = "bobyqa")))
bf_rl <- function(m) { v <- as.data.frame(VarCorr(m))
  sum(v$vcov[v$grp == "Genotype"]) / sum(v$vcov) }
h2_rl <- bf_rl(m_rl)
bb_rl <- suppressWarnings(bootMer(m_rl, bf_rl, nsim = N_BOOT, seed = 11, .progress = "none"))
ci_rl <- quantile(bb_rl$t, c(.025, .975), na.rm = TRUE)
cat(sprintf("  response-letter spec (n %d): H2 %.4f  CI [%.3f, %.3f]\n\n",
            nrow(rl), h2_rl, ci_rl[1], ci_rl[2]))

###############################################################################
## 5. Power analysis: detecting H2 = 0.05 with ten genotypes
###############################################################################
cat(sprintf("== Power simulation (N = %d, seed %d) ==\n", N_SIMS, POWER_SEED))
bp <- cohort %>% distinct(Site, Tag, Genotype, HadBreak)
obs <- suppressWarnings(glmer(HadBreak ~ (1 | Genotype) + (1 | Site),
                              data = bp, family = binomial))
vg_obs <- as.data.frame(VarCorr(obs))$vcov[1]
cat(sprintf("  observed VG %.3f | latent-scale H2 %.3f\n",
            vg_obs, vg_obs / (vg_obs + pi^2 / 3)))
b0 <- fixef(obs)[1]
site_eff <- setNames(ranef(obs)$Site[, 1], rownames(ranef(obs)$Site))
Vg_sim <- 0.05 / 0.95 * pi^2 / 3
gl <- unique(as.character(bp$Genotype))
set.seed(POWER_SEED)
hits <- 0L; fails <- 0L
for (i in seq_len(N_SIMS)) {
  g <- setNames(rnorm(length(gl), 0, sqrt(Vg_sim)), gl)
  eta <- b0 + site_eff[as.character(bp$Site)] + g[as.character(bp$Genotype)]
  y <- rbinom(nrow(bp), 1, plogis(eta))
  dat <- cbind(bp, ysim = y)
  f1 <- tryCatch(suppressWarnings(suppressMessages(
          glmer(ysim ~ (1 | Genotype) + (1 | Site), family = binomial, data = dat))),
        error = function(e) NULL)
  f0 <- tryCatch(suppressWarnings(suppressMessages(
          glmer(ysim ~ (1 | Site), family = binomial, data = dat))),
        error = function(e) NULL)
  if (is.null(f1) || is.null(f0)) { fails <- fails + 1L; next }
  X <- 2 * (logLik(f1)[1] - logLik(f0)[1])
  p <- 0.5 * pchisq(max(X, 0), 1, lower.tail = FALSE)   # boundary 50:50 chi2(0):chi2(1)
  if (p < 0.05) hits <- hits + 1L
}
power <- hits / (N_SIMS - fails)
cat(sprintf("  power at H2 = 0.05, 10 genotypes: %.1f%% (%d/%d sims, %d failed)\n\n",
            100 * power, hits, N_SIMS - fails, fails))

###############################################################################
## 6. Reproduction check vs published values
###############################################################################
cat("== Reproduction check ==\n")
CHECK_N <- 0L; CHECK_PASS <- 0L
chk <- function(name, value, target, tol) {
  ok <- is.finite(value) && abs(value - target) <= tol
  CHECK_N <<- CHECK_N + 1L; CHECK_PASS <<- CHECK_PASS + as.integer(ok)
  cat(sprintf("  [%s] %-44s %9.4f  vs %8.4f\n",
              if (ok) "PASS" else "FAIL", name, value, target))
}
T3 <- 0.0011; T2 <- 0.006; TN <- 0.5

chk("cohort n",                 nrow(cohort),      263,   TN)
chk("S11 rows",                 nrow(gbr),          10,   TN)
chk("S11 min rate (cohort)",    gbr_min_rate,    0.731,   T3)
chk("S11 min rate (all-267)",   gbr_all_min,     0.704,   T3)
## full published Table S11 rows (GITHUB_HANDOFF verified targets)
gbr_targets <- c("36" = 0.741, "1" = 0.769, "50" = 0.731, "3" = 0.889,
                 "44" = 0.815, "7" = 0.885, "31" = 0.846, "13" = 1.000,
                 "62" = 0.760, "41" = 0.923)
for (g in names(gbr_targets))
  chk(paste0("S11 rate genotype ", g),
      gbr$rate[match(g, as.character(gbr$Genotype))], gbr_targets[[g]], T3)
chk("S11 All broke",            gbr_all_broke,     220,   TN)
chk("S11 All rate",             gbr_all_rate,    0.837,   T3)
chk("S11 All CI lo",            gbr_all_ci[1],   0.786,   T3)
chk("S11 All CI hi",            gbr_all_ci[2],   0.879,   T3)
chk("S11 TLE means min",        min(tle_means$m),  5.9,   0.05)
chk("S11 TLE means max",        max(tle_means$m),  9.9,   0.05)
chk("S11 TLE ANOVA p < 0.001",  as.numeric(tle_aov_p < 0.001), 1, TN)
chk("breakage H2 (site in)",    h2_brk,          0.045,   T3)   # bit-exact at N_BOOT=200
chk("breakage H2 CI lo",        ci_brk[1],       0.000,   T3)
chk("breakage H2 CI hi",        ci_brk[2],       0.153,   if (N_BOOT == 200) T3 else 0.03)
chk("breakage H2 (site excl.)", h2_brk_ns,       0.052,   T3)
chk("SA:V H2 (repo spec)",      h2_sav,          0.125,   T3)
chk("SA:V CI lo (repo, 2dp)",   ci_sav[1],       0.03,    if (N_BOOT == 200) T2 else 0.03)
chk("SA:V CI hi (repo, 2dp)",   ci_sav[2],       0.26,    if (N_BOOT == 200) T2 else 0.03)
chk("SA:V H2 (resp. letter)",   h2_rl,           0.126,   T3)
chk("SA:V CI lo [boot tol]",    ci_rl[1],        0.036,   0.02)
chk("SA:V CI hi [boot tol]",    ci_rl[2],        0.263,   0.02)
chk("power obs VG",             vg_obs,           0.19,   T2)
chk("power obs latent H2",      vg_obs / (vg_obs + pi^2 / 3), 0.054, T3)
chk("power [MC tol]",           power,           0.24,
    2.5 * sqrt(0.24 * 0.76 / N_SIMS))

cat(sprintf("\n%d / %d checks passed.\n", CHECK_PASS, CHECK_N))
if (CHECK_PASS < CHECK_N) quit(status = 1)
