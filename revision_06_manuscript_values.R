###############################################################################
## revision_06_manuscript_values.R
##
## Round-2 resubmission of MEPS-2026-05-036. Reproduces the values in the
## resubmitted Results and supplement that the other scripts in this
## repository do not check:
##
##   1. Breakage descriptives (Results 3.1; Tables S1-S3 and S11): break
##      pattern distribution, genotype and site break rates, per-genotype
##      initial size and its ANOVA, Kaplan-Meier breakage-free probabilities
##      and log-rank tests.
##   2. Recurrent-breakage model in its fixed-effect parameterization
##      (Results 3.2; Table S5): concordance, global tests, Schoenfeld test
##      and the hazard-ratio table.
##   3. Survival on the corrected dataset (Results 3.3; survival rows of
##      Table S14): mixed-model estimates, boundary-corrected variance-
##      component tests, omnibus block tests, concordance and Schoenfeld
##      tests of the fixed-effect parameterization, and the additive
##      break type + plasticity model.
##   4. Time to maturity (Results 3.4; Tables S6-S7): the main-effects model
##      reported in the text, the starting model with the two interactions,
##      and the likelihood-ratio tests between them; plus the summary of the
##      plasticity index quoted in Methods.
##   5. Expected reproductive output (Results 3.5): growth-curve parameters,
##      projected sizes, and the sensitivity range of the estimated reduction.
##
## Outputs:
##   Table_S6_maturity_main_effects.csv
##   Table_S7_maturity_interactions.csv
##   Table_S11_genotype_breakage_initial_size.csv
##
## Data preparation is taken from the scripts that own it, not repeated here:
##   * Coral_data_analysis.R, Sections 1-4 and the reproductive-output
##     pipeline, verbatim, evaluated in a separate environment (`orig`);
##   * r14_survival.R, the corrected survival dataset (see
##     R14_data_changelog.md);
##   * revision_05_plasticity_robustness.R, the index construction (its
##     Section 1) and the corrected-index models (its Section 5c, without the
##     lines that write tables).
##
## Notes on specifications:
##   * Table S1 counts each colony once, by its most severe break. One colony
##     (E. Sambo tag 2) carries a "2C" type label with no break recorded at
##     any assessment; it is unbroken in every model and is counted under
##     "None" here.
##   * In Tables S6-S7 the plasticity covariate is the corrected index
##     (ramets with V <= 0.1 cm^3 or SA:V >= 9 excluded) divided by its SD in
##     the maturity sample, so its hazard ratio is per SD.
##   * The sensitivity range in Section 5 refits both growth curves with a
##     common asymptote L_inf of 100, 150, 200, 250 and 300 cm, under
##     surface-area and volume scaling of fecundity. Polyp density and
##     oocytes per polyp cancel from the relative reduction.
##
## Environment as for the other revision scripts (R 4.3.3, coxme 2.2-22).
## Run: Rscript revision_06_manuscript_values.R (under 1 min).
###############################################################################

suppressMessages({ library(dplyr); library(tidyr); library(tibble); library(survival); library(coxme) })
quiet <- function(expr) invisible(capture.output(suppressWarnings(suppressMessages(expr))))
cat(sprintf("revision_06 | %s | coxme %s\n\n", R.version.string, packageVersion("coxme")))

###############################################################################
## 0. Data preparation
###############################################################################
## (a) original script, Sections 1-4 (cohort, break patterns, recurrent-event
##     model, time to first break), in its own environment
SRC <- readLines("Coral_data_analysis.R")
xrange <- function(from_pat, to_pat, to_off = -1L) {
  i <- grep(from_pat, SRC, fixed = TRUE)[1]
  j <- grep(to_pat, SRC, fixed = TRUE); j <- j[j > i][1]
  stopifnot(!is.na(i), !is.na(j))
  SRC[i:(j + to_off)]
}
orig <- new.env(parent = globalenv())
quiet(eval(parse(text = xrange("Data <- read.csv", "# Section 5: Create Figure 2")), envir = orig))

## (b) plasticity index and corrected-index models from revision_05
src5 <- readLines("revision_05_plasticity_robustness.R")
i2 <- grep("^## 2\\. ", src5)[1]; i5c <- grep("^## 5c\\. ", src5)[1]; i6 <- grep("^## 6\\. Reproduction check", src5)[1]
stopifnot(!is.na(i2), !is.na(i5c), !is.na(i6))
sec5c <- src5[(i5c - 1):(i6 - 2)]
sec5c <- sec5c[!grepl("^write\\.csv\\(", sec5c)]            # tables are written by revision_05 only
quiet(eval(parse(text = src5[1:(i2 - 2)]), envir = globalenv()))                       # prep + index construction
quiet(eval(parse(text = grep("^(pbx|ddx) <- ", src5, value = TRUE)), envir = globalenv()))
IDX <- list("SAtoV V>0.1 & SA:V<9" = build_index("SAtoV", f_v01s9))
quiet(eval(parse(text = sec5c), envir = globalenv()))       # also sources r14_survival.R (build())
stopifnot(exists("m_main"), exists("ms0"), exists("build"))

###############################################################################
## 1. Breakage descriptives (Results 3.1; Tables S1-S3, S11)
###############################################################################
bp  <- orig$break_patterns            # one row per colony, died-or-reached-T42 cohort
ttb <- orig$time_to_break
n_col <- nrow(bp); n_brk <- sum(bp$HadBreak == 1)
cat(sprintf("== 1. Breakage descriptives ==\n  colonies %d | broke at least once %d (%.1f%%) | never broke %d (%.1f%%)\n",
            n_col, n_brk, 100 * n_brk / n_col, n_col - n_brk, 100 * (n_col - n_brk) / n_col))

## Table S1: most severe break per colony
n_label_only <- sum(bp$HadBreak == 0 & !is.na(bp$MostSevereBreak) & bp$MostSevereBreak != "None")
sev <- ifelse(bp$HadBreak == 0, "None", ifelse(is.na(bp$MostSevereBreak), "Unknown", substr(bp$MostSevereBreak, 1, 2)))
S1 <- as.data.frame(table(Most_severe_break = factor(sev, levels = c("1C", "1P", "2C", "2P", "3C", "None", "Unknown"))),
                    responseName = "Count")
stopifnot(sum(S1$Count) == n_col)
S1$Pct <- 100 * S1$Count / n_col
cat("  Table S1 (most severe break per colony):\n"); print(transform(S1, Pct = round(Pct, 1)), row.names = FALSE)
pct_1C_of_broken <- 100 * S1$Count[S1$Most_severe_break == "1C"] / n_brk

## Tables S2 and S3
S2 <- bp %>% mutate(Genotype = as.character(Genotype)) %>% group_by(Genotype) %>%
  summarize(Total = n(), Broke = sum(HadBreak), Pct_broke = 100 * mean(HadBreak), Avg_breaks = mean(FinalBreaks),
            Classified = sum(HadBreak == 1 & !is.na(MostSevereBreak)), Pct_classified = 100 * Classified / Broke, .groups = "drop")
S3 <- bp %>% mutate(Site = as.character(Site)) %>% group_by(Site) %>%
  summarize(Total = n(), Broke = sum(HadBreak), Pct_broke = 100 * mean(HadBreak),
            Classified = sum(HadBreak == 1 & !is.na(MostSevereBreak)), Pct_classified = 100 * Classified / Broke, .groups = "drop")
cat("  Table S2 (by genotype):\n"); print(as.data.frame(S2), digits = 3, row.names = FALSE)
cat("  Table S3 (by site):\n");     print(as.data.frame(S3), digits = 3, row.names = FALSE)

## Table S11: breakage rates with exact binomial intervals, and initial size
exact_ci <- function(x, n) 100 * binom.test(x, n)$conf.int
S11 <- bp %>% mutate(Genotype = as.character(Genotype)) %>% group_by(Genotype) %>%
  summarize(Ramets_broken = sum(HadBreak), Ramets_total = n(),
            Initial_TLE_mean_cm = mean(T0_TLE), Initial_TLE_SD_cm = sd(T0_TLE), .groups = "drop") %>%
  arrange(as.numeric(Genotype)) %>%
  bind_rows(data.frame(Genotype = "All", Ramets_broken = n_brk, Ramets_total = n_col,
                       Initial_TLE_mean_cm = mean(bp$T0_TLE), Initial_TLE_SD_cm = sd(bp$T0_TLE))) %>%
  rowwise() %>%
  mutate(Break_rate_pct = 100 * Ramets_broken / Ramets_total,
         CI95_lower_pct = exact_ci(Ramets_broken, Ramets_total)[1],
         CI95_upper_pct = exact_ci(Ramets_broken, Ramets_total)[2]) %>% ungroup() %>%
  select(Genotype, Ramets_broken, Ramets_total, Break_rate_pct, CI95_lower_pct, CI95_upper_pct,
         Initial_TLE_mean_cm, Initial_TLE_SD_cm)
write.csv(S11 %>% mutate(across(where(is.double), ~ round(.x, 1))), "Table_S11_genotype_breakage_initial_size.csv", row.names = FALSE)
cat("  Table S11:\n"); print(as.data.frame(S11), digits = 3, row.names = FALSE)
aov_tle <- anova(lm(T0_TLE ~ Genotype, data = bp))
cat(sprintf("  initial size among genotypes: F(%d,%d) = %.2f, p = %.3g\n",
            aov_tle$Df[1], aov_tle$Df[2], aov_tle$`F value`[1], aov_tle$`Pr(>F)`[1]))

## Kaplan-Meier breakage-free probability and log-rank tests
km_brk <- summary(survfit(Surv(time_to_event, had_break) ~ 1, data = ttb), times = c(9, 18))
logrank_p <- function(f) { s <- survdiff(f, data = ttb); pchisq(s$chisq, length(s$n) - 1, lower.tail = FALSE) }
lr_geno <- logrank_p(Surv(time_to_event, had_break) ~ Genotype)
lr_site <- logrank_p(Surv(time_to_event, had_break) ~ Site)
cat(sprintf("  unbroken at month 9: %.1f%% | month 18: %.1f%% | log-rank p: genotype %.3f, site %.2g\n\n",
            100 * km_brk$surv[1], 100 * km_brk$surv[2], lr_geno, lr_site))

###############################################################################
## 2. Recurrent-breakage model, fixed-effect parameterization (Results 3.2; Table S5)
###############################################################################
ag <- orig$recurrent_cox; ag_s <- summary(ag); ag_zph <- cox.zph(ag)$table
S5 <- data.frame(Term = sub("^(Genotype|Site)", "", rownames(ag_s$coefficients)),
                 HR = ag_s$conf.int[, "exp(coef)"], lo = ag_s$conf.int[, "lower .95"], hi = ag_s$conf.int[, "upper .95"],
                 z = ag_s$coefficients[, "z"], p = ag_s$coefficients[, "Pr(>|z|)"], row.names = NULL)
cat(sprintf("== 2. Recurrent-breakage model (fixed effects, robust variance) ==\n  intervals %d | events %d | concordance %.3f (SE %.3f)\n",
            nrow(orig$break_recurrent_data), sum(orig$break_recurrent_data$event), ag_s$concordance[1], ag_s$concordance[2]))
cat(sprintf("  Wald chi2(%d) = %.0f | LRT chi2(%d) = %.2f, p = %.1g | Schoenfeld global chi2(%d) = %.2f, p = %.2f\n",
            ag_s$waldtest[["df"]], ag_s$waldtest[["test"]], ag_s$logtest[["df"]], ag_s$logtest[["test"]], ag_s$logtest[["pvalue"]],
            ag_zph["GLOBAL", "df"], ag_zph["GLOBAL", "chisq"], ag_zph["GLOBAL", "p"]))
print(S5, digits = 3, row.names = FALSE); cat("\n")

###############################################################################
## 3. Survival on the corrected dataset (Results 3.3; survival rows of Table S14)
###############################################################################
sdat <- build("wyatt"); sdat$GS <- interaction(sdat$Genotype, sdat$Site, drop = TRUE)
ll <- function(m) m$loglik[["Integrated"]]
bound_p <- function(chi) 0.5 * pchisq(max(chi, 0), 1, lower.tail = FALSE)   # 50:50 mixture of chi2(0) and chi2(1)
sm    <- coxme(Surv(TimeToEvent, Event) ~ SimplifiedBreakType + (1 | Genotype) + (1 | Site), data = sdat)
sm_nG <- coxme(Surv(TimeToEvent, Event) ~ SimplifiedBreakType + (1 | Site), data = sdat)
sm_nS <- coxme(Surv(TimeToEvent, Event) ~ SimplifiedBreakType + (1 | Genotype), data = sdat)
sm_GS <- coxme(Surv(TimeToEvent, Event) ~ SimplifiedBreakType + (1 | Genotype) + (1 | Site) + (1 | GS), data = sdat)
hr_row <- function(b, se) { b <- as.numeric(b); se <- as.numeric(se)
  c(hr = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se))) }
sb <- fixef(sm); sse <- sqrt(diag(vcov(sm)))
s_pri <- hr_row(sb[["SimplifiedBreakTypePrimary_Branch"]],     sse[names(sb) == "SimplifiedBreakTypePrimary_Branch"])
s_sec <- hr_row(sb[["SimplifiedBreakTypeSecondary_Or_Other"]], sse[names(sb) == "SimplifiedBreakTypeSecondary_Or_Other"])
s_sdG <- sqrt(as.numeric(VarCorr(sm)$Genotype)); s_sdS <- sqrt(as.numeric(VarCorr(sm)$Site))
chi_G <- max(2 * (ll(sm) - ll(sm_nG)), 0); chi_S <- max(2 * (ll(sm) - ll(sm_nS)), 0); chi_GS <- max(2 * (ll(sm_GS) - ll(sm)), 0)
sf    <- coxph(Surv(TimeToEvent, Event) ~ Site + Genotype + SimplifiedBreakType, data = sdat)
om_G  <- anova(coxph(Surv(TimeToEvent, Event) ~ Site + SimplifiedBreakType, data = sdat), sf)
om_S  <- anova(coxph(Surv(TimeToEvent, Event) ~ Genotype + SimplifiedBreakType, data = sdat), sf)
sf_c  <- summary(sf)$concordance; sf_zph <- cox.zph(sf)$table
by_bt <- sdat %>% group_by(SimplifiedBreakType) %>% summarize(n = n(), deaths = sum(Event), .groups = "drop")
cat(sprintf("== 3. Survival, corrected dataset ==\n  colonies %d | deaths %d\n", nrow(sdat), sum(sdat$Event)))
print(as.data.frame(by_bt), row.names = FALSE)
cat(sprintf("  primary-branch break HR %.2f (%.2f-%.2f), p = %.3f | secondary/other HR %.2f (%.2f-%.2f), p = %.2f\n",
            s_pri["hr"], s_pri["lo"], s_pri["hi"], s_pri["p"], s_sec["hr"], s_sec["lo"], s_sec["hi"], s_sec["p"]))
cat(sprintf("  genotype SD %.3f, LRT chi2 %.3f, p = %.2f | site SD %.3f, LRT chi2 %.3f, p = %.2f | genotype x site LRT chi2 %.3f, p = %.2f\n",
            s_sdG, chi_G, bound_p(chi_G), s_sdS, chi_S, bound_p(chi_S), chi_GS, bound_p(chi_GS)))
cat(sprintf("  omnibus (fixed parameterization): genotype chi2(%d) = %.2f, p = %.3f | site chi2(%d) = %.2f, p = %.3f\n",
            om_G$Df[2], om_G$Chisq[2], om_G$`Pr(>|Chi|)`[2], om_S$Df[2], om_S$Chisq[2], om_S$`Pr(>|Chi|)`[2]))
cat(sprintf("  fixed parameterization: concordance %.3f (SE %.3f)\n  Schoenfeld tests:\n", sf_c[1], sf_c[2]))
print(round(sf_zph, 3))

## additive break type + plasticity model (corrected index; ms0, sv2 and chi_bt from revision_05)
pl_c <- summary(ms0)$coefficients; sd_surv <- sd(sv2$idx)
pl_row <- function(term, scale = 1) hr_row(pl_c[term, "coef"] * scale, pl_c[term, "se(coef)"] * scale)
a_pri <- pl_row("BTPrimary_Branch"); a_sec <- pl_row("BTSecondary_Or_Other"); a_idx <- pl_row("idx", sd_surv)
cat(sprintf("  additive model with plasticity: primary HR %.2f (%.2f-%.2f), p = %.3f | secondary/other HR %.2f (%.2f-%.2f), p = %.2f | plasticity per SD HR %.2f (%.2f-%.2f), p = %.2f\n",
            a_pri["hr"], a_pri["lo"], a_pri["hi"], a_pri["p"], a_sec["hr"], a_sec["lo"], a_sec["hi"], a_sec["p"],
            a_idx["hr"], a_idx["lo"], a_idx["hi"], a_idx["p"]))
cat(sprintf("  break type x plasticity: LR chi2(2) = %.2f, p = %.2f\n\n", chi_bt, pchisq(chi_bt, 2, lower.tail = FALSE)))

###############################################################################
## 4. Time to maturity (Results 3.4; Tables S6-S7) and the plasticity index
###############################################################################
idx_g  <- IDXC$idx                                    # corrected index, one value per genotype
sd_mat <- sd(ddc$idx); ddc$idx_sd <- ddc$idx / sd_mat
mat_main <- coxph(Surv(TimeToEvent, Event) ~ Site + T0_TLE + HadPrimaryBreak + idx_sd, data = ddc)
mat_int  <- coxph(Surv(TimeToEvent, Event) ~ Site + T0_TLE + HadPrimaryBreak + idx_sd + Site:T0_TLE + T0_TLE:idx_sd, data = ddc)
mat_mid  <- coxph(Surv(TimeToEvent, Event) ~ Site + T0_TLE + HadPrimaryBreak + idx_sd + Site:T0_TLE, data = ddc)
## the same two models as fitted in revision_05 (per unit of the index)
stopifnot(isTRUE(all.equal(as.numeric(logLik(mat_main)), as.numeric(logLik(m_main)))),
          isTRUE(all.equal(as.numeric(logLik(mat_int)),  as.numeric(logLik(m_full)), tolerance = 1e-6)))
model_table <- function(m) {
  s <- summary(m); lab <- rownames(s$coefficients)
  lab <- sub("^Site", "", lab); lab <- sub("idx_sd", "Avg_Plas_SAtoV", lab); lab <- sub("HadPrimaryBreakTRUE", "HadPrimaryBreak", lab)
  data.frame(Variable = lab, Coefficient = s$coefficients[, "coef"], Hazard_ratio = s$conf.int[, "exp(coef)"],
             CI95_lower = s$conf.int[, "lower .95"], CI95_upper = s$conf.int[, "upper .95"],
             p_value = s$coefficients[, "Pr(>|z|)"], row.names = NULL)
}
S6 <- model_table(mat_main); S7 <- model_table(mat_int)
csv_round <- function(d) d %>% mutate(across(Coefficient:CI95_upper, ~ round(.x, 3)), p_value = signif(p_value, 3))
write.csv(csv_round(S6), "Table_S6_maturity_main_effects.csv", row.names = FALSE)
write.csv(csv_round(S7), "Table_S7_maturity_interactions.csv", row.names = FALSE)
ms6 <- summary(mat_main); ms7 <- summary(mat_int)
lrt_joint <- anova(mat_main, mat_int); lrt_sp <- anova(mat_mid, mat_int); lrt_ss <- anova(mat_main, mat_mid)
cat(sprintf("== 4. Time to maturity ==\n  colonies %d | matured %d (%.0f%%) | index SD in this sample %.3f\n",
            ms6$n, ms6$nevent, 100 * ms6$nevent / ms6$n, sd_mat))
cat(sprintf("  Table S6 (main effects): concordance %.3f (SE %.3f) | LRT chi2(%d) = %.2f, p = %.2g\n",
            ms6$concordance[1], ms6$concordance[2], ms6$logtest[["df"]], ms6$logtest[["test"]], ms6$logtest[["pvalue"]]))
print(csv_round(S6), row.names = FALSE)
cat(sprintf("  Table S7 (with interactions): concordance %.3f (SE %.3f) | LRT chi2(%d) = %.2f\n",
            ms7$concordance[1], ms7$concordance[2], ms7$logtest[["df"]], ms7$logtest[["test"]]))
print(csv_round(S7), row.names = FALSE)
cat(sprintf("  added terms jointly: chi2(%d) = %.2f, p = %.2f | size x plasticity: chi2(%d) = %.2f, p = %.2f | site x size: chi2(%d) = %.2f, p = %.2f\n",
            lrt_joint$Df[2], lrt_joint$Chisq[2], lrt_joint$`Pr(>|Chi|)`[2], lrt_sp$Df[2], lrt_sp$Chisq[2], lrt_sp$`Pr(>|Chi|)`[2],
            lrt_ss$Df[2], lrt_ss$Chisq[2], lrt_ss$`Pr(>|Chi|)`[2]))
cat(sprintf("  plasticity index across genotypes: %.2f-%.2f | SD %.2f and median %.2f in the survival cohort\n",
            min(idx_g), max(idx_g), sd_idx, med_idx))
cat(sprintf("  primary-break exposure: OR per SD %.2f (%.2f-%.2f), p = %.2f | post-break maturation: HR per SD %.2f (%.2f-%.2f), p = %.2f\n\n",
            exposure[["OR_perSD"]], exposure[["lo"]], exposure[["hi"]], exposure[["p"]],
            postbreak[["HR_perSD"]], postbreak[["lo"]], postbreak[["hi"]], postbreak[["p"]]))

###############################################################################
## 5. Expected reproductive output (Results 3.5)
###############################################################################
quiet(eval(parse(text = xrange("# 1. Classify colonies by primary break status", 'cat("  Reduction:', to_off = 0L)), envir = orig))
months <- orig$spawn_months
vb_nb <- coef(orig$vb_nb); vb_pb <- coef(orig$vb_b)
tle36 <- c(nb = orig$projected$tle_nobreak[3], pb = orig$projected$tle_break[3])
thr   <- orig$repro_tle_low                           # 5,000 cm^3 ellipsoid volume expressed as TLE
## survival inputs from the corrected dataset, as in revision_04
corr <- build("wyatt", drop_na_breaktype = FALSE) %>%
  mutate(HadPrimary = !is.na(SimplifiedBreakType) & SimplifiedBreakType == "Primary_Branch")
km_at <- function(d) summary(survfit(Surv(TimeToEvent, Event) ~ 1, data = d), times = months)$surv
s_nb <- km_at(filter(corr, !HadPrimary)); s_pb <- km_at(filter(corr, HadPrimary))
## TLE -> surface area allometry (as in revision_04) and TLE -> volume (original script)
sa_alo <- bind_rows(lapply(c(0, 3, 6, 9, 12), function(tp)
  data.frame(TLE = as.numeric(orig$coi[[paste0("T", tp, "_TLE")]]), SA = as.numeric(orig$coi[[paste0("T", tp, "_SA")]])))) %>%
  filter(!is.na(TLE) & !is.na(SA) & TLE > 0 & SA > 0)
sa_fit <- lm(log(SA) ~ log(TLE), data = sa_alo)
to_sa  <- function(tle) exp(coef(sa_fit)[[1]]) * tle^coef(sa_fit)[[2]]
to_v   <- function(tle) exp(coef(orig$vol_fit)[[1]]) * tle^coef(orig$vol_fit)[[2]]
## growth curve refitted with the asymptote fixed (k and L0 free, bounds as in the original fit)
tl_nb <- filter(orig$tle_long, !HadPrimaryBreak); tl_pb <- filter(orig$tle_long, HadPrimaryBreak)
fit_vb <- function(d, L_inf) {
  m <- nls(TLE ~ L_inf - (L_inf - L0) * exp(-k * Time), data = d, start = list(k = 0.02, L0 = 7),
           lower = c(0.001, 1), upper = c(0.5, 20), algorithm = "port")
  predict(m, newdata = data.frame(Time = months))
}
reduction <- function(L_nb, L_pb, scale, gate = function(tle) 1) {
  t_nb <- fit_vb(tl_nb, L_nb); t_pb <- fit_vb(tl_pb, L_pb)
  100 * (1 - sum(s_pb * scale(t_pb) * gate(t_pb)) / sum(s_nb * scale(t_nb) * gate(t_nb)))
}
red_sa <- reduction(200, 150, to_sa); red_v <- reduction(200, 150, to_v)
sens <- data.frame(L_inf = c(100, 150, 200, 250, 300))
sens$Surface_area <- sapply(sens$L_inf, function(L) reduction(L, L, to_sa))
sens$Volume       <- sapply(sens$L_inf, function(L) reduction(L, L, to_v))
## logistic maturity gate centred on the threshold, three widths (cm)
gated <- sapply(c(10, 20, 40), function(w) reduction(200, 150, to_sa, function(tle) plogis((tle - thr) / w)))
cat("== 5. Expected reproductive output ==\n")
cat(sprintf("  growth curves: no primary break L_inf %.0f, k %.3f, L0 %.1f | primary break L_inf %.0f, k %.3f, L0 %.1f\n",
            vb_nb[["L_inf"]], vb_nb[["k"]], vb_nb[["L0"]], vb_pb[["L_inf"]], vb_pb[["k"]], vb_pb[["L0"]]))
cat(sprintf("  projected TLE at month 36: %.2f vs %.2f cm (%.0f%% and %.0f%% of the %.0f cm threshold)\n",
            tle36[["nb"]], tle36[["pb"]], 100 * tle36[["nb"]] / thr, 100 * tle36[["pb"]] / thr, thr))
cat(sprintf("  SA = exp(%.2f) x TLE^%.2f (n = %d) | reduction: %.1f%% (surface area), %.1f%% (volume)\n",
            coef(sa_fit)[[1]], coef(sa_fit)[[2]], nrow(sa_alo), red_sa, red_v))
cat("  reduction (%) with a common asymptote for both groups:\n"); print(round(sens, 1), row.names = FALSE)
cat(sprintf("  range %.1f-%.1f%% | with a maturity gate (widths 10, 20, 40 cm): %s%%\n\n",
            min(sens[, -1]), max(sens[, -1]), paste(sprintf("%.1f", gated), collapse = ", ")))

###############################################################################
## 6. Reproduction check
###############################################################################
cat("== Reproduction check ==\n")
CHECK_N <- 0L; CHECK_PASS <- 0L
chk <- function(name, value, target, tol) {
  ok <- is.finite(value) && abs(value - target) <= tol
  CHECK_N <<- CHECK_N + 1L; CHECK_PASS <<- CHECK_PASS + as.integer(ok)
  cat(sprintf("  [%s] %-58s %10.4f  vs %9.4f\n", if (ok) "PASS" else "FAIL", name, value, target))
}
half <- function(d) 0.5 * 10^(-d) + 1e-9       # half a unit in the last reported decimal
TN <- 0.5
## a whole table column against the values printed in the supplement
chk_col <- function(name, computed, printed, d) chk(paste0(name, " (max |diff|)"), max(abs(computed - printed)), 0, half(d))
tab <- function(txt) read.table(text = txt, sep = "|", header = TRUE, strip.white = TRUE, quote = "",
                                na.strings = "<0.001", colClasses = c("character", rep("numeric", lengths(strsplit(strsplit(txt, "\n")[[1]][2], "|", fixed = TRUE)) - 1)))
## p-values printed as "<0.001" are read as NA and checked as p < 0.001
chk_p <- function(name, computed, printed, d = 3) {
  small <- is.na(printed)
  chk(paste0(name, " p (max |diff|)"), max(abs(computed[!small] - printed[!small])), 0, half(d))
  if (any(small)) chk(paste0(name, " p < 0.001 where printed so"), as.numeric(all(computed[small] < 0.001)), 1, TN)
}

## --- 1. descriptives ---
chk("colonies",                                   n_col, 263, TN)
chk("colonies with a break",                      n_brk, 220, TN)
chk("% with a break",                             100 * n_brk / n_col, 83.7, half(1))
chk("% never broken",                             100 * (n_col - n_brk) / n_col, 16.3, half(1))
chk("type label without a recorded break (colonies)", n_label_only, 1, TN)
t1 <- tab("Type | Count | Pct
1C | 177 | 67.3
1P | 18 | 6.8
2C | 12 | 4.6
2P | 3 | 1.1
3C | 5 | 1.9
None | 43 | 16.3
Unknown | 5 | 1.9")
chk_col("Table S1 counts",                        S1$Count, t1$Count, 0)
chk_col("Table S1 percentages",                   S1$Pct, t1$Pct, 1)
chk("1C as % of broken colonies",                 pct_1C_of_broken, 80.5, half(1))
t2 <- tab("Genotype | Total | Broke | Pct | Avg | Classified | PctClassified
36 | 27 | 20 | 74.1 | 1.04 | 20 | 100
1 | 26 | 20 | 76.9 | 1.31 | 20 | 100
50 | 26 | 19 | 73.1 | 1.42 | 19 | 100
3 | 27 | 24 | 88.9 | 1.37 | 24 | 100
44 | 27 | 22 | 81.5 | 1.41 | 22 | 100
7 | 26 | 23 | 88.5 | 1.31 | 23 | 100
31 | 26 | 22 | 84.6 | 1.35 | 22 | 100
13 | 27 | 27 | 100 | 1.37 | 25 | 92.6
62 | 25 | 19 | 76 | 1.00 | 17 | 89.5
41 | 26 | 24 | 92.3 | 1.31 | 23 | 95.8")
c2 <- S2[match(t2$Genotype, S2$Genotype), ]
chk_col("Table S2 counts",                        unlist(c2[c("Total", "Broke", "Classified")]), unlist(t2[c("Total", "Broke", "Classified")]), 0)
chk_col("Table S2 % with breaks",                 c2$Pct_broke, t2$Pct, 1)
chk_col("Table S2 breaks per colony",             c2$Avg_breaks, t2$Avg, 2)
chk_col("Table S2 % classified",                  c2$Pct_classified, t2$PctClassified, 1)
t3 <- tab("Site | Total | Broke | Classified | PctClassified
E. Sambo | 30 | 20 | 20 | 100
Marker 32 | 30 | 20 | 20 | 100
W. Sambo | 30 | 22 | 22 | 100
Big Pine | 28 | 25 | 25 | 100
Dave's Ledge | 28 | 27 | 26 | 96.3
Looe Key | 29 | 27 | 27 | 100
EDR | 29 | 25 | 23 | 92
Maryland Shoals | 30 | 26 | 26 | 100
Bahia Honda | 29 | 28 | 26 | 92.9")
c3 <- S3[match(t3$Site, S3$Site), ]
chk_col("Table S3 counts",                        unlist(c3[c("Total", "Broke", "Classified")]), unlist(t3[c("Total", "Broke", "Classified")]), 0)
chk_col("Table S3 % with type information",       c3$Pct_classified, t3$PctClassified, 1)
site_rate <- function(s) S3$Pct_broke[S3$Site == s]
chk("break rate, Bahia Honda (%)",                site_rate("Bahia Honda"), 96.6, half(1))
chk("break rate, Dave's Ledge (%)",               site_rate("Dave's Ledge"), 96.4, half(1))
chk("break rate, E. Sambo (%)",                   site_rate("E. Sambo"), 66.7, half(1))
chk("break rate, Marker 32 (%)",                  site_rate("Marker 32"), 66.7, half(1))
chk("break rate, Looe Key (%)",                   site_rate("Looe Key"), 93.1, half(1))
chk("break rate, EDR (%)",                        site_rate("EDR"), 86.2, half(1))
t11 <- tab("Genotype | Broken | Total | Rate | Lo | Hi | TLE | SD
1 | 20 | 26 | 76.9 | 56.4 | 91.0 | 9.9 | 3.5
3 | 24 | 27 | 88.9 | 70.8 | 97.6 | 8.5 | 2.9
7 | 23 | 26 | 88.5 | 69.8 | 97.6 | 8.8 | 2.9
13 | 27 | 27 | 100.0 | 87.2 | 100.0 | 5.9 | 1.8
31 | 22 | 26 | 84.6 | 65.1 | 95.6 | 9.1 | 3.2
36 | 20 | 27 | 74.1 | 53.7 | 88.9 | 7.1 | 2.0
41 | 24 | 26 | 92.3 | 74.9 | 99.1 | 8.8 | 2.4
44 | 22 | 27 | 81.5 | 61.9 | 93.7 | 7.6 | 2.0
50 | 19 | 26 | 73.1 | 52.2 | 88.4 | 8.5 | 3.6
62 | 19 | 25 | 76.0 | 54.9 | 90.6 | 9.2 | 3.0
All | 220 | 263 | 83.7 | 78.6 | 87.9 | 8.3 | 2.9")
stopifnot(identical(S11$Genotype, t11$Genotype))
chk_col("Table S11 counts",                       unlist(S11[c("Ramets_broken", "Ramets_total")]), unlist(t11[c("Broken", "Total")]), 0)
chk_col("Table S11 break rates",                  S11$Break_rate_pct, t11$Rate, 1)
chk_col("Table S11 exact CI limits",              c(S11$CI95_lower_pct, S11$CI95_upper_pct), c(t11$Lo, t11$Hi), 1)
chk_col("Table S11 initial TLE means",            S11$Initial_TLE_mean_cm, t11$TLE, 1)
chk_col("Table S11 initial TLE SDs",              S11$Initial_TLE_SD_cm, t11$SD, 1)
chk("initial size ANOVA F",                       aov_tle$`F value`[1], 4.65, half(2))
chk("initial size ANOVA df (numerator)",          aov_tle$Df[1], 9, TN)
chk("initial size ANOVA df (denominator)",        aov_tle$Df[2], 253, TN)
chk("initial size ANOVA p < 0.001",               as.numeric(aov_tle$`Pr(>F)`[1] < 0.001), 1, TN)
chk("unbroken at month 9 (%)",                    100 * km_brk$surv[1], 36.9, half(1))
chk("unbroken at month 18 (%)",                   100 * km_brk$surv[2], 22.8, half(1))
chk("log-rank p, genotype",                       lr_geno, 0.018, half(3))
chk("log-rank p, site < 0.001",                   as.numeric(lr_site < 0.001), 1, TN)

## --- 2. recurrent-breakage model ---
chk("AG colony-intervals",                        nrow(orig$break_recurrent_data), 1576, TN)
chk("AG break events",                            sum(orig$break_recurrent_data$event), 339, TN)
chk("AG concordance",                             ag_s$concordance[[1]], 0.625, half(3))
chk("AG concordance SE",                          ag_s$concordance[[2]], 0.015, half(3))
chk("AG Wald chi2 (18 df)",                       ag_s$waldtest[["test"]], 240, TN)
chk("AG LRT chi2 (18 df)",                        ag_s$logtest[["test"]], 51.65, half(2))
chk("AG LRT p (x 1e-5)",                          ag_s$logtest[["pvalue"]] * 1e5, 4, TN)
chk("AG Schoenfeld global chi2",                  ag_zph["GLOBAL", "chisq"], 18.47, half(2))
chk("AG Schoenfeld global p",                     ag_zph["GLOBAL", "p"], 0.42, half(2))
t5 <- tab("Term | HR | lo | hi | z | p
1 | 1.53 | 1.00 | 2.34 | 1.945 | 0.052
50 | 1.54 | 0.97 | 2.44 | 1.830 | 0.067
3 | 1.49 | 0.96 | 2.30 | 1.784 | 0.074
44 | 1.62 | 1.05 | 2.50 | 2.174 | 0.030
7 | 1.46 | 0.90 | 2.35 | 1.541 | 0.123
31 | 1.52 | 1.02 | 2.25 | 2.080 | 0.038
13 | 1.78 | 1.27 | 2.50 | 3.337 | <0.001
62 | 1.63 | 0.93 | 2.85 | 1.724 | 0.085
41 | 1.94 | 1.27 | 2.95 | 3.085 | 0.002
Marker 32 | 1.07 | 0.67 | 1.72 | 0.294 | 0.769
W. Sambo | 1.08 | 0.68 | 1.71 | 0.321 | 0.748
Big Pine | 1.82 | 1.16 | 2.88 | 2.580 | 0.010
Dave's Ledge | 1.74 | 1.17 | 2.59 | 2.729 | 0.006
Looe Key | 2.40 | 1.56 | 3.68 | 4.003 | <0.001
EDR | 1.90 | 1.37 | 2.63 | 3.855 | <0.001
Maryland Shoals | 1.95 | 1.13 | 3.39 | 2.390 | 0.017
Bahia Honda | 2.93 | 1.85 | 4.63 | 4.594 | <0.001
T0_TLE | 0.96 | 0.93 | 1.00 | -2.074 | 0.038")
stopifnot(identical(S5$Term, t5$Term))
chk_col("Table S5 hazard ratios",                 S5$HR, t5$HR, 2)
chk_col("Table S5 CI limits",                     c(S5$lo, S5$hi), c(t5$lo, t5$hi), 2)
chk_col("Table S5 z values",                      S5$z, t5$z, 3)
chk_p("Table S5",                                 S5$p, t5$p)

## --- 3. survival, corrected dataset ---
chk("survival colonies",                          nrow(sdat), 259, TN)
chk("survival deaths",                            sum(sdat$Event), 95, TN)
chk("secondary/other colonies",                   by_bt$n[by_bt$SimplifiedBreakType == "Secondary_Or_Other"], 20, TN)
chk("secondary/other deaths",                     by_bt$deaths[by_bt$SimplifiedBreakType == "Secondary_Or_Other"], 1, TN)
chk("primary-break HR",                           s_pri[["hr"]], 1.97, half(2))
chk("primary-break CI lower",                     s_pri[["lo"]], 1.01, half(2))
chk("primary-break CI upper",                     s_pri[["hi"]], 3.84, half(2))
chk("primary-break p",                            s_pri[["p"]], 0.045, half(3))
chk("secondary/other HR",                         s_sec[["hr"]], 0.19, half(2))
chk("secondary/other CI lower",                   s_sec[["lo"]], 0.02, half(2))
chk("secondary/other CI upper",                   s_sec[["hi"]], 1.46, half(2))
chk("secondary/other p",                          s_sec[["p"]], 0.11, half(2))
chk("genotype SD",                                s_sdG, 0.020, half(3))
chk("genotype boundary LRT chi2",                 chi_G, 0.000, half(3))
chk("genotype boundary p",                        bound_p(chi_G), 0.50, half(2))
chk("site SD",                                    s_sdS, 0.255, half(3))
chk("site boundary LRT chi2",                     chi_S, 1.166, half(3))
chk("site boundary p",                            bound_p(chi_S), 0.14, half(2))
chk("genotype x site boundary LRT chi2",          chi_GS, 0.000, half(3))
chk("genotype x site boundary p",                 bound_p(chi_GS), 0.50, half(2))
chk("omnibus genotype chi2 (9 df)",               om_G$Chisq[2], 9.82, half(2))
chk("omnibus genotype df",                        om_G$Df[2], 9, TN)
chk("omnibus genotype p",                         om_G$`Pr(>|Chi|)`[2], 0.36, half(2))
chk("omnibus site chi2 (8 df)",                   om_S$Chisq[2], 14.20, half(2))
chk("omnibus site df",                            om_S$Df[2], 8, TN)
chk("omnibus site p",                             om_S$`Pr(>|Chi|)`[2], 0.08, half(2))
chk("fixed parameterization concordance",         sf_c[[1]], 0.690, half(3))
chk("fixed parameterization concordance SE",      sf_c[[2]], 0.027, half(3))
chk("Schoenfeld p, break type",                   sf_zph["SimplifiedBreakType", "p"], 0.34, half(2))
chk("Schoenfeld p, site",                         sf_zph["Site", "p"], 0.48, half(2))
chk("Schoenfeld p, genotype",                     sf_zph["Genotype", "p"], 0.046, half(3))
chk("Schoenfeld p, global",                       sf_zph["GLOBAL", "p"], 0.014, half(3))
chk("additive model: primary HR",                 a_pri[["hr"]], 2.00, half(2))
chk("additive model: primary CI lower",           a_pri[["lo"]], 1.03, half(2))
chk("additive model: primary CI upper",           a_pri[["hi"]], 3.88, half(2))
chk("additive model: primary p",                  a_pri[["p"]], 0.042, half(3))
chk("additive model: secondary/other HR",         a_sec[["hr"]], 0.19, half(2))
chk("additive model: secondary/other CI lower",   a_sec[["lo"]], 0.02, half(2))
chk("additive model: secondary/other CI upper",   a_sec[["hi"]], 1.48, half(2))
chk("additive model: secondary/other p",          a_sec[["p"]], 0.11, half(2))
chk("additive model: plasticity HR per SD",       a_idx[["hr"]], 0.93, half(2))
chk("additive model: plasticity CI lower",        a_idx[["lo"]], 0.76, half(2))
chk("additive model: plasticity CI upper",        a_idx[["hi"]], 1.14, half(2))
chk("additive model: plasticity p",               a_idx[["p"]], 0.50, half(2))
chk("break type x plasticity LR chi2",            chi_bt, 0.99, half(2))
chk("break type x plasticity p",                  pchisq(chi_bt, 2, lower.tail = FALSE), 0.61, half(2))

## --- 4. time to maturity ---
chk("maturity colonies",                          ms6$n, 178, TN)
chk("maturity events",                            ms6$nevent, 76, TN)
chk("% matured",                                  100 * ms6$nevent / ms6$n, 43, TN)
chk("main-effects concordance",                   ms6$concordance[[1]], 0.779, half(3))
chk("main-effects concordance SE",                ms6$concordance[[2]], 0.030, half(3))
chk("main-effects LRT chi2 (11 df)",              ms6$logtest[["test"]], 56.40, half(2))
chk("main-effects LRT df",                        ms6$logtest[["df"]], 11, TN)
## the text reports this p-value as p < 0.001; the exact value is kept here
chk("main-effects LRT p (x 1e-8)",                ms6$logtest[["pvalue"]] * 1e8, 4.3, half(1))
t6 <- tab("Variable | coef | HR | lo | hi | p
Avg_Plas_SAtoV | -0.130 | 0.878 | 0.680 | 1.135 | 0.321
HadPrimaryBreak | -0.768 | 0.464 | 0.281 | 0.767 | 0.003
T0_TLE | 0.116 | 1.123 | 1.039 | 1.214 | 0.003
Marker 32 | 1.934 | 6.916 | 2.840 | 16.840 | <0.001
W. Sambo | 0.074 | 1.077 | 0.390 | 2.975 | 0.886
Big Pine | 0.258 | 1.294 | 0.367 | 4.568 | 0.688
Dave's Ledge | 0.214 | 1.239 | 0.442 | 3.471 | 0.684
Looe Key | 0.002 | 1.002 | 0.253 | 3.958 | 0.998
EDR | 1.393 | 4.027 | 1.562 | 10.387 | 0.004
Maryland Shoals | 0.644 | 1.904 | 0.630 | 5.759 | 0.254
Bahia Honda | 0.628 | 1.873 | 0.648 | 5.419 | 0.247")
c6 <- S6[match(t6$Variable, S6$Variable), ]; stopifnot(!anyNA(c6$Variable), nrow(S6) == nrow(t6))
chk_col("Table S6 coefficients",                  c6$Coefficient, t6$coef, 3)
chk_col("Table S6 hazard ratios",                 c6$Hazard_ratio, t6$HR, 3)
chk_col("Table S6 CI limits",                     c(c6$CI95_lower, c6$CI95_upper), c(t6$lo, t6$hi), 3)
chk_p("Table S6",                                 c6$p_value, t6$p)
chk("interaction model concordance",              ms7$concordance[[1]], 0.797, half(3))
chk("interaction model concordance SE",           ms7$concordance[[2]], 0.028, half(3))
chk("interaction model LRT chi2 (20 df)",         ms7$logtest[["test"]], 65.20, half(2))
chk("interaction model LRT df",                   ms7$logtest[["df"]], 20, TN)
t7 <- tab("Variable | coef | HR | lo | hi | p
T0_TLE | -0.165 | 0.848 | 0.455 | 1.580 | 0.603
HadPrimaryBreak | -0.644 | 0.525 | 0.309 | 0.892 | 0.017
Avg_Plas_SAtoV | -0.591 | 0.554 | 0.218 | 1.407 | 0.214
Marker 32 | 3.792 | 44.362 | 3.568 | 551.568 | 0.003
W. Sambo | 0.527 | 1.694 | 0.078 | 36.866 | 0.737
Big Pine | 3.602 | 36.655 | 0.525 | 2559.860 | 0.096
Dave's Ledge | 0.546 | 1.726 | 0.076 | 39.001 | 0.732
Looe Key | -1.233 | 0.292 | 0.003 | 28.874 | 0.599
EDR | 1.090 | 2.975 | 0.253 | 35.023 | 0.386
Maryland Shoals | 2.433 | 11.392 | 0.269 | 482.589 | 0.203
Bahia Honda | 0.776 | 2.173 | 0.067 | 70.135 | 0.662
T0_TLE:Avg_Plas_SAtoV | 0.058 | 1.060 | 0.954 | 1.177 | 0.280
Marker 32:T0_TLE | -0.231 | 0.794 | 0.605 | 1.041 | 0.095
W. Sambo:T0_TLE | -0.053 | 0.949 | 0.696 | 1.292 | 0.738
Big Pine:T0_TLE | -0.464 | 0.629 | 0.346 | 1.142 | 0.128
Dave's Ledge:T0_TLE | -0.050 | 0.951 | 0.687 | 1.317 | 0.764
Looe Key:T0_TLE | 0.103 | 1.108 | 0.750 | 1.638 | 0.606
EDR:T0_TLE | 0.016 | 1.016 | 0.814 | 1.270 | 0.885
Maryland Shoals:T0_TLE | -0.211 | 0.809 | 0.539 | 1.215 | 0.308
Bahia Honda:T0_TLE | -0.036 | 0.965 | 0.678 | 1.373 | 0.841")
c7 <- S7[match(t7$Variable, S7$Variable), ]; stopifnot(!anyNA(c7$Variable), nrow(S7) == nrow(t7))
chk_col("Table S7 coefficients",                  c7$Coefficient, t7$coef, 3)
chk_col("Table S7 hazard ratios",                 c7$Hazard_ratio, t7$HR, 3)
chk_col("Table S7 CI limits",                     c(c7$CI95_lower, c7$CI95_upper), c(t7$lo, t7$hi), 3)
chk_p("Table S7",                                 c7$p_value, t7$p)
chk("added terms jointly: chi2 (9 df)",           lrt_joint$Chisq[2], 8.80, half(2))
chk("added terms jointly: df",                    lrt_joint$Df[2], 9, TN)
chk("added terms jointly: p",                     lrt_joint$`Pr(>|Chi|)`[2], 0.46, half(2))
chk("size x plasticity: chi2 (1 df)",             lrt_sp$Chisq[2], 1.18, half(2))
chk("size x plasticity: p",                       lrt_sp$`Pr(>|Chi|)`[2], 0.28, half(2))
chk("site x size: chi2 (8 df)",                   lrt_ss$Chisq[2], 7.62, half(2))
chk("site x size: p",                             lrt_ss$`Pr(>|Chi|)`[2], 0.47, half(2))
pl6 <- S6[S6$Variable == "Avg_Plas_SAtoV", ]
chk("plasticity HR per SD (text, 2 dp)",          pl6$Hazard_ratio, 0.88, half(2))
chk("plasticity CI lower (text, 2 dp)",           pl6$CI95_lower, 0.68, half(2))
chk("plasticity CI upper (text, 2 dp)",           pl6$CI95_upper, 1.13, half(2))
chk("plasticity p (text, 2 dp)",                  pl6$p_value, 0.32, half(2))
chk("index minimum across genotypes",             min(idx_g), 0.82, half(2))
chk("index maximum across genotypes",             max(idx_g), 1.35, half(2))
chk("index SD (survival cohort)",                 sd_idx, 0.16, half(2))
chk("index median (survival cohort)",             med_idx, 1.02, half(2))
chk("exposure OR per SD",                         exposure[["OR_perSD"]], 1.16, half(2))
chk("exposure CI lower",                          exposure[["lo"]], 0.86, half(2))
chk("exposure CI upper",                          exposure[["hi"]], 1.56, half(2))
chk("exposure p",                                 exposure[["p"]], 0.33, half(2))
chk("post-break HR per SD",                       postbreak[["HR_perSD"]], 0.81, half(2))
chk("post-break CI lower",                        postbreak[["lo"]], 0.58, half(2))
chk("post-break CI upper",                        postbreak[["hi"]], 1.15, half(2))
chk("post-break p",                               postbreak[["p"]], 0.24, half(2))

## --- 5. expected reproductive output ---
chk("L_inf, no primary break (cm)",               vb_nb[["L_inf"]], 200, TN)
chk("k, no primary break",                        vb_nb[["k"]], 0.016, half(3))
chk("L0, no primary break (cm)",                  vb_nb[["L0"]], 6.0, half(1))
chk("L_inf, primary break (cm)",                  vb_pb[["L_inf"]], 150, TN)
chk("k, primary break",                           vb_pb[["k"]], 0.010, half(3))
chk("L0, primary break (cm)",                     vb_pb[["L0"]], 6.4, half(1))
chk("projected TLE at month 36, no primary break", tle36[["nb"]], 90, TN)
chk("projected TLE at month 36, primary break",   tle36[["pb"]], 49, TN)
chk("refit at fixed L_inf matches original (cm)", max(abs(c(fit_vb(tl_nb, 200)[3] - tle36[["nb"]], fit_vb(tl_pb, 150)[3] - tle36[["pb"]]))), 0, 0.01)
chk("threshold as TLE (cm)",                      thr, 161, TN)
chk("% of threshold, no primary break",           100 * tle36[["nb"]] / thr, 56, TN)
chk("% of threshold, primary break",              100 * tle36[["pb"]] / thr, 30, TN)
chk("SA allometry intercept",                     coef(sa_fit)[[1]], 2.00, half(2))
chk("SA allometry exponent",                      coef(sa_fit)[[2]], 0.75, half(2))
chk("SA allometry observations",                  nrow(sa_alo), 1007, TN)
chk("reduction, surface-area scaling (%)",        red_sa, 52, TN)
chk("reduction, volume scaling (%)",              red_v, 54, TN)
chk("sensitivity range, lower (%)",               min(sens[, -1]), 49, TN)
chk("sensitivity range, upper (%)",               max(sens[, -1]), 54, TN)
chk("maturity gate increases the reduction",      as.numeric(min(gated) > red_sa), 1, TN)
chk("Table S6 written",                           as.numeric(file.exists("Table_S6_maturity_main_effects.csv")), 1, TN)
chk("Table S7 written",                           as.numeric(file.exists("Table_S7_maturity_interactions.csv")), 1, TN)
chk("Table S11 written",                          as.numeric(file.exists("Table_S11_genotype_breakage_initial_size.csv")), 1, TN)
cat(sprintf("\n%d / %d checks passed.\n", CHECK_PASS, CHECK_N))
if (CHECK_PASS < CHECK_N) quit(status = 1)
