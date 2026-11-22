###############################################################################
## revision_02_plasticity.R
##
## Reproduces the plasticity products of the major revision of MEPS-2026-05-036
## (Vinton et al., Acropora cervicornis reproductive trade-offs):
##
##   - Table S12  Random-slope (genotype x environment) tests of SA:V
##                plasticity, 2 windows x 2 environmental-index constructions
##   - Table S13  Sensitivity suite for the plasticity-maturation analyses
##                (single metrics, elevation, initial size, site-stratified
##                model, initial-size x plasticity interaction, correlations,
##                genotype-level permutation tests)
##   - Figure S5  Reaction norms: ramet SA:V vs site x assessment mean SA:V
##
## Data + provenance
##   Input: acropora_cervicornis_monitoring_2018_2021_pub.csv (this repo).
##   The maturity dataset construction (maturity_corals -> break_patterns ->
##   maturity_summary -> maturity_analysis_clean) is reproduced VERBATIM from
##   Coral_data_analysis.R (approx. lines 927-1150). The SA:V long data,
##   environmental indices, Table S12 tests, permutation machinery, and
##   Figure S5 are revision-added products.
##
## Environment (validated):
##   R 4.3.3, survival 3.5-8, coxme 2.2-22, lme4 1.1-35.1, dplyr, tidyr,
##   ggplot2. Ubuntu recipe:
##     apt-get install -y r-base-core r-base-dev r-cran-survival r-cran-lme4 \
##       r-cran-bdsmatrix r-cran-dplyr r-cran-tidyr r-cran-tibble \
##       r-cran-ggplot2 r-cran-broom
##     curl -sL -o coxme.tgz \
##       https://github.com/cran/coxme/archive/refs/tags/2.2-22.tar.gz
##     tar xzf coxme.tgz && R CMD INSTALL coxme-2.2-22
##
## Run:  Rscript revision_02_plasticity.R          (full, ~2-3 min, 1 core)
##       SMOKE_TEST=1 Rscript revision_02_plasticity.R   (perms at B=200)
##
## Notes on estimation choices (all identified by exact reproduction of the
## published values; see the reproduction-check block at the end):
##   * Table S12 models are fit by MAXIMUM LIKELIHOOD (REML = FALSE):
##       SAV ~ env + (1 + env | Genotype) + (1 | Colony),
##     Colony = interaction(Site, Tag). The random-slope LRT compares against
##     SAV ~ env + (1 | Genotype) + (1 | Colony); p-values use the boundary
##     50:50 chi-sq(1):chi-sq(2) mixture. REML surfaces have multiple local
##     optima in the T6-T12 window, so each fit takes the best of three
##     optimizers (nloptwrap, bobyqa, Nelder-Mead) by log-likelihood.
##   * "Standard" environmental index = mean ramet SA:V per Site x Time cell
##     (focal observation included). "Leave-one-out" = the same cell mean with
##     the focal observation excluded: (sum - SAV_i) / (n - 1).
##   * The Table S13 initial-size x plasticity row uses the ORIGINALLY
##     SUBMITTED fixed-effects coxph specification of the full maturity model
##     (Site + T0_TLE + HadPrimaryBreak + metric + Site:T0_TLE +
##     T0_TLE:metric), per Coral_data_analysis.R; all other Table S13 rows are coxme
##     with a site random intercept on the post-primary-break subset.
##   * Permutation tests permute the genotype -> plasticity assignment: the
##     genotype-level (T6, T9, T12) Plas_SAtoV constants are reassigned among
##     the 10 genotypes and each colony's Avg_Plas recomputed over its own
##     observed-timepoint mask. The single-metric permutation runs on the
##     site-stratified coxph (the same sensitivity specification whose
##     asymptotic p is reported alongside it) with |beta| as the test
##     statistic; the interaction permutation runs on the as-submitted coxph
##     above with the Wald |z| of the interaction term. Both (model,
##     statistic) pairings were identified by exact reproduction of the
##     published permutation p-values at B = 2000. Published
##     p-values (0.083, 0.004; B = 2000) reproduce within Monte-Carlo
##     tolerance; they are seeded but not bit-identical to the originals.
###############################################################################

suppressMessages({
  library(dplyr); library(tidyr); library(survival)
  library(coxme); library(lme4); library(ggplot2)
})

SMOKE_TEST <- identical(Sys.getenv("SMOKE_TEST"), "1")
B_PERM     <- if (SMOKE_TEST) 200L else 2000L
PERM_SEED  <- 20260817
set.seed(PERM_SEED)

cat(sprintf("revision_02_plasticity.R | %s | coxme %s | lme4 %s | B_PERM = %d%s\n\n",
            R.version.string, packageVersion("coxme"), packageVersion("lme4"),
            B_PERM, if (SMOKE_TEST) "  [SMOKE_TEST]" else ""))

Data <- read.csv("acropora_cervicornis_monitoring_2018_2021_pub.csv",
                 header = TRUE, sep = ",")

###############################################################################
## 1. SA:V long data (revision-added; basis of Table S12 and Figure S5)
###############################################################################
sav_long <- Data %>%
  select(Site, Tag, Genotype, matches("^T\\d+_SA$"), matches("^T\\d+_V$")) %>%
  pivot_longer(cols = matches("^T\\d+_(SA|V)$"),
               names_to = c("Time", "Var"), names_pattern = "T(\\d+)_(SA|V)") %>%
  pivot_wider(names_from = Var, values_from = value) %>%
  mutate(Time = as.numeric(Time)) %>%
  filter(!is.na(SA), !is.na(V))

###############################################################################
## 2. Maturity dataset -- VERBATIM from Coral_data_analysis.R (~927-1150)
###############################################################################
maturity_corals <- Data %>%
  dplyr::select(Site, Tag, T0_TLE, Genotype,
    T3_Plas_TLE, T3_Plas_SA, T3_Plas_V, T3_Plas_SAtoV,
    T6_Plas_TLE, T6_Plas_SA, T6_Plas_V, T6_Plas_SAtoV,
    T9_Plas_TLE, T9_Plas_SA, T9_Plas_V, T9_Plas_SAtoV,
    T12_Plas_TLE, T12_Plas_SA, T12_Plas_V, T12_Plas_SAtoV,
    dplyr::matches("T\\d+_Reproductive$"),
    dplyr::matches("T\\d+_Survival$"),
    dplyr::matches("T\\d+_Break$"),
    dplyr::matches("T\\d+_BreakType$")) %>%
  dplyr::filter(
    if_any(matches("T\\d+_Reproductive$"), ~ . == 1) |
      !is.na(T42_Survival) & T42_Survival != "") %>%
  mutate(Site = factor(Site, levels=c("E. Sambo","Marker 32","W. Sambo","Big Pine",
                                      "Dave's Ledge","Looe Key","EDR","Maryland Shoals","Bahia Honda"))) %>%
  mutate(Genotype = factor(Genotype, levels=c("36","1","50","3","44","7","31","13","62","41"))) %>%
  arrange(Genotype, Site, Tag)
maturity_corals <- maturity_corals %>%
  mutate(
    Avg_Plas_TLE = rowMeans(cbind(T6_Plas_TLE, T9_Plas_TLE, T12_Plas_TLE), na.rm = TRUE),
    Avg_Plas_SA = rowMeans(cbind(T6_Plas_SA, T9_Plas_SA, T12_Plas_SA), na.rm = TRUE),
    Avg_Plas_V = rowMeans(cbind(T6_Plas_V, T9_Plas_V, T12_Plas_V), na.rm = TRUE),
    Avg_Plas_SAtoV = rowMeans(cbind(T6_Plas_SAtoV, T9_Plas_SAtoV, T12_Plas_SAtoV), na.rm = TRUE))

break_patterns <- Data %>%
  dplyr::mutate(Genotype = as.character(Genotype)) %>%
  dplyr::semi_join(maturity_corals %>% mutate(Genotype = as.character(Genotype)),
                   by = c("Site", "Tag")) %>%
  dplyr::select(Site, Tag, Genotype, T0_TLE,
    dplyr::matches("T\\d+_Break$"), dplyr::matches("T\\d+_BreakType$"),
    dplyr::matches("T\\d+_Survival$"), dplyr::matches("T\\d+_Reproductive$")) %>%
  dplyr::mutate(
    Site = factor(Site, levels=c("E. Sambo","Marker 32","W. Sambo","Big Pine",
                                 "Dave's Ledge","Looe Key","EDR","Maryland Shoals","Bahia Honda")),
    Genotype = factor(Genotype, levels=c("36","1","50","3","44","7","31","13","62","41"))) %>%
  dplyr::arrange(Genotype, Site, Tag)
break_patterns <- break_patterns %>%
  rowwise() %>%
  dplyr::mutate(
    HadBreak = ifelse(any(c_across(dplyr::matches("T\\d+_Break$")) == 1, na.rm = TRUE), 1, 0),
    FinalBreaks = sum(c_across(dplyr::matches("T\\d+_Break$")) == 1, na.rm = TRUE),
    AllBreakTypes = paste(na.omit(c_across(dplyr::matches("T\\d+_BreakType$"))), collapse = ","),
    MostSevereBreak = case_when(
      grepl("1C", AllBreakTypes) ~ "1C_Primary_Catastrophic",
      grepl("1P", AllBreakTypes) ~ "1P_Primary_Partial",
      grepl("2C", AllBreakTypes) ~ "2C_Secondary_Catastrophic",
      grepl("2P", AllBreakTypes) ~ "2P_Secondary_Partial",
      grepl("3C", AllBreakTypes) ~ "3C_Tertiary_Catastrophic",
      grepl("3P", AllBreakTypes) ~ "3P_Tertiary_Partial",
      grepl("4C", AllBreakTypes) ~ "4C_Quaternary_Catastrophic",
      grepl("4P", AllBreakTypes) ~ "4P_Quaternary_Partial",
      grepl("3", AllBreakTypes) ~ "3_Tertiary_Unspecified",
      grepl("4", AllBreakTypes) ~ "4_Quaternary_Unspecified",
      HadBreak == 0 ~ "None",
      TRUE ~ NA_character_),
    SeverityCategory = case_when(
      grepl("1C|1P", MostSevereBreak) ~ "Primary",
      grepl("2C|2P", MostSevereBreak) ~ "Secondary",
      grepl("3", MostSevereBreak) ~ "Tertiary",
      grepl("4", MostSevereBreak) ~ "Quaternary",
      MostSevereBreak == "None" ~ "None",
      TRUE ~ NA_character_),
    BreakType = case_when(
      grepl("Catastrophic", MostSevereBreak) ~ "Catastrophic",
      grepl("Partial", MostSevereBreak) ~ "Partial",
      grepl("Unspecified", MostSevereBreak) ~ "Unspecified",
      MostSevereBreak == "None" ~ "None",
      TRUE ~ NA_character_)) %>%
  ungroup()

maturity_long <- break_patterns %>%
  tidyr::pivot_longer(cols = dplyr::matches("T\\d+_Reproductive$"),
                      names_to = "TimePoint", values_to = "SexuallyMature") %>%
  dplyr::mutate(Time = as.numeric(gsub("T(\\d+)_Reproductive", "\\1", TimePoint)))
surv_long <- break_patterns %>%
  tidyr::pivot_longer(cols = dplyr::matches("T\\d+_Survival$"),
                      names_to = "SurvTimePoint", values_to = "Survival") %>%
  dplyr::mutate(Time = as.numeric(gsub("T(\\d+)_Survival", "\\1", SurvTimePoint))) %>%
  dplyr::select(Site, Tag, T0_TLE, Genotype, Time, Survival)
maturity_surv_long <- maturity_long %>%
  dplyr::left_join(surv_long, by = c("Site", "Tag","T0_TLE", "Genotype", "Time"))
maturity_summary <- maturity_surv_long %>%
  dplyr::filter(!is.na(SexuallyMature)) %>%
  dplyr::group_by(Site, Tag, Genotype) %>%
  dplyr::summarize(
    FirstMaturityTime = ifelse(any(SexuallyMature == 1), min(Time[SexuallyMature == 1]), NA),
    LastObsTime = max(Time),
    EverMature = ifelse(any(SexuallyMature == 1), 1, 0),
    DeathTime = ifelse(any(Survival == "D"), min(Time[Survival == "D"]), NA),
    CensoredByDeath = ifelse(!is.na(DeathTime) & (is.na(FirstMaturityTime) | DeathTime < FirstMaturityTime), 1, 0),
    .groups = "drop")
maturity_summary <- maturity_summary %>%
  dplyr::mutate(
    TimeToEvent = ifelse(!is.na(FirstMaturityTime), FirstMaturityTime,
                         ifelse(!is.na(DeathTime), DeathTime, LastObsTime)),
    Event = EverMature, DeathCensored = CensoredByDeath)
maturity_analysis <- maturity_summary %>%
  dplyr::left_join(maturity_corals %>%
      dplyr::select(Site, Tag, T0_TLE, Genotype, Avg_Plas_TLE, Avg_Plas_SA, Avg_Plas_V, Avg_Plas_SAtoV),
    by = c("Site", "Tag", "Genotype")) %>%
  dplyr::left_join(break_patterns %>%
      dplyr::select(Site, Tag, Genotype, HadBreak, FinalBreaks, MostSevereBreak, SeverityCategory, BreakType),
    by = c("Site", "Tag", "Genotype")) %>%
  mutate(HadPrimaryBreak = MostSevereBreak %in% c("1C_Primary_Catastrophic", "1P_Primary_Partial"))
maturity_analysis <- maturity_analysis %>% dplyr::filter(!is.na(TimeToEvent) & !is.na(Event))
maturity_analysis_clean <- maturity_analysis %>%
  mutate(Site = factor(Site), Genotype = factor(Genotype),
         HadPrimaryBreak = factor(HadPrimaryBreak, levels = c("FALSE", "TRUE")),
         T0_TLE_Quartile = ntile(T0_TLE, 4) %>%
           factor(labels = c("Smallest", "Small-Med", "Med-Large", "Largest")))
## end verbatim block ---------------------------------------------------------

dd <- maturity_analysis_clean
pb <- dd %>% filter(HadPrimaryBreak == "TRUE")
cat(sprintf("maturity dataset: n = %d (%d events) | post-primary-break: n = %d (%d events)\n\n",
            nrow(dd), sum(dd$Event), nrow(pb), sum(pb$Event)))

###############################################################################
## 3. Table S12 -- random genotype-slope tests of SA:V plasticity
###############################################################################
cat("== Table S12: random-slope tests ==\n")

rs_base <- function(tmin) sav_long %>%
  filter(Time >= tmin, Time <= 12, V > 0.1) %>%
  mutate(SAV = SA / V, Colony = interaction(Site, Tag))

rs_env <- function(d, loo) {
  if (!loo) d %>% group_by(Site, Time) %>% mutate(env = mean(SAV)) %>% ungroup()
  else      d %>% group_by(Site, Time) %>%
              mutate(env = (sum(SAV) - SAV) / (n() - 1)) %>% ungroup()
}

## ML fits with a small optimizer sweep (multiple local optima exist,
## esp. in the T6-T12 window); best fit by log-likelihood is kept.
bestfit <- function(form, d) {
  opts <- list(list(optimizer = "nloptwrap"),
               list(optimizer = "bobyqa",      optCtrl = list(maxfun = 1e5)),
               list(optimizer = "Nelder_Mead", optCtrl = list(maxfun = 1e5)))
  fits <- lapply(opts, function(o) {
    ctl <- do.call(lmerControl, c(o, list(
      check.conv.grad = .makeCC("ignore", tol = 0.002),
      check.conv.singular = .makeCC(action = "ignore", tol = 1e-4))))
    tryCatch(suppressWarnings(lmer(form, data = d, REML = FALSE, control = ctl)),
             error = function(e) NULL)
  })
  fits <- fits[!sapply(fits, is.null)]
  fits[[which.max(sapply(fits, logLik))]]
}

p_mix <- function(x) 0.5 * (pchisq(x, 1, lower.tail = FALSE) +
                            pchisq(x, 2, lower.tail = FALSE))

rs_row <- function(tmin, loo) {
  d    <- rs_env(rs_base(tmin), loo)
  full <- bestfit(SAV ~ env + (1 + env | Genotype) + (1 | Colony), d)
  red  <- bestfit(SAV ~ env + (1 | Genotype) + (1 | Colony), d)
  chi  <- as.numeric(2 * (logLik(full) - logLik(red)))
  vc   <- as.data.frame(VarCorr(full))
  list(n = nrow(d), slope = unname(fixef(full)["env"]),
       sd = vc$sdcor[vc$grp == "Genotype" & vc$var1 == "env" & is.na(vc$var2)],
       chi = chi, p = p_mix(chi))
}

rs_tests <- list(t3_std = rs_row(3, FALSE), t3_loo = rs_row(3, TRUE),
            t6_std = rs_row(6, FALSE), t6_loo = rs_row(6, TRUE))
for (nm in names(rs_tests)) with(rs_tests[[nm]], cat(sprintf(
  "  %-7s n %4d  mean slope %6.3f  slope SD %6.3f  chi2 %6.3f  p %6.3f\n",
  nm, n, slope, sd, chi, p)))

###############################################################################
## 4. Table S13 -- deterministic rows
###############################################################################
cat("\n== Table S13: sensitivity suite ==\n")

## 4a. single plasticity metrics, post-break subset, coxme with site RI
coxme_row <- function(d, rhs, term) {
  m  <- coxme(as.formula(paste0("Surv(TimeToEvent, Event) ~ ", rhs, " + (1 | Site)")), data = d)
  b  <- unname(fixef(m)[term]); se <- sqrt(vcov(m)[term, term])
  c(hr = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
    p = 2 * pnorm(-abs(b / se)), beta = unname(b))
}
r_satov <- coxme_row(pb, "Avg_Plas_SAtoV", "Avg_Plas_SAtoV")
r_tle   <- coxme_row(pb, "Avg_Plas_TLE",   "Avg_Plas_TLE")
r_sa    <- coxme_row(pb, "Avg_Plas_SA",    "Avg_Plas_SA")
r_v     <- coxme_row(pb, "Avg_Plas_V",     "Avg_Plas_V")

## 4b. site-stratified sensitivity (asymptotic)
m_strat <- coxph(Surv(TimeToEvent, Event) ~ Avg_Plas_SAtoV + strata(Site), data = pb)
p_strat <- summary(m_strat)$coefficients["Avg_Plas_SAtoV", "Pr(>|z|)"]

## 4c. elevation = genotype mean ramet SA:V (T6-T12, V > 0.1)
elev_tab <- sav_long %>% filter(Time >= 6, Time <= 12, V > 0.1) %>%
  mutate(SAV = SA / V) %>% group_by(Genotype) %>%
  summarize(Elev = mean(SAV), .groups = "drop") %>%
  mutate(Genotype = as.character(Genotype))
pbE <- pb %>% mutate(Genotype_chr = as.character(Genotype)) %>%
  left_join(elev_tab, by = c("Genotype_chr" = "Genotype"))
r_elev  <- coxme_row(pbE, "Elev", "Elev")
r_slel  <- coxme_row(pbE, "Avg_Plas_SAtoV + Elev", "Avg_Plas_SAtoV")
r_slelE <- coxme_row(pbE, "Avg_Plas_SAtoV + Elev", "Elev")
gg <- pbE %>% group_by(Genotype_chr) %>%
  summarize(P = mean(Avg_Plas_SAtoV), E = first(Elev), .groups = "drop")
cor_slope_elev <- cor(gg$P, gg$E)

## 4d. + initial size
r_slt0 <- coxme_row(pb, "Avg_Plas_SAtoV + T0_TLE", "Avg_Plas_SAtoV")
r_t0   <- coxme_row(pb, "Avg_Plas_SAtoV + T0_TLE", "T0_TLE")

## 4e. initial size x plasticity: ORIGINALLY SUBMITTED coxph full maturity
##     model (cf. Coral_data_analysis.R cox_full_model, ~lines 1136-1147);
##     interaction assessed per metric on the full maturity dataset
subspec <- function(metric) as.formula(paste0(
  "Surv(TimeToEvent, Event) ~ Site * T0_TLE * HadPrimaryBreak * ", metric,
  " - Site:T0_TLE:HadPrimaryBreak:", metric, " - Site:HadPrimaryBreak:", metric,
  " - Site:T0_TLE:HadPrimaryBreak - Site:T0_TLE:", metric,
  " - T0_TLE:HadPrimaryBreak - T0_TLE:HadPrimaryBreak:", metric,
  " - HadPrimaryBreak:", metric, " - Site:HadPrimaryBreak - Site:", metric))
int_row <- function(metric) {
  m  <- coxph(subspec(metric), data = dd)
  m0 <- update(m, as.formula(paste0(". ~ . - T0_TLE:", metric)))
  ia <- paste0("T0_TLE:", metric)
  s  <- summary(m)$coefficients; ci <- summary(m)$conf.int
  c(hr = s[ia, "exp(coef)"], lo = ci[ia, "lower .95"], hi = ci[ia, "upper .95"],
    p = s[ia, "Pr(>|z|)"], lrt = 2 * (logLik(m) - logLik(m0))[1],
    beta = unname(coef(m)[ia]))
}
i_satov <- int_row("Avg_Plas_SAtoV")
i_tle   <- int_row("Avg_Plas_TLE")
i_sa    <- int_row("Avg_Plas_SA")
i_v     <- int_row("Avg_Plas_V")

## 4f. correlations among plasticity metrics (full maturity dataset)
cor_tle <- cor(dd$Avg_Plas_SAtoV, dd$Avg_Plas_TLE)
cor_sa  <- cor(dd$Avg_Plas_SAtoV, dd$Avg_Plas_SA)
cor_v   <- cor(dd$Avg_Plas_SAtoV, dd$Avg_Plas_V)

fmt <- function(x, lab) sprintf("  %-26s HR %5.3f (%5.3f-%5.3f)  p %6.4f\n",
                                lab, x["hr"], x["lo"], x["hi"], x["p"])
cat(fmt(r_satov, "Plas_SAtoV (post-break)"), fmt(r_tle, "Plas_TLE"),
    fmt(r_sa, "Plas_SA"), fmt(r_v, "Plas_V"),
    sprintf("  %-26s p %6.4f\n", "site-stratified (asympt.)", p_strat),
    fmt(r_elev, "Elevation alone"), fmt(r_slel, "slope | + elevation"),
    fmt(r_slelE, "elevation | + slope"),
    sprintf("  %-26s r %5.3f\n", "cor(slope, elevation)", cor_slope_elev),
    fmt(r_slt0, "slope | + initial size"), fmt(r_t0, "T0_TLE | + slope"),
    fmt(i_satov, "T0 x Plas_SAtoV (full mod)"),
    sprintf("  %-26s LRT chi2 %5.3f | other-metric interaction p: TLE %5.3f SA %5.3f V %5.3f\n",
            "", i_satov["lrt"], i_tle["p"], i_sa["p"], i_v["p"]),
    sprintf("  %-26s TLE %5.3f SA %5.3f V %5.3f\n",
            "cor(Plas_SAtoV, .)", cor_tle, cor_sa, cor_v), sep = "")

###############################################################################
## 5. Permutation tests (genotype -> plasticity reassignment, |beta| stat)
###############################################################################
cat(sprintf("\n== Permutation tests (B = %d, seed %d) ==\n", B_PERM, PERM_SEED))

plas_profile <- maturity_corals %>%
  select(Genotype, T6_Plas_SAtoV, T9_Plas_SAtoV, T12_Plas_SAtoV) %>%
  group_by(Genotype) %>%
  summarize(across(everything(), ~ first(na.omit(.))), .groups = "drop")
gl   <- as.character(plas_profile$Genotype)
prof <- as.matrix(plas_profile[, 2:4]); rownames(prof) <- gl
stopifnot(!anyNA(prof))
plascols <- maturity_corals %>%
  select(Site, Tag, Genotype, T6_Plas_SAtoV, T9_Plas_SAtoV, T12_Plas_SAtoV)
pbP <- pb %>% left_join(plascols, by = c("Site", "Tag", "Genotype"))
ddP <- dd %>% left_join(plascols, by = c("Site", "Tag", "Genotype"))
mask_pb <- !is.na(cbind(pbP$T6_Plas_SAtoV, pbP$T9_Plas_SAtoV, pbP$T12_Plas_SAtoV))
mask_dd <- !is.na(cbind(ddP$T6_Plas_SAtoV, ddP$T9_Plas_SAtoV, ddP$T12_Plas_SAtoV))

perm_avg <- function(d, mask, perm) {
  donor <- prof[perm[as.character(d$Genotype)], , drop = FALSE]
  rowSums(donor * mask, na.rm = TRUE) / rowSums(mask)
}
idp <- setNames(gl, gl)   # identity check: must reproduce observed Avg exactly
stopifnot(max(abs(perm_avg(pbP, mask_pb, idp) - pbP$Avg_Plas_SAtoV)) < 1e-10,
          max(abs(perm_avg(ddP, mask_dd, idp) - ddP$Avg_Plas_SAtoV)) < 1e-10)

## 5a. single-metric test on the site-stratified coxph (post-break subset)
beta_strat <- function(x) { d <- pbP; d$P <- x
  unname(coef(coxph(Surv(TimeToEvent, Event) ~ P + strata(Site), data = d))["P"]) }
b_obs_strat <- beta_strat(pbP$Avg_Plas_SAtoV)
set.seed(PERM_SEED)
t0 <- Sys.time()
b_perm_strat <- replicate(B_PERM, {
  pi <- setNames(sample(gl), gl); beta_strat(perm_avg(pbP, mask_pb, pi)) })
p_perm_strat <- mean(abs(b_perm_strat) >= abs(b_obs_strat))
cat(sprintf("  Plas_SAtoV genotype-perm p = %.4f   (%.0f s)\n",
            p_perm_strat, as.numeric(Sys.time() - t0, units = "secs")))

## 5b. interaction test on the as-submitted coxph (full maturity dataset);
##     statistic here is the Wald |z| of the interaction term
zstat_int <- function(x) { d <- ddP; d$P <- x
  unname(abs(summary(coxph(subspec("P"), data = d))$coefficients["T0_TLE:P", "z"])) }
z_obs_int <- zstat_int(ddP$Avg_Plas_SAtoV)
set.seed(PERM_SEED)
t0 <- Sys.time()
z_perm_int <- replicate(B_PERM, {
  pi <- setNames(sample(gl), gl); zstat_int(perm_avg(ddP, mask_dd, pi)) })
p_perm_int <- mean(z_perm_int >= z_obs_int)
cat(sprintf("  T0 x Plas_SAtoV genotype-perm p = %.4f   (%.0f s)\n",
            p_perm_int, as.numeric(Sys.time() - t0, units = "secs")))

###############################################################################
## 6. Figure S5 -- reaction norms
###############################################################################
d5 <- rs_env(rs_base(6), loo = FALSE)
n_above <- sum(d5$SAV > 9)
ylo <- floor(min(d5$SAV) * 10) / 10
p5 <- ggplot(d5, aes(env, SAV, color = Genotype)) +
  geom_point(alpha = 0.55, size = 1.4) +
  geom_smooth(aes(group = Genotype), method = "lm", formula = y ~ x,
              se = FALSE, linewidth = 0.6) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
  coord_cartesian(ylim = c(ylo, 9)) +   # display truncation only: fits use all data
  labs(x = expression("Site" %*% "assessment mean SA:V (cm"^-1*")"),
       y = expression("Ramet SA:V (cm"^-1*")"), color = "Genotype") +
  theme_classic(base_size = 11)
ggsave("Figure_S5_plasticity.png", p5, width = 7, height = 5, dpi = 300)
cat(sprintf("\nFigure S5 written (n = %d obs, T6-T12, V > 0.1; %d obs above y = 9 remain in fits)\n",
            nrow(d5), n_above))

###############################################################################
## 7. Reproduction check vs published values
###############################################################################
cat("\n== Reproduction check ==\n")
CHECK_N <- 0L; CHECK_PASS <- 0L
chk <- function(name, value, target, tol) {
  ok <- is.finite(value) && abs(value - target) <= tol
  CHECK_N <<- CHECK_N + 1L; CHECK_PASS <<- CHECK_PASS + as.integer(ok)
  cat(sprintf("  [%s] %-42s %9.4f  vs %8.4f\n",
              if (ok) "PASS" else "FAIL", name, value, target))
}
T3 <- 0.0011; T2 <- 0.006; TN <- 0.5   # 3-dp / 2-dp / integer tolerances

with(rs_tests$t3_std, { chk("S12 T3-12 std n",     n,     832,   TN)
                        chk("S12 T3-12 std slope", slope, 0.792, T3)
                        chk("S12 T3-12 std SD",    sd,    0.233, T3)
                        chk("S12 T3-12 std chi2",  chi,   4.974, T3)
                        chk("S12 T3-12 std p",     p,     0.054, T3) })
with(rs_tests$t3_loo, { chk("S12 T3-12 LOO SD",    sd,    0.165, T3)
                        chk("S12 T3-12 LOO chi2",  chi,   2.023, T3)
                        chk("S12 T3-12 LOO p",     p,     0.259, T3) })
with(rs_tests$t6_std, { chk("S12 T6-12 std n",     n,     622,   TN)
                        chk("S12 T6-12 std slope", slope, 0.643, T3)
                        chk("S12 T6-12 std SD",    sd,    0.362, T3)
                        chk("S12 T6-12 std chi2",  chi,   5.80,  T2)
                        chk("S12 T6-12 std p",     p,     0.036, T3) })
with(rs_tests$t6_loo, { chk("S12 T6-12 LOO slope", slope, 0.347, T3)
                        chk("S12 T6-12 LOO SD",    sd,    0.194, T3)
                        chk("S12 T6-12 LOO chi2",  chi,   1.00,  T2)
                        chk("S12 T6-12 LOO p",     p,     0.462, T3) })

chk("maturity n",        nrow(dd),      178, TN)
chk("maturity events",   sum(dd$Event),  76, TN)
chk("post-break n",      nrow(pb),      121, TN)
chk("post-break events", sum(pb$Event),  43, TN)

chk("S13 SAtoV HR", r_satov["hr"], 1.63, T2); chk("S13 SAtoV lo", r_satov["lo"], 1.01, T2)
chk("S13 SAtoV hi", r_satov["hi"], 2.62, T2); chk("S13 SAtoV p",  r_satov["p"], 0.046, T3)
chk("S13 TLE HR", r_tle["hr"], 1.49, T2); chk("S13 TLE lo", r_tle["lo"], 0.91, T2)
chk("S13 TLE hi", r_tle["hi"], 2.46, T2); chk("S13 TLE p",  r_tle["p"], 0.115, T3)
chk("S13 SA HR",  r_sa["hr"],  1.39, T2); chk("S13 SA lo",  r_sa["lo"],  0.82, T2)
chk("S13 SA hi",  r_sa["hi"],  2.34, T2); chk("S13 SA p",   r_sa["p"],  0.217, T3)
chk("S13 V HR",   r_v["hr"],   1.43, T2); chk("S13 V lo",   r_v["lo"],   0.78, T2)
chk("S13 V hi",   r_v["hi"],   2.62, T2); chk("S13 V p",    r_v["p"],   0.249, T3)
chk("S13 stratified p", p_strat, 0.108, T3)
chk("S13 elev HR", r_elev["hr"], 1.37, T2); chk("S13 elev lo", r_elev["lo"], 0.55, T2)
chk("S13 elev hi", r_elev["hi"], 3.44, T2); chk("S13 elev p",  r_elev["p"], 0.504, T3)
chk("S13 cor(slope,elev)", cor_slope_elev, 0.17, T2)
chk("S13 slope|elev HR", r_slel["hr"], 1.59, T2); chk("S13 slope|elev lo", r_slel["lo"], 0.99, T2)
chk("S13 slope|elev hi", r_slel["hi"], 2.57, T2); chk("S13 slope|elev p",  r_slel["p"], 0.056, T3)
chk("S13 elev|slope HR", r_slelE["hr"], 1.24, T2); chk("S13 elev|slope p", r_slelE["p"], 0.664, T3)
chk("S13 slope|T0 HR", r_slt0["hr"], 1.57, T2); chk("S13 slope|T0 p", r_slt0["p"], 0.065, T3)
chk("S13 T0|slope HR", r_t0["hr"], 1.10, T2);   chk("S13 T0|slope p", r_t0["p"], 0.13, T2)
chk("S13 int HR",  i_satov["hr"],  0.837, T3); chk("S13 int lo", i_satov["lo"], 0.738, T3)
chk("S13 int hi",  i_satov["hi"],  0.951, T3); chk("S13 int p",  i_satov["p"],  0.006, T3)
chk("S13 int LRT", i_satov["lrt"], 7.53,  T2)
chk("S13 int TLE p", i_tle["p"], 0.373, T3)
chk("S13 int SA p",  i_sa["p"],  0.741, T3)
chk("S13 int V p",   i_v["p"],   0.954, T3)
chk("S13 cor TLE", cor_tle, 0.45, T2)
chk("S13 cor SA",  cor_sa,  0.34, T2)
chk("S13 cor V",   cor_v,   0.20, T2)
chk("FigS5 n",       nrow(d5), 622, TN)
chk("FigS5 obs > 9", n_above,    4, TN)

## permutation p-values: Monte-Carlo tolerance (2.5 SE at target p, current B)
mc_tol <- function(p) 2.5 * sqrt(p * (1 - p) / B_PERM)
chk("perm Plas_SAtoV p [MC tol]",   p_perm_strat, 0.083, mc_tol(0.083))
chk("perm T0 x SAtoV p [MC tol]",   p_perm_int,   0.004, mc_tol(0.004))

cat(sprintf("\n%d / %d checks passed.\n", CHECK_PASS, CHECK_N))
if (CHECK_PASS < CHECK_N) quit(status = 1)
