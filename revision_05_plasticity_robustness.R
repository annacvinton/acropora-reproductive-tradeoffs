###############################################################################
## revision_05_plasticity_robustness.R
##
## Round-2 robustness analyses of the plasticity results (MEPS-2026-05-036,
## editor and reviewer requests, Oct 2026). Produces:
##
##   Table_S15_plasticity_index_sensitivity.csv
##     Post-break maturation effect and the initial-size x plasticity
##     interaction for all four plasticity metrics (TLE, SA, V, SA:V), under
##     (a) the published index (Million et al. 2022; all ramets),
##     (b) the index recomputed with the V > 0.1 cm^3 ramet filter already
##         used for Table S12, and
##     (c) the index with that filter plus the SA:V < 9 cap (the corrected
##         index used in the manuscript and in Figure S5).
##   Table_S16_genotype_level_robustness.csv
##     Per genotype: published, recomputed (V > 0.1) and corrected (V > 0.1
##     and SA:V < 9) SA:V index, OLS vs median-
##     regression reaction-norm slope (Fig S5 construction), and the
##     leave-one-genotype-out post-break effect (published index).
##   Table_S17_ramet_SAV_growth.csv
##     Ramet-level SA:V as a direct predictor of ramet growth (editor's
##     geometric hypothesis), mixed models with genotype, site and colony
##     random intercepts.
##   Figure_S5_plasticity.png (regenerated)
##     The covariate as actually constructed: genotype-mean SA:V per site
##     against the site mean, per assessment (T6, T9, T12), V > 0.1 cm^3 & SA:V < 9.
##
## The index construction: for each assessment, the genotype's mean ramet
## trait at each site is regressed on the site mean of all ramets
## (Finlay-Wilkinson joint regression); the per-assessment slopes are
## averaged over T6, T9 and T12. With all ramets included this reproduces
## the published per-assessment values to r >= 0.98 (SA, V, SA:V); TLE
## reproduces less exactly (published TLE slopes used a wider ramet set).
##
## Data prep, Table S12 machinery and the Table S13 model helpers are taken
## verbatim from revision_02_plasticity.R (everything before its
## permutation section). Environment as for the other revision scripts,
## plus quantreg. Run: Rscript revision_05_plasticity_robustness.R (~3 min).
###############################################################################

suppressMessages({ library(quantreg) })
src <- readLines("revision_02_plasticity.R")
stop_at <- grep("^## 5. Permutation tests", src)[1]
stopifnot(!is.na(stop_at))
invisible(capture.output(eval(parse(text = src[1:(stop_at - 1)]), envir = globalenv())))
cat(sprintf("revision_05 | %s | prep from revision_02 (lines 1-%d)\n", R.version.string, stop_at - 1))
cat(sprintf("baseline (published SA:V index): post-break HR %.3f p %.3f | T0 x plas HR %.3f p %.3f\n\n",
            r_satov["hr"], r_satov["p"], i_satov["hr"], i_satov["p"]))

###############################################################################
## 1. Index reconstruction: per-assessment genotype-level reaction-norm slopes
###############################################################################
slope_t <- function(t, trait, filt) {
  d <- Data %>%
    transmute(Site, Genotype, TLE = .data[[paste0("T", t, "_TLE")]],
              SA = .data[[paste0("T", t, "_SA")]], V = .data[[paste0("T", t, "_V")]]) %>%
    mutate(SAtoV = ifelse(!is.na(V) & V > 0, SA / V, NA)) %>% filt() %>%
    transmute(Site, Genotype, y = .data[[trait]]) %>% filter(is.finite(y))
  gm  <- d %>% group_by(Site, Genotype) %>% summarize(g = mean(y), .groups = "drop")
  env <- d %>% group_by(Site) %>% summarize(env = mean(y), .groups = "drop")
  gm %>% left_join(env, by = "Site") %>% group_by(Genotype) %>%
    summarize(s = coef(lm(g ~ env))[2], .groups = "drop")
}
build_index <- function(trait, filt) {
  Reduce(function(a, b) left_join(a, b, by = "Genotype"),
         lapply(c(6, 9, 12), function(t) slope_t(t, trait, filt) %>% rename(!!paste0("S", t) := s))) %>%
    transmute(Genotype = as.character(Genotype), S6, S9, S12, idx = rowMeans(cbind(S6, S9, S12)))
}
published <- function(trait) Data %>% group_by(Genotype) %>%
  summarize(pub = first(rowMeans(cbind(.data[[paste0("T6_Plas_", trait)]],
                                       .data[[paste0("T9_Plas_", trait)]],
                                       .data[[paste0("T12_Plas_", trait)]]))), .groups = "drop") %>%
  mutate(Genotype = as.character(Genotype))
f_all <- identity
f_v01 <- function(d) filter(d, !is.na(V), V > 0.1)
f_v01s9 <- function(d) filter(d, !is.na(V), V > 0.1, SAtoV < 9)   # also drops one implausible SA:V record

## the T6 records that drive the published SA:V index
t6 <- Data %>% transmute(Site, Tag, Genotype, TLE = T6_TLE, SA = T6_SA, V = T6_V) %>%
  filter(!is.na(SA), !is.na(V), V > 0) %>% mutate(SAtoV = SA / V) %>% filter(V <= 0.1) %>% arrange(desc(SAtoV))
cat("== T6 ramets excluded by the V > 0.1 cm^3 filter ==\n"); print(as.data.frame(t6), digits = 3); cat("\n")

###############################################################################
## 2. Table S15: four metrics x three index versions
###############################################################################
int_row_d <- function(d, metric) {
  m  <- coxph(subspec(metric), data = d); ia <- paste0("T0_TLE:", metric); s <- summary(m)$coefficients
  c(hr = s[ia, "exp(coef)"], p = s[ia, "Pr(>|z|)"])
}
pbx <- pb %>% mutate(Genotype = as.character(Genotype))
ddx <- dd %>% mutate(Genotype = as.character(Genotype))
idx_sens <- list(); IDX <- list()
for (trait in c("TLE", "SA", "V", "SAtoV")) {
  pv <- published(trait)
  for (ver in c("published", "V>0.1", "V>0.1 & SA:V<9")) {
    ix <- build_index(trait, switch(ver, "published" = f_all, "V>0.1" = f_v01, f_v01s9))
    IDX[[paste(trait, ver)]] <- ix
    r_pub <- cor(left_join(pv, ix, by = "Genotype")$pub, ix$idx[match(pv$Genotype, ix$Genotype)])
    d1 <- pbx %>% left_join(ix %>% select(Genotype, idx), by = "Genotype")
    d2 <- ddx %>% left_join(ix %>% select(Genotype, idx), by = "Genotype")
    r  <- coxme_row(d1, "idx", "idx")
    ps <- summary(coxph(Surv(TimeToEvent, Event) ~ idx + strata(Site), data = d1))$coefficients["idx", "Pr(>|z|)"]
    i  <- int_row_d(d2, "idx")
    idx_sens[[length(idx_sens) + 1]] <- data.frame(
      Metric = trait, Index = ver, r_vs_published = round(r_pub, 3),
      PostBreak_HR = round(r[["hr"]], 3), PostBreak_lower = round(r[["lo"]], 3), PostBreak_upper = round(r[["hi"]], 3),
      PostBreak_p = round(r[["p"]], 3), SiteStratified_p = round(ps, 3),
      Interaction_HR = round(i[["hr"]], 3), Interaction_p = round(i[["p"]], 3))
  }
}
idx_sens <- bind_rows(idx_sens)
write.csv(idx_sens, "Table_S15_plasticity_index_sensitivity.csv", row.names = FALSE)
cat("== Table S15 ==\n"); print(idx_sens, row.names = FALSE); cat("\n")

###############################################################################
## 3. Table S16: genotype-level robustness
###############################################################################
## (a) leave-one-genotype-out, published SA:V index
loo <- bind_rows(lapply(sort(unique(pbx$Genotype)), function(g) {
  r <- coxme_row(filter(pbx, Genotype != g), "Avg_Plas_SAtoV", "Avg_Plas_SAtoV")
  i <- int_row_d(filter(ddx, Genotype != g), "Avg_Plas_SAtoV")
  data.frame(Genotype = g, LOO_PostBreak_HR = round(r[["hr"]], 3), LOO_PostBreak_lower = round(r[["lo"]], 3),
             LOO_PostBreak_upper = round(r[["hi"]], 3), LOO_PostBreak_p = round(r[["p"]], 3),
             LOO_Interaction_HR = round(i[["hr"]], 3), LOO_Interaction_p = round(i[["p"]], 3))
}))
## (b) ramet-level pooled reaction norms (former Fig S5 construction): OLS vs median regression
d6 <- rs_env(rs_base(6), FALSE) %>% mutate(Genotype = as.character(Genotype))
slopes <- d6 %>% group_by(Genotype) %>%
  summarize(n_ramet_obs = n(), OLS_slope = coef(lm(SAV ~ env))[2],
            Median_regression_slope = coef(rq(SAV ~ env, tau = 0.5))[2], .groups = "drop")
geno_rob <- published("SAtoV") %>% rename(Published_SAtoV_index = pub) %>%
  left_join(IDX[["SAtoV V>0.1"]] %>% select(Genotype, Recomputed_index_V01 = idx), by = "Genotype") %>%
  left_join(IDX[["SAtoV V>0.1 & SA:V<9"]] %>% select(Genotype, Corrected_index_V01_SAV9 = idx), by = "Genotype") %>%
  left_join(slopes, by = "Genotype") %>% left_join(loo, by = "Genotype") %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>% arrange(desc(Published_SAtoV_index))
write.csv(geno_rob, "Table_S16_genotype_level_robustness.csv", row.names = FALSE)
cat("== Table S16 ==\n"); print(geno_rob, row.names = FALSE); cat("\n")
steep <- geno_rob$Genotype[which.max(geno_rob$OLS_slope)]
d6x <- filter(d6, Genotype != steep)
full <- bestfit(SAV ~ env + (1 + env | Genotype) + (1 | Colony), d6x)
red  <- bestfit(SAV ~ env + (1 | Genotype) + (1 | Colony), d6x)
chi_x <- as.numeric(2 * (logLik(full) - logLik(red)))
cat(sprintf("  Table S12 random-slope test (T6-T12 standard): all genotypes chi2 %.2f p %.3f; without genotype %s chi2 %.2f p %.3f\n\n",
            rs_tests$t6_std$chi, rs_tests$t6_std$p, steep, chi_x, p_mix(chi_x)))

###############################################################################
## 4. Table S17: ramet SA:V -> ramet growth (editor's geometric hypothesis)
###############################################################################
idx_pub <- published("SAtoV") %>% rename(index = pub)
gr <- bind_rows(lapply(c(0, 3, 6, 9), function(t0) {
  t1 <- t0 + 3; c0 <- function(s) Data[[paste0("T", t0, "_", s)]]; c1 <- function(s) Data[[paste0("T", t1, "_", s)]]
  data.frame(Site = Data$Site, Tag = Data$Tag, Genotype = as.character(Data$Genotype), t0 = t0,
             TLE0 = c0("TLE"), TLE1 = c1("TLE"), SA0 = c0("SA"), V0 = c0("V"), Break1 = c1("Break"))
})) %>%
  filter(!is.na(TLE0), !is.na(TLE1), !is.na(SA0), !is.na(V0), V0 > 0.1, TLE0 > 0, TLE1 > 0,
         is.na(Break1) | Break1 == 0) %>%
  mutate(SAV0 = SA0 / V0) %>% filter(SAV0 < 9) %>%
  mutate(growth = (TLE1 - TLE0) / 3, rgr = log(TLE1 / TLE0) / 3,
         Colony = interaction(Site, Tag), logTLE0 = log(TLE0)) %>%
  left_join(idx_pub, by = "Genotype")
ctl <- lmerControl(check.conv.singular = .makeCC(action = "ignore", tol = 1e-4))
fg <- function(fm) lmer(fm, data = gr, REML = FALSE, control = ctl)
RE <- "+ (1 | Genotype) + (1 | Site) + (1 | Colony)"
grow_row <- function(label, response, extra = "") {
  full <- fg(as.formula(paste(response, "~ SAV0", extra, "+ logTLE0 + factor(t0)", RE)))
  red  <- fg(as.formula(paste(response, "~", if (nzchar(extra)) sub("^\\+ ", "", extra) else "1", "+ logTLE0 + factor(t0)", RE)))
  b <- fixef(full)[["SAV0"]]; se <- sqrt(vcov(full)["SAV0", "SAV0"])
  data.frame(Model = label, Response = response, n_intervals = nrow(gr), n_colonies = n_distinct(gr$Colony),
             SAV_beta = round(b, 4), SAV_SE = round(se, 4), z = round(b / se, 2),
             LRT_p = signif(anova(red, full)$`Pr(>Chisq)`[2], 3))
}
growth_tab <- bind_rows(
  grow_row("absolute growth (cm/month) ~ ramet SA:V + log TLE0 + period + RE", "growth"),
  grow_row("relative growth (log ratio/month) ~ ramet SA:V + log TLE0 + period + RE", "rgr"),
  grow_row("absolute growth ~ ramet SA:V + published plasticity index + ...", "growth", "+ index"))
write.csv(growth_tab, "Table_S17_ramet_SAV_growth.csv", row.names = FALSE)
cat("== Table S17 ==\n"); print(growth_tab, row.names = FALSE); cat("\n")

###############################################################################
## 5. Figure S5 regenerated: the covariate as constructed (V > 0.1 cm^3)
###############################################################################
fig_d <- bind_rows(lapply(c(6, 9, 12), function(t) {
  d <- Data %>% transmute(Site, Genotype = as.character(Genotype),
                          SA = .data[[paste0("T", t, "_SA")]], V = .data[[paste0("T", t, "_V")]]) %>%
    filter(!is.na(SA), !is.na(V), V > 0.1) %>% mutate(SAV = SA / V) %>% filter(SAV < 9)
  gm  <- d %>% group_by(Site, Genotype) %>% summarize(g = mean(SAV), .groups = "drop")
  env <- d %>% group_by(Site) %>% summarize(env = mean(SAV), .groups = "drop")
  gm %>% left_join(env, by = "Site") %>% mutate(Assessment = paste0("T", t))
})) %>% mutate(Assessment = factor(Assessment, levels = c("T6", "T9", "T12")))
pS5 <- ggplot(fig_d, aes(env, g, colour = Genotype)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
  geom_point(size = 2.2, alpha = 0.85) +
  geom_smooth(method = "lm", se = FALSE, formula = y ~ x, linewidth = 0.9) +
  facet_wrap(~ Assessment, nrow = 1) +
  labs(x = "Site mean SA:V (environmental index)", y = "Genotype mean SA:V at site") +
  theme_minimal(base_size = 15) +
  theme(panel.border = element_rect(colour = "grey70", fill = NA), legend.position = "bottom",
        strip.text = element_text(size = 15, face = "bold"), axis.text = element_text(size = 13),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background = element_rect(fill = "white", colour = NA)) +
  guides(colour = guide_legend(nrow = 1))
ggsave("Figure_S5_plasticity.png", pS5, width = 14, height = 5.6, dpi = 300, bg = "white")
cat("  Figure_S5_plasticity.png written (per-assessment genotype-mean reaction norms, V > 0.1 & SA:V < 9)\n\n")


###############################################################################
## 5b. Figure 4 regenerated: main-effects maturity model with the corrected index
##     (repo Section 6 verbatim, with the model specification and covariate
##     substituted; see Results for the LRT-based simplification)
###############################################################################
suppressMessages({ library(survminer); library(cowplot); library(forcats); library(broom) }); tidy <- broom::tidy
IDXC <- IDX[["SAtoV V>0.1 & SA:V<9"]]
SRC6 <- readLines("Coral_data_analysis.R")
a <- grep("# Section 6: Fit Cox Model and Create Figure 4", SRC6, fixed = TRUE)[1]
b <- grep("^combined_plot_2x3 <- plot_grid\\(", SRC6)[1]
b <- b + which(SRC6[b:length(SRC6)] == ")")[1] - 1      # closing paren of the assembly
sec6 <- SRC6[a:b]
## (i) corrected index in place of the published column, applied right after the prep block
k <- grep("^cox_full_model <- coxph\\(", sec6)[1]
sec6 <- append(sec6, c(
  'maturity_analysis_clean$Avg_Plas_SAtoV <- IDXC$idx[match(as.character(maturity_analysis_clean$Genotype), IDXC$Genotype)]',
  'stopifnot(!any(is.na(maturity_analysis_clean$Avg_Plas_SAtoV)))'), after = k - 1)
## (ii) main-effects model in place of the interaction model
k <- grep("^cox_full_model <- coxph\\(", sec6)[1]; e <- k + which(sec6[k:length(sec6)] == ")")[1] - 1
sec6 <- c(sec6[1:(k - 1)],
          'cox_full_model <- coxph(Surv(TimeToEvent, Event) ~ Site + T0_TLE + HadPrimaryBreak + Avg_Plas_SAtoV,',
          '                        data = maturity_analysis_clean)',
          sec6[(e + 1):length(sec6)])
stopifnot(exists("maturity_analysis"))
invisible(capture.output(suppressWarnings(eval(parse(text = sec6), envir = globalenv()))))
asg <- function(p) if (inherits(p, "ggsurvplot")) p$plot + bigger4 else p + bigger4
bigger4 <- theme(text = element_text(size = 15), axis.text = element_text(size = 13), axis.title = element_text(size = 15),
                 plot.title = element_text(size = 16, face = "bold"), legend.text = element_text(size = 13), legend.title = element_text(size = 14))
left_column  <- plot_grid(asg(forest_plot), asg(plot_tle), asg(plot_plasticity), ncol = 1, rel_heights = c(1.2, 1, 1))
right_column <- plot_grid(asg(plot_site), asg(plot_break), NULL, ncol = 1, rel_heights = c(1.2, 1, 1))
combined_plot_2x3 <- plot_grid(left_column, right_column, ncol = 2, rel_widths = c(1, 1), align = "v", axis = "tb")
ggsave("Figure4_revised.png", combined_plot_2x3, width = 14, height = 17, dpi = 300, bg = "white")
cat(sprintf("  Figure4_revised.png written (main-effects model: %d terms; plasticity p = %.2f)\n",
            length(coef(cox_full_model)), summary(cox_full_model)$coefficients["Avg_Plas_SAtoV", "Pr(>|z|)"]))


###############################################################################
## 5c. Manuscript values under the corrected index (reported in Results and
##     Tables S4, S8, S9, S10): exposure model, descriptive splits, the
##     main-effects maturity model, and the survival break-type x plasticity test
###############################################################################
suppressMessages({ library(lme4) })
Sys.setenv(R14_REPORT = "0"); source("r14_survival.R")
IDXC <- IDX[["SAtoV V>0.1 & SA:V<9"]]
sv <- build("wyatt") %>% mutate(Genotype = as.character(Genotype)) %>% left_join(IDXC %>% select(Genotype, idx), by = "Genotype") %>%
  mutate(HadPrimary = as.integer(SimplifiedBreakType == "Primary_Branch"), Any = as.integer(SimplifiedBreakType != "No_Break"),
         Sec = as.integer(SimplifiedBreakType == "Secondary_Or_Other"))
sd_idx <- sd(sv$idx); med_idx <- median(sv$idx)
mexp <- suppressWarnings(glmer(HadPrimary ~ idx + (1 | Site), family = binomial, data = sv))
be <- fixef(mexp)[["idx"]]; se_e <- sqrt(vcov(mexp)["idx", "idx"])
exposure <- c(OR_perSD = exp(be * sd_idx), lo = exp((be - 1.96 * se_e) * sd_idx), hi = exp((be + 1.96 * se_e) * sd_idx), p = 2 * pnorm(-abs(be / se_e)))
mort_tab <- sv %>% mutate(Group = ifelse(idx > med_idx, "High", "Low")) %>% group_by(Group, SimplifiedBreakType) %>%
  summarize(N = n(), Deaths = sum(Event), Mortality_pct = round(100 * mean(Event), 1), .groups = "drop")
brk_tab <- sv %>% mutate(Group = ifelse(idx > med_idx, "High", "Low")) %>% group_by(Group) %>%
  summarize(N = n(), Any_break = sum(Any), Any_pct = round(100 * mean(Any), 1), Primary = sum(HadPrimary), Primary_pct = round(100 * mean(HadPrimary), 1),
            Secondary = sum(Sec), Secondary_pct = round(100 * mean(Sec), 1), .groups = "drop")
pbc <- pbx %>% left_join(IDXC %>% select(Genotype, idx), by = "Genotype")
mat_tab <- pbc %>% mutate(Group = ifelse(idx > med_idx, "High", "Low")) %>% group_by(Group) %>%
  summarize(N = n(), Mature = sum(Event), Mature_pct = round(100 * mean(Event), 1),
            Median_time_to_maturity = median(TimeToEvent[Event == 1]), Mean_time_observed = round(mean(TimeToEvent), 1), .groups = "drop")
mpb <- coxme(Surv(TimeToEvent, Event) ~ idx + (1 | Site), data = pbc); spb <- summary(mpb)$coefficients
postbreak <- c(HR_perSD = exp(spb["idx", "coef"] * sd_idx), lo = exp((spb["idx", "coef"] - 1.96 * spb["idx", "se(coef)"]) * sd_idx),
               hi = exp((spb["idx", "coef"] + 1.96 * spb["idx", "se(coef)"]) * sd_idx), p = spb["idx", "p"])
ddc <- ddx %>% left_join(IDXC %>% select(Genotype, idx), by = "Genotype")
m_full <- coxph(subspec("idx"), data = ddc)
m_noint <- update(m_full, . ~ . - T0_TLE:idx)
m_main <- coxph(Surv(TimeToEvent, Event) ~ Site + T0_TLE + HadPrimaryBreak + idx, data = ddc)
lrt_int  <- as.numeric(2 * (logLik(m_full) - logLik(m_noint)))
lrt_site <- as.numeric(2 * (logLik(m_noint) - logLik(m_main)))
sm <- summary(m_main)$coefficients; cim <- exp(confint(m_main))
sv2 <- sv %>% mutate(BT = factor(SimplifiedBreakType))
ms1 <- coxme(Surv(TimeToEvent, Event) ~ BT * idx + (1 | Site) + (1 | Genotype), data = sv2)
ms0 <- coxme(Surv(TimeToEvent, Event) ~ BT + idx + (1 | Site) + (1 | Genotype), data = sv2)
chi_bt <- as.numeric(2 * (ms1$loglik["Integrated"] - ms0$loglik["Integrated"]))
vals <- data.frame(quantity = c("index SD (survival cohort)", "index median", "exposure OR per SD", "exposure p", "post-break HR per SD", "post-break p",
  "interaction LRT chi2 (df 1)", "interaction LRT p", "site x size LRT chi2 (df 8)", "site x size LRT p",
  "main-effects: primary-break HR", "main-effects: initial-size HR", "main-effects: plasticity HR per SD", "main-effects: plasticity p",
  "main-effects: Marker 32 HR", "main-effects: EDR HR", "main-effects: LRT chi2 (df 11)", "main-effects: concordance", "main-effects: n", "main-effects: events",
  "survival break-type x plasticity LR chi2 (df 2)", "survival break-type x plasticity p"),
  value = round(c(sd_idx, med_idx, exposure[["OR_perSD"]], exposure[["p"]], postbreak[["HR_perSD"]], postbreak[["p"]],
  lrt_int, pchisq(lrt_int, 1, lower.tail = FALSE), lrt_site, pchisq(lrt_site, 8, lower.tail = FALSE),
  sm["HadPrimaryBreakTRUE", "exp(coef)"], sm["T0_TLE", "exp(coef)"], exp(sm["idx", "coef"] * sd(ddc$idx)), sm["idx", "Pr(>|z|)"],
  sm["SiteMarker 32", "exp(coef)"], sm["SiteEDR", "exp(coef)"], summary(m_main)$logtest[["test"]], summary(m_main)$concordance[[1]], m_main$n, m_main$nevent,
  chi_bt, pchisq(chi_bt, 2, lower.tail = FALSE)), 4))
write.csv(vals, "corrected_index_manuscript_values.csv", row.names = FALSE)
write.csv(mort_tab, "Table_S4_mortality_by_break_type_and_plasticity.csv", row.names = FALSE)
write.csv(brk_tab, "Table_S8_breakage_by_plasticity_group.csv", row.names = FALSE)
write.csv(mat_tab, "Table_S9_maturity_after_primary_break.csv", row.names = FALSE)
cat("== manuscript values (corrected index) ==\n"); print(vals, row.names = FALSE); cat("\n")

###############################################################################
## 6. Reproduction check
###############################################################################
cat("== Reproduction check ==\n")
CHECK_N <- 0L; CHECK_PASS <- 0L
chk <- function(name, value, target, tol) {
  ok <- is.finite(value) && abs(value - target) <= tol
  CHECK_N <<- CHECK_N + 1L; CHECK_PASS <<- CHECK_PASS + as.integer(ok)
  cat(sprintf("  [%s] %-52s %9.4f  vs %8.4f\n", if (ok) "PASS" else "FAIL", name, value, target))
}
g <- function(m, v) idx_sens %>% filter(Metric == m, Index == v)
chk("published SA:V index reproduced (r)",     g("SAtoV","published")$r_vs_published, 0.999, 0.002)
chk("published SA index reproduced (r)",       g("SA","published")$r_vs_published,    0.989, 0.005)
chk("published V index reproduced (r)",        g("V","published")$r_vs_published,     0.984, 0.005)
chk("SA:V published: post-break HR",           g("SAtoV","published")$PostBreak_HR,   1.626, 0.04)
chk("SA:V published: interaction HR",          g("SAtoV","published")$Interaction_HR, 0.837, 0.01)
chk("SA:V V>0.1: post-break HR",               g("SAtoV","V>0.1")$PostBreak_HR,       0.912, 0.01)
chk("SA:V V>0.1: post-break p",                g("SAtoV","V>0.1")$PostBreak_p,        0.673, 0.01)
chk("SA:V V>0.1: interaction p",               g("SAtoV","V>0.1")$Interaction_p,      0.884, 0.01)
chk("no other metric significant (min p)",     min(idx_sens$PostBreak_p[idx_sens$Metric != "SAtoV"]), 0.198, 0.5)
chk("SA:V V>0.1 & SA:V<9: post-break p",        g("SAtoV","V>0.1 & SA:V<9")$PostBreak_p, 0.240, 0.02)
chk("T6 fragments excluded by filter",         nrow(t6), 3, 0.5)
chk("genotype 31 published index",             geno_rob$Published_SAtoV_index[geno_rob$Genotype == "31"], 2.147, 0.01)
chk("genotype 31 recomputed index",            geno_rob$Recomputed_index_V01[geno_rob$Genotype == "31"],  0.853, 0.01)
chk("genotype 50 recomputed index",            geno_rob$Recomputed_index_V01[geno_rob$Genotype == "50"],  0.659, 0.01)
idx_corr_s16 <- c("31" = 0.851, "50" = 0.881, "44" = 1.354, "7" = 1.033, "3" = 1.016, "1" = 0.821, "62" = 0.899,
                  "13" = 1.097, "36" = 1.161, "41" = 1.004)        # corrected index as printed in Table S16
chk("corrected index vs Table S16 (max |diff|)", max(abs(geno_rob$Corrected_index_V01_SAV9[match(names(idx_corr_s16), geno_rob$Genotype)] - idx_corr_s16)), 0, 0.00051)
chk("steepest OLS slope is genotype 62",       as.numeric(steep == "62"), 1, 0.5)
chk("genotype 62 OLS slope",                   geno_rob$OLS_slope[geno_rob$Genotype == "62"], 3.609, 0.01)
chk("genotype 62 median-regression slope",     geno_rob$Median_regression_slope[geno_rob$Genotype == "62"], 1.050, 0.01)
chk("LOO drop-62 post-break p",                geno_rob$LOO_PostBreak_p[geno_rob$Genotype == "62"], 0.054, 0.005)
chk("LOO drop-31 post-break p",                geno_rob$LOO_PostBreak_p[geno_rob$Genotype == "31"], 0.143, 0.005)
chk("LOO interaction max p",                   max(geno_rob$LOO_Interaction_p), 0.043, 0.005)
chk("S12 heterogeneity without 62 (p)",        p_mix(chi_x), 0.83, 0.02)
chk("growth model intervals",                  growth_tab$n_intervals[1], 615, 0.5)
chk("relative growth ~ SA:V beta",             growth_tab$SAV_beta[2], -0.038, 0.002)
chk("absolute growth ~ SA:V LRT p (ns)",       growth_tab$LRT_p[1], 0.285, 0.02)
chk("Figure S5 written",                       as.numeric(file.exists("Figure_S5_plasticity.png")), 1, 0.5)
chk("Fig 4 model: 11 terms (no interactions)", length(coef(cox_full_model)), 11, 0.5)
chk("Fig 4 model: primary-break HR",           exp(coef(cox_full_model)["HadPrimaryBreakTRUE"]), 0.464, 0.005)
chk("Fig 4 model: initial-size HR",            exp(coef(cox_full_model)["T0_TLE"]), 1.123, 0.005)
chk("Fig 4 model: plasticity p",               summary(cox_full_model)$coefficients["Avg_Plas_SAtoV","Pr(>|z|)"], 0.32, 0.01)
chk("Figure 4 written",                        as.numeric(file.exists("Figure4_revised.png")), 1, 0.5)
chk("exposure OR per SD",                      exposure[["OR_perSD"]], 1.16, 0.01)
chk("exposure p",                              exposure[["p"]], 0.33, 0.01)
chk("post-break HR per SD",                    postbreak[["HR_perSD"]], 0.81, 0.01)
chk("post-break p",                            postbreak[["p"]], 0.24, 0.01)
chk("interaction LRT p",                       pchisq(lrt_int, 1, lower.tail = FALSE), 0.277, 0.005)
chk("site x size LRT p",                       pchisq(lrt_site, 8, lower.tail = FALSE), 0.472, 0.005)
chk("main-effects primary-break HR",           sm["HadPrimaryBreakTRUE", "exp(coef)"], 0.464, 0.002)
chk("main-effects initial-size HR",            sm["T0_TLE", "exp(coef)"], 1.123, 0.002)
chk("main-effects plasticity p",               sm["idx", "Pr(>|z|)"], 0.32, 0.01)
chk("main-effects Marker 32 HR",               sm["SiteMarker 32", "exp(coef)"], 6.92, 0.02)
chk("main-effects EDR HR",                     sm["SiteEDR", "exp(coef)"], 4.03, 0.02)
chk("main-effects LRT chi2",                   summary(m_main)$logtest[["test"]], 56.40, 0.05)
chk("main-effects concordance",                summary(m_main)$concordance[[1]], 0.779, 0.002)
chk("S4 total deaths",                         sum(mort_tab$Deaths), 95, 0.5)
chk("S8 High primary count",                   brk_tab$Primary[brk_tab$Group == "High"], 80, 0.5)
chk("S9 High mature pct",                      mat_tab$Mature_pct[mat_tab$Group == "High"], 36.2, 0.05)
chk("survival BT x plasticity p",              pchisq(chi_bt, 2, lower.tail = FALSE), 0.61, 0.01)
cat(sprintf("\n%d / %d checks passed.\n", CHECK_PASS, CHECK_N))
if (CHECK_PASS < CHECK_N) quit(status = 1)
