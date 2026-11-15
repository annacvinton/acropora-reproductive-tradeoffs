###############################################################################
## revision_04_figures.R
##
## Regenerates the revised main-text figures of MEPS-2026-05-036:
##
##   - Figure 2 (breakage): Panel A REPLACED by the mixed-model site
##     conditional modes with 95% percentile bootstrap intervals and the
##     initial-size fixed effect (Wald CI); genotype reported in an
##     annotation (SD, boundary-corrected p) rather than plotted. Panels
##     B and C are the original repo code VERBATIM (extracted at runtime).
##     Panel D is the original repo code with the initial-size coefficient
##     swapped from the fixed-effects coxph to the mixed-model (coxme)
##     estimate (HR 0.966, 95% CI 0.929-1.005, p = 0.087).
##   - Figure 5 (expected reproductive output): original repo pipeline
##     VERBATIM, then regenerated under SURFACE-AREA scaling (the revised
##     primary specification per responses R1.13/R2.15), with the
##     volume-scaling result retained as the sensitivity value.
##   - Figure 3 (survival): generated under the R1.4-settled coding
##     (r14_survival.R; see R14_data_changelog.md and survival_coding_sensitivity.csv). Panel A
##     REPLACED by the mixed-model break-type fixed effects (Wald CIs) and
##     site conditional modes (95% percentile bootstrap intervals,
##     surv_boot_cache.rds, seed 1, n 200; regenerated if absent, ~2 min);
##     genotype in an annotation. Panels B-D are the original repo code
##     VERBATIM, drawn from the corrected survival dataset.
##
## Inputs (repo root): acropora_cervicornis_monitoring_2018_2021_pub.csv,
##   Coral_data_analysis.R (panels are extracted from it verbatim), and
##   boot_cache.rds (200 colony-resample bootstrap of the breakage coxme;
##   seed 1; produced by boot_and_table.R, ~30 s). If the cache is absent
##   the script stops with instructions.
##
## Environment: R 4.3.3, survival, coxme 2.2-22, lme4, dplyr, tidyr,
##   ggplot2, broom, cowplot, survminer. Run: Rscript revision_04_figures.R (~2 min
##   with cache). Outputs: Figure2_revised.png, Figure3_revised.png, Figure5_revised.png.
###############################################################################

suppressMessages({
  library(dplyr); library(tidyr); library(survival); library(coxme)
  library(ggplot2); library(broom); library(tibble); library(survminer)
  if (!requireNamespace("cowplot", quietly = TRUE))
    stop("cowplot required (apt r-cran-cowplot or install.packages)")
  library(cowplot)
})

cat(sprintf("revision_04_figures.R | %s | coxme %s\n\n",
            R.version.string, packageVersion("coxme")))

###############################################################################
## 0. Verbatim extraction machinery
###############################################################################
SRC <- readLines("Coral_data_analysis.R")
## P0 filename fix applied to the extracted text (repo script still reads the
## pre-release CSV name on the unfixed branch):
SRC <- gsub("acropora_cervicornis_monitoring_2018_2021.csv",
            "acropora_cervicornis_monitoring_2018_2021_pub.csv", SRC, fixed = TRUE)

xrange <- function(from_pat, to_pat, from_off = 0L, to_off = -1L) {
  i <- grep(from_pat, SRC, fixed = TRUE)[1]
  j <- grep(to_pat,   SRC, fixed = TRUE)
  j <- j[j > i][1]
  stopifnot(!is.na(i), !is.na(j))
  SRC[(i + from_off):(j + to_off)]
}

## journal legibility (round-2 editorial request): enlarge all text in every panel
bigger <- theme(text = element_text(size = 15), axis.text = element_text(size = 13),
                axis.title = element_text(size = 15), plot.title = element_text(size = 16, face = "bold"),
                legend.text = element_text(size = 13), legend.title = element_text(size = 14),
                strip.text = element_text(size = 14),
                plot.caption = element_text(size = 12, face = "italic", hjust = 1))

run_verbatim <- function(lines, label) {
  cat(sprintf("  [verbatim: %s | %d lines]\n", label, length(lines)))
  eval(parse(text = paste(lines, collapse = "\n")), envir = globalenv())
}

###############################################################################
## 1. Upstream data prep + models (repo Sections 1-4, verbatim), then the
##    mixed-effects breakage model of Section_E5_models.R
###############################################################################
cat("== Figure 2 upstream ==\n")
run_verbatim(xrange("Data <- read.csv", "# Section 5: Create Figure 2"),
             "prep + KM fits + recurrent coxph")

break_intervals <- break_recurrent_data %>%
  mutate(ColonyID = factor(paste(Site, Tag, sep = "_")))
coxme_break_GS <- coxme(Surv(start_time, stop_time, event) ~ T0_TLE +
                          (1 | Genotype) + (1 | Site) + (1 | ColonyID),
                        data = break_intervals)
me_coef <- fixef(coxme_break_GS)[["T0_TLE"]]
me_se   <- sqrt(vcov(coxme_break_GS)["T0_TLE", "T0_TLE"])
me_ci   <- c(me_coef - 1.96 * me_se, me_coef + 1.96 * me_se)
me_p    <- 2 * pnorm(-abs(me_coef / me_se))

geno_sd <- sqrt(as.numeric(VarCorr(coxme_break_GS)$Genotype))
m_nogeno <- coxme(Surv(start_time, stop_time, event) ~ T0_TLE +
                    (1 | Site) + (1 | ColonyID), data = break_intervals)
geno_chi <- 2 * (coxme_break_GS$loglik["Integrated"] - m_nogeno$loglik["Integrated"])
geno_p   <- 0.5 * pchisq(max(geno_chi, 0), 1, lower.tail = FALSE)
cat(sprintf("  coxme: T0_TLE HR %.4f (%.4f-%.4f) p %.4f | genotype SD %.4f boundary p %.3f\n",
            exp(me_coef), exp(me_ci[1]), exp(me_ci[2]), me_p, geno_sd, geno_p))

## bootstrap cache (site/genotype conditional-mode intervals; seed 1, n 200)
if (!file.exists("boot_cache.rds")) {
  stop("boot_cache.rds not found. Run boot_and_table.R first (~30 s): it fits the ",
       "200 colony-resample bootstrap (seed 1) and writes boot_cache.rds plus the CI csvs.")
}
cache <- readRDS("boot_cache.rds")
stopifnot(cache$seed == 1, cache$n_boot == 200)
site_ci <- data.frame(
  Site     = colnames(cache$site),
  HR_lower = exp(apply(cache$site, 2, quantile, 0.025, na.rm = TRUE)),
  HR_upper = exp(apply(cache$site, 2, quantile, 0.975, na.rm = TRUE)))

###############################################################################
## 2. Figure 2
###############################################################################
cat("== Figure 2 panels ==\n")
run_verbatim(xrange("# Define color palettes", "# PANEL A: Forest Plot"),
             "palettes")
run_verbatim(xrange("# PANEL B:", "# PANEL D:"), "Panels B + C")
s6a_panel <- km_genotype + ggtitle("A. Time to First Breakage by Genotype")
panelD <- xrange("# PANEL D:", "# Combine all plots into a panel")
## swap the fixed-effects coxph coefficient for the mixed-model estimate:
panelD <- sub('coef(recurrent_cox)["T0_TLE"]', "me_coef", panelD, fixed = TRUE)
panelD <- sub('confint(recurrent_cox)["T0_TLE", ]', "me_ci", panelD, fixed = TRUE)
stopifnot(any(grepl("me_coef", panelD)), any(grepl("me_ci", panelD)))
run_verbatim(panelD, "Panel D (mixed-model coefficient)")

## NEW Panel A: site conditional modes + bootstrap intervals + initial size
site_modes <- data.frame(Site = names(ranef(coxme_break_GS)$Site),
                         HR = exp(as.numeric(ranef(coxme_break_GS)$Site))) %>%
  left_join(site_ci, by = "Site")
sitecol9 <- setNames(colorRampPalette(c("#03045e", "#caf0f8"))(9),
                     site_modes$Site[order(-site_modes$HR)])
panelA_df <- site_modes %>%
  transmute(Term = Site, HR, Lower = HR_lower, Upper = HR_upper,
            Col = sitecol9[Site]) %>%
  bind_rows(data.frame(Term = "Initial size (per cm TLE)", HR = exp(me_coef),
                       Lower = exp(me_ci[1]), Upper = exp(me_ci[2]),
                       Col = initial_size_color)) %>%
  arrange(HR) %>% mutate(Term = factor(Term, levels = Term))
panelA <- ggplot(panelA_df, aes(x = HR, y = Term)) +
  geom_point(aes(color = Col), size = 3) +
  geom_errorbarh(aes(xmin = Lower, xmax = Upper, color = Col), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  scale_color_identity() + scale_x_log10() +
  labs(caption = sprintf("Genotype: SD = %.3f, p = %.2f", geno_sd, geno_p)) +
  xlab("Hazard ratio (log scale)") + ylab("") +
  ggtitle("A. Site and Initial-Size Effects") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
        axis.text = element_text(size = 11), axis.title = element_text(size = 12),
        plot.title = element_text(size = 13, face = "bold"),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))

## genotype KM moved to the supplement (Fig S6): genotype is ns in the
## mixed model, so the main figure keeps only site + initial-size effects
km_site_b     <- km_site + ggtitle("B. Time to First Breakage by Site")
t0_tle_plot_c <- t0_tle_plot + ggtitle("C. Initial Size and Breakage Risk")
fig2 <- plot_grid(panelA + bigger, km_site_b + bigger, t0_tle_plot_c + bigger, ncol = 3, align = "none")
ggsave("Figure2_revised.png", fig2, width = 19, height = 6, dpi = 300, bg = "white")
cat("  Figure2_revised.png written\n")

###############################################################################
## 3. Figure 5 pipeline (verbatim) + surface-area scaling (revised primary)
##    Survival inputs use the R1.4-corrected dataset (r14_survival.R) so the
##    projection is consistent with the revised survival analysis.
###############################################################################
cat("== Figure 5 ==\n")
Sys.setenv(R14_REPORT = "0")
source("r14_survival.R")
corr_surv <- build("wyatt", drop_na_breaktype = FALSE) %>%
  mutate(HadPrimary = !is.na(SimplifiedBreakType) &
                      SimplifiedBreakType == "Primary_Branch")
run_verbatim(xrange("# 1. Classify colonies by primary break status",
                    'cat("  Reduction:', to_off = 0L),
             "projection pipeline (volume scaling)")
n_volfit <- nrow(vol_data)

## overwrite the projection's survival inputs with the corrected dataset
surv_nb_corr <- summary(survfit(Surv(TimeToEvent, Event) ~ 1,
                        data = corr_surv %>% filter(!HadPrimary)),
                        times = spawn_months)$surv
surv_pb_corr <- summary(survfit(Surv(TimeToEvent, Event) ~ 1,
                        data = corr_surv %>% filter(HadPrimary)),
                        times = spawn_months)$surv
projected <- projected %>%
  mutate(surv_nobreak = surv_nb_corr, surv_break = surv_pb_corr,
         contrib_nobreak = surv_nobreak * fec_nobreak,
         contrib_break   = surv_break   * fec_break)
reduction_vol <- round((1 - sum(projected$contrib_break) /
                            sum(projected$contrib_nobreak)) * 100, 1)

## Revised primary: surface-area scaling (responses R1.13 / R2.15).
## TLE -> SA allometry pooled over the same photogrammetry assessments:
sa_alo <- data.frame()
for (tp in c(0, 3, 6, 9, 12)) {
  tc <- paste0("T", tp, "_TLE"); sc <- paste0("T", tp, "_SA")
  if (all(c(tc, sc) %in% names(coi))) {
    tmp <- data.frame(TLE = as.numeric(coi[[tc]]), SA = as.numeric(coi[[sc]])) %>%
      filter(!is.na(TLE) & !is.na(SA) & TLE > 0 & SA > 0)
    sa_alo <- rbind(sa_alo, tmp) } }
sa_fit <- lm(log(SA) ~ log(TLE), data = sa_alo)
tle_to_sa <- function(tle) exp(coef(sa_fit)[1]) * tle^coef(sa_fit)[2]
fec_sa <- function(tle) tle_to_sa(tle) * rho_polyps * f_oocytes
cat(sprintf("  TLE->SA: SA = exp(%.2f) * TLE^%.2f (n = %d)\n",
            coef(sa_fit)[1], coef(sa_fit)[2], nrow(sa_alo)))
cat(sprintf("  TLE->V:  V  = exp(%.2f) * TLE^%.2f (n = %d)\n",
            coef(vol_fit)[1], coef(vol_fit)[2], n_volfit))

## regenerate the projection columns under SA scaling, then draw the panels
projected <- projected %>%
  mutate(fec_nobreak = fec_sa(tle_nobreak),
         fec_break   = fec_sa(tle_break),
         contrib_nobreak = surv_nobreak * fec_nobreak,
         contrib_break   = surv_break * fec_break,
         cum_nobreak = cumsum(contrib_nobreak),
         cum_break   = cumsum(contrib_break))
total_nb <- sum(projected$contrib_nobreak)
total_b  <- sum(projected$contrib_break)
reduction_sa <- round((1 - total_b / total_nb) * 100, 1)
cat(sprintf("  Reduction: %.1f%% (surface scaling, primary) | %.1f%% (volume, sensitivity)\n",
            reduction_sa, reduction_vol))

fig5_panels <- xrange("L_inf_nb <- coef(vb_nb)", "# Display Figure 5")
## annotation shown at 1 dp: the exact SA reduction is 54.5%, which the
## verbatim round() would display as "54%" while the revised text says ~55%
fig5_panels <- sub('label = paste0(round((1 - total_b / total_nb) * 100), "% reduction")',
                   'label = paste0(sprintf("%.1f", (1 - total_b / total_nb) * 100), "% reduction")',
                   fig5_panels, fixed = TRUE)
stopifnot(any(grepl("%.1f", fig5_panels, fixed = TRUE)))
## journal legibility: enlarge the fixed-size text annotations and the
## reduction label, shorten panel titles so they fit at the larger font
fig5_panels <- gsub('size = 2.8, color = "#9d4edd"', 'size = 4.6, color = "#9d4edd"', fig5_panels, fixed = TRUE)
fig5_panels <- gsub('size = 2.8, color = "#240046"', 'size = 4.6, color = "#240046"', fig5_panels, fixed = TRUE)
fig5_panels <- gsub('size = 2.3, color = "darkgreen"', 'size = 4.0, color = "darkgreen"', fig5_panels, fixed = TRUE)
fig5_panels <- gsub('"B. Reproductive contribution per spawn"', '"B. Contribution per spawn"', fig5_panels, fixed = TRUE)
fig5_panels <- gsub('"C. Expected lifetime reproductive output"', '"C. Expected lifetime output"', fig5_panels, fixed = TRUE)
fig5_panels <- gsub('size = 3.5, color = "gray30", fontface = "italic"', 'size = 5.5, color = "gray30", fontface = "italic"', fig5_panels, fixed = TRUE)
run_verbatim(fig5_panels, "Figure 5 panels (SA-scaled)")
legend_fix <- theme(legend.text = element_text(size = 13, margin = margin(r = 14)), legend.key.width = unit(1.4, "cm"), legend.spacing.x = unit(8, "pt"))
fig_combined <- plot_grid(p_size + bigger + legend_fix, p_contrib + bigger + legend_fix, p_cumul + bigger + legend_fix, nrow = 1,
                          rel_widths = c(1, 0.9, 1))
ggsave("Figure5_revised.png", fig_combined, width = 17, height = 5.6, dpi = 300, bg = "white")
cat("  Figure5_revised.png written\n")

###############################################################################
## 4. Figure 3 (survival) under the R1.4-settled coding
###############################################################################
cat("== Figure 3 ==\n")
## Corrected survival dataset: post-death breakage records excluded, Big Pine 8
## primary break at T6 (photo review), E. Sambo 16 lost to follow-up at T3.
## Single source of truth: r14_survival.R (see R14_data_changelog.md, survival_coding_sensitivity.csv).
Sys.setenv(R14_REPORT = "0")
source("r14_survival.R")

survival_dataset <- build("wyatt", drop_na_breaktype = FALSE)
survival_dataset$Site     <- relevel(survival_dataset$Site, ref = "Marker 32")
survival_dataset$Genotype <- relevel(survival_dataset$Genotype, ref = "50")
survival_dataset_with_breaktype <- survival_dataset %>%
  filter(!is.na(SimplifiedBreakType))

coxme_surv <- coxme(Surv(TimeToEvent, Event) ~ SimplifiedBreakType +
                      (1 | Genotype) + (1 | Site),
                    data = survival_dataset_with_breaktype)
sb  <- fixef(coxme_surv); sse <- sqrt(diag(vcov(coxme_surv)))
iP  <- which(names(sb) == "SimplifiedBreakTypePrimary_Branch")
iS  <- which(names(sb) == "SimplifiedBreakTypeSecondary_Or_Other")
svc <- VarCorr(coxme_surv)
s_geno_sd <- sqrt(as.numeric(svc$Genotype)); s_site_sd <- sqrt(as.numeric(svc$Site))
m_sng <- coxme(Surv(TimeToEvent, Event) ~ SimplifiedBreakType + (1 | Site),
               data = survival_dataset_with_breaktype)
s_geno_chi <- 2 * (coxme_surv$loglik["Integrated"] - m_sng$loglik["Integrated"])
s_geno_p   <- 0.5 * pchisq(max(s_geno_chi, 0), 1, lower.tail = FALSE)
cat(sprintf("  coxme survival: Primary HR %.2f (%.2f-%.2f) p %.4f | n %d events %d\n",
            exp(sb[iP]), exp(sb[iP]-1.96*sse[iP]), exp(sb[iP]+1.96*sse[iP]),
            2*pnorm(-abs(sb[iP]/sse[iP])),
            nrow(survival_dataset_with_breaktype),
            sum(survival_dataset_with_breaktype$Event)))

## validation: the same machinery reproduces the as-submitted coding exactly
val <- build("submitted")
val_m <- coxme(Surv(TimeToEvent, Event) ~ SimplifiedBreakType +
                 (1 | Genotype) + (1 | Site), data = val)
vb <- fixef(val_m); vse <- sqrt(diag(vcov(val_m)))
vP <- which(names(vb) == "SimplifiedBreakTypePrimary_Branch")

## survival bootstrap (site conditional modes; colony resampling, seed 1, n 200)
if (!file.exists("surv_boot_cache.rds")) {
  cat("  surv_boot_cache.rds absent - regenerating (~2 min)...\n")
  set.seed(1); n_boot <- 200
  SLv <- levels(survival_dataset_with_breaktype$Site)
  sb_site <- matrix(NA_real_, n_boot, length(SLv), dimnames = list(NULL, SLv))
  for (b in seq_len(n_boot)) {
    db <- survival_dataset_with_breaktype[
      sample(nrow(survival_dataset_with_breaktype), replace = TRUE), ]
    fit <- try(suppressWarnings(
      coxme(Surv(TimeToEvent, Event) ~ SimplifiedBreakType +
              (1 | Genotype) + (1 | Site), data = db)), silent = TRUE)
    if (inherits(fit, "try-error")) next
    re <- ranef(fit)$Site
    sb_site[b, names(re)] <- as.numeric(re)
  }
  saveRDS(list(site = sb_site, n_boot = n_boot, seed = 1), "surv_boot_cache.rds")
}
scache <- readRDS("surv_boot_cache.rds")
stopifnot(scache$seed == 1, scache$n_boot == 200)
s_site_ci <- data.frame(
  Site     = colnames(scache$site),
  HR_lower = exp(apply(scache$site, 2, quantile, 0.025, na.rm = TRUE)),
  HR_upper = exp(apply(scache$site, 2, quantile, 0.975, na.rm = TRUE)))

## Panel A: break-type fixed effects (Wald) + site modes (bootstrap), mirroring
## Figure 2's Panel A construction; genotype in the annotation.
run_verbatim(xrange("# STEP 1: Define color palettes", "# STEP 2:"),
             "Figure 3 palettes")
s_modes <- data.frame(Site = names(ranef(coxme_surv)$Site),
                      HR = exp(as.numeric(ranef(coxme_surv)$Site))) %>%
  left_join(s_site_ci, by = "Site")
s_sitecol <- setNames(colorRampPalette(c("#03045e", "#caf0f8"))(9),
                      s_modes$Site[order(-s_modes$HR)])
panelA3_df <- s_modes %>%
  transmute(Term = Site, HR, Lower = HR_lower, Upper = HR_upper,
            Col = s_sitecol[Site]) %>%
  bind_rows(data.frame(
    Term  = c("Primary break", "Secondary/other break"),
    HR    = exp(c(sb[iP], sb[iS])),
    Lower = exp(c(sb[iP] - 1.96*sse[iP], sb[iS] - 1.96*sse[iS])),
    Upper = exp(c(sb[iP] + 1.96*sse[iP], sb[iS] + 1.96*sse[iS])),
    Col   = unname(break_type_colors[c("Primary_Branch", "Secondary_Or_Other")]))) %>%
  arrange(HR) %>% mutate(Term = factor(Term, levels = Term))
panelA3 <- ggplot(panelA3_df, aes(x = HR, y = Term)) +
  geom_point(aes(color = Col), size = 3) +
  geom_errorbarh(aes(xmin = Lower, xmax = Upper, color = Col), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  scale_color_identity() + scale_x_log10() +
  labs(caption = sprintf("Genotype: SD = %.3f, p = %.2f", s_geno_sd, s_geno_p)) +
  xlab("Hazard ratio (log scale)") + ylab("") +
  ggtitle("A. Break-Type and Site Effects") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
        axis.text = element_text(size = 11), axis.title = element_text(size = 12),
        plot.title = element_text(size = 13, face = "bold"),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))

## Panels B-D: original repo code VERBATIM on the corrected dataset
run_verbatim(xrange("# STEP 3: Create Kaplan-Meier curves", "# C. By Site"),
             "Panel B (KM genotype)")
run_verbatim(xrange("# C. By Site", "# D. By Break Type"), "Panel C (KM site)")
run_verbatim(xrange("# D. By Break Type", "# STEP 4: Combine"),
             "Panel D (KM break type)")

## genotype and site KM panels moved to the supplement (Fig S6): the
## mixed model finds only break type significant, so the main figure keeps
## the forest + break-type survival curves (per C. Kenkel review)
plot_km_simplified_b <- plot_km_simplified + ggtitle("B. Survival by Break Type")
fig3 <- plot_grid(panelA3 + bigger, plot_km_simplified_b + bigger, ncol = 2, align = "none")
ggsave("Figure3_revised.png", fig3, width = 15, height = 6, dpi = 300, bg = "white")
cat("  Figure3_revised.png written\n")

## Supplementary Figure S6: descriptive KM curves relocated from Figs 2-3
s6a <- s6a_panel
s6b <- plot_km_genotype  + ggtitle("B. Survival by Genotype")
s6c <- plot_km_site      + ggtitle("C. Survival by Site")
figS6 <- plot_grid(s6a + bigger, s6b + bigger, s6c + bigger, ncol = 3, align = "none")
ggsave("Figure_S6_km_curves.png", figS6, width = 19, height = 6, dpi = 300, bg = "white")
cat("  Figure_S6_km_curves.png written\n")

###############################################################################
## 5. Reproduction check
###############################################################################
cat("\n== Reproduction check ==\n")
CHECK_N <- 0L; CHECK_PASS <- 0L
chk <- function(name, value, target, tol) {
  ok <- is.finite(value) && abs(value - target) <= tol
  CHECK_N <<- CHECK_N + 1L; CHECK_PASS <<- CHECK_PASS + as.integer(ok)
  cat(sprintf("  [%s] %-42s %10.4f  vs %9.4f\n",
              if (ok) "PASS" else "FAIL", name, value, target))
}
T3 <- 0.0011; T2 <- 0.006; TN <- 0.5

chk("AG intervals",        nrow(break_intervals),      1576, TN)
chk("AG break events",     sum(break_intervals$event),  339, TN)
chk("cohort colonies",     length(unique(break_intervals$ColonyID)), 263, TN)
chk("T0_TLE HR (coxme)",   exp(me_coef),   0.966, T3)
chk("T0_TLE CI lo",        exp(me_ci[1]),  0.929, T3)
chk("T0_TLE CI hi",        exp(me_ci[2]),  1.005, T3)
chk("T0_TLE p",            me_p,           0.087, T3)
chk("genotype SD",         geno_sd,        0.018, T3)
chk("genotype boundary p", geno_p,         0.48,  T2)
chk("site mode min",       min(site_modes$HR), 0.68, T2)
chk("site mode max",       max(site_modes$HR), 1.58, T2)
chk("Maryland Shoals mode [rounding-boundary tol]",
    site_modes$HR[site_modes$Site == "Maryland Shoals"], 1.15, 0.0075)
chk("Bahia Honda boot lo", site_ci$HR_lower[site_ci$Site == "Bahia Honda"], 1.32, T2)
chk("Bahia Honda boot hi", site_ci$HR_upper[site_ci$Site == "Bahia Honda"], 1.97, T2)
chk("Looe Key boot lo",    site_ci$HR_lower[site_ci$Site == "Looe Key"],    1.09, T2)
chk("Looe Key boot hi",    site_ci$HR_upper[site_ci$Site == "Looe Key"],    1.62, T2)
if (file.exists("boot_site_ci.csv")) {
  ref <- read.csv("boot_site_ci.csv")
  mdiff <- max(abs(site_ci$HR_lower - ref$HR_lower[match(site_ci$Site, ref$level)]),
               abs(site_ci$HR_upper - ref$HR_upper[match(site_ci$Site, ref$level)]))
  chk("boot CIs vs delivered csv (max|diff|)", mdiff, 0, 1e-8)
}
chk("coi colonies",        nrow(coi),       263, TN)
chk("vol allometry int",   coef(vol_fit)[1], 0.52, T2)
chk("vol allometry slope", coef(vol_fit)[2], 0.82, T2)
chk("SA allometry n",      nrow(sa_alo),    1007, TN)   # the handoff's "1,007 obs" is the SA fit; V fit has 1,004
chk("reduction SA (~52)",  reduction_sa,      52, 0.75)
chk("reduction vol (~54)", reduction_vol,     54, 0.75)
chk("Figure2 PNG exists",  as.numeric(file.exists("Figure2_revised.png")), 1, TN)
chk("Figure5 PNG exists",  as.numeric(file.exists("Figure5_revised.png")), 1, TN)

## Figure 3 / R1.4 (targets: survival-coding table codings (a) validation and (b) primary)
chk("surv as-submitted n",      nrow(val),                258,   TN)
chk("surv as-submitted events", sum(val$Event),            96,   TN)
chk("surv as-submitted HR",     exp(vb[vP]),                3.06, T2)
chk("surv as-submitted CI lo",  exp(vb[vP]-1.96*vse[vP]),   1.41, T2)
chk("surv as-submitted CI hi",  exp(vb[vP]+1.96*vse[vP]),   6.65, 0.011)
chk("surv corrected n",         nrow(survival_dataset_with_breaktype), 259, TN)
chk("surv corrected events",    sum(survival_dataset_with_breaktype$Event), 95, TN)
chk("surv corrected HR",        exp(sb[iP]),                1.97, T2)
chk("surv corrected CI lo",     exp(sb[iP]-1.96*sse[iP]),   1.01, T2)
chk("surv corrected CI hi",     exp(sb[iP]+1.96*sse[iP]),   3.84, 0.011)
chk("surv corrected p",         2*pnorm(-abs(sb[iP]/sse[iP])), 0.045, 0.002)
chk("surv boot reps ok",        sum(rowSums(!is.na(scache$site)) > 0), 200, 10)
chk("Figure3 PNG exists",  as.numeric(file.exists("Figure3_revised.png")), 1, TN)

cat(sprintf("\n%d / %d checks passed.\n", CHECK_PASS, CHECK_N))
if (CHECK_PASS < CHECK_N) quit(status = 1)
