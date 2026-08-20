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
##   - Figure 3 (survival): NOT generated - gated on R1.4 (post-death
##     break-record verification). See the gate message in section 5.
##
## Inputs (repo root): acropora_cervicornis_monitoring_2018_2021_pub.csv,
##   Coral_data_analysis.R (panels are extracted from it verbatim), and
##   boot_cache.rds (200 colony-resample bootstrap of the breakage coxme;
##   seed 1; produced by boot_and_table.R). If the cache is absent, set
##   REGEN_BOOT=1 to rebuild it (~70 min single-core) - otherwise the
##   script stops with instructions.
##
## Environment: R 4.3.3, survival, coxme 2.2-22, lme4, dplyr, tidyr,
##   ggplot2, broom, cowplot. Run: Rscript revision_04_figures.R (~2 min
##   with cache). Outputs: Figure2_revised.png, Figure5_revised.png.
###############################################################################

suppressMessages({
  library(dplyr); library(tidyr); library(survival); library(coxme)
  library(ggplot2); library(broom); library(tibble)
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
  if (identical(Sys.getenv("REGEN_BOOT"), "1")) {
    cat("  boot_cache.rds absent - regenerating (~70 min)...\n")
    form_boot <- Surv(start_time, stop_time, event) ~ T0_TLE +
      (1 | Genotype) + (1 | Site) + (1 | BootID)
    set.seed(1); n_boot <- 200
    ids <- unique(break_intervals$ColonyID)
    SL <- levels(break_intervals$Site); GL <- levels(break_intervals$Genotype)
    site_out <- matrix(NA_real_, n_boot, length(SL), dimnames = list(NULL, SL))
    geno_out <- matrix(NA_real_, n_boot, length(GL), dimnames = list(NULL, GL))
    tle_out  <- rep(NA_real_, n_boot)
    for (b in seq_len(n_boot)) {
      take <- sample(ids, length(ids), replace = TRUE)
      idx  <- unlist(lapply(take, function(i) which(break_intervals$ColonyID == i)))
      db   <- break_intervals[idx, , drop = FALSE]
      db$BootID <- factor(rep(seq_along(take),
                              times = sapply(take, function(i)
                                sum(break_intervals$ColonyID == i))))
      fit <- try(coxme(form_boot, data = db), silent = TRUE)
      if (inherits(fit, "try-error")) next
      re <- ranef(fit)
      site_out[b, names(re$Site)]     <- as.numeric(re$Site)
      geno_out[b, names(re$Genotype)] <- as.numeric(re$Genotype)
      tle_out[b] <- fixef(fit)[["T0_TLE"]]
    }
    saveRDS(list(site = site_out, geno = geno_out, tle = tle_out,
                 n_boot = n_boot, seed = 1), "boot_cache.rds")
  } else {
    stop("boot_cache.rds not found. Copy the cached bootstrap into the repo ",
         "root, or rerun with REGEN_BOOT=1 (~70 min).")
  }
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
  annotate("text", x = max(panelA_df$Upper), y = 1,
           label = sprintf("Genotype: SD = %.3f, p = %.2f", geno_sd, geno_p),
           size = 3.2, hjust = 1, color = "gray30", fontface = "italic") +
  xlab("Hazard ratio (log scale)") + ylab("") +
  ggtitle("A. Site and Initial-Size Effects (Mixed Model)") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
        axis.text = element_text(size = 11), axis.title = element_text(size = 12),
        plot.title = element_text(size = 13, face = "bold"),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))

fig2 <- plot_grid(panelA, km_genotype, km_site, t0_tle_plot,
                  ncol = 2, nrow = 2, align = "none")
ggsave("Figure2_revised.png", fig2, width = 12, height = 10, dpi = 300, bg = "white")
cat("  Figure2_revised.png written\n")

###############################################################################
## 3. Figure 5 pipeline (verbatim) + surface-area scaling (revised primary)
###############################################################################
cat("== Figure 5 ==\n")
run_verbatim(xrange("# 1. Classify colonies by primary break status",
                    'cat("  Reduction:', to_off = 0L),
             "projection pipeline (volume scaling)")
reduction_vol <- reduction          # volume-scaling sensitivity value
n_volfit <- nrow(vol_data)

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
run_verbatim(fig5_panels, "Figure 5 panels (SA-scaled)")
ggsave("Figure5_revised.png", fig_combined, width = 15, height = 5, dpi = 300, bg = "white")
cat("  Figure5_revised.png written\n")

###############################################################################
## 4. Figure 3 gate
###############################################################################
cat("\n== Figure 3: NOT generated ==\n",
    "  Gated on R1.4 (post-death primary-break records; field verification\n",
    "  pending). The survival-panel HR is one of: 3.06 (lifetime coding, as\n",
    "  published), 1.83 (anomalous records excluded), 6.02 (time-varying).\n",
    "  Once R1.4 resolves, add the survival analogue of Panel A (site modes\n",
    "  from the survival coxme) + the break-type panel under the settled\n",
    "  coding, mirroring this script's Figure 2 construction.\n", sep = "")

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
chk("reduction SA (~55)",  reduction_sa,      55, 0.75)
chk("reduction vol (~56)", reduction_vol,     56, 0.75)
chk("Figure2 PNG exists",  as.numeric(file.exists("Figure2_revised.png")), 1, TN)
chk("Figure5 PNG exists",  as.numeric(file.exists("Figure5_revised.png")), 1, TN)

cat(sprintf("\n%d / %d checks passed.\n", CHECK_PASS, CHECK_N))
if (CHECK_PASS < CHECK_N) quit(status = 1)
