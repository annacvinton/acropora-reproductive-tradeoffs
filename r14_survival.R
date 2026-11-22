################################################################################
# R1.4: survival model under three break-coding rules.
# Data prep verbatim from Coral_data_analysis.R Sections 1 & 3, with
# last-actual-observation censoring (not the T42 grid).
################################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(survival); library(coxme)
})

SITE_LEVELS <- c("E. Sambo", "Marker 32", "W. Sambo", "Big Pine",
                 "Dave's Ledge", "Looe Key", "EDR", "Maryland Shoals", "Bahia Honda")
GENO_LEVELS <- c("36","1","50","3","44","7","31","13","62","41")
TP <- c(0,3,6,9,12,15,18,24,30,42)

Data <- read.csv("acropora_cervicornis_monitoring_2018_2021_pub.csv", header = TRUE)

coi <- Data %>%
  dplyr::select(Site, Tag, Genotype, T0_TLE, dplyr::matches("T\\d+_Survival$")) %>%
  dplyr::filter(if_any(matches("Survival"), ~ . == "D") |
                  !is.na(T42_Survival) & T42_Survival != "")

D <- Data %>% dplyr::semi_join(coi, by = c("Site","Tag"))

g <- function(row, pre, t) {
  v <- row[[paste0("T", t, "_", pre)]]
  if (is.null(v) || length(v) == 0 || is.na(v)) return(NA_character_)
  as.character(v)
}

# ---- build one row per colony under a given coding rule -----------------------
build <- function(rule = c("submitted","lifetime","wyatt"),
                  drop_na_breaktype = TRUE) {
  rule <- match.arg(rule)
  out <- lapply(seq_len(nrow(D)), function(i) {
    r <- D[i, ]
    site <- as.character(r$Site); tag <- r$Tag
    key  <- paste(site, tag)

    surv <- trimws(sapply(TP, function(t) g(r, "Survival", t)))
    brk  <- sapply(TP, function(t) g(r, "Break", t))
    bt   <- sapply(TP, function(t) g(r, "BreakType", t))

    # Canonical censoring (revised analyses / Table S14): survivors censored at the
    # last assessment observed ALIVE, not the last non-empty record. With
    # trailing "M" (missing) records these differ; only this construction
    # reproduces the published survival numbers (HR 3.06 etc.).
    alive_idx <- which(!is.na(surv) & surv == "A")
    last_obs  <- if (length(alive_idx)) TP[max(alive_idx)] else NA_real_
    dead_idx  <- which(surv %in% c("D","0"))
    death_t   <- if (length(dead_idx)) TP[min(dead_idx)] else NA_real_

    event <- as.integer(length(dead_idx) > 0)
    tte   <- if (event == 1) death_t else last_obs

    keep <- rep(TRUE, length(TP))
    if (rule %in% c("lifetime","wyatt") && !is.na(death_t)) keep <- TP <= death_t

    if (rule == "wyatt") {
      # Wyatt's photo review, Aug 2026:
      if (key %in% c("Bahia Honda 27","Bahia Honda 29")) {
        keep <- TP <= death_t              # post-mortem fragmentation -> drop
      }
      if (key == "Big Pine 8") {
        # real basal break at T6, concurrent with death; the 1C label sits at
        # T9 only because T6's type cell was left blank. Move it to T6.
        bt[TP == 6] <- "1C"
        keep <- TP <= 6
      }
      if (key == "Big Pine 25") {
        # Claire's data-entry notes: photographed ALIVE at T24; the D at T6
        # is a recording error. Censored alive at T24 (last confirmed alive).
        event <- 0L
        tte   <- 24
        keep  <- TP <= 24
      }
      if (key == "EDR 30") {
        # Claire's data-entry notes: T6 photo missing; the D at T6 is an
        # error and death occurred at T15 (the second D record).
        tte  <- 15
        keep <- TP <= 15
      }
      if (key == "E. Sambo 16") {
        # Photo review: puck absent from the substrate at T6 and thereafter.
        # Coded as lost to follow-up (censored at T3, last confirmed alive),
        # consistent with the dataset's "M" convention applied to the 35
        # colonies coded missing. The as-recorded alternative (death at T6)
        # is reported as a sensitivity variant in survival_coding_sensitivity.csv. The 1C logged
        # at T9 is excluded either way (no colony present).
        event <- 0L
        tte   <- 3
        keep  <- TP <= 3
      }
    }

    had_break <- as.integer(any(brk[keep] %in% c("1", 1), na.rm = TRUE))
    types <- paste(na.omit(bt[keep]), collapse = ",")

    msb <- dplyr::case_when(
      grepl("1C", types) ~ "1C_Primary_Catastrophic",
      grepl("1P", types) ~ "1P_Primary_Partial",
      grepl("2C", types) ~ "2C_Secondary_Catastrophic",
      grepl("2P", types) ~ "2P_Secondary_Partial",
      grepl("3C", types) ~ "3C_Tertiary_Catastrophic",
      grepl("3P", types) ~ "3P_Tertiary_Partial",
      grepl("4C", types) ~ "4C_Quaternary_Catastrophic",
      grepl("4P", types) ~ "4P_Quaternary_Partial",
      grepl("3", types)  ~ "3_Tertiary_Unspecified",
      grepl("4", types)  ~ "4_Quaternary_Unspecified",
      had_break == 0     ~ "None",
      TRUE ~ NA_character_)

    sbt <- dplyr::case_when(
      is.na(msb) ~ NA_character_,
      had_break == 0 ~ "No_Break",
      grepl("^1C|^1P", msb) ~ "Primary_Branch",
      grepl("^2|^3|^4", msb) ~ "Secondary_Or_Other",
      TRUE ~ NA_character_)

    data.frame(Site = site, Tag = tag, Genotype = as.character(r$Genotype),
               TimeToEvent = tte, Event = event, SimplifiedBreakType = sbt,
               stringsAsFactors = FALSE)
  })
  df <- do.call(rbind, out)
  df <- df %>%
    filter(!is.na(TimeToEvent), TimeToEvent > 0) %>%
    mutate(Site = factor(Site, levels = SITE_LEVELS),
           Genotype = factor(Genotype, levels = GENO_LEVELS),
           SimplifiedBreakType = factor(SimplifiedBreakType,
             levels = c("No_Break","Primary_Branch","Secondary_Or_Other")))
  ## drop_na_breaktype = FALSE keeps colonies with unclassifiable breakage
  ## patterns (used for the Figure 3 KM panels, mirroring the original
  ## survival_dataset); the model subset always drops them.
  if (drop_na_breaktype) df <- df %>% filter(!is.na(SimplifiedBreakType))
  df
}

fit_report <- function(df, label) {
  m <- coxme(Surv(TimeToEvent, Event) ~ SimplifiedBreakType +
               (1 | Genotype) + (1 | Site), data = df)
  b  <- fixef(m); se <- sqrt(diag(vcov(m)))
  i  <- which(names(b) == "SimplifiedBreakTypePrimary_Branch")
  vc <- VarCorr(m)
  cat(sprintf("\n--- %s ---\n n = %d | events = %d | Primary/NoBreak/Sec = %d/%d/%d\n",
      label, nrow(df), sum(df$Event),
      sum(df$SimplifiedBreakType == "Primary_Branch"),
      sum(df$SimplifiedBreakType == "No_Break"),
      sum(df$SimplifiedBreakType == "Secondary_Or_Other")))
  cat(sprintf(" Primary-break HR = %.2f  [%.2f, %.2f]  p = %.4f\n",
      exp(b[i]), exp(b[i]-1.96*se[i]), exp(b[i]+1.96*se[i]),
      2*pnorm(-abs(b[i]/se[i]))))
  cat(sprintf(" SD genotype %.3f | SD site %.3f\n",
      sqrt(as.numeric(vc$Genotype)), sqrt(as.numeric(vc$Site))))
  invisible(m)
}

## Report suppressed when sourced by revision_04_figures.R (R14_REPORT=0).
if (!identical(Sys.getenv("R14_REPORT"), "0"))
for (rl in c("submitted","lifetime","wyatt"))
  fit_report(build(rl), switch(rl,
    submitted = "A. As submitted (all break records, any visit)",
    lifetime  = "B. Lifetime-only (drop all post-death break records)",
    wyatt     = "C. Wyatt-informed (per-colony photo review)"))
