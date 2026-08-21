################################################################################
# Section E5: mixed-effects breakage model
#
# Data prep is verbatim from Coral_data_analysis.R (repo, Section 1 lines 57-166
# and Section 3 lines 179-202), with two changes only:
#   (1) the public CSV file name (_pub.csv)
#   (2) a ColonyID column (Site + Tag) for the colony-level frailty
################################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(survival); library(coxme)
})

SITE_LEVELS <- c("E. Sambo", "Marker 32", "W. Sambo", "Big Pine",
                 "Dave's Ledge", "Looe Key", "EDR",
                 "Maryland Shoals", "Bahia Honda")
GENO_LEVELS <- c("36","1","50","3","44","7","31","13","62","41")

Data <- read.csv("acropora_cervicornis_monitoring_2018_2021_pub.csv",
                 header = TRUE, sep = ",")

corals_of_interest <- Data %>%
  dplyr::select(Site, Tag, Genotype, T0_TLE, dplyr::matches("T\\d+_Survival$")) %>%
  dplyr::filter(
    if_any(matches("Survival"), ~ . == "D") |
      !is.na(T42_Survival) & T42_Survival != ""
  ) %>%
  mutate(Site     = factor(Site, levels = SITE_LEVELS),
         Genotype = factor(Genotype, levels = GENO_LEVELS)) %>%
  arrange(Genotype, Site, Tag)

break_patterns <- Data %>%
  dplyr::mutate(Genotype = as.character(Genotype)) %>%
  dplyr::semi_join(corals_of_interest, by = c("Site", "Tag")) %>%
  dplyr::select(Site, Tag, Genotype,
                dplyr::matches("T\\d+_Break$"),
                dplyr::matches("T\\d+_BreakType$"),
                dplyr::matches("T\\d+_Survival$"),
                dplyr::matches("T\\d+_TLE$")) %>%
  dplyr::mutate(Site     = factor(Site, levels = SITE_LEVELS),
                Genotype = factor(Genotype, levels = GENO_LEVELS)) %>%
  dplyr::arrange(Genotype, Site, Tag)

break_patterns <- break_patterns %>%
  rowwise() %>%
  dplyr::mutate(
    HadBreak    = ifelse(any(c_across(dplyr::matches("T\\d+_Break$")) == 1, na.rm = TRUE), 1, 0),
    FinalBreaks = sum(c_across(dplyr::matches("T\\d+_Break$")) == 1, na.rm = TRUE)
  ) %>%
  ungroup()

break_data <- break_patterns %>%
  dplyr::mutate(across(dplyr::matches("T\\d+_Break$"),
                       ~case_when(is.na(.) ~ NA_real_,
                                  . %in% c("0", 0) ~ 0,
                                  . %in% c("1", 1) ~ 1,
                                  TRUE ~ NA_real_))) %>%
  tidyr::pivot_longer(cols = dplyr::matches("T\\d+_Break$"),
                      names_to = c("Time"), names_pattern = "T(\\d+)_Break",
                      values_to = "Break") %>%
  dplyr::mutate(Time = as.numeric(Time)) %>%
  dplyr::select(Site, Tag, Genotype, Time, Break, HadBreak, FinalBreaks)

break_recurrent_data <- break_data %>%
  arrange(Site, Tag, Time) %>%
  group_by(Site, Tag, Genotype) %>%
  mutate(start_time = lag(Time, default = 0),
         stop_time  = Time,
         event      = ifelse(Break == 1, 1, 0)) %>%
  ungroup() %>%
  left_join(dplyr::select(break_patterns, Site, Tag, Genotype, T0_TLE),
            by = c("Site", "Tag", "Genotype")) %>%
  filter(!is.na(start_time), !is.na(stop_time), stop_time > start_time,
         !is.na(event), !is.na(Genotype), !is.na(Site), !is.na(T0_TLE)) %>%
  mutate(ColonyID = factor(paste(Site, Tag, sep = "_")))

break_intervals <- break_recurrent_data   # alias used by the figure/bootstrap scripts

coxme_break_GS <- coxme(Surv(start_time, stop_time, event) ~ T0_TLE +
                          (1 | Genotype) + (1 | Site) + (1 | ColonyID),
                        data = break_intervals)
