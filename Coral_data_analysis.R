################################################################################
#
# Reproductive Trade-offs in Caribbean Corals: Plasticity Accelerates 
# While Fragmentation Delays Reproductive Development
#
# Vinton, A. C. & Kenkel, C. D.
#
# Analysis and figure code for publication
#
# This script reproduces all figures (Figures 2-5) from the manuscript.
# Data file: acropora_cervicornis_monitoring_2018_2021_pub.csv
#
# Required packages: tidyverse, survival, survminer, ggplot2, cowplot, 
#                    broom, forcats
#
# To run: Set working directory to the folder containing both this script
#         and the data file, then source or run section by section.
#
################################################################################

# ---- Install packages if needed ----
# install.packages(c("tidyverse", "survival", "survminer", "cowplot", 
#                     "broom", "forcats"))

# ---- Load packages ----
library(tidyverse)
library(survival)
library(survminer)
library(ggplot2)
library(cowplot)
library(broom)
library(forcats)

# ---- Publication theme ----
# Consistent theme applied to all panels across all figures
theme_pub <- function() {
  theme_minimal(base_size = 11) %+replace%
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
      plot.title = element_text(size = 13, face = "bold"),
      axis.text = element_text(size = 11),
      axis.title = element_text(size = 12),
      legend.text = element_text(size = 10),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

################################################################################
#
# SECTION 1: DATA LOADING AND COMMON PROCESSING
#
################################################################################

Data <- read.csv("acropora_cervicornis_monitoring_2018_2021_pub.csv", 
                 header = TRUE, sep = ",")

# Identify corals of interest (those that either died or made it to T42)
corals_of_interest <- Data %>%
  dplyr::select(Site, Tag, Genotype, T0_TLE, dplyr::matches("T\\d+_Survival$")) %>%
  dplyr::filter(
    if_any(matches("Survival"), ~ . == "D") |
      !is.na(T42_Survival) & T42_Survival != ""
  ) %>%
  mutate(
    Site = factor(Site, levels = c("E. Sambo", "Marker 32", "W. Sambo", "Big Pine",
                                   "Dave's Ledge", "Looe Key", "EDR", 
                                   "Maryland Shoals", "Bahia Honda")),
    Genotype = factor(Genotype, levels = c("36","1","50","3","44","7","31","13","62","41"))
  ) %>%
  arrange(Genotype, Site, Tag)

# Create break patterns dataset
break_patterns <- Data %>%
  dplyr::mutate(Genotype = as.character(Genotype)) %>%
  dplyr::semi_join(corals_of_interest, by = c("Site", "Tag")) %>%
  dplyr::select(
    Site, Tag, Genotype,
    dplyr::matches("T\\d+_Break$"),
    dplyr::matches("T\\d+_BreakType$"),
    dplyr::matches("T\\d+_Survival$"),
    dplyr::matches("T\\d+_TLE$")
  ) %>%
  dplyr::mutate(
    Site = factor(Site, levels = c("E. Sambo", "Marker 32", "W. Sambo", "Big Pine",
                                   "Dave's Ledge", "Looe Key", "EDR", 
                                   "Maryland Shoals", "Bahia Honda")),
    Genotype = factor(Genotype, levels = c("36","1","50","3","44","7","31","13","62","41"))
  ) %>%
  dplyr::arrange(Genotype, Site, Tag)

# Create summary variables for each coral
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
      TRUE ~ NA_character_
    ),
    SeverityCategory = case_when(
      grepl("1C|1P", MostSevereBreak) ~ "Primary",
      grepl("2C|2P", MostSevereBreak) ~ "Secondary",
      grepl("3", MostSevereBreak) ~ "Tertiary",
      grepl("4", MostSevereBreak) ~ "Quaternary",
      MostSevereBreak == "None" ~ "None",
      TRUE ~ NA_character_
    ),
    BreakType = case_when(
      grepl("Catastrophic", MostSevereBreak) ~ "Catastrophic",
      grepl("Partial", MostSevereBreak) ~ "Partial",
      grepl("Unspecified", MostSevereBreak) ~ "Unspecified",
      MostSevereBreak == "None" ~ "None",
      TRUE ~ NA_character_
    )
  ) %>%
  ungroup()

# Process break data to long format
break_data <- break_patterns %>%
  dplyr::mutate(
    across(dplyr::matches("T\\d+_Break$"),
           ~case_when(
             is.na(.) ~ NA_real_,
             . %in% c("0", 0) ~ 0,
             . %in% c("1", 1) ~ 1,
             TRUE ~ NA_real_
           ))
  ) %>%
  tidyr::pivot_longer(
    cols = dplyr::matches("T\\d+_Break$"),
    names_to = c("Time"),
    names_pattern = "T(\\d+)_Break",
    values_to = "Break"
  ) %>%
  dplyr::mutate(Time = as.numeric(Time)) %>%
  dplyr::select(Site, Tag, Genotype, Time, Break, HadBreak, FinalBreaks, 
                MostSevereBreak, SeverityCategory, BreakType)

# ---- Shared color palettes ----
genotype_colors <- colorRampPalette(
  c("#1b4332", "#2d6a4f", "#40916c", "#52b788", "#74c69d", 
    "#95d5b2", "#b7e4c7", "#d8f3dc", "#f1faee"))(9)
names(genotype_colors) <- c("41", "13", "62", "44", "50", "1", "31", "3", "7")

site_colors <- colorRampPalette(
  c("#03045e", "#023e8a", "#0077b6", "#0096c7", "#00b4d8", 
    "#48cae4", "#90e0ef", "#ade8f4", "#caf0f8"))(8)
names(site_colors) <- c("Bahia Honda", "Looe Key", "Maryland Shoals", "EDR", 
                         "Big Pine", "Dave's Ledge", "W. Sambo", "Marker 32")

initial_size_color <- "#ff8c00"


################################################################################
#
# SECTION 2: FIGURE 2 — BREAKAGE RISK ANALYSIS
#
################################################################################

# Section 3: Recurrent Cox Model for Breakage
################################################################################

# Construct recurrent event survival dataset
break_recurrent_data <- break_data %>%
  arrange(Site, Tag, Time) %>%
  group_by(Site, Tag, Genotype) %>%
  mutate(
    start_time = lag(Time, default = 0),
    stop_time  = Time,
    event      = ifelse(Break == 1, 1, 0)
  ) %>%
  ungroup() %>%
  # Add initial size (T0_TLE)
  left_join(
    dplyr::select(break_patterns, Site, Tag, Genotype, T0_TLE),
    by = c("Site", "Tag", "Genotype")
  ) %>%
  # Drop any rows with missing model-relevant values
  filter(
    !is.na(start_time),
    !is.na(stop_time),
    stop_time > start_time,
    !is.na(event),
    !is.na(Genotype),
    !is.na(Site),
    !is.na(T0_TLE)
  )

# Fit Andersen-Gill recurrent event Cox model
recurrent_cox <- coxph(
  Surv(start_time, stop_time, event) ~ Genotype + Site + T0_TLE + cluster(Tag),
  data = break_recurrent_data
)

# Create tidy dataframe with HRs + CI for plotting
coefs <- as.data.frame(summary(recurrent_cox)$coefficients)
conf_ints <- confint(recurrent_cox)

# Combine into one data frame
forest_df <- coefs %>%
  rownames_to_column("Term") %>%
  mutate(
    HR    = exp(coef),
    Lower = exp(conf_ints[, 1]),
    Upper = exp(conf_ints[, 2])
  )

# Clean term labels
forest_df$Term <- gsub("Genotype", "Genotype ", forest_df$Term)
forest_df$Term <- gsub("Site", "Site ", forest_df$Term)
forest_df$Term <- gsub("T0_TLE", "Initial Colony Size", forest_df$Term)

# Order for display
forest_df <- forest_df %>%
  arrange(desc(HR)) %>%
  mutate(Term = factor(Term, levels = rev(Term)))

# Add significance category
forest_df <- forest_df %>%
  mutate(Significance = ifelse(`Pr(>|z|)` < 0.05, "p < 0.05", "n.s."))

################################################################################
# Section 4: Time-to-First-Break Data for KM Curves
################################################################################

# Create proper time-to-event data for each coral
clean_break_data <- break_data  # Using break_data as it's already clean

time_to_break <- clean_break_data %>%
  group_by(Site, Tag, Genotype) %>%
  summarize(
    # Time to first break or censoring
    time_to_event = case_when(
      any(Break == 1, na.rm = TRUE) ~ min(Time[Break == 1], na.rm = TRUE),
      TRUE ~ max(Time, na.rm = TRUE)
    ),
    # Event indicator (1 = break, 0 = censored)
    had_break = if_else(any(Break == 1, na.rm = TRUE), 1, 0),
    .groups = "drop"
  ) %>%
  ungroup() %>%
  # Remove any rows with NA or Inf time_to_event
  filter(!is.na(time_to_event) & is.finite(time_to_event))

# Create survival objects for KM curves
fit_genotype <- survfit(Surv(time_to_event, had_break) ~ Genotype, data = time_to_break)
fit_site <- survfit(Surv(time_to_event, had_break) ~ Site, data = time_to_break)

################################################################################
# Section 5: Create Figure 2 - Combined Coral Breakage Panel
################################################################################

# Define color palettes that will be used across all panels
# Genotype colors: dark green to light green gradient
genotype_colors <- colorRampPalette(c("#1b4332", "#2d6a4f", "#40916c", "#52b788", "#74c69d", "#95d5b2", "#b7e4c7", "#d8f3dc", "#f1faee"))(9)
names(genotype_colors) <- c("41", "13", "62", "44", "50", "1", "31", "3", "7") # Order by HR

# Site colors: dark blue to light blue gradient  
site_colors <- colorRampPalette(c("#03045e", "#023e8a", "#0077b6", "#0096c7", "#00b4d8", "#48cae4", "#90e0ef", "#ade8f4", "#caf0f8"))(8)
names(site_colors) <- c("Bahia Honda", "Looe Key", "Maryland Shoals", "EDR", "Big Pine", "Dave's Ledge", "W. Sambo", "Marker 32")

# Color for initial size - orange
initial_size_color <- "#ff8c00"

# PANEL A: Forest Plot with color coding
# Add a column to forest_df to identify variable type and assign colors
forest_df <- forest_df %>%
  mutate(
    VarType = case_when(
      grepl("Genotype", Term) ~ "Genotype",
      grepl("Site", Term) ~ "Site", 
      grepl("T0_TLE|Initial Size", Term) ~ "Initial Size",
      TRUE ~ "Other"
    ),
    PlotColor = case_when(
      VarType == "Genotype" ~ genotype_colors[gsub("Genotype ", "", Term)],
      VarType == "Site" ~ site_colors[gsub("Site ", "", Term)],
      VarType == "Initial Size" ~ initial_size_color,
      TRUE ~ "gray50"
    )
  )

# Create the forest plot with custom colors and white background
forest_plot <- ggplot(forest_df, aes(x = HR, y = Term)) +
  geom_point(aes(color = PlotColor), size = 3) +
  geom_errorbarh(aes(xmin = Lower, xmax = Upper, color = PlotColor), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  scale_color_identity() +  # Use the actual color values
  scale_x_log10() +
  xlab("Hazard Ratio (log scale)") +
  ylab("") +
  ggtitle("A. Hazard Ratios for Coral Breakage") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    plot.title = element_text(size = 13, face = "bold"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = unit(c(5.5, 5.5, 5.5, 5.5), "pt")
  )

# PANEL B: Kaplan-Meier curves by genotype with matching colors and line types
# Add Genotype 36 (reference) to the color palette
all_genotype_colors <- c("36" = "#0a3a20", genotype_colors) # Darkest green for reference
genotype_palette_ordered <- all_genotype_colors[levels(time_to_break$Genotype)]

# Convert survfit object to data frame
km_genotype_df <- tidy(fit_genotype)

# Clean the strata names to match the factor levels
km_genotype_df$genotype <- gsub("Genotype=", "", km_genotype_df$strata)
km_genotype_df$genotype <- factor(km_genotype_df$genotype, levels = levels(time_to_break$Genotype))

# Add initial points (time = 0, estimate = 1) for each genotype
initial_points_genotype <- data.frame(
  time = 0,
  estimate = 1,
  n.risk = NA,
  n.event = 0,
  n.censor = 0,
  std.error = 0,
  conf.high = 1,
  conf.low = 1,
  strata = unique(km_genotype_df$strata),
  genotype = unique(km_genotype_df$genotype)
)

# Combine initial points with the rest of the data
km_genotype_df <- rbind(initial_points_genotype, km_genotype_df)
km_genotype_df <- km_genotype_df[order(km_genotype_df$genotype, km_genotype_df$time), ]

# Create line types vector with contrasting patterns for similar colors
genotype_linetypes <- c(
  "36" = "solid",      # Darkest green - solid
  "41" = "longdash",   # Dark green - long dashes
  "13" = "dotted",     # Dark green - dots
  "62" = "twodash",    # Medium green - two dashes
  "44" = "dashed",     # Medium green - regular dashes
  "50" = "dotdash",    # Medium-light green - dot-dash
  "1" = "solid",       # Light green - back to solid
  "31" = "longdash",   # Light green - long dashes
  "3" = "dotted",      # Lightest green - dots
  "7" = "twodash"      # Lightest green - two dashes
)

# Use only the line types for genotypes that exist in the data
genotype_linetypes <- genotype_linetypes[levels(time_to_break$Genotype)]

# Create the plot directly
km_genotype <- ggplot(km_genotype_df, aes(x = time, y = estimate, 
                                          color = genotype, 
                                          linetype = genotype)) +
  geom_step(linewidth = 1.2) +
  scale_color_manual(values = genotype_palette_ordered, name = "Genotype") +
  scale_linetype_manual(values = genotype_linetypes, name = "Genotype") +
  labs(title = "B. Time to First Breakage by Genotype",
       x = "Time (months)",
       y = "Breakage-Free Probability") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    legend.position = "bottom",
    legend.key.size = unit(0.8, "cm"),
    legend.key.width = unit(1.5, "cm"),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    plot.margin = unit(c(5.5, 5.5, 5.5, 5.5), "pt")
  ) +
  guides(
    color = guide_legend(nrow = 2, byrow = TRUE),
    linetype = guide_legend(nrow = 2, byrow = TRUE)
  ) +
  ylim(0, 1) +
  xlim(0, max(km_genotype_df$time))

# PANEL C: Kaplan-Meier curves by site with matching colors and line types
# Add E. Sambo (reference) to the color palette
all_site_colors <- c("E. Sambo" = "#001233", site_colors) # Darkest blue for reference
site_palette_ordered <- all_site_colors[levels(time_to_break$Site)]

# Convert survfit object to data frame
km_site_df <- tidy(fit_site)

# Clean the strata names to match the factor levels
km_site_df$site <- gsub("Site=", "", km_site_df$strata)
km_site_df$site <- factor(km_site_df$site, levels = levels(time_to_break$Site))

# Add initial points (time = 0, estimate = 1) for each site
initial_points_site <- data.frame(
  time = 0,
  estimate = 1,
  n.risk = NA,
  n.event = 0,
  n.censor = 0,
  std.error = 0,
  conf.high = 1,
  conf.low = 1,
  strata = unique(km_site_df$strata),
  site = unique(km_site_df$site)
)

# Combine initial points with the rest of the data
km_site_df <- rbind(initial_points_site, km_site_df)
km_site_df <- km_site_df[order(km_site_df$site, km_site_df$time), ]

# Create line types vector
site_linetypes <- c("solid", "dashed", "dotted", "dotdash", "longdash", 
                    "twodash", "solid", "dashed", "dotted")
names(site_linetypes) <- levels(time_to_break$Site)

# Create the plot directly
km_site <- ggplot(km_site_df, aes(x = time, y = estimate, 
                                  color = site, 
                                  linetype = site)) +
  geom_step(linewidth = 1.2) +
  scale_color_manual(values = site_palette_ordered, name = "Site") +
  scale_linetype_manual(values = site_linetypes, name = "Site") +
  labs(title = "C. Time to First Breakage by Site",
       x = "Time (months)",
       y = "Breakage-Free Probability") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    legend.position = "bottom",
    legend.key.size = unit(0.8, "cm"),
    legend.key.width = unit(1.5, "cm"),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    plot.margin = unit(c(5.5, 5.5, 5.5, 5.5), "pt")
  ) +
  guides(
    color = guide_legend(nrow = 3, byrow = TRUE),
    linetype = guide_legend(nrow = 3, byrow = TRUE)
  ) +
  ylim(0, 1) +
  xlim(0, max(km_site_df$time))

# PANEL D: T0_TLE effect plot with orange color
# Get the coefficient for T0_TLE from your recurrent Cox model
t0_tle_coef <- coef(recurrent_cox)["T0_TLE"]

# Create a range of T0_TLE values based on your data
t0_tle_range <- seq(5, 30, by = 0.1)  # Adjust this range based on your actual data

# Calculate the relative risk for each T0_TLE value
relative_risk <- exp(t0_tle_coef * t0_tle_range)

# Confidence interval (approximation)
conf_int <- confint(recurrent_cox)["T0_TLE", ]
lower_risk <- exp(conf_int[1] * t0_tle_range)
upper_risk <- exp(conf_int[2] * t0_tle_range)

# Create a data frame for plotting
t0_tle_df <- data.frame(
  T0_TLE = t0_tle_range,
  RelativeRisk = relative_risk,
  LowerCI = lower_risk,
  UpperCI = upper_risk
)

# Create the plot with orange color
t0_tle_plot <- ggplot(t0_tle_df, aes(x = T0_TLE, y = RelativeRisk)) +
  geom_line(color = initial_size_color, linewidth = 1.2) +
  geom_ribbon(aes(ymin = LowerCI, ymax = UpperCI), alpha = 0.2, fill = initial_size_color) +
  xlab("Initial Colony Size (TLE, cm)") +
  ylab("Relative Risk of Breakage") +
  ggtitle("D. Effect of Initial Size on Breakage Risk") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    plot.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    plot.margin = unit(c(5.5, 5.5, 5.5, 5.5), "pt")
  )

# Combine all plots into a panel
combined_plot <- plot_grid(
  forest_plot, km_genotype, km_site, t0_tle_plot,
  ncol = 2,
  nrow = 2,
  align = 'none',  # No alignment to keep y-axis labels close to plots
  labels = NULL
)

# Save the combined plot in high resolution for publication

# Also save as PDF for publication

# Display the combined plot (FIGURE 2)


################################################################################
#
# SECTION 3: FIGURE 3 — SURVIVAL ANALYSIS
#
################################################################################

# Process Survival data
survival_data <- break_patterns %>%
  tidyr::pivot_longer(
    cols = dplyr::matches("T\\d+_Survival$"),
    names_to = c("Time"),
    names_pattern = "T(\\d+)_Survival",
    values_to = "Survival"
  ) %>%
  dplyr::mutate(
    Time = as.numeric(Time),
    StatusClean = case_when(
      Survival == "D" ~ "Dead",
      Survival == "A" ~ "Alive",
      Survival == "0" ~ "Dead",
      TRUE ~ "Censored"
    )
  ) %>%
  dplyr::select(Site, Tag, Genotype, Time, Survival, StatusClean, HadBreak, FinalBreaks, MostSevereBreak)

# Create a TLE dataset from break_patterns
tle_data <- break_patterns %>%
  tidyr::pivot_longer(
    cols = dplyr::matches("T\\d+_TLE$"),
    names_to = c("Time"),
    names_pattern = "T(\\d+)_TLE",
    values_to = "TLE"
  ) %>%
  dplyr::mutate(Time = as.numeric(Time)) %>%
  dplyr::select(Site, Tag, Genotype, Time, TLE)

# Merge all time series data
time_series_data <- break_data %>%
  dplyr::left_join(
    survival_data %>% dplyr::select(Site, Tag, Genotype, Time, StatusClean),
    by = c("Site", "Tag", "Genotype", "Time")
  ) %>%
  dplyr::left_join(
    tle_data,
    by = c("Site", "Tag", "Genotype", "Time")
  )

################################################################################
# Section 3: Survival Analysis (Time to Death)
################################################################################

# Create survival dataset from the time_series_data
survival_dataset <- time_series_data %>%
  # Group by coral
  dplyr::group_by(Site, Tag, Genotype) %>%
  # Summarize to get time to event and event status
  dplyr::summarise(
    # Get T0_TLE specifically
    T0_TLE = first(TLE[Time == 0]),
    
    # Determine maximum observed time point
    LastObsTime = max(Time, na.rm = TRUE),
    
    # Determine if coral died (1) or was censored (0)
    Event = ifelse(any(StatusClean == "Dead"), 1, 0),
    
    # Get the time of death or censoring
    TimeToEvent = ifelse(Event == 1,
                         # If died, get the first time when status was "Dead"
                         min(Time[StatusClean == "Dead"], na.rm = TRUE),
                         # If censored, use the last observation time
                         LastObsTime),
    
    # Bring along key variables
    HadBreak = first(HadBreak),
    FinalBreaks = first(FinalBreaks),
    MostSevereBreak = first(MostSevereBreak),
    SeverityCategory = first(SeverityCategory),
    BreakType = first(BreakType),
    .groups = "drop"
  ) %>%
  # Remove any records with missing TimeToEvent
  dplyr::filter(!is.na(TimeToEvent))

# Create a simplified break category combining similar break types
survival_dataset <- survival_dataset %>%
  dplyr::mutate(
    SimplifiedBreakType = case_when(
      is.na(MostSevereBreak) ~ NA_character_,
      HadBreak == 0 ~ "No_Break",
      grepl("^1C|^1P", MostSevereBreak) ~ "Primary_Branch",
      grepl("^2|^3|^4", MostSevereBreak) ~ "Secondary_Or_Other",
      TRUE ~ NA_character_
    ),
    SimplifiedBreakType = factor(SimplifiedBreakType, 
                                 levels = c("No_Break", "Primary_Branch", "Secondary_Or_Other"))
  )

# Set baseline levels
survival_dataset$Site <- relevel(factor(survival_dataset$Site), ref = "Marker 32")
survival_dataset$Genotype <- relevel(factor(survival_dataset$Genotype), ref = "50")

# Model 3: Simplified Break Type (THE MODEL USED IN THE MANUSCRIPT)
survival_dataset_with_breaktype <- survival_dataset %>%
  dplyr::filter(!is.na(SimplifiedBreakType))

model3 <- coxph(Surv(TimeToEvent, Event) ~ Site+Genotype+SimplifiedBreakType, 
                data = survival_dataset_with_breaktype)
summary_model3 <- summary(model3)

################################################################################
# Section 4: Create Figure 3 - Coral Survival Panel
################################################################################

# STEP 1: Define color palettes matching the breakage plot
# Genotype colors: dark green to light green gradient
genotype_colors <- colorRampPalette(c("#1b4332", "#2d6a4f", "#40916c", "#52b788", "#74c69d", "#95d5b2", "#b7e4c7", "#d8f3dc", "#f1faee"))(9)
names(genotype_colors) <- c("41", "13", "62", "44", "50", "1", "31", "3", "7") # Order by HR if known

# Site colors: dark blue to light blue gradient  
site_colors <- colorRampPalette(c("#03045e", "#023e8a", "#0077b6", "#0096c7", "#00b4d8", "#48cae4", "#90e0ef", "#ade8f4", "#caf0f8"))(8)
names(site_colors) <- c("Bahia Honda", "Looe Key", "Maryland Shoals", "EDR", "Big Pine", "Dave's Ledge", "W. Sambo", "Marker 32")

# Break type colors: dark purple to light purple gradient (with underscores to match data)
break_type_colors <- c(
  "Primary_Branch" = "#3c096c",      # Dark purple
  "Secondary_Or_Other" = "#9d4edd"   # Light purple
)

# STEP 2: Create the forest plot with coordinated colors
# Extract coefficients from model3
model3_coefs <- data.frame(
  Variable = names(coef(model3)),
  HR = exp(coef(model3)),
  Lower_CI = exp(confint(model3))[,1],
  Upper_CI = exp(confint(model3))[,2],
  P_value = summary_model3$coefficients[,5]
)

# Add color coding and clean labels
model3_coefs <- model3_coefs %>%
  mutate(
    Category = case_when(
      grepl("^Site", Variable) ~ "Site",
      grepl("^Genotype", Variable) ~ "Genotype",
      grepl("^SimplifiedBreakType", Variable) ~ "Break Type",
      TRUE ~ "Other"
    ),
    Label = gsub("^Site|^Genotype|^SimplifiedBreakType", "", Variable),
    Label = gsub("_", " ", Label),  # Remove underscores for display
    # Assign colors based on category and label
    PlotColor = case_when(
      Category == "Genotype" ~ genotype_colors[Label],
      Category == "Site" ~ site_colors[Label],
      Category == "Break Type" ~ break_type_colors[Label],
      TRUE ~ "gray50"
    ),
    # Add significance stars
    Stars = case_when(
      P_value < 0.001 ~ "***",
      P_value < 0.01 ~ "**",
      P_value < 0.05 ~ "*",
      P_value < 0.1 ~ ".",
      TRUE ~ ""
    )
  ) %>%
  arrange(Category, desc(HR))

# Create forest plot with custom colors
forest_plot <- ggplot(model3_coefs, aes(x = HR, y = reorder(Label, HR))) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
  geom_point(aes(color = PlotColor), size = 3) +
  geom_errorbarh(aes(xmin = Lower_CI, xmax = Upper_CI, color = PlotColor), height = 0.2) +
  geom_text(aes(label = Stars, x = Upper_CI * 1.05), hjust = 0, size = 4) +
  scale_color_identity() +
  scale_x_log10(breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10)) +
  labs(
    title = "A. Hazard Ratios for Coral Survival",
    x = "Hazard Ratio (log scale)",
    y = "",
    caption = "* p<0.05, ** p<0.01, *** p<0.001"
  ) +
  facet_grid(Category ~ ., scales = "free_y", space = "free") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    plot.title = element_text(size = 13, face = "bold"),
    axis.text.y = element_text(size = 11),
    axis.text.x = element_text(size = 11),
    axis.title = element_text(size = 12),
    strip.text.y = element_blank(),
    plot.caption = element_text(size = 9),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  )

# STEP 3: Create Kaplan-Meier curves with matching colors

# B. By Genotype - Direct ggplot2 approach
# Add reference genotype color
all_genotype_colors <- c("36" = "#0a3a20", genotype_colors) # Darkest green for reference
genotype_palette_ordered <- all_genotype_colors[levels(survival_dataset$Genotype)]

km_genotype <- survfit(Surv(TimeToEvent, Event) ~ Genotype, data = survival_dataset)

# Convert survfit object to data frame
km_genotype_df <- tidy(km_genotype)

# Clean the strata names to match the factor levels
km_genotype_df$genotype <- gsub("Genotype=", "", km_genotype_df$strata)
km_genotype_df$genotype <- factor(km_genotype_df$genotype, levels = levels(survival_dataset$Genotype))

# Add initial points (time = 0, estimate = 1) for each genotype
initial_points_genotype <- data.frame(
  time = 0,
  estimate = 1,
  n.risk = NA,
  n.event = 0,
  n.censor = 0,
  std.error = 0,
  conf.high = 1,
  conf.low = 1,
  strata = unique(km_genotype_df$strata),
  genotype = unique(km_genotype_df$genotype)
)

# Combine initial points with the rest of the data
km_genotype_df <- rbind(initial_points_genotype, km_genotype_df)
km_genotype_df <- km_genotype_df[order(km_genotype_df$genotype, km_genotype_df$time), ]

# Create line types vector with contrasting patterns for similar colors
genotype_linetypes <- c(
  "36" = "solid",      # Darkest green - solid
  "41" = "longdash",   # Dark green - long dashes
  "13" = "dotted",     # Dark green - dots
  "62" = "twodash",    # Medium green - two dashes
  "44" = "dashed",     # Medium green - regular dashes
  "50" = "dotdash",    # Medium-light green - dot-dash
  "1" = "solid",       # Light green - back to solid
  "31" = "longdash",   # Light green - long dashes
  "3" = "dotted",      # Lightest green - dots
  "7" = "twodash"      # Lightest green - two dashes
)

# Make sure we only use the line types for genotypes that exist in the data
genotype_linetypes <- genotype_linetypes[levels(survival_dataset$Genotype)]

# Create the plot directly
plot_km_genotype <- ggplot(km_genotype_df, aes(x = time, y = estimate, 
                                               color = genotype, 
                                               linetype = genotype)) +
  geom_step(linewidth = 1.2) +
  scale_color_manual(values = genotype_palette_ordered, name = "Genotype") +
  scale_linetype_manual(values = genotype_linetypes, name = "Genotype") +
  labs(title = "B. Survival by Genotype",
       x = "Time (months)",
       y = "Survival Probability") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    legend.position = "bottom",
    legend.key.size = unit(0.8, "cm"),
    legend.key.width = unit(1.5, "cm"),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12)
  ) +
  guides(
    color = guide_legend(nrow = 2, byrow = TRUE),
    linetype = guide_legend(nrow = 2, byrow = TRUE)
  ) +
  ylim(0, 1) +
  xlim(0, max(km_genotype_df$time))

# C. By Site - Direct ggplot2 approach
# Add reference site color
all_site_colors <- c("E. Sambo" = "#001233", site_colors) # Darkest blue for reference
site_palette_ordered <- all_site_colors[levels(survival_dataset$Site)]

km_site <- survfit(Surv(TimeToEvent, Event) ~ Site, data = survival_dataset)

# Convert survfit object to data frame
km_site_df <- tidy(km_site)

# Clean the strata names to match the factor levels
km_site_df$site <- gsub("Site=", "", km_site_df$strata)
km_site_df$site <- factor(km_site_df$site, levels = levels(survival_dataset$Site))

# Add initial points (time = 0, estimate = 1) for each site
initial_points_site <- data.frame(
  time = 0,
  estimate = 1,
  n.risk = NA,
  n.event = 0,
  n.censor = 0,
  std.error = 0,
  conf.high = 1,
  conf.low = 1,
  strata = unique(km_site_df$strata),
  site = unique(km_site_df$site)
)

# Combine initial points with the rest of the data
km_site_df <- rbind(initial_points_site, km_site_df)
km_site_df <- km_site_df[order(km_site_df$site, km_site_df$time), ]

# Create line types vector
site_linetypes <- c("solid", "dashed", "dotted", "dotdash", "longdash", 
                    "twodash", "solid", "dashed", "dotted")
names(site_linetypes) <- levels(survival_dataset$Site)

# Create the plot directly
plot_km_site <- ggplot(km_site_df, aes(x = time, y = estimate, 
                                       color = site, 
                                       linetype = site)) +
  geom_step(linewidth = 1.2) +
  scale_color_manual(values = site_palette_ordered, name = "Site") +
  scale_linetype_manual(values = site_linetypes, name = "Site") +
  labs(title = "C. Survival by Site",
       x = "Time (months)",
       y = "Survival Probability") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    legend.position = "bottom",
    legend.key.size = unit(0.8, "cm"),
    legend.key.width = unit(1.5, "cm"),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12)
  ) +
  guides(
    color = guide_legend(nrow = 3, byrow = TRUE),
    linetype = guide_legend(nrow = 3, byrow = TRUE)
  ) +
  ylim(0, 1) +
  xlim(0, max(km_site_df$time))

# D. By Break Type with purple gradient
km_simplified <- survfit(Surv(TimeToEvent, Event) ~ SimplifiedBreakType, data = survival_dataset_with_breaktype)
plot_km_simplified <- ggsurvplot(
  km_simplified, 
  data = survival_dataset_with_breaktype, 
  risk.table = FALSE, 
  pval = FALSE,
  conf.int = FALSE,
  title = "D. Survival by Break Type",
  xlab = "Time (months)", 
  ylab = "Survival Probability",
  palette = c("#240046", "#3c096c", "#9d4edd"),  # Use unnamed vector in factor level order
  legend.labs = c("No Break", "Primary Branch", "Secondary/Other"),  # Clean labels for display
  ggtheme = theme_minimal(base_size = 11),
  legend = "bottom",
  legend.title = "Break Type"
)$plot + 
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    legend.position = "bottom",
    legend.key.size = unit(0.7, "cm"),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12)
  )

# STEP 4: Combine all plots
combined_plot <- plot_grid(
  forest_plot, 
  plot_km_genotype, 
  plot_km_site, 
  plot_km_simplified,
  ncol = 2,
  nrow = 2,
  align = 'hv',
  labels = NULL
)

# Save the combined plot

# Also save as PDF for publication

# Display the combined plot (FIGURE 3)


################################################################################

################################################################################
#
# SECTION 4: FIGURE 4 — TIME TO REPRODUCTIVE SIZE
#
################################################################################

# Section 2: Prepare Sexual Maturity Data
################################################################################

# Select corals of interest including sexual maturity data columns
maturity_corals <- Data %>%
  dplyr::select(
    Site, Tag, T0_TLE, Genotype,
    # Include plasticity measures
    T3_Plas_TLE, T3_Plas_SA, T3_Plas_V, T3_Plas_SAtoV,
    T6_Plas_TLE, T6_Plas_SA, T6_Plas_V, T6_Plas_SAtoV,
    T9_Plas_TLE, T9_Plas_SA, T9_Plas_V, T9_Plas_SAtoV,
    T12_Plas_TLE, T12_Plas_SA, T12_Plas_V, T12_Plas_SAtoV,
    # Sexual maturity columns
    dplyr::matches("T\\d+_Reproductive$"),
    # Survival columns to filter valid corals
    dplyr::matches("T\\d+_Survival$"),
    # Break information
    dplyr::matches("T\\d+_Break$"),
    dplyr::matches("T\\d+_BreakType$")
  ) %>%
  # Include only corals that either reached sexual maturity or had T42 data
  dplyr::filter(
    if_any(matches("T\\d+_Reproductive$"), ~ . == 1) |  # Ever reached sexual maturity
      !is.na(T42_Survival) & T42_Survival != ""        # Or has T42 data
  ) %>%
  # Factor Site from East to West
  mutate(Site = factor(Site, levels=c("E. Sambo","Marker 32","W. Sambo","Big Pine",
                                      "Dave's Ledge","Looe Key","EDR","Maryland Shoals","Bahia Honda"))) %>%
  # Factor Genotype in the desired order
  mutate(Genotype = factor(Genotype, levels=c("36","1","50","3","44","7","31","13","62","41"))) %>%
  # Arrange by Genotype, Site, and Tag for better organization
  arrange(Genotype, Site, Tag)

# Calculate average plasticity measures
maturity_corals <- maturity_corals %>%
  mutate(
    Avg_Plas_TLE = rowMeans(cbind(T6_Plas_TLE, T9_Plas_TLE, T12_Plas_TLE), na.rm = TRUE),
    Avg_Plas_SA = rowMeans(cbind(T6_Plas_SA, T9_Plas_SA, T12_Plas_SA), na.rm = TRUE),
    Avg_Plas_V = rowMeans(cbind(T6_Plas_V, T9_Plas_V, T12_Plas_V), na.rm = TRUE),
    Avg_Plas_SAtoV = rowMeans(cbind(T6_Plas_SAtoV, T9_Plas_SAtoV, T12_Plas_SAtoV), na.rm = TRUE)
  )

################################################################################
# Section 3: Create Break Patterns Dataset for Sexual Maturity Analysis
################################################################################

# Create dataset for break patterns
break_patterns <- Data %>%
  # Convert Genotype to character before joining to avoid type mismatch
  dplyr::mutate(Genotype = as.character(Genotype)) %>%
  dplyr::semi_join(maturity_corals, by = c("Site", "Tag")) %>%
  dplyr::select(
    Site, Tag, Genotype, T0_TLE,
    dplyr::matches("T\\d+_Break$"),
    dplyr::matches("T\\d+_BreakType$"),
    dplyr::matches("T\\d+_Survival$"),
    dplyr::matches("T\\d+_Reproductive$")
  ) %>%
  # Apply factor levels
  dplyr::mutate(
    Site = factor(Site, levels=c("E. Sambo","Marker 32","W. Sambo","Big Pine",
                                 "Dave's Ledge","Looe Key","EDR","Maryland Shoals","Bahia Honda")),
    Genotype = factor(Genotype, levels=c("36","1","50","3","44","7","31","13","62","41"))
  ) %>%
  dplyr::arrange(Genotype, Site, Tag)

# Create summary variables for break patterns
break_patterns <- break_patterns %>%
  rowwise() %>%
  dplyr::mutate(
    # Check if coral ever had a break
    HadBreak = ifelse(any(c_across(dplyr::matches("T\\d+_Break$")) == 1, na.rm = TRUE), 1, 0),
    
    # Count total number of breaks
    FinalBreaks = sum(c_across(dplyr::matches("T\\d+_Break$")) == 1, na.rm = TRUE),
    
    # Extract all break types
    AllBreakTypes = paste(na.omit(c_across(dplyr::matches("T\\d+_BreakType$"))), collapse = ","),
    
    # Determine most severe break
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
      TRUE ~ NA_character_
    ),
    
    # Simplified severity for broader analysis
    SeverityCategory = case_when(
      grepl("1C|1P", MostSevereBreak) ~ "Primary",
      grepl("2C|2P", MostSevereBreak) ~ "Secondary", 
      grepl("3", MostSevereBreak) ~ "Tertiary",
      grepl("4", MostSevereBreak) ~ "Quaternary",
      MostSevereBreak == "None" ~ "None",
      TRUE ~ NA_character_
    ),
    
    # Simplified type for broader analysis
    BreakType = case_when(
      grepl("Catastrophic", MostSevereBreak) ~ "Catastrophic",
      grepl("Partial", MostSevereBreak) ~ "Partial",
      grepl("Unspecified", MostSevereBreak) ~ "Unspecified",
      MostSevereBreak == "None" ~ "None",
      TRUE ~ NA_character_
    )
  ) %>%
  ungroup()

################################################################################
# Section 4: Create Time-to-Sexual-Maturity Dataset
################################################################################

# Create a long format dataset for sexual maturity status
maturity_long <- break_patterns %>%
  tidyr::pivot_longer(
    cols = dplyr::matches("T\\d+_Reproductive$"),
    names_to = "TimePoint",
    values_to = "SexuallyMature"
  ) %>%
  dplyr::mutate(
    Time = as.numeric(gsub("T(\\d+)_Reproductive", "\\1", TimePoint))
  )

# Create a long format dataset for survival status
surv_long <- break_patterns %>%
  tidyr::pivot_longer(
    cols = dplyr::matches("T\\d+_Survival$"),
    names_to = "SurvTimePoint",
    values_to = "Survival"
  ) %>%
  dplyr::mutate(
    Time = as.numeric(gsub("T(\\d+)_Survival", "\\1", SurvTimePoint))
  ) %>%
  dplyr::select(Site, Tag, T0_TLE, Genotype, Time, Survival)

# Join the sexual maturity and survival datasets
maturity_surv_long <- maturity_long %>%
  dplyr::left_join(
    surv_long,
    by = c("Site", "Tag","T0_TLE", "Genotype", "Time")
  )

# For each coral, find the first time point where it became sexually mature
maturity_summary <- maturity_surv_long %>%
  dplyr::filter(!is.na(SexuallyMature)) %>%
  dplyr::group_by(Site, Tag, Genotype) %>%
  dplyr::summarize(
    FirstMaturityTime = ifelse(any(SexuallyMature == 1), min(Time[SexuallyMature == 1]), NA),
    LastObsTime = max(Time),
    EverMature = ifelse(any(SexuallyMature == 1), 1, 0),
    DeathTime = ifelse(any(Survival == "D"), min(Time[Survival == "D"]), NA),
    CensoredByDeath = ifelse(!is.na(DeathTime) & (is.na(FirstMaturityTime) | DeathTime < FirstMaturityTime), 1, 0),
    .groups = "drop"
  )

# Calculate TimeToEvent and Event for Cox model
maturity_summary <- maturity_summary %>%
  dplyr::mutate(
    TimeToEvent = ifelse(!is.na(FirstMaturityTime), FirstMaturityTime, 
                         ifelse(!is.na(DeathTime), DeathTime, LastObsTime)),
    Event = EverMature,
    DeathCensored = CensoredByDeath
  )

################################################################################
# Section 5: Combine with Covariate Data
################################################################################

# Join with covariate data (plasticity and break information)
maturity_analysis <- maturity_summary %>%
  dplyr::left_join(
    maturity_corals %>% 
      dplyr::select(Site, Tag, T0_TLE, Genotype, Avg_Plas_TLE, Avg_Plas_SA, Avg_Plas_V, Avg_Plas_SAtoV),
    by = c("Site", "Tag", "Genotype")
  ) %>%
  dplyr::left_join(
    break_patterns %>% 
      dplyr::select(Site, Tag, Genotype, HadBreak, FinalBreaks, MostSevereBreak, SeverityCategory, BreakType),
    by = c("Site", "Tag", "Genotype")
  ) %>%
  # Add HadPrimaryBreak variable
  mutate(
    HadPrimaryBreak = MostSevereBreak %in% c("1C_Primary_Catastrophic", "1P_Primary_Partial")
  )

# Remove any rows with NA in critical columns
maturity_analysis <- maturity_analysis %>%
  dplyr::filter(!is.na(TimeToEvent) & !is.na(Event))

################################################################################
# Section 6: Fit Cox Model and Create Figure 4
################################################################################

# Clean and prep data
maturity_analysis_clean <- maturity_analysis %>%
  mutate(
    Site = factor(Site),
    Genotype = factor(Genotype),
    HadPrimaryBreak = factor(HadPrimaryBreak, levels = c("FALSE", "TRUE")),
    T0_TLE_Quartile = ntile(T0_TLE, 4) %>%
      factor(labels = c("Smallest", "Small-Med", "Med-Large", "Largest"))
  )

# Fit Cox model
cox_full_model <- coxph(
  Surv(TimeToEvent, Event) ~ Site * T0_TLE * HadPrimaryBreak * Avg_Plas_SAtoV -
    Site:T0_TLE:HadPrimaryBreak:Avg_Plas_SAtoV -
    Site:HadPrimaryBreak:Avg_Plas_SAtoV -
    Site:T0_TLE:HadPrimaryBreak -
    Site:T0_TLE:Avg_Plas_SAtoV -
    T0_TLE:HadPrimaryBreak -
    T0_TLE:HadPrimaryBreak:Avg_Plas_SAtoV -
    HadPrimaryBreak:Avg_Plas_SAtoV -
    Site:HadPrimaryBreak -
    Site:Avg_Plas_SAtoV,
  data = maturity_analysis_clean
)

# A. Forest plot with correct ordering
tidy_model <- broom::tidy(cox_full_model, exponentiate = TRUE, conf.int = TRUE) %>%
  filter(!is.na(estimate)) %>%
  arrange(desc(estimate))

# Create a label lookup based on the actual order
label_lookup <- tidy_model %>%
  mutate(
    term_label = case_when(
      # Main effects
      term == "SiteMarker 32" ~ "Site: Marker 32",
      term == "SiteW. Sambo" ~ "Site: W. Sambo",
      term == "SiteBig Pine" ~ "Site: Big Pine",
      term == "SiteDave's Ledge" ~ "Site: Dave's Ledge",
      term == "SiteLooe Key" ~ "Site: Looe Key",
      term == "SiteEDR" ~ "Site: EDR",
      term == "SiteMaryland Shoals" ~ "Site: Maryland Shoals",
      term == "SiteBahia Honda" ~ "Site: Bahia Honda",
      term == "T0_TLE" ~ "Initial Size",
      term == "HadPrimaryBreakTRUE" ~ "Had Primary Break",
      term == "Avg_Plas_SAtoV" ~ "Plasticity (SA:V)",
      
      # Two-way interactions
      term == "SiteMarker 32:T0_TLE" ~ "Site: Marker 32 × Initial Size",
      term == "SiteW. Sambo:T0_TLE" ~ "Site: W. Sambo × Initial Size",
      term == "SiteBig Pine:T0_TLE" ~ "Site: Big Pine × Initial Size",
      term == "SiteDave's Ledge:T0_TLE" ~ "Site: Dave's Ledge × Initial Size",
      term == "SiteLooe Key:T0_TLE" ~ "Site: Looe Key × Initial Size",
      term == "SiteEDR:T0_TLE" ~ "Site: EDR × Initial Size",
      term == "SiteMaryland Shoals:T0_TLE" ~ "Site: Maryland Shoals × Initial Size",
      term == "SiteBahia Honda:T0_TLE" ~ "Site: Bahia Honda × Initial Size",
      term == "T0_TLE:Avg_Plas_SAtoV" ~ "Initial Size × Plasticity",
      
      TRUE ~ term
    )
  ) %>%
  select(term, term_label)

# Prepare the data for plotting
plot_data <- tidy_model %>%
  left_join(label_lookup, by = "term") %>%
  mutate(
    plot_order = row_number(),
    term_ordered = fct_reorder(term_label, -plot_order),
    sig = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01 ~ "**",
      p.value < 0.05 ~ "*",
      p.value < 0.1 ~ ".",
      TRUE ~ ""
    ),
    # Color based on variable type
    color_sig = case_when(
      grepl(":", term) ~ "#666666",                                    # Grey for all interactions
      grepl("^Site", term) & !grepl(":", term) ~ "#0077b6",          # Blue for site main effects
      term == "T0_TLE" ~ "#ff6600",                                   # Orange for size main effect
      term == "HadPrimaryBreakTRUE" ~ "#4d004d",                      # Dark purple for break main effect
      term == "Avg_Plas_SAtoV" ~ "#8B4513",                          # Brown for plasticity main effect
      TRUE ~ "gray50"
    ),
    # Make non-significant effects lighter
    color_sig = if_else(p.value >= 0.05, 
                        adjustcolor(color_sig, alpha.f = 0.5),
                        color_sig)
  )

forest_plot <- ggplot(plot_data, aes(x = estimate, y = term_ordered)) +
  geom_point(aes(color = color_sig), shape = 15, size = 2.5) +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high, color = color_sig), height = 0.2, size = 0.5) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray40") +
  geom_text(aes(label = sig, x = conf.high * 1.05), hjust = 0, size = 3) +
  scale_x_log10() +
  scale_color_identity() +
  labs(
    x = "Hazard Ratio (log scale)",
    y = NULL,
    title = "A. Hazard Ratios for Reproductive Timing"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    plot.title = element_text(hjust = 0.5, size = 13, face = "bold"),
    axis.text.y = element_text(size = 11),
    axis.text.x = element_text(size = 11),
    axis.title = element_text(size = 12),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = unit(c(5, 5, 5, 5), "pt")
  )

# Survival object
surv_obj <- Surv(maturity_analysis_clean$TimeToEvent, maturity_analysis_clean$Event)

# B. Survival by Site with blue gradient and line types
site_levels <- levels(maturity_analysis_clean$Site)
n_sites <- length(site_levels)
site_colors_ordered <- colorRampPalette(c("#001233", "#023e8a", "#0077b6", "#0096c7", "#00b4d8", "#48cae4", "#90e0ef", "#ade8f4", "#caf0f8"))(n_sites)

# Create survfit object for sites
km_site <- survfit(surv_obj ~ Site, data = maturity_analysis_clean)

# Convert to data frame using tidy
km_site_df <- tidy(km_site)

# Clean the strata names to match the factor levels
km_site_df$site <- gsub("Site=", "", km_site_df$strata)
km_site_df$site <- factor(km_site_df$site, levels = site_levels)

# Add initial points (time = 0, estimate = 1) for each site
initial_points_site <- data.frame(
  time = 0,
  estimate = 1,
  n.risk = NA,
  n.event = 0,
  n.censor = 0,
  std.error = 0,
  conf.high = 1,
  conf.low = 1,
  strata = unique(km_site_df$strata),
  site = unique(km_site_df$site)
)

# Combine initial points with the rest of the data
km_site_df <- rbind(initial_points_site, km_site_df)
km_site_df <- km_site_df[order(km_site_df$site, km_site_df$time), ]

# Create line types vector
site_linetypes <- c("solid", "dashed", "dotted", "dotdash", "longdash", 
                    "twodash", "solid", "dashed", "dotted")[1:n_sites]
names(site_linetypes) <- site_levels

# Create color mapping
names(site_colors_ordered) <- site_levels

# Create the plot directly using ggplot2
plot_site <- ggplot(km_site_df, aes(x = time, y = estimate, 
                                    color = site, 
                                    linetype = site)) +
  geom_step(linewidth = 1.2) +
  scale_color_manual(values = site_colors_ordered, name = "Site") +
  scale_linetype_manual(values = site_linetypes, name = "Site") +
  labs(
    title = "B. Time to Reproductive Size by Site",
    x = "Time (months)",
    y = "Proportion Immature"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    legend.position = "bottom",
    legend.key.size = unit(0.8, "cm"),
    legend.key.width = unit(1.5, "cm"),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    plot.margin = unit(c(10, 5, 5, 5), "pt")
  ) +
  guides(
    color = guide_legend(nrow = 3, byrow = TRUE),
    linetype = guide_legend(nrow = 3, byrow = TRUE)
  ) +
  ylim(0, 1) +
  xlim(0, max(km_site_df$time))

# C. Survival by Initial Size with orange gradient
plot_tle <- ggsurvplot(
  survfit(surv_obj ~ T0_TLE_Quartile, data = maturity_analysis_clean),
  data = maturity_analysis_clean,
  ggtheme = theme_minimal(base_size = 11),
  legend.title = "Initial Size (TLE)",
  palette = c("#ffcc99", "#ff9966", "#ff6600", "#cc5200"),
  legend.labs = c("Smallest", "Small-Med", "Med-Large", "Largest"),
  legend = "bottom",
  xlab = "Time (months)",
  ylab = "Proportion Immature"
)$plot +
  ggtitle("C. Time to Reproductive Size by Initial Colony Size") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    legend.position = "bottom",
    legend.key.size = unit(0.7, "cm"),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    plot.margin = unit(c(5, 5, 5, 5), "pt")
  )

# D. Survival by HadPrimaryBreak with purple gradient
plot_break <- ggsurvplot(
  survfit(surv_obj ~ HadPrimaryBreak, data = maturity_analysis_clean),
  data = maturity_analysis_clean,
  ggtheme = theme_minimal(base_size = 11),
  legend.title = "Break Status",
  palette = c("#e0ccff", "#4d004d"),
  legend.labs = c("No Primary Break", "Had Primary Break"),
  legend = "bottom",
  xlab = "Time (months)",
  ylab = "Proportion Immature"
)$plot + 
  ggtitle("D. Time to Reproductive Size by Break Status") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    legend.position = "bottom",
    legend.key.size = unit(0.7, "cm"),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    plot.margin = unit(c(5, 5, 5, 5), "pt")
  )

# E. Continuous plasticity effect plot
# Extract the coefficient for plasticity
plasticity_coef <- coef(cox_full_model)["Avg_Plas_SAtoV"]
plasticity_se <- sqrt(vcov(cox_full_model)["Avg_Plas_SAtoV", "Avg_Plas_SAtoV"])

# Create a range of plasticity values
plasticity_range <- seq(min(maturity_analysis_clean$Avg_Plas_SAtoV, na.rm = TRUE),
                        max(maturity_analysis_clean$Avg_Plas_SAtoV, na.rm = TRUE),
                        length.out = 100)

# Get the mean plasticity as reference point
mean_plasticity <- mean(maturity_analysis_clean$Avg_Plas_SAtoV, na.rm = TRUE)

# Calculate hazard ratios relative to mean plasticity
hr_data <- data.frame(
  Plasticity = plasticity_range,
  HR = exp(plasticity_coef * (plasticity_range - mean_plasticity)),
  Lower = exp((plasticity_coef - 1.96 * plasticity_se) * (plasticity_range - mean_plasticity)),
  Upper = exp((plasticity_coef + 1.96 * plasticity_se) * (plasticity_range - mean_plasticity))
)

plot_plasticity <- ggplot() +
  # Add the confidence ribbon from the Cox model
  geom_ribbon(data = hr_data,
              aes(x = Plasticity, ymin = Lower, ymax = Upper), 
              alpha = 0.3, fill = "#8B4513") +
  # Add the main hazard ratio line
  geom_line(data = hr_data,
            aes(x = Plasticity, y = HR),
            color = "#8B4513", linewidth = 1.5) +
  # Reference lines
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
  geom_vline(xintercept = mean_plasticity, linetype = "dotted", color = "gray60", alpha = 0.5) +
  # Scales and labels
  scale_y_log10(breaks = c(0.1, 0.5, 1, 2, 5, 10, 20)) +
  labs(
    x = "SA:V Plasticity",
    y = "Hazard Ratio (maturation rate)",
    title = "E. Effect of SA:V Plasticity on Maturation"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    plot.title = element_text(hjust = 0.5, size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    plot.margin = unit(c(5, 5, 5, 5), "pt")
  )

# Create layout using nested approach for better control
# Left column
left_column <- plot_grid(
  forest_plot,
  plot_tle,
  plot_plasticity,
  ncol = 1,
  labels = NULL,
  rel_heights = c(1.2, 1, 1)
)

# Right column
right_column <- plot_grid(
  plot_site,
  plot_break,
  NULL,
  ncol = 1,
  labels = NULL,
  rel_heights = c(1.2, 1, 1)
)

# Combine columns without forcing alignment
combined_plot_2x3 <- plot_grid(
  left_column,
  right_column,
  ncol = 2,
  rel_widths = c(1, 1),
  align = "v",
  axis = "tb"
)

# Save with higher resolution for publication

# Also save as PDF for publication

# Display the combined plot (FIGURE 4)


################################################################################
#
# SECTION 5: FIGURE 5 — EXPECTED REPRODUCTIVE OUTPUT MODEL
#
# Volume-proportional fecundity (no threshold) with Boisvert-converted
# reproductive threshold shown for context.
#
# Koch et al. (2022) fecundity: TCF = volume * polyps/cm^2 * oocytes/polyp
# Boisvert et al. (2024) Eq. 2: TLE = 10^((log10(EV) - 0.201) / 1.586)
#
# E[R] = sum S(y) * V(y) * rho * f
#
################################################################################

# 1. Classify colonies by primary break status
# ============================================================
breaktype_cols <- grep("T\\d+_BreakType$", names(Data), value = TRUE)
Data$HadPrimaryBreak <- apply(Data[, breaktype_cols], 1, function(row) {
  any(grepl("1C|1P", as.character(row)), na.rm = TRUE)
})

survival_cols <- grep("T\\d+_Survival$", names(Data), value = TRUE)
Data$OfInterest <- apply(Data[, survival_cols], 1, function(row) {
  any(row == "D", na.rm = TRUE) | (!is.na(row["T42_Survival"]) & row["T42_Survival"] != "")
})
coi <- Data %>% filter(OfInterest)

cat("Corals of interest:", nrow(coi), "\n")
cat("  Had primary break:", sum(coi$HadPrimaryBreak), "\n")
cat("  No primary break:", sum(!coi$HadPrimaryBreak), "\n")

# ============================================================
# 2. Von Bertalanffy growth curves
# ============================================================
tle_cols <- c("T0_TLE", "T3_TLE", "T6_TLE", "T9_TLE", "T12_TLE")

tle_long <- coi %>%
  dplyr::select(Site, Tag, Genotype, HadPrimaryBreak, all_of(tle_cols)) %>%
  tidyr::pivot_longer(cols = all_of(tle_cols), names_to = "TimeCol", values_to = "TLE") %>%
  mutate(Time = as.numeric(gsub("T(\\d+)_TLE", "\\1", TimeCol)),
         TLE = as.numeric(TLE)) %>%
  filter(!is.na(TLE) & TLE > 0)

mean_traj <- tle_long %>%
  group_by(HadPrimaryBreak, Time) %>%
  summarise(mean_TLE = mean(TLE), sd_TLE = sd(TLE), n = n(),
            se_TLE = sd(TLE) / sqrt(n()), .groups = "drop")

# VB fits (L_inf bounded at 200/150 per Carly's input)
vb_nb <- nls(TLE ~ L_inf - (L_inf - L0) * exp(-k * Time),
              data = tle_long %>% filter(!HadPrimaryBreak),
              start = list(L_inf = 100, k = 0.03, L0 = 8),
              lower = c(50, 0.001, 1), upper = c(200, 0.5, 20),
              algorithm = "port")

vb_b <- nls(TLE ~ L_inf - (L_inf - L0) * exp(-k * Time),
             data = tle_long %>% filter(HadPrimaryBreak),
             start = list(L_inf = 80, k = 0.02, L0 = 7),
             lower = c(30, 0.001, 1), upper = c(150, 0.5, 20),
             algorithm = "port")

cat("\nVon Bertalanffy fits:\n")
cat("  No-break: L_inf =", round(coef(vb_nb)["L_inf"], 1),
    ", k =", round(coef(vb_nb)["k"], 4),
    ", L0 =", round(coef(vb_nb)["L0"], 1), "\n")
cat("  Break:    L_inf =", round(coef(vb_b)["L_inf"], 1),
    ", k =", round(coef(vb_b)["k"], 4),
    ", L0 =", round(coef(vb_b)["L0"], 1), "\n")

spawn_months <- c(12, 24, 36)
projected <- data.frame(
  spawn_year = 1:3,
  spawn_month = spawn_months,
  tle_nobreak = predict(vb_nb, newdata = data.frame(Time = spawn_months)),
  tle_break = predict(vb_b, newdata = data.frame(Time = spawn_months))
)

# ============================================================
# 3. Kaplan-Meier survival
# ============================================================
all_tp <- c(0, 3, 6, 9, 12, 15, 18, 24, 30, 42)
surv_cols_all <- paste0("T", all_tp, "_Survival")

coi$DeathTime <- apply(coi[, surv_cols_all[surv_cols_all %in% names(coi)]], 1, function(row) {
  dead_idx <- which(row == "D")
  if (length(dead_idx) > 0) return(all_tp[min(dead_idx)])
  return(NA)
})
coi$LastAlive <- apply(coi[, surv_cols_all[surv_cols_all %in% names(coi)]], 1, function(row) {
  alive_idx <- which(row == "A")
  if (length(alive_idx) > 0) return(all_tp[max(alive_idx)])
  return(0)
})
coi$SurvTime <- ifelse(!is.na(coi$DeathTime), coi$DeathTime, coi$LastAlive)
coi$SurvEvent <- ifelse(!is.na(coi$DeathTime), 1, 0)

surv_nobreak <- summary(survfit(Surv(SurvTime, SurvEvent) ~ 1,
                                data = coi %>% filter(!HadPrimaryBreak)),
                        times = spawn_months)$surv
surv_break <- summary(survfit(Surv(SurvTime, SurvEvent) ~ 1,
                              data = coi %>% filter(HadPrimaryBreak)),
                      times = spawn_months)$surv

projected$surv_nobreak <- surv_nobreak
projected$surv_break <- surv_break

# ============================================================
# 4. TLE to Volume conversion (empirical from photogrammetry)
# ============================================================
vol_data <- data.frame()
for (tp in c(0, 3, 6, 9, 12)) {
  tle_col <- paste0("T", tp, "_TLE")
  vol_col <- paste0("T", tp, "_V")
  if (all(c(tle_col, vol_col) %in% names(coi))) {
    tmp <- data.frame(TLE = as.numeric(coi[[tle_col]]),
                      V = as.numeric(coi[[vol_col]])) %>%
      filter(!is.na(TLE) & !is.na(V) & TLE > 0 & V > 0)
    vol_data <- rbind(vol_data, tmp)
  }
}
vol_fit <- lm(log(V) ~ log(TLE), data = vol_data)
tle_to_volume <- function(tle) exp(coef(vol_fit)[1]) * tle^coef(vol_fit)[2]

cat("\nTLE->Volume: V = exp(", round(coef(vol_fit)[1], 3),
    ") * TLE^", round(coef(vol_fit)[2], 3), "\n")

# ============================================================
# 5. Boisvert-converted reproductive threshold
# ============================================================
# Boisvert et al. (2024) Eq. 2 (from Kiel et al. 2012):
#   TLE = 10^((log10(EV) - 0.201) / 1.586)
# Koch et al. (2022) reproductive threshold: ~5,000-10,000 cm³ EV
ev_to_tle <- function(ev) 10^((log10(ev) - 0.201) / 1.586)
tle_to_ev <- function(tle) 10^(1.586 * log10(tle) + 0.201)

repro_tle_low  <- ev_to_tle(5000)   # ~161 cm TLE
repro_tle_high <- ev_to_tle(10000)  # ~249 cm TLE

cat("\nReproductive threshold (Boisvert/Koch):\n")
cat("  5,000 cm³ EV →", round(repro_tle_low, 1), "cm TLE\n")
cat("  10,000 cm³ EV →", round(repro_tle_high, 1), "cm TLE\n")

# % of threshold reached at T36
cat("\n% of reproductive threshold reached at T36:\n")
cat("  No-break:", round(projected$tle_nobreak[3] / repro_tle_low * 100), "%\n")
cat("  Break:", round(projected$tle_break[3] / repro_tle_low * 100), "%\n")

# ============================================================
# 6. Fecundity — volume-proportional, no threshold
# ============================================================
rho_polyps <- 16
f_oocytes  <- 7

expected_fecundity <- function(tle) {
  tle_to_volume(tle) * rho_polyps * f_oocytes
}

# ============================================================
# 7. Compute expected cumulative reproductive output
# ============================================================
projected <- projected %>%
  mutate(
    vol_nobreak = tle_to_volume(tle_nobreak),
    vol_break = tle_to_volume(tle_break),
    fec_nobreak = expected_fecundity(tle_nobreak),
    fec_break = expected_fecundity(tle_break),
    contrib_nobreak = surv_nobreak * fec_nobreak,
    contrib_break = surv_break * fec_break,
    cum_nobreak = cumsum(contrib_nobreak),
    cum_break = cumsum(contrib_break)
  )

total_nb <- sum(projected$contrib_nobreak)
total_b <- sum(projected$contrib_break)
reduction <- round((1 - total_b / total_nb) * 100, 1)

cat("\n========================================\n")
cat("EXPECTED REPRODUCTIVE OUTPUT SUMMARY\n")
cat("========================================\n")
print(projected)
cat("\nTotal expected reproductive output (3 spawn events):\n")
cat("  No primary break:", round(total_nb), "\n")
cat("  Had primary break:", round(total_b), "\n")
cat("  Reduction:", reduction, "%\n")

# ============================================================
# 8. Figure
# ============================================================
L_inf_nb <- coef(vb_nb)["L_inf"]
L_inf_b  <- coef(vb_b)["L_inf"]

t_smooth <- seq(0, 40, length.out = 200)
vb_smooth_nb <- predict(vb_nb, newdata = data.frame(Time = t_smooth))
vb_smooth_b  <- predict(vb_b, newdata = data.frame(Time = t_smooth))
vb_plot <- data.frame(
  Time = rep(t_smooth, 2),
  TLE = c(vb_smooth_nb, vb_smooth_b),
  Group = rep(c("No primary break", "Primary break"), each = length(t_smooth))
)

# Panel A: Growth trajectories with reproductive threshold band
p_size <- ggplot() +
  # Reproductive threshold band (Boisvert/Koch)
  annotate("rect", xmin = -1, xmax = 40,
           ymin = repro_tle_low, ymax = repro_tle_high,
           alpha = 0.08, fill = "darkgreen") +
  geom_hline(yintercept = repro_tle_low, linetype = "dashed",
             color = "darkgreen", alpha = 0.4) +
  # VB curves
  geom_line(data = vb_plot, aes(x = Time, y = TLE, color = Group),
            linewidth = 1, alpha = 0.6) +
  # Observed data
  geom_pointrange(data = mean_traj,
                  aes(x = Time, y = mean_TLE,
                      ymin = mean_TLE - se_TLE, ymax = mean_TLE + se_TLE,
                      color = ifelse(HadPrimaryBreak, "Primary break", "No primary break"),
                      shape = ifelse(HadPrimaryBreak, "Primary break", "No primary break")),
                  size = 0.5) +
  # Projected spawn points
  geom_point(data = projected %>% filter(spawn_month > 12),
             aes(x = spawn_month, y = tle_nobreak),
             color = "#9d4edd", shape = 16, size = 2.5, alpha = 0.35) +
  geom_point(data = projected %>% filter(spawn_month > 12),
             aes(x = spawn_month, y = tle_break),
             color = "#240046", shape = 15, size = 2.5, alpha = 0.35) +
  # L_inf lines
  geom_hline(yintercept = L_inf_nb, linetype = "dotted", color = "#9d4edd", alpha = 0.3) +
  geom_hline(yintercept = L_inf_b, linetype = "dotted", color = "#240046", alpha = 0.3) +
  # Labels
  annotate("text", x = 1, y = L_inf_nb - 5,
           label = paste0("L\u221E=", round(L_inf_nb)),
           size = 2.8, color = "#9d4edd", alpha = 0.7, hjust = 0) +
  annotate("text", x = 1, y = L_inf_b - 5,
           label = paste0("L\u221E=", round(L_inf_b)),
           size = 2.8, color = "#240046", alpha = 0.7, hjust = 0) +
  annotate("text", x = 39, y = repro_tle_low + 5,
           label = paste0("Reproductive threshold\n(~", round(repro_tle_low),
                          "\u2013", round(repro_tle_high), " cm TLE;\nBoisvert/Koch)"),
           size = 2.3, color = "darkgreen", alpha = 0.7, hjust = 1, vjust = 0) +
  scale_color_manual(values = c("No primary break" = "#9d4edd", "Primary break" = "#240046")) +
  scale_shape_manual(values = c("No primary break" = 16, "Primary break" = 15)) +
  labs(x = "Time (months)", y = "Total linear extension (cm)",
       color = "", shape = "", title = "A. Growth trajectories") +
  coord_cartesian(xlim = c(-1, 40), ylim = c(0, repro_tle_high + 30)) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12)
  )

# Panel B: Contribution per spawn
contrib_long <- projected %>%
  dplyr::select(spawn_year, spawn_month, contrib_nobreak, contrib_break) %>%
  tidyr::pivot_longer(cols = c(contrib_nobreak, contrib_break),
                      names_to = "Group", values_to = "Contribution") %>%
  mutate(Group = ifelse(Group == "contrib_nobreak", "No primary break", "Primary break"))

p_contrib <- ggplot(contrib_long,
                    aes(x = factor(spawn_year), y = Contribution, fill = Group)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7, alpha = 0.85) +
  scale_fill_manual(values = c("No primary break" = "#9d4edd", "Primary break" = "#240046")) +
  labs(x = "Spawn event", y = "Survival-weighted\nexpected fecundity",
       fill = "", title = "B. Reproductive contribution per spawn") +
  scale_x_discrete(labels = paste0("Year ", 1:3, "\n(T", spawn_months, ")")) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12)
  )

# Panel C: Cumulative output
cum_long <- projected %>%
  dplyr::select(spawn_month, cum_nobreak, cum_break) %>%
  tidyr::pivot_longer(cols = c(cum_nobreak, cum_break),
                      names_to = "Group", values_to = "Cumulative") %>%
  mutate(Group = ifelse(Group == "cum_nobreak", "No primary break", "Primary break"))

p_cumul <- ggplot() +
  geom_ribbon(data = projected,
              aes(x = spawn_month, ymin = cum_break, ymax = cum_nobreak),
              alpha = 0.12, fill = "#7b2d8e") +
  geom_line(data = cum_long,
            aes(x = spawn_month, y = Cumulative, color = Group), linewidth = 1.2) +
  geom_point(data = cum_long,
             aes(x = spawn_month, y = Cumulative, color = Group, shape = Group), size = 3) +
  scale_color_manual(values = c("No primary break" = "#9d4edd", "Primary break" = "#240046")) +
  scale_shape_manual(values = c("No primary break" = 16, "Primary break" = 15)) +
  annotate("text", x = 35, y = (total_nb + total_b) / 2,
           label = paste0(round((1 - total_b / total_nb) * 100), "% reduction"),
           size = 3.5, color = "gray30", fontface = "italic", hjust = 1) +
  labs(x = "Time (months)", y = "Cumulative expected\nreproductive output",
       color = "", shape = "", title = "C. Expected lifetime reproductive output") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.5),
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12)
  )

# Combine
fig_combined <- plot_grid(p_size, p_contrib, p_cumul, nrow = 1,
                          rel_widths = c(1, 0.9, 1))


# Display Figure 5
fig_combined

################################################################################
#
# SAVING FIGURES
#
# To save figures, uncomment and run the appropriate ggsave() calls below:
#
# # Figure 2: Breakage risk
# ggsave("Figure2_breakage.pdf", combined_plot, width = 12, height = 10)
#
# # Figure 3: Survival
# ggsave("Figure3_survival.pdf", combined_plot, width = 12, height = 10)
#
# # Figure 4: Time to reproductive size
# ggsave("Figure4_maturity.pdf", combined_plot_2x3, width = 12, height = 15)
#
# # Figure 5: Expected reproductive output
# ggsave("Figure5_reproductive_output.pdf", fig_combined, width = 14, height = 5)
#
################################################################################
