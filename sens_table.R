source("r14_survival.R")

row_for <- function(df, label, note) {
  m <- coxme(Surv(TimeToEvent, Event) ~ SimplifiedBreakType + (1|Genotype) + (1|Site), data = df)
  b <- fixef(m); se <- sqrt(diag(vcov(m)))
  i <- which(names(b) == "SimplifiedBreakTypePrimary_Branch")
  data.frame(Coding = label, n = nrow(df), Events = sum(df$Event),
             Primary_n = sum(df$SimplifiedBreakType == "Primary_Branch"),
             HR = round(exp(b[i]), 2),
             CI_low = round(exp(b[i]-1.96*se[i]), 2),
             CI_high = round(exp(b[i]+1.96*se[i]), 2),
             p = signif(2*pnorm(-abs(b[i]/se[i])), 2),
             Description = note, row.names = NULL)
}

primary <- build("wyatt")                     # ES16 censored at T3
alt <- primary                                # variant: ES16 as recorded (D at T6)
j <- which(alt$Site == "E. Sambo" & alt$Tag == 16)
alt$TimeToEvent[j] <- 6; alt$Event[j] <- 1L

tab <- rbind(
  row_for(build("submitted"), "(a) As originally submitted",
    "All breakage records retained regardless of visit date, including those logged after a colony's death record."),
  row_for(primary, "(b) Corrected (primary analysis)",
    "Post-death breakage records excluded; Big Pine 8 primary break retained at T6 on photographic review; E. Sambo 16 coded lost to follow-up at T3 (puck absent from substrate), consistent with the dataset's missing-colony convention; Big Pine 25 censored alive at T24 and EDR 30 death corrected to T15 per field data-entry notes."),
  row_for(alt, "(c) Corrected, E. Sambo 16 as recorded",
    "As (b), but E. Sambo 16 retains its field mortality record (dead at T6)."),
  row_for(build("lifetime"), "(d) Blanket post-death exclusion",
    "All post-death breakage records excluded without photographic review; Big Pine 8 becomes unclassifiable and is dropped."))

write.csv(tab, "survival_coding_sensitivity.csv", row.names = FALSE)
print(tab[, 1:8], row.names = FALSE)
