# Bootstrap intervals for conditional modes (breakage model).
# Colony resampling, seed 1, n_boot 200. Refits omit the colony-level frailty:
# its variance in the full fit is 0.00011 (SD 0.010), and resampling whole
# colonies already preserves within-colony dependence (cluster bootstrap).
#
# Checkpointed: the RNG state is saved with the results, so resuming produces
# the identical draw sequence to an uninterrupted run.

suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
source("Section_E5_models.R")

form_boot <- Surv(start_time, stop_time, event) ~ T0_TLE + (1 | Genotype) + (1 | Site)
n_boot <- 200
ids <- unique(break_intervals$ColonyID)
CKPT <- "boot_partial.rds"

if (file.exists(CKPT)) {
  st <- readRDS(CKPT)
  .Random.seed <<- st$rng
} else {
  set.seed(1)
  st <- list(done = 0L,
             site = matrix(NA_real_, n_boot, length(SITE_LEVELS),
                           dimnames = list(NULL, SITE_LEVELS)),
             geno = matrix(NA_real_, n_boot, length(GENO_LEVELS),
                           dimnames = list(NULL, GENO_LEVELS)),
             tle  = rep(NA_real_, n_boot))
}

budget <- as.numeric(Sys.getenv("BOOT_BUDGET", "150"))
t0 <- Sys.time()
while (st$done < n_boot &&
       as.numeric(difftime(Sys.time(), t0, units = "secs")) < budget) {
  b <- st$done + 1L
  take <- sample(ids, length(ids), replace = TRUE)
  idx  <- unlist(lapply(take, function(i) which(break_intervals$ColonyID == i)))
  db   <- break_intervals[idx, , drop = FALSE]
  fit  <- try(suppressWarnings(coxme(form_boot, data = db)), silent = TRUE)
  if (!inherits(fit, "try-error")) {
    re <- ranef(fit)
    st$site[b, names(re$Site)]     <- as.numeric(re$Site)
    st$geno[b, names(re$Genotype)] <- as.numeric(re$Genotype)
    st$tle[b] <- fixef(fit)[["T0_TLE"]]
  }
  st$done <- b
  st$rng  <- .Random.seed
  saveRDS(st, CKPT)
}
cat("progress:", st$done, "/", n_boot,
    sprintf("(%.1f s/rep)", as.numeric(difftime(Sys.time(), t0, units = "secs")) /
              max(1, st$done - (st$done - 1))), "\n")

if (st$done >= n_boot) {
  saveRDS(list(site = st$site, geno = st$geno, tle = st$tle,
               n_boot = n_boot, seed = 1), "boot_cache.rds")
  ci <- function(m) data.frame(
    level    = colnames(m),
    HR_lower = exp(apply(m, 2, quantile, 0.025, na.rm = TRUE)),
    HR_upper = exp(apply(m, 2, quantile, 0.975, na.rm = TRUE)),
    n_ok     = colSums(!is.na(m)))
  write.csv(ci(st$site), "boot_site_ci.csv", row.names = FALSE)
  write.csv(ci(st$geno), "boot_geno_ci.csv", row.names = FALSE)
  cat("boot_cache.rds + CI csvs written\n")
}
