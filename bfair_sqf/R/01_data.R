# R/01_data.R
# Loads the 2025 SQF release and builds the audit inputs. The unit is a
# recorded stop with a location; the audit is conditional on being stopped.

sqf_flag <- function(x) as.numeric(!is.na(x) & toupper(trimws(x)) == "Y")

load_sqf <- function(cfg) {
  if (!file.exists(cfg$data_path))
    stop("SQF workbook not found at ", cfg$data_path, call. = FALSE)
  raw <- readxl::read_excel(cfg$data_path, sheet = 1, guess_max = 50000,
                            na = c("", "(null)", "NA"))
  raw <- as.data.frame(raw)
  n0 <- nrow(raw)

  ## ---- location: NY State Plane Long Island (EPSG:2263), feet -> km --------
  X <- suppressWarnings(as.numeric(raw$STOP_LOCATION_X))
  Y <- suppressWarnings(as.numeric(raw$STOP_LOCATION_Y))
  race <- toupper(trimws(raw$SUSPECT_RACE_DESCRIPTION))
  keep <- is.finite(X) & is.finite(Y) & X > 0 & Y > 0 & !is.na(race)
  d <- raw[keep, , drop = FALSE]
  coords <- cbind(x = X[keep], y = Y[keep]) / 3280.8399
  race <- race[keep]

  ## ---- seeded row order: ties in the k-NN search are broken by this order,
  ## not by the release order (which is chronological) ----------------------
  set.seed(cfg$seed)
  ord <- sample.int(nrow(d))
  d <- d[ord, , drop = FALSE]; coords <- coords[ord, , drop = FALSE]; race <- race[ord]

  ## ---- protected attribute ---------------------------------------------------
  A      <- as.numeric(race %in% cfg$protected_races)
  A_sens <- as.numeric(race %in% cfg$protected_races_sens)

  ## ---- outcomes (O = 1 is adverse) ---------------------------------------------
  force_cols <- grep("^PHYSICAL_FORCE_", names(d), value = TRUE)
  force_cols <- setdiff(force_cols, "PHYSICAL_FORCE_VERBAL_INSTRUCTION_FLAG")
  outcomes <- list(
    frisked  = sqf_flag(d$FRISKED_FLAG),
    searched = sqf_flag(d$SEARCHED_FLAG),
    force    = as.numeric(rowSums(sapply(force_cols, function(cn) sqf_flag(d[[cn]]))) > 0)
  )

  ## ---- STEP 1: merit features (all binary) ----------------------------------------
  crime <- toupper(trimws(d$SUSPECTED_CRIME_DESCRIPTION))
  crime[is.na(crime)] <- "OTHER"
  tab <- table(crime)
  crime[crime %in% names(tab)[tab < cfg$crime_min_count]] <- "OTHER"
  crime <- factor(crime)
  crime <- stats::relevel(crime, ref = "CPW")       # most frequent as baseline
  Xc <- stats::model.matrix(~ crime)[, -1, drop = FALSE]
  colnames(Xc) <- paste0("crime_", make.names(levels(crime)[-1]))

  flag_cols <- grep("^(BACKROUND_CIRCUMSTANCES|SUSPECTS_ACTIONS)_", names(d), value = TRUE)
  Xf <- sapply(flag_cols, function(cn) sqf_flag(d[[cn]]))
  colnames(Xf) <- tolower(sub("_FLAG$", "", flag_cols))

  init <- trimws(d$STOP_WAS_INITIATED)
  io   <- toupper(trimws(d$LOCATION_IN_OUT_CODE))
  Xo <- cbind(init_radio_run   = as.numeric(init %in% "Based on Radio Run"),
              init_cw_on_scene = as.numeric(init %in% "Based on C/W on Scene"),
              loc_inside       = as.numeric(io %in% "I"),
              loc_unrecorded   = as.numeric(is.na(io)))

  F_raw <- cbind(Xc, Xf, Xo)
  F_raw <- F_raw[, apply(F_raw, 2, stats::var) > 0, drop = FALSE]
  is_cont <- apply(F_raw, 2, function(v) length(unique(v)) > 2L)

  info <- list(
    n_release = n0, n_used = nrow(d), n_dropped = n0 - nrow(d),
    race_counts = as.list(table(race)),
    A_share = mean(A), A_sens_share = mean(A_sens),
    outcome_prevalence = lapply(outcomes, mean),
    features = colnames(F_raw), n_features = ncol(F_raw),
    n_continuous = sum(is_cont),
    distinct_merit_profiles = nrow(unique(F_raw)),
    crime_levels = levels(crime),
    extent_km = apply(coords, 2, function(v) diff(range(v))),
    borough_counts = as.list(table(d$STOP_LOCATION_BORO_NAME))
  )
  msg("SQF: %d of %d stops used (%d without location or race); %d merit features, %d distinct profiles",
      info$n_used, n0, info$n_dropped, info$n_features, info$distinct_merit_profiles)

  ## ---- incidents: people stopped together share date, time and address ---------
  incident <- as.integer(factor(paste(d$STOP_FRISK_DATE, d$STOP_FRISK_TIME,
                                      d$STOP_LOCATION_FULL_ADDRESS,
                                      d$STOP_LOCATION_PRECINCT, sep = "|")))
  info$n_incidents <- max(incident)
  info$share_in_multi_person_incidents <- mean(tabulate(incident)[incident] > 1)

  list(d = d, coords = coords, A = A, A_sens = A_sens, outcomes = outcomes,
       incident = incident,
       F_raw = F_raw, is_cont = is_cont, precinct = d$STOP_LOCATION_PRECINCT,
       borough = d$STOP_LOCATION_BORO_NAME, info = info)
}

#' STEP 1: residualise the continuous merit features on location (SPDE when
#' INLA is available, otherwise a thin-plate GAM); binary features pass through.
residualise_merit <- function(dat, cfg, mesh = NULL) {
  F_til <- dat$F_raw
  if (!any(dat$is_cont) || !isTRUE(cfg$residualise_continuous)) {
    msg("Step 1: no continuous merit features; residualisation is vacuous.")
    return(list(F_resid = F_til, residualised = character(0)))
  }
  for (cn in colnames(F_til)[dat$is_cont]) {
    df <- data.frame(y = F_til[, cn], x1 = dat$coords[, 1], x2 = dat$coords[, 2])
    fit <- mgcv::bam(y ~ s(x1, x2, bs = "tp", k = 100), data = df, discrete = TRUE)
    F_til[, cn] <- F_til[, cn] - (stats::predict(fit) - mean(df$y))
  }
  list(F_resid = F_til, residualised = colnames(F_til)[dat$is_cont])
}

