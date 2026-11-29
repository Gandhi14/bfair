# R/01_data.R
# HMDA applications, tract population centroids and merit features.

dti_numeric <- function(v) {
  v <- trimws(as.character(v))
  map <- c("<20%" = 15, "20%-<30%" = 25, "30%-<36%" = 33, "50%-60%" = 55, ">60%" = 65)
  out <- suppressWarnings(as.numeric(v))
  hit <- v %in% names(map); out[hit] <- map[v[hit]]
  out
}

#' Census tract centroids. Accepts either
#'  (a) the 2020 population-weighted centres, CenPop2020_Mean_TR17.txt
#'      (STATEFP, COUNTYFP, TRACTCE, POPULATION, LATITUDE, LONGITUDE), or
#'  (b) a Gazetteer tract file, e.g. 2024_Gaz_tracts_17.txt
#'      (GEOID, ..., INTPTLAT, INTPTLONG), tab separated.
read_centroids <- function(path) {
  first <- readLines(path, n = 1L, warn = FALSE)
  sep <- if (grepl("\t", first)) "\t" else ","
  x <- utils::read.table(path, header = TRUE, sep = sep, quote = "\"",
                         colClasses = "character", strip.white = TRUE,
                         fileEncoding = "UTF-8-BOM", check.names = FALSE)
  names(x) <- toupper(trimws(names(x)))
  if (all(c("STATEFP", "COUNTYFP", "TRACTCE", "LATITUDE", "LONGITUDE") %in% names(x))) {
    geoid <- paste0(sprintf("%02d", as.integer(x$STATEFP)),
                    sprintf("%03d", as.integer(x$COUNTYFP)),
                    sprintf("%06d", as.integer(x$TRACTCE)))
    out <- data.frame(GEOID = geoid, lat = as.numeric(x$LATITUDE),
                      lon = as.numeric(x$LONGITUDE), kind = "population-weighted (CenPop2020)")
  } else if (all(c("GEOID", "INTPTLAT", "INTPTLONG") %in% names(x))) {
    out <- data.frame(GEOID = x$GEOID, lat = as.numeric(x$INTPTLAT),
                      lon = as.numeric(x$INTPTLONG), kind = "internal point (Gazetteer)")
  } else stop("Unrecognised centroid file: columns ", paste(names(x), collapse = ", "),
              call. = FALSE)
  out[is.finite(out$lat) & is.finite(out$lon), ]
}

load_hmda <- function(cfg) {
  if (is.null(cfg$centroid_path) || is.na(cfg$centroid_path) ||
      (!identical(cfg$centroid_path, "TEST_PLACEHOLDER") && !file.exists(cfg$centroid_path)))
    stop("CFG$centroid_path is not set to an existing file (tract centroids). ",
         "Run run_hmda.R from the top, which downloads them, or set RUN_CENTROIDS.",
         call. = FALSE)
  h <- utils::read.csv(cfg$data_path, colClasses = c(census_tract = "character",
                                                     tract_code = "character"),
                       stringsAsFactors = FALSE)
  n0 <- nrow(h)
  h <- h[h$action_taken %in% c(1, 3) & h$loan_purpose == 1, , drop = FALSE]
  h$GEOID <- sprintf("%011.0f", as.numeric(h$census_tract))

  ## ---- locations ---------------------------------------------------------------
  if (identical(cfg$centroid_path, "TEST_PLACEHOLDER")) {
    # TEST ONLY: random coordinates per tract; nothing spatial is meaningful.
    set.seed(1L); tr <- unique(h$GEOID)
    cen <- data.frame(GEOID = tr, lat = 41.85 + stats::runif(length(tr), -0.25, 0.25),
                      lon = -87.75 + stats::runif(length(tr), -0.25, 0.25),
                      kind = "TEST PLACEHOLDER (random)")
  } else cen <- read_centroids(cfg$centroid_path)
  m <- match(h$GEOID, cen$GEOID)
  n_nogeo <- sum(is.na(m))
  h <- h[!is.na(m), , drop = FALSE]; m <- m[!is.na(m)]
  lat0 <- mean(cen$lat[m]) * pi / 180
  coords <- cbind(x = cen$lon[m] * 111.320 * cos(lat0), y = cen$lat[m] * 110.574)

  ## ---- merit features ------------------------------------------------------------
  Fc <- cbind(log_income = log(pmax(as.numeric(h$income), 1)),
              dti        = dti_numeric(h$debt_to_income_ratio),
              cltv       = pmin(suppressWarnings(as.numeric(h$combined_loan_to_value_ratio)), cfg$cltv_cap),
              log_loan   = log(as.numeric(h$loan_amount)),
              log_value  = log(suppressWarnings(as.numeric(h$property_value))))
  Fd <- cbind(gov_loan   = as.numeric(h$loan_type != 1),
              first_lien = as.numeric(h$lien_status == 1),
              owner_occ  = as.numeric(h$occupancy_type == 1),
              units      = as.numeric(h$total_units),
              manufactured = as.numeric(h$construction_method == 2))
  ok <- stats::complete.cases(Fc, Fd) & apply(is.finite(cbind(Fc, Fd)), 1, all)
  ## ---- tract composition for the context model -------------------------------------
  pop <- as.numeric(h$tract_population)
  pct <- as.numeric(h$tract_minority_population_percent)
  ok <- ok & is.finite(pop) & pop > 0 & is.finite(pct)
  n_incomplete <- sum(!ok)
  h <- h[ok, , drop = FALSE]; coords <- coords[ok, , drop = FALSE]
  Fc <- Fc[ok, , drop = FALSE]; Fd <- Fd[ok, , drop = FALSE]

  set.seed(cfg$seed)                                   # seeded order for k-NN ties
  ord <- sample.int(nrow(h))
  h <- h[ord, , drop = FALSE]; coords <- coords[ord, , drop = FALSE]
  Fc <- Fc[ord, , drop = FALSE]; Fd <- Fd[ord, , drop = FALSE]

  tracts <- unique(data.frame(GEOID = h$GEOID, x = coords[, 1], y = coords[, 2],
                              N = as.numeric(h$tract_population),
                              pct = as.numeric(h$tract_minority_population_percent)))
  tracts <- tracts[!duplicated(tracts$GEOID), ]
  tracts$y_min <- round(tracts$N * tracts$pct / 100)
  tract_index <- match(h$GEOID, tracts$GEOID)

  vc <- table(h$lei); big <- names(vc)[vc >= cfg$lender_min_apps]
  lender <- factor(ifelse(h$lei %in% big, h$lei, "other"))
  L <- stats::model.matrix(~ lender)[, -1, drop = FALSE]

  info <- list(n_release = n0, n_used = nrow(h), n_without_centroid = n_nogeo,
               n_incomplete = n_incomplete, n_tracts = nrow(tracts),
               centroid_kind = cen$kind[1], denial_rate = mean(h$action_taken == 3),
               race = as.list(table(h$derived_race)),
               n_lenders = length(vc), n_lenders_kept = length(big),
               features_continuous = colnames(Fc), features_discrete = colnames(Fd),
               extent_km = apply(coords, 2, function(v) diff(range(v))),
               tract_minority_q = stats::quantile(tracts$pct / 100, c(.05, .25, .5, .75, .95)))
  msg("HMDA: %d applications in %d tracts (dropped: %d without centroid, %d incomplete); denial rate %.3f",
      info$n_used, info$n_tracts, n_nogeo, n_incomplete, info$denial_rate)
  list(h = h, coords = coords, Fc = Fc, Fd = Fd, O = as.numeric(h$action_taken == 3),
       tracts = tracts, tract_index = tract_index, lender = L, info = info)
}
