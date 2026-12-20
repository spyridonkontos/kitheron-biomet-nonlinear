#!/usr/bin/env Rscript
# ==============================================================================
# Kitheron Weather Station (1401 m, Froggit WH1080SE) — Live Data Fetcher & QC
# Source: https://kitheron.meteoclub.gr/
# Usage:
#   Live:  Rscript scripts/fetch_kitheron.R
#   Local: Rscript scripts/fetch_kitheron.R Kitheronepagecode.txt
# ==============================================================================

suppressPackageStartupMessages({
  library(httr)
  library(xml2)
  library(rvest)
  library(dplyr)
  library(readr)
  library(stringr)
  library(lubridate)
  library(tibble)
})

# --- Configuration ------------------------------------------------------------
STATION_URL <- "https://kitheron.meteoclub.gr/"
OUTPUT_CSV  <- "data/live.csv"
TZ_LOCAL    <- "Europe/Athens"

# Physical bounds for Kitheron (1401 m, Greece) — flag only, never overwrite raw
BOUNDS <- list(
  temp_c       = c(-30, 45),
  dew_c        = c(-45, 35),
  apptemp_c    = c(-50, 55),
  wchill_c     = c(-55, 45),
  heatindex_c  = c(-30, 55),
  hum_pct      = c(5, 100),
  press_hpa    = c(950, 1050),
  wspeed_kmh   = c(0, 200),
  wgust_kmh    = c(0, 250),
  bearing_deg  = c(0, 360),
  rrate_mm_hr  = c(0, 250),
  rfall_day_mm = c(0, 300)
)

# --- Helper Functions ---------------------------------------------------------
parse_gr_num <- function(x) {
  if (length(x) == 0 || is.na(x) || !nzchar(str_trim(x))) return(NA_real_)
  x |>
    str_trim() |>
    str_replace_all(",", ".") |>
    as.numeric() |>
    suppressWarnings()
}

get_k <- function(node, key) {
  el <- html_element(node, paste0("[data-k='", key, "']"))
  if (inherits(el, "xml_missing")) return(NA_character_)
  str_squish(html_text2(el))
}

in_bounds <- function(val, lim) {
  if (is.na(val)) return(FALSE)
  val >= lim[1] && val <= lim[2]
}

# --- 1. Fetch HTML (URL or local file for offline testing) --------------------
args <- commandArgs(trailingOnly = TRUE)
local_file <- if (length(args) >= 1 && nzchar(args[1])) args[1] else NULL

if (!is.null(local_file)) {
  message("[INFO] Reading local HTML file: ", local_file)
  doc <- read_html(local_file)
} else {
  message("[INFO] Fetching live page: ", STATION_URL)
  resp <- GET(
    STATION_URL,
    timeout(25),
    user_agent("Kitheron-Biomet-Research-Bot/1.0 (R/rvest; academic research)")
  )
  stop_for_status(resp)
  doc <- read_html(content(resp, as = "raw"))
}

# Scope selectors to avoid duplicate data-k tags in Today/Yesterday tabs
hdr_node <- html_element(doc, "header.site-header")
now_node <- html_element(doc, "section#now")

if (inherits(now_node, "xml_missing")) {
  stop("[ERROR] Could not locate <section id='now'> in HTML.")
}

# --- 2. Extract Fields --------------------------------------------------------
raw_update <- get_k(hdr_node, "update")
station_dt_local <- dmy_hms(raw_update, tz = TZ_LOCAL)
if (is.na(station_dt_local)) {
  stop("[ERROR] Failed to parse station timestamp: ", raw_update)
}

fetched_utc <- with_tz(Sys.time(), "UTC")
station_utc <- with_tz(station_dt_local, "UTC")
lag_min     <- as.numeric(difftime(fetched_utc, station_utc, units = "mins"))

# Core numeric measurements
temp_c       <- parse_gr_num(get_k(now_node, "temp"))
apptemp_c    <- parse_gr_num(get_k(now_node, "apptemp"))
dew_c        <- parse_gr_num(get_k(now_node, "dew"))
wchill_c     <- parse_gr_num(get_k(now_node, "wchill"))
heatindex_c  <- parse_gr_num(get_k(now_node, "heatindex"))
hum_pct      <- parse_gr_num(get_k(now_node, "hum"))
hum_today_hi <- parse_gr_num(get_k(now_node, "humTH"))
hum_today_lo <- parse_gr_num(get_k(now_node, "humTL"))
press_hpa    <- parse_gr_num(get_k(now_node, "press"))
press_trend  <- parse_gr_num(get_k(now_node, "presstrendval"))
wspeed_kmh   <- parse_gr_num(get_k(now_node, "wspeed"))
wgust_kmh    <- parse_gr_num(get_k(now_node, "wgust"))
bearing_deg  <- parse_gr_num(get_k(now_node, "avgbearing"))
rfall_day_mm <- parse_gr_num(get_k(now_node, "rfall"))
rrate_mm_hr  <- parse_gr_num(get_k(now_node, "rrate"))
rhour_mm     <- parse_gr_num(get_k(now_node, "rhour"))

# Categorical metadata
wdir_cardinal  <- get_k(now_node, "wdir")
beaufort       <- get_k(now_node, "beaufort")
temp_trend_txt <- get_k(now_node, "temptrendtext")
press_trend_tx <- get_k(now_node, "presstrend")
last_rain_iso  <- get_k(now_node, "LastRainTipISO")

# --- 3. Quality Control Flags (Preserving Raw Values) -------------------------
qc_flags <- c()
if (!in_bounds(temp_c,       BOUNDS$temp_c))       qc_flags <- c(qc_flags, "TEMP_OOB")
if (!in_bounds(dew_c,        BOUNDS$dew_c))        qc_flags <- c(qc_flags, "DEW_OOB")
if (!in_bounds(apptemp_c,    BOUNDS$apptemp_c))    qc_flags <- c(qc_flags, "APPTEMP_OOB")
if (!in_bounds(wchill_c,     BOUNDS$wchill_c))     qc_flags <- c(qc_flags, "WCHILL_OOB")
if (!in_bounds(hum_pct,      BOUNDS$hum_pct))      qc_flags <- c(qc_flags, "HUM_OOB")
if (!in_bounds(press_hpa,    BOUNDS$press_hpa))    qc_flags <- c(qc_flags, "PRESS_OOB")
if (!in_bounds(wspeed_kmh,   BOUNDS$wspeed_kmh))   qc_flags <- c(qc_flags, "WSPEED_OOB")
if (!in_bounds(wgust_kmh,    BOUNDS$wgust_kmh))    qc_flags <- c(qc_flags, "WGUST_OOB")
if (!in_bounds(bearing_deg,  BOUNDS$bearing_deg))  qc_flags <- c(qc_flags, "BEARING_OOB")
if (!in_bounds(rrate_mm_hr,  BOUNDS$rrate_mm_hr))  qc_flags <- c(qc_flags, "RRATE_OOB")
if (!in_bounds(rfall_day_mm, BOUNDS$rfall_day_mm)) qc_flags <- c(qc_flags, "RFALL_OOB")

# Physical consistency & stuck-sensor checks
if (!is.na(dew_c) && !is.na(temp_c) && dew_c > temp_c + 0.5) {
  qc_flags <- c(qc_flags, "DEW_GT_TEMP")
}
if (!is.na(wgust_kmh) && !is.na(wspeed_kmh) && wgust_kmh < wspeed_kmh - 0.5) {
  qc_flags <- c(qc_flags, "GUST_LT_WIND")
}
if (!is.na(hum_today_hi) && !is.na(hum_today_lo) &&
    hum_today_hi == hum_today_lo && hour(station_dt_local) >= 2) {
  qc_flags <- c(qc_flags, "HUM_FLATLINE_TODAY")
}
if (is.null(local_file) && !is.na(lag_min) && lag_min > 20) {
  qc_flags <- c(qc_flags, "STALE_DATA")
}

qc_flag_str <- if (length(qc_flags) == 0) "OK" else paste(qc_flags, collapse = ";")

# --- 4. Assemble Record -------------------------------------------------------
new_row <- tibble(
  station_time_local = format(station_dt_local, "%Y-%m-%d %H:%M:%S"),
  station_time_utc   = format(station_utc,      "%Y-%m-%dT%H:%M:%SZ"),
  fetched_at_utc     = format(fetched_utc,      "%Y-%m-%dT%H:%M:%SZ"),
  data_lag_min       = round(lag_min, 1),
  temp_c             = temp_c,
  dew_c              = dew_c,
  apptemp_c          = apptemp_c,
  wchill_c           = wchill_c,
  heatindex_c        = heatindex_c,
  hum_pct            = hum_pct,
  press_hpa          = press_hpa,
  press_trend_hpa_hr = press_trend,
  wspeed_kmh         = wspeed_kmh,
  wgust_kmh          = wgust_kmh,
  bearing_deg        = bearing_deg,
  wdir_cardinal      = wdir_cardinal,
  beaufort           = beaufort,
  rfall_day_mm       = rfall_day_mm,
  rrate_mm_hr        = rrate_mm_hr,
  rhour_mm           = rhour_mm,
  temp_trend_txt     = temp_trend_txt,
  press_trend_txt    = press_trend_tx,
  last_rain_iso      = last_rain_iso,
  qc_flag            = qc_flag_str
)

# --- 5. Append with Deduplication ---------------------------------------------
dir.create(dirname(OUTPUT_CSV), recursive = TRUE, showWarnings = FALSE)

col_spec <- cols(
  station_time_local = col_character(),
  station_time_utc   = col_character(),
  fetched_at_utc     = col_character(),
  data_lag_min       = col_double(),
  temp_c             = col_double(),
  dew_c              = col_double(),
  apptemp_c          = col_double(),
  wchill_c           = col_double(),
  heatindex_c        = col_double(),
  hum_pct            = col_double(),
  press_hpa          = col_double(),
  press_trend_hpa_hr = col_double(),
  wspeed_kmh         = col_double(),
  wgust_kmh          = col_double(),
  bearing_deg        = col_double(),
  wdir_cardinal      = col_character(),
  beaufort           = col_character(),
  rfall_day_mm       = col_double(),
  rrate_mm_hr        = col_double(),
  rhour_mm           = col_double(),
  temp_trend_txt     = col_character(),
  press_trend_txt    = col_character(),
  last_rain_iso      = col_character(),
  qc_flag            = col_character()
)

if (file.exists(OUTPUT_CSV)) {
  existing <- read_csv(OUTPUT_CSV, col_types = col_spec, show_col_types = FALSE)
  if (new_row$station_time_utc %in% existing$station_time_utc) {
    message("[SKIP] Timestamp already recorded: ", new_row$station_time_local)
  } else {
    combined <- bind_rows(existing, new_row) |>
      arrange(station_time_utc)
    write_csv(combined, OUTPUT_CSV)
    message("[OK] Appended row: ", new_row$station_time_local,
            " | QC: ", new_row$qc_flag)
  }
} else {
  write_csv(new_row, OUTPUT_CSV)
  message("[OK] Created ", OUTPUT_CSV, " with row: ",
          new_row$station_time_local, " | QC: ", new_row$qc_flag)
}