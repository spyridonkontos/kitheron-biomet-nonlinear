#!/usr/bin/env Rscript
# ==============================================================================
# Unified Two-Pillar Short Communication Pipeline (Leak-Free & De-Saturated)
#   Pillar 1: Multi-lead Anisotropic Spatial Modeling (5-fold contiguous CV)
#             & Single-Lead Graph Laplacian Stability
#   Pillar 2: Gap-Aware, Tie-Safe Nonlinear HRV Mask-Transfer (n = 5-10 subjects,
#             m = 3,4,5 and tau = 1,2,3; Mean +/- SD)
# Outputs:
#   data/shortcomm_table1_spatial_kriging.csv
#   data/shortcomm_table2_hrv_transfer.csv
#   data/shortcomm_hrv_subjects_raw.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(httr)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(tibble)
})

set.seed(42)

# ==============================================================================
# PILLAR 1: MULTI-LEAD SPATIAL-GRAPH QC & LEAK-FREE BLOCKED CV RECONSTRUCTION
# ==============================================================================
stations <- tribble(
  ~station,    ~lat,       ~lon,       ~elev_km,
  "oinofyta",  38.308611,  23.641944,  0.110,
  "thiva",     38.300000,  23.300000,  0.255,
  "kaparelli", 38.383333,  23.200000,  0.345,
  "kitheron",  38.183900,  23.248600,  1.401,
  "parnassos", 38.300000,  22.800000,  1.960
)
st_order <- stations$station
n_st <- length(st_order)

haversine_km <- function(lat1, lon1, lat2, lon2) {
  r <- 6371.0
  p1 <- lat1 * pi / 180; p2 <- lat2 * pi / 180
  dp <- (lat2 - lat1) * pi / 180; dl <- (lon2 - lon1) * pi / 180
  a <- sin(dp / 2)^2 + cos(p1) * cos(p2) * sin(dl / 2)^2
  2 * r * asin(sqrt(a))
}

D_xy <- matrix(0, n_st, n_st, dimnames = list(st_order, st_order))
D_z  <- matrix(0, n_st, n_st, dimnames = list(st_order, st_order))
for (i in seq_len(n_st)) {
  for (j in seq_len(n_st)) {
    D_xy[i, j] <- haversine_km(stations$lat[i], stations$lon[i], stations$lat[j], stations$lon[j])
    D_z[i, j]  <- abs(stations$elev_km[i] - stations$elev_km[j])
  }
}

ml <- read_csv("data/multilead_daily.csv", show_col_types = FALSE) |>
  mutate(temp_use = if_else(station == "kitheron", temp_clean_c, temp_mean_c))

T_wide <- ml |>
  select(date, station, temp_use) |>
  pivot_wider(names_from = station, values_from = temp_use) |>
  select(date, all_of(st_order)) |>
  drop_na() |>
  arrange(date)

X <- as.matrix(T_wide[, st_order])
N_days <- nrow(X)
idx_k <- which(st_order == "kitheron")
idx_o <- setdiff(seq_len(n_st), idx_k)
pair_idx <- which(upper.tri(D_xy), arr.ind = TRUE)
d_xy_p <- D_xy[pair_idx]; d_z_p <- D_z[pair_idx]

k_matern32 <- function(d, ell) { u <- sqrt(3) * d / ell; (1 + u) * exp(-u) }

fit_matern_train <- function(C_tr, aniso = TRUE) {
  r_p <- C_tr[pair_idx]
  if (aniso) {
    res <- optim(c(300, 0.015, 60), function(par) {
      ell <- par[1]; nug <- par[2]; lam <- par[3]
      if (ell <= 1 || nug < 0 || nug >= 0.9 || lam < 0) return(1e9)
      d_eff <- sqrt(d_xy_p^2 + (lam * d_z_p)^2)
      mean((r_p - (1 - nug) * k_matern32(d_eff, ell))^2)
    })
    c(ell = res$par[1], nug = res$par[2], lam = res$par[3])
  } else {
    res <- optim(c(180, 0.03), function(par) {
      ell <- par[1]; nug <- par[2]
      if (ell <= 1 || nug < 0 || nug >= 0.9) return(1e9)
      mean((r_p - (1 - nug) * k_matern32(d_xy_p, ell))^2)
    })
    c(ell = res$par[1], nug = res$par[2], lam = 0)
  }
}

# 5-fold contiguous blocked CV (ZERO leakage: kernel, mean, sd, cov fit per fold)
folds <- cut(seq_len(N_days), breaks = 5L, labels = FALSE)
y_true <- X[, idx_k]
pred_naive <- pred_iso <- pred_aniso <- pred_blup <- numeric(N_days)

for (f in 1:5) {
  test_idx  <- which(folds == f)
  train_idx <- which(folds != f)
  X_tr  <- X[train_idx, , drop = FALSE]
  mu_tr <- colMeans(X_tr)
  sd_tr <- apply(X_tr, 2, sd)
  C_tr  <- cor(X_tr)
  S_tr  <- cov(X_tr)
  
  p_iso <- fit_matern_train(C_tr, aniso = FALSE)
  p_ani <- fit_matern_train(C_tr, aniso = TRUE)
  
  K_iso <- (1 - p_iso["nug"]) * k_matern32(D_xy, p_iso["ell"]) + p_iso["nug"] * diag(n_st)
  w_iso <- as.numeric(solve(K_iso[idx_o, idx_o], K_iso[idx_o, idx_k]))
  w_iso <- w_iso / sum(w_iso)
  
  D_ani <- sqrt(D_xy^2 + (p_ani["lam"] * D_z)^2)
  K_ani <- (1 - p_ani["nug"]) * k_matern32(D_ani, p_ani["ell"]) + p_ani["nug"] * diag(n_st)
  w_ani <- as.numeric(solve(K_ani[idx_o, idx_o], K_ani[idx_o, idx_k]))
  w_ani <- w_ani / sum(w_ani)
  
  w_blup <- as.numeric(solve(S_tr[idx_o, idx_o], S_tr[idx_k, idx_o]))
  
  for (t in test_idx) {
    x_obs <- X[t, idx_o]
    anom  <- x_obs - mu_tr[idx_o]
    z_obs <- anom / sd_tr[idx_o]
    pred_naive[t] <- mean(x_obs)
    pred_iso[t]   <- mu_tr[idx_k] + sd_tr[idx_k] * sum(w_iso * z_obs)
    pred_aniso[t] <- mu_tr[idx_k] + sd_tr[idx_k] * sum(w_ani * z_obs)
    pred_blup[t]  <- mu_tr[idx_k] + sum(w_blup * anom)
  }
}

metrics_fn <- function(name, p) {
  tibble(
    method = name,
    n_days = N_days,
    cv     = "5-fold contiguous",
    rmse_c = round(sqrt(mean((y_true - p)^2)), 3),
    mae_c  = round(mean(abs(y_true - p)), 3),
    r2     = round(1 - sum((y_true - p)^2) / sum((y_true - mean(y_true))^2), 4)
  )
}

tab1 <- bind_rows(
  metrics_fn("Naive 4-Lead Mean",          pred_naive),
  metrics_fn("Isotropic Matern Kriging",   pred_iso),
  metrics_fn("Anisotropic Matern Kriging", pred_aniso),
  metrics_fn("Empirical Covariance BLUP",  pred_blup)
)
write_csv(tab1, "data/shortcomm_table1_spatial_kriging.csv")

# Graph Laplacian stability under single-lead corruption
X_cor <- X
X_cor[6:10, idx_k]  <- 60.0 # empirical saturation spikes
X_cor[26:33, idx_k] <- 25.6 # empirical RF freeze
W_cln <- pmax(cor(X), 0);     diag(W_cln) <- 0
W_raw <- pmax(cor(X_cor), 0); diag(W_raw) <- 0
L_cln <- diag(rowSums(W_cln)) - W_cln
L_raw <- diag(rowSums(W_raw)) - W_raw
lam2_cln <- sort(eigen(L_cln, symmetric = TRUE, only.values = TRUE)$values)[2]
lam2_raw <- sort(eigen(L_raw, symmetric = TRUE, only.values = TRUE)$values)[2]
frob_W   <- norm(W_raw - W_cln, "F") / norm(W_cln, "F") * 100

cat(sprintf("\n=== PILLAR 1: SPATIAL-GRAPH (N = %d complete days, 5-fold blocked CV) ===\n", N_days))
cat(sprintf("Graph Adjacency Frob Distortion = %.2f%% | Fiedler lambda2: %.4f -> %.4f (%.2f%%)\n",
            frob_W, lam2_cln, lam2_raw, (lam2_raw - lam2_cln) / lam2_cln * 100))
print(tab1, n = Inf)

# ==============================================================================
# PILLAR 2: GAP-AWARE, TIE-SAFE HRV TRANSFER (DE-SATURATED m=4,5; tau=1,2,3)
# ==============================================================================
perm_entropy_gap <- function(x, m = 3L, tau = 1L, jitter_sd = 1e-8) {
  x <- as.numeric(x)
  s <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(NA_real_)
  x_j <- x + rnorm(length(x), 0, jitter_sd * s)
  n_vec <- length(x_j) - (m - 1L) * tau
  if (n_vec < 20L) return(NA_real_)
  mat <- sapply(seq_len(m), function(j) x_j[seq(1L + (j - 1L) * tau, by = 1L, length.out = n_vec)])
  mat <- mat[complete.cases(mat), , drop = FALSE]
  if (nrow(mat) < 20L) return(NA_real_)
  pats <- apply(mat, 1L, function(r) paste(order(r), collapse = ""))
  p <- as.numeric(table(pats)) / length(pats)
  -sum(p * log(p)) / log(factorial(m))
}

sample_entropy_m2_gap <- function(x, r_abs) {
  x <- as.numeric(x); n <- length(x)
  v1 <- x[1:(n - 2L)]; v2 <- x[2:(n - 1L)]; v3 <- x[3:n]
  ok2 <- !is.na(v1) & !is.na(v2); ok3 <- ok2 & !is.na(v3)
  a1 <- v1[ok2]; a2 <- v2[ok2]; nv2 <- length(a1)
  b1 <- v1[ok3]; b2 <- v2[ok3]; b3 <- v3[ok3]; nv3 <- length(b1)
  if (nv2 < 10L || nv3 < 10L) return(NA_real_)
  B <- 0
  for (i in seq_len(nv2 - 1L)) {
    idx <- (i + 1L):nv2
    B <- B + sum(abs(a1[idx] - a1[i]) <= r_abs & abs(a2[idx] - a2[i]) <= r_abs)
  }
  A <- 0
  for (i in seq_len(nv3 - 1L)) {
    idx <- (i + 1L):nv3
    A <- A + sum(abs(b1[idx] - b1[i]) <= r_abs & abs(b2[idx] - b2[i]) <= r_abs & abs(b3[idx] - b3[i]) <= r_abs)
  }
  if (B == 0 || A == 0) return(NA_real_)
  -log(A / B)
}

rqa_m2_gap <- function(x, eps_abs) {
  v1 <- x[1:(length(x) - 1L)]; v2 <- x[2:length(x)]
  ok <- !is.na(v1) & !is.na(v2); v1 <- v1[ok]; v2 <- v2[ok]
  m_len <- length(v1)
  if (m_len < 30L) return(c(REC = NA_real_, DET = NA_real_))
  R <- (abs(outer(v1, v1, "-")) <= eps_abs) & (abs(outer(v2, v2, "-")) <= eps_abs)
  diag(R) <- FALSE
  tot <- sum(R); rec <- tot / (m_len * (m_len - 1L))
  if (tot == 0L) return(c(REC = 0, DET = NA_real_))
  in_d <- matrix(FALSE, m_len, m_len)
  adj <- R[1:(m_len - 1L), 1:(m_len - 1L)] & R[2:m_len, 2:m_len]
  in_d[1:(m_len - 1L), 1:(m_len - 1L)] <- in_d[1:(m_len - 1L), 1:(m_len - 1L)] | adj
  in_d[2:m_len, 2:m_len]               <- in_d[2:m_len, 2:m_len]               | adj
  c(REC = rec, DET = sum(in_d) / tot)
}

# Load multi-subject resting RR cohort (PhysioNet 000..009; fallback: 5 windows of RHRV::HRVData)
dir.create("data/physionet_raw", recursive = TRUE, showWarnings = FALSE)
N_beats <- 2000L
subjects_list <- list()

for (sid in sprintf("%03d", 0:9)) {
  f_loc <- file.path("data/physionet_raw", paste0("physionet_", sid, "_rr.txt"))
  if (!file.exists(f_loc)) {
    u <- paste0("https://physionet.org/files/rr-interval-time-series-from-healthy-subjects/1.0.0/", sid, ".txt")
    resp <- tryCatch(GET(u, timeout(10)), error = function(e) NULL)
    if (!is.null(resp) && status_code(resp) == 200) writeBin(content(resp, "raw"), f_loc)
  }
  if (file.exists(f_loc)) {
    v <- suppressWarnings(as.numeric(readLines(f_loc, warn = FALSE)))
    v <- v[!is.na(v) & v > 300 & v < 2000]
    if (length(v) >= N_beats + 200L) {
      seg <- v[201:(200L + N_beats)]
      subjects_list[[paste0("PhysioNet_", sid)]] <- seg
    } else {
      unlink(f_loc)
    }
  }
}

if (length(subjects_list) < 5L) {
  message("[WARN] PhysioNet yielded ", length(subjects_list), " subjects. Using 5 non-overlapping 2000-beat windows from RHRV::HRVData.")
  if (!requireNamespace("RHRV", quietly = TRUE)) install.packages("RHRV")
  env_hrv <- new.env()
  data("HRVData", package = "RHRV", envir = env_hrv)
  rr_all <- diff(as.numeric(env_hrv$HRVData$Beat$Time)) * 1000
  rr_all <- rr_all[!is.na(rr_all) & rr_all > 300 & rr_all < 2000]
  n_win <- min(5L, floor(length(rr_all) / N_beats))
  subjects_list <- setNames(
    lapply(seq_len(n_win), function(k) rr_all[((k - 1L) * N_beats + 1L):(k * N_beats)]),
    paste0("RHRV_win", seq_len(n_win))
  )
}

# Empirical Kitheron fault masks (2000-step window)
hr <- read_csv("data/kitheron_hourly_qc_v2.csv", show_col_types = FALSE) |> arrange(hour_dt)
hr_sub <- hr |> filter(hour_dt >= as.POSIXct("2026-05-15 00:00:00", tz = "UTC")) |> slice(1:N_beats)
mask_fl  <- coalesce(hr_sub$flag_rf_freeze, FALSE)
mask_spk <- coalesce(hr_sub$frac_temp_oob > 0, FALSE)
mask_z   <- rep(FALSE, N_beats); mask_z[150:209] <- TRUE

eval_one_series <- function(sub_id, sig, x, r_ref) {
  rq <- rqa_m2_gap(x, eps_abs = r_ref)
  tibble(
    subject     = sub_id,
    signal      = sig,
    n_valid     = sum(!is.na(x)),
    mean_rr_ms  = mean(x, na.rm = TRUE),
    sdnn_ms     = sd(x, na.rm = TRUE),
    pe_m4_t1    = perm_entropy_gap(x, 4L, 1L),
    pe_m5_t1    = perm_entropy_gap(x, 5L, 1L),
    pe_m5_t2    = perm_entropy_gap(x, 5L, 2L),
    pe_m5_t3    = perm_entropy_gap(x, 5L, 3L),
    samp_en     = sample_entropy_m2_gap(x, r_abs = r_ref),
    rqa_rec     = rq["REC"],
    rqa_det     = rq["DET"]
  )
}

hrv_all <- bind_rows(lapply(names(subjects_list), function(sid) {
  truth <- subjects_list[[sid]]
  r_ref <- 0.2 * sd(truth)
  cor_x <- truth
  if (any(mask_fl)) cor_x[mask_fl] <- truth[max(1L, which(mask_fl)[1] - 1L)]
  cor_x[mask_spk] <- 2500
  cor_x[mask_z]   <- 0
  qc_x <- cor_x; qc_x[mask_fl | mask_spk | mask_z] <- NA_real_
  
  bind_rows(
    eval_one_series(sid, "1_GROUND_TRUTH",       truth, r_ref),
    eval_one_series(sid, "2_CORRUPTED_RAW",      cor_x, r_ref),
    eval_one_series(sid, "3_QC_MASKED_GAPAWARE", qc_x,  r_ref)
  )
}))

write_csv(hrv_all, "data/shortcomm_hrv_subjects_raw.csv")

tab2 <- hrv_all |>
  group_by(signal) |>
  summarise(
    n_subjects = n(),
    across(c(mean_rr_ms, sdnn_ms, pe_m4_t1, pe_m5_t1, pe_m5_t2, pe_m5_t3, samp_en, rqa_rec, rqa_det),
           list(mean = ~round(mean(.x, na.rm = TRUE), 4),
                sd   = ~round(sd(.x, na.rm = TRUE), 4))),
    .groups = "drop"
  )
write_csv(tab2, "data/shortcomm_table2_hrv_transfer.csv")

cat("\n=== PILLAR 2: MULTI-SUBJECT HRV TRANSFER (Mean +/- SD) ===\n")
print(tab2 |> select(signal, n_subjects, mean_rr_ms_mean, sdnn_ms_mean,
                     pe_m5_t1_mean, pe_m5_t2_mean, pe_m5_t3_mean, samp_en_mean, rqa_rec_mean), n = Inf)
message("[OK] Saved Table 1, Table 2, and per-subject HRV CSVs.")