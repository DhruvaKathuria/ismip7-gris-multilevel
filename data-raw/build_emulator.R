# NOTE: copied from the ice-sheets repo (analysis/ismip7_gsat_brms/12_build_standalone_predictor.R).
# It must be run from the ice-sheets repo root: it needs the brms fit (fit_core_gauss_nogy.rds) and
# predict_greenland_gsat.R there. Copy its three output CSVs (gzip the draws) into inst/extdata/uncalibrated/.

###############################################################
# Builder: export any brms GSAT emulator fit to the CSV files read by predict_greenland_gsat.R
#
#   emulator_basis.csv : GSAT grid + unique basis functions B1..Bn on it (independent of the draws)
#   emulator_map.csv   : unit (emulated run) + attributes, param, basis  (which coefficient x which basis)
#   emulator_draws.csv : posterior draws of every coefficient in the map, converted to mm SLE / yr
#
# Works for Gaussian brms fits whose mean (mu) depends on one continuous covariate (GSAT, possibly
# standardised) through any mix of: population-level terms, s()/t2() smooths, factor smooths
# (s(x, f, bs = "fs")), and group-level terms ((1 | g), (1 + x | g), ...). Because brms models are linear
# in their coefficients, the design columns for each unit on the GSAT grid are taken directly from
# standata(fit, newdata = grid) (i.e. brms / mgcv's own basis), de-duplicated across units, and paired
# with the coefficient they multiply. Distributional parameters (e.g. sigma) are ignored.
# Units = the distinct combinations of the grouping factors in the fit's data (e.g. the 44 runs).
#
# Usage (from the repo root):
#   Rscript analysis/ismip7_gsat_brms/12_build_standalone_predictor.R [--fit=fit_core_gauss_nogy]
#       [--data=core_brms_data.rds] [--out=gsat_ensemble_projection] [--covariate=temp_s]
#       [--grid=0.5,14.5,0.05] [--ndraws=all]
#   --data : rds with $scale (dmass_mean, dmass_sd, temp_mean, temp_sd) and $data (unit attributes);
#            use --data=none if the fit used unscaled GSAT and mm SLE / yr directly
###############################################################
suppressPackageStartupMessages({ library(brms); library(dplyr) })
a <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), a, value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[1]) else default
}
base_dir <- "analysis/ismip7_gsat_brms"
FIT_NAME <- opt("fit", "fit_core_gauss_nogy")
DATA     <- opt("data", "core_brms_data.rds")
OUT      <- file.path(base_dir, opt("out", "gsat_ensemble_projection"))
COV      <- opt("covariate", "temp_s")
GRID     <- as.numeric(strsplit(opt("grid", "0.5,14.5,0.05"), ",")[[1]])
NDRAWS   <- opt("ndraws", "all")
dir.create(OUT, showWarnings = FALSE)

fit <- readRDS(file.path(base_dir, paste0(FIT_NAME, ".rds")))
stopifnot(family(fit)$family == "gaussian", family(fit)$link == "identity")
if (DATA == "none") {
  scl <- list(dmass_mean = 0, dmass_sd = 1, temp_mean = 0, temp_sd = 1); raw <- NULL
} else {
  cd <- readRDS(file.path(base_dir, DATA)); scl <- cd$scale; raw <- cd$data
}
fd <- fit$data
resp <- all.vars(fit$formula$formula)[1]

# ---- units: distinct combinations of all factor columns used by the fit
fac <- names(fd)[vapply(fd, function(x) is.factor(x) || is.character(x), TRUE)]
units <- unique(fd[, fac, drop = FALSE]); units <- units[do.call(order, units), , drop = FALSE]
units$unit <- if (length(fac)) do.call(paste, c(units[fac], sep = " | ")) else "all"
if (!is.null(raw)) {                                     # extra attributes constant within unit (e.g. GCM)
  cand <- setdiff(names(raw)[vapply(raw, function(x) is.factor(x) || is.character(x), TRUE)], fac)
  for (cc in cand) {
    tab <- unique(raw[, c(fac, cc)])
    if (nrow(tab) == nrow(units)) units <- merge(units, tab, by = fac, sort = FALSE)
  }
  units <- units[do.call(order, units[fac]), , drop = FALSE]
}

# ---- design matrices on the grid for every unit (brms / mgcv basis)
T_grid <- round(seq(GRID[1], GRID[2], by = GRID[3]), 6)
nd <- units[rep(seq_len(nrow(units)), each = length(T_grid)), fac, drop = FALSE]
nd$gsat <- rep(T_grid, nrow(units)); nd$unit <- rep(units$unit, each = length(T_grid))
nd[[COV]] <- (nd$gsat - scl$temp_mean) / scl$temp_sd
nd[[resp]] <- 0
sdat <- standata(fit, newdata = nd)
v <- variables(fit)
dps <- setdiff(names(brms:::brmsterms(fit$formula)$dpars), "mu")
not_dpar <- function(x) if (length(dps)) x[!grepl(paste0("^(b|bs|s)_(", paste(dps, collapse = "|"), ")_"), x)] else x

terms <- list()                                          # each: matrix + coefficient name per column/row
X <- sdat$X
if (!is.null(X) && ncol(X)) terms$X <- list(M = X, par = paste0("b_", colnames(X)))
if (!is.null(sdat$Xs) && ncol(sdat$Xs)) {
  bs <- not_dpar(grep("^bs_", v, value = TRUE)); stopifnot(length(bs) == ncol(sdat$Xs))
  terms$Xs <- list(M = sdat$Xs, par = bs)
}
zs_names <- grep("^Zs_[0-9]+_[0-9]+$", names(sdat), value = TRUE)
if (length(zs_names)) {
  ij <- do.call(rbind, lapply(strsplit(sub("^Zs_", "", zs_names), "_"), as.integer))
  zs_names <- zs_names[order(ij[, 1], ij[, 2])]
  s_pref <- unique(sub("\\[.*", "", not_dpar(grep("^s_", v, value = TRUE))))
  stopifnot(length(s_pref) == length(zs_names))
  for (k in seq_along(zs_names)) {
    M <- sdat[[zs_names[k]]]; stopifnot(ncol(M) == length(grep(paste0("^", s_pref[k], "\\["), v)))
    terms[[zs_names[k]]] <- list(M = M, par = paste0(s_pref[k], "[", seq_len(ncol(M)), "]"))
  }
}
re <- fit$ranef; re <- re[re$dpar == "" & re$nlpar == "", ]
for (id in unique(re$id)) {
  rr <- re[re$id == id, ]; grp <- rr$group[1]
  lev <- dimnames(ranef(fit, groups = grp)[[grp]])[[1]]
  J <- sdat[[paste0("J_", id)]]
  for (q in seq_len(nrow(rr))) {
    pn <- paste0("r_", grp, "[", gsub(" ", ".", lev), ",", rr$coef[q], "]")
    stopifnot(all(pn %in% v))
    terms[[paste0("Z_", id, "_", rr$cn[q])]] <- list(M = matrix(sdat[[paste0("Z_", id, "_", rr$cn[q])]]),
                                                     par_row = pn[J])
  }
}

# ---- per unit: non-zero design columns -> (param, basis); de-duplicate basis functions
basis_env <- new.env(); basis_list <- list(); map <- list()
add_basis <- function(vec) {
  key <- paste(signif(vec, 10), collapse = ",")
  if (is.null(basis_env[[key]])) { basis_list[[length(basis_list) + 1]] <<- vec; basis_env[[key]] <- paste0("B", length(basis_list)) }
  basis_env[[key]]
}
for (u in units$unit) {
  ru <- which(nd$unit == u)
  for (tm in terms) {
    for (c in seq_len(ncol(tm$M))) {
      vec <- tm$M[ru, c]
      if (all(vec == 0)) next
      par <- if (!is.null(tm$par_row)) unique(tm$par_row[ru]) else tm$par[c]
      stopifnot(length(par) == 1)
      map[[length(map) + 1]] <- data.frame(unit = u, param = par, basis = add_basis(vec))
    }
  }
}
map <- do.call(rbind, map)
dup <- duplicated(map[, c("unit", "param")]); stopifnot(!any(dup))
basis <- data.frame(gsat = T_grid, setNames(as.data.frame(do.call(cbind, basis_list)), paste0("B", seq_along(basis_list))))
map <- merge(units[, c("unit", setdiff(names(units), c("unit", fac)), fac)], map, by = "unit", sort = FALSE)
map <- map[order(match(map$unit, units$unit)), ]

# ---- draws, in mm SLE / yr: rate = dmass_mean + dmass_sd * mu  (intercept basis must be the constant 1)
pars <- unique(map$param)
stopifnot("b_Intercept" %in% pars,
          all(vapply(split(map, map$unit), function(m) any(m$param == "b_Intercept" &
              vapply(m$basis, function(b) all(basis[[b]] == 1), TRUE)), TRUE)))
dr <- as_draws_df(fit)
ids <- if (NDRAWS == "all") seq_len(nrow(dr)) else sort(sample(nrow(dr), as.integer(NDRAWS)))
theta <- as.matrix(as.data.frame(dr)[ids, pars]) * scl$dmass_sd
theta[, "b_Intercept"] <- theta[, "b_Intercept"] + scl$dmass_mean
draws <- data.frame(draw = seq_along(ids), signif(theta, 8), check.names = FALSE)

write.csv(data.frame(lapply(basis, signif, 10)), file.path(OUT, "emulator_basis.csv"), row.names = FALSE)
write.csv(map, file.path(OUT, "emulator_map.csv"), row.names = FALSE)
write.csv(draws, file.path(OUT, "emulator_draws.csv"), row.names = FALSE)
cat(sprintf("fit %s: %d units, %d basis functions on %d GSAT values, %d coefficients x %d draws -> %s\n",
            FIT_NAME, nrow(units), ncol(basis) - 1, nrow(basis), length(pars), nrow(draws), OUT))

# ---- check the standalone predictor against brms at off-grid GSAT values
source(file.path(OUT, "predict_greenland_gsat.R"))
emu <- load_emulator(OUT)
set.seed(1); k <- sort(sample(length(ids), 10))   # posterior_epred returns draws sorted
tt <- runif(200, min(T_grid), max(T_grid))
chk <- units[rep(seq_len(nrow(units)), each = length(tt)), fac, drop = FALSE]
chk$unit <- rep(units$unit, each = length(tt)); chk$gsat <- rep(tt, nrow(units))
chk[[COV]] <- (chk$gsat - scl$temp_mean) / scl$temp_sd
ep <- posterior_epred(fit, chk, draw_ids = ids[k]) * scl$dmass_sd + scl$dmass_mean
w <- interp_weights(emu$gsat, chk$gsat); ui <- match(chk$unit, emu$units)
err <- sapply(seq_along(k), function(i) {
  cur <- emulator_curves(emu, k[i])
  max(abs((1 - w$w) * cur[cbind(w$i, ui)] + w$w * cur[cbind(w$i + 1, ui)] - ep[i, ]))
})
cat(sprintf("check vs brms posterior_epred (%d draws x %d points): max |error| = %.2e mm SLE/yr\n",
            length(k), nrow(chk), max(err)))
