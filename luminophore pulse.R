################################################################################
### Luminophoren-Pulse: diffusives und non-lokale (CTRW) Modelle an Profile fitten
###
### Modelle
###   diffusiv : Db
###   CTRW "A": Gauss-Sprungweiten (burrowing bivalve)   -> sl, wt
###   CTRW "B": Gauss + weite Sprünge (deposit feeding)  -> sl (= sigma_B), wt, p, l_jump
###              (Meysman et al. 2008)
###              l_jump wird nicht direkt gefittet, sondern über delta >= 0:
###              l_jump = sl * (2 + delta)  =>  l_jump >= 2 * sl (Komponenten getrennt,
###              Verteilung praktisch normiert, Näherungsformel für Db gültig)
###
################################################################################

library(FME)
library(deSolve)
library(readODS)
library(dplyr)
load("pulse.RData")

# ---- Einstellungen -----------------------------------------------------------

model_depth   <- 15                           # Profiltiefe in cm
days          <- 14                           # Inkubationszeit (Tage)
dx            <- 0.1                          # Schichtdicke im Modell (cm)
slicenumber   <- round(model_depth / dx)      # Modellschichten (round: Gleitkommafehler vermeiden)
cakethickness <- 0.1                          # Dicke der initialen Tracerschicht (cm)
cakeslices    <- round(cakethickness / dx)

# CTRW Modelle
nl_models <- c("A", "B")

# Fitgrenzen. Db in cm^2/Jahr, Längen in cm, Zeiten in Tagen.
db_min_year <- 0.001
db_max_year <- 100
sl_min      <- dx           # Untergrenze sl (cm)
sl_max      <- 2            # Obergrenze sl (cm)
wt_min      <- 1/24/6       # Untergrenze wt (Tage)
wt_max      <- 365          # Obergrenze wt (Tage)
p_min       <- 0.01         # Anteil weiter Sprünge (nur "B")
p_max       <- 1

# Weite Sprünge (nur "B"): gefittet wird delta, l_jump = sl * (2 + delta) >= 2 * sl.
delta_min   <- 0
delta_max   <- 2
delta_start <- 1

# Startwerte: alle Kombinationen von sl und wt werden gefittet (2 x 3 = 6 Läufe je Modell),
# der Lauf mit der kleinsten SSR wird behalten.
db_start    <- 1              # cm2/yr
sl_starts   <- c(0.3, 2)      # cm
wt_starts   <- c(1, 20, 100)  # Tage
p_start     <- 0.5

# Plot
xlim_plot  <- c(0, 5)         # % luminophores
ytick_step <- 2               # y-Achsenbeschriftung
pdf_file   <- "plots.pdf"
ods_file   <- "results.ods"

db_min <- db_min_year / 365   # intern cm^2/Tag
db_max <- db_max_year / 365

# ---- Daten einlesen ----------------------------------------------------------

data <- readRDS("luminophore.RDS")

profilenames <- as.vector(unique(data$profile))
corenames    <- as.vector(unique(data$corename))

results <- vector("list", length(corenames))
names(results) <- corenames

pdf(pdf_file, width = 8.3, height = 11.7)
par(mfrow = c(2, 2))

# ---- Schleife über Profile ---------------------------------------------------

for (core in corenames) {

  cat(core, "\n")

  res <- tryCatch({

    # alle Tiefen des Profils verwenden
    dataframe <- subset(data, corename == core)
    dataframe <- dataframe[order(dataframe$depth), ]

    datalimits    <- sort(unique(c(dataframe$start, dataframe$end)))   # Schichtgrenzen der Messung
    datamidpoints <- midpoints(datalimits)
    dataprofile   <- dataframe$`RFU-blank_max`

    # Konsistenzprüfungen
    if (length(datalimits) != nrow(dataframe) + 1)
      warning("Lücken oder Überlappungen zwischen den Messschichten in ", core)
    if (max(datalimits) > model_depth)
      stop("Messprofil (", max(datalimits), " cm) tiefer als Modell (", model_depth, " cm)")

    dataprofileframe <- data.frame(depth = datamidpoints, concentration = dataprofile)

    initprofile   <- initialprofile(dataprofile, datalimits, slicenumber, dx, cakethickness)

    # Anfangskonzentration der obersten Schicht (Normierung für den Plot in % luminophores)
    C0 <- initprofile[1]

    initlimits    <- seq(0, model_depth, by = dx)
    initmidpoints <- midpoints(initlimits)

    # Kontext für die Kostenfunktionen
    ctx <- list(initprofile = initprofile, datalimits = datalimits,
                datamidpoints = datamidpoints, obs = dataprofileframe,
                slicenumber = slicenumber, dx = dx, days = days)
    n <- nrow(dataprofileframe)                                  # Anzahl Messtiefen (für AIC)

    # diffusives Modell
    fit_d      <- fit_diffusive(ctx)
    fitdb      <- exp(fit_d$par[1])                        # cm^2/Tag
    final_diff <- diffusive(c(0, days), initprofile, list(db = fitdb, dx = dx))

    # non-lokale Modelle (ein fehlgeschlagener Fit bricht das Profil nicht ab)
    fits   <- list()
    finals <- list()
    for (m in nl_models) {
      fits[[m]] <- tryCatch(fit_nonlocal(ctx, m), error = function(e) {
        message("  ", conditionMessage(e), " (", core, ")")
        NULL
      })
      if (!is.null(fits[[m]])) {
        pars <- unname(fits[[m]]$par)                          # physikalische Parameter
        finals[[m]] <- nonlocal_ctrw(c(0, days), initprofile, dx, wt = pars[2],
                                     kernel = make_kernel(m, pars))[2, 2:(slicenumber + 1)]
      }
    }

    # Ergebniszeile
    aic_all  <- c(diff = aic(fit_d$ssr, n, 1))
    aicc_all <- c(diff = aicc(fit_d$ssr, n, 1))
    row <- list(corename = core, n_depths = n,
                diff_db_cm2_yr = fitdb * 365, diff_ssr = fit_d$ssr,
                diff_aic = aic_all[["diff"]], diff_aicc = aicc_all[["diff"]],
                diff_at_bound = at_bound(fitdb, list(lower = db_min, upper = db_max)))
    for (m in nl_models) {
      r   <- nl_row(m, fits[[m]], n)
      row <- c(row, r)
      aic_all[m]  <- r[[paste0(m, "_aic")]]
      aicc_all[m] <- r[[paste0(m, "_aicc")]]
    }
    row$best_model <- pick_best(aicc_all, aic_all)

    list(row = row,
         plotdata = list(dataprofile = dataprofile, datamidpoints = datamidpoints,
                         depth = initmidpoints,
                         diff = final_diff[2, 2:(slicenumber + 1)], fitdb = fitdb,
                         nl = finals,
                         nldb = sapply(names(finals), function(m) nl_db(m, fits[[m]]$par))))

  }, error = function(e) {
    message("  Fehler bei ", core, ": ", conditionMessage(e))
    NULL
  })

  results[[core]] <- res

  # ---- Plot (Modelllinien bis zur Modelltiefe) -------------------------------
  if (!is.null(res)) {
    pd <- res$plotdata
    par(lwd = 1, cex = 1, cex.lab = 1, cex.axis = 1, mar = c(5, 4, 2, 2))

    # Tiefe nach unten (ylim umgekehrt), y-Achse manuell in Zweierschritten
    plot(pd$dataprofile*100/C0, pd$datamidpoints,
         xlab = "% luminophores", ylab = "depth in cm",
         pch = 4, xlim = xlim_plot, ylim = c(model_depth, 0),
         yaxt = "n", bty = "o")
    axis(2, at = seq(0, model_depth, by = ytick_step), las = 1)
    title(main = dataframe$corename[1], line = 1)

    leg   <- list("observed data")
    lty_v <- NA
    pch_v <- 4

    lines(pd$diff*100/C0, pd$depth, lty = 1)
    leg[[length(leg) + 1]] <- bquote("diffusive " * D[b] * " = " * .(signif(pd$fitdb * 365, 3)))
    lty_v <- c(lty_v, 1); pch_v <- c(pch_v, NA)

    nl_lty <- c(A = 2, B = 3)
    for (m in names(pd$nl)) {
      lines(pd$nl[[m]]*100/C0, pd$depth, lty = nl_lty[[m]])
      leg[[length(leg) + 1]] <- bquote("CTRW-" * .(m) * " " * D[b] * " = " *
                                         .(signif(pd$nldb[[m]] * 365, 3)))
      lty_v <- c(lty_v, nl_lty[[m]]); pch_v <- c(pch_v, NA)
    }

    legend("bottomright", legend = as.expression(leg), lty = lty_v, pch = pch_v, bty = "n")
  }
}

dev.off()

# ---- Ergebnistabelle ---------------------------------------------------------
# Spalten: diff_* (diffusiv), A_* und B_* (CTRW) mit Db in cm^2/Jahr, Parametern,
# SSR, AIC, AICc und at_bound, dazu best_model (kleinstes AICc, sonst AIC).

rows <- lapply(results, function(r) if (is.null(r)) NULL else as.data.frame(r$row, stringsAsFactors = FALSE))
allresults <- do.call(rbind, rows)

print(allresults)
write_ods(allresults, path = "results now.ods")

# Hinweis:
# - Db für "B" ist die Näherung (sl^2 + p * l_jump^2) / (2 wt); sie ist wegen l_jump >= 2 sl gültig.
