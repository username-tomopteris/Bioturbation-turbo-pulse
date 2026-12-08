################################################################################
### Chlorophyll-Profile im Steady State: diffusive und non-lokale (CTRW) Modelle fitten
###
### Gleichung (Steady State, dC/dt = 0):
###   diffusiv : 0 = Db d2C/dz2 - k C + Q          (Q = flux, in die obersten Schichten)
###   CTRW     : 0 = T C - k C + Q                  (T = Übergangsmatrix aus der Sprungweitenverteilung)
### k und flux sind vorgegeben (aus Daten), gefittet werden nur Db bzw. die Sprungparameter.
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
library(rootSolve)
library(readODS)
library(dplyr)
library(grDevices)
library(plotrix)
load("steady state.RData")

# ---- Einstellungen -----------------------------------------------------------

model_depth   <- 15                           # Profiltiefe in cm
dx            <- 0.1                          # Schichtdicke im Modell (cm)
slicenumber   <- round(model_depth / dx)      # Modellschichten
days          <- NULL                         # NULL = steady state

adv.rate <- 5/365                           # Advektionsrate in cm/day
fluxintroduction <- dx

# CTRW Modelle
nl_models <- c("A", "B")

# Fitgrenzen. Db in cm^2/Jahr, Längen in cm, Zeiten in Tagen.
db_min_year <- 0.001
db_max_year <- 100
sl_min      <- dx           # Untergrenze sl (cm)
sl_max      <- 2            # Obergrenze sl (cm)
wt_min      <- 0.1          # Untergrenze wt (Tage)
wt_max      <- 365          # Obergrenze wt (Tage)
p_min       <- 0.01         # Anteil weiter Sprünge (nur "B")
p_max       <- 1

# Weite Sprünge (nur "B"): gefittet wird delta, l_jump = sl * (2 + delta) >= 2 * sl.
delta_min   <- 0
delta_max   <- 2
delta_start <- 1

# Startwerte: alle Kombinationen von sl und wt werden gefittet (2 x 3 = 6 Läufe je Modell),
# der Lauf mit der kleinsten SSR wird behalten.
db_start    <- 1                 # Startwert diffusives Db, cm2/yr
sl_starts   <- c(0.3, 1)         # cm
wt_starts   <- c(5, 20, 100)     # Tage
p_start     <- 0.5

# Plot
xlim_plot  <- c(0, 1)         # x-Achse
ytick_step <- 5               # y-Achsenbeschriftung
pdf_file   <- "plots.pdf"
ods_file   <- "results.ods"

db_min <- db_min_year / 365   # intern cm^2/Tag
db_max <- db_max_year / 365

# ---- Daten einlesen ----------------------------------------------------------

data <- readRDS("chlorophyll.RDS")
profilenames <- as.vector(unique(data$profile))
corenames    <- as.vector(unique(data$corename))

results <- vector("list", length(corenames))
names(results) <- corenames

pdf(pdf_file, width = 8.3, height = 5.5)
par(mfrow = c(2, 2))
pos <- "topleft"

# ---- Schleife über Profile ---------------------------------------------------

for (core in corenames) {

  if (pos == "topleft") {
    par(mar = c(4, 4, 2, 2))
    lab_x <- ""
    lab_y <- "depth (cm)"
    p_next <- "topright"
  }
  
  if (pos == "topright") {
    par(mar = c(4, 4, 2, 2))
    lab_x <- ""
    lab_y <- ""
    p_next <- "bottomleft"
  }
    
    if (pos == "bottomleft") {
      par(mar = c(5, 4, 1, 2))
      lab_x <- expression("chlorophyll " * italic(a) * " (µg/g)")
      lab_y <- "depth (cm)"
      p_next <- "bottomright"
    }
    
    if (pos == "bottomright") {
      par(mar = c(5, 4, 1, 2))
      lab_x <- expression("chlorophyll " * italic(a) * " (µg/g)")
      lab_y <- ""
      p_next <- "topleft"
    }
  
  cat(core, "\n")

  res <- tryCatch({

    # alle Tiefen des Profils verwenden
    dataframe <- subset(data, corename == core)
    dataframe <- dataframe[order(dataframe$depth), ]

    datalimits    <- sort(unique(c(dataframe$start, dataframe$end)))   # Schichtgrenzen der Messung
    datamidpoints <- midpoints(datalimits)
    dataprofile   <- dataframe$chl.DW*100

    # Konsistenzprüfungen
    if (length(datalimits) != nrow(dataframe) + 1)
      warning("Lücken oder Überlappungen zwischen den Messschichten in ", core)
    if (max(datalimits) > model_depth)
      stop("Messprofil (", max(datalimits), " cm) tiefer als Modell (", model_depth, " cm)")

    dataprofileframe <- data.frame(depth = datamidpoints, concentration = dataprofile)

    # Startprofil: im Steady State nur Startwert für den Solver, ohne Einfluss auf das Ergebnis
    initprof <- c(1, rep(0, slicenumber-1))

    # Kontext für die Kostenfunktionen. k = Abbaurate (muss > 0 sein), flux = sed.rate * chl der obersten Schicht
    ctx <- list(datalimits = datalimits, initprofile = initprof,
                datamidpoints = datamidpoints, obs = dataprofileframe,
                slicenumber = slicenumber, dx = dx, days = days, k = -dataframe$dpd[1],
                flux = adv.rate*dataframe$chl.DW[1]*100, fluxintroduction = fluxintroduction)
    if (!is.finite(ctx$k) || ctx$k <= 0)
      stop("Abbaurate k muss > 0 sein (k = ", ctx$k, "); Vorzeichen von dpd prüfen")
    n <- nrow(dataprofileframe)                                  # Anzahl Messtiefen (für AIC)

    # diffusives Modell
    fit_d      <- fit_diffusive(ctx)
    fitdb      <- exp(fit_d$par[1])                        # cm^2/Tag
    final_diff <- diffusive(c(0), initprof,
                            list(db = fitdb, dx = dx, k = ctx$k,
                                 flux = ctx$flux,
                                 fluxintroduction = ctx$fluxintroduction))

    # CTRW Modelle
    fits   <- list()
    finals <- list()
    for (m in nl_models) {
      fits[[m]] <- tryCatch(fit_nonlocal(ctx, m), error = function(e) {
        message("  ", conditionMessage(e), " (", core, ")")
        NULL
      })
      if (!is.null(fits[[m]])) {
        pars <- unname(fits[[m]]$par)                          # physikalische Parameter (vorher "par")
        finals[[m]] <- nonlocal_steady(ctx$slicenumber, ctx$dx, wt = pars[2],
                                       kernel = make_kernel(m, pars),
                                       k = ctx$k, flux = ctx$flux,
                                       fluxintroduction = ctx$fluxintroduction)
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
                         depth = seq(dx/2, model_depth-dx/2, dx),
                         diff = final_diff, fitdb = fitdb,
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
    par(lwd = 1, cex = 1, cex.lab = 1, cex.axis = 1)

    # Tiefe nach unten (ylim umgekehrt), y-Achse manuell mit Abstand ytick_step
    plot(pd$dataprofile/100, pd$datamidpoints,
         xlab = lab_x, ylab = lab_y,
         pch = 4, xlim = xlim_plot, ylim = c(model_depth, 0),
         yaxt = "n", bty = "o", main = "")
    axis(2, at = seq(0, model_depth, by = ytick_step), las = 1)

    lines(pd$diff/100, pd$depth, lty = 1)
    a <- bquote("diffusive " * italic(D[b]) * " = " * .(signif(pd$fitdb * 365, 3)))

    lines(pd$nl[["A"]]/100, pd$depth, lty = 2)
    b <- bquote("CTRW-A" * " " * italic(D[b]) * " = " *
                  .(signif(pd$nldb[["A"]] * 365, 3)))
    
    lines(pd$nl[["B"]]/100, pd$depth, lty = 3)
    c <- bquote("CTRW-B" * " " * italic(D[b]) * " = " *
                  .(signif(pd$nldb[["B"]] * 365, 3)))

    legend("bottomright", legend = c(core, "", a, b, c),
           bty = "n", cex = 1, text.width = NA)
  }
  
  pos <- p_next
}

dev.off()

# ---- Ergebnistabelle ---------------------------------------------------------
# Spalten: diff_* (diffusiv), A_* und B_* (CTRW) mit Db in cm^2/Jahr, Parametern,
# SSR, AIC, AICc und at_bound, dazu best_model (kleinstes AICc, sonst AIC).

rows <- lapply(results, function(r) if (is.null(r)) NULL else as.data.frame(r$row, stringsAsFactors = FALSE))
allresults <- do.call(rbind, rows)

print(allresults)
write_ods(allresults, ods_file)

# Hinweise:
# - Db für "B" ist die Näherung (sl^2 + p * l_jump^2) / (2 wt); sie ist wegen l_jump >= 2 sl gültig.
# - Im Steady State sind k und flux vorgegeben
