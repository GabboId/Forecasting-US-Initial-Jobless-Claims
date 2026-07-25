library(fBasics)
library(forecast)
library(fDMA)

rm(list=ls())

options("scipen"=100, "digits"=4)

da        <- read.table("tmp.txt", header = TRUE, sep = "\t",
                        stringsAsFactors = FALSE) #merged_data

ICSA      <- diff(da$ICSA / 1000)
UNEMPLOY <- (da$UNEMPLOY/10)[-1]
CCSA  <- diff((da$CCSA / 10000))
SP500 <- diff(log(da$SP500))*1000


datas <- cbind(ICSA, UNEMPLOY, SP500)

cat("============================================================\n")
cat("DIMENSIONI DEL DATASET\n")
cat("============================================================\n")
cat(sprintf("Osservazioni totali : %d\n", nrow(datas)))
cat(sprintf("Variabili           : %d (%s)\n",
            ncol(datas), paste(colnames(datas), collapse = ", ")))

# =============================================================================
# 2. SPLIT 70% TRAIN / 30% TEST
# =============================================================================

n       <- nrow(datas)
n_train <- floor(0.70 * n)
n_test  <- n - n_train
pOrder  <- 6           # lag scelto come nello script originale
k       <- ncol(datas) # numero di variabili

train_data <- datas[1:n_train, ]
test_data  <- datas[(n_train + 1):n, ]

cat(sprintf("Training set        : %d osservazioni (indici 1:%d)\n",
            n_train, n_train))
cat(sprintf("Test set            : %d osservazioni (indici %d:%d)\n",
            n_test, n_train + 1, n))
cat("============================================================\n\n")

# =============================================================================
# 3. STIMA MODELLO SUL TRAINING SET (processo identico all'originale)
#    Passo 1: VAR generale
#    Passo 2: refVAR (soglia 1.96)
#    Passo 3: VAR ristretto con i parametri significativi
# =============================================================================

cat(">>> Stima VAR generale sul training set...\n")
varModel_train <- MTS::VAR(train_data, p = pOrder, include.mean = T)

cat(">>> Selezione parametri significativi con refVAR (thres = 1.96)...\n")
simplifiedVAR_train <- MTS::refVAR(varModel_train, thres = 1.96)

cat(">>> Stima VAR ristretto (fixed) sul training set...\n")
varModel_restricted_train <- MTS::VAR(train_data, p = pOrder,
                                      fixed = simplifiedVAR_train$fixed, include.mean = T)

cat("Modello VAR ristretto stimato. Coefficienti FISSI per tutta la validazione.\n\n")

# --- Struttura delle equazioni (per diagnostica) ---
extract_var_equations <- function(model_fixed,
                                  varnames = colnames(datas), nLags = pOrder) {
  fixed_mat <- t(model_fixed$fixed)
  k <- length(varnames)
  cat("Struttura del VAR ristretto (equazioni):\n")
  for (eq in 1:k) {
    row   <- fixed_mat[eq, ]
    parts <- c()
    for (var in 1:k) {
      col_indices <- sapply(1:pOrder, function(l) (l - 1) * k + var)
      lags_kept   <- which(row[col_indices] == 1)
      if (length(lags_kept) > 0) {
        parts <- c(parts, paste0(varnames[var], " LAG: ",
                                 paste(lags_kept, collapse = ",")))
      } else {
        parts <- c(parts, paste0(varnames[var], " LAG: nessuno"))
      }
    }
    cat(sprintf("  %s = %s\n", varnames[eq], paste(parts, collapse = "; ")))
  }
  cat("\n")
}

extract_var_equations(varModel_restricted_train)

# =============================================================================
# 4. ESTRAZIONE MATRICE DEI COEFFICIENTI
#
# MTS::VAR salva in $Phi una matrice (k x k*p):
#   Phi = [A_1 | A_2 | ... | A_p]
# dove A_l e' la matrice dei coefficienti al lag l (k x k).
#
# Predizione 1-step-ahead:
#   y_hat_t = Phi %*% z
# con z = [y_{t-1}', y_{t-2}', ..., y_{t-p}']'  (vettore k*p x 1,
#          lag 1 per primo)
# =============================================================================

Phi <- varModel_restricted_train$Phi   # (k x k*p), coefficienti fissi

cat(sprintf("Matrice Phi estratta: %d righe x %d colonne\n",
            nrow(Phi), ncol(Phi)))
cat(sprintf("Parametri non-zero  : %d su %d\n\n",
            sum(Phi != 0), length(Phi)))

# =============================================================================
# 5. FUNZIONE DI PREDIZIONE 1-STEP-AHEAD
# =============================================================================

predict_one_step <- function(Phi, history, p, k) {
  # history : matrice (T x k), riga piu' recente = ultima
  # Prende le ultime p righe; le mette in ordine lag-1 primo
  last_p <- tail(history, p)               # (p x k)
  z      <- as.vector(t(last_p[p:1, ]))    # (k*p) — lag 1 per primo
  y_hat  <- as.numeric(Phi %*% z)
  return(y_hat)
}

# =============================================================================
# 6. VALIDAZIONE ROLLING 1-STEP-AHEAD
#
# Ad ogni passo t (t = 1, ..., n_test):
#   a) Si predice y_hat_t usando i coefficienti FISSI e la storia disponibile
#   b) Si confronta con il dato reale y_t
#   c) Il dato reale y_t viene aggiunto alla storia (expanding window)
#   d) Il modello NON viene mai ri-stimato
# =============================================================================

cat("============================================================\n")
cat("VALIDAZIONE ROLLING 1-STEP-AHEAD\n")
cat("============================================================\n")

# Inizializza la storia con il training set
history <- train_data

# Matrici per raccogliere predizioni e valori reali
predictions <- matrix(NA, nrow = n_test, ncol = k)
actuals     <- matrix(NA, nrow = n_test, ncol = k)
colnames(predictions) <- colnames(datas)
colnames(actuals)     <- colnames(datas)

for (i in 1:n_test) {
  
  # --- a) Predizione 1-step-ahead con modello fisso ---
  y_hat <- predict_one_step(Phi, history, pOrder, k)
  predictions[i, ] <- y_hat
  
  # --- b) Dato reale ---
  y_real       <- test_data[i, ]
  actuals[i, ] <- y_real
  
  # --- c) Aggiorna la storia con il dato reale ---
  history <- rbind(history, y_real)
  
  # Progresso ogni 10 passi
  if (i %% 10 == 0 || i == n_test) {
    cat(sprintf("  Step %3d / %3d  |  Predetto: [%7.2f, %7.2f, %7.2f]  |  Reale: [%7.2f, %7.2f, %7.2f]\n",
                i, n_test,
                y_hat[1], y_hat[2], y_hat[3],
                y_real[1], y_real[2], y_real[3]))
  }
}

cat("\nValidazione completata.\n\n")

# =============================================================================
# 7. CALCOLO METRICHE DI ERRORE
# =============================================================================

errors <- predictions - actuals
mae    <- colMeans(abs(errors))
rmse   <- sqrt(colMeans(errors^2))
mape   <- colMeans(abs(errors / actuals) * 100)   # attenzione se actuals ~ 0
bias   <- colMeans(errors)

cat("============================================================\n")
cat("METRICHE DI ERRORE (test set)\n")
cat("============================================================\n")
cat(sprintf("%-15s %10s %10s %10s %10s\n",
            "Variabile", "RMSE", "MAE", "BIAS", "MAPE(%)"))
cat(rep("-", 60), "\n", sep = "")
for (v in 1:k) {
  cat(sprintf("%-15s %10.4f %10.4f %10.4f %10.2f\n",
              colnames(datas)[v], rmse[v], mae[v], bias[v], mape[v]))
}
cat(rep("=", 60), "\n\n", sep = "")

# Confronto con std dev del test set (benchmark naive)
sd_test <- apply(test_data, 2, sd)
cat("Deviazione standard variabili nel test set (benchmark):\n")
for (v in 1:k) {
  ratio <- rmse[v] / sd_test[v]
  cat(sprintf("  %s : SD = %.4f  |  RMSE/SD = %.4f %s\n",
              colnames(datas)[v], sd_test[v], ratio,
              ifelse(ratio < 1, "(modello batte SD)", "(peggio della SD)")))
}

# RMSE finale VAR
cat("\nRMSE VAR:\n")
print(round(rmse, 4))

# =============================================================================
# 8. CONFRONTO VAR vs NAIVE LAG-1 vs AUTO.ARIMA (BIC) — ICSA
#
# Confronti:
#   - Naive lag-1:  y_hat_t = y_{t-1}
#   - auto.arima:   modello stimato sul training set con criterio BIC
# =============================================================================

cat("\n============================================================\n")
cat("CONFRONTO VAR vs NAIVE LAG-1 vs AUTO.ARIMA (BIC) — ICSA\n")
cat("============================================================\n")

icsa_idx <- which(colnames(datas) == "ICSA")

# Serie ICSA completa per costruire il benchmark lag-1
icsa_train  <- train_data[, icsa_idx]
icsa_test   <- test_data[, icsa_idx]

# --- Benchmark naive lag-1: y_hat_t = y_{t-1} ---
# Per il primo punto del test si usa l'ultimo valore osservato nel training set.
lag1_predictions <- c(tail(icsa_train, 1), icsa_test[-length(icsa_test)])
lag1_errors      <- lag1_predictions - icsa_test

rmse_lag1 <- sqrt(mean(lag1_errors^2))
mae_lag1  <- mean(abs(lag1_errors))
bias_lag1 <- mean(lag1_errors)

# --- auto.arima con criterio BIC ---
arima_fit <- forecast::auto.arima(icsa_train,
                                  seasonal = FALSE,
                                  ic = "bic",
                                  stepwise = TRUE,
                                  approximation = FALSE)

arima_fc <- forecast::forecast(arima_fit, h = n_test)
arima_predictions <- as.numeric(arima_fc$mean)
arima_errors      <- arima_predictions - icsa_test

rmse_arima <- sqrt(mean(arima_errors^2))
mae_arima  <- mean(abs(arima_errors))
bias_arima <- mean(arima_errors)

# Metriche VAR per ICSA
rmse_var <- rmse[icsa_idx]
mae_var  <- mae[icsa_idx]
bias_var <- bias[icsa_idx]

cat(sprintf("%-20s %10s %10s %10s\n", "Modello", "RMSE", "MAE", "BIAS"))
cat(rep("-", 52), "\n", sep = "")
cat(sprintf("%-20s %10.4f %10.4f %10.4f\n", "VAR ristretto", rmse_var,  mae_var,  bias_var))
cat(sprintf("%-20s %10.4f %10.4f %10.4f\n", "Naive lag-1",   rmse_lag1, mae_lag1, bias_lag1))
cat(sprintf("%-20s %10.4f %10.4f %10.4f\n", "auto.arima BIC", rmse_arima, mae_arima, bias_arima))
cat(rep("=", 52), "\n", sep = "")
