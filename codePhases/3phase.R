library(fBasics)
library(forecast)
library(fDMA)

rm(list=ls())

options("scipen"=100, "digits"=4)

da=read.csv("ICSA.csv",header=T)

ICSA = da$ICSA

ICSAd = diff(ICSA)

par(mfrow=c(2,1))
Acf(ICSAd,lag.max = 24)
Pacf(ICSAd,lag.max = 24)
par(mfrow=c(1,1))

arima = arima(ICSA, order = c(2,1,3), include.mean = FALSE)
summary(arima)
confint(arima)
BIC(arima)

resArima = arima$residuals

Box.test(resArima, lag = 12, type = "L", fitdf = 5)

par(mfrow=c(2,1))
Acf(resArima,lag.max = 24)
Pacf(resArima,lag.max = 24)
par(mfrow=c(1,1))

fixed_vector = rep(NA, 13 + 3)
fixed_vector[c(3, 4, 5, 6, 7, 8, 9, 10, 11, 12)] <- 0

arimaADJ = arima(ICSA, order = c(13,1,3), fixed = fixed_vector)

confint(arimaADJ)
BIC(arimaADJ)

resArimaADJ = arimaADJ$residuals

Box.test(resArimaADJ, lag = 20, type = "L", fitdf = 5)

par(mfrow=c(2,1))
Acf(resArimaADJ,lag.max = 24)
Pacf(resArimaADJ,lag.max = 24)
par(mfrow=c(1,1))

predict(arimaADJ)

#######################################

Box.test(resArimaADJ^2, lag = 12, type = "L") # heterosk.

library(fDMA)
archtest(ICSAd, lag = 12)

# to select the order for ARCH processes:

ar(resArimaADJ^2, bic = T, order.max = 12,    method = c("yule-walker", "burg", "ols", "mle", "yw"))$order

Pacf(resArimaADJ^2)

# we consider ARIMA(13,1,3)-GARCH(1) without mean

quantile(resArimaADJ, probs = c(0.01, 0.99), na.rm = TRUE)

hist(resArimaADJ, 
     prob = TRUE, 
     main = "Distribuzione dei Residui", 
     xlab = "Residui", 
     col = "lightblue", 
     border = "white",
     xlim = c(-100000, 100000),
     ylim = c(0, 0.000025))

lines(density(resArimaADJ), col = "blue", lwd = 2)
curve(dnorm(x, mean = mean(resArimaADJ), sd = sd(resArimaADJ)), 
      add = TRUE, col = "red", lwd = 2, lty = 2)

# residual are gaussian with higher kurtosis

library(rugarch)

spec <- ugarchspec(
  variance.model = list(model = "sGARCH", garchOrder = c(1, 0)),
  mean.model = list(armaOrder = c(13, 3), include.mean = FALSE),
  distribution.model = "ged",
)

fixed_params <- list()
for (i in 4:12) {
  fixed_params[paste0("ar", i)] <- 0
}

fit_rugarch <- ugarchfit(spec = spec, data = ICSAd, fixed.pars = fixed_params)

fit_rugarch
