library(fBasics)
library(forecast)
library(fDMA)

rm(list=ls())

options("scipen"=100, "digits"=4)

da = read.table("merged_data.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

ICSA = da$ICSA/1000
UNEMPLOYd = da$UNEMPLOYd
UNEMPLOYd = UNEMPLOYd[-length(UNEMPLOYd)]

ICSAd = diff(ICSA)

arimax = auto.arima(y = ICSAd, xreg = UNEMPLOYd, max.p = 12, max.q = 12, d = 0)
summary(arimax)
confint(arimax)

resArimax = arimax$residuals
BIC(arimax)
pacf(resArimax)

Box.test(resArimax, lag = 12, type = "L", fitdf = 5)

par(mfrow=c(2,1))
Acf(resArimax,lag.max = 24)
Pacf(resArimax,lag.max = 24)
par(mfrow=c(1,1))

# we can ignore the signficant lag 13 because we are forecasting and not doing inference (prof suggestion)

lastUNEMPLOYd = as.numeric(da$UNEMPLOYd[length(da$UNEMPLOYd)])
forecast(arimax, h = 1, xreg = lastUNEMPLOYd)

Box.test(resArimax^2, lag = 12, type = "L") # heterosk.

library(fDMA)
archtest(ICSAd, lag = 12)

# to select the order for ARCH processes:

ar(resArimax^2, bic = T, order.max = 12, method = c("yule-walker", "burg", "ols", "mle", "yw"))$order

Pacf(resArimax^2)

quantile(resArimax, probs = c(0.01, 0.99), na.rm = TRUE)

hist(resArimax, 
     prob = TRUE, 
     main = "Distribuzione dei Residui", 
     xlab = "Residui", 
     col = "lightblue", 
     border = "white",
     xlim = c(-1000, 1000),
     ylim = c(0, 0.0075))

lines(density(resArimax), col = "blue", lwd = 2)
curve(dnorm(x, mean = mean(resArimax), sd = sd(resArimax)), 
      add = TRUE, col = "red", lwd = 2, lty = 2)

library(rugarch)

spec <- ugarchspec(
  variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
  mean.model = list(armaOrder = c(2, 3), include.mean = FALSE, external.regressors=NULL),
  distribution.model = "std",
)

X = as.matrix(UNEMPLOYd)

fit_rugarch <- ugarchfit(spec = spec, data = ICSAd, solver = "hybrid", external.regressors=X)

fit_rugarch

stdArimaGarchRes = residuals(fit_rugarch)/sigma(fit_rugarch)

jarqueberaTest(stdArimaGarchRes) # not normal

plot(fit_rugarch, which = 9)

forecast_obj <- ugarchforecast(fit_rugarch, 
                               n.ahead = 1, 
                               external.forecast = X)

fitted(forecast_obj)
BIC <- -2 * (likelihood(fit_rugarch)) + length(coef(fit_rugarch)) * log(length(fit_rugarch@model$modeldata$data))
