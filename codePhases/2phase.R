library(fBasics)
library(forecast)
library(fDMA)

rm(list=ls())

options("scipen"=100, "digits"=4)

da=read.csv("ICSA.csv",header=T)

ICSA = da$ICSA
ICSA = ICSA/1000

ICSAd = diff(ICSA)

par(mfrow=c(2,1))
Acf(ICSAd,lag.max = 24)
Pacf(ICSAd,lag.max = 24)
par(mfrow=c(1,1))

arima = arima(ICSA, order = c(2,1,3), include.mean = FALSE)
summary(arima)
confint(arima)

resArima = arima$residuals

Box.test(resArima, lag = 12, type = "L", fitdf = 5)

par(mfrow=c(2,1))
Acf(resArima,lag.max = 24)
Pacf(resArima,lag.max = 24)
par(mfrow=c(1,1))

predict(arima)

#######################################

Box.test(resArima^2, lag = 12, type = "L") # heterosk.

library(fDMA)
archtest(ICSAd, lag = 12)

# to select the order for ARCH processes:

ar(resArima^2, bic = T, order.max = 12, method = c("yule-walker", "burg", "ols", "mle", "yw"))$order

Pacf(resArima^2)

# we consider ARIMA(2,1,3)-GARCH(1,1) without mean

quantile(resArima, probs = c(0.01, 0.99), na.rm = TRUE)

hist(resArima, 
     prob = TRUE, 
     col = "lightblue", 
     border = "white",
     xlim = c(-1000, 1000),
     ylim = c(0, 0.02))

lines(density(resArima), col = "blue", lwd = 2)
curve(dnorm(x, mean = mean(resArima), sd = sd(resArima)), 
      add = TRUE, col = "red", lwd = 2, lty = 2)

# residual are gaussian with higher kurtosis

library(rugarch)

spec <- ugarchspec(
  variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
  mean.model = list(armaOrder = c(2, 3), include.mean = FALSE),
  distribution.model = "std",
)

?ugarchspec

fit_rugarch <- ugarchfit(spec = spec, data = ICSAd, solver = "hybrid")

fit_rugarch

stdArimaGarchRes = residuals(fit_rugarch)/sigma(fit_rugarch)

jarqueberaTest(stdArimaGarchRes) # not normal

plot(stdArimaGarchRes, which = 9)