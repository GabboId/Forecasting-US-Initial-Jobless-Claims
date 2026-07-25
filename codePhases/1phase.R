options("scipen"=100, "digits"=4)

library(stats)
library(tseries)
library(moments)
library(desk)
library(lmtest)
library(fBasics)
library(forecast)

getwd()
setwd("/Users/andrea/Desktop/PROGETTO ECON")
dat = read.csv("ICSA.csv", header=T, sep = ",")
dat

dat$ICSA1 = dat$ICSA/1000
plot(dat$ICSA, type = "l")


data= arima(dat$ICSA, order=c(0,0,0), include.mean = TRUE)
par(mfcol=c(1,2))
acf(data$residuals)
pacf(data$residuals)
par(mfcol=c(1,1))

mod1= arima(dat$ICSA, order=c(1,0,3), include.mean = TRUE)

par(mfcol=c(1,2))
acf(mod1$residuals)
pacf(mod1$residuals)
par(mfcol=c(1,1))

Box.test(mod1$residuals,lag = 12) 

previsione = forecast(mod1, h=1)
previsione
