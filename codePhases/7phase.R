library(fBasics)
library(forecast)
library(fDMA)

rm(list=ls())

options("scipen"=100, "digits"=4)

da        <- read.table("tmp.txt", header = TRUE, sep = "\t",
                        stringsAsFactors = FALSE)

ICSA      <- diff(da$ICSA/1000)
UNEMPLOY <- (da$UNEMPLOY/10)[-1]
CCSA  <- diff((da$CCSA / 10000))
SP500 <- diff(log(da$SP500))*1000

datas = cbind(ICSA,SP500,UNEMPLOY)

require(MTS)

mq(datas, lag = 10, adj = 0) #there are cross correlation

library(vars)

VARselect(datas, lag.max = 20, type = "const")

pOrder = 6

varModel <- MTS::VAR(datas, p = pOrder, include.mean = T)

simplifiedVAR <- MTS::refVAR(varModel, thres = 1.64)

varModel_restricted <- MTS::VAR(datas, p = pOrder, fixed = simplifiedVAR$fixed, include.mean = T)

# ristimo il modello utilizzando la libreria vars dato che mi serve per la granger casuality

varModel_vars <- vars::VAR(datas, p = pOrder, type = "const")

varModel_vars_restricted <- vars::restrict(varModel_vars, thresh = 1.64)

summary(varModel_vars_restricted)


library(car)

icsa_eq <- varModel_vars_restricted$varresult$ICSA

coef_names <- names(coef(icsa_eq))

unemploy_lags <- grep("^UNEMPLOY\\.l", coef_names, value = TRUE)
sp500_lags <- grep("^SP500\\.l", coef_names, value = TRUE)
#ccsa_lags <- grep("^CCSA\\.l", coef_names, value = TRUE)
linearHypothesis(icsa_eq, paste0(unemploy_lags, " = 0"))
linearHypothesis(icsa_eq, paste0(sp500_lags, " = 0"))
#linearHypothesis(icsa_eq, paste0(ccsa_lags, " = 0"))





res = cbind(varModel_vars_restricted$varresult$ICSA$residuals,varModel_vars_restricted$varresult$UNEMPLOY$residuals, 
            varModel_vars_restricted$varresult$SP500$residuals)

myAdj <- round(mean(c(
  length(varModel_vars_restricted$varresult$ICSA$coefficients),
  length(varModel_vars_restricted$varresult$CCSA$coefficients),
  length(varModel_vars_restricted$varresult$UNEMPLOY$coefficients)
)))

mq(res, adj=myAdj, lag = 24) # cross-correlation from lag 3

Box.test(varModel_vars_restricted$varresult$ICSA$residuals,type="Ljung",lag=20, fitdf = myAdj)

pacf(varModel_vars_restricted$varresult$ICSA$residuals)

#ir = vars::irf(varModel_vars_restricted,n.ahead = 20)
#plot(ir, lwd = 2)

vd = fevd(varModel_vars_restricted,n.ahead = 40)
plot(vd)

forecast_restricted = VARpred(varModel_restricted,10)
forecast_general = VARpred(varModel,10)

sqrt(apply(datas,2,var)) # 17.42    24.03    21.34

forecast_restricted$se.err
forecast_general$se.err

forecast_restricted$pred[1,1]

MarchTest(datas, lag=10)

library(rmgarch)

# Assicuriamoci che i residui siano in una matrice numerica pulita
# Usiamo i residui del modello VAR ristretto (varModel_vars_restricted)
res_mat <- as.matrix(res)
colnames(res_mat) <- c("ICSA", "SP500", "UNEMPLOY")

# Definizione delle specifiche univariate (GARCH 1,1)
uspec <- ugarchspec(
  mean.model     = list(armaOrder = c(0, 0), include.mean = FALSE),
  variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
  distribution.model = "norm"
)

# Definizione della specifica DCC
spec_dcc <- dccspec(
  uspec = multispec(replicate(3, uspec)), 
  dccOrder = c(1, 1), 
  distribution = "mvnorm"
)

# Fit del modello DCC sui residui del VAR
# Questo modella la correlazione dinamica tra gli shock delle variabili
fit_dcc <- dccfit(spec_dcc, data = res_mat)

print(fit_dcc)

pred_var_1 <- VARpred(varModel_restricted, 1)
mean_t1 <- pred_var_1$pred[1]

forecast_dcc_1 <- dccforecast(fit_dcc, n.ahead = 1)
sigma_t1 <- sigma(forecast_dcc_1)[1]

sigma_t1
