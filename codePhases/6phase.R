library(fBasics)
library(forecast)
library(fDMA)

rm(list=ls())

options("scipen"=100, "digits"=4)

da        <- read.table("merged_data_original6.txt", header = TRUE, sep = "\t",
                        stringsAsFactors = FALSE)

ICSA      <- diff(da$ICSA / 1000)
UNEMPLOY <- (da$UNEMPLOY/10)[-1]
CCSA  <- diff((da$CCSA / 10000))
#SP500 <- diff(log(da$SP500))*1000

datas = cbind(ICSA, CCSA, UNEMPLOY)

require(MTS)

mq(datas, lag = 10, adj = 0) #there are cross correlation

library(vars)

VARselect(datas, lag.max = 30, type = "none")

pOrder = 19

varModel <- MTS::VAR(datas, p = pOrder, include.mean = F)

simplifiedVAR <- MTS::refVAR(varModel, thres = 1.96)

varModel_restricted <- MTS::VAR(datas, p = pOrder, fixed = simplifiedVAR$fixed, include.mean = F)

# ristimo il modello utilizzando la libreria vars dato che mi serve per la granger casuality

varModel_vars <- vars::VAR(datas, p = pOrder, type = "const")

varModel_vars_restricted <- vars::restrict(varModel_vars, thresh = 1.96)

summary(varModel_vars_restricted) #22 parametri


res = cbind(varModel_vars_restricted$varresult$ICSA$residuals,varModel_vars_restricted$varresult$CCSA$residuals, 
            varModel_vars_restricted$varresult$UNEMPLOY$residuals)

library(MTS)

adj <- round(mean(c(
  length(varModel_vars_restricted$varresult$ICSA$coefficients),
  length(varModel_vars_restricted$varresult$CCSA$coefficients),
  length(varModel_vars_restricted$varresult$UNEMPLOY$coefficients)
)))

mq(res, adj=adj, lag = 24) # cross-correlation from lag 5
pacf(varModel_vars_restricted$varresult$ICSA$residuals)


#ir = vars::irf(varModel_vars_restricted,n.ahead = 20)
#plot(ir, lwd = 2)

vd = fevd(varModel_vars_restricted,n.ahead = 40)
plot(vd)

forecast_restricted = VARpred(varModel_restricted,20)
forecast_general = VARpred(varModel,20)


sqrt(apply(datas,2,var)) # 84.00    20.22    59.37

forecast_restricted$se.err
forecast_general$se.err

# both model converge

forecast_restricted$pred[1,1]

MarchTest(datas, lag=10)

library(rmgarch)

# Assicuriamoci che i residui siano in una matrice numerica pulita
# Usiamo i residui del modello VAR ristretto (varModel_vars_restricted)
res_mat <- as.matrix(res)
colnames(res_mat) <- c("ICSA", "CCSA", "UNEMPLOY")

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

