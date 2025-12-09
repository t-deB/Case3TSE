rm(list = ls())
pkgs <- c("statespacer","bootUR", "urca","aTSA","vars", "stats")
for(p in pkgs){
  if(!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library("statespacer")
library("bootUR")
library("aTSA")
library("urca")
library("vars")
library("stats")
set.seed(123)
data <- FedYieldCurve

# Plot of the data in level, 1st, and 2nd differences ---------------------
par(mfrow = c(1, 1))
plot(x=data[,1], y=data[,9], type="l", main="Federal Reserve Yield Curve", xlab="", ylab="Yield %")
for (i in 2:8) {
  lines(x=data[,1], y=data[,i], col = i)
}
legend("topright", legend=colnames(data)[2:9], col=2:9,lty=1, cex=0.8)

plot(x=(data[-1,1]), y=diff(data[,9]), type="l", main="1st Diff Federal Reserve Yield Curve", xlab="", ylab="Δ Yield %")
for (i in 2:8) {
  lines(x=data[-1,1], y=diff(data[,i]), col=i)
}
legend("bottomright", legend = colnames(data)[2:9], col = 2:9, lty = 1, cex = 0.7, horiz = TRUE)

par(mfrow = c(1, 1))
plot(x=(data[-(1:2),1]), y=diff(data[,9], 2), type="l", main="2nd Diff Federal Reserve Yield Curve", xlab="", ylab="Δ^2 Yield %")
for (i in 2:8){
  lines(x=data[-(1:2),1], y=diff(data[,i], 2), col=i)
}
legend("bottomright", legend = colnames(data)[2:9], col = 2:9, lty = 1, cex = 0.7, horiz = TRUE)

par(mfrow = c(1, 1))
plot(x=(data[-(1:3),1]), y=diff(data[,9], 3), type="l", main="3rd Diff Federal Reserve Yield Curve", xlab="", ylab="Δ^3 Yield %")
for (i in 2:8){
  lines(x=data[-(1:3),1], y=diff(data[,i], 3), col=i)
}
legend("bottomright", legend = colnames(data)[2:9], col = 2:9, lty = 1, cex = 0.7, horiz = TRUE)


# ACF and PACF ------------------------------------------------------------
data_diff <- matrix(NA, nrow=nrow(data), ncol=ncol(data))
colnames(data_diff) <- colnames(data)
for (i in 2:9){ 
  data_diff[-1, i] <- diff(data[,i])
}
data_diff <- data_diff[-1, ]

par(mfrow = c(2, 4))
for (i in 2:9){
  acf(data_diff[, i], main = names(data)[i], lag.max=12)
}

par(mfrow = c(2, 4))
for (i in 2:9){
  pacf(data_diff[, i], main = names(data)[i], lag.max=12)
}

# Asymptotic unit root tests ----------------------------------------------
#Using the Pantula Principle
d_max <- 2
alpha <- 0.05
d_asymptotic <- matrix(nrow=1, ncol=8)
colnames(d_asymptotic) <- c("M3", "M6", "Y1", "Y2", "Y3", "Y5", "Y7", "Y10")

for (j in 2:9) {
  d <- d_max
  repeat {
    if (d == 0) {
      y <- data[, j]
      deterministic <- "trend"
    } else {
      y <- diff(data[, j], differences = d)
      deterministic <- "intercept"
    }
    UR_test <- adf(y, deterministics = deterministic) #Null hypothesis: "Series has a unit root"
    p <- UR_test$p.value
    if (p < alpha) {       #Series does not have a unit root
      d <- d - 1          #Continue with d-1
      if (d < 0) {        #Since d<0 not possible
        d_asymptotic[1, j-1] <- 0
        break
      }
    } else {
      d_asymptotic[1, j-1] <- d+1
      break
    }
  }
}
d_asymptotic
# Bootstrap unit root tests -----------------------------------------------
#Using the Pantula Principle
d_max <- 2
alpha <- 0.05
reps_boot <- 1 #Set number of repetitions for different seeds, because random sampling in bootstrap
d_boot <- matrix(nrow=reps_boot, ncol=8)
colnames(d_boot) <- c("M3", "M6", "Y1", "Y2", "Y3", "Y5", "Y7", "Y10")

for (a in 1:reps_boot){set.seed(123+a)
  for (j in 2:9) {
    d <- d_max
    repeat{
      if (d == 0) {
        y <- data[, j]
        deterministic <- "trend"
      } else {
        y <- diff(data[, j], differences = d)
        deterministic <- "intercept"
      }
      UR_test <- boot_adf(y, deterministics = deterministic)  #Null hypothesis: "Series has a unit root"
      p <- UR_test$p.value
      if (p < alpha) {       #Series does not have a unit root
        d <- d - 1          #Continue with d-1
        if (d < 0) {        #Since d<0 not possible
          d_boot[a, j-1] <- 0
          break
        }
      } else {
        d_boot[a, j-1] <- d + 1
        break
      }
    }
  }
}
d_boot #Order of integration according to bootstrap ADF test

# Union unit root test ----------------------------------------------------
d_max <- 2
alpha <- 0.05
#Also here, we can check for more random samples, but takes very long.
d_union <- matrix(nrow=1, ncol=8)
colnames(d_union) <- c("M3", "M6", "Y1", "Y2", "Y3", "Y5", "Y7", "Y10")

  for (j in 2:9) {
    d <- d_max
    repeat{
      if (d == 0) {
        y <- data[, j]
      } else {
        y <- diff(data[, j], differences = d)
      }
      UR_test <- boot_union(y) #Null hypothesis: "Series has a unit root"
      p <- UR_test$p.value
      if (p < alpha) {           #Series does not have a unit root
        d <- d - 1              #Continue with d-1
        if (d < 0) {            #Since d<0 not possible
          d_union[1, j-1] <- 0
          break
        }
      } else {
        d_union[1, j-1] <- d + 1
        break
      }
    }
  }

d_union #Order of integration according to bootstrap union of rejections test

# Panel unit root test ----------------------------------------------------
X <- as.matrix(data[,2:9])
colnames(X) <- c("M3","M6","Y1","Y2","Y3","Y5","Y7","Y10")

Bval <- 999

set.seed(123)
panel_trend_fixed <- boot_panel(X, deterministics = "trend", bootstrap = "MBB", B = Bval, union = FALSE, show_progress = FALSE)
panel_const_fixed <- boot_panel(X, deterministics = "intercept", bootstrap = "MBB", B = Bval, union = FALSE, show_progress = FALSE)
panel_none_fixed  <- boot_panel(X, deterministics = "none", bootstrap = "MBB", B = Bval, union = FALSE, show_progress = FALSE)

panel_fixed_tab <- data.frame(spec = c("trend","intercept","none"),
                              pvalue = c(panel_trend_fixed$p.value, panel_const_fixed$p.value, panel_none_fixed$p.value))
print(panel_fixed_tab)
#write.csv(panel_fixed_tab, "panel_fixed_results.csv", row.names = FALSE)

set.seed(123)
fdr_out <- boot_fdr(X, bootstrap = "AWB", B = Bval, FDR_level = 0.05, show_progress = FALSE)

fdr_p <- rep(NA, ncol(X))
names(fdr_p) <- colnames(X)
if(!is.null(fdr_out$p.value) && length(fdr_out$p.value) == ncol(X)){
  fdr_p <- fdr_out$p.value
  names(fdr_p) <- colnames(X)
}

fdr_rej <- rep(FALSE, ncol(X))
names(fdr_rej) <- colnames(X)
if(!is.null(fdr_out$rejections)){
  rr <- fdr_out$rejections
  if(is.data.frame(rr) || is.matrix(rr)){
    if(nrow(rr) == ncol(X)){
      fdr_rej <- as.logical(rr[,1])
      names(fdr_rej) <- rownames(rr)
    }
  } else if(length(rr) == ncol(X)) {
    fdr_rej <- as.logical(rr)
    names(fdr_rej) <- colnames(X)
  }
}

set.seed(123)
sqt_out <- boot_sqt(X, bootstrap = "AWB", B = Bval, show_progress = FALSE)

unit_root_multiple_results <- data.frame(
  Maturity = colnames(X),
  FDR_pval = round(as.numeric(fdr_p), 4),
  FDR_reject = as.logical(fdr_rej),
  row.names = NULL
)

print(unit_root_multiple_results)
#write.csv(unit_root_multiple_results, "unit_root_fdr_results.csv", row.names = FALSE)

print(sqt_out)
print(fdr_out)

cat("If FDR shows no rejections and individual bootstrap ADFs do not reject, treating all maturities as I(1) is a conservative conclusion.\n")

# Cointegration -----------------------------------------------------------
results_EG <- matrix(NA, nrow=8, ncol=8)
rownames(results_EG) <-colnames(results_EG) <- c("M3", "M6", "Y1", "Y2", "Y3", "Y5", "Y7", "Y10")
for(i in 2:9){
  for(j in 2:9){
    if (i <= j) next
    test <- coint.test(data[,i], data[,j])
    results_EG[i-1,j-1] <- test["type 1", "p.value"]
  }
}
round(results_EG, 2)

data_diff <- matrix(NA, nrow=nrow(data), ncol=ncol(data))
colnames(data_diff) <- colnames(data)
for (i in 2:9){ 
  data_diff[-1, i] <- diff(data[,i])
}
data_diff <- data_diff[-1, -1]

varselection <- VARselect(data_diff, lag.max = 12, type = "const")
print(varselection$selection)
#Based on the BIC selection, a VAR(1) describes the change in yields best
#Hence, we choose K=2 in the ca.jo function

#Cointegration rank
coint_data <- data[, (2:9)]
rank_test_eigen <- ca.jo(x=data[, (2:9)], type="eigen", ecdet="const", K=2, spec="transitory")
summary(rank_test_eigen)
#On 5% level, cannot reject rank smaller or equal to 5, 6, 7. But reject smaller of equal to 4

rank_test_trace <- ca.jo(x=data[, (2:9)], type="trace", ecdet="none", K=2, spec="transitory")
summary(rank_test_trace)
#On 5% level, cannot reject rank smaller or equal to 5, 6, 7. But reject smaller of equal to 4

coint_hall_et_al_1992 <- matrix(NA, nrow=8, ncol=8)
rownames(coint_hall_et_al_1992) <- colnames(coint_hall_et_al_1992) <- c("M3", "M6", "Y1", "Y2", "Y3", "Y5", "Y7", "Y10")
for(i in 2:9){
  for(j in 2:9){
    if (i <= j) next
    difference <- data[,i]-data[,j]
    UR_test <- boot_adf(difference, deterministics = "intercept")
    coint_hall_et_al_1992[i-1,j-1] <- UR_test$p.value
  }
}
round(coint_hall_et_al_1992, 2)
#This is for the cointegrating vectors:
#(1, -1, 0, ... , 0)' (1, 0, -1, ... , 0)' ... (1, 0, 0, ... , -1)'
#Rank is n-1 = 7 in our case
#We cannot reject cointegration at the 10% level.
par(mfrow = c(1, 1))
for (i in 3:9) {
  plot(data[,i]-data$M3, type = "l",xlab = "",
       ylab = paste("Spread", colnames(data)[i], "- M3"),
    main = paste("Spread between M3 and", colnames(data)[i]), col="steelblue", lwd=1.5)
  abline(h=mean(data[,i]-data$M3), lwd=1.5, col="darkgrey")
}
# VECM --------------------------------------------------------------------
VECM_eigen <- cajorls(rank_test_eigen, r=7)
VECM_eigen
round(VECM_eigen$beta, 2)
VECM_eigen <- vec2var(rank_test_eigen, r=7)
VECM_eigen
plot(irf(VECM_eigen, ortho=TRUE, n.ahead=12))
#We choose ortho=TRUE to allow for contemporaneous correlation in the shocks

VECM_trace <- cajorls(rank_test_trace, r=7)
VECM_trace
round(VECM_trace$beta, 2)
VECM_trace <- vec2var(rank_test_trace, r=7)
VECM_trace
plot(irf(VECM_trace, ortho=TRUE, n.ahead=24))

