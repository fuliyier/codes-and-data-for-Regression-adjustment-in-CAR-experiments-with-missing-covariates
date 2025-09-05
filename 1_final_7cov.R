## set the environment empty
rm(list = ls())

## set seed
set.seed(999)

library(MASS)
library(plyr)
library(dplyr)
library(Hmisc) 
library(ggplot2)

## functions
var_rt_pi <- function(r, A, B, s)
{
  svec <- rep(0, length(r))
  for(i in 1:K)
  {
    svec[A == 1 & B == i] <- s[1, i]
    svec[A == 0 & B == i] <- s[2, i]
  }
  df <- data.frame(r, A, B, svec)
  colnames(df) <- c("r", "A", "B", "s")
  df1 <- df[A == 1, ]
  df0 <- df[A == 0, ]
  pnk <- summary(B)/sum(summary(B))
  lat1 <- ddply(df1, .(B), function(x) (dim(x)[1]-1)/(dim(x)[1]-x$s[1]-1)*var(x[, 1]))$V1  
  lat0 <- ddply(df0, .(B), function(x) (dim(x)[1]-1)/(dim(x)[1]-x$s[1]-1)*var(x[, 1]))$V1 
  return(sum(pnk*lat1)/pi + sum(pnk*lat0)/(1-pi))
}

var_Hr <- function(r, A, B)
{
  df <- data.frame(r, A, B)
  colnames(df) <- c("r", "A", "B")
  df1 <- df[A == 1, ]
  df0 <- df[A == 0, ]
  rk1 <- ddply(df1, .(B), function(x) mean(x[, 1]))$V1 
  rk0 <- ddply(df0, .(B), function(x) mean(x[, 1]))$V1
  r1 <- mean(r[A == 1])
  r0 <- mean(r[A == 0])
  pnk <- summary(B)/sum(summary(B))
  return(sum(pnk*(((rk1-r1)-(rk0-r0))^2)))
}

var_pir <- function(r, A, B)
{
  df <- data.frame(r, A, B)
  colnames(df) <- c("r", "A", "B")
  df1 <- df[A == 1, ]
  df0 <- df[A == 0, ]
  rk1 <- ddply(df1, .(B), function(x) mean(x[, 1]))$V1 
  rk0 <- ddply(df0, .(B), function(x) mean(x[, 1]))$V1
  r1 <- mean(r[A == 1])
  r0 <- mean(r[A == 0])
  pnk <- summary(B)/sum(summary(B))
  return((1-2*pi)^2/pi^2/(1-pi)^2*sum(pnk*q*(((rk1-r1)-(rk0-r0))^2)))
}

Pocock_Simon <- function() # conduct Pocock-Simon minimization
{
  if(pi == 1/2)
  {
    rL <- rbinom(n, 1, pi-0.2)
    rH <- rbinom(n, 1, pi+0.2)
    r <- rbinom(n, 1, pi)
    nk <- rep(0, K)
    nk1 <- rep(0, K)
    A <- r[1]
    nk[B[1]] <- 1
    nk1[B[1]] <- r[1]
    for(i in 2:n)
    {
      ri <- nk1[B[i]] - pi*nk[B[i]]
      if(ri > 0)
      {
        A <- c(A, rL[i])
      }else if(ri < 0)
      {
        A <- c(A, rH[i])
      }else
      {
        A <- c(A, r[i])
      }
      nk[B[i]] <- nk[B[i]] + 1
      nk1[B[i]] <- nk1[B[i]] + A[i]
    }
  }else
  {
    rL <- rbinom(n, 1, p1L)
    rH <- rbinom(n, 1, p1H)
    r <- rbinom(n, 1, pi)
    nk <- rep(0, K)
    nk1 <- rep(0, K)
    A <- r[1]
    nk[B[1]] <- 1
    nk1[B[1]] <- r[1]
    for(i in 2:n)
    {
      ri <- nk1[B[i]] - pi*nk[B[i]]
      if(ri > 0)
      {
        A <- c(A, rL[i])
      }else if(ri < 0)
      {
        A <- c(A, rH[i])
      }else
      {
        A <- c(A, r[i])
      }
      nk[B[i]] <- nk[B[i]] + 1
      nk1[B[i]] <- nk1[B[i]] + A[i]
    }
  }
  return(A)
}

Randomization <- function(method)
{
  if(method == 1) # simple randomization
  {
    A <- rep(0, n)
    for(i in 1:K) 
      A[B == i] <- rbinom(sum(B == i), 1, pi)
    q <- rep(pi*(1-pi), K)
  }else if(method == 2) # stratified block randomization
  {
    A <- rep(0, n)
    for(i in 1:K) 
      A[sample(which(B == i), floor(length(which(B == i))*pi), replace = FALSE)] <- 1
    q <- rep(0, K)
  }else # Pocock-Simon minimization
  {
    A <- Pocock_Simon()
    q <- rep(0, K)
  }
  
  # output
  list <- list(A, q)
  names(list) <- c("A", "q")
  return(list)
}

se_F <- function(r, A, B, s, n) # get se for Fisher's regressions
  return(sqrt((var_rt_pi(r, A, B, s) + var_Hr(r, A, B) + var_pir(r, A, B))/n))

se_L <- function(r, A, B, s, n) # get se for Lin's regressions
  return(sqrt((var_rt_pi(r, A, B, s) + var_Hr(r, A, B))/n))

if_in <- function(htau, hs) # decide whether true value is in the confidence interval 
  return((tau >= htau - qnorm(1-alpha/2)*hs) & (tau <= htau + qnorm(1-alpha/2)*hs))

get_weights <- function(data)
{
  # get common weight
  wi_common <- rep(0, dim(data)[1])
  w1 <- sum(data$A == 1)/dim(data)[1]
  w0 <- 1 - w1
  wi_common[data$A == 1] <- 1/w1^2
  wi_common[data$A == 0] <- 1/w0^2
  
  # get specific weight
  wi <- rep(0, dim(data)[1])
  wk1 <- summary(data$B[data$A == 1])/summary(data$B)
  wk0 <- summary(data$B[data$A == 0])/summary(data$B)
  for(k in 1:K)
  {
    wi[data$A == 1 & data$B == k] <- 1/wk1[k]^2
    wi[data$A == 0 & data$B == k] <- 1/wk0[k]^2
  }
  
  # output
  list <- list(wi_common, wi)
  names(list) <- c("wi_common", "wi")
  return(list)
}

get_common <- function(data, exp_F, exp_L, exp_T, names_a, names_b)
{
  # order of data: covariates, A, B, Y
  
  # preparation
  data0 <- data
  data[, c(1:length(names_a), (length(names_a)+2):(length(names_a)+4))] <- scale(data[, c(1:length(names_a), (length(names_a)+2):(length(names_a)+4))], scale = FALSE)
  
  # Fisher
  modelF <- lm(exp_F, data = data)
  
  tauF <- summary(modelF)$coefficients[2, 1]
  
  betahF <- summary(modelF)$coefficients[rownames(summary(modelF)$coefficients) %in% names_a, 1]
  
  if(length(betahF) == 1)
    names(betahF) <- intersect(rownames(summary(modelF)$coefficients), names_a)
  
  rF <- data0$Y - as.matrix(data0[, colnames(data0) %in% names(betahF)])%*%betahF
  
  shatF <- matrix(sum(abs(betahF) > thres), nrow = 2, ncol = K)
  
  # Lin
  modelL <- lm(exp_L, data = data)
  
  tauL <- summary(modelL)$coefficients[2, 1]
  
  betahL0 <- sapply(1:length(names_a), function(j) ifelse(length(which(rownames(summary(modelL)$coefficients) == names_a[j])), summary(modelL)$coefficients[which(rownames(summary(modelL)$coefficients) == names_a[j])], 0))
  betahL1 <- betahL0 + sapply(1:length(names_a), function(j) ifelse(length(which(rownames(summary(modelL)$coefficients) == names_b[j])), summary(modelL)$coefficients[which(rownames(summary(modelL)$coefficients) == names_b[j])], 0))
  pih <- sum(data$A == 1)/dim(data)[1]
  betahL <- (1-pih)*betahL1 + pih*betahL0
  
  rL <- data0$Y - as.matrix(data0[, 1:length(names_a)])%*%betahL
  
  shatL <- matrix(0, nrow = 2, ncol = K)
  shatL[1, ] <- rep(sum(abs(betahL1) > thres), K)
  shatL[2, ] <- rep(sum(abs(betahL0) > thres), K)
  
  # ToM
  modelT <- lm(exp_T, data = data, weights = wi)
  
  tauT <- summary(modelT)$coefficients[2, 1]
  
  betahT <- summary(modelT)$coefficients[rownames(summary(modelT)$coefficients) %in% names_a, 1]
  
  if(length(betahT) == 1)
    names(betahT) <- intersect(rownames(summary(modelT)$coefficients), names_a)
  
  rT <- data0$Y - as.matrix(data0[, colnames(data0) %in% names(betahT)])%*%betahT
  
  shatT <- matrix(sum(abs(betahT) > thres), nrow = 2, ncol = K)
  
  seF <- se_F(rF, data$A, data$B, shatF, dim(data)[1])
  seL <- se_L(rL, data$A, data$B, shatL, dim(data)[1])
  seT <- se_L(rT, data$A, data$B, shatT, dim(data)[1])
  
  inF <- if_in(tauF, seF)
  inL <- if_in(tauL, seL)
  inT <- if_in(tauT, seT)
  
  # output
  list <- list(c(tauF, tauL, tauT), c(seF, seL, seT), c(inF, inL, inT))
  names(list) <- c("estimator", "se", "is_in")
  return(list)
}

get_specific <- function(data, exp_sF, exp_sL, names_a, names_b)
{
  # order of data: covariates, A, B, Y
  
  # preparation
  tauFk <- rep(0, K)
  tauLk <- rep(0, K)
  tauTk <- rep(0, K)
  
  rF <- rep(0, dim(data)[1])
  rL <- rep(0, dim(data)[1])
  rT <- rep(0, dim(data)[1])
  
  shatF <- matrix(0, nrow = 2, ncol = K)
  shatL <- matrix(0, nrow = 2, ncol = K)
  shatT <- matrix(0, nrow = 2, ncol = K)
  
  for(k in 1:K)
  {
    # preparation
    strk <- data$B == k
    datak <- data[strk, ]
    datak[, 1:length(names_a)] <- scale(datak[, 1:length(names_a)], scale = FALSE)
    wik <- wi[strk]
    
    # Fisher
    modelFk <- lm(exp_sF, data = datak)
    
    tauFk[k] <- summary(modelFk)$coefficients[2, 1]
    
    betahFk <- summary(modelFk)$coefficients[rownames(summary(modelFk)$coefficients) %in% names_a, 1]
    
    if(length(betahFk) == 1)
      names(betahFk) <- intersect(rownames(summary(modelFk)$coefficients), names_a)
    
    rF[strk] <- data$Y[strk] - as.matrix(data[strk, colnames(data) %in% names(betahFk)])%*%betahFk
    
    shatF[1, k] <- sum(abs(betahFk) > thres)
    shatF[2, k] <- sum(abs(betahFk) > thres)
    
    # Lin
    modelLk <- lm(exp_sL, data = datak)
    
    tauLk[k] <- summary(modelLk)$coefficients[2, 1]
    
    betahLk0 <- sapply(1:length(names_a), function(j) ifelse(length(which(rownames(summary(modelLk)$coefficients) == names_a[j])), summary(modelLk)$coefficients[which(rownames(summary(modelLk)$coefficients) == names_a[j])], 0))
    betahLk1 <- betahLk0 + sapply(1:length(names_a), function(j) ifelse(length(which(rownames(summary(modelLk)$coefficients) == names_b[j])), summary(modelLk)$coefficients[which(rownames(summary(modelLk)$coefficients) == names_b[j])], 0))
    pik <- sum(datak$A == 1 & datak$B == k)/sum(datak$B == k)
    betahLk <- (1-pik)*betahLk1 + pik*betahLk0
    
    rL[strk] <- data$Y[strk] - as.matrix(data[strk, 1:length(names_a)])%*%betahLk
    
    shatL[1, k] <- sum(abs(betahLk1) > thres)
    shatL[2, k] <- sum(abs(betahLk0) > thres)
    
    # ToM
    modelTk <- lm(eval(parse(text = exp_sF)), data = datak, weights = wik)
    
    tauTk[k] <- summary(modelTk)$coefficients[2, 1]
    
    betahTk <- summary(modelTk)$coefficients[rownames(summary(modelTk)$coefficients) %in% names_a, 1]
    
    if(length(betahTk) == 1)
      names(betahTk) <- intersect(rownames(summary(modelTk)$coefficients), names_a)
    
    rT[strk] <- data$Y[strk] - as.matrix(data[strk, colnames(data) %in% names(betahTk)])%*%betahTk
    
    shatT[1, k] <- sum(abs(betahTk) > thres)
    shatT[2, k] <- sum(abs(betahTk) > thres)
  }
  
  tauF <- tauFk%*%summary(data$B)/dim(data)[1]
  tauL <- tauLk%*%summary(data$B)/dim(data)[1]
  tauT <- tauTk%*%summary(data$B)/dim(data)[1]
  
  seF <- se_F(rF, data$A, data$B, shatF, dim(data)[1])
  seL <- se_L(rL, data$A, data$B, shatL, dim(data)[1])
  seT <- se_L(rT, data$A, data$B, shatT, dim(data)[1])
  
  inF <- if_in(tauF, seF)
  inL <- if_in(tauL, seL)
  inT <- if_in(tauT, seT)
  
  # output
  list <- list(c(tauF, tauL, tauT), c(seF, seL, seT), c(inF, inL, inT))
  names(list) <- c("estimator", "se", "is_in")
  return(list)
}

# settings
{
  N <- c(200, 1000)
  S <- 10000
  mu1 <- 2
  mu0 <- 1
  alpha <- 0.05
  PI <- c(1/2, 2/3)
  p1H <- 0.8
  p1L <- 0.6
  METHOD <- 1:3
  K <- 4
  thres <- 0.001
  
  # model 1
  beta0 <- runif(5, -2, 2)
  beta1 <- beta0 + runif(5, 0, 1)
  beta1[3] <- runif(1, 0, 10)
  dbeta <- beta1 - beta0
  dbeta[3] <- beta1[3]
  mux <- c(0, 2.3, 0.9, 0, 0.46)
  tau <- as.numeric(2 + t(dbeta)%*%mux)
  sd1 <- 8.841802
  sd0 <- 5.813131
  
  # model 2
  # beta0 <- runif(5, -2, 2)
  # beta1 <- beta0
  # tau <- 2
  # sd1 <- 5.148434
  # sd0 <- 4.137511
  
  # model 3
  # alp <- runif(4, -2, 2)
  # alp[3] <- alp[3] + 2
  # alp[4] <- alp[4]/5
  # tau <- 4.810449
  # sd1 <- 3.542675
  # sd0 <- 1.432742
  
  sigma1 <- sd1/sqrt(3)
  sigma0 <- sd0
}

for(n in N)
{
  for(pi in PI)
  {
    # initialization
    {
      tauB <- rep(NA, S)
      seB <- rep(NA, S)
      
      for(j in 1:4)
      {
        assign(paste0("tau", j, "_F"), rep(NA, S))
        assign(paste0("tau", j, "_L"), rep(NA, S))
        assign(paste0("tau", j, "_T"), rep(NA, S))
        assign(paste0("tau", j, "_sF"), rep(NA, S))
        assign(paste0("tau", j, "_sL"), rep(NA, S))
        assign(paste0("tau", j, "_sT"), rep(NA, S))
        
        assign(paste0("se", j, "_F"), rep(NA, S))
        assign(paste0("se", j, "_L"), rep(NA, S))
        assign(paste0("se", j, "_T"), rep(NA, S))
        assign(paste0("se", j, "_sF"), rep(NA, S))
        assign(paste0("se", j, "_sL"), rep(NA, S))
        assign(paste0("se", j, "_sT"), rep(NA, S))
      }
    }
    
    for(method in METHOD)
    {
      # print parameters
      print(paste(round(pi, 2), n, method, sep = "_"))
      
      # initialization of 'in'
      {
        inB <- 0
        
        for(j in 1:4)
        {
          assign(paste0("in", j, "_F"), 0)
          assign(paste0("in", j, "_L"), 0)
          assign(paste0("in", j, "_T"), 0)
          assign(paste0("in", j, "_sF"), 0)
          assign(paste0("in", j, "_sL"), 0)
          assign(paste0("in", j, "_sT"), 0)
        }
      } 
      
      for(s in 1:S)
      {
        # generate data
        {
          # generate X1 and X2
          X1 <- sample(c(-2, -1, 1, 2), n, replace = TRUE)
          X2 <- sample(1:3, n, replace = TRUE, prob = c(0.2, 0.3, 0.5))
          B <- ifelse(X1 < 0, 0, 1)*2 + ifelse(X2 %in% 1:2, 0, 1) + 1
          
          # haven't generated all stratum, need re-generation
          while(length(summary(as.factor(B))) < K) 
          {
            X1 <- sample(c(-2, -1, 1, 2), n, replace = TRUE)
            X2 <- sample(1:3, n, replace = TRUE, prob = c(0.2, 0.3, 0.5))
            B <- ifelse(X1 < 0, 0, 1)*2 + ifelse(X2 %in% 1:2, 0, 1) + 1
          }
          
          # randomization
          rlist <- Randomization(method)
          A <- rlist$A
          q <- rlist$q
          
          # generate missing propensity
          xi <- rbinom(n, 1, 0.2)
          
          # generate X3, X4, X5, X6 and X7
          X3 <- rexp(n, xi+1)
          X4_5 <- mvrnorm(n, cbind(1, 0), matrix(c(4, 1, 1, 1), nrow = 2, ncol = 2))
          X5 <- X4_5[, 2] + xi
          X6 <- rnorm(n, 0, 1)
          X7 <- rnorm(n, 1, 2)
          
          # model 1 & 2
          X4 <- X4_5[, 1] + xi
          
          # model 3
          # X4 <- (X4_5[, 1] > 0)*X4_5[, 1] + xi
          
          # generate Y
          eps1 <- rnorm(n, 0, sigma1)
          eps0 <- rnorm(n, 0, sigma0)
          
          # model 1
          Xgen1 <- cbind(X1, X2, X3, X1*X4, X2*X5)
          Xgen0 <- cbind(X1, X2, 0, X1*X4, X2*X5)
          Y1 <- mu1 + 5*xi + Xgen1%*%beta1 + eps1
          Y0 <- mu0 + Xgen0%*%beta0 + eps0
          
          # model 2
          # Xgen1 <- cbind(X1, X2, X3, X4, X5)
          # Xgen0 <- cbind(X1, X2, X3, X4, X5)
          # Y1 <- mu1 + 5*xi + Xgen1%*%beta1 + eps1
          # Y0 <- mu0 + Xgen0%*%beta0 + eps0
      
          # model 3
          # Y1 <- mu1 + 5*xi + alp[1]*X1 + alp[2]*X2^2*X3 + X2*log(alp[3]*X3*log(X4+1)+1) + alp[4]*exp(X5) + eps1
          # Y0 <- mu0 + alp[1]*X1^2 + alp[2]*X2*X3 + X2*log(alp[3]*X3*log(X4+1)+1) + eps0
          
          Y <- Y1*A + Y0*(1-A)
          
          # generate M
          M4 <- rbinom(n, 1, 0.5*xi+0.05)
          M5 <- rbinom(n, 1, 0.5*xi+0.05)
          M6 <- rbinom(n, 1, 0.5*xi+0.05)
          M7 <- rbinom(n, 1, 0.5*xi+0.05)
          M4_7 <- cbind(M4, M5, M6, M7)
          
          # generate X
          X <- cbind(X1, X2, X3, X4, X5, X6, X7)
          X[, 4:7] <- replace(X[, 4:7], M4_7 == 1, NA)
          X <- data.frame(X)
          
          # factorization
          A <- as.factor(A)
          B <- as.factor(B)
        }
        
        # Complete Case Analysis (CC)
        {
          # generate data
          {
            # generate data
            X_1 <- X
            colnames(X_1) <- c("X1", "X2", "X3", "X4", "X5", "X6", "X7")
            data1 <- cbind(X_1, A, B, M4_7, Y)
            data1 <- na.omit(data1)
            
            # haven't generated qualified data, need re-generation
            while(length(summary(data1$A)) < 2 | length(summary(data1$B[data1$A == 1])) < K 
                  | length(summary(data1$B[data1$A == 1])) < K | sum(summary(data1$B[data1$A == 1]) < 7) > 0
                  | sum(summary(data1$B[data1$A == 0]) < 7) > 0 
                  | sum(summary(B[A == 1]) < 11) > 0 | sum(summary(B[A == 0]) < 11) > 0)
            {
              # regenerate X1, X2 and B
              X1 <- sample(c(-2, -1, 1, 2), n, replace = TRUE)
              X2 <- sample(1:3, n, replace = TRUE, prob = c(0.2, 0.3, 0.5))
              B <- ifelse(X1 < 0, 0, 1)*2 + ifelse(X2 %in% 1:2, 0, 1) + 1
              
              # haven't generated all stratum, need regeneration
              while(length(summary(as.factor(B))) < K) 
              {
                X1 <- sample(c(-2, -1, 1, 2), n, replace = TRUE)
                X2 <- sample(1:3, n, replace = TRUE, prob = c(0.2, 0.3, 0.5))
                B <- ifelse(X1 < 0, 0, 1)*2 + ifelse(X2 %in% 1:2, 0, 1) + 1
              }
              
              # randomization
              rlist <- Randomization(method)
              A <- rlist$A
              q <- rlist$q
              
              # regenerate Y
              
              # model 1
              Xgen1 <- cbind(X1, X2, X3, X1*X4, X2*X5)
              Xgen0 <- cbind(X1, X2, 0, X1*X4, X2*X5)
              Y1 <- mu1 + 5*xi + Xgen1%*%beta1 + eps1
              Y0 <- mu0 + Xgen0%*%beta0 + eps0
              
              # model 2
              # Xgen1 <- cbind(X1, X2, X3, X4, X5)
              # Xgen0 <- cbind(X1, X2, X3, X4, X5)
              # Y1 <- mu1 + 5*xi + Xgen1%*%beta1 + eps1
              # Y0 <- mu0 + Xgen0%*%beta0 + eps0
              
              # model 3
              # Y1 <- mu1 + 5*xi + alp[1]*X1 + alp[2]*X2^2*X3 + X2*log(alp[3]*X3*log(X4+1)+1) + alp[4]*exp(X5) + eps1
              # Y0 <- mu0 + alp[1]*X1^2 + alp[2]*X2*X3 + X2*log(alp[3]*X3*log(X4+1)+1) + eps0
              
              Y <- Y1*A + Y0*(1-A)
              
              # regenerate M
              M4 <- rbinom(n, 1, 0.5*xi+0.05)
              M5 <- rbinom(n, 1, 0.5*xi+0.05)
              M6 <- rbinom(n, 1, 0.5*xi+0.05)
              M7 <- rbinom(n, 1, 0.5*xi+0.05)
              M4_7 <- cbind(M4, M5, M6, M7)
              
              # regenerate X
              X <- cbind(X1, X2, X3, X4, X5, X6, X7)
              X[, 4:7] <- replace(X[, 4:7], M4_7 == 1, NA)
              X <- data.frame(X)
              
              # factorization
              A <- as.factor(A)
              B <- as.factor(B)
              
              # regenerate data
              X_1 <- X
              colnames(X_1) <- c("X1", "X2", "X3", "X4", "X5", "X6", "X7")
              data1 <- cbind(X_1, A, B, M4_7, Y)
              data1 <- na.omit(data1)
            } 
          }
          
          # get weights
          {
            w_list <- get_weights(data1)
            wi_common <- w_list$wi_common
            wi <- w_list$wi
          }
          
          # preparation
          {
            # expressions of regression
            exp1_F <- "Y ~ A + B2 + B3 + B4 + X3 + X4 + X5 + X6 + X7"
            exp1_L <- "Y ~ A + B2 + B3 + B4 + X3 + X4 + X5 + X6 + X7 + A*B2 + A*B3 + A*B4 + A*X3 + A*X4 + A*X5 + A*X6 + A*X7"
            exp1_T <- "Y ~ A + B2 + B3 + B4 + X3 + X4 + X5 + X6 + X7 + A*B2 + A*B3 + A*B4"
            
            exp1_sF <- "Y ~ A + X3 + X4 + X5 + X6 + X7"
            exp1_sL <- "Y ~ A + X3 + X4 + X5 + X6 + X7 + A*X3 + A*X4 + A*X5 + A*X6 + A*X7"
            
            # names
            names1_a <- c("X3", "X4", "X5", "X6", "X7")
            names1_b <- c("A1:X3", "A1:X4", "A1:X5", "A1:X6", "A1:X7")
            
            # centralization
            data1c <- cbind(data1[, 1:9], as.data.frame(model.matrix(~B-1, data1))[, -1], data1[, 10:14])
            data1c <- data1c[, c(3:8, 10:12, 17, 9)]
            
            data1s <- data1[, c(3:9, 14)]
          }
          
          # stratum-common models
          {
            list1c <- get_common(data1c, exp1_F, exp1_L, exp1_T, names1_a, names1_b)
            
            tau1_F[s] <- list1c$estimator[1]
            tau1_L[s] <- list1c$estimator[2]
            tau1_T[s] <- list1c$estimator[3]
            
            se1_F[s] <- list1c$se[1]
            se1_L[s] <- list1c$se[2]
            se1_T[s] <- list1c$se[3]
            
            in1_F <- in1_F + list1c$is_in[1]
            in1_L <- in1_L + list1c$is_in[2]
            in1_T <- in1_T + list1c$is_in[3]
          }
          
          # stratum-specific models
          {
            list1s <- get_specific(data1s, exp1_sF, exp1_sL, names1_a, names1_b)
            
            tau1_sF[s] <- list1s$estimator[1]
            tau1_sL[s] <- list1s$estimator[2]
            tau1_sT[s] <- list1s$estimator[3]
            
            se1_sF[s] <- list1s$se[1]
            se1_sL[s] <- list1s$se[2]
            se1_sT[s] <- list1s$se[3]
            
            in1_sF <- in1_sF + list1s$is_in[1]
            in1_sL <- in1_sL + list1s$is_in[2]
            in1_sT <- in1_sT + list1s$is_in[3]
          }
        }
        
        # Complete Covariate Analysis (CCOV)
        {        
          # generate data
          {
            X_2 <- X %>% select_if(~!any(is.na(.)))
            wholenames <- c("X1", "X2", "X3", "X4", "X5", "X6", "X7", "o")
            data2 <- cbind(X_2, A, B, M4_7, Y)
            
            l <- length(colnames(X_2))
            colnames(X_2) <- wholenames[-((l+1):8)]
          }
          
          # get weights
          {
            w_list <- get_weights(data2)
            wi_common <- w_list$wi_common
            wi <- w_list$wi
          }
          
          # preparation
          {
            # initialization
            xexp <- ""
            xexp_int <- ""
            for(j in 1:(l-2))
            {
              xexp <- paste(xexp, paste0("X", j+2), sep = " + ")
              xexp_int <- paste(xexp_int, paste0("A*X", j+2), sep = " + ")
            }
            
            # expressions of regression
            exp2_F <- paste0("Y ~ A + B2 + B3 + B4", xexp)
            exp2_L <- paste0("Y ~ A + B2 + B3 + B4", xexp, " + A*B2 + A*B3 + A*B4", xexp_int)
            exp2_T <- paste0("Y ~ A + B2 + B3 + B4", xexp, " + A*B2 + A*B3 + A*B4")
            
            exp2_sF <- paste0("Y ~ A", xexp)
            exp2_sL <- paste0("Y ~ A", xexp, xexp_int)
            
            # names
            names2_a <- c("X3", "X4", "X5", "X6", "X7")[1:(l-2)]
            names2_b <- c("A1:X3", "A1:X4", "A1:X5", "A1:X6", "A1:X7")[1:(l-2)]
            
            # centralization
            data2c <- cbind(data2[, 1:(l+2)], as.data.frame(model.matrix(~B-1, data2))[, -1], data2[, (l+3):(l+7)])
            data2c <- data2c[, c(3:(l+1), (l+3):(l+5), l+10, l+2)]
            
            data2s <- data2[, c(3:(l+2), (l+7))]
          }
          
          # stratum-common models
          {
            list2c <- get_common(data2c, exp2_F, exp2_L, exp2_T, names2_a, names2_b)
            
            tau2_F[s] <- list2c$estimator[1]
            tau2_L[s] <- list2c$estimator[2]
            tau2_T[s] <- list2c$estimator[3]
            
            se2_F[s] <- list2c$se[1]
            se2_L[s] <- list2c$se[2]
            se2_T[s] <- list2c$se[3]
            
            in2_F <- in2_F + list2c$is_in[1]
            in2_L <- in2_L + list2c$is_in[2]
            in2_T <- in2_T + list2c$is_in[3]
          }
          
          # stratum-specific models
          {
            list2s <- get_specific(data2s, exp2_sF, exp2_sL, names2_a, names2_b)
            
            tau2_sF[s] <- list2s$estimator[1]
            tau2_sL[s] <- list2s$estimator[2]
            tau2_sT[s] <- list2s$estimator[3]
            
            se2_sF[s] <- list2s$se[1]
            se2_sL[s] <- list2s$se[2]
            se2_sT[s] <- list2s$se[3]
            
            in2_sF <- in2_sF + list2s$is_in[1]
            in2_sL <- in2_sL + list2s$is_in[2]
            in2_sT <- in2_sT + list2s$is_in[3]
          }
        } 
        
        # Single Imputation (IMP)
        {
          # generate data
          {
            X_3 <- X
            X_3[, 4] <- replace(X_3[, 4], is.na(X_3[, 4]), mean(X_3[, 4], na.rm = T))
            X_3[, 5] <- replace(X_3[, 5], is.na(X_3[, 5]), mean(X_3[, 5], na.rm = T))
            X_3[, 6] <- replace(X_3[, 6], is.na(X_3[, 6]), mean(X_3[, 6], na.rm = T))
            X_3[, 7] <- replace(X_3[, 7], is.na(X_3[, 7]), mean(X_3[, 7], na.rm = T))
            colnames(X_3) <- c("X1", "X2", "X3", "X4", "X5", "X6", "X7")
            data3 <- cbind(X_3, A, B, M4_7, Y)
          }
          
          # preparation
          {
            # expressions of regression
            exp3_F <- "Y ~ A + B2 + B3 + B4 + X3 + X4 + X5 + X6 + X7"
            exp3_L <- "Y ~ A + B2 + B3 + B4 + X3 + X4 + X5 + X6 + X7 + A*B2 + A*B3 + A*B4 + A*X3 + A*X4 + A*X5 + A*X6 + A*X7"
            exp3_T <- "Y ~ A + B2 + B3 + B4 + X3 + X4 + X5 + X6 + X7 + A*B2 + A*B3 + A*B4"
            
            exp3_sF <- "Y ~ A + X3 + X4 + X5 + X6 + X7"
            exp3_sL <- "Y ~ A + X3 + X4 + X5 + X6 + X7 + A*X3 + A*X4 + A*X5 + A*X6 + A*X7"
            
            # names
            names3_a <- c("X3", "X4", "X5", "X6", "X7")
            names3_b <- c("A1:X3", "A1:X4", "A1:X5", "A1:X6", "A1:X7")
            
            # centralization
            data3c <- cbind(data3[, 1:9], as.data.frame(model.matrix(~B-1, data3))[, -1], data3[, 10:14])
            data3c <- data3c[, c(3:8, 10:12, 17, 9)]
            
            data3s <- data3[, c(3:9, 14)]
          }
          
          # benchmark
          {
            data3b <- data3c
            data3b[, 7:9] <- scale(data3b[, 7:9], scale = FALSE)
            
            exp_B <- "Y ~ A + B2 + B3 + B4 + A*B2 + A*B3 + A*B4"
            modelB <- lm(exp_B, data = data3b)
            
            tauB[s] <- summary(modelB)$coefficients[2, 1]
            seB[s] <- se_L(data3[, 14], data3[, 8], data3[, 9], matrix(0, nrow = 2, ncol = K), n)
            inB <- inB + if_in(tauB[s], seB[s])
          }
          
          # stratum-common models
          {
            list3c <- get_common(data3c, exp3_F, exp3_L, exp3_T, names3_a, names3_b)
            
            tau3_F[s] <- list3c$estimator[1]
            tau3_L[s] <- list3c$estimator[2]
            tau3_T[s] <- list3c$estimator[3]
            
            se3_F[s] <- list3c$se[1]
            se3_L[s] <- list3c$se[2]
            se3_T[s] <- list3c$se[3]
            
            in3_F <- in3_F + list3c$is_in[1]
            in3_L <- in3_L + list3c$is_in[2]
            in3_T <- in3_T + list3c$is_in[3]
          }
          
          # stratum-specific models
          {
            list3s <- get_specific(data3s, exp3_sF, exp3_sL, names3_a, names3_b)
            
            tau3_sF[s] <- list3s$estimator[1]
            tau3_sL[s] <- list3s$estimator[2]
            tau3_sT[s] <- list3s$estimator[3]
            
            se3_sF[s] <- list3s$se[1]
            se3_sL[s] <- list3s$se[2]
            se3_sT[s] <- list3s$se[3]
            
            in3_sF <- in3_sF + list3s$is_in[1]
            in3_sL <- in3_sL + list3s$is_in[2]
            in3_sT <- in3_sT + list3s$is_in[3]
          }
        }
        
        # Missing Indicator Method (MIM)
        {
          # generate data
          {
            X_4 <- X
            X_4[, 4] <- replace(X_4[, 4], is.na(X_4[, 4]), mean(X_4[, 4], na.rm = T))
            X_4[, 5] <- replace(X_4[, 5], is.na(X_4[, 5]), mean(X_4[, 5], na.rm = T))
            X_4[, 6] <- replace(X_4[, 6], is.na(X_4[, 6]), mean(X_4[, 6], na.rm = T))
            X_4[, 7] <- replace(X_4[, 7], is.na(X_4[, 7]), mean(X_4[, 7], na.rm = T))
            colnames(X_4) <- c("X1", "X2", "X3", "X4", "X5", "X6", "X7")
            data4 <- cbind(X_4, A, B, M4_7, Y)
          }
          
          # preparation
          {
            # expressions of regression
            exp4_F <- "Y ~ A + B2 + B3 + B4 + X3 + X4 + X5 + X6 + X7 + M4 + M5 + M6 + M7"
            exp4_L <- "Y ~ A + B2 + B3 + B4 + X3 + X4 + X5 + X6 + X7 + M4 + M5 + M6 + M7 + A*B2 + A*B3 + A*B4 + A*X3 + A*X4 + A*X5 + A*X6 + A*X7 + A*M4 + A*M5 + A*M6 + A*M7"
            exp4_T <- "Y ~ A + B2 + B3 + B4 + X3 + X4 + X5 + X6 + X7 + M4 + M5 + M6 + M7 + A*B2 + A*B3 + A*B4"
            
            exp4_sF <- "Y ~ A + X3 + X4 + X5 + X6 + X7 + M4 + M5 + M6 + M7"
            exp4_sL <- "Y ~ A + X3 + X4 + X5 + X6 + X7 + M4 + M5 + M6 + M7 + A*X3 + A*X4 + A*X5 + A*X6 + A*X7 + A*M4 + A*M5 + A*M6 + A*M7"
            
            # names
            names4_a <- c("X3", "X4", "X5", "X6", "X7", "M4", "M5", "M6", "M7")
            names4_b <- c("A1:X3", "A1:X4", "A1:X5", "A1:X6", "A1:X7", "A1:M4", "A1:M5", "A1:M6", "A1*M7")
            
            # centralization
            data4c <- cbind(data4[, 1:9], as.data.frame(model.matrix(~B-1, data4))[, -1], data4[, 10:14])
            data4c <- data4c[, c(3:7, 13:16, 8, 10:12, 17, 9)]
            
            data4s <- data4[, c(3:7, 10:13, 8:9, 14)]
          }
          
          # stratum-common models
          {
            list4c <- get_common(data4c, exp4_F, exp4_L, exp4_T, names4_a, names4_b)
            
            tau4_F[s] <- list4c$estimator[1]
            tau4_L[s] <- list4c$estimator[2]
            tau4_T[s] <- list4c$estimator[3]
            
            se4_F[s] <- list4c$se[1]
            se4_L[s] <- list4c$se[2]
            se4_T[s] <- list4c$se[3]
            
            in4_F <- in4_F + list4c$is_in[1]
            in4_L <- in4_L + list4c$is_in[2]
            in4_T <- in4_T + list4c$is_in[3]
          }
          
          # stratum-specific models
          {
            list4s <- get_specific(data4s, exp4_sF, exp4_sL, names4_a, names4_b)
            
            tau4_sF[s] <- list4s$estimator[1]
            tau4_sL[s] <- list4s$estimator[2]
            tau4_sT[s] <- list4s$estimator[3]
            
            se4_sF[s] <- list4s$se[1]
            se4_sL[s] <- list4s$se[2]
            se4_sT[s] <- list4s$se[3]
            
            in4_sF <- in4_sF + list4s$is_in[1]
            in4_sL <- in4_sL + list4s$is_in[2]
            in4_sT <- in4_sT + list4s$is_in[3]
          }
        }
        
        if(!s%%1000)
          print(paste0(s/1000, "0%"))
      }
      
      ## output
      {
        estimator <- c(mean(tauB), 
                       mean(tau1_F), mean(tau1_L), mean(tau1_T), mean(tau1_sF), mean(tau1_sL), mean(tau1_sT),
                       mean(tau2_F), mean(tau2_L), mean(tau2_T), mean(tau2_sF), mean(tau2_sL), mean(tau2_sT),
                       mean(tau3_F), mean(tau3_L), mean(tau3_T), mean(tau3_sF), mean(tau3_sL), mean(tau3_sT),
                       mean(tau4_F), mean(tau4_L), mean(tau4_T), mean(tau4_sF), mean(tau4_sL), mean(tau4_sT))
        
        bias <- estimator - tau
        
        SE <- c(mean(seB), 
                mean(se1_F), mean(se1_L), mean(se1_T), mean(se1_sF), mean(se1_sL),mean(se1_sT),
                mean(se2_F), mean(se2_L), mean(se2_T), mean(se2_sF), mean(se2_sL),mean(se2_sT),
                mean(se3_F), mean(se3_L), mean(se3_T), mean(se3_sF), mean(se3_sL),mean(se3_sT),
                mean(se4_F), mean(se4_L), mean(se4_T), mean(se4_sF), mean(se4_sL),mean(se4_sT))
        
        SD <- c(sd(tauB), 
                sd(tau1_F), sd(tau1_L), sd(tau1_T), sd(tau1_sF), sd(tau1_sL), sd(tau1_sT), 
                sd(tau2_F), sd(tau2_L), sd(tau2_T), sd(tau2_sF), sd(tau2_sL), sd(tau2_sT), 
                sd(tau3_F), sd(tau3_L), sd(tau3_T), sd(tau3_sF), sd(tau3_sL), sd(tau3_sT), 
                sd(tau4_F), sd(tau4_L), sd(tau4_T), sd(tau4_sF), sd(tau4_sL), sd(tau4_sT))
        
        CP <- c(inB/S, 
                in1_F/S, in1_L/S, in1_T/S, in1_sF/S, in1_sL/S, in1_sT/S,
                in2_F/S, in2_L/S, in2_T/S, in2_sF/S, in2_sL/S, in2_sT/S,
                in3_F/S, in3_L/S, in3_T/S, in3_sF/S, in3_sL/S, in3_sT/S,
                in4_F/S, in4_L/S, in4_T/S, in4_sF/S, in4_sL/S, in4_sT/S)
        
        RMSE <- sqrt(bias^2+SD^2)
        
        result <- data.frame(estimator, bias, SE, SD, CP, RMSE)
        
        write.csv(result, paste(paste("1_final_7cov", round(pi, 2), n, method, "model3", sep = "_"), ".csv", sep = ""))
        
        # backup <- cbind(tauB, tau1_F, tau1_L, tau1_T, tau1_sF, tau1_sL, tau1_sT,
        #                 tau2_F, tau2_L, tau2_T, tau2_sF, tau2_sL, tau2_sT,
        #                 tau3_F, tau3_L, tau3_T, tau3_sF, tau3_sL, tau3_sT,
        #                 tau4_F, tau4_L, tau4_T, tau4_sF, tau4_sL, tau4_sT)
        # write.csv(backup, paste(paste("1_backup_7cov", round(pi, 2), n, method, "model1", sep = "_"), ".csv", sep = ""))
      }
    }
  }
}
