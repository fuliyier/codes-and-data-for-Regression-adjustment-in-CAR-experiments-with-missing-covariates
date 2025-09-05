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

get_common <- function(data, exp_F, names_a)
{
  # order of data: covariates, A, B, Y
  
  # preparation
  data0 <- data
  data[, c(1:length(names_a), (length(names_a)+2):(length(names_a)+4))] <- scale(data[, c(1:length(names_a), (length(names_a)+2):(length(names_a)+4))], scale = FALSE)
  
  # Fisher
  modelF <- lm(exp_F, data = data)
  tauF <- summary(modelF)$coefficients[2, 1]
  seF <- summary(modelF)$coefficients[2, 2]
  inF <- if_in(tauF, seF)
  
  # output
  list <- list(tauF, seF, inF)
  names(list) <- c("estimator", "se", "is_in")
  return(list)
}

get_specific <- function(data, exp_sF, names_a)
{
  # order of data: covariates, A, B, Y
  
  # preparation
  tauFk <- rep(0, K)
  seFk <- rep(0, K)
 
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
    seFk[k] <- summary(modelFk)$coefficients[2, 2]
  }
  
  tauF <- tauFk%*%summary(data$B)/dim(data)[1]
  seF <- sqrt(seFk^2%*%(summary(data$B)/dim(data)[1])^2)
  inF <- if_in(tauF, seF)
  
  # output
  list <- list(tauF, seF, inF)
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
  # beta0 <- runif(5, -2, 2)
  # beta1 <- beta0 + runif(5, 0, 1)
  # beta1[3] <- runif(1, 0, 10)
  # dbeta <- beta1 - beta0
  # dbeta[3] <- beta1[3]
  # mux <- c(0, 2.3, 0.9, 0, 0.46)
  # tau <- as.numeric(2 + t(dbeta)%*%mux)
  # sd1 <- 8.841802
  # sd0 <- 5.813131
  
  # model 2
  # beta0 <- runif(5, -2, 2)
  # beta1 <- beta0
  # tau <- 2
  # sd1 <- 5.148434
  # sd0 <- 4.137511
  
  # model 3
  alp <- runif(4, -2, 2)
  alp[3] <- alp[3] + 2
  alp[4] <- alp[4]/5
  tau <- 4.810449
  sd1 <- 3.542675
  sd0 <- 1.432742
  
  sigma1 <- sd1/sqrt(3)
  sigma0 <- sd0
}

for(n in N)
{
  for(pi in PI)
  {
    # initialization
    {
      for(j in 1:4)
      {
        assign(paste0("tau", j, "_F"), rep(NA, S))
        assign(paste0("tau", j, "_sF"), rep(NA, S))
        
        assign(paste0("se", j, "_F"), rep(NA, S))
        assign(paste0("se", j, "_sF"), rep(NA, S))
      }
    }
    
    for(method in METHOD)
    {
      # print parameters
      print(paste(round(pi, 2), n, method, sep = "_"))
      
      # initialization of 'in'
      {
        for(j in 1:4)
        {
          assign(paste0("in", j, "_F"), 0)
          assign(paste0("in", j, "_sF"), 0)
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
          # X4 <- X4_5[, 1] + xi
          
          # model 3
          X4 <- (X4_5[, 1] > 0)*X4_5[, 1] + xi
          
          # generate Y
          eps1 <- rnorm(n, 0, sigma1)
          eps0 <- rnorm(n, 0, sigma0)
          
          # model 1
          # Xgen1 <- cbind(X1, X2, X3, X1*X4, X2*X5)
          # Xgen0 <- cbind(X1, X2, 0, X1*X4, X2*X5)
          # Y1 <- mu1 + 5*xi + Xgen1%*%beta1 + eps1
          # Y0 <- mu0 + Xgen0%*%beta0 + eps0
          
          # model 2
          # Xgen1 <- cbind(X1, X2, X3, X4, X5)
          # Xgen0 <- cbind(X1, X2, X3, X4, X5)
          # Y1 <- mu1 + 5*xi + Xgen1%*%beta1 + eps1
          # Y0 <- mu0 + Xgen0%*%beta0 + eps0
          
          # model 3
          Y1 <- mu1 + 5*xi + alp[1]*X1 + alp[2]*X2^2*X3 + X2*log(alp[3]*X3*log(X4+1)+1) + alp[4]*exp(X5) + eps1
          Y0 <- mu0 + alp[1]*X1^2 + alp[2]*X2*X3 + X2*log(alp[3]*X3*log(X4+1)+1) + eps0
          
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
              # Xgen1 <- cbind(X1, X2, X3, X1*X4, X2*X5)
              # Xgen0 <- cbind(X1, X2, 0, X1*X4, X2*X5)
              # Y1 <- mu1 + 5*xi + Xgen1%*%beta1 + eps1
              # Y0 <- mu0 + Xgen0%*%beta0 + eps0
              
              # model 2
              # Xgen1 <- cbind(X1, X2, X3, X4, X5)
              # Xgen0 <- cbind(X1, X2, X3, X4, X5)
              # Y1 <- mu1 + 5*xi + Xgen1%*%beta1 + eps1
              # Y0 <- mu0 + Xgen0%*%beta0 + eps0
              
              # model 3
              Y1 <- mu1 + 5*xi + alp[1]*X1 + alp[2]*X2^2*X3 + X2*log(alp[3]*X3*log(X4+1)+1) + alp[4]*exp(X5) + eps1
              Y0 <- mu0 + alp[1]*X1^2 + alp[2]*X2*X3 + X2*log(alp[3]*X3*log(X4+1)+1) + eps0
              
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
            exp1_sF <- "Y ~ A + X3 + X4 + X5 + X6 + X7"
            
            # names
            names1_a <- c("X3", "X4", "X5", "X6", "X7")
            
            # centralization
            data1c <- cbind(data1[, 1:9], as.data.frame(model.matrix(~B-1, data1))[, -1], data1[, 10:14])
            data1c <- data1c[, c(3:8, 10:12, 17, 9)]
            
            data1s <- data1[, c(3:9, 14)]
          }
          
          # stratum-common models
          {
            list1c <- get_common(data1c, exp1_F, names1_a)
            
            tau1_F[s] <- list1c$estimator
            se1_F[s] <- list1c$se
            in1_F <- in1_F + list1c$is_in
          }
          
          # stratum-specific models
          {
            list1s <- get_specific(data1s, exp1_sF, names1_a)
            
            tau1_sF[s] <- list1s$estimator
            se1_sF[s] <- list1s$se
            in1_sF <- in1_sF + list1s$is_in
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
            exp2_sF <- paste0("Y ~ A", xexp)
            
            # names
            names2_a <- c("X3", "X4", "X5", "X6", "X7")[1:(l-2)]
            
            # centralization
            data2c <- cbind(data2[, 1:(l+2)], as.data.frame(model.matrix(~B-1, data2))[, -1], data2[, (l+3):(l+7)])
            data2c <- data2c[, c(3:(l+1), (l+3):(l+5), l+10, l+2)]
            
            data2s <- data2[, c(3:(l+2), (l+7))]
          }
          
          # stratum-common models
          {
            list2c <- get_common(data2c, exp2_F, names2_a)
            
            tau2_F[s] <- list2c$estimator
            se2_F[s] <- list2c$se
            in2_F <- in2_F + list2c$is_in
          }
          
          # stratum-specific models
          {
            list2s <- get_specific(data2s, exp2_sF, names2_a)
            
            tau2_sF[s] <- list2s$estimator
            se2_sF[s] <- list2s$se
            in2_sF <- in2_sF + list2s$is_in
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
            exp3_sF <- "Y ~ A + X3 + X4 + X5 + X6 + X7"
            
            # names
            names3_a <- c("X3", "X4", "X5", "X6", "X7")
            
            # centralization
            data3c <- cbind(data3[, 1:9], as.data.frame(model.matrix(~B-1, data3))[, -1], data3[, 10:14])
            data3c <- data3c[, c(3:8, 10:12, 17, 9)]
            
            data3s <- data3[, c(3:9, 14)]
          }
          
          # stratum-common models
          {
            list3c <- get_common(data3c, exp3_F, names3_a)
            
            tau3_F[s] <- list3c$estimator
            se3_F[s] <- list3c$se
            in3_F <- in3_F + list3c$is_in
          }
          
          # stratum-specific models
          {
            list3s <- get_specific(data3s, exp3_sF, names3_a)
            
            tau3_sF[s] <- list3s$estimator
            se3_sF[s] <- list3s$se
            in3_sF <- in3_sF + list3s$is_in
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
            exp4_sF <- "Y ~ A + X3 + X4 + X5 + X6 + X7 + M4 + M5 + M6 + M7"
            
            # names
            names4_a <- c("X3", "X4", "X5", "X6", "X7", "M4", "M5", "M6", "M7")
            
            # centralization
            data4c <- cbind(data4[, 1:9], as.data.frame(model.matrix(~B-1, data4))[, -1], data4[, 10:14])
            data4c <- data4c[, c(3:7, 13:16, 8, 10:12, 17, 9)]
            
            data4s <- data4[, c(3:7, 10:13, 8:9, 14)]
          }
          
          # stratum-common models
          {
            list4c <- get_common(data4c, exp4_F, names4_a)
            
            tau4_F[s] <- list4c$estimator
            se4_F[s] <- list4c$se
            in4_F <- in4_F + list4c$is_in
          }
          
          # stratum-specific models
          {
            list4s <- get_specific(data4s, exp4_sF, names4_a)
            
            tau4_sF[s] <- list4s$estimator
            se4_sF[s] <- list4s$se
            in4_sF <- in4_sF + list4s$is_in
          }
        }
        
        if(!s%%1000)
          print(paste0(s/1000, "0%"))
        # cat(s)
      }
      
      ## output
      {
        estimator <- c(mean(tau1_F), mean(tau1_sF),
                       mean(tau2_F), mean(tau2_sF), 
                       mean(tau3_F), mean(tau3_sF), 
                       mean(tau4_F), mean(tau4_sF))
        
        bias <- estimator - tau
        
        SE <- c(mean(se1_F), mean(se1_sF), 
                mean(se2_F), mean(se2_sF), 
                mean(se3_F), mean(se3_sF), 
                mean(se4_F), mean(se4_sF))
        
        SD <- c(sd(tau1_F), sd(tau1_sF), 
                sd(tau2_F), sd(tau2_sF), 
                sd(tau3_F), sd(tau3_sF), 
                sd(tau4_F), sd(tau4_sF))
        
        CP <- c(in1_F/S, in1_sF/S,
                in2_F/S, in2_sF/S, 
                in3_F/S, in3_sF/S, 
                in4_F/S, in4_sF/S)
        
        RMSE <- sqrt(bias^2+SD^2)
        
        result <- data.frame(estimator, bias, SE, SD, CP, RMSE)
        
        write.csv(result, paste(paste("1_ols_7cov", round(pi, 2), n, method, "model3", sep = "_"), ".csv", sep = ""))
      }
    }
  }
}
