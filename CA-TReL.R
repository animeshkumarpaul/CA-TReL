
# ============================================================
# This implementation is adapted from the supplemental code of:
#
# "Tree-Based Reinforcement Learning for Estimating Optimal
# Dynamic Treatment Regimes"
#
# Source:
# https://pmc.ncbi.nlm.nih.gov/articles/instance/6457899/bin/NIHMS988847-supplement-Supplemental_B.zip
#
# The original code was used as the base implementation, and
# this version includes modifications for the current project.
# Author: Animesh Kumar Paul
# ============================================================

# functions
tree_lookahead_minsplit=0.05
#set.seed(seed_value)

# Compute restricted mean survival time (RMST) from a fitted survival curve.
# Integrates the estimated survival curve up to `t_max`.
calculate_rmst <- function(surv_fit, t_max = t_max_val) {
  # Extract survival times and probabilities at specified times up to t_max
  surv_summary <- summary(surv_fit, times = seq(0, t_max, by = 1))
  
  # Define the times and survival probabilities
  times <- surv_summary$time
  surv_probs <- surv_summary$surv
  
  # Handle NA values in survival probabilities by setting them to 0
  surv_probs[is.na(surv_probs)] <- 0
  
  # Ensure that `times` and `surv_probs` lengths match
  if (length(times) != length(surv_probs)) {
    stop("Error: Length of times and survival probabilities do not match.")
  }
  
  # Calculate time intervals
  time_diffs <- diff(c(0, times))
  
  # Check that `time_diffs` and `surv_probs` are the same length for element-wise multiplication
  if (length(time_diffs) != length(surv_probs)) {
    stop("Error: Length of time differences and survival probabilities do not match.")
  }
  
  # Calculate the RMST by summing the areas under each segment of the survival curve
  rmst <- sum(time_diffs * surv_probs)
  
  return(rmst)
}




# Randomly assign observations to K folds.
# Returns a length-N vector of fold labels.
split.sample<-function(K,N){
  rns<-runif(N,0,1)
  group<-rep(1,N)
  i=1
  while(i < K){
    group<-group+(rns>=quantile(rns,i/K))
    i=i+1
  }
  return(group)
}

# Sample treatment assignments from row-wise treatment probabilities.
# Each row is normalized internally before sampling.
A.sim<-function(matrix.pi){
  N<-nrow(matrix.pi) # sample size
  K<-ncol(matrix.pi) # treatment options
  if(N<=1 | K<=1) stop("Sample size or treatment options are insufficient!")
  if(min(matrix.pi)<0) stop("Treatment probabilities should not be negative!")
  
  # normalize probabilities to add up to 1 and simulate treatment A for each row
  pis<-apply(matrix.pi,1,sum)
  probs<-matrix(NA,N,K)
  A<-rep(NA,N)
  for(i in 1:N){
    probs[i,]<-matrix.pi[i,]/pis[i]
    A[i]<-sample(0:(K-1),1,prob=probs[i,])
  }
  A
}

# ------------------------------------------------------------
# Propensity-score estimation
# ------------------------------------------------------------

# Estimate treatment propensity scores with multinomial logistic regression.
# Returns the propensity matrix and fitted model.
M.propen<-function(A,Xs){
  if(ncol(as.matrix(A))!=1) stop("Cannot handle multiple stages of treatments together!")
  if(length(A)!= nrow(as.matrix(Xs))) stop("A and Xs do not match in dimension!")
  if(length(unique(A))<=1) stop("Treament options are insufficient!")
  class.A<-sort(unique(A))
  
  require(nnet)
  s.data<-data.frame(A,Xs)

  model<-capture.output(mlogit<-multinom(A ~., data=s.data))
  s.p<-predict(mlogit,s.data,"probs")
  if(length(class.A)==2){
    s.p<-cbind(1-s.p,s.p)
  }
  
  # Adjust probabilities to avoid exact 0 and 1 values
  s.p <- pmax(s.p, epsilon)          # Ensure no probabilities are below epsilon
  s.p <- pmin(s.p, 1 - epsilon)      # Ensure no probabilities exceed 1 - epsilon
  
   # Normalize probabilities row-wise to ensure row sums equal 1
  row_sums <- rowSums(s.p)           # Calculate row sums
  s.p <- s.p / row_sums              # Normalize each row to sum to 1
    
    
  colnames(s.p)<-paste("pi=",class.A,sep="")
  
  
  output<-list(s.p, mlogit)
  names(output)<-c("pis.hat","propenmodel")
  output  
}

# Estimate treatment propensity scores for censoring-aware workflows.
# Keeps a separate entry point for the censoring pipeline.
M.propenCensoring<-function(A,Xs){
  if(ncol(as.matrix(A))!=1) stop("Cannot handle multiple stages of treatments together!")
  if(length(A)!= nrow(as.matrix(Xs))) stop("A and Xs do not match in dimension!")
  if(length(unique(A))<=1) stop("Treament options are insufficient!")
  class.A<-sort(unique(A))
  
  require(nnet)
  s.data<-data.frame(A,Xs)

  model<-capture.output(mlogit<-multinom(A ~., data=s.data))
  s.p<-predict(mlogit,s.data,"probs")
  if(length(class.A)==2){
    s.p<-cbind(1-s.p,s.p)
  }
  
  # Adjust probabilities to avoid exact 0 and 1 values
  s.p <- pmax(s.p, epsilon)          # Ensure no probabilities are below epsilon
  s.p <- pmin(s.p, 1 - epsilon)      # Ensure no probabilities exceed 1 - epsilon
  
  # Normalize probabilities row-wise to ensure row sums equal 1
  row_sums <- rowSums(s.p)           # Calculate row sums
  s.p <- s.p / row_sums              # Normalize each row to sum to 1
  
  colnames(s.p)<-paste("pi=",class.A,sep="")
  
  output<-list(s.p, mlogit)
  names(output)<-c("pis.hat","propenCensoringmodel")
  output  
  
  
}


# Construct censoring-adjusted AIPCW pseudo-outcomes.
# Combines observed outcomes, propensity scores, outcome regression, and censoring survival.
mus.AIPCW<-function(Y,A,pis.hat,mus.reg, Delta, C.Sc_hat){
  class.A<-sort(unique(A))
  K<-length(class.A)
  N<-length(A)
  if(K<2 | N<2) stop("No multiple treatments or samples!")
  if(ncol(pis.hat)!=K | ncol(mus.reg)!=K | nrow(pis.hat)!=N | nrow(mus.reg)!=N) stop("Treatment, propensity or conditional means do not match!")
  
  
  mus.a<-matrix(NA,N,K)
  for(k in 1L:K){
    denom <- pmax(pis.hat[, k] * C.Sc_hat, 0.01)
    mus.a[, k] <- ((A == class.A[k]) * Delta / denom) * Y +
                  (1 - (A == class.A[k]) / pmax(pis.hat[, k], 0.01)) * mus.reg[, k] 
  }
  mus.a
}

# ------------------------------------------------------------
# Treatment-tree tuning
# ------------------------------------------------------------

# Select the best row from a tuning-results table.
# The optimization target is controlled by `tune_by`.
pick_best_tuning_result <- function(results, tune_by = c("aipw", "rmst")) {
  tune_by <- match.arg(tune_by)

  best_idx <- NA_integer_
  best_score <- -Inf

  for (i in seq_len(nrow(results))) {
    score_i <- results[i, tune_by][[1]]
    if (length(score_i) == 1L && is.finite(score_i) && score_i > best_score) {
      best_score <- score_i
      best_idx <- i
    }
  } 

  if (is.na(best_idx)) stop("No valid tuning result found.")

  list(
    best_idx    = best_idx,
    best_score  = best_score,
    best_model  = results[best_idx, "model"][[1]],
    best_params = results[best_idx, "params"][[1]],
    best_rmst   = results[best_idx, "rmst"][[1]],
    best_aipw   = results[best_idx, "aipw"][[1]]
  )
}


# Tune the censoring-aware stage-2 treatment tree.
# Searches over depth, split penalty, and minimum split size using validation performance.
tune_DTRtreeCensored_actg <- function(delta_, Y_, A_, H_, pis.hat_,t_max = 1000,mus.reg_=NULL,C.Sc_hat_=NULL,mus.hat_=NULL,
                                 depth_values = c(1,2,3,4,5),
                                 lambda_pct_values = c(0.01, 0.02, 0.05,0.08,0.1),
                                 minsplit_values = c(1,10,20,30,40,50,60,70,80), lookahead=FALSE,
                                 valid_data =  NULL, mus.hat_valid= NULL,
                                 RegModel= NULL,pis2model=NULL,C_Sc_hatmodel=NULL,
                                      tune_by = c("aipw", "rmst")
                                 ){


  
  # Initialize variables to store the best results
  best_rmst <- -Inf
  best_params <- list()
  best_model <- NULL
  
  # Use foreach for parallel grid search
  results <- foreach(depth = depth_values, .combine = 'rbind', .packages = c("survival"),.export = c("DTRtreeCensored","M.propenCensoring","best.H.lh_original","best.H","C.Sc_hat_fn", "mus.AIPCW","predict.DTR","tree_lookahead_minsplit",
     "calculate_rmst","stage1_cols","stage2_cols",
    "Opt.A","Split.X","Split.X.lh")) %:%
    foreach(lambda_pct = lambda_pct_values, .combine = 'rbind') %:%
    foreach(minsplit = minsplit_values, .combine = 'rbind') %dopar% {
    

    library(randomForestSRC)

      tree_model <- DTRtreeCensored(
        Delta= delta_, Y=Y_, A=A_, H = H_,
        pis.hat = pis.hat_, mus.reg = mus.reg_,C.Sc_hat=C.Sc_hat_,mus.hat= mus.hat_,
        depth = depth, lambda.pct = lambda_pct,
        minsplit = minsplit, lookahead = lookahead
      )
    

      x0<-valid_data[,stage1_cols] 
      x1<-valid_data[, stage2_cols] 
      A1<-valid_data$A1
      R1_censored<-valid_data$R1_censored
      eta<-valid_data$eta
      Y_v = valid_data$R2_censored[eta == 1]
      delta_v = valid_data$delta[eta == 1]
      A_v = valid_data$A2[eta == 1]
      
      
      
      temp_actions <- predict.DTR(tree_model[[1]], newdata = as.data.frame(cbind(x0,x1,A1,R1_censored)))[eta==1]
      current_aipcw = sum(mus.hat_valid[cbind(1:dim(mus.hat_valid)[[1]],temp_actions+1)]) 

        
       # Filter data based on predicted actions
      d_TRL <- data.frame(Y = Y_v, delta = delta_v, A = A_v)[A_v == temp_actions, ]
        
       if (dim(d_TRL)[[1]] > 0){
          # Fit a survival model for the filtered data
          km_TRL <- survfit(Surv(d_TRL$Y, d_TRL$delta) ~ 1, data = d_TRL)

          # Calculate RMST for the current policy
          current_rmst <- calculate_rmst(km_TRL, t_max = t_max)
           
      } else {
         current_rmst <- 0
      }     
        
        # Return results as a list
      list(rmst = current_rmst, aipw = current_aipcw, model = tree_model[[1]], actions = temp_actions,
         params = list( depth = depth, lambda_pct = lambda_pct, minsplit = minsplit))
    }
  
  best_res <- pick_best_tuning_result(results, tune_by = tune_by)


  rm(list=setdiff(ls(), c('best_res')))
  
  # Return the best model and corresponding hyperparameters
  return(list(best_model = best_res$best_model, best_params = best_res$best_params, best_rmst = best_res$best_rmst, best_aipcw=best_res$best_aipcw))
}



# Tune the stage-1 treatment tree.
# Searches over depth, split penalty, and minimum split size using validation performance.
tune_DTRtree<- function(eta_, delta_, Y_, A_, A2_,A2_opt, H_, pis.hat_,mus.hat_,
                                valid_data =  NULL, mus.hat_valid,  PO.tree_valid, t_max = 1000,
                                 depth_values = c(1,2,3,4,5),
                                 lambda_pct_values = c(0.01, 0.02, 0.05,0.08,0.1),
                                 minsplit_values = c(10,20,30,40,50,60,70,80), lookahead=FALSE,
                                 tune_by = c("aipw", "rmst")
                        ){
   


  
  # Initialize variables to store the best results
  best_rmst <- -Inf
  best_params <- list()
  best_model <- NULL
  library(doRNG)
  # Use foreach for parallel grid search #"Reg.muC_pesudo" 
  results <- foreach(depth = depth_values, .combine = 'rbind', .packages = c("survival"),.export = c("DTRtree","M.propen","best.H.lh_original","best.H","C.Sc_hat_fn", "mus.AIPW", 
                                                                               "stage1_cols","stage2_cols","mus.AIPCW","predict.DTR","calculate_rmst","tree_lookahead_minsplit",
    "Opt.A","Split.X","Split.X.lh")) %:%
    foreach(lambda_pct = lambda_pct_values, .combine = 'rbind') %:%
    foreach(minsplit = minsplit_values, .combine = 'rbind') %dopar% {
     
    library(randomForestSRC)
      
      tree_model <- DTRtree(Y=Y_, A=A_, H = H_,
        pis.hat = pis.hat_, mus.reg = NULL,mus.hat= mus.hat_,
        depth = depth, lambda.pct = lambda_pct,
        minsplit = minsplit, lookahead = lookahead
      )

      x0<-valid_data[,stage1_cols] 
      
      x1<-valid_data[, stage2_cols]
      
      A1<-valid_data$A1
      A2<-valid_data$A2
      R1_censored<-valid_data$R1_censored
      
      
      eta<-valid_data$eta
      delta_v = valid_data$delta  
      A_v = valid_data$A2
      
      
       
      # Predict actions for the training data
      temp_actions <- predict.DTR(tree_model[[1]], newdata = as.data.frame(x0))
     
      current_aipcw = sum(mus.hat_valid[cbind(1:dim(mus.hat_valid)[[1]],temp_actions+1)]) 
      
      d_TRL <- data.frame(Y = PO.tree_valid, delta = delta_v, A = A1, A2=A2, eta=eta, A2_opt=A2_opt)

   
        
      d_TRL<-subset(d_TRL, (A == temp_actions) & (A2==A2_opt))
      if (dim(d_TRL)[[1]] > 0){
          km_TRL <- survfit(Surv(d_TRL$Y, d_TRL$delta) ~ 1, data = d_TRL)
      
          # Calculate RMST for the current policy
          current_rmst <- calculate_rmst(km_TRL, t_max = t_max)
      } else {
         current_rmst <- 0
      }     

      # Return results as a list
      list(rmst = current_rmst,  aipw = current_aipcw, model = tree_model[[1]], actions = temp_actions,
         params = list(depth = depth, lambda_pct = lambda_pct, minsplit = minsplit))

    }
  
   best_res <- pick_best_tuning_result(results, tune_by = tune_by)

   rm(list=setdiff(ls(), c('best_res')))
  
  # Return the best model and corresponding hyperparameters
  return(list(best_model = best_res$best_model, best_params = best_res$best_params, best_rmst = best_res$best_rmst, best_aipcw=best_res$best_aipcw))
}



# ------------------------------------------------------------
# Treatment-tree fitting
# ------------------------------------------------------------

# Fit a censoring-aware dynamic treatment regime tree.
# Uses recursive split selection on treatment-specific pseudo-outcomes.
DTRtreeCensored<-function(Delta, Y,A,H,pis.hat=NULL,mus.reg=NULL,C.Sc_hat=NULL,mus.hat=NULL,depth=5,lambda.pct=0.05,minsplit=20,lookahead=F){
  # initialization
  # indicator for subset data
  n<-length(Y)
  I.node<-rep(1,n)
  class.A<-sort(unique(A))
  output<-matrix(NA,1,5)
  colnames(output)<-c("node","X","cutoff","mEy","trt")
    

  # expected outcome at root
  root<-Opt.A(A,mus.hat)
  Ey0<-root$Ey.opt1
  
  # split if improved at least lambda, as a percent of Ey0
  lambda<-abs(Ey0)*lambda.pct
  
  for(k in 1L:depth){
    output<-rbind(output,matrix(NA,2^k,5))
    output[,1]<-1L:(2^(k+1)-1)
    if(k==1L){
      # apply lookahead to the first split, the most important split
      # only to first split so as to save computation time
      # use a larger minsplit for the first split
      if(lookahead){
        best.H.1<-best.H.lh_original(H=H,A=A,mus.hat=mus.hat,minsplit=tree_lookahead_minsplit*n)
      } else{
        best.H.1<-best.H(H=H,A=A,mus.hat=mus.hat,minsplit=minsplit)
      }
      if(is.null(best.H.1)==F && best.H.1$mEy.opt1>Ey0+lambda){
        output[k,-1]<-c(best.H.1$X, best.H.1$X.subset, best.H.1$mEy.opt1, NA)
        I.node[I.node==k & H[,best.H.1$X] <= best.H.1$X.subset]<-2*k
        output[2*k,-1]<-c(NA,NA,NA,best.H.1$trt.L)
        I.node[I.node==k & H[,best.H.1$X] > best.H.1$X.subset]<-2*k+1
        output[2*k+1,-1]<-c(NA,NA,NA,best.H.1$trt.R)
      } else{
        output[k,4:5]<-c(root$Ey.opt1,root$trt.opt1)
        break
      }
    } else{
      for(j in (2^(k-1)):(2^k-1)){
        if(!is.na(output[trunc(j/2),2])){
          best.H.j<-best.H(H=H[I.node==j, ,drop=FALSE],A=A[I.node==j],mus.hat=mus.hat[I.node==j,],minsplit=minsplit)
          if(is.null(best.H.j)==F && best.H.j$mEy.opt1>output[trunc(j/2),4]+lambda){
            output[j,-1]<-c(best.H.j$X, best.H.j$X.subset, best.H.j$mEy.opt1, NA)
            I.node[I.node==j & H[,best.H.j$X] <= best.H.j$X.subset]<-2*j
            output[2*j,-1]<-c(NA,NA,NA,best.H.j$trt.L)
            I.node[I.node==j & H[,best.H.j$X] > best.H.j$X.subset]<-2*j+1
            output[2*j+1,-1]<-c(NA,NA,NA,best.H.j$trt.R)
          }
        }      
      }
      if(sum(is.na(output[(2^(k-1)):(2^k-1),2]))==2^(k-1)) break
    }
  }
  output<-output[!is.na(output[,2]) | !is.na(output[,5]),]
  return(list(output,mus.hat))
}


# Construct standard AIPW pseudo-outcomes.
# Combines observed outcomes, propensity scores, and outcome regression.
mus.AIPW<-function(Y,A,pis.hat,mus.reg,eps=0.01){
  class.A<-sort(unique(A))
  K<-length(class.A)
  N<-length(A)
  if(K<2 | N<2) stop("No multiple treatments or samples!")
  if(ncol(pis.hat)!=K | ncol(mus.reg)!=K | nrow(pis.hat)!=N | nrow(mus.reg)!=N) stop("Treatment, propensity or conditional means do not match!")
  
  #AIPW estimates
  mus.a<-matrix(NA,N,K)
  for(k in 1L:K){
    #mus.a[,k]<-(A==class.A[k])*Y/pis.hat[,k]+(1-(A==class.A[k])/pis.hat[,k])*mus.reg[,k]
    pi_k <- pmax(as.numeric(pis.hat[, k]), eps)
    I_k  <- as.numeric(A == class.A[k])

    mus.a[, k] <- I_k * Y / pi_k +
                  (1 - I_k / pi_k) * mus.reg[, k]
  }
  mus.a
}

# choose the optimal treatment with given mu's matrix

# ------------------------------------------------------------
# Tree split utilities
# ------------------------------------------------------------

# Choose the treatment with the largest average estimated outcome.
# Used for treatment assignment within a node.
Opt.A<-function(A,mus.hat){
  class.A<-sort(unique(A))
  if(length(class.A)==1){
    trt.opt1<-class.A
    Ey.opt1<-mean(mus.hat)
  } else{
    if(length(A)!= nrow(mus.hat) || length(class.A)!= ncol(mus.hat)){
      stop("Treatment options and mean matrix dimension do not match!")
    }
    
    # pick a single best treatment for all patients
    c.means<-apply(mus.hat,2,mean)    
    Ey.opt1<-max(c.means)
    trt.opt1<-class.A[which(c.means==Ey.opt1)]
      if (any (is.na(c.means))||all(is.nan(c.means))){
        print(trt.opt1)
        print(mus.hat)
    
    }
  }
    
  outs<-list(Ey.opt1,trt.opt1)
  names(outs)<-c("Ey.opt1","trt.opt1")
  outs
}

# combine matrices with different dimensions, add NA for additional rows/columns
# Combine two matrices by rows or columns with `NA` padding.
# Used when enumerating categorical split subsets.
combine.mat<-function(m1,m2,by="column"){
  nrow1<-nrow(m1);ncol1<-ncol(m1)
  nrow2<-nrow(m2);ncol2<-ncol(m2)
  if(by=="column"){
    combine<-matrix(NA,max(nrow1,nrow2),ncol1+ncol2)
    combine[1:nrow1,1:ncol1]<-m1
    combine[1:nrow2,(ncol1+1):(ncol1+ncol2)]<-m2
  }
  if(by=="row"){
    combine<-matrix(NA,nrow1+nrow2,max(ncol1,ncol2))
    combine[1:nrow1,1:ncol1]<-m1
    combine[(nrow1+1):(nrow1+nrow2),1:ncol2]<-m2
  }
  combine  
}

# splix data by X to fit child nodes, calculate new means for each child node
# Evaluate all candidate splits for one covariate.
# Returns the best split and implied left/right treatments.
Split.X<-function(X,A,mus.hat,minsplit=20){
  n<-length(X)
  X.val<-unique(X)
  n.X.val<-length(X.val)
  class.A<-sort(unique(A))
  
  if(n < 2*minsplit || n.X.val<2L || length(class.A)<2L) return(NULL)
  
  if(is.numeric(X)==T || is.ordered(X)==T || n.X.val==2L){
    X.val<-sort(X.val)
    # reduce computation by using quantiles
    if(n.X.val>100L){
      X.val<-quantile(X,1:100/100)
      n.X.val<-100L
    }
    Ey.opt1.X<-trt.left.X<-trt.right.X<-rep(NA,n.X.val-1)
    for(i in 1L:(n.X.val-1)){
      left<-which(X<=X.val[i])
      if(length(left)>=minsplit && length(left)<=n-minsplit){
        
        left.est<-Opt.A(A[left],mus.hat[left,which(class.A %in% unique(A[left]))])
        right.est<-Opt.A(A[-left],mus.hat[-left,which(class.A %in% unique(A[-left]))])
        trt.left.X[i]<-left.est$trt.opt1
        trt.right.X[i]<-right.est$trt.opt1
        Ey.opt1.X[i]<-length(left)/n*left.est$Ey.opt1+(1-length(left)/n)*right.est$Ey.opt1
      }
    }
    # pick the best split of X
    if(sum(!is.na(Ey.opt1.X))>0L){
      mEy.opt1<-max(Ey.opt1.X, na.rm=T)
      cutoff1<-which(Ey.opt1.X==mEy.opt1)[1]
      X.cutoff<-X.val[cutoff1]
      trt.L<-trt.left.X[cutoff1]
      trt.R<-trt.right.X[cutoff1]
      
      output<-data.frame(X.cutoff, mEy.opt1, trt.L, trt.R)
      names(output)<-c("X.subset","mEy.opt1","trt.L","trt.R")
    } else{
      return(NULL)
    }
    
  }
  
  if(is.numeric(X)==F && is.ordered(X)==F && n.X.val>2L){    
    n.X.combo<-2^(n.X.val-1)-1
    X.combo<-combn(X.val,1)
    if(n.X.val>3L && n.X.val%%2==1L){
      for(k in 2L:(n.X.val-1)/2) X.combo<-combine.mat(X.combo,combn(X.val,k))
    }
    if(n.X.val>3L && n.X.val%%2==0L){
      for(k in 2L:(n.X.val/2)){
        if(k<(n.X.val/2)) X.combo<-combine.mat(X.combo,combn(X.val,k))
        if(k==(n.X.val/2)){
          temp.mat<-combn(X.val[-1],k-1)
          first.row<-rep(X.val[1],ncol(temp.mat))
          X.combo<-combine.mat(X.combo,rbind(first.row,temp.mat))
        }
      }
    }
    
    Ey.opt1.X<-trt.left.X<-trt.right.X<-rep(NA,n.X.combo)
    for(i in 1L:n.X.combo){
      left<-which(X %in% X.combo[,i])
      if(length(left)>=minsplit && length(left)<=n-minsplit){
        
        left.est<-Opt.A(A[left],mus.hat[left,which(class.A %in% unique(A[left]))])
        right.est<-Opt.A(A[-left],mus.hat[-left,which(class.A %in% unique(A[-left]))])
       
        trt.left.X[i]<-left.est$trt.opt1
        trt.right.X[i]<-right.est$trt.opt1
        Ey.opt1.X[i]<-length(left)/n*left.est$Ey.opt1+(1-length(left)/n)*right.est$Ey.opt1
      }
    }
    # pick the best split of X
    if(sum(!is.na(Ey.opt1.X))>0L){
      mEy.opt1<-max(Ey.opt1.X, na.rm=T)
      cutoff1<-which(Ey.opt1.X==mEy.opt1)[1]
      X.subset<-X.combo[,cutoff1]
      # change a vector into a single string while removing NA's
      X.subset<-paste(X.subset[!is.na(X.subset)], collapse=" ")
      trt.L<-trt.left.X[cutoff1]
      trt.R<-trt.right.X[cutoff1]
      
      output<-data.frame(X.subset, mEy.opt1, trt.L, trt.R)
      names(output)<-c("X.subset","mEy.opt1","trt.L","trt.R")
    } else{
      return(NULL)
    }    
  }  
  return(output)
}


### pick the best X for split
# Find the best split across all covariates for the current node.
# Returns `NULL` when no useful split is available.
best.H<-function(H,A,mus.hat,minsplit=20){
  p<-ncol(H)
  output<-as.data.frame(matrix(NA,p,5))
  output[,1]<-1:p
  colnames(output)<-c("X","X.subset","mEy.opt1","trt.L","trt.R")
  
  for(i in 1:p){
    split.i<-Split.X(X=H[,i],A=A,mus.hat=mus.hat,minsplit=minsplit)
    
    if(!is.null(split.i)) output[i,-1]<-split.i
  }
  if(sum(!is.na(output$mEy.opt1))>0L){
    max.p<-which(output$mEy.opt1==max(output$mEy.opt1,na.rm=T))[1]    
    opt.output<-output[max.p,]
    if(opt.output$trt.L==opt.output$trt.R){
      return(NULL)
    } else{
      return(opt.output)
    }    
  } else{
    return(NULL)
  }  
}

# lookahead
# split X with looking head for 1 more step
# Evaluate one-step lookahead splits for a numeric or ordinal covariate.
# Used to improve the first split when lookahead is enabled.
Split.X.lh<-function(X,A,H,mus.hat,minsplit=20){
  n<-length(X)
  X.val<-unique(X)
  n.X.val<-length(X.val)
  class.A<-sort(unique(A))
  
  if(n < 2*minsplit || n.X.val<2L || length(class.A)<2L) return(NULL)
  
  if(is.numeric(X)==T || is.ordered(X)==T || n.X.val==2L){
    X.val<-sort(X.val)
    # reduce computation by using quantiles
    if(n.X.val>100L){
      X.val<-quantile(X,1:100/100)
      n.X.val<-100L
    }
    Ey.opt1.X<-Ey.opt2.X<-trt.left.X<-trt.right.X<-rep(NA,n.X.val-1)
    for(i in 1L:(n.X.val-1)){
      left<-which(X<=X.val[i])
      if(length(left) >= minsplit && length(left) <= n-minsplit){
        # further split left and right
        # lookahead one step
        best.H.L<-best.H.R<-NULL
        if(length(left)>= 2*minsplit){
            
          best.H.L<-best.H(H=H[left,],A=A[left],
                           mus.hat=mus.hat[left,which(class.A %in% unique(A[left]))],minsplit=minsplit)
        }
        if(n-length(left)>= 2*minsplit){
        
          best.H.R<-best.H(H=H[-left,],A=A[-left],
                           mus.hat=mus.hat[-left,which(class.A %in% unique(A[-left]))],minsplit=minsplit)
        }
        # if unable to further split, then pick 1 treatment
        left.est<-Opt.A(A[left],mus.hat[left,which(class.A %in% unique(A[left]))])
        right.est<-Opt.A(A[-left],mus.hat[-left,which(class.A %in% unique(A[-left]))])
        
        trt.left.X[i]<-left.est$trt.opt1
        trt.right.X[i]<-right.est$trt.opt1
        
        if(!is.null(best.H.L)){
          left.Ey<-best.H.L$mEy.opt1
        } else{
          left.Ey<-left.est$Ey.opt1
        }
        if(!is.null(best.H.R)){
          right.Ey<-best.H.R$mEy.opt1
        } else{
          right.Ey<-right.est$Ey.opt1
        }
        # the max Ey after assigning 2 treatments to two child nodes is used for later splits
        Ey.opt1.X[i]<-length(left)/n*left.est$Ey.opt1+(1-length(left)/n)*right.est$Ey.opt1
        
        # the max Ey if lookahead is used to choose the optimal X and its threshould
        Ey.opt2.X[i]<-length(left)/n*left.Ey+(1-length(left)/n)*right.Ey
      }
    }
    # pick the best split of X
    if(sum(!is.na(Ey.opt1.X))>0L & sum(!is.na(Ey.opt2.X))>0L){
      mEy.opt1<-max(Ey.opt1.X, na.rm=T)
      mEy.opt2<-max(Ey.opt2.X, na.rm=T)
      # based on lookahead
      cutoff<-which(Ey.opt2.X==mEy.opt2)[1]
      X.cutoff<-X.val[cutoff]
      trt.L<-trt.left.X[cutoff]
      trt.R<-trt.right.X[cutoff]
      
      output<-data.frame(X.cutoff, mEy.opt1, trt.L, trt.R)
      names(output)<-c("X.subset","mEy.opt1","trt.L","trt.R")
    } else{
      return(NULL)
    }    
  }else{
    stop("Lookahead currently only supports numerical or ordinal covariates!")
  }  
  
  return(output)
}


# Serial one-step lookahead split search across covariates.
# Baseline implementation of the lookahead search.
best.H.lh_original<-function(H,A,mus.hat,minsplit=20){
  p<-ncol(H)
   
    
  output<-as.data.frame(matrix(NA,p,5))
  output[,1]<-1:p
  colnames(output)<-c("X","X.subset","mEy.opt1","trt.L","trt.R")
  
  for(i in 1:p){
    split.i<-Split.X.lh(X=H[,i],A=A,H=H,mus.hat=mus.hat,minsplit=minsplit)
    
    if(!is.null(split.i)) output[i,-1]<-split.i
  }
  if(sum(!is.na(output$mEy.opt1))>0L){
    max.p<-which(output$mEy.opt1==max(output$mEy.opt1,na.rm=T))[1]    
    opt.output<-output[max.p,]
    if(opt.output$trt.L==opt.output$trt.R){
      return(NULL)
    } else{
      return(opt.output)
    }    
  } else{
    return(NULL)
  }  
}

# Fit a standard dynamic treatment regime tree without censoring adjustment.
# Uses treatment-specific AIPW pseudo-outcomes.
DTRtree<-function(Y,A,H,pis.hat=NULL,mus.reg=NULL,mus.hat=NULL, depth=5,lambda.pct=0.05,minsplit=20,lookahead=F){
  # initialization
  # indicator for subset data
  n<-length(Y)
  I.node<-rep(1,n)
  class.A<-sort(unique(A))
  output<-matrix(NA,1,5)
  colnames(output)<-c("node","X","cutoff","mEy","trt")

  
  
  # expected outcome at root
  root<-Opt.A(A,mus.hat)
  Ey0<-root$Ey.opt1
  
  # split if improved at least lambda, as a percent of Ey0
  lambda<-abs(Ey0)*lambda.pct
  
  for(k in 1L:depth){
    output<-rbind(output,matrix(NA,2^k,5))
    output[,1]<-1L:(2^(k+1)-1)
    if(k==1L){
      # apply lookahead to the first split, the most important split
      # only to first split so as to save computation time
      # use a larger minsplit for the first split
      if(lookahead){
        best.H.1<-best.H.lh_original(H=H,A=A,mus.hat=mus.hat,minsplit=tree_lookahead_minsplit*n)
      } else{
        best.H.1<-best.H(H=H,A=A,mus.hat=mus.hat,minsplit=minsplit)
      }
      if(is.null(best.H.1)==F && best.H.1$mEy.opt1>Ey0+lambda){
        output[k,-1]<-c(best.H.1$X, best.H.1$X.subset, best.H.1$mEy.opt1, NA)
        I.node[I.node==k & H[,best.H.1$X] <= best.H.1$X.subset]<-2*k
        output[2*k,-1]<-c(NA,NA,NA,best.H.1$trt.L)
        I.node[I.node==k & H[,best.H.1$X] > best.H.1$X.subset]<-2*k+1
        output[2*k+1,-1]<-c(NA,NA,NA,best.H.1$trt.R)
      } else{
        output[k,4:5]<-c(root$Ey.opt1,root$trt.opt1)
        break
      }
    } else{
      for(j in (2^(k-1)):(2^k-1)){
        if(!is.na(output[trunc(j/2),2])){
          best.H.j<-best.H(H=H[I.node==j,],A=A[I.node==j],mus.hat=mus.hat[I.node==j,],minsplit=minsplit)
          if(is.null(best.H.j)==F && best.H.j$mEy.opt1>output[trunc(j/2),4]+lambda){
            output[j,-1]<-c(best.H.j$X, best.H.j$X.subset, best.H.j$mEy.opt1, NA)
            I.node[I.node==j & H[,best.H.j$X] <= best.H.j$X.subset]<-2*j
            output[2*j,-1]<-c(NA,NA,NA,best.H.j$trt.L)
            I.node[I.node==j & H[,best.H.j$X] > best.H.j$X.subset]<-2*j+1
            output[2*j+1,-1]<-c(NA,NA,NA,best.H.j$trt.R)
          }
        }      
      }
      if(sum(is.na(output[(2^(k-1)):(2^k-1),2]))==2^(k-1)) break
    }
  }
  output<-output[!is.na(output[,2]) | !is.na(output[,5]),]
  return(list(output,mus.hat))
}



# Predict treatment assignments from a fitted treatment tree.
# Each observation is routed until a terminal treatment node is reached.
predict.DTR<-function(treeout,newdata){
  n<-nrow(newdata)
  predicts<-rep(NA,n)
  
  # treeout is supposed to be a matrix
  # if there is no split
  if(length(treeout)==5){
    predicts<-rep(treeout[5],n)
  } else{ # if there are splits
    treeout<-as.data.frame(treeout)
    newdata<-as.data.frame(newdata)
        
    for(i in 1:n){
      nd<-1
      while(is.na(treeout$trt[treeout$node==nd])){
        if(newdata[i,treeout$X[treeout$node==nd]] <= treeout$cutoff[treeout$node==nd]){
          nd=2*nd
        } else{
          nd=2*nd+1
        }
      }
      predicts[i]<-treeout$trt[treeout$node==nd]
    }
  }
  return(predicts)
}



# ------------------------------------------------------------
# Probability and label utilities
# ------------------------------------------------------------

# Align a probability matrix to treatment labels `0:(K - 1)`.
# Useful when predicted-probability columns appear in a different order.
align_prob_matrix <- function(pis, K, eps = 1e-12) {
  pis <- as.matrix(pis)
  n <- nrow(pis)

  if (ncol(pis) == K) {
    pis <- pmax(pis, eps)
    return(pis / rowSums(pis))
  }

  # try to align by column names "0","1","2" if present
  out <- matrix(eps, nrow = n, ncol = K)
  colnames(out) <- as.character(0:(K-1))

  if (!is.null(colnames(pis))) {
    hit <- intersect(colnames(pis), colnames(out))
    out[, hit] <- pmax(pis[, hit, drop = FALSE], eps)
  } else {
    # fallback: fill first columns
    out[, seq_len(min(K, ncol(pis)))] <- pmax(pis[, seq_len(min(K, ncol(pis))), drop = FALSE], eps)
  }

  out / rowSums(out)
}


# Convert treatment labels to the internal `0:(K - 1)` convention.
# If labels are supplied as `1:K`, they are shifted to start at zero.
as_action_0K1 <- function(a, K) {
  a <- as.integer(a)
  if (all(a %in% 1:K)) a <- a - 1L
  a
}



# ------------------------------------------------------------
# Censoring-model helpers
# ------------------------------------------------------------

# Estimate the censoring survival function with a random survival forest.
# Returns subject-specific `Ghat` values and the fitted censoring model.
C.Sc_hat_fn <- function(Y, A, H, Delta,
                        ntree = NULL,
                        nodesize = NULL,
                        mtry = NULL,
                        nsplit = NULL,
                        nodedepth = NULL,
                        splitrule = "logrank",
                        eps = 1e-6) {
  
  n <- length(Y)
  if (length(A) != n || length(Delta) != n) {
    stop("Y, A, and Delta must have the same length.")
  }
  if (nrow(as.matrix(H)) != n) {
    stop("H must have the same number of rows as Y.")
  }
  
  H_df <- as.data.frame(H)
  if (is.null(colnames(H_df))) {
    colnames(H_df) <- paste0("H", seq_len(ncol(H_df)))
  }
  
  censor_event <- 1 - Delta
  
  # predictors only
  xdat <- data.frame(H_df, A = A)
  
  # training data = predictors + outcome for censoring process
  fitdat <- data.frame(
    Y = Y,
    censor_event = censor_event,
    xdat
  )
  
  if (is.null(mtry)) {
    p <- ncol(xdat)
    mtry <- max(1, floor(sqrt(p)))
  }
  
  censoring_model <- randomForestSRC::rfsrc(
    Surv(Y, censor_event) ~ .,
    data = fitdat,
    ntree = ntree,
    nodesize = nodesize,
    mtry = mtry,
    nsplit = nsplit,
    nodedepth = nodedepth,
    splitrule = splitrule,
    #forest = TRUE
  )
  
  pred <- predict(censoring_model, newdata = xdat)

  times <- pred$time.interest
  surv  <- pred$survival
  
  idx <- findInterval(Y, times)
  
  G_hat <- ifelse(
    idx == 0,
    1,
    surv[cbind(seq_along(Y), pmax(idx, 1))]
  )
  
  G_hat[G_hat < eps] <- eps
  
  list(
    Ghat = as.numeric(G_hat),
    model = censoring_model
  )
}



# ------------------------------------------------------------
# Random survival forest utilities
# ------------------------------------------------------------

# Predict RMST from a fitted random survival forest.
# Integrates the predicted survival curve up to `t_max`.
predict_rmst_from_rsf <- function(fit, newdata, t_max) {
  pr <- predict(fit, newdata = newdata)

  times <- pr$time.interest
  if (length(times) == 0L) stop("predict() returned no time points.")

  keep <- which(times <= t_max)

  # if no forest time is <= t_max, use the first time point
  if (length(keep) == 0L) {
    keep <- 1L
  }

  times_use <- times[keep]
  surv_use  <- pr$survival[, keep, drop = FALSE]

  # extend the last survival level to t_max if needed
  if (max(times_use) < t_max) {
    dt <- diff(c(0, times_use, t_max))
    surv_ext <- cbind(surv_use, surv_use[, ncol(surv_use), drop = FALSE])
  } else {
    dt <- diff(c(0, times_use))
    surv_ext <- surv_use
  }

  as.numeric(surv_ext %*% dt)
}

# Predict censoring survival probabilities from a fitted censoring model.
# Predictions are truncated below by `eps` for numerical stability.
predict_Ghat_from_censor_model <- function(censoring_model, Y_eval, Hc, A_last, eps = 1e-6) {
  n <- length(Y_eval)

  Hc_df <- as.data.frame(Hc)
  if (nrow(Hc_df) != n) stop("Hc and Y_eval do not match in size.")
  if (length(A_last) != n) stop("A_last and Y_eval do not match in size.")

  Hc_df <- fix_char_to_factor(Hc_df)

  # use factor, not character
  A_last <- factor(A_last)

  newdata <- data.frame(Hc_df, A = A_last)
  newdata <- fix_char_to_factor(newdata)

  pr <- predict(censoring_model, newdata = newdata)
  times <- pr$time.interest

  if (length(times) == 0L) stop("Censoring model predict() returned no time points.")

  idx <- findInterval(Y_eval, times)

  Ghat <- ifelse(
    idx == 0L,
    1,
    pr$survival[cbind(seq_len(n), pmax(idx, 1L))]
  )

  pmax(as.numeric(Ghat), eps)
}

# Create truncated-RMST targets and observability indicators.
# Used when scoring censoring-aware regression models.
make_truncated_rmst_target <- function(Y, Delta, t_max) {
  Y_tilde_tau <- pmin(Y, t_max)

  Delta_tau <- as.integer(
    (Y <= t_max & Delta == 1) | (Y > t_max)
  )

  list(
    Y_tilde_tau = as.numeric(Y_tilde_tau),
    Delta_tau   = Delta_tau
  )
}

# Build training data for censoring-aware outcome regression.
# Supports one- and two-stage setting
build_regmuc_train_data <- function(Y, As, H, Delta,
                                    treat_levels,
                                    prev_levels = NULL) {
  n <- length(Y)

  if (length(Delta) != n) stop("Y and Delta must have same length.")
  if (nrow(as.matrix(As)) != n) stop("As and Y do not match.")
  if (nrow(as.matrix(H)) != n) stop("H and Y do not match.")

  As_mat <- as.matrix(As)
  Ts <- ncol(As_mat)

  if (!(Ts %in% c(1L, 2L))) {
    stop("Only Ts = 1 or Ts = 2 supported.")
  }

  H_df <- as.data.frame(H, stringsAsFactors = FALSE)

  if (is.null(colnames(H_df))) {
    colnames(H_df) <- paste0("H", seq_len(ncol(H_df)))
  }

  H_df <- fix_char_to_factor(H_df)
  colnames(H_df) <- make.names(colnames(H_df), unique = TRUE)

  out <- data.frame(
    time   = as.numeric(Y),
    status = as.integer(Delta),
    H_df,
    stringsAsFactors = FALSE
  )

  if (Ts == 2L) {
    out$A_prev <- factor(As_mat[, 1], levels = prev_levels)
  }

  out$A_last <- factor(As_mat[, Ts], levels = treat_levels)

  out <- fix_char_to_factor(out)
  colnames(out) <- make.names(colnames(out), unique = TRUE)

  if (!("time" %in% names(out))) stop("Column 'time' missing.")
  if (!("status" %in% names(out))) stop("Column 'status' missing.")
  if (anyDuplicated(names(out))) stop("Duplicate column names in training data.")
  if (ncol(out) <= 2) stop("No predictors found for RSF.")

  out
}

# Predict the observed-arm mean outcome under a fitted censoring-aware model.
# Used inside cross-validation and scoring.
predict_observed_mu_regmuc <- function(RegModel, As, H, treat_levels, prev_levels = NULL, t_max) {
  As_mat <- as.matrix(As)
  Ts <- ncol(As_mat)

  H_df <- as.data.frame(H)
  if (is.null(colnames(H_df))) {
    colnames(H_df) <- paste0("H", seq_len(ncol(H_df)))
  }

  if (Ts == 1L) {
    nd <- data.frame(
      H_df,
      A_last = factor(as.character(As_mat[, 1]), levels = treat_levels)
    )
  } else if (Ts == 2L) {
    nd <- data.frame(
      H_df,
      A_prev = factor(as.character(As_mat[, 1]), levels = prev_levels),
      A_last = factor(as.character(As_mat[, 2]), levels = treat_levels)
    )
  } else {
    stop("This implementation currently supports Ts = 1 or Ts = 2.")
  }

  predict_rmst_from_rsf(RegModel, newdata = nd, t_max = t_max)
}

# Predict treatment-specific means for all final-stage treatments.
# Returns an `n x K` matrix of fitted mean outcomes.
predict_mus_regmuc_matrix <- function(RegModel, As, H, treat_levels, prev_levels = NULL, t_max) {
  As_mat <- as.matrix(As)
  Ts <- ncol(As_mat)
  n <- nrow(As_mat)
  K <- length(treat_levels)

  H_df <- as.data.frame(H)
  if (is.null(colnames(H_df))) {
    colnames(H_df) <- paste0("H", seq_len(ncol(H_df)))
  }

  mus.reg <- matrix(NA_real_, nrow = n, ncol = K)
  colnames(mus.reg) <- paste0("trt_", treat_levels)

  if (Ts == 1L) {
    for (k in seq_len(K)) {
      nd <- data.frame(
        H_df,
        A_last = factor(rep(treat_levels[k], n), levels = treat_levels)
      )
      mus.reg[, k] <- predict_rmst_from_rsf(RegModel, newdata = nd, t_max = t_max)
    }
  } else if (Ts == 2L) {
    A_prev_obs <- factor(as.character(As_mat[, 1]), levels = prev_levels)

    for (k in seq_len(K)) {
      nd <- data.frame(
        H_df,
        A_prev = A_prev_obs,
        A_last = factor(rep(treat_levels[k], n), levels = treat_levels)
      )
      mus.reg[, k] <- predict_rmst_from_rsf(RegModel, newdata = nd, t_max = t_max)
    }
  } else {
    stop("This implementation currently supports Ts = 1 or Ts = 2.")
  }

  mus.reg
}

# Score a censoring-aware regression model with IPCW loss for truncated RMST.
# Lower values indicate better performance.
score_regmuc_ipcw_trunc_rmst <- function(Y, Delta, mu_hat_obs, Ghat_tau, t_max) {
  trg <- make_truncated_rmst_target(Y = Y, Delta = Delta, t_max = t_max)

  Y_tilde_tau <- trg$Y_tilde_tau
  Delta_tau   <- trg$Delta_tau

  if (length(mu_hat_obs) != length(Y_tilde_tau)) stop("mu_hat_obs length mismatch.")
  if (length(Ghat_tau) != length(Y_tilde_tau)) stop("Ghat_tau length mismatch.")

  w <- Delta_tau / Ghat_tau
  mean(w * (Y_tilde_tau - mu_hat_obs)^2, na.rm = TRUE)
}




# Refit the final censoring-aware outcome-regression model.
# Keeps the return structure compatible with the original workflow.
Reg.muC_final <- function(Y, As, H, Delta,
                          t_max,
                          ntree = NULL,
                          nodesize = NULL,
                          mtry = NULL,
                          nsplit = NULL,
                          nodedepth = NULL,
                          splitrule = "logrank") {

  if (nrow(as.matrix(As)) != nrow(as.matrix(H))) {
    stop("Treatment and Covariates do not match in dimension!")
  }

  Ts <- ncol(as.matrix(As))
  N  <- nrow(as.matrix(As))

  if (!(Ts %in% c(1L, 2L))) {
    stop("This implementation currently supports Ts = 1 or Ts = 2.")
  }

  if (length(Y) != N || length(Delta) != N) {
    stop("Y, Delta, As, and H must have the same length.")
  }

  As_mat <- as.matrix(As)
  H_df   <- as.data.frame(H)

  if (is.null(colnames(H_df))) {
    colnames(H_df) <- paste0("H", seq_len(ncol(H_df)))
  }

if (Ts == 1L) {
  A_last <- factor(As_mat[, 1])
  treat_levels <- levels(A_last)
  prev_levels <- NULL
} else {
  A_prev <- factor(As_mat[, 1])
  A_last <- factor(As_mat[, 2])
  treat_levels <- levels(A_last)
  prev_levels <- levels(A_prev)
}
H_df <- fix_char_to_factor(H_df)
  if (length(treat_levels) < 2L) stop("No multiple treatment options!")

  train_dat <- build_regmuc_train_data(
    Y = Y,
    As = As_mat,
    H = H_df,
    Delta = Delta,
    treat_levels = treat_levels,
    prev_levels = prev_levels
  )
rhs_vars <- setdiff(names(train_dat), c("time", "status"))
    if (length(rhs_vars) == 0L) stop("No RHS predictors available for rfsrc().")

    fml <- as.formula(
      paste0("Surv(time, status) ~ ", paste(rhs_vars, collapse = " + "))
    )

    
  RegModel <- randomForestSRC::rfsrc(
    fml,
      #survival::Surv(time, status) ~ .,
    data = train_dat,
    ntree = ntree,
    nodesize = nodesize,
    mtry = mtry,
    nsplit = nsplit,
    nodedepth = nodedepth,
    splitrule = splitrule,
    #forest = TRUE
  )

  mus.reg <- predict_mus_regmuc_matrix(
    RegModel = RegModel,
    As = As_mat,
    H = H_df,
    treat_levels = treat_levels,
    prev_levels = prev_levels,
    t_max = t_max
  )

  output <- list(
    mus.reg  = mus.reg,
    RegModel = RegModel
  )

  return(output)
}


# Generate treatment-specific predictions from an already fitted censoring-aware model.
# Useful when a regression model is trained once and reused later
Reg.muC_Pseudo <- function(Y, As, H, Delta,
                          t_max,
                          RegModel) {

  if (nrow(as.matrix(As)) != nrow(as.matrix(H))) {
    stop("Treatment and Covariates do not match in dimension!")
  }

  Ts <- ncol(as.matrix(As))
  N  <- nrow(as.matrix(As))

  if (!(Ts %in% c(1L, 2L))) {
    stop("This implementation currently supports Ts = 1 or Ts = 2.")
  }

  if (length(Y) != N || length(Delta) != N) {
    stop("Y, Delta, As, and H must have the same length.")
  }

  As_mat <- as.matrix(As)
  H_df   <- as.data.frame(H)

  if (is.null(colnames(H_df))) {
    colnames(H_df) <- paste0("H", seq_len(ncol(H_df)))
  }

if (Ts == 1L) {
  A_last <- factor(As_mat[, 1])
  treat_levels <- levels(A_last)
  prev_levels <- NULL
} else {
  A_prev <- factor(As_mat[, 1])
  A_last <- factor(As_mat[, 2])
  treat_levels <- levels(A_last)
  prev_levels <- levels(A_prev)
}
H_df <- fix_char_to_factor(H_df)
  if (length(treat_levels) < 2L) stop("No multiple treatment options!")

  mus.reg <- predict_mus_regmuc_matrix(
    RegModel = RegModel,
    As = As_mat,
    H = H_df,
    treat_levels = treat_levels,
    prev_levels = prev_levels,
    t_max = t_max
  )

  output <- list(
    mus.reg  = mus.reg,
    RegModel = RegModel
  )

  return(output)
}

# ------------------------------------------------------------
# Validation-set pseudo-outcome helpers
# ------------------------------------------------------------

# Compute censoring-adjusted pseudo-outcomes on a validation set.
# Combines fitted propensity, outcome, and censoring models on stage-2 data.
compute_aipcw_validset <- function(valid_data,
                                   pis2model,
                                   RegModel,
                                   C_Sc_hatmodel,
                                   cfg,
                                   K,
                                   epsilon = 1e-6,
                                   eps_censor = 1e-6) {
  
  data <- valid_data
  keep <- data$eta == 1
  
  if (!any(keep)) {
    stop("No rows with eta == 1 in valid_data.")
  }
  
  # -----------------------------
  # 1) Validation subset
  # -----------------------------
  x0 <- data[, stage1_cols, drop = FALSE]
  x1 <- data[, stage2_cols, drop = FALSE]
  
  x0_v <- x0[keep, , drop = FALSE]
  x1_v <- x1[keep, , drop = FALSE]
  
  A1_v <- data$A1[keep]
  A2_v <- data$A2[keep]
  R1_v <- data$R1_censored[keep]
  Y_v  <- data$R2_censored[keep]
  delta_v <- data$delta[keep]
  
  n <- length(Y_v)
  class.A <- sort(unique(A2_v))
  KT <- length(class.A)
  
  # -----------------------------
  # 2) Propensity model for stage 2
  # Must match the TRAINING code exactly
  # -----------------------------
  if (cfg$logit == "r") {
    
    # Randomized / constant propensity
    pis.hat <- matrix(NA_real_, n, K)
    for (a in 0:(K - 1)) {
      pis.hat[, a + 1] <- mean(A2_v == a)
    }
    
  } else {
    
    if (cfg$logit == "t") {
      
      if (K == 3) {
        Xs_valid <- cbind(
          data$R1_censored[keep],
          data$Platelet_Count_1[keep],
          data$Glucose_1[keep],
          data$Sodium_1[keep]
        )
      } else if (K == 2) {
        Xs_valid <- cbind(
          data$R1_censored[keep],
          data$Glucose_1[keep]
          #x1_v
        )
      } else {
        stop("Validation stage2 propensity not implemented for cfg$logit='t' and K=", K)
      }
      
    } else if (cfg$logit == "f") {
      
      Xs_valid <- cbind(
        data$R1_censored[keep],
        data$Hematocrit_1[keep]
      )
      
    } else {
      stop("cfg$logit must be one of {'r','t','f'}.")
    }
    
    Xs_valid <- as.data.frame(Xs_valid)
    
    # pis2model was trained with unnamed cbind() -> X1, X2, ...
    pis_terms <- attr(terms(pis2model), "term.labels")
    
    if (length(pis_terms) != ncol(Xs_valid)) {
      stop(
        paste0(
          "Propensity predictor count mismatch: pis2model expects ",
          length(pis_terms),
          " predictors, but validation data has ",
          ncol(Xs_valid),
          "."
        )
      )
    }
    
    names(Xs_valid) <- pis_terms
    
    s.p <- predict(pis2model, newdata = Xs_valid, type = "probs")
    
    # For binary treatment, multinom may return a vector
    if (is.null(dim(s.p))) {
      s.p <- cbind(1 - s.p, s.p)
    } else {
      s.p <- as.matrix(s.p)
    }
    
    # keep column order aligned with class.A
    if (!is.null(colnames(s.p))) {
      wanted <- as.character(class.A)
      if (all(wanted %in% colnames(s.p))) {
        s.p <- s.p[, wanted, drop = FALSE]
      }
    }
    
    s.p <- pmax(s.p, epsilon)
    s.p <- pmin(s.p, 1 - epsilon)
    s.p <- s.p / rowSums(s.p)
    
    pis.hat <- s.p
  }
  
  colnames(pis.hat) <- paste0("pi=", class.A)
  
  # -----------------------------
  # 3) Outcome regression mus.reg
  # RegModel expects:
  # Age, ..., R1_censored, A_prev, A_last
  # -----------------------------
  reg_base <- data.frame(
    x0_v,
    x1_v,
    R1_censored = R1_v,
    A_prev = A1_v,
    check.names = FALSE
  )
  
  reg_names <- RegModel$xvar.names
  mus.reg <- matrix(NA_real_, nrow = n, ncol = KT)
  
  for (k in seq_len(KT)) {
    newdata_reg <- reg_base
    newdata_reg$A_last <- class.A[k]
    
    missing_reg <- setdiff(reg_names, names(newdata_reg))
    if (length(missing_reg) > 0) {
      stop(
        paste("Missing predictors for RegModel:", paste(missing_reg, collapse = ", "))
      )
    }
    
    newdata_reg <- newdata_reg[, reg_names, drop = FALSE]
    
    survivalCurves <- predict(RegModel, newdata = newdata_reg)
    dt <- diff(c(0, survivalCurves$time.interest))
    mus.reg[, k] <- as.vector(survivalCurves$survival %*% dt)
  }
  
  colnames(mus.reg) <- paste0("mu=", class.A)
  
  # -----------------------------
  # 4) Censoring survival C.Sc_hat
  # C_Sc_hatmodel expects:
  # Age, ..., A1, R1_censored, A
  # -----------------------------
  cens_base <- data.frame(
    x0_v,
    x1_v,
    A1 = A1_v,
    R1_censored = R1_v,
    A = A2_v,
    check.names = FALSE
  )
  
  cens_names <- C_Sc_hatmodel$xvar.names
  missing_cens <- setdiff(cens_names, names(cens_base))
  
  if (length(missing_cens) > 0) {
    stop(
      paste("Missing predictors for C_Sc_hatmodel:", paste(missing_cens, collapse = ", "))
    )
  }
  
  newdata_cens <- cens_base[, cens_names, drop = FALSE]
  
  Sc_hat_predict <- predict(C_Sc_hatmodel, newdata = newdata_cens)
  
  idx <- findInterval(Y_v, Sc_hat_predict$time.interest)
  
  C.Sc_hat <- ifelse(
    idx == 0,
    1,
    Sc_hat_predict$survival[cbind(seq_len(n), idx)]
  )
  
  C.Sc_hat <- pmax(as.numeric(C.Sc_hat), eps_censor)
  
  # -----------------------------
  # 5) Final AIPCW pseudo-outcome
  # -----------------------------
  mus.hat <- mus.AIPCW(
    Y = Y_v,
    A = A2_v,
    pis.hat = pis.hat,
    mus.reg = mus.reg,
    Delta = delta_v,
    C.Sc_hat = C.Sc_hat
  )
  
  return(mus.hat)
}

# ------------------------------------------------------------
# Random-forest regression helpers
# ------------------------------------------------------------

# Convert character columns of a data frame to factors.
# Helps keep training and prediction inputs consistent.
fix_char_to_factor <- function(df) {
  df[] <- lapply(df, function(x) {
    if (is.character(x)) factor(x) else x
  })
  df
}


# Build training data for random-forest outcome regression.
# Supports one-, two-, and three-stage settings.
build_regmu_train_data_rf <- function(Y, As, H) {
  As_mat <- as.matrix(As)
  Ts <- ncol(As_mat)

  H_df <- as.data.frame(H)
  H_df <- fix_char_to_factor(H_df)

  if (is.null(colnames(H_df))) {
    colnames(H_df) <- paste0("H", seq_len(ncol(H_df)))
  }

  if (Ts == 1L) {
    A_last <- factor(As_mat[, 1])

    train_dat <- data.frame(
      Y = Y,
      H_df,
      A_last = A_last,
      check.names = FALSE
    )

    treat_levels <- levels(A_last)
    prev_levels <- NULL
  } else if (Ts == 2L) {
    A_prev <- factor(As_mat[, 1])
    A_last <- factor(As_mat[, 2])

    train_dat <- data.frame(
      Y = Y,
      H_df,
      A_prev = A_prev,
      A_last = A_last,
      check.names = FALSE
    )

    treat_levels <- levels(A_last)
    prev_levels <- levels(A_prev)
  } else if (Ts == 3L) {
    A_prev1 <- factor(As_mat[, 1])
    A_prev2 <- factor(As_mat[, 2])
    A_last  <- factor(As_mat[, 3])

    train_dat <- data.frame(
      Y = Y,
      H_df,
      A_prev1 = A_prev1,
      A_prev2 = A_prev2,
      A_last  = A_last,
      check.names = FALSE
    )

    treat_levels <- levels(A_last)
    prev_levels <- list(
      A_prev1 = levels(A_prev1),
      A_prev2 = levels(A_prev2)
    )
  } else {
    stop("Only support 1 to 3 stages!")
  }

  list(
    train_dat = train_dat,
    treat_levels = treat_levels,
    prev_levels = prev_levels,
    H_names = colnames(H_df),
    Ts = Ts
  )
}


# Predict treatment-specific means from a fitted random-forest regression model.
# Returns an `n x K` matrix of fitted means.
predict_mus_regmu_rf_matrix <- function(RegModel, As, H, treat_levels, prev_levels = NULL) {
  As_mat <- as.matrix(As)
  Ts <- ncol(As_mat)

  H_df <- as.data.frame(H)
  H_df <- fix_char_to_factor(H_df)

  if (is.null(colnames(H_df))) {
    colnames(H_df) <- paste0("H", seq_len(ncol(H_df)))
  }

  N <- nrow(H_df)
  KT <- length(treat_levels)

  mus.reg <- matrix(NA_real_, nrow = N, ncol = KT)

  for (k in seq_len(KT)) {
    if (Ts == 1L) {
      newdata <- data.frame(
        H_df,
        A_last = factor(rep(treat_levels[k], N), levels = treat_levels),
        check.names = FALSE
      )
    } else if (Ts == 2L) {
      newdata <- data.frame(
        H_df,
        A_prev = factor(As_mat[, 1], levels = prev_levels),
        A_last = factor(rep(treat_levels[k], N), levels = treat_levels),
        check.names = FALSE
      )
    } else if (Ts == 3L) {
      newdata <- data.frame(
        H_df,
        A_prev1 = factor(As_mat[, 1], levels = prev_levels$A_prev1),
        A_prev2 = factor(As_mat[, 2], levels = prev_levels$A_prev2),
        A_last  = factor(rep(treat_levels[k], N), levels = treat_levels),
        check.names = FALSE
      )
    } else {
      stop("Only support 1 to 3 stages!")
    }

    newdata <- newdata[, RegModel$xvar.names, drop = FALSE]
    pred <- predict(RegModel, newdata = newdata)

    mus.reg[, k] <- as.numeric(pred$predicted)
  }

  colnames(mus.reg) <- paste0("mu=", treat_levels)
  mus.reg
}


# Fit a random-forest regression model for treatment-specific outcomes.
# Returns training-set means, the fitted model, and optional validation-set predictions.
Reg.muRF <- function(Y, As, H, valid_data = NULL,
                     ntree = 1000,
                     nodesize = 10,
                     mtry = NULL,
                     nsplit = 10,
                     nodedepth = NULL,
                     splitrule = "mse") {

  if (nrow(as.matrix(As)) != nrow(as.matrix(H))) {
    stop("Treatment and Covariates do not match in dimension!")
  }

  Ts <- ncol(as.matrix(As))
  N  <- nrow(as.matrix(As))

  if (!(Ts %in% c(1L, 2L, 3L))) {
    stop("Only support 1 to 3 stages!")
  }

  if (length(Y) != N) {
    stop("Y, As, and H must have the same length.")
  }

  As_mat <- as.matrix(As)
  H_df   <- as.data.frame(H)
  H_df   <- fix_char_to_factor(H_df)

  if (is.null(colnames(H_df))) {
    colnames(H_df) <- paste0("H", seq_len(ncol(H_df)))
  }

  build_out <- build_regmu_train_data_rf(
    Y = Y,
    As = As_mat,
    H = H_df
  )

  train_dat     <- build_out$train_dat
  treat_levels  <- build_out$treat_levels
  prev_levels   <- build_out$prev_levels
  H_names       <- build_out$H_names

  if (length(treat_levels) < 2L) {
    stop("No multiple treatment options!")
  }

  rhs_vars <- setdiff(names(train_dat), "Y")
  if (length(rhs_vars) == 0L) {
    stop("No RHS predictors available for rfsrc().")
  }

  if (is.null(mtry)) {
    mtry <- max(1, floor(sqrt(length(rhs_vars))))
  }

  fml <- as.formula(
    paste0("Y ~ ", paste(rhs_vars, collapse = " + "))
  )

  RegModel <- randomForestSRC::rfsrc(
    formula = fml,
    data = train_dat,
    ntree = ntree,
    nodesize = nodesize,
    mtry = mtry,
    nsplit = nsplit,
    nodedepth = nodedepth,
    splitrule = splitrule,
    forest = TRUE
  )

  mus.reg <- predict_mus_regmu_rf_matrix(
    RegModel = RegModel,
    As = As_mat,
    H = H_df,
    treat_levels = treat_levels,
    prev_levels = prev_levels
  )

  mus.reg_Valid <- NULL

  if (!is.null(valid_data)) {
    if (!all(H_names %in% names(valid_data))) {
      warning("valid_data does not contain all training H column names; mus.reg_Valid is returned as NULL.")
    } else {
      H_valid <- valid_data[, H_names, drop = FALSE]
      H_valid <- as.data.frame(H_valid)
      H_valid <- fix_char_to_factor(H_valid)

      Nv <- nrow(H_valid)
      K  <- length(treat_levels)
      mus.reg_Valid <- matrix(NA_real_, nrow = Nv, ncol = K)

      for (k in seq_len(K)) {
        if (Ts == 1L) {
          newdata_valid <- data.frame(
            H_valid,
            A_last = factor(rep(treat_levels[k], Nv), levels = treat_levels),
            check.names = FALSE
          )
        } else if (Ts == 2L) {
          if (!"A1" %in% names(valid_data)) {
            stop("For Ts = 2, valid_data must contain A1.")
          }
          newdata_valid <- data.frame(
            H_valid,
            A_prev = factor(valid_data$A1, levels = prev_levels),
            A_last = factor(rep(treat_levels[k], Nv), levels = treat_levels),
            check.names = FALSE
          )
        } else {
          if (!all(c("A1", "A2") %in% names(valid_data))) {
            stop("For Ts = 3, valid_data must contain A1 and A2.")
          }
          newdata_valid <- data.frame(
            H_valid,
            A_prev1 = factor(valid_data$A1, levels = prev_levels$A_prev1),
            A_prev2 = factor(valid_data$A2, levels = prev_levels$A_prev2),
            A_last  = factor(rep(treat_levels[k], Nv), levels = treat_levels),
            check.names = FALSE
          )
        }

        newdata_valid <- newdata_valid[, RegModel$xvar.names, drop = FALSE]
        pred_valid <- predict(RegModel, newdata = newdata_valid)
        mus.reg_Valid[, k] <- as.numeric(pred_valid$predicted)
      }

      colnames(mus.reg_Valid) <- paste0("mu=", treat_levels)
    }
  }

  output <- list(
    mus.reg = mus.reg,
    RegModel = RegModel,
    mus.reg_Valid = mus.reg_Valid
  )
  return(output)
}

# Compute standard AIPW pseudo-outcomes on a validation set.
# Used in the non-censoring stage-1 validation pipeline.
compute_aipw_validset <- function(valid_data,
                                  pis1model,
                                  mus1.reg,
                                  REG2_Peudomodel,
                                  tree2,
                                  epsilon = 1e-6) {
  
  data <- valid_data
  n <- nrow(data)
  
  if (n < 1L) {
    stop("valid_data has no rows.")
  }
  
  # -----------------------------
  # 1) Validation subset / inputs
  # -----------------------------
  x0 <- data[, stage1_cols, drop = FALSE]
  x1 <- data[, stage2_cols, drop = FALSE]
  
  A1_v <- data$A1
  A2_v <- data$A2
  R1_v <- data$R1_censored
  R2_v <- data$R2_censored
  Delta_v <- data$delta
  
  class.A1 <- sort(unique(A1_v))
  class.A2 <- sort(unique(A2_v))
  
  K1 <- length(class.A1)
  K2 <- length(class.A2)
  
  if (K1 < 2L) stop("No multiple stage-1 treatment options!")
  if (K2 < 2L) stop("No multiple stage-2 treatment options!")
  
  if (nrow(mus1.reg) != n || ncol(mus1.reg) != K1) {
    stop("mus1.reg does not match the number of rows or stage-1 treatment classes.")
  }
  
  # -----------------------------
  # 2) Stage-2 optimal action from tree2
  # Original logic:
  # g2.tree <- predict.DTR(tree2, newdata=data.frame(x0,x1,A1,R1_censored))
  # -----------------------------
  tree_newdata <- data.frame(
    x0,
    x1,
    A1 = A1_v,
    R1_censored = R1_v,
    check.names = FALSE
  )
  
  g2.tree <- predict.DTR(tree2, newdata = tree_newdata)
  g2.tree <- as.vector(g2.tree)
  
  if (length(g2.tree) != n) {
    stop("tree2 prediction length does not match nrow(valid_data).")
  }
  
  # -----------------------------
  # 3) Stage-1 propensity model
  # Must match the original training logic:
  # Xs = cbind(Hemoglobin_0, Potassium_0, Age, Creatinine_0, Sodium_0)
  # -----------------------------
 if (cfg$logit == "t") {
         if (K==3){
               Xs_valid <- cbind(
            data$Hemoglobin_0,
            data$Potassium_0,
            data$Age,
            data$Creatinine_0

          )
         } else if (K==2){
            Xs_valid <- cbind(
            data$Hemoglobin_0,
            data$Creatinine_0

          )
         }
     }
    if (cfg$logit == "f") {
            Xs_valid <- cbind(
            data$Hemoglobin_0,
            data$White_Blood_Cells_0

          )

    
    }

  Xs_valid <- as.data.frame(Xs_valid)
  
  # pis1model was likely trained from unnamed cbind() -> X1, X2, ...
  pis_terms <- attr(terms(pis1model), "term.labels")
  
  if (length(pis_terms) != ncol(Xs_valid)) {
    stop(
      paste0(
        "Propensity predictor count mismatch: pis1model expects ",
        length(pis_terms),
        " predictors, but validation data has ",
        ncol(Xs_valid),
        "."
      )
    )
  }
  
  names(Xs_valid) <- pis_terms
  
  s.p <- predict(pis1model, newdata = Xs_valid, type = "probs")
  
  # For binary treatment, multinom may return a vector
  if (is.null(dim(s.p))) {
    s.p <- cbind(1 - s.p, s.p)
  } else {
    s.p <- as.matrix(s.p)
  }
  
  # Keep column order aligned with class.A1 if names are available
  if (!is.null(colnames(s.p))) {
    wanted <- as.character(class.A1)
    if (all(wanted %in% colnames(s.p))) {
      s.p <- s.p[, wanted, drop = FALSE]
    }
  }
  
  s.p <- pmax(s.p, epsilon)
  s.p <- pmin(s.p, 1 - epsilon)
  s.p <- s.p / rowSums(s.p)
  
  pis.hat <- as.matrix(s.p)
  colnames(pis.hat) <- paste0("pi=", class.A1)
  
  # -----------------------------
  # 4) Stage-2 outcome regression mus.reg
  # Original logic:
  # H = cbind(x0, x1, R1_censored)
  # predict(REG2_Peudomodel, newdata = data.frame(H, A1, A2 = ...))
  # -----------------------------
  reg2_base <- data.frame(
    x0,
    x1,
    R1_censored = R1_v,
    #A1 = factor(A1_v, levels = sort(unique(A1_v))),
    check.names = FALSE,
    A_prev = A1_v,
    A_last = A2_v
  )
  
  reg2_names <- REG2_Peudomodel$xvar.names
  mus2.reg <- matrix(NA_real_, nrow = n, ncol = K2)
  
  for (k in seq_len(K2)) {
    newdata_reg2 <- reg2_base
    newdata_reg2$A2 <- factor(rep(class.A2[k], n), levels = class.A2)
    
    missing_reg2 <- setdiff(reg2_names, names(newdata_reg2))
    if (length(missing_reg2) > 0) {
      stop(
        paste("Missing predictors for REG2_Peudomodel:", paste(missing_reg2, collapse = ", "))
      )
    }
    
    newdata_reg2 <- newdata_reg2[, reg2_names, drop = FALSE]
    
    survivalCurves <- predict(REG2_Peudomodel, newdata = newdata_reg2)
    dt <- diff(c(0, survivalCurves$time.interest))
    mus2.reg[, k] <- as.vector(survivalCurves$survival %*% dt)
  }
  
  colnames(mus2.reg) <- paste0("mu=", class.A2)
  
  # -----------------------------
  # 5) Build E.R2.tree and pseudo outcome
  # Original logic:
  # if Delta==1:
  #   R2 + mu(H, g2.tree) - mu(H, A2)
  # else:
  #   mu(H, g2.tree)
  # -----------------------------
  A2_obs_idx <- match(as.character(A2_v), as.character(class.A2))
  A2_opt_idx <- match(as.character(g2.tree), as.character(class.A2))
  
  if (any(is.na(A2_obs_idx))) {
    stop("Observed A2 values could not be matched to class.A2.")
  }
  if (any(is.na(A2_opt_idx))) {
    stop("Predicted stage-2 actions from tree2 could not be matched to class.A2.")
  }
  
  mu_obs <- mus2.reg[cbind(seq_len(n), A2_obs_idx)]
  mu_opt <- mus2.reg[cbind(seq_len(n), A2_opt_idx)]
  
  E.R2.tree <- ifelse(
    Delta_v == 1,
    R2_v + mu_opt - mu_obs,
    mu_opt
  )
  
  PO.tree <- R1_v + E.R2.tree
  
  # -----------------------------
  # 6) Final stage-1 AIPW pseudo-outcome
  # -----------------------------
  mus.hat <- mus.AIPW(
    Y = PO.tree,
    A = A1_v,
    pis.hat = pis.hat,
    mus.reg = mus1.reg
  )
  
  output <- list(
    mus.hat_valid = mus.hat,
    PO.tree_valid = PO.tree,
    A2_opt_valid = g2.tree
  )
  
  return(output)
}


# ------------------------------------------------------------
# Model-tuning helpers
# ------------------------------------------------------------

# Tune the random survival forest used for censoring estimation.
# Hyperparameters are selected by cross-validated out-of-bag error.

tune_censoring_rsf <- function(Y, A, H, Delta,
                               grid,
                               nfolds = 5,
                               folds = NULL,
                               seed = 123,
                               refit_best = TRUE,
                               verbose = TRUE,
                               ncores = 100) {
  
  if (!requireNamespace("foreach", quietly = TRUE)) {
    stop("Package 'foreach' is required.")
  }
  if (!requireNamespace("doParallel", quietly = TRUE)) {
    stop("Package 'doParallel' is required.")
  }
  if (!requireNamespace("randomForestSRC", quietly = TRUE)) {
    stop("Package 'randomForestSRC' is required.")
  }
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required.")
  }
  
  n <- length(Y)
  if (length(A) != n || length(Delta) != n) {
    stop("Y, A, and Delta must have the same length.")
  }
  if (nrow(as.matrix(H)) != n) {
    stop("H must have the same number of rows as Y.")
  }
  
  H_df <- as.data.frame(H)
  if (is.null(colnames(H_df))) {
    colnames(H_df) <- paste0("H", seq_len(ncol(H_df)))
  }
  
  censor_event <- 1 - Delta
  
  # predictors only
  xdat <- data.frame(H_df, A = A)
  
  # full fitting data
  dat <- data.frame(
    Y = Y,
    censor_event = censor_event,
    xdat
  )
  
  if (is.null(folds)) {
    set.seed(seed)
    folds <- sample(rep(seq_len(nfolds), length.out = n))
  }
  
  get_oob_error <- function(fit) {
    err <- fit$err.rate
    if (is.null(err)) return(Inf)
    err <- as.numeric(err)
    err <- err[is.finite(err)]
    if (length(err) == 0) return(Inf)
    tail(err, 1)
  }
  
  ngrid <- nrow(grid)
  
  # -------------------------------------------------
  # Use existing registered backend if available.
  # Otherwise create one here.
  # -------------------------------------------------

  current_workers <- foreach::getDoParWorkers()
  current_backend <- foreach::getDoParName()
  
  if (verbose) {
    cat("Backend before tuning:", current_backend, "\n")
    cat("Workers before tuning:", current_workers, "\n")
  }
  
 library(foreach)
  
  # -------------------------------------------------
  # Parallel over grid rows
  # Each worker evaluates all folds for one grid row
  # -------------------------------------------------
  grid_results <- foreach(
    g = seq_len(ngrid),
    .packages = c("randomForestSRC", "survival"),
    .export = c("get_oob_error"),
    .inorder = TRUE
  ) %dopar% {
    
    nd <- if ("nodedepth" %in% names(grid)) grid$nodedepth[g] else NULL
    if (length(nd) == 1 && is.na(nd)) nd <- NULL
    
    sr <- if ("splitrule" %in% names(grid)) as.character(grid$splitrule[g]) else "logrank"
    
    fold_scores <- rep(NA_real_, nfolds)
    
    for (k in seq_len(nfolds)) {
      id_tr <- which(folds != k)
      tr_dat <- dat[id_tr, , drop = FALSE]
      
      fit <- randomForestSRC::rfsrc(
        Surv(Y, censor_event) ~ .,
        data = tr_dat,
        ntree = grid$ntree[g],
        nodesize = grid$nodesize[g],
        mtry = grid$mtry[g],
        nsplit = grid$nsplit[g],
        nodedepth = nd,
        splitrule = sr,
        forest = FALSE
      )
      
      fold_scores[k] <- get_oob_error(fit)
      rm(tr_dat, fit, err, id_tr)
      gc(FALSE)  
    }
    
    list(
      ok = TRUE,
      fold_scores = as.numeric(fold_scores),
      mean_score = as.numeric(mean(fold_scores, na.rm = TRUE)),
      message = NA_character_
    )
  }
  #rm(list=setdiff(ls(), c('grid_results')))

  #print(grid_results)
  # -------------------------------------------------
  # Collect results
  # -------------------------------------------------
   mean_scores <- rep(NA_real_, ngrid)
  fold_scores_all <- vector("list", ngrid)
  
for (i in seq_along(grid_results)) {
  res <- grid_results[[i]]
  
  if (is.null(res)) {
    stop(sprintf("Grid row %d returned NULL. Likely worker crash or OOM.", i))
  }
  
  if (inherits(res, "error") || inherits(res, "simpleError")) {
    stop(sprintf("Raw foreach worker error at grid row %d: %s", i, conditionMessage(res)))
  }
  
  if (!is.list(res)) {
    print(res)
    stop(sprintf("Unexpected non-list result at grid row %d.", i))
  }
  
  if (!isTRUE(res$ok)) {
    stop(sprintf("Worker failed for grid row %d: %s", i, res$message))
  }
  
  fold_scores_all[[i]] <- res$fold_scores
  mean_scores[i] <- res$mean_score

    
    if (verbose) {
     cat("\nGrid", i, "of", ngrid, "\n")
      print(grid[i, , drop = FALSE])
      for (k in seq_len(nfolds)) {
        cat("  Fold", k, "score =", res$fold_scores[k], "\n")
      }
      cat("Mean score =", res$mean_score, "\n")
    }
  }
  
  if (all(is.na(mean_scores))) {
    stop("All grid evaluations failed.")
  }
  rm(grid_results)
  gc(FALSE)
  best_idx <- which.min(mean_scores)
  best_params <- grid[best_idx, , drop = FALSE]

  print('BEST Censoring')
  print(best_params)
  print(mean_scores[best_idx])
 
  
  best_model <- NULL
  if (refit_best) {
    nd <- if ("nodedepth" %in% names(best_params)) best_params$nodedepth else NULL
    if (length(nd) == 1 && is.na(nd)) nd <- NULL
    
    sr <- if ("splitrule" %in% names(best_params)) as.character(best_params$splitrule) else "logrank"
    
    best_model <- randomForestSRC::rfsrc(
      Surv(Y, censor_event) ~ .,
      data = dat,
      ntree = best_params$ntree,
      nodesize = best_params$nodesize,
      mtry = best_params$mtry,
      nsplit = best_params$nsplit,
      nodedepth = nd,
      splitrule = sr,
      forest = TRUE
    )
  }
  
  list(
    best_index = best_idx,
    best_params = best_params,
    mean_scores = mean_scores,
    fold_scores = fold_scores_all,
    folds = folds,
    best_model = best_model
  )
}

# Tune the censoring-aware outcome-regression random survival forest.
# Hyperparameters are selected by cross-validated IPCW loss.

tune_Reg.muC_rsf <- function(Y, As, H, Delta,
                             Hc,
                             censoring_model,
                             t_max,
                             grid,
                             nfolds = 5,
                             folds = NULL,
                             seed = 123,
                             refit_best = TRUE,
                             eps = 1e-6,
                             verbose = TRUE,
                             ncores = max(1, parallel::detectCores() - 1)) {
  
  if (!requireNamespace("foreach", quietly = TRUE)) {
    stop("Package 'foreach' is required.")
  }
  if (!requireNamespace("doParallel", quietly = TRUE)) {
    stop("Package 'doParallel' is required.")
  }
  if (!requireNamespace("randomForestSRC", quietly = TRUE)) {
    stop("Package 'randomForestSRC' is required.")
  }
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required.")
  }
  
  n <- length(Y)
  
  if (length(Delta) != n) stop("Y and Delta must have the same length.")
  if (nrow(as.matrix(As)) != n) stop("As and Y do not match in dimension.")
  if (nrow(as.matrix(H)) != n) stop("H and Y do not match in dimension.")
  if (nrow(as.matrix(Hc)) != n) stop("Hc and Y do not match in dimension.")
  
  As_mat <- as.matrix(As)
  Ts <- ncol(As_mat)
  
  if (!(Ts %in% c(1L, 2L))) {
    stop("This implementation currently supports Ts = 1 or Ts = 2.")
  }
  
  if (Ts == 1L) {
    A_last <- factor(As_mat[, 1])
    prev_levels <- NULL
  } else {
    A_prev <- factor(As_mat[, 1])
    A_last <- factor(As_mat[, 2])
    prev_levels <- levels(A_prev)
  }
  
  treat_levels <- levels(A_last)
  if (length(treat_levels) < 2L) stop("No multiple treatment options!")
  
  H_df  <- as.data.frame(H)
  Hc_df <- as.data.frame(Hc)
  
  H_df  <- fix_char_to_factor(H_df)
  Hc_df <- fix_char_to_factor(Hc_df)
  
  if (is.null(colnames(H_df))) {
    colnames(H_df) <- paste0("H", seq_len(ncol(H_df)))
  }
  if (is.null(colnames(Hc_df))) {
    colnames(Hc_df) <- paste0("Hc", seq_len(ncol(Hc_df)))
  }
  
  if (is.null(folds)) {
    set.seed(seed)
    folds <- sample(rep(seq_len(nfolds), length.out = n))
  }
  
  Y_tau <- pmin(Y, t_max)
  
  Ghat_tau_full <- predict_Ghat_from_censor_model(
    censoring_model = censoring_model,
    Y_eval = Y_tau,
    Hc = Hc_df,
    A_last = A_last,
    eps = eps
  )
  
  ngrid <- nrow(grid)
  
  if (verbose) {
    cat("Backend:", foreach::getDoParName(), "\n")
    cat("Workers:", foreach::getDoParWorkers(), "\n")
    cat("Grid rows:", ngrid, "\n")
    cat("Folds per grid row:", nfolds, "\n")
  }
  
  grid_results <- foreach::foreach(
    g = seq_len(ngrid),
    .packages = c("randomForestSRC", "survival"),
    .export = c(
      "build_regmuc_train_data",
        "predict_observed_mu_regmuc",
        "score_regmuc_ipcw_trunc_rmst",
        "fix_char_to_factor",
        "predict_Ghat_from_censor_model",
          "predict_rmst_from_rsf",
          "make_truncated_rmst_target"
    ),
    .errorhandling = "pass",
    .inorder = TRUE
  ) %dopar% {
    
    tryCatch({
      nd <- if ("nodedepth" %in% names(grid)) grid$nodedepth[g] else NULL
      if (length(nd) == 1L && is.na(nd)) nd <- NULL
      
      sr <- if ("splitrule" %in% names(grid)) as.character(grid$splitrule[g]) else "logrank"
      
      fold_scores <- rep(NA_real_, nfolds)
      
      for (k in seq_len(nfolds)) {
        id_tr  <- which(folds != k)
        id_val <- which(folds == k)
        
        tr_dat <- build_regmuc_train_data(
          Y = Y[id_tr],
          As = As_mat[id_tr, , drop = FALSE],
          H = H_df[id_tr, , drop = FALSE],
          Delta = Delta[id_tr],
          treat_levels = treat_levels,
          prev_levels = prev_levels
        )
        
        rhs_vars <- setdiff(names(tr_dat), c("time", "status"))
        if (length(rhs_vars) == 0L) {
          stop("No RHS predictors available for rfsrc().")
        }
        
        fml <- stats::as.formula(
          paste0("Surv(time, status) ~ ", paste(rhs_vars, collapse = " + "))
        )
        
        fit <- randomForestSRC::rfsrc(
          formula = fml,
          data = tr_dat,
          ntree = grid$ntree[g],
          nodesize = grid$nodesize[g],
          mtry = grid$mtry[g],
          nsplit = grid$nsplit[g],
          nodedepth = nd,
          splitrule = sr,
          forest = TRUE
        )
        
        mu_hat_obs_val <- predict_observed_mu_regmuc(
          RegModel = fit,
          As = As_mat[id_val, , drop = FALSE],
          H = H_df[id_val, , drop = FALSE],
          treat_levels = treat_levels,
          prev_levels = prev_levels,
          t_max = t_max
        )
        
        fold_scores[k] <- score_regmuc_ipcw_trunc_rmst(
          Y = Y[id_val],
          Delta = Delta[id_val],
          mu_hat_obs = mu_hat_obs_val,
          Ghat_tau = Ghat_tau_full[id_val],
          t_max = t_max
        )
        
        rm(id_tr, id_val, tr_dat, rhs_vars, fml, fit, mu_hat_obs_val)
        gc(FALSE)
      }
      
      list(
        ok = TRUE,
        fold_scores = as.numeric(fold_scores),
        mean_score = as.numeric(mean(fold_scores, na.rm = TRUE)),
        message = NA_character_
      )
      
    }, error = function(e) {
      list(
        ok = FALSE,
        fold_scores = rep(NA_real_, nfolds),
        mean_score = NA_real_,
        message = as.character(conditionMessage(e))
      )
    })
  }
  
  mean_scores <- rep(NA_real_, ngrid)
  fold_scores_all <- vector("list", ngrid)
  
  for (i in seq_along(grid_results)) {
    res <- grid_results[[i]]
    
    if (is.null(res)) {
      stop(sprintf("Grid row %d returned NULL. Likely worker crash or memory issue.", i))
    }
    
    if (inherits(res, "error") || inherits(res, "simpleError")) {
      stop(sprintf("Raw foreach worker error at grid row %d: %s", i, conditionMessage(res)))
    }
    
    if (!is.list(res)) {
      print(res)
      stop(sprintf("Unexpected non-list result at grid row %d.", i))
    }
    
    if (!isTRUE(res$ok)) {
      stop(sprintf("Worker failed for grid row %d: %s", i, res$message))
    }
    
    fold_scores_all[[i]] <- res$fold_scores
    mean_scores[i] <- res$mean_score
    
    if (verbose) {
      cat("\nGrid", i, "of", ngrid, "\n")
      print(grid[i, , drop = FALSE])
      for (k in seq_len(nfolds)) {
        cat("  Fold", k, "score =", res$fold_scores[k], "\n")
      }
      cat("Mean score =", res$mean_score, "\n")
    }
  }
  
  rm(grid_results)
  gc(FALSE)
  
  if (all(is.na(mean_scores))) {
    stop("All grid evaluations failed.")
  }
  
  best_idx <- which.min(mean_scores)
  best_params <- grid[best_idx, , drop = FALSE]
  print(best_params)
  print(mean_scores[best_idx])
  best_model <- NULL
  if (refit_best) {
    nd <- if ("nodedepth" %in% names(best_params)) best_params$nodedepth else NULL
    if (length(nd) == 1L && is.na(nd)) nd <- NULL
    
    sr <- if ("splitrule" %in% names(best_params)) as.character(best_params$splitrule) else "logrank"
    
    full_dat <- build_regmuc_train_data(
      Y = Y,
      As = As_mat,
      H = H_df,
      Delta = Delta,
      treat_levels = treat_levels,
      prev_levels = prev_levels
    )
    
    rhs_vars <- setdiff(names(full_dat), c("time", "status"))
    fml <- stats::as.formula(
      paste0("Surv(time, status) ~ ", paste(rhs_vars, collapse = " + "))
    )
    
    best_model <- randomForestSRC::rfsrc(
      formula = fml,
      data = full_dat,
      ntree = best_params$ntree,
      nodesize = best_params$nodesize,
      mtry = best_params$mtry,
      nsplit = best_params$nsplit,
      nodedepth = nd,
      splitrule = sr,
      forest = FALSE
    )
  }
  
  list(
    best_index  = best_idx,
    best_params = best_params,
    mean_scores = mean_scores,
    fold_scores = fold_scores_all,
    folds       = folds,
    best_model  = best_model
  )
}
      
##############

# Extract observed-treatment predictions from a treatment-specific mean matrix.
# Maps each subject to the column matching the observed final-stage treatment.
predict_observed_mu_regmu_rf <- function(mus.reg, As, treat_levels) {
  As_mat <- as.matrix(As)
  Ts <- ncol(As_mat)

  A_last <- factor(As_mat[, Ts], levels = treat_levels)
  idx <- match(as.character(A_last), treat_levels)

  if (anyNA(idx)) {
    stop("Some validation treatments are not in treat_levels.")
  }

  mus.reg[cbind(seq_len(nrow(mus.reg)), idx)]
}

# Score random-forest outcome regression with MSE or MAE.
# Lower values indicate better predictive performance.
score_regmu_rf <- function(Y, mu_hat_obs, metric = c("mse", "mae")) {
  metric <- match.arg(metric)

  keep <- is.finite(Y) & is.finite(mu_hat_obs)
  if (!any(keep)) return(NA_real_)

  err <- Y[keep] - mu_hat_obs[keep]

  if (metric == "mse") {
    mean(err^2)
  } else {
    mean(abs(err))
  }
}

# Tune the random-forest outcome-regression model.
# Hyperparameters are selected by cross-validated predictive error.
tune_Reg.muRF <- function(Y, As, H,
                          grid,
                          nfolds = 5,
                          folds = NULL,
                          seed = 123,
                          refit_best = TRUE,
                          metric = c("mse", "mae"),
                          verbose = TRUE,
                          ncores = max(1, parallel::detectCores() - 1)) {

  metric <- match.arg(metric)

  if (!requireNamespace("foreach", quietly = TRUE)) {
    stop("Package 'foreach' is required.")
  }
  if (!requireNamespace("doParallel", quietly = TRUE)) {
    stop("Package 'doParallel' is required.")
  }
  if (!requireNamespace("randomForestSRC", quietly = TRUE)) {
    stop("Package 'randomForestSRC' is required.")
  }

  n <- length(Y)

  if (nrow(as.matrix(As)) != n) stop("As and Y do not match in dimension.")
  if (nrow(as.matrix(H))  != n) stop("H and Y do not match in dimension.")

  As_mat <- as.matrix(As)
  Ts <- ncol(As_mat)

  if (!(Ts %in% c(1L, 2L, 3L))) {
    stop("This implementation currently supports Ts = 1, 2, or 3.")
  }

  H_df <- as.data.frame(H)
  H_df <- fix_char_to_factor(H_df)

  if (is.null(colnames(H_df))) {
    colnames(H_df) <- paste0("H", seq_len(ncol(H_df)))
  }

  # treatment levels from the last stage
  A_last <- factor(As_mat[, Ts])
  treat_levels <- levels(A_last)

  if (length(treat_levels) < 2L) {
    stop("No multiple treatment options!")
  }

  # folds
  if (is.null(folds)) {
    set.seed(seed)
    folds <- sample(rep(seq_len(nfolds), length.out = n))
  }

  ngrid <- nrow(grid)

  if (verbose) {
    cat("Backend:", foreach::getDoParName(), "\n")
    cat("Workers:", foreach::getDoParWorkers(), "\n")
    cat("Grid rows:", ngrid, "\n")
    cat("Folds per grid row:", nfolds, "\n")
    cat("Metric:", metric, "\n")
  }

  grid_results <- foreach::foreach(
    g = seq_len(ngrid),
    .packages = c("randomForestSRC"),
    .export = c(
      "Reg.muRF",
      "fix_char_to_factor",
      "build_regmu_train_data_rf",
      "predict_mus_regmu_rf_matrix",
      "predict_observed_mu_regmu_rf",
      "score_regmu_rf"
    ),
    .errorhandling = "pass",
    .inorder = TRUE
  ) %dopar% {

    tryCatch({
      nd <- if ("nodedepth" %in% names(grid)) grid$nodedepth[g] else NULL
      if (length(nd) == 1L && is.na(nd)) nd <- NULL

      #sr <- if ("splitrule" %in% names(grid)) as.character(grid$splitrule[g]) else "mse"

      mt <- if ("mtry" %in% names(grid)) grid$mtry[g] else NULL
      if (length(mt) == 1L && is.na(mt)) mt <- NULL

      fold_scores <- rep(NA_real_, nfolds)

      for (k in seq_len(nfolds)) {
        id_tr  <- which(folds != k)
        id_val <- which(folds == k)

        # build valid_data in the format Reg.muRF() expects
        valid_data <- H_df[id_val, , drop = FALSE]

        if (Ts >= 2L) {
          valid_data$A1 <- As_mat[id_val, 1]
        }
        if (Ts == 3L) {
          valid_data$A2 <- As_mat[id_val, 2]
        }

        fit <- Reg.muRF(
          Y = Y[id_tr],
          As = As_mat[id_tr, , drop = FALSE],
          H = H_df[id_tr, , drop = FALSE],
          valid_data = valid_data,
          ntree = grid$ntree[g],
          nodesize = grid$nodesize[g],
          mtry = mt,
          nsplit = grid$nsplit[g],
          nodedepth = nd,
          splitrule = "mse"
        )

        if (is.null(fit$mus.reg_Valid)) {
          stop("mus.reg_Valid is NULL on validation fold.")
        }

        mu_hat_obs_val <- predict_observed_mu_regmu_rf(
          mus.reg = fit$mus.reg_Valid,
          As = As_mat[id_val, , drop = FALSE],
          treat_levels = colnames(fit$mus.reg_Valid) |>
            sub("^mu=", "", x = _)
        )

        fold_scores[k] <- score_regmu_rf(
          Y = Y[id_val],
          mu_hat_obs = mu_hat_obs_val,
          metric = metric
        )

        rm(id_tr, id_val, valid_data, fit, mu_hat_obs_val)
        gc(FALSE)
      }

      list(
        ok = TRUE,
        fold_scores = as.numeric(fold_scores),
        mean_score = as.numeric(mean(fold_scores, na.rm = TRUE)),
        message = NA_character_
      )

    }, error = function(e) {
      list(
        ok = FALSE,
        fold_scores = rep(NA_real_, nfolds),
        mean_score = NA_real_,
        message = as.character(conditionMessage(e))
      )
    })
  }

  mean_scores <- rep(NA_real_, ngrid)
  fold_scores_all <- vector("list", ngrid)

  for (i in seq_along(grid_results)) {
    res <- grid_results[[i]]

    if (is.null(res)) {
      stop(sprintf("Grid row %d returned NULL. Likely worker crash or memory issue.", i))
    }

    if (inherits(res, "error") || inherits(res, "simpleError")) {
      stop(sprintf("Raw foreach worker error at grid row %d: %s", i, conditionMessage(res)))
    }

    if (!is.list(res)) {
      print(res)
      stop(sprintf("Unexpected non-list result at grid row %d.", i))
    }

    if (!isTRUE(res$ok)) {
      stop(sprintf("Worker failed for grid row %d: %s", i, res$message))
    }

    fold_scores_all[[i]] <- res$fold_scores
    mean_scores[i] <- res$mean_score

    if (verbose) {
      cat("\nGrid", i, "of", ngrid, "\n")
      print(grid[i, , drop = FALSE])
      for (k in seq_len(nfolds)) {
        cat("  Fold", k, "score =", res$fold_scores[k], "\n")
      }
      cat("Mean score =", res$mean_score, "\n")
    }
  }

  rm(grid_results)
  gc(FALSE)

  if (all(is.na(mean_scores))) {
    stop("All grid evaluations failed.")
  }

  best_idx <- which.min(mean_scores)
  best_params <- grid[best_idx, , drop = FALSE]

  
  print(best_params)
  print(mean_scores[best_idx])

  best_model <- NULL
  if (refit_best) {
    nd <- if ("nodedepth" %in% names(best_params)) best_params$nodedepth else NULL
    if (length(nd) == 1L && is.na(nd)) nd <- NULL

    sr <- if ("splitrule" %in% names(best_params)) as.character(best_params$splitrule) else "mse"

    mt <- if ("mtry" %in% names(best_params)) best_params$mtry else NULL
    if (length(mt) == 1L && is.na(mt)) mt <- NULL

    best_model <- Reg.muRF(
      Y = Y,
      As = As_mat,
      H = H_df,
      valid_data = NULL,
      ntree = best_params$ntree,
      nodesize = best_params$nodesize,
      mtry = mt,
      nsplit = best_params$nsplit,
      nodedepth = nd,
     splitrule = "mse"
    )
  }

  list(
    best_index  = best_idx,
    best_params = best_params,
    mean_scores = mean_scores,
    fold_scores = fold_scores_all,
    folds       = folds,
    best_model  = best_model,
    metric      = metric
  )
}
