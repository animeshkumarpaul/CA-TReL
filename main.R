

t_max_val = #DEFINE YOUR CHOICE- (You can choose the max time value in dataset)

valid_frac = #DEFINE YOUR CHOICE


data_full <- train_data
Nfull <- nrow(data_full)

# ---- internal validation split ----
set.seed(cfg$seed_value)
n_valid <- max(20, floor(valid_frac * Nfull))
id_valid <- sample.int(Nfull, size = min(n_valid, Nfull - 5))
valid_data <- data_full[id_valid, , drop = FALSE]
data <- data_full[-id_valid, , drop = FALSE]

N <- nrow(data) 

# Hyperparameter grids for policy trees
depth_values       <- #DEFINE YOUR CHOICE
lambda_pct_values  <- #DEFINE YOUR CHOICE
minsplit_values    <- #DEFINE YOUR CHOICE


x0 <- as.data.frame(data[, stage1_cols, drop = FALSE])
x1 <- as.data.frame(data[, stage2_cols, drop = FALSE])

A1 <- as.integer(data$A1)
A2 <- as.integer(data$A2)
eta <- as.integer(data$eta)
Delta <- as.integer(data$delta)
R1_censored <- as.numeric(data$R1_censored)
R2_censored <- as.numeric(data$R2_censored)
idx2 <- (eta == 1)


H2 <- cbind(x0, x1, A1, R1_censored)[idx2, , drop = FALSE]
p <- ncol(H2)



grid <- expand.grid(
  ntree = #DEFINE YOUR CHOICE,
  nodesize = #DEFINE YOUR CHOICE,
  mtry = #DEFINE YOUR CHOICE,
  nsplit =  #DEFINE YOUR CHOICE,
  splitrule = #DEFINE YOUR CHOICE
)
tune_out <- tune_censoring_rsf(
      Y     = R2_censored[idx2],
      A     = A2[idx2],
      H     = H2,
      Delta = Delta[idx2],
      grid  = grid,
      nfolds = #DEFINE YOUR CHOICE,
      seed = cfg$seed_value,
      verbose = FALSE
    )

bp <- tune_out$best_params
H2 <- cbind(x0, x1, A1, R1_censored)[idx2, , drop = FALSE]
CSc_out <- C.Sc_hat_fn(
Y         = R2_censored[idx2],
A         = A2[idx2],
H         = H2,
Delta     = Delta[idx2],
ntree     = bp$ntree,
nodesize  = bp$nodesize,
mtry      = bp$mtry,
nsplit    = bp$nsplit,
splitrule = "logrank"
)


if (sum(idx2) < 10) stop("CATRL: too few eta==1 rows in training split.")

H2  <- cbind(x0, x1, R1_censored)
H2c <- cbind(x0, x1, A1, R1_censored)
p <- ncol(H2)
idx2 <- (eta == 1)



tune_reg2 <- tune_Reg.muC_rsf(
  Y = R2_censored[idx2],
  As = cbind(A1, A2)[idx2, , drop = FALSE],
  H = H2[idx2, , drop = FALSE],
  Delta = Delta[idx2],
  Hc = H2c[idx2, , drop = FALSE],
  censoring_model = CSc_out$model,
  t_max = t_max_val,
  grid = grid,
  nfolds = #DEFINE YOUR CHOICE,
  seed = cfg$seed_value,
  refit_best = FALSE,
  verbose = FALSE
)

bp <- tune_reg2$best_params


H2  <- cbind(x0, x1, R1_censored)
idx2 <- (eta == 1)

REG2 <- Reg.muC_final(
  Y = R2_censored[idx2],
  As = cbind(A1, A2)[idx2, , drop = FALSE],
  H = H2[idx2, , drop = FALSE],
  Delta = Delta[idx2],
  t_max = t_max_val,
  ntree = bp$ntree,
  nodesize = bp$nodesize,
  mtry = bp$mtry,
  nsplit = bp$nsplit,
)


mus2.reg <- REG2$mus.reg
REG2_model <- REG2$RegModel

                      
#DEFINE YOUR OWN VARIABLES FOR PROPERNSITY MODELS
                      
# Propensity model for stage 2
if (cfg$logit == "r") {
pis2.hat <- matrix(NA_real_, sum(idx2), K)
for (a in 0:(K-1)) pis2.hat[, a+1] <- mean(A2[idx2] == a)
pis2.hat <- align_prob_matrix(pis2.hat, K)
pis2model <- NULL 
} else if (cfg$logit == "t") {
    if (K == 3) {
      outp <- M.propenCensoring(A = A2[idx2], Xs = cbind(data$R1_censored, data$Platelet_Count_1, data$Glucose_1, data$Sodium_1)[idx2, , drop=FALSE])
    } else if (K == 2) {
      outp<-M.propenCensoring(A=A2[eta == 1],Xs=cbind(data$R1_censored,data$Glucose_1)[eta == 1,])
    } else {
      stop("CATRL stage2: extend propensity for K=", K)
    }
    pis2.hat <- align_prob_matrix(outp$pis.hat, K)
    pis2model <- outp$propenCensoringmodel
} else if (cfg$logit == "f") {
outp <- M.propenCensoring(A = A2[idx2],
                         Xs = cbind(data$R1_censored, data$Hematocrit_1)[idx2, , drop=FALSE])
pis2.hat <- align_prob_matrix(outp$pis.hat, K)
pis2model <- outp$propenCensoringmodel
} else stop("CATRL: cfg$logit must be in {'r','t','f'}.")

mus_hat_train2 <- mus.AIPCW(
Y       = R2_censored[idx2],
A       = A2[idx2],
pis.hat = pis2.hat,
mus.reg = mus2.reg,
Delta   = Delta[idx2],
C.Sc_hat = CSc_out[[1]]
)


mus_hat_valid2 <- compute_aipcw_validset(
  valid_data      = valid_data,
  pis2model       = pis2model,
  RegModel        = REG2$RegModel,
  C_Sc_hatmodel   = CSc_out[[2]],
  cfg             = cfg,
  K               = K
)

tuned2 <- tune_DTRtreeCensored_actg(
delta_ = Delta[idx2],
Y_     = R2_censored[idx2],
A_     = A2[idx2],
H_     = cbind(x0, x1, A1, R1_censored)[idx2, , drop = FALSE],
pis.hat_ = pis2.hat,
t_max    = t_max_val,
mus.reg_ = mus2.reg,
C.Sc_hat_= CSc_out[[1]],
mus.hat_ = mus_hat_train2,
depth_values      = depth_values,
lambda_pct_values = lambda_pct_values,
minsplit_values   = minsplit_values,
valid_data        = valid_data,
mus.hat_valid     = mus_hat_valid2,
RegModel          = REG2$RegModel,
pis2model         = pis2model,
C_Sc_hatmodel     = CSc_out[[2]],
   tune_by = "rmst"
)
tree2 <- tuned2$best_model


g2.tree <- predict.DTR(tree2, newdata = data.frame(x0, x1, A1 = A1, R1_censored = R1_censored))
g2.tree <- as_action_0K1(g2.tree, K)




REG2_Peudo <- Reg.muC_Pseudo(
Y     = R2_censored,
As    = cbind(A1, A2),
H     = cbind(x0, x1, R1_censored),
Delta = Delta,
t_max = t_max_val,
RegModel = REG2_model)

mus2.RF <- REG2_Peudo$mus.reg

E.R2.tree <- rep(NA_real_, N)
for (m in 1:N) {
if (Delta[m] == 1) {
  E.R2.tree[m] <- R2_censored[m] + mus2.RF[m, g2.tree[m] + 1] - mus2.RF[m, A2[m] + 1]
} else {
  E.R2.tree[m] <- mus2.RF[m, g2.tree[m] + 1]
}
}

PO.tree <- R1_censored + E.R2.tree



REG1 <- Reg.muRF(
      Y = PO.tree,
      As = cbind(A1),
      H = x0,
      valid_data = valid_data,
      ntree = bp$ntree,
      nodesize = bp$nodesize,
      mtry = bp$mtry,
      nsplit = bp$nsplit,
      nodedepth = NULL,
      splitrule = "mse"
    )



mus1.reg <- REG1$mus.reg

if (cfg$logit == "r") {
pis1.hat <- matrix(NA_real_, N, K)
for (a in 0:(K-1)) pis1.hat[, a+1] <- mean(A1 == a)
pis1.hat <- align_prob_matrix(pis1.hat, K)
pis1model <- NULL
} else if (cfg$logit == "t") {
if (K == 3) {
  out1 <- M.propen(A = A1, Xs = cbind(data$Hemoglobin_0, data$Potassium_0, data$Age, data$Creatinine_0))
} else if (K == 2) {
  out1 <- M.propen(A=A1,Xs=cbind(
data$Hemoglobin_0,data$Creatinine_0))

} else stop("CATRL stage1: extend propensity for K=", K)
pis1.hat <- align_prob_matrix(out1$pis.hat, K)
pis1model <- out1$propenmodel
} else if (cfg$logit == "f") {
out1 <- M.propen(A = A1, Xs = cbind(data$Hemoglobin_0, data$White_Blood_Cells_0))
pis1.hat <- align_prob_matrix(out1$pis.hat, K)
pis1model <- out1$propenmodel
}

mus_hat_train1 <- mus.AIPW(Y = PO.tree, A = A1, pis.hat = pis1.hat, mus.reg = mus1.reg)

out_valid1 <- compute_aipw_validset(
valid_data= valid_data,
pis1model      = pis1model,
mus1.reg       = REG1$mus.reg_Valid,
REG2_Peudomodel= REG2_Peudo$RegModel,
tree2          = tree2
)
mus_hat_valid1 <- out_valid1$mus.hat_valid


tuned1 <- tune_DTRtree(
eta_ = eta,
delta_ = Delta,
Y_ = PO.tree,
A_ = A1,
A2_ = A2,
A2_opt = out_valid1$A2_opt_valid,
H_ = x0,
pis.hat_ = pis1.hat,
mus.hat_ = mus_hat_train1,
valid_data = valid_data,
mus.hat_valid = mus_hat_valid1,
PO.tree_valid = out_valid1$PO.tree_valid,
t_max = t_max_val,
depth_values      = depth_values,
lambda_pct_values = lambda_pct_values,
minsplit_values   = minsplit_values,
tune_by = "rmst"
)
tree1 <- tuned1$best_model

# Prediction on a separate dataset
testdat <- test_data
xt  <- as.matrix(testdat[, stage1_cols])
x2t <- as.matrix(cbind(testdat[, stage2_cols]))


newA1_catrl <- as_action_0K1(predict.DTR(tree1, newdata = data.frame(xt)),K)
newA2_catrl <- as_action_0K1(predict.DTR(tree2, newdata = data.frame(xt, x2t, A1 = testdat$A1, R1_censored = testdat$R1_censored)),K)
