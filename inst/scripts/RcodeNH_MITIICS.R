##--------------------------------------------------------------------------------
# Simulation study of the paper
#   Classical and Bayesian Inferences and Prediction of Nadarajah-Haghighi Distribution
#   Based On Multiple Interval Type-II Censored Data
# Authors: Riyadh Al-Mosawi and Sanku Dey
# Computes, for one simulation setting: MLE (ACI, log-ACI, ULR, Boot-p, Boot-t, log Boot-t, Basic, BC,
# BCa), MPS (ACI, log-ACI) and Bayes estimates by MCMC (SEL, LINEX, HPD) under informative and
# non-informative gamma priors.
# Usage: install the package NH.MITIICS, set INDEX_SET (1,...,12) and run this script, e.g.
#   Sys.setenv(INDEX_SET = 1); source(system.file("scripts", "RcodeNH_MITIICS.R", package = "NH.MITIICS"))
# The results are saved as NH_MITIICS_Results_<INDEX_SET>.RData in the working directory.
##--------------------------------------------------------------------------------
rm(list=ls())
cat("\014")
options(width=100,max.print=10000,digits=4,scipen=999)
library(NH.MITIICS)# install with remotes::install_github("RiyadhAl-Mosawi/NH.MITIICS")
#-- Simulation settings: alpha, gamma, n, s = frac*n, m; inspection lengths from the quantiles, so that u_{2m-1} = Q(0.95)
#-- (edit alpha and gamma below for the other parameter sets of the paper)
DataSet <- function(index_set=1){
  G <- expand.grid(m=c(4,6),frac=c(0.8,0.9),n=c(50,100,200),gamma=1.6,alpha=0.8)
  if(index_set<1||index_set>nrow(G)) stop("index_set must be between 1 and ",nrow(G),".")
  r <- G[index_set,]
  even_len <- qnt_cpp(0.95,c(r$alpha,r$gamma))/(3*r$m-1)# non-monitored length; monitored length = 2*even_len
  c(n=r$n,alpha=r$alpha,gamma=r$gamma,s=round(r$frac*r$n),m=r$m,odd_len=2*even_len,even_len=even_len)
}
#-- MCMC size and burn-in
MC_size = 21000
MC_burn = 1000# 20000 retained draws are enough for SEL, LINEX and HPD
#-- LINEX parameters
q_val = c(-0.1,0.5)
Sim_no = 1000# CP standard error = 0.007 (it is 0.022 with 100 replicates)
B_boot = 2000# bootstrap samples per replicate
max_fail = 5*Sim_no# stop if too many samples are rejected
#--------------------------------------
# Change index_set from 1,2,...,12
#--------------------------------------
index_set = as.integer(Sys.getenv("INDEX_SET","1"))
# set with Sys.setenv(INDEX_SET=...) before source(); rm(list=ls()) does not remove it
para_set = DataSet(index_set)
n = para_set["n"]; s = para_set["s"]; m = para_set["m"]
odd_len = para_set["odd_len"]; even_len = para_set["even_len"]
par_true = as.numeric(c(para_set["alpha"],para_set["gamma"]))
lower_lim = c(0.01,0.01)
upper_lim = c(10,10)
par_init = c(0.1,0.1)# starting values that do not use the true parameters
set.seed(2021)
h_inf = as.numeric(HyperPara_MITIICS_cpp(par_true,n,s,
                                         m,odd_len,even_len,
                                         lower_lim,upper_lim,Hyper_It=1000))# robust (median/MAD) elicitation
lb_MCMC = c(0.01,0.01); ub_MCMC = c(10,10)# MCMC draws restricted to (lb_MCMC, ub_MCMC)
h_non = c(0,0,0,0)# non-informative prior (improper; proper after restriction to (lb_MCMC, ub_MCMC))
cat("Informative hyperparameters (a1,b1,a2,b2):",round(h_inf,3),"\n")
#-- Storage: 1st dim = parameter (alpha,gamma), 2nd dim = replicate
MLE = array(NA,dim=c(2,Sim_no,40))# Est, Bias, SE^2, ESE, (L,U,AL,CP) ACI, log-ACI, ULR, Boot-p, Boot-t, log Boot-t, Basic, BC, BCa
MPS = array(NA,dim=c(2,Sim_no,12))# Est, Bias, SE^2, ESE, (L,U,AL,CP) ACI, (L,U,AL,CP) log-ACI
SEL_non = SEL_inf = array(NA,dim=c(2,Sim_no,7))# Est, Bias, SE^2, (L,U,AL,CP) HPD
LIN_non = LIN_inf = array(NA,dim=c(2,Sim_no,length(q_val),3))# Est, Bias, SE^2 for each q
ACC_non = ACC_inf = matrix(NA,Sim_no,2)# acceptance rates
it = 1; fail = 0; nonexist = 0; mps_nonexist = 0
start.time = Sys.time()
while(it<=Sim_no && fail+nonexist<max_fail){
  data = simulate_MITIICS_new_cpp(n,par_true,s,m,odd_len,even_len)
  X = data$X; L = data$L; R = data$R
  #------------- MLE, ACI, log-ACI and ULR (one call; Estim already iterates to convergence)
  mle.res = try(Estim(par_true,par_init,X,L,R,"L-BFGS-B",lower_lim,upper_lim),silent=TRUE)
  if(inherits(mle.res,"try-error")){fail = fail+1; next}
  if(!mle.res$exist){nonexist = nonexist+1; next}# no interior MLE: likelihood increases along alpha->Inf, gamma->0
  mle.est = mle.res$estim; mle.ese = mle.res$ese
  if(any(mle.est<=lb_MCMC|mle.est>=ub_MCMC)){nonexist = nonexist+1; next}# the MCMC must start inside its bounds
  #------------- MPS estimates (kept as NA in this replicate when no interior MPS estimate exists)
  mps.res = try(Estim_MPS(par_true,par_init,X,L,R,data$intervals,data$tau,lower_lim,upper_lim),silent=TRUE)
  mps.ok = !inherits(mps.res,"try-error") && mps.res$exist
  if(!mps.ok) mps_nonexist = mps_nonexist+1
  #------------- Parametric bootstrap-p and bootstrap-t intervals
  boot.res = try(Boot_CI(par_true,mle.est,mle.ese,X,L,R,as.integer(n),as.integer(s),as.integer(m),
                         as.numeric(odd_len),as.numeric(even_len),lower_lim,upper_lim,B=as.integer(B_boot)),silent=TRUE)
  if(inherits(boot.res,"try-error")){fail = fail+1; next}
  #------------- MCMC: log-scale proposal sd = SE(log theta) = ese/est, capped for very flat likelihoods
  se_log = pmin(mle.ese/mle.est,1)
  MH_non = try(MH_sample(par_true,mle.est,X,L,R,se_log,h_non,MC_size,MC_burn,q_val,lb_MCMC,ub_MCMC),silent=TRUE)
  MH_inf = try(MH_sample(par_true,mle.est,X,L,R,se_log,h_inf,MC_size,MC_burn,q_val,lb_MCMC,ub_MCMC),silent=TRUE)
  if(inherits(MH_non,"try-error")||inherits(MH_inf,"try-error")){fail = fail+1; next}
  if(any(!is.finite(c(MH_non$est_SEL,MH_non$est_LIN,MH_inf$est_SEL,MH_inf$est_LIN)))){fail = fail+1; next}
  #------------- Store results
  for(j in 1:2){
    e = mle.est[j]-par_true[j]
    MLE[j,it,] = c(mle.est[j],e,e^2,mle.ese[j],mle.res$ACI[j,],mle.res$log_scale_ACI[j,],mle.res$ULR_CI[j,],boot.res$Boot_p[j,],boot.res$Boot_t[j,],boot.res$Boot_t_log[j,],
                  boot.res$Boot_basic[j,],boot.res$Boot_BC[j,],boot.res$Boot_BCa[j,])
    if(mps.ok){e = mps.res$estim[j]-par_true[j]; MPS[j,it,] = c(mps.res$estim[j],e,e^2,mps.res$ese[j],mps.res$ACI[j,],mps.res$log_scale_ACI[j,])}
    e = MH_non$est_SEL[j]-par_true[j]; SEL_non[j,it,] = c(MH_non$est_SEL[j],e,e^2,MH_non$HPD[j,])
    e = MH_inf$est_SEL[j]-par_true[j]; SEL_inf[j,it,] = c(MH_inf$est_SEL[j],e,e^2,MH_inf$HPD[j,])
    for(k in seq_along(q_val)){
      e = MH_non$est_LIN[k,j]-par_true[j]; LIN_non[j,it,k,] = c(MH_non$est_LIN[k,j],e,e^2)
      e = MH_inf$est_LIN[k,j]-par_true[j]; LIN_inf[j,it,k,] = c(MH_inf$est_LIN[k,j],e,e^2)
    }
  }
  cat("== replicate",it,"| set",index_set,"| MLE =",round(mle.est,3),"| k =",data$k,"interval =",sum(data$ri),"censored =",data$Ns,"\n")
  ACC_non[it,] = MH_non$accept_rate; ACC_inf[it,] = MH_inf$accept_rate
  it = it+1
}
cat("Elapsed time:",format(Sys.time()-start.time),"| failed:",fail,"| samples without interior MLE:",nonexist,
    "(",round(100*nonexist/(nonexist+it-1),1),"% ) | replicates without MPS estimate:",mps_nonexist,"\n")
save.image(paste0("NH_MITIICS_Results_",index_set,".RData"))
#-- Summary tables: rows = methods, columns = (alpha, gamma)
avg = function(A,cols) apply(A[,,cols,drop=FALSE],c(1,3),base::mean,na.rm=TRUE)
point_row = function(A) c(avg(A,1:3)[1,],avg(A,1:3)[2,])
lin_row = function(A,k) c(apply(A[1,,k,],2,base::mean,na.rm=TRUE),apply(A[2,,k,],2,base::mean,na.rm=TRUE))
Results_point = rbind(MLE=point_row(MLE),MPS=point_row(MPS),SEL_inf=point_row(SEL_inf),SEL_non=point_row(SEL_non))
for(k in seq_along(q_val)){
  Results_point = rbind(Results_point,lin_row(LIN_inf,k),lin_row(LIN_non,k))
  rownames(Results_point)[nrow(Results_point)-1:0] = paste0(c("LIN_inf_q=","LIN_non_q="),q_val[k])
}
colnames(Results_point) = paste(rep(c("alpha","gamma"),each=3),c("Est","Bias","MSE"),sep="_")
int_row = function(A,cols) c(avg(A,cols)[1,],avg(A,cols)[2,])
Results_int = rbind(ACI=int_row(MLE,5:8),logACI=int_row(MLE,9:12),MPS_ACI=int_row(MPS,5:8),MPS_logACI=int_row(MPS,9:12),ULR=int_row(MLE,13:16),Boot_p=int_row(MLE,17:20),Boot_t=int_row(MLE,21:24),Boot_t_log=int_row(MLE,25:28),
                    Boot_basic=int_row(MLE,29:32),Boot_BC=int_row(MLE,33:36),Boot_BCa=int_row(MLE,37:40),HPD_inf=int_row(SEL_inf,4:7),HPD_non=int_row(SEL_non,4:7))
colnames(Results_int) = paste(rep(c("alpha","gamma"),each=4),c("L","U","AL","CP"),sep="_")
#-- Median of the estimates: shows whether a large mean bias comes from a few extreme samples
Results_median = rbind(MLE=apply(MLE[,,1],1,median,na.rm=TRUE),MPS=apply(MPS[,,1],1,median,na.rm=TRUE),SEL_inf=apply(SEL_inf[,,1],1,median,na.rm=TRUE),SEL_non=apply(SEL_non[,,1],1,median,na.rm=TRUE))
colnames(Results_median) = c("alpha","gamma")
print(Results_point)
print(Results_int)
print(Results_median)
#-- Median interval lengths (not dominated by a few very flat likelihoods) and distance of CP from 0.95
med_len = function(A,col) apply(A[,,col],1,median,na.rm=TRUE)
Results_medlen = rbind(ACI=med_len(MLE,7),logACI=med_len(MLE,11),MPS_ACI=med_len(MPS,7),MPS_logACI=med_len(MPS,11),ULR=med_len(MLE,15),Boot_p=med_len(MLE,19),Boot_t=med_len(MLE,23),
                       Boot_t_log=med_len(MLE,27),Boot_basic=med_len(MLE,31),Boot_BC=med_len(MLE,35),Boot_BCa=med_len(MLE,39),
                       HPD_inf=med_len(SEL_inf,6),HPD_non=med_len(SEL_non,6))
colnames(Results_medlen) = c("alpha_MedAL","gamma_MedAL")
print(cbind(Results_medlen,CP_gap_alpha=abs(Results_int[,"alpha_CP"]-0.95),CP_gap_gamma=abs(Results_int[,"gamma_CP"]-0.95)))
cat("Mean acceptance rates (alpha, gamma): non-inf =",colMeans(ACC_non,na.rm=TRUE),"| inf =",colMeans(ACC_inf,na.rm=TRUE),"\n")
