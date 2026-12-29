#include <RcppArmadillo.h>
#include <Rmath.h>
#include <roptim.h>

/* Library functions of the paper:
 Classical and Bayesian Inferences and Prediction 
 of Nadarajah-Haghighi Distribution Based On Multiple 
 Interval Type-II Censored Data 
 */

#include<iostream>
#include<algorithm>

using namespace Rcpp;
using namespace std;
using namespace arma;
using namespace roptim;

// progress bar for the MCMC loop (RcppProgress)
#include <progress.hpp>
#include <progress_bar.hpp>


// NH CDF
// [[Rcpp::export]]
double cdf_cpp(double x, NumericVector par) {
  double alp = par[0];
  double gam = par[1];
  return -std::expm1(1.0-std::exp(alp*std::log1p(gam*x)));// exp(a*log1p(g*x)) avoids rounding 1+g*x to 1
}
// NH PDF
// [[Rcpp::export]]
double pdf_cpp(double x, NumericVector par) {
  double alp = par[0];
  double gam = par[1];
  double w=std::log1p(gam*x);
  return alp*gam*std::exp((alp-1.0)*w+1.0-std::exp(alp*w));
}
// NH Survival
// [[Rcpp::export]]
double sur_cpp(double x, NumericVector par) {
  return 1.0-cdf_cpp(x, par);
}
// NH Quantile
// [[Rcpp::export]]
double qnt_cpp(double x, NumericVector par) {
  double alp = par[0];
  double gam = par[1];
  return (std::pow(1.0-std::log1p(-x),1.0/alp)-1.0)/gam;
}

// The mean and variance of NH
// [[Rcpp::export]]
double moment(double alpha,double k){
  double a=1.0+k/alpha;
  return std::exp(1.0+R::lgammafn(a)+R::pgamma(1.0,a,1.0,false,true));
}
// [[Rcpp::export]]
double NH_mean(double alpha,double lambda){
  if(alpha<=0||lambda<=0||!R_finite(alpha)||!R_finite(lambda))
    stop("alpha and lambda must be positive and finite");
  return (moment(alpha,1.0)-1.0)/lambda;
}

// [[Rcpp::export]]
double NH_variance(double alpha,double lambda){
  if(alpha<=0||lambda<=0||!R_finite(alpha)||!R_finite(lambda))
    stop("alpha and lambda must be positive and finite");
  double a=moment(alpha,1.0);
  double b=moment(alpha,2.0);
  return (b-a*a)/(lambda*lambda);
}

// Index j of the interval [t_j,t_{j+1}) that contains z
int find_int(double z,NumericVector t){
  int j=0;
  while(j<t.size()-2&&z>=t[j+1]) j++;
  return j;
}
// Generating data from NH under MITIICS (Section 2); s plays the role of r
// [[Rcpp::export]]
Rcpp::List simulate_MITIICS_new_cpp(int n,NumericVector par,int s,int m,double odd_length,double even_length){
  if(s<1||s>n||m<1) stop("Need 1<=s<=n and m>=1.");
  NumericVector u=runif(n),Z(n),t(2*m+1);
  for(int i=0;i<n;i++) Z[i]=qnt_cpp(u[i],par);
  std::sort(Z.begin(),Z.end());
  for(int i=1;i<2*m;i++) t[i]=t[i-1]+((i%2==1)?odd_length:even_length);// odd i closes a monitored period, even i a non-monitored one
  t[2*m]=R_PosInf;
  double zs=Z[s-1],tau;
  int js=find_int(zs,t),D=0;
  if(js%2==0){tau=zs;D=s;}// z_r in a monitored period: stop at z_r
  else{
    tau=(js<2*m-1)?t[js+1]:t[2*m-1];// stop at the inspection closing the period, or at u_{2m-1} if z_r>u_{2m-1}
    for(int j=0;j<n;j++) if(Z[j]<tau) D++;
  }
  std::vector<double> X,L,R;
  IntegerVector ri(m-1);// k_i, i=1,...,m-1
  for(int j=0;j<D;j++){
    int idx=find_int(Z[j],t);
    if(idx%2==0) X.push_back(Z[j]);// exact failure
    else{ri[(idx-1)/2]++;L.push_back(t[idx]);R.push_back(t[idx+1]);}// interval-censored failure
  }
  for(int j=D;j<n;j++){L.push_back(tau);R.push_back(R_PosInf);}// right-censored at tau
  int k=X.size();
  return List::create(Named("Z")=Z,Named("X")=wrap(X),Named("L")=wrap(L),Named("R")=wrap(R),Named("ri")=ri,
                            Named("intervals")=t,Named("tau")=tau,Named("D")=D,Named("k")=k,Named("Ns")=n-D);
}

// Index j of the interval (t_j,t_{j+1}] that contains z, as in Section 2 (for real data with ties at inspection times)
int find_int_rc(double z,NumericVector t){
  int j=0;
  while(j<t.size()-2&&z>t[j+1]) j++;
  return j;
}
// MITIICS sample from a given data set Z (application); s plays the role of r
// [[Rcpp::export]]
Rcpp::List generate_MITIICS_new_cpp(NumericVector Z,int s,int m,double odd_length,double even_length){
  int n=Z.size();
  if(s<1||s>n||m<1) stop("Need 1<=s<=n and m>=1.");
  NumericVector z=clone(Z),t(2*m+1);// copy: sorting must not change the data in R
  std::sort(z.begin(),z.end());
  for(int i=1;i<2*m;i++) t[i]=t[i-1]+((i%2==1)?odd_length:even_length);// odd i closes a monitored period, even i a non-monitored one
  t[2*m]=R_PosInf;
  double zs=z[s-1],tau;
  int js=find_int_rc(zs,t),D=0;
  if(js%2==0){tau=zs;D=s;}// z_r in a monitored period: stop at z_r
  else{
    tau=(js<2*m-1)?t[js+1]:t[2*m-1];// stop at the inspection closing the period, or at u_{2m-1} if z_r>u_{2m-1}
    for(int j=0;j<n;j++) if(z[j]<=tau) D++;// failures up to and including tau
  }
  std::vector<double> X,L,R;
  IntegerVector ri(m-1);// k_i, i=1,...,m-1
  for(int j=0;j<D;j++){
    int idx=find_int_rc(z[j],t);
    if(idx%2==0) X.push_back(z[j]);// exact failure
    else{ri[(idx-1)/2]++;L.push_back(t[idx]);R.push_back(t[idx+1]);}// interval-censored failure
  }
  for(int j=D;j<n;j++){L.push_back(tau);R.push_back(R_PosInf);}// right-censored at tau
  int k=X.size();
  return List::create(Named("X")=wrap(X),Named("L")=wrap(L),Named("R")=wrap(R),Named("ri")=ri,
                      Named("intervals")=t,Named("tau")=tau,Named("D")=D,Named("k")=k,Named("Ns")=n-D);
}
// Fast NH log-likelihood for MITIICS data computed on the log scale (Eq. 3.2 plus constants)
double ll_nh(double a,double g,const NumericVector &X,const NumericVector &L,const NumericVector &R){
  if(a<=0.0||g<=0.0) return R_NegInf;
  double ll=0.0;
  for(int j=0;j<X.size();j++){double w=std::log1p(g*X[j]);ll+=std::log(a*g)+(a-1.0)*w+1.0-std::exp(a*w);}// log f(x_j)
  for(int j=0;j<L.size();j++){
    double wL=1.0-std::exp(a*std::log1p(g*L[j]));// log S(L_j)
    if(!R_finite(R[j])) ll+=wL;// right-censored unit
    else ll+=wL+std::log1p(-std::exp(1.0-std::exp(a*std::log1p(g*R[j]))-wL));// log[S(L_j)-S(R_j)] for an interval-censored unit
  }
  return ll;
}
// Log-likelihood for MITIICS data from NH (exported wrapper)
// [[Rcpp::export]]
double loglik_cpp(NumericVector par,NumericVector X,NumericVector L,NumericVector R){
  return ll_nh(par[0],par[1],X,L,R);
}


// [[Rcpp::export]]
double lik_cpp(NumericVector par, 
               NumericVector X,
               NumericVector L,
               NumericVector R) {
  return std::exp(loglik_cpp(par,X,L,R));
}


// Returns -log-likelihood for roptim
class LogObjective : public Functor {
public:
  NumericVector X,L,R;
  LogObjective(NumericVector X_,NumericVector L_,NumericVector R_):X(X_),L(L_),R(R_){}
  double operator()(const arma::vec &y) override {
    double ll=ll_nh(y[0],y[1],X,L,R);
    return R_finite(ll)?-ll:1e10;// large value outside the parameter space
  }
};
// Profile log-likelihood of parameter j at value v: golden-section search over the other parameter (log scale)
double prof_ll(int j,double v,const NumericVector &X,const NumericVector &L,const NumericVector &R,const arma::vec &lower,const arma::vec &upper){
  int o=1-j;
  double lo=std::log(lower[o]),hi=std::log(upper[o]),r=(std::sqrt(5.0)-1.0)/2.0,th[2];
  th[j]=v;
  th[o]=std::exp(hi-r*(hi-lo));double c=hi-r*(hi-lo),fc=ll_nh(th[0],th[1],X,L,R);
  th[o]=std::exp(lo+r*(hi-lo));double d=lo+r*(hi-lo),fd=ll_nh(th[0],th[1],X,L,R);
  for(int it=0;it<60;it++){
    if(fc>fd){hi=d;d=c;fd=fc;c=hi-r*(hi-lo);th[o]=std::exp(c);fc=ll_nh(th[0],th[1],X,L,R);}
    else{lo=c;c=d;fc=fd;d=lo+r*(hi-lo);th[o]=std::exp(d);fd=ll_nh(th[0],th[1],X,L,R);}
  }
  return std::max(fc,fd);
}
// One ULR limit (Eqs. 3.3-3.4): bisection for profile(v)=kappa between the MLE and a bound
double ulr_end(int j,double mle,double bound,double kappa,const NumericVector &X,const NumericVector &L,const NumericVector &R,const arma::vec &lower,const arma::vec &upper){
  if(prof_ll(j,bound,X,L,R,lower,upper)>=kappa) return bound;// the likelihood region reaches the bound
  double a=std::log(mle),b=std::log(bound);
  for(int it=0;it<50;it++){double c=(a+b)/2.0;if(prof_ll(j,std::exp(c),X,L,R,lower,upper)>=kappa) a=c; else b=c;}
  return std::exp((a+b)/2.0);
}
// Adds the Length and Coverage columns and the dimnames to an interval matrix
void fill_int(NumericMatrix &M,NumericVector par){
  for(int j=0;j<2;j++){M(j,2)=M(j,1)-M(j,0);M(j,3)=(M(j,0)<=par[j]&&par[j]<=M(j,1));}
  M.attr("dimnames")=List::create(CharacterVector::create("alpha","gamma"),CharacterVector::create("Lower","Upper","Length","Coverage"));
}
// MLE (Sec. 3.1.1), ACI and log-scale ACI (Sec. 3.1.2) and ULR intervals (Sec. 3.1.3)
// [[Rcpp::export]]
Rcpp::List Estim(NumericVector par,arma::vec init,NumericVector X,NumericVector L,NumericVector R,std::string method,arma::vec lower,arma::vec upper,double level=0.95){
  LogObjective rb(X,L,R);
  Roptim<LogObjective> opt(method);
  opt.control.trace=0;
  opt.set_hessian(true);
  if(method=="L-BFGS-B"){opt.set_lower(lower);opt.set_upper(upper);}
  opt.minimize(rb,init);
  arma::vec mle=opt.par();
  if(!mle.is_finite()||arma::any(mle<=lower*1.001)||arma::any(mle>=upper*0.999)) return List::create(Named("exist")=false,Named("estim")=NumericVector(mle.begin(),mle.end()));// no interior MLE for this sample
  arma::mat vc;
  if(!arma::inv_sympd(vc,opt.hessian())) stop("The Hessian is not positive definite.");
  double z=R::qnorm(0.5+level/2.0,0.0,1.0,1,0),kappa=-rb(mle)-0.5*R::qchisq(level,1.0,1,0);// kappa = l(MLE)-chi2/2
  NumericVector est(2),ese(2);
  NumericMatrix ACI(2,4),LACI(2,4),ULR(2,4);
  for(int j=0;j<2;j++){
    est[j]=mle[j];ese[j]=std::sqrt(vc(j,j));
    ACI(j,0)=std::max(0.0,est[j]-z*ese[j]);ACI(j,1)=est[j]+z*ese[j];
    LACI(j,0)=est[j]*std::exp(-z*ese[j]/est[j]);LACI(j,1)=est[j]*std::exp(z*ese[j]/est[j]);// delta method on the log scale
    ULR(j,0)=ulr_end(j,est[j],lower[j],kappa,X,L,R,lower,upper);ULR(j,1)=ulr_end(j,est[j],upper[j],kappa,X,L,R,lower,upper);
  }
  fill_int(ACI,par);fill_int(LACI,par);fill_int(ULR,par);
  return List::create(Named("exist")=true,Named("estim")=est,Named("ese")=ese,Named("ACI")=ACI,Named("log_scale_ACI")=LACI,Named("ULR_CI")=ULR,Named("kappa")=kappa,Named("hess")=opt.hessian());
}

// Log product-spacing function for MITIICS data: spacings of the exact failures inside each monitored period
// (closed at the end of the period, or at tau), plus the probability terms of the likelihood for interval- and right-censored units
double lps_nh(double a,double g,const NumericVector &X,const NumericVector &L,const NumericVector &R,const NumericVector &t,double tau){
  if(a<=0.0||g<=0.0) return R_NegInf;
  auto F=[a,g](double x){return -std::expm1(1.0-std::exp(a*std::log1p(g*x)));};// NH CDF
  double ls=0.0;
  int j=0,nx=X.size();
  for(int w=0;w+1<t.size();w+=2){// monitored periods [t_w,t_{w+1}), w=0,2,4,...
    if(t[w]>=tau) break;
    double hi=std::min(t[w+1],tau),prev=t[w];
    bool got=false;
    while(j<nx&&X[j]<t[w+1]){ls+=std::log(std::max(F(X[j])-F(prev),1e-300));prev=X[j];j++;got=true;}// spacing D = F(x_j)-F(x_{j-1})
    if(got&&hi>prev) ls+=std::log(F(hi)-F(prev));// closing spacing of the period
  }
  for(int i=0;i<L.size();i++){
    double wL=1.0-std::exp(a*std::log1p(g*L[i]));// log S(L_i)
    if(!R_finite(R[i])) ls+=wL;// right-censored unit
    else ls+=wL+std::log1p(-std::exp(1.0-std::exp(a*std::log1p(g*R[i]))-wL));// interval-censored unit
  }
  return ls;
}
// Returns -log product-spacing function for roptim
class MPSObjective : public Functor {
public:
  NumericVector X,L,R,t;
  double tau;
  MPSObjective(NumericVector X_,NumericVector L_,NumericVector R_,NumericVector t_,double tau_):X(X_),L(L_),R(R_),t(t_),tau(tau_){}
  double operator()(const arma::vec &y) override {
    double ls=lps_nh(y[0],y[1],X,L,R,t,tau);
    return R_finite(ls)?-ls:1e10;
  }
};
// MPS estimates with ACI and log-scale ACI from the Hessian of the log product-spacing function (X must be sorted, as returned by the simulation)
// [[Rcpp::export]]
Rcpp::List Estim_MPS(NumericVector par,arma::vec init,NumericVector X,NumericVector L,NumericVector R,NumericVector t,double tau,
                     arma::vec lower,arma::vec upper,double level=0.95){
  MPSObjective ob(X,L,R,t,tau);
  Roptim<MPSObjective> opt("L-BFGS-B");
  opt.control.trace=0;opt.set_hessian(true);opt.set_lower(lower);opt.set_upper(upper);
  opt.minimize(ob,init);
  arma::vec mps=opt.par();
  if(!mps.is_finite()||arma::any(mps<=lower*1.001)||arma::any(mps>=upper*0.999)) return List::create(Named("exist")=false,Named("estim")=NumericVector(mps.begin(),mps.end()));// no interior MPS estimate
  arma::mat vc;
  if(!arma::inv_sympd(vc,arma::symmatu(opt.hessian()))) stop("The Hessian of the MPS function is not positive definite.");
  double z=R::qnorm(0.5+level/2.0,0.0,1.0,1,0);
  NumericVector est(2),ese(2);
  NumericMatrix ACI(2,4),LACI(2,4);
  for(int j=0;j<2;j++){
    est[j]=mps[j];ese[j]=std::sqrt(vc(j,j));
    ACI(j,0)=std::max(0.0,est[j]-z*ese[j]);ACI(j,1)=est[j]+z*ese[j];
    LACI(j,0)=est[j]*std::exp(-z*ese[j]/est[j]);LACI(j,1)=est[j]*std::exp(z*ese[j]/est[j]);
  }
  fill_int(ACI,par);fill_int(LACI,par);
  return List::create(Named("exist")=true,Named("estim")=est,Named("ese")=ese,Named("ACI")=ACI,Named("log_scale_ACI")=LACI);
}

// Sample quantile (type 7, the default of R's quantile)
double qtl(std::vector<double> v,double p){
  std::sort(v.begin(),v.end());
  double h=(v.size()-1)*p;
  int lo=(int)std::floor(h);
  return (lo+1<(int)v.size())?v[lo]+(h-lo)*(v[lo+1]-v[lo]):v[lo];
}
// MLE by L-BFGS-B; false when there is no interior MLE (or, with hess=true, no positive definite Hessian)
bool fit_mle(NumericVector X,NumericVector L,NumericVector R,arma::vec init,const arma::vec &lower,const arma::vec &upper,arma::vec &e,arma::mat &vc,bool hess){
  LogObjective obj(X,L,R);
  Roptim<LogObjective> opt("L-BFGS-B");
  opt.control.trace=0;opt.set_hessian(hess);opt.set_lower(lower);opt.set_upper(upper);
  opt.minimize(obj,init);
  e=opt.par();
  if(!e.is_finite()||arma::any(e<=lower*1.001)||arma::any(e>=upper*0.999)) return false;
  if(hess) return arma::inv_sympd(vc,arma::symmatu(opt.hessian()));
  return true;
}
// Jackknife acceleration constants for BCa: delete one unit (exact, interval- or right-censored) at a time
NumericVector jack_acc(NumericVector X,NumericVector L,NumericVector R,arma::vec init,const arma::vec &lower,const arma::vec &upper){
  int nx=X.size(),nl=L.size();
  std::vector<double> th[2];
  arma::vec e;arma::mat vc;
  for(int i=0;i<nx+nl;i++){
    std::vector<double> Xi,Li,Ri;
    for(int j=0;j<nx;j++) if(j!=i) Xi.push_back(X[j]);
    for(int j=0;j<nl;j++) if(nx+j!=i){Li.push_back(L[j]);Ri.push_back(R[j]);}
    NumericVector Xj(Xi.begin(),Xi.end()),Lj(Li.begin(),Li.end()),Rj(Ri.begin(),Ri.end());
    if(fit_mle(Xj,Lj,Rj,init,lower,upper,e,vc,false)){th[0].push_back(e[0]);th[1].push_back(e[1]);}
  }
  NumericVector acc(2);
  for(int j=0;j<2;j++){
    int k=th[j].size();
    if(k<3) continue;
    double mb=0.0,s2=0.0,s3=0.0;
    for(int i=0;i<k;i++) mb+=th[j][i]/k;
    for(int i=0;i<k;i++){double d=mb-th[j][i];s2+=d*d;s3+=d*d*d;}
    acc[j]=(s2>0.0)?s3/(6.0*std::pow(s2,1.5)):0.0;
  }
  return acc;
}
// BC (acc=0) and BCa percentile limit at level p, with bias constant z0 from the share of bootstrap MLEs below the MLE
double bca_lim(const std::vector<double> &v,double est,double acc,double p){
  int cnt=0,B=v.size();
  for(int i=0;i<B;i++) if(v[i]<est) cnt++;
  double prop=std::min(std::max((double)cnt/B,0.5/B),1.0-0.5/B);
  double z0=R::qnorm(prop,0.0,1.0,1,0),zp=R::qnorm(p,0.0,1.0,1,0);
  return qtl(v,R::pnorm(z0+(z0+zp)/(1.0-acc*(z0+zp)),0.0,1.0,1,0));
}
// Parametric bootstrap intervals (percentile, t, log-t, basic, BC, BCa): B samples generated from the MLE under the same MITIICS design
// [[Rcpp::export]]
Rcpp::List Boot_CI(NumericVector par,NumericVector mle,NumericVector ese,NumericVector X,NumericVector L,NumericVector R,int n,int s,int m,
                   double odd_len,double even_len,arma::vec lower,arma::vec upper,int B=1000,double level=0.95){
  std::vector<double> th[2],tt[2],tl[2];
  arma::vec init(2),e;arma::mat vc;
  init[0]=mle[0];init[1]=mle[1];
  int b=0,tries=0;
  while(b<B&&tries<5*B){
    tries++;
    List dat=simulate_MITIICS_new_cpp(n,mle,s,m,odd_len,even_len);
    NumericVector Xb=dat["X"],Lb=dat["L"],Rb=dat["R"];
    if(!fit_mle(Xb,Lb,Rb,init,lower,upper,e,vc,true)) continue;// no interior MLE or Hessian not positive definite
    for(int j=0;j<2;j++){double sb=std::sqrt(vc(j,j));th[j].push_back(e[j]);tt[j].push_back((e[j]-mle[j])/sb);tl[j].push_back((std::log(e[j])-std::log(mle[j]))/(sb/e[j]));}
    b++;
  }
  if(b<20) stop("Too few usable bootstrap samples.");
  NumericVector acc=jack_acc(X,L,R,init,lower,upper);
  double a=(1.0-level)/2.0;
  NumericMatrix BP(2,4),BT(2,4),BTL(2,4),BB(2,4),BC(2,4),BCA(2,4);
  for(int j=0;j<2;j++){
    BP(j,0)=qtl(th[j],a);BP(j,1)=qtl(th[j],1.0-a);// percentile
    BT(j,0)=std::max(0.0,mle[j]-qtl(tt[j],1.0-a)*ese[j]);BT(j,1)=mle[j]-qtl(tt[j],a)*ese[j];// studentized
    BTL(j,0)=mle[j]*std::exp(-qtl(tl[j],1.0-a)*ese[j]/mle[j]);BTL(j,1)=mle[j]*std::exp(-qtl(tl[j],a)*ese[j]/mle[j]);// studentized on the log scale
    BB(j,0)=std::max(0.0,2.0*mle[j]-BP(j,1));BB(j,1)=2.0*mle[j]-BP(j,0);// basic (reverse percentile)
    BC(j,0)=bca_lim(th[j],mle[j],0.0,a);BC(j,1)=bca_lim(th[j],mle[j],0.0,1.0-a);// bias-corrected percentile
    BCA(j,0)=bca_lim(th[j],mle[j],acc[j],a);BCA(j,1)=bca_lim(th[j],mle[j],acc[j],1.0-a);// bias-corrected and accelerated
  }
  fill_int(BP,par);fill_int(BT,par);fill_int(BTL,par);fill_int(BB,par);fill_int(BC,par);fill_int(BCA,par);
  return List::create(Named("Boot_p")=BP,Named("Boot_t")=BT,Named("Boot_t_log")=BTL,Named("Boot_basic")=BB,Named("Boot_BC")=BC,
                      Named("Boot_BCa")=BCA,Named("acceleration")=acc,Named("B_used")=b);
}

class HyperObj : public Functor {
  
private:
  arma::vec V;
  
public:
  
  HyperObj(const arma::vec& V_) : V(V_) {}
  
  double operator()(const arma::vec& x) override {
    
    Rcpp::NumericVector par =
      Rcpp::NumericVector::create(x[0], x[1]);
    
    double val = 0.0;
    
    for (int i = 0; i < V.n_elem; i++) {
      
      double fx = pdf_cpp(V[i], par);
      
      if (!R_finite(fx) || fx <= 0.0) {
        return 1e100;
      }
      
      val -= std::log(fx);
    }
    
    return val;
  }
};

// [[Rcpp::export]]
Rcpp::NumericVector HyperPara_cpp(Rcpp::NumericVector para,
                                  int Hyper_n = 100,
                                  int Hyper_It = 100,
                                  std::string method = "Nelder-Mead") {
  
  Rcpp::NumericMatrix MLE(Hyper_It, 2);
  
  int it = 0;
  
  while (it < Hyper_It) {
    
    Rcpp::NumericVector U = Rcpp::runif(Hyper_n);
    arma::vec V(Hyper_n);
    
    for (int i = 0; i < Hyper_n; i++) {
      V[i] = qnt_cpp(U[i], para);
    }
    
    HyperObj obj(V);
    
    arma::vec init(2);
    init[0] = para[0];
    init[1] = para[1];
    
    Roptim<HyperObj> opt(method);
    opt.control.trace = 0;
    
    try {
      opt.minimize(obj, init);
    } catch (...) {
      continue;
    }
    
    arma::vec est = opt.par();
    
    if (!std::isfinite(est[0]) || !std::isfinite(est[1]) ||
        est[0] <= 0.0 || est[1] <= 0.0) {
      continue;
    }
    
    MLE(it, 0) = est[0];
    MLE(it, 1) = est[1];
    
    it++;
  }
  
  Rcpp::NumericVector alp = MLE(_, 0);
  Rcpp::NumericVector bet = MLE(_, 1);
  
  double mean_alp = Rcpp::mean(alp);
  double mean_bet = Rcpp::mean(bet);
  
  double se_alp = Rcpp::sd(alp);
  double se_bet = Rcpp::sd(bet);
  
  double a1 = std::pow(mean_alp, 2.0) / std::pow(se_alp, 2.0);
  double b1 = mean_alp / std::pow(se_alp, 2.0);
  
  double a2 = std::pow(mean_bet, 2.0) / std::pow(se_bet, 2.0);
  double b2 = mean_bet / std::pow(se_bet, 2.0);
  
  Rcpp::NumericVector h =
    Rcpp::NumericVector::create(a1, b1, a2, b2);
  
  h.names() =
    Rcpp::CharacterVector::create("a1", "b1", "a2", "b2");
  
  return h;
}
// Hyperparameters of the informative gamma priors from MLEs of MITIICS samples, matched by median and MAD (robust to ridge estimates)
// [[Rcpp::export]]
NumericVector HyperPara_MITIICS_cpp(NumericVector para,int n,int s,int m,double odd_len,double even_len,arma::vec lower,arma::vec upper,int Hyper_It=1000){
  NumericMatrix E(Hyper_It,2);
  int it=0,tries=0;
  while(it<Hyper_It&&tries<20*Hyper_It){
    tries++;
    List dat=simulate_MITIICS_new_cpp(n,para,s,m,odd_len,even_len);
    NumericVector X=dat["X"],L=dat["L"],R=dat["R"];
    LogObjective obj(X,L,R);
    Roptim<LogObjective> opt("L-BFGS-B");
    opt.control.trace=0;opt.set_lower(lower);opt.set_upper(upper);
    arma::vec init(2);init[0]=para[0];init[1]=para[1];
    opt.minimize(obj,init);
    arma::vec e=opt.par();
    if(!e.is_finite()||arma::any(e<=lower*1.001)||arma::any(e>=upper*0.999)) continue;// skip samples without an interior MLE
    E(it,0)=e[0];E(it,1)=e[1];it++;
  }
  if(it<10) stop("Too few samples with an interior MLE.");
  NumericVector h(4);
  for(int j=0;j<2;j++){
    NumericVector v(it);
    for(int i=0;i<it;i++) v[i]=E(i,j);
    double md=Rcpp::median(v);
    NumericVector dv=Rcpp::abs(v-md);
    double sd=1.4826*Rcpp::median(dv);// robust standard deviation
    h[2*j]=md*md/(sd*sd);h[2*j+1]=md/(sd*sd);// prior mean = median, prior variance = sd^2
  }
  h.names()=CharacterVector::create("a1","b1","a2","b2");
  return h;
}
// HPD interval as defined in Section 4.1 (shortest interval of k=floor(level*M) sorted draws)
NumericVector hpd_cpp(NumericVector x,double level){
  NumericVector g=clone(x);
  std::sort(g.begin(),g.end());
  int M=g.size(),k=(int)std::floor(level*M),j0=0;
  for(int j=1;j<M-k;j++) if(g[j+k]-g[j]<g[j0+k]-g[j0]) j0=j;
  return NumericVector::create(g[j0],g[j0+k]);
}
// Log-posterior (4.4) up to a constant with gamma priors h=(a1,b1,a2,b2)
double logpost_cpp(double a,double g,const NumericVector &X,const NumericVector &L,const NumericVector &R,const NumericVector &h){
  if(a<=0.0||g<=0.0) return R_NegInf;
  return ll_nh(a,g,X,L,R)+(h[0]-1.0)*std::log(a)-h[1]*a+(h[2]-1.0)*std::log(g)-h[3]*g;
}
// Metropolis-within-Gibbs sampler (Algorithm 1) with SEL (4.7), LINEX (4.8) for each value in q, and HPD intervals; draws restricted to (lower,upper)
// [[Rcpp::export]]
Rcpp::List MH_sample(NumericVector par,NumericVector init,NumericVector X,NumericVector L,NumericVector R,NumericVector se,NumericVector h,
                     int MC_size,int MC_burn,NumericVector q,NumericVector lower,NumericVector upper,double level=0.95,bool display_progress=false){
  NumericMatrix S(MC_size,2);
  NumericVector acc(2);
  double a=init[0],g=init[1],lp=logpost_cpp(a,g,X,L,R,h);
  S(0,0)=a;S(0,1)=g;
  Progress prog(MC_size,display_progress);
  for(int i=1;i<MC_size;i++){
    double a1=std::exp(R::rnorm(std::log(a),se[0]));// log-scale proposal for alpha
    double lp1=(a1<=lower[0]||a1>=upper[0])?R_NegInf:logpost_cpp(a1,g,X,L,R,h);// zero posterior outside (lower,upper): proposal is rejected
    if(std::log(R::runif(0.0,1.0))<=lp1-lp+std::log(a1/a)){a=a1;lp=lp1;acc[0]++;}// a1/a is the Jacobian factor
    double g1=std::exp(R::rnorm(std::log(g),se[1]));// log-scale proposal for gamma given the new alpha
    lp1=(g1<=lower[1]||g1>=upper[1])?R_NegInf:logpost_cpp(a,g1,X,L,R,h);
    if(std::log(R::runif(0.0,1.0))<=lp1-lp+std::log(g1/g)){g=g1;lp=lp1;acc[1]++;}
    S(i,0)=a;S(i,1)=g;// a rejected proposal keeps the current values
    if(i%1000==0) checkUserInterrupt();
    prog.increment();
  }
  int M=MC_size-MC_burn,nq=q.size();
  NumericMatrix out(M,2),HPD(2,4),lin(nq,2);
  NumericVector sel(2);
  for(int j=0;j<2;j++){
    double s1=0.0;
    for(int i=0;i<M;i++){out(i,j)=S(i+MC_burn,j);s1+=out(i,j);}
    sel[j]=s1/M;
    for(int k=0;k<nq;k++){double s2=0.0;for(int i=0;i<M;i++) s2+=std::exp(-q[k]*out(i,j));lin(k,j)=-std::log(s2/M)/q[k];}// one row per LINEX q
    NumericVector col=out(_,j),hp=hpd_cpp(col,level);
    HPD(j,0)=hp[0];HPD(j,1)=hp[1];
  }
  fill_int(HPD,par);
  NumericVector rate=acc/(MC_size-1.0);
  return List::create(Named("est_SEL")=sel,Named("est_LIN")=lin,Named("HPD")=HPD,Named("MH_sample")=out,Named("accept_rate")=rate);
}
// Metropolis-Hastings with a joint random-walk proposal on (log alpha, log gamma). Sig is the initial proposal
// covariance of the log-parameters (inverse Hessian at the MLE); during burn-in it is replaced every adapt_every
// iterations by the sample covariance of the second half of the draws so far, and it is kept fixed after burn-in.
// Returns the same list as MH_sample (SEL, LINEX for each q, HPD intervals, retained draws, acceptance rate).
// [[Rcpp::export]]
Rcpp::List MH_block(NumericVector par,NumericVector init,NumericVector X,NumericVector L,NumericVector R,arma::mat Sig,NumericVector h,
                    int MC_size,int MC_burn,NumericVector q,NumericVector lower,NumericVector upper,double level=0.95,
                    double scale=1.68,int adapt_every=500){
  arma::mat C=scale*arma::chol(arma::symmatu(Sig),"lower");// 2.38/sqrt(2)=1.68 for two parameters
  double a=init[0],g=init[1],lp=logpost_cpp(a,g,X,L,R,h),acc=0.0;
  if(a<=lower[0]||a>=upper[0]||g<=lower[1]||g>=upper[1]||!R_finite(lp)) stop("init must lie inside (lower,upper).");
  NumericMatrix S(MC_size,2);
  S(0,0)=a;S(0,1)=g;
  for(int i=1;i<MC_size;i++){
    double z1=R::norm_rand(),z2=R::norm_rand();
    double a1=a*std::exp(C(0,0)*z1),g1=g*std::exp(C(1,0)*z1+C(1,1)*z2);// correlated proposal along the ridge
    double lp1=(a1<=lower[0]||a1>=upper[0]||g1<=lower[1]||g1>=upper[1])?R_NegInf:logpost_cpp(a1,g1,X,L,R,h);
    if(std::log(R::unif_rand())<=lp1-lp+std::log(a1*g1/(a*g))){a=a1;g=g1;lp=lp1;if(i>=MC_burn) acc++;}// a1*g1/(a*g): Jacobian
    S(i,0)=a;S(i,1)=g;
    if(i<MC_burn&&i>=adapt_every&&i%adapt_every==0){// adapt the proposal during burn-in only
      int i0=i/2;
      arma::mat Y(i-i0+1,2);
      for(int k=i0;k<=i;k++){Y(k-i0,0)=std::log(S(k,0));Y(k-i0,1)=std::log(S(k,1));}
      arma::mat Cn;
      if(arma::chol(Cn,arma::cov(Y)+1e-10*arma::eye(2,2),"lower")) C=scale*Cn;
    }
    if(i%1000==0) checkUserInterrupt();
  }
  int M=MC_size-MC_burn,nq=q.size();
  NumericMatrix out(M,2),HPD(2,4),lin(nq,2);
  NumericVector sel(2);
  for(int j=0;j<2;j++){
    double s1=0.0;
    for(int i=0;i<M;i++){out(i,j)=S(i+MC_burn,j);s1+=out(i,j);}
    sel[j]=s1/M;
    for(int k=0;k<nq;k++){double s2=0.0;for(int i=0;i<M;i++) s2+=std::exp(-q[k]*out(i,j));lin(k,j)=-std::log(s2/M)/q[k];}
    NumericVector col=out(_,j),hp=hpd_cpp(col,level);
    HPD(j,0)=hp[0];HPD(j,1)=hp[1];
  }
  fill_int(HPD,par);
  double rate=acc/(double)M;// one joint move, so the same rate for alpha and gamma
  return List::create(Named("est_SEL")=sel,Named("est_LIN")=lin,Named("HPD")=HPD,Named("MH_sample")=out,
                            Named("accept_rate")=NumericVector::create(rate,rate));
}