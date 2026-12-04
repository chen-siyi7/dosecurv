#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;



double a1_nll(NumericVector theta, NumericVector Y_T, NumericVector Y_E,
              IntegerVector doses, int J) {
  if (theta.size()!=2*J+3 || J<3 || Y_T.size()!=Y_E.size() || Y_T.size()!=doses.size())
    stop("Invalid likelihood dimensions");
  double aT=theta[0], aE=theta[J], sT=std::exp(theta[2*J]), sE=std::exp(theta[2*J+1]);
  double rho=std::tanh(theta[2*J+2]), om=1-rho*rho;
  if(om<=1e-12) return 1e20;
  NumericVector mt(J), ge(J), me(J);
  mt[0]=aT;
  double sumg=0;
  for(int j=1;j<J;++j){double b=theta[j]; mt[j]=mt[j-1]+std::max(b,0.0)+std::log1p(std::exp(-std::abs(b)));}
  for(int j=0;j<J-1;++j){ge[j]=theta[J+1+j];sumg+=ge[j];}
  ge[J-1]=-sumg;
  for(int j=0;j<J;++j) me[j]=aE+ge[j];
  int paired=0;
  double quad=0, marginal=0;
  for(int i=0;i<Y_T.size();++i){
    int j=doses[i]-1;
    if(j<0 || j>=J || !R_finite(Y_T[i])) stop("Invalid observed toxicity or dose");
    double et=Y_T[i]-mt[j];
    if(NumericVector::is_na(Y_E[i])){marginal+=R::dnorm(et,0,sT,true);continue;}
    if(!R_finite(Y_E[i])) stop("Invalid efficacy");
    double ee=Y_E[i]-me[j];
    quad+=(et*et/(sT*sT)-2*rho*et*ee/(sT*sE)+ee*ee/(sE*sE))/om;
    ++paired;
  }
  double ll=-0.5*paired*(2*std::log(2*M_PI)+std::log(sT*sT*sE*sE*om))-0.5*quad+marginal;
  double lp=-0.5*aT*aT/4;
  double bsum=0;
  for(int j=1;j<J;++j){double b=theta[j]+1;bsum+=b*b/2;}
  lp-=0.5*bsum;
  lp-=0.5*aE*aE/4;
  double dsum=0;
  for(int j=2;j<J;++j){double d=ge[j]-2*ge[j-1]+ge[j-2];dsum+=d*d;}
  lp-=0.5*dsum;
  lp-=0.5*ge[0]*ge[0]/4+0.5*ge[1]*ge[1]/4;
  lp+=theta[2*J]-0.5*std::exp(2*theta[2*J]);
  lp+=theta[2*J+1]-0.5*std::exp(2*theta[2*J+1]);
  lp+=std::log(om);
  return -(ll+lp);
}


NumericMatrix a1_conditional_utility(NumericMatrix muT, NumericMatrix muE,
                                     NumericVector sT, NumericVector sE, NumericVector rho,
                                     int M, double alpha, double beta, double lam) {
  int S=muT.nrow(),J=muT.ncol();
  NumericVector z1=Rcpp::rnorm(S*M), z2=Rcpp::rnorm(S*M);
  NumericMatrix ans(S,J);
  for(int j=0;j<J;++j) for(int s=0;s<S;++s){
    long double total=0;
    double om=std::sqrt(std::max(1-rho[s]*rho[s],0.0));
    for(int m=0;m<M;++m){
      int index=s+S*m;
      double yt=muT(s,j)+sT[s]*z1[index];
      double ye=muE(s,j)+sE[s]*(rho[s]*z1[index]+om*z2[index]);
      double xt=R::plogis(yt,0,1,true,false),xe=R::plogis(ye,0,1,true,false);
      total+=std::pow(xe,alpha)*std::exp(-lam*std::pow(xt,beta));
    }
    ans(s,j)=total/M;
  }
  return ans;
}
