#include "a1_reference.h"



double a3_nll(NumericVector theta, NumericVector Y_T, NumericVector Y_E,
              IntegerVector doses, int J, int prior_mode, bool baseline_risk,
              NumericVector log_width, double log_span_location,
              NumericMatrix precision, double baseline_location, double baseline_sd) {
  double nll=a1_nll(theta,Y_T,Y_E,doses,J);
  if(prior_mode==0) return nll;
  if(log_width.size()!=J-1 || precision.nrow()!=J-1 || precision.ncol()!=J-1)
    stop("Invalid prior dimensions");
  NumericVector z(J-1);
  for(int j=1;j<J;++j) {
    double b=theta[j];
    double delta=std::max(b,0.0)+std::log1p(std::exp(-std::abs(b)));
    double log_delta=b < -30 ? b : std::log(delta);
    nll-=0.25*(b+1)*(b+1);
    z[j-1]=log_delta-log_width[j-1]-log_span_location;
    if(prior_mode==2) z[j-1]-=theta[2*J];
    double log_jac=-std::max(-b,0.0)-std::log1p(std::exp(-std::abs(b)))-log_delta;
    nll-=log_jac;
  }
  for(int j=0;j<J-1;++j)for(int k=0;k<J-1;++k)nll+=0.5*z[j]*precision(j,k)*z[k];
  if(baseline_risk) {
    nll-=0.125*theta[0]*theta[0];
    double u=(theta[0]/std::exp(theta[2*J])-baseline_location)/baseline_sd;
    nll+=0.5*u*u+theta[2*J];
  }
  return R_finite(nll) ? nll : 1e20;
}


NumericVector a3_log_targets(NumericMatrix samples, NumericVector Y_T, NumericVector Y_E,
              IntegerVector doses, int J, int prior_mode, bool baseline_risk,
              NumericVector log_width, double log_span_location,
              NumericMatrix precision, double baseline_location, double baseline_sd) {
  NumericVector ans(samples.nrow());
  for(int s=0;s<samples.nrow();++s) {
    NumericVector theta=samples(s,_);
    ans[s]=-a3_nll(theta,Y_T,Y_E,doses,J,prior_mode,baseline_risk,log_width,
                   log_span_location,precision,baseline_location,baseline_sd);
  }
  return ans;
}
