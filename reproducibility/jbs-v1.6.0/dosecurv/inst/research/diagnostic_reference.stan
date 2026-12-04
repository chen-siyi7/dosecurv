data {
 int<lower=1> H;
 int<lower=1> O;
 array[O] int<lower=1,upper=H> observed_dose;
 vector<lower=1>[O] nt;
 vector[2*O] mean_observed;
 real<lower=0> sxx;
 real<lower=0> residual_sse;
 real residual_cross;
 real regression_center;
 real<lower=0> regression_scale;
 int<lower=0,upper=2> prior_mode;
 int<lower=0,upper=1> baseline_risk;
 vector[H-1] log_width;
 real log_span_location;
 matrix[H-1,H-1] slope_precision;
 real baseline_location;
 real<lower=0> baseline_sd;
 matrix[O,O] efficacy_covariance;
}
parameters {vector[H+2] v;}
transformed parameters {
 vector[H+2] h=v;
 real st=exp(v[H]);
 real tau=exp(v[H+1]);
 real b=regression_center+tau*v[H+2]/regression_scale;
 real se=sqrt(square(tau)+square(b*st));
 real rho=b*st/se;
 h[H+1]=log(se);h[H+2]=atanh(rho);
}
model {
 real logom=2*log(tau)-2*log(se);
 if(logom<=log(1e-12))target+=negative_infinity();
 else {
  vector[H] off;vector[H-1] z;
  real mean0=baseline_risk?st*baseline_location:0;
  real variance0=baseline_risk?square(st*baseline_sd):4;
  matrix[2*O,2*O] W=rep_matrix(0,2*O,2*O);
  vector[2*O] prior_mean=rep_vector(0,2*O);
  off[1]=0;
  if(H>1)for(j in 1:(H-1)){
   real delta=log1p_exp(h[j]);real ld=log(delta);
   off[j+1]=off[j]+delta;
   if(prior_mode==0)target+=-.25*square(h[j]+1);
   else {
    z[j]=ld-log_width[j]-log_span_location-(prior_mode==2?log(st):0);
    target+=log_inv_logit(h[j])-ld;
   }
  }
  if(prior_mode!=0&&H>1)target+=-.5*dot_product(z,slope_precision*z);
  target+=log(st)-.5*square(st)+log(se)-.5*square(se)+logom;
  target+=log(st)-log(se)+log(tau)-log(regression_scale);
  for(j in 1:O){
   prior_mean[2*j-1]=mean0+off[observed_dose[j]];
   for(k in 1:O){W[2*j-1,2*k-1]=variance0;W[2*j,2*k]=efficacy_covariance[j,k];}
   W[2*j-1,2*j-1]+=square(st)/nt[j];W[2*j,2*j]+=square(se)/nt[j];
   W[2*j-1,2*j]=b*square(st)/nt[j];W[2*j,2*j-1]=W[2*j-1,2*j];
  }
  target+=multi_normal_cholesky_lpdf(mean_observed|prior_mean,cholesky_decompose(W));
  target+=-(sum(nt)-O)*(log(2*pi())+log(st)+log(tau))-sum(log(nt));
  target+=-.5*(sxx/square(st)+residual_sse/square(tau)
      -2*v[H+2]*residual_cross/(regression_scale*tau)
      +square(v[H+2])*sxx/square(regression_scale));
 }
}
