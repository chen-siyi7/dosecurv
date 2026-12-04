
#include <RcppEigen.h>
#include <cmath>
using namespace Rcpp;
double d6_sig(double x){return x>=0?1/(1+std::exp(-x)):std::exp(x)/(1+std::exp(x));}
void d6_marg(double m,double sd,double a,double b,double lam,bool tox,
 const NumericVector& z,const NumericVector& w,double* out){
 out[0]=out[1]=out[2]=0;
 for(int k=0;k<z.size();++k){
  double x=d6_sig(m+sd*z[k]),v,d,dd;
  if(tox){double l=-lam*b*std::pow(x,b)*(1-x);
   v=std::exp(-lam*std::pow(x,b));d=v*l;
   dd=v*(l*l+l*(b*(1-x)-x));
  }else{v=std::pow(x,a);d=a*v*(1-x);
   dd=a*v*(1-x)*(a*(1-x)-x);}
  out[0]+=w[k]*v;out[1]+=w[k]*d;out[2]+=w[k]*dd;
 }
}


List d6_values(NumericMatrix mt,NumericMatrix me,NumericVector st,NumericVector se,
 NumericVector rho,NumericVector z,NumericVector w,double alpha=1,double beta=1,double lam=2){
 int S=mt.nrow(),J=mt.ncol(),K=z.size();
 if(me.nrow()!=S||me.ncol()!=J||st.size()!=S||se.size()!=S||rho.size()!=S||w.size()!=K)stop("Invalid dimensions");
 NumericMatrix joint(S,J),ind(S,J),linear(S,J),htt(S,J),hte(S,J),hee(S,J),gt(S,J),ge(S,J);
 for(int s=0;s<S;++s)for(int j=0;j<J;++j){
  double at[3],ae[3];d6_marg(mt(s,j),st[s],alpha,beta,lam,true,z,w,at);
  d6_marg(me(s,j),se[s],alpha,beta,lam,false,z,w,ae);
  ind(s,j)=at[0]*ae[0];linear(s,j)=rho[s]*st[s]*se[s]*at[1]*ae[1];
  htt(s,j)=at[2]*ae[0];hte(s,j)=at[1]*ae[1];hee(s,j)=at[0]*ae[2];
  gt(s,j)=at[1]*ae[0];ge(s,j)=at[0]*ae[1];
  if(std::abs(rho[s])<1e-15){joint(s,j)=ind(s,j);continue;}
  double sum=0,om=std::sqrt(std::max(0.,1-rho[s]*rho[s]));
  for(int k=0;k<K;++k){double xt=d6_sig(mt(s,j)+st[s]*z[k]);
   double t=std::exp(-lam*std::pow(xt,beta));
   for(int l=0;l<K;++l){double xe=d6_sig(me(s,j)+se[s]*(rho[s]*z[k]+om*z[l]));
    sum+=w[k]*w[l]*t*std::pow(xe,alpha);}}
  joint(s,j)=sum;
 }
 return List::create(_["joint"]=joint,_["independent"]=ind,_["association_linear"]=linear,
  _["htt"]=htt,_["hte"]=hte,_["hee"]=hee,_["gt"]=gt,_["ge"]=ge);
}




List d6_lookahead(NumericMatrix mt,NumericMatrix me,NumericVector st,NumericVector se,
 NumericVector rho,NumericMatrix utility,NumericMatrix pt,NumericMatrix pe,
 IntegerVector n_dose,IntegerVector candidate,NumericMatrix future_t,NumericMatrix future_e,
 double xi=.45,int min_final=3,double none_value=0){
 int S=mt.nrow(),J=mt.ncol(),F=future_t.nrow();
 if(future_t.ncol()!=3||future_e.nrow()!=F||future_e.ncol()!=3||candidate.size()!=F)stop("Invalid future cohort dimensions");
 NumericVector value(F),ess(F);NumericMatrix evidence_t(F,J),evidence_e(F,J);IntegerVector selected(F);
 for(int f=0;f<F;++f){int c=candidate[f]-1;NumericVector lw(S);double maximum=R_NegInf;
  for(int s=0;s<S;++s){double om=1-rho[s]*rho[s],q=0;
   for(int k=0;k<3;++k){double a=(future_t(f,k)-mt(s,c))/st[s],b=(future_e(f,k)-me(s,c))/se[s];q+=a*a-2*rho[s]*a*b+b*b;}
   lw[s]=-3*(std::log(st[s])+std::log(se[s])+.5*std::log(om))-.5*q/om;
   maximum=std::max(maximum,lw[s]);}
  double sw=0,sw2=0;NumericVector u(J),t(J),e(J);
  for(int s=0;s<S;++s){double ww=std::exp(lw[s]-maximum);sw+=ww;sw2+=ww*ww;
   for(int j=0;j<J;++j){u[j]+=ww*utility(s,j);t[j]+=ww*pt(s,j);e[j]+=ww*pe(s,j);}}
  ess[f]=sw*sw/sw2;value[f]=none_value;selected[f]=NA_INTEGER;
  bool lowest_safe=t[0]/sw<=.85;
  for(int j=0;j<J;++j){evidence_t(f,j)=t[j]/sw;evidence_e(f,j)=e[j]/sw;
   if(lowest_safe&&n_dose[j]+(j==c?3:0)>=min_final&&t[j]/sw<xi&&e[j]/sw<xi&&u[j]/sw>value[f]){
    value[f]=u[j]/sw;selected[f]=j+1;}}
 }
 return List::create(_["value"]=value,_["ess"]=ess,_["tox_evidence"]=evidence_t,_["inactive_evidence"]=evidence_e,_["selected"]=selected);
}
