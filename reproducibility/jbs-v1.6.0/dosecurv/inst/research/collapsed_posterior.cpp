
#include <RcppEigen.h>
#include <cmath>
using namespace Rcpp;
using Eigen::MatrixXd;
using Eigen::VectorXd;
double a3_sp(double x) {return std::max(x,0.0)+std::log1p(std::exp(-std::abs(x)));}




List a3_collapsed_eval(NumericMatrix hyper, NumericVector Y_T, NumericVector Y_E,
 IntegerVector doses, int J, int prior_mode, bool baseline_risk,
 NumericVector log_width, double log_span_location, NumericMatrix precision,
 double baseline_location, double baseline_sd, NumericMatrix efficacy_precision,
 double efficacy_logdet, bool risks=false, bool draw=false, bool point=false, int active=-1) {
 int S=hyper.nrow(), P=J+1;
 if(active<0)active=J;
 if(hyper.ncol()!=J+2 || Y_T.size()!=Y_E.size() || Y_T.size()!=doses.size()) stop("Invalid collapsed dimensions");
 MatrixXd pe=as<MatrixXd>(efficacy_precision),pb=as<MatrixXd>(precision);
 NumericVector lp(S);NumericMatrix pt(S,risks?J:0),pa(S,risks?J:0),pg(S,risks?J:0),qo(S,risks?J:0),ri(S,risks?J:0);
 NumericMatrix theta(S,(draw||point)?2*J+3:0);

 VectorXd np=VectorXd::Zero(J),nt=VectorXd::Zero(J),tp=VectorXd::Zero(J),tt=VectorXd::Zero(J),
 ep=VectorXd::Zero(J),t2p=VectorXd::Zero(J),t2t=VectorXd::Zero(J),e2p=VectorXd::Zero(J),tep=VectorXd::Zero(J);
 for(int i=0;i<Y_T.size();++i) {
  int j=doses[i]-1;if(j<0||j>=J||!R_finite(Y_T[i]))stop("Invalid collapsed observation");
  nt[j]++;tt[j]+=Y_T[i];t2t[j]+=Y_T[i]*Y_T[i];
  if(!NumericVector::is_na(Y_E[i])) {
   if(!R_finite(Y_E[i]))stop("Invalid efficacy");
   np[j]++;tp[j]+=Y_T[i];ep[j]+=Y_E[i];t2p[j]+=Y_T[i]*Y_T[i];
   e2p[j]+=Y_E[i]*Y_E[i];tep[j]+=Y_T[i]*Y_E[i];
  }
 }
 double pairs=np.sum(),pending=nt.sum()-pairs;
 for(int s=0;s<S;++s) {
  double lt=hyper(s,J-1),le=hyper(s,J),ar=hyper(s,J+1),st=std::exp(lt),se=std::exp(le),rho=std::tanh(ar),om=1-rho*rho;
  if(!R_finite(st)||!R_finite(se)||st<1e-12||se<1e-12||om<=1e-12) {lp[s]=R_NegInf;continue;}
  VectorXd off=VectorXd::Zero(J),z(J-1);double prior=0;
  for(int j=0;j<J-1;++j) {
   double b=hyper(s,j),delta=a3_sp(b),ld=b < -30 ? b : std::log(delta);
   off[j+1]=off[j]+delta;
   if(prior_mode==0&&j<active-1)prior-=0.25*(b+1)*(b+1);
   else {
    z[j]=j<active-1 ? ld-log_width[j]-log_span_location-(prior_mode==2?lt:0) : 0;
    if(prior_mode!=0&&j<active-1)prior+=-a3_sp(-b)-ld;
   }
  }
  if(prior_mode!=0)prior-=0.5*z.dot(pb*z);
  prior+=lt-.5*st*st+le-.5*se*se+std::log(om);
  double mean0=baseline_risk?st*baseline_location:0;
  double variance0=baseline_risk?st*st*baseline_sd*baseline_sd:4;
  MatrixXd B=MatrixXd::Zero(P,P);B(0,0)=1/variance0;B.block(1,1,J,J)=pe;
  VectorXd u=VectorXd::Zero(P);double quadratic=0;
  double wt=1/(st*st*om),we=1/(se*se*om),wc=-rho/(st*se*om);
  for(int j=0;j<J;++j) {
   double c=off[j]+mean0;
   double rt=tp[j]-np[j]*c,rt2=t2p[j]-2*c*tp[j]+np[j]*c*c;
   quadratic+=wt*rt2+we*e2p[j]+2*wc*(tep[j]-c*ep[j]);
   B(0,0)+=np[j]*wt;B(j+1,j+1)+=np[j]*we;
   B(0,j+1)+=np[j]*wc;B(j+1,0)+=np[j]*wc;
   u[0]+=wt*rt+wc*ep[j];u[j+1]+=we*ep[j]+wc*rt;
   double nn=nt[j]-np[j],ts=tt[j]-tp[j],t2=t2t[j]-t2p[j];
   quadratic+=(t2-2*c*ts+nn*c*c)/(st*st);
   B(0,0)+=nn/(st*st);u[0]+=(ts-nn*c)/(st*st);
  }
  Eigen::LLT<MatrixXd> llt(B);
  if(llt.info()!=Eigen::Success){lp[s]=R_NegInf;continue;}
  VectorXd v=llt.solve(u);double logB=2*llt.matrixL().toDenseMatrix().diagonal().array().log().sum();
  double logD=pairs*(2*lt+2*le+std::log(om))+pending*2*lt;
  lp[s]=prior-.5*((2*pairs+pending)*std::log(2*M_PI)+logD+std::log(variance0)+efficacy_logdet+logB+quadratic-u.dot(v));
  if(!R_finite(lp[s])){lp[s]=R_NegInf;continue;}
  VectorXd mean=v;mean[0]+=mean0;
  if(risks) {
   MatrixXd V=llt.solve(MatrixXd::Identity(P,P));double sd0=std::sqrt(V(0,0));
   for(int j=0;j<J;++j) {
    double mu=mean[0]+off[j],sde=std::sqrt(V(j+1,j+1));
    pt(s,j)=R::pnorm((mu-st*R::qnorm(.2,0,1,true,false))/sd0,0,1,true,false);
    pg(s,j)=R::pnorm((mu-st*R::qnorm(.35,0,1,true,false))/sd0,0,1,true,false);
    pa(s,j)=R::pnorm((-1-se*R::qnorm(.3,0,1,true,false)-mean[j+1])/sde,0,1,true,false);
    qo(s,j)=R::pnorm(mu/std::sqrt(st*st+V(0,0)),0,1,true,false);
    ri(s,j)=R::pnorm((-1-mean[j+1])/std::sqrt(se*se+V(j+1,j+1)),0,1,true,false);
   }
  }
  if(draw||point) {
   VectorXd m=mean;
   if(draw&&!point){VectorXd zz(P);for(int k=0;k<P;++k)zz[k]=R::rnorm(0,1);m+=llt.matrixU().solve(zz);}
   double ae=m.tail(J).mean();
   theta(s,0)=m[0];for(int j=0;j<J-1;++j)theta(s,j+1)=hyper(s,j);
   theta(s,J)=ae;for(int j=0;j<J-1;++j)theta(s,J+1+j)=m[j+1]-ae;
   theta(s,2*J)=lt;theta(s,2*J+1)=le;theta(s,2*J+2)=ar;
  }
 }
 return List::create(_["log_target"]=lp,_["p_excess"]=pt,_["p_inactive"]=pa,
  _["p_gross"]=pg,_["p_over"]=qo,_["p_under"]=ri,_["samples"]=theta);
}
