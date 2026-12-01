// Deterministic Feynman--Kac recursion for the two independent Gaussian factors.
// Real payoff uses inflation at t+1, matching the analytical small model.
#include <Rcpp.h>
#include <vector>
#include <algorithm>
using namespace Rcpp;
struct Stencil {int k[4]; double w[4];};
Stencil cubic(double z,double low,double step,int n){
 double u=(z-low)/step; int b=std::max(1,std::min(n-3,(int)floor(u)));double t=u-b;
 Stencil s;for(int a=0;a<4;a++)s.k[a]=b+a-1;
 s.w[0]=-t*(t-1)*(t-2)/6;s.w[1]=(t+1)*(t-1)*(t-2)/2;
 s.w[2]=-(t+1)*t*(t-2)/2;s.w[3]=(t+1)*t*(t-1)/6;return s;
}
// [[Rcpp::export]]
List benchmark_grid(NumericVector rho,NumericVector sig,NumericVector mu,
 NumericVector nodes,NumericVector weights,int n=201,double span=8){
 int q=nodes.size(),size=n*n; double lo[2],dx[2];
 NumericVector gx(n),gy(n);
 for(int a=0;a<2;a++){double sd=sig[a]/sqrt(1-rho[a]*rho[a]);lo[a]=-span*sd;dx[a]=2*span*sd/(n-1);}
 for(int i=0;i<n;i++){gx[i]=lo[0]+dx[0]*i;gy[i]=lo[1]+dx[1]*i;}
 std::vector<Stencil> sx(n*q),sy(n*q),syr(n*q);
 for(int i=0;i<n;i++)for(int k=0;k<q;k++){
 sx[i*q+k]=cubic(rho[0]*gx[i]+sig[0]*nodes[k],lo[0],dx[0],n);
 sy[i*q+k]=cubic(rho[1]*gy[i]+sig[1]*nodes[k],lo[1],dx[1],n);
 syr[i*q+k]=cubic(rho[1]*gy[i]+sig[1]*nodes[k]+sig[1]*sig[1]/1200,lo[1],dx[1],n);
 }
 std::vector<double> pn(size,1),pr(size,1),tn(size),tr(size),nn(size),nr(size);
 NumericMatrix n12(n,n),r12(n,n),n60(n,n),r60(n,n);
 for(int h=1;h<=60;h++){
 for(int j=0;j<n;j++)for(int i=0;i<n;i++){
 double a=0,b=0;for(int k=0;k<q;k++){Stencil s=sx[i*q+k];for(int v=0;v<4;v++){double w=weights[k]*s.w[v];a+=w*pn[s.k[v]+n*j];b+=w*pr[s.k[v]+n*j];}}
 tn[i+n*j]=a;tr[i+n*j]=b;}
 for(int j=0;j<n;j++)for(int i=0;i<n;i++){
 double a=0,b=0;for(int k=0;k<q;k++){Stencil s=sy[j*q+k],r=syr[j*q+k];for(int v=0;v<4;v++){a+=weights[k]*s.w[v]*tn[i+n*s.k[v]];b+=weights[k]*r.w[v]*tr[i+n*r.k[v]];}}
 double disc=exp(-std::max(mu[0]+mu[1]+gx[i]+gy[j],0.0)/1200);
 nn[i+n*j]=disc*a;nr[i+n*j]=disc*exp((mu[1]+rho[1]*gy[j])/1200+.5*pow(sig[1]/1200,2))*b;
 if(h==12){n12(i,j)=-1200*log(nn[i+n*j])/h;r12(i,j)=-1200*log(nr[i+n*j])/h;}
 if(h==60){n60(i,j)=-1200*log(nn[i+n*j])/h;r60(i,j)=-1200*log(nr[i+n*j])/h;}
 }pn.swap(nn);pr.swap(nr);checkUserInterrupt();}
 return List::create(_["x"]=gx,_["y"]=gy,_["nominal12"]=n12,_["real12"]=r12,_["nominal60"]=n60,_["real60"]=r60);
}
// [[Rcpp::export]]
NumericMatrix small_benchmark_measure(NumericMatrix states,List grid,double inflation_mean){
 NumericVector x=grid["x"],y=grid["y"],mu=grid["means"];int n=x.size();NumericMatrix out(states.nrow(),5);
 const char* names[]={"nominal12","real12","nominal60","real60"};
 for(int t=0;t<states.nrow();t++){
 if(states(t,0)<x[1]||states(t,0)>x[n-2]||states(t,1)<y[1]||states(t,1)>y[n-2])stop("State outside validated pricing grid");
 Stencil a=cubic(states(t,0),x[0],x[1]-x[0],n),b=cubic(states(t,1),y[0],y[1]-y[0],n);
 for(int k=0;k<4;k++){NumericMatrix f=grid[names[k]];double z=0;for(int i=0;i<4;i++)for(int j=0;j<4;j++)z+=a.w[i]*b.w[j]*(f(a.k[i],b.k[j])-std::max(mu[0]+mu[1]+x[a.k[i]]+y[b.k[j]],0.0)/(k<2?12:60));out(t,k)=z+std::max(mu[0]+mu[1]+states(t,0)+states(t,1),0.0)/(k<2?12:60);}
 out(t,4)=inflation_mean+states(t,1);}
 return out;
}
// Independent antithetic path simulation, with paired standard errors.
// [[Rcpp::export]]
List benchmark_paths(NumericMatrix states,NumericVector rho,NumericVector sig,NumericVector mu,int pairs=65536){
 NumericMatrix yields(states.nrow(),4),se(states.nrow(),4);
 for(int t=0;t<states.nrow();t++){
 double sum[4]={0,0,0,0},sumsq[4]={0,0,0,0};
 for(int p=0;p<pairs;p++){
 double xr[2]={states(t,0),states(t,0)},xp[2]={states(t,1),states(t,1)},dn[2]={1,1},dr[2]={1,1};
 for(int h=1;h<=60;h++){
 double er=R::rnorm(0,1),ep=R::rnorm(0,1);
 for(int a=0;a<2;a++){
 double disc=exp(-std::max(mu[0]+mu[1]+xr[a]+xp[a],0.0)/1200);
 xr[a]=rho[0]*xr[a]+(a? -1:1)*sig[0]*er;xp[a]=rho[1]*xp[a]+(a? -1:1)*sig[1]*ep;
 dn[a]*=disc;dr[a]*=disc*exp((mu[1]+xp[a])/1200);}
 if(h==12||h==60){int k=h==12?0:2;double an=(dn[0]+dn[1])/2,ar=(dr[0]+dr[1])/2;
 sum[k]+=an;sumsq[k]+=an*an;sum[k+1]+=ar;sumsq[k+1]+=ar*ar;}
 }}
 for(int k=0;k<4;k++){double m=sum[k]/pairs,h=k<2?12:60;yields(t,k)=-1200*log(m)/h;se(t,k)=1200/h*sqrt(std::max(0.0,(sumsq[k]/pairs-m*m)/(pairs-1)))/m;}}
 return List::create(_["yields"]=yields,_["se"]=se);
}
