// Throwaway: charged pions in Keane & Zhang's linear solenoid field, optional hydrogen fill with Bethe energy loss.
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>
#include <chrono>
#include <omp.h>
const double mpi=139.57, c=2.99792458e8;
struct R{double eta,dep,back,side,steps;};
R run(int N,double B0,double L,double Rc,double za,double rho,int spec,int th){ omp_set_num_threads(th); double pz=0,p0=0,ke0=0,dep=0,back=0,side=0,st=0;
 #pragma omp parallel for reduction(+:pz,p0,ke0,dep,back,side,st) schedule(dynamic,256)
 for(int n=0;n<N;n++){ std::mt19937_64 g(12345+n); std::uniform_real_distribution<double> U(0,1); std::normal_distribution<double> G(0,1);
  double p; if(spec==0){ double b=.81; p=mpi*b/std::sqrt(1-b*b);} else { double T=115; for(;;){ double x=G(g),y=G(g),z=G(g); (void)x;(void)y;(void)z; double e=-T*std::log(U(g)*U(g)*U(g)); if(e<20||e>930) continue; double E=std::sqrt(e*e+mpi*mpi); if(U(g)<std::exp(-(E-e)/T)){p=e;break;} } }
  double mu=2*U(g)-1,ph=6.283185307*U(g),s=std::sqrt(1-mu*mu); double u[3]={p*s*std::cos(ph),p*s*std::sin(ph),p*mu}, x[3]={0,0,za*L}; double E=std::sqrt(p*p+mpi*mpi); p0+=p; ke0+=E-mpi;
  for(int k=0;k<200000;k++){ st++; E=std::sqrt(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]+mpi*mpi); double Bz=B0*(1-x[2]/L),br=B0/(2*L); double B[3]={br*x[0],br*x[1],Bz}; double Bm=std::sqrt(B[0]*B[0]+B[1]*B[1]+Bz*Bz)+1e-3;
   double w=Bm*c*c*1e-6/E; double dt=std::fmin(.1/w,.01*L/c); double f=.5*dt*c*c*1e-6/E; double t[3]={B[0]*f,B[1]*f,B[2]*f},t2=t[0]*t[0]+t[1]*t[1]+t[2]*t[2];
   double v[3]={u[0]+u[1]*t[2]-u[2]*t[1],u[1]+u[2]*t[0]-u[0]*t[2],u[2]+u[0]*t[1]-u[1]*t[0]}; double q=2/(1+t2); double n3[3]={u[0]+q*(v[1]*t[2]-v[2]*t[1]),u[1]+q*(v[2]*t[0]-v[0]*t[2]),u[2]+q*(v[0]*t[1]-v[1]*t[0])};
   for(int i=0;i<3;i++){u[i]=n3[i]; x[i]+=u[i]/E*c*dt;}
   if(rho>0){ double pp=std::sqrt(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]),be=pp/E,bg=pp/mpi; double dE=.307*.992/(be*be)*(std::log(1.022e6*bg*bg/19.2)-be*be)*(rho*1e-3)*(be*c*dt*100); double K=E-mpi; if(dE>=K-1){dep+=K; u[0]=u[1]=u[2]=0; break;} dep+=dE; double En=E-dE,pn=std::sqrt(En*En-mpi*mpi)/pp; for(int i=0;i<3;i++)u[i]*=pn; }
   if(x[2]>L||x[2]<0){ pz+=u[2]; if(x[2]<0) back++; break;} if(x[0]*x[0]+x[1]*x[1]>Rc*Rc){ side++; break; } } }
 return {pz/p0,dep/ke0,back/N,side/N,st}; }
int main(){ int N=20000; auto T=[](){return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();};
 double t=T(); R r=run(N,12,3.8,1.5,.75,0,0,1); double s=T()-t; printf("mono 0.81c, 12 T, no decay: eta_n %.4f back %.3f side %.3f | %.3g pushes in %.2f s, 1 thread = %.2e/s\n",r.eta,r.back,r.side,r.steps,s,r.steps/s);
 r=run(N,12,3.8,1.5,.75,0,1,6); printf("spectrum (T 115 MeV, assumed): eta_n %.4f back %.3f side %.3f\n",r.eta,r.back,r.side);
 for(double sc:{1.,10.}) { printf("scale L %.0f m R %.0f m, 12 T\n",3.8*sc,1.5*sc); t=T(); for(double rho:{0.,.03,.1,.3,1.,3.,10.,30.,100.}){ r=run(N,12,3.8*sc,1.5*sc,.75,rho,1,6); printf("  rho %7.2f kg/m3: energy into hydrogen %.4f  pion momentum kept %.4f\n",rho,r.dep,r.eta);} printf("  sweep wall %.1f s\n",T()-t);} 
 double pB=12*12/(2*1.25663706e-6); for(double eV:{1.,3.,10.,100.}) printf("beta=1 at 12 T: T %.0f eV -> rho %.4f kg/m3 (p_B %.2e Pa)\n",eV,pB*1.6735e-27/(2*eV*1.602e-19),pB); }
