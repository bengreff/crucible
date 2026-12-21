#include "setup.hpp"
#include <omp.h>
template<class R> void run(int nz,int nr,int th,int maxit,double tol,const char*nm){ omp_set_num_threads(th); Case c=load(nz,"eq.bin"); std::vector<R> tb(c.tab.begin(),c.tab.end()),z(c.z.begin(),c.z.end()),rw(c.rw.begin(),c.rw.end());
  Lean<R> L; L.g={nz,nr,z.data(),rw.data(),(R)c.h0,(R)(0.4/(3.14159265358979323846*.025*.025)),{c.nl,c.ne,(R)c.l0,(R)((c.l1-c.l0)/(c.nl-1)),(R)c.e0,(R)((c.e1-c.e0)/(c.ne-1)),tb.data()}};
  std::vector<R> w,a,b; init<R>(c,nz,nr,w,L.g.t); a=w; b=w; auto t0=std::chrono::steady_clock::now(); double pF=0; int it=0,ok=0; Out<R> o;
  for(it=1;it<=maxit;it++){
    #pragma omp parallel for schedule(static)
    for(int i=0;i<nz;i++) for(int j=0;j<nr;j++) L.cell(w.data(),w.data(),a.data(),i,j,(R)0.8,(R)0,(R)0);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<nz;i++) for(int j=0;j<nr;j++) L.cell(a.data(),w.data(),b.data(),i,j,(R)0.8,(R)0.5,(R)0);
    w.swap(b); if(it%250==0){ o=measure(L,w.data()); if(!(o.F==o.F)){printf("nan at %d\n",it);return;} ok=(std::fabs(o.F/pF-1)<tol&&std::fabs(o.mdot/0.4-1)<tol*3)?ok+1:0; pF=o.F; if(ok>=3) break; } }
  double s=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); if(it>maxit) it=maxit;
  double p0=o.pinj; printf("%s %4dx%-3d th %d: its %6d wall %7.2f s  updates/s %.2e  mdot %.6f  F %.3f N  Isp %.3f s  pinj %.4f MPa\n",nm,nz,nr,th,it,s,double(it)*nz*nr/s,o.mdot,o.F,o.F/o.mdot/9.80665,p0/1e6); fflush(stdout); }
int main(int ac,char**av){ int nz=atoi(av[1]),nr=atoi(av[2]),th=atoi(av[3]),m=atoi(av[4]); double tol=atof(av[5]); if(ac>6&&av[6][0]=='f') run<float>(nz,nr,th,m,tol,"f32"); else run<double>(nz,nr,th,m,tol,"f64"); }
