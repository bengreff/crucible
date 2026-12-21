#define HD __host__ __device__ inline
#include "setup.hpp"
#include <cuda_runtime.h>
template<class R> __global__ void step(Lean<R> L,const R*w,const R*w0,R*o,R a){ int k=blockIdx.x*blockDim.x+threadIdx.x; if(k<L.g.nz*L.g.nr) L.cell(w,w0,o,k/L.g.nr,k%L.g.nr,(R)0.8,a,(R)0); }
template<class T> T* up(const std::vector<T>&v){ T*p; cudaMalloc(&p,v.size()*sizeof(T)); cudaMemcpy(p,v.data(),v.size()*sizeof(T),cudaMemcpyHostToDevice); return p; }
template<class R> void run(int nz,int nr,int maxit,double tol,const char*nm){ Case c=load(nz,"eq.bin"); std::vector<R> tb(c.tab.begin(),c.tab.end()),z(c.z.begin(),c.z.end()),rw(c.rw.begin(),c.rw.end());
  Lean<R> H; H.g={nz,nr,z.data(),rw.data(),(R)c.h0,(R)(0.4/(3.14159265358979323846*.025*.025)),{c.nl,c.ne,(R)c.l0,(R)((c.l1-c.l0)/(c.nl-1)),(R)c.e0,(R)((c.e1-c.e0)/(c.ne-1)),tb.data()}};
  std::vector<R> w; init<R>(c,nz,nr,w,H.g.t); Lean<R> D=H; D.g.z=up(z); D.g.rw=up(rw); D.g.t.d=up(tb); R*a=up(w),*b=up(w),*m=up(w); int n=nz*nr,B=(n+127)/128; double pF=0; int ok=0,it; Out<R> o{0,0,0};
  cudaDeviceSynchronize(); auto t0=std::chrono::steady_clock::now();
  for(it=1;it<=maxit;it++){ step<R><<<B,128>>>(D,a,a,m,(R)0); step<R><<<B,128>>>(D,m,a,b,(R)0.5); std::swap(a,b);
    if(it%500==0){ cudaMemcpy(w.data(),a,w.size()*sizeof(R),cudaMemcpyDeviceToHost); o=measure(H,w.data()); if(!(o.F==o.F)){printf("nan %d\n",it);return;} ok=(std::fabs(o.F/pF-1)<tol&&std::fabs(o.mdot/0.4-1)<tol*3)?ok+1:0; pF=o.F; if(ok>=2) break; } }
  double s=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); if(it>maxit) it=maxit;
  printf("GPU %s %4dx%-4d: its %6d wall %7.2f s updates/s %.2e mdot %.6f F %.3f Isp %.3f pinj %.4f\n",nm,nz,nr,it,s,double(it)*n/s,o.mdot,o.F,o.F/(o.mdot+1e-30)/9.80665,o.pinj/1e6); fflush(stdout); }
int main(int ac,char**v){ int nz=atoi(v[1]),nr=atoi(v[2]),m=atoi(v[3]); double tol=atof(v[4]); if(v[5][0]=='f') run<float>(nz,nr,m,tol,"f32"); else run<double>(nz,nr,m,tol,"f64"); }
