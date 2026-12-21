#pragma once
#include "lean.hpp"
#include <vector>
#include <cstdio>
#include <chrono>
#include <cstdlib>
struct Case{ std::vector<double> z,rw,tab; int nl,ne; double l0,l1,e0,e1,h0; };
inline double wall(double z){ const double pi=3.14159265358979323846,rt=.01,rc=.025,ar=.02,bl=.02,al=pi/6,th=pi/12,re=rt*std::sqrt(10.);
  double z1=-ar*sin(al),r1=rt+ar*(1-cos(al)),rb=rc-bl*(1-cos(al)),zb=z1-(rb-r1)/tan(al),zc=zb-bl*sin(al),z2=ar*sin(th),r2=rt+ar*(1-cos(th)); (void)re;
  if(z<=zc) return rc; if(z<=zb) return rc-bl+std::sqrt(bl*bl-(z-zc)*(z-zc)); if(z<=z1) return rb-(z-zb)*tan(al); if(z<=z2) return rt+ar-std::sqrt(ar*ar-z*z); return r2+(z-z2)*tan(th); }
inline double zexit(){ const double pi=3.14159265358979323846,rt=.01,ar=.02,th=pi/12; return ar*sin(th)+(rt*std::sqrt(10.)-(rt+ar*(1-cos(th))))/tan(th); }
inline Case load(int nz,const char*fn){ Case c; FILE*f=fopen(fn,"rb"); int n[2]; double m[5]; if(!f||fread(n,4,2,f)!=2||fread(m,8,5,f)!=5) exit(1); std::vector<double> t(3*n[0]*n[1]); if(fread(t.data(),8,t.size(),f)!=t.size()) exit(1); fclose(f);
  // cubic (Catmull-Rom) refinement by 6 in each direction so bilinear lookup error is small
  int F=6; c.nl=(n[0]-1)*F+1; c.ne=(n[1]-1)*F+1; c.l0=m[0];c.l1=m[1];c.e0=m[2];c.e1=m[3];c.h0=m[4];
  auto at=[&](int i,int j,int k){ auto g=[&](int ii,int jj){return t[3*(ii*n[1]+jj)+k];}; auto ex=[&](int ii,int jj){ int a=ii<0?0:(ii>n[0]-1?n[0]-1:ii); if(ii<0) return 2*g(0,jj)-g(1,jj); if(ii>n[0]-1) return 2*g(n[0]-1,jj)-g(n[0]-2,jj); return g(a,jj);}; if(j<0) return 2*ex(i,0)-ex(i,1); if(j>n[1]-1) return 2*ex(i,n[1]-1)-ex(i,n[1]-2); return ex(i,j);};
  auto cr=[](double a,double b,double cc,double d,double x){return b+.5*x*(cc-a+x*(2*a-5*b+4*cc-d+x*(3*(b-cc)+d-a)));};
  c.tab.resize(3ul*c.nl*c.ne); for(int i=0;i<c.nl;i++)for(int j=0;j<c.ne;j++){ int a=std::min(i/F,n[0]-2),b=std::min(j/F,n[1]-2); double x=double(i)/F-a,y=double(j)/F-b; for(int k=0;k<3;k++){ double v[4]; for(int q=0;q<4;q++) v[q]=cr(at(a-1+q,b-1,k),at(a-1+q,b,k),at(a-1+q,b+1,k),at(a-1+q,b+2,k),y); c.tab[3ul*(size_t(i)*c.ne+j)+k]=cr(v[0],v[1],v[2],v[3],x);} }
  double ze=zexit(); for(int i=0;i<=nz;i++){ double z=-ze+2*ze*i/nz; c.z.push_back(z); c.rw.push_back(wall(z)); } return c; }
template<class R> void init(const Case&c,int nz,int nr,std::vector<R>&w,const Tab<R>&t){ int n=nz*nr; w.resize(4*n); // crude quasi-1-D start, gamma 1.15
  double p0=3e6,g=1.15,rho0=1.33; for(int i=0;i<nz;i++){ double zc=.5*(c.z[i]+c.z[i+1]),r=.5*(c.rw[i]+c.rw[i+1]),ar=r*r/1e-4; double lo=zc<0?1e-3:1,hi=zc<0?1:8; for(int k=0;k<60;k++){ double M=.5*(lo+hi),A=std::pow(2/(g+1)*(1+(g-1)/2*M*M),(g+1)/(2*(g-1)))/M; if((A>ar)==(zc<0)) lo=M; else hi=M; }
    double M=.5*(lo+hi),T=1/(1+(g-1)/2*M*M),rho=rho0*std::pow(T,1/(g-1)),p=p0*std::pow(T,g/(g-1)),u=M*std::sqrt(g*p/rho); for(int j=0;j<nr;j++){ int k=i*nr+j; double sl=(c.rw[i+1]-c.rw[i])/(c.z[i+1]-c.z[i])*(j+.5)/nr; w[k]=rho; w[n+k]=u; w[2*n+k]=u*sl; w[3*n+k]=c.h0-.5*u*u*(1+sl*sl)-p/rho; } } }
template<class R> struct Out{ double mdot,F,pinj; };
template<class R> Out<R> measure(const Lean<R>&L,const R*w){ const double pi=3.14159265358979323846; Out<R> o{0,0,0}; R A; double As=0; for(int j=0;j<L.g.nr;j++){ S4<R> f=L.fluxZ(w,L.g.nz,j,A); o.mdot+=2*pi*A*f.q[0]; o.F+=2*pi*A*f.q[1]; S4<R> b=L.fluxZ(w,0,j,A); o.pinj+=A*b.q[1]; As+=A; } o.pinj/=As; return o; }
