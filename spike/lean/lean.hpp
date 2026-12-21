// Throwaway prototype: axisymmetric Euler, equilibrium gas from a table, MUSCL + HLLC, steady by local time step.
#pragma once
#include <cmath>
#ifndef HD
#define HD inline
#endif
template<class R> struct Tab{ int nl,ne; R l0,dl,e0,de; const R* d; // d: [ (il*ne+ie)*3 ] = p/rho, a, T
  HD void get(R rho,R e,R&p,R&a)const{ R x=(std::log(rho)-l0)/dl,y=(e-e0)/de; int i=(int)x,j=(int)y;
    i=i<0?0:(i>nl-2?nl-2:i); j=j<0?0:(j>ne-2?ne-2:j); R fx=x-i,fy=y-j; const R*q=d+3*(i*ne+j),*r=q+3*ne;
    R w00=(1-fx)*(1-fy),w01=(1-fx)*fy,w10=fx*(1-fy),w11=fx*fy;
    p=rho*(w00*q[0]+w01*q[3]+w10*r[0]+w11*r[3]); a=w00*q[1]+w01*q[4]+w10*r[1]+w11*r[4]; } };
template<class R> struct Grid{ int nz,nr; const R*z,*rw; R h0,g0; Tab<R> t; }; // z[nz+1], wall radius rw[nz+1], g0 = inlet mass flux
template<class R> struct S4{ R q[4]; };
template<class R> HD R lim(R a,R b){ // van Albada
  R s=a*b; if(s<=0) return 0; return s*(a+b)/(a*a+b*b); }
template<class R> HD S4<R> hllc(const Tab<R>&t,const S4<R>&L,const S4<R>&Rr,R nx,R ny){ // states rho,uz,ur,e ; unit normal
  R pl,al,pr,ar; t.get(L.q[0],L.q[3],pl,al); t.get(Rr.q[0],Rr.q[3],pr,ar);
  R ul=L.q[1]*nx+L.q[2]*ny,ur=Rr.q[1]*nx+Rr.q[2]*ny; R um=(R)0.5*(ul+ur),am=(R)0.5*(al+ar);
  R sl=std::fmin(ul-al,um-am),sr=std::fmax(ur+ar,um+am); R rl=L.q[0],rr=Rr.q[0];
  R El=rl*(L.q[3]+(R)0.5*(L.q[1]*L.q[1]+L.q[2]*L.q[2])),Er=rr*(Rr.q[3]+(R)0.5*(Rr.q[1]*Rr.q[1]+Rr.q[2]*Rr.q[2]));
  R sm=(pr-pl+rl*ul*(sl-ul)-rr*ur*(sr-ur))/(rl*(sl-ul)-rr*(sr-ur)); S4<R> f;
  auto side=[&](const S4<R>&W,R r,R u,R p,R E,R s){ R m=r*u; S4<R> g{{m,m*W.q[1]+p*nx,m*W.q[2]+p*ny,(E+p)*u}};
    if((s<0&&&W==&L&&sl<0)||(s>0&&&W==&Rr&&sr>0)){ R c=r*(s-u)/(s-sm); R d=sm-u;
      S4<R> us{{c,c*(W.q[1]+d*nx),c*(W.q[2]+d*ny),c*(E/r+d*(sm+p/(r*(s-u))))}};
      g.q[0]+=s*(us.q[0]-r); g.q[1]+=s*(us.q[1]-r*W.q[1]); g.q[2]+=s*(us.q[2]-r*W.q[2]); g.q[3]+=s*(us.q[3]-E);} return g; };
  f= sm>=0? side(L,rl,ul,pl,El,sl): side(Rr,rr,ur,pr,Er,sr); return f; }
template<class R> struct Lean{ Grid<R> g;
  HD int id(int i,int j)const{return i*g.nr+j;}
  // W: primitive SoA rho,uz,ur,e each nz*nr
  HD S4<R> W(const R*w,int i,int j)const{ int n=g.nz*g.nr,k=id(i,j); return {{w[k],w[n+k],w[2*n+k],w[3*n+k]}}; }
  HD S4<R> slopeZ(const R*w,int i,int j)const{ S4<R> c=W(w,i,j),s{{0,0,0,0}}; if(i==0||i==g.nz-1) return s; S4<R> a=W(w,i-1,j),b=W(w,i+1,j);
    for(int k=0;k<4;k++) s.q[k]=lim(c.q[k]-a.q[k],b.q[k]-c.q[k]); return s; }
  HD S4<R> slopeR(const R*w,int i,int j)const{ S4<R> c=W(w,i,j),s{{0,0,0,0}},a,b;
    if(j==0){ a=c; a.q[2]=-c.q[2]; } else a=W(w,i,j-1); if(j==g.nr-1){ for(int k=0;k<4;k++) s.q[k]=c.q[k]-a.q[k]; return s;} b=W(w,i,j+1);
    for(int k=0;k<4;k++) s.q[k]=lim(c.q[k]-a.q[k],b.q[k]-c.q[k]); return s; }
  HD S4<R> face(const S4<R>&c,const S4<R>&s,R h)const{ S4<R> f; for(int k=0;k<4;k++) f.q[k]=c.q[k]+h*s.q[k]; if(f.q[0]<=(R)0.2*c.q[0]) return c; return f; }
  HD S4<R> fluxZ(const R*w,int i,int j,R&A)const{ R r0=g.rw[i]*j/g.nr,r1=g.rw[i]*(j+1)/g.nr; A=(R)0.5*(r1*r1-r0*r0);
    if(i==0){ S4<R> c=W(w,0,j); R p,a; g.t.get(c.q[0],c.q[3],p,a); // fixed mass flux and total enthalpy, static p from inside
      R r=c.q[0]; for(int k=0;k<8;k++){ R u=g.g0/r,h=g.h0-(R)0.5*u*u,e=h-p/r,pp,aa; g.t.get(r,e,pp,aa); r*=p/pp; } (void)a;
      return {{g.g0,g.g0*g.g0/r+p,0,g.g0*g.h0}}; }
    if(i==g.nz){ S4<R> c=W(w,i-1,j); return hllc(g.t,c,c,(R)1,(R)0); }
    return hllc(g.t,face(W(w,i-1,j),slopeZ(w,i-1,j),(R)0.5),face(W(w,i,j),slopeZ(w,i,j),(R)-0.5),(R)1,(R)0); }
  HD S4<R> fluxR(const R*w,int i,int j,R&A,R&nx,R&ny)const{ R dz=g.z[i+1]-g.z[i],dr=(g.rw[i+1]-g.rw[i])*j/g.nr,L=std::sqrt(dz*dz+dr*dr);
    nx=-dr/L; ny=dz/L; A=L*(R)0.5*(g.rw[i]+g.rw[i+1])*j/g.nr; if(j==0) return {{0,0,0,0}};
    if(j==g.nr){ S4<R> c=face(W(w,i,j-1),slopeR(w,i,j-1),(R)0.5),m=c; R un=c.q[1]*nx+c.q[2]*ny; m.q[1]-=2*un*nx; m.q[2]-=2*un*ny; return hllc(g.t,c,m,nx,ny); }
    return hllc(g.t,face(W(w,i,j-1),slopeR(w,i,j-1),(R)0.5),face(W(w,i,j),slopeR(w,i,j),(R)-0.5),nx,ny); }
  // one cell: residual, then U = a*U0 + (1-a)*(U + dt R) ; returns new primitives
  HD void cell(const R*w,const R*w0,R*out,int i,int j,R cfl,R a,R fixedDt)const{ int n=g.nz*g.nr,k=id(i,j); R A,nx,ny; S4<R> r{{0,0,0,0}};
    S4<R> f=fluxZ(w,i,j,A); for(int q=0;q<4;q++) r.q[q]+=A*f.q[q]; f=fluxZ(w,i+1,j,A); for(int q=0;q<4;q++) r.q[q]-=A*f.q[q];
    f=fluxR(w,i,j,A,nx,ny); for(int q=0;q<4;q++) r.q[q]+=A*f.q[q]; f=fluxR(w,i,j+1,A,nx,ny); for(int q=0;q<4;q++) r.q[q]-=A*f.q[q];
    R b0=g.rw[i]*j/g.nr,b1=g.rw[i+1]*j/g.nr,t0=g.rw[i]*(j+1)/g.nr,t1=g.rw[i+1]*(j+1)/g.nr,dz=g.z[i+1]-g.z[i];
    R V=dz*((t0*t0+t0*t1+t1*t1)-(b0*b0+b0*b1+b1*b1))/6, Ap=dz*(R)0.5*((t0+t1)-(b0+b1)); S4<R> c=W(w,i,j); R p,s; g.t.get(c.q[0],c.q[3],p,s); r.q[2]+=p*Ap;
    R dr=(R)0.5*((t0+t1)-(b0+b1)); R sl=(t1-t0)/dz; R dt=fixedDt>0?fixedDt: cfl/((std::fabs(c.q[1])+s)/dz+(std::fabs(c.q[2]-c.q[1]*sl)+s*std::sqrt(1+sl*sl))/dr);
    auto con=[&](const S4<R>&q,R*U){U[0]=q.q[0];U[1]=q.q[0]*q.q[1];U[2]=q.q[0]*q.q[2];U[3]=q.q[0]*(q.q[3]+(R)0.5*(q.q[1]*q.q[1]+q.q[2]*q.q[2]));};
    R U[4],U0[4]; con(c,U); con(W(w0,i,j),U0); for(int q=0;q<4;q++) U[q]=a*U0[q]+(1-a)*(U[q]+dt/V*r.q[q]);
    out[k]=U[0]; out[n+k]=U[1]/U[0]; out[2*n+k]=U[2]/U[0]; out[3*n+k]=U[3]/U[0]-(R)0.5*(U[1]*U[1]+U[2]*U[2])/(U[0]*U[0]); }
};
