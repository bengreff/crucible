# equilibrium p/rho, a, T on (log rho, e) for H2/O2 at O/F 5 (h2o2.yaml, as C1)
import cantera as ct, numpy as np, sys, time
from multiprocessing import Pool
OF=5.0; N=121
lr=np.linspace(np.log(3e-3),np.log(8.0),N); es=np.linspace(-12.5e6,1.0e6,N)
Y={'H2':1/(1+OF),'O2':OF/(1+OF)}
def row(k):
    g=ct.Solution('h2o2.yaml'); out=np.zeros((N,3))
    g.TPY=3000,1e6,Y; g.equilibrate('TP')
    for j in range(N-1,-1,-1):
        try:
            g.UV=es[j],1/np.exp(lr[k]) ; g.equilibrate('UV',rtol=1e-10)
        except Exception:
            g.TPY=1500,1e5,Y; g.UV=es[j],1/np.exp(lr[k]); g.equilibrate('UV')
        T,rho,p,s=g.T,g.density,g.P,g.s
        # equilibrium sound speed by a small isentropic compression
        X=g.X.copy(); g.SP=s,p*1.002; g.equilibrate('SP'); r2=g.density
        g.TPX=T,p,X; g.SP=s,p*0.998; g.equilibrate('SP'); r1=g.density
        out[j]=p/rho,np.sqrt(0.004*p/(r2-r1)),T
        g.TPX=T,p,X
    return out
if __name__=='__main__':
    t=time.time()
    g=ct.Solution('h2o2.yaml'); g.TPY=300,1e5,Y; h0=g.h
    with Pool(6) as P: tab=np.array(P.map(row,range(N)))
    from numpy import savetxt
    with open('eq.bin','wb') as f:
        np.array([N,N],dtype=np.int32).tofile(f)
        np.array([lr[0],lr[-1],es[0],es[-1],h0]).tofile(f); tab.astype(np.float64).tofile(f)
    # ideal rocket at p0 (vacuum, eps 10) for reference
    for p0 in (3.1067e6,3.1e6):
        g.HP=h0,p0; g.TPY=300,p0,Y; g.equilibrate('HP'); s0=g.s
        best=0;pt=0
        def st(p):
            g.SP=s0,p; g.equilibrate('SP',rtol=1e-10); u=np.sqrt(2*(h0-g.h)); return u,g.density,g.density*u
        lo,hi=0.5*p0,0.65*p0
        for _ in range(60):
            a,b=lo+(hi-lo)/3,hi-(hi-lo)/3
            if st(a)[2]<st(b)[2]: lo=a
            else: hi=b
        G=st(0.5*(lo+hi))[2]; lo,hi=1e-4*p0,0.1*p0
        for _ in range(60):
            m=(lo*hi)**.5
            if G/st(m)[2]<10: hi=m
            else: lo=m
        u,r,_=st(m); lam=(1+np.cos(np.pi/12))/2
        print('p0',p0,'cstar1D',p0/G,'cstar/Cd',p0/G/0.99645,'Isp_vac 1D',(u+m/(r*u))/9.80665,'with lambda',(lam*u+m/(r*u))/9.80665)
    print('h0',h0,'table s',time.time()-t, tab[:,:,2].min(),tab[:,:,2].max(), np.isnan(tab).sum())
