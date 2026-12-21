"""NASA CEA ideal-rocket reference for tests/ideal_rocket.rs. The points are made up; none is a real engine's.
Usage: checker/.venv-cea/bin/python tools/cea_ideal_reference.py | grep -v USER_HOME_DIR > data/reference/cea_ideal.csv"""
from rocketcea.cea_obj import CEA_Obj
FT=0.3048; PSI=6894.757293168
print("ox,fuel,of,pc_pa,eps,tc_k,cstar,isp_vac_eq,isp_vac_frozen_throat,gamma_s_chamber,mw_chamber")
for ox,fu,ofs in (("LOX","LH2",(3.5,5,6.5,8)),("LOX","CH4",(2.4,3.2,3.9)),("LOX","RP1",(1.9,2.5,3.1)),("N2O4","MMH",(1.4,2.0,2.4)),("N2O4","A50",(1.3,1.9)),("N2O4","UDMH",(1.8,2.6))):
    c=CEA_Obj(oxName=ox,fuelName=fu)
    for of in ofs:
        for pc in (120.,900.,2800.):
            for eps in (4.,30.,120.):
                isp,cs,tc,mw,g=c.get_IvacCstrTc_ChmMwGam(Pc=pc,MR=of,eps=eps)
                fz=c.estimate_Ambient_Isp if False else c.get_Isp(Pc=pc,MR=of,eps=eps,frozen=1,frozenAtThroat=1)
                print(f"{ox},{fu},{of},{pc*PSI:.6e},{eps},{tc/1.8:.3f},{cs*FT:.4f},{isp:.4f},{fz:.4f},{g:.5f},{mw:.5f}")
