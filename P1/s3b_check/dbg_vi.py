import numpy as np
from common import *
Tc=68.1
for w,D in [(0.5,0.25),(204.3,0.25),(68.1,0.1),(34.05,0.25)]:
    P=w/D
    u=(np.arange(2_000_000)+0.5)/2_000_000*P
    f0=f_win(u,w,P,Tc); f1=f_win(u+Tc,w,P,Tc)
    Eff=np.mean(f0*f1); cov=Eff-D*D
    print(f"w={w} D={D} P={P:.1f}: quad Cov(f(U),f(U+Tc))={cov:.6e}  formula C_f(Tc)={C_f(Tc,w,P,Tc):.6e}  C_f(0)={C_f(0,w,P,Tc):.6e} var f={f0.var():.6e}")
    dV=0.02
    exact = dV*((1-D) - cov/D)
    form  = dV*((1-D) - C_f(Tc,w,P,Tc)/D)
    print(f"   delta_VI exact(quad)={exact:+.5f}  formula={form:+.5f}")
