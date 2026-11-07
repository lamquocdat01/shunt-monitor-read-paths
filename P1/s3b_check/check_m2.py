import numpy as np
from common import *
Tc=68.1; Tr=2*Tc
rng=np.random.default_rng(24)
print("== T1b(b) Var eps_E = Var eps_N + Var zeta - 2Cov  (Lemma 1 + Lemma 2) vs MC ==")
for w,D,N in [(68.1,0.25,16),(300.0,0.1,440),(34.05,0.25,441),(100.0,0.3,33),(10.0,0.2,7)]:
    P=w/D
    varN=var_eps_N_fourier(w,P,Tc,Tr,N)
    _,vO,_=lemma1_stats(N*Tr,w,P); varz=vO/(N*Tr)**2
    # Cov(eps_N, zeta) = 1/(N Tc N Tr) sum_k int_{kTr}^{kTr+Tc} int_0^{NTr} R_s(x-y) dy dx
    cov=0.0
    for k in range(N):
        a=k*Tr; A=Tc; b=0.0; B=N*Tr
        cov+= F2(a+A-b,w,P)-F2(a-b,w,P)-F2(a+A-b-B,w,P)+F2(a-b-B,w,P)
    cov/= (N*Tc*N*Tr)
    varE=varN+varz-2*cov
    # MC
    phi=rng.uniform(0,P,100000)
    k=np.arange(N)
    epsN=f_win(phi[:,None]+k[None,:]*Tr,w,P,Tc).mean(axis=1)-D
    zeta=(S_cum(phi+N*Tr,w,P)-S_cum(phi,w,P))/(N*Tr)-D
    e=epsN-zeta
    v=e.var(); se=np.sqrt((np.mean((e-e.mean())**4)-v**2)/len(e))
    print(f"  w={w} D={D} N={N}: VarN={varN:.4e} Varz={varz:.4e} Cov={cov:+.4e} -> VarE={varE:.4e}  MC={v:.4e} z={(v-varE)/se if se>0 else 0:+.2f}")
