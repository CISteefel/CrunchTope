#!/usr/bin/env python3
"""Independent bubble-point checks and analytic derivative mirror audit.

Uses the previously delivered reference_peng_robinson.py for independent
high-precision Gibbs-energy fugacity coefficients. The reference solves
for ln(P_b) and n-1 log composition ratios, not the correction variables
or analytic Jacobian used by the new Fortran implementation.
"""
import math
import numpy as np
from scipy.optimize import root
from scipy.special import logsumexp
from reference_peng_robinson import args, ktable, reference, mirror

PREF=1e5
TOL=1e-11
PMIN=1e-6
PMAX=1e9

def independent_bubble(L,T,params,kij):
    L=np.asarray(L)
    n=len(L)
    # pivot on most abundant ideal species; unknowns: ln(P/P_ref)
    # and n-1 log(y_j/y_r), using a different nonlinear solver.
    pivot=int(np.argmax(L))
    idx=np.arange(n)!=pivot
    def unpack(x):
        z=np.zeros(n)
        z[idx]=x[1:]
        z-=logsumexp(z)
        return PREF*math.exp(x[0]),z,np.exp(z)
    def equations(x):
        pb,z,y=unpack(x)
        lnphi=reference(pb,T,y,params,kij)[6:]
        return x[0]+z+lnphi-L
    x0=np.r_[logsumexp(L),L[idx]-L[pivot]]
    s=root(equations,x0,tol=1e-10)
    assert np.max(abs(equations(s.x)))<1e-9,(s.message,s.x,equations(s.x))
    pb,z,y=unpack(s.x)
    q=reference(pb,T,y,params,kij)
    return s.x[0],y,q

def bubble_mirror(L,T,params,kij):
    L=np.asarray(L);n=len(L)
    def weights(W):
        z=L-max(L)+W
        lsum=logsumexp(z)
        return max(L)+lsum,np.exp(z-lsum)
    def trial(W):
        B,y=weights(W)
        pb=PREF*math.exp(B)
        if not PMIN<=pb<=PMAX: raise ValueError("bubble P range")
        q=mirror(pb,T,y,params,kij)
        return B,y,pb,q,W+q[6:]
    def jacobian(pb,y):
        J=np.eye(n)
        for j in range(n):
            dy=-y*y[j];dy[j]+=y[j]
            _,d=mirror(pb,T,y,params,kij,(pb*y[j],0.,dy))
            J[:,j]+=d[6:]
        return J
    W=np.zeros(n)
    B,y=weights(W)
    if B+math.log(PREF)<math.log(PMIN):
        assert max(abs(mirror(PMIN,T,y,params,kij)[6:]))<=1e-10
        return B,y,None,None,0,0.
    B,y,pb,q,r=trial(W)
    for it in range(41):
        norm=np.max(abs(r))
        J=jacobian(pb,y)
        if norm<=TOL:
            return B,y,pb,J,it,norm
        if it==40: break
        step=np.linalg.solve(J,-r)
        alpha=1.
        for bt in range(25):
            wt=W+alpha*step
            try:
                Bt,yt,pbt,qt,rt=trial(wt)
                nt=np.max(abs(rt))
                if nt<=TOL or nt<=(1-1e-4*alpha)*norm:
                    W=wt;B,y,pb,q,r=Bt,yt,pbt,qt,rt
                    break
            except (ValueError,ArithmeticError): pass
            alpha*=.5
        else: raise ArithmeticError("bubble backtracking")
    raise ArithmeticError("bubble max iterations")

def values(P,S,T,L,params,kij,direction=None):
    # Output vector B,G,MIN,SPECIES mole fractions, all gas properties,
    # component fugacity + molecular inventories; stoich mapping tested in Fortran.
    B,y,pb,J,it,norm=bubble_mirror(L,T,params,kij)
    gap=math.log(P/PREF)-B
    q=mirror(P,T,y,params,kij)
    f=P*y*np.exp(q[6:])
    c=y*q[1]
    v=np.r_[B,gap,min(S,gap),y,q[:6],f,c]
    if direction is None: return v,it,norm
    dp,ds,dt,dl=direction
    db=y@dl
    dy=y*(dl-db)
    if pb is not None:
        _,dq0=mirror(pb,T,y,params,kij,(pb*db,dt,dy))
        dw=np.linalg.solve(J,-dq0[6:])
        dwgt=dl+dw
        db=y@dwgt
        dy=y*(dwgt-db)
    dg=dp/P-db
    _,dq=mirror(P,T,y,params,kij,(dp,dt,dy))
    df=P*np.exp(q[6:])*dy+f*(dp/P+dq[6:])
    dc=q[1]*dy+y*dq[1]
    deriv=np.r_[db,dg,ds if S<=gap else dg,dy,dq[:6],df,dc]
    return v,deriv

def cases():
    yield ("pure_water_at_93bar",9.3e6,0.,423.15,
           np.log([4.801243606875]),args(["H2O"]),ktable(1,[]))
    yield ("wet_H2_trace",9.3e6,.004,423.15,
           np.array([math.log(88),math.log(4.801243606875),-20.,-140.]),
           args(["H2","H2O","CO2","O2"]),ktable(4,[]))
    yield ("wet_H2_with_kij",9.3e6,.004,423.15,
           np.array([math.log(88),math.log(4.801243606875),-20.,-140.]),
           args(["H2","H2O","CO2","O2"]),ktable(4,[(0,1,.12),(0,2,-.02),(1,2,.08)]))
    yield ("mixed_five_species",8.0e6,.08,450.,
           np.log([12.,30.,5.,20.,3.]),args(["H2","CO2","H2S","CH4","H2O"]),
           ktable(5,[(0,4,.12),(1,4,.08),(0,2,.04),(2,3,-.03)]))

def main():
    maxref=0.;maxfd=0.;maxmass=0.;maxit=0
    for name,P,S,T,L,params,k in cases():
        B,y,q=independent_bubble(L,T,params,k)
        bm,ym,pb,J,it,norm=bubble_mirror(L,T,params,k)
        err=max(abs(B-bm),np.max(abs(y-ym)))
        assert err<5e-11,(name,err)
        maxref=max(maxref,err)
        maxmass=max(maxmass,norm)
        maxit=max(maxit,it)
        print(name,"Pb(Pa)",f"{PREF*math.exp(B):.15g}","y",*((f"{j:.15g}") for j in y),
              "Zb",f"{q[0]:.15g}","iterations",it)
        # independent reference at mechanical pressure, not bubble pressure
        ref=reference(P,T,y,params,k)
        v=values(P,S,T,L,params,k)[0]
        gap=math.log(P/PREF)-B
        w=np.r_[B,gap,min(S,gap),y,ref[:6],P*y*np.exp(ref[6:]),ref[1]*y]
        scaled=np.max(abs(v-w)/np.maximum(abs(w),1e-9))
        assert scaled<2e-7,(name,scaled,v,w)
    rng=np.random.default_rng(1937)
    params=args(["H2","H2O","CO2","O2"])
    k=ktable(4,[(0,1,.12),(1,2,.08)])
    for i in range(80):
        T=rng.uniform(350,700)
        pb=10**rng.uniform(5,7.2)
        y=rng.dirichlet([12,1.0,0.8,0.2])
        q=mirror(pb,T,y,params,k)
        L=np.log(y)+q[6:]+math.log(pb/PREF)
        B,ym,_,_,it,norm=bubble_mirror(L,T,params,k)
        err=max(abs(B-math.log(pb/PREF)),np.max(abs(ym-y)))
        assert err<1e-10,(i,err)
        maxref=max(maxref,err);maxmass=max(maxmass,norm);maxit=max(maxit,it)
        P=pb*(1.05 if i%2 else .94)
        S=.003 if i%2 else .05
        d=(.06*P,.001,5.,rng.normal(size=4)*.2)
        v,dv=values(P,S,T,L,params,k,d)
        h=1e-5
        dp,ds,dt,dl=d
        vp=values(P+h*dp,S+h*ds,T+h*dt,L+h*dl,params,k)[0]
        vm=values(P-h*dp,S-h*ds,T-h*dt,L-h*dl,params,k)[0]
        fd=(vp-vm)/(2*h)
        allowed=4e-6*np.maximum(abs(fd),abs(dv))+1e-8*np.maximum(abs(v),1.)
        err=np.max(abs(fd-dv)/allowed)
        assert err<1,(i,err,dv,fd)
        maxfd=max(maxfd,err)
    # Pure gas in the dilute fallback: no exp(-1000) or log(0).
    L=np.array([-200.,-1000.])
    B,y,pb,J,it,norm=bubble_mirror(L,298.15,args(["H2","O2"]),ktable(2,[]))
    assert pb is None and y[0]==1 and y[1]==0. and B==-200
    print(f"PASS: 4 independent bubble references + 80 specified-composition closures, max error {maxref:.3e}")
    print(f"PASS: 80 full bubble + mechanical EOS directional checks, max error/allowance {maxfd:.3e}")
    print(f"PASS: dilute and trace-species limits; maximum bubble residual {maxmass:.3e}; max local Newton iterations {maxit}")

if __name__=="__main__":
    main()
