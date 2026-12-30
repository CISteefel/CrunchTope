#!/usr/bin/env python3
"""Independent high-precision PR76 reference and double-precision algorithm audit.

Needs Python 3, numpy, mpmath. The reference solves the *dimensional*
volume equation; ln(phi_i) is the derivative of total residual Gibbs
energy w.r.t. species moles, and H^R is the negative T derivative of
G^R/T. The second path mirrors the Fortran nondimensional algorithm.
No experimental accuracy or fitted interaction coefficients are claimed.
"""
import math
import numpy as np
import mpmath as mp

mp.mp.dps = 55
R = mp.mpf("8.31446261815324")
# Values are explicit example test inputs, not an EOS species database.
SPECIES = {
    "H2": (33.145, 1.2964e6, -0.219, 0.00201588),
    "H2O": (647.096, 22.064e6, 0.3443, 0.01801528),
    "CO2": (304.1282, 7.3773e6, 0.22394, 0.0440095),
    "O2": (154.581, 5.043e6, 0.0222, 0.0319988),
    "N2": (126.192, 3.3958e6, 0.0372, 0.0280134),
    "CH4": (190.564, 4.5992e6, 0.01142, 0.01604246),
    "H2S": (373.1, 9.0e6, 0.10, 0.0340809),
}

def asmp(x):
    return mp.mpf(str(x))

def args(names):
    return np.array([SPECIES[s] for s in names]).T

def ktable(n, pairs):
    k = np.zeros((n,n))
    for i,j,v in pairs:
        k[i,j] = k[j,i] = v
    return k

def reference(p,t,y,params,kij):
    tc,pc,omega,mw = [list(map(asmp, row)) for row in params]
    kij = [[asmp(x) for x in row] for row in kij]
    p,t = asmp(p),asmp(t)
    amounts = list(map(asmp,y))
    sq2 = mp.sqrt(2)
    ns = len(amounts)
    def state(P,T,n):
        nsum = sum(n)
        x = [i/nsum for i in n]
        bvec = [mp.mpf(".07780")*R*tc[i]/pc[i] for i in range(ns)]
        avec = [mp.sqrt(mp.mpf(".45724")*R*R*tc[i]**2/pc[i]) *
                (1+(mp.mpf(".37464")+mp.mpf("1.54226")*omega[i]-
                    mp.mpf(".26992")*omega[i]**2)*(1-mp.sqrt(T/tc[i])))
                for i in range(ns)]
        b = sum(x[i]*bvec[i] for i in range(ns))
        a = sum(x[i]*x[j]*avec[i]*avec[j]*(1-kij[i][j])
                for i in range(ns) for j in range(ns))
        A = a*P/(R*T)**2
        B = b*P/(R*T)
        # Independent selection using all roots of the raw Z polynomial.
        roots = np.roots([1.,float(B-1),float(A-3*B*B-2*B),float(-A*B+B*B+B**3)])
        zguess = max(z.real for z in roots if abs(z.imag)<1e-9 and z.real>float(B))
        def pressure(v):
            return R*T/(v-b)-a/(v*v+2*b*v-b*b)
        # The pressure residual is scaled to avoid large absolute residuals.
        v = mp.findroot(lambda v: pressure(v)/P-1,
                        asmp(zguess)*R*T/P, solver="newton", maxsteps=100)
        Z = P*v/(R*T)
        # From integrating the pressure departure in V to obtain A^R.
        helm = -mp.log(1-b/v)-a/(2*sq2*b*R*T)*mp.log(
            (v+(1+sq2)*b)/(v+(1-sq2)*b))
        gibbs = helm+Z-1-mp.log(Z)
        return Z,gibbs
    z,g = state(p,t,amounts)
    lp = []
    for i in range(ns):
        def total_gr(ni):
            n = amounts.copy()
            n[i] = ni
            return sum(n)*state(p,t,n)[1]
        lp.append(mp.diff(total_gr,amounts[i]))
    h = -R*t*t*mp.diff(lambda temp: state(p,temp,amounts)[1],t)
    u = h-R*t*(z-1)
    rho = p/(R*t*z)
    mass = sum(ni*mi for ni,mi in zip(amounts,mw))/sum(amounts)
    return np.array([float(z),float(rho),float(rho*mass),float(mass),float(h),float(u),*
                     [float(i) for i in lp]])

def wfun(x):
    if abs(x)<1e-4:
        w=1+x*(-0.5+x*(1/3+x*(-0.25+x*(0.2-x/6))))
        wx=-0.5+x*(2/3+x*(-0.75+x*(0.8-x*5/6)))
        return w,wx
    w=math.log(1+x)/x
    return w,(1/(1+x)-w)/x

def mirror(p,t,y,params,kij,d=None):
    """Double precision mirror of the Fortran path, including differential."""
    tc,pc,omega,mw = params
    y = np.asarray(y)
    kap=.37464+1.54226*omega-.26992*omega**2
    tr=np.sqrt(t/tc)
    root=1+kap*(1-tr)
    if min(root)<=0: raise ValueError("alpha zero")
    base=np.sqrt(.45724*p/pc)*tc/t
    q=base*root
    qt=-base*kap*tr/(2*t)
    qtt=-qt/(2*t)
    bi=.07780*p/pc*tc/t
    aij=np.outer(q,q)*(1-kij)
    atij=(np.outer(qt,q)+np.outer(q,qt))*(1-kij)
    attij=(np.outer(qtt,q)+2*np.outer(qt,qt)+np.outer(q,qtt))*(1-kij)
    g=aij@y
    gt=atij@y
    a=y@g
    b=y@bi
    at=y@gt
    att=y@attij@y
    def poly(u): return (u-1)*(u*u+4*b*u+2*b*b)+a*u
    c2=4*b-1
    c1=2*b*b-4*b+a
    disc=c2*c2-3*c1
    lo,hi=0.,1.
    if disc>0:
        umin=(-c2+math.sqrt(disc))/3
        if 0<umin<1 and poly(umin)<=0: lo=umin
    for _ in range(120):
        u=lo+.5*(hi-lo)
        if poly(u)>0: hi=u
        else: lo=u
        if hi-lo<=4*np.finfo(float).eps*hi:
            u=lo+.5*(hi-lo)
            break
    else: raise ArithmeticError("root iterations")
    den_poly=u*u+4*b*u+2*b*b
    fu=den_poly+(u-1)*(2*u+4*b)+a
    if fu<=1e-10*max(den_poly,a,abs((u-1)*(2*u+4*b))):
        raise ArithmeticError("ill-conditioned root")
    z=u+b
    zm1=b-a*u/den_poly
    logu=math.log(u)
    if u>.99:
        arg=-a*u/den_poly
        logu=arg*wfun(arg)[0]
    den=u+(2-math.sqrt(2))*b
    x=2*math.sqrt(2)*b/den
    w,wx=wfun(x)
    ell=w/den
    br=bi/b
    lp=br*zm1-logu-(2*g-a*br)*ell
    mol=p/(float(R)*t*z)
    mass=y@mw
    c=t*at-a
    ur=float(R)*t*c*ell
    hr=float(R)*t*(zm1+c*ell)
    values=np.r_[z,mol,mol*mass,mass,hr,ur,lp]
    if d is None: return values
    dp,dt,dy=d
    ds=dp/p-2*dt/t
    dbmix=bi@dy
    db=dbmix+b*(dp/p-dt/t)
    da=2*g@dy+at*dt+a*ds
    dat=2*gt@dy+att*dt+at*ds
    dg=aij@dy+gt*dt+g*ds
    dbr=-br*dbmix/b
    du=-(u*da+4*(u-1)*(u+b)*db)/fu
    dz=du+db
    dden=du+(2-math.sqrt(2))*db
    dx=(2*math.sqrt(2)*db-x*dden)/den
    dell=(wx*dx-ell*dden)/den
    dlp=dbr*zm1+br*dz-du/u-(2*dg-da*br-a*dbr)*ell-(2*g-a*br)*dell
    dmol=mol*(dp/p-dt/t-dz/z)
    dm=dy@mw
    dc=dt*at+t*dat-da
    dur=float(R)*(dt*c*ell+t*(dc*ell+c*dell))
    dhr=dur+float(R)*(dt*zm1+t*dz)
    return values, np.r_[dz,dmol,mass*dmol+mol*dm,dm,dhr,dur,dlp]

def cases():
    yield "pure_water_vapor", 476164.5,423.15,[1.],args(["H2O"]),ktable(1,[])
    yield "pure_CO2_3_roots",6.4e6,298.15,[1.],args(["CO2"]),ktable(1,[])
    yield "pure_CO2_dense",8e6,298.15,[1.],args(["CO2"]),ktable(1,[])
    yield "pure_H2",9.3e6,423.15,[1.],args(["H2"]),ktable(1,[])
    yield "low_pressure",1.,298.15,[.78,.21,.01],args(["N2","O2","H2O"]),ktable(3,[])
    yield "wet_H2_kij0",9.3e6,423.15,[.95,.05,0.,0.],args(["H2","H2O","CO2","O2"]),ktable(4,[])
    yield "wet_H2_interactions",9.3e6,423.15,[.94,.05,.008,.002],args(["H2","H2O","CO2","O2"]),ktable(4,[(0,1,.12),(0,2,-.02),(1,2,.08),(2,3,.03)])
    yield "five_component",9.3e6,423.15,[.15,.35,.10,.30,.10],args(["H2","CO2","H2S","CH4","H2O"]),ktable(5,[(0,4,.12),(1,4,.08),(0,2,.04),(2,3,-.03)])

def main():
    print("Independent reference: Z, molar density, mass density, MW, H^R, U^R, ln(phi_i)")
    maxref=0.
    for name,p,t,y,par,k in cases():
        ref=reference(p,t,y,par,k)
        v=mirror(p,t,y,par,k)
        e=np.max(abs(v-ref)/np.maximum(abs(ref),1e-7))
        maxref=max(e,maxref)
        assert e<2e-7, (name,e,v,ref)
        print(name, *(f"{val:.17e}" for val in ref))
    # Random pressure, T and composition; skip no states. Independent
    # direct reference at 8 deterministic states, plus centered FD of
    # mirror derivatives over many gas and dense states.
    rng=np.random.default_rng(9382)
    par=args(["H2","H2O","CO2","O2","N2","CH4","H2S"])
    k=ktable(7,[(0,1,.12),(1,2,.08),(2,3,.03),(2,6,.05)])
    maxfd=0.
    max_identity=0.
    for i in range(160):
        p=10**rng.uniform(3,7.8)
        t=rng.uniform(285,780)
        y=rng.dirichlet(np.ones(7)*2)
        dy=.1*rng.normal(size=7);dy-=dy.mean()
        dp=.07*p;dt=7.
        direction=(dp,dt,dy)
        v,dv=mirror(p,t,y,par,k,direction)
        eps=1e-5
        fp=mirror(p+eps*dp,t+eps*dt,y+eps*dy,par,k)
        fm=mirror(p-eps*dp,t-eps*dt,y-eps*dy,par,k)
        fd=(fp-fm)/(2*eps)
        scale=np.maximum(abs(dv),abs(fd))
        # Absolute roundoff allowances in each output's physical units.
        allowed=3e-6*scale+1e-8*np.maximum(abs(v),1.)
        e=max(abs(fd-dv)/allowed);maxfd=max(e,maxfd)
        assert e<1,(i,p,t,e,fd,dv)
        # Independent thermodynamic closure identities.
        _,dcomp=mirror(p,t,y,par,k,(0.,0.,dy))
        _,dpress=mirror(p,t,y,par,k,(p,0.,np.zeros(7)))
        _,dtemp=mirror(p,t,y,par,k,(0.,t,np.zeros(7)))
        gduhem=abs(y@dcomp[6:])
        pclosure=abs(y@dpress[6:]-(v[0]-1))
        hclosure=abs(y@dtemp[6:]+v[4]/(float(R)*t))
        e=max(gduhem,pclosure,hclosure);max_identity=max(e,max_identity)
        assert e<2e-10,(i,gduhem,pclosure,hclosure)
        if i<8:
            ref=reference(p,t,y,par,k)
            e=np.max(abs(v-ref)/np.maximum(abs(ref),1e-7))
            maxref=max(e,maxref)
            assert e<2e-7,(i,e,v,ref)
    print(f"PASS: 16 independent Gibbs reference states; max scaled error {maxref:.3e}")
    print(f"PASS: 160 directional FD states; max error/allowance {maxfd:.3e}")
    print(f"PASS: Gibbs-Duhem, pressure and caloric identities; max absolute error {max_identity:.3e}")
if __name__=="__main__":
    main()
