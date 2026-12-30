#!/usr/bin/env python3
"""Verify response functions against independent EOS derivatives and finite differences.
Run beside reference_peng_robinson.py (numpy and mpmath).
Optional --iapws-dir points to the WaterVapor-IAPWS95 generator directory.
"""
import argparse
import math
import sys
import numpy as np
from reference_peng_robinson import mirror, reference, cases, args, ktable, wfun, R

def responses(p,t,y,params,kij,d):
    y=np.asarray(y); dp,dt,dy=d
    tc,pc,omega,mw=params
    k=.37464+1.54226*omega-.26992*omega**2
    tr=np.sqrt(t/tc); base=np.sqrt(.45724*p/pc)*tc/t
    q=base*(1+k*(1-tr)); qt=-base*k*tr/(2*t)
    qtt=-qt/(2*t); qttt=-1.5*qtt/t
    bi=.07780*p/pc*tc/t
    aij=np.outer(q,q)*(1-kij)
    atij=(np.outer(qt,q)+np.outer(q,qt))*(1-kij)
    attij=(np.outer(qtt,q)+2*np.outer(qt,qt)+np.outer(q,qtt))*(1-kij)
    atttij=(np.outer(qttt,q)+3*np.outer(qtt,qt)+3*np.outer(qt,qtt)+np.outer(q,qttt))*(1-kij)
    a=y@aij@y; b=y@bi; at=y@atij@y; att=y@attij@y
    ds=dp/p-2*dt/t
    da=2*(aij@y)@dy+at*dt+a*ds
    db=bi@dy+b*(dp/p-dt/t)
    dat=2*(atij@y)@dy+att*dt+at*ds
    datt=2*(attij@y)@dy+(y@atttij@y)*dt+att*ds
    z=mirror(p,t,y,params,kij)[0]; u=z-b
    denpol=u*u+4*b*u+2*b*b
    f=u; fb=4*(u-1)*(u+b); fu=denpol+(u-1)*(2*u+4*b)+a
    du=-(f*da+fb*db)/fu; dz=du+db
    dfb=4*(du*(u+b)+(u-1)*(du+db))
    dfu=(2*u+4*b)*du+4*(u+b)*db+du*(2*u+4*b)+(u-1)*(2*du+4*db)+da
    ap=a/p; bp=b/p; atfull=at-2*a/t; bt=-b/t
    up=-(f*ap+fb*bp)/fu; ut=-(f*atfull+fb*bt)/fu
    zp=up+bp; zt=ut+bt
    dap=(da-ap*dp)/p; dbp=(db-bp*dp)/p
    datfull=dat-2*da/t+2*a*dt/t**2; dbt=(-db-bt*dt)/t
    dup=-(du*ap+f*dap+dfb*bp+fb*dbp+dfu*up)/fu
    dut=-(du*atfull+f*datfull+dfb*bt+fb*dbt+dfu*ut)/fu
    dzp=dup+dbp; dzt=dut+dbt
    kap=1/p-zp/z; dkap=-dp/p**2-dzp/z+zp*dz/z**2
    s2=math.sqrt(2)
    den=u+(2-s2)*b; x=2*s2*b/den; w,wx=wfun(x); ell=w/den
    denT=ut+(2-s2)*bt; xt=(2*s2*bt-x*denT)/den; lt=(wx*xt-ell*denT)/den
    dden=du+(2-s2)*db; dx=(2*s2*db-x*dden)/den; dl=(wx*dx-ell*dden)/den
    ddent=dut+(2-s2)*dbt; dxt=(2*s2*dbt-dx*denT-x*ddent-xt*dden)/den
    wxx=2/3+x*(-1.5+x*(2.4-x*10/3)) if abs(x)<1e-4 else -(1/(1+x)**2+2*wx)/x
    dlt=(wxx*dx*xt+wx*dxt-dl*denT-ell*ddent-lt*dden)/den
    c=t*at-a; dc=dt*at+t*dat-da; ct=t*att-2*c/t
    dct=dt*att+t*datt-2*dc/t+2*c*dt/t**2
    hp=zt+ct*ell+c*lt; dhp=dzt+dct*ell+ct*dl+dc*lt+c*dlt
    cp=float(R)*(b-a*u/denpol+c*ell+t*hp)
    dcp=float(R)*(dz+dc*ell+c*dl+dt*hp+t*dhp)
    return np.array([kap,cp]), np.array([dkap,dcp])

def separate(p,t,y,params,kij):
    z=np.zeros(len(y))
    v,pd=mirror(p,t,y,params,kij,(1.,0.,z))
    _,td=mirror(p,t,y,params,kij,(0.,1.,z))
    return np.array([pd[1]/v[1],td[4]])

def main():
    rng=np.random.default_rng(65182)
    allcases=list(cases())
    pset=args(['H2','H2O','CO2','O2','N2','CH4','H2S']); kij=ktable(7,[(0,1,.12),(1,2,.08),(2,6,.05)])
    for i in range(50):
        allcases.append((f'random{i}',10**rng.uniform(2,7.6),rng.uniform(350,650),rng.dirichlet(np.ones(7)),pset,kij))
    e1=e2=0.
    for name,p,t,y,ps,k in allcases:
        y=np.array(y)
        dy=y*(rng.normal(size=len(y))); dy-=y*dy.sum()
        dr=(.2*p,10.,dy)
        v,dv=responses(p,t,y,ps,k,dr)
        ref=separate(p,t,y,ps,k)
        err=np.max(abs(v-ref)/np.maximum(abs(ref),1e-15))
        e1=max(e1,err); assert err<3e-7,(name,v,ref,err)
        h=1e-5; dp,dt,dy=dr
        fd=(separate(p+h*dp,t+h*dt,y+h*dy,ps,k)-separate(p-h*dp,t-h*dt,y-h*dy,ps,k))/(2*h)
        err=np.max(abs(dv-fd)/np.maximum(np.maximum(abs(fd),abs(dv)),1e-12))
        e2=max(e2,err); assert err<3e-4,(name,dv,fd,err)
        if not name.startswith('random'): print(name,'kappa,CpR:',v,'direction:',dv)
    print('PASS response values and derivatives: max relative discrepancies',e1,e2)

def cycle(directory):
    sys.path.insert(0,directory)
    from generate_water_vapor import density,state as eos
    from scipy.optimize import root,brentq
    TF=423.15; PHI=.4; MW=.0180153; PREF=476158.72414914146
    par=args(['H2O']); k=ktable(1,[])
    def fug(T,P): return math.exp(eos(T,density(T,P,'liquid'))[1])*1e5
    def st(T,S):
        pc=math.sqrt((1-S)**-2-1)/.1
        def eq(P):
            v=mirror(P,T,[1.],par,k)
            return math.log(P/fug(T,P-pc))+v[6]
        P=brentq(eq,3e5,8e5,xtol=1e-7)
        v=reference(P,T,[1.],par,k)
        pw=P-pc; z=6e-10*(pw-PREF)
        rho=917*math.exp(z-.001*(T-TF))
        hl=4300*(T-TF)+(1-.001*T)*(pw-PREF)/rho*(math.expm1(z)/z if z else 1)
        cg=v[1]; nv=PHI*S*cg; nl=PHI*(1-S)*rho/MW
        e=(1-PHI)*3000*850*(T-TF)+PHI*((1-S)*(rho*hl-pw)+S*(cg*(38100+35.8*(T-TF)+v[4])-P))
        return nl+nv,e,nv,pw,P
    initial=st(TF,.5)
    def res(x):
        s=st(*x); return [(s[0]-initial[0])/1e4,(s[1]-initial[1]-1e7)/1e7]
    sol=root(res,[TF+4,.498],tol=1e-9)
    assert sol.success and max(abs(i) for i in res(sol.x))<1e-9
    hot=st(*sol.x)
    print('PR cycle initial',initial,'hot',hot,'T,S',sol.x)
if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('--iapws-dir'); opt=ap.parse_args()
    main()
    if opt.iapws_dir: cycle(opt.iapws_dir)
