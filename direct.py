"""Real-time diagnostics using angular transport, without rotating the solution."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_jacobi

def run(f,p,a,n,end):
    # Gauss-Jacobi integrates with weight (1-mu^2)^2.
    x,w=roots_jacobi(n,2,2)
    mu=x[n//2:]
    weights=w[n//2:]*15/8
    if abs(sum(weights)-1)>1e-12:raise ArithmeticError
    c=8*f/5
    # Use h,h' and memory until x=1. Then use Y=xh,Y' and memory.
    def early(t,u):
        h,dh=u[:2]
        r,q=np.split(u[2:],2)
        rate=a*p*t**(-p-1)
        return np.r_[dh,-h-2*dh/t-c*weights.dot(r)/t**2,
                     dh-mu*q-rate*r,mu*r-rate*q]
    def late(t,u):
        y,v=u[:2]
        r,q=np.split(u[2:],2)
        rate=a*p*t**(-p-1)
        return np.r_[v,-y-c*weights.dot(r)/t,
                     v/t-y/t**2-mu*q-rate*r,mu*r-rate*q]
    eps=1e-6
    first=solve_ivp(early,(eps,1),np.r_[1.,0.,np.zeros(n)],method='LSODA',
                    atol=2e-13,rtol=2e-10)
    if not first.success:raise RuntimeError(first.message)
    u=first.y[:,-1].copy()
    u[1]+=u[0]
    second=solve_ivp(late,(1,end),u,method='DOP853',atol=2e-13,rtol=1e-11)
    if not second.success:raise RuntimeError(second.message)
    y,v=second.y[:2,-1]
    return complex(v,y)*np.exp(-1j*end)

if __name__=='__main__':
    print('f, p, a, finite-time power differences at 90 and 180')
    for f in [1/8,5/32]:
        setups=[(100,90),(200,180)]
        base=[abs(run(f,1,0,n,t))**2 for n,t in setups]
        for p,a in [(0.1,0.7),(0.5,1.),(1.,0.05),(1.,2.)]:
            vals=[abs(run(f,p,a,n,t))**2-r for (n,t),r in zip(setups,base)]
            print(f,p,a,*[f'{v:.9g}' for v in vals])
            if min(vals)<=0 or abs(vals[0]-vals[1])>2e-5:raise ArithmeticError
