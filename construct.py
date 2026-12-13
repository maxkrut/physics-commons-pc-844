"""Numerical search for a symmetric dimer strain. The verifier is separate."""
import numpy as np
from math import comb
import sys
from pathlib import Path
import json

def grid(n,L):
    y=np.arange(L*n+1)/n
    x=np.r_[y,-y]
    sign=np.r_[np.ones(len(y)),-np.ones(len(y))]
    return x,sign

def kernels(x,sign):
    def hinge(y):
        return np.maximum(sign[:,None]*(y[None,:]-x[:,None]),0)
    d=hinge(x)
    return hinge(1-x)-d,hinge(-1-x)-d

def integrate(n,L,k):
    # Local integration of the piecewise-linear kernel against a
    # composite degree-k interpolation of the force, on rows of 1/n.
    count=n*L
    size=2*(count+1)
    w=np.zeros((size,size))
    a=np.linspace(0.,1.,k+1)
    C=np.stack([a**p for p in range(k+1)])
    for side in range(2):
        for p in range(side*(count+1),side*(count+1)+count,k):
            for i in range(k):
                lo,hi=i/k,(i+1)/k
                m=np.array([[(hi**(l+1)-lo**(l+1))/(l+1),(hi**(l+2)-lo**(l+2))/(l+2)] for l in range(k+1)])
                coeff=np.linalg.solve(C,m)
                whi=(coeff[:,1]*k-i*coeff[:,0])*k/n
                w[p+i,p:p+k+1]+=coeff[:,0]*k/n-whi
                w[p+i+1,p:p+k+1]+=whi
    return w

def seed(x,eta):
    q=np.zeros(110)
    v=np.zeros_like(q)
    v[0]=1.
    inv=np.ones_like(q)
    inv[1::2]=1/eta
    a=np.zeros_like(q)
    dt=.0025
    c=.97507834
    t=np.arange(1,34001)*dt
    profile=np.zeros_like(t)
    for j in range(len(t)):
        v+=.5*dt*a
        q+=dt*v
        b=np.maximum(q[:-1]-q[1:],0)
        profile[j]=b[60]
        f=b*np.sqrt(b)
        a[:-1]=-f
        a[-1]=0
        a[1:]+=f
        a*=inv
        v+=.5*dt*a
    f=profile**1.5
    center=np.sum(t*f)/f.sum()
    return np.interp(center-(x+.5*(1-eta)/(1+eta))/c,t,profile)/c**4

def solve(n,L,k,prev=None):
    x,sign=grid(n,L)
    d=len(x)//2
    if prev is None:
        r=1/.3428458
        u=seed(x,1/r)
    else:
        xx,uu,r=prev
        u=np.interp(x,xx[np.argsort(xx)],uu[np.argsort(xx)])
    K1,K2=kernels(x,sign)
    W=integrate(n,L,k)
    K1=K1@W
    K2=K2@W
    for ite in range(25):
        a=np.sqrt(np.maximum(0,u))
        K=K1+r*K2
        f=u-K@(a**3)
        fd=np.r_[f,u[0]-u[d]]
        J=np.eye(len(u)+1)
        J[:-1,:-1]-=K*(1.5*a)
        J[:-1,-1]=-K2@(a**3)
        J[-1,-1]=0
        J[-1,0]=1
        J[-1,d]=-1
        corr=np.linalg.solve(J,fd)
        if ite<7:print("step",ite,max(abs(fd)),max(abs(corr)))
        u-=corr[:-1]
        r-=corr[-1]
        if max(abs(corr))<1e-12:break
    print("grid",n,"degree",k,"eta",1/r,"range",min(u),max(u))
    return x,u,r

def build(n=24,L=8,k=8):
    mid=solve(24,L,8,solve(12,L,4))
    x,u,r=solve(n*k//2,L,k,mid)
    m=n*L
    degree=np.arange(k+1)
    t=degree[:,None]/k
    colloc=np.array([comb(k,i) for i in degree])*t**degree*(1-t)**(k-degree)
    p=[]
    for data in np.sqrt(np.maximum(0,u)).reshape(2,-1):
        pp=[]
        for i in range(0,m,2):
            c=np.linalg.solve(colloc,data[i*k//2:i*k//2+k+1])
            left,right=[],[]
            for j in range(k+1):
                left.append(c[0])
                right.append(c[-1])
                c=(c[1:]+c[:-1])/2
            pp.extend([left,right[::-1]])
        p.append(pp)
    p=np.maximum(0,np.array(p))
    p[:,m-n:,:]=0
    p[:,m-n-1,-1]=0
    # The two faces at 0 are separate variables.
    S=2**52
    coeff=np.rint(p*S).astype('int64').tolist()
    obj=dict(n=n,L=L,degree=k,scale=S,r=round(r*S),p=coeff)
    path=Path(__file__).with_name('profile.json')
    path.write_text(json.dumps(obj,separators=(',',':'))+'\n',encoding='ascii')

if __name__=="__main__":
    build(int(sys.argv[1]) if len(sys.argv)>1 else 24)
