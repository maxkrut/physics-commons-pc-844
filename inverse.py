"""Generate an untrusted inverse candidate. Verification uses only integers."""
import numpy as np
from pathlib import Path
import json
from math import comb

here=Path(__file__).parent
data=json.loads((here/'profile.json').read_text(encoding="ascii"))
n,L,k,S=data["n"],data["L"],data["degree"],data["scale"]
r=data["r"]/S
m=n*L
p=np.array(data["p"],dtype=float).reshape(2*m,k+1)/S
y=np.arange(m+1)/n
x=np.r_[y,-y]
sign=np.r_[np.ones(m+1),-np.ones(m+1)]
z=np.arange(2*m)
a=z+z//m
b=a+1

def hinge(v):
    return np.maximum(sign[:,None]*(v[None,:]-x[:,None]),0)
H0=hinge(1-x)-hinge(x)
H1=hinge(-1-x)-hinge(x)
H=H0+r*H1
M=np.eye(len(x)+1)
M[-1,0]=1
M[-1,m+1]=-1
M[-1,-1]=0
t,w=np.polynomial.legendre.leggauss(16)
for u,f in zip((t+1)/2,w/(2*n)):
    v=p @ np.array([comb(k,i)*u**i*(1-u)**(k-i) for i in range(k+1)])
    D=f*1.5*v*((1-u)*H[:,a]+u*H[:,b])
    M[:-1,a]-=(1-u)*D
    M[:-1,b]-=u*D
    M[:-1,-1]-=f*((1-u)*H1[:,a]+u*H1[:,b])@v**3
B=np.linalg.inv(M)
print("matrix dimension",len(B),"floating inverse residual",np.linalg.norm(np.eye(len(B))-B@M,np.inf))
scale=2**38
iv=np.rint(B*scale).astype("int64").tolist()
(here/"inverse.json").write_text(json.dumps(dict(scale=scale,rows=iv),separators=(',',':'))+'\n',encoding="ascii")
