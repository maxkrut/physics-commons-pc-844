"""Generate a candidate preconditioner on the force side. No proof depends on NumPy."""
import numpy as np
from pathlib import Path
import json

here=Path(__file__).resolve().parent
profile=json.loads((here/'shape.json').read_text())
N=profile["n"]
S=profile["scale"]
p=np.asarray(profile['p'],dtype=float)/S
# Reorder cells on the full line, from negative to positive.
P=np.vstack((p[1,::-1,::-1],p[0]))
C=7*N
m=8*N
sites=np.arange(-m,m+1)/N
# P=0 on the external unit cells.
t0=sites[:-1,None]
z,w=np.polynomial.legendre.leggauss(16)
z=(z+1)/2
w=w/(2*N)
t=t0+z/N
v=P.copy()
q=np.broadcast_to(v[:,None,:],(len(P),len(z),9))
for k in range(8):
    q=q[:,:,:-1]*(1-z[None,:,None])+q[:,:,1:]*z[None,:,None]
g=q[:,:,0]
a=np.sum((0.5-t)*g**3*w)
d=np.sum((0.5+t)*g**3*w)
r=a/d
print("mass ratio",1/r,"moments",a,d,"q bound",32/d)
x=sites[m-C:m+C+1]
X=x[:,None]
Y=sites[None,:]
def act(t):
    return abs(t-X)*0.5
H=act(1-Y)-act(Y)
J=act(-1-Y)-act(Y)
def integrate(v):
    u0=(v*w*(1-z)).sum(axis=1)
    u1=(v*w*z).sum(axis=1)
    return np.r_[u0,0]+np.r_[0,u1]
V=J@integrate(g**3)
G=H+r*J+V[:,None]*((0.5-Y)-r*(0.5+Y))/d
# G interpolates the whole continuous derivative kernel exactly.
# Each source cell contributes to the left and right hat.
E=np.zeros((len(sites),len(sites)))
for i,j,h in [(0,0,(1-z)**2),(0,1,(1-z)*z),(1,0,z*(1-z)),(1,1,z**2)]:
    k=np.arange(2*m)
    E[k+i,k+j]+=np.sum(1.5*g*h*w,axis=1)
M=np.eye(len(x))-G@E[:,m-C:m+C+1]
B=np.linalg.inv(M)
print("dimension",len(B),"floating inverse defect",np.linalg.norm(np.eye(len(B))-B@M,np.inf))
D=2**36
(here/'force-inverse.json').write_text(json.dumps({'scale':D,'matrix':np.rint(D*B).astype('int64').tolist()},separators=(',',':'))+'\n',encoding='ascii')
