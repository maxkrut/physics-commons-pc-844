"""Exact full-line contact-force certificate, independent of the old inverse and mass.
Only the standard library is needed. All decisions use integers or fractions.
"""
from pathlib import Path
from math import comb, factorial
from fractions import Fraction as Q
import json

root = Path(__file__).resolve().parent
def read(name):
    return json.loads((root/name).read_text(encoding="ascii"))
def need(ok,name):
    if not ok:
        raise ArithmeticError(name)
def conv(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                out[i+j]+=x*y
    return out
def bern_to_power(b):
    ans=[]
    for i in range(len(b)):
        ans.append(comb(len(b)-1+i,i)*b[0])
        b=[y-x for x,y in zip(b,b[1:])]
    return ans
def rev(a):
    # Polynomial at 1-z by Horner composition.
    out=[a[-1]]
    for x in a[-2::-1]:
        out=conv(out,[1,-1])
        out[0]+=x
    return out

N=24
M=8*N
C=7*N
S=2**52
F=factorial(26)
W=256
def weight(j):
    return W >> (abs(j)//N)
def cellweight(j):
    return max(weight(j),weight(j+1))
def integral(a,k=0):
    # Multiplied by F.
    return sum(x*(F//(j+k+1)) for j,x in enumerate(a))
def profile():
    data=read('shape.json')
    need(set(data)=={'p','scale','n'} and data['n']==N and data['scale']==S,'shape schema')
    a,b=data['p']
    need(len(a)==len(b)==M,'grid size')
    p={i-M:z for i,z in enumerate([row[::-1] for row in b[::-1]]+a)}
    for j,u in p.items():
        need(len(u)==9 and all(type(v) is int and 0<=100*v<=82*S for v in u),'0 <= p <= 0.82')
        if j>-M: need(p[j-1][-1]==u[0],'single continuous force')
        if j< -C or j>=C: need(max(u)==0,'support')
        if j< -6*N or j>=6*N: need(100*max(u)<=S,'small tail')
        need(max(u)**3*W<=2*cellweight(j)*S**3,'force bound')
        v=p.get(-N-j-1,[0])
        jump=max(max(u)**3-min(v)**3,max(v)**3-min(u)**3)
        need(15*max(u)*jump*W<=6*cellweight(j)*S**4,'curvature product')
    need(2*p[0][0]>S,'nonzero center')
    return {j:bern_to_power(v) for j,v in p.items()}

p=profile()
square={j:conv(a,a) for j,a in p.items()}
force={j:conv(a,p[j]) for j,a in square.items()}
# Lumps of p^3 against grid hats, scaled by N*F*S^3.
mass={j:0 for j in range(-M,M+1)}
for j,f in force.items():
    u=integral(f,1)
    mass[j]+=integral(f)-u
    mass[j+1]+=u
L=2*N*N*F*S**3
A=sum((N-2*j)*v for j,v in mass.items())
D=sum((N+2*j)*v for j,v in mass.items())
need(3*D>L and 2*D<A<3*D,'moment bounds')
r=Q(A,D)
need(Q(29,10)<r<Q(59,20),'interior mass')
def kernels(i,j):
    # Full-line displacement kernels at x=i/N,y=j/N multiplied by 2N.
    return abs(N-i-j)-abs(i-j),abs(-N-i-j)-abs(i-j)

V={}
U={}
for i in range(-M,M+1):
    a=b=0
    for j,v in mass.items():
        h,k=kernels(i,j)
        a+=h*v
        b+=k*v
    V[i]=b                     # denominator L
    U[i]=a*D+b*A               # denominator L*D
need(U[-M]==U[M]==0,'cancellation at the ends')

def residual():
    # Obtain the potential from both endpoint values and local curvature.
    # This avoids any integration from a chosen end of the chain.
    worst=0
    zero=[0]*25
    scale=L*D
    for j,y in force.items():
        right=rev(force.get(N-1-j,zero))
        left=rev(force.get(-N-1-j,zero))
        c=[D*x+A*z-(A+D)*v for x,z,v in zip(right,left,y)]
        # d^2/dt^2 here is in unit cell coordinates.
        higher=[v*(2*F//((i+1)*(i+2))) for i,v in enumerate(c)]
        diff=[U[j],U[j+1]-U[j]-sum(higher)]+higher
        for i,v in enumerate(square[j]):
            diff[i]-=v*(scale//S**2)
        for k in range(27):
            b=sum(diff[i]*comb(k,i)*(F//comb(26,i)) for i in range(k+1))
            w=weight(j) if k==0 else weight(j+1) if k==26 else cellweight(j)
            worst=max(worst,abs(b)*(W//w))
    return Q(worst,F*scale)

# Exact full-line derivative kernel, scaled by G. The two exterior points
# give the OUTGOING slopes. The last interior slope can be different.
G=2*N*D**2
grid=range(-C,C+1)
extended=range(-M-1,M+2)
def row_sum(values):
    # Entrywise affine between knots. Both exterior rays use an infinite
    # geometric sum. Returns an upper bound on the weighted integral times 2*N*W.
    b=[abs(x) for x in values[1:-1]]
    middle=sum((b[i]+b[i+1])*cellweight(i-M) for i in range(2*M))
    outside=2*(b[0]+b[-1])+3*N*(abs(values[0]-values[1])+abs(values[-1]-values[-2]))
    return middle+2*N*outside

def arithmetic():
    cert=read('force-inverse.json')
    B,QB=cert['matrix'],cert['scale']
    need(len(B)==len(grid) and type(QB) is int and QB>0,'preconditioner')
    moments={}
    for j in range(-C,C):
        a,b,c=(integral(p[j],i) for i in range(3))
        moments[j]=3*(a-2*b+c),3*(b-c),3*c
    point=defect=forcing=Q(0)
    den=QB*G*2*N*F*S
    for i,row in zip(grid,B):
        need(len(row)==len(grid) and all(type(v) is int for v in row),'integer inverse')
        raw=[]
        for j in extended:
            h,k=kernels(i,j)
            raw.append(D*(D*h+A*k)+V[i]*(D*(N-2*j)-A*(N+2*j)))
        point=max(point,Q(row_sum(raw),2*N*G*weight(i)))
        # Sum the absolute-distance kernels first, then apply both moment columns.
        v=sum(z*V[j] for j,z in zip(grid,row))
        total=sum(row)
        t0=-M-1-N
        distance=sum(z*(j-t0) for j,z in zip(grid,row))
        slope=-total
        table={}
        for t in range(t0,-t0+1):
            table[t]=distance
            if -C<=t<=C:slope+=2*row[C+t]
            distance+=slope
        vals=[]
        for j in extended:
            h=table[N-j]-table[j]
            k=table[-N-j]-table[j]
            vals.append(D*(D*h+A*k)+v*(D*(N-2*j)-A*(N+2*j)))
        forcing=max(forcing,Q(row_sum(vals),2*N*G*QB*weight(i)))
        z=[-u*(den//QB) for u in row]
        z[i+C]+=den
        for j in range(-C,C):
            a,b,c=moments[j]
            h,k=vals[j+M+1],vals[j+M+2]
            z[j+C]+=a*h+b*k
            z[j+C+1]+=b*h+c*k
        defect=max(defect,Q(sum(abs(val)*weight(j) for val,j in zip(z,grid)),den*weight(i)))
    return point,defect,forcing

def invariants(rho):
    # Phase-averaged momentum and energy in the original infinite lattice.
    # The virial identity is proved in proof.md.  Degree(p^5) <= 40.
    f41=factorial(41)
    m5=sum(v*(f41//(i+1)) for j in force
           for i,v in enumerate(conv(force[j],square[j])))
    p0=Q(A+D,L)
    e0=Q(9*m5,10*N*S**5*f41)
    need(Q(82,100)**3+rho<1,'bound for energy derivative')
    for label,center,err in [('Momentum',p0,4*rho),('Energy',e0,6*rho)]:
        lo=(center-err)*10**12
        hi=(center+err)*10**12
        need(0<lo<hi,'positive invariant')
        left,right={'Momentum':(1317654440659,1317654440740),
                    'Energy':(590762964913,590762965034)}[label]
        need(left<=lo<hi<=right,'invariant interval')
        print(label,'interval in units 1e-12',lo//1,-((-hi)//1))
    # Diagnostic only. No fixed-point estimate uses this phase test.
    prefix={-M:Q(0)}
    for j in range(-M,M):
        prefix[j+1]=prefix[j]+Q(integral(force[j]),N*F*S**3)
    def cdf(i):
        return prefix[min(M,max(i,-M))]
    h=N//2
    driftP=driftE=Q(0)
    need(prefix[M]==p0,'mass and moment agree')
    for phase in range(2*N):
        momentum=energy=Q(0)
        for n in range(-10,13):
            x=n*N-phase
            if n%2==0:
                v=cdf(h-x)+cdf(x+h)-p0
                mass_n=1
                contact=x+h
            else:
                v=r*(p0-cdf(x-h)-cdf(-h-x))
                mass_n=1/r
                contact=-x-h
            amplitude=Q(p.get(contact,[0])[0],S)
            momentum+=mass_n*v
            energy+=mass_n*v*v/2+Q(2,5)*amplitude**5
        driftP=max(driftP,abs(momentum-p0))
        driftE=max(driftE,abs(energy-e0))
    print('48-phase center diagnostic, max errors P and E',float(driftP),float(driftE))
    need(driftP==0 and driftE<Q(2,10**15),'phase diagnostic')

def main():
    e=residual()
    print("Force-only inverse mass from moments",float(r),"eta",float(1/r))
    print("Displacement residual before contact law",float(e))
    point,defect,forcing=arithmetic()
    print("Derivative at grid",float(point),"inverse defect",float(defect),"forcing",float(forcing))
    need(e<Q(25,10**15),'small residual')
    need(point<31 and defect<Q(1,10**7) and forcing<31,'finite certificate')
    # p <= 0.82 leaves room for the contact-law derivative at the center.
    need(Q(82,100)**2+e<Q(5,6)**2,'contact derivative at center')
    interp=(Q(5,4)*12+Q(3,5)*96)/(8*N*N)
    cp=1+Q(5,4)*forcing/(1-defect)
    need(cp*interp<1,'projection')
    ci=cp/(1-cp*interp)
    print("Lifted inverse",float(ci))
    need(ci<110,'full inverse')
    rho=Q(1,10**11)
    root=Q(25,10**6)
    need(root*root>=e+61*rho,'square root')
    theta=ci*(Q(3,2)*root*61+Q(5,4)*153000*rho)
    total=theta+ci*Q(5,4)*e/rho
    print("Lipschitz bound",float(theta),"ball fraction",float(total))
    need(total<1,'ball')
    lo=10**14//(r+97*rho)
    hi=-((-10**14)//(r-97*rho))
    need(34284578103588<=lo and hi<=34284578126392,'advertised mass interval')
    print("Mass ratio interval in units 1e-14",lo,hi)
    need(54**2*root**2 < Q(2,10**6),'doubly exponential tail')
    invariants(rho)
    print("PASS. All finite checks use exact integers and fractions.")
if __name__=="__main__":
    main()
