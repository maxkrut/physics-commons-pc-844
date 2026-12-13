"""A posteriori certificate for the dimer. All bounds use exact rationals."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb
import json

def require(test,what):
    if not test:
        raise ArithmeticError(what)

def read():
    data=json.loads(Path(__file__).with_name('profile.json').read_text(encoding='ascii'))
    n,L,k,S=data['n'],data['L'],data['degree'],data['scale']
    r=Q(data['r'],S)
    p=[[list(map(lambda x:Q(x,S),c)) for c in side] for side in data['p']]
    m=n*L
    require((n,L,k,S)==(24,8,8,2**52) and len(p)==2 and 2<r<3,'metadata')
    for side in p:
        require(len(side)==m and all(len(c)==k+1 and min(c)>=0 and max(c)<=1 for c in side),'range')
        require(all(a[-1]==b[0] for a,b in zip(side,side[1:])),'continuity')
        require(all(max(c)==0 for c in side[m-n:]),'support')
    require(p[0][0][0]>Q(1,2),'nontriviality')
    return n,m,k,r,p

def product(a,b):
    # Bernstein coefficients of the polynomial product, also used to elevate degree.
    d,e=len(a)-1,len(b)-1
    w=[Q(0)]*(d+e+1)
    for i,x in enumerate(a):
        if not x:continue
        for j,y in enumerate(b):
            w[i+j]+=x*y*comb(d,i)*comb(e,j)
    return [v/comb(d+e,i) for i,v in enumerate(w)]

def backwards(f,end,n):
    b=[end]
    for v in f[::-1]:
        b.append(b[-1]-v/(n*len(f)))
    return b[::-1]

def residual(n,m,k,r,p):
    cubes={}
    squares={}
    for s,side in enumerate(p):
        for i,c in enumerate(side):
            a=product(c,c)
            squares[s,i]=product(a,[Q(1)]*(k+3))
            f=product(a,c)
            cubes[i if s==0 else -i-1]=f if s==0 else f[::-1]
    zero=[Q(0)]*(3*k+1)
    err=abs(squares[0,0][0]-squares[1,0][0])
    for s in (0,1):
        u=v=Q(0)
        for i in reversed(range(m)):
            j=i if s==0 else -i-1
            right=cubes.get(n-1-j,zero)[::-1]
            left=cubes.get(-n-1-j,zero)[::-1]
            f=[a+r*b-(1+r)*c for a,b,c in zip(right,left,cubes[j])]
            if s:f.reverse()
            d=backwards(f,v,n)
            b=backwards(d,u,n)
            u,v=b[0],d[0]
            diffs=[abs(x-y) for x,y in zip(squares[s,i],b)]
            err=max(err,2**(i//n)*max(diffs),2**((i+1)//n)*diffs[-1])
    return err

def conv(a,b):
    p=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                p[i+j]+=x*y
    return p

def matrix_bounds(n,m,k,r,p):
    from math import factorial as fac
    data=json.loads(Path(__file__).with_name('inverse.json').read_text(encoding="ascii"))
    scale=data['scale']
    rows=data['rows']
    size=2*(m+1)+1
    require(len(rows)==size and all(len(row)==size and all(type(v) is int for v in row) for row in rows),'inverse shape')
    require(type(scale) is int and scale>0,'inverse scale')
    S=2**52
    R=int(S*r)
    require(Q(R,S)==r,'r denominator')
    W=2**(m//n)
    weights=[W>>(i//n) for i in range(m+1)]*2+[4*W]
    # Cell moments for b=3p/2 times pairs of linear shape functions,
    # and moments of p^3 against one shape function. All scaled to integers.
    cells=[]
    for side in range(2):
        for i in range(m):
            j=side*(m+1)+i
            c=p[side][i]
            require(max(c)**2*W<=2*weights[j],'profile vs weight')
            a=[int(x*S) for x in c]
            require(all(Q(v,S)==x for v,x in zip(a,c)),'p denominator')
            a00=3*sum(v*(k+1-h)*(k+2-h) for h,v in enumerate(a))
            a01=3*sum(v*(k+1-h)*(h+1) for h,v in enumerate(a))
            a11=3*sum(v*(h+1)*(h+2) for h,v in enumerate(a))
            q=[comb(k,h)*v for h,v in enumerate(a)]
            cube=conv(conv(q,q),q)
            b0=sum(v*fac(h)*fac(3*k+1-h) for h,v in enumerate(cube))
            b1=sum(v*fac(h+1)*fac(3*k-h) for h,v in enumerate(cube))
            cells.append((j,a00,a01,a11,b0,b1))
    den=scale*S*S*n*n*2*(k+1)*(k+2)*(k+3)
    denV=scale*n*n*S**3*fac(3*k+2)
    require(den%scale==0,'denominator')
    unit=den//scale
    defect=rhs=Q(0)
    for i,row in enumerate(rows):
        # row times each one-sided hinge sampled on the integer grid.
        def hinge_values(half):
            y=[0]
            slope=0
            for t in range(m+n):
                if t<=m:slope+=half[t]
                y.append(y[-1]+slope)
            return y
        pos=hinge_values(row[:m+1])
        neg=hinge_values(row[m+1:-1])
        def H(t):
            return pos[t] if t>=0 else neg[-t]
        cols=[-v*unit for v in row[:-1]]
        cols[0]-=row[-1]*unit
        cols[m+1]+=row[-1]*unit
        if i<size-1:cols[i]+=den
        last=denV if i==size-1 else 0
        # The arbitrary forcing g - jump(f) has absolute value at most 3.
        bound=3*W*abs(row[-1])*unit
        h=[]
        v=[]
        for t in list(range(m+1))+list(range(0,-m-1,-1)):
            v.append(H(-n-t)-H(t))
            h.append(S*(H(n-t)-H(t))+R*v[-1])
        for j,a00,a01,a11,b0,b1 in cells:
            x,y=h[j],h[j+1]
            cols[j]+=a00*x+a01*y
            cols[j+1]+=a01*x+a11*y
            last+=b0*v[j]+b1*v[j+1]
            bound+=weights[j]*((a00+a01)*abs(x)+(a01+a11)*abs(y))
        de=Q(sum(abs(val)*w for val,w in zip(cols,weights)),den)+Q(abs(last)*weights[-1],denV)
        defect=max(defect,de/weights[i])
        rhs=max(rhs,Q(bound,den*weights[i]))
    return defect,rhs

def run():
    n,m,k,r,p=read()
    print("grid",n,"degree",k,"eta",float(1/r))
    e=residual(n,m,k,r,p)
    print("residual",float(e))
    defect,rhs=matrix_bounds(n,m,k,r,p)
    print("inverse defect",float(defect),"preconditioned forcing",float(rhs))
    require(e<Q(25,10**15),'residual certificate')
    require(defect<Q(1,10**8) and rhs<18,'inverse estimates')
    C0=1+rhs/(1-defect)
    interp=Q(42,8*n*n)
    print("finite inverse",float(C0),"interpolation factor",float(C0*interp))
    require(C0*interp<1,'lifting')
    C=C0/(1-C0*interp)
    print("infinite inverse",float(C))
    require(C<24,'inverse bound')
    radius=Q(1,10**12)
    root=Q(1,10**6)
    require(root*root>=radius,'square root')
    theta=C*5*(18*root+48*radius)
    total=C*e/radius+theta
    print("contraction",float(theta),"ball fraction",float(total))
    require(theta<Q(3,1000) and total<Q(61,100),'contraction')
    require(r-4*radius>1 and p[0][0][0]**2>radius,'positive solution')
    lower=10**14//(r+4*radius)
    upper=-((-10**14)//(r-4*radius))
    require(Q(lower,10**14)<=1/(r+4*radius) and Q(upper,10**14)>=1/(r-4*radius),'eta enclosure')
    print("eta interval (units 1e-14)",lower,upper)
    print("PASS: strict rational inequalities.")

if __name__=="__main__":
    run()
