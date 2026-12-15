"""R82: exact rational certificate for the REPAIRED profiles.
Only fractions and integers. No numerical quadrature. Requires Python 3.9+.
This checks the stated budgets, not the analytic lemmas.
"""
from fractions import Fraction as Q
from math import comb, factorial, isqrt
if not __debug__:
    raise RuntimeError("do not disable checks")
Z=Q(0)
O=Q(1)
H=Q(1,2)
R=Q(1669159,2478195)
P10=10**18

def rnd(x,up=True):
    return Q(-((-x*P10)//1) if up else (x*P10)//1,P10)
def root(x,up=True):
    assert x>=0
    a=isqrt((x*P10**2)//1)
    r=Q(a,P10)
    assert r*r<=x<(r+Q(1,P10))**2
    return r+Q(int(up),P10)
def dec(x,d=12,up=True):
    if x<0: return '-'+dec(-x,d,not up)
    b=10**d
    i=-((-x*b)//1) if up else (x*b)//1
    return '%d.%0*d'%(i//b,d,i%b)

class I:
    def __init__(self,a,b=None):
        self.lo=Q(a)
        self.hi=Q(a if b is None else b)
        assert self.lo<=self.hi
    def __add__(self,y):
        y=iv(y)
        return I(self.lo+y.lo,self.hi+y.hi)
    __radd__=__add__
    def __neg__(self):
        return I(-self.hi,-self.lo)
    def __sub__(self,y): return self+(-y)
    def __rsub__(self,y): return y+(-self)
    def __mul__(self,y):
        y=iv(y)
        a=[i*j for i in (self.lo,self.hi) for j in (y.lo,y.hi)]
        return I(min(a),max(a))
    __rmul__=__mul__
    def inv(self):
        assert self.lo*self.hi>0
        return I(1/self.hi,1/self.lo)
    def __truediv__(self,y): return self*iv(y).inv()
    def __rtruediv__(self,y): return self.inv()*y
    def sq(self): return self*self

def iv(y):return y if isinstance(y,I) else I(y)
def arct(a):
    s=sum(Q((-1)**i,(2*i+1)*a**(2*i+1)) for i in range(20))
    return I(s,s+Q(1,41*a**41))
pi0=16*arct(5)-4*arct(239)
pi=I(rnd(pi0.lo,False),rnd(pi0.hi))
assert Q('3.14159265358979323')<pi.lo<pi.hi<Q('3.14159265358979324')

def sine(n): return (0,1,0,-1)[n%4]
def cosine(n): return sine(n+1)
def sinc(n):return sine(n)/(pi*n/2) if n else I(1)

def geometry(l,alpha,c):
    m=(1-l)/2
    assert c[0]==1 and sum(map(abs,c[1:]))<1
    ii=range(4)
    mid=2*m*sum(c[i]*sinc(i) for i in ii)
    norm=mid+2*l*alpha
    # int g_raw^2
    sq=m*sum(c[i]*c[j]*(sinc(i-j)+sinc(i+j)) for i in ii for j in ii)+2*l*alpha**2
    # int_0^1 (t+sum a_i sin(pi*i*t/2))^2 dt
    S=Q(1,3)
    for i in range(1,4):
        q=pi*i/2
        a=c[i]/q
        S+=2*a*(sinc(i)-cosine(i))/q
        for j in range(1,4):
            S+=a*(c[j]/(pi*j/2))*(sinc(i-j)-sinc(i+j))/2
    MM=m*mid.sq()-4*m**3*S
    RR=2*alpha**2*l**3/3
    RM=2*alpha*l*mid
    D=(sq+MM+RR+RM)/norm.sq()
    an=alpha/norm
    assert D.hi-D.lo<Q('1e-15')
    return rnd(D.hi),rnd(an.hi)

class P:
    """Univariate polynomial over Q, constant term first."""
    def __init__(self,c):
        self.c=[Q(t) for t in c]
        while len(self.c)>1 and not self.c[-1]:self.c.pop()
    def __call__(self,z):
        r=Z
        for c in reversed(self.c): r=r*z+c
        return r
    def __add__(self,y):
        t=pol(y).c
        a=[Z]*max(len(t),len(self.c))
        for i,v in enumerate(self.c):a[i]+=v
        for i,v in enumerate(t):a[i]+=v
        return P(a)
    __radd__=__add__
    def __neg__(self):return P([-u for u in self.c])
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return y+(-self)
    def __mul__(self,y):
        t=pol(y).c
        r=[Z]*(len(t)+len(self.c)-1)
        for i,v in enumerate(self.c):
            if v:
                for j,w in enumerate(t):
                    if w:r[i+j]+=v*w
        return P(r)
    __rmul__=__mul__
    def __truediv__(self,y):return self*(O/y)
    def __pow__(self,n):
        assert type(n)==int and n>=0
        if n==0:return P([1])
        if n==1:return self
        u=self**(n//2)
        return u*u if n%2==0 else (u*u)*self
    def der(self):return P([i*c for i,c in enumerate(self.c) if i] or [0])
    def prim(self):return P([0]+[c/(i+1) for i,c in enumerate(self.c)])
    def definite(self,a,b):
        ip=self.prim()
        return ip(b)-ip(a)
    def from0(self,a):
        ip=self.prim()
        return ip-ip(a)
    def tail(self,b):
        ip=self.prim()
        return ip(b)-ip

def pol(y):return y if isinstance(y,P) else P([y])
X=P([0,1])
zero=P([0])
def expbounds(a,b,last):
    # W(z)=exp(-p(z)), p>=0 increasing over [0,last]
    p=(-2*a)*X-2*b*X**2
    assert b>=0 and a+2*b*last<=0 and 0<p(last)<5
    n=32
    even=pol(1)
    inv=pol(1)
    r=pol(1)
    for i in range(1,n+1):
        r=r*p/i
        even+=(-1)**i*r
        inv+=r
    err=r*p/(n+1)
    # alternating next term, positive tail geometric <= 2 times
    assert 5**(n+1)*243<factorial(n+1)
    return even,even-err,inv+2*err

def density_antiderivative(D,l,C,u,mid):
    # u affine in z, mid is a rational probing an open component
    if u(mid)<=l: return zero
    if u(mid)>=C: return pol(D.definite(l,C))+D(C)*(u-C)
    return D.from0(l)(u)

def row_quad(W,H,l,beta):
    # polynomial int_{u+l}^beta W(y) H(y-u) dy, valid for u<=beta-l
    out=zero
    ps=[X**i for i in range(len(H.c))]
    for j in range(len(H.c)):
        c=sum((H.c[i]*comb(i,j)*(-1)**(i-j)*ps[i-j] for i in range(j,len(H.c))),zero)
        out+=c*(W*ps[j]).tail(beta)(X+l)
    return out

def AC(W,Wlo,D,d,l,beta):
    # D, J, H are the right pieces, identically zero to the left of l.
    H2=(d.der()**2).from0(l).from0(l)
    conv=row_quad(W,H2,l,beta)
    tail=(W*H2).tail(beta)
    h=(D*W+tail-H2*W.tail(beta))
    a=(pol(tail(l))-conv)**2
    b=(h-conv)**2
    c=h**2
    assert 2*l<beta
    t=a.definite(Z,l)+b.definite(l,beta-l)+c.definite(beta-l,beta)
    S=(W*d**2).definite(l,beta)/2
    one=l*S**2/3
    two=((Wlo*D)**2).definite(l,beta)
    assert O< (t+one)/two < Q(9,5)
    return t+one,one,t,two
def parameters(A):
    # l, alpha, nonconstant modes, C, quadratic-to-quartic coeffs,
    # linear/quadratic gauge exponents, point for the supporting lines
    return list(map(Q,(
        '.0053 .6154 .3772 -.0300 .0009 .499 1.54 -1.35 .81 -3 2.90 -6.4 5.5 .028'
        if A else
        '.0098 .6500 .3727 -.0293 .0006 .570 1.26 -1.34 1.08 -3 2.90 -6.6 5.5 .0365'
    ).split()))

def budget(A):
    l,al,c1,c2,c3,C,s2,s3,s4,a,b,c,e,r=parameters(A)
    beta=min(C,H)
    assert C<Q(4,7) and (C<H)==A and 1-l>C
    assert s2+s3+s4==1 and 4*2*s2*12*s4>(6*s3)**2 and s2>0
    Dout,alpha=geometry(l,al,[O,c1,c2,c3])
    y=(X-l)/(C-l)
    B=1-s2*y**2-s3*y**3-s4*y**4
    d=-B.der()
    assert B(l)==1 and B(C)==0 and d(l)==0
    D=(d*d).from0(l)
    q2=(5*l/6+((B+(1-X)*d)**2+d**2*(l*l/6)).definite(l,C))*alpha**2*l**2
    q=root(q2)
    W1,_,I1=expbounds(a,b,H+l)
    W2,Wlo,I2=expbounds(c,e,beta+l)
    L1=alpha*(X*W1).definite(Z,H)
    L2=alpha*(D*W2).definite(l,beta)
    # With both-short products in the first channel
    cuts=sorted(set(x for x in (Z,H+l,1-C,1+l-C,1-l,O) if 0<=x<=H+l))
    V1=Z
    for z,t in zip(cuts,cuts[1:]):
        mid=(z+t)/2
        val=lambda u:density_antiderivative(D,l,C,u,mid)
        V1+=(I1*(val(1+l-X)-val(1-X))).definite(z,t)
    V1*=alpha
    V2=alpha*( (I2*((1+l-X)**2-(1-X)**2)).definite(l,H)
              +(I2*((1+l-X)**2-pol(H**2))).definite(H,beta+l) )/2
    assert beta+l>=H
    p1=((W1*X)**2).definite(Z,H)
    p2,atom,main,two=AC(W2,Wlo,D,d,l,beta)
    K1=root((alpha*l)**2*p1)
    K2=root((alpha*l)**2*p2)
    delta=l+H-beta
    B3=rnd(alpha*pi.hi*delta**2/8*root(D(min(H+l,C))*(H+delta)))
    lambdas=[rnd(L1),rnd(L2)]
    vs=[rnd(V1),rnd(V2)]
    ks=[K1,K2]
    co,sl=Z,Z
    for la,v,k in zip(lambdas,vs,ks):
        assert 0<k and 0<la and 0<v
        den=root(v*(la*r*r+k*r),False)
        assert den>0
        co+=rnd(v*k*r/(2*den))
        sl+=rnd(v*(la*r+k/2)/den)
    total=2*(q+sl)**2+4*(co+B3)
    lower=2-Dout-total
    polar=2-Dout-4*B3-2*(q+sum(root(v*la) for v,la in zip(vs,lambdas)))**2-2*sum(k*root(v/la) for k,v,la in zip(ks,vs,lambdas))
    # The last line takes the rounded-up lambdas as the clipping levels squared.
    print('CASE',('A' if A else 'B'))
    for key,val in zip('Dout alpha q lam1 lam2 V1 V2 K1 K2 B3 AC_one AC_both AC_mult intercept slope cost'.split(),
        [Dout,alpha,q,*lambdas,*vs,*ks,B3,atom,main,p2/two,co,sl,total]):
        print('  '+key+' <= '+dec(val))
    print('  two_reference >= '+dec(two,12,False))
    print('  polar_only >= '+dec(polar,12,False))
    print('  lower >= '+dec(lower,12,False))
    print('  exact lower',lower)
    if not A:print('  gap vs 1669159/2478195 >= '+dec(lower-R,12,False))
    return lower,polar
if __name__=='__main__':
    a,pa=budget(True)
    b,pb=budget(False)
    assert a>Q('.67302037') and b>Q('.67388236') and pb>Q('.67378403')>R
    print('PASS: two finite rational budgets')

