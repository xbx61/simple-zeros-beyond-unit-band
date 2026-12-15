"""Second implementation, independent Gauss quadrature. Optional numpy.
Diagnostic only. No constants imported from the rational code.
"""
import numpy as np
from numpy import sin,cos,pi,sqrt,exp,maximum,minimum
from numpy.polynomial.legendre import leggauss
def calc(A,n):
    pt,ww=leggauss(n)
    def quad(fun,left,right):
        y=(right-left)/2
        t=(left+right)/2
        return sum(w*fun(t+x*y) for w,x in zip(ww,pt))*y
    def nodes(a,b):
        return (a+b)/2+pt*((b-a)/2),ww*((b-a)/2)
    if A:
        l,alpha,c,C,s,cw,r=.0053,.6154,[.3772,-.03,.0009],.499,[1.54,-1.35,.81],6.4,.028
    else:
        l,alpha,c,C,s,cw,r=.0098,.65,[.3727,-.0293,.0006],.57,[1.26,-1.34,1.08],6.6,.0365
    t=min(.5,C)
    m=(1-l)/2
    def g(x):return 1+sum(val*cos((i+1)*pi*x/(2*m)) for i,val in enumerate(c))
    M=quad(g,-m,m)
    norm=M+2*l*alpha
    al=alpha/norm
    sq=quad(lambda x:g(x)**2,-m,m)+2*l*alpha**2
    def tri(func,a,b):
        def inner(x):
            y=(x-a)[:,None]*(pt+1)/2+a
            return func(x)*(x-a)*(((x[:,None]-y)*func(y))@ww)
        x,w=nodes(a,b)
        return w@inner(x)
    D0=(sq+tri(g,-m,m)+2*tri(lambda x:alpha+0*x,m,m+l)+
        4*alpha*quad(lambda x:quad(lambda y:(y-x)*g(x),m,m+l),-m,m))/(norm**2)
    def poly(x,i=0):
        p=(x-l)/(C-l)
        if not i:return 1-sum(s[j]*p**(j+2) for j in range(3))
        return sum(s[j]*p**(j+2-i)*(j+2)*(1 if i==1 else j+1) for j in range(3))/(C-l)**i
    def D(x):return quad(lambda v:poly(v,1)**2,l,minimum(C,maximum(x,l)))
    def H(x):return quad(lambda v:(x-v)*poly(v,2)**2,l,maximum(x,l))
    # Direct average over the triangular difference distribution.
    def qsq(y):
        return (l-abs(y))*(l-max(0,y)+quad(lambda x:(poly(x)+(1+y-x)*poly(x,1))**2,l,C))
    q=al*sqrt(quad(qsq,-l,0)+quad(qsq,0,l))
    w=lambda x:exp(-6*x+5.8*x*x)
    W=lambda x:exp(-2*cw*x+11*x*x)
    lam1=al*quad(lambda u:w(u)*u,0,.5)
    lam2=al*quad(lambda u:W(u)*D(u),l,t)
    def V1(z):
        low=1-z
        high=1+l-z
        mid=minimum(high,maximum(low,C))
        return (quad(D,low,mid)+(high-mid)*D(C))/w(z)
    cuts=sorted({0,.5+l,min(1-C,.5+l),min(1+l-C,.5+l)})
    v1=al*sum(quad(V1,a,b) for a,b in zip(cuts,cuts[1:]))
    def V2(z):
        return quad(lambda u:u,max(.5,1-z),1+l-z)/W(z)
    v2=al*(quad(V2,l,.5)+quad(V2,.5,t+l))
    k1=al*l*sqrt(quad(lambda x:(x*w(x))**2,0,.5))
    def row(u):
        # Gauss integration of the rectangle using the second primitive.
        # Subdivide at the moving join before integrating.
        v=u[:,None]
        def sub(a,b):
            z=a+(b-a)*(pt+1)/2
            return (b-a)[:,0]*((W(z)*(H(z)-H(v)-H(z-v)))@ww)/2
        a=maximum(v,l)
        mid=minimum(t,v+l)
        return (W(u)*D(u)+sub(a,mid)+sub(mid,t+0*v))**2
    main=sum(row(x)@wt for x,wt in [nodes(0,l),nodes(l,t-l),nodes(t-l,t)])
    atom=l*quad(lambda u:W(u)*poly(u,1)**2,l,t)**2/12
    ac=(main+atom)/quad(lambda u:(W(u)*D(u))**2,l,t)
    k2=al*l*sqrt(main+atom)
    width=l+.5-t
    b3=al*pi/8*width**2*sqrt(D(.5+l)*(.5+width))
    h=lambda x:sqrt(v1*(lam1*x*x+k1*x))+sqrt(v2*(lam2*x*x+k2*x))
    slope=np.imag(h(r+1e-17j))/1e-17
    intercept=h(r)-r*slope
    result=2-D0-4*(intercept+b3)-2*(q+slope)**2
    polar=2-D0-4*b3-2*(q+sqrt(v1*lam1)+sqrt(v2*lam2))**2-2*(k1*sqrt(v1/lam1)+k2*sqrt(v2/lam2))
    return np.array([D0,al,q,lam1,lam2,v1,v2,k1,k2,b3,ac,polar,result])
if __name__=="__main__":
    for A in [True,False]:
        m=calc(A,24)
        p=calc(A,48)
        print('A' if A else 'B','24/48 max spread',max(abs(m-p)))
        print('Dout alpha q lam1 lam2 V1 V2 K1 K2 B3 AC polar lower')
        print(' '.join('%.13f'%x for x in p))
        assert max(abs(m-p))<1e-11
        assert abs(p[-1]-(.673020372852 if A else .673882367758))<2e-12
        assert abs(p[-2]-(.672987434756 if A else .673784031606))<2e-12
        assert abs(p[-3]-(1.665031323400 if A else 1.773064520821))<2e-12
    print('PASS optional independent floating checks')

