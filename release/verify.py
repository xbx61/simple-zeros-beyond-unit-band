"""Verify the archive, rational certificate, and a separate rounded data path.
Requires only the Python 3.9+ standard library. No floating point arithmetic.
The analytic proof in the manuscript is outside the scope of this program.
"""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
from math import isqrt
from subprocess import check_output
import ast
import sys

if not __debug__:
    raise RuntimeError("Use python3 verify.py with assertions enabled")
base=Path(__file__).resolve().parent
def hashes():
    files=set()
    for line in (base/'SHA256SUMS').read_text(encoding='utf8').splitlines():
        h,name=line.split('  ',1)
        assert name!='SHA256SUMS' and name not in files
        f=base/name
        assert f.resolve().is_relative_to(base) and f.is_file() and not f.is_symlink()
        assert sha256(f.read_bytes()).hexdigest()==h,name
        files.add(name)
    actual={p.relative_to(base).as_posix() for p in base.rglob('*')
            if p.is_file() and p.name!='SHA256SUMS' and '__pycache__' not in p.parts}
    assert files==actual,(files^actual)
    print('PASS hashes and nonself manifest',len(files))
def parse():
    for file in ['cert_geo815g.py','verify.py']:
        t=ast.parse((base/file).read_text(encoding='utf8'))
        assert all(not(isinstance(x,ast.Constant) and type(x.value) in (float,complex))
                   for x in ast.walk(t))
    out=check_output([sys.executable,'-B','-I',str(base/'cert_geo815g.py')],text=True)
    assert out==(base/'exact.log').read_text(encoding='utf8')
    data={}
    for line in out.splitlines():
        if line.startswith('CASE '):
            current=data[line[-1]]={}
        elif ' <= ' in line or ' >= ' in line:
            key,v=line.strip().rsplit(' ',1)
            current[key[:-3]]=F(v)
        elif 'exact lower ' in line:
            current['fraction']=F(line.split()[-1])
    print('PASS deterministic exact output, integer/rational source')
    paper=(base/'simple_zeros_beyond_unit_band.md').read_text(encoding='utf-8')
    tab=paper.split('| Quantity | A | B |')[1].split('\n\n')[0]
    rows=[r.strip('|').split('|') for r in tab.strip().splitlines()[1:]]
    keys='Dout alpha q lam1 lam2 V1 V2 K1 K2 B3 AC_one AC_both two_reference AC_mult intercept slope cost polar_only lower'.split()
    assert len(rows)==len(keys)
    for key,row in zip(keys,rows):
        assert len(row)==3
        for i,t in enumerate('AB',1):
            assert F(row[i].strip())==data[t][key],(key,t)
    for t in 'AB':
        frac=data[t]['fraction']
        assert ('{%d}{%d}'%(frac.numerator,frac.denominator)) in paper
    print('PASS 38 manuscript entries and two exact fractions')
    return data
def sqrtlo(x):
    scale=10**22
    a=isqrt(x.numerator*scale**2//x.denominator)
    assert a*a*x.denominator<=x.numerator*scale**2<(a+1)**2*x.denominator
    return F(a,scale)
def sqrtup(x):return sqrtlo(x)+F(1,10**22)
def rounded(k,z):
    # Independent formulas using the rounded UP table. The root scale and
    # tangent computation do not use cert_geo815g's polynomial library.
    x=F('0.028') if k=='A' else F('0.0365')
    target=F('.67302037') if k=='A' else F('.67388236')
    gap=F(1669159,2478195)
    c,p=F(0),F(0)
    pol,tail=z['q'],4*z['B3']
    for i in '12':
        v,l,d=z['V'+i],z['lam'+i],z['K'+i]
        # Normalized tangent f(x)/x = sqrt(v*(l+d/x))
        t=sqrtlo(v*(l+d/x))
        a=v*(l+d/(2*x))/t
        b=v*d/(2*t)
        assert a>0 and b>0 and a*a>=l*v
        # Squaring gives a quadratic majorant nonnegative on the real axis.
        assert (2*a*b-v*d)**2<=4*b*b*(a*a-v*l)
        c+=a
        p+=b
        pol+=sqrtup(l*v)
        tail+=2*d*sqrtup(v/l)
    rhs=2-z['Dout']-4*(z['B3']+p)-2*(z['q']+c)**2
    rhs2=2-z['Dout']-tail-2*pol**2
    assert (z['AC_one']+z['AC_both'])*5<9*z['two_reference']
    assert target<rhs<=z['fraction'] and target<z['lower']<=z['fraction']
    assert abs(z['fraction']-z['lower'])<F('1e-12')
    if k=='B':
        assert rhs2>F('.67378403')>gap
        assert z['fraction']-gap>F('.000344167576')
    else:
        assert rhs2>F('.67298743')
    print('PASS rounded table',k,'lower (floor, 10^-10 units)',(rhs*10**10)//1,
          'polar',(rhs2*10**10)//1)
def coeffs():
    # Treat log p as the independent formal basis symbol indexed by p.
    # Work with arbitrary integer values for the sieve, b(1)=1.
    nmax=4096
    divs=[[] for _ in range(nmax+1)]
    for j in range(1,nmax+1):
        for n in range(j,nmax+1,j):divs[n].append(j)
    primes=[p for p in range(2,nmax+1) if len(divs[p])==2]
    b=[((i*61+17)%37)-11 for i in range(nmax+1)]
    b[1]=1
    mu=[1]*(nmax+1)
    pp={}
    for p in primes:
        for n in range(p,nmax+1,p):mu[n]*=-1
        for n in range(p*p,nmax+1,p*p):mu[n]=0
        j=p
        while j<=nmax:
            pp[j]=p
            j*=p
    f=[sum(mu[d]*b[d] for d in ds) for ds in divs]
    f[1]-=1
    assert not f[1]
    for x,y in [(32,32),(25,32),(1,7)]:
        count=[0]*4
        for n in range(1,nmax+1):
            terms={}
            for d in divs[n]:
                # Direct Q coefficient via factoring log(n/d).
                m=n//d
                for p in divs[m]:
                    if p in pp and pp[p]==p:
                        a=m
                        while a%p==0:
                            terms[p]=terms.get(p,0)-mu[d]*b[d]
                            a//=p
            for q in divs[n]:
                if q not in pp:continue
                m=n//q
                block=2*int(m>x)+int(q>y)
                count[block]+=int(bool(f[m]))
                p=pp[q]
                terms[p]=terms.get(p,0)+f[m]
            if n in pp:terms[pp[n]]=terms.get(pp[n],0)+1
            assert not any(terms.values()),(n,terms)
        if x!=1:assert min(count)>0
    print('PASS five-term divisor identity on 1..4096 including prime powers and equality at cutoffs')
def aux():
    l=F(3,25)
    a=F(1,2)-l
    u=F(45,100)
    i0=l*F(3,8)
    i1=l*l*F(9,88)
    # Set y=0.5-x. No quadrature or rounded pairing.
    positive=i0*(a**2-F(1,50)**2)/(2*u)
    negative=-((F(57,100)*i0+i1)*a*a/2+2*i0*a**3/3)/u**2
    assert positive==F(9,1250) and negative==F(-1321621,74250000)
    assert negative!=F('-.017800')
    for profile in ['.2641 .5198 .0196 .1965','.1516 .5108 -.1775 .5151']:
        c,d,e,f=map(F,profile.split())
        assert c>0 and c+d+e+f==1 and d>0 and (6*e)**2<4*2*d*12*f
    assert 8*63**100>64**100
    assert 25*32*8*64**2==26214400
    assert 10**24>100*162*64000*26214400**2
    for profile in ['.0053 .499 .2641 .5198 .0196 .1965 -5.1387 3.6432',
                    '.0098 .570 .1516 .5108 -.1775 .5151 -5.9124 4.2373']:
        ell,C,c,d,e,f,A,B=map(F,profile.split())
        assert c/(C-ell)>F(1,4)
        assert (c+2*d+3*e+4*f)/(C-ell-4*ell/100)<6
        assert 2*A*F('.21')>-3 and A+B/2<0 and B>0
        assert C-3*ell/100>F('.41')
        assert F('.109')+ell/16<F('.11') and F('.101')-ell/16>F('.1')
        assert F('.11')+ell+F('.09')<F('.21')
    print('PASS explicit old-profile lower multiplier >100 at epsilon = ell / 10^24')
    print('PASS inner-join jump signs and exact signed pairings',positive,negative)
if __name__=='__main__':
    hashes()
    for k,z in parse().items():rounded(k,z)
    coeffs()
    aux()
    print('PASS finite certificates only. Review Sections 2-5 and the separate appendix analytically.')

