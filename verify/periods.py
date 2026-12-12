"""Genus two: independent real-period and generator-logarithm certificates.

Uses vertical arcs, beta moments, and a posteriori differential residuals.
The lattice files from Julsgaard are optional comparison data, never inputs
to the integration. Run 'python -B verify/periods.py --help'.
"""
import argparse
from fractions import Fraction as F
from pathlib import Path
import sys,math
from flint import fmpz,arb,acb,acb_poly,fmpz_mat,ctx

if not __debug__: raise RuntimeError("assertions required")
if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(0)
# a, b, t values on the positive affine sheet, lattice scale bits,
# Lower GS exponents reported in the manuscript. A different LLL basis
# is accepted only if it proves at least these same inequalities.
data={
 "two":(1,2,[-4,F(-16,5),-1],10000,2856),
 "three_halves":(2,3,[-21,F(-31,10),F(-23,10),F(-5,4)],15424,3855),
 "four":(1,4,[1,F(-38,5),F(-34,5),-1],15104,3775),
 "six":(1,6,[F(-56,5),-11,F(-52,5),F(-16,9),F(-10,7)],21664,4814),
 "twelve":(1,12,[-22,F(-106,5),F(-20,11),F(-34,21),-1],22464,4991)}
def real(x):
    if isinstance(x,F):return arb(x.numerator)/x.denominator
    return arb(x)
def floor(x):
    j=x.mid().floor().unique_fmpz()
    assert j is not None
    return j
def poly(p,t):
    z=0
    for a in reversed(p):z=z*t+a
    return z
def shift(p,t,d):
    return [d**i*sum(math.comb(j,i)*p[j]*t**(j-i)
                     for j in range(i,len(p))) for i in range(len(p))]
def mul(p,q):
    c=[0]*(len(p)+len(q)-1)
    for i,v in enumerate(p):
        for j,w in enumerate(q):c[i+j]+=v*w
    return c
def plus(x,y):
    return x[0]+y[0],x[1]+y[1]
def times(c,x):
    return c*x[0],c*x[1]
def sub(x,y):
    return x[0]-y[0],x[1]-y[1]

def series(q,mode):
    # Q(0)=1. On the integration ray Q has no zero and |Q|>=1/256.
    global pieces,longest
    pieces+=1
    assert q[0]==1 and 2<=len(q)<=7
    if mode=='V':
        for i in range(128):
            t=acb(0,arb(2*i+1,1)/256)
            assert abs(poly(q,t))>arb(1)/256
    else:
        assert sum(abs(real(v)) for v in q[1:])<real(F(255,256))
    # Use small integer coefficients whenever the actual path permits.
    if all(isinstance(v,(int,F)) for v in q):
        div=math.lcm(*(v.denominator for v in q))
        z=[fmpz(int(v*div)) for v in q]
    else:
        z=[S]+[floor(real(x)*S) for x in q[1:]]
        assert all(abs(v*S-w)<1024 for v,w in zip(q,z))
    d=len(q)-1
    assert z[0]>0 and sum(map(abs,z))<2**18*z[0]
    a=[S]; mass=S
    # The exact divmod proves |2n q0 a_n + sum (2n-j) qj a_(n-j)| < 2n q0.
    for n in range(1,2**18):
        u=-sum(((2*n-j)*z[j]*a[n-j] for j in range(1,min(n,d)+1)),fmpz(0))
        w,v=divmod(u,2*n*z[0])
        assert 0<=v<2*n*z[0]
        a.append(w);mass+=abs(w)
        if abs(w)<32 and n>=d and max(map(abs,a[-d:]))<32:break
    else:raise ArithmeticError("degree exhausted")
    assert mass<2**64*S
    longest=max(longest,n)
    # Integrate a/S and t*a/S, or their required parity parts for t=i*v.
    # Integer roundings cost less than (n+2) units per coordinate.
    if mode=='V':
        v=w=fmpz(0)
        for i in range(n//2,-1,-1):
            v=(2*i+2)*v//(2*i+3)
            w=(2*i+2)*w//(2*i+3)
            if 2*i+1<=n:v+=a[2*i+1] if i%2 else -a[2*i+1]
            w+=-a[2*i] if i%2 else a[2*i]
    elif mode=='B':
        v=w=fmpz(0)
        for i in range(n,-1,-1):
            v=a[i]+(2*i+2)*v//(2*i+3)
            w=a[i]+(2*i+4)*w//(2*i+5)
        v*=2;w=4*w//3
    else:
        assert mode=='R'
        v=sum((2*a[i]//(i+1) for i in range(0,n+1,2)),fmpz(0))
        w=sum((2*a[i]//(i+2) for i in range(1,n+1,2)),fmpz(0))
    return arb(v,2**128)/S,arb(w,2**128)/S

def ordinary(f,l,r):
    # Integral from l to r, positive square root, no branch point.
    c=(l+r)/2
    h=(r-l)/2
    a=shift(f,c,h)
    if not real(a[0])>0:raise ArithmeticError("invalid real segment")
    q=[1]+[v/a[0] for v in a[1:]]
    if not sum(abs(real(v)) for v in q[1:])<real(F(3,4)):
        return plus(ordinary(f,l,c),ordinary(f,c,r))
    v,w=series(q,'R')
    return times(real(h)/real(a[0]).sqrt(),(v,real(c)*v+real(h)*w))

def branch(f,c,r):
    # End exactly at a simple real root. Strip off (1-t) analytically.
    h=r-c
    p=shift(f,real(c),h)
    assert p[0]>0 and sum(p).contains(0)
    q=[1]+[sum(p[:i+1])/p[0] for i in range(1,len(p)-1)]
    v,w=series(q,'B')
    return times(h/p[0].sqrt(),(v,real(c)*v+h*w))

def vertical(a,roots,j):
    # t=c+i*d*u. Factor out d^2(1-u^2) before expanding the quartic.
    c=roots[j].real;d=roots[j].imag
    assert d>0
    p=[9*a*a]
    for l,r in enumerate(roots):
        if l not in (j-1,j):p=mul(p,[c-r,d])
    assert all(v.imag.contains(0) for v in p)
    p=[v.real for v in p]
    assert p[0]>0
    v,w=series([1]+[b/p[0] for b in p[1:]],'V')
    return times(1/p[0].sqrt(),(v,c*v-d*w))

def integrals(name,bits):
    a,b,slopes,_,_=data[name]
    f=[9*b*b,16*a*b,0,-50*a*b,0,16*a*b,9*a*a]
    alpha=(arb(b)/a).root(5)
    assert 5*(a*alpha**3-b)<0
    for x in slopes:
        z=F(poly(f,F(x)))
        assert z>0 and math.isqrt(z.numerator)**2==z.numerator and math.isqrt(z.denominator)**2==z.denominator
    raw=acb_poly(f).roots(tol=arb(2)**(-bits-285),maxprec=2*ctx.prec)
    # Sort real roots first, then conjugate pairs from left to right.
    # Conjugation: a disk meeting the real line can cover a nonreal
    # root only if its conjugate also meets a second isolating disk.
    for v in raw:
        if v.imag.contains(0):assert sum(v.conjugate().overlaps(w) for w in raw)==1
    realroots=sorted([acb(r.real) for r in raw if r.imag.contains(0)],key=lambda r:float(r.real))
    upper=sorted([r for r in raw if r.imag>0],key=lambda r:float(r.real))
    roots=realroots+[s for r in upper for s in (r.conjugate(),r)]
    assert len(raw)==len(roots)==6 and len(realroots)==(2 if b>=4*a else 0)
    assert all(sum(v.overlaps(t) for t in raw)==1 for v in roots)
    assert all(not v.overlaps(w) for i,v in enumerate(roots) for w in roots[:i])
    assert roots[1].real<roots[3].real<roots[5].real
    if realroots:assert roots[0].real<roots[1].real<0
    # For the exact endpoints (real roots, conjugate midpoints and cusp)
    # only a short final segment is nonrational.
    jobs=[('Q',alpha)]
    for j in range(len(realroots)+1,6,2):jobs.append((j,roots[j].real))
    grid=set(map(F,slopes))|{F(0)}
    nearby={}
    for key,t in jobs:
        nearby[key]=F(int(floor(t*1024)),1024)
        grid.add(nearby[key])
    if realroots:
        left,right=realroots[0].real,realroots[1].real
        l=F(int(floor(left*1024))-1,1024)
        r=F(int(floor(right*1024))+2,1024)
        assert real(l)<left and real(r)>right
        grid.update((l,r))
    edge=64
    grid.update((F(-edge),F(edge)))
    assert min(grid)==-edge and max(grid)==edge
    # Integrate the tails with u=1/t, accounting for the sign of t^3.
    def tail(side):
        u,v=ordinary(f[::-1],F(0),F(side,edge))
        return v,u
    U=tail(-1)
    loc={F(-edge):U}
    for x,y in zip(sorted(grid),sorted(grid)[1:]):
        if realroots and x==l:
            assert y==r
            loc[y]=(arb(0),arb(0))
        else:loc[y]=plus(loc[x],ordinary(f,x,y))
    R=plus(loc[F(edge)],tail(1))
    points={}
    for key,t in jobs:
        x=nearby[key]
        points[key]=plus(loc[x],ordinary(f,real(x),t))
    ends={j:plus(points[j],vertical(a,roots,j)) for j in (1,3,5) if j>=len(realroots)}
    if realroots:
        L=plus(loc[l],branch(f,real(l),left))
        B=plus(loc[r],branch(f,real(r),right))
        ends[1]=B
        logs=[sub(loc[F(t)],times(2,L) if F(t)<=l else R) for t in slopes]
        logs+=[times(2,sub(B,R)),sub(sub(times(2,B),R),points['Q'])]
    else:
        logs=[sub(loc[F(t)],R) for t in slopes]
        logs+=[times(-1,R),times(-1,points['Q'])]
    p=times(2,sub(ends[3],ends[1]));q=times(2,sub(ends[5],ends[3]))
    det=p[0]*q[1]-p[1]*q[0]
    for g in logs+[p,q]:assert max(map(abs,g))<512
    for g in [p,q]:assert (abs(g[0])+abs(g[1]))/abs(det)<16
    print(name,'segments',pieces,'max order',longest,'P',*(float(x) for x in p),'Q',*(float(x) for x in q),flush=True)
    return [((x*q[1]-y*q[0])/det,(p[0]*y-p[1]*x)/det) for x,y in logs]

def solve(name,args):
    global S,pieces,longest
    a,b,slopes,scale,gs=data[name]
    bits=args.bits or scale
    S=fmpz(1)<<(bits+200); ctx.prec=bits+400
    pieces=longest=0
    values=integrals(name,bits)
    assert all(z.rad()<arb(2)**(-bits-20) for pair in values for z in pair)
    T=fmpz(1)<<bits
    floors=[[int(floor(T*x)) for x in pair] for pair in values]
    for pair,ints in zip(values,floors):
        assert all(o<=v*T<o+1 for v,o in zip(pair,ints))
    n=len(values);dim=n+2
    rows=[[int(i==j) for j in range(n)]+r for i,r in enumerate(floors)]
    rows+=[[0]*n+[int(T),0],[0]*n+[0,int(T)]]
    if args.compare:
        s=(args.compare/(name+'.gp')).read_text().strip()
        assert s.startswith('lattice_rows=[') and s.endswith('];')
        old=[list(map(int,r.split(','))) for r in s[14:-2].split(';')]
        assert len(old)==dim and all(len(r)==dim for r in old)
        assert old[-2:]==[[0]*n+[2**scale,0],[0]*n+[0,2**scale]]
        assert all(old[i][:n]==rows[i][:n] for i in range(n)) and bits<=scale
        for j in range(2):
            match=[sign for sign in (1,-1) if all(
                (old[i][n+j] if sign==1 else -old[i][n+j]-1)//(2**(scale-bits))==floors[i][j]
                for i in range(n))]
            if not match:
                for i in range(n):
                    print(i,j,float(values[i][j]),float(F(old[i][n+j],2**scale)))
            assert len(match)==1
            print("floor comparison column",j,"orientation",match[0],"bits",bits,flush=True)
    if args.out:
        with (args.out/(name+'-real.gp')).open("w") as fh:
            print('lattice_rows=['+';'.join(','.join(map(str,r)) for r in rows)+'];',file=fh)
    if bits==scale:
        B=fmpz_mat(rows)
        R,T0=B.lll(transform=True)
        assert abs(T0.det())==1 and R==T0*B
        G=R*R.transpose()
        prev=fmpz(1);m=2*bits
        for i in range(1,dim+1):
            v=fmpz_mat([[G[r,c] for c in range(i)] for r in range(i)]).det()
            assert v>=prev<<(2*gs)
            m=min(m,((v//prev).bit_length()-1)//2);prev=v
        assert prev==T**4
        print("independent lattice",dim,"minimum GS exponent",m)
    print(name,'precision',bits,'PASS',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--ratio',choices=list(data))
    p.add_argument('--bits',type=int)
    p.add_argument('--compare',type=Path)
    p.add_argument('--out',type=Path)
    args=p.parse_args()
    for r in ([args.ratio] if args.ratio else data):solve(r,args)
