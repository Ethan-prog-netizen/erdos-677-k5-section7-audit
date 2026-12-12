"""Check an unconditional class-number-one certificate for the nonic field.

This checker has no number-field or class-group dependency. Witnesses are
integers in two local power bases. Their indices are integer resultants.
The required residue factors are computed by Frobenius gcds.
"""
import ast
from collections import Counter, defaultdict
from math import gcd, factorial, prod
from fractions import Fraction as Q
import sys
from flint import fmpz_poly as Poly, nmod_poly as Mod, fmpq, fmpq_mat, fmpz_mat
import sympy as sp

if not __debug__:
    raise RuntimeError("Do not disable assertions")
F=[603,1285,774,312,168,-14,-6,0,-3,1]
G=[-298,-2266,10150,-6852,-4798,-74,129,-37,-5,1]
d=40912
b=Poly([-498164,-723711,-214723,-196223,-8253,11035,-3373,4971,-1295])
f=Poly(F);g=Poly(G)
D=7684944336000000
def field():
    for p,shape in [(11,[3,6]),(13,[1,4,4])]:
        assert sorted(h.degree() for h,e in Mod(F,p).factor()[1] for i in range(e))==shape
    t=sp.Symbol('t')
    assert sp.Poly(sum(a*t**i for i,a in enumerate(F)),t).count_roots(-sp.oo,sp.oo)==3
    assert sum((b**i)*int(c)*d**(9-i) for i,c in enumerate(G)) % f==0
    A=f.resultant(f.derivative())
    B=g.resultant(g.derivative())
    assert A==-2**40*3**4*5**6*181**3*2557**2
    assert gcd(A,B)==D
    assert d==16*2557
    assert (Q(400,314)**3*factorial(9)/9**9)**2 * D < 170000**2
    # If P is over p at a repeated residue factor h, then v_P(p)
    # is at least the multiplicity of h. Check the exact unit test.
    for poly,p in [(G,2),(F,3),(F,5),(F,181)]:
        factors=Mod(poly,p).factor()[1]
        lift=prod(Poly([int(a) for a in h.coeffs()])**int(e) for h,e in factors)
        diff=Poly(poly)-lift
        assert all(a%p==0 for a in diff.coeffs())
        q=Mod([int(a)//p for a in diff.coeffs()],p)
        for h,e in factors:
            if e>1:assert q%h!=0
    assert gcd(B,2557)==1
    cols=[b**j%f for j in range(9)]
    mat=fmpq_mat([[fmpq(cols[j][i],d**j) for j in range(9)] for i in range(9)])
    print('field, signature, power bases, repeated factors, Minkowski bound PASS')
    return mat.inv()/d

def sieve(n):
    good=bytearray([1])*(n+1)
    for p in range(2,n+1):
        if good[p]:
            yield p
            for j in range(p*p,n+1,p):good[j]=0

def read(path,T):
    records=defaultdict(list)
    count=peak=0
    with open(path) as file:
        for line in file:
            p,e,w=line.split(' ',2)
            if p=='PASS':
                assert count==int(e) and peak==int(w)
                assert file.read()==''
                break
            p,e=int(p),int(e)
            c=ast.literal_eval(w)
            assert len(c)==9 and all(type(z)==int for z in c)
            assert 1<=e<=9 and 2<=p and p**e<=170000
            # At primes not dividing d this is already integral. For all
            # primes dividing d express the element in the other power basis.
            col,den=(T*fmpz_mat([[x] for x in c])).numer_denom()
            assert gcd(d,den)==1
            assert abs(f.resultant(Poly(c)))==p**e*d**9
            nums=[int(col[i,0]) for i in range(9)] if p in (2,2557) else c
            records[p,e].append(nums)
            count+=1;peak=max(peak,max(map(abs,c)))
        else:raise AssertionError("missing terminator")
    return records

def verify(path):
    records=read(path,field())
    counts=Counter()
    n=0
    for p in sieve(170000):
        n+=1
        H=Mod(G if p in (2,2557) else F,p)
        x=Mod([0,1],p)
        z=x;done=Mod([1],p)
        e=1
        while p**e<=170000:
            z=pow(z,p,H)
            W=H.gcd(z-x)
            new=W//W.gcd(done)
            done*=new
            for c in records.pop((p,e),[]):
                factor=new.gcd(Mod(c,p))
                assert factor.degree()==e
                new=new//factor
                counts[e]+=1
            assert new.degree()==0, (p,e,new)
            e+=1
    assert not records
    print(n,'rational primes, generators by residue degree',dict(sorted(counts.items())))
    print(sum(counts.values()),'principal prime ideals, no class-number assumption PASS')

if __name__=='__main__':
    verify(sys.argv[1])
