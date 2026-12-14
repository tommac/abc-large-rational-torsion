"""Dependency-free, exact replay for the identities used by the two models.

For a homogeneous binary polynomial, its coefficients are determined by the
dehomogenization v=1. The polynomial degree bounds below apply after
subtraction, so the specified number of distinct evaluations forces each
difference to vanish identically. Rational identities are checked after
clearing denominators, with the degree bound described at the point of use.
The resultant calculations use the exact Sylvester determinant.
"""
from fractions import Fraction
from math import factorial

if not __debug__:
    raise SystemExit("Run without Python optimization so verification assertions are active.")


def coefficients12(u, v):
    a1 = u**4 + 2*u**3*v - 2*u**2*v**2 + 2*u*v**3 - v**4
    a2 = v*u**2*(u-v)*(u**2+v**2)*(u**2-u*v+v**2)
    return a1, a2, a2*u**3*(u+v), 0, 0


def invariants(model):
    a1, a2, a3, a4, a6 = model
    b2 = a1*a1 + 4*a2
    b4 = 2*a4 + a1*a3
    b6 = a3*a3 + 4*a6
    b8 = a1*a1*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3*a3 - a4*a4
    return b2*b2 - 24*b4, 9*b2*b4*b6 - b2*b2*b8 - 8*b4**3 - 27*b6*b6


def mul(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def interpolate(values):
    """Convert exact Newton forward differences to ascending power coefficients."""
    n = len(values)
    coef, base = [Fraction(0)]*n, [1]
    for k in range(n):
        for i, a in enumerate(base):
            coef[i] += Fraction(a*values[0], factorial(k))
        values = [b-a for a,b in zip(values, values[1:])]
        base = mul(base, [-k, 1])
    assert all(c.denominator == 1 for c in coef)
    return [int(c) for c in coef]


def determinant(a):
    """Bareiss elimination with row pivoting, operating over the integers."""
    sign, previous = 1, 1
    n = len(a)
    for k in range(n-1):
        if a[k][k] == 0:
            pivot_row = next((i for i in range(k+1,n) if a[i][k]), None)
            if pivot_row is None:
                return 0
            a[k], a[pivot_row] = a[pivot_row], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                value, remainder = divmod(pivot*a[i][j] - a[i][k]*a[k][j], previous)
                assert remainder == 0
                a[i][j] = value
            a[i][k] = 0
        previous = pivot
    return sign*a[-1][-1]


def resultant(f, g):
    f, g = list(reversed(f)), list(reversed(g))
    m, n = len(f)-1, len(g)-1
    rows = [[0]*i+f+[0]*(n-1-i) for i in range(n)]
    rows += [[0]*i+g+[0]*(m-1-i) for i in range(m)]
    return determinant(rows)


def binary_checks():
    # The two discriminant identities are homogeneous of degree 48.
    for u in range(49):
        v = 1
        _, disc12 = invariants(coefficients12(u,v))
        assert disc12 == (u**12*v**12*(u-v)**6*(u+v)**2*(u*u+v*v)**3
                          *(u*u-4*u*v+v*v)*(u*u-u*v+v*v)**4)
        L,M,W = u*u-v*v,2*u*v,u*u+v*v
        model = 1,Fraction(L**4+M**4-1,4),0,Fraction(L**4*M**4,16),0
        c4,disc = invariants(model)
        assert c4 == L**8-L**4*M**4+M**8
        assert disc == Fraction(L**8*M**8*(L**4-M**4)**2,256)
        assert disc == (u*v*(u-v)*(u+v))**8*W**4*(u*u-2*u*v-v*v)**2*(u*u+2*u*v-v*v)**2
        # The change of equation and tangent identities have x-degree at most 3.
        # Their coefficients have u-degree at most 24 at v=1.
        x0=L*L*M*M
        y0=x0*W*W
        r1,r2,r3=-L*M,L*W,M*W
        assert (r1*r1,r2*r2,r3*r3)==(x0,x0+L**4,x0+M**4)
        assert r1*r2*r3==-y0
        sigma=r1+r2+r3
        tau=r1*r2+r1*r3+r2*r3
        for x in range(4):
            cubic=lambda z:z*(z+L**4)*(z+M**4)
            assert cubic(x)-(W*W*x)**2==x*(x-x0)**2
            assert cubic(x)-(-y0-sigma*(x-x0))**2==(x-x0)*(x-x0-tau)**2
            for y in range(3):
                assert Fraction((8*y+4*x)**2-cubic(4*x),64) == y*y+x*y-x**3-model[1]*x*x-model[3]*x
        # Degree-four identity used in the radical calculation.
        U,V=2*u*(u-v),v*(2*u-v)
        assert U*U+V*V==(2*u*u-2*u*v+v*v)**2

    c4 = interpolate([invariants(coefficients12(i,1))[0] for i in range(17)])
    assert c4[0]==c4[-1]==1
    forms=([0,1],[-1,1],[1,1],[1,0,1],[1,-4,1],[1,-1,1])
    assert [abs(resultant(f,c4)) for f in forms]==[1,16,144,256,20736,81]


def tate_checks():
    # b and c each have numerator and denominator degrees at most 6.
    # The displayed doubling slope has degrees at most 24. The x- and
    # y-coordinate formulas for 6P then have degrees at most 66 and 120,
    # respectively, using common denominators. Even summing the cleared
    # denominators of the four terms in the negation check stays below 256.
    for s in range(2,259):
        scale=s**3*(s+1)
        b=Fraction(-(s-1)*(s*s+1)*(s*s-s+1),s**4*(s+1)**2)
        c=Fraction(-(s-1)*(s*s-s+1),scale)
        assert coefficients12(s,1)==((1-c)*scale,-b*scale**2,-b*scale**3,0,0)

        def add(point,slope,other):
            x1,y1=point
            x2,_=other
            x3=slope*slope+(1-c)*slope+b-x1-x2
            return x3,-(slope+1-c)*x3-(y1-slope*x1)+b
        twice=add((0,0),0,(0,0))
        thrice=add((0,0),c,twice)
        assert twice==(b,b*c) and thrice==(c,b-c)
        d=b-c*c-c
        assert d==Fraction((s-1)**3*(s*s-s+1),s**6*(s+1)**2)
        slope=-(b*c+b-2*c*c-c)/d
        x,y=add(thrice,slope,thrice)
        assert 2*y+(1-c)*x-b==0


if __name__=="__main__":
    binary_checks()
    tate_checks()
    print("Exact dependency-free replay passed: both models, symbolic identities, resultants and torsion calculations.")
    print("Scope: polynomial and rational identities. The general theorem is proved in the manuscript.")
