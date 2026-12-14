"""Exact symbolic and PARI checks for the large-torsion families."""
from argparse import ArgumentParser
from json import loads
from math import gcd, lcm
from subprocess import run

from sympy import Rational, expand, factor, resultant, symbols, totient

u, v = symbols("u v")
a1 = u**4 + 2*u**3*v - 2*u*u*v*v + 2*u*v**3 - v**4
a2 = v*u*u*(u-v)*(u*u+v*v)*(u*u-u*v+v*v)
a3 = a2*u**3*(u+v)
b2 = a1**2 + 4*a2
b4 = a1*a3
b6 = a3**2
b8 = a2*a3**2
c4 = b2**2-24*b4
disc = u**12*v**12*(u-v)**6*(u+v)**2*(u*u+v*v)**3*(u*u-4*u*v+v*v)*(u*u-u*v+v*v)**4


def symbolic_checks():
    assert expand(-b2**2*b8 - 8*b4**3 - 27*b6**2 + 9*b2*b4*b6 - disc) == 0
    forms = [u, u-v, u+v, u*u+v*v, u*u-4*u*v+v*v, u*u-u*v+v*v]
    expected = [1, 2**4, 2**4*3**2, 2**8, 2**8*3**4, 3**4]
    for f, z in zip(forms, expected):
        assert abs(resultant(f.subs(v, 1), c4.subs(v, 1), u)) == z
    assert c4.subs({u: 1, v: 0}) == 1
    assert c4.subs({u: 0, v: 1}) == 1

    x, y = symbols("x y")
    U, V = 2*x*(x-y), y*(2*x-y)
    assert expand(U*U+V*V-(2*x*x-2*x*y+y*y)**2) == 0
    s = u
    L = s**3*(s+1)
    b = factor(-a2.subs(v, 1)/L**2)
    c = factor(1-a1.subs(v, 1)/L)
    assert factor(b-c*c-c-(s-1)**3*(s*s-s+1)/(s**6*(s+1)**2)) == 0
    slope = factor(-(b*c + b-2*c*c-c)/(b-c*c-c))
    six_x = factor(slope**2+(1-c)*slope+b-2*c)
    six_y = factor(-(slope+1-c)*six_x-(b-c-slope*c)+b)
    assert factor(2*six_y+(1-c)*six_x-b) == 0


def construct(a, c, n):
    x, y = a**n, c**n
    U, V = 2*x*(x-y), y*(2*x-y)
    d = gcd(U, V)
    return -U//d, -V//d


def coefficients(uu, vv):
    coeff_12 = [int(f.subs({u: uu, v: vv})) for f in (a1, a2, a3)] + [0, 0]
    L, M = uu**2-vv**2, 2*uu*vv
    coeff_8 = [1, int(Rational(L**4+M**4-1, 4)), 0, int(Rational(L**4*M**4, 16)), 0]
    return coeff_12, coeff_8


def radical(k):
    ans, p = 1, 2
    while p*p <= k:
        if k % p == 0:
            ans *= p
            while k % p == 0:
                k //= p
        p += 1
    return ans*k


def divides_prime_support(k, multiple):
    k = abs(k)
    while k > 1:
        common = gcd(k, multiple)
        if common == 1:
            return False
        k //= common
    return True


def numerical_checks():
    checked = 0
    commands, expected = [], []
    specs = [(4, 15), (lcm(2, int(totient(25))), 2)]
    for n, limit in specs:
        for c in range(2, limit+1):
            for a in range(1, c//2+1):
                if gcd(a, c) != 1:
                    continue
                uu, vv = construct(a, c, n)
                assert 0 < 7*uu < vv and gcd(uu, vv) == 1
                for name, cs in zip((12, 8), coefficients(uu, vv)):
                    local_primes = [2, 3] if n == 4 else [2, 3, 5]
                    expr = ",".join(
                        f"[elllocalred(E,{p})[1],elllocalred(E,{p})[4]]"
                        for p in local_primes
                    )
                    commands.append(
                        f"E=ellinit({cs});print([elltors(E)[2],{expr},gcd(E.c4,E.disc)]);"
                    )
                    expected.append((name, local_primes))

                    x, y = a**n, c**n
                    U, V = 2*x*(x-y), y*(2*x-y)
                    q = 2*x*x-2*x*y+y*y
                    left = (U-V)*(U+V)
                    if name == 12:
                        G = uu*vv*(uu-vv)*(uu+vv)*(uu*uu+vv*vv)*(uu*uu-4*uu*vv+vv*vv)*(uu*uu-uu*vv+vv*vv)
                        tail = (U*U-4*U*V+V*V)*(U*U-U*V+V*V)
                    else:
                        G = uu*vv*(uu-vv)*(uu+vv)*(uu*uu+vv*vv)*(uu*uu-2*uu*vv-vv*vv)*(uu*uu+2*uu*vv-vv*vv)
                        tail = (U*U-2*U*V-V*V)*(U*U+2*U*V-V*V)
                    multiple = 2*radical(a*(c-a)*c)*((y-x)//(c-a))*(2*x-y)*left*q*tail
                    assert divides_prime_support(G, multiple)
                    checked += 1
    result = run(["gp", "-fq"], input="\n".join(commands), capture_output=True,
                 text=True, check=True, timeout=60)
    assert not result.stderr, result.stderr
    lines = result.stdout.splitlines()
    assert len(lines) == len(expected)
    for line, (name, primes) in zip(lines, expected):
        torsion, *local, common = loads(line)
        assert torsion == ([12] if name == 12 else [8, 2])
        assert common == 1
        for p, (conductor_exponent, number) in zip(primes, local):
            assert conductor_exponent == 1
            assert number % name == 0 and number >= name*(2 if p == 5 else 1)
    print(f"Verified exact torsion, reduction and conductor-support bounds for {checked} curves.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--symbolic-only", action="store_true", help="Run the symbolic checks without PARI/GP.")
    options = parser.parse_args()
    symbolic_checks()
    print("Discriminant, resultants, quadratic substitution and doubling identities verified.")
    if not options.symbolic_only:
        numerical_checks()
