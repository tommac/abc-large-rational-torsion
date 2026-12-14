"""Exact symbolic and sampled PARI/GP checks for the large-torsion families."""
from argparse import ArgumentParser
from json import loads
from math import gcd, lcm
from subprocess import run

from sympy import Poly, Rational, expand, factor, resultant, symbols, totient

if not __debug__:
    raise SystemExit("Run without Python optimization so verification assertions are active.")

u, v = symbols("u v")
a1 = u**4 + 2*u**3*v - 2*u*u*v*v + 2*u*v**3 - v**4
a2 = v*u*u*(u-v)*(u*u+v*v)*(u*u-u*v+v*v)
a3 = a2*u**3*(u+v)
model_12 = a1, a2, a3, 0, 0
L, M, W = u*u-v*v, 2*u*v, u*u+v*v
model_8 = 1, (L**4+M**4-1)/4, 0, L**4*M**4/16, 0


def invariants(model):
    aa1, aa2, aa3, aa4, aa6 = model
    b2 = aa1**2 + 4*aa2
    b4 = 2*aa4 + aa1*aa3
    b6 = aa3**2 + 4*aa6
    b8 = aa1**2*aa6 + 4*aa2*aa6 - aa1*aa3*aa4 + aa2*aa3**2 - aa4**2
    return b2**2-24*b4, -b2**2*b8-8*b4**3-27*b6**2+9*b2*b4*b6


def symbolic_checks():
    c4, disc = invariants(model_12)
    factors_12 = (u**12*v**12*(u-v)**6*(u+v)**2*(u*u+v*v)**3
                  * (u*u-4*u*v+v*v)*(u*u-u*v+v*v)**4)
    assert expand(disc-factors_12) == 0
    forms = [u, u-v, u+v, u*u+v*v, u*u-4*u*v+v*v, u*u-u*v+v*v]
    expected = [1, 2**4, 2**4*3**2, 2**8, 2**8*3**4, 3**4]
    for f, z in zip(forms, expected):
        assert abs(resultant(f.subs(v, 1), c4.subs(v, 1), u)) == z
    assert c4.subs({u: 1, v: 0}) == c4.subs({u: 0, v: 1}) == 1

    x, y = symbols("x y")
    U, V = 2*x*(x-y), y*(2*x-y)
    Q = 2*x*x-2*x*y+y*y
    assert expand(U*U+V*V-Q**2) == 0
    common = (2*x-y)*(U-V)*(U+V)*Q
    residual_12 = common*(U*U-4*U*V+V*V)*(U*U-U*V+V*V)
    residual_8 = common*(U*U-2*U*V-V*V)*(U*U+2*U*V-V*V)
    assert all(Poly(f, x, y).total_degree() == 15 for f in (residual_12, residual_8))

    s = u
    scale = s**3*(s+1)
    b = -(s-1)*(s*s+1)*(s*s-s+1)/(s**4*(s+1)**2)
    c = -(s-1)*(s*s-s+1)/(s**3*(s+1))
    for coefficient, expected in zip(
        (a1, a2, a3), ((1-c)*scale, -b*scale**2, -b*scale**3)
    ):
        assert factor(coefficient.subs(v, 1)-expected) == 0
        degree = Poly(coefficient, u, v).total_degree()
        assert expand(coefficient-v**degree*coefficient.subs({u:u/v, v:1}, simultaneous=True)) == 0

    def add(point, slope, other):
        x1, y1 = point
        x2, _ = other
        x3 = slope**2+(1-c)*slope+b-x1-x2
        y3 = -(slope+1-c)*x3-(y1-slope*x1)+b
        return factor(x3), factor(y3)

    twice = add((0, 0), 0, (0, 0))
    thrice = add((0, 0), c, twice)
    for got, expected in zip(twice+thrice, (b, b*c, c, b-c)):
        assert factor(got-expected) == 0
    assert factor(b-c*c-c-(s-1)**3*(s*s-s+1)/(s**6*(s+1)**2)) == 0
    slope = factor(-(b*c+b-2*c*c-c)/(b-c*c-c))
    six_x, six_y = add(thrice, slope, thrice)
    assert factor(2*six_y+(1-c)*six_x-b) == 0

    c4_8, disc_8 = invariants(model_8)
    reduced_8 = (u*v*(u-v)*(u+v))**8 * W**4 * (u*u-2*u*v-v*v)**2 * (u*u+2*u*v-v*v)**2
    assert expand(c4_8-(L**8-L**4*M**4+M**8)) == 0
    assert expand(disc_8-Rational(1, 256)*L**8*M**8*(L**4-M**4)**2) == 0
    assert expand(disc_8-reduced_8) == 0

    def cubic(z):
        return z*(z+L**4)*(z+M**4)

    aa1, aa2, aa3, aa4, aa6 = model_8
    after_change = ((8*y+4*x)**2-cubic(4*x))/64
    integral_model = y**2+aa1*x*y+aa3*y-x**3-aa2*x*x-aa4*x-aa6
    assert expand(after_change-integral_model) == 0

    point_x, slope_8 = L**2*M**2, W**2
    point_y = point_x*slope_8
    assert expand(cubic(x)-(slope_8*x)**2-x*(x-point_x)**2) == 0
    roots = (-L*M, L*W, M*W)
    for difference, root in zip((point_x, point_x+L**4, point_x+M**4), roots):
        assert expand(difference-root**2) == 0
    assert expand(roots[0]*roots[1]*roots[2]+point_y) == 0
    sigma = sum(roots)
    r1, r2, r3 = roots
    tau = r1*r2+r1*r3+r2*r3
    assert expand(cubic(x)-(-point_y-sigma*(x-point_x))**2
                  -(x-point_x)*(x-point_x-tau)**2) == 0


def construct(a, c, n):
    x, y = a**n, c**n
    U, V = 2*x*(x-y), y*(2*x-y)
    d = gcd(U, V)
    return -U//d, -V//d


def coefficients(model, uu, vv):
    values = [Rational(f.subs({u: uu, v: vv})) if hasattr(f, "subs") else Rational(f)
              for f in model]
    if any(value.q != 1 for value in values):
        raise ArithmeticError(f"Non-integral model coefficients at {uu}/{vv}")
    return [int(value) for value in values]


def valuation(n, p):
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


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
    commands, expected = [], []
    specs = [(4, [2, 3]), (lcm(2, int(totient(25))), [2, 3, 5])]
    for n, local_primes in specs:
        triples = 0
        for c in range(2, 16):
            for a in range(1, c//2+1):
                if gcd(a, c) != 1:
                    continue
                triples += 1
                uu, vv = construct(a, c, n)
                assert 0 < 7*uu < vv and gcd(uu, vv) == 1
                D = uu*vv*(uu-vv)*(uu+vv)*(uu*uu+vv*vv)
                for name, model in [(12, model_12), (8, model_8)]:
                    cs = coefficients(model, uu, vv)
                    expr = ",".join(
                        f"[elllocalred(E,{p})[1],elllocalred(E,{p})[2],elllocalred(E,{p})[4]]"
                        for p in local_primes
                    )
                    commands.append(
                        f"E=ellinit({cs});print([elltors(E)[2],{expr},gcd(E.c4,E.disc)]);"
                    )
                    expected.append((name, [name*valuation(uu*vv, p) for p in local_primes]))
                    x, y = a**n, c**n
                    U, V = 2*x*(x-y), y*(2*x-y)
                    core = (2*x-y)*(U-V)*(U+V)*(2*x*x-2*x*y+y*y)
                    if name == 12:
                        G = D*(uu*uu-4*uu*vv+vv*vv)*(uu*uu-uu*vv+vv*vv)
                        tail = (U*U-4*U*V+V*V)*(U*U-U*V+V*V)
                    else:
                        G = D*(uu*uu-2*uu*vv-vv*vv)*(uu*uu+2*uu*vv-vv*vv)
                        tail = (U*U-2*U*V-V*V)*(U*U+2*U*V-V*V)
                    quotient, remainder = divmod(y-x, c-a)
                    assert remainder == 0
                    multiple = 2*radical(a*(c-a)*c)*quotient*core*tail
                    assert divides_prime_support(G, multiple)
        print(f"Sample grid n={n}: {triples} primitive inputs, {2*triples} models, primes {local_primes}.")
    result = run(["gp", "-fq"], input="\n".join(commands), capture_output=True,
                 text=True, check=True, timeout=60)
    assert not result.stderr, result.stderr
    lines = result.stdout.splitlines()
    assert len(lines) == len(expected)
    places = 0
    for line, (name, predicted) in zip(lines, expected):
        torsion, *local, common = loads(line)
        assert torsion == ([12] if name == 12 else [8, 2])
        assert common == 1
        assert len(local) == len(predicted)
        for (conductor, kodaira, tamagawa), number in zip(local, predicted):
            assert number >= 8
            assert (conductor, kodaira, tamagawa) == (1, number+4, number)
            places += 1
    print(f"Verified {len(lines)} model specializations and {places} split multiplicative places.")
    print("Scope: sampled arithmetic, not a machine proof of the general theorems.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--symbolic-only", action="store_true", help="Run the identities without PARI/GP.")
    options = parser.parse_args()
    symbolic_checks()
    print("Verified symbolic identities for both models, their torsion calculations and the radical substitution.")
    if not options.symbolic_only:
        numerical_checks()
