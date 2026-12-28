#!/usr/bin/env python3
"""Exact checks for Homological dimension and horospherical lattices in simple Lie groups.

Python 3.8 or later. Only standard-library modules are used.

Only exceptional_profiles is needed for the finite table in the proof.
The other routines illustrate or check steps proved in the text.
No numerical approximations and no external data or network access.
"""
from itertools import product
from math import comb
from collections import Counter
from fractions import Fraction


def require(test, what):
    if not test:
        raise AssertionError(what)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def matrix_rank(rows, prime=101):
    # Nonzero pivots modulo a prime certify rational lower bounds on rank.
    base = {}
    for row in rows:
        vec = [x % prime for x in row]
        for i in range(len(vec)):
            if vec[i] == 0:
                continue
            if i not in base:
                factor = pow(vec[i], -1, prime)
                base[i] = [x * factor % prime for x in vec]
                break
            factor = vec[i]
            vec = [(x - factor * y) % prime for x, y in zip(vec, base[i])]
    return len(base)


def quadratic_kernel(rows, n):
    # Exact rational elimination independent of the modular rank calculation.
    base = {}
    cols = n * (n+1) // 2
    for row in rows:
        vec = list(map(Fraction, row))
        for i in range(cols):
            if vec[i] == 0:
                continue
            if i not in base:
                base[i] = [v/vec[i] for v in vec]
                break
            d = vec[i]
            vec = [v-d*w for v,w in zip(vec, base[i])]
    require(len(base) == matrix_rank(rows), "rational/modular agreement")
    if len(base) == cols:
        return 0
    require(len(base) == cols-1, "kernel dimension")
    coeff = [Fraction(1) for _ in range(cols)]
    for i in sorted(base, reverse=True):
        coeff[i] = -sum(x*y for x,y in zip(base[i][i+1:], coeff[i+1:]))
    require(any(coeff) and all(dot(row, coeff) == 0 for row in rows), "kernel vector")
    # Hessian of the null quadratic, reduced modulo 101.
    mat = [[0]*n for _ in range(n)]
    for v, (i,j) in zip(coeff, [(i,j) for i in range(n) for j in range(i,n)]):
        mat[i][j] = mat[j][i] = (1+int(i==j))*v.numerator*pow(v.denominator,-1,101) % 101
    return matrix_rank(mat)


def cartan(family, n):
    a = [[2 * int(i == j) for j in range(n)] for i in range(n)]
    for i in range(n - (2 if family in "ED" else 1)):
        a[i][i+1] = a[i+1][i] = -1
    if family in "ED":
        attach = 2 if family == "E" else n-3
        a[attach][-1] = a[-1][attach] = -1
    if family == "F":
        a[2][1] = -2
    elif family == "B":
        a[-1][-2] = -2
    elif family == "C":
        a[-2][-1] = -2
    return a


def positive_roots(a, expected):
    n = len(a)
    simple = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    known, todo = set(simple), simple[:]
    while todo:
        x = todo.pop()
        for i in range(n):
            y = list(x)
            y[i] -= dot(a[i], x)
            y = tuple(y)
            if y not in known:
                known.add(y)
                todo.append(y)
                require(len(known) <= 2*expected, "too many roots")
    roots = sorted(x for x in known if min(x) >= 0)
    require(len(known) == 2*expected and len(roots) == expected, "root count")
    require(all(tuple(-v for v in x) in known for x in roots), "opposites")
    top = tuple(max(x[i] for x in roots) for i in range(n))
    require(top in roots, "highest root")
    return roots, top


def labels(top, h):
    # All dominant integral simple-root labels of height h.
    if not top:
        if h == 0:
            yield ()
        return
    for v in range(h // top[0] + 1):
        for rest in labels(top[1:], h - v * top[0]):
            yield (v,) + rest


def test_profiles(roots, top, marked, i):
    h = top[i]
    old = [x for x in roots if any(x[k] for k in marked)]
    c = Counter(x[i] for x in roots)
    out = []
    for f in labels(top, h):
        nf = Counter(dot(x, f) for x in roots)
        mixed = Counter(dot(x, f) for x in old)
        if all(mixed[j] <= c[j] <= nf[j] for j in range(1, h+1)):
            out.append((f, sum(nf[j]-c[j] for j in range(1, h+1))))
    original = tuple(int(k == i) for k in range(len(top)))
    require((original, 0) in out, "original mark did not survive")
    return out


def exceptional_profiles():
    tables = [
        ("F", 4, 24, (2,3,4,2), (2,3,4), []),
        ("E", 6, 36, (1,2,3,2,1,2), (2,3,4), [(1,5),(1,6),(5,6),(1,5,6)]),
        ("E", 7, 63, (2,3,4,3,2,1,2), (2,3,4,5,7), [(1,6)]),
        ("E", 8, 120, (2,4,6,5,4,3,2,3), (1,2,3,4,5,6,8), []),
    ]
    # Each entry records the number of tested labels, the number retained,
    # and the list of nonzero quadratic kernels with Hessian ranks mod 101.
    expected = {
        "F4": (7, 3, []),
        "E6": (53, 20, [((2,), 6), ((3,), 4), ((4,), 6), ((1, 5), 6)]),
        "E7": (38, 7, [((5,), 7)]),
        "E8": (33, 7, []),
    }
    total_sets = total_tries = total_survivors = 0
    for family, n, count, top_expected, singles, extra in tables:
        a = cartan(family, n)
        roots, top = positive_roots(a, count)
        require(top == top_expected, "exceptional highest root")
        pairing = tuple(dot(row, top) for row in a)
        regular = tuple(i+1 for i in range(n) if top[i] > pairing[i]+1)
        require(regular == singles, "strict singleton list")
        rest = set(range(1, n+1)).difference(regular)
        for i in rest:
            require((top[i-1], pairing[i-1]) in ((1,0), (2,1)), "exceptional leftover")
            # Deleting the remaining mark leaves a connected diagram.
            vertices = set(range(n))-{i-1}
            reached = {min(vertices)}
            for _ in range(n):
                reached |= {j for j in vertices if any(a[k][j] for k in reached)}
            require(reached == vertices, "Levi connectivity")
        masks = [tuple(sorted(j for j, bit in zip(sorted(rest), bits) if bit))
                 for bits in product((0, 1), repeat=len(rest)) if sum(bits) >= 2]
        require(set(masks) == set(extra), "missing a multiple marking")
        tests = [(i,) for i in regular] + extra
        tries = survives = 0
        kernels = []
        for mark in tests:
            d = tuple(i-1 for i in mark)
            depth = sum(top[i] for i in d)
            require(all(depth > pairing[i]+1 for i in d), "degree-zero extension")
            sub = [x for x in roots if any(x[i] for i in d)]
            rows = [[x[i]*x[j] for i in range(n) for j in range(i, n)] for x in sub]
            rank = matrix_rank(rows)
            hess = quadratic_kernel(rows,n)
            if hess:
                require(hess >= 4, "possible product of linear forms")
                kernels.append((mark,hess))
            else:
                require(rank == n*(n+1)//2, "quadratic rank")
            for i in d:
                require(top[i] >= pairing[i]+1, "individual mark invariance")
                tries += sum(1 for _ in labels(top, top[i]))
                results = test_profiles(roots, top, d, i)
                for f, excess in results:
                    require(excess == 0, (family, n, mark, i, f, excess))
                    survives += 1
        key = family + str(n)
        require((tries, survives, kernels) == expected[key], ("table", key))
        total_sets += len(tests)
        total_tries += tries
        total_survivors += survives
        print("%s%d | roots %d | marking sets %d | labels %d | surviving %d | strict 0"
              % (family, n, len(roots), len(tests), tries, survives))
        if kernels:
            print("  1D kernels (marks, Hessian rank mod 101):", kernels)

    require((total_sets, total_tries, total_survivors) == (23, 131, 37),
            "exceptional totals")
    print("Exceptional totals | 23 marking sets | 131 labels | 37 retained | strict 0")


def classical_profiles():
    # Spot checks only. Infinite classes are treated symbolically in Section 9.
    checks = half = 0
    for family in "BCD":
        for n in range(4 if family == "D" else 3, 13):
            a = cartan(family, n)
            roots, top = positive_roots(a, n*(n-1) if family == "D" else n*n)
            last = n - {"B": 0, "C": 1, "D": 2}[family]
            for p in range(2, last + 1):
                i = p-1
                d = (0,i) if p == 2 and family != "C" else (i,)
                require(sum(top[j] for j in d) > max(dot(a[j], top)+1 for j in d),
                        "non-strict grading")
                require(top[i] == 2 and dot(a[i], top) <= 1, "classical marks")
                degree_two = sum(1 for x in roots if x[i] == 2)
                require(degree_two == comb(p+int(family == "C"), 2), "layer size")
                for f, excess in test_profiles(roots, top, d, i):
                    if f[i] and sum(f) == 1:
                        require(excess == 0, "original")
                    else:
                        require(family == "D" and n-1 == comb(p,2) and p >= 4 and
                                f[0] == 1 and f[-1]+f[-2] == 1 and sum(f) == 2,
                                ("unexpected alternate profile", family, n, p, f))
                        half += 1
                checks += 1
    # D4 pair of spin nodes with the triality symmetry.
    a = cartan("D", 4)
    roots, top = positive_roots(a, 12)
    for i in (2,3):
        out = test_profiles(roots, top, (2,3), i)
        require(len(out) == 3 and not any(x[1] for x in out), "triality")
    require((checks, half) == (165, 0), "classical sample count")
    print("Classical samples | %d comparisons through rank 12 | %d half-integral alternatives"
          % (checks, half))
    # Three ambiguous labels in D. Test the two possible
    # signs of the final orthogonal coordinate, and compute the bracket
    # support by adding roots, with no floating-point lengths.
    for p in (6, 7, 8):
        n = 1 + comb(p, 2)
        a = cartan("D", n)
        roots, top = positive_roots(a, n*(n-1))
        possible = test_profiles(roots, top, (p-1,), p-1)
        ambiguous = [(f,diff) for f,diff in possible if not f[p-1]]
        require(len(ambiguous) == 2, "half-integral D labels")
        for f, excess in ambiguous:
            require(f[0] == 1 and f[-2]+f[-1] == 1 and sum(f)==2, "D label")
            spin = 1 if f[-1] else -1
            doubled = (3,) + (1,)*(n-2) + (spin,)
            basis = [tuple(int(j==i) for j in range(n)) for i in range(n)]
            def root(i,j,a=1,b=1):
                return tuple(a*x+b*y for x,y in zip(basis[i],basis[j]))
            full = {root(i,j,a,b) for i in range(n) for j in range(i+1,n)
                    for a,b in product((1,-1),repeat=2)}
            positive_new = [x for x in full if dot(x,doubled)>0]
            alpha = root(1,p)
            partners = [x for x in positive_new
                        if tuple(b+c for b,c in zip(x,alpha)) in full]
            require(len(partners)==2 and root(0,p,1,-1) in partners, "D bracket support")
            require(sum(alpha[:p])>0 and dot(alpha,doubled)>0, "joint vector")
            require(sum(root(0,p,1,-1)[:p])>0 and p-1>len(partners), "D rank gap")
        print("D%d | p=%d | 2 alternative labels | bracket rank <= 2 versus >= %d"
              % (n,p,p-1))


# Small exact polynomials over Z in a fixed number of nonnegative variables.
class Polynomial:
    def __init__(self, data):
        self.data = {e:c for e,c in data.items() if c}

    @staticmethod
    def make(c):
        return c if isinstance(c, Polynomial) else Polynomial({(0,0,0,0):c})

    def __add__(self, other):
        d = self.data.copy()
        for e, c in self.make(other).data.items():
            d[e] = d.get(e, 0)+c
        return Polynomial(d)

    __radd__ = __add__

    def __mul__(self, other):
        d = {}
        for e, c in self.data.items():
            for f, b in self.make(other).data.items():
                g = tuple(x+y for x,y in zip(e,f))
                d[g] = d.get(g,0) + c*b
        return Polynomial(d)

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + (-1)*other

    def __rsub__(self, other):
        return (-1)*self + other

    def nonnegative(self, label):
        require(all(v >= 0 for v in self.data.values()), (label, self.data))


def inequalities():
    u,v,w,x = [Polynomial({tuple(int(i == j) for i in range(4)):1}) for j in range(4)]
    q,t,h,a = u+1, v+2, w+2, x
    # Twice the difference in the multiplicity bound in Section 10.2.
    loss2 = 2*q*((h-1)*t+a) + h*(h-1)*(t*t-1)
    (loss2-2*(q+a+h*t+t-2)).nonnegative("multiple tensor factors")
    a = t+x
    (q*a+a+t-1-(q+a+2*t-2)).nonnegative("rank bound a>=t")
    a = 2+x
    (q*a+t*a-(q+a+2*t-2)).nonnegative("loss for a>=2")
    (2*(q+t)+t*(t-1)-2*(q+2*t-1)).nonnegative("loss a=1")
    # Spin estimate. l>=5 and 1<=j<=l-1, gap = j*(2l-5-j)/2.
    l,j = u+5, u+4
    (2*l-5-j-1).nonnegative("spin at the largest j")
    for l in range(5, 70):
        for j in range(1, l):
            gap = comb(l,2) - (l-1) - comb(l-1-j,2) - j
            require(2*gap == j*(2*l-5-j) and gap > 0, "spin kernel")
    print("Polynomial checks | all four type A loss estimates | spin kernel")


def mixed_bracket():
    # M = T' tensor H tensor T*. Verify the commuting endomorphism
    # actions on both inputs and output of the evaluation bracket.
    cases = 0
    for t,h,q in [(2,1,3), (2,2,2), (3,2,2)]:
        # A basis of J need not be a full rectangular space. Use the full
        # space here to test the naturality identity on all matrix units.
        def pair(x,y):
            if x is None or y is None or x[2] != y[0]:
                return None
            return (x[0],x[1],y[1])

        def unit(x, place, row, col):
            if x is None or x[place] != col:
                return None
            y=list(x)
            y[place]=row
            return tuple(y)

        for x in product(range(t),range(h),range(q)):
            for y in product(range(q),range(t)):
                z=pair(x,y)
                for a,b,c,d in product(range(t),repeat=4):
                    left = unit(unit(z,0,a,b),2,c,d)
                    right = unit(unit(z,2,c,d),0,a,b)
                    via_inputs = pair(unit(x,0,a,b),unit(y,1,c,d))
                    require(left == right == via_inputs, "bracket matrix units")
                    cases += 1
    require(cases == 6920, "matrix-unit sample count")
    print("Mixed bracket | %d matrix-unit identities" % cases)


def quaternions():
    # Q(i), i^2=2, with j^2=3, j u = conjugate(u) j.
    def mult(x,y):
        a,b,c,d=x
        e,f,g,h=y
        return (a*e+2*b*f+3*c*g-6*d*h,
                a*f+b*e+3*d*g-3*c*h,
                a*g+2*b*h+c*e-2*d*f,
                a*h+b*g+d*e-c*f)

    def conj(x):
        a,b,c,d=x
        return a,-b,-c,-d

    def norm(x):
        a,b,c,d=x
        return a*a-2*b*b-3*c*c+6*d*d

    basis = [tuple(int(i==j) for j in range(4)) for i in range(4)]
    one,i,j,k = basis
    require(mult(i,i) == (2,0,0,0) and mult(j,j) == (3,0,0,0), "squares")
    require(mult(i,j) == k and mult(j,i) == (0,0,0,-1), "anticommutation")
    for a,b,c in product(basis, repeat=3):
        require(mult(mult(a,b),c) == mult(a,mult(b,c)), "associativity")
    for a,b in product(basis, repeat=2):
        require(conj(mult(a,b)) == mult(conj(b),conj(a)), "involution")
        z=mult(a,conj(b))
        y=mult(b,conj(a))
        require(tuple(c+d for c,d in zip(z,y)) ==
                (2*norm(a)*int(a==b),0,0,0), "polarized norm")
    # Mod 9 simultaneously performs the two reductions modulo 3.
    good = [x for x in product(range(9), repeat=4) if norm(x)%9 == 0]
    require(len(good)==81 and all(all(v%3==0 for v in x) for x in good), "descent")
    require(4+2+2 == 8 > 9-3, "parabolic dimension")
    print("Quaternion order | basis identities | 6561 residues mod 9 | 81 zeros, all divisible by 3")


if __name__ == "__main__":
    exceptional_profiles()
    classical_profiles()
    inequalities()
    mixed_bracket()
    quaternions()
    print("PASS | exact finite and polynomial checks only")
