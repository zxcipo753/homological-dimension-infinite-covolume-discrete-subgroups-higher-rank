#!/usr/bin/env python3
"""Exact checks for Homological dimension and horospherical lattices in simple Lie groups.

Python 3.8 or later. Only standard-library modules are used.

The article proves the comparisons by diagram deletion and root strings.
These supplementary checks count roots directly and also run the full
layer comparisons and an independent test using quadratic forms.
No numerical approximations and no external data or network access.
"""
from itertools import combinations, product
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
    elif family == "G":
        a[0][1] = -3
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


def check_diagram_table(family, n, roots, top, pairing, singles):
    # Direct root counts, independent of the diagram deletions in Section 9.
    key = family + str(n)
    targets = {
        "F4": ((15,20,20,15), {4: {"14": 20}}),
        "E6": ((16,25,29,25,16,21),
               {2: {"15": 24},
                3: {"12": 26, "14": 29, "16": 26, "25": 29, "45": 26, "56": 26}}),
        "E7": ((33,47,53,50,42,27,42),
               {3: {"16": 43, "56": 43, "67": 48},
                4: {"15": 50, "17": 48, "26": 52, "46": 52, "57": 52}}),
        "E8": ((78,98,106,104,97,83,57,92),
               {4: {"17": 90},
                5: {"16": 99, "18": 99, "67": 84, "78": 99},
                6: {"12": 99, "15": 105, "27": 104, "57": 99, "68": 104}}),
    }
    c = {"F4": 1, "E6": 6, "E7": 1, "E8": 7}[key]
    require(pairing == tuple(int(j == c) for j in range(1, n+1)), "coroot pairing")
    dims = tuple(sum(x[j] > 0 for x in roots) for j in range(n))
    require(sum(sorted(top)[:3]) > max(top), "at most two nodes")
    pairs = {}
    supports = {(i,): d for i,d in enumerate(dims)}
    for j,k in combinations(range(n), 2):
        ht = top[j]+top[k]
        if ht <= max(top):
            size = sum(x[j]+x[k] > 0 for x in roots)
            pairs.setdefault(ht, {})[str(j+1)+str(k+1)] = size
            supports[j,k] = size
    require((dims,pairs) == targets[key], ("diagram table", key))
    larger = set()
    for node in singles:
        i = node-1
        for supp,size in supports.items():
            ht = sum(top[k] for k in supp)
            if ht > top[i] or size <= dims[i]:
                continue
            require(ht == top[i], "height determines the labels")
            larger.add((node, ''.join(str(k+1) for k in supp)))
            step = 1 if node >= c else -1
            chain = [top]
            for b in range(c, node+step, step):
                y = list(chain[-1])
                y[b-1] -= 1
                chain.append(tuple(y))
            require(len(set(chain)) == len(chain), "distinct witnesses")
            require(all(x in roots and x[i] > 0 and sum(x[k] for k in supp) == ht
                        for x in chain), "top roots in the intersection")
            require(len(chain) == 1+sum(x[i] == ht for x in roots), "one extra root")
    expected = {"F4": set(), "E6": set(), "E7": {(2,"4"), (2,"67")},
                "E8": {(5,"2"), (6,"8")}}
    require(larger == expected[key], "larger supports")
    print(key, "| diagram dimensions checked | larger supports", sorted(larger))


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
        check_diagram_table(family, n, roots, top, pairing, singles)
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
            for j in range(n):
                require(matrix_rank([x for x in sub if x[j] > 0]) == n, "root span")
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
    # Three ranks with ambiguous labels in D. Test the two possible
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
    a = x+1  # The intermediate space is nonzero in this argument.
    single = 2*(q*a+t)+t*(t-1)-2*(q+a+2*t-2)
    single.nonnegative("one-column bound")
    require(not (single-2*(q-1)*(a-1)-(t-1)*(t-2)).data, "one-column identity")
    # Additional estimates in the separate parameter ranges.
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
    print("Polynomial checks | type A loss estimates and one-column identity | spin kernel")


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


def determinant_samples():
    # An independent check of the upper bound in Section 13. Sum the
    # restricted roots of each height with multiplicity, i.e., compute
    # log determinants on consecutive lower central quotients.
    cases = 0
    def check(roots, nodes, expected):
        nonlocal cases
        rows = {}
        for root in roots:
            restricted = [sum(root[i-1] for i in block) for block in nodes]
            height = sum(restricted)
            if not height:
                continue
            row = rows.setdefault(height, [0]*len(nodes))
            for i,v in enumerate(restricted):
                row[i] += v
        require(matrix_rank(list(rows.values()), 103) == expected,
                ("determinant rank mod 103", nodes))
        if len(nodes) == expected == 2:
            h = max(rows)
            require(matrix_rank([rows[h],rows[h-1]]) == 2, "rank-two top layers")
        cases += 1

    def single(ids):
        return [(i,) for i in ids]

    # A block consists of white nodes with a common restriction.
    for family,lo in zip("ABCD", (1,2,2,4)):
        for r in range(lo,15):
            size = {"A":r*(r+1)//2, "B":r*r, "C":r*r, "D":r*(r-1)}[family]
            roots,_ = positive_roots(cartan(family,r),size)
            o = {"A":(r+1)//2, "D":2 if r==4 else r-1}.get(family,r)
            check(roots, single(range(1,r+1)), o)
            if family == "A":
                if r%2 and r>=3:
                    check(roots, single(range(2,r,2)), (r+1)//4)
                for p in range(1,(r+1)//2+1):
                    check(roots, [tuple(sorted({i,r+1-i})) for i in range(1,p+1)], p)
            if family == "B":
                for p in range(1,r):
                    check(roots, single(range(1,p+1)), p)
            if family == "C":
                for p in range(1,r//2+1):
                    check(roots, single(range(2,2*p+1,2)), p)
            if family == "D":
                for p in range(1,r-1):
                    check(roots, single(range(1,p+1)), p)
                check(roots, single(range(1,r-1))+[(r-1,r)], o)
                ends = [(r-1,r)] if r%2 else [(r,)]
                check(roots, single(range(2,r-1,2))+ends, r//2)

    extra = {
        6: [([(1,5),(2,4),(3,),(6,)],4), ([(1,5),(6,)],2), ([(1,),(5,)],1)],
        7: [(single([1,2,3,7]),4), (single([1,5,6]),3)],
        8: [(single([1,5,6,7]),4)],
        4: [([(4,)],1)],
    }
    for f,r,n,o in [("E",6,36,4),("E",7,63,7),("E",8,120,8),
                    ("F",4,24,4),("G",2,6,2)]:
        roots,_ = positive_roots(cartan(f,r),n)
        check(roots, single(range(1,r+1)), o)
        for nodes,num in extra.get(r,[]):
            check(roots, nodes, num)
    require(cases==364, "determinant sample count")
    print("Lower central determinants | 364 marked diagrams | ranks mod 103")


def marked_intervals():
    # Split A8 with the third node marked a second time.
    # Roots are intervals. Separate by height and by membership in the radical.
    direction = (1,-1,0,1,-1,0,1,-1)
    rows = {}
    for left in range(8):
        for right in range(left+1,9):
            key = (right-left, left <= 2 < right)
            row = rows.setdefault(key, [0]*8)
            for i in range(left,right):
                row[i] += 1
    require(all(dot(row,direction)==0 for row in rows.values()), "A8 null direction")
    require(matrix_rank(list(rows.values()),103)==7, "A8 rank lower bound")
    print("A8 | marked node 3 | interval sums have rank 7")


def diagram_units():
    # Units for the diagram cycles of length two or three, Section 13.
    require(3**2 - 2*2**2 == 1, "quadratic unit norm")
    # Work in Z[x] / (x^3+x^2-2x-1). The substitution x -> x^2-2
    # comes from squaring a primitive seventh root of unity.
    def mult(a,b):
        z = [0]*5
        for i,u in enumerate(a):
            for j,v in enumerate(b):
                z[i+j] += u*v
        for k in (4,3):
            z[k-1] -= z[k]
            z[k-2] += 2*z[k]
            z[k-3] += z[k]
        return tuple(z[:3])

    def conjugate(x):
        a,b,c = mult(x,x)
        return a-2,b,c

    x = (0,1,0)
    y = conjugate(x)
    z = conjugate(y)
    one = (1,0,0)
    require(len({x,y,z}) == 3 and conjugate(z) == x, "cubic cycle")
    require(mult(mult(x,y),z) == one, "cubic unit norm")
    a,b,c = (mult(t,t) for t in (x,y,z))
    require(a != one and mult(mult(a,b),c) == one, "squared cubic unit")
    # Multiplication by t-1 in Z[t]/(t^3-2) for the nonsplit D4 form.
    m = ((-1,0,2), (1,-1,0), (0,1,-1))
    a,b,c = m
    norm = (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0])
            + a[2]*(b[0]*c[1]-b[1]*c[0]))
    require(norm == 1, "mixed signature cubic unit")
    print("Diagram units | quadratic norm | both cubic norms | cyclic cubic orbit")


def octonions():
    # Signed indices for 1 and the seven imaginary basis vectors.
    table = {(1,i):i for i in range(1,9)}
    for i in range(2,9):
        table[i,1] = i
        table[i,i] = -1
    for i in range(7):
        x,y,z = (2+(i+j)%7 for j in (0,1,3))
        for a,b,c in ((x,y,z),(y,z,x),(z,x,y)):
            table[a,b], table[b,a] = c,-c
    require(len(table)==64, "octonion table")
    def mul(a,b):
        return (1 if a*b>0 else -1)*table[abs(a),abs(b)]
    def bar(a):
        return a if abs(a)==1 else -a
    for x,y in product(range(1,9),repeat=2):
        require(bar(mul(x,y)) == mul(bar(y),bar(x)), "reversal")
        require(-mul(-bar(y),-bar(x)) == -bar(mul(x,y)), "EIV bracket")
    print("Octonions | conjugation and exchanged bracket on 64 basis pairs")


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
    determinant_samples()
    marked_intervals()
    diagram_units()
    octonions()
    quaternions()
    print("PASS | exact finite and polynomial checks only")
