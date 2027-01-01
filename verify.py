"""Finite checks for the continuous quantum split-state codes in main.tex.

Uses only the Python standard library.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import sqrt
from random import Random

TOL = 2e-10
rng = Random(21801)


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def close(x, y, message):
    check(abs(x - y) < TOL, (message, x, y))


def pow2_at_least(x):
    return 1 << (x - 1).bit_length()


def parameters():
    for lam, horizon in ((16, 2), (32, 73), (64, pow(64, 5)), (127, pow(10, 10))):
        l = 4 * lam
        a0 = 8 * (lam - 1).bit_length()
        h0 = (pow(2 * pow(lam, 2) + 1, l) - 1).bit_length() + 2 * lam
        ell = (l * lam + lam) * a0 + h0
        check((l - lam) * a0 > h0, 'generator stretch')
        u = pow2_at_least(max(16, lam, ell, horizon))
        b, a, d, h, c, n = 16*u, pow(u, 4), pow(u, 6), pow(u, 16), pow(u, 18), pow(u, 24)
        s, g = pow(2 * d, 2), 8*a
        check(pow(2 * d, 3) >= h >= 2*(u+1)*b, 'graph count and header')
        check(h-(u+1)*s >= 4*s+d and n//2 >= 4*h+d, 'seeded entropy')
        check(4*u*(b+2)+4*(u+1)*a <= pow(u, 7), 'preliminary transcript')
        check((u+1)*c+20*g*(u+1)*(h+s) < n//4, 'communication')
        check(h + pow(u, 8) - c//2 <= -d, 'initial product error')
        check(6*(3+3*g+pow(u, 3)+4) < d, 'iteration error exponent')
        check((4*u*(n+1)).bit_length()+pow(u, 3)+4 < a, 'advice error')
        check(b > 4*ell + (2*pow(u + 1, 2)).bit_length() + 4*u, 'slice and Gram')
        k = 2*n-1
        cost = (k+3)*n + 2*(n+2*b)
        check(cost % 2 == 0 and k*n > cost//2, 'classical rate')
        check((k+3)*n-2*lam > cost//2, 'quantum rate')
    # Exact inverse-CDF counts on a nonuniform product distribution.
    prob = [Fraction(1, 8), Fraction(5, 8), Fraction(1, 4)]
    grid = 128
    counts = Counter()
    for point in range(grid):
        r = Fraction(point, grid)
        seq = []
        for _ in range(3):
            for j, mass in enumerate(prob):
                if r < mass:
                    seq.append(j)
                    r /= mass
                    break
                r -= mass
        counts[tuple(seq)] += 1
    for i, j, k in product(range(3), repeat=3):
        check(abs(counts[i, j, k]-grid*prob[i]*prob[j]*prob[k]) <= 1, 'grid')


class Field:
    def __init__(self, modulus):
        self.bits = modulus.bit_length()-1
        self.q = 1 << self.bits
        self.values = range(self.q)

        def mul(x, y):
            out = 0
            while y:
                if y & 1:
                    out ^= x
                x <<= 1
                if x >= self.q:
                    x ^= modulus
                y >>= 1
            return out
        self.tab = [[mul(x, y) for y in self.values] for x in self.values]
        check(all(len(set(row)) == self.q for row in self.tab[1:]), 'field')

    def power(self, x, k):
        v = 1
        for _ in range(k):
            v = self.tab[v][x]
        return v

    def trace(self, x):
        v = 0
        for _ in range(self.bits):
            v ^= x
            x = self.tab[x][x]
        check(v in (0, 1), 'trace')
        return v

    def evaluate(self, coeff, x):
        out = 0
        for y in reversed(coeff):
            out = self.tab[out][x] ^ y
        return out


def extraction():
    field = Field(0b111)
    values, times = field.values, field.tab
    polys = list(product(values, repeat=3))
    graphs = [tuple(field.evaluate(p, x) for x in values) for p in polys]
    for f, g in combinations(graphs, 2):
        check(sum(x == y for x, y in zip(f, g)) <= 2, 'overlap')
    for p in polys[1:]:
        total = sum(pow(-1, field.trace(times[y][field.evaluate(p, x)]))
                    for x, y in product(values, repeat=2))
        check(0 <= total <= 2*field.q, 'one-bit collision')
    for k in values[1:]:
        rows = [[pow(-1, field.trace(times[k][times[x][y]])) for y in values]
                for x in values]
        for i, j in product(values, repeat=2):
            check(sum(a*b for a, b in zip(rows[i], rows[j])) == 4*(i == j),
                  'character Gram')
    for left, right in combinations(range(64), 2):
        def advice(n):
            return [v for bit in range(6) for v in
                    ((n >> bit) & 1, 1-((n >> bit) & 1))]
        pairs = set(zip(advice(left), advice(right)))
        check({(0, 1), (1, 0)} <= pairs, 'ordered separation')
    # Implement the two schedules using different storage at the two sites.
    # Compare with direct evaluation for every bit and exposure pattern.
    def ext(v, t):
        return ((3*v+t+v*t) ^ (v >> 1)) & 15

    def prefix(v):
        return v >> 2

    def final_seed(y, z, bit):
        p = ext(y, prefix(z))
        return ext(y, ext(z, p)) if bit else p

    for bits in product((0, 1), repeat=4):
        for marks in product((0, 1), repeat=3):
            for _ in range(8):
                x, y, z = [[rng.randrange(16) for _ in bits] for _ in range(3)]
                old = {j+1 for j, m in enumerate(marks) if m}
                pending = set(range(1, 4))-old
                bz = {j: z[j] for j in old}
                out = {j: ext(x[j], final_seed(y[j], bz[j], bits[j])) for j in old}
                p = ext(y[0], prefix(z[0]))
                if not bits[0]:
                    bz.update({j: z[j] for j in pending})
                    tail = {j: final_seed(y[j], bz[j], bits[j]) for j in pending}
                    new = set()
                    seed = p
                else:
                    pj = {j: ext(y[j], prefix(z[j])) for j in pending}
                    c = ext(z[0], p)
                    new = {j for j in pending if not bits[j]}
                    out.update({j: ext(x[j], pj[j]) for j in new})
                    cj = {j: ext(z[j], pj[j]) for j in pending-new}
                    seed = ext(y[0], c)
                    tail = {j: ext(y[j], cj[j]) for j in cj}
                by_next = {j: out[j] for j in old | new}
                out[0] = ext(x[0], seed)
                out.update({j: ext(x[j], f) for j, f in tail.items()})
                direct = [ext(x[j], final_seed(y[j], z[j], bits[j])) for j in range(4)]
                check([out[j] for j in range(4)] == direct, 'update scheduling')
                check(all(by_next[j] == direct[j] for j in old | new), 'exposure')


def permutation():
    f = Field(0b111)
    points = list(product(f.values, repeat=2))
    tables = [tuple(f.evaluate(p, x) for x in f.values)
              for p in product(f.values, repeat=3)]
    for a, b in product(tables, repeat=2):
        fibers = Counter()
        for p, q in points:
            v = p ^ a[q]
            z = q ^ b[v]
            q0 = z ^ b[v]
            check((v ^ a[q0], q0) == (p, q), 'inverse')
            fibers[z >> 1] += 1
        check(fibers == {0: 8, 1: 8}, 'balanced')
    for pts in (((0, 1), (1, 1), (2, 1)), ((2, 0), (2, 1), (2, 3)),
                ((1, 1), (3, 1), (3, 0)), ((0, 0), (1, 0), (1, 0))):
        distinct = list(dict.fromkeys(pts))
        good = Counter()
        total = Counter()
        for a, b in product(tables, repeat=2):
            vs = [p ^ a[q] for p, q in distinct]
            vals = {r: r[1] ^ b[v] for r, v in zip(distinct, vs)}
            outputs = tuple(vals[r] for r in pts)
            total[outputs] += 1
            if len(set(vs)) == len(distinct):
                good[outputs] += 1
        check(len(good) == pow(4, len(distinct)) and len(set(good.values())) == 1,
              'conditional independent evaluation')
        bad = sum(total.values())-sum(good.values())
        check(4*bad <= len(distinct)*(len(distinct)-1)//2*sum(total.values()),
              'collision bound')
        marginal = Counter()
        for (x, y, z), count in total.items():
            marginal[y, z] += count
        error4 = sum(abs(4*total[x, y, z]-marginal[y, z]) for x, y, z
                     in product(f.values, repeat=3))
        check(error4 <= 8*bad, 'actual marginal comparison')


def mat(r, c, fn):
    return [[fn(i, j) for j in range(c)] for i in range(r)]


def ident(n):
    return mat(n, n, lambda i, j: int(i == j))


def adj(a):
    return [[v.conjugate() for v in row] for row in zip(*a)]


def scale(a, s):
    return [[s*v for v in row] for row in a]


def add(*arrays):
    ref = arrays[0]
    check(all((len(a), len(a[0])) == (len(ref), len(ref[0])) for a in arrays),
          'addition dimensions')
    return [[sum(col) for col in zip(*row)] for row in zip(*arrays)]


def sub(a, b):
    return add(a, scale(b, -1))


def mul(a, *others):
    for b in others:
        check(len(a[0]) == len(b), 'product dimensions')
        columns = list(zip(*b))
        a = [[sum(v*w for v, w in zip(row, col)) for col in columns] for row in a]
    return a


def norm2(a):
    return sum(pow(abs(v), 2) for row in a for v in row)


def same(a, b, label):
    gap = sqrt(norm2(sub(a, b)))
    check(gap < TOL, (label, gap))


def power(a, k):
    answer = ident(len(a))
    for _ in range(k):
        answer = mul(answer, a)
    return answer


def kron(a, b):
    return [[x*y for x in r for y in s] for r in a for s in b]


def isometry(rows, cols):
    check(rows >= cols, 'isometry dimensions')
    basis = []
    for _ in range(cols):
        v = [complex(rng.random()-0.5, rng.random()-0.5) for _ in range(rows)]
        for u in basis:
            coeff = sum(a.conjugate()*b for a, b in zip(u, v))
            v = [b-coeff*a for a, b in zip(u, v)]
        size = sqrt(sum(pow(abs(z), 2) for z in v))
        basis.append([z/size for z in v])
    return [list(row) for row in zip(*basis)]


def pauli(label):
    return mat(2, 2, lambda a, b: int(a == (b ^ (label & 1))) *
               pow(-1, b * (label >> 1)))


def side_information():
    # Conditional qubit ensembles for a product slice with entangled
    # work. Each source controls a different successful local contraction.
    field = Field(0b111)
    values, times = field.values, field.tab
    la = [isometry(4, 2)[:2] for _ in values]
    rb = [isometry(4, 2)[:2] for _ in values]
    epr = [[1/sqrt(2)], [0], [0], [1/sqrt(2)]]

    def trace2(a):
        return a[0][0]+a[1][1]

    def trnorm(a):
        same(a, adj(a), 'Hermitian')
        t = trace2(a).real
        gap = sqrt(pow(a[0][0].real - a[1][1].real, 2) + 4*pow(abs(a[0][1]), 2))
        return max(abs(t), gap)

    blocks = {}
    for x, y in product(values, repeat=2):
        ket = mul(kron(la[x], rb[y]), epr)
        density = mul(ket, adj(ket))
        blocks[x, y] = mat(2, 2, lambda i, j:
                           sum(density[a*2+i][a*2+j] for a in range(2)))
    mass = sum(trace2(r).real for r in blocks.values())/16
    check(0 < mass < 1, 'joint mass')
    for k in values[1:]:
        total = 0.0
        for y in values:
            delta = add(*(scale(blocks[x, y],
                                pow(-1, field.trace(times[k][times[x][y]]))) for x in values))
            total += trnorm(delta)/16
        check(total <= 1/sqrt(4)+TOL, 'subnormalized signed side bound')

    # Four equiprobable qubit states in two bases have mean I/2.
    # Their pretty-good measurement is twice the collection of substates.
    v0, v1 = [[1], [0]], [[0], [1]]
    states = [v0, v1, scale(add(v0, v1), 1/sqrt(2)), scale(sub(v0, v1), 1/sqrt(2))]
    rho = [scale(mul(v, adj(v)), 0.25) for v in states]
    same(scale(add(*rho), 2), ident(2), 'pretty-good measurement normalized')
    pgm = 2*sum(trace2(mul(r, r)).real for r in rho)
    close(pgm, 0.5, 'diagonal sum')
    signed = [add(*(scale(rho[v], pow(-1, field.trace(times[q][v]))) for v in values))
              for q in values]
    for delta in signed:
        check(pow(trnorm(delta), 2) <= 2*norm2(delta)+TOL, 'weighted inequality')
    close(sum(2*norm2(delta) for delta in signed)/4, pgm, 'overlap expansion')

    # A full set of three evaluations of a quadratic attains the support
    # threshold in the row condition. A smaller support saturates its
    # elementary distance-to-uniform bound.
    for size in (2, 3):
        for rows in combinations(values, 3):
            table = Counter(tuple(field.evaluate(p, x) for x in rows)
                            for p in product(values, repeat=size))
            check(len(table) == pow(4, size), 'row rank')
            count = sum(table.values())
            distance = sum(abs(Fraction(table[k], count)-Fraction(1, 64))
                           for k in product(values, repeat=3))
            check(distance == 2*(1-Fraction(pow(4, size), 64)), 'row support')


def transfers():
    # Two returned right qubits, joint (nonproduct) Kraus blocks. Two
    # classical lists, two private coordinates, rectangular input U of size 3.
    dim, ne, nu, lists = 4, 2, 3, 2
    size = dim*ne*lists
    bs = [isometry(size, nu) for _ in range(2)]
    paulis = [kron(pauli(i), pauli(j)) for i, j in product(range(4), repeat=2)]
    ns = len(paulis)
    def bimatrix(b, j, x, e, u):
        return b[(j*dim+x)*ne+e][u]

    def right_maps(b):
        # Contract the returned qubits against a normalized Bell pair.
        v = mat(lists*ne, nu*dim,
                lambda r, t: bimatrix(b, r//ne, t % dim, r % ne, t//dim)/sqrt(dim))
        def original(r, t):
            j, a, e = r//(dim*ne), (r//ne) % dim, r % ne
            s, u = divmod(t, nu)
            return sum(paulis[s][x][a]*bimatrix(b, j, x, e, u)
                       for x in range(dim))/sqrt(ns)
        d = mat(size, ns*nu, original)
        def lifted(r, t):
            j, a, e = r//(dim*ne), (r//ne) % dim, r % ne
            x, rest = divmod(t, nu*dim)
            return int(x == a)*v[j*ne+e][rest]
        dt = mat(size, dim*nu*dim, lifted)
        c = mat(dim*nu*dim, nu, lambda r, t:
                sum(v[j*ne+e][r % (nu*dim)].conjugate() *
                    bimatrix(b, j, r//(nu*dim), e, t)
                    for j, e in product(range(lists), range(ne))))
        return v, d, dt, c

    vs, ds, ts, cs = zip(*(right_maps(b) for b in bs))
    for i, j in product(range(2), repeat=2):
        same(mul(ds[i], adj(ds[j])), mul(ts[i], adj(ts[j])), 'joint twirl')
    # Hybrid in each separate slot on a nonuniform list of Paulis.
    cross = mul(bs[0], adj(bs[1]))
    rotated = []
    for w in paulis:
        control = kron(ident(lists), kron(w, ident(ne)))
        rotated.append(mul(adj(control), cross, control))

    def average(s1, s2):
        return scale(add(*(rotated[4*i+j] for i, j in product(s1, s2))),
                     1/(len(s1)*len(s2)))
    biased, all4 = [0, 0, 1, 3], range(4)
    init, middle, end = average(biased, biased), average(all4, biased), average(all4, all4)
    same(end, mul(ts[0], adj(ts[1])), 'Pauli partial trace')
    check(norm2(sub(init, middle)) > 1e-5 and norm2(sub(middle, end)) > 1e-5,
          'nonvacuous hybrids')
    same(sub(init, end), add(sub(init, middle), sub(middle, end)), 'telescope')
    # Uniform stack and right-only pre-distribution.
    d = scale(ds[0]+ds[1], 1/sqrt(2))
    dt = scale(ts[0]+ts[1], 1/sqrt(2))
    k = mul(adj(d), d)
    kt = mul(adj(dt), dt)
    c = scale(add(*cs), 0.5)
    z = mul(adj(dt), d)
    kr = scale(add(*(mul(adj(v), v) for v in vs)), 0.5)
    same(kt, kron(ident(dim), kr), 'right-only effect')
    def local(r, t):
        a, rest = divmod(r, nu*dim)
        s, u = divmod(t, nu)
        return sum(paulis[s][x][a]*c[x*nu*dim+rest][u] for x in range(dim))/sqrt(ns)
    shared = mat(dim*nu*dim, ns*nu, local)
    same(z, shared, 'bare-end factorization')
    m = 3
    kr_complement = sub(ident(len(kr)), kr)
    hr = add(*(power(kr_complement, j) for j in range(m)))
    h = kron(ident(dim), hr)
    complement = sub(ident(len(k)), k)
    rem = power(complement, m)
    filt = sub(ident(len(k)), rem)
    for i in range(2):
        direct = mul(ds[i], filt)
        dist = mul(ts[i], h, shared)
        same(direct, dist, 'filtered joint transfer')
        # Evaluate the local instrument separately on an input column.
        psi = isometry(len(k), 1)
        loc = mul(shared, psi)
        y = mat(size, 1, lambda r, t:
                sum(vs[i][r//(dim*ne)*ne+r % ne][q] * hr[q][l] *
                    loc[((r//ne) % dim)*nu*dim+l][0]
                    for q, l in product(range(nu*dim), repeat=2))/m)
        same(y, scale(mul(direct, psi), 1/m), 'two local successes')

    kc = mul(adj(ds[0]), ds[0])
    check(norm2(sub(mul(kc, k), mul(k, kc))) > 1e-10, 'noncommuting example')
    delta = sub(kc, k)
    phi = isometry(len(k), 1)
    s0 = norm2(mul(delta, phi))
    squared = scale(sub(mul(adj(ts[0]), ds[0]), mul(adj(ts[1]), ds[1])), 0.5)
    close(s0, norm2(mul(squared, phi)), 'square without returned labels')
    a = mul(rem, phi)
    p = mul(filt, phi)
    def form(x, op):
        return mul(adj(x), op, x)[0][0].real
    e = 1/(2*m+1)
    check(form(a, k) <= e+TOL, 'scalar filter bound')
    check(form(a, kc) <= e+3*sqrt(s0)+abs(form(p, delta))+TOL, 'correlated removal')
    # Block diagonal signed test, with different actions on the two labels.
    u0 = isometry(dim, dim)
    signs = mat(dim, dim, lambda i, j: int(i == j)*pow(-1, i))
    a0 = kron(mul(u0, signs, adj(u0)), ident(ne))
    test = mat(size, size, lambda i, j: int(i//8 == j//8)*pow(-1, i // 8)*a0[i % 8][j % 8])
    op = scale(sub(mul(adj(ds[0]), test, ds[0]), mul(adj(ds[1]), test, ds[1])), 0.5)
    check(abs(form(phi, op)-form(p, op)) <=
          2*sqrt(form(a, k))+2*sqrt(form(a, kc))+TOL, 'full signed effect')
    # Complement for an actual rectangular zero block.
    unitary = isometry(9, 9)
    block = [row[:3] for row in unitary[:5]]
    other = [row[3:] for row in unitary[:5]]
    same(sub(ident(5), mul(block, adj(block))), mul(other, adj(other)), 'complement')


def classical():
    f = Field(0b10011)
    times = f.tab
    field, labels = f.values, range(1 << 16)
    powers = [f.power(x, 9) for x in field]

    def word(u, v, m):
        x = m ^ times[v][u]
        c = powers[u] ^ times[v][u] ^ times[x][times[u][u]]
        return u*4096 + v*256 + x*16 + c

    decode = {word(u, v, m): m for u, v, m in product(field, repeat=3)}
    check(len(decode) == 4096, 'unique decoding')
    for message in (0, 7, 15):
        valid = [word(u, v, message) for u, v in product(field, repeat=2)]
        counts = [0 for _ in labels]
        for x in valid:
            for z in decode:
                counts[x ^ z] += 1
        check(counts[0] == 256 and 0 < max(counts[1:]) <= 128, 'displacements')
        # All binary characters by a Walsh transform.
        coeff = [0 for _ in labels]
        for x in valid:
            coeff[x] += 1
        step = 1
        while step < len(coeff):
            for start in range(0, len(coeff), step*2):
                for i in range(start, start+step):
                    j = i+step
                    coeff[i], coeff[j] = coeff[i]+coeff[j], coeff[i]-coeff[j]
            step *= 2
        check(coeff[0] == 256 and max(map(abs, coeff[1:])) <= 48, 'character bound')
        # Use a common uniform y for every coin choice, equivalently a
        # uniform xor mask. Group y by the histories used by the example.
        histories = Counter()
        for y in labels:
            mask = y ^ valid[0]
            check((mask ^ y) == valid[0], 'mask inverse')
            histories[(y & 1, (y >> 1) & 15, (y >> 5) & 1)] += 1
        real, ideal = Counter(), Counter()
        stop = -1
        for (order, repl, flip), mass in histories.items():
            replacement = decode[word(order, flip, repl)]
            history = (message, replacement) if order else (replacement, message)
            delta = 0x10 if flip else 0
            ideal[history+(stop if flip else message,)] += mass*256
            for x in valid:
                real[history+(decode.get(x ^ delta, stop),)] += mass
        size = 65536*256
        dist = Fraction(sum(abs(real[k]-ideal[k]) for k in set(real) | set(ideal)), 2*size)
        check(0 < dist <= Fraction(1, 2), 'three-date identity and replacement')


def bitdot(x, y):
    return bin(x & y).count('1') % 2


def quantum():
    # One logical qubit entangled with a reference, one zero and one plus.
    states = range(8)
    group = []
    for rows in product(states, repeat=3):
        mapping = [sum(bitdot(row, x) << i for i, row in enumerate(rows)) for x in states]
        if len(set(mapping)) == 8:
            group.append((mapping, [mapping.index(i) for i in states]))
    check(len(group) == 168, 'GL(3,2) cardinality')
    for v in states[1:]:
        check(Counter(inverse[v] for _, inverse in group) == {i: 24 for i in states[1:]},
              'inverse orbit')
        dual = [sum(bitdot(v, mapping[1 << j]) << j for j in range(3))
                for mapping, _ in group]
        check(Counter(dual) == {i: 24 for i in states[1:]}, 'dual orbit')

    # Isometry f on the encrypted input, with the second returned ciphertext
    # holding orthogonal labels. Later projection need not preserve these.
    # The first output experiences a coherent sum of three errors and I.
    terms = [(0, 0, 0, 0.5), (1, 0, 1, 0.5j), (0, 1, 2, -0.5),
             (3, 5, 4, 0.5)]
    def sign(x, y):
        return 1-2*bitdot(x, y)
    f = mat(64, 8, lambda r, t: sum(
        w*sign(z, t) for x, z, q, w in terms if r == 8*(t ^ x)+q))
    same(mul(adj(f), f), ident(8), 'coherent instrument')
    bell = [sum(f[8*t+q][t] for t in states)/8 for q in states]
    close(bell[0], 0.5, 'Bell amplitude')
    close(sum(pow(abs(v), 2) for v in bell[1:]), 0, 'Bell identity only')

    # Direct state evolution, retaining the reference and both logical qubits.
    first_error = second_error = second_identity = second_actual = 0.0
    first_by_branch = [0.0]*4
    num = 0
    for forward, inverse in group:
        for a, b in product(states, repeat=2):
            num += 1
            def decrypt_check(t):
                raw = t ^ a
                pos = inverse[raw]
                return (pos >> 2, 0.0 if pos & 2 else sign(b, raw)/sqrt(2))
            decoder = [decrypt_check(i) for i in states]
            surviving = Counter()
            for r, plus in product(range(2), repeat=2):
                raw = forward[(r << 2) | plus]
                t = raw ^ a
                amp = 0.5*sign(b, raw)
                for index, (x, z, q, w) in enumerate(terms):
                    logical, coeff = decoder[t ^ x]
                    surviving[index, r, logical, q] += amp*coeff*w*sign(z, t)
            pure, errors, all_terms = Counter(), Counter(), Counter()
            for (index, r, logical, q), val in surviving.items():
                first_by_branch[index] += pow(abs(val), 2)
                if index:
                    first_error += pow(abs(val), 2)
                else:
                    close(val, int(logical == r)*0.5/sqrt(2), 'reference retained')
                msg2, coeff2 = decoder[q]
                slot = r, logical, msg2
                (errors if index else pure)[slot] += val*coeff2
                all_terms[slot] += val*coeff2
            second_error += sum(pow(abs(z), 2) for z in errors.values())
            second_identity += sum(pow(abs(z), 2) for z in pure.values())
            second_actual += sum(pow(abs(z), 2) for z in all_terms.values())
    close(first_by_branch[0]/num, 0.25, 'identity weight')
    for value in first_by_branch[1:3]:
        close(value/num, 0.25*3/7, 'single nonzero pass rate')
    check(0 < first_error/num <= 0.75/2+TOL, 'Pauli error bound')
    check(0 < second_error <= first_error+TOL, 'later check contraction')
    close(second_identity/num, 0.25/4, 'same-key second success on identity')
    check(second_actual <= 2*(second_identity+second_error)+TOL, 'joint success')


def stopping():
    # Three submitted bits and a retained qubit in a generic pure state.
    # Success and failure use complementary effects. Test an off-diagonal
    # observable of the qubit, preserving the stop time and successful prefix.
    psi = isometry(16, 1)
    bases = [isometry(2, 2) for _ in range(3)]
    rotated = mul(kron(kron(kron(*bases[:2]), bases[2]), ident(2)), psi)
    def marginal(state, prefix):
        out = [[0j, 0j], [0j, 0j]]
        for path in product((0, 1), repeat=3):
            if path[:len(prefix)] == prefix:
                start = 2*(4*path[0]+2*path[1]+path[2])
                vec = state[start:start+2]
                out = add(out, mul(vec, adj(vec)))
        return out
    total = 0
    for r in range(1, 4):
        earlier = marginal(rotated, (0,)*(r-1))
        success = marginal(rotated, (0,)*r)
        fail = marginal(rotated, (0,)*(r-1)+(1,))
        same(sub(earlier, success), fail, 'subnormalized failure with memory')
        check(abs(fail[0][1]) > 1e-7, 'coherence remains')
        # The continuation operation on future registers can be omitted.
        ops = [bases[i] if i < r else ident(2) for i in range(3)]
        partial = mul(kron(kron(kron(*ops[:2]), ops[2]), ident(2)), psi)
        same(marginal(partial, (0,)*(r-1)+(1,)), fail, 'deferred continuation')
        total += fail[0][0]+fail[1][1]
    close(total+success[0][0]+success[1][1], 1, 'entire stopped mass')


def main():
    for name, test in [
        ('parameter inequalities and grid sampler', parameters),
        ('one-bit signs, design, advice and alternating schedules', extraction),
        ('balanced inverse and three-point interpolation', permutation),
        ('quantum side information, transcript mass and row support', side_information),
        ('two-return twirl, local transfer and noncommuting filters', transfers),
        ('all label shifts and characters, classical stopped laws', classical),
        ('quantum identity amplitude, reference and common-key reuse', quantum),
        ('stopped density matrices and deferred continuation', stopping),
    ]:
        test()
        print('PASS', name)
    print('All finite checks passed.')


if __name__ == '__main__':
    main()
