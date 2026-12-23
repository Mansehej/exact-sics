#!/usr/bin/env python3
"""Prove that the algebraic numbers in a certificate file form an exact SIC.

usage: python verify.py data/sic66.json.gz [more files]

Exact arithmetic is used for the base field and for the displacement labels.
Everything else is one principle: an algebraic integer all of whose conjugates
have absolute value below 1 is zero.  Every identity is evaluated in rigorous
ball arithmetic (Arb) at every complex embedding of the base field, multiplied
by a denominator that makes it an algebraic integer, and shown to be below
2^-20.  Section numbers refer to METHOD.md.
"""
import argparse
import concurrent.futures
import gzip
import itertools
import json
import math
import multiprocessing
import re
import sys
import time

from flint import acb, acb_mat, acb_poly, arb, ctx, fmpq, fmpq_mat, fmpq_poly

sys.set_int_max_str_digits(0)
EPS = arb((1, -20))


class Failure(Exception):
    pass


class MorePrecision(Exception):
    pass


def need(condition, message):
    if not condition:
        raise Failure(message)


def small(value, factor, message):
    """Require |value| * factor < 2^-20 for a ball value and an upper bound factor."""
    if not (value.is_finite() and factor.is_finite()):
        raise MorePrecision(message)
    need(value.contains(0), f'{message}: certainly not zero')
    if not abs(value) * factor < EPS:
        raise MorePrecision(message)


def product(items, start):
    for x in items:
        start = start * x
    return start


def isolate(polynomial):
    """Disjoint balls around the roots, refined to about the working precision."""
    try:
        roots = polynomial.roots(tol=arb((1, -(ctx.prec // 3))), maxprec=ctx.prec)
    except ValueError as exc:
        raise MorePrecision(str(exc))
    if len(roots) != polynomial.degree():
        raise MorePrecision('missing roots')
    slope = polynomial.derivative()
    refined = []
    for x in roots:
        # Interval Newton step: a root in the box x stays in the new box, since
        # p(mid) = p(mid) - p(root) lies in p'(x) * (mid - root).
        while True:
            s = slope(x)
            if not s.is_finite() or s.contains(0):
                raise MorePrecision('interval Newton step')
            mid = x.mid()
            y = mid - polynomial(mid) / s
            if not y.is_finite():
                raise MorePrecision('interval Newton step')
            if not y.rad() * 2 < x.rad():
                break
            x = y
        refined.append(x)
    for a, b in itertools.combinations(refined, 2):
        if a.overlaps(b):
            raise MorePrecision('roots are not separated')
    return refined


def nearest(roots, center):
    """Index of the only root within 2^-58 of the center, or None."""
    near = [k for k, z in enumerate(roots) if not abs(z - center) > arb((1, -58))]
    return near[0] if len(near) == 1 and abs(roots[near[0]] - center) < arb((1, -58)) else None


def log2_upper(x):
    man, exp = x.upper().man_exp()
    return abs(int(man)).bit_length() + int(exp)


# ---------------------------------------------------------------- base field

class Base:
    """The field H = Q[t]/(f) and a lattice of algebraic integers in it."""

    def __init__(self, data):
        self.f = fmpq_poly([int(c) for c in data['polynomial']])
        n = self.n = self.f.degree()
        need(self.f[n] == 1 and self.f.factor()[1] == [(self.f, 1)],
             'base polynomial is not monic and irreducible')
        need(len(data['basis']) == n, 'wrong number of basis elements')
        self.basis = [fmpq_poly([fmpq(int(a), int(b)) for a, b in row]) for row in data['basis']]
        need(all(b.degree() < n for b in self.basis), 'basis element is not reduced modulo f')
        power = fmpq_mat(n, n, [b[i] for i in range(n) for b in self.basis])
        need(power.det() != 0, 'basis is linearly dependent')
        inverse = power.inv()
        # The lattice is closed under multiplication, so its elements are integral.
        for a, b in itertools.combinations_with_replacement(self.basis, 2):
            c = a * b % self.f
            coordinates = inverse * fmpq_mat(n, 1, [c[i] for i in range(n)])
            need(all(x.q == 1 for x in coordinates.entries()), 'lattice is not a ring')
        self.center = acb(arb((int(data['root'][0]), -64)), arb((int(data['root'][1]), -64)))
        self.fixed = self.places()

    def places(self):
        """All complex roots of f; the reference root comes first."""
        roots = [z for z in self.f_complex_roots()]
        k = nearest(roots, self.center)
        need(k is not None, 'reference embedding is not determined')
        others = [z for j, z in enumerate(roots) if j != k]
        # The conjugate of the reference root is a root in no other ball, so it is
        # the reference root itself.
        need(not any(z.overlaps(roots[k].conjugate()) for z in others), 'reference embedding is not real')
        return [roots[k]] + others

    def f_complex_roots(self):
        return isolate(acb_poly([acb(arb(self.f[i])) for i in range(self.n + 1)]))

    def embedding(self, k):
        # The roots may come in another order at another precision.  The balls in
        # self.fixed are disjoint and contain one root each, so they number the roots.
        hits = [z for z in self.f_complex_roots() if z.overlaps(self.fixed[k])]
        if len(hits) != 1:
            raise MorePrecision('embedding is ambiguous')
        t = hits[0]
        values = []
        for b in self.basis:
            v = acb(0)
            for i in reversed(range(len(b))):
                v = v * t + arb(b[i])
            values.append(v)
        return t, values


def embed(entry, values):
    return sum((v * c for c, v in zip(entry, values) if c), acb(0))


# ------------------------------------------------------------ labels, section 2

def check_format(data):
    """Check the form of the data that the proof takes for granted."""
    def integers(items, length=None):
        return (type(items) is list and all(type(x) is int for x in items)
                and length in (None, len(items)))

    def big(items, length=None):
        """Integers that may also be written as decimal strings."""
        return (type(items) is list and length in (None, len(items)) and all(
            type(x) is int or type(x) is str and re.fullmatch('-?[0-9]+', x) for x in items))

    base = data['base']
    need(big(base['polynomial']), 'base polynomial')
    need(type(base['basis']) is list and all(
        type(row) is list and all(big(c, 2) and int(c[1]) != 0 for c in row) for row in base['basis']), 'basis')
    need(big(base['root'], 2) and all(big(axis['root'], 2) for axis in data['axes']), 'root')
    need(type(data['dimension']) is int and data['dimension'] > 3, 'dimension')
    need(integers(data['symmetry'], 4), 'symmetry')
    for axis in data['axes']:
        need(type(axis['n']) is int and axis['n'] > 0 and integers(axis['matrix'], 4), 'axis')
    for orbit in data['orbits']:
        need(integers(orbit['base'], 2), 'orbit label')
    for table in data['orbits'] + [data['cyclotomic']]:
        axes = table['axes']
        need(integers(axes) and axes == sorted(set(axes) & set(range(len(data['axes'])))),
             'the axes of a table must be different and in increasing order')


class Labels:
    """Signed displacement labels and the matrices acting on them."""

    def __init__(self, data):
        d = self.d = data['dimension']
        self.m = m = d if d % 2 else 2 * d
        self.sizes = [a['n'] for a in data['axes']]
        self.g = [tuple(a['matrix']) for a in data['axes']]
        self.F = tuple(data['symmetry'])
        one = (1, 0, 0, 1)
        need(self.det(self.F) == 1, 'symmetry must have determinant 1')
        self.powers_of_F = [one]
        while True:
            nxt = self.mul(self.F, self.powers_of_F[-1])
            if nxt == one:
                break
            self.powers_of_F.append(nxt)
            need(len(self.powers_of_F) <= 6, 'order of the symmetry')
        for a, b in itertools.combinations(self.g + [self.F], 2):
            need(self.mul(a, b) == self.mul(b, a), 'matrices do not commute')
        trivial = {self.mul((s, 0, 0, s), h) for h in self.powers_of_F for s in (1, (1 + d) % m if m > d else 1)}
        for g, n in zip(self.g, self.sizes):
            need(math.gcd(self.det(g), m) == 1, 'matrix is not invertible')
            need(self.power(g, n) in trivial, 'matrix has the wrong order')
        self.trivial = trivial

    def mul(self, a, b):
        m = self.m
        return ((a[0]*b[0]+a[1]*b[2]) % m, (a[0]*b[1]+a[1]*b[3]) % m,
                (a[2]*b[0]+a[3]*b[2]) % m, (a[2]*b[1]+a[3]*b[3]) % m)

    def power(self, a, k):
        r = (1, 0, 0, 1)
        for _ in range(k):
            r = self.mul(r, a)
        return r

    def det(self, a):
        return (a[0]*a[3]-a[1]*a[2]) % self.m

    def act(self, a, v):
        return ((a[0]*v[0]+a[1]*v[1]) % self.m, (a[2]*v[0]+a[3]*v[1]) % self.m)

    def reduce(self, v):
        """Write D_v = sign * D_w with 0 <= w < d."""
        (a, b), d = v, self.d
        if self.m == d:
            return (a % d, b % d), 1
        return (a % d, b % d), -1 if ((a // d) * b + (b // d) * a) % 2 else 1

    def matrix(self, key, axes):
        r = (1, 0, 0, 1)
        for k, i in zip(key, axes):
            r = self.mul(r, self.power(self.g[i], k))
        return r

    def grid(self, axes):
        return itertools.product(*(range(self.sizes[i]) for i in axes))

    def same(self, v, w, sign=1):
        """Is D_v = sign * D_{F^k w} for some k?"""
        p, s = self.reduce(v)
        return any(self.reduce(self.act(h, w)) == (p, s * sign) for h in self.powers_of_F)


def label_table(lab, orbits):
    """For every nonzero label list all (orbit, index, sign) that give its weight."""
    table = {}
    for o, orbit in enumerate(orbits):
        base, axes = tuple(orbit['base']), orbit['axes']
        for i in range(len(lab.sizes)):
            if i not in axes:
                need(lab.same(lab.act(lab.g[i], base), base), 'omitted axis moves its orbit')
        for index, key in enumerate(lab.grid(axes)):
            v = lab.act(lab.matrix(key, axes), base)
            for h in lab.powers_of_F:
                w, sign = lab.reduce(lab.act(h, v))
                table.setdefault(w, []).append((o, index, sign))
    need((0, 0) not in table and len(table) == lab.d**2 - 1, 'labels are not all covered')
    return table


# --------------------------------------------------- one embedding, sections 3-4

def ordered_roots(axis, values, first):
    """Roots r_0, r_1, ... of P with r_{j+1} = S(r_j)/P'(r_j), proved exactly.

    `first` selects r_0: a pair of integers (reference embedding), a ball that
    contains r_0 and no other root, or None for an arbitrary choice.
    """
    n = axis['n']
    P = acb_poly([embed(c, values) for c in axis['P']])
    S = acb_poly([embed(c, values) for c in axis['S']])
    dP = P.derivative()
    roots = isolate(P)
    slopes = [dP(r) for r in roots]
    if any(s.contains(0) for s in slopes):
        raise MorePrecision('derivative')
    following = []
    for r, s in zip(roots, slopes):
        image = S(r) / s
        # P'(r)^n P(S(r)/P'(r)) is an algebraic integer in H(r).
        small(P(image), abs(s).upper() ** n, 'successor map')
        hits = [k for k, z in enumerate(roots) if z.overlaps(image)]
        if len(hits) != 1:
            raise MorePrecision('successor is ambiguous')
        following.append(hits[0])
    if first is None:
        start = 0
    elif isinstance(first, acb):
        hits = [k for k, z in enumerate(roots) if z.overlaps(first)]
        if len(hits) != 1:
            raise MorePrecision('starting root is ambiguous')
        start = hits[0]
    else:
        start = nearest(roots, acb(arb((int(first[0]), -64)), arb((int(first[1]), -64))))
        need(start is not None, 'starting root is not determined')
    order = [start]
    while following[order[-1]] != start:
        order.append(following[order[-1]])
        need(len(order) <= n, 'successor map is not a cycle')
    need(len(order) == n, 'successor map is not a single cycle')
    return [roots[k] for k in order], [slopes[k] for k in order]


def evaluate(table, axes, sizes, roots, slopes, values):
    """Values of T(r)/prod P'(r) at every tuple of roots, last axis fastest."""
    v = [embed(c, values) for c in table]
    need(len(v) == math.prod(sizes[i] for i in axes), 'table length')
    for position, i in enumerate(axes):
        n = sizes[i]
        inner = math.prod(sizes[j] for j in axes[position+1:])
        outer = len(v) // (n * inner)
        rows = []
        for r, s in zip(roots[i], slopes[i]):
            row = [1 / s]
            for _ in range(n - 1):
                row.append(row[-1] * r)
            rows.append(row)
        x = acb_mat(n, outer * inner, [v[(o*n+k)*inner+j] for k in range(n)
                                       for o in range(outer) for j in range(inner)])
        y = acb_mat(rows) * x
        v = [y[k, o*inner+j] for o in range(outer) for k in range(n) for j in range(inner)]
    return v


def root_of_unity(data, lab, base, place, first):
    """Prove that the cyclotomic table is 2cos(2 pi h t det g/m); return h (section 4).

    Also return the starting roots that were used, because h belongs to them.
    """
    d, m = lab.d, lab.m
    axes = data['cyclotomic']['axes']
    units = [k for k in range(1, m // 2 + 1) if math.gcd(k, m) == 1]
    bits = 600
    while True:
        ctx.prec = bits
        try:
            _, values = base.embedding(place)
            roots, slopes = {}, {}
            for i in axes:
                roots[i], slopes[i] = ordered_roots(data['axes'][i], values, first[i])
            y = evaluate(data['cyclotomic']['table'], axes, lab.sizes, roots, slopes, values)
            cosine = {k: acb(2 * (2 * arb.pi() * k / m).cos()) for k in units}
            found = []
            for key, value in zip(lab.grid(axes), y):
                bound = product((abs(slopes[i][k]).upper() for i, k in zip(axes, key)), arb(1))
                small(product((value - c for c in cosine.values()), acb(1)),
                      bound ** len(units), 'cyclotomic equation')
                hits = [k for k, c in cosine.items() if c.overlaps(value)]
                if len(hits) != 1:
                    raise MorePrecision('cyclotomic value is ambiguous')
                found.append(hits[0])
            break
        except MorePrecision as exc:
            bits *= 2
            need(bits < 2**21, f'{exc}: gave up at {bits} bits')
    # tau = -exp(pi i/d) = exp(2 pi i t/m)
    t = (d + 1) // 2 if d % 2 else d + 1
    h = next(k for k in range(1, m) if math.gcd(k, m) == 1 and k * t % m in (found[0], m - found[0]))
    value_at = dict(zip(lab.grid(axes), found))
    for key in lab.grid(axes):
        k = h * t * lab.det(lab.matrix(key, axes)) % m
        need(value_at[key] == min(k, m - k), 'root of unity does not follow the determinant')
    for i in range(len(lab.sizes)):
        if i not in axes:
            need(lab.det(lab.g[i]) in (1, m - 1), 'omitted axis moves the root of unity')
    return h, bits, [roots[i][0] if i in roots else first[i] for i in range(len(lab.sizes))]


def bits_wanted(data, denominator):
    """A working precision that usually suffices; the checks do not rely on it."""
    size = max(abs(c).bit_length() for o in data['orbits'] for e in o['table'] for c in e)
    return size + log2_upper(denominator) + 600


def identities(data, lab, table, base, place, first, h, bits):
    """Check all identities at one embedding of the base field (sections 3 and 4)."""
    d, m = lab.d, lab.m
    ctx.prec = bits
    _, values = base.embedding(place)
    pairs = [ordered_roots(axis, values, first[i]) for i, axis in enumerate(data['axes'])]
    roots, slopes = [p[0] for p in pairs], [p[1] for p in pairs]
    # |Delta|: product of |P'(r)| over all roots of all period polynomials.
    denominator = product((abs(s).upper() for row in slopes for s in row), arb(1)).upper()
    if bits < bits_wanted(data, denominator):
        raise MorePrecision('denominator', bits_wanted(data, denominator))
    weights = [evaluate(o['table'], o['axes'], lab.sizes, roots, slopes, values) for o in data['orbits']]
    W = {(0, 0): acb(d + 1)}
    for v, sources in table.items():
        o, i, sign = sources[0]
        W[v] = sign * weights[o][i]
        for o, i, sign in sources[1:]:
            small(W[v] - sign * weights[o][i], denominator, 'two formulas for one weight')
    for (a, b), value in W.items():
        if (a, b) != (0, 0):
            w, sign = lab.reduce((-a % m, -b % m))
            small(value * sign * W[w] - (d + 1), denominator, 'overlap')
    tau = [(acb(0, 2 * arb.pi() * ((d + 1) * h * k % (2 * d)) / (2 * d))).exp() for k in range(2 * d)]
    left = acb_mat([[W[a, b] * tau[-a * b % (2 * d)] for b in range(d)] for a in range(d)])
    right = acb_mat([[tau[-2 * b * j % (2 * d)] for j in range(d)] for b in range(d)])
    sums = left * right
    M = acb_mat([[sums[(k - j) % d, j] for k in range(d)] for j in range(d)])
    square = M * M
    C = d * (d + 1)
    for j in range(d):
        for k in range(d):
            small(square[j, k] - C * M[j, k], denominator, 'projector')
    if place == 0:
        need(h == 1, 'reference embedding must give tau itself')
        shift = []
        for r in roots:
            hits = [k for k, z in enumerate(r) if z.overlaps(r[0].conjugate())]
            if len(hits) != 1:
                raise MorePrecision('conjugate root is ambiguous')
            shift.append(hits[0])
            for j, z in enumerate(r):
                if not r[(j + hits[0]) % len(r)].overlaps(z.conjugate()):
                    raise Failure('conjugation is not a shift')
        c = lab.matrix(shift, range(len(shift)))
        for o in data['orbits']:
            v = lab.act(c, tuple(o['base']))
            need(lab.same(((-v[0]) % m, (-v[1]) % m), tuple(o['base'])), 'projector is not Hermitian')
        need(not M[0, 0].contains(0), 'first column vanishes')
    return log2_upper(denominator)


TASK = None


def start_worker(task):
    global TASK
    TASK = task


def at_embedding(place):
    """Run every check at one embedding, raising the precision until it succeeds."""
    data, lab, base, table = TASK
    started = time.time()
    first = [a['root'] if place == 0 else None for a in data['axes']]
    bits = 1000
    try:
        ctx.prec = 600
        h, cyclotomic_bits, first = root_of_unity(data, lab, base, place, first)
        while True:
            try:
                exponent = identities(data, lab, table, base, place, first, h, bits)
                break
            except MorePrecision as exc:
                bits = exc.args[1] if len(exc.args) > 1 else bits + bits // 2
                need(bits < 2**20, f'{exc}: gave up at {bits} bits')
    except Failure as exc:
        print(f'  embedding {place + 1}/{base.n}: FAILED: {exc}', flush=True)
        return {'place': place, 'failure': str(exc)}
    print(f'  embedding {place + 1}/{base.n}: tau -> tau^{h}, denominator < 2^{exponent}, '
          f'{bits} and {cyclotomic_bits} bits, {time.time() - started:.0f} s', flush=True)
    return {'place': place, 'h': h, 'denominator': exponent}


def unique_keys(pairs):
    need(len(dict(pairs)) == len(pairs), 'repeated key')
    return dict(pairs)


def verify(path, jobs=1):
    started = time.time()
    with (gzip.open if path.endswith('.gz') else open)(path, 'rt') as f:
        data = json.load(f, object_pairs_hook=unique_keys)
    check_format(data)
    ctx.prec = 600
    base = Base(data['base'])
    lab = Labels(data)
    for axis in data['axes']:
        need(axis['P'][-1] == axis_one(base) and len(axis['P']) == axis['n'] + 1, 'period polynomial is not monic')
    tables = [o['table'] for o in data['orbits']] + [data['cyclotomic']['table']]
    for entry in itertools.chain(*tables, *(a['P'] + a['S'] for a in data['axes'])):
        need(len(entry) == base.n and all(type(c) is int for c in entry), 'coefficients must be integers')
    table = label_table(lab, data['orbits'])
    d = lab.d
    task = (data, lab, base, table)
    if jobs > 1:
        with concurrent.futures.ProcessPoolExecutor(
                jobs, multiprocessing.get_context('fork'), start_worker, (task,)) as pool:
            reports = list(pool.map(at_embedding, range(base.n)))
    else:
        start_worker(task)
        reports = [at_embedding(place) for place in range(base.n)]
    need(len(reports) == base.n, 'an embedding was not checked')
    for place, report in enumerate(reports):
        need(report['place'] == place and 'failure' not in report,
             f"embedding {place + 1}: {report.get('failure')}")
    print(f'{path}: dimension {d}: exact SIC proved, {d*d} vectors, squared overlap 1/{d+1}, '
          f'{time.time() - started:.0f} s', flush=True)


def axis_one(base):
    """Coordinates of 1 in the lattice basis."""
    n = base.n
    power = fmpq_mat(n, n, [b[i] for i in range(n) for b in base.basis])
    one = power.inv() * fmpq_mat(n, 1, [int(i == 0) for i in range(n)])
    need(all(x.q == 1 for x in one.entries()), '1 is not in the lattice')
    return [int(x.p) for x in one.entries()]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('files', nargs='+')
    parser.add_argument('--jobs', type=int, default=1, help='embeddings checked in parallel')
    if not __debug__:
        parser.error('do not run with -O')
    arguments = parser.parse_args()
    status = 0
    for name in arguments.files:
        try:
            verify(name, arguments.jobs)
        except Exception as exc:
            print(f'{name}: FAILED: {type(exc).__name__}: {exc}')
            status = 1
    sys.exit(status)
