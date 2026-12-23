#!/usr/bin/env python3
"""Print the fiducial vector of a certificate file to any number of digits.

usage: python fiducial.py data/sic77.json.gz [--digits 50] [--displace a b]

Every printed real and imaginary part is correct to the requested number of
digits after the decimal point.  All d^2-1 squared overlaps of the printed
decimals are then computed directly from the definition as a cross-check.
The proof that the vector is an exact SIC fiducial is verify.py, not this check.
"""
import argparse
import gzip
import json
import sys

from flint import acb, acb_mat, arb, ctx

from verify import Base, Labels, MorePrecision, evaluate, label_table, log2_upper, ordered_roots


def fiducial(data, digits):
    lab = Labels(data)
    table = label_table(lab, data['orbits'])
    bits = 1000
    while True:
        ctx.prec = bits
        try:
            psi = first_column(data, lab, table)
            if all(log2_upper(x.rad()) < -3.33 * digits - 10 for z in psi for x in (z.real, z.imag)):
                return psi
        except MorePrecision:
            pass
        bits *= 2


def first_column(data, lab, table):
    d = lab.d
    base = Base(data['base'])
    _, values = base.embedding(0)
    pairs = [ordered_roots(axis, values, axis['root']) for axis in data['axes']]
    roots, slopes = [p[0] for p in pairs], [p[1] for p in pairs]
    weights = [evaluate(o['table'], o['axes'], lab.sizes, roots, slopes, values) for o in data['orbits']]
    # M[j][0] = sum over b of W_(a,b) tau^(-ab-2bj) with a = -j.
    tau = [acb(0, arb.pi() * ((d + 1) * k % (2 * d)) / d).exp() for k in range(2 * d)]
    column = []
    for j in range(d):
        a, total = -j % d, acb(0)
        for b in range(d):
            if (a, b) == (0, 0):
                w = acb(d + 1)
            else:
                o, i, sign = table[a, b][0]
                w = sign * weights[o][i]
            total += w * tau[-(a * b + 2 * b * j) % (2 * d)]
        column.append(total)
    if not column[0].real > 0:
        raise MorePrecision('first entry')
    norm = (d * (d + 1) * column[0].real).sqrt()
    return [c / norm for c in column]


def displaced(psi, a, b):
    d = len(psi)
    phase = [acb(0, arb.pi() * ((d + 1) * (a * b + 2 * b * j) % (2 * d)) / d).exp() for j in range(d)]
    out = [None] * d
    for j in range(d):
        out[(j + a) % d] = phase[j] * psi[j]
    return out


def largest_error(decimals):
    """Largest error among the squared norm and the d^2-1 squared overlaps."""
    d = len(decimals)
    v = [acb(arb(x), arb(y)) for x, y in decimals]
    w = [acb(0, 2 * arb.pi() * k / d).exp() for k in range(d)]
    products = acb_mat([[v[j].conjugate() * v[(j + a) % d] for a in range(d)] for j in range(d)])
    overlaps = acb_mat([[w[b * j % d] for j in range(d)] for b in range(d)]) * products
    worst = 0.0
    for b in range(d):
        for a in range(d):
            z = overlaps[b, a]
            target = arb(1) if a == b == 0 else arb(1) / (d + 1)
            error = z.real * z.real + z.imag * z.imag - target
            assert error.is_finite()
            worst = max(worst, float(abs(error.mid())) + float(error.rad()))
    return worst


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('file')
    parser.add_argument('--digits', type=int, default=50)
    parser.add_argument('--displace', type=int, nargs=2, default=(0, 0), metavar=('A', 'B'))
    arguments = parser.parse_args()
    with gzip.open(arguments.file, 'rt') as f:
        data = json.load(f)
    psi = displaced(fiducial(data, arguments.digits), *arguments.displace)
    n = arguments.digits
    decimals = []
    for z in psi:
        pair = []
        for x in (z.real, z.imag):
            scaled = int((x * arb(10)**n + arb(1) / 2).floor().mid().unique_fmpz())
            sign, digits = '-' if scaled < 0 else '', str(abs(scaled)).rjust(n + 1, '0')
            pair.append(f'{sign}{digits[:-n]}.{digits[-n:]}')
        decimals.append(pair)
        print(*pair)
    ctx.prec = int(3.33 * n) + 100
    print(f'largest error in {len(psi)**2 - 1} squared overlaps and the norm: '
          f'{largest_error(decimals):.1e}', file=sys.stderr)
