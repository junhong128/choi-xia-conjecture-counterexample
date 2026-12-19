#!/usr/bin/env python3
"""Python stdlib only, exact integers.

Exact d_m = d_TV(L(W), Bin(m, lambda/m)) for W = sum of independent Bernoulli(p_i) given in groups.
All quantities are integers over explicit common denominators; no floating point enters any decision.

Usage:
  python3 -I -B checks/c02_exact_groups.py SPEC M1 M2 ...
SPEC: comma list of a/b*count (rational p = a/b in (0,1), count copies), e.g. 999/1000*1,1/50*1000
Output: lambda, sum p^2, m0 = floor(lambda^2/sum p^2) (exact), each d_m as an exact fraction summary
(numerator/denominator digit counts, SHA-256 of 'num/den', 40-digit truncated decimal), and the exact sign of
d_{m+1} - d_m for consecutive listed m, labelled against the conjectured pattern.
"""
import sys, hashlib
from fractions import Fraction as F
from math import comb


def parse(spec):
    groups = []
    for part in spec.split(','):
        p, c = part.split('*')
        a, b = p.split('/')
        a, b, c = int(a), int(b), int(c)
        if not (0 < a < b) or c < 1:
            raise ValueError('need 0 < a/b < 1 and count >= 1')
        groups.append((a, b, c))
    return groups


def pmf_numerators(groups):
    """Return (nums, den): P(W=k) = nums[k]/den exactly."""
    nums, den = [1], 1
    for a, b, c in groups:
        g = [comb(c, j) * a ** j * (b - a) ** (c - j) for j in range(c + 1)]  # over b**c
        out = [0] * (len(nums) + c)
        for i, x in enumerate(nums):
            if x:
                for j, y in enumerate(g):
                    out[i + j] += x * y
        nums, den = out, den * b ** c
    assert sum(nums) == den
    return nums, den


def dec(fr, digits=40):
    """Truncated decimal expansion of a nonnegative Fraction (exact integer arithmetic)."""
    n, d = fr.numerator, fr.denominator
    ip = n // d
    r = n - ip * d
    s = []
    for _ in range(digits):
        r *= 10
        s.append(str(r // d))
        r -= (r // d) * d
    return '%d.%s' % (ip, ''.join(s))


def main():
    groups = parse(sys.argv[1])
    ms = [int(x) for x in sys.argv[2:]]
    lam = sum(F(a, b) * c for a, b, c in groups)
    s2 = sum(F(a, b) ** 2 * c for a, b, c in groups)
    ratio = lam * lam / s2
    m0 = ratio.numerator // ratio.denominator
    n = sum(c for _, _, c in groups)
    nums, den = pmf_numerators(groups)
    print('SPEC', sys.argv[1])
    print('n =', n, ' lambda =', lam, '=', dec(lam, 12), ' sum p_i^2 =', s2, '=', dec(s2, 12))
    print('lambda^2/sum p_i^2 =', dec(ratio, 12), ' m0 = floor =', m0)
    vals = {}
    for m in ms:
        ln, ld = lam.numerator, lam.denominator
        if ln > ld * m:
            raise ValueError('m < lambda')
        # Bin(m, ln/(ld m)): b_k = C(m,k) ln^k (ld m - ln)^(m-k) / (ld m)^m
        bd = (ld * m) ** m
        r = ld * m - ln
        bn = [comb(m, k) * ln ** k * r ** (m - k) for k in range(m + 1)]
        assert sum(bn) == bd
        K = max(len(nums), len(bn))
        tot = 0
        for k in range(K):
            x = nums[k] if k < len(nums) else 0
            y = bn[k] if k < len(bn) else 0
            tot += abs(x * bd - y * den)
        d = F(tot, 2 * den * bd)
        vals[m] = d
        h = hashlib.sha256(('%d/%d' % (d.numerator, d.denominator)).encode()).hexdigest()
        print('m=%d  d_m = %s...  (num %d digits, den %d digits, sha256(num/den) %s)' % (
            m, dec(d, 40), len(str(d.numerator)), len(str(d.denominator)), h[:16]))
    for m in ms:
        if m + 1 in vals:
            diff = vals[m + 1] - vals[m]
            sign = '>' if diff > 0 else ('<' if diff < 0 else '=')
            tag = ''
            if m + 1 <= m0 and diff > 0:
                tag = '   VIOLATION (a): m+1 <= m0 and d_{m+1} > d_m'
            if m >= m0 + 1 and diff < 0:
                tag = '   VIOLATION (b): m >= m0+1 and d_{m+1} < d_m'
            print('d_%d - d_%d %s 0 exactly; |diff| = %s...%s' % (m + 1, m, sign, dec(abs(diff), 30), tag))


if __name__ == '__main__':
    main()
