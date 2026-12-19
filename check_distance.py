"""Run with Python 3.9+ (standard library only). Reads and writes no files.
Compute exact total variation distances for independent Bernoulli sums.
The displayed integers truncate the distances after scaling. See method.md.
No novelty claim.
"""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

# One probability p, N copies of q, and consecutive trial counts.
EXAMPLES = [
    (Q(57, 1000), 3000, Q(133, 750000), 97, 101),
    (Q(999, 1000), 1000, Q(1, 50), 316, 317),
    (Q(426, 1000), 396, Q(17, 1000), 168, 169),
]


def binomial(n, p):
    """Numerators in order of successes, then their common denominator."""
    if type(n) is not int or n <= 0 or not isinstance(p, Q) or not 0 <= p <= 1:
        raise ValueError("invalid binomial parameters")
    if p == 1:
        return [0]*n + [1], 1
    a, b = p.numerator, p.denominator
    weights = [(b-a)**n]
    for k in range(n):
        v, r = divmod(weights[-1]*(n-k)*a, (k+1)*(b-a))
        assert r == 0
        weights.append(v)
    den = b**n
    assert sum(weights) == den
    return weights, den


def distances(p, n, q, start, stop):
    if not isinstance(p, Q) or not 0 <= p <= 1:
        raise ValueError("invalid single probability")
    row, den = binomial(n, q)
    mean = p+n*q
    if mean <= 0 or start < mean or start > stop:
        raise ValueError("undefined threshold or inadmissible trial count")
    ratio = mean**2 / (p**2 + n*q**2)
    h = ratio.numerator // ratio.denominator
    a, b = p.numerator, p.denominator
    # Convolution with a single independent Bernoulli law.
    w = [(b-a)*x + a*y for x, y in zip(row+[0], [0]+row)]
    den *= b
    assert sum(w) == den
    assert sum(k*z for k, z in enumerate(w)) == mean*den
    values = []
    for m in range(start, stop+1):
        v, scale = binomial(m, mean/m)
        overlap = min(len(w), len(v))
        total = sum(abs(w[k]*scale-v[k]*den) for k in range(overlap))
        total += sum(w[overlap:])*scale + sum(v[overlap:])*den
        values.append(Q(total, 2*den*scale))
    return mean, ratio, h, values


def controls():
    assert distances(Q(9, 10), 1, Q(1, 10), 2, 2)[3] == [Q(8, 25)]
    _, _, h, v = distances(Q(3, 10), 9, Q(3, 10), 8, 12)
    assert h == 10 and v[0] > v[1] > v[2] == 0 < v[3] < v[4]
    assert distances(Q(1), 1, Q(1), 2, 2)[3] == [0]
    for bad in [(Q(2), 1, Q(1, 2), 2, 2), (Q(1), 1, Q(1, 2), 1, 2)]:
        try:
            distances(*bad)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid input accepted")
    print("Controls: d_2 = 8/25 and the equal-probability minimum is zero.")


if __name__ == "__main__":
    controls()
    targets = [(103, [61870715915428, 48888177713407, 48888405154058,
                      48888175250969, 55554279969041]),
               (315, [2665077925632860, 2654938869130564]),
               (173, [997654573856813, 1001892453589859])]
    assert len(EXAMPLES) == len(targets)
    for spec, (split, expected) in zip(EXAMPLES, targets):
        mean, ratio, h, v = distances(*spec)
        p, n, q, start, stop = spec
        floors = [x.numerator*10**18 // x.denominator for x in v]
        assert h == split and floors == expected
        print(f"n={n+1}  mean={mean}  ratio={ratio}  m0={h}")
        print(f"m={start}..{stop}  floor(10^18 d_m) = {floors}")
        violations = []
        for m, x, y in zip(range(start, stop), v, v[1:]):
            assert m+1 <= h or m > h
            predicted = "<=" if m+1 <= h else ">="
            observed = "<" if y < x else ">" if y > x else "="
            print(f"d_{m+1} vs d_{m}  predicted {predicted}  observed {observed}")
            if (m+1 <= h and y > x) or (m > h and y < x):
                violations.append(m)
        assert violations
        if len(v) == 5:
            assert v[0] > v[1] < v[2] > v[3] < v[4]
