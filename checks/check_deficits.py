"""Total positive excess of binomial masses, by explicit coefficients.
Python 3.9+, standard library only. All arithmetic is rational or integral.
"""
from fractions import Fraction
from math import comb

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def excess(a, b, c, d, count, trials):
    # (b-a+a z)(d-c+c z)^count, divided by b d^count.
    assert 0 < a < b and 0 < c < d and count >= 1
    u = a*d + count*b*c
    v = b*d
    split = u*u // ((a*d)**2 + count*(b*c)**2)
    common = b*d**count

    def term(k):
        if k < 0 or k > count:
            return 0
        return comb(count, k)*c**k*(d-c)**(count-k)

    print(f"n={count+1}  mean={Fraction(u, v)}  m0={split}")
    values = []
    for m in trials:
        assert m >= 1 and u <= v*m
        scale = (v*m)**m
        positive = 0
        cells = []
        prev = 0
        for k in range(m+1):
            t = term(k)
            w = (b-a)*t + a*prev
            prev = t
            approx = comb(m, k)*u**k*(v*m-u)**(m-k)
            difference = approx*common-w*scale
            if difference > 0:
                cells.append(k)
                positive += difference
        values.append(Fraction(positive, scale*common))
        suffix = f"  excess at {cells}" if count == 3000 else ""
        print(f"m={m}  floor(10^18 d_m)={positive*10**18//(scale*common)}{suffix}")
    return values


if __name__ == "__main__":
    assert excess(9, 10, 1, 10, 1, [2]) == [Fraction(8, 25)]
    x = excess(57, 1000, 133, 750000, 3000, range(97, 102))
    assert x[0] > x[1] < x[2] > x[3] < x[4]
    y = excess(999, 1000, 1, 50, 1000, [316, 317])
    assert y[0] > y[1]
    z = excess(213, 500, 17, 1000, 396, [168, 169])
    assert z[0] < z[1]
