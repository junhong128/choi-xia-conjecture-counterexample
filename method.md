# Computational checks

[Return to the note](README.md) · [Success probabilities](probabilities.txt)

The three calculations use the same independent trials and a binomial approximation with the same mean. The proposed values were known during preparation of this note. All comparisons use integers or exact fractions. The displayed truncations play no part in deciding a sign.

The two expected outputs were transcribed from earlier calculations. On 19 December 2026, both scripts reproduced their respective outputs byte for byte under Python 3.12.16 with assertions enabled.

## 1. Absolute differences on the whole support

Run `python3 check_distance.py` with Python 3.9 or later and assertions enabled. Compare the [expected output](check-output.txt).

The [script](check_distance.py) checks the counts and probabilities, the positive mean and the admissible range of $m$. For the $N$ trials with probability $q=a/b<1$, the numerators over $b^N$ start at $(b-a)^N$ and satisfy

$$
w_{k+1}=w_k\frac{(N-k)a}{(k+1)(b-a)}.
$$

This is the ratio of consecutive terms in the binomial formula. Every division must be exact. For probability one all mass goes to $N$. Convolution with the single Bernoulli trial of probability $p$ replaces the mass at $k$ by $(1-p)$ times that mass plus $p$ times the preceding mass. The program checks normalization and mean, then computes the approximating binomial by the same recurrence.

With numerators $u_k,v_k$ and denominators $D,E$, the distance is $\sum_k|Eu_k-Dv_k|/(2DE)$. Terms beyond the shorter support contribute their full mass to the sum before division by two. The program checks both the conjectured direction and the actual sign inside each range. For display it multiplies each rational by $10^{18}$ and rounds down by integer division.

For probabilities $9/10$ and $1/10$, the masses are $(9,82,9)/100$ against $(25,50,25)/100$ at $m=2$, giving $8/25$. Ten equal probabilities $3/10$ give distance zero at $m=10$ and the predicted directions nearby. The controls also cover certain successes, a probability above one and $m<\lambda$.

## 2. Binomial excesses

Run `python3 checks/check_deficits.py` and compare the [expected output](checks/deficits-output.txt).

The [second script](checks/check_deficits.py) evaluates individual coefficients of

$$
(1-p+pz)(1-q+qz)^N,\qquad (1-\lambda/m+(\lambda/m)z)^m
$$

using binomial coefficients and integer powers. These are the probability generating polynomials by independence. The signed differences of two normalized distributions sum to zero. Thus the sum of positive excesses of the approximating law equals half the sum of absolute differences. The approximating law vanishes above $m$, so no positive excess can occur there. The output lists the scaled distances and, for the 3001-trial example, all positive cells. For $m=98,99,100$ in the 3001-trial example only cell $2$ contributes.

## 3. Original grouped calculation

Run the [original program](checks/c02_exact_groups.py) with the two sets of arguments below. Compare the outputs for [1001 trials](checks/c02_exact_A20.txt) and [397 trials](checks/c02_exact_B173.txt).

```sh
python3 checks/c02_exact_groups.py '999/1000*1,1/50*1000' 314 315 316 317 318 319 320 321 322 323 324 325 326
python3 checks/c02_exact_groups.py '426/1000*1,17/1000*396' 167 168 169 170 171 172 173 174 175
```

This calculation convolves groups using explicit binomial coefficients, then takes the full absolute difference sum. It prints truncated decimal expansions by integer division, short hashes of reduced fractions and signs of exact consecutive differences. The 3001-trial example was recorded later, on 19 December 2026.
