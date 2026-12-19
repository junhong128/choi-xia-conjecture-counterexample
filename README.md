# A Candidate Counterexample to the Choi–Xia Conjecture on Binomial Approximation

**JunHong Ong** · [@junhong128](https://github.com/junhong128)  
Computer science undergraduate, Georgia Institute of Technology · Independent research

**v0.1.0 · Candidate counterexample · Independent human review pending**  
3,001-trial example recorded 19 December 2026 · Other two examples recorded 15 December 2026 · Note prepared 19 December 2026

For the sum of [3001 independent Bernoulli trials](probabilities.txt), the total variation distance to a binomial distribution of the same mean has **two strict local minima, at 98 and 100 trials**. The conjecture predicts a decrease through **103 trials**. The distance rises from 98 to 99.

## The monotonicity conjecture

Let $W$ be the sum of $n$ independent Bernoulli random variables with success probabilities $p_i$. Write $\lambda=\sum_i p_i>0$. For positive integers $m\ge\lambda$ put

$$
d_m=d_{\rm TV}\big(\mathcal L(W),\operatorname{Bin}(m,\lambda/m)\big),
\qquad m_0=\left\lfloor\frac{\lambda^2}{\sum_i p_i^2}\right\rfloor .
$$

Total variation is half the sum of the absolute differences of the point probabilities. In the unnumbered conjecture in [Remark 1.2, p. 1142](https://doi.org/10.1214/aoap/1037125856) of their 2002 paper, Choi and Xia propose that $d_m$ decreases for $m\le m_0$ and increases for $m>m_0$.

Take one probability $57/1000$ and 3000 copies of $133/750000$. Then $\lambda=589/1000$ and the ratio inside the floor is $360375/3473$. The table gives exact integer truncations. Each comparison uses the full rational distances.

| $m$ | Predicted change from $m-1$ | Observed change | $\lfloor10^{18}d_m\rfloor$ |
|---:|---|---|---:|
| 97 | — | — | 61870715915428 |
| 98 | Decrease | Decrease | 48888177713407 |
| 99 | Decrease | **Increase** | **48888405154058** |
| 100 | Decrease | Decrease | 48888175250969 |
| 101 | Decrease | Increase | 55554279969041 |

Two other examples test opposite sides of the proposed split. For $n=1001$ the calculation gives $d_{317}<d_{316}$ with $m_0=315$. For $n=397$ it gives $d_{169}>d_{168}$ with $m_0=173$. All three comparisons contradict even weak monotonicity within the indicated ranges.

## How to check the result

- **With Python.** Run `python3 check_distance.py` and compare the [expected output](check-output.txt). This sums absolute differences over the full support.
- **By summing probability excesses.** Run `python3 checks/check_deficits.py` and compare the [expected output](checks/deficits-output.txt). This uses explicit coefficients and only the cells where the binomial probability is larger.
- **With the original calculation.** The [grouped calculation](checks/c02_exact_groups.py) and its recorded outputs for [1001 trials](checks/c02_exact_A20.txt) and [397 trials](checks/c02_exact_B173.txt) cover longer ranges.

All three programs use exact rational arithmetic and only the standard library, with Python 3.9 or later and assertions enabled. See [computational methods](method.md) for assumptions and reproduction details.

## Scope and review status

The conjecture gives no explicit lower cutoff for $m$. This note uses all positive integers for which the binomial law is defined. Table 1 of the paper includes $m=48$ for $n=81$. The condition $m\ge n$ appears in the proof section. Every comparison here lies below $n$, so the examples leave monotonicity for $m\ge n$ open and do not challenge Theorem 1.1, which starts at a threshold at least $n$. No comparison across the split or claim of global minimality is needed.

This note makes no assertion about priority. The wording was compared with [a paginated reproduction of the journal text](https://www.researchgate.net/publication/38340020_Approximating_the_number_of_successes_in_independent_trials_Binomial_versus_Poisson), pp. 1140–1143. The later checks were performed with the proposed result visible. Two searches for earlier results, the last on 19 December 2026, found none resolving this conjecture. In [Theorems 6 and 7](https://arxiv.org/pdf/1010.2043#page=5), Yu restates the restricted total variation result and treats relative entropy separately. Independent human review remains open.

## Use of AI

Claude Opus 5.5, Claude Mythos 5.2 and Codex (GPT-6) agents assisted with identifying the counterexample, computational verification, and developing the mathematical arguments.
