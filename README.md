[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/pimeen-cloud/ol-divsumsprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/pimeen-cloud/ol-divsumsprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# Divisor Sum Sprint

A fast, exact Python solver that prints the sum of all positive
divisors, sigma(X), for up to 128 integers X with
2 <= X <= 2^62 - 1.

## Interface

`main.py` (Python 3.13, standard library only) reads the single
`*.in` file in `/input` — a count N followed by N integers, one per
line — and writes one sigma value per line, in input order, to the
matching `*.out` file in `/output`. If `/input` does not exist it
falls back to standard input and output, which is handy for local
testing. Duplicate inputs are answered from a cache, and every run
is deterministic: the same input always produces the same bytes.

## How it works

Sigma is multiplicative, so the job is really fast exact
factorisation of 62-bit integers. The solver layers cheap tests in
front of the one expensive search:

1. **Powers of two** come out in a single step from the
   trailing-zero count of X.
2. **Small prime factors (below 1000)** are stripped with batched
   gcd tests. The small primes are grouped into primorial chunks;
   one C-level `gcd` against a chunk says whether X shares any
   factor with that chunk at all. A large prime or a hard semiprime
   therefore skips Python-level trial division entirely, and only
   chunks that actually hit are walked prime by prime to extract
   exponents.
3. **Primality** of the remaining cofactor is decided exactly with
   the seven-base deterministic Miller-Rabin set that is proven for
   every integer below 2^64, using the built-in modular `pow`.
   Strong pseudoprimes to small prime bases and Carmichael numbers
   are judged correctly.
4. **Perfect powers** are recognised before searching: an exact
   integer square root settles squares, and a float-seeded,
   exactly corrected cube root settles cubes. The root goes back
   through the same pipeline, so composite roots are handled.
5. **Close factors** get a short Fermat probe (24 steps), which
   instantly splits a product of two nearby primes.
6. **Everything else** is split with Pollard's rho in Brent's form,
   accumulating the product of differences and taking a gcd only
   every 128 steps. The polynomial constant and starting point are
   derived from the number being factored, so runs are reproducible
   and no single fixed choice (such as x^2 + 1 from 2) can be
   targeted by an adversarial input; if a search still closes
   without a factor, it retries with fresh parameters. Every split
   part is re-tested for primality before being accepted.

Prime powers are combined with the geometric-series identity
(p^(e+1) - 1) / (p - 1) in exact integer arithmetic, so answers
past 2^64 come out right.

## Measured results

Local machine: Python 3.12 on a shared cloud CPU (the grader runs
Python 3.13), wall time for the whole process including interpreter
start, best/median of 5 runs:

| Case | Result | Time |
| --- | --- | --- |
| Public example, 7 numbers | exact match | 0.045 s |
| Public edges, 23 numbers | exact match | 0.074 s |
| Public practice, 49 numbers | exact match | 0.073 s |
| Public full test, 128 numbers | exact match | 0.126 s |
| Synthetic worst case, 128 numbers incl. 7 semiprimes with both factors near 2^31 and 4 more with both factors above 2^24 | exact vs. constructed factorisation | 0.252 s |
| Stress beyond the stated bounds, 32 semiprimes with both factors near 2^31 | completed | 0.784 s |

All four public examples match their reference outputs byte for
byte, including through a simulated `/input` → `/output` run.
Correctness was also checked against brute-force divisor summation
on 5,198 small cases (every integer from 2 to 1999, 3,000 random
values up to 10^7, and 200 random squares) with zero mismatches,
and against constructed factorisations for hard semiprimes, prime
squares, and prime powers such as 2^61 and 3^39.

The per-test cap is 1.4 s, so even the synthetic worst case above
finishes with roughly 5x headroom on this slower local setup.

## License

MIT — see `LICENSE`.
