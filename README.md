# Divisor Sum Sprint

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/endarfernandes/makefun-divisor-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/endarfernandes/makefun-divisor-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Computes sigma(X), the sum of all positive divisors, for up to 128 integers
`2 <= X <= 2^62 - 1`, exactly (Python big integers), as fast as possible.

## Run

`python3 -P -s main.py` — reads the single `/input/<id>.in` file and writes
`/output/<id>.out`. If those directories are absent it falls back to
stdin/stdout (for local testing). Python 3.13, standard library only.

Input: first line `N`, then `N` lines each holding one `X`.
Output: one exact decimal sigma(X) per line, in input order.

## Method

1. Duplicate inputs are answered from a cache.
2. Small prime factors (< 1000) are stripped with batch gcd against
   primorial chunks (one C-level gcd per chunk instead of 168 trial
   divisions per number).
3. Remaining factors are tested with deterministic Miller-Rabin for
   n < 2^64 (the known 7-base set), so strong pseudoprimes and Carmichael
   numbers are classified correctly.
4. Perfect squares are detected with `isqrt` and factored via their root
   (avoids a full Pollard-rho search for squares of large primes).
5. Remaining composites are factored with Pollard-Brent rho (unrolled
   inner loops, batched gcd, retries with new constants whenever a run
   collapses to gcd == n). Brent first runs with a step budget; if the
   factor is still unfound it must be large, so a Pollard p-1 stage is
   tried next — `pow()` runs in C, making the lcm(1..5000) exponent
   cheap, and it splits numbers whose factor p has smooth p-1 — before
   Brent resumes where it left off. (CRT-packing several rho walks into
   one big integer was measured and rejected: big-int multiply-mod cost
   grows quadratically with the packed size.)
6. sigma is assembled from the prime factorisation as
   prod (1 + p + ... + p^e).

The algorithm is deterministic: fixed polynomial constants and starts,
no randomness.
