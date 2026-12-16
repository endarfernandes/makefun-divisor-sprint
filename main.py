#!/usr/bin/env python3
"""Divisor Sum Sprint: sigma(X) for X < 2^62, exact and fast.

Method:
  * strip small prime factors (< 1000) with batch gcd against primorial
    chunks (one C-level gcd per chunk instead of 168 trial divisions);
  * deterministic Miller-Rabin for n < 2^64 (size-tiered base sets);
  * perfect-square shortcut via isqrt (squares of large primes would
    otherwise cost a full Pollard-rho search);
  * remaining composites: Pollard-Brent rho with unrolled inner loops,
    run first with a step budget; if the factor is still unfound (so it
    is large), try a Pollard p-1 stage -- pow() runs in C, so raising
    to the lcm(1..10000) exponent is cheap and catches factors whose
    p-1 is smooth -- then resume Brent where it left off.  Brent retries
    with new constants whenever a run collapses to gcd == n.

Everything is deterministic: fixed starts and constants, no randomness.
"""
import os
import sys
from math import gcd, isqrt, prod


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(limit) if sieve[i]]


_SMALL = _primes_below(1000)

# Primorial chunks: products of consecutive small primes, each < 2^256.
_CHUNKS = []
_prod = 1
_group = []
for _p in _SMALL:
    if _prod.bit_length() + _p.bit_length() > 256 and _group:
        _CHUNKS.append((_prod, _group))
        _prod = 1
        _group = []
    _prod *= _p
    _group.append(_p)
if _group:
    _CHUNKS.append((_prod, _group))

# Deterministic Miller-Rabin base sets.
_MR_SMALL = (2, 3, 5, 7)          # valid for n < 3_215_031_751
_MR_MED = (2, 3, 5, 7, 11)        # valid for n < 4_759_123_141
_MR_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # n < 2^64


def _is_prime(n):
    """Deterministic for n < 2^64.  Caller guarantees n odd, n > 2, and
    no prime factor below 1000."""
    if n < 3215031751:
        bases = _MR_SMALL
    elif n < 4759123141:
        bases = _MR_MED
    else:
        bases = _MR_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def _brent_gen(n, budget_r):
    """Pollard-Brent rho generator.

    Yields None once when the phase size first exceeds budget_r (the
    caller may then try another method), and finally returns a
    nontrivial factor of the composite n.  Retries with new constants
    whenever a run collapses to gcd == n.
    """
    _gcd = gcd
    c = 1
    yielded = False
    while True:
        y = 2
        r = 1
        g = 1
        x = ys = 0
        while g == 1:
            if r > budget_r and not yielded:
                yielded = True
                yield None
            x = y
            rr = r
            while rr >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rr -= 8
            while rr:
                y = (y * y + c) % n
                rr -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                m = 64 if r - k > 64 else r - k
                q = 1
                mm = m
                while mm >= 4:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    mm -= 4
                while mm:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    mm -= 1
                g = _gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Backtrack one step at a time from the last batch start.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = _gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


# Pollard p-1 stage exponents, built lazily: lcm(1..1000) followed by
# the ratios lcm(1..2000)/lcm(1..1000), lcm(1..5000)/lcm(1..2000),
# lcm(1..10000)/lcm(1..5000).
_P1 = None


def _p_minus_1(n):
    """Try to split composite n via Pollard p-1.  Stages run
    B = 1000, 2000, 5000, 10000, stopping early for smaller n (where
    Brent's expected remaining work is less, so a long p-1 stage is
    not worth its pow() cost).  Returns a factor or None."""
    global _P1
    if _P1 is None:
        def lcm_exponent(limit, primes):
            parts = []
            for p in primes:
                pe = p
                while pe * p <= limit:
                    pe *= p
                parts.append(pe)
            return prod(parts)

        primes = _primes_below(10001)
        exps = [lcm_exponent(b, [p for p in primes if p <= b])
                for b in (1000, 2000, 5000, 10000)]
        _P1 = (exps[0], exps[1] // exps[0], exps[2] // exps[1],
               exps[3] // exps[2])
    bits = n.bit_length()
    stages = 3 if bits >= 52 else 2
    for base in (2, 3):
        a = pow(base, _P1[0], n)
        g = gcd(a - 1, n)
        stage = 1
        while g == 1 and stage < stages:
            a = pow(a, _P1[stage], n)
            g = gcd(a - 1, n)
            stage += 1
        if g == 1:
            return None
        if g != n:
            return g
        # g == n: both factors became smooth at the same stage; a
        # different base may separate them.  Rare; Brent is fallback.
    return None


def _find_factor(n):
    """Nontrivial factor of composite n (no prime factor < 1000,
    not a perfect square)."""
    gen = _brent_gen(n, 1024)
    try:
        next(gen)  # runs until the budget yield, or returns a factor
    except StopIteration as done:
        return done.value
    # Budget exhausted: the smallest factor is large.  A p-1 stage is
    # cheap (C-level pow) and often splits such n outright.
    d = _p_minus_1(n)
    if d is not None:
        gen.close()
        return d
    try:
        next(gen)
    except StopIteration as done:
        return done.value
    raise AssertionError("brent generator yielded twice")


def _factor_into(n, out):
    """Append prime factors (with multiplicity) of n to out.
    n > 1 has no prime factor below 1000."""
    while n > 1:
        r = isqrt(n)
        if r * r == n:
            if r < 1000:
                _factor_small(r, out)
                _factor_small(r, out)
            else:
                _factor_into(r, out)
                _factor_into(r, out)
            return
        if _is_prime(n):
            out.append(n)
            return
        d = _find_factor(n)
        if d > n // d:
            d = n // d
        _factor_into(d, out)
        n //= d


def _factor_small(n, out):
    for p in _SMALL:
        if p * p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
    if n > 1:
        out.append(n)


def sigma(x):
    if x == 1:
        return 1
    factors = []
    n = x
    for chunk_prod, group in _CHUNKS:
        if n == 1:
            break
        if gcd(n, chunk_prod) == 1:
            continue
        for p in group:
            if n % p == 0:
                while n % p == 0:
                    factors.append(p)
                    n //= p
                if n == 1:
                    break
    if n > 1:
        if n < 1000000:
            _factor_small(n, factors)
        else:
            _factor_into(n, factors)
    factors.sort()
    result = 1
    i = 0
    nf = len(factors)
    while i < nf:
        p = factors[i]
        e = 1
        i += 1
        while i < nf and factors[i] == p:
            e += 1
            i += 1
        if e == 1:
            result *= p + 1
        else:
            result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    count = nums[0]
    cache = {}
    out = []
    for x in nums[1:1 + count]:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        out.append(str(v))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = "/input"
    out_dir = "/output"
    if os.path.isdir(in_dir) and os.path.isdir(out_dir):
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
        if names:
            name = names[0]
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
            result = solve(data)
            with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
                fh.write(result)
            return
    # Fallback for local testing.
    sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
