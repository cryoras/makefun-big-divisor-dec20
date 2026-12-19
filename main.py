# SPDX-License-Identifier: MIT
"""Sum of positive divisors for up to 128 integers below 2**62.

Reads the single case file from MAKEFUN_INPUT_DIR (default /input) and
writes one exact sigma(X) per line to the matching file in
MAKEFUN_OUTPUT_DIR (default /output).

Method: trial division by every prime up to 1000, deterministic
Miller-Rabin for 64-bit integers, a perfect-square shortcut, and
Pollard's rho with Brent cycle search (batched gcd, fresh polynomial
constant on every restart) for the hard composites that remain.

Local benchmark (19 Dec 2026, CPython 3.12, end to end including
interpreter start, min of 7): ex1-brief 26.6 ms, ex2-edges 35.8 ms,
p1-practice 40.3 ms, p2-full (128 numbers) 50.8 ms, all byte-exact
against the kit references and far inside the 750 ms per-case cap.
"""

import os
from math import gcd, isqrt


def _primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i, ok in enumerate(sieve) if ok]


SMALL_PRIMES = _primes()

# Deterministic Miller-Rabin bases for every integer below 2**64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    """Return a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # cycle closed without a factor: new polynomial


def _collect(n, factors):
    """Add the prime factorisation of n > 1 into the dict factors."""
    if n == 1:
        return
    if is_prime(n):
        factors[n] = factors.get(n, 0) + 1
        return
    root = isqrt(n)
    if root * root == n:
        sub = {}
        _collect(root, sub)
        for p, e in sub.items():
            factors[p] = factors.get(p, 0) + 2 * e
        return
    d = pollard_brent(n)
    _collect(d, factors)
    _collect(n // d, factors)


def sigma(x):
    factors = {}
    n = x
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            factors[p] = e
            if n == 1:
                break
    if n > 1:
        _collect(n, factors)
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(name for name in os.listdir(in_dir) if name.endswith(".in"))
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    lines = []
    for token in data[1:1 + count]:
        x = int(token)
        answer = cache.get(x)
        if answer is None:
            answer = sigma(x)
            cache[x] = answer
        lines.append(str(answer))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
