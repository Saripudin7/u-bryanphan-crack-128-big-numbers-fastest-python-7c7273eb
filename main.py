# SPDX-License-Identifier: MIT
"""Factor up to 128 integers below 2^62 into primes, fast in pure Python.

Strategy: strip prime factors below 5000 with one gcd against their
primorial (the gcd is squarefree, so its prime factors are easy to
recover), recognise prime squares with isqrt, decide primality with a
deterministic Miller-Rabin test (tiered first-prime bases for smaller
inputs, the seven bases known to decide every number below 2^64 for
large ones), and split what remains with Pollard's rho using Brent's
cycle search and batched gcds. Results are cached, so repeated inputs
are free. Everything is deterministic: the rho polynomial starts at
x^2 + 1 and only moves to x^2 + 2, x^2 + 3, ... if an attempt fails.
"""

import os
from math import gcd, isqrt, prod


def _small_primes(limit=5000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    primes = []
    i = sieve.find(1)
    while i != -1:
        primes.append(i)
        i = sieve.find(1, i + 1)
    return primes


SMALL = _small_primes()
PRIMORIAL = prod(SMALL)
# A leftover with no prime factor below 5000 and below 5003**2 is prime.
PRIME_CUTOFF = 5003 * 5003


def is_prime(n):
    """Deterministic Miller-Rabin for n below 2^62 (n odd, > 25e6)."""
    if n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


def pollard_rho(n):
    """Return a nontrivial divisor of composite n (Brent's variant)."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 2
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
            if r > 1 << 21:  # unlucky polynomial; try the next one
                break
        if g == n:  # batch overshot: replay it one step at a time
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1


_cache = {}


def factor_line(n):
    """Prime factors of n in non-decreasing order, space separated."""
    cached = _cache.get(n)
    if cached is not None:
        return cached
    factors = []
    m = n
    g = gcd(m, PRIMORIAL)
    if g > 1:
        # g is the product of the distinct primes below 5000 dividing
        # m. Walk the small primes, but stop once p*p > g: whatever
        # is left of g then is a single prime.
        for p in SMALL:
            if p * p > g:
                break
            if g % p == 0:
                g //= p
                if p == 2:
                    t = (m & -m).bit_length() - 1
                    factors.extend([2] * t)
                    m >>= t
                else:
                    while m % p == 0:
                        factors.append(p)
                        m //= p
                if g == 1:
                    break
        if g > 1:
            while m % g == 0:
                factors.append(g)
                m //= g
    stack = [m] if m > 1 else []
    while stack:
        x = stack.pop()
        if x < PRIME_CUTOFF:
            factors.append(x)
            continue
        root = isqrt(x)
        if root * root == x:
            stack.append(root)
            stack.append(root)
        elif is_prime(x):
            factors.append(x)
        else:
            d = pollard_rho(x)
            stack.append(d)
            stack.append(x // d)
    factors.sort()
    line = " ".join(map(str, factors))
    _cache[n] = line
    return line


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        numbers = list(map(int, f.read().split()))
    count = numbers[0]
    answers = [factor_line(x) for x in numbers[1 : 1 + count]]
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
