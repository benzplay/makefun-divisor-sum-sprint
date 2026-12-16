"""Sum of divisors for up to 128 integers below 2^62.

Strategy: strip small prime factors by trial division, split perfect
squares with isqrt, decide primality with a deterministic Miller-Rabin
base set for < 2^64, and split what remains with Pollard-Brent rho
(retrying with a new polynomial constant whenever a cycle closes
without yielding a factor).  Sigma is multiplicative, so it is built
from the prime factorisation; repeated inputs are cached.
"""

import os
from math import gcd, isqrt

# Primes below 1000, generated once at import by a tiny sieve.
def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(limit) if sieve[i]]


_SMALL = _primes_below(1000)

# Deterministic for every n < 2^64 (well-known seven-base set).
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64; n odd, no small factor."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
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


def _rho(n):
    """One nontrivial factor of composite n via Pollard-Brent."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = 128 if r - k > 128 else r - k
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            # The batch caught both factors; replay it one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Cycle closed with no factor (e.g. x^2 + 1 traps): new constant.
        c += 1


def _factor_into(n, counts):
    """Add the prime factorisation of n > 1 into dict counts."""
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        # Trial division by small primes.
        for p in _SMALL:
            if p * p > m:
                break
            if m % p == 0:
                e = 0
                while m % p == 0:
                    m //= p
                    e += 1
                counts[p] = counts.get(p, 0) + e
                if m == 1:
                    break
        if m == 1:
            continue
        # Perfect square: factor the root once, double exponents later
        # by pushing it twice (cheap; squares of large primes are common).
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        if _is_prime(m):
            counts[m] = counts.get(m, 0) + 1
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)


def sigma(n, cache):
    hit = cache.get(n)
    if hit is not None:
        return hit
    counts = {}
    _factor_into(n, counts)
    total = 1
    for p, e in counts.items():
        # 1 + p + ... + p^e, exact at any size.
        total *= (pow(p, e + 1) - 1) // (p - 1)
    cache[n] = total
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    numbers = [int(tok) for tok in data[1 : 1 + int(data[0])]]
    cache = {}
    out = "\n".join(str(sigma(n, cache)) for n in numbers) + "\n"
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name.rsplit(".", 1)[0] + ".out"), "w") as fh:
        fh.write(out)


if __name__ == "__main__":
    main()
