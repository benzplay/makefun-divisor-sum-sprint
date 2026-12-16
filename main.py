"""Sum of divisors for up to 128 integers below 2^62.

Strategy: strip small prime factors with primorial-chunk gcds, split perfect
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

# The small primes grouped into chunks whose product stays under 2^512.
# One C-level gcd against a chunk tells whether any prime in it divides
# the number, so a large prime or semiprime costs three gcds instead of
# 168 Python-level trial divisions; only a chunk that hits is scanned
# prime by prime to pull out exponents.
_CHUNKS = []
_cur, _prod = [], 1
for _p in _SMALL:
    if _prod * _p >= 1 << 512 and _cur:
        _CHUNKS.append((_prod, tuple(_cur)))
        _cur, _prod = [], 1
    _cur.append(_p)
    _prod *= _p
if _cur:
    _CHUNKS.append((_prod, tuple(_cur)))
del _cur, _prod, _p

# Deterministic for every n < 2^64 (well-known seven-base set).
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64; n odd, no small factor."""
    # Fewer bases decide smaller n (Jaeschke's thresholds); the full
    # seven-base set is only needed near the top of the range.
    if n < 1373653:
        bases = (2, 3)
    elif n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = _BASES
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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
                step = 256 if r - k > 256 else r - k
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


def _strip_small(n, counts):
    """Remove prime factors below 1000 from n, recording exponents."""
    m = n
    for prod, primes in _CHUNKS:
        if primes[0] * primes[0] > m:
            break
        g = gcd(m, prod)
        if g == 1:
            continue
        for p in primes:
            if g % p == 0:
                e = 0
                while m % p == 0:
                    m //= p
                    e += 1
                counts[p] = counts.get(p, 0) + e
                if m == 1:
                    return 1
    return m


def _factor_into(n, counts):
    """Add the prime factorisation of n > 1 into dict counts."""
    # Strip small factors once.  Every value pushed below (a rho split
    # or a square root of the stripped remainder) divides that remainder,
    # so it has no prime factor below 1000 either and needs no re-strip.
    stack = [_strip_small(n, counts)]
    while stack:
        m = stack.pop()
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
        # Close factor pairs (including a product of two primes that a
        # float square root would take for a square) fall to a few
        # Fermat steps, far cheaper than a rho search.
        d = None
        a = root + 1
        for _ in range(24):
            b2 = a * a - m
            b = isqrt(b2)
            if b * b == b2 and a > b:
                d = a - b
                break
            a += 1
        if d is None or d == 1 or d == m:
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
