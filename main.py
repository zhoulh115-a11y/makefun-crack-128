"""Prime factorization for up to 128 integers below 2**62.

Reads the single case file in /input (or $MAKEFUN_INPUT_DIR) and writes,
for each X, its prime factors in non-decreasing order separated by single
spaces, one line per X, to /output (or $MAKEFUN_OUTPUT_DIR).

Method: trial division by the primes below 1000, a deterministic
Miller-Rabin test exact below 2**64, and Pollard's rho with Brent's
cycle search (batched gcd, deterministic restarts with a new polynomial
constant when a run closes without a factor). Results are memoised so a
repeated X (or a repeated remainder after trial division) is factored
only once.
"""

import os
import sys
from math import gcd, isqrt


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, v in enumerate(sieve) if v]


SMALL_PRIMES = _small_primes()

# This set of bases makes Miller-Rabin deterministic below 2**64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL_PRIMES:
        if p * p > n:
            return True
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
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


def _pollard_brent(n):
    """Return a non-trivial factor of the composite odd n."""
    if n % 2 == 0:
        return 2
    attempt = 0
    while True:
        attempt += 1
        y = 1 + attempt
        c = attempt
        m = 128
        g = 1
        r = 1
        q = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
            if g == n:
                continue
        return g


def _factor_rest(n, out):
    """Append the prime factors (with multiplicity) of n to out."""
    stack = [n]
    while stack:
        cur = stack.pop()
        if cur == 1:
            continue
        if is_prime(cur):
            out.append(cur)
            continue
        root = isqrt(cur)
        if root * root == cur:
            sub = []
            _factor_rest(root, sub)
            out.extend(sub)
            out.extend(sub)
            continue
        d = _pollard_brent(cur)
        stack.append(d)
        stack.append(cur // d)


_REST_CACHE = {}


def factor_line(n, cache):
    hit = cache.get(n)
    if hit is not None:
        return hit
    rest = n
    factors = []
    for p in SMALL_PRIMES:
        if p * p > rest:
            break
        while rest % p == 0:
            rest //= p
            factors.append(p)
        if rest == 1:
            break
    if rest > 1:
        rest_factors = _REST_CACHE.get(rest)
        if rest_factors is None:
            tmp = []
            _factor_rest(rest, tmp)
            rest_factors = sorted(tmp)
            _REST_CACHE[rest] = rest_factors
        factors.extend(rest_factors)
    factors.sort()
    line = " ".join(str(f) for f in factors)
    cache[n] = line
    return line


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(name for name in os.listdir(in_dir) if name.endswith(".in"))
    in_path = os.path.join(in_dir, names[0])
    with open(in_path, "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    values = [int(tok) for tok in data[1 : 1 + count]]
    cache = {}
    lines = [factor_line(x, cache) for x in values]
    os.makedirs(out_dir, exist_ok=True)
    stem = names[0][:-3]
    out_path = os.path.join(out_dir, stem + ".out")
    with open(out_path, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    sys.exit(main())
