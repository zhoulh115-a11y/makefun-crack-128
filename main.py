import os
import sys
from math import gcd


def build_primes(bound):
    flags = bytearray([1]) * (bound + 1)
    flags[0] = 0
    flags[1] = 0
    p = 2
    while p * p <= bound:
        if flags[p]:
            step_start = p * p
            flags[step_start:bound + 1:p] = bytearray(len(flags[step_start:bound + 1:p]))
        p += 1
    return [i for i in range(bound + 1) if flags[i]]


PRIMES = build_primes(997)
BASES = [2, 325, 9375, 28178, 450775, 9780504, 1795265022]


def probably_prime(n):
    if n < 2:
        return False
    for p in PRIMES:
        if n % p == 0:
            return n == p
        if p * p > n:
            return True
    odd_part = n - 1
    twos = 0
    while odd_part % 2 == 0:
        odd_part //= 2
        twos += 1
    for base in BASES:
        a = base % n
        if a == 0:
            continue
        x = pow(a, odd_part, n)
        if x == 1 or x == n - 1:
            continue
        composite = True
        for _ in range(twos - 1):
            x = (x * x) % n
            if x == n - 1:
                composite = False
                break
        if composite:
            return False
    return True


def brent_split(n):
    if n % 2 == 0:
        return 2
    seed = 0
    while True:
        seed += 1
        start = seed + 1
        shift = seed
        batch = 64
        span = 1
        prod = 1
        g = 1
        x_val = start
        y_val = start
        saved = start
        while g == 1:
            x_val = y_val
            for _ in range(span):
                y_val = (y_val * y_val + shift) % n
            done = 0
            while done < span and g == 1:
                saved = y_val
                take = batch if batch < span - done else span - done
                for _ in range(take):
                    y_val = (y_val * y_val + shift) % n
                    prod = (prod * abs(x_val - y_val)) % n
                g = gcd(prod, n)
                done += batch
            span *= 2
        if g == n:
            g = 1
            while g == 1:
                saved = (saved * saved + shift) % n
                g = gcd(abs(x_val - saved), n)
            if g == n:
                continue
        return g


def collect_factors(n, bag):
    if n == 1:
        return
    if probably_prime(n):
        bag.append(n)
        return
    # A perfect square only needs its root factored; every factor of the
    # root then counts twice, which halves the work on prime squares.
    # isqrt is exact for big integers, unlike a float square root.
    from math import isqrt

    root = isqrt(n)
    if root * root == n and root > 1:
        inner = []
        collect_factors(root, inner)
        bag.extend(inner)
        bag.extend(inner)
        return
    divisor = brent_split(n)
    collect_factors(divisor, bag)
    collect_factors(n // divisor, bag)


MEMO = {}


def factor_text(value):
    if value in MEMO:
        return MEMO[value]
    remaining = value
    found = []
    for p in PRIMES:
        if p * p > remaining:
            break
        while remaining % p == 0:
            remaining //= p
            found.append(p)
        if remaining == 1:
            break
    if remaining > 1:
        extra = []
        collect_factors(remaining, extra)
        found.extend(extra)
    found.sort()
    text = " ".join(map(str, found))
    MEMO[value] = text
    return text


def solve():
    src_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    dst_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    files = [f for f in os.listdir(src_dir) if f.endswith(".in")]
    files.sort()
    chosen = files[0]
    raw = open(os.path.join(src_dir, chosen), "rb").read().split()
    total = int(raw[0])
    numbers = [int(tok) for tok in raw[1:total + 1]]
    answers = [factor_text(v) for v in numbers]
    if not os.path.isdir(dst_dir):
        os.makedirs(dst_dir)
    target = os.path.join(dst_dir, chosen[:-3] + ".out")
    with open(target, "w", newline="\n") as handle:
        handle.write("\n".join(answers))
        handle.write("\n")


if __name__ == "__main__":
    solve()
