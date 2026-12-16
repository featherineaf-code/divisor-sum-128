# Sigma(X) for up to 128 integers below 2^62, pure Python, stdlib only.
# Exact integer arithmetic throughout; no floats anywhere near the answer.
# Strategy in one breath: strip small factors with one primorial gcd,
# decide primality deterministically, split hard composites with
# Pollard-Brent rho, then multiply the sigma terms of each prime power.
# Repeated inputs are cached, so duplicate lines cost one lookup.
# Sigma is multiplicative, so factorise first: trial division by the
# primes below 1000, deterministic Miller-Rabin (2, 7, 61 below 2^32;
# BASES below 2^64) so primes and pseudoprimes are decided exactly,
# perfect squares factored through their root, and Pollard-Brent rho
# (gcd batched every 256 steps, next x^2 + c on a failed cycle) for
# the rest. Sigma is prod (p^(e+1) - 1) / (p - 1), exact integers.
import os
from math import gcd, isqrt

_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:1000:_i] = b"\x00" * len(_sieve[_i * _i:1000:_i])
SMALL = [i for i in range(1000) if _sieve[i]]
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in (2, 7, 61) if n < 4294967296 else BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    """One nontrivial factor of the composite n (Pollard-Brent)."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(256, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    """Add the prime factorisation of n into out (prime -> exponent)."""
    stack = [n]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        for p in SMALL:
            if p * p > n:
                break
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                out[p] = out.get(p, 0) + e
                if n == 1:
                    break
        if n == 1:
            continue
        if is_prime(n):
            out[n] = out.get(n, 0) + 1
            continue
        r = isqrt(n)
        if r * r == n:
            sub = {}
            factor(r, sub)
            for p, e in sub.items():
                out[p] = out.get(p, 0) + 2 * e
            continue
        d = rho(n)
        stack.append(d)
        stack.append(n // d)


def sigma(n):
    factors = {}
    factor(n, factors)
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        nums = list(map(int, f.read().split()))
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        lines.append(str(ans))
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(out_dir, stem + ".out"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
