# Divisor sum via factorization: trial division to 1000,
# deterministic Miller-Rabin for <2^64, Pollard-Brent rho.
import os
import sys
from math import gcd, isqrt

_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
SMALL = [i for i in range(3, 1000) if _sieve[i]]
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        if a % n == 0:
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


def rho(n):
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 256 if r - k > 256 else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def split(n, out):
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        split(r, out)
        split(r, out)
        return
    if is_prime(n):
        out.append(n)
        return
    r = round(n ** (1 / 3))
    for cand in (r - 1, r, r + 1):
        if cand > 1 and cand * cand * cand == n:
            split(cand, out)
            split(cand, out)
            split(cand, out)
            return
    d = rho(n)
    split(d, out)
    split(n // d, out)


def sigma(n):
    out = []
    t = (n & -n).bit_length() - 1
    if t:
        out.extend([2] * t)
        n >>= t
    for p in SMALL:
        if p * p > n:
            if n > 1:
                out.append(n)
            n = 1
            break
        while n % p == 0:
            out.append(p)
            n //= p
    if n > 1:
        split(n, out)
    out.sort()
    total = 1
    i = 0
    while i < len(out):
        j = i
        while j < len(out) and out[j] == out[i]:
            j += 1
        p = out[i]
        total *= (pow(p, j - i + 1) - 1) // (p - 1)
        i = j
    return total


def main():
    if len(sys.argv) > 2:
        src, dst = sys.argv[1], sys.argv[2]
    else:
        in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
        name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
        src = os.path.join(in_dir, name)
        dst = os.path.join(out_dir, name[:-3] + ".out")
    with open(src, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for n in nums[1 : 1 + nums[0]] if nums else []:
        line = cache.get(n)
        if line is None:
            line = str(sigma(n))
            cache[n] = line
        lines.append(line)
    with open(dst, "w") as fh:
        fh.write("\n".join(lines))
        if lines:
            fh.write("\n")


if __name__ == "__main__":
    main()
