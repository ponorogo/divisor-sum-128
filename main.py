import os, sys
from math import gcd, isqrt

# Primes below 1000 by a tiny sieve.
_s = bytearray(b"\x01") * 1000
PRIMES = []
for _i in range(2, 1000):
    if _s[_i]:
        PRIMES.append(_i)
        _s[_i * _i :: _i] = b"\x00" * len(_s[_i * _i :: _i])

BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    # Deterministic Miller-Rabin for n < 2^64 (known 7-base set).
    d, s = n - 1, 0
    while not d & 1:
        d >>= 1
        s += 1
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
    # Pollard-Brent; restart with the next constant if a cycle
    # closes without splitting n.
    c = 1
    while True:
        y, r, g = 2, 1, 1
        while g == 1:
            x, k = y, 0
            for _ in range(r):
                y = (y * y + c) % n
            while k < r and g == 1:
                ys, q = y, 1
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g, k = gcd(q, n), k + 128
            r <<= 1
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if g != n:
            return g
        c += 1


def factor(n, out):
    # n has no prime factor below 1000 (trial division ran first,
    # and rho splits keep that property), so n < 1009^2 is prime.
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    if n < 1018081 or is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    fac = {}
    for p in PRIMES:
        if p * p > x:
            break
        while x % p == 0:
            fac[p] = fac.get(p, 0) + 1
            x //= p
    if x > 1:
        factor(x, fac)
    total = 1
    for p, e in fac.items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    name = None
    try:
        name = next(f for f in os.listdir("/input") if f.endswith(".in"))
    except Exception:
        pass
    if name:
        data = open("/input/" + name, "rb").read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    cache = {}
    lines = []
    for x in nums[1 : 1 + nums[0]]:
        if x not in cache:
            cache[x] = str(sigma(x))
        lines.append(cache[x])
    text = "\n".join(lines) + "\n"
    if name:
        try:
            open("/output/" + name[:-3] + ".out", "w").write(text)
        except FileNotFoundError:
            os.makedirs("/output", exist_ok=True)
            open("/output/" + name[:-3] + ".out", "w").write(text)
    else:
        sys.stdout.write(text)


main()
