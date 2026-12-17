import os
from math import gcd, isqrt, prod

BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # deterministic < 2^64

def is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def rho(n):  # Pollard-Brent factor of composite n
    c = 1
    while True:  # restart if a run collapses to n
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x, k = y, 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r *= 2
        if g == n:  # replay last batch
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1

def factor(n, out):
    for p in range(2, 100):  # composites never divide
        if p * p > n:
            break
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    g = rho(n)
    factor(g, out)
    factor(n // g, out)

def sigma(n):
    out = {}
    factor(n, out)
    return prod((p ** (e + 1) - 1) // (p - 1) for p, e in out.items())

src = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
dst = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
name = min(os.listdir(src))
with open(f"{src}/{name}") as f:
    data = f.read().split()
nums = map(int, data[1:1 + int(data[0])])
os.makedirs(dst, exist_ok=True)
with open(f"{dst}/{os.path.splitext(name)[0]}.out", "w") as f:
    f.write("".join(f"{sigma(n)}\n" for n in nums))
