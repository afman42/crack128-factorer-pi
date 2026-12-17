import os
from math import gcd, isqrt

B = 5000
B2 = B * B
MR_BASES = (
    (4759123141, (2, 7, 61)),
    (1122004669633, (2, 13, 23, 1662803)),
    (2152302898747, (2, 3, 5, 7, 11)),
    (1 << 64, (2, 325, 9375, 28178, 450775, 9780504, 1795265022)),
)


def make_primes(b):
    sieve = bytearray([1]) * (b + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(b) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(range(i * i, b + 1, i)))
    return [i for i in range(2, b + 1) if sieve[i]]


def is_prime(v):
    if v < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if v % p == 0:
            return v == p
    d = v - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for lim, bases in MR_BASES:
        if v < lim:
            break
    for a in bases:
        if a % v == 0:
            continue
        x = pow(a, d, v)
        if x == 1 or x == v - 1:
            continue
        for _ in range(s - 1):
            x = x * x % v
            if x == v - 1:
                break
        else:
            return False
    return True


def brent(v):
    """Return a nontrivial factor of composite v."""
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
                y = (y * y + c) % v
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % v
                    q = q * (x - y) % v
                g = gcd(q, v)
                k += 128
            r <<= 1
        if g == v:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % v
                g = gcd(x - ys, v)
        if g != v:
            return g
        c += 1


def factor(X, primes, P):
    fs = []
    g = gcd(X, P)
    if g > 1:
        for p in primes:
            if g % p == 0:
                while X % p == 0:
                    fs.append(p)
                    X //= p
                g //= p
                if g == 1:
                    break
    stack = []
    if X > 1:
        if X <= B2:
            fs.append(X)
        else:
            stack.append(X)
    while stack:
        v = stack.pop()
        if v <= B2:
            fs.append(v)
            continue
        r = isqrt(v)
        if r * r == v:
            stack.append(r)
            stack.append(r)
            continue
        c = round(v ** (1.0 / 3.0))
        hit = False
        for cc in (c - 2, c - 1, c, c + 1, c + 2):
            if cc > 1 and cc * cc * cc == v:
                stack.append(cc)
                stack.append(cc)
                stack.append(cc)
                hit = True
                break
        if hit:
            continue
        if is_prime(v):
            fs.append(v)
            continue
        g = v
        while g == v:
            g = brent(v)
        stack.append(g)
        stack.append(v // g)
    fs.sort()
    return fs


def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outd, exist_ok=True)
    primes = make_primes(B)
    P = 1
    for p in primes:
        P *= p
    cache = {}
    for name in sorted(os.listdir(ind)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(ind, name), "rb") as f:
            vals = list(map(int, f.read().split()))
        xs = vals[1 : 1 + vals[0]]
        lines = []
        for X in xs:
            fs = cache.get(X)
            if fs is None:
                fs = factor(X, primes, P)
                cache[X] = fs
            lines.append(" ".join(map(str, fs)))
        with open(os.path.join(outd, name[:-3] + ".out"), "w") as f:
            f.write("\n".join(lines) + "\n")


main()
