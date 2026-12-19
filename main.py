import os
from math import gcd, isqrt

# Primes up to 5000 from a tiny sieve. One gcd against the product of the
# primes up to 1000 tells whether a number has any prime factor up to
# 1000; only then is the extraction loop over those primes worth running.
# The lcm of 1..5000 is the exponent for one Pollard p-1 stage-1 shot:
# pow() evaluates it in C, and it splits n whenever a prime factor p has
# p - 1 composed of small prime powers.
_sieve = bytearray(b"\x01") * 5000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 71):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
PRIMES = [i for i in range(1000) if _sieve[i]]
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p
P1_EXP = None  # built lazily: most inputs never need the big shot
# Exponent for a cheap first Pollard p-1 shot, lcm(1..200). One pow()
# in C splits every composite whose prime factor p has p - 1 composed
# of prime powers below 200, before Brent's Python loop starts.
P1_SMALL = 1
for _p in range(2, 200):
    if _sieve[_p]:
        _q = _p
        while _q * _p < 200:
            _q *= _p
        P1_SMALL *= _q

# Deterministic Miller-Rabin bases for every n below 2^64 (Sinclair's set).
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    # Called only on numbers with no prime factor up to 1000.
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Smaller deterministic base sets below known thresholds save pow()
    # calls on the many small cofactors: {2, 7, 61} is exact below 2^32
    # and the first five primes are exact below 1,152,302,898,747.
    if n < 4294967296:
        bases = (2, 7, 61)
    elif n < 1152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = BASES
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


def pollard_brent(n):
    # Brent's cycle search with the gcd batched over blocks of steps.
    # The polynomial constant walks a fixed sequence, so a number whose
    # cycle closes without a factor under one constant is retried under
    # the next; the whole search is deterministic. Once the search
    # radius passes 4096 the smallest factor is likely large, so one
    # Pollard p-1 shot (evaluated in C by pow) is tried in passing;
    # if it misses, the Brent search simply continues where it was.
    if n % 2 == 0:
        return 2
    c = 1
    tried_p1 = False
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            if r > 4096 and not tried_p1:
                tried_p1 = True
                d = pollard_p1(n)
                if d is not None:
                    return d
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                # A 64-step gcd batch measured faster than 256 on the
                # practice set: the gcd itself is cheap, and a smaller
                # batch stops sooner once the cycle has closed.
                for _ in range(64 if 64 < r - k else r - k):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def pollard_p1(n):
    # One stage-1 shot: a factor p with p - 1 dividing lcm(1..5000)
    # divides 2^P1_EXP - 1. A second base covers the case where the
    # first base catches every factor at once.
    global P1_EXP
    if P1_EXP is None:
        P1_EXP = 1
        for p in range(2, 5000):
            if _sieve[p]:
                q = p
                while q * p < 5000:
                    q *= p
                P1_EXP *= q
    g = gcd(pow(2, P1_EXP, n) - 1, n)
    if 1 < g < n:
        return g
    if g == n:
        # Every factor was caught at once; another base may catch only
        # some of them.
        g = gcd(pow(3, P1_EXP, n) - 1, n)
        if 1 < g < n:
            return g
    return None


def factor_into(n, out):
    # Multiply prime powers of n into the dict out: prime -> exponent.
    if n == 1:
        return
    g = gcd(n, PRIMORIAL)
    if g > 1:
        # g holds each prime up to 1000 dividing n exactly once, so
        # only primes dividing g need extracting, and the scan can
        # stop as soon as g is exhausted.
        for p in PRIMES:
            if p * p > n or g == 1:
                break
            if g % p == 0:
                g //= p
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                out[p] = out.get(p, 0) + e
                if n == 1:
                    return
        if n == 1:
            return
        # Any prime factor left is above 1000; fall through with the
        # reduced n, but skip the small-prime scan from here on by
        # handing over to the generic splitter.
        split(n, out)
        return
    split(n, out)


def split(n, out):
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        factor_into(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    # Cheap p-1 shot first: one C pow() splits smooth p - 1 factors
    # that Brent would otherwise chase step by step in Python.
    d = gcd(pow(2, P1_SMALL, n) - 1, n)
    if not 1 < d < n:
        d = pollard_brent(n)
    factor_into(d, out)
    factor_into(n // d, out)


def sigma(x):
    fac = {}
    factor_into(x, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
    else:
        import sys

        data = sys.stdin.buffer.read()
        name = None
    nums = list(map(int, data.split()))
    cache = {}
    lines = []
    for x in nums[1 : 1 + nums[0]] if nums else []:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        lines.append(str(v))
    text = "\n".join(lines) + ("\n" if lines else "")
    if name is not None:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(os.path.join(out_dir, out_name), "w") as f:
            f.write(text)
    else:
        import sys

        sys.stdout.write(text)


if __name__ == "__main__":
    main()
