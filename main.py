import os
from math import gcd, isqrt

# Small primes for cheap trial division before the heavy machinery.
_sieve = bytearray(b'\x01') * 1000
_sieve[0:2] = b'\x00\x00'
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:1000:_i] = b'\x00' * len(range(_i * _i, 1000, _i))
SMALL = [i for i in range(1000) if _sieve[i]]

# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    d = n - 1
    s = 0
    while d & 1 == 0:
        d >>= 1
        s += 1
    for a in BASES:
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


def rho(n):
    """Brent's Pollard rho; returns a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 3  # x^2+1 from 2 fails outright on some inputs; start elsewhere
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
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g < n:
            return g
        c += 1  # this polynomial failed; try the next constant


def factor(n, out):
    """Append the prime factors of n (with multiplicity) to out."""
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
        if n == 1:
            return
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        d = rho(m)
        stack.append(d)
        stack.append(m // d)


def sigma(x):
    fac = []
    factor(x, fac)
    fac.sort()
    total = 1
    i = 0
    while i < len(fac):
        p = fac[i]
        term = 1
        s = 1
        while i < len(fac) and fac[i] == p:
            term *= p
            s += term
            i += 1
        total *= s
    return total


def main():
    try:
        name = os.listdir('/input')[0]
        with open('/input/' + name, 'rb') as f:
            data = f.read()
        out_path = '/output/' + name.rsplit('.', 1)[0] + '.out'
    except (OSError, IndexError):
        import sys
        data = sys.stdin.buffer.read()
        out_path = None
    nums = list(map(int, data.split()))
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        lines.append(str(v))
    text = '\n'.join(lines) + '\n'
    if out_path is None:
        import sys
        sys.stdout.write(text)
    else:
        with open(out_path, 'w') as f:
            f.write(text)


if __name__ == '__main__':
    main()
