from math import gcd, isqrt
from os import environ, listdir
from os.path import join

# Primes below 1000, sieved once at start-up.
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * ((999 - _i * _i) // _i + 1)
PRIMES = [i for i in range(1000) if _sieve[i]]
# One gcd against their product tells whether any small factor exists,
# which spares 168 trial divisions on every large prime.
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p


def is_prime(n):
    """Deterministic Miller-Rabin for n below 2^64."""
    if n < 2:
        return False
    # Tiered base sets, each proven for its range.
    if n < 2047:
        bases = (2,)
    elif n < 1373653:
        bases = (2, 3)
    elif n < 9080191:
        bases = (31, 73)
    elif n < 4759123141:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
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


def pollard(n):
    """One nontrivial factor of composite n, Brent's rho."""
    if n % 2 == 0:
        return 2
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
                step = 128 if r - k > 128 else r - k
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            # Backtrack one step at a time to isolate the factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def collect(n, out):
    """Append the prime factors of n, with multiplicity, to out."""
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        # Squares are common in the tests and slow for rho.
        start = len(out)
        collect(root, out)
        out += out[start:]
        return
    d = pollard(n)
    collect(d, out)
    collect(n // d, out)


def sigma(n):
    factors = []
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in PRIMES:
            if p > g:
                break
            if g % p == 0:
                while n % p == 0:
                    n //= p
                    factors.append(p)
                while g % p == 0:
                    g //= p
                if g == 1:
                    break
    collect(n, factors)
    factors.sort()
    total = 1
    i = 0
    size = len(factors)
    while i < size:
        p = factors[i]
        term = 1
        power = 1
        while i < size and factors[i] == p:
            power *= p
            term += power
            i += 1
        total *= term
    return total


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = listdir(in_dir)[0]
    with open(join(in_dir, name), "rb") as handle:
        numbers = list(map(int, handle.read().split()))
    cache = {}
    answers = []
    for value in numbers[1 : numbers[0] + 1]:
        answer = cache.get(value)
        if answer is None:
            answer = sigma(value)
            cache[value] = answer
        answers.append(str(answer))
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(join(out_dir, out_name), "w") as handle:
        handle.write("\n".join(answers) + "\n")


main()
