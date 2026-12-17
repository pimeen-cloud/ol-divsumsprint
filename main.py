"""Sum-of-divisors solver for up to 128 integers below 2**62.

Reads the single ``*.in`` file in ``/input`` and writes one sigma value
per line to the matching ``*.out`` file in ``/output``.  When ``/input``
does not exist (local testing), it falls back to standard input/output.

Method, in short: strip small prime factors with batched gcd tests
against primorial chunks, recognise primes with a deterministic
Miller-Rabin base set for 64-bit integers, split what remains with a
batched Pollard-Brent search (with exact square / cube shortcuts),
and combine prime powers multiplicatively.
"""

import os
from math import gcd, isqrt

# ---------------------------------------------------------------------------
# Small primes up to 1000, grouped into primorial chunks.
#
# Testing gcd(n, chunk) in C tells us whether n has any prime factor in
# that chunk at all, so a large prime or a hard semiprime skips the whole
# Python-level trial-division loop.  Only chunks that actually share a
# factor with n are walked prime by prime.
# ---------------------------------------------------------------------------

def _small_prime_chunks():
    limit = 1000
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, 32):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    chunks = []
    primes = []
    product = 1
    for p in range(2, limit + 1):
        if sieve[p]:
            if product.bit_length() > 480:
                chunks.append((product, primes))
                primes = []
                product = 1
            primes.append(p)
            product *= p
    if primes:
        chunks.append((product, primes))
    return chunks


_CHUNKS = _small_prime_chunks()

# Deterministic Miller-Rabin bases for every integer below 2**64
# (the well-known seven-base set of Jim Sinclair).  Our inputs are
# below 2**62, comfortably inside its proven range, so strong
# pseudoprimes to small prime bases are still judged correctly.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Exact primality for n < 2**64; n is odd and free of small factors."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _rho_split(n):
    """Return a nontrivial factor of composite n via Pollard-Brent.

    The polynomial constant and starting point are derived from n
    itself, which keeps runs reproducible and sidesteps inputs built
    to defeat one fixed choice such as x^2 + 1 starting from 2.  If a
    search nevertheless closes without a factor, the next attempt
    uses fresh parameters.
    """
    attempt = 0
    while True:
        attempt += 1
        y = 2 + (n % 1009) + attempt * 7919
        c = 1 + ((n >> 17) % 10007) + attempt * 104729
        if y >= n:
            y %= n
        if c >= n:
            c %= n
        g = 1
        q = 1
        r = 1
        batch = 128
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                take = r - k
                if take > batch:
                    take = batch
                for _ in range(take):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += batch
            r <<= 1
        if g == n:
            # The batch overshot: replay it one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Cycle closed with no factor found; retry with new parameters.


def _icbrt(n):
    """Exact integer cube root (floor) via a float seed plus fix-up."""
    if n < 8:
        return 1
    r = int(round(n ** (1.0 / 3.0)))
    if r < 1:
        r = 1
    while (r + 1) * (r + 1) * (r + 1) <= n:
        r += 1
    while r * r * r > n:
        r -= 1
    return r


def _factor_into(n, out):
    """Append the prime factors of n (with multiplicity) to ``out``.

    ``n`` must be free of prime factors below 1000 and greater than 1.
    """
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if _is_prime(m):
            out.append(m)
            continue
        # Exact perfect-power shortcuts: squares and cubes are common
        # in the test mix and isqrt / a seeded cube root settle them
        # far faster than a rho search.  The root may itself be
        # composite, so it goes back on the stack (twice / thrice).
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        root = _icbrt(m)
        if root * root * root == m:
            stack.append(root)
            stack.append(root)
            stack.append(root)
            continue
        # A few Fermat steps: nearly free, and they instantly split a
        # product of two close primes that rho would grind on.
        a = isqrt(m) + 1
        split = None
        for _ in range(24):
            b2 = a * a - m
            b = isqrt(b2)
            if b * b == b2 and a - b > 1:
                split = (a - b, a + b)
                break
            a += 1
        if split is not None:
            stack.append(split[0])
            stack.append(split[1])
            continue
        d = _rho_split(m)
        stack.append(d)
        stack.append(m // d)


def sigma(x):
    """Exact sum of all positive divisors of x (2 <= x < 2**62)."""
    n = x
    result = 1
    # Powers of two come out in one step via the trailing-zero count.
    if not n & 1:
        exponent = (n & -n).bit_length() - 1
        n >>= exponent
        result = (1 << (exponent + 1)) - 1
    # Strip small prime factors, chunk by chunk.
    for product, primes in _CHUNKS:
        if n == 1:
            break
        if gcd(n, product) == 1:
            continue
        for p in primes:
            if n % p == 0:
                power = p
                n //= p
                while n % p == 0:
                    n //= p
                    power *= p
                # (p**(e+1) - 1) / (p - 1), built as 1 + p + ... + p**e
                # via the geometric identity on the accumulated power.
                result *= (power * p - 1) // (p - 1)
                if n == 1:
                    break
    if n > 1:
        factors = []
        _factor_into(n, factors)
        factors.sort()
        # Combine equal primes into prime-power terms.
        i = 0
        total = len(factors)
        while i < total:
            p = factors[i]
            power = p
            i += 1
            while i < total and factors[i] == p:
                power *= p
                i += 1
            result *= (power * p - 1) // (p - 1)
    return result


def main():
    try:
        names = [name for name in os.listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as handle:
            data = handle.read()
    else:
        import sys

        data = sys.stdin.buffer.read()
        name = None

    values = list(map(int, data.split()))
    if not values:
        answers = []
    else:
        count = values[0]
        numbers = values[1:1 + count]
        cache = {}
        answers = []
        append = answers.append
        for value in numbers:
            answer = cache.get(value)
            if answer is None:
                answer = sigma(value)
                cache[value] = answer
            append(str(answer))
    text = "\n".join(answers)
    if text:
        text += "\n"

    if name is not None:
        out_path = "/output/" + name[:-3] + ".out"
        with open(out_path, "w") as handle:
            handle.write(text)
    else:
        import sys

        sys.stdout.write(text)


if __name__ == "__main__":
    main()
