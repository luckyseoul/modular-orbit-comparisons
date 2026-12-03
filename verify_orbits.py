"""Check multiplicative orbit scores and the note's formula for Bozóki's dice."""

import cmath
import random
import sys
from bisect import bisect_left
from math import gcd, isqrt


def is_prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def legendre(a, prime):
    a %= prime
    if a == 0:
        return 0
    return 1 if pow(a, (prime - 1) // 2, prime) == 1 else -1


def class_number(prime):
    """h(-p) for a prime p = 3 mod 4, p > 3, counted from reduced forms of discriminant -p."""
    disc = -prime
    count = 0
    a = 1
    while 3 * a * a <= -disc:
        for b in range(-a + 1, a + 1):
            if (b * b - disc) % (4 * a) == 0:
                c = (b * b - disc) // (4 * a)
                if c >= a and gcd(gcd(a, abs(b)), c) == 1 and not (b < 0 and a == c):
                    count += 1
        a += 1
    return count


def orbit(generator, modulus):
    values = [1]
    current = generator % modulus
    while current != 1:
        values.append(current)
        current = current * generator % modulus
    return values


def score(values, lag):
    period = len(values)
    return sum((values[(j + lag) % period] > values[j]) - (values[(j + lag) % period] < values[j])
               for j in range(period))


def primitive_root(prime, exponent):
    modulus = prime**exponent
    phi = modulus - modulus // prime
    factors = [q for q in range(2, phi + 1) if phi % q == 0 and is_prime(q)]
    return next(g for g in range(2, modulus)
                if g % prime and all(pow(g, phi // q, modulus) != 1 for q in factors))


def check_counting_step():
    rng = random.Random(20261202)
    checked = 0
    for _ in range(400):
        modulus = rng.randrange(5, 4000)
        generator = rng.randrange(2, modulus)
        if gcd(generator, modulus) != 1:
            continue
        values = orbit(generator, modulus)
        period = len(values)
        if period < 2 or period > 800:
            continue
        for lag in rng.sample(range(1, period), min(period - 1, 10)):
            gap_total = sum((pow(generator, lag, modulus) - 1) * x % modulus for x in values)
            if gap_total % modulus or score(values, lag) != period - 2 * (gap_total // modulus):
                raise ArithmeticError(f"counting step fails: M={modulus} c={generator} k={lag}")
            checked += 1
        if modulus - 1 in values and any(score(values, lag) for lag in range(1, period)):
            raise ArithmeticError(f"orbit containing -1 has a nonzero score: M={modulus} c={generator}")
    print(f"PASS  counting step on {checked} random (modulus, generator, lag); orbits containing -1 score zero")


def check_bernoulli_form():
    checked = 0
    for prime in (3, 5, 7, 11, 13):
        for exponent in (1, 2, 3):
            modulus = prime**exponent
            if modulus > 1400:
                continue
            g = primitive_root(prime, exponent)
            phi = modulus - modulus // prime
            for step in [d for d in range(1, phi) if phi % d == 0]:
                generator = pow(g, step, modulus)
                values = orbit(generator, modulus)
                period = len(values)
                if period < 2:
                    continue
                for lag in range(1, period):
                    y = pow(generator, lag, modulus) - 1
                    s = 0
                    while y % prime == 0:
                        y //= prime
                        s += 1
                    small = prime ** (exponent - s)
                    small_phi = small - small // prime
                    root = primitive_root(prime, exponent - s)
                    log = {}
                    z = 1
                    for i in range(small_phi):
                        log[z] = i
                        z = z * root % small
                    image = {x % small for x in values}
                    predicted = 0
                    for j in range(small_phi):
                        def psi(n, j=j):
                            return cmath.exp(2j * cmath.pi * j * log[n % small] / small_phi)
                        if abs(psi(small - 1) + 1) > 1e-9 or any(abs(psi(x) - 1) > 1e-9 for x in image):
                            continue
                        bernoulli = sum(psi(n) * n for n in range(1, small) if n % prime) / small
                        predicted += psi(y).conjugate() * bernoulli
                    predicted *= -2 * period / small_phi
                    if abs(predicted.imag) > 1e-6 or abs(predicted.real - score(values, lag)) > 1e-6:
                        raise ArithmeticError(f"Theorem 1 fails: p={prime} n={exponent} c={generator} k={lag}")
                    checked += 1
    print(f"PASS  Theorem 1 (Bernoulli form) at {checked} prime-power cases, every subgroup of each unit group")


def check_square_classes():
    checked = 0
    for prime in [q for q in range(3, 140) if is_prime(q) and q % 4 == 3]:
        for exponent in (1, 2, 3):
            modulus = prime**exponent
            period = (modulus - modulus // prime) // 2
            if period < 2 or period > 2500:
                continue
            g = primitive_root(prime, exponent)
            for t in (1, 3, 5, 7):
                if gcd(t, period) != 1:
                    continue
                generator = pow(g, 2 * t, modulus)
                values = orbit(generator, modulus)
                if len(values) != period:
                    raise ArithmeticError("square class has the wrong order")
                lags = range(1, period) if period <= 400 else random.Random(prime * 10 + exponent).sample(range(1, period), 400)
                for lag in lags:
                    y = pow(generator, lag, modulus) - 1
                    s = 0
                    while y % prime == 0:
                        y //= prime
                        s += 1
                    # 3 * S(k) = 3 h* p^s chi(w), with 3 h* = 1 at p = 3
                    expected3 = (1 if prime == 3 else 3 * class_number(prime)) * prime**s * legendre(y, prime)
                    if 3 * score(values, lag) != expected3:
                        raise ArithmeticError(f"Theorem 2 fails: p={prime} n={exponent} c={generator} k={lag}")
                    checked += 1
    print(f"PASS  Theorem 2 (class number times Hilbert kernel) at {checked} lags, p = 3 mod 4 below 140, n <= 3")


def check_pooling():
    for prime in (3, 7, 11, 19, 23, 31, 43):
        for exponent in (2, 3):
            modulus = prime**exponent
            period = (modulus - modulus // prime) // 2
            if period > 3000:
                continue
            g = primitive_root(prime, exponent)
            generator = g * g % modulus
            squares = orbit(generator, modulus)
            sub = orbit(1 + prime, modulus)
            length = len(sub)
            tau = sub.index(pow(generator, (prime - 1) // 2, modulus))
            residues = sorted({a * a % prime for a in range(1, prime)})
            for k in range(1, length):
                pooled = sum(score(sub, a * tau * k % length) for a in residues)
                if pooled != score(squares, (prime - 1) // 2 * k):
                    raise ArithmeticError(f"Corollary 3 fails: p={prime} n={exponent} k={k}")
    print("PASS  Corollary 3: FLAT.md pooling equals the square-class score on lags in 1+pZ")


def check_bozoki_dice():
    """Count independent face pairs in Bozóki's 2014 construction, Section 4."""
    primes = [p for p in range(7, 68, 4) if is_prime(p)]
    pairs = 0
    for p in primes:
        squares = sorted({i * i % p for i in range(1, p)})
        dice = [[] for _ in range(p)]
        for block, q in enumerate(squares):
            inverse = pow(q, -1, p)
            for t in range(p):
                offset = p * (block * p + t)
                for i, die in enumerate(dice):
                    die.append(offset + (t + inverse * i) % p)

        faces = p * len(squares)
        expected_margin = p * class_number(p)
        for i, first in enumerate(dice):
            for j in range(i + 1, p):
                # Each die is sorted by row. Count every face of i below a face of j.
                wins = sum(bisect_left(first, face) for face in dice[j])
                if 2 * wins - faces * faces != expected_margin * legendre(j - i, p):
                    raise ArithmeticError(f"Bozóki dice odds fail: p={p}, dice {i} and {j}")
                pairs += 1
    print(f"PASS  Bozóki dice: all {pairs} pairs for all {len(primes)} eligible primes from 7 to 67")


def main():
    try:
        check_counting_step()
        check_bernoulli_form()
        check_square_classes()
        check_pooling()
        check_bozoki_dice()
    except ArithmeticError as error:
        print(f"FAIL  {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
