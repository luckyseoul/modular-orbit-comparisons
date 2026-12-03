"""Construct flat cyclic orderings and check their exact rise–fall margins."""

from itertools import permutations, product
from math import gcd, isqrt

from pathlib import Path
from runpy import run_path

# Load this specific sibling even when Python omits the script directory in isolated mode.
_helpers = run_path(str(Path(__file__).resolve().with_name("verify.py")))
check_flat_dot_products = _helpers["check_flat_dot_products"]
count_rises_minus_falls = _helpers["count_rises_minus_falls"]
modular_orbit = _helpers["modular_orbit"]


def legendre(a, prime):
    value = pow(a % prime, (prime - 1) // 2, prime)
    return -1 if value == prime - 1 else value


def flat_order(prime, signs):
    """Return ranks in time order. signs[r] selects the sign at valuation r."""
    if prime < 3 or prime % 4 != 3 or any(prime % d == 0 for d in range(3, isqrt(prime) + 1, 2)):
        raise ValueError("prime must be a prime congruent to 3 modulo 4")
    if not signs or any(sign not in (-1, 1) for sign in signs):
        raise ValueError("one sign (+1 or -1) is required per level")

    ordered_indices = [0]
    for sign in reversed(signs):
        size = len(ordered_indices)
        lifted = [prime * t for t in ordered_indices]
        for a in range(1, (prime + 1) // 2):
            side = [a + prime * t for t in ordered_indices]
            partner = [prime - a + prime * t for t in ordered_indices]
            cut = (size + sign * legendre(-2 * a, prime)) // 2
            lifted.extend(side[:cut])
            lifted.extend(partner)
            lifted.extend(side[cut:])
        ordered_indices = lifted

    ranks = [0] * len(ordered_indices)
    for rank, index in enumerate(ordered_indices):
        ranks[index] = rank
    return ranks


def kernel(prime, signs):
    period = prime ** len(signs)
    values = [0] * period
    place = 1
    for sign in signs:
        for unit in range(1, period // place):
            if unit % prime:
                values[place * unit] = place * sign * legendre(unit, prime)
        place *= prime
    return values


def verify_length(prime, levels):
    period = prime**levels
    for signs in product((1, -1), repeat=levels):
        ranks = flat_order(prime, signs)
        if sorted(ranks) != list(range(period)):
            raise ArithmeticError(f"invalid permutation at p={prime}, signs={signs}")
        scores = count_rises_minus_falls(ranks)
        if scores != kernel(prime, signs):
            raise ArithmeticError(f"wrong margins at p={prime}, signs={signs}")
        check_flat_dot_products(scores, prime)

    raw = count_rises_minus_falls(modular_orbit(prime, levels + 1))
    squares = {a * a % prime for a in range(1, (prime + 1) // 2)}
    pooled = [sum(raw[a * k % period] for a in squares) for k in range(period)]
    factor = sum(prime - 2 * a for a in squares)
    if not factor or pooled != [factor * v for v in kernel(prime, (1,) * levels)]:
        raise ArithmeticError(f"modular comparison pooling failed at N={period}")
    print(f"PASS  length={period}  sign choices={2**levels}  modular pooling factor={factor}")


def flat_shape(scores):
    """Test positive flatness through cyclic dot products, then remove scale."""
    period = len(scores)
    energy = sum(v * v for v in scores)
    if not energy or energy % (period - 1):
        return None
    target = -(energy // (period - 1))
    doubled = scores + scores
    for shift in range(1, period // 2 + 1):
        shifted = doubled[shift : shift + period]
        if sum(a * b for a, b in zip(scores, shifted)) != target:
            return None
    divisor = 0
    for value in scores:
        divisor = gcd(divisor, value)
    if next(v for v in scores if v) < 0:
        divisor = -divisor
    return tuple(v // divisor for v in scores)


def exhaust_short_orderings():
    expected = {
        3: {tuple(kernel(3, (1,)))},
        7: {tuple(kernel(7, (1,)))},
        9: {tuple(kernel(3, (1, 1))), tuple(kernel(3, (1, -1)))},
    }
    total = 0
    for period in range(2, 10):
        shapes = set()
        # Rotating a cycle to put its smallest entry first preserves its scores.
        for tail in permutations(range(1, period)):
            scores = count_rises_minus_falls([0, *tail])
            shape = flat_shape(scores)
            if shape is not None:
                shapes.add(shape)
            total += 1
        if shapes != expected.get(period, set()):
            raise ArithmeticError(f"unexpected flat shapes in exhaustive orders at N={period}")
    print(f"PASS  exhaustive cyclic orderings through length 9: {total}")


def exhaust_frequency_signs():
    # A rational odd vector with flat Fourier magnitudes has phases +/-i.
    # Rationality forces sign(b*t) = sign(b)*sign(t) after fixing sign(1)=1.
    expected = {3: 1, 7: 1, 9: 2, 11: 1, 19: 1, 23: 1, 27: 4, 31: 1}
    total = 0
    for period in range(3, 32, 2):
        units = [b for b in range(2, period) if gcd(b, period) == 1]
        survivors = 0
        for tail in product((1, -1), repeat=(period - 3) // 2):
            half = (1, *tail)
            signs = (0, *half, *(-v for v in reversed(half)))
            if all(signs[b * t % period] == signs[b] * signs[t]
                   for b in units for t in range(2, period)):
                survivors += 1
            total += 1
        if survivors != expected.get(period, 0):
            raise ArithmeticError(f"wrong number of surviving Fourier sign patterns at N={period}")
    print(f"PASS  exhaustive Fourier sign patterns at all odd lengths 3..31: {total}")


if __name__ == "__main__":
    for prime, max_levels in ((3, 5), (7, 3), (11, 2), (19, 1), (23, 2), (31, 1)):
        for levels in range(1, max_levels + 1):
            verify_length(prime, levels)
    exhaust_short_orderings()
    exhaust_frequency_signs()
