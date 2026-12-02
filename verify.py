"""Check rise–fall counts on full modular orbits using integer arithmetic."""

import argparse
from math import isqrt
import sys


def modular_orbit(prime, exponent):
    modulus = prime**exponent
    period = modulus // prime
    orbit = []
    current = 1
    for _ in range(period):
        orbit.append(current)
        current = (prime + 1) * current % modulus
    if current != 1 or len(set(orbit)) != period:
        raise ArithmeticError("orbit has the wrong period")
    return orbit


def count_rises_minus_falls(orbit):
    period = len(orbit)
    doubled = orbit + orbit
    scores = [0]
    for lag in range(1, period):
        shifted = doubled[lag : lag + period]
        rises = sum(left < right for left, right in zip(orbit, shifted))
        scores.append(2 * rises - period)
    return scores


def predicted_score(prime, lag):
    if lag == 0:
        return 0
    place = 1
    while lag % prime == 0:
        place *= prime
        lag //= prime
    return place * (prime - 2 * (lag % prime))


def check_fourier_identity(scores, prime):
    """Check (1-z) * S_hat = N * (1+z) at every nonzero frequency."""
    period = len(scores)
    if sum(scores) != 0:
        raise ArithmeticError("the zero-frequency coefficient is nonzero")

    # Frequencies of order L are the primitive Lth roots. At such a root w
    # the cotangent formula uses z = w**(L/p), a primitive pth root.
    order = prime
    while order <= period:
        stride = order // prime
        folded = [0] * order
        for index, score in enumerate(scores):
            folded[index % order] += score
        residual = [folded[i] - folded[(i - stride) % order] for i in range(order)]
        residual[0] -= period
        residual[stride] -= period

        # A degree < L polynomial vanishes at all primitive Lth roots iff
        # it is divisible by 1 + X**stride + ... + X**((p-1)*stride).
        # Equivalently its p consecutive coefficient blocks are identical.
        if residual[stride:] != residual[:-stride]:
            raise ArithmeticError(f"Fourier identity failed at root order {order}")
        order *= prime


def check_flat_dot_products(scores, prime):
    period = len(scores)
    doubled = scores + scores
    for shift in range(period):
        shifted = doubled[shift : shift + period]
        observed = sum(a * b for a, b in zip(scores, shifted))
        expected = period * (period - 1) // prime if shift == 0 else -(period // prime)
        if observed != expected:
            raise ArithmeticError(f"shift {shift}: dot product {observed}, expected {expected}")


def check_ternary_dot_products(scores):
    check_flat_dot_products(scores, 3)


def verify_case(prime, exponent):
    orbit = modular_orbit(prime, exponent)
    scores = count_rises_minus_falls(orbit)
    for lag, observed in enumerate(scores):
        expected = predicted_score(prime, lag)
        if observed != expected:
            raise ArithmeticError(f"lag {lag}: score {observed}, expected {expected}")
    check_fourier_identity(scores, prime)
    if prime == 3:
        check_ternary_dot_products(scores)
    print(f"PASS  modulus={prime}^{exponent}  period={len(orbit)}  nonzero lags={len(orbit) - 1}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prime", type=int, help="odd prime p")
    parser.add_argument("--exponent", type=int, help="exponent n >= 2 of the modulus p^n")
    args = parser.parse_args()
    if args.prime is None and args.exponent is None:
        cases = [(3, n) for n in range(2, 9)]
        cases += [(5, n) for n in range(2, 6)]
        cases += [(7, n) for n in range(2, 5)]
        cases += [(11, n) for n in range(2, 5)]
    else:
        if args.prime is None or args.exponent is None:
            parser.error("supply both --prime and --exponent")
        prime = args.prime
        if prime < 3 or prime % 2 == 0 or any(prime % d == 0 for d in range(3, isqrt(prime) + 1, 2)):
            parser.error("--prime must be an odd prime")
        if args.exponent < 2:
            parser.error("--exponent must be at least 2")
        cases = [(prime, args.exponent)]

    for prime, exponent in cases:
        try:
            verify_case(prime, exponent)
        except ArithmeticError as error:
            print(f"FAIL  modulus={prime}^{exponent}  {error}", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
