"""Check which multiples of the Paley score occur as rise-fall scores at prime length (FLAT.md section 5).

Default run: certificate orderings, the excess bound F(p) by subset dynamic programming for
p in {3, 7, 11, 19}, and an exhaustive proof that margin 3 is impossible at length 11.
Add --full to also compute F(23) (about a minute in pure Python).
"""

import argparse
import sys

# Orderings found by a SAT search; each has rise-fall scores exactly c * (k/p).
CERTIFICATES = {
    (19, 3): [0, 17, 5, 11, 2, 4, 9, 7, 14, 6, 13, 1, 12, 10, 16, 3, 8, 15, 18],
    (23, 3): [0, 3, 6, 16, 11, 10, 2, 5, 13, 4, 8, 9, 1, 12, 15, 7, 17, 20, 18, 22, 19, 14, 21],
    (31, 3): [0, 12, 2, 21, 15, 14, 8, 5, 1, 3, 4, 6, 7, 11, 20, 26, 9, 13, 17, 18, 19, 24, 28, 29, 30,
              27, 25, 23, 22, 16, 10],
    (31, 5): [0, 27, 12, 18, 13, 2, 7, 26, 3, 15, 23, 30, 6, 14, 16, 5, 9, 29, 17, 1, 20, 4, 21, 19, 8,
              10, 11, 22, 24, 28, 25],
    (43, 3): [0, 18, 24, 38, 1, 9, 5, 26, 21, 42, 35, 41, 34, 27, 33, 3, 12, 19, 4, 16, 10, 7, 13, 39, 15,
              8, 37, 40, 20, 23, 32, 22, 29, 25, 36, 17, 11, 28, 30, 14, 2, 6, 31],
    (43, 5): [0, 28, 3, 27, 40, 21, 5, 36, 13, 22, 11, 37, 39, 42, 30, 8, 29, 4, 7, 15, 38, 41, 32, 16, 25,
              31, 33, 14, 10, 24, 9, 12, 19, 26, 17, 2, 23, 1, 18, 34, 35, 20, 6],
}
EXPECTED_EXCESS = {3: 1, 7: 7, 11: 15, 19: 43, 23: 69}


def legendre(a, prime):
    a %= prime
    if a == 0:
        return 0
    return 1 if pow(a, (prime - 1) // 2, prime) == 1 else -1


def scores(x):
    n = len(x)
    return [0] + [sum((x[(j + k) % n] > x[j]) - (x[(j + k) % n] < x[j]) for j in range(n)) for k in range(1, n)]


def popcount(v):
    return bin(v).count("1")


def kernel(prime, signs, scale):
    period = prime ** len(signs)
    values = [0] * period
    for lag in range(1, period):
        level, unit = 0, lag
        while unit % prime == 0:
            unit //= prime
            level += 1
        values[lag] = scale * signs[level] * prime**level * legendre(unit, prime)
    return values


def lifted_order(prime, signs, scale, base):
    """FLAT.md section 3 with block cut h = (L + scale*sign*chi(-2a))/2, starting from a length-p base."""
    if len(signs) == 1:
        return list(base) if signs[0] == 1 else [prime - 1 - v for v in base]
    inner = lifted_order(prime, signs[1:], scale, base)
    size = len(inner)
    by_rank = sorted(range(size), key=lambda t: inner[t])
    sequence = [prime * t for t in by_rank]
    for a in range(1, (prime + 1) // 2):
        side = [a + prime * t for t in by_rank]
        partner = [prime - a + prime * t for t in by_rank]
        cut = (size + scale * signs[0] * legendre(-2 * a, prime)) // 2
        sequence += side[:cut] + partner + side[cut:]
    ranks = [0] * len(sequence)
    for rank, index in enumerate(sequence):
        ranks[index] = rank
    return ranks


def paley_excess(prime):
    """Max over linear orders of Z_p of sum over ordered pairs i before j of (j-i | p)."""
    qr = [0] * prime
    nq = [0] * prime
    for v in range(prime):
        for u in range(prime):
            if u != v:
                if legendre(v - u, prime) == 1:
                    qr[v] |= 1 << u
                else:
                    nq[v] |= 1 << u
    count = getattr(int, "bit_count", None)
    full = (1 << prime) - 1
    best = [None] * (1 << prime)
    best[0] = 0
    for subset in range(full):
        value = best[subset]
        if value is None:
            continue
        rest = full ^ subset
        while rest:
            bit = rest & -rest
            rest ^= bit
            v = bit.bit_length() - 1
            if count:
                gain = count(subset & qr[v]) - count(subset & nq[v])
            else:
                gain = popcount(subset & qr[v]) - popcount(subset & nq[v])
            target = subset | bit
            if best[target] is None or value + gain > best[target]:
                best[target] = value + gain
    return best[full]


def realizable(target):
    """Exhaustive search for a cyclic ordering with the given score vector (value 0 at position 0)."""
    n = len(target)
    need = [0] + [(n + target[k]) // 2 for k in range(1, n)]
    rises = [0] * n
    placed = [0]
    free = set(range(1, n))

    def extend():
        if not free:
            return True
        for q in sorted(free):
            touched = []
            ok = True
            for u in placed:
                k = (q - u) % n
                rises[k] += 1
                touched.append(k)
                if rises[k] > need[k]:
                    ok = False
                    break
            if ok:
                placed.append(q)
                free.remove(q)
                if extend():
                    return True
                free.add(q)
                placed.pop()
            for k in touched:
                rises[k] -= 1
        return False

    return extend()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also compute F(23)")
    args = parser.parse_args()

    for (prime, c), x in CERTIFICATES.items():
        if sorted(x) != list(range(prime)):
            raise ArithmeticError(f"certificate at p={prime} is not a permutation")
        if scores(x) != [c * legendre(k, prime) for k in range(prime)]:
            raise ArithmeticError(f"certificate at p={prime} does not have scores {c}*(k/p)")
        excess = sum(legendre(j - i, prime) for i in range(prime) for j in range(prime) if x[i] < x[j])
        if excess != c * (prime - 1) // 2:
            raise ArithmeticError(f"excess identity fails at p={prime}")
        print(f"PASS  length {prime}: explicit ordering with scores {c}*(k/{prime})")

    base = CERTIFICATES[(19, 3)]
    for signs in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
        x = lifted_order(19, signs, 3, base)
        if sorted(x) != list(range(361)) or scores(x) != kernel(19, signs, 3):
            raise ArithmeticError(f"lifting fails at length 361 for signs {signs}")
    print("PASS  lifting: length-19 certificate gives 3*K_eps at length 361 for all four sign choices")

    primes = [3, 7, 11, 19] + ([23] if args.full else [])
    for prime in primes:
        excess = paley_excess(prime)
        if excess != EXPECTED_EXCESS[prime]:
            raise ArithmeticError(f"F({prime}) = {excess}, expected {EXPECTED_EXCESS[prime]}")
        bound = 2 * excess / (prime - 1)
        print(f"PASS  F({prime}) = {excess}, so every flat score at length {prime}^m has |c| <= {bound:.3f}")

    if realizable([3 * legendre(k, 11) for k in range(11)]):
        raise ArithmeticError("found an ordering with scores 3*(k/11)")
    if not realizable([legendre(k, 11) for k in range(11)]):
        raise ArithmeticError("search failed to find the unit Paley score at length 11")
    print("PASS  exhaustive search: no cyclic ordering of length 11 has scores 3*(k/11)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
