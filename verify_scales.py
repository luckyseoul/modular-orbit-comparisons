"""Check prime and square-length Paley margins (FLAT.md, Section 5).

Default run: certificate orderings, the excess bound F(p) by subset dynamic programming for
p in {3, 7, 11, 19}, and an exhaustive proof that margin 3 is impossible at length 11.
Add --full to also compute F(23) (about a minute in pure Python).
"""

import argparse
import sys

# Rank lists in cyclic index order. Each certificate has scores exactly c * (k/p).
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
    (43, 7): [0, 14, 17, 31, 11, 29, 6, 10, 13, 3, 40, 24, 27, 12, 22, 25, 1, 20, 32, 19, 7,
              15, 16, 28, 34, 26, 41, 42, 35, 33, 23, 2, 21, 9, 39, 5, 30, 18, 37, 38, 4, 8, 36],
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


def join_classes(prime, orders, outer_margin):
    """Join one independently ordered child per residue, preserving its internal comparisons."""
    size = len(orders[0])
    by_rank = [sorted(range(size), key=row.__getitem__) for row in orders]
    sequence = [prime * t for t in by_rank[0]]
    for a in range(1, (prime + 1) // 2):
        side = [a + prime * t for t in by_rank[a]]
        partner = [prime - a + prime * t for t in by_rank[prime - a]]
        cut = (size + outer_margin * legendre(-2 * a, prime)) // 2
        sequence += side[:cut] + partner + side[cut:]
    ranks = [0] * len(sequence)
    for rank, index in enumerate(sequence):
        ranks[index] = rank
    return ranks


def lifted_order(prime, signs, scale, base):
    """Copy the smaller order into every residue class, as in FLAT.md, Section 3."""
    if len(signs) == 1:
        return list(base) if signs[0] == 1 else [prime - 1 - v for v in base]
    inner = lifted_order(prime, signs[1:], scale, base)
    return join_classes(prime, [inner] * prime, scale * signs[0])


def square_relabelings(order):
    p = len(order)
    return [[order[a * j % p] for j in range(p)] for a in range(1, p) if legendre(a, p) == 1]


def square_certificates():
    # At 11 the three profiles sum to 9*chi. Five square relabelings add 15*chi.
    triple = [
        [0, 3, 9, 6, 7, 4, 10, 2, 8, 1, 5],
        [0, 4, 5, 7, 1, 6, 8, 9, 2, 3, 10],
        [0, 2, 10, 1, 4, 6, 3, 5, 9, 7, 8],
    ]
    yield 11, 3, square_relabelings(triple[0]) + 2 * triple

    # At 23 the increasing order has excess 69. Six adjacent swaps reduce it to 57.
    seed = list(range(23))
    for i in range(0, 12, 2):
        seed[i], seed[i + 1] = seed[i + 1], seed[i]
    unit = join_classes(23, [[0]] * 23, 1)
    yield 23, 5, [unit] + 2 * square_relabelings(seed)

    # Each seed is a rank list. Its multipliers specify the relabelings used at 31.
    seeds = [
        ([0, 14, 8, 24, 19, 1, 28, 10, 5, 21, 16, 30, 12, 7, 23, 18, 13, 27, 9, 4, 20, 15, 29, 25, 6, 2, 17, 11, 26, 22, 3],
         [4, 5, 14, 16, 19, 19, 20, 25]),
        ([0, 16, 10, 24, 20, 1, 28, 12, 7, 22, 3, 30, 14, 9, 4, 19, 15, 27, 11, 6, 21, 17, 29, 25, 8, 2, 18, 13, 26, 23, 5],
         [2, 5, 18]),
        ([0, 14, 8, 25, 20, 1, 16, 10, 5, 22, 17, 30, 12, 7, 24, 19, 13, 28, 9, 4, 21, 15, 29, 26, 6, 2, 18, 11, 27, 23, 3],
         [8, 9, 16]),
        ([0, 14, 9, 23, 19, 1, 28, 11, 6, 21, 16, 30, 25, 8, 3, 18, 13, 27, 10, 5, 20, 15, 29, 24, 7, 2, 17, 12, 26, 22, 4],
         [14, 20, 28]),
        ([0, 13, 9, 23, 19, 1, 28, 10, 6, 21, 15, 30, 25, 8, 3, 18, 12, 27, 16, 5, 20, 14, 29, 24, 7, 2, 17, 11, 26, 22, 4],
         [1, 1, 2, 4, 7, 7, 8, 9, 10, 10, 18, 25, 28]),
        ([0, 18, 4, 24, 5, 11, 6, 16, 26, 21, 27, 8, 28, 14, 1, 20, 9, 29, 15, 2, 10, 19, 7, 25, 13, 22, 30, 17, 3, 23, 12],
         [9]),
    ]
    children = [[row[a * j % 31] for j in range(31)] for row, multipliers in seeds for a in multipliers]
    yield 31, 7, children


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

    for prime, c, orders in square_certificates():
        if len(orders) != prime or any(sorted(row) != list(range(prime)) for row in orders):
            raise ArithmeticError(f"invalid child orders for p={prime}")
        combined = [sum(column) for column in zip(*(scores(row) for row in orders))]
        if combined != [prime * c * legendre(k, prime) for k in range(prime)]:
            raise ArithmeticError(f"child margins do not sum to the target for p={prime}")
        for inner_sign in (1, -1):
            children = orders if inner_sign == 1 else [[prime - 1 - v for v in row] for row in orders]
            for outer_sign in (1, -1):
                x = join_classes(prime, children, outer_sign * c)
                if sorted(x) != list(range(prime**2)) or scores(x) != kernel(prime, (outer_sign, inner_sign), c):
                    raise ArithmeticError(f"square certificate failed for p={prime}, signs={outer_sign, inner_sign}")
        print(f"PASS  all four sign choices at length {prime**2}, scale {c}, by direct comparisons")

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
