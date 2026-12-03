"""SAT search for a cyclic ordering of prime length p whose rise-fall scores are all c*(k/p).

Requires PySAT (pip install python-sat). See verify_scales.py for directly checked prime-length certificates.

    python3 scale_search.py 23 5 --timeout 7200

Variables y[i,j] (i<j) say that entry i is below entry j. Transitivity clauses make the
relation a linear order, entry 0 is fixed as the minimum, and a totalizer encodes the exact
number of rises (p + c*(k/p))/2 at each lag k <= (p-1)/2. Prints SAT with an ordering,
UNSAT, or UNKNOWN when the time limit interrupts the solver.
"""

import argparse
import sys
import threading
from itertools import combinations

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver


def legendre(a, prime):
    a %= prime
    if a == 0:
        return 0
    return 1 if pow(a, (prime - 1) // 2, prime) == 1 else -1


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("prime", type=int)
    parser.add_argument("scale", type=int)
    parser.add_argument("--timeout", type=float, default=600.0, help="seconds before interrupting the solver")
    parser.add_argument("--solver", default="cadical195")
    args = parser.parse_args()
    p, c = args.prime, args.scale
    if p < 3 or p % 4 != 3 or any(p % d == 0 for d in range(3, int(p**0.5) + 1, 2)):
        parser.error("prime must be a prime congruent to 3 modulo 4")
    if c % 2 == 0 or abs(c) > p - 2:
        parser.error("scale must be odd with |scale| <= p - 2")

    pool = IDPool()
    y = {(i, j): pool.id(("y", i, j)) for i, j in combinations(range(p), 2)}

    def below(i, j):
        return y[i, j] if i < j else -y[j, i]

    clauses = []
    for i, j, k in combinations(range(p), 3):
        clauses.append([-y[i, j], -y[j, k], y[i, k]])
        clauses.append([y[i, j], y[j, k], -y[i, k]])
    clauses.extend([y[0, j]] for j in range(1, p))
    for lag in range(1, (p - 1) // 2 + 1):
        rises = (p + c * legendre(lag, p)) // 2
        lits = [below(j, (j + lag) % p) for j in range(p)]
        enc = CardEnc.equals(lits=lits, bound=rises, top_id=pool.top, encoding=EncType.totalizer)
        pool.occupy(pool.top + 1, enc.nv)
        pool.top = max(pool.top, enc.nv)
        clauses.extend(enc.clauses)

    with Solver(name=args.solver, bootstrap_with=clauses) as solver:
        timer = threading.Timer(args.timeout, solver.interrupt)
        timer.start()
        result = solver.solve_limited(expect_interrupt=True)
        timer.cancel()
        if result is None:
            print(f"UNKNOWN  p={p} c={c} after {args.timeout:g} s")
            return 2
        if not result:
            print(f"UNSAT  p={p} c={c}")
            return 0
        positive = {lit for lit in solver.get_model() if lit > 0}

    def holds(lit):
        return lit in positive if lit > 0 else -lit not in positive

    # entry i = number of entries below it
    x = [sum(1 for j in range(p) if j != i and holds(below(j, i))) for i in range(p)]
    scores = [sum((x[(j + k) % p] > x[j]) - (x[(j + k) % p] < x[j]) for j in range(p)) for k in range(1, p)]
    if sorted(x) != list(range(p)) or scores != [c * legendre(k, p) for k in range(1, p)]:
        print("decoded model fails the check", file=sys.stderr)
        return 1
    print(f"SAT  p={p} c={c}  ordering={x}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
