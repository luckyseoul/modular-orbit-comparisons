# Rise–fall scores of cyclic orderings

Take the powers of four modulo 27 in the order they occur.

```text
1, 4, 16, 10, 13, 25, 19, 22, 7
```

Compare each entry with the one three places ahead, wrapping around. Six entries rise and three fall. The margin is $+3$. At every larger power of three the same shift wins by exactly three.

The short note **Exact margins for flat cyclic rise–fall scores** gives a criterion for the margins a single cyclic ordering can realize. At length 31 the maximum average over square steps is seven, yet no ordering scores seven on every square step. The pattern first occurs at 961 among powers of 31. The note also gives the exact probability for Bozóki’s Paley dice. [Read the two-page note (PDF)](paper/flat-rise-fall-scores.pdf) · [Full proofs and certificates (PDF)](paper/flat-rise-fall-supplement.pdf) · [Unit-margin predecessor](https://eprints.sztaki.hu/7623/)

Compile the note with `latexmk -pdf -cd paper/flat-rise-fall-scores.tex` or `tectonic paper/flat-rise-fall-scores.tex`. To compile the supplement, use `paper/flat-rise-fall-supplement.tex` in the same command.

## Powers of four

Let $x_j$ be the least nonnegative residue of $4^j$ modulo $3^n$, with $n\ge 2$. The cycle has length $N=3^{n-1}$. Let $S(k)$ be the number of rises minus the number of falls from $x_j$ to $x_{j+k}$ over the full cycle. Set $S(0)=0$.

For $0<k<N$, write $k=3^r u$ with $3\nmid u$. Then

$$
S(k)=
\begin{cases}
 3^r & u\equiv 1\pmod 3,\\
-3^r & u\equiv 2\pmod 3.
\end{cases}
$$

Thus the order comparisons recover the lowest nonzero term of the balanced ternary expansion of $k$. The score vector has an exact second property. Its dot product with **every nonzero cyclic shift** equals $-N/3$.

The proof covers $(1+p)^j\bmod p^n$ for every odd prime $p$ and gives its Fourier transform explicitly. Three is the unique odd prime in this family for which all nonzero frequencies have the same power. The ternary score agrees with the finite restriction of the 3-adic Hilbert kernel up to normalization. [Proof and references](PROOF.md)

## Other orbits

The same count works along any cyclic group of units. A group that contains $-1$ scores zero at every lag. For $p\equiv3\pmod4$, let $c$ generate the squares modulo $p^n$ and write $c^k-1=p^s w$ with $p\nmid w$. Then

$$
S(k)=h^*\,p^s\left(\frac wp\right),
$$

where $h^*$ is the class number $h(-p)$ for $p>3$ and $1/3$ for $p=3$. The powers of four are the case $p=3$. For example, along the powers of 2 modulo 23 the lag-1 margin is $h(-23)=3$. [Theorem and proof](ORBITS.md)

## Which lengths can be flat?

A cyclic list of $N\ge2$ distinct numbers can have rise–fall scores with equal positive power at every nonzero Fourier frequency **exactly when** $N=p^m$ for a prime $p\equiv3\pmod4$ and $m\ge1$. For example, lengths 9 and 49 work. Lengths 15 and 25 are impossible.

At each admissible length, there are exactly $2^{m-1}$ possible score vectors up to scale. The proof constructs a permutation for each shape. It also recovers the quadratic-character kernel from the original modular orbit by adding scores at quadratic-residue multiples of the lag. For $p=7$, these multiples are 1, 2 and 4. [Classification, construction and prior work](FLAT.md)

Changing the exponent can introduce a new scale. Scale 3 is impossible at length 11 and appears at 121. Scale 5 is impossible at 23 and appears at 529. Scale 7 is impossible at 31, appears at 961, and already occurs at prime length 43. These results determine all scales at every power of the seven admissible primes through 43. Every positive odd scale strictly below the Paley excess bound occurs at every exponent from three onward. [Proofs and complete status table](FLAT.md#5-which-scales-occur)

## Reproduce

Run the standard exact checks with Python 3.8 or later.

```sh
python3 verify.py
```

To check a particular modulus, supply its prime and exponent. This example uses $5^4$.

```sh
python3 verify.py --prime 5 --exponent 4
```

The verifier counts every lag directly, checks all Fourier frequencies with integer arithmetic, and checks every ternary cyclic dot product. A mismatch produces a nonzero exit status. Direct enumeration takes $O(N^2)$ time and $O(N)$ memory.

Run `python3 verify_flat.py` for the ordering construction and modular pooling identity. It also enumerates all cyclic orderings through length 9 and all candidate Fourier sign patterns at odd lengths through 31.

Run `python3 verify_orbits.py` for the general orbit formula, the class-number theorem and the exact dice probabilities at every eligible prime from 7 through 67. Run `python3 verify_scales.py` for the prime certificates, all four sign choices at 121, 529 and 961, the excess bound and the exhaustive search at length 11. Add `--full` to recompute the bound at length 23, which takes about a minute.

The exact prime-length exclusion search uses a C++20 compiler. The optional final argument sets the expected answer and makes a mismatch exit with status 1. At length 31 the subset table uses 512 MiB.

```sh
c++ -O3 -std=c++20 verify_scale_search.cpp -o /tmp/verify_scale_search
/tmp/verify_scale_search 23 3 SAT
/tmp/verify_scale_search 23 5 UNSAT
/tmp/verify_scale_search 31 7 UNSAT
```

An independent C search builds each ranking from the top down and fixes the largest entry at position 0. It needs GCC or Clang, and 1 GiB at length 31.

```sh
cc -O3 verify_scale_search_topdown.c -o /tmp/verify_scale_search_topdown
/tmp/verify_scale_search_topdown 23 3 SAT
/tmp/verify_scale_search_topdown 23 5 UNSAT
/tmp/verify_scale_search_topdown 31 7 UNSAT
```

## Research status

The note proves the exact scale criterion for a single cyclic ordering and shows that all positive odd scales strictly below the Paley bound occur from exponent three onward. The supplement gives the three prime-to-square transitions at 11, 23 and 31. The general case of equality with the bound remains open. [Scale theorem and finite results](FLAT.md#5-which-scales-occur)
