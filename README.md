# Rise–fall scores of cyclic orderings

Take the powers of four modulo 27 in the order they occur.

```text
1, 4, 16, 10, 13, 25, 19, 22, 7
```

Compare each entry with the one three places ahead, wrapping around. Six entries rise and three fall. The margin is $+3$. At every larger power of three the same shift wins by exactly three.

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

## Which lengths can be flat?

A cyclic list of $N\ge2$ distinct numbers can have rise–fall scores with equal positive power at every nonzero Fourier frequency **exactly when** $N=p^m$ for a prime $p\equiv3\pmod4$ and $m\ge1$. For example, lengths 9 and 49 work. Lengths 15 and 25 are impossible.

At each admissible length, there are exactly $2^{m-1}$ possible score vectors up to scale. The proof constructs a permutation for each shape. It also recovers the quadratic-character kernel from the original modular orbit by adding scores at quadratic-residue multiples of the lag. For $p=7$, these multiples are 1, 2 and 4. [Classification, construction and prior work](FLAT.md)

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

## Research status

The identities and length classification have proofs. The candidate contribution is the exact realization of these kernels by cyclic comparisons, including all admissible score shapes and the modular pooling formula. Publication priority remains unverified.
