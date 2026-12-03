# Rise–fall scores of other multiplicative orbits

Let $M\ge2$ and let $K$ be a cyclic group of units modulo $M$ with generator $c$ and order $L\ge2$. Put $x_j=[c^j]_M$ and

$$
S(k)=\sum_{j\bmod L}\operatorname{sgn}(x_{j+k}-x_j).
$$

The [original theorem](PROOF.md) is the case $M=p^n$, $c=1+p$.

## 1. The counting step

Fix $0<k<L$. The argument of [PROOF.md, Section 1](PROOF.md#1-the-count-at-each-lag) applies without change. The forward gaps are $[(c^k-1)x_j]_M$, they sum to $M$ times the number of falls, and there are no ties. Hence

$$
S(k)=L-\frac2M\sum_{x\in K}\bigl[(c^k-1)x\bigr]_M .
$$

Let $g=\gcd(c^k-1,M)$, $M'=M/g$ and $c^k-1=gy$. For each prime $q$ dividing $M$, either $q\nmid M'$ or $q\nmid y$, so $y$ is a unit modulo $M'$. Then $[(c^k-1)x]_M=g\,[yx]_{M'}$. As $x$ runs over $K$, the residue $yx$ runs over the coset $yK'$ of the image $K'$ of $K$ modulo $M'$, each element $L/|K'|$ times.

## 2. Bernoulli form

**Theorem 1.** For $0<k<L$,

$$
S(k)=-\frac{2L}{\varphi(M')}\sum_{\psi}\overline{\psi}(y)\,B_\psi,\qquad
B_\psi=\frac1{M'}\sum_{z=1}^{M'}\psi(z)\,z,
$$

where $\psi$ runs over the odd Dirichlet characters modulo $M'$ that are trivial on $K'$.

**Proof.** Expand the indicator of the coset $yK'$ in the characters of $(\mathbb Z/M'\mathbb Z)^\times/K'$. The trivial character contributes the sum of all units, $M'\varphi(M')/2$. For a nontrivial even character, the substitution $z\mapsto M'-z$ gives $T=M'\sum_z\psi(z)-T=-T$ for $T=\sum_z\psi(z)z$, so it contributes zero. Substituting the coset sum in Section 1 leaves only the odd characters.

**Corollary 1.** If $-1\in K$, then $S(k)=0$ at every lag, because no odd character is trivial on $K'$. Directly, $x\mapsto M-x$ maps $K$ to itself and reverses every comparison. In particular, the orbit of a primitive root modulo $p^n$ has as many rises as falls at every lag.

**Corollary 2.** For $M=p^n$ and $c=1+p$, write $k=p^r u$ and $a=[u]_p$, so that $y\equiv a\pmod p$. The characters are the odd characters modulo $p$, $B_\psi$ is the usual $B_{1,\psi}$, and the identity $\sum_{\psi\ \mathrm{odd}}\overline\psi(a)B_{1,\psi}=\tfrac{p-1}{2p}(2a-p)$ returns $S(k)=p^r(p-2a)$ from [PROOF.md](PROOF.md). In sawtooth form, $S(k)=-2p^{r+1}((a/p))$.

## 3. Square classes and the class number

**Theorem 2.** Let $p\equiv3\pmod4$ be prime, $n\ge1$, and let $c$ generate the squares modulo $p^n$, so that $L=p^{n-1}(p-1)/2$. For $0<k<L$ write $c^k-1=p^s w$ with $p\nmid w$. Then

$$
S(k)=h^*\,p^s\,\chi(w),\qquad h^*=\begin{cases}h(-p)&p>3,\\ 1/3&p=3,\end{cases}
$$

where $\chi$ is the Legendre symbol and $h(-p)$ is the class number of $\mathbb Q(\sqrt{-p})$.

Equivalently, $S(k)=h^*\operatorname{sgn}_p(c^k-1)/|c^k-1|_p$, where $\operatorname{sgn}_p$ is the Legendre symbol of the first nonzero $p$-adic digit. This is the $p$-adic Hilbert kernel, the shape $K_+$ of [FLAT.md](FLAT.md) and the ternary kernel of [PROOF.md, Section 3](PROOF.md#3-ternary-autocorrelation-and-hilbert-kernel), evaluated at $c^k-1$ instead of at the lag.

**Proof.** Here $g=p^s$ and $M'=p^e$ with $e=n-s\ge1$, and $K'$ is the set of squares modulo $p^e$. Writing a unit as $z=a+pt$ gives $\sum_z\chi(z)z=p^{e-1}\sum_{a=1}^{p-1}a\chi(a)=-p^e h^*$, by Dirichlet's formula for $p>3$ and by direct evaluation at $p=3$. The squares modulo $p^e$ therefore sum to $p^e\varphi(p^e)/4-p^eh^*/2$ and the non-squares to $p^e\varphi(p^e)/4+p^eh^*/2$. By Section 1 the gaps are $p^s$ times the squares or the non-squares, according to $\chi(w)$, each taken $p^s$ times. The number of falls is $D=p^s\varphi(p^e)/4-\chi(w)p^sh^*/2$, and $S(k)=L-2D$ gives the formula.

At $p=3$ the squares modulo $3^n$ are the residues $1\bmod3$ and $c=4$ generates them. For $k=3^r u$ we get $4^k-1=3^{r+1}w$ with $w\equiv u\pmod3$, so Theorem 2 returns $S(k)=3^r\chi(u)$, the theorem in the [README](README.md). The ternary theorem thus has two generalizations. [PROOF.md](PROOF.md) keeps the subgroup $1+p\mathbb Z$ for every odd prime and gets sawtooth values. Theorem 2 keeps the square class for $p\equiv3\pmod4$ and gets the class number times a Hilbert kernel.

For example, the powers of 2 modulo 23 are $1,2,4,8,16,9,18,13,3,6,12$. At lag 1 there are seven rises and four falls. The margin 3 is $h(-23)$, and $\chi(2-1)=1$.

**Corollary 3.** The pooled sum of [FLAT.md, Section 4](FLAT.md#4-pooling-the-original-modular-comparisons) is a single rise–fall score. If $c^k=(1+p)^{k''}$, then

$$
\sum_{a\in Q}S_p(ak'')=S(k),
$$

where $S_p$ is the raw score of $(1+p)^j \bmod p^n$ and $S$ is the square-class score. Both sides equal $h^*p^{r+1}\chi(u)$ for $k''=p^r u$. So pooling over quadratic-residue multiples of the lag is the same as comparing over the whole square class at the lags that lie in $1+p\mathbb Z$.

**Flatness.** For $p>3$ and $n\ge2$ the length $L$ has two different prime factors, so [FLAT.md, Section 1](FLAT.md#1-necessary-cycle-lengths) rules out a flat score. For $n=1$ every entry has magnitude $h(-p)$. A flat score then needs $L$ to be a prime $q\equiv3\pmod4$ and $\chi(c^k-1)=\pm(k/q)$ at every lag. Among the primes $p<2\cdot10^5$ this happens only at $p=7$, where $L=3$.

## Reproduce

```sh
python3 verify_orbits.py
```

It checks the counting step on random moduli and generators, the vanishing for orbits that contain $-1$, Theorem 1 numerically for prime-power moduli, Theorem 2 exactly for every prime $p\equiv3\pmod4$ below 140 with $n\le3$ and several generators, and Corollary 3.

## Prior work

- The sums of quadratic residues behind Theorem 2 are Dirichlet's. Girstmair surveys their use for the distribution of power residues, with the class sums in equations (12) and (17). [Kurt Girstmair, *Power residues, digit expansions and relative class numbers*](https://arxiv.org/abs/2509.21094)
- For the full unit group modulo a prime, Sun's Lemma 2.7 counts $x$ with $\{ax+b\}_p>x$ as exactly $(p-1)/2$. [Zhi-Wei Sun, *Finite Fields Appl.* 59 (2019), 246–283](https://arxiv.org/abs/1809.07766)
- Generalized Bernoulli numbers and their class-number formulas are in [Washington, *Introduction to Cyclotomic Fields*, Chapter 4](https://doi.org/10.1007/978-1-4612-1934-7).

The ingredients are classical. The candidate contribution is reading them as rise–fall comparison counts along a multiplicative orbit. Priority remains unverified.
