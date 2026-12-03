# Rise–fall counts for modular powers

Let $p$ be an odd prime and $n\ge2$. Put $M=p^n$, $N=p^{n-1}$, and write $[z]_M$ for the least nonnegative residue. Define $x_j=[(1+p)^j]_M$ and

$$
S(k)=\sum_{j=0}^{N-1}\operatorname{sgn}(x_{j+k}-x_j).
$$

Indices are cyclic and the comparison uses the ordinary integer order.

## 1. The count at each lag

**Theorem.** For $0<k<N$, write $k=p^r u$ with $p\nmid u$ and let $a=[u]_p$. Then

$$
S(k)=p^r(p-2a).
$$

**Proof.** The binomial theorem gives

$$
(1+p)^k-1\equiv p^{r+1}u\pmod{p^{r+2}}.
$$

Indeed, if $b\ge1$, raising $1+p^b c$ to the $p$th power gives $1+p^{b+1}c$ modulo $p^{b+2}$ because $p$ is odd. Apply this $r$ times and then raise to $u$. The same argument holds for every positive exponent. Hence $1+p$ has order $N$ modulo $M$, and one cycle visits every residue $1\bmod p$ exactly once.

Fix $k$ and let $D$ be the number of falls. The forward modular gap is

$$
\delta_j=[x_{j+k}-x_j]_M=[((1+p)^k-1)x_j]_M.
$$

The signed integer differences sum to zero around the cycle. Taking least residues adds $M$ exactly once per fall, so $\sum_j\delta_j=MD$.

Write $(1+p)^k-1=p^{r+1}v$, where $v\equiv a\pmod p$. Reducing the orbit modulo $M/p^{r+1}$ visits each residue $1\bmod p$ there equally often. Multiplication by $v$ takes these bijectively to the residues $a\bmod p$. Thus the gaps occur equally often along the arithmetic progression with first term $p^{r+1}a$, step $p^{r+2}$, and last term $p^{r+1}a+M-p^{r+2}$. Its mean yields

$$
D=\frac{N}{M}\left(p^{r+1}a+\frac{M-p^{r+2}}2\right).
$$

There are no ties for a nonzero lag. Substituting in $S(k)=N-2D$ proves the formula.

In terms of Dedekind's sawtooth $((x))=x-\lfloor x\rfloor-\tfrac12$, the theorem reads $S(k)=-2p^{r+1}((a/p))$. The same counting step works for any cyclic group of units, and [Other orbits](ORBITS.md) gives the general formula.

## 2. The finite Fourier transform

Use the convention $\widehat S(t)=\sum_{k=0}^{N-1} S(k)e^{2\pi i tk/N}$. We have $\widehat S(0)=0$ by $S(N-k)=-S(k)$. For $0<t<N$, remove all factors of $p$ from $t$ and call its remaining residue modulo $p$ the digit $d\in\{1,\ldots,p-1\}$. Then

$$
\widehat S(t)=iN\cot(\pi d/p).
$$

**Proof.** Write $N=p^m$. Partition the nonzero lags as $k=p^r(a+pj)$ with $1\le a<p$ and $0\le j<p^{m-r-1}$. At fixed $r,a$, summing the exponential over $j$ gives zero unless $p^{m-r-1}\mid t$. If $p^{m-r}\mid t$, all phases at this level equal one and $\sum_{a=1}^{p-1}(p-2a)=0$. Only $r=m-1-v_p(t)$ survives, where $v_p(t)$ is the exponent of $p$ in $t$.

Put $z=e^{2\pi i d/p}$. The surviving sum is

$$
p^{m-1}\sum_{a=1}^{p-1}(p-2a)z^a
=p^m\frac{1+z}{1-z}
=iN\cot(\pi d/p).
$$

The middle identity follows from $\sum_{a=1}^{p-1}z^a=-1$ and $\sum_{a=1}^{p-1}az^a=-p/(1-z)$.

On each valuation level this is Eisenstein's finite Fourier series of the sawtooth, $((n/p))=\frac{i}{2p}\sum_{k=1}^{p-1}\cot(\pi k/p)\,e^{2\pi ikn/p}$, scaled by $-2p^{r+1}$.

## 3. Ternary autocorrelation and Hilbert kernel

For $p=3$, both possible digits give $|\widehat S(t)|^2=N^2/3$. For every odd prime $p\ge5$, digits 1 and 2 give different magnitudes. This proves uniqueness within the stated family.

Let $C(h)=\sum_{k=0}^{N-1}S(k)S(k+h)$ with indices modulo $N$. Its Fourier transform is $|\widehat S(t)|^2$. For $p=3$, inversion gives

$$
C(0)=\frac{N(N-1)}3,\qquad C(h)=-\frac N3\quad(0<h<N).
$$

For nonzero $k=3^r u$, define $|k|_3=3^{-r}$ and let $\chi_3(u)$ be $+1$ for $u\equiv1\pmod3$ and $-1$ for $u\equiv2\pmod3$. The count in Section 1 is exactly $\chi_3(u)/|k|_3$. This is the 3-adic Hilbert kernel evaluated on the nonzero residue classes, up to the choice of normalization. Both the valuation and the digit are independent of the representative of a nonzero class modulo $N$.

For the explicit finite normalization, let $Hf(j)=(\sqrt{3}/N)\sum_k S(k)f(j-k)$. Its multiplier is zero on constants and $i\chi_3(d)$ at every nonzero frequency, by Section 2. In particular, $H^2f=-f$ for every mean-zero vector.

The squares modulo $3^n$ are exactly the residues $1\bmod3$. So this ternary score is also the $p=3$ case of a second family, comparisons along the square class modulo $p^n$ for $p\equiv3\pmod4$, where the class number of $\mathbb Q(\sqrt{-p})$ multiplies a $p$-adic Hilbert kernel. [Other orbits, Section 3](ORBITS.md#3-square-classes-and-the-class-number)

## Prior work

- Michael Coons and Heath Winning study the modular distribution of powers of two modulo powers of three. The powers of four occur at the even exponents of their orbit. [Journal of Integer Sequences, 2015](https://cs.uwaterloo.ca/journals/JIS/VOL18/Coons/coons2.html)
- Christoph Bandt studies up–down balance at a specified lag. With uniform sampling over our cycle, his normalized statistic is $S(k)/N$ for nonzero $k$. [Statistical Papers, Section 7](https://doi.org/10.1007/s00362-020-01171-7)
- Yu. A. Neretin gives the $p$-adic Hilbert kernel in terms of the quadratic character of the first nonzero digit and the $p$-adic norm. [Section 4.1, p. 345](https://www.mat.univie.ac.at/~neretin/sharo.pdf#page=9) · [journal record and English PDF](https://www.mathnet.ru/eng/im919)
- Phillips defined $p$-adic analogues of the Hilbert transform from a set $\Phi$ of frequencies with $\Phi\cap-\Phi=\emptyset$ and $\Phi\cup-\Phi$ equal to all nonzero frequencies. For $p=3$, the frequencies with first digit 1 give the multiplier $i\chi_3(d)$ above. [K. Phillips, *Pacific J. Math.* 23 (1967), 329–347](https://msp.org/pjm/1967/23-2/p12.xhtml)
- The cotangent formula in Section 2 is Eisenstein's finite Fourier series of the sawtooth function, the main tool for Dedekind sums. [Rademacher and Grosswald, *Dedekind Sums*, p. 14](https://doi.org/10.5948/UPO9781614440161)
- The count in Section 1 compares $x$ with $[cx]_M$ over a subgroup. Over the full unit group modulo a prime the count is always balanced, as Sun's Lemma 2.7 shows. [Zhi-Wei Sun, *Finite Fields Appl.* 59 (2019)](https://arxiv.org/abs/1809.07766)
