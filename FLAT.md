# Which cycle lengths admit flat rise–fall scores?

For a cyclic ordering of $N\ge2$ distinct real numbers $x_j$, put

$$
S_x(k)=\sum_{j\bmod N}\operatorname{sgn}(x_{j+k}-x_j).
$$

Call a score **flat** if all its nonzero Fourier frequencies have the same strictly positive magnitude. We use the unnormalized Fourier transform with positive exponential. Replacing each entry by its rank preserves every comparison.

**Theorem.** A flat ordering exists exactly when $N=p^m$ for a prime $p\equiv3\pmod4$ and $m\ge1$. Write $\chi$ for the Legendre symbol modulo $p$. Up to nonzero rational scale, all possible score vectors are

$$
K_\epsilon(0)=0,\qquad
K_\epsilon(p^r u)=\epsilon_r p^r\chi(u)
\quad(0\le r<m,\ p\nmid u).
$$

Each $\epsilon_r$ can independently be $+1$ or $-1$. Fixing $\epsilon_0=1$ gives exactly $2^{m-1}$ shapes up to scale. Every displayed vector itself occurs as the score of one permutation, with unit votes. Other odd scales can occur as well. Section 5 bounds them and determines them at the lengths $3^m$, $7^m$ and $19^m$. The raw modular-power score studied in the [original theorem](PROOF.md) is flat at $p=3$. Section 4 obtains the choice $\epsilon_r=1$ at every level directly from modular powers for each admissible prime.

For example, the cyclic list $(0,2,4,5,6,3,1)$ has scores $(0,1,1,-1,1,-1,-1)$. At length 49, the two shapes agree at shifts coprime to 7 and have opposite signs at the nonzero multiples of 7. Both have dot product $-7$ with every nontrivial cyclic shift of themselves.

## 1. Necessary cycle lengths

The argument applies to any rational vector $F$ with $F(-k)=-F(k)$. Every rise–fall score has this symmetry by shifting the summation index. Each Fourier coefficient is purely imaginary and $\widehat F(0)=0$. If $F$ is flat, its nonzero-frequency coefficients therefore take just two values, $\alpha$ and $-\alpha$, with $\alpha\ne0$. For even $N$, the coefficient at $N/2$ is also real and hence zero. This excludes even lengths.

For a prime $p\mid N$, put $\alpha_p=\widehat F(N/p)\in\mathbb Q(\zeta_p)$, where $\zeta_d=e^{2\pi i/d}$. If another prime $q$ divides $N$, then $\alpha_q=\pm\alpha_p$. The Chinese remainder theorem gives a cyclotomic automorphism of $\mathbb Q(\zeta_{pq})$ that conjugates $\zeta_p$ and fixes $\zeta_q$. It negates $\alpha_p$ and fixes $\alpha_q$, contradicting their equality up to sign.

It follows that $N=p^m$ for one odd prime. The automorphism $\sigma_b:\zeta_p\mapsto\zeta_p^b$ sends $\alpha_p$ to $\pm\alpha_p$ because $F$ has rational coefficients. The ratios $\sigma_b(\alpha_p)/\alpha_p$ form a multiplicative character with values in $\{1,-1\}$. Complex conjugation gives value $-1$ at $b=-1$. The cyclic group of nonzero residues modulo $p$ has exactly one nontrivial quadratic character, the Legendre symbol. Its value at $-1$ forces $p\equiv3\pmod4$.

## 2. All rational shapes

Let $G=\sum_{a=1}^{p-1}\chi(a)\zeta_p^a$. A change of variable gives $\sigma_b(G)=\chi(b)G$. Also $|G|^2=p$. Indeed, substituting $a=sb$ in the double sum for $|G|^2$ gives an inner sum $\sum_{b=1}^{p-1}\zeta_p^{(s-1)b}$ equal to $p-1$ at $s=1$ and $-1$ elsewhere. Now $\alpha_p/G$ is fixed by every automorphism of $\mathbb Q(\zeta_p)$, so it is a nonzero rational number.

For each order $p^\ell$, $1\le\ell\le m$, the representative Fourier coefficient $\widehat F(p^{m-\ell})$ equals $\pm\alpha_p$. All other coefficients of that order follow by cyclotomic conjugation. Changing its frequency by a unit $v$ multiplies the coefficient by $\chi(v)$. Thus the spectrum has at most one independent sign for each order after its scale is specified.

To identify the resulting vectors, write a nonzero frequency $t=p^s v$ with $p\nmid v$. Direct summation gives

$$
\widehat K_\epsilon(t)=p^{m-1}\epsilon_{m-1-s}\chi(v)G.
$$

In fact, at valuation $r$ write the lag as $p^r(a+pj)$. Summing over $j$ gives zero unless $p^{m-r-1}\mid t$. If $p^{m-r}\mid t$, the sum over $a$ is zero because $\sum_a\chi(a)=0$. At the one surviving level $r=m-1-s$ the remaining sum is the Gauss sum shown above. Fourier inversion now proves the classification and the count up to scale. For scale one the common squared Fourier magnitude is $N^2/p$. The cyclic dot products are $N(N-1)/p$ at zero and $-N/p$ at every other shift.

If a flat vector has all its nonzero entries of one magnitude, it is a multiple of a $K_\epsilon$ whose levels have equal size, so $m=1$. This recovers the classical fact that a cyclic skew Hadamard difference set has prime order and is a Paley set (see the prior work below).

Two shapes are restrictions of kernels on $\mathbb Q_p$ that are homogeneous under $x\mapsto px$. The choice $\epsilon_r=1$ is $\operatorname{sgn}_p(x)/|x|_p$, where $\operatorname{sgn}_p$ is the Legendre symbol of the first nonzero digit; this sign is the Hilbert symbol $(x,-p)_p$. The choice $\epsilon_r=(-1)^r$ is $(x,p)_p/|x|_p$. These two signs are the odd quadratic characters of $\mathbb Q_p^\times$, attached to $\mathbb Q_p(\sqrt{-p})$ and $\mathbb Q_p(\sqrt p)$. For $m\ge3$ the remaining $2^{m-1}-2$ shapes are not homogeneous.

## 3. One permutation for every sign choice

Build an order on the **indices** and use their ranks as the entries $x_j$. Induct on $m$, starting with the single index at length one. Put $L=p^{m-1}$. In each class $C_a=\{a+pt:0\le t<L\}$, order $t$ by the construction for $(\epsilon_1,\ldots,\epsilon_{m-1})$.

Place $C_0$ first. For $a=1,\ldots,(p-1)/2$, append one block made of $C_a$ and $C_{p-a}$ in the following order.

1. Take the first $h=(L+\epsilon_0\chi(-2a))/2$ entries of $C_a$.
2. Take all of $C_{p-a}$.
3. Take the remaining entries of $C_a$.

Here $L$ is odd, so $h$ is an integer, including when $L=1$. Each residue class keeps its prescribed internal order.

If $p\mid k$, the shift acts within each of the $p$ classes as shift $k/p$ in the smaller ordering. Their scores add to $pK_{(\epsilon_1,\ldots)}(k/p)$.

If $p\nmid k$, comparisons between different blocks cancel in pairs under $j\mapsto-j-k$. This involution reverses the two block labels because an index and its negative belong to the same block. A comparison inside a block must start in residue $-k/2$ and end in residue $k/2$ modulo $p$. For $k\equiv-2a$, the shift pairs $C_a$ bijectively with $C_{p-a}$. Exactly $h$ entries of $C_a$ lie below the entire partner class, giving margin $2h-L=\epsilon_0\chi(k)$. The opposite shift reverses the margin. These two cases prove the construction at every lag.

## 4. Pooling the original modular comparisons

Let $S_p$ be the raw score of $(1+p)^j\bmod p^{m+1}$ and let $Q$ be the least positive representatives of the nonzero squares modulo $p$. With all $\epsilon_r=1$ the kernel also satisfies

$$
\sum_{a\in Q} S_p(ak)=B_p K_+(k),\qquad
B_p=\sum_{a\in Q}(p-2a).
$$

Indeed, for $k=p^r u$ the raw formula is $S_p(ak)=p^r(p-2[au]_p)$. Multiplication by $u$ takes $Q$ to itself or to its complement according to $\chi(u)$. The two sums are negatives because the sum over all nonzero residues is zero. The identity also holds at lag zero. For $p\equiv3\pmod4$, $B_p$ sums an odd number of odd integers and is nonzero.

At $p=7$ the three scores $S_7(k), S_7(2k), S_7(4k)$ sum to $7K_+(k)$. At $p=23$ the factor is 69. More generally, $B_3=1$ and for $p>3$ in this congruence class, $B_p=-\sum_{a=1}^{p-1}a\chi(a)=p\,h(-p)$ by Dirichlet's class number formula, where $h(-p)$ is the class number of $\mathbb Q(\sqrt{-p})$.

The pooled sum is itself a rise–fall score. It equals the score of the orbit of a generator of the squares modulo $p^{m+1}$, at the lags whose power lies in $1+p\mathbb Z$. [Other orbits, Corollary 3](ORBITS.md#3-square-classes-and-the-class-number)

## 5. Which scales occur

A flat score $cK_\epsilon$ has entries $\pm c$ at the lags prime to $p$. These entries have the parity of $N$, so $c$ is an odd integer. Reversing the order of the entries negates the score, so it is enough to study $c>0$.

**Lifting.** Run the construction of Section 3 with $h=(L+c\,\epsilon_0\chi(-2a))/2$ instead. The margin inside each block becomes $c\,\epsilon_0\chi(k)$, and the shifts by multiples of $p$ still add the inner scores. If the inner order has score $cK_{(\epsilon_1,\ldots,\epsilon_{m-1})}$ and $c\le L$, the result has score $cK_\epsilon$. Hence a scale that occurs at length $p$ occurs for every shape at every length $p^m$.

**Bound.** Let $F(p)$ be the largest value of $\sum\chi(j-i)$, summed over the pairs with $i$ before $j$, among all linear orders of $\mathbb Z_p$. This is the largest excess of a linear order over the Paley tournament. If $cK_\epsilon$ is a rise–fall score at length $p^m$, then

$$
c\le\frac{2F(p)}{p-1}.
$$

To see this, put $L=p^{m-1}$ and order the positions by their entries. The sum $\sum_u\chi(u)\,\mathrm{rises}(Lu)$ equals $\tfrac12\sum_u\chi(u)S(Lu)=\tfrac12 c\,\epsilon_{m-1}L(p-1)$. It also splits over the $L$ classes of positions modulo $L$. On the class $a+L\mathbb Z_p$ the induced order of $\mathbb Z_p$ contributes at most $F(p)$. Reversing the order handles the other sign of $\epsilon_{m-1}$.

Subset dynamic programming gives $F(3)=1$, $F(7)=7$, $F(11)=15$, $F(19)=43$ and $F(23)=69$. A bilinear character sum bound, $|\sum_{a\in A,b\in B}\chi(b-a)|\le\sqrt{p|A||B|}$, applied to repeated halves of an order, gives $F(p)=O(p^{3/2}\log p)$ and so $c=O(\sqrt p\log p)$.

**Values.** SAT searches found orderings of length 19 and 23 with every score $3\chi(k)$, and orderings of length 31 and 43 with every score $3\chi(k)$ or $5\chi(k)$. [verify_scales.py](verify_scales.py) checks them directly, and [scale_search.py](scale_search.py) reruns the search (it needs PySAT). Margin 5 at length 23 got no answer within 30 minutes on two cores. An exhaustive search shows that no ordering of length 11 has scores $3\chi(k)$, even though the bound allows it. Together with lifting, the positive scales are as follows.

| Length | Positive scales |
| --- | --- |
| $3^m$, $7^m$ | exactly 1 |
| $11$ | exactly 1 |
| $11^m$, $m\ge2$ | 1, possibly 3 |
| $19^m$ | exactly 1 and 3 |
| $23^m$ | 1 and 3, possibly 5 |
| $31^m$, $43^m$ | 1, 3 and 5, larger values open |

So the flat score vectors at the lengths $3^m$ and $7^m$ are exactly the $2^m$ vectors $\pm K_\epsilon$, and at the lengths $19^m$ they are the $2^{m+1}$ vectors $\pm K_\epsilon$ and $\pm3K_\epsilon$. Which odd scales occur in general, and whether the largest grows like $\sqrt p$, is open.

## Prior work and scope

- The quadratic Gauss sum and its Galois action are classical. Amiot uses cyclotomic conjugation to classify rational spectral units of finite order. [David Grant, *The quadratic Gauss sum redux*](https://euclid.colorado.edu/~grant/publications/quadraticgauss.pdf) · [Emmanuel Amiot, Section 3.2](https://arxiv.org/abs/0907.0857)
- When every nonzero lag has score $+1$ or $-1$, the positive lags of a flat vector form a cyclic skew Hadamard difference set. The classical classification, due to Baumert (*Cyclic Difference Sets*, Theorem 4.15), gives prime length and the Paley pattern in that case. Sections 1 and 2 reprove it. The magnitudes $p^r$ above allow higher prime powers. [Ó Catháin, Theorem 6.3](https://maths.nuigalway.ie/~padraig/Docs/PadraigOCathainPhdThesis.pdf) ([repository copy](https://researchrepository.universityofgalway.ie/entities/publication/ae633c8c-d41e-4235-ae22-a657cd5f5ed9))
- A related voting problem asks for the fewest rankings that represent a Paley tournament. Our construction prescribes exact margins using all cyclic shifts of one ordering, and Section 5 asks which uniform margins those shifts can give. [Gogoi, preprint](https://doi.org/10.2139/ssrn.6824818)
- Dirichlet's weighted character sum gives the class-number factor in Section 4. [McLeman and Rasmussen, Theorem 1](https://arxiv.org/pdf/1008.4766)

The candidate contribution is the exact realization by cyclic rise–fall comparisons, including the recursive construction and the modular-orbit formula. Priority remains unverified.
