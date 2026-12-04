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

Each $\epsilon_r$ can independently be $+1$ or $-1$. Fixing $\epsilon_0=1$ gives exactly $2^{m-1}$ shapes up to scale. Every displayed vector itself occurs as the score of one permutation, with unit votes. Other odd scales can occur as well. Section 5 bounds them and determines them at every power of each admissible prime through 43. The raw modular-power score studied in the [original theorem](PROOF.md) is flat at $p=3$. Section 4 obtains the choice $\epsilon_r=1$ at every level directly from modular powers for each admissible prime.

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

**Values.** The prime-length certificates reach scale 3 at 19 and 23, scale 5 at 31, and scale 7 at 43. Each list is checked by direct comparisons at every lag. Exhaustive searches exclude scale 3 at 11, scale 5 at 23 and scale 7 at 31. The upper bound uses $F(31)=105$ and $F(43)=183$. In the notation of a maximum acyclic subgraph, $F(p)=2\,\mathrm{MAS}(P_p)-\binom p2$. Goemans and Hall give the exact optima at 11, 19 and 23 in Table 2. Both searches below recompute $F(31)$. [Goemans and Hall](https://math.mit.edu/~goemans/PAPERS/GoemansHall-1996-TheStrongestFacetsOfTheAcyclicSubgraphPolytopeAreUnknown.pdf)

At 43, Goemans and Hall found an order with 543 forward arcs. Chindelevitch and Harutyunyan's exhaustive calculation supplies the matching upper bound. This is the only external optimum needed for the scale table. Scale 9 at any $43^m$ requires $21\cdot9\le F(43)=2\,\mathrm{MAS}(P_{43})-903$, or at least 546 forward arcs. An upper bound of 545 therefore suffices to exclude it and every larger scale. The full reproduction report records a second run of the same algorithm, including the upper bound. [Original §7.1 and Appendices E–F](https://arxiv.org/pdf/2607.26690v1#page=16) · [Archived code](https://doi.org/10.5281/zenodo.22040443) · [Full reproduction report](https://github.com/Leonardini/TournamentsBeyond5Voters/blob/060914e8bd816341a681df5bda0cfcda20a301a9/reports/paley43-five-voters/report.md)

| Length | Positive scales |
| --- | --- |
| $3^m$, $7^m$ | exactly 1 |
| $11$ | exactly 1 |
| $11^m$, $m\ge2$ | exactly 1 and 3 |
| $19^m$ | exactly 1 and 3 |
| $23$ | exactly 1 and 3 |
| $23^m$, $m\ge2$ | exactly 1, 3 and 5 |
| $31$ | exactly 1, 3 and 5 |
| $31^m$, $m\ge2$ | exactly 1, 3, 5 and 7 |
| $43^m$ | exactly 1, 3, 5 and 7 |

**Exhaustive prime-length test.** For $q$ a nonzero square, orient the edge from $v$ to $v+q$. The desired ranking puts precisely $(p-c)/2$ edges of each difference $q$ backward. Translation and multiplication of indices by a square preserve all target margins. Since $-1$ is a nonsquare, these operations carry the first two vertices of any ranking to either $(0,1)$ or $(1,0)$. Both orders are searched.

On subsets of the vertices other than 0 and 1, precompute the minimum number $B(A)$ of backward edges in an order of $A$. Here $B(\varnothing)=0$, and placing $v$ first costs the number of edges from $A\setminus\{v\}$ into $v$, plus $B(A\setminus\{v\})$. The search then builds the order one vertex at a time. Choosing $v$ fixes the comparisons with every remaining vertex. Discard a branch if it exceeds a rise or fall quota for any $q$, or if the remaining total backward-edge budget is below $B(A)$. Every completion must meet both tests. Every surviving complete order is checked against the prescribed quotas. The two impossible cases at 23 and 31 visit 6,466,986 and 2,522 search nodes, respectively, after the subset table is built. A separate C program builds each ranking from the top down and fixes the largest entry at 0, so the second largest lies at 1 or $p-1$. It confirms both exclusions and $F(31)=105$. Once two vertices are placed, both searches visit the same number of nodes at every depth; the C totals are one smaller because its first vertex is fixed. [Exact verifier](verify_scale_search.cpp) · [Independent check](verify_scale_search_topdown.c) · [Prime and square certificates](verify_scales.py)

### Combining different orders in the residue classes

Write $b=(p-1)/2$ and $L=p^{m-1}$, with $m\ge2$. **A positive odd scale $c$ occurs if and only if there are $L$ prime-length rank lists whose scores sum to $Lc\chi$. Whenever it occurs, every sign choice at that length is realizable.** Indeed, in any flat ordering the lags $Lu$ act separately on the $L$ residue classes modulo $L$. Restrict the ranking to each class and reverse all the restrictions if the deepest sign is negative. Their scores sum to $Lc\chi$. A nonzero shift in a prime-length cycle has at least one rise and one fall, so this sum also forces $c\le p-2$.

Conversely, use these $L$ orders at the bottom of the Section 3 construction. The $p$ classes at any split may have different internal orders. A unit lag still has margin $c\epsilon_r\chi(u)$ for local lag $u$ at depth $r$, because each cut counts entries on either side of a whole partner class. The cut is valid since its class has size at least $p$. A lag divisible by $p$ adds the child margins, so a lag of valuation $r<m-1$ gets the required factor $p^r$ from the $p^r$ nodes at that depth. At the deepest level one gets the prescribed sum of the leaf scores. Reversing all leaf orders sets the opposite deepest sign without affecting the cuts.

For a prime-length rank list $x$, its excess is $E(x)=\sum_{q\in Q}S_x(q)$, with $Q$ the nonzero squares. The $b$ lists $x^{(a)}_j=x_{aj}$, $a\in Q$, have total score $E(x)\chi$. Indeed $a k$ runs through $Q$ for a square $k$ and through $-Q$ for a nonsquare. Also every odd excess from $-F(p)$ to $F(p)$ occurs. An adjacent transposition in the linear ranking changes the excess by exactly two, and a path of such transpositions joins a maximizing order to its reverse.

**Theorem.** Put $t=(L-1)/b$. A positive odd scale $c\le p$ occurs for every shape at $p^m$ whenever $Lc-1\le tF(p)$. In particular **every positive odd scale strictly below $F(p)/b$ occurs at every exponent $m\ge3$**.

Use one unit-scale leaf and $t$ groups of square relabelings. The integer $t$ is even since $p\equiv1\pmod{2b}$. Choose their $t$ excesses to sum to the even integer $Lc-1$, using the interval of odd excesses just proved. This gives exactly the required collection of $L$ leaves. For the last assertion put $d=F(p)-bc>0$. The condition becomes $td\ge c-1$. At $m\ge3$, $t\ge2(p+1)$, and $c<p$ follows from $F(p)\le pb$. This argument leaves equality with the bound as a separate case.

At $p=23$, the increasing order has excess 69. Interchanging the six adjacent rank pairs $(0,1),(2,3),\ldots,(10,11)$ lowers it to 57. Two groups of eleven square relabelings of this order and one unit-scale leaf contribute $57+57+1=23\cdot5$. Scale 5 therefore first occurs at length 529.

At $p=11$ the target scale 3 meets the bound exactly. Three explicit length-11 orders in the verifier have total score $9\chi$ and each has excess 15. Two copies of the triple and the five square relabelings of its first member contribute $9+9+15=11\cdot3$. This gives scale 3 first at length 121 in the powers of 11.

At $p=31$, scale 7 also meets the bound. The six rank lists and their square multipliers in the verifier give 31 orders, with multiplicities 8, 3, 3, 3, 13 and 1 across the six lists. Their summed margin at each nonzero lag $u$ is $217\chi(u)=31\cdot7\chi(u)$. Joining them produces scale 7 at length 961. The verifier counts every lag of all four sign choices at 121, 529 and 961. Section 3 then lifts each square-length construction to every higher exponent.

## Prior work and scope

- The quadratic Gauss sum and its Galois action are classical. Amiot uses cyclotomic conjugation to classify rational spectral units of finite order. [David Grant, *The quadratic Gauss sum redux*](https://euclid.colorado.edu/~grant/publications/quadraticgauss.pdf) · [Emmanuel Amiot, Section 3.2](https://arxiv.org/abs/0907.0857)
- When every nonzero lag has score $+1$ or $-1$, the positive lags of a flat vector form a cyclic skew Hadamard difference set. The classical classification, due to Baumert (*Cyclic Difference Sets*, Theorem 4.15), gives prime length and the Paley pattern in that case. Sections 1 and 2 reprove it. The magnitudes $p^r$ above allow higher prime powers. [Ó Catháin, Theorem 6.3](https://maths.nuigalway.ie/~padraig/Docs/PadraigOCathainPhdThesis.pdf) ([repository copy](https://researchrepository.universityofgalway.ie/entities/publication/ae633c8c-d41e-4235-ae22-a657cd5f5ed9))
- Edemskiy's generalized cyclotomic sequences already allow an independent choice of residue class at each divisibility level. Chen and Liu give the unit-part Legendre signs explicitly in equation (4). The ordering construction here realizes the signed magnitudes as unweighted comparison counts. [Edemskiy](https://doi.org/10.1007/s10623-010-9474-9) · [Chen and Liu](https://doi.org/10.3390/math7100950)
- Bednay and Bozóki’s Construction 6 for rotationally symmetric tournaments already gives an ordering with an exact one-vote margin for each prescribed sign. Their Proposition 8 and its proof give the unit-scale case at prime length. The supplement writes out the cancellation and then treats the different magnitudes required at higher powers. [Bednay and Bozóki (2013), §2.3](https://eprints.sztaki.hu/7623/) · [Supplement, §2](paper/flat-rise-fall-supplement.tex)
- A related voting problem asks for the fewest rankings that represent a Paley tournament. Our construction prescribes exact margins using all cyclic shifts of one ordering, and Section 5 asks which uniform margins those shifts can give. [Gogoi, preprint](https://doi.org/10.2139/ssrn.6824818)
- Dirichlet's weighted character sum gives the class-number factor in Section 4. [McLeman and Rasmussen, Theorem 1](https://arxiv.org/pdf/1008.4766)

The [one-page note](paper/flat-rise-fall-scores.tex) gives the scale criterion and the 31-to-961 example. Section 3 of the [supplement](paper/flat-rise-fall-supplement.tex) gives the finite scale table and the prime-to-square certificates at 11, 23 and 31.
