# Optimal symmetric Werner–Holevo mixtures from matchings

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Physics Commons PC-90296 / Partial solution / 18 December 2026

## 1. Results

Let $d=2m-1\ge3$, $r=dm$ and let $N_d$ be the minimum number
of unitary conjugations, with arbitrary positive probabilities,
realizing
$$
                   \Phi_d(X)=\frac{\operatorname{Tr}(X)I+X^{\mathsf T}}{d+1}.
$$
The question [1] asks whether $N_d=r$ always. A Hadamard matrix
here is **real** with entries $\pm1$ and mutually orthogonal rows.
It is skew if $H+H^{\mathsf T}=2I$.

**Theorem A.** Suppose there is a Hadamard matrix of order $m$
and either a symmetric or a skew Hadamard matrix of order $2m$.
Then $N_d=r$. In particular:

1. $N_d=r$ for every $d=2^t-1$, $t\ge2$. More generally for any odd
   $v>1$ put $s$ equal to the number of ones in the binary expansion
   of $(v-1)/2$. Then
   $$
            d=2^t v-1,\qquad t\ge16s+2
                    \quad\Longrightarrow\quad N_d=r.         \tag{1}
   $$
2. Using the Hadamard censuses [5,6], $N_d=r$ for **all**
   $d\equiv7\pmod8$ up to and including 1327.
3. Using the symmetric-order bound of Kolpakov [7, Corollary 7],
   for any fixed odd integer $b>1$, every sufficiently large real
   $x$ admits a composite solution dimension $d$ divisible by $b$
   with
   $$
             x<d\le x+2^{\,2^{C\,3^{\log^* x}}}                \tag{2}
   $$
   for an absolute $C$. The gap is smaller asymptotically than
   any fixed positive power of any fixed iterated logarithm.

**Theorem B.** Fix **any** partition of the edges of $K_d$ into
$d$ matchings missing one vertex each. Require each unitary to be
supported on the diagonal and one of those matchings, which may
depend on the unitary. Attaining $r$ in this class is equivalent to
the existence of a Hadamard matrix of order $m$ and a complex
matrix satisfying (4) below. If there is no Hadamard of order $m$,
this class needs at least $r+m$ terms, even with arbitrary weights.

We prove both theorems below. For (1) we include a direct account
of the needed Hadamard input from [7]. The stronger statements 2
and 3 are separate applications of recent preprints. Theorem B
is **not** a lower bound above $r$ for unrestricted mixtures. The
all-odd-dimensions question remains open here.

\newpage

## 2. The channel and the matching model

We use the equivalence of Girard et al. [2, Theorem 19]. To fix
weights and conventions, column-stack a matrix into a vector.
With $P$ the orthogonal projection onto the symmetric matrices,
the Choi matrix of the channel is $P/m$, since the two summands
in the numerator give identity and swap. Hence for probabilities
$p_j$ and unitaries $U_j$ we need
$$
      \sum_j\alpha_j\,\operatorname{vec}(U_j)
                   \operatorname{vec}(U_j)^*=P,\qquad
                          \alpha_j=m p_j .                    \tag{3}
$$
Every participating unitary is symmetric by positivity, and
$r=\operatorname{rank}P$ is a lower bound. With exactly $r$
columns the scaled vectors form an orthonormal basis of the range,
so $\alpha_j=1/d$. Conversely it suffices to exhibit $r$
Hilbert–Schmidt orthogonal symmetric unitaries. These give the
uniform probabilities $1/r$.

Use any partition as in Theorem B. Label a matching by its missing
vertex $i$. Every vertex is missed just once by counting incident
edges. Such partitions always exist: on $\mathbb Z/d$ use pairs
$\{i+a,i-a\}$ for $1\le a\le m-1$ in group $i$, since two is
invertible. We call this the matching model; it permits zero entries
on any of the allowed positions.

**Relation to earlier work.** Girard et al. [2, Theorem 22] use
matchings with a singleton, Fourier phases, and $d$ additional
diagonal terms for the upper bound $r+d$. Levick and Rahaman
[3, Theorem 3.8 and Corollary 3.12] attain $r$ for primes
$d\equiv7\pmod8$ via equiangular real projections. Their
construction already uses pairs and Hadamard signs. Ma [4,
Theorems 8 and 10] reports an exact construction at five and
certified bases for odd $d\le67$ using chirped circulants. We
do not require those computations. Our method allows the diagonal
data to be designed separately from the pairing, in particular
by **symmetric** Hadamard matrices with no difference-set
hypothesis. We do not claim that every resulting dimension is new.

Here is the separate diagonal problem from Theorem B: find
$V\in M_d(\mathbb C)$ such that
$$
       VV^*=2dI,\qquad |V_{ii}|=\sqrt{d+1},\qquad
                       |V_{ij}|=1\quad(i\ne j).              \tag{4}
$$
There is no condition on which two entries in a row are paired.
The next section explains why.

\newpage

## 3. From diagonal data to the basis

Suppose (4) and a Hadamard $H$ of order $m$ are given.
Normalize one row of $H$ to all ones by column signs. In each
group $i$, index the other rows by the $m-1$ edges of that
matching. The $m$ columns index the $m$ matrices $U_{i,t}$ of
the group.

Use diagonal $z_j=V_{ij}/\sqrt{d+1}$, independent of $t$. At
the missed vertex $|z_i|=1$. For every pair $e=\{j,k\}$ choose
a unit-modulus $w_e$ with
$$
                       w_e^2=-z_j/\overline{z_k}.             \tag{5}
$$
This is possible because $|z_j|=|z_k|=1/\sqrt{d+1}$. On that pair
use the symmetric block
$$
    \begin{pmatrix}
    z_j & w_e H_{et}\sqrt{d/(d+1)}\\
    w_e H_{et}\sqrt{d/(d+1)} & z_k
    \end{pmatrix}.
$$
Both row norms are one, and $z_j\bar w_e+w_e\overline{z_k}=0$,
so the block is unitary. Unspecified entries are zero.

For different groups, only diagonal contributions survive in
the Hilbert–Schmidt inner product, giving zero by (4).
Within group $i$ the common diagonal has squared norm
$2d/(d+1)$. Each paired position contributes twice, so
$$
 \operatorname{Tr}(U_{i,t}^* U_{i,u})=
       \frac{2d}{d+1}\left(1+\sum_e H_{et}H_{eu}\right)
                 =d\,\delta_{tu}.
$$
Thus we have all $dm$ matrices. The freedom in (5) works
edge by edge; no phase equations around a cycle have to be solved.

**Skew input for (4).** Normalize the first row of a skew
Hadamard of order $d+1$ to ones by simultaneous signs on rows
and columns. In block form it is
$\left(\begin{smallmatrix}1&\mathbf1^{\mathsf T}\\
-\mathbf1&I+C\end{smallmatrix}\right)$ with $C$ skew-symmetric,
zero diagonal and signs elsewhere. Orthogonality gives
$CJ=JC=0$, $CC^{\mathsf T}=dI-J$, where $J$ is all ones.
Put
$$
 c=\sqrt{d/(d+1)},\qquad b=1/\sqrt{d+1},\qquad
 a=\sqrt{d+1-b^2},\qquad V=aI+cC+\mathrm i b J.
$$
The moduli are as required, and
$VV^*=(a^2+dc^2)I+(db^2-c^2)J=2dI$.

\newpage

## 4. Symmetric input and ranges of dimensions

Take a symmetric Hadamard of order $d+1$. After a global sign
and simultaneous signs on rows and columns, its first row and
column are all ones. Its remaining square $W$ satisfies
$$
 W=W^{\mathsf T},\qquad WJ=JW=-J,\qquad W^2=(d+1)I-J .
$$
Take $0<g<1$ solving
$$
          2g\sqrt{d+g^2}+(d-1)g^2=1 .
$$
The left side increases continuously from zero past one. Put
$$
          a=\sqrt{d+g^2}-g,\quad c=\sqrt{1-g^2},\quad
          V=cW+\mathrm i(aI+gJ).
$$
The off-diagonal squared moduli are $c^2+g^2=1$ and the diagonal
ones are $c^2+(a+g)^2=d+1$.
Since the real and imaginary parts commute,
$$
 VV^*=\big((d+1)c^2+a^2\big)I+
                    (2ag+dg^2-c^2)J .
$$
The equation for $g$ kills the coefficient of $J$. The diagonal
entries of the Gram matrix are $2d$ by the row norms, proving (4)
and the construction in Theorem A.

**Orders.** A symmetric Hadamard of order $m$ suffices by
tensoring with the symmetric two-by-two Walsh matrix to reach
$2m$. This gives all the stated powers of two minus one. For
(1), use the construction in the appendix at order $m=2^{t-1}v$.

For the census assertion, put $d+1=8u$, $1\le u\le166$.
All orders $m=4u\le664$ are known ordinary Hadamard orders
[5, introduction]. Tables 4 and 5 of [6] list the 100 smallest
open orders of each type, extending beyond 1328 in both lists.
In Table 4 the only open order divisible by eight at most 1328
is $8\cdot149$, and this is absent from Table 5. This verifies
the needed disjunction at $2m$. No unknown order is treated as
an impossibility.

For (2), use base-two logs, iterating to at most two for $\log^*$.
By [7, Corollary 7] and doubling, every odd $v\le x$ has a
symmetric Hadamard of order $2^jv$ for every
$j\ge E=\lceil 2^{C_0\,3^{\log^* x}}\rceil$, increasing $C_0$
to cover small $v$ by (1)'s construction. Take the first integer
$u>(x+1)/2^{E+1}$ with $2^{E+1}u\equiv1\bmod b$. It exists within
$b$ steps and $u\le x$ for large $x$ with fixed $b$. Removing
the powers of two from $u$ shows that $m=2^E u$ qualifies. Then
$d=2m-1$ is composite for $x>b$ and $d-x\le b2^{E+1}$, giving (2).
For fixed $j$, $3^{\log^* x}=o(\log^{(j+2)}x)$: put
$y=\log^{(j+2)}x$ and use $\log^*y\le 2+\log\log y$ for large
$y$. Taking two logarithms gives the claimed gap comparison.

\newpage

## 5. Necessity, including nonuniform weights

Assume (3) is realized in the matching model. Assign each
diagonal-only term arbitrarily to one group. Let $k_i$ be the
number of columns in group $i$, and put
$\lambda_i=\sum_{j\in i}\alpha_j$. Form a $d\times k_i$ matrix
$B_i$ with columns the diagonals of $\sqrt{\alpha_j}U_j$ and
write $D_i=B_i B_i^*$.

In orthonormal symmetric coordinates the other rows of the
synthesis matrix in (3) are the edge rows with entries
$\sqrt{2\alpha_j}(U_j)_{ab}$ at $e=\{a,b\}$. The rows on the
edges of group $i$ are supported in its $k_i$ columns. They are
orthonormal there and orthogonal to every row of $B_i$ by (3).
Moreover the missed vertex has diagonal entry of modulus one in
every matrix of this group. Thus
$$
 \begin{aligned}
 k_i&\ge m,\qquad
 \operatorname{rank}D_i\le k_i-(m-1),\qquad \sum_i D_i=I,\\
 (D_i)_{aa}&=\begin{cases}
   \lambda_i,&a=i,\\
   \lambda_i-1/2,&a\ne i .
 \end{cases}
 \end{aligned}                                                \tag{6}
$$
Indeed at a matched vertex, unitarity splits the row norm between
its diagonal and the edge entry; summing the latter squared moduli
with weights $\alpha_j$ gives $1/2$. In particular $\lambda_i\ge1/2$.

**A group with $k_i=m$.** Here $\operatorname{rank}D_i=1$.
Multiply each unitary by a scalar phase so its missed entry is
one. Since the weighted diagonal rows are proportional to the
missed row, all unitaries in the group have the same diagonal.
At each matched vertex its squared modulus is
$1-1/(2\lambda_i)$ by (6), so the squared edge modulus is
$1/(2\lambda_i)$.

If $\lambda_i>1/2$, each edge phase is now fixed up to a sign
by the same orthogonality equation (5). Remove one reference
phase per edge row, and adjoin the missed row divided by
$\sqrt{\lambda_i}$. The resulting square matrix has orthonormal
rows and column $j$ consists of signs times
$\sqrt{\alpha_j/\lambda_i}$. Its unit column norms force
$\alpha_j=\lambda_i/m$. Rescaling yields a real Hadamard of
order $m$.

If $\lambda_i=1/2$, the paired diagonals vanish, so the phase
argument does **not** apply. In precisely this case (6) gives
$D_i=e_i e_i^*/2$. Retaining this alternative is essential for
the count with arbitrary weights.

\newpage

## 6. Counting extra terms

If the total is $r=dm$, then every $k_i=m$, and (3) gives
$\alpha_j=1/d$ for all $j$. Thus $\lambda_i=m/d>1/2$.
Section 5 produces the Hadamard and the common diagonal in each
group. Its missed entry is one, and the other entries have
squared modulus $1-d/(2m)=1/(d+1)$. Distinct groups have no
common off-diagonal entries, so their diagonals must be
orthogonal by the basis criterion. Taking these diagonals as
rows and multiplying by $\sqrt{d+1}$ gives (4), including the
required norms. This proves the necessity in Theorem B, and
Section 3 proved sufficiency.

Suppose now there is **no** Hadamard of order $m$. Let $a$ count
the groups with $k_i=m$ and put $h=\sum_i(k_i-m)$. Each other
group costs at least one extra term, so $h\ge d-a$. On the other
hand every group of size $m$ is in the second case of Section 5.
Deleting all those groups from the sum of the $D_i$ leaves
$$
             I-\frac12\sum_{i:\,k_i=m} e_i e_i^* ,
$$
which has rank $d$. By (6) the sum of the individual ranks left
is at most $d-a+h$, hence $h\ge a$ as well. Therefore
$$
       \sum_i k_i=r+h\ge r+\max(a,d-a)\ge r+m.
$$

For $m>2$ a Hadamard requires $4\mid m$: normalize the first
row to ones, split the columns by signs of the second row and
use orthogonality with both to see that the third row is
balanced on each half. Thus outside $d\equiv7\pmod 8$, for
odd $d\ge5$, the minimum **within this fixed matching model**
lies between $r+m$ and $r+d$. The upper bound follows from
[2, Theorem 22], or directly by using $m$ Fourier columns per
matching with the missed vertex and each edge given one Fourier
row, zero paired diagonals, and $\alpha_j=1/(2m)$. Each group
contributes $e_i e_i^*/2$ to the diagonal covariance and gives
the required edge rows. Add $d$ diagonal unitaries using the
columns of the unnormalized Fourier matrix of order $d$, each
with $\alpha_j=1/(2d)$, to supply the missing $I/2$.

For example $d=5$ has unrestricted minimum 15 [4] but needs at
least 18 terms in this model. The restriction concerns a single
partition chosen for the entire mixture. The proof does not
exclude unrestricted supports or even a different matching
chosen freely for each matrix.

\newpage

## Appendix. Explicit symmetric orders for (1)

We give the shorter-to-verify, $16s+1$ exponent argument of
**Kolpakov** [7, Lemma 8], specialized to binary lengths. This
is background for (1), not a claim of a new Hadamard construction.

Write $x=(v-1)/2$ as a sum of $s$ distinct powers of two.
Partition $1,\ldots,x$ into consecutive intervals of these
lengths. For each length $\ell$ there are sign polynomials $u,w$
supported on $[0,\ell-1]$ with
$uu^*+ww^*=2\ell$, where star inverts the variable. Start
with $(1,1)$ and double by $(u+z^\ell w,u-z^\ell w)$.

Identify cyclic shifts of size $2v$ with powers of $z$ modulo
$z^{2v}-1$, so star is transpose. On an interval starting at
$j$ place $U=z^j u(z)$ and on its reflection put
$W=z^{-j}w(z^{-1})$. Use the two circulants
$$
                   U+W,\qquad z^v(U-W)
$$
per interval, plus the singleton circulants $1,z^v$. Their
supports partition the shifts, each support closed under
negation. The sum of their Grams is $(4x+2)I=2vI$, since
the cross terms cancel. Split every circulant into symmetric
and skew parts. At each occupied position exactly one part
has a sign. Discard zero matrices, calling the remaining
symmetric parts $A_i$ and skew parts $B_j$. All commute and
$$
                      \sum_i A_i^2-\sum_j B_j^2=2vI.
$$
Their respective counts $p,b$ satisfy $2\le p\le 2s+2$
and $1\le b\le 2s$: the singletons are symmetric, and for
each interval the two circulants have opposite relative signs
at corresponding reflected positions.

Here are the three real symmetric sign matrices $E,F,G$ of
order 16 from [7]. The entry at binary four-vectors $u,w$ is
$(-1)^{Q(u)+u^{\mathsf T}Mw+Q(w)}$. Write $u=(a,b',c,d')^{\mathsf T}$.
$$
\begin{array}{c|c|l}
 &\text{rows of }M&Q(u)\\ \hline
 E&1000,0100,0010,0001&0\\
 F&0011,0111,1100,1101&b'+ab'+b'd'+cd'\\
 G&1011,0111,1110,1101&ab'+ac+b'd'+cd'
\end{array}
$$
Their squares are $16I$ and $EF=FE,\ EG=GE,\ FG=-GF$.
These finite identities can be checked by direct multiplication
(the accompanying integer script does this). For hand verification
the product for data $(M,Q),(N,P)$ has entries
$$
 (-1)^{Q(u)+P(w)}\sum_{z\in\mathbb F_2^4}
              (-1)^{Q(z)+P(z)+z^{\mathsf T}(Mu+Nw)}.
$$

\newpage

## Completing the doubling argument

For $p$ labels use words of length $p-1$:
$$
     G^{\otimes i}\otimes F\otimes E^{\otimes(p-2-i)}
                   \quad (0\le i\le p-2),\qquad
                   G^{\otimes(p-1)}.
$$
Distinct words anticommute because $F$ meets $G$ exactly once.
Do the same for the $b$ labels in disjoint slots. Use $E$ in
the other family's slots. With $h=p+b-2\le4s$ slots, the resulting
matrices $P_i,Q_j$ are symmetric sign matrices of order $D=16^h$
squaring to $DI$; the two families commute with each other. An
empty word denotes the scalar one.

Form $T=\sum_i A_i\otimes P_i+\sum_j B_j\otimes Q_j$. By the
support partition $T$ has sign entries. In $TT^{\mathsf T}$
the cross terms within each family cancel by anticommutation,
and those between families cancel because exactly one circulant
is skew. Hence $TT^{\mathsf T}=2vD I$. Multiply on the right
by $R\otimes I_D$, where $R$ inverts the cyclic index. Every
circulant times $R$ is symmetric, so the product is a symmetric
Hadamard of order $2^{1+4h}v$. Doubling gives every exponent at
least $16s+1$, as required.

## References

1. L. Yan, [Physics Commons PC-90296, proposal #2869](https://github.com/OpenRSI-Foundation/physics-commons/issues/2869). See also the [2018 MathOverflow question](https://mathoverflow.net/questions/316985).
2. M. Girard, D. Leung, J. Levick, C.-K. Li, V. Paulsen, Y. T. Poon and J. Watrous, [On the mixed-unitary rank of quantum channels](https://arxiv.org/pdf/2003.14405v1), Theorems 19 and 22.
3. J. Levick and M. Rahaman, [An extension of Bravyi–Smolin's construction for UMEBs](https://arxiv.org/pdf/2105.00975v2), §3, especially Theorem 3.8 and Corollary 3.12.
4. Q. Ma, [Orthogonal bases of symmetric unitary matrices in odd dimensions and the mixed-unitary rank of the symmetric Werner–Holevo channel](https://hexagonmath.org/pdf/2611.00505v1), Hexagon preprint, Theorems 8 and 10.
5. R. Egan, I. S. Kotsireas, S. London and P. Ó Catháin, [Recent progress in the construction of Hadamard matrices](https://arxiv.org/pdf/2610.27175v3), introduction.
6. D. Ž. Đoković, I. S. Kotsireas, K. Kumar, P. Ó Catháin and J. Seberry, [Skew and symmetric Hadamard matrices](https://arxiv.org/pdf/2612.12658v1), Tables 4 and 5, §5.
7. A. Kolpakov, [Hadamard orders in short intervals](https://hexagonmath.org/pdf/2612.00445v3), Hexagon preprint, §5, Lemma 8 and Corollary 7.
