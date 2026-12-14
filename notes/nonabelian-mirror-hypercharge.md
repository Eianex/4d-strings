# Standard Model branching and a mixed D-flat direction

**Status `symbolic`** for the projected weights, branching, moment-map
certificate and stabilizer calculation. The gauge theory calculation uses
the canonical quadratic Kähler potential for the massless fields at the
orbifold point. The superpotential along the direction remains open.

The setting is the [order-three Wilson line](nonabelian-mirror-wilson.md)
at generic large torus areas. We use its root convention for the four
level-one factors $A,B,C;D$ in the second $E_8$. The charged untwisted
Ramond weights are the 96 roots of the unbroken algebra and give the
gauginos. The charged chiral multiplets come from twisted sectors.

## The canonical restriction

Choose colour $c$, weak parent $L$ and right parent $R$ from
the first three factors. Orient their triplets so that the three
trinified family representations are
$(3,\overline 3,1)$, $(\overline 3,1,3)$ and
$(1,3,\overline 3)$. Choose the first simple root of $L$ for the
weak algebra. In a factor $X$ let $a_X,b_X$ be the Dynkin labels
of a weight. The Cartan element $H_X$ has eigenvalue $a_X+2b_X$.
Its three eigenvalues on a triplet are $1,1,-2$, and its squared
length is six since the simple roots have squared length two and
mutual inner product $-1$. Use
$$
  6Y_0=-H_L+2H_R,\qquad
  k_{Y_0}=2\lVert Y_0\rVert^2
  =2(6+4\cdot 6)/36=5/3 .
$$
This matches the canonical trinification normalization.
[Trinification branching in arXiv:hep-ph/0403196, §II](https://arxiv.org/abs/hep-ph/0403196).

Project each charged matter weight to its colour labels, weak label
$2T_3=a_L$ and $6Y_0$. Decompose the complete projected character
into irreducible representations and subtract the opposite chirality
in each representation. In each of the six possible regular
assignments of $c,L,R$, the net counts in the five Standard Model
representations are
$$
\begin{array}{c|ccccc}
(SU(3)_c,SU(2)_L)_{6Y_0}
 &(3,2)_1&(\overline3,1)_{-4}&(\overline3,1)_2
 &(1,2)_{-3}&(1,1)_6\\
\hline
\text{net multiplicity} & 8&8&8&8&8 .
\end{array}
$$
The complete index includes further representations. The branching
and the sign obstruction below are checked using integer arithmetic
in `tests/test_heterotic_mirror_hypercharge.py`.

All massless scalar VEVs that preserve colour, weak isospin and $Y_0$
must have zero weight for those generators. Among the charged
twisted matter, the 126 components obeying that necessary condition
have $H_L=0$ (110 components) or $H_L=-2$ (16).
Full-gauge singlets have $H_L=0$ as well. This census can be used as
a relaxation because it only tests Cartan weights. The $H_L$ moment
has no FI constant, since $H_L$ lies in a simple factor. It equals
$-2$ times the sum of squared norms of the $H_L=-2$ VEVs in this
subspace. Consequently all these VEVs must vanish on a D-flat
direction preserving the canonical generators. $H_L$ remains
unbroken and is independent of $Y_0$. The obstruction applies to
massless scalar VEVs in these regular frames at the orbifold point.

## A spectator admixture permits the breaking

Take $c=B,L=\overline C,R=\overline A$, where a bar reverses the
Dynkin labels. Keep the original label convention for $D$.
Add $2(a_D+b_D)$ to the eigenvalue of $6Y_0$ to define $6Y$.
The added generator is twice the sum of the two spectator simple
coroots, whose sum has norm squared two. It is orthogonal to $Y_0$.
Thus $k_Y=5/3+2\cdot 8/36=19/9$.
The original trinified family constituents have zero spectator
charge. Other multiplets can now pair differently with them.
The net multiplicities in the five representations above, using
$Y$, are $8,8,6,6,8$. The number of weak doublets including
colour multiplicity is even.

The following eight scalar components are present and neutral
under $SU(3)_c\times SU(2)_L\times U(1)_Y$. The class uses the
ordered representatives in `cubic_mirror.py` starting at zero.
$a$ is the added translation label and $6E$ is six times the
oscillator level. $T$ uses the integer units of the Wilson spectrum.

| Class | $a$ | $6E$ | $b_L$ | $(a_R,b_R)$ | $(a_D,b_D)$ | $T$ | VEV norm squared |
|---:|---:|---:|---:|:---:|:---:|---:|---:|
| 1 | 1 | 0 | -1 | $(-1,0)$ | $(0,0)$ | 0 | 1 |
| 4 | 1 | 0 | -1 | $(1,-1)$ | $(0,0)$ | 0 | 1 |
| 3 | 1 | 0 | 1 | $(0,0)$ | $(1,0)$ | 0 | 2 |
| 1 | 1 | 0 | 0 | $(-1,1)$ | $(0,-1)$ | 0 | 1 |
| 1 | 1 | 0 | 0 | $(1,0)$ | $(0,-1)$ | 0 | 1 |
| 4 | 0 | 2 | 0 | $(0,0)$ | $(-1,1)$ | 0 | 2 |
| 6 | 0 | 0 | 0 | $(0,0)$ | $(0,0)$ | -9 | 1 |
| 6 | 0 | 0 | 0 | $(0,0)$ | $(0,0)$ | 9 | 1 |

Every field has $a_L=0$ and is a singlet of the hidden $E_6$.
The two rows in the same $(3_R,3_D)$ representation use its two
distinct copies. Each field therefore takes a VEV in one weight
direction. A root operator changes the weight, so its expectation
on such a vector is zero. The weighted sum of the Cartan charges is
zero and the matrix of the six displayed charges has rank five. The
null generator on those Cartans is exactly $Y$.

In $L$ a weak-singlet triplet component breaks both root pairs
outside the weak algebra. In each of $R,D$ the support occupies
at least two distinct triplet axes, counting a triplet and its
conjugate as using the same axes. Each root pair connects two
axes and acts on at least one of the chosen VEVs. Images of
different roots belong to distinct weight spaces within a single
field, so a linear combination of broken root generators cannot
annihilate the VEVs. This leaves the visible Lie algebra
$\mathfrak{su}(3)_c\oplus\mathfrak{su}(2)_L\oplus\mathfrak{u}(1)_Y$
and the hidden $\mathfrak e_6$. The global quotient of the gauge
group remains open.

## The marked Yukawa at the orbifold point

The three previously verified external weights all have zero colour
and weak labels. Their mixed hypercharges are $(-1/3,+1/3,0)$,
in order of oscillator levels $1/6,1/3,1/2$. This assignment is
exact. The cubic is neutral at the orbifold point. The $T=-9$
VEV in the certificate uses a level-zero field, while the
$T=-9$ leg of the cubic has level $1/2$.
The calculation leaves open the actual F equations, the mass and
mixing of these fields along a supersymmetric direction, and the
normalized Yukawa there.
