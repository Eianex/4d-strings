# Six compact oscillator combinations decay at the diagonal cusp

**Status `symbolic`** for the operator decomposition and period metric.
**Status `formal`** for the integer period minimum and the parity of the
opposite-period residue. **Status `heuristic`** for the free-field
large-radius bound on the transported three-point matrix. We keep
the conventions and transported external spaces of the
[diagonal six-radius channel](niemeier-a5d4-yukawa-transport.md).

## Compact and gauge oscillators

In each left six-cycle, let $j_i$ be the primitive oscillator of
energy $1/6$. The twelve primitive states consist of six vacuum
flavours, with both $j_1$ and $j_2$ above each flavour. This
pairing uses the left twist vacuum and the complete right vertex
label, including the scalar H momentum.

The geometric embedding maps the signed right three-cycle to the
same antisymmetric half of each left six-cycle, with relative
coefficient $+1$. Within the primitive Fourier planes it follows
that $(j_1+j_2)/\sqrt2$ lies entirely in the moving compact
coordinates and $(j_1-j_2)/\sqrt2$ entirely in their gauge
complement. Their two real span matrices are orthogonal with
respect to the left form. Thus the marked first-leg space splits
into six compact and six gauge combinations with canonical
oscillator normalization. The middle oscillators in the
transported witnesses lie in the order-three Fourier planes of
the same two six-cycles. These planes are wholly gauge. The last
leg has no momentum along a moving fixed direction by the
[zero-mode test](niemeier-a5d4-yukawa-transport.md#which-states-can-be-followed).
The projections are exact in
`tests/test_niemeier_a5d4_ascents.py`.

## Cost of a primitive compact period

Write $s$ for the common boost parameter, so the opposite
isotropic graph grows by $e^s$. On the elliptic cover use the
integral primitive winding basis $w_1,w_2$ of the
[Wilson-glue computation](niemeier-a5d4-cusp-wilson.md).
The squared norm of the right projection of the opposite-graph
lift of $w=a w_1+b w_2$ is
$$
  \lVert v_R(w)\rVert^2
  =\frac{a^2-ab+b^2}{8},\qquad (a,b)\in\mathbb Z^2 .
$$
This follows from the exact Gram matrix times sixteen
$\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)$.
The norm after the boost includes the factor $e^{2s}$.
Lean proves that the displayed quadratic numerator is at least
one for a nonzero pair, and $(1,0)$ attains it.
See `FourDStrings.niemeier_primitive_period_minimum` and
`tests/test_niemeier_a5d4_cusp.py`.

The same basis gives the exact diagonal pairing
$$
  \langle X(2w),w\rangle
   = \frac{a^2+ab+b^2}{2}\pmod{\mathbb Z},
$$
where $X$ is the momentum residue of the winding lift.
It is zero on the even class and one half on each nonzero
parity class. This is a character evaluation on the Narain
residue. Translating it into the physical coefficient of the
$g^3$ vertex requires the other affine data.
See `FourDStrings.niemeier_opposite_period_parity`.

## Suppression of the compact part of the tensor

The cover separates the Gaussian fluctuations in the moving
compact coordinates from the gauge fluctuations, since their
linear monodromies preserve both subspaces. In a row with
the compact primitive first leg, no other vertex has a
compact oscillator or fixed momentum that can source this
single left derivative. Its contribution is therefore the
classical derivative on the elliptic cover. In particular
the zero compact period contributes zero to that row even
when a gauge period is present.
[Classical and quantum twist terms, Dixon et al., DOI 10.1016/0550-3213(87)90676-6](https://doi.org/10.1016/0550-3213(87)90676-6).

The compact holonomies are powers of the same affine
generator. Its common affine shift in the order-two and
order-three products cancels from the winding of the cover
translation $BA^{-2}$. The remaining period is a difference
of integral spatial translations, and lies in the primitive
lattice $W_6$. Gauge gluing and projected phases can weight
those periods, including relative signs, while the compact
metric just computed is independent of those phases.

For fixed insertions at $0,1,\infty$ the elliptic complex
structure is constant. The classical compact action in every
nonzero primitive period is bounded below by
$\kappa e^{2s}(a^2-ab+b^2)$ for some $\kappa>0$ in
the given worldsheet normalization. The derivative contributes
at most a power of $e^s$ times a polynomial in the period.
The gauge directions have fixed metric along this boost.
The discrete Narain gluing gives finitely many gauge residue
classes modulo the gauge lattice, and their Gaussian factors
are bounded uniformly after summing the integer gauge periods.
With canonical external norms, the compact rows are bounded
by $C e^{Bs}\exp(-c e^{2s})$ for positive $C,c$ and
finite $B$. The estimate is independent of cancellation
between opposite periods.

Flatten the tensor into the marked first space versus the
transported pairs of the other legs. Dropping its six compact
rows leaves a matrix of rank at most six. Its distance from
the full matrix bounds the seventh singular value by the
same Gaussian scale. Thus any limit of the canonically
normalized transported matrix has rank at most six. A
nonzero determinant at generic finite radius is consistent
with this suppression. The gauge rows, any finite nonzero
limiting coefficient and the exact affine phase in the
winding-dependent tail remain open.
