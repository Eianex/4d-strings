# Five expanding radii and both chiral colour factors

**Status: numerical** for the projected multiplicities at tolerance
$10^{-7}$, **symbolic** for the charges and weight-space calculation,
and **heuristic** for transporting the enhanced-point orbifold vertex
and applying the leading FI and perturbative massless F conditions.
The [five-radius graph](niemeier-a5d4-chiral-radii.md) moves the first two
$A_5$ blocks. Both colour blocks and the $D_4$ slice stay untouched.

## One joint singlet cancels FI

The two earlier choices of VEVs paired all colour weights. At the
enhanced point there is also a $g^2$ singlet with the required charge
in both colour blocks at once. In phase coordinates its projection
onto the two colour blocks is
$$p_{\rm col}=(e_2-e_1)/3\ \oplus\ (e_2-e_1)/3,$$
where $e_i$ denotes the coordinate unit vector and the positions run
from zero to five in each block. Let $q$ denote the charges of
$p_{\rm col}$ on the twelve persistent Cartan generators. The full
restricted trace is $-24q$. A single field of this charge at squared
VEV 24, in trace units, solves the leading abelian D equations.
It is a singlet of each simple gauge factor. The charge screen
finds 72 nonzero charge vectors of zero colour weight in an
eight-dimensional span. This screen can include zero weights of
nontrivial multiplets. The field below is a singlet by its
momenta and root-current action.

## A projected combination remains massless

Take the field with the following phase-frame momenta in the four
$A_5$ blocks, multiplied by three:

| Block | Cartesian momentum times three |
|---|---|
| First | $(-2,-1,0,1,2,0)$ |
| Second | $(-1,0,1,-1,0,1)$ |
| Third | $(0,-1,1,0,0,0)$ |
| Fourth | $(0,-1,1,0,0,0)$ |

The $D_4$ part is zero. Each right momentum fixed by $g^2$ vanishes.
In the first block set $\alpha=e_0-e_3$ and $\beta=e_1-e_4$.
The phase-frame momentum has pairing $-1$ with both roots. Their
commuting zero-mode algebras act as two fundamental doublets.
In fact each root can be added once at the same norm, with a
nonzero root-current OPE coefficient, and any further addition
would raise the weight. The pairings on the remaining pairs of
indices separated by three are zero. The same holds for all
three such pairs of the second block because its momentum repeats.

The $g$ projection keeps the two diagonal weights $|--\rangle$
and $|++\rangle$. Each single root step has relative $g$ phase $-1$,
and taking both steps restores the phase. The Fourier image
of the alternating current in the first six-cycle has equal
coefficients on those two doublets. In a phase convention with
standard real doublet generators it acts by
$$X\otimes 1+1\otimes X,\qquad
X=\begin{pmatrix}0&1\\1&0\end{pmatrix}.$$
The difference $|--\rangle-|++\rangle$ is in the kernel.
The other moving left sign component, in the second block,
annihilates both weights. The right sign momentum is already zero.
This keeps a projected, zero-fixed-momentum vertex massless along
the boost. The phases of the two weights can be chosen by the
commuting current algebras, so the kernel is independent of basis.

## F selection and colour index

The persistent projection of the singlet momentum has squared norm
$4/9$. If a massless field $Y$ could produce a term $Y s^n$,
it would have persistent charge $-nq$. Its left weight is at least
$n^2(4/9)/2$. For $n\geq3$ this exceeds one. For $n=2$ there is
no state of charge $-2q$ anywhere in the enhanced spectrum after
restricting to these Cartans. This suffices at generic finite radius
because a persistent state must be present at the enhanced point.

One FI charge is Higgsed, so every generator in the kernel of the
trace is still available. Its projected index is 64 unpaired
components. Each of the two $SU(3)$ factors sees twelve coloured
components under the full unbroken gauge group. Colour by itself
has equal numbers of triplets and antitriplets. The accompanying
unbroken Abelian charges distinguish them.

The trace, projected weight doublet and FI-restricted index are tested in
`tests/test_niemeier_a5d4.py`.
