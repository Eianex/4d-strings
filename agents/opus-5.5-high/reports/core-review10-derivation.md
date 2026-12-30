# core-review10, step 1: the bound derived from zero (before opening any proof)

Seen before writing: the brief, the PRIORITY.md text down to its twenty-fourth part (which quotes "24 x negative
energy / ways", as a statement). Not opened: R2462, R2463, R11280-90, R14220-25, R11480, R8399, any report.

## Set-up
A left side of 24 transverse bosons: D-2 non-compact ones, 26-D on a lattice (with the right side, an even self-dual
lattice of signature (26-D, r)). g acts with order N ON THE STATES of this bosonic theory (phases of the lift and
shifts included; up to a constant phase), fixes the D-2 space directions and the lowest state.
H1: g turns every compact RIGHT direction. Then the momenta fixed by g are purely left.
f(τ) = left trace of g over the unturned class = (sum over fixed momenta with phases) / (product over oscillators)
     = 1/q + t + ..., holomorphic, not zero, and
weight = (fixed compact left directions)/2 - (D-2 + the same number)/2 = -(D-2)/2. The left turn drops out.

## Covariance
(1,g) -> (g^c, g^d) under a matrix (a b; c d). For c = 0, d = 1 mod N the pair returns. The full bosonic trace is
f(τ) x conj f_R(τ) x (Im τ)^(-(D-2)/2), f_R not 0 by H1; a holomorphic ratio equal to an antiholomorphic one is
constant. So f is a form for Γ1(N) up to constant factors. The valence formula allows constant factors.
With all d prime to N (product of the f of g^d) one gets Γ0(N): index ψ(N) = N x product over primes p|N of (1+1/p).

## Exact formula
At the cusp with denominator c | N one sees the class turned by g^c: width w_c = N/(c gcd(c, N/c)), φ(gcd(c,N/c))
cusps. E_c = lowest LEFT energy there whose g-trace is not zero (mean over the cusps of the same c). Z >= 0 = inner
zeros (fractions at the special points; for d-dependent f, mean over d).
   (D-2) ψ(N)/24 = 1 - sum_{c|N, c<N} φ(gcd(c,N/c)) w_c E_c - Z.
 N=1: (D-2)/24 = 1 - Z.   N=2: 3(D-2)/24 = 1 - 2E1 - Z.   N=3: 4(D-2)/24 = 1 - 3E1 - Z.
 N=6: 12(D-2)/24 = 1 - 6E1 - 3E2 - 2E3 - Z.
Bound. H2: no turned class of g has a left state below 0. Then D-2 <= 24/ψ(N).
Without H2: D-2 <= 24 P/ψ(N), P = 1 + sum of w_c |negative E_c|. H2 speaks of left states BEFORE matching with the
right: absence of tachyons does not imply it. A state below zero whose traces cancel does no harm.

## Equality
All E_c = 0 and Z = 0. Two such f have a ratio with neither zeros nor poles and factors of finite order (lattice
functions): constant. So f, and t, are unique for each N:
 N=1 η(1)^-24, t=24, D=26 | 2: η(1)^8/η(2)^16, t=-8, D=10 | 3: η(1)^3/η(3)^9, t=-3, D=8
 4: η(2)^4/η(4)^8, t=0, D=6 | 5: η(1)/η(5)^5, t=-1, D=6 | 6: η(2)^2 η(3)^3/(η(1) η(6)^6), t=+1, D=4
 7: t=-1/2, impossible (t is a sum of roots of unity) | 8: η(4)^2/η(8)^4, t=0, D=4 | 9: η(3)/η(9)^3, t=0, D=4
 11: t=-1/5, impossible.
So the arithmetic alone leaves 6, 8, 9 at D = 4 with equality: 8 and 9 need another argument.

## Several commuting operations
The formula holds for each g with H1, using only the classes g^c. The smallest bound wins. Pairs that do not
generate a cyclic group are never reached from (1,g): they are not "ways". If no single g satisfies H1 (Z2 x Z2) the
bound says nothing by this route.

## Still right directions
The fixed momenta mix left and right; f is not holomorphic. Not proved.

## Superstring
Right side, 8 bosons and 8 fermions: NS trace, weight -4, for the group of index 3 that keeps one spin structure; pole 2 x (-1/2) = -1,
R class at 0. -4 x 3/12 = -1: equality, D-2 = 24/3. With an inner part: ceiling 10 if R starts at >= 0 (worldsheet
supersymmetry). But for free fields with ANY number n the formula reads n/8 = n/8: 26 and 10 come from fixing the
pole at 1 (massless vector), an input.

## Naive readings that fail
 a. "No tachyon => bound": supersymmetric turn (1,4,-5)/12 in D = 4, ψ(12) = 24, would give 2 <= 1. Its first class
    has left energy -1/2 with the standard embedding: H2 fails, the bound does not.
 b. "Ways = number of pairs, or order of the group".
 c. "Order of the turn": the order on states counts.
