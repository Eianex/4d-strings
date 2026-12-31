**LA CADENA NO CIERRA EN UN SOLO TEXTO CON LAS FILAS COMO ESTÁN ESCRITAS, Y LA FRASE (L) SOLA NO LA CIERRA.** Falla una junta en el paso 1: contamos cuerdas, que son círculos, y la prueba usa la superficie en una recta infinita. *Cierra, a mano, con cinco añadidos: dos frases nuevas, (L) y (M); dos filas que dicen más, la 7 y la 13; y una condición, (E), solo para quitar el 8.*

- **Eslabón de la ley:** los tres pasos, 26 → 10 → 4, en una sola prueba. **Decisión en 4D que cambia:** qué texto se da a leer a otro modelo, y qué le falta a la lista.
- **Impuesto:** las 12 condiciones, los hechos F1 a F4 *y los cinco añadidos*.
- **Deducido:** sitio 24 o sitio 12 en cada lado; 26 y 10 como topes; y D = 4 con quarks como los nuestros, *si además vale (E)*.
- **Seguir o cerrar:** el texto se cierra. Sigue abierto pasar del círculo a la recta: lo lleva otra rama (core-line).

> **Qué ha leído Astra, que es otro modelo.** Las secciones 0 a 4 de la versión 47eb633e, de una vez. *Sin repetir programas ni abrir todas las referencias.* En sus palabras: «favorable a varias juntas, no a "con (L) sola ya cierra"», y «no registrar esto como certificación de toda la ley». **Esta versión recoge sus correcciones y no la ha releído.**

> **Nota del 31 de diciembre de 2026, integración 99.** Registrado como R15960 a R15968, todos heurísticos (a mano). **Frases superadas:** (L) y (M) se cambian por una sola, (S′), con pesos separados y uniones que no borran nada (R16122, R16085); (E) sale, a cambio de (A0) y de leer la fila 13 antes de que la débil se rompa (R16071); el lema 9 ya no hace falta (R16144). **Y 4.3, punto 3, dice de más:** que el campo B sea uno y que sienta al gluón *no está probado* (Astra, leyendo `core-final` @ d4d6117f). Hoy es «4 u 8».

# core-proof: la ley 26 → 10 → 4 en una sola prueba

## Una página para el propietario

**Paso 1. Cada lado de la cuerda tiene sitio 24 o sitio 12.** Una cuerda muy corta, el gravitón, se une en un punto a una pesada. La relatividad fija cómo la empuja. De ahí salen dos cuentas:

> sitio = 24 × coste
> 2 × coste + giro propio + fase = 2   *(la fase acaba siendo cero)*

La gravedad gira 2, y cada lado pone 1. Solo quedan dos casos: coste 1 y sitio 24, o coste 1/2 y sitio 12.

**Paso 2. Los topes.** Una dirección ocupa 1 en el lado de 24: caben 24, y 24 + 2 = **26**. Un quark gira 1/2 y pide un lado de 12. Allí cada dirección ocupa 1 + 1/2 = 3/2: caben 12 ÷ 3/2 = 8, y 8 + 2 = **10**.

**Paso 3. Nuestros quarks.** La débil siente a un quark que gira de cierta manera, y a ningún antiquark que gire igual. En 2, 6, 10 y en las impares, ese antiquark existe siempre: fuera. En 8, el color pide sitio 4 y quedan 3; va al otro lado y las cuentas de cargas no cierran: fuera. Queda **4**.

**Lo que falta en la lista.** Escribir todo junto ha enseñado cinco huecos. En la primera versión dije que bastaba una frase. *Era falso, y lo vio Astra.*

1. *La recta.* Una cuerda sin fin, vista de cerca, está sana: probabilidades positivas, un solo estado en calma, y nada más lento ni más rápido que lo demás.
2. *El puente.* Un trozo de cuerda cerrada y un trozo de esa recta cumplen las mismas reglas.
3. *La gravedad tira de algo.* Decíamos que el gravitón existe; hay que decir que actúa.
4. *Las cuentas de cargas* se arreglan con partículas que viajan o con contactos en un punto, nada más.
5. *Solo para quitar el 8:* la masa de la W no arregla esas cuentas. Lo apoya una estimación, no una prueba.

**Lo que no dice.** *Selecciona el 4; no explica por qué el mundo es así.*

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15960 a R15968, propuestas. No reclamo novedad.*

# The proof

## 0. The list

**The strings.** Everything is read at lowest order, except row 13.

| Row | Statement |
|---|---|
| 1 | closed strings |
| 2 | *the first term of the series in the strength, with the interior still, approximates our world up to the string energy, also inside*; collisions at that order have only poles; at each generic complex pole the residue factorises into vertices between physical particles, each covariant under complex Spin in standard bases. Nothing is assumed at q = 0 |
| 3 *(extrapolated)* | flat space, the same everywhere, one time, at least one space direction; no walls |
| 4 | coordinates X times a remainder foreign to X, also after the discards: ∂X, ∂̄X are single-valued around every string, and discards commute with every oscillator. The remainder, its own calm state included, has finitely many states below each energy. If there are several calm states, we look at the world of our quark |
| 5 | positive norms, also inside and in discarded vibrations |
| 6 *(extrapolated)* | antiparticles |
| 7 | the graviton is a state of that string, ***and it pulls: its coupling is not zero*** |
| 8 | gluons, W and quarks are states of that string |
| 9 *(extrapolated)* | collisions are relativistic, at any mass and any D |
| 11 | local surface, no scale of its own, length = p⁺. Energy, turn along the string and stretch are sums of local densities; one speed for all vibrations; transverse rotations are a symmetry |
| 12 | three strings join at one point: a fixed local operator, no mark, also when one string has small p⁺ ≠ 0 |
| 13 | in the first one-loop effect that tells the hands apart, collisions of massless forces also obey 5, 6, 9, ***and are local: apart from cuts, they have only poles that factorise on massless particles, and contacts*** |

(There is no row 10: it is Lemma 5.) **The facts.** **F1**: quarks turn ±1/2 in each plane. **F2**: at high speed there are turns with which the weak force feels some quark; with those it feels no antiquark flying and turning the same way, nor anything else with colour. This is read on what is massless before weak breaking. **F3**: colour SU(3), weak SU(2); all coloured matter except gluons has its own mass, with colour unbroken. **F4**: quarks and W weigh, but far less than the string, whose weak force is not much weaker than ours.

**Added to the rows.** In rows 7 and 13, the words in bold italics. And three sentences:

> **(L), the line.** *Spread over an infinite line, the remainder keeps positive norms. It has one calm state |0⟩, unchanged by translations and stretch, and its local fields acting on |0⟩ generate its whole space. Fields at |σ − σ′| > |t − t′| commute. Its energy is never below its turn along the string: H ≥ |P|. Energy and turn have local densities h, g of weight 2, with ∂ₜh + ∂_σ j = 0, j a local field, and ∂ₜg + ∂_σ h = 0.* (The last equation, "the flux of turn is the energy density", is "no scale of its own".)
>
> **(M), the bridge.** *On any interval, the remainder of a closed string has the same algebra of local fields as the line. And for the fields of the joining expansion, up to each weight: a field of weights (h, b), acting on the calm state of the circle, gives a state of those weights, and only the zero field gives zero.* This is said before the discards, and the calm state counts even if it is in no physical string. In every sector the fields act by the same local commutators.
>
> **(E), only for D = 8.** *The sum of charges of 4.2 is not paid by scalars that the W absorbs.*

## 1. Notation

- d = D − 2 transverse directions i, j. The left side is unbarred, the right side barred. [αⁱₘ, αʲ₋ₘ] = m δⁱʲ. p_⊥ is the zero mode.
- On one side: Lₙ = total generators (X and remainder); c = total **content**; a = **cost**. A physical string has L₀ − a = L̄₀ − ā = M²/4 (α′ = 1) at p_⊥ = 0.
- S = own turn in plane 12, a weight-1 current of level k: [Sₘ, S₋ₘ] = m k. U = neutral current of level κ.
- Long string: p⁺ = 1. Graviton: momentum q, q⁺ = ε, q⁻ = q_⊥ = 0, polarisation e with e² = e·q = 0; z = e·p. In this kinematics p·q = 0 needs p_⊥² + M² = 0: p is complex. Coefficients of local operators do not depend on p, so the result is then used at p_⊥ = 0.
- "Weight" = eigenvalue under Lₙ; (h, b) = left and right weights.

## 2. Theorem 1

**Theorem 1.** *With D ≥ 4, rows 1–5, 7, 9, 11, 12, (L) and (M), each side has (a, c) = (1, 24) with k = 0, or (1/2, 12) with k = 1.*

**Lemma 1 (full towers) [4, 5].** *The space is (all X oscillators) ⊗ 𝓗, sector by sector. A pair of remainder states appears in some string iff its mismatch is an integer; then it appears with any oscillators, up to level matching.*
Proof. By row 4 αₙ, ᾱₙ act in each sector with integer n and respect the discards. Energies are bounded below, so lowering ends in a state killed by all n > 0; its tower is complete. T_rem = T − T_X commutes with α and acts on 𝓗. To match levels, add one heavy quantum N on the left and N + m on the right, for any large N. ∎

**Lemma 2 (each side has its Lₙ) [4, 5, 11, (L), (M)].** *The remainder has commuting T(σ − t), T̄(σ + t), each closing a Virasoro algebra with one number c ≥ 0; weights are ≥ 0.*
Proof. *On the line.*
1. Put r = K/ω, and let ρ_h, ρ_g, ρ_j be the spectral measures of the connected vacuum functions, for ω > 0. The two conservation laws give ρ_h = r²ρ_j and ρ_g = r²ρ_h. Weight 2 is known for h and g only: ρ_h = ω²f(r) dω dK, ρ_g = ω²r²f(r) dω dK.
2. The commutator of h with itself is ∝ f‴(t/σ)/(σ³|σ|), and the same for g with r²f. Both vanish for |σ| > |t|, so on (−1, 1) f and r²f are polynomials of degree ≤ 2. Hence f = A, a constant.
3. In the window 1 < ω < 2, the measure ρ_j contains A/r² near r = 0, and it must be locally finite. So A = 0. By H ≥ |P| nothing lies at |r| > 1. *So h and g live at r = ±1 only.*
4. There g = rh on |0⟩, so (∂ₜh + ∂_σ g)|0⟩ = 0, since ω − rK = ω(1 − r²) = 0. *A local field O with O|0⟩ = 0 is zero:* the calm state is cyclic and H ≥ |P|, so the fields A′ of a far interval already generate the space from |0⟩ (Reeh–Schlieder), and OA′|0⟩ = A′O|0⟩ = 0. So ∂ₜh + ∂_σ g = 0 and ∂ₜg + ∂_σ h = 0: **T, T̄ = (h ± g)/2 each run one way.** *(Steps 1 to 4: argument by Astra.)*
5. [T(σ), T̄(σ′)] is supported at σ = σ′; moving both in time shifts the support to σ − σ′ = 2t. So it is zero.
6. [T(x), T(y)] = Σ_l δ⁽ˡ⁾(x − y) O_l(y), a finite sum, with derivatives with respect to x. T scales with weight 2, so O_l is a chiral local field of definite weight w = 3 − l. Its spectral measure is ∝ ω^(2w−1) dω. For w < 0 that is not integrable at 0, so O_l = 0. For w = 0 only ω = 0 is left, so O₃|0⟩ ∝ |0⟩, and O₃ is a number.
7. Smear with u(x)v(y): the commutator is ∫v(−u′O₁ + u″O₂ + uO₀ − u‴O₃), and it must change sign under u ↔ v. This gives O₂ = 0 and **O₀ = −½O₁′**. Since ∫T dx moves T, O₀ ∝ T′; so O₁ ∝ T, with no number because it has weight 2. This is the local form of Virasoro.

*On the circle, by (M).* The local commutators are the same; their Fourier modes are Lₙ with central term (c/12)n³ + (a term in n), which is absorbed in the origin of L₀, that is, in a. Norms of L₋₁ and L₋ₙ states give weights ≥ 0 and c ≥ 0. ∎
*Three consequences of (M).* There are finitely many joining fields up to each weight (row 4). A field of weights (0, 0) gives the calm state, so it is a number in our world. For weights (h, 0) the state killed is L̄₋₁W, of norm 2b = 0: such a field lives on one side.
*Without (L) and (M) this does not close.* Rows 4 and 5 speak of states on the circle, and stretch does not act there.

**Lemma 3 (what a soft particle can read) [2, D ≥ 4].** *Let a massless particle join two strings of equal mass M ≠ 0. Along q → tq, in boosted bases, the vertex is a polynomial in t (in √t for fermions). Its constant term is (e·p)ʲ G, G blind to spin, and exists only for symmetric tensors with j indices, one G per helicity in D = 4. For j = 2 the next terms are (e·p)(q·W), a change of basis, and (e·p) q∧e·Σ, with Σ an antisymmetric matrix.*
Proof. In p^⊥ (complex, dimension D − 1 ≥ 3) take null q, n with q·n = 1, and unit u perpendicular to both. Let H = q∧n, E = q∧u, F = n∧u: [H, E] = E, [H, F] = −F, [E, F] = −H. So (2H, E, −2F) is an sl₂, and the boost q → tq is t^H. E shifts e by a multiple of q, which a physical state does not feel: E V = 0. So each piece of V with H = m is a highest weight: 2m is an integer ≥ 0. If m = 0, F V = 0 too; all E, F generate so(D − 1), so that piece is a singlet. If the transverse part of the soft particle has first row a₁ under SO(D − 3), use u₁ + iu₂: the same argument on H ± J gives m ≥ a₁. Two rows force a₁ ≥ 1, so there is no constant term; one row leaves (e·p)ʲ. Fermions have m ≥ 1/2. ∎

**Lemma 4 (gravity pulls every string of our world equally) [2, 7, 9, 11, 12; L1–3].** *Below order ε⁰ the joining has no fields at all, not even unseen ones. At order ε⁰ its operator is N ∂X·e ∂̄X·e plus fields with no matrix elements; N is one number, not zero.*
Proof. By row 12 the short string enters as Σ ε^(w−2) W(point), with W local of total weight w. The change of coordinates to a common strip, ρ = ln x + ε ln(x − 1) and ln(1 − x) = −Σxⁿ/n, adds to each W, one order higher, **𝒢(W) = Σₙ﹥₀ (1/n)(W₋ₙLₙ − L₋ₙWₙ)** and its mirror.

*Tools.* They act on fields between complete towers (Lemma 1), all in one fixed basis of heavy states.
- **(E1)** Take states that differ by one quantum r on the left and s on the right, with the same heavy spectators. From ∂X^a∂̄X^bK only K₋ᵣ,₋ₛ enters: if there is no z, K₋ᵣ,₋ₛ = 0 for r, s ≠ 0.
- **(E2)** *First separate descendants* (a derivative gives a factor n). For K **quasiprimary**, [L₋₁, [L̄₋₁, K₁₁]] = hb K₀₀, and [L₁, K₋₁,₀] = hK₀₀: the zero mode follows if the weights are not 0.
- **(E3)** Fields of different weight are separated with L₁ and L₋₁, *inside the modules that heavy strings reach*. Dependence on M² is separated by raising N on both sides.

*Order below ε⁰, first.* By Lemma 3 every matrix element is zero. Non-integer powers of ε do not mix, and E1, E2 give zero field by field. In weight 1: ∂X^a has zero mode p^a, so its coefficient is zero. A mixed K has [Lₙ, K₀₀] = (h − 1)nKₙ₀, and its mirror, so K = 0. *A one-sided C with C₀ = 0 is unseen here.* At order ε⁰ it gives, by 𝒢, p^ē α^eₙC₋ₙ/n, with p^ē ∝ 1/z. Local fields of weight 2 have no such 1/n and no such p^ē, and Lemma 3 allows only z². So Cₙ = 0 and C = 0.

*Order ε⁰.* Now only fields of weight 2 are left, and every element must be z² times a spin-blind matrix. E1–E3 leave ∂X^e∂̄X^e times a field of weights (0, 0), a number N, and fields unseen at this order. N = 0 would mean that gravity pulls nothing, against 7. ∎

**Lemma 5 (gravity reads no second spin) [2, 3, 4, 5, 7, 9].** *Σ = J, the total spin.*
Proof. Write Σ = J + T′.
1. *T′ is conserved.* In a collision with one extra soft graviton the part without poles, N^{μν}, is symmetric in (μ, ν). Changing e by q must not show; the antisymmetric part of that condition, minus the one of J (row 9), is Σ T′𝒜 = 0.
2. *Leading forward collision.* For fixed s and momentum transfer q → 0, let R = lim q²𝒜. By Lemma 3 fermions and mixed symmetry drop out, and R is a polynomial in x = p₁·p₂ with first term xᴶ Q, Q = Σ_a G_a ⊗ G_a. In D = 4 the two helicities give Σ(G₊⊗G₋ e^{Jη} + G₋⊗G₊ e^{−Jη}), cosh η ∝ x. A term in √(cosh²η − 1) is not a pole, so ΣG₊⊗G₋ is symmetric. Since G₋ = G₊†, it is also hermitian, hence real; a unitary change of the massless states then makes G₊ = G₋ = G_a.
3. *J = 2.* Soft emission (row 9) requires Σ G p^{J−1} to be conserved. If J ≥ 3 the tensors are independent and G = 0. For J = 2, (G_b⊗1 − 1⊗G_b)Q = 0.
4. *The G_a commute.* Normalise tr G_aG_c = d_aδ_ac. Step 3 gives G_bG_a = Σ C_ca G_c, C symmetric; traces and their conjugates give d_cC_ca = d_aC*_ca, so C is real and G_bG_a is hermitian. Each string has a vector g_i, and step 3 says g_i = g_j or g_i·g_j = 0. By Lemma 4 none is zero. In each world Q = |g|²·1, so **R is invertible except at finitely many s** (finitely many strings of each mass: row 4). T′ does not connect two worlds: P and the momentum transfer are independent, so conservation of Σ g p kills each such amplitude, and T′_ji 𝒜_ii = 0 gives T′_ji = 0.
5. *T′ = 0.* Let B = T′¹². 𝒜 invertible makes B(p₁) + B(p₂) and B(p₁′) + B(p₂′) isospectral. tr B(p) = 0, because one vector makes no antisymmetric tensor. So tr B(p)² = α + βp²₁₂ is conserved, with p₁₂ the part of p in the plane. Rotating the outgoing direction gives β = 0. Then tr(T′^{μν})² = α η^{μμ}η^{νν}, which is +α for 12 and −α for 01. Both are ≥ 0, so α = 0. ∎

**Lemma 6 (the push, side by side) [11, 12; L1–5].** *At p_⊥ = 0 the spin generator of a heavy string is Qⁱ + Q̄ⁱ, with on the left*

> Qⁱ = Σₙ﹥₀ (1/n)(αⁱ₋ₙLₙ − L₋ₙαⁱₙ) + i Σₙ﹥₀ (αʲ₋ₙSⁱʲₙ + Sⁱʲ₋ₙαʲₙ) + i Σₙ﹥₀ (αⁱ₋ₙUₙ + U₋ₙαⁱₙ) + Rⁱ₀,

*where Rⁱ is local, of weight 2, and contains no α.*
Proof. By Lemmas 3 and 5, order ε is z(q∧e·J), up to a change of basis: every element carries one z, and it acts as Jⁱ⁻.
1. *Geometry.* By Lemma 4 only fields of weight 2 enter 𝒢 at this order. 𝒢(∂X^e∂̄X^e) is the first term of Q.
2. *New local fields of weight ≤ 3.* E1–E3 remove ∂X∂̄XK and ∂X∂XA. In ∂X^a∂̄X^eK with b = 0, E2 cannot act (there is no right mode), and it stays: its antisymmetric part is a turn, its trace a phase U. ∂̄X^eR and its mirror stay too, without α.
3. *A charged leftover ∂X^ē∂̄X^eC, C with turn +2.* Terms in M² give C₀ = −C̄₀, so C₀ commutes with everything on the left. Reading both graviton hands *in one common basis of heavy states, along the same path p → p + q*, and dividing by the leading factor, the phase cancels in the difference and S₀ + S̄₀ is a pure turn. Then [S₀, Cₙ] = 2Cₙ = [Sₙ, C₀] = 0. In D > 4 rotations do the same.
4. *Fields of weight 2 unseen at order ε⁰ do not return.* The one-sided case (2, 0): [Lₘ, W₀] = mWₘ, so W = 0. ∂C: **𝒢(∂C) = (:TC:)₀ − C₀L₀ − C₀**; on a string L₀ = a, so this is a local field of weight 3 and −(a + 1) times C₀, both already in the list of step 2 (for ∂K of weight h the last term is hK₀₀). Φ of weights (1, 1) with Φ₀₀ = 0 gives p^ē α^eₙΦ₋ₙ,₀/n; only Φₙ₀ = nKₙ₀, K of weight h, could compensate it, and Lₘ gives hmnKₙ₊ₘ = 0. So h = 0; *such a K has no left modes with n ≠ 0*, so Φₙ₀ = 0, and in the same way Φ₀ₙ = 0. The other modes of Φ do not enter 𝒢. ∂̄X·S′ + ∂X·S̄′ with S′₀ = −S̄′₀ carries M², so S′ = 0. A current N′ with N′₀ = 0 may be added to S; k then means the level of the sum. ∎

**Lemma 7 (two equations) [9; L6].** *c = 24a and 2a + k + κ = 2.*
Proof. The generators of a heavy string at rest close so(D − 1): [Q¹, Q²] summed over sides = −(M²/2)·(turn). With L₀ − a = L̄₀ − ā = M²/4, comparing states that differ only on the left gives −2(L₀ − a)·(left turn). Take φ lowest of its side, of weight h, and evaluate between α¹₋ₙφ and α²₋ₙφ, with n large and the right side raised to match:

| Piece | Value |
|---|---|
| ⟨Q¹Q²⟩, first term of Q | −2nh − (c/12)(n³ − n) + n²(n − 1) |
| −⟨Q²Q¹⟩ | + n²(n − 1) |
| S and U | −k n³ − κ n³ |
| required | −2n(h + n − a) |

The R pieces have no α and drop out; so do S₀, U₀. The h terms agree, which fixes the factor 2. What remains is **(c/12 + k + κ − 2) n³ = (c/12 − 2a) n** for all large n. ∎

**Lemma 8 (the graviton) [5, 7].** Let one half of the graviton turn x by X oscillators and s by S. Its weight is a, and a ≥ |x| + s²/2k (if k = 0, S = 0). If |x| ≥ 1, then a ≥ 1, and Lemma 7 gives a = 1, k = κ = 0, turn 1. If x = 0, s² ≤ 2ka = k(2 − k − κ) ≤ 1, with equality only at k = 1, κ = 0, a = 1/2. So each half turns at most 1. The graviton turns 2: both turn exactly 1, and (a, c) = (1, 24) or (1/2, 12). ∎ *This proves Theorem 1. Lemma 7 alone would allow twelve coordinates with a = 1/2, κ = 1; the graviton excludes them.*

## 3. Theorem 2

**Theorem 2.** *D ≤ 26. If there is a quark (F1, 8), D ≤ 10.*
Proof. Contents are ≥ 0. Each side holds d coordinates. If some side has c = 24 and k = 0, d ≤ 24; a side of 12 gives less. On a side of 24 turns are integers. A quark turns 1/2 in a plane, so some side is of 12, with k = 1. By transverse rotations its S closes so(d) at level 1, of content d/2 (Sugawara; 1 for d = 2). Then d + d/2 ≤ 12, d ≤ 8. ∎

**Lemma 9 ({G, G} = 2T) [L6–8]. *Marked: one second reader, same line; not used for 26 or 10, only for D = 8.*** *On a side of 12, so(d)₁ is d free fermions ψⁱ, and Rⁱ = ψⁱG, with one real G of weight 3/2 in the rest (content c′ = 12 − 3d/2) and {G, G} = 2T′.*
Proof. Terms with one R in [Q¹, Q²] force Rⁱ to be a primary vector of weight 2; the only vector of so(d)₁ has weight 1/2, so Rⁱ = ψⁱGⁱ. For d ≥ 3 the vector is irreducible and real, so G is one and real. The α-free part of the closure is [Rⁱ₀, Rʲ₀] plus terms that see only S, T′ and c′. Those terms are the same as for 8 coordinates with 8 fermions, with 8 − d pairs counted as interior; that case closes with {G, G} = 2T′. So the simple pole of RⁱRʲ is that one up to a derivative. With GG ~ A/x³ + B/x² + C/x it reads ½A ∂²ψⁱψʲ + B ∂ψⁱψʲ + Cψⁱψʲ, all independent: A = 2c′/3, B = 0, C = 2T′. For d = 2 the same gives G⁺G⁻ with a regular term ∂Φ; L₁ forces Φ = T′, and then the norm of G⁺₋₃⸝₂G⁻₋₃⸝₂|0⟩ − L₋₃|0⟩ = 0 needs G⁻ = phase × G⁺. ∎

## 4. Theorem 3

**Theorem 3.** *With F1–F4 and (E), D = 4. Without (E), D = 4 or 8.* By Theorem 2, D ≤ 10.

**4.1 The hand: not 2, 3, 5, 6, 7, 9, 10 [3, 6, 9, F2].** A massless particle carries a representation ρ of SO(D − 2); its antiparticle, flying the same way, carries ρ̄ and the conjugate charges. For D odd there is one spinor, ρ̄ = ρ. For D = 2, 6, 10 each half-spinor is self-conjugate (for D = 2, 3 the group is trivial). So wherever the weak force feels a quark, it feels an antiquark with the same turns, against F2. Only D = 4 and D = 8 are left. *No string is used here.*

**4.2 Where colour lives in D = 8.** On a side of 12, coordinates and partners take 9, and 3 is left, with its G (Lemma 9).
1. *The charge.* Take a gluon as the short string. By Lemma 3 it reads (e·p)Q^a, and the tools of Lemma 4 leave only ∂̄X·e J and ∂X·e J̄: **Q^a = J₀^a + J̄₀^a**, with J^a and J̄^a currents of weight 1, one per side. This holds for *every* kind of gluon.
2. *All or nothing.* The two sides commute, so each of them carries the algebra of colour by itself. SU(3) is simple: on each side the J^a are all zero, or eight independent currents.
3. *Not on a side of 12.* J₀ commutes with transverse spin, so with (ψⁱG)₀, so with G. Then G₋₁⸝₂J = L₋₁χ, with χ = G₁⸝₂J. From |G₁⸝₂J|² + |G₋₁⸝₂J|² = 2|J|², χ = 0 would give J = 0. So each J^a has its own χ^a of weight 1/2, with G₋₁⸝₂χ^a = J^a. Eight free fermions take 8 × 1/2 = 4 > 3. So J^a = 0 there.
4. **Sides 12 + 12:** colour is zero on both sides, and no gluon would feel another. **Out.** *No sign of ψ is used, and it does not matter how the turn of the gluons is shared.*
5. **Sides 24 + 12:** colour is on the side of 24 only, with level k₃ > 0. This case goes on.

**4.3 D = 8, sides 24 + 12: the sums.**
1. *b = 0.* Let N be the number of quark doublets of one hand minus its mirror, b the same for triplets. A massive coloured particle, seen fast, gives a representation with one hand and the same with the other; the latter's antiparticle is the conjugate with the first hand. So the net content is self-conjugate under unbroken colour (F3), and stays so before weak breaking: b = 0. By F2 only quarks carry both forces with that hand: N > 0.
2. *The sum.* The handed one-loop collision of five forces fails under e → e + ck by five numbers whose sum is the coefficient of
 tr C³ [ b (tr C² − p₁)/144 + N tr W²/12 ], with 1/12 = 1/(3! 2!).
 Local terms move +2 per leg of a trio and −3 per leg of a pair: total zero. By row 13 what is left must come from a pole of a massless boson between two and three forces.
3. *Who can pay.* The handed symbol needs 8 vectors. The side with two forces has at most 4 + 3; the side with three has 3 + 3, so the boson must give two antisymmetric indices or more. Massless states on the side of 24 (weight 1, no own turn) are a scalar or the vector 6. On the side of 12 (weight ≤ 1/2) so(6)₁ has only 1, 6, 4, 4̄; its adjoint costs 1. 4 and 4̄ give fermions. So two indices come only from **6 × 6**. Both vectors spend the whole cost, so the interior is the calm state on both sides: one neutral field B. *(Argument by Astra.)*
4. *How much it pays.* Normalise each force by its charge, Q = J₀. Then its state has norm ⟨J^aJ^b⟩ = k δ^ab, and B joins two equal forces with that norm times a factor of X and ψ, the same for all forces: k₃ tr C² + k₂ tr W² (levels on the side of 24, minus those on the side of 12). The other end of the pole is one amplitude, B with three gluons, α tr C³, *the same whatever the pair is* (factorisation, row 13). Total: (k₃ tr C² + k₂ tr W²) · α tr C³.
5. *It cannot.* b = 0 gives k₃α = 0, so α = 0, and N/12 stays unpaid. A massless scalar that shifts is the other payer. For a single-charge force it does not enter this sum; for colour it gives the gluon a mass (F3). For the weak force it is what (E) excludes. **With (E), D = 8 falls. ∎**

*Why (E) is not proved.* By dimensions, paying with the scalars of the W stops being weak below the string energy if m_W < about 3 · 10⁻⁵ string masses, against row 2; ours is some 16 powers of ten below. *That is an estimate with chosen couplings, uncertain by a factor ten. It does not follow from the words "far less" in F4.*

**What is left is D = 4.** The list is not empty there at lowest order in what has been checked (example M50-26, not a candidate).

# After the proof

## 5. How each step is known

| Step | By hand | Program | Literature |
|---|---|---|---|
| L1 | yes | 252 cases of E1 | – |
| **L2** | **yes, with (L) and (M).** Steps 1–4 by Astra, rederived; 5–7 no reader in this form | – | f‴ and the shape of step 6 follow [1403.4742](https://arxiv.org/abs/1403.4742), opened. *Textbook, from memory:* Reeh–Schlieder |
| L3 | yes (short proof by Astra) | small weights | D = 4 agrees with [1709.04891](https://arxiv.org/abs/1709.04891), eq. 4.12 *(opened by the line, not today)* |
| L4 | yes; the order (unseen weight 1 first) asked by Astra; this wording has no reader | – | – |
| L5 | yes; steps 2–4 partly by Astra | – | soft theorem: Weinberg 1964, only the abstract opened by the line |
| L6 | yes | geometry and ∂C on 575 strings | – |
| L7 | yes, twice | 24; 8 + 8; and 11 + current close; five controls fail | – |
| L8, Theorem 2 | yes | – | Sugawara content: textbook |
| L9 | yes, two hands of the same line | 8 + 8 closes on 50 states | full closure of 8 + 8 in D = 10: textbook, from memory |
| 4.1 | yes | – | antiparticles, same or opposite hand by D: Bilal, [0802.0634](https://arxiv.org/abs/0802.0634), sections 7 and 11, opened today |
| 4.2 | yes, **new form, no reader**; it needs L9 | – | agrees with Dixon, Kaplunovsky, Vafa, SLAC-PUB-4282, eqs. 2.10 and 2.12 (opened): SU(3) with partners needs content ≥ 4 |
| 4.3, 1–4 | yes; step 3 by Astra | five numbers, contacts, three-point forms | contacts: [1402.7062](https://arxiv.org/abs/1402.7062), opened |
| **(E)** | – | – | **not proved**: a dimensional estimate |

**Matching 1403.4742.** The theorem assumes, on an infinite line: conserved local energy, turn and stretch; positive norms; H = 0 only for the calm state; local fields of discrete weight ≥ 0, *finitely many of weight 2*; finite speed. Rows 5 and 11 give the currents. Nothing in the list gives the finite number *on the line*: row 4 counts on the circle, and the usual bridge between them is what the theorem is meant to prove. **(L) replaces that finite number by H ≥ |P|; (M) is the bridge.**

## 6. What the text needs beyond the rows

| Added | Kind | Where it works | Can it be deduced? |
|---|---|---|---|
| **(L)** the line | new sentence | Lemma 2 | open. "One speed" suggests H ≥ \|P\|, and "no scale" the flux of turn; no row gives the line, its calm state, or that its fields generate everything |
| **(M)** the bridge | new sentence | Lemma 2, and the lists of fields in 4, 6 and 4.2 | open. *Same algebra on intervals, and fields ↔ states only up to bounded weight* |
| "and it pulls" | row 7 says more | Lemma 4, N ≠ 0 | it is what we call gravity; it costs little |
| local, with factorised poles | row 13 says more | 4.3, steps 2 and 4 | it is the usual reading at one loop; 5, 6 and 9 do not say it |
| **(E)** the W does not pay | condition | only D = 8 with sides 24 + 12 | an estimate supports it |

**Count: 12 rows, two of them longer, and three added sentences.** Without (E) the text still gives 26, 10, and "4 or 8". *I know no string that fails (L) or (M);* that is not a proof. The bridge is being worked on in another branch (core-line); I do not try it here.

**Corrected after Astra's reading of 47eb633e.** (1) "(L) alone closes it" was false: (M) was used in silence. (2) (L) gave weight 2 to the flux j; it is not needed. (3) Lemma 4 used that unseen fields of weight 1 vanish, and the proof came later, in Lemma 6. (4) Rows 7 and 13 said less than what was used. (5) "Turn ≤ 1 per plane" did not exclude forms with several rows. (6) The bound on m_W was written as if it decided. (7) A definite sign of ψ was used and is in no row; *4.2 no longer needs it, nor does it need carriers sorted by turn.*

*One sign, checked again.* O₀ = −½O₁′ in Lemma 2, step 7, stands; Astra confirms it. Known case: (T(x) + T(y))δ′(x − y) = 2T(y)δ′ − T′(y)δ.

## 7. The three steps I would attack first

1. **(L) and (M).** Is H ≥ |P| a fair reading of "one speed"? Does (M) hold in turned sectors and for discarded states?
2. **Lemmas 4 and 6.** Is the list of local fields complete, and does nothing unseen return? 24 and 12 rest on it. Then Lemma 5, step 2 (G₊ = G₋ in D = 4).
3. **4.2, steps 1 to 3, new and unread**, with Lemma 9 under it; and (E).

## 8. Where each piece comes from

| Piece | Registry |
|---|---|
| L1 | R15500 |
| L2 | R15840, R15882, R15961, R15964 (Astra) |
| L3 | R15861 |
| L4 | R15501 to R15503, R15881, R15962, R15966; older argument R15421 |
| L5 | R15240, R15241, R15505 to R15510, R15865 |
| L6 | R15080, R15081, R15501 to R15504, R15881 |
| L7, L8 | R14460, R15183, R15184, R15883, R15884 |
| Theorem 2 | R14462, R14463, R15940 |
| L9 | R15322, R15941 |
| 4.1 | R14960, R14963, R15680 |
| 4.2 | R15967; older roads R15121, R15260, R15323, R15944 |
| 4.3 | R15126, R15203, R15405, R15580 to R15584, R15968 (Astra) |
| Row 2, first sentence | core-review28 @ 8d437ddf |

## 9. Límites

1. Un autor, a mano. **Astra leyó las secciones 0 a 4 de 47eb633e, sin programas ni todas las referencias; no es una certificación de la ley.** *Esta versión no la ha leído nadie:* cambian los lemas 2, 4 y 6, y las secciones 4.2 y 4.3.
2. Los programas de la tabla son de informes anteriores; no los he repetido. Al corregir no he usado ninguno. Ni pytest ni Lean.
3. *Impuesto y sin medir donde se usa:* las 12 filas, (L) y (M). (E) es una condición con una estimación detrás.
4. No he comprobado que la lista esté sin repetir: puede sobrar algún trozo.
5. No explica el 4 ni usa el 1/6.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15960 | The law 26 → 10 → 4 written in one notation does not close with the rows as worded: rows 4 and 5 count states on the circle, while the Virasoro algebra of the remainder uses the surface on an infinite line; an added sentence on the line (L) and a bridge between line and circle (M) are needed | symbolic, by hand; a finding on the wording |
| R15961 | On the line, (L) implies two commuting chiral currents and two Virasoro algebras, without assuming finitely many fields of weight 2 | symbolic, by hand; uses Reeh–Schlieder; first proof replaced by R15964 |
| R15962 | Inside one world the leading pull of gravity on every string is one number, because the leading joining operator is ∂X·e ∂̄X·e times a field of weight zero; no collision argument is needed | symbolic, by hand; conditional on R15501, R15502, R15861 and R15961 |
| R15963 | VERDICT: with the 12 rows (7 and 13 extended), (L), (M) and F1 to F4, one text gives (1, 24) or (1/2, 12) per side, the ceilings 26 and 10, and D = 4 or 8; with (E), D = 4 | heuristic as a whole; one author; a previous version read by Astra in sections 0 to 4, not a certification |
| R15964 | If h and g have weight 2, ∂ₜh = −∂j, ∂ₜg = −∂h, commutators vanish outside the cone and H ≥ \|P\|, then the spectral measures of h and g live on r = ±1: f and r²f are both quadratic inside, so f is constant, and local finiteness of the measure of j makes it zero | symbolic, by hand; argument by Astra, rederived |
| R15965 | The joint between closed strings and Virasoro needs two things: the line (L) and the bridge (M), same local algebra on intervals and injectivity on the calm state for joining fields of bounded weight; (L) alone is not enough | symbolic, by reading; Astra |
| R15966 | One-sided fields of weight 1 with no zero mode are excluded at order ε⁰, before the leading pull is fixed, so the leading and first orders of the joining do not lean on each other | symbolic, by hand; order asked by Astra |
| R15967 | In D = 8 a colour charge is J₀ + J̄₀, SU(3) is whole or absent on each side, and on a side of 12 each current has its own free fermion, 4 > 3; so sides 12 + 12 fall without any sign of ψ and without sorting gluons by turn, and in 24 + 12 colour is on the side of 24 only | symbolic, by hand; no reader; conditional on R15941 |
| R15968 | In D = 8 with sides 24 + 12 the only massless boson with two antisymmetric indices is 6 × 6, neutral and unique; its payment is the level times one common α, by the norm of the currents and factorisation; the exclusion of D = 8 is conditional on (E) | symbolic, by hand, representation argument by Astra; (E) heuristic |

**Dependencias:** R15960 de R15840 y R15882; R15961 de ninguna; R15962 de R15501, R15502, R15861, R15961; R15963 de R15960 a R15968 y de la tabla de la sección 8; R15964 de ninguna; R15965 de R15961; R15966 de R15501 y R15503; R15967 de R15941 y R15502; R15968 de R15580 a R15584 y R15967. **Enmienda:** R15962 depende también de R15966. Libres: R15969 a R15979.

**Mapa:** ninguna cuerda cambia de estado.

## 11. Siguiente paso

Que otro modelo lea lo que ha cambiado: los lemas 2, 4 y 6, y 4.2. Quien coordine decide si (L) y (M) van en la fila 11, y pone las palabras nuevas en la 7 y la 13. *El paso del círculo a la recta lo lleva core-line.*
