**VEREDICTO. (M), el puente entre círculo y recta: su primera mitad *se deduce* de las filas 9, 11 y 12, y la segunda *no hace falta*. (L), la recta: *casi toda se deduce, pero no entera*. Queda una frase corta, (S): «una cuerda en calma, vista en un trozo, se asienta al alargarla». Es *necesaria* hoy. (S) sustituye a (L) y a (M).** *A mano; un autor; nadie lo ha leído.*

- **Eslabón de la ley:** la junta del paso 1 de la que cuelgan 24, 12, 26 y 10. **Decisión en 4D que cambia:** qué se escribe en la lista: una frase, y no dos.
- **Impuesto:** las 12 filas de core-proof @ 64ec7234, con la 11 leída en exacto (sección 1), y (S).
- **Deducido, con eso:** la recta entera y los Lₙ del resto a cada lado, en el círculo.
- **Seguir o cerrar:** se cierra. (S) tiene un argumento a favor desde las filas 4 y 12, *que no es una prueba*.

> **Nota del 31 de diciembre de 2026, integración 99.** Registrado como R16040 a R16048. **(S) no basta como está escrita:** no da temblores finitos. La sustituye (S′) ([core-settle](core-settle.md), R16121, R16122). Y la onda antiperiódica *no* rompe solo (S): rompe también las filas 4, 11 y 12 (R16123; R16048, sustituida). Programa repetido.

# core-line: del círculo a la recta

## Una página para el propietario

**La pregunta.** Contamos cuerdas cerradas, que son círculos. La prueba usa una cuerda sin fin. ¿Se puede pasar de una a otra sin añadir nada?

**Respuesta corta.** *Casi.* Había dos frases largas de más. Queda una corta.

**Paso 1. Un trozo no sabe cuánto mide la cuerda.** Dos cuerdas se unen en un punto. En ese instante la cuerda se alarga, y los trozos lejanos no se enteran. Luego las reglas de un trozo son las mismas en una cuerda corta y en una larguísima. *Eso ya estaba en la lista.*

**Paso 2. Alargo la cuerda.** Miro siempre el mismo trozo. La cuerda está en calma y la hago 10, 100, 1000 veces más larga. En el límite, ese trozo vive en una cuerda sin fin, con probabilidades positivas y sin nada que marque un tamaño.

**Paso 3. Lo que falta.** Tiene que *haber* un límite. **La frase:** «vista en un trozo, la cuerda en calma se asienta al alargarla».

*¿Puede fallar?* Sí, y tenemos un ejemplo a mano: la *posición* de la cuerda. Cuanto más larga es, más se pasea, sin tope. Lo pequeño de dentro no debería hacerlo, porque tiene pocos estados de poca energía. **Lo creo, pero no lo he demostrado.**

**Con esa frase** salen los dos lados y sus reglas completas. Los números 24, 12, 26, 10 y 4 no cambian.

**También probé el atajo:** sacar esas reglas de la relatividad, sin recta. *Funciona solo en el lado de 24.* En el de 12, el del quark, el giro propio lo estropea.

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16040 a R16048, propuestas. No reclamo novedad. Programa: [core_line.py](../scripts/core_line.py), exacto, menos de un segundo.*

## 1. What is used, and in which order

**Row 11, exact reading** (no new content intended):
- *Local, no scale:* energy H, turn along the string P and stretch are sums of local densities, and local fields have definite, separated weights.
- *One speed:* fields at |σ − σ′| > |t − t′| commute, **and** on a ring of length ℓ, H ≥ |P| − const/ℓ.

*Is H ≥ |P| a fair reading of «one speed»?* **Yes: commutators inside the cone say that nothing is faster than X; H ≥ |P| says that nothing is slower.** The first alone is not enough: a wave of speed v < 1 stays inside the cone and has H = v|P|.

> **(S), the added sentence.** *On any fixed piece, the calm state of a ring tends, as the ring is made longer, to a state which that piece can have.*

"Can have" = given by a density matrix on the strings of our world. So the fluctuations of local fields stay finite, and the limit is not blind to any field.

**Order of the logic.** No Lₙ of the remainder appears before step 4.

| Step | Result | From |
|---|---|---|
| 1 | one algebra per piece, for all lengths | 9, 11, 12 |
| 2 | a calm state on the line | 5, 11, step 1, (S) |
| 3 | T(σ − t), T̄(σ + t) and their local commutators, on the line | steps 1, 2 |
| 4 | Lₙ, L̄ₙ on every ring | steps 1, 3; 5 |
| 5 | Lemmas 4, 5, 6, 7 of core-proof, in its order | step 4 |

Nothing in steps 1 to 4 uses the push, the graviton, 24, 12 or a weight under Lₙ.

## 2. Lemma 2, to paste in core-proof in place of (L), (M) and its Lemma 2

**Lemma 2 (each side has its Lₙ) [4, 5, 9, 11, 12, (S)].** *The remainder has commuting T(σ − t), T̄(σ + t), each closing a Virasoro algebra with one number c ≥ 0; weights are ≥ 0. The joining fields split into finitely many pieces of weights (h, b); a field of weights (0, 0) is a number, and one of weights (h, 0) lives on one side.*

*Fields.* 𝒜(I) is generated, on a piece I, by the densities of the remainder (total minus X, which is free) and by the joining fields that act inside strings of our world. They survive the discards by definition. "World" means that 𝒜(I) has no classical label left (row 4: we look at one).

Proof.
**A. One algebra per piece.** Lengths add at a joining (length = p⁺). The joining is a local operator at one point, so on a piece I away from it, V A = A V for every A in 𝒜(I). Hence products, commutators and, before a signal arrives, motion in I are the same on lengths ℓ and ℓ + ℓ′. By a boost along the flight (row 9) every length occurs, and lengths ℓ and λℓ are related by a unitary with H → H/λ. So 𝒜 does not know ℓ, and the stretch acts on it.

**B. The line.** Let ω_ℓ be the lowest state of the remainder on a ring of length ℓ, in any sector of our world, and ω its limit (S).
- *Positive norms:* a limit of positive states is positive (5).
- *Translations:* each ω_ℓ is invariant.
- *Stretch:* ω∘δ_λ = lim ω_ℓ∘δ_λ = lim ω_ℓ′ = ω.
- *Energy:* H ≥ |P| − const/ℓ tends to H ≥ |P|. The motion of a piece for a finite time is that of the line, by the cone.
- *Generation:* the space is the one that the fields build from ω, by construction.
- *A local field O with O|0⟩ = 0 is zero:* fields of a far piece already generate the space (Reeh–Schlieder: H ≥ |P| and generation), and commute with O. Then O = 0 on the line, and on every string, because by (S) the line shows the same algebra 𝒜(I) and this has no part that it could hide.

*The sector does not matter:* a different lowest state changes the mean of a field of weight w by ℓ^(−w), which goes to 0. *So the calm state of the circle need not be in any string.*

**C. The two currents.** The stretch density lets one choose h and g with weight 2 and ∂ₜg + ∂_σh = 0 (improvement: 1403.4742, step 1), besides ∂ₜh + ∂_σj = 0. From here, steps 1 to 5 of the proof in core-proof @ 64ec7234 (spectral argument by Astra), unchanged: T, T̄ = (h ± g)/2 each run one way and commute.

**D. Weights ≥ 0, and numbers.** Fields have finite fluctuations in ω. The spectral measure of a field of weight w goes as ω^(2w−1)dω, which is not integrable at 0 for w < 0: such a field is zero. For w = 0 only ω = 0 is left, so O(σ) − O(σ′) and ∂ₜO kill |0⟩ and are zero; then O commutes with all far fields and is a classical label, that is, **a number**. *One calm state is not needed as a hypothesis.*

**E. Virasoro.** [T(x), T(y)] = Σ δ⁽ˡ⁾(x − y)O_l(y), l ≤ 3; O₃ is a number, O₂ = 0, O₀ = −½O₁′, O₁ ∝ T (steps 6 and 7 of the same text).

**F. Joining fields.** Row 12 gives one local operator at each power of ε, so one total weight w. The left part of the stretch, ∫(σ − t)T, acts on fields at the origin, and splits K into left weights h, with b = w − h; both are ≥ 0 by D's argument side by side. In ⟨KK⟩ = ∫dμ(h) x₋^(−2h) x₊^(−2b), commutation outside the cone forces e^(2πi(h − b)) = 1 on the support of μ. So h − b is an integer and there are finitely many pieces; each is a polynomial of that operator on K, hence local. For weights (h, 0), ⟨KK⟩ does not depend on x₊: ∂₊K|0⟩ = 0, so ∂₊K = 0.

**G. Back to the circle.** Cover the ring with pieces. By A the commutators of E and F hold there; their Fourier modes are Lₙ, L̄ₙ, with (c/12)n³ + (a term in n) absorbed in a. Norms of L₋₁, L₋ₙ states on real strings give weights ≥ 0, c ≥ 0. ∎

*What Lemmas 4 to 6 then use:* a finite list of joining fields (12), numbers at weight (0, 0), one side at (h, 0), commutators with L₀, L±₁. All are in A to G. **The field–state correspondence on the circle, second half of (M), is never used.** *Not rechecked:* the text of Lemmas 4 to 6 themselves.

## 3. Clause by clause

| Clause of 64ec7234 | Verdict |
|---|---|
| (M) same algebra on ring and line | **deduced** (A) |
| (M) field–state on the circle, injective, calm state outside the strings | **bypassed** (B, D, F) |
| (M) same commutators in every sector | **deduced** (A, G) |
| (L) positive norms, translations, stretch, generation | **deduced from (S)** (B) |
| (L) one calm state | **bypassed** (D) |
| (L) cone, H ≥ \|P\| | row 11, "one speed", in exact words |
| (L) densities of weight 2, flux of turn = h | row 11, plus improvement |
| existence of the calm line, finite and not blind | **needed: (S)** |

## 4. Models that break one thing only

| Model on a ring | Breaks | What it teaches |
|---|---|---|
| free wave with mass μ/ℓ | step A: the rule of a piece knows ℓ | E ∝ 1/ℓ exactly, positive norms, finite states, one calm state, H ≥ \|P\|, *and no Lₙ*. **«Energy as 1/length» on the circle is not enough: road 3 fails.** Row 12 removes it: a joining would change the rule everywhere at once |
| position-like wave X, antiperiodic on every ring | **only (S)** | no zero mode: finite states, energies 1/ℓ, positive norms, one speed, local rule independent of ℓ. But ⟨X²⟩ on a piece grows as log ℓ, and X has weight 0 without being a number |
| free field of one side, weight 3 (core-review25) | row 11, densities | it has no local h. **The proof stops at C, its first line.** (S) and A hold for it |
| free wave of speed v < 1 | H ≥ \|P\| | cone and (S) hold; it is the slow part |

*The second model is one surface, not a string:* joining two antiperiodic rings gives a periodic one, with a continuum, against row 4. That is a hint that (S) follows from 4 and 12.

## 5. Why I believe (S), and what is missing (R16045, heuristic)

1. Take a very long calm ring and a piece I. Cut out the rest: pinch the ring at two points on the sides of I (row 12 read backwards). What is left is a ring of length 3|I|.
2. The energy of a smooth cut should depend on how smooth it is, not on ℓ.
3. So all the ω_ℓ, seen on I, are states of *one* ring below *one* energy. By row 4 those are finitely many dimensions, up to a small tail. A sequence there has a limit, and the limit is an ordinary state.

*Gaps:* a cut may be correlated with I, and the bound of point 2 must be uniform in ℓ. If only a subsequence converges, averaging over stretches repairs it. *X breaks point 3:* its momenta are continuous.

**No string that breaks (S) is known to me.** I did not look for a published proof.

## 6. The roads

**Road 1, bypass on the circle: it closes only on a side without own spin.** *Conditional on the linear form of the push.* The derivation of that form is not redone: its list of fields needs weights ≥ 0 and "weight 0 = number", which is D, that is, (S). On the circle put

> Qⁱ = Q_Xⁱ + Σₙ≠₀ (1/n) αⁱ₋ₙAₙ + i Σₙ≠₀ εⁱʲ αʲ₋ₙSₙ,

where Aₙ is the part of the n-th mode of g *of the remainder* that lowers the left level by n and leaves the right one. No commutator of A or S is assumed. In D = 4 the closure gives (R16046; program):

    [Aₙ, Aₘ] = (n − m) Aₙ₊ₘ + nm [Sₙ, Sₘ]                    (n + m ≠ 0)
    m[Aₙ, Sₘ] + n[Aₘ, Sₙ] = −(n² + m²) Sₙ₊ₘ
    ‖A₋ₙφ‖² + n²‖S₋ₙφ‖² = 2n³ + 2nN      φ lowest on the left, N = L₀ − a

*In the third line Aₙ is the total, X included; the first line holds for both.*

- *Without S:* the algebra is Virasoro, c = 24 and a = 1. No line, no theorem. The third line alone then reads c/12 = 2 and N = h − 1.
- *With S:* one needs [Sₙ, Sₘ] = 0 for n + m ≠ 0, that is, that S is a local field of one side. The closure does not give it. **It stops exactly on the side of 12.**
- *By-product:* n = 1 gives N ≥ −1 on both sides for every string: H ≥ |P| − const/ℓ comes back from relativity. *A control, not a step:* it uses the push.

*Against the circle Astra warned about (Lemmas 4 and 6):* I do not use this road in Lemma 2, so nothing of 4 or 6 enters before 4.

**Road 2, long string: it works, with (S).** Section 2.
**Road 3, direct on the circle: fails** without A (model of mass μ/ℓ). With A it is road 2.

## 7. Límites

1. Un autor, a mano, una pasada. Nadie lo ha leído. Rigor de físico: productos de campos, dominios y Reeh–Schlieder se usan como en los libros, *de memoria*.
2. (S) no está demostrada. Lleva dentro dos cosas: que el límite exista y que no sea ciego a ningún campo. *Quien no acepte la segunda pierde B, último punto.*
3. El paso C usa el arreglo de 1403.4742, paso 1 (abierto hoy, texto entero), que pide pesos separados. Lo leo dentro de «sin escala propia»; es una hipótesis, no una deducción. Lo demás de ese teorema, incluido su «número finito de campos de peso 2», no se usa.
4. El paso A supone que «unirse en un punto» quiere decir lo que dice: lejos del punto no cambia nada, ni en ese instante.
5. No he rehecho los lemas 4 a 6 con este lema 2; solo he comprobado qué le piden.
6. El programa comprueba las tres igualdades del camino 1 para n, m ≤ 4 y normas con n ≤ 3. Ni pytest ni Lean.
7. No explica el 4.

**Cuenta:** filas 12 = 9 + 3, igual. Frases de más para el paso 1: de dos, (L) y (M), a **una**, (S). *Mi sitio para ella:* la fila 11, detrás de «superficie local». En español: «*vista en un trozo, una cuerda en calma se asienta al alargarla*».

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16040 | A piece of the surface has the same algebra of local fields on strings of every length, because lengths add when strings join at one point and boosts reach every length | heuristic, by hand |
| R16041 | The calm state on the infinite line, with positive norms, translations, stretch and H ≥ \|P\|, is the limit of calm states of longer and longer rings, if that limit exists as an ordinary state of each piece (S); no calm state of the circle has to be a physical string | heuristic, by hand; conditional on (S) |
| R16042 | On the line, finite fluctuations and scale invariance alone forbid fields of negative weight and make fields of weight zero numbers, without assuming one calm state; locality gives integer h − b and finitely many weights for each joining field | symbolic, by hand; no reader |
| R16043 | Lemma 2 of the law (Lₙ of the remainder on each side) follows from rows 4, 5, 9, 11, 12 and (S); sentences (L) and (M) of R15960 are replaced by (S) | heuristic; one author, no reader |
| R16044 | Energies proportional to 1/length, positive norms, finitely many states, one calm state and H ≥ \|P\| on every circle do not give Virasoro: a free wave with mass μ/ℓ satisfies them all | symbolic, elementary |
| R16045 | OPEN: (S) from finitely many states below each energy and joining at a point, by cutting the rest of the ring at a cost independent of its length | heuristic; open |
| R16046 | Without assuming any algebra for the remainder, and given the linear form of the push, closure of the two pushes in D = 4 gives [Aₙ, Aₘ] = (n − m)Aₙ₊ₘ + nm[Sₙ, Sₘ] and ‖A₋ₙφ‖² + n²‖S₋ₙφ‖² = 2n³ + 2n(L₀ − a) | symbolic; program core_line.py for n, m ≤ 4 (norms n ≤ 3), by hand in general |
| R16047 | On a side without own spin R16046 alone gives (a, c) = (1, 24); on a side with own spin it does not close without the locality of the spin current | symbolic, conditional on the form of the push |
| R16048 | An antiperiodic position-like wave satisfies the conditions on rings and breaks only (S): its fluctuations on a piece grow as the logarithm of the length | symbolic, elementary; a surface, not a string |

**Dependencias:** R16041 de R16040; R16042 de R16041; R16043 de R16040 a R16042, R15961 (con la reparación de Astra); R16045 de ninguna; R16047 de R16046. R16046 precisa R15843: allí no aparecía el término [Sₙ, Sₘ]. Libres: R16049 a R16059.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 9. Siguiente paso

Que Astra lea la sección 2, A y B, que es lo nuevo. Si vale, core-proof cambia (L) y (M) por (S). *No seguir con R16045* salvo que alguien rechace la frase: no cambia ningún número.
