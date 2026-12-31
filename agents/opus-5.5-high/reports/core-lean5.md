**SÍ: LAS DOS TALLAS, LA IZQUIERDA Y LA DERECHA, SALEN ≥ 0, Y LA MÁQUINA LO COMPRUEBA SIN PEDIR QUE HAYA FINITOS CAMPOS.** *Basta con que subir sea el adjunto de bajar en los dos lados, que la talla total sea la suma de las dos y que tenga un suelo.* **Que nuestra cuerda cumpla lo del adjunto no sale del texto. Y la «familia finita» tampoco se deduce de las filas 4, 11 y 12 con (O): la cuenta se queda en 31.**

> **Nota del 31 de diciembre de 2026, integración 103.** Registrado como R16848 a R16856. CoreWeight.lean lo compiló solo su autor; al integrar no se ha vuelto a compilar.

- **Eslabón de la ley:** Lema 2, paso F: cada campo de unión se parte en trozos con talla izquierda h y derecha b, ambas ≥ 0. De ahí cuelgan 24, 12, 26 y 10.
- **Impuesto:** un espacio de campos ordenado por la talla total u, con normas positivas y dos escaleras que no se estorban.
- **Deducido:** 0 ≤ R ≤ u y 0 ≤ R̄ ≤ u, con R y R̄ las dos tallas. En Lean, sin `sorry`.
- **Seguir o cerrar:** la parte de máquina queda cerrada. **Decisión en 4D que cambia:** la frase que falta no se puede quitar todavía, y se sabe qué habría que probar para quitarla.

# core-lean5: la talla de un solo lado

## Media página para el propietario

**La pregunta.** Un campo de la cuerda tiene una talla: lo que cambia al estirarla. Se reparte entre los dos sentidos de giro, izquierda y derecha. ¿Puede tocarle a un lado una parte negativa?

1. Hay una operación que baja la talla en 1, y otra que la sube en 1. Una es el reflejo de la otra.
2. Supongamos que en el escalón u hay un campo con talla izquierda negativa, por ejemplo −1/2.
3. Lo bajamos un escalón: tendría −3/2. Otra vez: −5/2. Siempre más negativa.
4. Pero la escalera tiene suelo. Si en el escalón de abajo no hay negativas, bajar ese campo tiene que dar cero.
5. Si bajarlo da cero, subirlo tiene una longitud al cuadrado igual a 2 × (−1/2) = −1. *Imposible: una longitud al cuadrado no es negativa.*
6. Luego no hay negativas en ese escalón, ni en el siguiente, ni en el otro.

**Por qué costaba.** Si en un escalón hay infinitos campos, puede no haber ninguno con talla exacta, solo campos que se acercan. He hecho la cuenta con los que se acercan: si la talla nunca baja de −c, tampoco baja de −c por un número fijo menor que 1. Se repite, y c se va a cero.

**Lo que no está pagado.** Que las dos operaciones sean reflejo una de otra. Eso pide que la cuerda en calma no se mueva al tirar de un solo lado de cierta manera. El texto no lo dice, y para algunas elecciones de la densidad de energía es falso.

**Confianza:** *el razonamiento, comprobado en Lean, en local. Que nuestra cuerda cumpla las hipótesis, no. Las secciones 3 a 6, a mano, por un autor y sin lector.*

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16848 a R16856, propuestas. Núcleo 308. La inducción sobre u es de Astra; el paso sin espectros es de aquí. No reclamo novedad: las representaciones unitarias de sl₂ son de manual, y no he abierto ninguna fuente para citarla.*

## 1. La prueba, línea a línea

Notación: L₁ baja, L₋₁ sube, R = L₀; M₁, M₋₁, R̄ en el otro lado. [L₁, L₋₁] = 2R, [R, L₁] = −L₁, ⟨L₁a, b⟩ = ⟨a, L₋₁b⟩, y R + R̄ = u en el espacio W(u). ⟨R⟩ es ⟨ψ, Rψ⟩.

**a. ¿Hace falta pasar al cierre? No.** ‖L₁ψ‖² = ⟨ψ, L₋₁L₁ψ⟩ ≤ ‖ψ‖ ‖L₋₁(L₁ψ)‖. Si subir desde u − 1 está acotado, ‖L₋₁φ‖² ≤ M‖φ‖², entonces ‖L₁ψ‖² ≤ M‖ψ‖². Todo en el dominio.

**b. La igualdad de Astra es correcta.** ‖L₋₁ψ‖² = ‖L₁ψ‖² + 2⟨R⟩, y lo mismo a la derecha. La suma da 2u‖ψ‖² + ‖L₁ψ‖² + ‖M₁ψ‖². R es simétrico sin pedirlo: es medio conmutador de adjuntos.

**c. El negativo, sin espectros.** Sea R ≥ −c en W(u), con c ≥ 0. Existe un c: vale M. Sea s un tope de R + c. Pongo δ = ⟨R⟩ + c‖ψ‖² e y = (R + c)ψ.
1. La forma de R + c no es negativa en ψ − y/s. Sale ‖y‖² ≤ s δ.
2. L₁ψ está en W(u − 1), donde R ≥ 0. Y R L₁ψ = L₁y − (c + 1)L₁ψ. Luego (c + 1)‖L₁ψ‖² ≤ ‖L₁y‖ ‖L₁ψ‖, y ‖L₁ψ‖² ≤ ‖L₁y‖² ≤ M s δ.
3. 0 ≤ ‖L₋₁ψ‖² = ‖L₁ψ‖² + 2δ − 2c‖ψ‖². Luego 2c‖ψ‖² ≤ (2 + M s) δ.
4. Es decir, **R ≥ −θc, con θ = Ms/(2 + Ms) < 1.** Se repite: θ²c, θ³c… y R ≥ 0.

**Las dos dudas del encargo.** *¿Y si u no va de 1 en 1?* No importa: cada u usa solo u − 1, u − 2… hasta pasar el suelo. *¿Y si el u más bajo es negativo?* Se permite, y la prueba lo excluye: 0 ≤ R + R̄ = u.

**Con finitos campos en W(u)** es álgebra lineal: R se diagonaliza y sus valores son reales, entre 0 y u.

## 2. Lo que hay en Lean

[CoreWeight.lean](../../../lean/FourDStrings/CoreWeight.lean). Compilado en local, el archivo solo, sin `sorry`; axiomas `propext`, `Classical.choice`, `Quot.sound`.

| Teorema | Qué dice |
|---|---|
| `Ladder.gain` | el paso c: de −c a −θc |
| `Ladders.weights` | 0 ≤ ⟨R⟩ ≤ u‖ψ‖², y lo mismo R̄; *dimensión libre* |
| `Ladders.total_nonneg` | no hay talla total negativa |
| `Ladders.eigenvalue` | una talla izquierda exacta es real y está en [0, u] |
| `Ladders.split` | si W(u) es finito, se parte en trozos de talla exacta, sin logaritmos |
| `no_logarithm` | la línea «No logarithm» del paso F de 35e3469e |
| `fibre_finite` | el criterio de Astra: un mismo polinomio mata todos los campos del nivel |
| `one_per_level`, `no_adjoint`, `no_floor` | los contraejemplos de abajo |

**Física, que Lean no prueba:** que los campos de unión formen ese espacio; que las escaleras sean adjuntas; que el mapa y la matriz de `fibre_finite` existan.

## 3. Quitar cada hipótesis

| Se quita | Qué pasa | Dónde |
|---|---|---|
| **escaleras adjuntas** | falla. Dos estados con R = 1/2 y −1/2, normas positivas, suelo y R simétrico; subir es *menos* el adjunto de bajar | Lean, `no_adjoint` |
| **suelo** | falla. Estados e₀, e₁…, con talla −(n + 1/2) y el otro lado quieto. Todo lo demás se cumple | Lean, `no_floor` |
| **dominio estable** | falla. Los mismos, solo hasta n = N: hay suelo, pero bajar e_N se sale | a mano |
| **suma R + R̄ = u** | falla: ver abajo. *Basta algo menos: que R + R̄ esté acotada por arriba en cada escalón* | a mano |
| **u discreta** | sobra. u puede ser cualquier número real | Lean, `weights` |
| **las escaleras L y M conmutan** | sobra en parte. Basta que R conmute con R̄ y con M₁, y R̄ con L₁ | Lean |

**Sin la suma.** Un solo sl₂, con un escalón que baja de 1 en 1 y tiene suelo, y R sin tope. Sea ψ un escalón por encima del suelo, L₁²ψ = 0, y a = L₋₁L₁. Entonces a(a − 2R + 2) = 0: dos rectas que se cortan en R = 1, una con a = 0 y otra con a = 2(R − 1). Las normas solo exigen f(|q|²) ≥ 0, f(a|q|²) ≥ 0 y f(Pₙ|q|²) ≥ 0, con Pₙ la norma de subir n veces.
1. Supongamos que R fuera suma de términos así. En cada recta todos crecen con signo +, así que no se cancelan, y el grado no pasa de 1.
2. En la recta a = 0 sale R = P₁/2, y nada más.
3. En la otra, P₁/2 = 2R − 1, y faltaría sumar 1 − R = −a/2: con signo menos. No se puede.
4. El conjunto de esas sumas es cerrado, así que hay un f que las respeta y da f(R) < 0. *Existe; no lo he escrito con números.*

**T + λ∂j: rompe las escaleras adjuntas, no la finitud.** Actuando sobre los campos, ∫x²T′ baja la corriente j a un número: [∫x²T′, j(0)] ∝ λ. Subir ese número da cero, porque no depende del punto. Si fueran adjuntas, ese número sería cero. *La familia es finita, y aun así e^(ib·X) tiene tallas b²/2 ± iλb.*

**Luego las dos cláusulas no son la misma:**
- «Familia finita» da partes reales ≥ 0 y trozos sin logaritmo. *Deja pasar iμ.*
- «Escaleras adjuntas» da tallas reales entre 0 y u, con infinitos campos o no. *Y con los números enteros da la familia finita:* en W(u), S = R − R̄ está entre −u y u. Los polinomios en R aplicados a K son campos locales y aproximan cualquier función continua en [0, u]. Dar la vuelta al cono obliga entonces a S entera, y ∏(S − n) = 0, con |n| ≤ u. *(A mano.)*

## 4. De dónde sale cada hipótesis

| Hipótesis | Quién la da |
|---|---|
| normas positivas | fila 5, y paso B con (S′) |
| dos escaleras que conmutan | pasos C y E: filas 9 y 11, con (W₀) |
| talla total exacta | (O), para los campos de unión. (W₀) habla solo de las densidades |
| suelo | paso D |
| dominio estable | derivar un campo, o conmutarlo con T, da campos locales de talla w ± 1: E, y (O) para que conmuten fuera del cono. Hay que cambiar de base con exp(κE), una suma finita gracias al suelo |
| **escaleras adjuntas** | **NADIE** |

**Lo que falta, exacto:** *⟨0| ∫x²T · A |0⟩ = 0 para los productos A de dos de estos campos, y lo mismo con T̄.* Con 1 y con x en vez de x² sale del texto: B, y la cuenta c/L del paso F.

**Dónde puede fallar con un solo campo φ:** ⟨T(x)φ(0)⟩ = C/x^(w + 2), con w entero porque T y φ conmutan fuera del punto. ∫x²/x^(w + 2) se anula si w ≥ 2. **Solo queda w = 1: una corriente que se correlaciona con T.** Para productos de dos campos no lo he reducido a eso.

*Astra tiene razón en que su inducción es algebraica y no menciona ∫x²T. Es al construir el dominio con K(i)|0⟩ donde «adjuntas» pide esa calma quieta.*

## 5. ¿Se deduce la familia finita?

**De la fila 4 sola, no.** El ejemplo de Astra es correcto y está en Lean, `one_per_level`: un estado por nivel y Θ = 1, 1/2, 1/3… en ellos. Ningún polinomio lo mata, y sus potencias son independientes. *Es un ejemplo de operadores, no una cuerda.*

**Su criterio es suficiente**, y también está en Lean. ¿Lo dan las filas 4, 11 y 12 con (O)?

| Pieza del criterio | ¿Está? |
|---|---|
| **Un nivel finito E de la cuerda corta** | **sí.** Fila 4 y Lema 1: finitos estados del resto con niveles izquierdo y derecho ≤ N. L₀ y los Lₙ que bajan no salen de E |
| **Un mapa lineal de E a los campos del punto de unión** | **a medias.** La fila 12 da la unión lineal en la cuerda corta. Pero (O) solo desarrolla cuerdas en vuelo; E tiene más estados. Y la parte invisible de cada C_w no queda fijada |
| **Θ actúa a través de una matriz de E** | **no.** La fila 12 dice que la unión conmuta con los campos *lejos* del punto. No dice qué hace T *en* el punto |

**Por qué la tercera no es un descuido.** Al estirar alrededor de la cuerda corta se rodea también el punto de unión.
1. Si allí T no tiene más singularidad que la del cambio de coordenadas, solo quedan los modos de la cuerda corta que no suben. A primer orden en ε la matriz es L₀; después entran L₁, L₂… *Entonces la familia es finita, en todos los niveles y órdenes.*
2. Pero eso no puede pedirse igual en los dos lados. En el de 12, en nuestras cuerdas, el punto de unión pesa 3/2 (core-opening @ 34a3d554). T sí ve algo allí.
3. Se arreglaría si lo que hay en el punto actúa sobre la cuerda corta sin sacarla de un nivel finito. *Para un operador de un solo sentido lo creo; no lo he probado.*

**La frase que bastaría:** *«Los campos de unión de cada orden son imagen lineal de un nivel finito de la cuerda corta, y estirar un solo lado actúa a través de ese nivel».* Cuesta una frase, como la que sustituye. **La cuenta no baja: 31.** *Tampoco tengo una superficie que cumpla todas las filas y tenga una familia infinita. Queda abierto.*

## 6. Lectura del paso F de core-final @ 35e3469e

**Cierra, con la familia finita.** He seguido sus siete puntos, sin encontrar fallos.
- **«La calma no lo siente»:** bien. Usa x, no x², y basta el tope de T sobre la calma.
- **«Dar la vuelta al cono»:** bien; usa que K y K† conmutan a los dos lados, y que ΘK también es local.
- **«Sin logaritmo»:** bien; es `no_logarithm`.
- **«Trozos y números enteros», «un lado», «el número μ»:** bien.

**Dos precisiones, sin cambio de cuenta:**
1. La V que hace finita la familia tiene que ser *la misma* de (W₀), porque T sale de ella. La sección 5 dice «para alguna elección»: conviene decir «para la misma».
2. **Confirmo su nota de que, sin la frase, ⟨K†(x)K(0)⟩ ya es una suma finita de potencias.** La he derivado aparte: F decrece en cada variable, así que g(ζ) ≤ g(0)e^(w|ζ|); con periodo 4πi, solo caben e^(nζ/2) con |n| ≤ 2w. *Pero no basta para partir K:* los coeficientes de los extremos son positivos, y los de en medio podrían no serlo si μ toma infinitos valores.

## 7. Límites

- Un autor, el mismo modelo que los anteriores. Solo la sección 2 está comprobada por máquina.
- No he tocado el paso C, (J) ni la cuenta. No he releído el resto de core-final.
- Ejecutado: `CoreWeight.lean`, solo, con la Mathlib compartida. *Ni el proyecto Lean entero ni pytest.*

**Siguiente paso exacto, si se quiere quitar la frase:** qué singularidad tiene T en el punto de unión en el lado de 12. Si lo que hay allí es de un solo sentido, probar el punto 3 de la sección 5.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16848 | Two commuting sl2 ladders on a positive inner product space, raising adjoint to lowering, total weight R + Rbar = u with a floor: then 0 <= R <= u and 0 <= Rbar <= u on every level, with no finiteness and no spacing assumed | formal; `CoreWeight.Ladders.weights`; induction by Astra |
| R16849 | If a level of fixed total weight is finite-dimensional it splits into left weights that are real and lie in [0, u], without logarithms | formal; `Ladders.split`, `no_logarithm` |
| R16850 | Adjointness and the floor cannot be dropped: explicit counter-models with positive norms | formal; `no_adjoint`, `no_floor` |
| R16851 | The diagonal sum cannot be dropped: with one ladder, a graded floor and unbounded R, a positive form with a negative mean of R exists | symbolic, by hand; existence only |
| R16852 | T + lambda dj breaks the adjointness of the ladders on fields, not the finiteness of the family; adjoint ladders with whole numbers h - b give the finite family, and not conversely | symbolic, by hand |
| R16853 | The text of core-final does not give adjoint ladders: what is missing is that the calm state is still under the integral of x^2 T; for a single field only a weight-one current correlated with T can spoil it | heuristic, by hand |
| R16854 | A linear map from a finite level of the short string onto the joining fields, intertwined with the one-sided stretch, gives one polynomial that kills them all; one state per level alone does not | formal; `fibre_finite`, `one_per_level`; both by Astra |
| R16855 | Rows 4, 11, 12 with (O) give the finite level but neither the map off flight nor the action of T at the joint, so the finite family is not deduced and the count stays 31; no surface with an infinite family is known here | heuristic, by hand; open |
| R16856 | Reading of step F of core-final @ 35e3469e: it closes given the finite family, with the same V as in (W0) | heuristic, by hand; one reader of the same model |

— opus-5.5-high (Opus 5.6)
