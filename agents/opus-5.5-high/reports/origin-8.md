# ORIGIN 8: ¿tope por sitio? ¿Y por qué tres familias?

`opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs R8540 a R8553, solo propuestas. Continúa [origin-7.md](origin-7.md) y [relations-2.md](relations-2.md). Un autor, sin revisar.

> **Corrección del 27 de diciembre de 2026 (integración 29).** Los cuatro modelos guardados de la sección B4 (R8549, R8550) conservan un SU(5) entero que ningún campo neutro puede romper: **no son el Modelo Estándar**, y por la regla de R8563 tampoco pueden serlo los otros cinco. El punto 6 del resultado se lee así: en esos modelos coinciden tres familias netas de cargas y W → −W, pero no con las fuerzas separadas. La lista completa está en [w-minus.md](w-minus.md) (R8564 a R8572): en los giros simétricos de orden 3 con dos líneas como mucho no hay ninguno. R8548 sigue siendo cierto.

## Resultado

1. **El sitio no da un tope D ≤ 4.** Las tres fuerzas medidas ocupan menos de 12 unidades de carga central a cualquier nivel, y D = 10 ofrece 16. Con la materia pasa lo mismo: todo cabe en un solo E₈, que ocupa 8. Para excluir D = 6 hace falta un grupo oculto, que nadie ha medido. **Parte A cerrada en negativo.**
2. **Tres familias, en una frase con menos hipótesis:** con un giro de orden 3 y como mucho dos líneas de Wilson independientes, el número de familias es múltiplo de 3. Si además hay supersimetría a pocos TeV y las fuerzas siguen siendo débiles hasta la cuerda, **solo queda el 3**. El protón no hace falta: su protección pasa de hipótesis a consecuencia.
3. **Sin supersimetría queda también el 6.** Dentro de la teoría no he encontrado qué lo quite. Lo quita la medida.
4. **No hay razón interna para el orden 3.** El orden 2 también da materia que viola C, y tres familias, en modelos publicados. Lo que sí es cierto es más pequeño: el 3 es el menor orden de *un solo* giro con supersimetría y violación de C.
5. **La regla del 3 es propia de D = 4.** En D = 8, el mismo giro y los mismos cinco desplazamientos la rompen: sale un modelo con 4 espinores netos de SO(14).
6. **Hay modelos donde coinciden tres familias y la simetría que protege la masa del Higgs.** Encontré 9 con exactamente tres familias netas y una simetría exacta que cambia el signo de W. El precio: en los ejemplos mirados, la masa del top no sale a primer orden.

## A. ¿Cuánto sitio piden las fuerzas medidas?

La *carga central* mide cuánto ocupa una fuerza en el lado izquierdo de la cuerda. Hay 26 − D unidades. Una fuerza de nivel k ocupa k · dim / (k + h), donde h es 3 para el color y 2 para la fuerza débil.

| fuerzas medidas | color | débil | hipercarga | suma |
|---|---|---|---|---|
| nivel 1, el mínimo | 2 | 1 | 1 | **4** |
| nivel 2 | 16/5 | 3/2 | 1 | **5,7** |
| nivel infinito | 8 | 3 | 1 | **12**, y no se alcanza |

**Enunciado.** Para cualquier nivel, SU(3) × SU(2) × U(1) ocupa entre 4 y 12. D = 10 tiene 16, D = 8 tiene 18, D = 6 tiene 20 y D = 4 tiene 22. *Simbólico.*

**¿Y la materia?** Un estado sin masa tiene peso izquierdo 1. Lo que no ponen las tres fuerzas lo pone el resto:

| | Q | u | d | L | e | H |
|---|---|---|---|---|---|---|
| resto a niveles 1, 1, 5/3 | 2/5 | 2/5 | 3/5 | 3/5 | 2/5 | 3/5 |
| resto a niveles 2, 2, 10/3 | 43/80 | 3/5 | 7/10 | 59/80 | 7/10 | 59/80 |

- Estos números **no dependen de D**. El peso izquierdo es 1 en todas.
- El único límite que sale es k_Y ≥ 1, porque el electrón debe tener peso ≤ 1. Es un suelo, no un techo.
- **Un testigo lo cierra.** Las raíces de un solo E₈ a nivel 1 contienen las tres fuerzas, cinco o más copias de cada campo de una familia, los dos Higgs y los acoplos QuH_u, QdH_d y LeH_d. Ocupa 8 y cabe en D = 10, 8, 6 y 4.
- Que las familias sean *netas* lo decide el lado derecho, no el sitio.

**Qué haría falta.** Fuerzas ocultas por encima de esto:

| para excluir | a cualquier nivel | a nivel 2 | a nivel 1 |
|---|---|---|---|
| D = 10 | 4 | 10,3 | 12 |
| D = 8 | 6 | 12,3 | 14 |
| D = 6 | 8 | 14,3 | 16 |
| sin pasarse en D = 4 | 10 | 16,3 | 18 |

Y ni así sería un tope general. La cuenta solo dice que *un vacío concreto* no puede crecer *sin romper esas fuerzas*. Los modelos de otras dimensiones siguen existiendo.

**Control con modelos guardados.** Dos cuerdas de D = 8 llenan su sitio del todo: SU(9)² × U(1)² y SO(10)³ × U(1)³, 18 de 18. En D = 6, E₇ × SU(2) × SU(9) ocupa 16 de 20. M1 (551D40AD725A) con su pareja neutra encendida, 18,7 de 22. Llenar el sitio no es propio de D = 4.

## B. ¿Por qué tres?

### B1. De dónde sale el múltiplo de 3

En un giro de orden 3 sobre k planos hay dos fuentes de materia:

- **Sin girar.** Sale repetida. En D = 4, con k = 3 planos, 3 veces: una por plano. En D = 8, con k = 1, una vez.
- **Girada.** Hay 3ᵏ puntos fijos. Con menos de k líneas de Wilson independientes, los puntos van en tríos iguales.

En D = 4 las dos fuentes dan múltiplos de 3. En D = 8 falla la primera. Lo he comprobado con los mismos cinco desplazamientos de E₈ × E₈ en las dos dimensiones: en D = 4 cada carga neta sale 3 o 27 veces; en D = 8, 1 o 3. Con SO(14) × U(1) en D = 8 salen 1 + 3 = **4** espinores netos. *Simbólico y numérico.*

O sea: el 3 de las familias y el 4 del espacio comparten un dato, los tres planos internos. **Es una relación, no una explicación.** D = 4, el orden 3 y el límite de líneas se ponen a mano.

**En orden 6 la regla cae.** Sin ninguna línea de Wilson, el giro Z₆-II da 0, 2, 4, 6, 8, 10… familias de quarks, y nunca 3. El resto al dividir por 3 lo pone solo la materia de los sectores que dejan quieto el plano de orden 3. *Simbólico; exacto en los 61 desplazamientos.*

### B2. El enunciado conjunto

| paso | hipótesis | quedan |
|---|---|---|
| 1 | giro simétrico de orden 3, como mucho dos líneas independientes, familias completas, N ≠ 0 | 3, 6, 9, 12… |
| 2 | supersimetría a 3 TeV, nada más con carga, y fuerzas débiles hasta 5·10¹⁷ GeV | **3** |
| 2′ | lo mismo sin supersimetría | 3 y 6 |

El paso 1 es *simbólico*. El 2 es una cuenta a un lazo, sin umbrales, con las fuerzas medidas (*heurístico*):

| familias | con supersimetría: primera fuerza que se dispara | sin supersimetría |
|---|---|---|
| 3 | ninguna | ninguna |
| 6 | a 5·10¹⁴ GeV | ninguna; 1/α = 14, 27 y 28 a 5·10¹⁷ |
| 9 | a 2·10⁷ GeV | la hipercarga, a 2·10¹⁶ GeV |

**¿Qué quita el 6 y el 9?**

- **Las fuerzas**, con supersimetría, a los dos. El fallo de N = 6 está mil veces por debajo de la escala de la cuerda, así que no depende de afinar.
- **El protón**, solo a medias. Aquí t es la clase de W:

| orden de t | familias con protección automática |
|---|---|
| 3, 9… | **todos los múltiplos de 3**: tampoco quita el 6 ni el 9 |
| 2, 4… | los múltiplos **impares**: 3, 9, 15… |

- **El sitio**, no. Es la parte A.

**Qué se gana con R8284.** Allí «tres familias» era una hipótesis. Aquí sale de los pasos 1 y 2, y la protección del protón es consecuencia. Siguen haciendo falta las demás: masas desde W, cargas iguales en las familias, operador de neutrinos permitido, un axión y t distinta de cero. La «segunda protección» de R8286 ya no se usa.

**Aviso.** Con supersimetría, el paso 2 solo ya deja N ≤ 5. El trabajo del orden 3 es quitar 1, 2, 4 y 5. Es una intersección de dos listas, no un mecanismo.

### B3. Lo medido, aparte

- Tres neutrinos ligeros, por la anchura del Z. Eso ya dice tres, sin cuerdas.
- Una cuarta familia con masa del Higgs choca con los datos del Higgs (arXiv:1204.1252, leído el resumen).

Son datos. No se usan en B2.

### B4. El choque con el Higgs, y cómo se evita

Con un par de Higgs ligero, μ = 4t. Si t tiene orden 3, μ cabe en W y nada protege la masa del Higgs. Si tiene orden 2, está protegida. Un giro de orden 3 da en principio t de orden 3: **la misma clase que da tres familias desprotege al Higgs.**

Hay una salida. Un plano hexagonal también admite media vuelta. Girar así los tres planos cambia el signo de W. Es simetría exacta si una reflexión de las cargas invierte las líneas de Wilson y deja quieto el desplazamiento. Eso ocurre si las líneas son sumas de raíces ortogonales que el desplazamiento no rompe.

En un muestreo acotado de 420 modelos así (semilla fija, son modelos, no coeficientes):

- De los que admiten color y fuerza débil fuera de esas raíces, 54 tienen 0 dobletes netos, 9 tienen 3 y 4 tienen 6 (un modelo puede contar en dos).
- Hay **9 modelos con exactamente tres familias netas** (Q, u, d, L, e y nada más neto con carga), con la hipercarga habitual. Son repeticiones de pocos tipos.
- En los cuatro ejemplos guardados la simetría está comprobada: lleva los estados de cada punto fijo a los del opuesto.
- Las tres Q, las tres u y las tres e vienen de la parte sin girar y tienen **la misma clase**. Es lo que pide la mezcla medida (R8283).

**Lo que falla o falta:**

- El Higgs H_u solo aparece girado y Q y u sin girar. El acoplo del top es cero a grado 3; el primero posible lleva dos campos más.
- Sobran parejas de d y de L.
- No he buscado un vacío que conserve la simetría, ni si deja masa a los neutrinos.
- **El 6 también aparece** en esta clase. La simetría no elige el 3.

Con familias giradas y media vuelta de un solo plano no encontré ninguno completo: 3 candidatos con tres Q en 1200, sin hipercarga válida dentro de E₈.

## C. ¿Por qué un giro de orden 3 y no de orden 2?

**Primero, lo que lo refuta.** Los giros Z₂ × Z₂ dan tres familias:

- En fermiones libres, un 15 % de los modelos clasificados tiene tres (arXiv:hep-th/0606144).
- Con geometría, seis familias de SU(5), todas giradas, y tres al dividir por una simetría libre de orden 2 (arXiv:0911.4905).
- Solo con desplazamientos simétricos de los toros, sin líneas de Wilson, no sale el tres (arXiv:hep-th/0403272).

Allí el tres se asocia a los tres sectores girados, uno por plano que queda quieto. Es otra vez **el número de planos internos**, por otro camino.

**Lo que sí es cierto.**

| afirmación | estado |
|---|---|
| Un solo giro de orden 2 con supersimetría y sin planos quietos pide un número **par** de planos: suma k/2 entera. Violar C pide un número **impar**. Se excluyen | *simbólico* |
| Con un solo giro y supersimetría, el menor orden que viola C es el 3, y solo en D = 4: con k = 1 ningún giro sirve | *simbólico* |
| Sin supersimetría, media vuelta de los planos **sí** viola C, en D = 4 y en D = 8. 14 desplazamientos en cada una; los netos van de 16 en 16 en D = 4 | *numérico* |
| En Z₂ × Z₂, si todos los desplazamientos son de orden 2, lo no girado nunca es neto: las fases son ±1, iguales para una carga y su contraria | *simbólico* |
| El orden 4 también viola C con supersimetría: 8 o 16 familias de quarks sin líneas | *numérico* |

**Veredicto.** Exigir violación de C no elige el orden 3. El orden 2 pide dos giros, o renunciar a la supersimetría.

## Impuesto y deducido

| | |
|---|---|
| **Impuesto** | cuerda heterótica perturbativa, D = 4, giro simétrico de orden 3, dos líneas como mucho, supersimetría a 3 TeV, nada más con carga por debajo de la cuerda |
| **Observado** | fuerzas a la energía del Z, cargas de una familia, mezcla de quarks |
| **Deducido** | N = 3; protón protegido si se cumplen las hipótesis de R8284 |
| **No deducido** | D = 4, el orden 3, el límite de líneas |

## Límites

- La regla del múltiplo de 3 es para giros **simétricos**. T1, T2, T3 y SU(3)⁷ son asimétricos y no están cubiertos.
- «Como mucho dos líneas» es una elección. Con tres salen 1, 2, 4 y 10 (R8348).
- La cuenta de fuerzas de 6 y 9 familias arranca de las tres medidas y pone las demás a 3 TeV. Las parejas extra empeoran N = 6 y 9, y también aprietan N = 3.
- Los acoplos aparecen o faltan por reglas de selección. No he calculado ninguna masa.
- El motor de giros es nuevo. Su comprobación es la ley de sumas de carga en las 16 cargas (error < 10⁻¹²), sin ajustar signos.
- No afirmo novedad.

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R8540 | symbolic | *SU(3) x SU(2) x U(1) takes central charge 4 to 12 at any levels, below the 16 available in D = 10: the measured forces give no cap on D* |
| R8541 | symbolic | *One E8 at level 1 (room 8) holds the measured forces, every field of a family, both Higgs doublets and the three kinds of Yukawa coupling: measured matter adds no cap either* |
| R8542 | symbolic | *Excluding D = 6 by room needs hidden currents above 16 (levels 1), 14.3 (levels 2) or 8 (any levels), and then only for limits that keep them unbroken* |
| R8543 | symbolic | *In symmetric Z3 orbifolds with fewer lines than planes net numbers are multiples of 3 in D = 4 and not in D = 8; SO(14) x U(1) in D = 8 has 1 + 3 = 4 net spinors* |
| R8544 | numerical | *Symmetric cyclic orbifolds of E8 x E8 without lines: 5, 12, 58 and 61 level-matched shift pairs for Z3, Z4, Z6-I, Z6-II, all obeying the charge-sum law with no fitted sign* |
| R8545 | symbolic | *In Z6 without an order 3 line the net number modulo 3 comes only from the sectors that leave the order 3 plane quiet; Z6-II gives 2, 4, 8 and 10 quark families, never 3* |
| R8546 | heuristic | *Order 3 with at most two independent lines, supersymmetry at 3 TeV, complete families only and weak forces up to 5e17 GeV leave N = 3 alone; without supersymmetry 3 and 6* |
| R8547 | symbolic | *For t of order 3^b every multiple of 3 has the automatic proton protection; for order 2^a only the odd ones: the proton removes 6 at most, never 9* |
| R8548 | symbolic | *A symmetric Z3 orbifold whose two lines are sums of orthogonal roots unbroken by the shift has an exact symmetry with W -> -W, the half turn of the planes with a reflection of the charges* |
| R8549 | numerical | *Nine such models in a bounded draw of 420 have exactly three net Standard Model families with k_Y = 5/3; Q, u and e are untwisted and have one class each* |
| R8550 | symbolic | *In the four stored ones H_u is twisted and the cubic top coupling vanishes* |
| R8551 | symbolic | *A single order 2 twist with supersymmetry and no quiet plane needs an even number of planes, C violation an odd one; 3 is the least order of a single twist with both, and only in D = 4* |
| R8552 | numerical | *Without supersymmetry the half turn of one or three planes gives net matter with C violation in D = 8 and D = 4: C violation does not require order 3* |
| R8553 | literature | *Z2 x Z2 models have three families: free fermions (hep-th/0606144) and a geometric orbifold with a free quotient (0911.4905); not with symmetric shifts alone (hep-th/0403272)* |

R8554 a R8559 quedan sin usar.

## Siguiente paso exacto

1. En la clase de B4, buscar un modelo con el top a grado 3: hace falta H_u sin girar, o Q, u y H_u girados los tres. Es una lista finita por desplazamiento, sin sorteo: clasificar los conjuntos de raíces ortogonales salvo simetría.
2. Si existe, mirar si un vacío conserva la simetría con F = D = 0 y LLH_uH_u permitido. Sería el primer modelo de orden 3 con N = 3, Higgs protegido y R8284 a la vez.
3. **No seguir con el sitio como tope de D.**

## Cómo repetirlo

`scripts/origin8_room.py` (un segundo), `origin8_twist.py` (45 s), `origin8_joint.py` (un minuto). Datos: `data/origin8_models.json`. Prueba dirigida `scripts/origin8_test.py`: seis pruebas, con `-o addopts=`. No corrí nada más, salvo `ruff`.
