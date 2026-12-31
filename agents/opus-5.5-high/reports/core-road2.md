**VEREDICTO: EN PARTE. Sin (O) salen dos cosas: contenido = 24 × coste, y que un gravitón que tira tira igual de todas las cuerdas pesadas de su mundo. No sale la lista de costes, 1 y 1/2. Para eso hay que saber cuánto pesa el punto de unión, y esa premisa parece contener (O).**

> **Nota del 31 de diciembre de 2026, integración 101.** Registrado como R16460 a R16467. Astra es favorable a R16460 y a la forma restringida de R16466, en cada bloque pesado del que se tira, y deja dos puntos abiertos. R16466 sigue como conjetura. Programa repetido: mismos números.

- **Eslabón de la ley:** pasos 1 y 2, el 24 y el 12. **Decisión en 4D que cambia:** si (O) falla, el 24 y el 12 siguen cayendo; ahora se sabe qué queda en pie.
- **Impuesto:** filas 1 a 5, 7, 9, 11 y 12 de core-final, con (P), (W), (S′), (J) y (R). *Sin (O) ni los lemas 4, 6 y 7.*
- **Deducido:** las líneas 1 a 5 de abajo.
- **Seguir o cerrar: se cierra.** Un contraejemplo de coste 2/9 pasa todo lo que no habla del peso de la unión.

# core-road2: ¿hay un segundo camino al 24 y al 12?

## Media página para el propietario

**Paso 1. Un mundo, un gravitón.** Si dos cuerdas pesadas se atraen, el gravitón tiene que tirar de las dos con la misma fuerza. Si dos gravitones tiran de la misma cuerda, una mezcla de ellos hace todo el trabajo y la otra no hace nada. *Sale solo de la relatividad y de las probabilidades.*

**Paso 2. Ese gravitón no puede llevar una carga que la unión conserve.** Una carga cambia la cuerda de la que tira, y entonces no tira igual de todas.

**Paso 3. El 24.** Una cuerda en calma tiene energía −(contenido) ÷ 24. El gravitón no pesa, luego su coste la compensa:

> contenido = 24 × coste

**Paso 4. ¿Qué costes valen?** Con coste 1 sale 24, y con coste 1/2 sale 12. *Faltaría quitar los demás, y aquí el camino se para.* Hay un lado de coste 2/9 y contenido 24 × 2/9 = 16/3 que cumple los tres pasos: tiene un solo gravitón, sin carga, y todas las cuerdas pesadas miradas giran bien.

**Qué lo quitaría.** Saber cuánto pesa el punto donde se unen las cuerdas. Para coste 1/2 la cuenta cuadra justo. Para 2/9 faltan 20/9. *Pero saber ese peso es ya casi lo mismo que (O), la suposición que queríamos evitar.*

**Confianza:** *a mano, con cuentas exactas por código; un autor, sin revisar. La idea del paso 1 es de Astra.*

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16460 a R16467, propuestas. Lee core-final @ 73ce3a25. Programa: [core_road2.py](../scripts/core_road2.py), un segundo, exacto; salida: [core_road2.txt](../data/core_road2.txt). Sin pretensión de novedad.*

## 1. El camino, línea a línea

a, ā = costes de los dos lados; A = a + ā; c = contenido; G = primer acoplo del gravitón a cuerdas pesadas.

| | Línea | Premisas |
|---|---|---|
| 1 | En cada mundo hay un solo gravitón de cada mano que tira, y tira con un mismo número de todas las cuerdas pesadas | 2, 4, 5 con (R), 7 con (P), 9; lema 3 y regla blanda |
| 2 | Algún espín 2 es neutro bajo toda simetría exacta de la unión | línea 1 |
| 3 | c = 24a en cada lado | 3, 4, 9, 11; lema 2, pasos A a E y G |
| 4 | Si un lado cuesta menos de 1, el giro propio del resto no se conserva en la unión: *la unión lleva un índice* | línea 2; X libre |
| 5 | Si la unión lleva una carga definida de una simetría de la superficie que la conjugación invierte, esa carga es de orden 1 o 2 | línea 2 |
| – | **Aquí se para sin premisa nueva** | – |
| 6 | Dos lados menores que 1: A = 1 − m/4, con m entero. Uno de coste 1: el otro, 1 o 1/2 | **(M)**, abajo; R14940, R14941, R15083 |
| 7 | Quitar 18 + 6 y 6 + 6 | lazo completo, choques de cuatro cuerdas, color: R15007, R15045, *heurístico* |

**Línea 1 (R16460).** Regla blanda, j = 2, en un choque de dos cuerdas pesadas en dos. Hay tres momentos independientes, así que meter G_b en cualquiera de las cuatro patas da lo mismo. Eso pasa al residuo en q² = 0, luego q → 0. En el armónico de grado 2 el residuo es Q = Σ G_a† ⊗ G_a, por (R). Entonces:

    G_b G_a† = G_a† G_b     para todo a, b   (pata que entra = pata que sale; los G_a, independientes)

- Con a = b, cada G es normal. Todos conmutan entre sí y con sus adjuntos: se diagonalizan juntos. A cada cuerda v le toca una lista de tirones γ(v).
- Igualar las dos patas que salen da (γ_b(v) − γ_b(w)) ⟨γ(v), γ(w)⟩ = 0. **O la lista es la misma, o son perpendiculares.** Vale también entre masas distintas.
- Cada lista γ no nula es un mundo; girando la base, a cada uno le toca un gravitón. ∎

*La traza parcial de Astra está comprobada y es correcta: da la línea 2 directamente.* Las mezclas entre sectores quedan dentro. Si una simetría permuta mundos, el neutro es la suma de sus gravitones.

**Línea 3 (R16461), con las dos energías separadas.** Llamo a al número que pone M² = 0, y c/24 a la energía del anillo en calma. *No son lo mismo por definición.*

1. El conmutador local de T es igual en todas las longitudes, y no admite un número suelto en el término de peso 2 (lema 2, A y E). Así ∫T sobre el anillo es (2π/ℓ)(L₀ − c/24), sin nada que elegir.
2. H es suma de densidades. Una constante por trozo daría una energía ∝ ℓ, y la relatividad pide 1/ℓ. Luego la suma de los dos lados da a + ā = (c + c̄)/24.
3. El giro a lo largo de la cuerda también es suma de densidades, y vale cero porque no hay marca. La resta da a − ā = (c − c̄)/24. ∎

*Es R14882 con la resta añadida.* No usa el empujón ni que haya solo D − 2 vibraciones.

**Línea 5 (R16463): por qué 1/2 pasa y 1/3 no.** Si la unión suma siempre una carga s, el gravitón neutro lleva justo s. Su antipartícula lleva −s, y también es neutra: 2s = 0. El fermión de coste 1/2 solo tiene signo, y la unión lleva otro fermión: pasa. Un 3 de SU(3) tiene orden tres: cae.

## 2. El corazón: los demás costes

**R14881, coste 1/3 (R16462).** Todo lo que gira ±1 con peso 1/3 es un 3 o un 3̄; lo neutro por debajo de peso 1 no gira. *Si la unión tiene una trialidad definida, cae.* Si lleva 3 y 3̄ a la vez, la trialidad deja de ser simetría y **no cae por aquí**.

**El contraejemplo que para el camino (R16464).** En D = 4, cada lado con X¹, X², una posición Y y SU(2) de nivel K, unidos en diagonal. La vibración de giro 1 cuesta a = 2/(K + 2).

| K | coste | contenido | resto por poner | ¿gravitón único y neutro bajo el centro? | falta en la unión, con (M) |
|---:|---:|---:|---:|---|---:|
| **2** | **1/2** | **12** | 15/2 | sí | **0** |
| 3 | 2/5 | 48/5 | 24/5 | sí | 4/5 |
| 4 | 1/3 | 8 | 3 | sí | 4/3 |
| **7** | **2/9** | **16/3** | **0** | **sí** | **20/9** |

- K = 7 no necesita nada más (Y en un círculo de radio cualquiera, sin vibraciones sin masa de más). Todos los niveles pesados llenan giros, *por construcción*: (X¹, X², Y) es un vector, y SU(2) da grupos enteros. El código mira seis niveles en cada sector.
- *El mismo coste 1/3 vuelve con K = 4 en diagonal,* ahora con un gravitón neutro bajo el centro. **El hecho de Astra quita aquel ejemplo, no el coste.**
- *Qué es y qué no:* es un contraejemplo a «las líneas 1 a 5 bastan». No digo que esa cuerda sepa chocar; tiene taquión, como la de 26.
- Tampoco he encontrado nada, sin (M), que quite costes mayores que 1.

**Qué premisa falta.** *(M): el punto de unión es un campo local de peso definido, y una unión de cualquier longitud vale lo que diga la teoría de la superficie, con cada cuerda externa cambiada por un campo.* Con (M), el peso es 6 − 3A y el tirón pide 2 + A + m (R15246, R15083). De la tabla solo cuadra K = 2; en la familia queda además K = 6, con m = 2, que cae por otro motivo (R14948).

**¿Es (M) menor que (O)? No lo parece.** Cambiar una cuerda externa por un campo es lo que (O) dice de la corta; (M) lo pide de las tres y a cualquier longitud. Y aun con (M) queda la línea 7. *Premisa mayor que la que ahorra: R16465, argumento, no teorema.*

## 3. Las dos listas

| Premisa | Camino 1 | Camino 2, hasta la línea 5 | Camino 2, hasta 24 y 12 |
|---|---|---|---|
| Filas 1 a 5, 7, 9, 11, 12 | sí | sí | sí |
| (P), (R) | sí | sí | sí |
| (W), (S′), (J) | sí | sí, solo en la línea 3 | sí |
| **(O)** | **sí** | **no** | dentro de (M) |
| Lista de campos del lema 6 | sí | no | no |
| (M) | no | no | **sí** |
| Lazo completo, choques de cuatro, color | no | no | **sí** |

**Compartido:** la raíz entera, filas y cinco suposiciones. **Lo único que se evita es (O) y la lista del lema 6, y solo hasta la línea 5.**

## 4. Qué gana la ley

1. **Si cae (O), ya no cae todo el paso 1.** Quedan «contenido = 24 × coste» y «la gravedad tira igual». Caen los valores 24 y 12, y con ellos 26, 10 y «no 8».
2. **Propuesta para core-final, sin leer por nadie (R16466):** el lema 5 usa del lema 4 solo el tirón igual sobre cuerdas pesadas. La línea 1 lo da sin (O). *Entonces «la gravedad no lee un segundo giro» tampoco necesitaría (O).* El lema 4 sigue haciendo falta para el 6 y para las cuerdas sin masa.
3. La primera ecuación del lema 7 tiene así una segunda deducción. La segunda, 2a + k + κ = 2, no.

## 5. Límites y fuentes

- Orden más bajo, D ≥ 4. La línea 1 hereda de la regla blanda: polos simples y físicos, y fibra pesada completa, finita y de norma positiva. Pide que (P) se cumpla en alguna cuerda *con masa*; con una sin masa habría que pasar por un choque que la produzca, y no lo he escrito.
- La línea 5 supone que la conjugación invierte la carga de la superficie y que la unión lleva una sola.
- El programa comprueba la igualdad de las cuatro patas en siete casos pequeños, las trialidades y la tabla. *No comprueba la línea 3 ni que (M) contenga (O).*
- Las filas (M) y 7 usan resultados nuestros sin segundo lector de otro modelo.
- Conocido, *resúmenes abiertos*: varios gravitones no se mezclan, por campos ([hep-th/0007220](https://arxiv.org/abs/hep-th/0007220)) y por choques sin masa en D = 4 ([0705.4305](https://arxiv.org/abs/0705.4305)). La línea 1 es la versión con cuerdas pesadas. Hay caminos que parten de la amplitud ([2406.02665](https://arxiv.org/abs/2406.02665), [2201.11575](https://arxiv.org/abs/2201.11575)): suponen más sobre los choques, y en sus resúmenes no sale nuestra lista de lados.
- Ejecutado: el programa y `ruff` sobre él. Ni pytest ni Lean.

## 6. Registro propuesto

- **R16460** (heuristic): From the leading soft rule, (R) and positive norms, the first couplings of gravitons to heavy strings commute with each other and with their adjoints; each world has one graviton per hand, pulling every heavy string by the same number; no (O), Lemma 4 or crossing. The partial trace proposed by Astra is a corollary: some spin 2 is neutral under every exact symmetry of the joining
- **R16461** (heuristic): c = 24a on each side without the push: energy and turn along the string are integrals of densities whose local algebra does not know the length, and there is no mark; it uses Lemma 2 without step F
- **R16462** (symbolic): In R14881 every massless spin 2 has non-trivial triality, so it cannot pull if the joining has a definite triality; with 3 and 3bar together at the joint it is not excluded
- **R16463** (heuristic): If the joint carries one definite charge of a surface symmetry that conjugation inverts, that charge has order 1 or 2: the fermion of cost 1/2 passes, a triplet of SU(3) does not
- **R16464** (symbolic): Counterexample: three positions and SU(2) at level 7 on each side, joined diagonally, have cost 2/9, content 16/3, one graviton neutral under the centre and full turns at every heavy level; so R16460 to R16463 do not give 24 and 12, and cost 1/3 returns as level 4
- **R16465** (heuristic): What removes the other costs is the weight of the joint, 6 - 3A against 2 + A + m; the premise needed to read it, external strings as fields at any length, seems to contain (O)
- **R16466** (conjecture): Lemma 5 of core-final can use R16460 instead of Lemma 4, so that it would not need (O)
- **R16467** (heuristic): VERDICT: PARTLY. Content = 24 x cost and the equal pull have a road without (O), Lemmas 4, 6 and 7; the list of costs 1 and 1/2 does not

Dependencias: R16461 de R14882; R16462 de R14881 y R16460; R16463 de R16460; R16465 de R14940, R15083, R15246 y R16464; R16466 de R16460; R16467 de todas. Libres: R16468 a R16479.

## 7. Siguiente paso

Que Astra lea la línea 1 y R16466: *¿usa el lema 5 algo más del lema 4 que el tirón igual sobre cuerdas pesadas?* Si no, (O) queda solo en los lemas 4 y 6. **Mapa:** ninguna cuerda cambia de estado.
