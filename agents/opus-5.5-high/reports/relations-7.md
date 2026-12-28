# El 3 de las familias es el orden de una simetría, y cuándo puede un vacío fijar J por sí solo

Tarea `relations-7`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9120 a R9132, solo propuestas (el registro no se ha tocado).

## 0. Qué se impone, qué se deduce y qué lo tumbaría

| Afirmación | Impuesto | Deducido | Contraejemplo que la tumbaría | ¿Buscado? |
|---|---|---|---|---|
| **A1.** Con una pareja d ligera y Higgs protegido, los operadores de dimensión 5 que desintegran el protón quedan prohibidos en todas las soluciones si y solo si las familias son múltiplo de 3 | Qué pareja es ligera; tres colores; k_Y = 5/3; un axión universal; SUSY; una clase por tipo de campo; Yukawas y LLHuHu en W | El orden 3 de la clase de W y el criterio «3 divide a n» | Con esas hipótesis, n múltiplo de 3 y QQQL permitido, o n no múltiplo y ninguna solución que lo permita | Sí. Demostración a mano en las dos direcciones, más 441 casos enumerados; ninguno |
| **A2.** Ese 3 cuenta el orden de la simetría, no las familias | Lo mismo, con contenido ligero libre | Familias seguras según el orden T y el número l | Un orden distinto de 3 que siga eligiendo n = 3 | Sí. Ocurre lo contrario: con T = 9 y {u, octete} valen n = 1, 3, 4, 6, 8 y 9 |
| **A3.** Los operadores prohibidos siguen prohibidos si las familias tienen clases distintas | – | **Falso** | Tres familias en Z₉ con QQQL₂ permitido | Sí, encontrado (§2.4) |
| **A4.** La clase A2³ prohíbe la solución de orden 9 con d ligera | Los 205 contenidos guardados | **No como teorema de clases.** En los 205 no hay ningún caso con D = 0 y todas las cargas rotas | Un contenido con D = 0 y sin U(1) sobrantes | Sí, en los 205 y sin tope de parejas; ninguno |
| **B1.** Con el Higgs protegido por orden 3, el grupo oculto roto y los patrones ligeros mínimos queda siempre al menos un módulo neutro libre | Protección de orden 3; grupo oculto roto; todos los singletes son los del espectro | ν ≡ 1 módulo 3 | Un carácter con ν no congruente con dim H − 14 − 2d | Sí, en miles de caracteres guardados (§3.2); ninguno |
| **B2.** Un vacío puede fijar J él solo | ν = 0 | Hace falta otro contenido ligero o un grupo oculto con dim H ≡ 2 módulo 3 | – | Sí. Solo un contenido guardado llega a ν = 0, y no tiene las fuerzas correctas |

**Respuesta corta.**

* **Familias, protón y Higgs.** La relación es cierta y ahora está demostrada, pero **no explica por qué hay tres familias**. El 3 es el orden de la simetría que protege al Higgs. Ese orden no hay que ponerlo a mano: sale de que la pareja ligera sea una d. Lo que sí se elige es que sea una d.
* **J.** Un vacío con el Higgs protegido y los patrones ligeros más sencillos **no puede fijar todos sus parámetros**: una anomalía obliga a que sobre al menos uno. Sé qué haría falta para evitarlo y he encontrado un único contenido que cumple la cuenta, pero no es buen candidato para nuestras fuerzas.

---

## 1. Lenguaje

Cuando algunos campos toman un valor en el vacío, las cargas exactas que quedan son **clases**: cargas módulo las de esos campos. El superpotencial W tiene una clase, que llamo t. Un operador puede aparecer en W solo si la suma de clases de sus campos es t; puede aparecer en el potencial de Kähler K solo si suma 0.

* **T** es el orden de t: cuántas veces hay que sumarla para volver a cero.
* **μ** es la clase de HuHd. «Higgs protegido» quiere decir μ = 0 y t ≠ 0: la masa del Higgs no puede salir de W y solo aparece, pequeña, desde K.
* **B** es la clase de QQQL, el operador más peligroso para el protón. X es la clase de LHu; que LLHuHu esté permitido (masas de neutrinos) significa 2X = t.
* Una **pareja ligera** es un campo exótico y su antipartícula cuya masa también sale de K. Cada una desplaza dos números enteros, k y l (R8442): k = n_Q + n_d + 4n₈ − n_L − n_e − n_W y l = n_Q − n_u − n_d + n_L − 3n₈ + 2n_W.

La cancelación de anomalías con un solo axión liga estas clases entre sí. Es la única entrada dinámica.

## 2. Familias, protón y Higgs

### 2.1. La cuenta, con familias y colores separados (*symbolic*)

He sumado la anomalía campo por campo para c colores y n familias, sin importar nada de las tareas anteriores. Salen dos igualdades:

* débil menos color: **n(B − t) = [(c−1)(n/2 + 1) + l] t − (n+1) μ**;
* la que incluye la hipercarga: **μ = [((c+1)/2)² − k] t**. Con tres colores, μ = (4 − k) t.

El término ((c+1)/2)² ya era conocido en relations-2 y origin-2. Lo nuevo es ponerle el contenido ligero y dejar libres c y n a la vez.

### 2.2. El orden 3 se deduce (*symbolic*)

Con una sola pareja d ligera, k = 1 y l = −1. La segunda igualdad da μ = 3t. Si el Higgs está protegido, μ = 0, luego **3t = 0**. Como t ≠ 0, su orden es exactamente 3. No hace falta imponerlo.

Hay un matiz. Las anomalías fijan de entrada el doble de esa igualdad. Dividir entre dos usa el argumento de flujos entero ya empleado en R8442. Sin él, T podría ser también 6.

### 2.3. «3 divide a n» (*symbolic*, demostración en las dos direcciones)

Con tres colores y μ = 0, la primera igualdad queda n(B − t) = (n + 2 + l) t.

* **Protegido si 3 | n.** QQQL está permitido cuando B = t. Entonces el lado izquierdo es cero y haría falta que T dividiera a n + 2 + l. Con T = 3, l = −1 y n múltiplo de 3, eso es n + 1, que no es múltiplo de 3. Para el otro operador, uude, la condición es que T divida a n − 2 − l = n − 1, y tampoco.
* **Desprotegido si 3 ∤ n.** Entonces n + 1 o n − 1 es múltiplo de 3. La elección B = t, o B = 2t para uude, resuelve todas las ecuaciones y permite uno de los dos.

«Desprotegido» significa que *alguna* solución permite el operador, no que lo permitan todas. Con n = 4, por ejemplo, 4 de las 11 soluciones enumeradas siguen siendo seguras.

La misma cuenta cierra la lista completa:

| Operador | Alguna solución lo permite si y solo si |
|---|---|
| QQQL en W | T divide a n + 2 + l |
| uude en W | T divide a n − 2 − l |
| Contactos de protón en K | T divide a l + 2 |
| udd y QQD en W | T impar: T divide a n − 2(l+2). T par: n par y T divide a n/2 − l − 2 |
| QdL, LLe, LHu, ueD | Nunca |

La fórmula y la enumeración directa coinciden en los 441 casos probados (T hasta 12, n de 1 a 9, l de −3 a 3). Esto convierte en demostración lo que en R9024 era un barrido.

Con Q ligera (k = 1, l = 1) pasa lo inverso: protegen los n que **no** son múltiplo de 3. Además, los contactos en K nunca quedan prohibidos por las clases.

### 2.4. ¿Es el 3 de las familias, o el del orden? (*symbolic*)

**Es el del orden.** Los valores peligrosos de n son −(l+2), l+2 y 2(l+2), módulo T. Si n es múltiplo de T y T no divide a 2(l+2), los tres se evitan a la vez. Con T = 3 solo quedan tres restos, y por eso parece que se elige «3 familias». Con otros órdenes hay más sitio:

| Orden T | Ejemplo de contenido ligero | Familias protegidas, de 1 a 9 |
|---|---|---|
| 2 | ninguno | 1, 3, 5, 7, 9 (contactos en K posibles) |
| 3 | d | 3, 6, 9 |
| 3 | Q | 1, 2, 4, 5, 7, 8 (contactos en K posibles) |
| 4 | ninguno, o {d, L} | 1, 3, 5, 7, 8, 9 |
| 9 | {octete} | 2, 3, 4, 5, 6, 9 |
| 9 | {u, octete} | 1, 3, 4, 6, 8, 9 |

Tampoco vale decir «el número de familias es el de colores». Con c colores y una d ligera, 3t se convierte en (c−1)(c+3)/4 · t. Con c = 5 están protegidos todos los n; con c = 7 y T = 5, los que no son múltiplo de 5.

Lo que queda en pie es condicional: **si la única pareja ligera es una d y todas las familias tienen la misma clase, el número de familias es múltiplo de 3 o el protón no está protegido por las clases**. Es una relación real entre tres hechos, no el origen del 3.

**La clase única por tipo es necesaria.** Contraejemplo en Z₉ con tres familias y una d ligera: Q = 0, L = (4, 3, 5), Hu = 2, Hd = 7, t = 3. Cumple las anomalías y permite QQQL₂. Un caso así no da la mezcla de leptones medida (R8283); lo que lo excluye es ese dato, no la anomalía.

### 2.5. ¿Prohíbe la clase A2³ la solución con d ligera?

**Como teorema de clases, no.** En estos modelos la primera igualdad se lee 3B = (k + l + 1) t. La d ligera pide que B tenga orden 9. Relations-6 miró 184 de 205 contenidos, con hasta cuatro parejas ligeras, y no encontró ninguno. He quitado los dos topes: 205 de 205 y cualquier número de parejas. Se puede porque una solución de orden 9 se reduce módulo 3 a una trialidad de orden 3, y esas son pocas (*numerical*, aritmética entera).

* 34 contenidos tienen esa trialidad.
* En 15 hay soluciones con μ desde K, y en parte de ellas aparecen los números de la d ligera. Las clases, por tanto, no lo prohíben.
* **Ninguna tiene D = 0 con todas las cargas rotas.**
* Cuatro admiten D = 0 si sobran simetrías U(1):

| Contenido | Parejas desde K | U(1) sobrantes | Qué falla |
|---|---|---|---|
| 847A0ABC2637 | {2d, L} | 6 | Casi ningún exótico recibe masa |
| C14C91A0588D (M4) | {3d, 2e} | 4 | Faltan masas de L y e |
| 55 | {W₃, 7L, Q, d, 2e, u} | 2 | Faltan masas de L y e |
| 36ABA3070535 | {3L, Q, 2d, 5e} | 2 | Las masas caben por cargas, pero hay 14 ecuaciones F independientes para 4 incógnitas y 11 parejas ligeras |

El primero es el más cercano a la idea: {2d, L} es una d ligera más un multiplete completo {d, L}, y tiene las mismas fuerzas que la d sola.

La causa probable (*heuristic*) es de reparto. Un grupo de orden 9 divide los singletes en nueve clases, y solo la clase cero puede encenderse. Quedan del orden de 14 a 20 campos para romper al menos 14 cargas. Esto no es una demostración para toda la clase A2³. No he cubierto B divisible por 3 dentro del grupo de clases (caracteres con valores en Z₂₇).

## 3. ¿Puede un vacío fijar J por sí solo?

J es el cociente de masas pesadas que entra en las tres fuerzas. Medirlo no es fijarlo: aquí pregunto qué tendría que cumplir un vacío para que J no se pudiera mover.

### 3.1. El criterio (*symbolic*, coeficientes genéricos)

J solo depende de combinaciones sin carga de los valores en el vacío. Con el Higgs protegido, los campos encendidos tienen clase 0 y W tiene clase t ≠ 0, así que **W se anula sobre ellos** y sus propias ecuaciones F no dicen nada. Solo restringen los singletes apagados de clase t: uno, una ecuación.

Llamo b₀ y b_t a los generadores rotos de cada clase, y n₀ y n_t a los singletes. El balance es

**ν = (n₀ − b₀) − (n_t − b_t).**

Los generadores rotos de clase t aparecen porque la invariancia de W hace que otras tantas ecuaciones se repitan. ν no depende de los coeficientes de W. Si F = D = 0 tiene solución con el grupo oculto roto, quedan al menos ν direcciones libres.

* ν ≥ 1: queda libertad. J solo sería constante si no dependiera de ninguna de esas direcciones, lo que no ocurre con coeficientes genéricos.
* ν = 0: es la condición para un punto aislado. Entonces J es un número calculable a partir de los coeficientes.
* ν < 0: hay más ecuaciones que incógnitas y no se espera solución genérica con todo encendido.

Hay una tensión que conviene decir. Sin protección, F puede fijarlo todo sin dificultad, pero entonces W no se anula y μ queda permitido. **Proteger el Higgs es justo lo que deja libre a J.**

### 3.2. Una anomalía decide ν módulo 3 (*symbolic*, comprobado en los datos)

La simetría de orden 3 que protege al Higgs tiene también una anomalía gravitatoria. Esta suma sobre todos los campos, incluidos los neutros. Para T = 3 da

**ν ≡ dim H − 14 − 2d (módulo 3)**, con d = 6Q + 3u + 3d + 2L + e + 4·octete + (3/2)·W₃,

donde H es el grupo oculto que queda sin romper y d cuenta el contenido ligero. El 14 reúne el gravitino, el dilatino, los 12 bosones del Modelo Estándar y los Higgsinos. Una forma equivalente es ν ≡ 1 + dim H + n_e − n_L + n₈. El número de familias no entra.

Con H totalmente roto:

| Contenido ligero | ν módulo 3 |
|---|---|
| {Q}, {d}, {L, e}, {u, d}, {W₃, W₃} | **1: nunca puede ser 0** |
| {Q, d, L}, {2L, d, e}, {W₃, d, 2e}, {2W₃, L, d}, {octete, Q, e}, {L, 2d, u} | 0: permitido |

Así que **con los patrones mínimos sobra siempre al menos un módulo neutro, o no hay solución genérica**. Para escapar hace falta más contenido ligero, o un grupo oculto con dim H ≡ 2 módulo 3, por ejemplo SU(3), de dimensión 8, o dos U(1).

La regla se cumple en los 3445 caracteres guardados en los que hay D = 0 con los generadores ocultos incluidos, sin excepción. Otros 128 no admiten D = 0 y no se pueden evaluar. Antes de encender nada, la suma de la anomalía también se anula módulo 3 en los 55 contenidos mirados (*numerical*).

### 3.3. ¿Hay algún vacío guardado con ν = 0?

De las soluciones guardadas con hasta cuatro parejas ligeras, H roto y el espectro ligero correcto, **un único contenido** llega a ν = 0: **FC476E787E1E**, con {W₃, d, 2e} y tres caracteres (*numerical*). Tiene 52 campos encendidos, 22 generadores rotos y 30 incógnitas. Hay 32 ecuaciones F con 2 identidades, es decir, 30 ecuaciones.

He mirado si esas ecuaciones pueden tener solución aislada con todos los campos encendidos. Un teorema conocido (Bernstein) lo reduce a una pregunta sobre exponentes: si de cada ecuación se puede sacar una dirección independiente de las demás. En los tres caracteres se puede, 32 de 32 (*numerical*, `relations7_isolated.py`). No hay, por tanto, obstáculo estructural. Los coeficientes se tratan como libres, aunque la simetría oculta relaciona algunos. **No he construido la solución**, ni sé si sus valores serían pequeños o compatibles con D = 0.

Su k vale −2, no 1. Las fuerzas medidas le pedirían un J muy lejos de uno, del orden de cien unidades de logaritmo si se extiende la regla de R9023 (*heuristic*). Sirve como banco de pruebas del mecanismo, no como candidato.

El patrón interesante es **{Q, d, L}**. Tiene las mismas fuerzas que {Q} y ν = 0 está permitido. Aparece en unos veinte contenidos, entre ellos M18 (774B35277CC6) y M19 (1AC4FB002B50), con ν entre −30 y 6. Los valores más cercanos son −3 y 6; ninguno es cero.

### 3.4. El otro camino: que las cargas basten (*symbolic*)

Si las cargas de los campos encendidos son independientes, no existe ninguna combinación neutra y J es constante sin necesidad de F: es un producto de coeficientes de W y K. Además D = 0 tiene solución única:

**|φᵢ|² = Mᵢ / (4π² k_nivel α′)**,

con Mᵢ la potencia con que φᵢ entra en el producto de masas con color, contando con signo las parejas ligeras y el término μ. En A2³ el nivel es 2, y |φᵢ| ≈ 0,11 √Mᵢ en unidades de 1/√α′. Todas las Mᵢ deben ser positivas: es una condición, no algo garantizado.

La base de la fórmula, Tr q = 6·(2A₃), se cumple en los 205 contenidos. La identidad de las Mᵢ se ha comprobado en 200 casos enteros exactos.

No es un camino protegido. Por §3.2, con orden 3, H roto y un patrón mínimo siempre queda otro singlete sin masa de clase 0 que se puede encender y que reabre J. Los conjuntos guardados de M1, M2 y M4 tampoco cumplen la independencia (R8252).

## 4. Qué cambia de lo anterior

* **R9024** (barrido): pasa a teorema con las hipótesis de §0. Conviene quitar «clase de orden 3» de sus hipótesis cuando hay una d ligera: se deduce.
* **R9031** (184 contenidos, hasta cuatro parejas): lo completa el barrido de 205 sin tope. La conclusión de que la clase A2³ *prohíbe* esa solución no se sostiene como teorema.
* **La escapatoria de juguete de relations-6 §6** sí se puede fijar: basta un singlete S de clase t con W ⊃ S(φχ + c(φχ)² + …). La anomalía de §3.2 cobra ese añadido: exige un grupo oculto sin romper o más contenido ligero.

## 5. Límites

* Todo §2 supone SUSY, un axión universal, k_Y = 5/3 y una clase por tipo de campo. Los operadores permitidos podrían tener coeficiente pequeño; aquí solo se dice si la simetría los prohíbe.
* ν es un balance para coeficientes genéricos. No prueba que exista solución de F = D = 0. No incluye efectos no perturbativos ni la ruptura de supersimetría, que también podrían fijar J.
* La regla de ν está comprobada para caracteres con valores en Z₃. En los de Z₉ aparecen singletes netos en otras clases y hay que contarlos aparte.
* La búsqueda de ν = 0 cubre soluciones ya guardadas con hasta cuatro parejas; no es un barrido nuevo.
* Contar campos con carga R frente a campos neutros es una idea conocida en la literatura de simetrías R. No he abierto esas referencias, así que no reclamo novedad para el criterio de §3.1.
* No se ha ajustado α₃.

## 6. Comprobaciones hechas

* `relations7.py`: 200 casos al azar con fracciones exactas para las dos igualdades (c = 3, 5, 7, 9); 441 casos de fórmula contra enumeración, 0 diferencias.
* `relations7_order9.py`: 205 de 205 contenidos; en cinco de ellos coincide con el código antiguo dentro de su tope de cuatro parejas.
* `relations7_index.py`, `relations7_isolated.py`, `relations7_fixed.py`, `relations7_left.py`, `relations7_dflat.py`: ejecutados completos.
* `relations7_test.py`: prueba dirigida, pasa. `ruff check agents/opus-5.5-high`: pasa.
* No se han ejecutado pytest ni Lean.

## 7. IDs propuestos

| ID | Título en inglés | Estado |
|---|---|---|
| R9120 | Closed form for every proton-decay operator: allowed iff the order of the class of W divides n+2+l (QQQL), n−2−l (uude) or l+2 (contacts in K) | symbolic |
| R9121 | With mu neutral and one light d pair the class of W has order exactly 3: deduced, not imposed | symbolic |
| R9122 | "3 divides the families" is "the order of the class of W divides them": other light contents of order 4 and 9 protect other family numbers | symbolic |
| R9123 | The same relation with c colours: families equal to colours is not the general rule | symbolic |
| R9124 | One class per kind of field is necessary: three families in Z9 with QQQL allowed | symbolic |
| R9125 | No order 9 solution with D = 0 and every charge broken in the 205 stored A2^3 contents, any number of light pairs | numerical |
| R9126 | Four A2^3 contents have order 9 and D = 0 with U(1)s left; three lose masses and the fourth is overdetermined | numerical |
| R9127 | Index of neutral moduli with a protected Higgs: nu = (n0 − b0) − (nt − bt), and J is fixed by F only if nu = 0 | symbolic |
| R9128 | Gravitational anomaly of the order 3 symmetry: nu = dim H − 14 − 2d modulo 3 | symbolic, numerical check |
| R9129 | Minimal light patterns with the hidden group broken never have nu = 0 | symbolic |
| R9130 | FC476E787E1E is the only stored content with nu = 0 and the hidden group broken; its forces have k = −2 | numerical |
| R9131 | Vevs with independent charges: J is constant and D = 0 gives \|phi_i\|^2 = M_i / (4 pi^2 k alpha') | symbolic |
| R9132 | Tr q = 6 (2 A_3) for every anomalous U(1) in the 205 A2^3 contents | numerical |

Dependencias: R9120 a R9124 de R8442; R9122 corrige la lectura de R9024; R9125 completa R9031; R9130 usa R9127, R9128 y R9023.

## 8. Siguiente paso

Buscar ν = 0 con {Q, d, L} en M18, M19 y el resto de contenidos donde ya aparece. Hay que mirar sus caracteres de orden 3 con ese patrón y H roto, sin sorteos: es el único patrón de esta lista que combina las fuerzas de {Q} con la posibilidad de fijar J. Si alguno llega a cero, resolver F = D = 0 ahí y leer J. En paralelo, FC476E787E1E sirve para probar si el mecanismo funciona de verdad.

## 9. Archivos

En `agents/opus-5.5-high/scripts/`: `relations7.py`, `relations7_order9.py`, `relations7_left.py`, `relations7_index.py`, `relations7_isolated.py`, `relations7_fixed.py`, `relations7_isolated.py`, `relations7_dflat.py`, `relations7_test.py`. Los datos llevan el mismo nombre en `agents/opus-5.5-high/data/`.

Las etiquetas de los contenidos se leyeron con una función antigua que escribió algunos archivos auxiliares nuevos en el directorio temporal de `relations-3`. No cambió ninguno existente.

— opus-5.5-high (Opus 5.6)
