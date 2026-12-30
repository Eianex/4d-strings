**Decisión en 4D que cambia: R8501 queda confirmada por una demostración independiente, con dos precisiones. Podemos escribir sin «si R8501 es cierta» que M56, con el par 289 + 297 encendido a solas, abre una quinta dirección, a nivel árbol y con supersimetría exacta. «Seis direcciones pequeñas» necesita una causa que la ley no da: sigue IMPUESTO.**

**Lo que falla primero: la palabra «círculo». Lo que se abre es un segmento con dos extremos. Por eso la quinta dirección no destruye la mano de los quarks: una familia vive en todo el segmento y las otras dos solo en los extremos. La observación de quarks zurdos no prohíbe abrirla.**

# core-open: revisión de R8501

> **Nota del 30 de diciembre de 2026, integración 78.** La demostración general no cubría a M1. `core-m1open` la amplía a cuerdas divididas por un intercambio (R12920).

> **Nota del 30 de diciembre de 2026, integración 76.** Se afina el §5: hay una familia en **cada** extremo, 1 + 1 + 1 (R12620, R12621, `core-ends`).

> **Nota del 30 de diciembre de 2026, integración 75.** Registrado como R12600 a R12611. Las tres órdenes repetidas al integrar dan la misma salida. R12604 entra como `symbolic` y R12611 como `conjecture`: es una pregunta abierta.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12600 a R12611, solo propuestas. Rama `opus-5.5-high/core-open`. Leí el enunciado, hice mi demostración y después leí la de `origin-7`. El revisor es de la misma línea y el mismo modelo que el autor: no es una revisión externa. Nivel árbol y supersimetría exacta. Programa: [core_open.py](../scripts/core_open.py), tres órdenes, 15 segundos en total; salida en [core_open.txt](../data/core_open.txt).

## 1. Una página para el propietario

**La pregunta.** M56 tiene dos campos de carga opuesta, el 289 y el 297. Decíamos que encenderlos juntos es dar tamaño a una quinta dirección. Todo se apoyaba en una regla nuestra que nadie había revisado. ¿Es cierta?

**La respuesta, por pasos.**

1. **Una vuelta y un espejo pueden ser lo mismo.** Toma un círculo del tamaño de la cuerda. Ahí hay tres corrientes, como los tres ejes de una esfera. Media vuelta alrededor del eje 3 cambia el signo del eje 1. Quien mire el eje 3 ve una vuelta. Quien mire el eje 1 ve un espejo. *Es la misma operación.*
2. **Encender el par elige el eje 1.** El par es una corriente del eje 1 por una coordenada de la derecha. Eso es, letra por letra, el tamaño de un círculo escrito en otros ejes.
3. **Un círculo con espejo es un segmento.** El punto x y el punto −x son el mismo. Quedan dos extremos.
4. **¿Puede crecer sin fin?** Hace falta una partícula cuya masa baje a cero. Su longitud izquierda menos su longitud derecha es un número entero que no cambia nunca. Para que las dos lleguen a cero, ese entero ha de ser cero:

        2 · a² = 2 · (b² − b·c + c²)

   Con a = 1, b = 1, c = 0 sale 2 = 2. **Se abre.** Si a la derecha hubiera un 4 en vez del 2, no habría solución y el tamaño estaría acotado.
5. **La torre.** Si a = 1 sirve, sirven a = 2, 3, 4… Las masas son m, 2m, 3m, 4m… Al doblar el tamaño, m se divide por 2. *Una escalera de partículas cuyo peldaño baja a cero es una dimensión nueva.*

**Lo que sale en M56 cuando el par crece.**

| | Dónde vive | ¿Tiene escalera? |
|---|---|---|
| Gravedad, color, fuerza débil, hipercarga | todo el segmento | sí |
| Una familia entera: Q, u, d, L, e | todo el segmento | sí |
| Las otras dos familias | los extremos | no |
| 14 parejas de campos y 3 portadores de fuerzas ocultas | se vuelven pesadas con el par | – |

**La prueba que podía fallar.** Si el par es el tamaño de una dirección, todo campo de carga 1 a lo largo de él debe volverse pesado, y ninguno de carga 1/2 puede hacerlo. Hay 30 campos de carga 1: 2 se los comen las fuerzas rotas y quedan 28 = 2 × 14. Las 14 parejas existen, sin que sobre ni falte ninguna. *`core-push` había calculado sus acoplos sin pensar en esto: todos valen lo mismo, como debe ser.*

**Con los demás valores encendidos.** 25 de los 28 siguen siendo ligeros a cualquier tamaño y equilibran por sí solos las cargas. Lo demás no está demostrado: los otros términos dependen del tamaño y no sabemos cómo.

**Qué añade a la ley 26 → 10 → 4.** La cuenta no cambia: 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4. Se confirma lo que la ley *no* dice. Ella cuenta las direcciones quietas en el punto de partida. No impide que las otras crezcan después.

| Enunciado | Tipo | Confianza |
|---|---|---|
| M56, su giro, supersimetría exacta, cuerda débil | **IMPUESTO** | – |
| Encender el par, y nada más | **IMPUESTO** | – |
| Quarks de una mano; color y fuerza débil enteros | **OBSERVADO** | – |
| Solo cuatro dimensiones grandes | **OBSERVADO** | – |
| Encender el par es dar tamaño a un segmento | **DEDUCIDO** | *demostrado a mano; comprobado campo a campo* |
| Puede crecer sin fin y llega a D = 5 | **DEDUCIDO** | *demostrado, a nivel árbol* |
| Una familia en el segmento y dos en los extremos | **DEDUCIDO** | *enteros exactos* |
| Sigue abierta en el punto de trabajo | **PROBABLE** | *argumento físico y números de `core-stop`* |
| Dos grandes y seis no | **IMPUESTO** | – |

## 2. Dos ejemplos donde se conocen los dos lados (R12600)

**Círculo en su tamaño propio.** Las corrientes son J₁, J₂, J₃ a cada lado. El operador que cambia el tamaño es J₃ · J̄₃, o, con otros ejes, J₁ · J̄₁. Tras dividir por la media vuelta del eje 3 queda J₁ · J̄₁ pero no J₁ solo: es la situación de un campo girado. Comprobaciones, 24 niveles:

- Media vuelta: suma de (−1)ⁿ q^(n²) ÷ ∏(1 − qⁿ). Espejo: 1 ÷ ∏(1 + qⁿ). *Son la misma serie.*
- Estados de carga 1/4 + n: sus energías empiezan en 1/16 y 9/16. *Son los de los extremos de un segmento.*

**Plano hexagonal girado un tercio.** Con SU(3), un tercio de vuelta en sus dos cargas da la misma serie que rotar el plano: 1 ÷ ∏(1 + qⁿ + q²ⁿ). El trío p₁ + p₂ + p₃ = 0 es la coordenada compleja del plano nuevo. Lo que se abre es un plano dividido por un tercio de vuelta. Su torre tiene masas² 1, 3, 4, 7, 9… con 6, 6, 6, 12, 6… estados; tras dividir, 2, 2, 2, 4, 2…

## 3. La demostración general (R12601 a R12604)

*A mano. Vale para una clase, con la izquierda sin girar y el giro derecho equivalente a una traslación (índice 1).*

1. **Una sola red.** Con índice 1, el giro derecho es una rotación interna. En los ejes adecuados toda la cuerda es una red Γ de vectores (p; x), izquierda y derecha. En M56 lo comprobé: p·p′ − x·x′ es entero para todas las parejas de los 310 campos.
2. **La cuerda madre.** Sean (pᵢ; x) los campos de la clase. Quédate con los vectores de Γ que tienen producto entero con (p₁; 0), y añade (p₁; 0). El resultado Γ′ es otra red consistente: (p₁; 0) mide 2 y sus productos son enteros. Contiene todos los (pᵢ; 0), porque (pᵢ − p₁; 0) ya estaba. Contiene también (0; x): un fermión derecho libre y, por la supercorriente, su coordenada libre Y.
3. **La vuelta atrás.** Γ es Γ′ dividida por un giro de orden N, el menor número con (N·p₁; 0) en Γ. Si un conjunto de n campos suma cero, N divide a n. *Un par da N = 2; un trío, N = 3.* Ese giro actúa a la vez sobre las corrientes de la clase y sobre Y.
4. **El campo encendido es un tamaño de Γ′.** D = 0 dice que la corriente J de la clase conmuta con su conjugada. Entonces J se puede llevar a los ejes de carga de Γ′, y J · ∂Y cambia el tamaño de un toro. Es invariante bajo el giro de orden N. Por eso es exacto a todo orden en campos de esa clase, a nivel árbol, y F no lo frena.
5. **El final.** Sea V la red de las direcciones izquierdas que conmutan y el plano derecho, con longitud izquierda² − derecha².
   - *Suficiente.* Si n en V tiene longitud cero, sus múltiplos k·n existen todos. Al crecer hacia n, m_k = k · m₁ y m₁ → 0.
   - *Necesario.* Un estado de la torre pide que las dos longitudes vayan a cero. Su diferencia es un número fijo de una lista discreta. Si no es cero, no pueden bajar las dos.
6. **Cuántas.** Tantas dimensiones como vectores nulos independientes y ortogonales. Una corriente compleja de nivel k contra un plano de orden 3: k = b² − b·c + c². *Es la fórmula de R8501.*

**Las hipótesis, una a una.**

| Hipótesis | ¿Hace falta? |
|---|---|
| Índice 1 | **Sí**, para esta prueba. Si falla, no hay veredicto |
| Una sola clase | **Sí.** Con dos clases las corrientes derechas pueden no conmutar |
| Direcciones que conmutan a la izquierda | **Sí**; es D = 0 de todo el grupo, no solo las sumas de cargas |
| Direcciones que conmutan a la derecha | Sale gratis: Y es libre |
| Vector nulo entero | **Sí.** Conmutar no basta: sin él hay tamaño, pero acotado |
| Supersimetría exacta | Para que no aparezca energía con lazos. A nivel árbol la dirección es exacta sin ella |
| Los demás campos apagados | **Sí.** Faltaba decirlo en R8501 |
| Izquierda sin girar | **Lo uso yo.** En M56, M51 y M60 se cumple. En M1 no: ver §7 |

**Veredicto: R8501, CONFIRMADA.** Dos precisiones para su texto: *lo que se abre es un círculo o plano dividido por el giro de orden N, no un círculo o plano liso*, y *con los demás campos apagados*.

## 4. M56, el par 289 + 297 (R12605 a R12608)

**Es un segmento.** La carga a lo largo de p de los 310 campos solo toma los valores 0, ±1/2, ±1 y ±2. Dos veces esa carga es siempre entera, y (p; 0) no es una fuerza de la lista: N = 2.

**El plano derecho.** Las cinco raíces de la clase hacen en D₄ un giro con polinomio (x + 1)² (x² − x + 1). Los puntos de la red en su plano miden 2, 6, 8, 14… = 2 × (1, 3, 4, 7…). Es el hexágono de nivel 1. El vector nulo más corto es 2 = 2.

**Por qué solo una dimensión.** Sobra una coordenada derecha, sin pareja a la izquierda. El espejo también la invierte.

**Quién se queda ligero.** Exacto a cualquier tamaño, con lo demás apagado:

| Carga a lo largo de p | Campos | Qué les pasa |
|---|---:|---|
| 0 | 130 | sin masa, en el segmento |
| ±1/2 | 148 | sin masa, en los extremos |
| ±1 | 30 | 28 forman 14 parejas pesadas (5 por el 289, 9 por el 297); 2 comidos |
| ±2 | 2 | el propio par: el tamaño y un campo comido por la fuerza de p |

La suma de las demás cargas de los 30 campos es cero: su salida no deja anomalías. *Si R8501 fuera falsa no había motivo para ninguna de estas igualdades.*

**La torre.** Llamo «crecer G veces» a dividir por G la longitud del vector nulo. Entonces m_k = k · (2/√α′) ÷ G.

- Los peldaños de pura dirección, k·n, no llevan ninguna carga de las que quedan, ni las nuestras. Vistos desde el punto inicial son mezclas de cargas 0, ±p, ±2p… hasta ±k·p.
- Cada campo del segmento repite su carga en cada peldaño. En D = 5 hay rango 21, 48 portadores con carga (40 que ya estaban y 8 que el espejo ocultaba) y 122 multipletes de materia de dos manos. **Cada peldaño tiene 8 × (3 + 21 + 48 + 122) = 1552 estados.** Hay un gravitón, copias de los 8 gluones y de los W, y una familia pesada con las dos manos.
- Los 148 campos de los extremos no tienen escalera.

*Límite:* cuento los peldaños enteros. No he buscado estados que solo aparezcan en peldaños intermedios, a 1/2.

## 5. La mano de los quarks (R12609)

Un círculo liso da a cada carga las dos manos. El segmento no: en el espejo una de las dos cambia de signo y se queda sin onda uniforme. Contando copias menos espejos en M56:

| | Q | u | d | L | e |
|---|---:|---:|---:|---:|---:|
| Segmento (carga 0) | 1 | 1 | 2 − 1 | 3 − 2 | 1 |
| Extremos (carga ±1/2) | 2 | 2 | 4 − 2 | 4 − 2 | 2 |
| Pesados (carga ±1) | 0 | 0 | 0 | 1 − 1 | 0 |

**Una familia entera en el segmento y dos en los extremos.** Son la copia suelta y las dos copias iguales que `core-check56` ya había visto. **La mano no prohíbe abrir la dirección: solo le da forma.** Lo que dice que no es grande es otra cosa: no vemos copias pesadas de los gluones ni de una familia. *No he decidido en cuál de los dos extremos está cada campo.* El término más corto de masa para un quark up usa el Q del segmento, y el u y el Higgs de los extremos.

## 6. Con los demás valores del punto de trabajo (R12610)

- **Demostrado, solo con cargas:** de los 28 valores, 11 viven en el segmento, 14 en los extremos, 2 son el par y 1 (el 110) se hace pesado. Los 25 que quedan resuelven D = 0 de las otras 21 cargas, con el término anómalo.
- **Demostrado, a tres campos:** con el par a solas, 110 y 186 forman una pareja pesada; 75 y 161, otra; 93 y 197, otra. Un campo pesado se recoloca y no impone condición al tamaño. *Es la causa de que el «freno» 110 · 289 no frene.*
- **Numérico, de `core-stop`:** hay solución de D = 0 de todo el grupo oculto y F = 0 hasta cuatro campos a todos los tamaños probados, y el 110 tiende a cero. Fiable hasta 1,5 veces. No lo he repetido.
- **Heurístico:** que la dirección siga libre a todo orden. Los demás coeficientes de W son funciones del tamaño que no conocemos. Con F = 0 en un tamaño no se sigue F = 0 en otro.
- **Heurístico:** que el final sea D = 5 suave. El segmento tendría valores encendidos dentro y en los extremos, y el término anómalo podría curvarlo.

**Por tanto R8501 no prueba que el punto de trabajo se abra.** Prueba que la cuerda tiene la salida y que la salida no la cierran ni las cargas ni los pares pesados.

## 7. Correcciones

- **R8501:** añadir «dividido por el giro de orden N» y «con los demás campos apagados».
- **`core-close`, R12367 y R12373:** «el par sigue libre hasta ocho campos» es más fuerte cuando el par está solo: libre a todo orden, a nivel árbol. Con los 17 valores encendidos sigue valiendo solo lo que dice.
- **`core-close` §8:** «no he construido la cuerda del final». Ahora están su rango, sus 48 portadores y sus 122 multipletes; no su lista de cargas ordenada en grupos.
- **`core-stop` §1:** «un segmento, no un círculo» era un argumento a partir de la mano. Ahora sale de la red.
- **`core-hold`, M1:** aplica R8501 a una cuerda que gira también la izquierda. Mi prueba no la cubre: allí las mitades izquierdas no son ondas puras. Creo que se extiende, porque la mitad derecha libre obliga a que la izquierda sea una corriente, pero no lo he comprobado. **«M1 se abre a D = 6» baja a probable.** M51 y M60 cumplen las hipótesis, clase a clase.

## 8. Límites

- Mismo modelo que el autor de R8501. No abrí referencias; las identidades del §2 son conocidas y van comprobadas por programa. No digo que nada sea nuevo.
- Nivel árbol. Nada dice si la dirección *quiere* crecer: eso es `core-push`.
- La red de M56 se ha comprobado con los 310 campos sin masa y los 42 portadores con carga, no con una base completa.
- Conjuntos que mezclan clases: sin decidir.
- **Ejecutado:** las tres órdenes de `core_open.py` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12600 | On SU(2) level 1 the half turn of one axis is the reflection of another, and on SU(3) level 1 the third of a turn of the charges is the rotation of a plane: equal series through 24 levels; charges 1/4 + n are the ends of a segment | symbolic + numerical |
| R12601 | For index 1 and an unturned left side, a string with a zero-charge class (p_i; x) is the quotient by Z_N of a string that contains (p_i; 0) and (0; x); N divides the number of fields of every set of zero charge | symbolic, by hand |
| R12602 | Switching on that class with D = 0 of the whole group is a torus modulus of the parent, invariant under Z_N: exact at tree level to all orders in the fields of the class | symbolic, by hand |
| R12603 | The size is unbounded iff the lattice of commuting left directions and the right plane has a null vector: its multiples are the tower m_k = k m_1 with m_1 to zero, and without it the difference of lengths keeps every state heavy | symbolic, by hand |
| R12604 | R8501 is confirmed with two additions: the new direction is a circle or plane divided by Z_N, and the other fields are off | verdict |
| R12605 | M56, pair 289 + 297: N = 2, right plane of level 1 inside D4, the direction is a segment, D = 5 | symbolic + numerical, exact |
| R12606 | With that pair on, the 30 fields of charge 1 are 14 massive pairs and 2 eaten ones, with zero sum of the other charges; the 278 fields of charge 0 and 1/2 stay massless at every size | numerical, exact; other fields off |
| R12607 | D = 5 end: rank 21, 48 charged carriers, 122 matter multiplets | numerical, exact |
| R12608 | Each whole step of the tower has 1552 states, and the steps of pure motion carry no remaining charge | symbolic + numerical; half steps not searched |
| R12609 | One net family of M56 lives in the segment and two at its ends: handedness shapes the fifth direction and does not forbid it | numerical, exact |
| R12610 | At the 28-value point 25 values stay massless at any size and solve D = 0 for the other 21 charges; F = 0 at all sizes and the smooth D = 5 end are heuristic | numerical (charges) + heuristic |
| R12611 | R8501 is not shown for strings with a turned left side such as M1 | open |

R12612 a R12619 quedan libres. **Mapa.** M56: **candidata**, sin cambio. M1: **abierta**, sin cambio; nota: su apertura a D = 6 es probable, no demostrada.

## 10. Siguiente paso

Una cuenta corta sobre M1: tomar el trío 186 + 187 + 189 y ver si los productos de sus mitades izquierdas son corrientes de orden 3, sin suponer ondas puras. Eso decide si R12611 se cierra. *Para «seis pequeñas» no hace falta revisar más R8501: hace falta una causa.*
