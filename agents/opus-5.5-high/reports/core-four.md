**Decisión en 4D que cambia: el 3 sigue siendo una elección. Las tres familias observadas no lo apoyan. Hay cuerdas de D = 4 con tres familias del Modelo Estándar y cargas enteras hechas solo con medias vueltas y cuartos de vuelta. Conviene dejar de buscar la razón del 3 en el número de familias.**

# core-four: ¿separa el número de familias el 3 del 4?

> **Nota del 30 de diciembre de 2026, integración 85.** Aclarado R11262: en la red E6 salen 9, 12, 18 y 36 familias; 10 y 24, solo en A2 + A2 + A2 (R13789).

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11260 a R11271, solo propuestas. Rama `opus-5.5-high/core-four`. Un autor, sin revisar, a nivel árbol y con supersimetría. Programas: [core_four.py](../scripts/core_four.py) y [core_four_more.py](../scripts/core_four_more.py); salida en [core_four.txt](../data/core_four.txt), datos en [core_four.json](../data/core_four.json).

## 1. En una página

**La pregunta.** Se miden tres familias. Una cuerda con un giro de un tercio de vuelta reparte la materia en copias de tres en tres sobre su red más simétrica. ¿Es eso una señal de que la naturaleza usa el 3? El rival es el cuarto de vuelta, que usa solo el 2.

**Los pasos.** En cada uno añado un ingrediente y cuento familias. Trato los órdenes por igual.

1. **Un giro a la derecha y un elemento a la izquierda, sobre E8 × E8. Nada más.**
   - Orden 3: salen 9, 10, 12, 18, 24 o 36 familias.
   - Orden 4: salen 2, 4, 5, 6, 8, 10, 12 y más.
   - **Tres no sale con ninguno de los dos.** Aquí el 3 no gana al 4.
2. **Añado un desplazamiento de orden 2 que solo toca la izquierda.** Equivale a cambiar E8 × E8 por otra red izquierda.
   - Orden 3: aparecen tres familias.
   - Orden 4: **también aparecen tres familias.**
3. **Comparo con el orden 6 = 2 × 3.** El elemento exp(2πiY) solo da 6, 12, 18 o 24. Con un desplazamiento de orden 2 da siempre un número par. Con uno de orden 3 da tres (M48 y M49).

La regla para seguir: un ingrediente más parte los grupos de copias, y el tres aparece entre los trozos. Hace falta ese ingrediente en los tres órdenes.

**El contraejemplo, en una frase.** Giro (0, 1, 1, 2)/4 a la derecha, sobre una red izquierda con raíces E7 × E7 × SO(8) × SO(8), y un elemento de orden 4: tres quarks dobles sin ningún espejo, tres familias netas exactas, carga entera en todo estado sin color, color y fuerza débil separados. **Ningún 3 en la construcción.**

| | Qué |
|---|---|
| **Impuesto** | supercuerda a la derecha; un giro que solo actúa a la derecha; la red derecha; el elemento izquierdo; el desplazamiento extra (o la otra red izquierda); qué fuerzas son el color y la débil |
| **Observado** | tres familias; cargas enteras fuera de los quarks; quark y antiquark distintos |
| **Deducido** | los números de familias posibles, dentro de esas elecciones; que tres pide un ingrediente más en los órdenes 3 y 4, dentro de las listas de la sección 2 |
| **Contraejemplo** | la cuerda de orden 4 de la sección 3 tumba «tres familias pide un 3» |

**Respuesta.** *El número tres no selecciona el 3 ni favorece el 4: no selecciona nada.* Solo elimina una pareja concreta de red y giro: el orden 4 sobre D6, que da siempre pares (R11204).

**Lo primero que falla en el contraejemplo:** la hipercarga. Sale k_Y = 17/3 en lugar de 5/3, como en M48. Es un laboratorio, no un candidato.

## 2. Un solo elemento sobre E8 × E8

**Qué deja abierto la cuenta.** El número neto de copias de cada tipo de materia sale del lado derecho (R11203 a R11205):

| Orden | Red derecha | Copias por tipo | ¿Permite tres? |
|---|---|---|---|
| 3 | E6 | 3 | sí |
| 3 | A2 + A2 + A2 | 3 y 1 | sí |
| 4 | D6 | 2 | **no** |
| 4 | A3 + A3 | 2 y 1 | sí |
| 4 | D4 + A1 + A1 | 2 y 1 | sí |

El argumento deja sitio al tres en A3 + A3 y D4 + A1 + A1. Por eso hice la lista. Es corta y la recorrí entera.

- Elementos de un E8 con orden divisor de 4: 10. Con orden divisor de 3: 5.
- El elemento puede actuar también sobre la red de seis dimensiones, por la izquierda. En A3 + A3 está obligado a hacerlo para tener orden 4 exacto. Sin esa parte el orden sube a 8; lo cuento aparte.
- El ajuste de niveles deja las cuerdas de la tabla siguiente.

**Cómo leo el Modelo Estándar.** Si todo estado sin color de la cuerda, también con masa, tiene carga entera, la hipercarga queda atada a un vector W de la red izquierda. Su longitud al cuadrado solo puede ser 2, 4, 6… Con color y débil a nivel 1:

1. W² = 2 da k_Y = 5/3, y entonces SU(5) queda entero.
2. W² = 4 da k_Y = 17/3.

He mirado todos los W de esos dos casos. También W² = 4 con color, débil o ambos a nivel 2. «Tres familias» exige tres netas de los cinco tipos y nada más neto.

| Orden y red | Cuerdas | Familias posibles (sin contar 0) | Tres | Con color y débil en fuerzas distintas (nivel 1) |
|---|---|---|---|---|
| 3, E6 | 20 | 9, 12, 18, 36 | no | ninguna |
| 3, A2 + A2 + A2 | 20 | 9, 10, 12, 18, 24, 36 | no | ninguna |
| 4, D6 | 141 | 2, 4, 6, 8, 10, 12, 16, 24, 32, 48 | no | 2, 4, 8, 16, 32 |
| 4, A3 + A3 | 79 | 2, 4, 5, 6, 8, 10, 12, 14, 16, 18, 24 | no | 2, 4, 8, 10, 16 |
| 4, D4 + A1 + A1 | 208 | 2, 4, 5, 6, 8, 10, 12, 14, 16, 18, 24, 32, 48 | no | 2, 4, 8, 10, 16, 32 |
| 4 con orden 8, A3 + A3 | 31 | 4, 6, 8, 16, 32, 48 | no | 4, 8, 16, 32 |
| 6, (1, 1, 2)/6 en E6, nada sobre la red de seis | 64 | 2, 4, 6, 8, 10, 12, 18 | no | 2, 4, 6, 8, 12 |

*Numérico. En D6 y en orden 6 solo miré el nivel 1.* El 14 sale solo a nivel 2.

- **El orden 4 queda más cerca de tres que el orden 3.** No lo leo como un dato a su favor: es una propiedad de esta lista, no de la naturaleza.
- El orden 3 tiene aquí otro problema: nunca separa el color de la fuerza débil con familias. El orden 4 sí.
- **No tengo una demostración corta** de por qué falta el tres en A3 + A3 y D4 + A1 + A1. Es el resultado de la lista. El 5 sí aparece, así que no es una cuestión de pares.

## 3. El contraejemplo de orden 4

**Construcción.** Red derecha D4 + A1 + A1.

1. Giro (0, 1, 1, 2)/4 a la derecha.
2. A la izquierda, un elemento de orden 4 en cada E8 y otro sobre la red de seis. Etiquetas de Kac 000100000 y 101000000.
3. Un desplazamiento h de orden 2, solo a la izquierda. Con él, E8 × E8 × D4 × SU(2)² pasa a ser E7 × E7 × SO(8) × SO(8). Desde esa red basta una sola operación de orden 4.

**Qué sale.**

- Fuerzas: SU(6) × SU(5) × SU(3)² × SU(2) × SO(8) × U(1)⁴. Hay 392 estados netos de una mano.
- Ninguna U(1) anómala. Todas las anomalías cúbicas se cancelan (error 4 × 10⁻¹⁵).
- El color es uno de los SU(3). La fuerza débil es el SU(2) o parte del SU(6).

| Campo | Q | u | d | L o H_d | H_u | e |
|---|---|---|---|---|---|---|
| Familias | 3 | 3 | 3 | 3 | – | 3 |
| Pares de más | **0** | 9 | 15 | 15 (con los H) | los mismos 15 | 41 |

Además hay 127 singletes neutros, un par de dobletes de hipercarga 3/2 y un par de tripletes de carga 4/3.

- **Campos neutros con D = 0:** queda exactamente SU(3) × SU(2) × U(1)_Y y un SO(8) oculto. D = 0 está resuelto en las direcciones que conmutan. F = 0 no lo he mirado.

**No es un caso suelto.** Probé cinco puntos de partida de orden 4 con la condición de parar en el primer tres. Los cinco lo dan:

| Partida | Red izquierda con h (raíces) | Tres familias en | Q netos por sector |
|---|---|---|---|
| D4 + A1 + A1, n.º 22 | E7 × E7 × SO(8)² | color SU(3), débil SU(2) o SU(6) | 3 del sector girado una vez |
| D4 + A1 + A1, n.º 13 | E7 × E7 × SO(8)² | color SU(5), débil SU(3) o SU(5) | **2 + 1** |
| D4 + A1 + A1, n.º 95 | E7 × E8 × SO(8) × SU(2)³ | color SU(5), débil SU(3) | **2 + 1** |
| A3 + A3, n.º 52 | E7 × E8 × SO(10) × SU(2) | color SU(5), débil SU(3) | **2 + 1** |
| A3 + A3, n.º 17 | E7 × SO(16) × SU(4) × SU(2)³ | color SU(4), débil SU(2) | no calculado |

Un sexto punto de partida, A3 + A3 n.º 5, usado al probar el programa, no da tres con ninguno de sus 766 intentos. En los cuatro primeros casos hay una lectura en la que solo quedan las fuerzas del Modelo Estándar con carga. En el n.º 17 no.

**Un detalle que toca al paso 2 × 3.** El reparto «pareja y suelta» también sale con el orden 4. Los dos planos de un cuarto de vuelta dan la pareja y el sector girado da la suelta. **Tampoco esa huella distingue el 2 × 3.**

## 4. Lo que necesita el orden 3: M20 y M21

M20 y M21 tienen tres familias con un solo giro de orden 3. ¿Usan algo más? Sí, una cosa: **otra red izquierda**, la de Niemeier A5⁴D4 menos un A2, en lugar de E8 × E8 × E6. En E8 × E8 × E6 el color queda dentro de una fuerza mayor.

Tampoco tienen cargas enteras: llevan estados de carga 1/2. En su clase de 276 cuerdas sí hay tres familias con cargas enteras, con k_Y = 17/3 casi siempre (R9442). *Leído de `asym-planes`; no recalculado.*

Cambiar de red izquierda y añadir un desplazamiento solo izquierdo es lo mismo escrito de dos maneras. Lo compruebo con la misma receta del orden 4:

| Partida de orden 3 | Red con h de orden 2 (raíces) | Resultado |
|---|---|---|
| E6, n.º 10 | E7 × E7 × SO(14) | tres familias; color y débil en dos SU(7) distintos |
| A2 + A2 + A2, n.º 10 | E7 × E8 × SO(8) | tres familias; color y débil en dos SU(3) distintos |

En estas dos no he encontrado campos neutros con D = 0 que dejen solo el Modelo Estándar. Son la primera cuerda hallada en cada búsqueda, no la mejor. M20 sí llega a ese grupo.

## 5. Qué necesita cada orden

| Orden | Con un elemento sobre E8 × E8 | Ingrediente que basta para tres | Ejemplo | Primos usados |
|---|---|---|---|---|
| 3 | 9, 10, 12, 18, 24, 36 | otra red izquierda, o un h de orden 2 | M20, M21; sección 4 | 3, o 3 y 2 |
| **4** | 2, 4, 5, 6, 8, 10, 12… | **otra red izquierda, o un h de orden 2** | **sección 3** | **solo 2** |
| 6, con exp(2πiY) en los dos E8 | 6, 12, 18, 24 (R11009) | un h de orden 3 | M48, M49 | 2 y 3 |
| 6, con exp(2πiY) y h de orden 2 | – | no basta: 238 intentos, 88 contenidos, siempre par, de 2 a 18 | – | 2 y 3 |

**Lectura.** La cuenta de ingredientes empata entre 3 y 4: una red distinta en cada uno. El orden 6 con exp(2πiY) no necesita menos. La búsqueda publicada (1808.06622) da en la misma dirección, con giros en los dos lados y desplazamientos extra. No uso su recuento como prueba sobre la naturaleza.

## 6. Qué aporta a la ley 26 → 10 → 4

- El paso 3 pide que materia y antimateria sean distintas. Eso da D = 4 y un orden de 3 o más (`core-join`). **El número de familias no aprieta más.**
- El 3 de (1 + 3) sigue impuesto. Su candidato con mejor apoyo es otro: 2 × 3 como el primer orden que separa color y débil dentro de un E8 (R10885), y ese también es condicional.
- **Lo que lo cambiaría:** un hecho medido que no dependa de la red izquierda elegida. El número de familias depende de ella.

## 7. Correcciones y límites

**Correcciones**

- A `core-short`, sección 4: «Es el único hecho medido que he encontrado a favor del 3». Vale solo para comparar E6 con D6. Con las otras dos redes de orden 4 ya no queda nada a favor.
- Al encargo: «nada sobre la red de seis» no es posible en A3 + A3 con orden 4 exacto. El elemento tiene que actuar también ahí; si no, el orden es 8.
- A «el dos y una» como señal del giro (0, 1, 1, 2)/6: sale igual con (0, 1, 1, 2)/4.

**Límites**

- E8 × E8 es una elección. No he mirado Spin(32)/Z2 con un solo elemento. Las otras redes izquierdas solo las he tocado con un h de orden 2.
- Cargas enteras hasta k_Y = 17/3 a nivel 1, y W² = 4 a nivel 2. W² = 6 o más, no.
- En el orden 6 miré 64 de 1137 cuerdas, las que no actúan sobre la red de seis.
- Las cinco búsquedas con h pararon en el primer tres. No cuento cuántas hay.
- Un h de orden 3 sobre el orden 3 no dio ningún resultado en el tiempo puesto; no lo afirmo ni lo niego.
- D = 0 solo en las direcciones que conmutan. Sin F = 0, sin masas y sin fuerzas a baja energía.

**Comprobaciones**

- Las tablas derechas cumplen la transformación modular S en todos los casos (error menor de 10⁻¹²).
- Anomalía cúbica universal en todas las cuerdas con materia neta.
- Cinco de las siete listas repetidas con otro representante del elemento: mismo resultado, cuerda a cuerda.
- `ruff check` en los dos programas. Ni pytest ni Lean. Falta un segundo programa independiente para el contraejemplo.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11260 | One right-only turn (1,1,2)/4 on A3 + A3 or D4 + A1 + A1 with one order-four element on E8 x E8 never gives three families with whole charges (levels 1 and 2, W^2 up to 4): complete lists of 79 and 208 strings | numerical, complete list |
| R11261 | The lift of order eight on A3 + A3 (nothing on the left six-dimensional lattice) does not give three either: 31 strings | numerical, complete list |
| R11262 | One right-only turn (1,1,1)/3 with one order-three element on E8 x E8 gives 9, 10, 12, 18, 24 or 36 whole-charge families, never three, on E6 and on A2 + A2 + A2 (20 strings each) | numerical, complete list |
| R11263 | COUNTEREXAMPLE: an order-four turn on D4 + A1 + A1 with left roots E7 x E7 x SO(8) x SO(8) has exactly three net families, three quark doublets and no mirror doublet, whole charges, separate colour and weak forces and no anomalous U(1); only the prime 2 is used; k_Y = 17/3 | numerical, one program |
| R11264 | In that string neutral fields with D = 0 along the commuting directions leave SU(3) x SU(2) x U(1)_Y and a hidden SO(8) | numerical |
| R11265 | Five of six order-four starting points on A3 + A3 and D4 + A1 + A1 give three families after one left-only shift of order two | numerical, bounded search stopped at the first hit |
| R11266 | The pattern two plus one of quark doublets also appears with (1,1,2)/4: two from the planes turned by a quarter and one from the twisted sector | numerical, three strings |
| R11267 | Order three also needs one more ingredient than E8 x E8: a left shift of order two gives three families on E6 and on A2 + A2 + A2; M20 and M21 use another left lattice | numerical; M20 and M21 read from R9442 to R9452 |
| R11268 | exp(2 pi i Y) in both E8 with one left shift of order two gives only even numbers of whole-charge families at level 1 (238 cases, 88 contents); three needs a shift of order three there (M48, M49) | numerical, all shifts of order two up to the Weyl group |
| R11269 | (1,1,2)/6 on E6 with nothing on the left six-dimensional lattice: 64 strings, families 2 to 18, never three at level 1 | numerical, part of 1137 |
| R11270 | The net right-hand tables of the turns of orders 3, 4 and 6 are covariant under S, including the order-eight lift on A3 + A3 | numerical, error below 1e-12 |
| R11271 | The observed number of families selects neither order three nor order four; the only pair it excludes is order four on D6 | verdict from R11204 and R11260 to R11267 |

R11272 a R11279 quedan libres.

**Siguiente paso.** Dejar el número de familias como argumento del 3. Queda una sola vía con apoyo en algo medido: color y fuerza débil separados. Pregunta concreta: en el contraejemplo de orden 4 están separados sin ningún 3. ¿Qué hecho medido sobre las fuerzas exige entonces el 2 × 3, si es que alguno lo exige? Antes conviene que otro programa reconstruya el contraejemplo desde la red E7 × E7 × SO(8)².

**Mapa.** Cuerda de orden 4 sobre E7 × E7 × SO(8)² (D411-4 n.º 22 con h): **control**, contraejemplo a «tres familias pide un 3»; k_Y = 17/3 la aparta como modelo. M20, M21, M48 y M49: sin cambio.

## Nota al integrar (29 de diciembre, integración 65)

**Alcance.** «Tres familias no seleccionan el 3» vale para un giro solo a la derecha con supersimetría. En la clase de `core-chain`, un número neto impar sí separa el tercio de la media vuelta, sin líneas o con cinco como mucho (R11488).
