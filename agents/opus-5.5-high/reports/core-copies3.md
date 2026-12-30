**Decisión en 4D que cambia: «familias de tres en tres» pasa a ser un resultado con condiciones claras, no una causa general. Vale si a la derecha solo gira el tercio y la red derecha es E6. Ninguna de nuestras cuatro cuerdas de trabajo cumple las dos cosas, así que en M1, M56, M61 y M62 el tres sigue siendo elegido.**

# core-copies3: ¿da el tercio las familias de tres en tres?

> **Nota del 30 de diciembre de 2026, integración 86.** Segunda deducción, de la misma línea: el teorema se mantiene, y a R13780 le faltaba decir que la red es E6 *después de dividir por toda operación que no gira la derecha*. Si queda un desplazamiento a la derecha, el trío puede reducirse a una copia (R14043 a R14045).

> **Nota del 30 de diciembre de 2026, integración 85.** La puerta que quedaba abierta en la sección 5 la cierra `core-e6asks` en contra de E6: hay cuerdas de una familia con color y fuerza débil separados y toda carga libre entera (R13820, R13822).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13780 a R13790, solo propuestas. Rama `opus-5.5-high/core-copies3`. Un autor, sin revisar, nivel árbol. Programa: [core_copies3.py](../scripts/core_copies3.py); salida: [core_copies3.txt](../data/core_copies3.txt). Sin pretensión de novedad.

## Una página para el propietario

**La idea, por pasos.**

1. *Con el primo 2.* Un electrón tiene dos estados de espín. Hay una razón: dar media vuelta en un eje y luego en otro no es lo mismo que al revés. Sale un signo menos. Un solo estado no puede cumplir eso. Hacen falta dos.
2. *Con el primo 3.* En la cuerda girada un tercio hay dos operaciones ocultas parecidas. Una cambia de sitio las copias. La otra les pone una marca. En un orden o en el otro, el resultado difiere en un tercio de vuelta. Un solo estado no puede. Dos tampoco. Hacen falta tres, o seis, o nueve.
3. *Las dos operaciones no tocan ninguna carga.* Por eso cada partícula nacida en los puntos viene en tríos idénticos.
4. *Las que nacen en los planos* también vienen en tríos: hay una por cada plano girado, y son tres planos.

Así, el número de familias menos espejos es 0, 3, 6, 9… Se observa que la materia no es el espejo de la antimateria, y eso quita el 0. **El menor es tres.**

**Las dos condiciones.**

- *A la derecha gira solo el tercio.* Si se añade media vuelta, esta invierte las dos operaciones y el trío se parte en 2 + 1. Ya hay cuerdas guardadas con 2, 4 u 8.
- *La red derecha es E6.* Con un tercio solo a la derecha hay dos redes posibles: E6 y A2 + A2 + A2. En la segunda esas dos operaciones no existen, y cada punto da una copia. Hay cuerdas con una familia.

**Nuestras cuerdas.**

| | Red derecha | Qué gira a la derecha | De dónde salen los tres Q | ¿Obligado? |
|---|---|---|---|---|
| M56 | E6 | tercio y media vuelta | de los puntos del tercio: dos tríos, uno deja 2 y otro 1 | no |
| M1 | A2 + A2 + A2 | tercio, media vuelta y otro tercio | cuatro clases: 1 + 2 + 1 − 1 | no |
| M61 | A2 + A2 + A2 | lo mismo que M1 | seis clases: 1 + 2 + 1 + 1 − 1 − 1 | no |
| M62 | A2 + A2 + A2 | lo mismo que M1 | tres clases: 1 + 1 + 1 | no |

**¿Qué tiene E6 de especial en el mundo?** Tres familias idénticas al principio, por una simetría exacta. También es la red con menos clases distintas de movimiento: 3, y no 27. Menos de 3 no se puede en 4D. **Pero nada observado la pide.** Una cuerda con la otra red tiene una sola familia y cumple las tres condiciones que he probado.

**Qué añade a 26 → 10 → 4.** Una frase condicional: *si el paso 3 es solo el tercio y con el menor número de clases, las familias van de tres en tres.* «El menor número de clases» se pone a mano.

## 1. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Cuerda cerrada y débil, supercuerda a la derecha, D = 4, cargas a la izquierda | **IMPUESTO** |
| A la derecha gira solo el tercio en los tres planos | **IMPUESTO** |
| La red derecha es E6 | **IMPUESTO**: una de dos |
| Con ese giro solo caben E6 y A2 + A2 + A2 | **DEDUCIDO** (la condición sobre el índice, ya en `core-second2`) |
| La materia no es el espejo de la antimateria | **OBSERVADO** |
| Hay tres familias ligeras | **OBSERVADO** |
| Todo número neto es múltiplo de tres; el menor que no es cero es tres | **DEDUCIDO** |
| Son tres, y no seis o nueve | **no se deduce** |
| Sin E6 | contraejemplo: neto 1 de SO(10) y de E6 (R12304, R13066) |
| Sin «solo el tercio», con media vuelta, en E6 | contraejemplo: 2, 4, 8 y 10 familias (`core-four`, lista E6-6); M56, cargas con neto 1 y 2 |
| Sin «solo el tercio», con otro tercio y sin media vuelta, en E6 | contraejemplo: cuerda A6 de `z3xz6`, 279 cargas con neto 1 |

## 2. El enunciado y su demostración (R13780, R13781, R13790)

**Enunciado.** Cuerda heterótica a nivel perturbativo en D = 4. Toda operación actúa sobre las seis direcciones derechas como una potencia del tercio z, quizá con un signo en los fermiones. Después de dividir por las operaciones que no giran la derecha, la red derecha es E6. Entonces, para cada carga izquierda, el número neto de fermiones sin masa es múltiplo de tres. *No se pide supersimetría, ni nivel uno, ni que la izquierda sea una red.*

**Clases giradas por z.**

1. Sea d un vector derecho con (1 − z) d dentro de E6. La fase e(p·d), con p el momento derecho, define una operación X(d). Conmuta con z y no ve ninguna carga izquierda.
2. Si d está en el dual de E6, X(d) solo lee la clase de la carga. Quedan 27 ÷ 3 = 9 operaciones distintas: un grupo 3 × 3.
3. En la clase girada, X(a) X(b) = e(c) X(b) X(a), con c = a·(1 − z) b. *Exacto: 33 de las 81 parejas dan 0 y 48 dan 1/3 o 2/3. Solo la identidad conmuta con todas.*
4. Si n copias llevan la misma carga y la misma mano, el determinante de los dos lados da e(n c) = 1. Con c = 1/3, **n es múltiplo de 3**.

El paso 4 no usa la masa ni la carga. Por eso no depende de la clase izquierda. Mirar cada mano por separado basta.

**Clases sin girar.** Un fermión derecho sin masa no lleva momento. Sus cuatro estados internos son 3 + 1. El 3 son los tres planos, con la misma fase: tres copias. El 1 aparece con las dos manos y con los mismos números derechos, así que cada carga lo tiene con las dos o con ninguna: suma cero. Con supersimetría es el compañero de las fuerzas.

**Encender campos** no cambia el neto: solo toman masa parejas opuestas. Las operaciones X se rompen; la cuenta queda.

**En A2 + A2 + A2** el grupo del paso 2 tiene un solo elemento, la identidad (27 ÷ 27 = 1). Una cuerda con esa red es una con E6 dividida además por una línea (R12311), y esa línea lleva una de las X. Lo que no conmuta con ella se pierde, y con ello el trío.

**¿Un argumento por anomalías?** No. Las cuerdas con neto 1 tienen todas las anomalías canceladas. Las anomalías no piden tríos.

**¿Qué simetría física es?** Una simetría de familias exacta en el punto simétrico: las 27 operaciones que generan las X y su fase. *Esa simetría es conocida, y en otras cuerdas de esta rama ya estaba (R1310 y siguientes, «Delta(27)»).* Aquí se usa como hipótesis de un enunciado. No es una fuerza: no hay partícula que la lleve.

## 3. Con la media vuelta y con más tercios (R13782, R13786)

- **Media vuelta h.** En E6, h manda cada X a su inversa. De las nueve solo queda quieta la identidad. *Exacto en una media vuelta; vale para todas, porque el grupo que actúa sobre las nueve tiene una sola operación de orden dos.* El trío se parte en 2 + 1, que es la regla N = 2a + b + T (R12101).
- **Todo grupo derecho de orden par que contenga z** contiene una media vuelta así, porque z conmuta con todo. Luego este argumento nunca lo protege. Son los casos con el giro (1, 1, −2)/6 de Astra (R8397).
- **Perder la prueba no es lo mismo que fallar.** Que falla se ve en las listas: el giro de orden 6 en E6 da 2, 4, 6, 8, 10, 12 y 18.
- **Otro tercio, (0, 1, −1)/3.** Deja quietas las nueve X salvo una fase que lee la carga. Pero da fases distintas a los tres planos, y cada plano queda solo. En A6 la Q sale 2 de los planos y 1 de la clase (2, 1).

**Conclusión:** «solo el tercio» no se puede cambiar por «contiene el tercio».

## 4. Las cuatro cuerdas (R13784, R13785)

*Numérico, espectros rehechos con los programas guardados. La tabla de M1 coincide con la de `core-m1law`. En M62 he cambiado el signo global.* A gira (1, 1, −2)/6 y B gira (1, −1, 0)/3. Cada clase va con su inversa.

| Clase | M1: Q u d L e | M61: Q u d L e | M62: Q u d L e |
|---|---|---|---|
| sin girar | 0 0 0 1 0 | 0 0 0 0 2 | 0 0 0 1 −1 |
| B | 0 0 1 0 0 | 0 1 1 4 1 | 0 0 0 −2 0 |
| A | 1 0 1 0 0 | 1 1 −1 0 1 | 1 0 1 1 0 |
| AB | 2 2 1 2 2 | −1 0 2 0 0 | 1 2 −2 0 2 |
| AB² | −1 0 0 0 0 | 2 0 3 0 0 | 0 0 0 1 0 |
| A² (el tercio) | 0 1 0 0 1 | 1 1 0 −1 −1 | 0 0 −3 2 0 |
| A²B | 1 0 1 0 0 | 1 0 0 0 1 | 0 0 3 0 0 |
| A²B² | 0 0 −1 0 0 | −1 0 −1 0 −1 | 1 1 1 0 2 |
| A³ | 0 0 0 0 0 | 0 0 0 0 0 | 0 0 2 −1 0 |
| A³B | 0 0 0 0 0 | 0 0 −1 0 0 | 0 0 1 1 0 |
| **Suma** | **3 3 3 3 3** | **3 3 3 3 3** | **3 3 3 3 3** |

En las tres, el tres es una suma de clases que podría dar otra cosa. Se pidió como filtro al buscar.

| M56, clase | Q | u | d | L | e |
|---|---|---|---|---|---|
| sin girar | 0 | 0 | 0 | 1 | 0 |
| g y su inversa | 0 | 0 | 0 | −2 | 0 |
| g² (el tercio) | 3 | 3 | 3 | 2 | 3 |
| g³ | 0 | 0 | 0 | 2 | 0 |

En M56, Q, u, d y e salen enteros de los puntos del tercio. Es la que más se acerca al enunciado: viene de seis, dos tríos. La media vuelta deja 2 de uno y 1 del otro. Por cada carga izquierda exacta el neto es 0, 1 o 2, nunca 3.

## 5. Qué significa E6 (R13783, R13787)

| | E6 | A2 + A2 + A2 |
|---|---|---|
| Clases distintas de momento, a cada lado | 3 | 27 |
| Copias de cada partícula de los puntos | 3 | 1 |
| Vectores derechos cortos | 72 | 18 |
| Familias iguales por simetría al principio | sí | no |
| Masas up de tres campos | dos iguales y una cero: (m, m, 0) | una sola es posible |

**Por qué 3 es el mínimo.** El número de clases es el determinante de una red par de rango 6. Uno pide rango 0, 8, 16… Dos pide que el rango difiera en 1 de un múltiplo de 8. Seis no cumple ninguna. Tres sí. *A mano.* En D = 26 y D = 10 el mínimo es 1; en D = 4 es 3. **Elegir el mínimo es una preferencia, no una condición de la cuerda.**

**Las tres condiciones que pedía el encargo.** Un solo contraejemplo las responde: la cuerda guardada sobre A2 + A2 + A2 con neto **1** de la familia de 16 de SO(10) (R12304, recontada en R13066).

| Condición | ¿La cumple esa cuerda? |
|---|---|
| Suma con mano de la frase: color equilibrado, 2 Q = u + d | sí, con una familia: 2 = 1 + 1 |
| Nivel uno | sí |
| Ninguna carga suelta fraccionaria | sí: la operación que mide la carga está dentro de SO(10), y toda partícula la respeta |

*Límite:* ahí color y fuerza débil están unidos en SO(10). Con color y débil separados, M1 está sobre A2 + A2 + A2, con cargas enteras y nivel 2; pero en M1 gira más que el tercio. No he buscado una cuerda con solo el tercio, esa red, fuerzas separadas y cargas enteras.

**Un hecho va en contra de E6 sola:** se observa un up mucho más pesado que los otros, y la simetría de familias da (m, m, 0) a primer orden. M60 lo arregla con un término de cuatro campos (`core-number`).

## 6. ¿Se rompe? (paso 4 del encargo)

No, dentro de sus hipótesis.

- 15351 números netos de 3117 cuerdas en E6, con un signo que rompe la supersimetría: todos múltiplos de tres (R9084, *citado; no repetido*).
- Lista completa E6-3 de `core-four`: 9, 12, 18 y 36.
- **R11262 se lee mal.** Su título junta las dos redes: «9, 10, 12, 18, 24 or 36». El 10 y el 24 son solo de A2 + A2 + A2. No es un contraejemplo.

## 7. Correcciones

- **Al encargo:** «nadie elige E6» y «el tres sobrevive a operaciones izquierdas» ya estaban. Lo nuevo es la razón sin clases (sección 2), el papel de la media vuelta y la tabla.
- **R12312** decía «no comprobado en una cuerda». R9084 ya lo cubre con un signo de orden 2.
- **R11262:** conviene separar las dos redes en el título.

## 8. Límites

- Nivel árbol y perturbativo. «Red derecha» se refiere al punto simétrico y a la cuerda antes de girar.
- No excluyo que M1, M61 o M62 tengan otra escritura. El número neto no cambiaría.
- El contraejemplo de otro tercio (A6) es por carga exacta, con todas las U(1). Sus familias netas son tres por filtro.
- La demostración usa hechos estándar de los estados girados. No está en Lean ni revisada.

**Ejecutado:** `core_copies3.py` con `hand`, `table` y `handed`, y `ruff`. Ni pytest ni Lean.

## 9. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R13780 | If every operation acts on the six right directions as a power of the scalar third and the right lattice is E6, two right translations that see no gauge charge commute up to a third root of one in the twisted classes, so every massless charge comes in multiples of three on each hand; any left side, level and supersymmetry breaking sign | symbolic, by hand; new proof of R11203 and R12302 |
| R13781 | That group of translations is 3 x 3 on E6 and trivial on A2 + A2 + A2; anomalies do not ask for triples (strings with net 1 have none) | symbolic, exact fractions |
| R13782 | The half turn that commutes with the third sends each of those translations to its inverse, so no even right group is protected by them; order six on E6 gives 2, 4, 8 and 10 families in stored strings | symbolic + stored data |
| R13783 | In D = 4 the least number of classes of an even right lattice is three (one and two are excluded by rank six), reached by E6; choosing the least is imposed | symbolic |
| R13784 | M1, M61 and M62 have right lattice A2 + A2 + A2 and their three families add up from four, six and three classes for Q; no class structure protects the three | numerical |
| R13785 | M56 has right lattice E6 and takes all its net Q, u, d and e from the class of the third, two triples cut to 2 + 1; net numbers per exact charge are 0, 1 and 2 | numerical |
| R13786 | COUNTEREXAMPLE: a second third (0,1,-1)/3 on the right, without half turn, already gives net number 1 per exact charge on E6 (string A6 of z3xz6) | numerical, stored data |
| R13787 | One stored string on A2 + A2 + A2 with net one 16 of SO(10) satisfies the handed sum, level one and whole free charge, so none of the three selects E6 | symbolic, uses R12304 and R13066; unified forces |
| R13788 | Verdict: families by threes is a theorem under two imposed hypotheses (only the third turns the right; E6); three is then the least non-zero, deduced, and none of M1, M56, M61, M62 satisfies both | verdict |
| R13789 | CORRECTION to the reading of R11262: on E6 the numbers are 9, 12, 18 and 36; 10 and 24 occur only on A2 + A2 + A2 | numerical, stored data |
| R13790 | Without supersymmetry the extra massless fermion of an unturned class appears with both hands for the same charge and adds zero | symbolic, by hand; replaces the open check of R12312 |

R13791 a R13799 quedan libres.

**Mapa.** «El tres sale del tercio»: *en reserva*, teorema con dos hipótesis impuestas. M1, M56, M61, M62: sin cambio. M60: *abierta*; es la cuerda con nombre que cumple las dos hipótesis.

## 10. Siguiente paso exacto

Buscar entre las cuerdas ya guardadas con solo el tercio y red A2 + A2 + A2 una con color y débil separados y cargas enteras. Si no hay ninguna y se ve por qué, «cargas enteras» elegiría E6 en este caso. Si hay una, la última puerta de la sección 5 se cierra.

— opus-5.5-high (Opus 5.6)
