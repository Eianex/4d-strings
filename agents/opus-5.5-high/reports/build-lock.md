> **Nota del 31 de diciembre de 2026, integración 104.** Registrado como R17147 a R17162. Un autor, sin lector.

**Construido:** la corriente de orden tres puesta dentro de una cuerda de cuatro dimensiones, sobre los tres planos internos, con el espacio fuera. Probada con la SU(3) de color y con la SU(3) de familia. También los vacíos en los que color y planos quedan atados.

**Qué cambia:** la corriente no admite el color y *sí admite la familia*. Pero solo si los planos giran también en la izquierda, no solo en la derecha. Entonces empareja cada familia con un campo neutro de la geometría.

**Nuevo / comprobación.** *Nuevo en esta línea:* que el candado depende de cómo se nombren los colores; el choque del color con las cargas enteras; las dos formas de atar color y planos y por qué fallan; el criterio «izquierda también». *Comprobación:* el cierre de la corriente, publicado, y la cuerda de familias, un giro de orden tres de manual; su emparejamiento con la geometría lo doy por conocido, sin haber abierto la fuente. No afirmo que nada sea inédito.

# build-lock: ¿son los tres planos y los tres colores los mismos tres?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17147 a R17162, solo propuestas. Rama `opus-5.5-high/build-lock`. Un autor, sin revisar, nivel árbol. Programa: [build_lock.py](../scripts/build_lock.py), menos de un minuto; salida: [build_lock.txt](../data/build_lock.txt).

## Para el propietario

**Paso 1. La pieza.** El color de un quark pesa 1/3 en la superficie de la cuerda. Una vibración en un plano interno pesa 1. Si junto el color número i con la vibración del plano número i, y sumo los tres casos, sale un operador de peso 1/3 + 1 = 4/3. Su contenido es 2 (color) + 6 (tres planos) = 8. Cierra: es un caso ya publicado.

**Paso 2. ¿Es gratis?** Sí. Está en toda cuerda que tenga color de nivel 1 y tres planos en la izquierda. No hay que pedir nada.

**Paso 3. ¿Ata el color rojo al plano 1?** No. Llamar rojo, verde y azul a los tres colores es arbitrario: la fuerza de color permite girarlos. Si los giro, sale otra corriente igual de buena, que junta el rojo con una mezcla de planos. *Mientras el color sea una simetría exacta, no hay un candado, sino infinitos y todos equivalentes.* Por eso no prohíbe ningún acoplamiento de quarks.

**Paso 4. ¿Y si lo impongo, como la corriente de la supercuerda?** Elegir uno de los candados rompe el color. Los gluones cambian un candado por otro y dejan de ser compatibles con la condición.

**Paso 5. ¿Y si lo enciendo?** El candado tiene su partícula: un campo sin masa con color, en los puntos fijos del giro. Al darle un valor:

- con planos de tamaño cualquiera, los 8 gluones ganan masa (*a mano*);
- en el tamaño especial en que los planos traen sus propias fuerzas, quedan dos fotones de color y ningún gluon que cambie de color.

No es nuestro mundo.

**Paso 6. El choque con la carga eléctrica.** En la naturaleza, todo lo que no tiene color lleva carga entera. Eso equivale a una regla: cada cambio de un tercio en el color va con un cambio de un tercio en la carga. La corriente cambia el color en un tercio y la carga en *cero*. Aplicada a un estado permitido da siempre uno prohibido.

La partícula del candado lo enseña. Con planos de tamaño cualquiera tiene color y carga 0. Unida a un quark daría una partícula libre de carga 2/3 o −1/3. No se ha visto ninguna.

**Paso 7. Lo que la carga sí obliga.** Hay una salida: que los planos traigan sus propias fuerzas y que *la carga eléctrica tenga un trozo en ellas*. Con eso, los restos cuadran y todas las cargas sueltas son enteras. En esa cuerda los quarks toman su carga de la fuerza E6 y los antiquarks la toman de los planos.

**Paso 8. Atar conservando los gluones.** Con esas fuerzas de los planos hay dos formas:

| Forma de atar | Gluones | Energía | Primer fallo |
|---|---|---|---|
| **De dos en dos:** color y un plano-fuerza | quedan 8, más 8 pesados | con un solo campo cuesta energía | quark y antiquark notan la misma carga: tercios sueltos |
| **De tres en tres:** color y dos planos-fuerza, con la regla «tres distintos» | quedan 8, más 16 pesados | no cuesta, al orden calculado | hay 270 tripletes y ningún antitriplete: faltan antiquarks |

La segunda es la más bonita: la misma regla que une tres quarks une tres fuerzas SU(3). Pero deja un color que distingue izquierda de derecha en quarks cargados, y así no pueden tener masa.

**Paso 9. ¿Sale el leptón como cuarto?** No por sí solo. La corriente no sabe qué es B − L. Si añado B − L a mano, con 1/3 en el quark y −1 en el leptón, y pido que los dos pesen igual, sale 3/8 para ambos: 1/3 + 1/24 el quark, 0 + 3/8 el leptón. Es la fuerza SU(4) conocida.

**Paso 10. ¿Y si los tres no son colores, sino familias?** Para el color, `build-one31` ya había decidido lo mismo por otro camino. Con la SU(3) de familia los dos fallos graves desaparecen:

- *La carga.* Cambiar de familia no cambia la carga ni el color. La corriente ya no choca con las cargas enteras.
- *Encenderla.* Romper la fuerza de familia no rompe el color. Los 8 bosones de familia ganan la misma masa y los gluones siguen sin ella.

**Paso 11. Qué añade entonces.** Una pareja para cada familia. En la cuerda de manual hay 36 familias y 36 campos neutros de la geometría:

- 9 familias sin girar ↔ los 9 números que dan tamaño y forma a los tres planos;
- 27 familias en los puntos fijos ↔ las 27 partículas del candado, una por punto.

*Los acoplos también se emparejan.* La unión de tres familias sin girar tiene el mismo dibujo que el volumen de los tres planos, un determinante de 3 × 3. Si el Higgs apunta en la dirección del candado, de las nueve sale **una** con masa 2 y **ocho** con masa 1. Esa dirección la elijo yo: el candado no la obliga.

**Paso 12. Lo que no hace.** No baja las familias a tres ni les da masa por sí sola. Y si solo gira el lado derecho, los tamaños de los planos no quedan como campos sin masa: las 9 familias se quedan sin pareja y la corriente no se conserva.

### Qué existe con la corriente y no sin ella

| En palabras de partículas | ¿Aparece? | ¿Nuevo? |
|---|---|---|
| Una fuerza | no | – |
| Un acoplamiento de quarks prohibido o permitido | ninguno | *nuevo aquí:* por qué no |
| La partícula del candado | ya estaba en la cuerda | conocida |
| Gluones pesados al atar de dos en dos | 8 | idea conocida |
| Gluones pesados al atar de tres en tres | 16 | *nuevo aquí*, en esta cuerda |
| El leptón | no | – |
| Con familia: un campo neutro por cada familia | sí, si los planos giran a los dos lados | conocido, según creo |
| Con familia: 8 bosones pesados iguales | al encender el candado | conocido, según creo |

| | |
|---|---|
| **Impuesto** | el giro de orden tres; que el color sea la SU(3) que gira con los planos; el tamaño especial de los planos |
| **Observado y usado** | cargas enteras de lo que no tiene color; 8 gluones sin masa; antiquarks |
| **Deducido** | que la corriente no ata; el choque con la carga; los dos fallos |

*Confianza: pasos 10 a 12, cuentas por código y razones a mano; pasos 1, 2 y 8, por código y a mano; pasos 3, 4 y 6, argumento a mano; paso 7, por código en una cuerda.*

---

## 1. Cierre y libertad de elegir (R17147, R17148)

*Symbolic, comprobado por programa.* G₊ = Σ εᵢ ∂Z̄ᵢ y G₋ = Σ ε̄ᵢ ∂Zᵢ.

- G₊G₋: norma 3 = 3c/8 con c = 8. No queda corriente de espín 1, porque los tres pesos del triplete suman cero. El orden dos es la energía, con coeficiente 1 en las dos partes.
- G₊G₊: el término principal es εᵢεⱼ, antisimétrico, por ∂Z̄ᵢ∂Z̄ⱼ, simétrico. Suma cero.
- Coincide con el apéndice B de [hep-th/9310131](https://arxiv.org/abs/hep-th/9310131), que he abierto: c = 8, constante λ = 0.

**La familia.** Para cualquier U unitaria, G_U = Σ U_ij εᵢ ∂Z̄ⱼ cumple lo mismo. Comprobado con una U al azar. Los gluones giran U. *Ninguna cantidad invariante bajo color distingue U.*

**Selección.** εᵢ sola no es un operador de la cuerda: su peso no es entero. Actúa sobre el factor de color y planos, y lleva cada función de correlación a otra con el resto de la partícula cambiado. Lo que queda dentro de la cuerda son productos εᵢ R ∂Z̄ⱼ. *A mano:* el color admite los nueve productos por separado, no solo la suma.

## 2. Como condición (R17149)

*A mano.*

1. Un gluon sin momento interno, J₋₁|0⟩, cumple la condición: da ε por el momento de los planos, que es cero.
2. No basta. La carga de color no conmuta con G: [Jᵃ₀, G_U] = G_(TᵃU). Un estado físico, tras tocar un gluon, no lo es.
3. Solo conmuta el giro conjunto de color y planos. Los planos no tienen una corriente de giro propia de peso 1.
4. El gravitón de espacio no nota la condición. *Sobreviviría.* Los tamaños de los planos no: la corriente lleva la vibración del plano i al compañero εᵢ.
5. El contenido crítico publicado de esta álgebra es 10, no 8. No he construido los fantasmas.

## 3. La cuerda de prueba (R17150, R17151)

*Literature para su clase; el contenido, numerical.* Es la cuerda del giro (1,1,1)/3 con el giro copiado en un E8. Sale de `exp(2πi(B − L))` en un bloque:

- En las 240 raíces de E8, B − L y el centro del color difieren en un entero. *Son la misma operación.*
- Deja SU(3) × E6. Ese SU(3) es el color.

Tomo los planos en la red E6, donde traen SU(3)₁ × SU(3)₂ × SU(3)₃. Contenido de una mano, 3 copias de cada línea; el programa usa la mano contraria:

| Campo | color | E6 | planos 1, 2, 3 |
|---|---|---|---|
| Quarks | 3 | 27 | 1, 1, 1 |
| Tamaños de los planos | 1 | 1 | 3, 3, 3 (con el signo del tercero invertido en el programa) |
| Sin color | 1 | 27 | 3̄ de uno de los tres |
| Candados | 3̄ | 1 | 3 y 3 de dos de los tres |

Las cuatro anomalías cúbicas dan cero.

**Cargas.** Pido quark ≡ 2/3 y lo demás sin color ≡ 0, módulo 1. Sin fuerza en los planos no hay solución. Con ella hay exactamente una.

**No es un candidato.** Con una débil SU(2) de nivel 1 dentro de E6, el 27 trae 6 dobletes por copia. Como la suma de Y en el 27 es cero, no todos pueden tener Y = 1/6. *A mano; no he mirado otras inclusiones.*

## 4. El argumento de la carga (R17152)

*Symbolic.* Sea t la clase de color. «Lo que no tiene color lleva carga entera», para todos los estados de la cuerda y sus compuestos, equivale a Q ≡ 2t/3 módulo 1, con t = 1 para el quark (2/3 y −1/3 son el mismo resto). G cambia t en una unidad y Q en cero.

- *Consecuencia 1.* G no une dos estados físicos.
- *Consecuencia 2.* Si |σ⟩ no tiene color ni carga, su compañera G₋₂/₃|σ⟩ lleva color y carga 0.
- *Vale* para cualquier corriente de color sin carga eléctrica, no solo para esta.
- *Con carga añadida* se llega al operador de espín 2 Σ Xᵢ ∂Z̄ᵢ, donde X es la fuerza de SU(4) que cambia quark en leptón. Es legal, pero ahí lo que ata es SU(4).

## 5. Los vacíos atados (R17153 a R17156)

Masas al cuadrado de los 24 bosones de color y los dos planos-fuerza (SU(3)³), solo en proporción. D y F, en unidades arbitrarias: cuenta si son cero. *Numerical.*

| Campo encendido | D | F cúbico | Sin masa | Con masa |
|---|---|---|---|---|
| Partícula de la corriente, Σ (i, i, i) | 0 | 0 | 4, ninguno mueve color | 18 de 1/3, 2 de 1 |
| De dos en dos, δ, una copia | 1,7 | 0 | 11 | 4 de 1/2, 9 de 2/3 |
| De dos en dos, δ, tres copias | 0 | 12 | 8 | 8 de 1/3, 8 de 2/3 |
| **De tres en tres, ε_abc, una copia** | **0** | **0** | **8 + 8** | 16 de 1/2 |

El término cúbico es ε de cada grupo por ε de las tres copias. *Symbolic:* tres ε antisimétricas obligan a que las copias también lo sean. El coeficiente no lo he calculado; con una sola copia no importa.

**De dos en dos.** El valor D sobrante de la fuerza SU(3)₃ se puede compensar con campos (1, 27). *A mano:* si los 27 encendidos caen en una dirección con invariante cúbico distinto de cero, E6 baja a F4 y el 27 se vuelve igual a su conjugado. Hay otras direcciones que no he cerrado. **La carga decide antes:** los (3, 27) y los (3̄₁, 27) pasan a ser triplete y antitriplete con *las mismas* cargas Q(x). El mesón pide 2Q entera y el barión 3Q entera. Entonces Q es entera, y ningún quark la tiene.

**De tres en tres.** Color′ = color y conjugado de los planos 1 y 2, nivel 3.

- Tripletes: 9 × 27 + 27 = 270. Sextetos 6̄: 27. Decupletes 1̄0̄: 3. Antitripletes: 0.
- Anomalía: 270 − 7 × 27 − 27 × 3 = 0.
- Las cargas enteras sí caben: Q ≡ 2/3 en el 27 y en el triplete del plano 3.
- *Primer fallo:* sin antitripletes, ningún quark de carga 2/3 encuentra pareja de carga −2/3.

## 6. Dos copias de color en M55 (R17157)

El único caso con cargas enteras y candado neutro es el que ata dos copias de color, no color con planos. El operador es Σ ε̄ᵢ ε′ᵢ, de peso 1/3 + 1/3 = 2/3, sin color ni carga. *Symbolic.* Lo he mirado en M55, ya apartada por otra razón (R11685):

| Netas | copia 1 | copia 2 |
|---|---|---|
| Q | 3 − 3 = 0 | 4 − 1 = **3** |
| u | 1 − 1 = 0 | **3** |
| d | 11 − 11 = 0 | 13 − 10 = **3** |

*Numerical.* **Las tres familias cuelgan de una sola copia.** Los 8 gluones pesados las tratan igual. El candado no separa familias ni impide masas a primer orden.

## 6 bis. La misma corriente con la SU(3) de familia (R17158 a R17162)

La cuerda es la del apartado 3 con otra lectura: la SU(3) suelta es la de familia y nuestras fuerzas van dentro de E6. No hago su espectro completo: es de `build-planefam`.

1. **Permitida.** *Symbolic, comprobado por código.* En E8 hay un campo de peso 1 que es triplete de esa SU(3) y ciego a las 40 raíces de un SO(10) dentro de E6. Si nuestras fuerzas están en ese SO(10), Σ εᵢ R ∂Z̄ᵢ es un operador de espín 2 sin color, sin débil y sin carga. Con el color eso es imposible por el apartado 4.
2. **Condición.** *Symbolic.* El campo εᵢR gana un tercio de vuelta. La vibración izquierda del plano debe ganar el opuesto. Si los planos solo giran a la derecha no lo gana, y el operador no se conserva. En el punto E6 basta un desplazamiento equivalente en el bloque de los planos.
3. **Quién va con quién.** *Conteo por código, emparejamiento a mano.* En la izquierda, familia y pareja solo difieren en cambiar (ε, 27) por la vibración. Sin girar, (a, j) ↔ T_aj: a es el índice de familia, j el plano derecho y T la matriz de tamaños. En cada punto, (1, 27) ↔ G₋₂/₃|σ⟩.
4. **Acoplo sin girar.** *Numerical.* ε_abc ε_ijk es la tercera derivada de det T. Con el Higgs en δ_ai, masas {2, 1 ocho veces}; en una sola familia, {1 cuatro veces, 0 cinco}.
5. **Encendida.** *Numerical.* Con δ_ai, D = 0 y los 8 bosones de familia pesan igual. *A mano:* en un toro de tres planos separados, el cubo del mismo punto está prohibido, porque cada plano por separado aporta un tercio de vuelta. Órdenes más altos, sin mirar.
6. **Libertad de elegir.** Con la fuerza de familia exacta, la dirección sigue siendo convencional, como en R17148. La diferencia es que esta fuerza sí se puede romper.

## 7. Límites

- Una sola cuerda de prueba, con supersimetría, a nivel árbol. Los fallos del apartado 5 son de ella.
- El «no cuesta energía» del ε llega hasta el término cúbico. Un invariante de seis campos podría contar; no lo he mirado.
- Solo inclusiones simples de color: igual, conjugado o aparte en cada plano.
- Los apartados 2 y 4 están razonados a mano. El 4 supone que el color es exacto y que toda carga suelta es entera.
- «Plano» en la izquierda depende de la escritura: en el punto E6, un giro equivale a un desplazamiento de cargas.
- **`build-one31` (@ 2ef9cbe5, leído al cerrar).** Encajan. Los dos descartan el mismo candado por caminos distintos. *Lectura mía, a mano:*
  - Los dos tienen la misma igualdad: exp(2πi(B − L)) es el centro del color (R17087 y mi R17150).
  - Su R17088 pide nivel 3 para tener cargas enteras. Mi cuerda las tiene con nivel 1 porque el giro toca también las fuerzas de los planos y la carga tiene un trozo ahí. Su hipótesis es que el giro sea solo el centro del color.
  - Su intruso de diez colores con nivel 3 (R17089) reaparece en mi vacío ε_abc, también de nivel 3: 3 decupletes.
  - Su salida, atar los planos a la SU(3) de familia, no choca con mi argumento de la carga, que solo habla de color.
- No rompe ninguna de las 32 frases a sabiendas.
- Ejecutado: las siete partes del programa y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R17147 | The current eps_i dZbar_i on three planes and level-one SU(3) closes with c = 8 and exists in every string with those factors | literature, rechecked |
| R17148 | Every unitary turn of colour gives an equally good current, so with exact colour it ties no plane to a colour and forces no coupling | symbolic, by hand |
| R17149 | Imposed as a constraint it is not compatible with the colour charges, since the planes have no rotation current of weight one | symbolic, by hand |
| R17150 | On E8, exp(2 pi i (B - L)) equals the centre of colour; it leaves SU(3) x E6 | symbolic, checked by code |
| R17151 | Z3 string with that shift: whole charges are impossible when the planes carry no force and possible in one way when they carry SU(3)^3 and part of the electric charge | numerical, one string |
| R17152 | With whole charges for everything colourless, a coloured current without electric charge never joins two physical states | symbolic, by hand |
| R17153 | Switching on the current's own particle leaves none of the gluons that change colour | numerical |
| R17154 | Colour joined with one plane SU(3): triplets and antitriplets carry the same charges, so whole charges forbid quarks of charge 2/3 or -1/3 | symbolic |
| R17155 | Colour joined with two plane SU(3) by eps_abc: D = 0 and cubic F = 0 with one copy, 8 gluons at level three and 16 heavy bosons | numerical |
| R17156 | That vacuum has 270 triplets, 27 antisextets, 3 antidecuplets and no antitriplet: colour is chiral and quarks stay massless | symbolic |
| R17157 | M55: the three net families of Q, u and d all come from one of its two colour copies | numerical |
| R17158 | With the family SU(3) the current can be dressed by a field blind to an SO(10) that holds our forces, so it respects whole charges, unlike the colour one | symbolic, checked by code |
| R17159 | It is conserved only if the planes also turn, or shift equivalently, on the left | symbolic |
| R17160 | In the Z3 string with both sides turned the 9 + 27 families pair with 9 sizes and shapes and 27 particles of the current; with a right-only turn the 9 unturned families have no partner | numerical count, pairing by hand |
| R17161 | The unturned three-family coupling is the third derivative of the determinant of the size matrix; a Higgs along the lock gives masses 2, 1 (eight times) | numerical |
| R17162 | Switching on the family lock has D = 0, gives eight equal heavy family bosons and leaves colour massless; it neither reduces the families nor gives them mass | numerical, last clause by hand |

R17163 a R17166 quedan libres.

**Mapa.** Corriente de orden tres como candado de color y planos: **descartada**. La misma corriente con familia: **abierta**, con giro a los dos lados. Vacío ε_abc de tres SU(3): **laboratorio**.

## 9. Siguiente paso exacto

Para `build-planefam`: mirar si su cuerda gira o desplaza también el bloque de los planos en la izquierda. *Si no, la corriente no añade nada allí.* Si sí, comprobar si, al bajar a tres familias, sobreviven también tres parejas neutras. Esa cuenta decide si la corriente sirve para algo en una cuerda realista. La línea de color queda cerrada.
