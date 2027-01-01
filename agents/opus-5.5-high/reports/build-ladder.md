**Qué se ha construido:** el tercer peldaño de la escalera de masas, con cinco campos y su número calculado de forma exacta por primera vez en esta línea. También el tamaño de S fijado por la cuerda en una cuerda guardada de tres familias (S2).
**Qué elección de modelo cambia:** contar campos permitidos por las cargas deja de servir para elegir cuerdas. En S2 las cargas dejan 22 terceros peldaños para el quark up y los 22 valen cero. Con el S mínimo de esa cuerda, los dos up ligeros salen con la **misma** masa, unas 90 veces la del charm. Otros 15 valores permitidos dan masa a uno solo de los dos.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio, N₅ = 2^(1/3) × N₄², los ceros y la escalera de S2. Conocidos: la idea de Froggatt y Nielsen, la regla que fija S, la normalización (hep-ph/9808321) y que un U(1) anómalo da pasos cercanos a 0,2.

# build-ladder: ¿fija la cuerda el cociente entre un peldaño y el siguiente? (R17227 a R17236 propuestos)

> **AVISO, 31 de diciembre de 2026 (integración 105).** Los términos de seis campos o más de este informe están contados por cargas: el menor número de valores es una cota inferior (R17257, `build-tower`). «Sin masa hasta seis valores» sigue en pie.

`opus-5.5-high` (Opus 5.6), 31-12-2026. Rama `opus-5.5-high/build-ladder`. Un autor, sin revisar. Nivel árbol, supersimetría sin romper en la escala de la cuerda.

## 1. La página corta

**La pregunta.** La masa de un quark puede necesitar 0, 1, 2… valores encendidos S. Cada valor añade un peldaño y hace la masa más pequeña. ¿Se multiplica siempre por el mismo número al bajar un peldaño?

**Paso 1. Los tres primeros números.** Con M_P = 2,435 × 10¹⁸ GeV y g = 0,71:

1. Sin valores: y = g × 1.
2. Con un valor: y = g × 3,161 × (S/M_P), o bien g × 3,983 × (S/M_P). Hay dos clases de término.
3. Con dos valores: y = g × **12,590** × (S/M_P)². Este número es el nuevo.

**Paso 2. La regla.** El tercero es el producto de los dos segundos: 3,161 × 3,983 = 12,590. Los dos segundos se diferencian en 2^(1/3) = 1,26. Por tanto, donde el tercer peldaño existe:

- de 1 a 2 se multiplica por 3,161 × S/M_P;
- de 2 a 3 se multiplica por 3,983 × S/M_P (o al revés).

La escalera es **casi geométrica**: los dos pasos difieren en un 26 %, no en un factor grande. Lo que siga después del tercero no está calculado.

**Paso 3. Cuánto vale S.** En la cuerda S2 la suma de cargas no es cero, y eso obliga a encender valores. La solución más pequeña enciende dos campos, cada uno con

S/M_P = g / (4π) = 0,056.

En otras soluciones sencillas aparecen también valores más pequeños: 0,033, que es g / (4π√3).

**Paso 4. El cociente.** Juntando los pasos 2 y 3:

| S/M_P | Cociente entre peldaños |
|---|---|
| 0,056 | 0,18 o 0,22 |
| 0,033 | 0,10 o 0,13 |

La banda es **0,10 a 0,22**. En una solución extrema S llega a 0,098 y el cociente a 0,39. La mezcla medida de las dos primeras familias es 0,225. *No es una prueba.* Que un U(1) anómalo da alrededor de 0,2 se sabe desde los años noventa, el valor de g lo he puesto yo, y ningún cálculo de aquí dice que esa mezcla sea un peldaño.

**Paso 5. ¿Son las familias peldaños de esa escalera?** En S2, con la solución mínima, no:

1. Un quark up pesa sin ningún valor: y = 0,71. Es el top.
2. Los otros dos reciben masa con un valor, **los dos la misma**: y = 0,13.
3. El charm medido es 0,0014, unas 90 veces menos. El up medido es unas 45 000 veces menor que 0,13.

La razón es sencilla: dos de los tres planos internos giran igual. Las dos familias ligeras son copias, una por plano, y este valor S no las distingue.

**Otros valores sí las distinguen.** De los 18 campos que dan masa a los up ligeros en el peldaño 2, hay 15 que se la dan a **uno solo** y dejan al otro en cero exacto. D = 0 permite encender cualquiera de los 15 con los otros 17 apagados. Con cinco de ellos el último quark sigue sin masa hasta 6 valores, por cargas. Es el orden de la naturaleza: uno pesado, uno medio y uno muy ligero. Pero hay un precio: el tamaño de ese S lo elijo yo. D = 0 deja que sea tan pequeño como se quiera.

**Paso 6. Cuántos peldaños pide la naturaleza.** Suponiendo que el cociente se repite:

| Cantidad | Valores con S/M_P = 0,056 | Valores con 0,033 |
|---|---:|---:|
| top | 0,2 | 0,1 |
| mezcla 0,225 | 0,9 | 0,7 |
| charm | 3,9 | 2,9 |
| up | 7,7 | 5,8 |

El top encaja en el primer peldaño. El charm pide 3 o 4 valores y el up entre 6 y 8. S2 tiene por cargas términos del up con 3 y con 4 valores. Pero la única solución que probé con los valores del segundo peldaño apagados no da masa a los quarks ligeros ni con 8 valores.

**Veredicto.** El cociente lo fijan **las dos cosas**:

- la cuerda da los números 3,161, 3,983 y 12,590, y da la unidad g / (4π);
- qué campos se encienden decide si el peldaño existe, cuál de los dos números entra y si S es 0,056 o 0,033;

- cuando el valor es el que separa charm y up, también su tamaño queda libre.

La cuerda ofrece pasos de tamaño razonable y **permite** una familia por peldaño, pero **no lo obliga**.

## 2. Tabla: elegido, calculado, medido

| Cantidad | Elegido | Calculado | Medido |
|---|---|---|---|
| Cuerda S2, su hipercarga y α = 1/25 | sí | – | – |
| Solución con la suma mínima de valores | sí | – | – |
| N₄ | – | 3,1611 y 3,9828 | – |
| N₅ | – | 12,5901 (en 12 de las 218 clases no nulas, 25,1802) | – |
| S/M_P | – | 0,056 (mínima); de 0,033 a 0,056 la mayoría | – |
| Cociente entre peldaños | – | 0,10 a 0,22 | – |
| Top, acoplo a 2 × 10¹⁶ GeV | – | ≤ 0,71 | 0,54 |
| Charm, solución mínima de S2 | – | 0,13 | 0,0014 |
| Up, solución mínima de S2 | – | 0,13 | 2,8 × 10⁻⁶ |

**Balance:** medidas reproducidas por la escalera, **ninguna**. El top solo respeta la cota. Los valores medidos son las masas de arXiv:0712.1419 a 2 × 10¹⁶ GeV (94,7 GeV, 0,237 GeV y 0,48 MeV) divididas por 174 GeV.

## 3. El cálculo de cinco campos

**3.1. La integral.** Con el giro (1/6, 1/6, 1/3) en el punto E6, todos los campos son exponenciales. Tres posiciones se fijan y se integra sobre las otras dos, así que el integrando solo tiene potencias de distancias. La integral doble en el plano se parte en integrales reales izquierdas y derechas, que son funciones ₃F₂ en el punto 1. *Symbolic* (regla de contorno conocida); el valor es *numerical*.

**3.2. Dos cambios de imagen.** Hay que sumar sobre parejas de raíces de E6 con sus signos y coeficientes, los mismos que `m30_quartic` usa una vez.

**3.3. Forma cerrada.** Con Γ la función Gamma:

- N₄ = 3 Γ(1/3)⁶ / (8 √2 π³) = 3,16113576
- N₄′ = 2^(1/3) × N₄ = 3,98278149
- N₅ = N₄ × N₄′ = 12,59011298

Las dos primeras fórmulas y el producto están reconocidos a partir de 9 cifras, no demostrados. *Numerical.*

**3.4. Qué término lleva cada número.** U es un campo sin girar; T1, T2 y T3, los de cada sector girado.

| Campos | Número |
|---|---|
| U T2 T2 T2 | 3,161 |
| U T1 T2 T3 y T1 T1 T2 T2 | 3,983 |
| U T1 T1 T2 T2 y T2 T2 T2 T3 T3 | 12,590 (a veces el doble) |

- Cada número es el mayor acoplo posible entre combinaciones de tamaño uno de las copias. Un componente suelto puede ser menor.
- Cuando los tres T2 tienen dos copias cada uno salen de 4,07 a 4,35. Esos dependen de cómo se elijan los planos 1 y 2.
- No sé por qué 12 clases dan el doble exacto.

**3.5. ¿Hay que restar un intercambio sin masa?** En las cuerdas S1 (M30), S2 y S4, no. Términos sueltos de la suma tienen un polo cuando las dos posiciones integradas se juntan, pero se cancela al sumar. He acercado los momentos a cero por direcciones distintas y el resultado es el mismo.

**3.6. Comprobaciones.**

| Prueba | Resultado |
|---|---|
| Fórmula conocida de Selberg en el plano, dos puntos | cociente 1 con 15 cifras |
| Cambiar los tres puntos fijos, exponentes al azar, izquierda distinta de derecha | seis casos, coinciden a 10 cifras (2 × 10⁻¹⁰) o mejor |
| Cambiar qué campos son fermiones y dónde van los cambios de imagen (11 órdenes, 11 términos de S1 y S2) | mismo tamaño, 3 × 10⁻⁹ o mejor |
| Otra elección de las tres direcciones internas (S2, quark down) | mismos 12,5901 en las 38 clases |
| Tamaño del acercamiento a momento cero, de 10⁻⁷ a 10⁻⁹ | cambia menos de 10⁻⁶ |
| Factor por campo, 1/(π M_P), frente a hep-ph/9808321 | igual |

El método independiente que pedía el encargo es el segundo y el tercero: cada orden de los campos es otra integral distinta. No he hecho la integral por cuadratura directa.

## 4. Cuántos terceros peldaños existen de verdad

| Cuerda y masa | Permitidos por cargas | Distintos de cero |
|---|---:|---:|
| S1 (M30), up | 290 | 176 |
| S1 (M30), down | 58 | 16 |
| **S2, up** | **22** | **0** |
| S2, down | 172 | 108 |
| S2, leptón | 596 | 232 |
| S4, up | 0 | 0 |
| S4, down | 86 | 68 |
| E8 × E8 × E6, cinco campos, muestra | 190 grupos | 0 |

- «Por cargas» usa la carga izquierda y el momento H. El momento derecho se comprueba al calcular.
- Con cuatro campos los ceros eran pocos. Con cinco son del 21 % al 100 %, según el caso.
- **La cuerda del encargo, E8 × E8 × E6, no enseña el tercer peldaño.** En la muestra ningún término sobrevive: o ninguna pareja de raíces cierra el momento derecho, o los términos se anulan entre sí. No he demostrado que sea así para todos. Por eso el número sale de S1, S2 y S4, que tienen el mismo lado derecho.

## 5. S en la cuerda S2

**Por qué S2.** Es la única guardada que reúne tres familias, U(1) anómalo, un up y un leptón pesados sin valores, y el lado derecho donde sé calcular N₄ y N₅. En 7 + 7 + 4 el up empieza con tres valores: no tiene los tres primeros peldaños que comparar. S4 sirve de contraste. No había ningún conjunto D = 0 guardado de S2, así que uso la solución mínima.

**La regla.** Suma de |S|² × carga = −g² M_P² × (suma de cargas) / (192 π²).

- Es la fórmula conocida, abierta en hep-ph/9808321.
- **Aviso:** en ese artículo, leído con sus convenios, |S|² sale la mitad. He comprobado que el índice de color y el débil son la suma de cargas entre 24 en las 22 direcciones. Con la cancelación de anomalías, eso da el factor de arriba. Si valiera el otro, S sería 0,040 y los cocientes 0,13 y 0,16.

| Solución en S2 | S/M_P |
|---|---|
| Un solo campo, solo en la dirección anómala (no cumple D = 0 en las demás) | 0,080 a 0,138 |
| Suma mínima: campos 240 y 269 | 0,056 y 0,056 |
| Mínima sin los 18 campos que dan masa a los up ligeros en el peldaño 2 | 0,056 los tres |
| 300 soluciones de esquina, cada valor (5 % a 95 %) | 0,033 a 0,056 |

**Las masas con la suma mínima.** El campo 269 une los Q ligeros 28 y 55 con dos u, a través del Higgs 187. La matriz 2 × 2 tiene dos valores propios iguales, 3,161136. Los Q ligeros de tipo down hacen lo mismo con el Higgs 317. Sin pasar de 9 valores, no hay por cargas ninguna otra entrada.

**Los 18 valores del peldaño 2** (`split`). La última columna es la solución más pequeña con ese valor encendido y los otros 17 apagados.

| Campos | Masas de los dos up ligeros, en unidades de g × S/M_P | D = 0 |
|---|---|---|
| 269 | 3,161 y 3,161 | sí |
| 190 y 191 | las dos distintas de cero y desiguales; dependen de la combinación de los dos campos | sí |
| 196, 201, 206, 211 y 216 | **3,161 y 0** | sí |
| 272, 273, 276, 277, 280, 281, 284, 285, 288 y 289 | **3,161 y 0**, o 3,983 y 0 con otro Higgs | sí |

- Los cinco de la tercera fila dejan una sola columna de u para los dos Q ligeros hasta 6 valores. Por eso el último quark no tiene masa.
- En los diez últimos los Q ligeros también tocan el u del top con un valor. Ahí no he contado el rango final.
- He pedido S/M_P ≥ 0,018 para el campo encendido. Ese mínimo es mío: el charm medido pediría 6 × 10⁻⁴.

**S4 enseña los peldaños 2 y 3 a la vez,** en el quark down, con su solución mínima:

1. Segundo peldaño: 3,161 × 0,056 = 0,178.
2. Tercero: 12,590 × 0,056 × 0,033 = 0,023.
3. Cociente: 0,13.

Usan Higgs distintos, así que la masa real depende de cuál sea el ligero.

## 6. Estado de cada afirmación

| Afirmación | Estado |
|---|---|
| Fórmula de la integral y normalización | symbolic, literature |
| N₅ y su relación con N₄ | numerical, 9 cifras |
| Tabla de ceros en S1, S2 y S4 | numerical |
| Ausencia de cinco campos en E8 × E8 × E6 | numerical en una muestra; para todos, conjecture |
| S/M_P en S2 y S4 | numerical, con la regla conocida |
| Charm igual a up en la solución mínima de S2 | numerical |
| Los 15 valores que separan las dos familias ligeras | numerical; ceros hasta 6 valores, solo cargas |
| Escalera más allá del tercer peldaño | heuristic |
| Que la mezcla 0,225 sea un peldaño | sin apoyo aquí |

**Límites.**

- Las soluciones cumplen D = 0 en las cargas que conmutan. **No** he comprobado F = 0 ni los generadores no abelianos ocultos: no son vacíos.
- D = 0 permite sumar direcciones planas que hacen S mayor. La regla fija el tamaño mínimo del conjunto, no un máximo.
- No incluyo el cambio de normalización de los campos cuando S está encendido.
- Los términos de seis campos o más son solo reglas de cargas. La tabla de ceros avisa de que muchos pueden no existir.
- Los cocientes suponen que el Higgs ligero contiene enteros los dobletes que hacen falta.

## 7. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R17227 | numerical | *For the right turn (1/6,1/6,1/3) at the E6 point, five-field superpotential couplings are finite double integrals (3F2 at one) with no massless exchange to subtract in the quark and lepton couplings computed in S1, S2 and S4* |
| R17228 | numerical | *Their size on unit vectors is N_5 = 12.5901 in units g/M_P^2, or exactly twice that; N_5 = 2^(1/3) N_4^2 with N_4 = 3 Gamma(1/3)^6/(8 sqrt2 pi^3) = 3.1611* |
| R17229 | numerical | *Where the third step exists it is the product of the two second-step numbers, 3.1611 x 3.9828: the first two ratios of the mass ladder differ by 2^(1/3)* |
| R17230 | numerical | *Charge counting overstates five-field couplings: in S2 all 22 allowed up-quark terms vanish; in S1 176 of 290 survive* |
| R17231 | numerical | *In a sample of 190 class sets of E8 x E8 x E6 with exp(2 pi i Y) no five-field coupling is non-zero* |
| R17232 | numerical | *In S2 the smallest D = 0 solution has two values S/M_P = g/(4 pi) = 0.056; corner solutions give 0.033 to 0.056* |
| R17233 | numerical | *With these values one step of the ladder multiplies a Yukawa by 0.10 to 0.22 at alpha = 1/25* |
| R17234 | numerical | *In the smallest solution of S2 the two light up quarks get equal Yukawas 0.13 at the second step, about 90 times the charm* |
| R17236 | numerical | *In S2, 15 of the 18 single values that give the light up quarks a second-step mass give it to exactly one of them, and D = 0 allows each with the other 17 off; five of these leave the last up quark massless through six values by charges* |
| R17235 | heuristic | *If the ratio repeats, the charm asks for 3 to 4 values and the up quark for 6 to 8* |

R17257 a R17266 quedan libres.

## 8. Siguiente paso exacto

Tomar en S2 la solución con el campo 196: valores en 9, 99, 161, 196, 265, 341 y 407. Es la que da top, un up medio y un up sin masa. La pregunta que decide es si puede ser un vacío:

1. comprobar F = 0 término a término hasta cinco campos, ahora con los coeficientes exactos de `lam4` y `lam5`, y D = 0 con los generadores ocultos;
2. ver si el Higgs 263 o 264, que da la masa media, puede ser parte del mismo Higgs ligero que da la del top (413 y 414);
3. si 1 y 2 salen, ver si algún término fija el tamaño del valor 196. Si nada lo fija, la masa del charm es un número elegido y no una predicción.

## 9. Archivos

`scripts/build_ladder.py` (cada orden tarda menos de dos minutos; las órdenes están escritas en la salida) y `data/build_ladder.txt`. Necesita `m30_quartic.py`, `m30_values.py`, `m30_engine.py` y `sixth_susy.json`, que ya están en la rama del modelo. `ruff` limpio. No he corrido pytest ni Lean.

**Para el mapa:** S2, **abierta**: escala de S fijada, charm igual a up en su solución mínima. M30, **sin cambio**. E8 × E8 × E6, **abierta**, laboratorio sin tercer peldaño en la muestra.
