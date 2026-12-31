> **CORRECCIÓN DE MÉTODO, 31 de diciembre de 2026 (integración 107, de `build-sisters`).** La cuenta de los bosones pesados de este informe está incompleta: falta parte del efecto de las parejas e y no están los octetos y tripletes que se comen esos bosones. En la combinación r_Y − (2/3) r_3 − r_2 las dos omisiones se cancelan si esos bosones pesan parecido, así que M64 sigue apartada. *La tabla no se ha rehecho.* Además, el fallo de su fuerza oculta es un accidente del desplazamiento oculto, no de la regla (R17314).

**Qué se ha construido:** el vacío de la cuerda 17 del candado con dos copias (desde ahora **M64**), con una paridad que quita la vía rápida de desintegración del protón. El punto tiene 24 campos encendidos, D = 0, ningún término F hasta ocho campos y *todas* las parejas de más con término de masa. En ese vacío los tres up salen en escalera: 0, 3 y 12 valores.
**Qué elección cambia:** M64 **no** pasa a cuerda de trabajo y queda *apartada* para ese uso. Dos razones independientes. Sin fuerza oculta, su dilatón no pesa. Con una SU(4) oculta entera, quedan sin masa electrones y dobletes de más, *a cualquier orden*. Además las tres fuerzas de su punto fallan por 6 a 7 puntos en 1/α. M56 tampoco las junta, pero conserva su SO(8) oculta.
**Qué es nuevo y qué es comprobación:** nuevos aquí, que las fuerzas ocultas de M64 están atadas a materia cargada sin pareja, la escalera 0, 3, 12 y el peso −4, +2, 0 que dice qué parejas pueden juntar las fuerzas. Conocidos, el hueco entre 10¹⁶ y 5 × 10¹⁷ GeV y que un top fuerte cae a un valor casi fijo.
**Elegido y calculado:** elegidos, la paridad, los 24 campos y el tamaño de sus valores. Calculados, las reglas de selección exactas, el número de valores de cada masa, el fallo de las fuerzas y la masa del top para su acoplo de cuerda. *No* calculados: los coeficientes de los términos con valores.

# build-17: ¿sirve M64 como cuerda de trabajo?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17268 a R17276 y R17307 a R17312, solo propuestas. Un autor, sin lector, nivel árbol, con supersimetría en la escala de la cuerda. Programa: [build_17.py](../scripts/build_17.py). Salida: [build_17.txt](../data/build_17.txt). Punto: [build_17_point.json](../data/build_17_point.json). Viene de [build-onetop](build-onetop.md).

## 1. Los coeficientes primero

**Paso 1. Una regla exacta.** En M64 los giros son solo del lado derecho y cada plano es un toro de SU(3). Por eso el lado derecho de cada campo es un momento, y un término existe solo si ese momento se cierra plano a plano. Sirve para cualquier número de campos.

**Paso 2. Comprobación.** Salen los 450 estados con sus copias. De los 954 términos de tres campos de la pasada anterior, **12 valían cero**; quedan 942.

**Paso 3. Cuánto quita.** Entre los campos neutros que la paridad deja encender:

| Campos en el término | Permitidos por las cargas | Permitidos de verdad |
|---:|---:|---:|
| 3 | 90 | 70 |
| 4 | 0 | 0 |
| 5 | 0 | 0 |
| 6 | 10 205 | 2 400 |

**Lo que no hay.** Los números de `build-ladder` (3,161, 3,983 y 12,590) son de otro giro. Aquí uso 3,5 por valor como orden de magnitud. No es un cálculo.

## 2. El protón, pronto

**El punto de la pasada anterior queda apartado.** A primer orden existen u d d (12 términos), Q d L (14) y L L e (18). Sin paridad, el protón se deshace en seguida.

**Hay paridad.** De 65 536 simetrías de orden dos, 87 hacen impares tres copias netas de cada familia y pares los campos que funden las dos copias. Solo una clase, de 72, admite D = 0 dejando solo nuestras fuerzas. Con ella u d d, Q d L y L L e son cero a todo orden.

**Queda la vía lenta.** La paridad no hace impares todas las parejas d de más: siete son pares. Una de ellas puede intercambiarse entre Q Q y Q L, con los dos acoplos a primer orden.

| Término | Menor número de valores |
|---|---:|
| Q Q Q L directo | 5 |
| u u d e directo | 5 (700 de 2 200 combinaciones) |
| Q Q D y Q L D̄ (intercambio) | 0 |
| u e D y u d D̄ (intercambio) | 0 |

Con todas las mezclas iguales a 1, el protón aguanta si las superpartículas pesan más de 4 × 10⁷ GeV cuando la pareja d pesa 10¹⁷ GeV. Con la pareja en 2 × 10¹² GeV, como en el punto de valores pequeños, sube a unos 10¹⁰ GeV. *Orden de magnitud y pesimista.*

## 3. El vacío

- **24 campos encendidos**, D = 0 en las 22 cargas (error 10⁻¹⁴), y quedan solo SU(3) × SU(2) × U(1).
- **F = 0 término a término** hasta ocho campos: *no existe* ninguno. El primero tiene nueve.
- **Todas las parejas de más tienen término de masa.** El menor número de valores de cada una:

| Pareja | Con 1 o 2 valores | Con más |
|---|---:|---|
| Q | 2 | |
| u | 2 | |
| d | 12 | 4, 7, 16 |
| doblete L o Higgs | 9 | 7, 10, 13, 13, 16, 22 |
| e | 8 | 4, 16, 19, 25 |

Las peores no cuentan: dos de L y dos de e se las comen los bosones pesados.

**¿Y con cuatro a seis campos, como pedía el encargo?** No todas. Exigí que las ocho parejas de e pesaran con cuatro valores como mucho: *imposible* con F = 0 hasta seis campos y el Higgs del top ligero, en dos arranques con el mismo resultado. Sin exigirlo, el mejor punto da masa a 29 parejas con cuatro valores como mucho y deja cuatro términos F de siete a nueve campos.

**El Higgs no está protegido.** El Higgs del plano gastado sigue sin masa hasta siete valores. Con ocho ya hay un término. Le daría unos 10¹⁴ GeV con valores pequeños y 10¹⁶ GeV con los grandes. *Nada en M64 deja ligera una pareja de dobletes.* Cuál sería el otro Higgs tampoco está decidido.

## 4. ¿Y con una fuerza oculta entera? No

**De dónde viene la pregunta.** `build-partner` (R17327 a R17338, un autor, sin lector) señala que en el punto guardado no queda ninguna fuerza oculta. Con la supersimetría entera, nada da masa al dilatón, y la caída de los cuerpos excluye ese punto. *A mi punto de 24 campos le pasa lo mismo.* Ese informe encontró otros puntos con una SU(4) oculta entera, con índice ligero 9 u 11. El índice cuenta su materia. Para que la fuerza se haga fuerte hace falta que baje de unos 4.

**Paso 1. Qué puede pesar.** Una masa junta un campo con otro de cargas opuestas, *todas*: las nuestras y la oculta. Si la SU(4) queda entera, lo que no tiene ese opuesto no pesa nunca, con ningún número de valores.

**Paso 2. Contar lo que queda suelto.**

| SU(4) | Índice total | Sin opuesto | Índice mínimo, a cualquier orden |
|---|---:|---|---:|
| primera | 18 | 2 tipo e y 2 dobletes, cada uno en cuatro copias ocultas; 2 neutros | **4** |
| segunda, la de los puntos hallados | 18 | 1 e, 1 L, 1 d y 1 de color contrario, en cuatro copias; 3 neutros | **6** |

**Paso 3. Lo que alcanzan cuatro a seis campos.** Con la paridad del protón, todos los campos encendidos y *sin pedir F = 0*, el índice llega a 4 en la primera y a 6 en la segunda, en la mejor de las dos clases de paridad; a 4 y a 7 en la otra. Ya es el mínimo o casi. Con D = 0 y F = 0 solo puede ser peor.

**Respuesta: no baja de 4.** No es que falten términos más largos. Es imposible.

**Paso 4. Lo que queda ligero lleva nuestras cargas.** Con la segunda SU(4), los campos que no la sienten suman −1 electrón y −1 doblete netos. Si están nuestras tres familias, −1 = 3 − 4: quedan cuatro antielectrones y cuatro antidobletes de más. Sus contrarios existen, pero llevan la fuerza oculta, y no pueden juntarse con ellos. Con la primera sobran ocho de cada. *Partículas cargadas sin masa no existen.*

**Paso 5. ¿Podría la propia SU(4) darles masa al hacerse fuerte?** *Argumento físico, con resultados conocidos de teorías supersimétricas.*

- La segunda, con 6 parejas y N = 4, no confina.
- La primera, con 4 parejas y N = 4, sí. Pero lo que se condensa lleva nuestras cargas y rompería la fuerza débil o la hipercarga a una energía altísima. Además no se ha hallado ningún punto que la conserve (`build-partner`).

**Paso 6. Un trozo de SU(4) tampoco sirve.** Si solo se conserva un subgrupo de una de las dos, los mismos campos siguen sin opuesto. La hipercarga lo impide. Queda sin mirar un subgrupo repartido entre las dos SU(4). Hay también una SU(2) oculta. Su materia sin pareja incluye L, d y e, con índice mínimo 9; no se hace fuerte.

**Conclusión.** En M64 hay que elegir entre un dilatón sin masa y materia cargada sin masa. Solo la salvaría otra forma de romper la supersimetría, que hoy no tenemos.

*Por eso no rehago el vacío en los puntos con SU(4):* esta cuenta los excluye antes. Lo que sigue usa el punto de 24 campos, para saber qué se conserva.

## 5. Los up salen en escalera

El mismo juego de 24 campos admite varios tamaños con D = 0. Lo que no cambia es el número de valores que pide cada masa:

- **Paso 1.** Tercera familia: 0 valores. Es el top de la regla.
- **Paso 2.** Segunda familia: 3 valores.
- **Paso 3.** Primera familia: 12 valores.

Con los pesados ya quitados, y dividiendo aproximadamente por el top:

| Valores / M_P | Top | Charm | Up |
|---|---:|---:|---:|
| 0,026 a 0,150 | 1 | 0,001 | 5 × 10⁻⁸ |
| 0,040 a 0,165 | 1 | 0,004 | 6 × 10⁻⁷ |
| 0,062 a 0,195 | 1 | 0,015 | 9 × 10⁻⁶ |
| 0,126 a 0,357 | 1 | 0,6 | 0,3 |
| *en la naturaleza, a esa escala* | 1 | cerca de 0,003 | cerca de 10⁻⁵ |

- **Qué se deduce:** que hay un pesado, uno medio y uno muy ligero.
- **Qué se elige:** el tamaño de los valores. Ninguna fila acierta los dos cocientes a la vez, y *no se ha ajustado ninguna*.
- **La última fila calculada avisa.** Con valores grandes, cada valor de más ya no hace la masa más pequeña. Contar peldaños deja de tener sentido.
- **Con los down:** si el otro Higgs es el del mismo plano, el bottom necesita también 3 valores. El bottom de primer orden de la pasada anterior se pierde aquí. Qué Higgs es, no está deducido.

## 6. Las fuerzas

**Paso 1. Quitar lo que no se sabe.** Escribo r_Y, r_2 y r_3 para lo que falta en 1/α de cada fuerza al llegar a la cuerda. En r_Y − (2/3) r_3 − r_2 desaparece la intensidad común, porque 5/3 − 2/3 − 1 = 0.

**Paso 2. Lo que pesa cada pareja en esa cuenta.**

| Pareja ligera | Peso |
|---|---:|
| d | 0 |
| doblete | 0 |
| u | +2 |
| e | +2 |
| **Q** | **−4** |

**Paso 3. Lo que piden las medidas:** −7,6. Casi no depende de la masa de las superpartículas. **Solo una pareja Q puede darlo:** una en 3 × 10¹² GeV, o dos en 10¹⁵ GeV.

**Paso 4. Lo que tiene M64.** Sus dos parejas Q pesan a primer orden, por encima de 10¹⁷ GeV. Una de ellas pesa por el mismo campo que funde las dos copias, así que no se puede aligerar sola.

| Masas | Fallo en 1/α (se admite 0,5) |
|---|---:|
| las del punto, valores grandes | 6,0 a 6,2 |
| las del punto, valores pequeños | 7,1 a 7,3 |
| **cualquier masa** para d, L y e | **2,8 como mínimo** |

**Una línea por fuerza**, con valores grandes, superpartículas en 10⁸ GeV y la intensidad que menos falla (1/α = 27). La cuerda está en 5 × 10¹⁷ GeV.

- **Hipercarga:** le faltan entre 5 y 6 puntos.
- **Débil:** le sobran unos 2.
- **Color:** le sobran unos 3.

*Límites.* Un lazo. La corrección propia de la cuerda no está calculada; en M56 era de 0,2 a 0,3 en el punto simétrico. Es el hueco conocido entre la escala donde se cruzan las fuerzas y la de la cuerda. M64 no trae con qué llenarlo.

## 7. El top

**Paso 1.** En la cuerda, el acoplo es √2 veces nuestra fuerza, cerca de 1,0.

**Paso 2. Lo bajo a nuestra energía.** No hace falta empezar en 0,5.

| Caso | Masa del top (medida: 172,6 GeV) |
|---|---|
| Superpartículas en 3 × 10³ GeV, reparto de los dos Higgs libre | 149 a 198 GeV |
| Superpartículas en 10⁷ GeV, reparto libre | 170 a 208 GeV |
| **Reparto fijado por la masa del Higgs**, superpartículas de 10⁵ a 10⁸ GeV | **182, 178, 175, 174 GeV** |
| Lo mismo en 10⁹ y 10¹⁰ GeV, con reparto a partes iguales | 178 y 182 GeV |
| Sin superpartículas | 209 GeV; con la mitad de acoplo, 165 |

- **Con superpartículas, √2 no es un problema.** Un acoplo grande cae a un valor casi fijo. Sale de 1 a 6 % por encima del medido, sin ajustar nada. *Corrige mi frase de la pasada anterior: «hace falta alrededor de 0,5».*
- **Pero tampoco es una prueba.** Por caer a un valor casi fijo, distingue poco: con la mitad de acoplo y tan β = 3 salen 168 a 173 GeV.
- **Sin superpartículas, √2 falla** por 37 GeV, si el Higgs no se mezcla.
- *Aviso:* la cuenta usa la media de las fuerzas en la cuerda, que en M64 no se juntan. No incluye las parejas de más.

## 8. M64 frente a M56

| | M64 | M56 |
|---|---|---|
| Un solo top | **por regla** (separar color y débil) | en un punto elegido; el origen no está comprobado |
| Charm y up más ligeros | 0, 3 y 12 valores en el punto; tamaños elegidos | la escalera también existe; tamaños elegidos |
| Cargas sueltas | **ninguna** | 25 parejas de carga ±1/2 que hay que hacer pesadas |
| k_Y/k₂ | 5/3 | 5/3 |
| F = 0 | hasta **ocho** campos | hasta cuatro |
| Protón, vía rápida | cerrada por paridad elegida | cerrada por paridad elegida |
| Protón, vía lenta por pareja d | **abierta**; pide superpartículas pesadas | cerrada con las parejas d impares |
| Fuerzas | **fallan**: 6 a 7; nunca menos de 2,8 | **fallan**: 2,5 a 3,6 en lo mejor hallado |
| Fuerza oculta que pueda hacerse fuerte | **no**: o ninguna, o materia cargada sin masa | SO(8) oculta (`build-partner`); falta quien frene |
| Higgs ligero | sin protección | elegido |
| Top | 174 a 182 GeV con superpartículas | no rehecho aquí |

Los datos de M56 vienen de `core-m56`, `core-forces56` y `build-stairs56`; no los he rehecho.

## 9. Veredicto

- **M64 queda apartada como cuerda de trabajo.** Lo que decide es la fuerza oculta. Es una cuenta de cargas, no depende del punto ni de la búsqueda.
- **Segunda razón, independiente:** en su punto las fuerzas no se juntan. Le falta una pareja Q ligera.
- **M56 sigue sin sustituta.** Tampoco junta sus fuerzas, pero no tiene este defecto conocido.
- **Lo que se conserva de M64:** la regla del top, las cargas enteras, un vacío limpio hasta ocho campos y la escalera 0, 3, 12.
- **Dos criterios nuevos, baratos y previos a buscar vacío.** Uno: que la materia de la fuerza oculta no lleve nuestras cargas sin opuesto. Dos: con cargas enteras y k_Y/k₂ = 5/3, una pareja Q que *no* pese a primer orden. Las parejas d y de dobletes no arreglan esta cuenta.

## 10. Límites

- Un autor y un programa. Regla exacta para saber *si* un término puede existir; no da su tamaño.
- Las masas usan 3,5 por valor, coeficientes desconocidos entre 0,6 y 1,4, y solo el término más corto de cada casilla.
- F = 0 quiere decir que no hay términos hasta ese orden. Con valores de hasta 0,36 M_P, los de orden alto no son pequeños.
- El 2,8 supone Q y u pesadas y las parejas d, L y e libres. No incluye la corrección de la cuerda ni el efecto de los bosones pesados. Los que he contado lo empeoran en neto si las copias se funden más abajo.
- Lo de la fuerza oculta vale con la supersimetría entera y la SU(4) sin romper. No he mirado subgrupos repartidos entre las dos SU(4).
- En la clase de paridad que deja 52 campos encendibles, los índices 4 y 6 salen del programa de trabajo; el comando `hidden` da la clase del punto (34 y 44 campos).
- Los datos de `build-partner` los uso como están.
- No se ha buscado en las otras 24 cuerdas de la lista.
- Sin búsqueda bibliográfica: *nuevo* es nuevo en este repositorio.

**Ejecutado:** los comandos `rule`, `parity`, `terms`, `orders`, `forces`, `light`, `proton`, `yukawa`, `hidden`, `sizes`, `stairs`, `least`, `resize` y `top`. La búsqueda se hizo con el programa de trabajo del que sale `search`, en tres arranques de unos 70 s; `search` no se ha vuelto a lanzar desde el programa final. `ruff` limpio. Ni pytest ni Lean.

## 11. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17268 | In M64 (string 17 of build-onetop) right momentum gives an exact necessary rule for terms with any number of fields; it keeps 942 of the 954 three-field terms used before, and 2400 of 10205 six-field terms of the parity-even neutral fields, with none of four or five | numerical, exact arithmetic |
| R17269 | Without a parity M64 has first-order u d d, Q d L and L L e, so the 21-field point of R17215 is not viable; 87 order-two symmetries make three net copies of each family odd and one class of 72 allows D = 0 with only our forces | numerical |
| R17270 | With that parity M64 has a point with 24 fields on, D = 0, only SU(3) x SU(2) x U(1), no F term up to eight fields, and a mass term for every extra pair | numerical, selection rules |
| R17271 | Asking all eight e pairs to be heavy with at most four values, with F = 0 to six fields and the Higgs of the top light, is infeasible in two starts | numerical, solver status, values squared between 0.03 and 1 of the largest |
| R17272 | In r_Y - (2/3) r_3 - r_2 the string coupling drops out and extra pairs weigh d 0, L 0, u +2, e +2, Q -4; data ask for -7.6, so with k_Y/k_2 = 5/3 and no fractional charges only a light Q pair can close the gap: one at 3e12 GeV or two at 1e15 GeV | symbolic weights; numerical data, one loop |
| R17273 | In M64 the three forces miss by 6 to 7 in 1/alpha at the stored point and by at least 2.8 for any masses of the d, L and e pairs with Q and u heavy | numerical, one loop, no string threshold |
| R17274 | At the stored point of M64 the three up masses need 0, 3 and 12 values; with the smaller values that D = 0 allows they come out strongly ordered, the sizes being chosen | numerical counts; heuristic sizes |
| R17275 | A top coupling sqrt(2) times ours at the string gives 174 to 182 GeV with superpartners from 1e5 to 1e10 GeV and tan beta from the Higgs mass, and 209 GeV without superpartners; corrects the remark in R17216 that about 0.5 is needed | numerical running, two loops, heuristic coupling, no extra pairs |
| R17276 | The parity of M64 leaves seven even d pairs with first-order couplings to Q Q and Q L; proton decay by their exchange asks for superpartners above about 4e7 GeV for a pair at 1e17 GeV | heuristic, every mixing 1 |
| R17307 | The Higgs of the top in M64 gets its first mass term with eight values at the stored point, so no light doublet pair is protected | numerical, selection rules |
| R17308 | In M64 D = 0 lets the largest value be as low as 0.07 M_P with all even fields and 0.14 M_P with the 24 stored ones, at 1/alpha 25 | numerical, linear program |
| R17309 | M64 is set aside as working string: it has the top by rule, whole charges and a clean vacuum, but no usable hidden force (R17310) and forces that do not meet (R17273) | judgement |
| R17310 | In M64 the matter of each hidden SU(4) contains fields with our charges and no field of opposite charges, so with that SU(4) and our forces whole its light index is at least 4 (first) or 6 (second) at any order | symbolic counting on the computed spectrum |
| R17311 | Given three ordinary families, with the first or the second hidden SU(4) of M64 whole, eight or four extra charged leptons and as many doublets, with their mirrors, stay massless at any order; no subgroup of a single SU(4) avoids charged matter without partner | symbolic counting; subgroups by hand |
| R17312 | Terms of up to six fields, with every parity-even field on and no F condition, bring the index to 4 and 6 at best | numerical, selection rules |

R17313 a R17316 quedan libres. **Mapa:** M64, «candado con dos copias», *apartada* como cuerda de trabajo; falla primero en la fuerza oculta, atada a materia cargada sin pareja. Segundo fallo: falta una pareja Q ligera. La regla del top, *viva*. El punto de 21 campos, *apartado*.

## 12. Siguiente paso

Uno: **pasar los dos criterios a los otros 24 contenidos de la lista**: una fuerza oculta sin materia cargada suelta, y una pareja Q sin masa a primer orden. Es contar cargas, sin buscar vacíos. Decide si el candado con dos copias da alguna cuerda de trabajo o si solo deja su regla del top.
