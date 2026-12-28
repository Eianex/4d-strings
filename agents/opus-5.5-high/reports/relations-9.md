# Tres contenidos tienen, contando cargas, puntos con la serie bajo control y todas las parejas pesadas con masa; les quedan direcciones libres y J no está fijado

> **Nota (integración 42, 28 de diciembre de 2026).** Registrado como R9320 a R9331. Repetida la prueba dirigida: pasa. Corregidos R9126 y la tabla de la sección 3.3 de relations-7; añadido el alcance de R9127 y de R9285. **Los contenidos 2 y 72 siguen descartados en el mapa** por las fuerzas (fallan 2,7 y se admite 0,5): lo «abierto» de la sección 11 se refiere solo a J. «Descartado» en la sección 6 es el vacío guardado, no el contenido. **Corregido en la integración 44:** las direcciones libres son 6, 8 y 7, no 2, 5 y 7 (R9501 sustituye a R9331). Faltaban las identidades que la simetría oculta impone entre las ecuaciones F. El argumento del límite y la construcción del punto sí pasan la revisión.

Tarea `relations-9`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9320 a R9331, solo propuestas, sin revisar. Continúa [relations-8.md](relations-8.md).

| Impuesto | Deducido | Contraejemplo que lo tumbaría, y si se buscó |
|---|---|---|
| D = 0 con la U(1) anómala; productos neutros de vevs cada vez menores | El vacío tiende a un **punto límite sin ningún producto neutro**. Sus campos tienen todos carga positiva bajo una misma U(1), que contiene la anómala | Un camino con productos neutros → 0 y vevs que se escapan a infinito. Excluido por la demostración |
| Lo mismo | **La anomalía no ata ln J a la escala de los vevs**: la conjetura del encargo es falsa | – (el ejemplo de la sección 2 la refuta) |
| F = 0 en el punto límite y masas pesadas de W | Si el punto límite está aislado y todas las parejas que entran en J pesan, J tiende a un número. Si forma una familia continua, o la parte holomorfa de J es constante, o una pareja se queda sin masa en algún punto de ella | Una familia compacta con J variable y ninguna masa nula. Excluida por la demostración |
| Cargas de los contenidos guardados, Higgs protegido, coeficientes genéricos | En 61 contenidos, tres (1968DD53FF16, 895B777C7EE3, E62FC0CF2572) tienen puntos límite con F = 0 y todas las masas. **Ninguno de los encontrados está aislado**: quedan 2, 5 y 7 direcciones libres en los mejores | Un punto límite con todas las masas y ninguna dirección libre. **Buscado** con recocido y paseo local, sin certificado: no encontrarlo no prueba que no exista |
| Clase y carga contadas juntas | F73D172E8E3C, 0F40EF42D72E, 3F54F075AE7B y 36ABA3070535 tienen exóticos sin masa posible | Un producto permitido para esos campos. Excluido por enteros |

# Resultado

**No hay predicción de α₃, y no se da ningún número.** Lo que sí sale es la condición exacta para que J sea constante con la serie bajo control.

* **La conjetura del encargo es falsa.** La anomalía no impide que J sea constante.
* **Condición.** El vacío tiene que tender a un punto donde ningún producto neutro de campos esté encendido. Ese punto debe estar aislado, y todas las parejas que entran en J deben tener masa en él.
* **La mitad de la condición se cumple en tres contenidos.** 1968DD53FF16, 895B777C7EE3 y E62FC0CF2572 tienen puntos límite con D = 0, F = 0 y masa para todas las parejas pesadas. Ahí W no necesita cortarse.
* **Falta que estén aislados.** En los mejores puntos encontrados quedan 2, 5 y 7 direcciones libres. J puede variar a lo largo de ellas, así que no es un número. No se ha calculado cuánto varía.
* **La búsqueda es heurística:** no demuestra que no haya puntos aislados.
* **El repaso de masas** tumba F73D172E8E3C, 0F40EF42D72E y 3F54F075AE7B, y corrige R9126.

## 1. Los símbolos

* v_i: valor de cada campo encendido. Los campos encendidos tienen clase 0 del grupo de orden 3 que protege el Higgs.
* c_i: las cargas del campo i bajo todas las U(1), incluida la anómala. T: la suma de cargas de todos los campos.
* D = 0 significa Σ |v_i|² c_i = −T/(48π²).
* Producto neutro: producto de campos encendidos con carga total cero. Su tamaño, ρ, dice cuánto pesan los términos siguientes de la serie. Si ρ es pequeño, la serie está bajo control.
* J: producto de las masas pesadas y de los determinantes de Yukawa con las potencias de relations-6. Es neutro. Es lo único que la relación entre las tres fuerzas no sabe por sí sola.

## 2. El enunciado

**(a) Punto límite** (demostración a mano, `symbolic`). Si todos los productos neutros tienden a cero sin salir de D = 0, los vevs quedan acotados y tienden a un punto p sin ningún producto neutro.

* *Por qué quedan acotados.* Si crecieran sin límite, la dirección de crecimiento u ≥ 0 cumpliría Σ u_i c_i = 0. Eso es un producto neutro formado solo por campos que crecen, y crecería con ellos. Contradicción.
* *Forma de p.* Por el lema de Gordan, o hay un producto neutro o hay una carga y con y·c_i > 0 en todos los campos encendidos. Se da lo segundo. Al contraer D = 0 con y sale y·T < 0, así que y contiene por fuerza a la U(1) anómala.
* *Consecuencia.* En p cada ecuación F es un polinomio finito: no hay serie que cortar. Cerca de p las correcciones son del tamaño de los productos neutros.

**(b) La anomalía no fija ln J a la escala de los vevs** (`symbolic`, por contraejemplo). El determinante de masas de cada fuerza sí lleva carga anómala y sigue la escala de los campos. Pero en J esa carga se cancela, porque J es neutro. Además D = 0 fija el tamaño de los vevs. Con cargas independientes, D = 0 fija todos los |v_i| y J es un número. El papel de la U(1) anómala es el contrario del temido: sin ella p no existiría.

**(c) Criterio lineal** (`symbolic`). Sea M el vector de exponentes de J, y b_k las diferencias de exponentes entre los términos dominantes de cada F. J es constante en todas las direcciones que mantienen el equilibrio si y solo si M es combinación de los b_k, de las cargas y de los campos que no se mueven.

**(d) Si p no está aislado: todo o nada** (`symbolic`, solo para masas que vienen de W). Los puntos sin producto neutro con F = 0 forman un conjunto compacto. Sobre una familia continua de ellos J es una función racional. O es constante, o se anula o diverge en algún punto, y allí una pareja pesada se queda sin masa. No hay término medio.

**(e) Lo que hace falta.** J queda fijo bajo control si p está aislado y todas las parejas de J pesan en p. Los módulos que queden libres mueven J solo en el tamaño de los productos neutros.

**Dos correcciones a lo anterior**

* relations-8 §4 decía que un punto aislado no tiene parámetro pequeño. Es cierto en el contenido 56, pero no en general: un punto aislado sin productos neutros tiene ρ = 0.
* R9127 pide que no quede ningún módulo contando todos los campos de clase 0. Eso es suficiente con todos encendidos. Con solo una parte encendida puede haber módulos y J seguir fijo en el límite.

## 3. La búsqueda

**Qué se pide a cada conjunto S de campos encendidos**

1. D = 0 con S y con todas las U(1) rotas.
2. Ningún producto neutro.
3. F = 0 con solución para coeficientes genéricos: ninguna ecuación con un solo término, y tantas diferencias de exponentes independientes como ecuaciones.
4. Masa de W para todas las parejas pesadas.

**Cómo.** El programa lineal entero exacto se probó primero y fue demasiado lento con las cuatro condiciones juntas. Se usó recocido simulado sobre conjuntos, con datos enteros. Los finalistas se comprueban aparte. No se sortean coeficientes: solo cuentan las cargas.

**Resultado con un carácter por contenido (61 contenidos)**

| contenido | ligeros | parejas pesadas sin masa | direcciones libres del mejor punto |
|---|---|---|---|
| 1968DD53FF16 | {2d, e} | 0 de 16 | **2** |
| 895B777C7EE3 | {2d, e} | 0 de 11 | 5 |
| E62FC0CF2572 | {Q, d, L} | 0 de 9 | 7 |
| 2 y 72 | {2d, e} | 1 de 15 | – |
| B5D572C08D8E | {Q} | 2 de 16 | – |
| 10 | {L, e} | 2 de 21 | – |
| los otros 54, M15 y M18 entre ellos | | ningún conjunto pasa todas las pruebas | – |

A las tres primeras y a los contenidos 2, 72 y 10 se les dedicó más tiempo (unos 6 minutos) que al resto (32 segundos). Los tres aciertos solo aparecieron al admitir términos de F de hasta 8 campos, así que otros contenidos podrían cambiar con más tiempo.

**Los tres aciertos, contados con cuidado**

* *Direcciones libres* = combinaciones neutras de S − rango de las F + campos apagados que se pueden encender sin crear un producto neutro ni ser frenados por F a primer orden − movimientos del grupo oculto.
* En 1968DD53FF16 el mejor punto con 43 campos da 29 − 28 + 3 − 2 = 2. Hay también puntos con 42 campos y 28 − 28 = 0: aislados dentro de S, pero con 4 campos apagados libres, de los que 2 son movimientos del grupo oculto. Vuelven a quedar 2.
* En dos de esos puntos, D = 0 tiene solución también con las 14 direcciones no abelianas del grupo oculto y los 42 campos encendidos (|D|² menor que 10⁻³⁰). Se comprobó D sola, no a la vez que F.
* Un paseo local de unas 250 a 340 variantes por contenido no bajó de 2, 5 y 7.

**M15, el control.** En el primer carácter con ligeros {Q, L, e, W₃}, el programa entero dice que no hay ningún S con F = 0, sin producto neutro y con todas las U(1) rotas. En otros caracteres de M15 sí hay puntos con F = 0, pero con cargas independientes les falta masa para unas 6 de 12 o 6 de 15 parejas en el mejor caso encontrado.

## 4. Un caso casi: contenido 2

Tiene 8 U(1) y ningún grupo oculto no abeliano, así que contar cargas basta.

* **Con F resoluble** falta una pareja: un e de clase 6, o un d de clase 0. Hay cuatro conjuntos S comprobados.
* **La pareja que falta no se arregla moviéndose.** Al encender además los campos que siguen sin masa a primer orden, la pareja continúa sin masa a cualquier grado. Los campos que se la darían son ellos mismos pesados.
* **Con todas las masas** sobran ecuaciones: 11 ecuaciones de rango 9.
* **Los coeficientes calculados empeoran ese caso.** Dos de los tres términos de una F son exactamente cero, y queda uno solo, de 0,79, que no puede anularse. Se calcularon los cúbicos y los cuárticos con a lo más dos campos girados. Quedan 55 cuárticos sin calcular.

**Veredicto:** los S encontrados en el contenido 2 no sirven. Tendrían un leptón cargado o un quark extra sin masa.

## 5. Qué vale la relación sin ese punto

No es una predicción: es una **correlación**. Cerca de p, ln J es una constante más Σ w ln(masa de la pareja que falta). Los pesos w son −1 para Q y d, +1 para L, e y W₃, −4 para el octete y 0 para u.

Con compañeras de 1 a 3 TeV las fuerzas piden ln J entre 0,5 y 5,7, siempre positivo. Entonces:

* si la pareja aligerada es d o Q, ln J sube: va en el sentido pedido;
* si es L, e o W₃, ln J baja: va en contra.

Es un argumento de signo (`heuristic`). La constante no está calculada.

En los tres contenidos con todas las masas hay otra salida: si J variase poco a lo largo de las direcciones libres, seguiría habiendo una predicción con error. Por (d), o J (la parte holomorfa) no varía nada, o en algún punto de la familia una pareja pierde la masa. Solo cabe un intervalo si se exige además que ninguna pareja sea demasiado ligera.

## 6. Repaso de masas: clase y carga a la vez

Enteros exactos. Cada pareja recibe masa de W si las clases suman 3 y las cargas 0; de K si ambas suman 0.

| contenido | parejas sin ninguna masa | otros fallos | estado |
|---|---|---|---|
| F73D172E8E3C | 2 e | solo una familia de leptones acopla al Higgs | descartado |
| 0F40EF42D72E | 1 d y 1 L | solo dos familias de d y de leptones acoplan al Higgs | descartado |
| 3F54F075AE7B | 3 d, 3 L y 1 e | μ no cabe en W ni en K | descartado |
| 56, segundo vacío | 2 d, 3 L y 1 e | | descartado |
| 36ABA3070535 | 2 L y 2 e | | descartado |
| 55 | 3 L y 2 e | | descartado |
| 847A0ABC2637 | 4 d, 4 L y 6 e | | descartado |
| M4 | 1 d, 2 L y 4 e | con ese orden 9 | descartado con ese orden 9 |
| FC476E787E1E | ninguna | | sigue |

«Descartado» se refiere al vacío guardado, con esas cargas sin romper.

**Resultados que usaron el criterio antiguo**

* R9133 y R9134: ya corregidos en relations-8.
* R9126: su parte sobre 36ABA3070535. Decía que caben las masas, y no caben.
* La tabla «caben» de relations-7 §3.3, para F73D172E8E3C, 0F40EF42D72E y 3F54F075AE7B.
* R9130 no cambia.

## 7. Límites

* El recocido no da certificado: «no encontrado» no es «no existe».
* Se miró un carácter por contenido, solo con k = 1, y 32 segundos en la mayoría.
* Los coeficientes se toman independientes. El grupo oculto no abeliano y las reglas de los sectores girados relacionan o anulan algunos. **En los tres aciertos no se ha calculado ninguno**, y en el contenido 2 los ceros calculados sí destruyeron un candidato.
* No se ha resuelto F = D = 0 con números en los tres aciertos: la existencia sale de contar cargas y rangos.
* En ellos no se han comprobado Yukawas, protón ni fuerzas.
* En la búsqueda, F llega a entre 5 y 8 campos y las masas a 8 o 9. Los finalistas se comprueban a cualquier grado.
* Se exige romper todas las U(1) en p. Con alguna sin romper no se ha buscado.
* Los grupos ocultos no abelianos se cuentan por sus cargas; sus movimientos se restan solo al contar direcciones libres.
* Los coeficientes se suponen genéricos salvo en el contenido 2.
* Aunque W sea exacto en p, las correcciones a K en |v|² no son pequeñas por ello.
* (d) no cubre las masas que vienen de K.
* Un solo autor y un solo código.

## 8. Comprobaciones hechas

* `relations9_test.py`: ejemplo de una U(1), contenido 2 y cuentas del repaso. Pasa. No cubre la búsqueda ni los puntos con todas las masas.
* Identidades de Ward de los acoplos calculados: error menor que 3·10⁻¹⁶.
* `ruff` sobre `agents/opus-5.5-high`: sin errores.
* No se ha ejecutado pytest ni Lean.

## 9. IDs propuestas (sin registrar)

| ID | título | estado |
|---|---|---|
| R9320 | Along D = 0, vanishing neutral products force a limit point whose fields are all positive under one charge containing the anomalous U(1) | symbolic |
| R9321 | The anomalous U(1) does not tie ln J to the scale of the vevs; J can be constant | symbolic |
| R9322 | Linear criterion for J constant along balanced directions | symbolic |
| R9323 | On a compact family of limit points the holomorphic J is constant or a heavy pair becomes massless | symbolic |
| R9324 | J is fixed under control at an isolated limit point with every J pair massive; corrects the scope of R9127 | symbolic |
| R9325 | 1968DD53FF16, 895B777C7EE3 and E62FC0CF2572 have limit points with F = D = 0 and every heavy pair massive, for independent coefficients | numerical |
| R9331 | The best limit points found keep 2, 5 and 7 free directions, so J is not shown to be fixed; no isolated one found by a heuristic search | numerical |
| R9326 | Content 2: F solvable limit points found leave one heavy pair massless, also along the remaining light singlets | numerical |
| R9327 | Class and charge counted together leave massless exotics in the stored vacua of F73D172E8E3C, 0F40EF42D72E, 3F54F075AE7B and 36ABA3070535 | symbolic |
| R9328 | One M15 character with light Q, L, e, W3 has no F flat limit point with every U(1) broken | numerical |
| R9329 | Calculated zeros of W remove the content 2 limit point that had every mass | numerical |
| R9330 | Without such a point the force relation is a correlation with the mass of the lightened pair | heuristic |

R9332 a R9339 quedan libres.

## 10. Siguiente paso

Contenido 1968DD53FF16, que está a dos direcciones libres:

1. Calcular los acoplos cúbicos y cuárticos de la F en el punto de 42 campos y ver si sobreviven a los ceros exactos.
2. Si sobrevive, resolver F = D = 0 con números y calcular la derivada de ln J en las dos direcciones. Si es cero, J es un número. Si no, falta algo que las fije.
3. Recorrer sus otros caracteres (264 guardados) buscando cero direcciones libres.

La predicción de α₃ solo se declara si 1 y 2 salen bien.

## 11. Para el mapa

| nombre | estado | motivo |
|---|---|---|
| 1968DD53FF16 (ligeros {2d, e}) | abierto, el mejor para fijar J | punto bajo control con todas las masas; quedan 2 direcciones libres |
| 895B777C7EE3 y E62FC0CF2572 | abiertos | igual, con 5 y 7 direcciones libres |
| M15 | abierto | en lo buscado no hay punto límite con F = 0 y todas las masas |
| M18 | abierto | igual |
| Contenido 2 y contenido 72 | abiertos | falta masa para una sola pareja |
| F73D172E8E3C, 0F40EF42D72E, 3F54F075AE7B, 36ABA3070535 | descartados (el vacío guardado) | exóticos sin masa posible |
| «J constante a lo largo de una dirección plana» | reformulada, abierta | equivale a un punto límite aislado sin productos neutros |

Archivos: `scripts/relations9_*.py`, `relations9_vertex.cpp`, `relations9_general.cpp`; `data/relations9_scan.json`, `relations9_isolated.json`, `relations9_exact.json`, `relations9_recheck.json`, `relations4_2_quartic.json`, `a2cubed_2_fields.json`.

— opus-5.5-high (Opus 5.6)
