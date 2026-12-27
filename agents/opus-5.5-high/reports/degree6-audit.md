# Por qué dos valores de grado 6 rompían la simetría oculta, y qué resultados tocaba

Tarea `degree6-audit`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8760 a R8766, sin revisar. Continúa [relations-4.md](relations-4.md) (su R8611 propuesto).

Etiquetas: M1 = 551D40AD725A, M2 = 0D0A9B9832EE, M3 = B565D9970A05, M4 = C14C91A0588D, M6 = E16B8B00F3E2, M7 = 0EF54B38C4FD, M12 = 681DC3917E31, M15 = 3D9BBDB6B447; C28 y C2 son los contenidos antiguos 28 y 2. Los valores son r = d^kW / Λ^(k−3), con Λ = 2,2353.

## 1. Resultado

1. **La causa es una fracción falsa, no un fallo de la amplitud.** El valor cerrado se obtiene reconociendo una fracción a partir de sus restos módulo cinco o seis primos. La prueba de aceptación dejaba pasar un número cualquiera una vez de cada 31 a 43. En M15 pasó 695/179, y de ahí salió el valor ±2,745.
2. **De los 11 valores descartados, 4 eran falsos y 7 eran correctos.** Los cuatro falsos valen ±0,0119 ± 0,0016.
3. **Los cúbicos y los cuárticos no usan esa función** y pasan la prueba de simetría oculta: los 2050 cúbicos recalculados de diez contenidos, y los ficheros completos de cúbicos y cuárticos de cinco modelos.
4. **Ningún otro valor guardado de grado 5 a 7 resultó falso** entre los que se han podido volver a calcular. Propongo que todos los resultados registrados se mantengan.
5. **La función está reparada**: calcula la probabilidad de casualidad, pide dos primos más si hace falta y, si no basta, se niega a dar valor.

## 2. La causa, en el caso más pequeño

El valor cerrado es r = V · (suma de pesos por λλ), donde V es un volumen conocido y la suma es una fracción cuyos restos se conocen módulo primos p = 6n + 1. Con los restos se reconstruye la fracción más sencilla que los da.

El caso más pequeño es la amplitud 11.0 · 1.1 · 6.2 · 33.0 · 41.0 · 81.2 de M15: dos campos de torsión y una sola pieza. Sus restos son 4 mod 7, 11 mod 13, 18 mod 19, 7 mod 31, 26 mod 37 y 1 mod 43. La fracción más sencilla es 695/179. La única comprobación era que los primeros primos predijeran el último, cosa que un número que no sea una fracción sencilla cumple por azar una vez de cada 43. Con dos primos más se ve: los restos son 52 mod 61 y 45 mod 67, y 695/179 da otros. No es una fracción sencilla.

Explicaciones descartadas:

| Sospecha | Por qué no es |
|---|---|
| Integral, clases que falten, normalización, cociclos | La integral directa de la misma amplitud da 0,0119 ± 0,0016 y cumple la identidad |
| Cambio de imagen (picture) y orden de operadores | Los distintos órdenes coinciden |
| Coeficientes de Clebsch | Son los mismos con los que la identidad se cumple al poner el valor correcto |
| Mezcla de campos o intercambio de campos sin masa | El intercambio respeta por sí mismo la simetría oculta: no puede romper la identidad en ningún grado |

## 3. Los 11 valores de M15

Integrales con 4 millones de puntos. Los errores son estadísticos.

| Monomio (y sus compañeros) | Cuántos | Antes | Ahora |
|---|---:|---:|---|
| 11.0 1.1 6.2 33.0 41.0 81.2 y tres más | 4 | ±2,745 | **±0,0119 ± 0,0016** (integral) |
| 50.1 6.2 33.0 41 89 108 y compañero | 2 | ∓0,35355 | igual, solo por la regla cerrada: no hay integral convergente |
| 53.0 24 68 104 111.1 118 | 1 | −0,35355 | igual; integral −0,35365 ± 0,00078 |
| 73.1 40 59.1 67 101 102 | 2 | −0,56123 | igual; integral −0,56006 ± 0,00192 |
| 51.0 41 67 81 101 110 | 2 | −0,35355 | igual, solo por la regla cerrada |

La identidad del primer caso predice 0,0676 − 0,0555 = 0,0121, de acuerdo con la integral. La estimación «cerca de 0,06» de relations-4 tampoco era correcta. Quitados los valores rechazados, el fichero antiguo cumplía 26 identidades de 26; con ellos fallaban 16 de 48. Los datos nuevos están en `data/degree6_audit_m15.json`. El fichero de relations-4 no se ha tocado, porque los ceros que guardó se calcularon con él.

## 4. La misma pregunta en los grados 3 a 7

**La prueba.** Un generador E de la simetría oculta cambia un campo por otro de su multiplete. La suma de las amplitudes que se obtienen cambiando un campo cada vez tiene que dar cero. Los pesos de la suma salen del retículo, sin usar ninguna amplitud.

**Grado 3**, todos los cúbicos, con todas las elecciones de imagen: M1 371, M2 123, M3 171, M4 174, M6 206, M7 135, M12 221, M15 180, C28 217, C2 252 (2050 en total). Diferencia entre imágenes: 0. Mayor violación: 1,4·10⁻¹⁶.

**Grado 4**, muestra declarada: uno de cada seis cuárticos con dos campos de torsión como mucho, hasta seis órdenes o imágenes al azar, los diez contenidos (825 cuárticos). Mayor diferencia: 1,7·10⁻⁹.

**Grados 3 y 4, ficheros guardados** de M1, M2, M3, M4 y M15, completos y con los cuárticos de cuatro campos de torsión. Mayor violación: 10⁻⁸, que es redondeo. Cambiar un solo signo daría al menos 0,527, de modo que la prueba lo habría visto.

**Grados 5 a 7**, los valores guardados contra un cálculo nuevo:

| Contenido | Grado 5 | Grado 6 | Grado 7 | Identidades calculables, cumplidas |
|---|---|---|---|---|
| M1 | 13 de 13 | 31 de 31 | 22 de 22 | 164 de 200 |
| M4 | 63 de 63 | 35 de 35 | 12 de 12 | 588 de 690 |
| M12 | 7 de 7 | 27 de 27 | 42 de 45; 3 no calculables ahora | 848 de 898 |
| M15 | 2 de 2 | 48 de 52; **4 falsos** | – | 284 de 314 |
| M3 (cuatro ficheros) | 134 de 134 | 724 de 724 | – | 3826; otras 288 incompletas |
| C28 | 368 de 368 (muestra) | – | – | 1418 |

* Las identidades que faltan son las que contienen algún término no calculable. Ninguna calculable falla: 1,8 errores como mucho en todos los contenidos menos C28, donde la mayor llega a 2,6 entre 514.
* Los valores cerrados con integral propia son 34 en M1, M4, M12 y M15; la mayor diferencia es de 2,9 errores, en M12.
* **Muchas identidades son débiles:** relacionan integrales iguales y solo comprueban signos y pesos. Relaciones entre valores distintos solo hay 40: 3 en M1, 10 en M4, 8 en M15 y 19 en M12, todas dentro de 1,6 errores. Un valor falso repetido por igual en todo un multiplete pasaría las demás.
* M2: su fichero guarda módulos sin signo, así que solo se comparan módulos. Coinciden 81 de 95 y 12 no se pueden calcular ahora. Los otros dos figuran como cero y el cálculo nuevo da −0,008 ± 0,004 y 0,003 ± 0,005, compatible con cero.
* M7: el fichero de grado 5 usa la numeración de otra ejecución y no se ha podido volver a probar.
* Los signos de los cuárticos de C2 con cuatro campos de torsión ya constaban como no fiables; no se han vuelto a mirar.

**Dos avisos anteriores.** El «desajuste 0,589» de los 32 vevs de M1 (R8146) es ruido de tres integrales de grado 7, cuya suma es 0,045 ± 0,046. El desajuste 7,5 de `sym-coefficients` en M3 no viene de las amplitudes; la explicación que queda, sin comprobar, es que a su tabla le faltan 54 monomios permitidos.

**Un aviso nuevo.** Los errores de las integrales de grado 7 están infravalorados. El monomio 44.0 6.0 61.0 76 89 92.2 112.1 de M1 figura como −0,459(6) y otras ejecuciones dan entre −0,425 y −0,463. Conviene multiplicar esos errores por 2 o 3.

## 5. Resultados registrados y si se mantienen

`scripts/results.py impact` y la búsqueda de llamadas dan esta lista. Ningún estado se ha cambiado.

| Resultado | Uso de la función | Propuesta |
|---|---|---|
| R7975 (valores cerrados de grado 5 y 6) | directo | Se mantiene. Repetidas sus tablas de M1 y C28: 51 filas y 0 cambios; 231 + 288 coincidencias, ninguna en desacuerdo. Añadir una nota sobre la prueba de aceptación |
| R8141 (valores de M4 y M1) | directo | Se mantiene: los valores que tienen cálculo coinciden todos |
| R8144, R8145, R8147, R8175, R8176 | por R8141 | Se mantienen |
| R8146 (32 y 37 vevs de M1) | por R8141 | Se mantiene, y se puede retirar el aviso del 0,589 |
| R7970 (cuárticos) y sus 17 dependientes | solo como control en una malla | Se mantienen: el resultado no usa el reconocimiento |
| R7974 (ceros por la regla) | no; es anterior | Se mantiene |
| R8047 (valores de M2) | no; método distinto | Se mantiene, confirmado en módulo |
| R8130 a R8138 (M12) | no | Se mantienen. Los «0,5», «−0,7937» y «±0,4454» son números reconocidos en una malla y compatibles con su integral, no valores exactos |
| R7513, R7550, R7611, R7630, R7776, R7777 (cúbicos y cuárticos) | no | Se mantienen: apartado 4 |
| R8610 propuesto (cúbicos y cuárticos de M15) | no para esos coeficientes | Se mantiene |
| R8611 propuesto (dos valores rompen la simetría) | directo | Sustituir por R8760 y R8761 |

## 6. Reparación y límite de validez

* `coefficient_rule_value.py`: una fracción se acepta solo si la probabilidad de casualidad es menor que 10⁻⁶; si es dudosa se piden los primos 61 y 67; si sigue dudosa, la función responde que no hay valor.
* `m4_exact_coefficients.py`: al terminar comprueba las identidades y se niega a dar por bueno el fichero si alguna falla.
* `scripts/degree6_audit_test.py` (unos 8 segundos): prueba permanente. Con los valores correctos la suma es 0,0000 ± 0,0029; con el antiguo, 2,73. También comprueba que 695/179 se rechaza.
* **Hasta dónde vale:** los valores cerrados sirven hasta grado 6. En grado 7 la regla cerrada no ha resuelto ninguno y solo hay integrales, con dos campos de torsión como mucho. Con cuatro campos de torsión no hay cálculo desde el grado 5.

## 7. Las integrales de Astra (R2399 a R2402)

La misma causa no puede afectarlas: su código integra directamente y estudia el signo del integrando, sin reconocer ninguna fracción. Comparte con el nuestro el motor de operadores de vértice, que es el que aquí ha pasado todas las identidades de grado 3 y 4. Como control aparte, su monomio de grado 9 calculado con nuestro código, un millón de puntos y dos semillas, da 97,9 ± 3,6, compatible con sus 90 ± 20 y 103 ± 25. Eso apoya que no sea cero, pero no lo demuestra. No se ha tocado ningún fichero suyo.

## 8. Qué se calcula y qué se supone

* `numerical`: todas las comparaciones, identidades e integrales; punto racional, nivel de árbol, contenidos citados.
* `symbolic`: que el intercambio de campos sin masa respeta la simetría oculta, y los pesos de las identidades, que salen del retículo.
* `heuristic`: la fórmula de la probabilidad de casualidad, que trata los restos como números al azar.
* No probado: valores con cuatro campos de torsión desde el grado 5, tres de grado 7 de M12, 12 de M2 y el fichero de M7. En los ficheros que guardan sus generadores se excluyen las identidades de M3 que pasan por cuatro estados de oscilador ausentes de las matrices.
* Dos parejas de M15 (∓0,35355) dependen solo de la regla cerrada; su fracción pasa la prueba nueva.
* No se han lanzado los tests de `tests/` ni los de otras tareas. Sí `degree6_audit_test.py` y ruff.

## 9. Títulos propuestos

* R8760 (numerical): *The wrong degree-6 values of M15 come from a chance rational, 695/179, accepted with one check prime; primes 61 and 67 exclude it*.
* R8761 (numerical): *Of the eleven discarded degree-6 coefficients of M15 four are +-0.0119(16) instead of +-2.745 and seven stand*.
* R8762 (numerical): *All 2050 cubic amplitudes of ten contents satisfy the hidden Ward identities to 1.4e-16 in every picture*.
* R8763 (numerical): *The stored cubic and quartic coefficients of M1, M2, M3, M4 and M15 satisfy every hidden Ward identity to 1e-8*.
* R8764 (numerical): *The stored degree-5 to degree-7 coefficients of M1, M3, M4, M12 and content 28 that can be calculated again agree; only four values of M15 were wrong*.
* R8765 (numerical): *The misfit 0.589 of the 32-vev set of M1 is the error of three degree-7 integrals, not a violation*.
* R8766 (numerical): *Quoted errors of degree-7 integrals are low by a factor of two to three in one checked case*.

R8767 a R8779 quedan libres.

## 10. Siguiente paso

Volver a resolver el cero de M15 con `data/degree6_audit_m15.json`, que ya trae los 11 valores, y ver si se mueve. Después, repetir con más puntos las integrales de grado 7 que entran en los ceros de M1 y M4.
