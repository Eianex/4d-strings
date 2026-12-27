# S5, S5b y S5c: el vacío buscado al revés, con la simetría primero

Tarea `s5-vacua`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Continúa [`model-s5.md`](model-s5.md).

«Vev» es el valor de un campo en el vacío. «Orden n» quiere decir un término con n vevs; un orden alto es una masa pequeña. «Prohibido» quiere decir a todo orden. Los vevs v van en unidades de 1/√α′.

> **Corregido por [`vacuum-v21.md`](vacuum-v21.md):** los coeficientes de S5c no son genéricos. Una simetría espejo exacta los iguala por parejas. El candidato de 21 vevs no es un vacío, pero hay uno supersimétrico a su lado, y la obstrucción de la sección 3.3 no se aplica allí.

## 1. Resultado

**No hay todavía un vacío completo.** En S5c sí hay un punto que lo tiene casi todo a la vez: protón protegido salvo Q Q Q L, extras visibles pesados, top a orden 2 y un par de Higgs ligero. Cumple los términos D y, a orden 4, los términos F. **El equilibrio se rompe a orden 5.**

1. **La simetría que protege existe en los tres modelos: es la paridad de materia, un Z2.** Prohíbe u d d, Q L d, L L e y L H_u a todo orden, y deja solo la hipercarga. En S5 hay 1 forma de elegirla, en S5b 9 y en S5c 6. *Symbolic, sobre el espectro ya calculado.*
2. **Q Q Q L no se puede prohibir.** Ningún Z3, Z4 ni Z6 = Z2 × Z3 que deje pesar a los extras lo consigue sin dejar otro U(1) o romper los términos D. En el mejor candidato aparece ya a orden 3.
3. **El mejor candidato son 21 vevs de S5c, con la paridad de 40 campos.** El primer término de W llega a orden 6. Octetes y tripletes débiles pesan a orden 5 y el (3,2) a orden 6.
4. **La obstrucción que queda es F a orden 5.** W conserva una simetría R accidental hasta orden 16 en esos 21 vevs. Mientras dura, las ecuaciones F solo tienen solución si se anula cada término de W, y el (3,2) pesa solo si W tiene términos.
5. **S5 queda excluido** dentro de las hipótesis de la sección 4. **S5b no da un top a orden bajo:** en los vevs hallados empieza a orden 5 o más.

## 2. Clasificación

| | 1.º S5c, 21 vevs | S5c, 19 vevs | 2.º S5b, 23 vevs | 3.º S5, 48 campos |
|---|---|---|---|---|
| campos con la paridad elegida | 40 | 24 | 32 | 48 |
| u d d, Q L d, L L e | prohibidos | prohibidos | prohibidos | prohibidos |
| Q Q Q L | orden 3 | orden 5 | **orden 1** | orden 4 |
| D–dᶜ extra, hasta orden | 7 de 7, 4 | 7 de 7, 5 | 8 de 8, 5 | 7 de 7, 4 |
| up | rango 3 a orden 2 | rango 3 a orden 2 | rango 3 a orden 5, con otro H_u | rango 3 a orden 4 |
| down y leptones | rango 3 a orden 2 | rango 3 a orden 4 | rango 1 cúbico, 3 a orden 7 | rango 3 a orden 2 |
| par de Higgs ligero | sí, pesa a orden 11 | sí, a orden 15 | sin masa hasta orden 4; pesa a orden 5 | no: μ a orden 2 |
| primer término de W | orden 6 | orden 5 | orden 5 | orden 3 |
| F resueltas hasta orden | **4** | 3 | 3 | ninguno: infactible |
| **1.** ¿algo prohíbe octetes, tripletes y (3,2) al orden de W? | no: 5, 5 y 6 | no: 5 los tres | no: 5 | no: 4 |
| **2.** Q + Q̄ de V pesan por vevs, sin módulos | **los dos: uno a orden 1, otro a orden 9** | ninguno | no existe esa pareja | no existe esa pareja |
| **2.** triplete de V, en el punto racional | todos pesan, el último a orden 13 | faltan dos | – | – |
| **3.** tamaño de los vevs del top, s y s′ | **los dos libres** | \|s\| ≤ 0,16; s′ libre | – | – |

Las tres primeras columnas son conjuntos concretos de vevs. La de S5 es el caso con todos los campos pares encendidos, porque no hay un conjunto mejor. Los puntos 1, 2 y 3 son los que pidió el coordinador para S5c.

**Lo que falta en el primero:** cancelar F a orden 5; dar masa al segundo Q + Q̄ antes de orden 9; frenar Q Q Q L; y dar masa al par 3 + 3̄ oculto, que con esa paridad no la recibe. También hay que ver si μ a orden 11 basta: con v = 0,16 da unos 10⁹ GeV, demasiado para el Higgs medido sin un ajuste.

## 3. Qué dice cada pieza

### 3.1. La paridad no es B − L rota por carga 2

* Hay una B − L exacta como etiqueta en los tres modelos: 1/3 para Q, −1/3 para u y d, ±1 para los leptones y extras en pares opuestos. *Numerical, programa entero.*
* Muchos campos neutros tienen carga semientera. En los ejemplos hallados, los de carga par no bastan para dejar solo la hipercarga: en S5c dan rango 6 de 8 y en S5b, 9 de 10. En S5 no cumplen los términos D.
* No encontré una B − L estricta compatible con las paridades que pasan, con cargas hasta ±2 o ±4. Es una búsqueda acotada, no una prueba.
* La paridad es un subgrupo discreto de los U(1), así que es una simetría gauge.

### 3.2. El término μ

* **La paridad no prohíbe μ.** H_u H_d es par siempre.
* En S5c lo frena la simetría R: con la paridad de 24, el par especial solo pesa a orden 12 con los 24 campos, el tamaño de W³. En los conjuntos elegidos el par ligero pesa a orden 11 (21 vevs) o 15 (19 vevs). En los otros casos aparece a orden 2 con todo encendido.
* En S5c, ningún otro par H_u–L queda sin masa a todo orden si W tiene términos. Es infactible en los 36 bloques probados de cada paridad. *Numerical, monomios hasta orden 6 y cargas hasta 30.*

### 3.3. La obstrucción

* Sea b el primer orden en que W rompe la R accidental. Con todos los campos pares, b = 11 en S5, 11 o 12 en S5b, y 8, 9 o 16 en S5c.
* Por debajo de b todo W tiene carga R igual a 1. En un punto con todas las F a cero, W también es cero (Euler).
* Con coeficientes genéricos, W = 0 es liso donde ningún vev se anula (Bertini). Las dos cosas juntas obligan a que cada término de W se anule por separado. *Symbolic para coeficientes genéricos.*
* El término de masa del (3,2) tiene las mismas cargas que W, así que en un vacío F-plano solo pesa a orden b o más. Lo mismo vale para el octete y el triplete únicos de S5 y S5b.
* **S5c con 40 campos tiene una salida parcial.** Hay dos octetes y dos tripletes, y la mezcla del uno con el otro no tiene las cargas de W. Pueden pesar aunque W no tenga términos. En los 21 vevs sale a orden 5. En las otras cinco paridades esa mezcla está prohibida.
* Es la situación de W pequeño de [0812.2120](https://ar5iv.labs.arxiv.org/html/0812.2120), que halla soluciones numéricas con vevs menores que 1. Con los 40 campos, b = 8 cae en el orden 7 a 9 que pide `charm-s5c` si g_st ≈ 1. Es una coincidencia: no tengo ese vacío.

Después busqué, con un programa entero, vevs con W sin términos hasta orden 4, F resolubles a orden 3, términos D, todos los pares pesados y un par de Higgs ligero:

| modelo | respuesta |
|---|---|
| S5 | infactible, sin pedir siquiera el top |
| S5b | hay solución en 5 de las 9 paridades sin pedir top; 4 sin decidir. **Infactible en las 9 si la matriz up ha de tener rango 3 con el H_u especial hasta orden 6** |
| S5c, paridad de 40 campos | **hay solución, y sirve hasta orden 4**. Infactible si además los dos Q + Q̄ pesan con cúbicos. Con W ausente también a orden 5 y 6 y F a orden 5: sin decidir (16 minutos) |
| S5c, las dos de 24 campos | hay solución. Infactible si W falta hasta orden 5 |
| S5c, las tres de 27 campos | infactible |

«Resolubles» se decide con el criterio de Bernstein: cada grupo de k ecuaciones debe depender de al menos k direcciones. Vale para coeficientes genéricos. En los 21 vevs hay 8 ecuaciones y 13 direcciones libres.

### 3.4. El top

* El acoplo es y_t = 1,983 g_st³ α′|s s′|, de `top-s5c`.
* Los términos D fijan cuánto pueden valer los vevs. En V los dos cumplen α′|s|² ≤ 0,0507, es decir |s| ≤ 0,225, y así **y_t ≤ 0,10 g_st³**. Coincide con los vevs 0,16 y 0,225 que usa `charm-s5c`.
* En los 21 vevs, las tres parejas que dan el top pueden crecer por direcciones planas, así que esa cota desaparece.
* En los dos conjuntos de la paridad de 24, el vev de θ³ cumple |s| ≤ 0,159 y el de θ¹ puede crecer. Para igualar el top de V hace falta |s′| = 0,32.
* Con la paridad de 24 no existe un conjunto con F a orden 3 en el que crezcan los dos. *Numerical, infactible.*
* He supuesto que las parejas (s, s′) que no están en V tienen el mismo coeficiente.

## 4. Qué está calculado y qué está supuesto

| afirmación | estado |
|---|---|
| paridades, y ausencia de Z3, Z4 y Z6 útiles | symbolic: enumeración completa |
| u d d, Q L d, L L e prohibidos | symbolic |
| órdenes y rangos de la tabla | numerical: reglas de selección, coeficientes sin calcular |
| la R accidental obliga a anular cada término de W | symbolic, con coeficientes genéricos |
| infactibles de 3.3 | numerical: programa entero HiGHS, pares pesados hasta orden 6 |
| cotas de los vevs | numerical, a partir de la traza anómala a un lazo |
| masas de Q + Q̄ en el punto racional | numerical: reglas de selección, sin coeficiente |
| que exista un vacío completo en S5c | conjecture |

**Límites**

* Las reglas dicen qué está permitido, no cuánto vale. Un coeficiente nulo por accidente bajaría un rango.
* La genericidad puede fallar: las copias en puntos fijos equivalentes tienen coeficientes relacionados.
* Solo doy vevs a campos sin carga oculta. Los otros se contaron en la búsqueda de simetrías, no en el resto.
* Los 21 vevs tienen F ~ v⁵ sin cancelar. **No son un vacío:** son un punto de partida.
* La masa del par 3 + 3̄ oculto no la comprobé en los 19 vevs.
* Los rangos cuentan campos por separado; el par ligero es una mezcla y su masa es un orden de magnitud.
* Q Q Q L a orden 3 no basta para el protón si hay superpartículas cerca del TeV.
* No calculé la estabilización de los módulos ni del dilatón.
* Los infactibles son respuestas del programa, sin un certificado racional aparte.
* El ordenador estaba muy cargado y los límites de tiempo son de reloj. «Sin decidir» quiere decir solo eso. La búsqueda de S5c pasó de una hora de reloj, casi toda en espera.

## 5. Títulos propuestos para el registro

* *S5, S5b, S5c: matter parity is an unbroken discrete gauge symmetry on 1, 9 and 6 D-flat singlet supports with only hypercharge left; no Z3, Z4 or Z6 with invariant W also forbids QQQL.* (`symbolic`)
* *S5, S5b, S5c: with an accidental U(1)_R below order b and generic coefficients, F-flatness forces every W monomial below b to vanish, so every mass term with the charges of W, such as the (3,2) pair, vanishes below order b.* (`symbolic`)
* *S5: no D-flat matter-parity vacuum with W starting above order 4, solvable F-terms to order 3, all extra pairs heavy by order 6 and one light Higgs pair.* (`numerical`)
* *S5c: a 21-vev D-flat configuration with matter parity, all extra visible pairs heavy, one light Higgs pair, up rank 3 at order 2 and F-terms solvable to order 4; W starts at order 6 and the octets get mass at order 5.* (`numerical`)
* *S5c, vacuum V: the anomalous D-term bounds the top Yukawa by 0.10 g_st^3.* (`numerical`)

## 6. Cómo repetirlo

    python agents/opus-5.5-high/scripts/e6_s5_vacua.py ORB5 FIELDS LOCUS symmetry
    python agents/opus-5.5-high/scripts/e6_s5_vacua.py ORB5 FIELDS LOCUS table
    python agents/opus-5.5-high/scripts/e6_s5_vacua.py ORB5 FIELDS LOCUS flat

Datos: [`e6_s5_vacua.json`](../data/e6_s5_vacua.json). El modo `flat` se ejecutó por partes, llamando a las mismas funciones. Tres comprobaciones salieron de código auxiliar que no está en el repositorio: la B − L, los 36 bloques de 3.2 y el rango de Q + Q̄ en el punto racional. El Z6 está en el script (`order_six`), pero su recuento no está en los datos. Los 21 vevs son los índices 2, 3, 4, 5, 6, 10, 11, 15, 16, 18, 19, 20, 28, 29, 34, 35, 36, 40, 43, 45 y 46 de `singlets`; sus cargas están en los datos.

**Siguiente paso exacto:** en S5c, con los 21 vevs, calcular los coeficientes de las 8 ecuaciones F de orden 2 a 4 y de los 8 términos de W de orden 6. Con ellos, resolver F = 0 y D = 0 con números en los 40 campos pares, partiendo de ahí. Si no hay solución, hay que buscar en los campos con carga oculta, que aquí no se han usado y podrían además dar masa al par 3 + 3̄.
