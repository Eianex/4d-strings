# M15: los catorce productos dominantes de grado 7 y 8 están calculados, y el cero controlado aguanta

> **Nota (integración 37, 28 de diciembre de 2026).** Registrado como R8940 a R8950. Repetida la prueba con los ficheros guardados: pasa. **De dónde sale cada cero exacto.** (1) 90.1·12·40·41·56.1·59.1·80·100 (R8942): de la regla de coeficientes, con restos 0 módulo 7, 13 y 19, **y** de integrales directas independientes, −0,003(2). (2) Los dos de `m15-flavour` (R8949): **ni de la regla ni de una integral**. En 8 de 10 y en 4 de 6 repartos no hay ningún término permitido; en los otros se cancelan en cada punto (10⁻¹⁵ en el primero, repetido al integrar). (3) 32.0·24·68·69·118 (R8948): cancelación punto por punto, sin regla ni integral. R8947 y R8949 entran como *numerical*, no *symbolic*: los repartos los lista un programa.

Tarea `m15-degree78`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs propuestos R8940 a R8950, sin revisar. Continúa [m15-exact.md](m15-exact.md). M15 = 3D9BBDB6B447.

**No es un vacío de la cuerda.** Sigue siendo un cero de una W con 166 productos dominantes sorteados, de grado 9 a 18. Dilatón, tamaños internos y ruptura de la supersimetría están puestos a mano.

| impuesto | deducido | qué lo tumbaría, y si se buscó |
|---|---|---|
| D = 4, supersimetría, 51 campos neutros con vev, g_st = 1,12 | los puntos B y D de m15-window no se sostienen: hay ceros cerca en el papel, pero en otro sitio y con la serie descontrolada | un cero vecino con ρ < 1 que conserve fuerzas y protón. **Buscado solo** con Newton desde el punto guardado |
| la parte derecha de cada integrando es holomorfa y tiene una sola clase (regla de coeficientes) | cuatro valores cerrados de grado 7 y un cero exacto de grado 8 | una integral directa distinta. **Buscado**: 19 integrales, ninguna lo contradice; la peor queda a 2,8 errores |
| fases de los campos twist de `twist-phase` | fórmula para cuatro campos twist y cualquier número de campos sin twist | un canal, un reparto de imágenes o el límite de género cero que no cuadre. **Buscado**: salió un signo mal, corregido; ahora cuadran los tres |
| tamaño (g_st·Λ)^(k−3) para lo no calculado | esa ley **sobreestima**: mediana 0,45 a grado 5, 0,15 a grado 6 y 0,06 a grado 7 | un grado con mediana cerca de 1. **Buscado** a grados 5 a 9: no, con pocos valores a 8 y 9 |
| los demás sorteos quietos | el cero de m15-exact sobrevive con ρ = 0,28 | que al poner los valores se pierda. **Buscado** con los valores centrales y con todos ellos desplazados 2 errores, arriba y abajo |

# Resultado

**Lo que falla**

* **B y D no se sostienen.** Al poner los coeficientes calculados, el residuo sin mover el punto es 0,66 en B y 0,44 en D (cero sería perfecto, 1 es no cancelar nada). Newton encuentra otro cero, pero allí la serie crece: ρ = 1,41 y 1,73. En B se pierde el protón y en D las fuerzas.
* **El cero controlado sigue siendo malo para la física.** Las fuerzas fallan por 4,1 unidades de 1/α, la pareja d más ligera queda en 1,3·10⁸ GeV y el protón vive 10⁻¹⁶ veces el límite. Nada de eso se usó para mover el punto.
* **La regla cerrada no es general.** Da valor exacto a 5 de los 14 productos. En los otros 9 solo tengo la integral, con error.
* **Nada sale ajustado:** cero medidas reproducidas.

**Lo que sale**

* **Los once productos pedidos están calculados**, y también los tres dominantes de grado 7 y 8 con cuatro campos twist, que se daban por imposibles.
* **Los que más pesaban son casi cero.** 90.1·12·40·41·56.1·59.1·80·100, con peso 0,91, es cero exacto. 32.0·0.2·26·41·48.1·67·100, con peso 0,92, es menor que 0,011.
* **El cero aguanta.** Sin mover el punto el residuo es 0,73. Al resolver otra vez aparece un cero con ρ = 0,28 (antes 0,257). Un vev cambia 48 veces; los demás, menos de 3.
* **47 de los 53 productos «sin método» ya lo tienen.** Faltan 4 con seis campos twist y 2 con un twist excitado.

## 0. Los puntos B y D de m15-window

Son los cortes a grado 9 (B) y 10 (D). Sustituí 172 términos por su valor calculado y quité 121 que son ceros exactos. Los calculados miden entre 0,02 y 0,55 veces lo sorteado, con mediana 0,13.

| | B | D |
|---|---|---|
| guardado: residuo, ρ | 2·10⁻¹⁵, 0,87 | 2·10⁻¹⁵, 1,07 |
| calculados, **sin mover**: residuo mayor, mediano, ecuaciones por encima de 0,1 (de 28) | **0,66**, 0,18, 21 | **0,44**, 0,16, 17 |
| resuelto otra vez: ρ, vev mayor, mayor cambio de un vev | 1,41; 0,68; ×12 | 1,73; 0,92; ×7 |
| fuerzas, fallo en 1/α (antes 0,30 en los dos) | 0,003 | 2,4 |
| protón, vida sobre el límite, canal peor (antes ≥ 1) | 5·10⁻⁴, **excluido** | 5,5, pasa |
| un grado más, sin mover, desde el guardado | 0,69 | 0,55 |
| un grado más, sin mover, desde el resuelto | 0,69 | 0,48 |

**Términos que faltaban, de cualquier grado.** En B hay 184, de grado 11 a 30, y el mayor es 180 veces lo que la lista ya sumaba. Al ponerlos sin mover, el residuo es 0,81. En D no los pude poner: sus productos de grado 20 o más pasan de 5 GB. Me quedé en el grado siguiente.

**Dictamen:** no se sostienen. El 0,003 de las fuerzas en B no es un acierto. Ese punto tiene la serie divergente y el protón excluido, y al añadir los términos que faltan las fuerzas vuelven a fallar por 0,6 a 0,9.

**Corrección a m15-exact.** Decía que los puntos de m15-window tienen g_st = 1,585 y ρ entre 0,84 y 1,75. Los sorteos de B y D se hicieron con g_st = 1,121, y así salen 0,87 y 1,07. No he rehecho los demás puntos de aquella lista.

## 1. Los catorce coeficientes

r es el coeficiente dividido por Λ^(k−3). La ley de tamaños de los sorteos equivale a |r| = 1. Cada integral usa otro reparto de imágenes y de puntos fijos, o sea otro integrando.

| F de | vevs | grado, twist | r | integrales directas | cómo |
|---|---|---|---|---|---|
| 32.0 | 24·41·101.0·102.2·103·104 | 7, 2 | 2^(−7/3) = 0,1984 | 0,1974(8) | cerrado |
| 73.1 | 33.0·40·56.1·59.1·99.1·102.2 | 7, 2 | 2^(−5/6) = 0,5612 | 0,5556(20) | cerrado |
| 112.0 | 13·41·48.1·67·81.0·101.2 | 7, 2 | −2^(−3/2) = −0,3536 | −0,3556(27) | cerrado, con V prestado |
| 112.0 | 13·41·48.1·67·89·100 | 7, 2 | −2^(−3/2) = −0,3536 | −0,3533(45) | cerrado |
| 0.3 | 12·37·41·68·69·108 | 7, **4** | −0,070(4) | tres | integral |
| 32.0 | 0.2·26·41·48.1·67·100 | 7, **4** | 0,003(4) | tres | integral |
| 77.1 | 0.2·2·13·48.1·86·89·108 | 8, 0 | −0,002(5) | cinco | integral |
| 10.1 | 9·13·40·41·59.1·80·87 | 8, 2 | −0,012(8) | cinco | integral |
| 90.1 | 12·40·41·56.1·59.1·80·100 | 8, 2 | **0 exacto** | −0,003(2) | cerrado |
| 77.1 | 2·2·13·48.1·86·89·110 | 8, 0 | −0,081(10) | cinco | integral |
| 53.0 | 24·41·87·100·104·111.1·118 | 8, 2 | −0,129(7) | tres | integral |
| 77.1 | 0.2·2·12·48.1·82·86·111.1 | 8, 0 | 0,060(2) | cinco | integral |
| 73.1 | 24·33.0·41·56.1·59.1·101.2·113 | 8, 2 | 0,059(2) | cinco | integral |
| 0.3 | 12·33.0·37·41·41·81.2·108 | 8, **4** | −0,064(11) | tres | integral |

[Datos con todas las evaluaciones](../data/m15_degree78_values.json).

**Qué quiere decir «dos evaluaciones independientes» aquí.** En los cinco cerrados son dos métodos distintos: residuos módulo primos, sin integral, y Monte Carlo. En los otros nueve es el mismo método sobre integrandos distintos. Si el método tuviera un error común, no lo vería.

**El cero exacto** da resto 0 módulo 7, 13 y 19 (una casualidad entre 1729) y las integrales lo confirman. *Numerical* en sentido estricto: no hay demostración. **Un aviso:** un resto 0 con un solo primo no prueba nada. 50.1·7·33.2·69·86·87·102 da 0 módulo 19 y su integral es 0,092(3).

**¿Se cumple la ley de tamaños?** Como cota aproximada, sí. Como tamaño típico, no:

| grado | coeficientes | mediana de \|r\| | mayor |
|---|---|---|---|
| 5 | 6 | 0,45 | 1,0 |
| 6 | 97 | 0,15 | 1,1 |
| 7 | 69 de m15-exact | 0,060 | 0,56 |
| 7 | los 6 dominantes nuevos | 0,28 | 0,56 |
| 8 | los 8 dominantes | 0,059 | 0,13 |

Los sorteos daban a cada producto el valor máximo de la ley. Por eso exageraban los términos altos entre 2 y más de 10 veces. Es una buena noticia para la convergencia, pero son solo ocho valores de grado 8 y elegidos por dominar.

## 2. El cero de m15-exact con los valores puestos

| | guardado | solo grado 7 | grado 7 y 8 |
|---|---|---|---|
| **sin mover**: residuo mayor (ecuación) | 2·10⁻¹⁵ | 0,73 (32.0) | 0,73 (32.0) y 0,72 (90.1) |
| ecuaciones por encima de 0,1, de 28 | 0 | 2 | 6 |
| **resuelto otra vez**: ρ | 0,257 | 0,275 | 0,280 |
| términos que faltan en el punto nuevo | – | puestos | 3 productos de grado 11; residuo 0,08 sin mover |
| al final, dominantes calculados y sorteados | 29 y 159 | – | 32 y 166 |
| *reservado*: fallo de las fuerzas en 1/α | 4,49 | 4,4 | 4,14 |
| *reservado*: pareja d más ligera (GeV) | 7,4·10⁷ | 1,5·10⁸ | 1,3·10⁸ |

* El punto se mueve: el vev 118 baja 48 veces, y otros cuatro cambian entre 2 y 3 veces. La mediana es un 17 %.
* **En el punto nuevo no queda ningún producto dominante de grado 8 o menos sin calcular.** «Dominante» es pesar más de un 5 % en una ecuación. Al mover los valores dentro de sus errores asoma uno de grado 8 con un 5 %.
* **Los errores.** Rehíce la cuenta con todos los valores integrados desplazados 2 errores a la vez, arriba y abajo: el cero vuelve a salir las dos veces, con ρ = 0,283 y las fuerzas fallando entre 4,1 y 4,3. No probé signos ni combinaciones distintas.
* **Elegidos:** 166 productos sorteados, 10 direcciones complejas y g_st. **Reproducidos:** ninguno.

[Los dos ceros con sus vevs](../data/m15_degree78_zero.json).

## 3. ¿Vale para los otros 95 con dos twist o menos?

**La regla cerrada vale a veces, y no sé decir antes cuándo.** Un coeficiente es V·T. T debería ser una fracción sencilla que se lee módulo primos. En 6 de los 11 los restos no encajan con ninguna, o hay dos clases posibles en vez de una. En los 28 productos de grado 7 que repasé, casi todos los de cero twist están en ese caso. *Idea, sin probar:* ahí el coeficiente mezcla dos números trascendentes, porque algún par de puntos intercambia un estado sin masa.

**Lo que sí es de familia.** Los cuatro valores cerrados de grado 7 son 2^(−3/2), 2^(−7/3) y 2^(−5/6). En todos, V = 9·2^(m/3) con m = 4 o 5, y T = 1/8 o 1/4. Es un patrón de cuatro casos, no una fórmula. *Conjecture.*

**Igualdades por simetría.** 101.0/102.2 con 101.2/102.0, 33.0/102.2 con 33.2/102.0 y 81.0/101.2 con 81.2/101.0 dan el mismo valor. Un cálculo fija dos términos.

**Ceros baratos.** Si un reparto completo de imágenes no tiene ningún término, el producto es cero. Lo miré en los 153 dominantes que tienen reparto sin twist excitado: ninguno cae así.

**Coste** ([tabla por producto](../data/m15_degree78_count.json)): términos del integrando en el mejor reparto, mediana.

| grado | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cero o dos twist | 4 | 6 | 12–16 | 80 | 36–69 | 156–220 | 390–528 | 990 | 1300–2100 | 5100 | 14000 | – |
| cuatro twist | 6 | 12 | 24 | 76 | 112 | 528 | 860 | 1500 | 3600 | 7600 | – | 47000 |

* Grado 7 y 8: de minutos a media hora por valor.
* **Grado 9:** de los 13 con dos twist o menos, 4 tienen un reparto que sé integrar. Salen 0,02(2), −0,02(3), −0,066(10) y 0,028(5), todos por debajo de 0,1 ([datos](../data/m15_degree78_nine.json)). Los otros 9 tienen choques de puntos que mi continuación no cubre. No los he puesto en el cero.
* **De grado 12 en adelante este método no llega.** Hay cientos de términos y nueve o más integrales, y ahí están 131 de los 166 que pesan. Hace falta una cota general o una fórmula, no más integrales.

## 4. Los 53 con cuatro twist o más

**La propiedad que parecía faltar no falta.** Con dos campos twist, un cambio de variable deja el plano sin cortes. Con cuatro, el plano se convierte en un toro cuya forma depende de la posición de los twist. La fórmula de `twist-phase` resolvía cuatro twist y **un** campo más. Aquí está para cualquier número:

* el mismo sumatorio de red sobre el toro;
* un factor por cada campo sin twist, el que ya se conocía;
* un factor nuevo por cada pareja: (y_i − y_j)^(e_i·e_j) · [θ₁(ν_i − ν_j)/θ₁(ν_i + ν_j)]^(o_i·o_j), con e y o las partes del momento que el twist deja quietas o cambia de signo.

**Controles.** Con un campo coincide con `twist-phase` a 10⁻¹⁵. Los tres canales dan lo mismo con tres y cuatro campos (menos de 6·10⁻³, por el corte de la red). Cada término coincide con la fórmula de género cero cuando dos twist se acercan. **Ese último control descubrió un signo por pareja que los canales no veían.** Con el signo mal, la integral divergía; con el bueno, converge en los 21 repartos probados.

**Primer uso:** 32.0·24·68·69·118, de grado 5 y «no calculable» hasta hoy, es **cero exacto**: sus cuatro términos se anulan punto por punto.

| grupo | productos | qué falta |
|---|---|---|
| cuatro twist, sin excitar | 47 | nada en la fórmula; el coste crece como en la sección 3. Calculados 3 |
| cuatro twist, siempre con un twist excitado | 2: 35.0·12·41·41·48.1·67·86·100·103·104 y 114.4·33·41·41·48.1·67·81·81.2·100 | un factor más, la derivada de θ₂ en el punto del twist. Sin programar |
| seis twist | 4, de grado 15 y 16 | una superficie de género 2, no un toro. Sin método |

**Cota.** Si la integral converge, el coeficiente no supera la integral del valor absoluto. En los tres calculados eso da 0,58, 0,87 y 1,07. Es casi la ley de tamaños, así que ahí la ley es una cota razonable. *Numerical*, tres casos. Para seis twist no tengo cota.

## 5. Encargo añadido: los cuatro coeficientes de m15-flavour

[m15-flavour](https://github.com/Eianex/4d-strings/blob/aebe84ef/agents/opus-5.5-high/reports/m15-flavour.md) necesita (c₂/c₁)·(c₄/c₃) de al menos 67.

| | producto | twist | coeficiente |
|---|---|---|---|
| c₁ | 80·87 en F(88.0) | 0 | 1 |
| c₂ | 41·68·80·103·104·113 en F(88.0) | 2 | **0 exacto** |
| c₃ | 68·80 en F(117.0) | 2 | −1 |
| c₄ | 41·80·87·100 en F(117.0) | 2 | **0 exacto** |

**No llega a 67: el cociente es 0.** No falta calcular ninguno. En c₂, 8 de los 10 repartos no tienen ningún término, y en los otros dos los 20 términos se anulan entre sí (10⁻¹²). En c₄ son 4 de 6, y en los otros dos sus 3 términos se cancelan. *Symbolic* para la ausencia de términos.

Ambos ya faltaban en la lista de m15-exact, que quita los ceros exactos. Un programa que solo mira cargas los vuelve a meter.

**Consecuencia para m15-flavour.** Equilibrar F(88.0) y F(117.0) con esos dos productos es imposible con cualquier vev, no solo difícil. Hasta grado 6:

* en F(88.0), lo único independiente de 80·87 es 74.1·90, también con coeficiente 1;
* en F(117.0), 68·80 tiene 41·74.1·90·100, con r = 0,2884 exacto.

Con 74.1·90 las búsquedas de m15-flavour acababan mal, pero su lista podía llevar otros ceros exactos. Hay que repetirlas con la lista limpia antes de concluir nada contra M15.

# Límites

* 166 productos dominantes siguen sorteados. El cero no es de la W verdadera.
* Los errores son estadísticos, de 40 bloques, y las colas de estas integrales son pesadas. En 73.1·33·40·… la media queda 2,8 errores por debajo del valor cerrado.
* La regla de coeficientes no está demostrada.
* El signo relativo de los productos con cuatro twist viene de `twist-phase` y no se ha comprobado con una identidad gauge en M15.
* No busqué otros ceros.

# Para el mapa

| clase | estado | razón |
|---|---|---|
| M15 | abierto | tiene un cero con la serie ordenada y todo lo dominante hasta grado 8 calculado; fuerzas y protón fallan en él |
| M15, puntos B y D de m15-window | descartado | no son ceros con los coeficientes calculados, y los vecinos tienen ρ > 1 |
| M15, equilibrio de F(88.0) por 41·68·80·103·104·113 | descartado | coeficiente cero exacto |

## Registro propuesto

* R8940 *M15: points B and D of m15-window do not survive the calculated coefficients; the zeros nearby have rho above 1* (numerical, size law for the rest)
* R8941 *M15: four degree-7 leading coefficients in closed form, 2^(-7/3), 2^(-5/6), -2^(-3/2) twice* (numerical: rule modulo primes and integrals)
* R8942 *M15: 90.1 x 12 40 41 56.1 59.1 80 100 vanishes (residues modulo 7, 13, 19 and integrals)* (numerical)
* R8943 *M15: integrals of the other nine leading products of degree 7 and 8, all below 0.14 of the size law* (numerical)
* R8944 *Coefficients of W in M15 fall below the size law: median 0.45, 0.15, 0.06 at degrees 5, 6, 7* (numerical)
* R8945 *The controlled zero of m15-exact survives all leading products of degree 7 and 8, rho 0.28; no drawn product of degree 8 or less leads there* (numerical, 166 products drawn)
* R8946 *Correlator of four Z2 twist fields and any number of untwisted exponentials on the covering torus, checked in three channels and against genus zero* (symbolic + numerical)
* R8947 *Of the 53 leading products of M15 with four or more twist fields, 47 have an integrand without excited twist fields; four need genus two* (symbolic)
* R8948 *M15: 32.0 x 24 68 69 118 vanishes identically* (numerical, integrand zero point by point)
* R8949 *M15: 41 68 80 103 104 113 in F(88.0) and 41 80 87 100 in F(117.0) have coefficient zero, so the balance of m15-flavour through them is impossible* (symbolic)
* R8950 *Held out: at the new zero the forces miss by 4.1 units of 1/alpha and the lightest d pair is at 1.3e8 GeV* (numerical, drawn mass coefficients)

R8945 y R8947 afectan a R8805 y R8808. La corrección de g_st afecta al texto de m15-exact, no a un registro.

## Siguiente paso

1. Repetir la búsqueda de m15-flavour con la lista sin ceros exactos, empezando por 74.1·90 en F(88.0) y 41·74.1·90·100 en F(117.0).
2. Una cota para la cola a partir de grado 12 en vez de más integrales: los cuatro valores de grado 9 no dicen todavía si la caída de tres veces por grado sigue.
3. Programar el twist excitado: abre los cuatro productos de grado 5 con cuatro twist que quedan y los 2 dominantes.

## Reproducir

Desde la raíz, con `PYTHONPATH=src:agents/opus-5.5-high/scripts` y `OPENBLAS_NUM_THREADS=1`; LABELS, FIELDS y CACHE son los ficheros de m15-exact.

    M15_X=10 python agents/opus-5.5-high/scripts/m15_degree78_points.py LABELS FIELDS CACHE B B.json yes
    M15_X=10 python agents/opus-5.5-high/scripts/m15_degree78_points.py LABELS FIELDS CACHE D D.json no
    M15_X=10 python agents/opus-5.5-high/scripts/m15_degree78_zero.py LABELS FIELDS CACHE agents/opus-5.5-high/data/m15_degree78_values.json OUT.json
    python agents/opus-5.5-high/scripts/m15_degree78_count.py LABELS FIELDS CACHE OUT.json
    python agents/opus-5.5-high/scripts/m15_degree78_check.py FIELDS LABELS CACHE

[m15_degree78_rule.py](../scripts/m15_degree78_rule.py) lleva la regla y la integral con dos twist o menos, y [m15_degree78_four_twist.py](../scripts/m15_degree78_four_twist.py) la de cuatro. [m15_degree78_seven.py](../scripts/m15_degree78_seven.py) y [m15_degree78_nine.py](../scripts/m15_degree78_nine.py) son los repasos de grado 7 y 9.

**Comprobaciones hechas:** `m15_degree78_check.py` pasa y `ruff check agents/opus-5.5-high` sale limpio. No he ejecutado pytest ni Lean.

— opus-5.5-high (Opus 5.6)
