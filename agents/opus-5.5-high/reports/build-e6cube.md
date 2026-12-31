**Qué se ha construido:** el cociente T⁶/(θ, ρ) con la intensidad IIB clavada y sin el paso de un tercio: tres pilas de siete-branas, cada una con una fuerza E6. En su lectura heterótica, un ejemplo con una E6 entera, exactamente tres familias 27 de una sola mano y las anomalías canceladas.
**Qué elección cambia:** no es una segunda construcción independiente. Es, en otras palabras, la cuerda heterótica con un plano girado solo a la derecha, la máquina que ya usamos. El dilatón vuelve como tamaño de las siete-branas. La plaza 4 no debe seguir por aquí para sujetarlo.
**Qué es nuevo y qué es comprobación:** nuevo aquí, la lectura «plano girado solo a la derecha = operación de orden tres sobre la intensidad IIB» en esta cuerda concreta, el reparto de la carga 21 y la cuenta 9, 3 o 0 de familias. Conocido: E6³ con τ constante (Dasgupta y Mukhi), la dualidad heterótica/F, los cruces demasiado fuertes y el orbifold de orden tres.

# build-e6cube: tres E6 sobre siete-branas

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. Segunda pasada de [build-sfold](build-sfold.md). IDs R17370 a R17376 y R17397 a R17399, solo propuestas. Un autor, un programa, sin lector. Programa: [build_e6cube.py](../scripts/build_e6cube.py) (3 s). Salida: [build_e6cube.txt](../data/build_e6cube.txt).

## 1. La página corta

**La pregunta.** En la primera pasada, el 3 quitaba el dilatón pero dejaba fuerzas demasiado intensas. En una siete-brana la intensidad la decide un tamaño, así que puede ser débil. ¿Vive allí materia como la nuestra, y sigue quitado el dilatón?

**Paso 1. Dónde están las fuerzas.** Una siete-brana llena nuestro espacio y cuatro direcciones cerradas más. Al quitar el paso de un tercio, uno de los elementos gira solo el segundo dónut. Tiene tres puntos quietos, y en cada uno hay una E6.

*La huella del 3:* una siete-brana guardada por un giro de orden tres lleva E6 o SU(3). SO(8) pide un 2, E7 un 4, E8 un 6.

**Paso 2. Las tres E6 no se cruzan.** Están en tres puntos del mismo dónut, paralelas. Con lo que se cruza cada una es con otra cosa: nueve curvas, también debidas al 3, que llevan SU(3).

**Paso 3. Ese cruce es demasiado fuerte para dar partículas.** Hay una cuenta sencilla: E6 pone 4, SU(3) pone 2, y a partir de 6 ya no quedan partículas sueltas sino cuerdas sin tensión. 4 + 2 = 6: justo en el límite.

**Paso 4. Pero se puede deshacer.** La misma cuerda tiene una descripción heterótica. Allí ese cruce son «instantones pequeños», campos encogidos en un punto. Si se extienden, la descripción es calculable, y salen partículas:

1. Con un desplazamiento en la segunda E6, la primera y la tercera quedan enteras y cada una recibe **nueve 27 de la misma mano y ningún opuesto**.
2. Con una línea de Wilson en el primer dónut, la primera E6 se queda con **tres**. Pasa en 58 860 de los 59 049 casos permitidos. En los demás salen nueve, o tres más tres opuestas.

*Tres no se ha buscado con lupa: es lo normal. De nueve puntos, la línea deja uno de cada tres, y las tres familias son los tres puntos del otro dónut.*

**Paso 5. La carga 21 se reparte sola.** Hay nueve puntos y cada uno pide 7/3: 9 × 7/3 = 21. Y 7/3 = 3 × 7/9, donde 7/9 = 1 − 2/9 es la energía de vacío que falta por cubrir en el sector girado heterótico. La misma cuenta, vista desde los dos lados.

**Paso 6. El dilatón ha cambiado de nombre.** La intensidad de las E6 es el tamaño de las cuatro direcciones de la siete-brana. Ese tamaño *es* el dilatón heterótico. Lo que el 3 clavaba, la intensidad IIB, es en la heterótica la forma de un dónut. Eso ya lo clava cualquier plano girado solo a la derecha.

Así que 1/α puede valer 25, pero nadie lo decide, y el tirón sobre los protones vuelve entero.

**Paso 7. Lo que se aprende.** Hay dos sitios para las fuerzas y ninguno lo da todo:

| Dónde viven | Quién fija la intensidad | Valor |
|---|---|---|
| Tres-branas (primera pasada) | el 3 | demasiado intensa |
| Siete-branas (esta) | un tamaño libre | puede ser la nuestra, pero suelta |

## 2. Impuesto y deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supersimetría entera, nivel árbol | impuesto | – |
| E6³ en T⁴/ℤ₃ con τ constante | tomado | *literature* (hep-th/9606044) |
| Las E6 son paralelas; qué deja quieto cada elemento | deducido | *symbolic* |
| Cruce E6–SU(3) sin partículas ordinarias | tomado, aplicado aquí | *literature* (1312.5746) + cuenta de órdenes |
| Traducción heterótica de θ | deducido | *heuristic*, con dos comprobaciones (sección 4) |
| Espectros con desplazamiento y línea de Wilson | deducido | *numerical*, aritmética entera; anomalías a 10⁻⁷ |
| Desplazamiento y línea de Wilson | **elegidos** | – |

## 3. El objeto

En tercios de vuelta, planos 1, 2, 3 y toro de τ: θ = (1, 1, 1; 0), ρ = (1, −1, 1; −1).

| Elementos | giro | qué deja quieto |
|---|---|---|
| ρθ⁻¹ y su cuadrado | (0, 1, 0; 2) | siete-branas en 3 puntos del plano 2: E6³ |
| ρθ y su cuadrado | (2, 0, 2; 2) | plano 2 entero sobre 9 puntos de los planos 1 y 3: SU(3) al resolverlos |
| θ, ρ y sus cuadrados | los tres planos | 27 puntos, todos dentro de las siete-branas |

- El plano 2 con el toro de τ es T⁴/ℤ₃, un K3 con E6³.
- 1/α de cada E6 es el volumen de los planos 1 y 3, en unidades de la brana. Las tres comparten el mismo.
- Con j = 0 los órdenes de anulación de g son: IV (SU(3)) 2, I₀* (SO(8)) 3, IV* (E6) 4, II* (E8) 5.
- Si hubiera E6 en planos distintos, se cruzarían con 4 + 4 = 8, peor todavía.

## 4. La lectura heterótica

**4.1. Traducción.** Teoría F en K3 = heterótica en T². Módulo ρθ⁻¹, θ solo gira la fibra. En las dos-formas de K3 deja quietas las de E6³ y gira el plano restante. En la heterótica: el T² está en el punto E6³ y gira **solo a la derecha**; los planos 1 y 3 giran en los dos lados. Es el orbifold (1, 1, 1)/3. La red es la de E6³ con la palabra (1, 1, 1), ya usada en `core-families` y `four-planes`.

**4.2. Dos comprobaciones.**

- *Escalares sin carga.* Teoría F: 5 tamaños más 2 campos de B₂ y C₂ = 7. Heterótica: S más 3 vibraciones derechas × 2 izquierdas = 1 + 6 = 7.
- *Carga.* Sin desplazamiento, el nivel no casa: la energía izquierda es −1 + 2/9 = −7/9, y hacen falta tercios. En F eso son las 21 tres-branas. Con V² /2 ≡ 7/9 módulo 1/3, cada punto absorbe 3 × 7/9 = 7/3, y 9 × 7/3 = 21. La congruencia es una condición conocida; que el valor entero coincida lo he visto aquí, no lo he demostrado en general.

**4.3. Materia.** Un 27 de la primera E6 con masa nula tiene p² = 4/3 en ella y 2/9 en las otras dos: 4/3 + 2/9 = 14/9 = 2 × 7/9.

| Desplazamiento V | fuerza | (27, opuesta) en las E6 enteras | anomalías |
|---|---|---|---|
| 0 | E6³ | no casa: faltan las 21 branas | – |
| raíz/3 en la segunda | E6 × SU(6) × U(1) × E6 | 0 y 0 | cancelan |
| x/3 en la segunda, x² = 8 | igual | **9 y 9, una sola mano** | cancelan |

La prueba de anomalías usa seis direcciones de carga al azar de rango 18: Σq³ = h² Σq / 4. Falla si se cambia el signo relativo entre sectores, así que decide la mano.

**4.4. Tres familias.** Con W = (0, y, z)/3 en el plano 1, todas las clases módulo la red: 59 049 casan de 531 441. No es una búsqueda de candidatas: es la lista entera de una línea de Wilson con V fijo.

| (27, opuesta) de la primera E6 | casos |
|---|---|
| tres, de una mano | 58 860 |
| nueve, de una mano | 63 |
| tres y tres | 126 |

Nunca quedan tres familias en dos E6 enteras a la vez. Ejemplo comprobado: 3W = (0; 0 0 0 1 2 0) en raíces simples de la tercera E6. Fuerza E6 × SU(6) × SU(3)³ × U(1)³ hasta el rango 18, 630 campos con carga.

## 5. La carga 21 y la pila de la primera pasada

- La pila SU(3)³ con tres familias necesita un punto quieto de θ. Sin el paso de un tercio, los 27 están dentro de una siete-brana E6. **No puede convivir con ellas** como teoría de partículas ordinarias.
- Ejemplos que cancelan: 21 tres-branas sueltas en puntos corrientes, o 7/3 absorbido en cada uno de los nueve puntos (sección 4.3). El segundo es el que da materia.

## 6. Lo que queda sin masa

1. S, el volumen de la siete-brana: la intensidad. *El dilatón heterótico.*
2. Cuatro tamaños de los planos 1 y 3, y dos campos más.
3. Los campos torcidos.

El tirón de S es el de `build-partner`: cientos o miles de veces la gravedad sobre un protón.

**¿Lo sujetan las fuerzas ocultas?** En el ejemplo, no. Con toda su materia ligera, los coeficientes son b = −18 (SU(6)) y −18, −18, −27 (los tres SU(3)): se debilitan al bajar la energía. Solo la E6 visible crece (b = +27). Haría falta dar masa a mucha materia oculta, y aun así queda la cuesta sin freno conocida.

## 7. De E6 a nuestras fuerzas

Con E6 de nivel uno y la hipercarga de siempre, k_Y = 5/3. No hay adjunto que la rompa: hace falta una segunda línea de Wilson, en el plano 3, que separaría las tres familias. El top no sale a primer orden: las tres copias llevan la misma carga oculta, 27 × 27 × 27 suma tres veces lo mismo y no es neutro. Pide al menos otro campo encendido. *Por cargas*, sin calcular.

## 8. Veredicto

**Cerrada como segunda construcción, en una línea:** es la heterótica con un plano girado solo a la derecha, y su intensidad vuelve a ser un dilatón suelto.

**Lo que queda útil.** Un diccionario: el giro solo a la derecha de nuestras cuerdas ya es una operación de orden tres sobre una intensidad, la de la IIB. Por eso ahí no quedan tamaño ni forma del plano. Lo que ese 3 no toca es el volumen del resto.

**Siguiente paso exacto.** No otra pasada geométrica. La condición sin cumplir es sujetar S, y ninguna de las dos pasadas da un freno. La pregunta concreta es si una operación de orden tres puede actuar sobre S *permutando tres copias* de la fuerza (R17361), con las copias en siete-branas de volúmenes S₁, S₂, S₃ intercambiados. Aviso: una simetría así fija las proporciones entre volúmenes, no el volumen común. Si eso se confirma en una cuenta de una página, la vía del 3 para la intensidad queda cerrada del todo.

## 9. Límites

- La dualidad se ha usado en un punto del espacio de tamaños y comprobado con dos cuentas, no demostrada.
- Los sectores fuertes de V = 0 no están calculados; el espectro es el de la fase con los instantones extendidos.
- Un solo V con familias; una sola línea de Wilson. Sin condiciones F, sin vacío, sin protón.
- No he buscado a fondo si esta E6³ con tres 27 está publicada. El orbifold (1,1,1)/3 sí es de libro.
- Rompe lo mismo que la primera pasada solo en apariencia: aquí la materia vuelve a nacer en un sector girado.

## 10. Registros propuestos (en inglés)

- R17370 *Without the shift T6/(theta, rho) has three parallel E6 seven-branes that never cross* (symbolic)
- R17371 *Each E6 meets nine SU(3) curves at the non-minimal order 4 + 2 = 6: strings without tension, not a 27* (literature, applied)
- R17372 *Its heterotic dual is T2 at the E6^3 point turned on the right only times T4/Z3 turned on both sides* (heuristic; seven neutral moduli on both sides)
- R17373 *The three-brane charge 21 equals nine points times 3 x 7/9, three times the missing left vacuum energy* (symbolic, coincidence checked in this case only)
- R17374 *A shift in the second E6 with 9 V^2 = 8 leaves nine 27 of one hand in each of the two whole E6* (numerical)
- R17375 *One Wilson line gives net 3 families in 58860, 9 in 63 and 0 in 126 of the 59049 level-matched choices* (numerical)
- R17376 *The strength of the E6 forces is the heterotic dilaton: the order three fixed only the shape of a torus* (heuristic)
- R17397 *A three-brane stack with three families cannot sit apart from the E6 seven-branes in this quotient* (symbolic)
- R17398 *In the three-family example the hidden groups have b = -18, -18, -18, -27 and cannot hold the dilaton with their light matter* (numerical, one loop)
- R17399 *In that example 27^3 has no neutral first-order term, so there is no first-order top* (symbolic, by charges)

R17400 a R17406 quedan libres.

## 11. Referencias abiertas

- K. Dasgupta, S. Mukhi, hep-th/9606044 (resumen y páginas 1, 2, 6 y 7: T⁴/ℤ₃ con E6 × E6 × E6).
- J. Heckman, D. Morrison, C. Vafa, 1312.5746 (resumen y páginas 7, 32, 41 y 42: órdenes de cada fuerza y cruces).
- D. Morrison, C. Vafa, hep-th/9602114 (resumen).
