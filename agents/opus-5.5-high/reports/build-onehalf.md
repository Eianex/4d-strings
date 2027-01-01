# build-onehalf: la tercera familia sola en su mitad

1. **Qué se ha construido.** Las matrices de masas que salen de un solo signo de la cuerda, la mitad donde nace cada campo, escritas a mano antes de mirar. Y sus órdenes en las nueve cuerdas que no caen.
2. **Qué cambia.** *La idea de un solo tamaño y para bottom, tau y V_cb no se cumple en ninguna de las nueve.* La forma de las matrices sí sale tal como se predijo en 3:1, 16:17 y 17:20. Falla el tamaño: el strange sale más pesado que el bottom, o la tercera familia deja de estar sola. Queda un requisito exacto para las cuerdas de una sola operación.
3. **Nuevo:** la regla de la mano del Higgs, que quita la masa directa del bottom, y **17:20**, que no cae y enciende primero neutros. **Comprobación:** los repartos por mitades de build-noright y las fuerzas con masas libres.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18539 a R18547, solo propuestas. Un autor, sin lector. *Las secciones A y B se subieron antes de calcular (4b6ccae4 y 43e74208) y no se han tocado;* sus correcciones están en la sección 1. Datos: `data/build_onehalf.txt`. Código: `scripts/build_onehalf.py`.

## Para el propietario, por pasos

**Paso 1. La idea.** La cuerda tiene dos mitades. En las que no caen, dos familias nacen en una y la tercera en la otra. Un campo que cambia de mitad, de tamaño y, sería el único puente. Si y es pequeño, la tercera familia se mezcla poco. La pregunta: ¿da ese y *también* las masas del bottom y del tau?

**Paso 2. A mano, primer intento: no.** Con las mitades solas, el bottom vive en la misma mitad que el top. Nada le impide pesar como él.

**Paso 3. A mano, segundo intento: sí.** Faltaba un detalle. Un Higgs corriente tiene una mano. Si da masa al *top* en una mitad, su conjugado solo puede dársela a los *down* de la otra. Así:

    top           1
    bottom, tau   y
    V_cb          y
    charm         y²

Medido, a la escala de la cuerda: bottom ÷ top 0,014; tau ÷ top 0,024; V_cb 0,04; raíz de charm ÷ top 0,06. *Los cuatro alrededor de 0,03.* Prometía.

**Paso 4. En las cuerdas, la forma aparece.** En 3:1, 16:17 y 17:20 los ceros están donde la mano los ponía:

- ningún up de las dos familias juntas recibe masa directa: 0 de 4 casillas;
- ningún down de la mitad del top la recibe: 0 de 20 en 16:17 y 17:20.

**Paso 5. El tamaño falla.** El mismo Higgs sí da masa a los down de las *otras* dos familias. Llamo x al tamaño de los campos corrientes encendidos:

| | bottom | strange |
|---|---|---|
| 3:1 | y · x | x |
| 16:17 | y · x | x² |
| 17:20 | y · x² | x² |

En 3:1 y 17:20 el strange gana siempre, porque y es menor que uno. En 16:17 haría falta y mayor que x. Pero si y pasa de x, las parejas de quarks de más se casan de otra manera y *la tercera familia deja de estar sola*. Las dos condiciones se excluyen.

**Paso 6. Qué mató la idea.** No fue la falta de campos puente: los hay, neutros, y varios quieren encenderse solos. Fue el strange.

**Paso 7. Lo que queda: 17:20.** Entre las nueve es la mejor por energía:

- no cae;
- lo primero que enciende son dos neutros, −0,017, y no rompe ninguna fuerza;
- con color, lo más bajo que he encontrado es −0,005.

*Le falta mucho:* nuestras fuerzas van dentro de SU(6) × SU(2), y nada la rompe por sí solo. Sus masas fallan por el paso 5.

**Paso 8. Qué decisión permite.** Pedir a las cuerdas de una sola operación esto:

1. el Q, el u y el e de la tercera familia, solos en una mitad;
2. todos los d y los L ligeros en la otra, con los demás;
3. **ningún producto Q · d · Higgs entre las dos familias juntas, hasta un tamaño de 3 · 10⁻⁴ del top.** *Es la condición que falta en todas las nuestras.*

Mapa:

- un solo tamaño y para bottom, tau y V_cb · **cerrada en las nueve cuerdas** · abierta como requisito con el punto 3
- 17:20 · **abierta, la mejor por energía** · falta romper SU(6), y sus masas
- 16:17 y 3:1 · apartadas · encienden antes campos con fuerza débil
- 0:14 · apartada · una familia distinta recibe masas directas en cada mitad

## 1. Correcciones a las secciones A y B

- **B, la mano.** Dije que la mitad − pide siempre la mano contraria. *No siempre.* Hay fermiones de la mitad − con etiqueta 3 y otros con −9. Dos de etiqueta 3 piden la mano −; uno de cada, la mano +. `symbolic`. La regla sale limpia solo si no entra ninguno con −9. Cumplen 3:1, 16:17, 17:20 y 0:14. No cumplen 10:19, 9:18 ni 8:20. En 15:1 y 12:1 no hay familia sola que probar.
- **B, condición 1.** Era la decisiva, y se viola.
- **B, condición 2** (que falte Q₁₂ · d₃): se cumple de otra forma. Los tres d ligeros nacen en la mitad +, también en 16:17 y 17:20, mientras y < x. El espejo que sobra se lleva el d₃.
- **A, reparto (4,−1).** Se cumple: en 8:20 y 15:1 los tres Q ligeros salen de la mitad +.

## 2. Las nueve cuerdas

**Método** (`numerical`). Enciendo el mayor conjunto de neutros corrientes con D = 0 y sin ningún F de un solo término. En la misma mitad uso los productos de la cuerda madre, con etiquetas de la derecha. Entre mitades, un neutro de la división sin cargas nuestras en su multiplete y neutros corrientes: *solo cargas de la izquierda, condición necesaria*. Después caso las parejas de más al orden más bajo y leo las tres familias que quedan. Un solo Higgs ligero: cada H_u corriente con top, y su conjugado para down y leptón.

| | reparto | top solo en la familia sola | H_u* da down o leptón a primer orden | forma de B |
|---|---|---|---|---|
| **3:1** | (2,1) | sí | ninguno | **sí** |
| **16:17** | (2,1) | sí | ninguno | **sí** |
| **17:20** | (2,1) | sí | ninguno | **sí** |
| 0:14 | (2,1) | no, en las dos mitades | sí, en la mitad contraria | sí, pero B ~ 1 |
| 10:19 | (2,1) | sí | sí, en la misma | no |
| 9:18 | (2,1) | sí | sí, en la misma | no |
| 8:20 | (4,−1) | no hay familia sola | sí | no |
| 15:1 | (4,−1) | no hay familia sola | sí | no |
| 12:1 | Q,u,e juntas; d,L en la otra | no hay familia sola | ninguno | bottom ~ y, sin V_cb |

- El Q, el u y el e de la familia sola nacen en la mitad −. Los tres d y los tres L ligeros, en la +. *Es el caso 2 de la sección A mezclado con el 1:* un 10 de SU(5) solo, y los tres 5̄ con los otros dos 10.
- Con ese conjunto, en 3:1, 0:14, 16:17, 17:20, 10:19, 9:18 y 15:1 quedan solo nuestras ocho raíces y SU(8).

**Las matrices, con y < x** (filas Q o L; la familia sola, en último lugar):

16:17, H_u 47

    up   y²x  y²x  yx  |  down  x²  x²  x²  |  leptón  x²  x²  yx
         y²x  y²x  yx  |        x²  x²  x²  |          x²  x²  yx
         yx   yx   1   |        yx  yx  yx  |          x³  x³  yx²

17:20, H_u 66

    up   y²   y²   yx  |  down  x²   x²   y²x |  leptón  x²  x²  yx
         y²   y²   yx  |        x²   x²   y²x |          x²  x²  yx
         yx   yx   1   |        yx²  yx²  yx² |          x²  x²  yx

3:1, H_u 48

    up   y²x  y²x  yx² |  down  x   x⁴  x   |  leptón  x  x  yx
         y²x  y²x  yx² |        x   x⁴  x   |          x  x  yx
         yx   yx   1   |        yx  yx  yx  |          x  x  yx

**Por qué no hay tamaño que valga.**

1. 3:1 y 17:20: strange ÷ bottom = 1 ÷ y, mayor que uno.
2. 16:17: strange ÷ bottom = x ÷ y. El dato es 0,02, así que y = 50 x. Con bottom ÷ top = yx = 0,014 sale x = 0,017 e y = 0,84.
3. Pero con y > x el programa cambia de parejas: los Q ligeros pasan de las mitades (+,+,−) a (+,−,−). El bottom queda en el Q de la mitad + y el top en uno de la −. *Entonces V_tb es pequeño, y no es nuestro mundo.* Comprobado con y = x^0,04, x^0,49, x^0,91 y x^1,07: el cambio está en y = x. `numerical`
4. En 3:1 y 17:20, con y cercano a uno, pasa lo mismo o salen bottom y strange del mismo orden.

**Límite.** Son órdenes: un número de delante pequeño puede salvar un factor de 3, no uno de 50. Un segundo Higgs ligero para los down cambiaría la cuenta. No lo he mirado.

**Azar.** El reparto 2 + 1 no dice nada: sale seis de ocho veces. Que el top caiga en la familia sola es una de tres. Pasa en cinco de seis, pero 3:1, 16:17 y 17:20 tienen el mismo contenido: *son como tres casos, no cinco.*

## 3. ¿Hay con qué hacer y? (`numerical`, regla de signos)

| | neutros de la división sin cargas nuestras | con masa² negativa | la más baja |
|---|---:|---:|---:|
| 3:1 | 124 | 28 | −0,089 |
| 16:17 | 92 | 24 | −0,093 |
| 17:20 | 92 | 8 | −0,099 |
| 0:14 | 108 | 20 | −0,073 |
| 9:18 | 112 | 16 | −0,035 |
| 10:19 | 112 | **0** | positiva |

- **Sí los hay,** y no tocan la fuerza débil. En 16:17 y 17:20 los negativos unen a primer orden los Q, u, d, L y e de las dos familias con espejos de la otra mitad: *la mezcla se enciende sola.*
- **No serían pequeños.** Un campo empujado por un lazo crece hasta que algo lo frena, y no conozco ningún freno en y = 0,03. `heuristic`
- En 10:19 todos son positivos: y no se enciende.

## 4. Quién se enciende primero (`numerical`, solo campos corrientes)

| | neutros | con débil | con color |
|---|---:|---:|---:|
| 3:1 | −0,006 | **−0,010** | **−0,010** |
| 16:17 | −0,004 | **−0,007** | **−0,007** |
| **17:20** | **−0,017** | −0,005 | −0,005 |

- En 17:20 la búsqueda con color y con débil se cortó a los 900 pasos: puede haber algo más bajo. El margen, 0,012, es menor que el error que build-whofirst vio en los neutros de 10:19, 0,025.
- **17:20 no rompe SU(6) sola.** Los multipletes que podrían, un (15,1) y otro de 30 campos, tienen masa² +0,087 y +0,048.
- Fuerzas de las tres, con masas elegidas: fallo 0,0, pero con 1 ÷ α = 5,8, acoplo fuerte. *Ahí un lazo no es fiable.*

## 5. ¿Por qué las familias juntas caen siempre?

No he encontrado un argumento corto. El número de escalares de la división no separa: 14 a 44 grupos en las que no caen, 2 a 36 en las demás. Queda como recuento.

## 6. Títulos propuestos para el registro

- **R18539** (`symbolic`): With the parity of the division alone and one ordinary light Higgs, a small bottom needs the three Q in one half and a small V_cb needs the third one apart: they exclude each other.
- **R18540** (`symbolic`): Two fermions of the division half with right label 3 need a Higgs of the hand opposite to the one that the undivided half needs; a fermion of label −9 changes it.
- **R18541** (`numerical`): In 3:1, 16:17 and 17:20 the Higgs of the top gives no tree mass to the up quarks of the other two families, and its conjugate none to the downs of the half of the top.
- **R18542** (`numerical`): In 3:1, 16:17 and 17:20 the bottom is of order yx, yx, yx² of the top, and the strange of order x, x², x².
- **R18543** (`numerical`): In 16:17 the order bottom > strange needs y > x, and for y > x the light Q are no longer split 2 + 1.
- **R18544** (`numerical`): None of the nine strings without a fall gives bottom/top, tau/top and V_cb with one size y.
- **R18545** (`numerical`): In 3:1, 0:14, 9:18, 16:17 and 17:20 some neutral division scalars without our charges have negative one-loop mass squared by the sign rule; in 10:19 none.
- **R18546** (`numerical`): In 17:20, without a tree-level fall, the steepest group of ordinary fields is two neutral ones at −0.0169 and breaks no force; search with colour cut at −0.005.
- **R18547** (`numerical`): In 17:20 the multiplets that could break SU(6) have positive mass squared.

## Siguiente paso exacto

1. En las cuerdas de una sola operación (build-onetest): buscar el reparto «un 10 solo, los tres 5̄ con los otros dos», y contar los productos Q · d · H de las dos familias juntas. *Si los hay a uno o dos campos, apartar.*
2. 17:20: masas exactas de los dos neutros, de los (6,2) y de los (15,1). Decide si el margen de 0,012 es real.
3. Solo si 2 sale bien: qué enciende después de los dos neutros, y si algo rompe SU(6).

---

## A. A mano, escrito antes de mirar ninguna cuerda

**La paridad.** Cada campo lleva +  (mitad sin dividir) o −  (mitad de la división). Todo producto permitido tiene un número par de −. Un escalar de la división encendido, de tamaño y, cuenta como un −. El Higgs ligero es casi todo corriente (+), con una parte y de la división (−).

Entonces, para cualquier matriz de masas: **misma mitad, y⁰; mitades distintas, y¹.**

**Caso 1. La familia sola es la misma para Q, u, d, L, e.** Familias (+,+,−):

    up, down, leptón  ~  | 1  1  y |
                         | 1  1  y |
                         | y  y  1 |

- V_cb ~ y y V_ub ~ y. V_us no lo fija.
- **Bottom ÷ top ~ y⁰ y tau ÷ top ~ y⁰.** La paridad no los baja.
- Charm y strange ~ y⁰: los tiene que bajar otra cosa (x). Condición: que el bloque 2 × 2 no tenga masas de primer orden.

**Caso 2. Cada clase a su manera.** El bottom baja con y solo si *ninguna* entrada de la matriz down es de misma mitad. Basta un Q y un d en la misma mitad para tener una masa y⁰. Así que hace falta: todos los Q en una mitad y todos los d en la otra. Con eso:

- bottom, strange y down ~ y; tau igual si los L y los e están en mitades opuestas;
- pero los tres Q están juntos, y **V_cb y V_ub dejan de llevar y**.

**Consecuencia, `symbolic`.** Con una sola paridad y un Higgs ligero corriente, *bottom pequeño y V_cb pequeño se excluyen*. El primero pide los tres Q juntos; el segundo, el tercer Q separado. **La idea de un solo tamaño para los tres datos cae aquí,** salvo que el Higgs ligero sea distinto para up y para down.

**La salida del Higgs.** Si la parte que da masa a los down es solo de la división, entra con y, y cambia el papel de las mitades: misma mitad, y²; distinta, y. Con Q y d repartidos (+,+,−):

    down  ~  | y²  y²  y  |
             | y²  y²  y  |
             | y   y   y² |

Da bottom ~ y y V_cb ~ y. *Pero también strange ~ y*, del mismo orden que el bottom; el dato es strange ÷ bottom = 0,02. También cae, si no hay otra razón.

**Qué mata el caso 1, que es lo que queda:**

1. que no haya escalares neutros de la división, o que todos pesen;
2. que la familia ligera sola no conserve su masa de primer orden;
3. V_ub ÷ V_cb = 0,09: la paridad da uno. Hace falta que el vector de las mezclas apunte casi a la segunda familia.

**Reparto (4,−1).** La mitad − tiene un espejo de más, que solo puede unirse a la mitad + con masa y. Las tres familias ligeras quedan todas en +. *Para las masas es como tenerlas juntas.* Predicción: 8:20 y 15:1 no dan mezcla pequeña.

**Azar.** Repartir tres familias al azar entre dos mitades da 2 + 1 seis veces de ocho. El reparto solo no dice nada. Que el top caiga en la familia sola, una de tres.

## B. A mano, segunda parte: faltaba la mano del Higgs (también antes de mirar)

La sección A cuenta mitades, pero no la *mano*. Cada escalar corriente lleva una mano, + o −, y su conjugado la contraria. Un producto de primer orden de dos fermiones de la mitad + pide un Higgs de una mano; dos de la mitad −, de la otra. A nivel árbol los escalares corrientes conservan las reglas de la cuerda madre, con supercompañeras, y con D = F = 0 un H_u y el conjugado de un H_d no se mezclan. `symbolic` la cuenta de manos; `heuristic` su uso con muchos campos encendidos

Un Higgs ligero H_u que da masa al top en la mitad −:

- **up:** da masa a la mitad −, y *no* a la mitad +;
- **down y leptón,** con H_u*: al revés. Puede dar masa a la mitad +, y *no* a la −. **El bottom de la familia del top no recibe masa a y⁰.**

Con familias (+,+,−), B = bloque que la regla permite, de tamaño por ver:

    up  ~  | 0  0  y |        down, leptón  ~  | B  B  y |
           | 0  0  y |                         | B  B  y |
           | y  y  1 |                         | y  y  0 |

- top 1; **charm ÷ top ~ y²**; up 0 a este orden.
- **bottom ÷ top ~ y, tau ÷ top ~ y, V_cb ~ y.** La idea del coordinador vuelve, y con un dato más.
- Medido, a la escala de la cuerda: bottom ÷ top 0,014; tau ÷ top 0,024; V_cb 0,04; raíz de charm ÷ top, cerca de 0,055. *Un y de 0,03 deja los cuatro dentro de un factor 2 o 3.* No es ajuste: los números de delante no los da la paridad.

**Lo que lo mata:**

1. que B sea grande: entonces el down más pesado es de las otras familias, y V_tb ~ 0. Hace falta B por debajo de strange ÷ top, unas 3 · 10⁻⁴;
2. que estén a la vez Q₃·d₁₂ y Q₁₂·d₃ con el mismo tamaño: strange saldría igual que bottom. Hace falta que falte Q₁₂·d₃, o sea cincuenta veces menor;
3. que no haya escalares neutros de la división, o que y venga solo por la mezcla del Higgs con uno de la división que pesa;
4. V_ub ~ y otra vez, diez veces más de lo medido si no hay alineación.
