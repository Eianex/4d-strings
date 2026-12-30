# 551D40AD725A: de dónde sale su contenido, frente a la intuición D = 4

> **Nota del 30 de diciembre de 2026, integración 80.** **PRECISIÓN** (R13127, R13128, `core-m1law`): el punto 6 habla de los ciclos 1, 2, 3 y 6 a la izquierda; las tres cuentas de la ley, 24 + 2, 8 + 2 y 8 − 6 + 2, sí están en M1. Que las seis direcciones se pongan a mano le pasa igual a M56.

Tarea `551d-origin`, `opus-5.5-high` (Fable 5.2), 26 de diciembre de 2026. IDs propuestos R7690 a R7696 (solo propuestas). Sin PR.
Los criterios se subieron antes de calcular (commit c90b878c) y están al final sin cambios. Las desviaciones están en la sección 7.
Todo es aritmética exacta de redes (enteros) sobre la definición guardada del modelo. No se recalcula ningún espectro ni se toca ningún vacío.

## 0. Resultado

1. **La hipercarga 5/3 de 551D40AD725A sí es el mecanismo de R5032 a R5036 (intercambio de bloques más pegado), pero no en su forma
   literal de tres bloques E₆.** El color es la diagonal de dos bloques A₂ que el giro intercambia; la fuerza débil, la diagonal de
   **otros** dos A₂ intercambiados; y el vector F que fija las cargas es una palabra de peso 6 del código ternario: un peso mínimo en
   cada uno de esos cuatro bloques y en dos bloques A₂ fijos (espectadores). Cumple los cinco puntos del criterio. No hay tres
   bloques E₆ ni una palabra de peso 3: es el mismo patrón con cada E₆ deshecho en planos A₂. *Comprobado con código, exacto.*
2. **Que los dos casos son el mismo patrón no es una analogía: un peso mínimo de E₆ (norma 4/3) son exactamente dos pesos mínimos de
   A₂ (2/3 + 2/3) en dos de los tres planos de A₂³ ⊂ E₆**, en los 54 casos. Así el caso (b) de R5033, escrito en planos, es «par de
   color, par débil y dos planos espectadores»: lo que tiene 551D. Lo que cambia es el código que pega los planos, no la aritmética.
3. **El 5/3 no es evidencia de nada en esta clase: se impuso al elegir los marcos** (niveles 2 y F² = 4). Lo informativo es la forma
   de F. En los 400 modelos guardados hay seis formas: 304 cumplen los cinco puntos (22 de ellos son R5033 (b) literal, con tres
   E₆), 89 tienen el espectador en un tercer par intercambiado, y **7 no usan ni intercambio ni pegado**.
4. **Control (elegido antes): el mismo 5/3 a nivel 2, fuera de SU(5) y con tres familias, sale sin pegado alguno.** En el caso 11
   (y en el 0) el nivel 2 viene de plegar un E₆ con su automorfismo de diagrama, y F es la suma de dos raíces, de clase cero. Luego
   el pegado de tres bloques es **una** manera de obtener 5/3 a nivel 2 sin SU(5), no la única. Con dos E₈ intercambiados (bloques
   unimodulares) solo existe dentro de SU(5), como predecía R5008.
5. **La estructura no fija D = 4.** Con la misma regla de redes y m planos derechos compactos, existe fuera de SU(5) para D = 8, 6, 4
   y 2, y no existe para D = 10. En D = 8 la red es única, E₆³ con la palabra (1, 1, 1): los tres bloques de R5033 **son toda la
   red** y no sobra nada. Bajar a D = 4 es añadir dos planos derechos y cuatro direcciones izquierdas más, y eso se elige.
6. **Dónde entra D = 4 en nuestra construcción: desde el principio y a mano** (sección 5). El giro izquierdo de 551D es de orden 2 y
   deja fijas 20 de las 24 direcciones izquierdas transversas; nada en él distingue dos. El primo 3 entra por el código y por el
   giro derecho, no por la izquierda. No es la estructura que pide la regla 26 → 10 → 4.

Veredicto de candidato: no cambia. 551D40AD725A sigue **abierto**. Lo nuevo es de origen: su contenido de cargas está explicado por
intercambio más pegado ternario; su número de dimensiones no está explicado por nada.

## 1. El representante guardado y la incrustación explícita (R7690)

Fuente: `data/a2cubed_wide.json`, modelo 551D40AD725A, caso 17. Programa: `origin_551d.py frame 551D40AD725A`. Datos:
`data/origin_551d_frames.json`.

**Red izquierda L.** Rango 22. Nueve bloques, numerados de 0 a 8: un E₆ (bloque 0) y ocho A₂ (bloques 1 a 8). Están pegados por un
código ternario de dimensión 3 (cada palabra dice qué clase de peso lleva cada bloque):

    g₁ = (0, 1, 0, 1, 0, 2, 1, 2, 2)    g₂ = (1, 2, 2, 2, 0, 0, 0, 1, 0)    g₃ = (1, 0, 1, 1, 1, 0, 2, 0, 0)

Ninguna palabra da un vector de norma 2 (la más corta tiene norma 4), así que las raíces de L son solo las de los bloques. El grupo
L*/L es Z₃³, el de la parte derecha A₂³.

**Giro izquierdo ν (orden 2).** Intercambia los bloques 1 ↔ 7 (con el automorfismo de diagrama) y 5 ↔ 8. Deja fijos 0, 2, 3, 4 y 6.
Tiene 4 autovalores −1 y 18 autovalores +1 en L. Los desplazamientos h y s y la torsión κ = 1 están en el archivo; no cambian nada
de lo que sigue, que es de la red sin desplazar.

**Marco** (coordenadas en raíces simples α₁, α₂ de cada bloque; ω₁ = (2α₁ + α₂)/3 y ω₂ = (α₁ + 2α₂)/3 son los pesos mínimos, de
norma 2/3):

| vector | dónde | valor | norma |
|---|---|---|---|
| a (color) | bloques 5 y 8 | ½(α₁ + α₂) en cada uno | 1 |
| b (color) | bloques 5 y 8 | −½α₂ en cada uno | 1 |
| w (débil) | bloques 1 y 7 | −½α₁ en el 1, −½α₂ en el 7 | 1 |
| F | bloques 1, 3, 5, 6, 7, 8 | −ω₁, ω₂, ω₁, ω₂, −ω₂, ω₁ | 6 × 2/3 = 4 |

* **Por qué nivel 2.** a = (r + νr)/2 con r = α₁ + α₂ una raíz del bloque 5 y νr la misma raíz del bloque 8. Como r y νr son
  ortogonales, a² = (2 + 2)/4 = 1, y el nivel es 2/a² = 2. La corriente es la suma de las dos de nivel 1: la diagonal. Es la
  corrección de dot a R5031 (#798): la raíz completa tiene norma 1, no 2/3. Lo mismo para w en el par (1, 7).
* **Por qué F está en la red.** Su palabra es (0, 2, 0, 2, 0, 1, 2, 1, 1) = 2 g₁, y es invariante bajo ν. F² = 4, a·F = 1,
  b·F = 0, w·F = 1.
* **Hipercarga.** y = F − (4a + 2b)/3 − w, con Y(Q) = 1/6. Bloque a bloque:

| bloques | parte de y | y² |
|---|---|---|
| par de color (5, 8) | 0: ω₁ − (4a + 2b)/3 se anula | 0 |
| par débil (1, 7) | −ω₂/2 en el 1, −ω₁/2 en el 7 | 1/6 + 1/6 = 1/3 |
| espectadores 3 y 6 | ω₂ en cada uno | 2/3 + 2/3 = 4/3 |

  y² = 5/3, k_Y = 2y² = 10/3, k_Y/k₂ = 5/3. Es el reparto de R5036: 1/3 de la dirección T₈ dentro del par débil y 4/3 fuera de los
  pares, en bloques fijos.
* **Sin SU(5).** F no es r + νr para ninguna raíz r. Ninguna raíz de L lleva a la vez color y carga débil (están en bloques
  distintos), así que no hay vector (3, 2) alguno, tampoco el bosón X.

*Estado: numerical (aritmética entera, un código, sobre la definición guardada). Los cinco puntos del criterio: sí, sí, sí, sí, sí.*

## 2. ¿Es el pegado de tres bloques de R5033? (R7691, R7692)

**Literalmente, no.** R5033 (b) es F = (x, x) + z con x un peso mínimo de E₆ en dos bloques E₆ intercambiados que llevan color y
débil **a la vez**, y z un peso mínimo en un tercer E₆: palabra de peso 3. Aquí los bloques implicados son seis A₂, color y débil
están en pares distintos y la palabra tiene peso 6. Las raíces de 551D no contienen ningún E₆ que junte un plano de color con uno
débil.

**Como patrón, sí, y exactamente** (`origin_551d.py resolve`, *symbolic*, exacto). Dentro de E₆ hay tres planos A₂ ortogonales
(raíces simples 1 y 3; 5 y 6; 2 y la opuesta a la raíz más alta). Los 54 pesos mínimos de E₆, de norma 4/3, se proyectan sobre
ellos con normas (2/3, 2/3, 0) en algún orden, 18 de cada tipo: cada uno es un peso mínimo de A₂ en dos planos y nada en el tercero.
Entonces R5033 (b), escrito en planos, es:

| | R5033 (b), tres E₆ | 551D40AD725A |
|---|---|---|
| par de color | plano de color de los dos E₆ intercambiados | bloques 5 y 8 |
| par débil | plano izquierdo de los mismos dos E₆ | bloques 1 y 7 |
| espectador | dos planos del tercer E₆ (norma 4/3) | bloques 3 y 6 (norma 2/3 + 2/3) |
| planos que quedan libres en esos bloques | el tercero de cada E₆: tres | ninguno |
| lo que pega | la palabra (1, 1, 1) sobre los E₆, más el pegado interno de cada E₆ | la palabra 2g₁ sobre los A₂ |
| raíces con color y carga débil | 72, ninguna con Y = 5/6 | 0 |

La última fila de la izquierda está comprobada en un modelo guardado de la propia clase que sí es R5033 (b) literal
(51F24FDA066A, caso 6, red E₆³A₂²): 72 raíces con color y carga débil, ninguna con hipercarga 5/6. Es la afirmación de R5034, vista
en un modelo y no solo en el código.

**Censo de los 400 modelos guardados** (`origin_551d.py census`; todos con tres familias, niveles (2, 2, 10/3)):

| forma de F (por órbitas de bloques) | palabra | origen de color y débil | casos | modelos | cinco puntos |
|---|---|---|---|---|---|
| dos pares A₂ + un E₆ fijo (4/3) | peso 5 | dos pares A₂ distintos | 10, 12, 13 | 170 | sí |
| dos pares A₂ + dos A₂ fijos | peso 6 | dos pares A₂ distintos | 17, 20 | 112 | sí |
| tres pares A₂ | peso 6 | dos pares A₂ distintos | 22 | 82 | falla el 3: el espectador es otro par |
| par E₆ (8/3) + un E₆ fijo (4/3) | peso 3 | el mismo par E₆ | 6 | 22 | sí; **R5033 (b) literal** |
| par E₆ (8/3) + par A₂ (4/3) | peso 4 | el mismo par E₆ | 14 | 7 | falla el 3 |
| dos E₆ plegados, una raíz en cada uno (2 + 2) | peso 0 | plegado de un E₆ cada uno | 0, 11 | 7 | fallan 1 a 4 |

Las cinco primeras filas son la misma aritmética: seis pesos mínimos de plano, 2 en el par de color, 2 en el débil, 2 fuera, con
y² = 0 + 1/3 + 4/3. Solo cambia cuántos planos están fundidos en un E₆ y si el espectador es fijo o es otro par. La sexta es otra
cosa (sección 3).

**Veredicto de la pregunta 1, con las palabras del criterio:** «mismo patrón aritmético, otra red». El 5/3 de 551D está explicado
por el mecanismo de la línea B (nivel 2 por intercambio, con la corrección de dot, y F completado por el pegado en 3), en su forma
deshecha en planos. No está «explicado por R5033» tal como está escrito: el teorema de Lean habla de N(E₆⁴) y el tetracódigo, y
aquí el código es otro (dimensión 3, longitud 9).

## 3. Los controles (R7693)

**Control A: caso 11, D45833BF6C97** (red E₆²A₂⁵, ν sin ningún intercambio: automorfismo de diagrama en los dos E₆ y en cuatro A₂).
Elegido antes de calcular porque ahí el nivel 2 no puede venir de intercambiar bloques.

* Grupo guardado: dos SU(3) de nivel 2, dos SU(3) y un SU(2) de nivel 1. Tres familias, niveles (2, 2, 10/3), fuera de SU(5).
* El color sale del E₆ número 1 y la débil del E₆ número 0, cada uno **plegado**: las raíces r con r·νr = 0 se proyectan con norma
  1. Hay 24 de esas proyecciones por cada E₆ plegado (contadas); de ahí el nivel 2.
* F = una raíz fija en cada E₆, norma 2 + 2 = 4, **clase cero en todos los bloques: palabra de peso 0**. y² = 1 en el E₆ débil y
  2/3 en el de color.
* Lo mismo en el caso 0 (73E10D963188, red E₈E₆²A₂). Son los 7 modelos de la última fila del censo.

Lectura: **5/3 a nivel 2 fuera de SU(5) no necesita el pegado.** R5033 demuestra que con bloques intercambiados y pegados hay dos
maneras de llegar a 5/3; no dice que no haya otras con otro origen del nivel 2, y las hay. Que una razón coincida no identifica el
mecanismo: 7 de los 400 modelos tienen la misma razón por otra vía.

**Control B: dos E₈ intercambiados** (rango 16; filas D = 10, y E₈²A₂, E₈²A₂², E₈²A₂³ de la sección 4). Con color y débil en la
diagonal de los dos E₈, todo F con F² = 4 es r + νr: solo dentro de SU(5). Coincide con R5008 (suelo 11/3 con bloques unimodulares).

**Referencia positiva: E₆³ con la palabra (1, 1, 1)** (fila D = 8). Intercambiando dos bloques sale R5033 (b) tal cual, con los
cinco puntos.

## 4. Qué fija la estructura si se suelta D = 4 (R7694)

**Sobre las cargas** (ya registrado, R2100 y R2180, *numerical*; aquí solo rehecho a mano para k = 2). Con color y débil al mismo
nivel k y F en una red par, y² = F² − 7k/6 y k_Y/k₂ = 2F²/k − 7/3. La razón vale 5/3 si y solo si **F² = 2k**. Como F² es par, a
nivel 2 los valores posibles son 5/3, 11/3, 17/3… En esa fórmula no aparece D: es una afirmación sobre cuatro vectores de la red fija.

**Sobre el número de direcciones** (`origin_551d.py family`, datos `data/origin_551d_family.json`). Se generaliza la regla de la
clase: m planos derechos A₂ compactos, D = 10 − 2m, red izquierda par de rango 16 + 2m con raíces de rango completo y componentes
A₂, E₆, E₈, pegada por un código ternario sin raíces nuevas, con grupo discriminante Z₃^m y la forma de A₂^m. Para cada involución
que respeta el código se buscan marcos con color y débil de nivel 2 y F² = 4 fuera de SU(5), y se lee su mecanismo.

| D | red | códigos (mirados) | involuciones | con marco fuera de SU(5) | solo dentro | intercambio + pegado: tres E₆ / espectador fijo / otro | plegado |
|---|---|---|---|---|---|---|---|
| 10 | E₈² | 1 (1) | 1 | 0 | 1 | 0 / 0 / 0 | 0 |
| 8 | E₆³ | 4 (4) | 5 | 3 | 2 | 2 / 0 / 0 | 1 |
| 8 | E₈²A₂ | 1 (1) | 3 | 0 | 2 | 0 / 0 / 0 | 0 |
| 6 | A₂¹⁰ | 1 (1, muestra) | 19 | 18 | 0 | 0 / 9 / 9 | 0 |
| 6 | E₆²A₂⁴ | 96 (40) | 30 | 28 | 0 | 0 / 12 / 10 | 6 |
| 6 | E₆³A₂ | 4 (4) | 11 | 6 | 4 | 4 / 0 / 0 | 2 |
| 6 | E₈E₆² | 1 (1) | 4 | 1 | 2 | 0 / 0 / 0 | 1 |
| 6 | E₈²A₂² | 1 (1) | 9 | 0 | 5 | 0 / 0 / 0 | 0 |
| 4 | A₂¹¹ | 2 (2, muestra) | 51 | 46 | 0 | 0 / 22 / 26 | 0 |
| 4 | E₆A₂⁸ | 1 (1, muestra) | 29 | 23 | 0 | 0 / 18 / 11 | 0 |
| 4 | E₆²A₂⁵ | 1760 (40) | 57 | 48 | 4 | 0 / 20 / 18 | 10 |
| 4 | E₆³A₂² | 28 (28) | 47 | 24 | 16 | 4 / 4 / 8 | 8 |
| 4 | E₈E₆A₂⁴ | 16 (16) | 11 | 3 | 0 | 0 / 3 / 0 | 0 |
| 4 | E₈E₆²A₂ | 1 (1) | 9 | 2 | 4 | 0 / 0 / 0 | 2 |
| 4 | E₈²A₂³ | 1 (1) | 15 | 0 | 8 | 0 / 0 / 0 | 0 |
| 2 | A₂¹² | 6 (6, muestra) | 116 | 99 | 0 | 0 / 55 / 57 | 0 |
| 2 | E₆A₂⁹ | 3 (3, muestra) | 71 | 53 | 0 | 0 / 40 / 22 | 0 |
| 2 | E₆²A₂⁶ | 24480 (40) | 23 | 16 | 0 | 0 / 10 / 4 | 6 |
| 2 | E₆³A₂³ | 108 (40) | 71 | 36 | 24 | 0 / 8 / 16 | 12 |
| 2 | E₆⁴ | 1 (1) | 13 | 5 | 7 | 0 / 0 / 0 | 5 |
| 2 | E₈A₂⁸ | 13440 (40) | 33 | 22 | 0 | 0 / 11 / 13 | 0 |
| 2 | E₈E₆A₂⁵ | 80 (40) | 23 | 6 | 0 | 0 / 6 / 0 | 0 |
| 2 | E₈E₆²A₂² | 1 (1) | 24 | 5 | 10 | 0 / 0 / 0 | 5 |
| 2 | E₈²A₂⁴ | 1 (1) | 27 | 0 | 14 | 0 / 0 / 0 | 0 |

Solo se listan las redes para las que existe algún código. No lo hay (enumeración completa) para A₂⁸, E₆A₂⁵, E₆²A₂², E₈A₂⁴ y E₈E₆A₂
en D = 10; E₆A₂⁶, E₆²A₂³, E₈A₂⁵ y E₈E₆A₂² en D = 8; E₆A₂⁷, E₈A₂⁶ y E₈E₆A₂³ en D = 6; E₈A₂⁷ en D = 4. «Involuciones» son clases
según un invariante (tipo de bloques movidos y número de palabras fijas), no un recuento fino.

* **D = 10:** solo E₈². No hay clases de pegado y no hay E₆ que plegar: solo dentro de SU(5).
* **D = 8:** dos redes, E₈²A₂ y **E₆³**. Fuera de SU(5) solo E₆³, y por intercambio es R5033 (b) literal. Los tres bloques ocupan
  las 18 direcciones izquierdas internas: la estructura de tres bloques está completa en D = 8.
* **D = 6, 4, 2:** existe en todas las redes de la lista salvo las que solo tienen dos E₈ y planos A₂ sueltos, por los dos
  mecanismos. El plegado solo aparece donde hay al menos dos E₆.

**Veredicto de la pregunta 3, con las palabras del criterio:** existe para m = 1, 2, 3, 4. La estructura **no fija D**; excluye
solo D = 10. D = 4 es elección. Lo que sí fija a la vez: (i) la razón, en la serie 5/3 + 2ℕ a nivel 2; (ii) que hace falta al menos
un plano derecho compacto, porque sin clases de pegado no hay pesos mínimos que repartir; (iii) cuántas direcciones izquierdas
ocupa: 12 (seis planos, en 551D y en el plegado) o 18 (tres E₆), de las 24. Quedan entre 6 y 12 direcciones de las que la
estructura no dice nada, y entre ellas están las dos del espacio-tiempo.

*Estado: numerical. Enumeración de códigos completa hasta longitud 8 (para A₂⁹, argumento de la sección 7); con longitud mayor, muestra con
semilla, que solo prueba existencia. Las involuciones no se filtraron por su acción sobre L*/L, ni se construyó ningún modelo fuera
de D = 4: «existe» quiere decir que existe el marco en la red sin desplazar.*

## 5. Dónde entra D = 4 en nuestra construcción

Entra en cinco sitios, todos puestos a mano antes de calcular nada:

1. **El reparto de la carga central.** Se toma la red de Narain Γ(22, 6): 22 = 26 − 4 direcciones izquierdas internas y 6 = 10 − 4
   derechas. Es la primera línea de `a2cubed_lattices.py`.
2. **La parte derecha A₂³**: tres planos, que fijan L*/L = Z₃³. Con otro m la lista de redes es otra (sección 4).
3. **El giro derecho** Z6-I con un giro extra de orden 3: gira los tres planos y no deja ninguna dirección derecha fija. Eso da
   N = 1 en cuatro dimensiones; con un plano sin girar quedaría más supersimetría, la de un modelo de seis dimensiones.
4. **La lectura de «familia»**: quiralidad de fermiones de cuatro dimensiones, y la regla de tres familias netas.
5. **La lectura de 5/3** como normalización de tres fuerzas de cuatro dimensiones. Los niveles en sí no dependen de D.

**Contraste con la regla 26 → 10 → 4.** En la conversación original, D − 2 = 24 / ((2 + 1)(3 + 1)): los primos 2 y 3 actúan «en los
dos sitios», en el término inicial y en los denominadores 24, 48, 72, 144. La lectura que hace el frente B (R5008 la usa: «las
longitudes de ciclo de la forma 6A, 1²2²3²6²») es una simetría de orden 6 sobre las 24 direcciones izquierdas con dos ciclos de cada
longitud 1, 2, 3 y 6, porque 2 × (1 + 2 + 3 + 6) = 24: D − 2 = 2 sería el número de ciclos de cada longitud. En 551D el giro izquierdo es de orden 2: 20 autovalores +1 y 4
autovalores −1 sobre las 24 (forma 1¹⁶2⁴). Fija 18 direcciones internas además de las dos del espacio-tiempo. El primo 3 no actúa
sobre las direcciones izquierdas: está en el código que las pega y en el giro derecho. *Lectura, argumento físico; la forma de ν es
exacta.*

**Qué habría que derivar en su lugar.** (a) Que el número de planos derechos compactos sea 3 y no 1, 2 o 4, a partir de la misma
estructura que da las cargas; hoy la sección 4 dice que esa estructura no lo sabe. (b) O una acción izquierda cuya parte fija tenga
exactamente dimensión 2 por construcción, y dentro de la cual siga habiendo dos bloques intercambiados y un espectador. R5024 ya
decía, a nivel de códigos, que el pegado en 2 y el pegado en 3 no se han construido juntos en un modelo; 551D es de la mitad «3»
(pegado ternario) con un giro izquierdo de orden 2, y hereda esa carencia.

## 6. Evidencia a favor, en contra, y lo que es coincidencia (R7695)

**Es coincidencia, por ahora:**

* Que 551D tenga k_Y/k₂ = 5/3. Se impuso al elegir el marco, y el control lo tiene sin pegado.
* Que el 5/3 del frente B (R5005: niveles 6, 6, 10 de los cuatro planos) y el de 551D (niveles 2, 2, 10/3) sean el mismo número.
  Los dos cumplen F² = 2k (R2180), que es la condición de cualquier 5/3. No comparten red, ni código, ni giro.
* Que las 24 direcciones izquierdas de 551D sean 12 planos (once internos y el del espacio-tiempo) y 12 = (2 + 1)(3 + 1). Vale
  para cualquier red hecha de planos y para cualquier D par de la sección 4.

**Contaría como evidencia a favor de un mecanismo común:**

* Un código o una simetría que fuerce **a la vez** F² = 2k y el número de planos no compactos. Prueba concreta: repetir la sección 4
  exigiendo además una acción izquierda de orden 6 con parte fija de dimensión D − 2; si el marco fuera de SU(5) existiera solo
  para D = 4, sería la primera evidencia.
* Que el espectador sea obligatorio y único. Hoy no lo es: puede ser un E₆ fijo, dos A₂ fijos u otro par (sección 2).
* Que la predicción de R5036 se cumpla estado a estado en 551D: uᶜ y dᶜ recibiendo toda su hipercarga de los bloques 3 y 6. La
  parte de red está comprobada aquí (y² = 0 en el par de color, 4/3 en los espectadores); la lista de campos no se ha mirado.

**Cuenta ya como evidencia en contra de que la estructura de cargas fije D:**

* La estructura existe en D = 8, 6, 4 y 2, y en D = 8 es más rígida que en D = 4: una sola red.
* El control: el mismo 5/3 a nivel 2 por plegado, sin palabra de pegado.
* El censo: dentro de la propia clase el patrón admite cinco repartos distintos de los mismos seis pesos.

Nada de esto toca la aritmética de la línea B, que es correcta y aquí se confirma en modelos. Lo que no se sostiene es leerla como
origen de las cuatro dimensiones.

## 7. Límites y desviaciones del criterio

* **Desviación 1.** El primer programa contaba como «bosón X» cualquier raíz con color y carga débil. El criterio decía carga
  (3, 2, ∓5/6). Corregido antes de escribir resultados: se cuentan aparte las raíces con color y débil y las que además tienen
  |Y| = 5/6. Cambió el punto 5 del caso 6 (de no a sí).
* **Desviación 2.** El reparto de y² del punto 4 suponía color y débil en pares distintos. Cuando están en el mismo par (casos 6 y
  14) el par entero se cuenta como «par débil». Cambió el punto 4 de esos dos casos (de no a sí).
* **Desviación 3.** Control A es el primer modelo guardado del caso 11 en el orden del archivo (puesto 269), que es lo que dice el
  criterio con «mejor clasificado».
* La «referencia positiva» no es el modelo de la órbita 5 de N(E₆⁴) (R6050): es el caso (b) construido en E₆³ y el modelo
  51F24FDA066A de la clase. El modelo de la órbita 5 no se ha leído con este programa.
* Todo es de la red sin desplazar y del marco guardado. No se ha comprobado aquí que el espectro de 551D sea el guardado (eso está
  en R7150, R7170).
* En la familia: los códigos son conjuntos de palabras, no clases de equivalencia; se miran como mucho 40 por tipo de red; con
  longitud mayor que 8 son muestra. Las involuciones son las que conservan el código, sin la condición sobre L*/L. Para A₂⁹ en
  D = 8 la muestra no encuentra código y la enumeración completa no cabía en el tiempo; lo cubre un argumento a mano: un código de
  dimensión 4 y longitud 9 sin raíces tiene todos los pesos iguales a 6 o 9; las palabras que se anulan en dos coordinadas dadas
  forman un subcódigo de dimensión al menos 2 sobre 7 coordenadas, todo de peso 6; en un código de dimensión 2 cada coordenada
  usada es no nula en 6 de las 8 palabras, así que 8 × 6 = 6 × (coordenadas usadas) da 8 coordenadas, y solo hay 7. No existe.
  *Argumento escrito, no formalizado.*
* La regla de redes (raíces de rango completo, solo A₂, E₆, E₈) es la de la clase. Otras redes del mismo género no se han mirado en
  ninguna D.
* Un código, un autor, nadie lo ha revisado.

## 8. Registro propuesto (solo propuestas)

* **R7690** (numerical): *In the stored representative of 551D40AD725A colour and weak are the diagonals of two different exchanged
  A2 pairs and the charge vector F is a weight-6 word of the ternary glue code: minimal weights on both pairs and on two fixed A2
  blocks, y^2 = 0 + 1/3 + 4/3, no root with colour and weak charge.*
* **R7691** (numerical): *The 400 stored models of the A2^3 class have six forms of F: 304 with exchange, glue and fixed spectators
  (22 of them the three-E6 case (b) of R5033, with 72 roots carrying colour and weak charge and none with hypercharge 5/6), 89 with
  the spectator in a third exchanged pair, 7 with neither exchange nor glue.*
* **R7692** (symbolic): *Each of the 54 minimal weights of E6 is a minimal weight of A2 on two of the three planes of A2^3 inside E6
  and zero on the third, so case (b) of R5033 written in planes is a colour pair, a weak pair and two spectator planes.*
* **R7693** (numerical): *Hypercharge 5/3 at level 2 outside SU(5) with three families does not need glue: in cases 11 and 0 the
  level 2 comes from the diagram automorphism of single E6 blocks and F is a sum of two roots of class zero.*
* **R7694** (numerical): *With m compact right A2 planes and the lattice rule of the class, a level-2 frame with F^2 = 4 outside
  SU(5) exists for D = 8, 6, 4 and 2 and not for D = 10; at D = 8 the only lattice is E6^3 with the word (1, 1, 1): the charge
  structure does not fix D = 4.*
* **R7695** (heuristic): *D = 4 enters the A2^3 class by hand (the split 22 + 6, the right part A2^3, the right twist, the reading
  of families); the left twist of 551D40AD725A has shape 1^16 2^4 on the 24 left directions, not the shape 1^2 2^2 3^2 6^2 of the
  rule of four.*

Dependencias: R5032, R5033, R5034, R5036, R5008, R2100, R2180, R6522, R7150.

## 9. Paso siguiente exacto

Repetir `origin_551d.py family` con una condición más: que exista un automorfismo izquierdo de orden 6 de la red, que conmute con
el marco (a, b, w, F), cuya parte fija tenga dimensión exactamente D − 2 una vez añadido el plano del espacio-tiempo. Empezar por
D = 8 (una sola red, E₆³, grupo de automorfismos conocido) y por la red de 551D. Si el marco fuera de SU(5) sobrevive solo en
D = 4, hay mecanismo; si sobrevive en varias D o en ninguna, la regla de cuatro y las cargas quedan como dos hechos separados. Es
aritmética de redes, sin paseos.

Segundo, barato: comprobar en la lista de campos de 551D (`data/a2cubed_551D40AD725A_fields.json`) la predicción de R5036, que uᶜ y
dᶜ tienen toda su hipercarga en los bloques 3 y 6.

## Criterios (fijados antes de calcular)

Lo único hecho antes de escribir esto: leer `MANDATE.md`, la conversación original, R5032 a R5036 en `origin/model/opus-5.5-b`, la
corrección de dot (#798, `agents/dot/OPUS-E6-NIVELES-CORRIENTES.md`), los informes de 551D40AD725A y la definición guardada del
modelo en `data/a2cubed_wide.json` (caso 17, red E₆A₂⁸, marco a, b, w, F). De esa lectura sale ya, sin ejecutar nada, en qué bloques
se apoyan a, b, w y F; todo lo demás está sin calcular.

**Notación.** L: red izquierda par de rango 22. ν: involución de L (parte izquierda del giro, orden 2). I: red fija de ν. a, b: raíces
de color proyectadas sobre I; w: raíz débil proyectada; F: vector de I con a·F = 1, b·F = 0, w·F = 1. Vector de hipercarga
y = F − (4a + 2b)/3 − w, de modo que Y(Q) = 1/6. Nivel k de un factor: 2 / (norma de su raíz proyectada). k_Y = 2 y².

**Pregunta 1 (¿es el pegado de tres bloques de R5033 caso (b)?).** Se dirá «sí, el mismo mecanismo» solo si se cumplen las cinco:

1. a, b y w son proyecciones diagonales de raíces de bloques que ν intercambia (nivel 2 por intercambio, la corrección de dot);
2. la parte de F en cada pareja intercambiada es (x, νx) con x un peso mínimo de clase no nula;
3. el resto de F son pesos mínimos de clase no nula en bloques que ν deja fijos (espectadores);
4. y² se reparte 0 en la pareja de color, 1/3 en la débil y 4/3 en los espectadores (el reparto de R5036);
5. la palabra de pegado de F está en el código de L, y ningún vector de L* es un bosón X (carga (3, 2, ∓5/6)) con norma de corriente.

Se dirá «otra realización» si falla alguna de 1 a 3. Además se dirá aparte si los bloques son tres E₆ con una palabra de peso 3
(R5033 literal) o no: si el patrón se cumple pero con otros bloques u otro código, el veredicto es «mismo patrón aritmético, otra
red», no «explicado por R5033».

**Pregunta 2 (controles, elegidos ahora).**

* Control A, mismo nivel dentro de la clase: el modelo guardado mejor clasificado del **caso 11** (red E₆²A₂⁵, ν sin ningún
  intercambio de bloques, solo automorfismos de diagrama). Motivo: ahí el nivel 2 no puede venir de intercambiar dos bloques, así
  que no puede ser el pegado de R5033. Si el caso 11 no se deja leer, el caso 0 (E₈E₆²A₂, también sin intercambio).
* Control B, bloques unimodulares: intercambio de dos E₈ (rango 16). R5008 predice que ahí 5/3 a nivel 2 solo existe dentro de SU(5).
* Referencia positiva: el caso (b) de R5033 construido en E₆³ con la palabra (1, 1, 1).
* Censo descriptivo de los 400 modelos guardados de `a2cubed_wide.json`: en cuántos se cumplen los puntos 1 a 4.
* Advertencia fijada de antemano: en la clase A₂³ los marcos se **eligieron** con F² = 4 y niveles 2. Que salga 5/3 en un modelo de
  la clase no es evidencia de nada; lo único informativo es la forma del vector F y si existe fuera de SU(5).

**Pregunta 3 (qué fija la estructura si se suelta D = 4).** Se calcula, con aritmética exacta de redes:

* la fórmula general k_Y/k₂ en función de F² y del nivel k (común a color y débil), y qué valores permite que I sea par;
* para m = 0, 1, 2, 3, 4 planos derechos compactos (D = 10, 8, 6, 4, 2; rango izquierdo 16 + 2m; grupo discriminante Z₃^m), con la
  misma regla de redes de la clase (raíces de rango completo, componentes A₂, E₆, E₈, código ternario): si existe una involución con
  color y débil de nivel 2 y F² = 4 fuera de SU(5). Enumeración completa donde quepa; si no, existencia por ejemplo y se dice.
* el rango mínimo que ocupa la estructura (cuántas de las 24 direcciones izquierdas transversas usa).

Veredicto fijado: «la estructura fija D» solo si existe para un único m. Si existe para varios, se dice cuáles y que D = 4 es elección.
Se listará dónde entra D = 4 en la construcción (reparto de carga central, rango 22 + 6, parte derecha A₂³, giro derecho, lectura de
quiralidad) y qué habría que derivar en su lugar.

**Pregunta 4.** Se escribirá qué contaría como evidencia a favor y en contra de un mecanismo común entre la regla 26 → 10 → 4 y el 5/3,
y qué es por ahora coincidencia. No se afirmará mecanismo por coincidencia de dos cocientes.

**Límites aceptados de antemano.** Todo es a nivel de red sin desplazar y de la definición guardada del modelo; no se recalcula el
espectro. Solo primos 2 y 3. Sin paseos ni sorteos nuevos de vacíos.
