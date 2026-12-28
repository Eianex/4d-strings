# ORIGIN 14: ¿son «tres familias» y «cuatro dimensiones» el mismo entero?

> **Nota (integración 38, 28 de diciembre de 2026).** Registrado como R9140 a R9149. **Léase con [origin-15.md](origin-15.md) y R2413 (Astra).** (1) La cuenta (10 − D)/2 con supersimetría vale para escalares; para fermiones de materia es 0, 0, 2, 3 en D = 10, 8, 6, 4 (R9162). (2) Las dos copias de D = 6 sí pueden ser dos familias (120 de U(16)). (3) Sin p² = 2 no hay cota: tres copias iguales caben en D = 8 (R9164). (4) R9140 se registra como *heuristic*, igual que R2413, porque usa las mismas hipótesis. (5) El antecedente de las masas 0, m, m en un modelo nuestro es R7966, no R6119. (6) El ejemplo de la sección 6 (R9148) conserva SO(10). Al quitar los bosones (3,2) con dos líneas como mucho, la misma media vuelta deja los dobletes de quark en múltiplos de 6 (R8563): por ahí no llega al Modelo Estándar.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9140 a R9149, solo propuestas. Continúa [origin-13.md](origin-13.md). Un autor, sin revisar. Teoría de perturbaciones, nivel árbol. Sin energía de vacío.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| Cuerda heterótica en D dimensiones. N fermiones sin masa de la misma mano que **ninguna carga izquierda distingue**, y cuya masa izquierda es toda carga (p² = 2) | N ≤ 1, 1, 2, 4 para D = 10, 8, 6, 4 | tres copias así en D = 6 u 8 | Es demostración. Además, lista completa con letras de orden 3 y 36 cuerdas: ninguna |
| Lo mismo y supersimetría | **N ≤ (10 − D)/2** | una cuerda supersimétrica de D = 4 con cuatro | Es demostración |
| Lo mismo, y tres copias | **D ≤ 4** | el de la primera fila | Ídem |
| Lo mismo, tres copias y violación de C | **D = 4** | – | Usa R8300 |
| Que la igualdad N = (10 − D)/2 valga siempre | **falso** | D = 4 con cuatro copias, o con una | **Encontrados** los dos |
| Que las tres familias observadas sean esas copias | **no se deduce** | tres familias distinguidas por alguna carga | **Encontrado**: hay cuerdas de los dos tipos |

El tres sí está puesto en las filas 3 y 4: es el dato medido. D = 4 no está puesto en ninguna. Lo que hace el trabajo es la hipótesis «ninguna carga las distingue», y **no es una observación**.

## Resultado

1. **Hay una relación exacta, y es una cota, no una igualdad.** Con supersimetría, el número de familias indistinguibles no pasa de (10 − D)/2. En D = 4 el máximo es tres. Al revés, tres obligan a D ≤ 4.
2. **No usa geometría.** Sale de contar corrientes en el lado derecho. Los planos no se suponen: aparecen cuando la cota se llena.
3. **Llenar la cota fija el giro.** Con supersimetría y tres copias, el lado derecho solo puede girar 120° los tres planos a la vez. El orden del giro, el número de planos y el número de copias son entonces el mismo entero.
4. **Sin supersimetría la cota es cuatro, y se alcanza.** Tengo una cuerda de D = 4 sin supersimetría, sin taquiones a nivel árbol y con cuatro copias exactas.
5. **El precio es alto.** A primer orden, las masas de tres copias así son 0, m, m. El charm pesaría como el top.
6. **Los planos pueden dar las tres familias enteras, con una protección W → −W igual para las tres.** Hay un ejemplo. Esto corrige la idea de que las copias de los planos siempre se parten en 2 + 1.

La cota de 3 y 4 en D = 4 **ya estaba publicada** para branas en singularidades (sección 7).

## 1. El enunciado (R9140)

**Qué cuento.** Una partícula sin masa lleva cargas izquierdas p y una parte derecha. Dos copias son *indistinguibles* si tienen el mismo p, contando también las cargas ocultas. Si dos familias difieren en algún p, hay una fuerza en la cuerda que las distingue, aunque hoy esté rota.

**La hipótesis H.** Toda la energía izquierda es carga: p² = 2. Entonces cada copia es exp(ip·X) por un operador W_i que vive solo en el lado derecho. Al quitar el factor común quedan W_1, …, W_N, que forman un álgebra local. Sus reglas son las de N cargas de supersimetría.

**La cuenta en D = 4.** El operador interno de cada W_i es un campo de espín Σ_i de peso 3/8.

1. Σ₁ basta para construir una corriente J, como hace una supersimetría (Banks, Dixon, Friedan y Martinec). Su tamaño es J·J = 3, y Σ₁ = exp(i√3H/2).
2. Los exponentes de Σ₁Σ_j y de Σ₁ por el conjugado de Σ_j suman cero, porque Σ₁ es una exponencial pura. Los pesos permitidos son h' = 1/2, 3/2… en el primero y h = 1, 2… en el segundo. La suma es (h' − 3/4) + (h − 3/4) = 0. Solo cabe h' = 1/2 y h = 1.
3. Peso 1/2 es un fermión libre. Así Σ₁Σ_j da N − 1 fermiones libres independientes, cada uno con carga 1 bajo J.
4. Cada uno aporta un 1 al tamaño de J. Como J·J = 3, **N − 1 ≤ 3**.

Con supersimetría, el papel de Σ₁ lo hace el gravitino, que no es una de las copias. Quedan **N ≤ 3**.

**En las otras dimensiones.** La misma suma da:

| D | la suma de exponentes | N máximo de una mano |
|---|---|---|
| 10 | no hay parte interna | 1 |
| 8 | mínimo 1/4 + 3/4 = 1, y debe ser 0: no cabe un segundo Σ | 1 |
| 6 | solo cabe el conjugado de Σ₁ | 2 |
| 4 | cabe, con la cota de arriba | 4 (3 con supersimetría) |

Con supersimetría y para los escalares: J·J = k, con k = (10 − D)/2, y **N ≤ k** en toda D. D = 2 queda fuera para fermiones.

*Simbólico.* Uso como dado que un campo de espín local produce J (literatura). El resto es la cuenta de arriba.

**D = 6 tiene truco.** Las dos copias son una partícula y la conjugada de la otra. Son un hipermultiplete entero en lugar de medio, no dos familias.

## 2. En la red de origin-9 (R9141)

El código de pegado hace visible la cota. Sea C el conjunto de palabras de la red que no tienen parte izquierda. Son palabras de 3k letras en {0, 1, −1}.

- Una palabra de peso 3 es un plano libre y borra la mano de la materia. Por tanto, con mano, toda palabra de C tiene peso 6 o más.
- Un escalar es una palabra de peso 3. Dos escalares con el mismo p difieren en una palabra de C.
- Dos palabras de peso 3 a distancia 6 no comparten letras. **En 3k letras caben k.** *Simbólico.*

Así, N(p) es el número de palabras de peso 3 en una clase de C, y la cota es un empaquetamiento. Se llena cuando las letras se reparten en k tríos, y esos tríos **son** los planos.

| | fermiones de una mano | escalares |
|---|---|---|
| D = 8 (3 letras) | 1 | 1 |
| D = 6 (6 letras) | 2 | 2 |
| D = 4 (9 letras) | **3** | **3** |

*Numérico, búsqueda completa.* Los bloques de orden 3 no llegan a cuatro ni sin supersimetría.

En 36 cuerdas completas, seis por fila:

| giros derechos | copias |
|---|---|
| D = 8, un giro | 1 |
| D = 6, dos giros iguales | 2 |
| D = 4, tres giros iguales | **3** |
| D = 4, dos iguales y un plano quieto | 2, sin mano neta |
| D = 4, giros independientes, con y sin supersimetría | 1 |

**Lo que no es múltiplo de (10 − D)/2** son los sectores girados. Ahí cada punto fijo suele traer otro p, o parte de la energía izquierda no es carga y H no se cumple.

**Una coincidencia que conviene no leer de más.** Con giro de orden 3 igual en todos los planos, el número neto de fermiones es 3^((k−1)/2) para k impar: 1, 3 y 9 para k = 1, 3 y 5. Coincide con k solo en 1 y 3.

## 3. Cuándo se cumple N = (10 − D)/2 (R9142)

**Con supersimetría, exactamente cuando todos los planos giran lo mismo.** Si k copias tienen el mismo p, cada elemento del grupo da la misma fase a los k planos. La supersimetría pide que esa fase elevada a k sea 1.

- D = 4: solo 0, 120° y 240°. **Orden 3.**
- D = 6: solo 0 y 180°. Orden 2.

*Simbólico, para cuerdas que son un toro dividido por giros de planos.*

| giro en D = 4, en vueltas | copias de un p |
|---|---|
| (1, 1, −2)/3 | 3 |
| (1, 1, −2)/4 y (1, 1, −2)/6 | 2 |
| (1, 2, −3)/6 | 1 |
| dos medias vueltas, o dos giros de orden 3 | 1 |
| (1, 1, 1)/2, sin supersimetría | **4** |

Todo modelo de orden 6 supersimétrico de esta línea tiene, pues, como mucho dos copias indistinguibles. Sus tres familias llevan siempre alguna carga que las separa, si cumplen H.

## 4. El contraejemplo con cuatro copias (R9143)

E₈ × E₈ en D = 4, dividida por X → −X en las seis direcciones internas. Sobre los fermiones es de orden 4. Los cuatro campos de espín de una mano tienen la misma fase.

- La lista probada tiene 14 espectros distintos. **Tres no tienen taquiones.**
- La anomalía cuadra en los 14 (residuo menor que 10⁻¹¹).
- Los tres tienen fuerzas no abelianas con mano neta. Uno es SU(8) × SU(4) × SO(10) × U(1), con 16 familias netas de SO(10): cuatro cargas distintas, cuatro veces cada una. Otro tiene E₆.

*Numérico.* Solo miré taquiones a nivel árbol y a tamaño genérico del toro. No es candidato a nada.

**Consecuencia.** «Tres es el máximo» necesita supersimetría, o bloques de orden 3. No es una propiedad de D = 4 sola.

## 5. ¿El contenido observado obliga a que sean los planos? (R9144)

**No.** En la lista completa de giros simétricos de orden 3 con SO(10), N = 3a + b, con a de los planos y b de los puntos fijos:

| N = 3 | ¿existe? |
|---|---|
| a = 1, b = 0: las tres de los planos, y ningún 16 en los puntos fijos | **sí** |
| a = 0, b = 3: las tres de puntos fijos | **sí** |

Las dos cumplen todo lo que se les pide. El total siempre cumple a ≤ 3 y b ∈ {0, 1, 3, 9, 27}. *Exacto, en esa lista.*

Las anomalías tampoco obligan. Cada familia completa se cancela sola, así que mirar copia a copia no añade nada. La función que cuenta materia es N por algo fijo, y no sabe de dónde vienen (R8344).

## 6. El precio, y una protección que sí trata igual a las tres

**Las masas (R9145).** Si las tres copias de Q vienen de los planos, hay corrientes derechas que las giran entre sí como un triplete. El acoplo de tres campos a nivel árbol las respeta exactamente. Entonces:

- o las tres u son el mismo triplete, y la matriz de masas es antisimétrica
- o el acoplo es cero

Una matriz antisimétrica 3 × 3 tiene masas **0, m, m**, con cualquier número de Higgs. *Simbólico.* El charm pesa menos de una centésima del top. Hay una salida: que las u ligeras sean mezclas con parejas extra pesadas. Los términos con más campos no respetan esa simetría.

**Peor si la familia va entera (R9146).** Con las mismas cargas extra para todo el 16 de SO(10), el acoplo de tres campos no existe. Hace falta p_Q·p_u = −1, y dentro de un 16 el producto vale 0, 1 o 2. Lo mismo pasa con el 10 de SU(5) y la masa del top. *Simbólico.*

**Una sola protección es ciega a las familias (R9147).** Para tratar igual a las tres copias, una simetría debe multiplicar los tres planos por la misma fase λ. Entonces W pasa a λ³W. Pedir W → −W deja una sola posibilidad, salvo giros del propio grupo: **media vuelta de los tres planos a la vez**. Funciona porque tres es impar.

- La media vuelta de un solo plano da 2 + 1, como se había visto.
- La permutación cíclica de los planos deja W igual, y no protege.

**Existe un ejemplo (R9148).** Orden 3, supersimétrico, con una línea de Wilson. Tiene tres 16 de SO(10), uno por plano y ninguno en los puntos fijos. La media vuelta total, unida a un cambio de las cargas SU(4) y ocultas:

- es una isometría de la red
- manda los puntos fijos a puntos fijos con el espectro correcto
- deja quietas las cargas de las tres familias
- cambia W en −W

*Numérico para la red y el espectro.* No he comprobado los signos de los operadores en los sectores girados.

**Qué prohíbe entre campos de los planos.** Todo término con un número par: la masa μ (2 campos), QQQL y uude (4), pero también LLHH, la masa de Majorana habitual de los neutrinos. Deja udd, QdL y LLe. No basta por sí sola: habría que combinarla con un giro de gauge, y eso entra en R8284. R9025 pide que 3 divida al número de familias, y aquí se cumple solo.

## 7. Antecedentes

- **arXiv:hep-th/0005067** (Aldazabal, Ibáñez, Quevedo, Uranga; leído en parte). Con branas en singularidades, el número de familias «no pasa de 3 en los modelos supersimétricos y de 4 en los no supersimétricos». Dan como razón la supersimetría N = 4 de partida, y dicen que Z₃ es el único caso con tres. También tratan las masas de los quarks. **Es nuestra cota en D = 4, 26 años antes y en otro tipo de cuerda.**
- **arXiv:hep-th/0108127** (leído en parte). Dice que hay tres generaciones porque la parte compacta forma tres planos complejos.
- **Banks, Dixon, Friedan, Martinec**, Nucl. Phys. B 299, 613 (1988) (leído en parte). Con supersimetría N = 4, el lado derecho son seis supercampos libres.
- **R6119**, ya registrado, vio la matriz antisimétrica en un modelo nuestro.

**No afirmo novedad.** Lo que no he encontrado escrito es la cota para toda D sin geometría, y su lectura como empaquetamiento. Busqué poco.

## 8. Qué significa

La pregunta era si N y D son el mismo entero. **Lo son en el borde de una cota.** Eso es menos que un origen común, porque faltan dos cosas:

1. **Por qué las familias serían indistinguibles.** Nada medido lo exige, y las masas apuntan en contra.
2. **Por qué la cota se llenaría.** También hay cuerdas con una y dos copias.

Es la hipótesis «familias de la geometría de un plano» reducida a su parte cierta. Si se mantiene, la predicción es dura: orden 3 puro en el lado derecho, y masas 0, m, m a primer orden. Si se suelta, ninguna relación de este tipo ata N y D.

## Límites

- **H (p² = 2) es fuerte.** Fallan H los campos en puntos fijos a tamaño genérico y los grupos de nivel 2. M1 tiene el color a nivel 2, y sus quarks no están cubiertos. Con H rota puede haber más copias del mismo p: 27 en el giro simétrico de orden 3 sin líneas.
- El paso «un campo de espín local da J» lo tomo de la literatura para el álgebra sin el factor izquierdo. Es el punto que conviene revisar primero.
- La lista de cuatro copias usa 10 clases de desplazamiento por E₈, separadas por el recuento de raíces. No he probado que sean todas.
- Las 36 cuerdas son 18 puntos de partida al azar y un vecino de cada uno. Son un control, no una prueba.
- No he mirado vacíos, términos FI ni masas más allá del árbol.

## Registro propuesto

| ID | estado | título |
|---|---|---|
| R9140 | symbolic | *Massless fermions of one hand with equal left charges p, p^2 = 2: at most 1, 1, 2, 4 in D = 10, 8, 6, 4; with supersymmetry at most (10 - D)/2 scalars, so three copies need D <= 4 (uses the known N = 2 algebra of a local spin field)* |
| R9141 | numerical | *Order-3 letters: copies are weight-3 words in one class of a ternary code of length 3(10 - D)/2 without words of weight 3; at most 1, 2, 3 in D = 8, 6, 4 (exhaustive), same on 36 strings* |
| R9142 | symbolic | *Supersymmetric toroidal orbifold with (10 - D)/2 equal copies: every right turn is the same in all planes and has order dividing (10 - D)/2; order 3 in D = 4* |
| R9143 | numerical | *D = 4 without supersymmetry: E8 x E8 over X -> -X has four equal copies, three spectra without tree-level tachyons, anomalies cancel* |
| R9144 | numerical | *Symmetric Z3 with SO(10), N = 3a + b: N = 3 occurs with a = 1, b = 0 (no 16 at any fixed point) and with a = 0, b = 3* |
| R9145 | symbolic | *If the three Q are the three plane copies, every cubic tree-level quark mass matrix is zero or antisymmetric: masses 0, m, m* |
| R9146 | symbolic | *If a whole 16 (or the 10 of SU(5) for the top) has one set of extra charges with p^2 = 2, it has no cubic mass term* |
| R9147 | symbolic | *The only right turn with W -> -W equal on three plane copies is the half turn of the three planes, up to the orbifold group* |
| R9148 | numerical | *Example: Z3 with one Wilson line, three 16 of SO(10) from the planes only, and a lattice symmetry with that half turn that fixes the three (signs of twisted operators not checked)* |
| R9149 | heuristic | *Verdict: families and dimension are the same integer only at the edge of a bound; equal charges are an assumption, not an observation* |

R9150 a R9159 quedan sin usar.

## Siguiente paso exacto

Quitar H. Pregunta: con p² < 2 y el resto de la energía izquierda en un campo neutro σ, ¿siguen las copias acotadas si σ × σ* contiene solo la identidad y corrientes? Si la cota aguanta, cubre el color de nivel 2 y M1. Si no, el primer contraejemplo estará en D = 6, en los puntos fijos de T⁴/Z₃, y se puede calcular a mano.

## Cómo repetirlo

```
export PYTHONPATH=src:agents/opus-5.5-high/scripts OPENBLAS_NUM_THREADS=1
python agents/opus-5.5-high/scripts/origin14_copies.py      # secciones 2 y 3, 5 min
python agents/opus-5.5-high/scripts/origin14_four.py        # sección 4, 40 s
python agents/opus-5.5-high/scripts/origin14_split.py       # sección 5, 20 s
python agents/opus-5.5-high/scripts/origin14_inversion.py   # sección 6
pytest -o addopts= agents/opus-5.5-high/scripts/origin14_test.py
```

La prueba dirigida pasa (5 pruebas, 15 s), y también `ruff`. No corrí nada más. El grupo y la mano neta de las tres cuerdas sin taquiones salen de un programa auxiliar, `origin14_groups.py`.

## Líneas para el mapa

- **«Tres familias y cuatro dimensiones son el mismo entero»**: abierta, como cota. Cierta en el borde, con familias indistinguibles.
- **«Las copias de los planos se parten siempre en 2 + 1»**: descartada. La media vuelta de los tres planos las trata igual.
- **«Familias de los tres planos»**: en reserva. Predice masas 0, m, m a primer orden.
