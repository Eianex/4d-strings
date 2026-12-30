**Decisión en 4D que cambia: M56 no está sujeta a cuatro dimensiones en su punto de trabajo. El par 289 + 297 ya está encendido en ese punto, y crecer es una de sus 15 direcciones libres. Nada de lo que sabemos calcular lo para: con coeficientes exactos hasta cuatro campos hay solución a todos los tamaños probados, y hasta siete campos el tamaño del par desaparece de las ecuaciones. M56 sigue siendo la cuerda de trabajo, pero «las otras seis se quedan pequeñas» hay que escribirlo como IMPUESTO también en ese punto.**

**Lo que falla primero no es la solución, es la cuenta: cuando la dirección mide 1,5 veces su tamaño inicial, un valor más ya no hace un término más pequeño, y el cálculo por campos deja de valer.**

# core-stop: ¿algo detiene al par 289 + 297 en el punto de trabajo de M56?

> **Nota del 30 de diciembre de 2026, integración 76.** **CORRECCIÓN al §4** (R12640, `core-push15`): las direcciones libres son 13, no 15; dos las gasta una raíz rota del SU(3) oculto. El par sigue siendo libre.

> **Nota del 30 de diciembre de 2026, integración 75.** **CORRECCIÓN al §1 y al §6.** Los nueve acoplos valen g (R12502). «El muelle empuja hacia fuera» vale solo con los demás valores apagados (R12503). En el punto de trabajo tira hacia dentro, si solo el dilatón rompe la supersimetría a energía cero (R12505), un vacío que no se conoce. «Seis pequeñas» sigue impuesto (R12509).

> **Nota del 30 de diciembre de 2026, integración 74.** Registrado como R12440 a R12451; un autor. El trío S′ · S · V de M60 sí está encendido en el punto vecino de `core-charm60` (Azc): 0,49, 0,49 y 0,52, leído de los datos. Que la pareja crezca «hasta 300 veces» es lo que dicen las ecuaciones cortas; solo es fiable hasta 3 veces, que son 1,5 en tamaño.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12440 a R12451, solo propuestas. Rama `opus-5.5-high/core-stop`. Un autor, sin revisar, nivel árbol y supersimetría exacta salvo el apartado 6. Programa: [core_stop.py](../scripts/core_stop.py); salida en [core_stop.txt](../data/core_stop.txt). Sigue a `core-close` y usa el punto de 28 valores de `core-point56`, que otro agente (`core-check70`) está revisando.

## 1. Una página para el propietario

**La pregunta.** En M56 hay dos campos de carga opuesta, el 289 y el 297. Encenderlos a la vez da tamaño a una quinta dirección. `core-close` lo vio en un juego de valores que no era el nuestro. En el punto de trabajo había un término que parecía oponerse. ¿Se opone de verdad?

**La cuenta, por pasos.**

1. **Mirar si ya están encendidos.** Sí. Sus tamaños son X = 2,1 y X = 5,7. El punto de trabajo ya vive dentro de esa dirección.
2. **Buscar quién los frena.** El único candidato es una ecuación con tres productos:

        110 · 289 = 164 · 268 + 165 · 267      (con signos y fases)

   Si el 289 crece, el 110 baja lo mismo y el producto no cambia. *Ejemplo:* 2 · 6 = 12, y también 4 · 3 = 12, y 12 · 1 = 12. El freno se afloja solo.
3. **Comprobarlo.** He hecho crecer el par en doce pasos, hasta 300 veces. A cada paso he resuelto otra vez todas las ecuaciones, con error menor que 10⁻¹³. Siempre hay solución. Los demás valores se mueven poco: el mayor pasa de 6,2 a 7,1.
4. **Buscar frenos más largos.** Hasta siete campos no hay ninguno. Con ocho queda uno que puede notar el tamaño, y se debilita cuando el par crece. No sujeta.

**Hasta dónde vale.** El tamaño inicial es el de la cuerda. En el punto de trabajo la dirección mide 1,2 veces ese tamaño. En 1,5 veces la cuenta por campos deja de ser fiable. Más allá, «sigue habiendo solución» es lo que dicen las ecuaciones cortas, no una prueba.

**Qué forma tendría la quinta dirección.** Un segmento con dos extremos, no un círculo. *Argumento a mano:* en un círculo liso las partículas zurdas y diestras irían siempre en parejas, y M56 no pierde sus tres familias al mover el par.

**Qué mantendría pequeñas las seis en un universo real.** Hoy, **nada conocido**. Hay tres candidatos.

- *Un término de la cuerda.* No lo hay hasta siete campos. El de ocho no sujeta. Más largos no los he mirado.
- *La rotura de la supersimetría.* Sería lo natural: da un muelle a cada campo. Pero el signo no está decidido. Si los acoplos valen lo que creo, al empezar el muelle empuja hacia fuera.
- *Que el campo no haya viajado.* Es lo más modesto. Para que la dirección mida 10 veces más, el campo tiene que recorrer 2,3 veces la escala de Planck. Para que mida una micra, unas 64 veces. *No crecer pide no viajar tanto, pero no explica por qué se quedó.*

Por tanto: **«dos grandes y seis no» es IMPUESTO.** Lo observado dice que no son grandes, no por qué.

| Enunciado | Tipo | Confianza |
|---|---|---|
| M56, su giro, la paridad que protege al protón y los 28 valores | **IMPUESTO** | – |
| Solo cuatro dimensiones grandes; color, fuerza débil e hipercarga enteros | **OBSERVADO** | – |
| El par ya está encendido en el punto de trabajo | **DEDUCIDO** del punto guardado | *leído de los datos* |
| Crecer es una de las 15 direcciones libres | **DEDUCIDO** | *numérico, coeficientes exactos hasta cuatro campos* |
| Hay solución a todos los tamaños probados | **DEDUCIDO** | *numérico; fiable hasta 1,5 veces* |
| Hasta siete campos el tamaño no aparece en las ecuaciones | **DEDUCIDO** | *a mano, con ceros exactos del programa* |
| Que esa dirección sea una quinta dimensión | **PROBABLE** | *usa R8501, que no está revisada* |
| Dos grandes y seis no | **IMPUESTO** | – |

**Qué añade a la ley 26 → 10 → 4.** La ley cuenta qué direcciones quedan quietas: 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4. Eso no cambia. Lo que se quita es una esperanza: que la cuerda de trabajo sujetara sola las otras seis. No lo hace.

## 2. Qué términos llevan al par (R12440, R12441)

*Exacto. Lista de W de `core-point56` hasta seis campos, ampliada aquí.* De los 28 valores, los dos del par están encendidos.

| Término | Apagados | Coeficiente | Qué hace |
|---|---|---|---|
| 110 · 186 · 289 | 186 | 1 en unidades de g | ecuación del 186 |
| 75 · 161 · 297 | 75 y 161 | 1 | masa para los dos |
| 93 · 197 · 297 | 93 y 197 | 1 | masa para los dos |
| 75 · 297 · (cinco productos de cuatro valores) | 75 | no cero, sin calcular | ecuación del 75 |
| 46 · 103 · 110 · 194 · 263 · 287 · 289 | ninguno | no cero, sin calcular | siete campos |

**Los que no son de ese tipo son cero.** Busqué todos los términos permitidos con 289 o 297, hasta ocho campos, con un campo apagado como mucho, que no contengan 110 · 289 ni toquen a 75, 161, 93 o 197. Son 17: 2 de cinco campos, 4 de seis, 2 de siete y 9 de ocho. **Los 17 son exactamente cero.**

## 3. Por qué el término 110 · 289 no frena (R12442, R12443)

*A mano, con las listas de arriba.* Llamo A = 164 · 268 + 165 · 267 y B = 46 · 103 · 194 · 263 · 287, con sus coeficientes dentro.

1. **El 186.** Todo lo que lleva 110 · 289 se junta en (110 · 289) · (186 + B). La ecuación del 186 pide 110 · 289 = A. Las del 110 y del 289 piden lo mismo las dos: 186 = −B. El 186 se recoloca y no queda ninguna condición sobre el tamaño del par.
2. **El 161.** Todo lo que lleva 297 y 75 se junta en 75 · 297 · (161 + cinco productos). Con 75 = 0 y el 161 recolocado, tampoco queda ninguna. El 93 y el 197 se quedan en cero.
3. **Resultado.** Hasta siete campos, 289 y 297 solo aparecen dentro de esas combinaciones. El producto 289 · 297 no aparece.
4. **Con ocho campos.** Hay cuatro términos con el 110 y sin el 289, todos distintos de cero: 110 · R, con R una suma de cuatro productos que incluye 27 · 46 · 121 · 202 · 266 · 267 · 309. Como 110 = A ÷ 289, valen A · R ÷ 289. Este sí nota el tamaño, pero **baja cuando el par crece**. Se anula si R = 0 o A = 0. No es un tope: si algo hace, es empujar hacia fuera.

*Límite:* no es una prueba de que exista el vacío a siete campos. Las ecuaciones del 190 y del 191 ya tenían ahí un producto solo, sin el par, y eso sigue abierto.

## 4. Matriz de masas en el punto (R12444, R12445)

*Numérico, coeficientes exactos hasta cuatro campos.* De los 50 campos pares, 22 pesan, 13 pertenecen a las fuerzas ocultas y **15 son direcciones libres**, como decía R12091.

- **El par solo** no es libre: se une al 186 a través del 110, con 0,27 de la masa mayor de la matriz.
- **El par acompañado** sí: el 91 % de esa dirección está dentro de las 15 libres. La que cambia 289 · 297 es 62 % del 289, 30 % del 297 y un 8 % de 110, 164, 165, 267 y 268.

**Otras clases de la lista de `core-close`:**

| Conjunto | En el punto |
|---|---|
| Tríos del 25 (plano de 1/3) | 2, 3, 26 y 28 impares; el **25 pesa**; cerrado |
| Tríos del sector 2 | 123, 196 y 246 impares; cerrado |
| 293 + 306 | impares los dos; cerrado |
| 294 + 301 | pares, pero **pesan los dos**; cerrado |
| 295 + 302 | impares los dos; cerrado |
| **289 + 297** | **libre** |

El par es el único conjunto suelto de los listados. No he vuelto a mirar aquí los conjuntos de cinco campos: `core-close` los da por cerrados en todas las paridades buenas. Los que mezclan clases siguen sin mirar.

## 5. El par en pasos (R12446, R12447)

*Numérico. D = 0 de todo el grupo oculto y F = 0 hasta cuatro campos, resueltos en cada fila.* S es la raíz de X₂₈₉ · X₂₉₇. «Factor» es lo que multiplica a un término un valor más del par, 0,29 · √X.

| S respecto al punto | X₂₈₉ | X₂₉₇ | X₁₁₀ | Factor | Tamaño de la dirección |
|---:|---:|---:|---:|---:|---:|
| 0,001 | 0,00 | 3,5 | 2,17 | 0,54 | 1,00 |
| **1** | **2,1** | **5,7** | **2,13** | **0,69** | **1,2** |
| 2 | 5,4 | 8,9 | 2,13 | 0,87 | 1,35 |
| **3** | 8,8 | 12,3 | 2,13 | **1,02** | **1,5** |
| 6 | 19 | 23 | 2,13 | 1,4 | 1,8 |
| 20 | 67 | 72 | 1,13 | 2,5 | 2,9 |
| 100 | 343 | 349 | 0,31 | 5,4 | 11 |
| 300 | 1035 | 1042 | 0,12 | 9,4 | 64 |

- Error menor que 10⁻¹³ en F y menor que 10⁻¹² en D en todas las filas. Siempre 15 direcciones libres y las mismas fuerzas ocultas rotas.
- Los otros valores se quedan entre 0,05 y 7,1. Ninguno se apaga, salvo el 110, que baja poco a poco.
- El par también puede bajar hasta cero.

**Dónde deja de valer.** Con S tres veces mayor, X llega a 12 y el factor a 1. Desde ahí cualquier término largo pesa tanto como uno corto. En el punto de trabajo ya vale 0,69: el margen es poco.

**De X al tamaño.** *A mano, heurístico.* Un par de valor común v recorre una distancia 2v. Si la dirección es un tamaño de la cuerda, su logaritmo es esa distancia en unidades de Planck: ln(tamaño) = 2v ÷ M_P, con v = M_P · g · √X ÷ 4π. Uso el menor de los dos X, 1/α = 19 y olvido los demás valores. *Ejemplo:* X = 2,1 da v = 0,094 y tamaño e^0,19 = 1,2.

**Por qué un segmento.** *A mano, no comprobado con otro programa.* Los dos campos del par llevan la misma mitad derecha y salen del sector 3. En la cuerda sin girar de la que vienen, la operación les cambia el signo a los dos. Vista en los ejes nuevos, esa operación lleva la coordenada x a −x. Un círculo con x y −x identificados es un segmento. Encaja con que la materia siga siendo de una sola mano.

## 6. ¿Y si la supersimetría se rompe? (R12448)

*Heurístico y condicional: las mismas hipótesis de `core-grow`, solo el dilatón, energía cero y un lazo, que no tienen vacío hallado.* Se cuentan parejas menos fuerza, como allí.

| | 289 | 297 | Media, γ/g² | Masa² media a 10⁸ GeV |
|---|---:|---:|---:|---:|
| Fuerza que siente (2 por la carga + 1 por un SU(2) oculto) | 3 | 3 | | |
| Parejas con un campo del sector 0 (valen g) | 2 | 3 | −0,5 | **positiva**, +1,6 |
| Parejas solo giradas, si también valen g | 3 | 6 | +4 | **negativa**, −4,0 |

La masa va en unidades del gravitino al cuadrado. El signo depende de los nueve acoplos entre campos girados, que `core-grow` dejó sin tamaño. El programa exacto les da módulo 1 en su unidad, pero no lo tomo como prueba. Con todos iguales a g el par sale empujado hacia fuera cerca del punto simétrico. El número −4,0 solo indica el signo: a ese tamaño la fórmula de primer orden ya no vale. En el punto de trabajo, además, casi todas esas parejas pesan mucho y el efecto es menor.

## 7. M60: el trío que ya está encendido (R12449)

La pregunta es solo por el trío S′ · S · V en los puntos A y B.

- **Hasta cuatro campos: libre en los dos.** Ningún término de F lo contiene (R12369). De cinco campos no existe ninguno en esta cuerda (`core-third`).
- **Con seis campos, punto A: no decidido aquí.** Hay términos que tocan direcciones libres. No he mirado si alguno contiene el trío.
- **Punto B:** según R12135, el primer término que toca una dirección libre tiene nueve valores, o sea diez campos. Si esa lista es completa, el trío es libre hasta nueve campos.
- `core-charm60`, sin integrar, encuentra desde A un punto vecino con F resuelto hasta ocho campos. No he comprobado que allí el trío siga encendido.

**Veredicto:** ningún freno encontrado. Libre hasta cinco campos en A y, por reglas de selección ajenas a este trabajo, hasta nueve en B. Paro ahí, como pedía el encargo.

## 8. Lo primero que falla y correcciones

**Lo primero que falla:** la frase «que el punto de trabajo esté frenado es posible», de `core-close` §4. No lo está.

- **A `core-close` §4.** El término 110 · 289 es real, pero no frena: el 110 se adapta y el 186 se recoloca.
- **A `core-close`, R12373.** El término de ocho campos 4 · 27 · 74 · 106 · 217 · 268 · 289 · 297 figuraba como «no se ve que sea cero». **Es cero exacto**: con seis órdenes de los campos en vez de dos, uno cancela todas las piezas. El coeficiente no depende del orden.
- **Al encargo.** Pedía encender el par en pasos. Ya estaba encendido: aquí se cambia su tamaño, hacia arriba y hacia abajo.
- **Propia.** Mi primera cuenta de la fuerza olvidaba el SU(2) oculto que siente el par: 3, no 2. No cambia los signos.

## 9. Límites

- Un autor y un programa. El punto de 28 valores está en revisión; si cae, cae el §4 y la tabla del §5. El argumento del §3 solo usa qué campos están encendidos.
- F exacto hasta cuatro campos. De cinco a ocho solo sé qué términos son cero. A partir de nueve no he mirado nada.
- Que crecer el par sea abrir una dimensión se apoya en R8501 con lo demás apagado. Con 26 valores más encendidos es un argumento físico. **No he construido la cuerda del final.**
- No he seguido las masas de las familias ni el encuentro de las fuerzas mientras el par crece. Podrían excluir tamaños grandes por observación. Eso no sería un freno.
- **Ejecutado:** las órdenes `terms`, `mass`, `walk`, `long` y `push` de `core_stop.py`, cada una de medio minuto a dos minutos, y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12440 | At the 28-value point of M56 the pair 289, 297 is already on (X = 2.12 and 5.66); to six fields it enters W only through 110 186 289, 75 161 297, 93 197 297 and 75 297 times five products | numerical, exact coefficients to four fields |
| R12441 | The 17 allowed terms of M56 with 289 or 297, five to eight fields and at most one field off, that contain neither 110 289 nor any of 75, 161, 93, 197, have coefficient exactly zero | numerical, exact cancellation |
| R12442 | To seven fields the size 289 297 drops out of all F equations at that point: 110 289 = A fixes only 110, and fields 186 and 161 absorb the longer terms | symbolic, by hand, uses R12440 and R12441 |
| R12443 | At eight fields four terms with 110 and without 289 remain; they scale as 1 / 289, so they weaken as the pair grows and cannot hold it | symbolic for the scaling; coefficients not computed |
| R12444 | The growth of the pair is one of the 15 free directions: 91 per cent of the pure pair direction lies in them; the pure pair alone pairs with field 186 | numerical |
| R12445 | Of the pairs and trios of zero charge listed in core-close, only 289 + 297 is free at the 28-value point; field 25 and the pair 294, 301 are massive, the others contain odd fields | numerical |
| R12446 | D = 0 of the whole hidden group and F = 0 to four fields have a solution for sqrt(X289 X297) from 0.001 to 300 times the stored one, always with 15 free directions | numerical |
| R12447 | The expansion in fields stops being reliable at three times the stored size (X about 12), where the direction is about 1.5 times its symmetric size | heuristic |
| R12448 | One-loop sign of the pair with dilaton breaking: positive with the five couplings known to be g, negative if the nine couplings among twisted fields are g too | heuristic, open |
| R12449 | M60: the trio (S', S, V) is free to five fields at points A and B; at A six fields are not decided | numerical, uses R12369 and core-third |
| R12450 | The direction opened by the pair is a segment, not a circle, as a four-dimensional spectrum of one hand requires | heuristic, by hand |
| R12451 | 'Two directions large, six not' is imposed also at the working point of M56 | verdict |

R12452 a R12459 quedan libres.

**Mapa.** M56: **candidata**, sin cambio de estado; nota: el par 289 + 297 es una dirección libre de su punto de trabajo y nada conocido lo sujeta. M60: **abierta**, sin cambio.

## 11. Siguiente paso

El tamaño exacto de los nueve acoplos 1–2–3 del par, por ejemplo 110 · 186 · 289. Es un cálculo de tres campos. Con él se sabe el signo del §6: si la supersimetría rota devuelve el par a su sitio o lo suelta. Antes de eso no merece la pena buscar términos de nueve campos.
