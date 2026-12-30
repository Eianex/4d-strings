**Decisión en 4D que cambia: el 3 solo no hace el trabajo del 2 × 3. La cuerda de orden 3 × 3 no puede dar tres familias con ninguna hipercarga, y dos cuerdas de orden 2 × 3 sí las dan. En cambio, «los puntos fijos no pesan» deja de servir como argumento: lo observado no lo pide.**

# core-nine: ¿2 × 3 o 3 × 3?

> **Nota del 30 de diciembre de 2026, integración 89.** **PRECISIÓN a la escalera (R11367):** las maneras se multiplican en *una* operación de orden compuesto, no entre varias (R14424).

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11360 a R11371, solo propuestas. Rama `opus-5.5-high/core-nine`. Un autor, sin revisar. Espectros a nivel árbol, energías a un lazo. Programa: [core_nine.py](../scripts/core_nine.py); salida en [core_nine.txt](../data/core_nine.txt). Parte de `core-tension` y `core-zero`.

## 1. En una página

**La pregunta.** El techo de la ley es 24 ÷ (maneras de cerrar la cuerda). Hay 12 maneras tanto para el orden 2 × 3 como para el 3 × 3. En los dos casos queda 24 ÷ 12 = 2, o sea D = 4. ¿Hace falta el 2?

**Primero, la escalera.** Un primo nuevo multiplica las maneras por 1 + p. Repetir un primo ya usado las multiplica solo por p.

| Camino | Paso 1 | Paso 2 | Paso 3 | Paso 4 |
|---|---|---|---|---|
| **2 y luego 3** | 24 ÷ 1, D = 26 | 24 ÷ (1 + 2), **D = 10** | 24 ÷ [(1 + 2) × (1 + 3)], **D = 4** | – |
| 3 y luego 3 | D = 26 | 24 ÷ (1 + 3), D = 8 | 24 ÷ [(1 + 3) × 3], D = 4 | – |
| solo el 2 | D = 26 | 24 ÷ (1 + 2), D = 10 | 24 ÷ [(1 + 2) × 2], D = 6 | 24 ÷ [(1 + 2) × 2 × 2], D = 4 |

Son techos, no cuerdas. Pero ya hay una diferencia: **el camino 3 × 3 se salta el 10.** Solo «2 y luego 3» da 26, 10 y 4 sin nada en medio ni nada de más.

**Segundo, la materia.** He contado todos los estados sin masa de las ocho cuerdas de la lista de `core-tension`.

1. En la de orden 3 × 3, si el color y la fuerza débil son fuerzas separadas, las familias netas son **cero**.
2. Si la fuerza débil se mete dentro de un SU(3), salen 0, 3 o 6 dobletes de quark netos. En los sitios con 3 **ninguna hipercarga** completa las familias. Está demostrado, sin suponer cargas enteras (sección 3).
3. En la de orden 8 los dobletes netos son siempre pares. Nunca hay tres.
4. Entre las de orden 2 × 3, dos dan tres familias completas con cargas enteras: M50 y la del giro (7, 1, 2)/6.

**Tercero, el peso.** El peso cero de los puntos fijos **no** es lo que mide un observador de cuatro dimensiones. Él mide la suma de todo. En M50 el peso es cero y la suma es enorme.

**En una frase, lo que hoy separa 2 × 3 de 3 × 3:** *en las cuerdas calculadas, con una sola operación, el 3 × 3 no puede dar tres familias y el 2 × 3 sí; además, el 3 × 3 no pasa por D = 10.* No los separa el peso.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha; E8 × E8; una operación; nada girado bajo cero a la izquierda | IMPUESTO | – |
| Tres familias netas; color, fuerza débil e hipercarga | OBSERVADO, usado como filtro | medido |
| El sitio de esas fuerzas y la hipercarga | IMPUESTO: elegidos de una lista | – |
| El 3 × 3 no tiene el signo como paso | DEDUCIDO | *simbólico* |
| El 3 × 3 no da tres familias con ninguna hipercarga | DEDUCIDO | *demostrado con álgebra exacta sobre un espectro numérico* |
| (7, 1, 2)/6 da tres familias con cargas enteras | DEDUCIDO | *numérico* |
| Peso cero = energía pequeña en 4D | **falso** | contraejemplo: M50 |

**Contraejemplo que tumbaría la frase:** una cuerda de orden 3 × 3 con tres familias. Queda un sitio donde buscarla: añadir una línea de Wilson de orden 3. No la he mirado.

**Lo primero que falla.** En las cuerdas 2 × 3 con tres familias, k_Y = 17/3. Las fuerzas medidas piden cerca de 1,3 (estimación de `core-m50`). Ganan al 3 × 3 en familias, pero no describen nuestro universo.

## 2. Las ocho cuerdas

Una sola operación, sin líneas de Wilson. «Peso» es la energía de los puntos fijos, de `core-tension`.

| Giro | Fuerzas, además de U(1) | Fermiones de Weyl | Bosones − fermiones | Peso (M_s⁴) | ¿Tres familias? |
|---|---|---|---|---|---|
| **(10, 2, 4)/9, el 3 × 3** | SU(3)⁶ × SU(2)² | 388 | −18 | +0,0274 | **no, con ninguna Y** |
| (9, 3, 2)/8 | SU(4)³ × SU(3) × SU(2)³ | 518 | −40 | +0,0281 | no: 0, 2, 4, 6 o 10 |
| **(2, 2, 2)/6, M50** | SU(6)² × SU(2)⁴ | 896 | −864 | 0 | **sí** |
| (2, 2, 2)/6, otro lado izquierdo | SU(5) × SU(4)² × SO(8) | 896 | −864 | 0 | no con las Y probadas |
| **(7, 1, 2)/6** | SU(6)² × SU(3) × SU(2)³ | 668 | +48 | +0,0132 | **sí** |
| (2, 3, 3)/6 y (8, 3, 3)/6 | SU(6) × SU(5) × SU(4) × SU(3) | 1144 | −1068 | +0,0202, parte constante | no: 2, 6 o 10 |
| (2, 2, 2)/4 | SO(10) × SU(8) × SU(4) | 1280 | −1576 | +0,0281 | no: 0, 8 o 16 |

**Comprobaciones, en las ocho.**

- Las anomalías se cancelan con la relación de Green–Schwarz.
- Bosones menos fermiones coincide con las funciones del vacío, que es una cuenta independiente. En M50, el espectro coincide además con el de `core-m50`.
- No hay taquión sin momento interno. En la de orden 9, la izquierda empieza en 0 en todas las clases giradas. La derecha empieza en −1/9 en seis de las ocho: los dos lados no bajan nunca a la vez.
- En los órdenes 9 y 8 y en (7, 1, 2)/6 tampoco lo hay a ningún tamaño del toro. Las clases que sienten el toro conservan una supersimetría cada una.

**Materia de la cuerda 3 × 3.** 223 fermiones vienen de la clase sin girar, 81 de las clases 1, 4 y 7 (tres copias de una pareja (3, 3) que une los dos E8) y 84 de la clase 6. Hay dos U(1); una combinación es anómala.

**¿Tiene el signo como paso?** No. Nueve es impar y ninguna potencia da el signo. Su historia es otra:

1. La cuerda de partida es E8 × E8, con supersimetría.
2. La operación hecha tres veces es un tercio de vuelta que conserva una supersimetría.
3. La operación entera da un tercio de vuelta a esa supersimetría, y así la rompe.

Ojo: **no es una cuerda «solo con el 3».** Sus electrones vienen de la supercuerda de la derecha, que ya trae un signo dentro. Lo que falta es el signo como operación sobre toda la cuerda.

## 3. Por qué el 3 × 3 no da tres familias

**Con color y fuerza débil separados.** Cada E8 deja tres SU(3) y un SU(2). Los dobletes de color salen del sector sin girar, en parejas de SU(3): (1, 2), (2, 3) y (3, 1). Cada SU(3) aparece en una pareja como 3 y en otra como 3̄. La resta es cero. La fuerza débil del otro E8 no los toca.

**Con la fuerza débil dentro de otro SU(3).**

1. En el mismo E8: 0 o 6 dobletes netos.
2. En el otro E8: 0, o 3 si son los dos SU(3) que unen las clases 1, 4 y 7. Son seis sitios equivalentes.
3. En esos seis, los tripletes sueltos tienen cargas αᵢ + zⱼ y γₖ − αᵢ, y los antitripletes γₖ + zⱼ. Cada terna α, z, γ suma cero. Hay además tres iguales, de las clases giradas.
4. Tres familias piden que, al restar unas de otras, queden tres cargas 2/3 y seis −1/3 (tres de ellas para cancelar las giradas).
5. Se comparan las sumas de cuadrados, cubos, cuartas potencias y así hasta la octava. La de los cuadrados fija la suma de los α²: vale 1/3. Quedan seis ecuaciones con cinco incógnitas, y **son incompatibles**. ∎

*La incompatibilidad se comprobó con una base de Gröbner exacta. No tiene solución ni con números complejos.*

**Límite.** Color y fuerza débil con raíces de la cuerda (nivel 1). No he mirado combinaciones diagonales de dos SU(3).

## 4. La cuerda de giro (7, 1, 2)/6

Es la sorpresa. Sus ángulos son los de la ley, (0, 1, 1, 2)/6. El 7 es una vuelta entera de más que rompe la supersimetría. Un E8 lleva exp(2πiY) y el otro el elemento de M50.

1. **Tres familias netas y cargas enteras**, en dos clases de sitio. Otros sitios dan 1, 4, 5 o 6. El 3 no está forzado: está permitido.
2. **Primer sitio**, color dentro de SU(6) y fuerza débil del mismo E8. Hay Higgs y masa a primer orden para up, down y electrón. Las tres Q netas salen del sector sin girar (5 menos 2). Sobran 384 fermiones cargados.
3. **Segundo sitio**, fuerza débil del otro E8. Las tres Q salen de la clase 1, sin espejos, pero no tienen masa a primer orden.
4. **Falla:** k_Y = 17/3. Con 5/3 da 6 o 4 familias.
5. **Energía total:** +0,0132 M_s⁴, la más baja de la tabla entre las que están calculadas enteras, y no depende del toro.

No sé si está publicada y no digo que sea nueva.

## 5. ¿Importa que los puntos fijos no pesen?

**La idea a probar:** al crecer el espacio interno, el peso de los puntos fijos queda pequeño frente al trozo que llena todo el volumen.

**Paso 1, separar.** Sea v el volumen interno en unidades de cuerda:

        V = a × v + b

El primer trozo vive en todo el espacio interno. El segundo, b, es el peso.

**Paso 2, doblar todos los tamaños.** El volumen crece 2 × 2 × 2 × 2 × 2 × 2 = 64 veces.

| Unidades | Trozo del volumen | Peso |
|---|---|---|
| de cuerda | × 64 | × 1 |
| de Planck en 4D, con la fuerza de 4D fija | × 64 | × 1 |
| de Planck en 4D, con el acoplo de D = 10 fijo | ÷ 64 | ÷ 4096 |

La razón: M_P² es proporcional a v ÷ (acoplo de D = 10)². Entonces V ÷ M_P⁴ es proporcional a a ÷ v + b ÷ v². *Simbólico.*

**Paso 3, leer.** En todas las unidades, el peso pierde un factor 64 frente al volumen. **La sospecha se confirma: con a distinto de cero y espacio grande, el peso es secundario.**

**Un matiz.** «Grande» tiene un límite. Con acoplo débil y fuerzas como las medidas, el volumen no puede pasar mucho del tamaño natural de la cuerda. Un peso de 0,03 iguala al trozo del volumen de M50 en un tamaño parecido a ese. En la práctica los dos son comparables. *Estimación.*

**Paso 4, el caso contrario.** Si el espacio interno conserva supersimetría lejos de los puntos fijos, a = 0. Pasa en el orden 9, en el 8 y en (7, 1, 2)/6. Entonces **el peso es toda la energía**, y ahí sí sería lo observado.

| Cuerda | Volumen | Peso | Total | En unidades de Planck |
|---|---|---|---|---|
| M50, punto E₆ | 0,116 | **0** | 0,116 | unas 2 × 10⁻³ |
| orden 9 | 0 | 0,0274 | 0,0274 | unas 4 × 10⁻⁴ |
| (7, 1, 2)/6 | 0 | 0,0132 | 0,0132 | unas 2 × 10⁻⁴ |
| observado | – | – | – | unas 10⁻¹²⁰ |

*La última columna usa una fuerza unificada g² = 0,5 y la relación habitual M_s² ≈ g² M_P² ÷ 4. El factor depende de convenios.*

**El resultado es irónico.** Donde el peso es cero, no es él quien manda. Donde manda, no es cero.

**Dicho sin rodeos.** La energía de vacío observada no selecciona «peso cero». Selecciona que la suma sea casi nula. Para eso, en M50 haría falta un peso **negativo** de −0,116. Dentro de la ley, «peso cero» es una propiedad bonita del 2 × 3 con el signo aparte. No es una condición física conocida. Y descartaría a (7, 1, 2)/6, que también es 2 × 3 y tiene tres familias.

## 6. ¿Mueve algo un peso distinto de cero?

1. **El dilatón, sí.** Con b positivo la fuerza de 4D cae hacia cero. La pendiente, con el campo en unidades de Planck, es 2√2 ≈ 2,8. Es demasiado empinada para acelerar el universo, que pide menos de √2 ≈ 1,4. El trozo del volumen empuja en la misma dirección, así que quitar el peso no lo arregla.
2. **El tamaño del toro, no**, con la fuerza de 4D fija. El volumen sí lo empuja, hacia tamaños pequeños. En los órdenes 9 y 8 y en (7, 1, 2)/6 el toro queda libre a un lazo.
3. **Los campos de los puntos fijos.** No reciben empujón lineal en el punto simétrico (R11324, `core-tension`). Su masa a un lazo **no está calculada**. Sin ella no sé si alguno se vuelve inestable.
4. **Algo visible en 4D:** solo la suma. No conozco ningún efecto del peso que un observador pueda separar del total.

## 7. Tabla de la ley

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 vibraciones | cuerda bosónica | – | D − 2 ≤ 24 ÷ 1 | – |
| 2. El signo | supercuerda a la derecha; que el signo sea operación propia | electrones | D − 2 ≤ 24 ÷ (1 + 2) | 3 × 3: tiene electrones y ninguna operación de signo |
| 3. El tercio | nada bajo cero; un solo giro | materia distinta de antimateria | D = 4 | órdenes 8 y 9 |
| 4. 2 × 3 y no 3 × 3 | una operación, sin líneas de Wilson; clase de `core-tension` | **tres familias** | el 3 × 3 cae | una línea de Wilson podría salvarlo |
| ~~Peso cero~~ | se retira como motivo | la energía total, no el peso | – | M50: peso 0, total 0,116 |

**Qué gana la ley.** Un dato observado que hace caer a su competidor más serio. **Qué pierde.** El peso cero como candidato a principio. **Qué falta.** Tener tres familias sigue siendo un filtro, no una consecuencia.

## 8. Correcciones y límites

- **A `core-tension`, sección 4:** «deja color y fuerza débil separados en cada E8» es cierto en las fuerzas, pero con esa lectura las familias netas son cero.
- **A `core-tension`, sección 1:** «solo el 2 × 3 pesa cero» necesita «con el signo como paso propio». El 2 × 3 con giro (7, 1, 2)/6 pesa 0,0132, y su propia tabla lo decía.
- **A R11332:** la cadena que llega al 2 × 3 pidiendo peso cero sigue siendo correcta como condición, pero ese paso no tiene respaldo observado.
- «Tres familias» es la cuenta neta frente a las fuerzas conocidas. No he comprobado que las parejas sobrantes ganen masa, ni buscado un vacío.
- Hipercargas probadas en las otras cuerdas: 62 400, con k_Y 5/3 y 17/3. Solo en el orden 9 vale para todas. En el 8, en (2, 3, 3)/6 y en (2, 2, 2)/4 basta con que nunca hay 3 dobletes netos.
- «El 3 × 3» es aquí *la* cuerda de orden 9 de esa clase. No he mirado giros solo a la derecha, intercambio de los E8 ni dos operaciones de orden 3.
- Los pesos vienen de `core-tension`; aquí solo se ha comprobado su parte sin masa.
- Hay cuerdas publicadas de orden 4 con tres familias (`core-short`). Que tres familias pidan el 2 × 3 **no** es un teorema.
- Ejecutado: `core_nine.py` con `spectrum`, `families`, `anyy`, `readings six` y `planck`, unos quince minutos en total, y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11360 | Full massless spectra of the eight one-operation strings listed in R11327 and R11329: anomaly-free, no tachyon without inner momentum, N_b - N_f equal to the eta-quotient constants | numerical |
| R11361 | The order-9 string has forces SU(3)^6 x SU(2)^2 x U(1)^2, 388 Weyl fermions, N_b - N_f = -18; no power of its operation is the sign; its cube keeps one supersymmetry, which the operation turns by a third | numerical; the last part symbolic |
| R11362 | In the order-9 string colour SU(3) and weak SU(2) as separate factors give zero net quark doublets | numerical; by hand from the multiplets |
| R11363 | In the order-9 string no hypercharge, whole or not, gives three families with colour and weak force at level one | symbolic (unit ideal) on a numerical spectrum |
| R11364 | The order-8 string has an even net number of quark doublets in every level-one place, so never three families | numerical, complete list of places |
| R11365 | The order 2 x 3 string with turn (7,1,2)/6, exp(2 pi i Y) in one E8 and the M50 element in the other has three net families with whole charges, Higgs doublets and first-order u, d and e masses in one place; k_Y = 17/3 | numerical |
| R11366 | Without Wilson lines, among those eight strings only the two order 2 x 3 strings M50 and (7,1,2)/6 have three complete net families with the hypercharges tried | numerical; for order 9 any hypercharge |
| R11367 | Ladder of ceilings by path: 2 then 3 gives 26, 10, 4; 3 then 3 gives 26, 8, 4; 2 alone gives 26, 10, 6, 4 | symbolic, from R11285 and R2462 |
| R11368 | V/M_P^4 is a/v + b/v^2 at fixed ten-dimensional coupling and (a v + b) at fixed 4D coupling: the fixed-point weight is subleading by 1/v when the bulk piece a is not zero | symbolic |
| R11369 | When the bulk keeps supersymmetry (orders 8, 9 and (7,1,2)/6) the weight is the whole one-loop energy, and in those listed strings it is not zero; in M50 it is zero and the bulk piece 0.116 M_s^4 remains | symbolic with numerical values |
| R11370 | The observed small vacuum energy does not select zero fixed-point weight | verdict, from R11368 and R11369 |
| R11371 | A positive weight pushes only the 4D dilaton at fixed 4D coupling, with slope 2 sqrt 2 in Planck units; the size is pushed only by the bulk piece | symbolic, one loop |

R11372 a R11379 quedan libres.

**Para el mapa.** Cuerda de orden 9: **apartada** en su forma sin líneas, porque ninguna hipercarga da tres familias. Cuerda de orden 8: **apartada**, dobletes siempre pares. Cuerda (7, 1, 2)/6 (etiqueta propuesta, M52): **laboratorio**, tres familias y ángulos de la ley, k_Y 17/3. M50: **laboratorio**, sin cambios.

**Siguiente paso.** Añadir una línea de Wilson de orden 3 a la cuerda de orden 9 y contar los dobletes netos. El toro solo admite una, así que la lista es corta. Si nunca salen tres familias, el 3 × 3 cae del todo en esta clase. Si salen, la frase de la sección 1 se rompe.

## Nota al integrar (29 de diciembre, integración 65)

- «Falla k_Y = 17/3» en M52 **supone cargas enteras**. Sin pedirlas se llega a 8/3, y no menos (`core-m52`, R11447).
- El giro de M52 está publicado desde 2002: [hep-th/0202057](https://arxiv.org/abs/hep-th/0202057), tabla 1 (R11442).

## Nota al integrar (30 de diciembre, integración 66)

- Los términos de masa de M52 dejaban fuera los escalares con vibración. Añadidos en `core-sixth` (R11567): no cambia ninguno para fermiones cargados.
- El punto simétrico de M52 es una silla a un lazo (`core-min`, R11508).
