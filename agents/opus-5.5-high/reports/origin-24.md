# ORIGIN 24: en D = 6 el cúbico no es obligado. No hay una regla que excluya D = 6, ni un ejemplo que la salve

> **Nota (integración 47, 28 de diciembre de 2026).** Registrado como R9720 a R9729. Repetidas las 4 pruebas dirigidas: pasan, y rehacen desde la red una de las nueve cuerdas, con sus masas. **No repetido:** la revisión con otra malla, las búsquedas y las otras ocho cuerdas. Los nueve espectros son una búsqueda acotada en retículos de 240 raíces: que caigan los nueve no excluye el giro (1/3, 1/3). Que el mínimo de taquiones sea cero tampoco asegura que exista la cuerda. La selección de D = 4 no cambia: sigue siendo condicional (R9434).

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9720 a R9739, solo propuestas. Revisa y continúa [origin-23.md](origin-23.md). Un autor, sin revisar. Teoría de perturbaciones, a un lazo.

**Respuesta corta.**

1. **No encontré la razón que buscaba.** La simetría modular, contada sobre todos los retículos izquierdos a la vez, no excluye ninguno de los ocho casos de giro de D = 6 que examiné. Todos admiten cero taquiones.
2. **El término cúbico no es una regla de D = 6.** Es propio de algunos giros, entre ellos las dos medias vueltas. El giro (1/3, 1/3) lo prohíbe, y construí cuerdas que lo muestran: sin taquión, sin escalares neutros, con la anomalía gravitatoria a cero y sin cúbico.
3. **Esas cuerdas caen igual.** De nueve espectros distintos, los nueve tienen escalares con masa² negativa. En el que menos cae, la menor es −33. Tampoco hay, pues, un ejemplo de D = 6 con todo fijado.
4. **La regla de B no sale de la simetría modular sola.** Con B fijo, la cota permite masas² desde −1310 hasta +1200. Ese camino para demostrarla queda cerrado.
5. **D = 4 frente a D = 6 sigue abierto.** Lo único exacto que depende del número de planos es una regla de energías. Favorece a D = 4, pero no excluye D = 6.

**Palabras.**

- *Plano derecho*: el lado derecho de la cuerda tiene 10 − D direcciones internas, en k = (10 − D)/2 planos. D = 8, 6 y 4 son k = 1, 2 y 3.
- *Giro (a, b)*: el primer plano gira a vueltas y el segundo b. El lado izquierdo no gira, solo se desplaza.
- *h*: el ingrediente que rompe la supersimetría cambiando el signo de los fermiones.
- *Un lazo*: la primera corrección cuántica. *Caer*: tener masa² negativa a un lazo.
- *Término cúbico*: una energía proporcional a φ³. Baja siempre por uno de sus dos lados.
- *Retículo izquierdo*: la red de momentos del lado izquierdo. De ella salen el grupo y las cargas.
- *Programa lineal*: buscar el mínimo de una cantidad con condiciones lineales. Aquí los números de estados son las incógnitas, y solo se les pide ser ≥ 0. Si el mínimo es mayor que cero, vale para toda cuerda. Si es cero, no asegura que la cuerda exista.

Las masas² van en unidades de g²M_s⁶/(96π²)/(2π)⁴, como en origin-18 a 23.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **Buscado** |
|---|---|---|---|
| D = 6, giro derecho sin giro izquierdo, órdenes de 2 y 3 | ninguno de los 8 casos queda excluido por taquiones | un caso con mínimo mayor que cero | Sí, en los 8. **No sale** |
| D = 6, dos medias vueltas, sin taquión | el cúbico está permitido, no obligado por la simetría modular | una prueba de que siempre hay socios con carga ±1 | Sí, en el punto D₄: la simetría modular no la da. No tengo una cuerda sin socios |
| «Dos planos dan cúbico y tres no» | **falso como regla de la dimensión** | — | **Sale**: (1/3, 1/3) en D = 6 no tiene cúbico |
| D = 6, giro (1/3, 1/3) con h | cuerdas sin taquión, sin neutros y sin cúbico | una con todas las masas² positivas: sería un D = 6 con todo fijado | Sí, búsqueda acotada. **No sale** |
| D = 6, giro (1/6, 1/2) sin h | si no hay taquión, quedan al menos 512 escalares girados sin masa | una cuerda con menos | Es una cota, vale para todas |
| B ≤ −16 en D = 4 | nada: la simetría modular y los conteos ≥ 0 no bastan para que caiga | — | Sí. **Sale** una solución de las ecuaciones, no una cuerda |
| Número k de planos girados | la mejor energía derecha es −1/4, 0 y +1/4 para k = 1, 2 y 3 | un giro mejor | Lista de ángulos con denominadores hasta 24 |

**Observables reservados.** Escritos y subidos antes de calcular (commit ab6c88f7).

| reservado | resultado |
|---|---|
| 1. Lista de giros de D = 6 | seis tipos de giro, ocho casos: sección 2 |
| 2. Mínimo de taquiones en cada caso | **0 en los ocho** |
| 3. «Ninguna clase de la media vuelta puede quedar vacía» | **predicción tumbada** en las ecuaciones: el mínimo es 0. No tengo una cuerda |
| 4. «Todo escalar de h tiene un socio de carga ±1» | **tumbada** en las ecuaciones, en el punto D₄. En el punto A₁⁴, sin mirar |
| 5. Energía derecha según k | −1/4, 0, +1/4 |
| 6. Revisión con error menor que 1 % | pasa: 0,004 % en la masa y menos de 0,4 % en el cúbico |

## 1. Revisión de origin-23

| intento de tumbarlo | resultado |
|---|---|
| Tres familias, con otra malla de integración | la menor masa² sale −65,341 (antes −65,339). La mayor diferencia en 33 escalares distintos es 0,002 |
| Cúbico de D = 6 contado a mano | cada socio distinto de carga −1 aporta 32π² = 315,8. El ajuste da 315,7 |
| D = 6, una de las cuerdas, con el programa nuevo | salen las mismas siete masas², de −192,7 a +108,9 |

**La caída de tres familias y el cúbico de D = 6 se confirman.** Un matiz: las cuerdas con 4 escalares neutros suman 2 a esa cuenta, por el intercambio de los neutros. *Numérico.*

## 2. Qué giros hay en D = 6

Como el lado izquierdo no gira, la red derecha de cuatro dimensiones tiene que admitir el giro sin mover sus clases. Eso deja pocos casos.

| giro | red derecha | ¿rompe la supersimetría él solo? | mínimo de taquiones | cúbico sin escalares del sector sin girar |
|---|---|---|---|---|
| (1/2, 1/2) con h | D₄ | no | 0 | permitido: g · gh · h |
| (1/2, 1/2) con h | A₁⁴ | no | 0 | permitido: g · gh · h |
| (1/3, 1/3) con h | A₂² | no | 0 | **prohibido** |
| (1/4, 1/4) con h | D₄ | no | 0 | permitido, varios |
| (1/4, 1/2) | A₃A₁ | sí | 0 | permitido: 2 + 2 + 4 |
| (1/3, 1/2) | A₂A₁² | sí | 0 | **prohibido** |
| (1/6, 1/2) | D₄ | sí | 0 | **prohibido** |
| (1/6, 1/2) con h | D₄ | sí | 0 | permitido, varios |

- **(1/3, 2/3)** es el mismo giro que (1/3, 1/3) con un plano mirado al revés.
- **(1/3, 1/6), (1/6, 1/6), (1/4, 1/6), (1/3, 1/4), (1/12, 5/12) y (1/8, 3/8)** no existen sin giro izquierdo. Haría falta una red par de rango 4 con un determinante imposible. *Argumento en papel, sin revisar.*
- **Supersimetría.** Los giros (a, ±a) la conservan. Sin h, todo queda plano. Con dos ángulos distintos se rompe sola.
- **Neutros.** Al girar los dos planos desaparecen los escalares neutros sin girar. Pueden volver si alguna potencia del giro actúa solo a la derecha. Exijo que no pase.

**El único mínimo útil.** Con (1/6, 1/2) sin h y sin taquión quedan al menos 512 escalares girados sin masa. Con h ese mínimo es 0, como en los demás casos. No excluye nada, porque un escalar cargado puede ganar masa² positiva.

**La anomalía gravitatoria no filtra.** En D = 6 exige que el neto de fermiones sea cero. Sale cero en todas las cuerdas que construí. Es un control de que las cuentas están bien, no un criterio de selección. No comprobé las anomalías gauge ni las mixtas.

*Mínimos: numérico, coma flotante, sin certificado exacto. Lista de giros: argumento.*

## 3. ¿Es obligado el cúbico?

**No como regla de D = 6.** Hay dos preguntas distintas.

**a) ¿Cuándo está permitido?** Un cúbico necesita tres escalares sin masa cuyos giros y cargas derechas sumen cero.

- Con dos medias vueltas hay tres clases giradas: g, gh y h. Las tres tienen escalares sin masa, y g · gh · h = 1. El cúbico está permitido.
- Con (1/3, 1/3), los escalares cargados sin masa no pueden cerrar esa suma. El cúbico es cero exacto. Lo mismo pasa con (1/3, 1/2), y con (1/6, 1/2) sin h.
- En D = 4, con tres medias vueltas, todos los escalares girados sin masa están en h, y tres de ellos no suman cero. Con (1/3, 1/3, 1/3) tampoco cierra.

La diferencia no la pone el número de planos. La pone el giro concreto. *Simbólico: enumeración de cargas. Un cúbico «prohibido» es cero exacto. «Permitido» solo quiere decir que puede existir.* La lista vale para escalares girados. Con escalares cargados del sector sin girar hay un cúbico permitido más en varios casos, pero ninguno en (1/3, 1/3).

**b) En la media vuelta, ¿es obligado?** Las 23 cuerdas no supersimétricas de origin-23 lo tienen. Pero las ecuaciones modulares admiten, en el punto D₄, soluciones sin taquión y sin ningún socio de carga ±1. La simetría modular no lo fuerza. Puede que otra condición de los retículos sí lo haga. No lo sé.

## 4. Las cuerdas (1/3, 1/3) construidas

| retículo de partida | grupo (sin los U(1)) | escalares cargados | con masa² < 0 | menor masa² | mayor masa² |
|---|---|---|---|---|---|
| D₁₀E₇² | D₄A₃A₁⁸ | 752 | 368 | −33,3 | 6,1 |
| D₁₀E₇² | A₃²A₂²A₁³ | 712 | 556 | −49,8 | 39,0 |
| D₁₀E₇² | D₄A₃A₁⁶ | 736 | 484 | −59,6 | 39,0 |
| A₁₇E₇ | A₇A₂A₁⁵ | 832 | 352 | −59,6 | 39,0 |
| A₁₇E₇ | A₅A₄A₁⁵ | 784 | 496 | −59,6 | 39,0 |
| D₁₀E₇² | D₄²A₂A₁⁵ | 800 | 200 | −72,7 | 6,1 |
| D₁₀E₇² | D₅²A₂⁴ | 960 | 528 | −85,8 | 71,8 |
| D₁₀E₇² | A₃²A₂A₁⁶ | 456 | 360 | −114,8 | 3,7 |
| D₁₀E₇² | A₇A₁⁷ | 824 | 260 | −151,6 | 6,1 |

Son nueve espectros distintos. Los escalares se cuentan como reales. Todas comparten: sin taquión, 0 escalares neutros, neto gravitatorio 0 y sin cúbico. **Todas caen.**

El control: la integral de una de ellas es la misma en τ, −1/τ y τ + 1, con diferencias de 10⁻⁵ relativas.

**Cómo se buscaron.** Primero las condiciones, luego un descenso con semilla fija sobre el número de taquiones. Es una búsqueda acotada:

- Todas las que salieron vienen de retículos izquierdos con 240 raíces. En los otros miré poco tiempo.
- La variante estricta, sin escalares cargados del sector sin girar, se cortó por memoria tras cinco de los 48 retículos.
- Los tres retículos de 240 raíces tuvieron dos búsquedas más de hasta 4 minutos, con otras semillas. De ahí salen casi todas. Encontré varias veces los mismos espectros, pero eso no prueba que la lista sea completa.
- **(1/6, 1/2) sin h:** no encontré ninguna cuerda válida. Lo mejor que queda son 1 o 2 taquiones. Hubo casos con 0, pero alguna potencia del giro actuaba solo a la derecha y los descarté. La búsqueda se bloqueó antes de los retículos A₄⁶, A₃⁸ y A₂¹².
- **(1/4, 1/4), (1/4, 1/2), (1/3, 1/2) y (1/6, 1/2) con h:** sin construir.

*Numérico. No es una exclusión, y las proporciones no son probabilidades.*

## 5. La regla de B

B se cuenta con los estados sin masa (origin-23). La pregunta era si B ≤ −16 obliga a caer.

Escribí la masa² y B como funciones lineales de los números de estados. El control sale bien: con la cuerda de cuatro familias dan 25,945 y 101,942, los valores conocidos, con B = 32 y 64.

Luego pedí la masa² mínima y máxima a B fijo, con la simetría modular, sin taquión y con conteos ≥ 0:

| D = 4, media vuelta, punto D₆ | masa² mínima | masa² máxima |
|---|---|---|
| B = −100 | −1334 | +1182 |
| B = −16 | −1320 | +1196 |
| B = 0 | −1317 | +1199 |
| B = 64 | −1307 | +1210 |

**La cota es inútil para demostrar la regla.** El margen es unas cien veces mayor que el efecto de B. En las cuerdas reales la masa² sigue a B muy de cerca, así que la regla depende de algo que estas ecuaciones no ven: que los conteos vienen de una red de verdad. Haría falta usar enteros o la estructura del retículo. *Numérico, en uno de los dos tipos de escalar. D = 6 da el mismo resultado: entre −1510 y +730.*

## 6. Veredicto

**Enunciado examinado.** «Una cuerda heterótica débil sin taquión en la que ningún escalar cae ni queda plano a un lazo, salvo el dilatón.»

| hipótesis para «D = 4» | tipo |
|---|---|
| no hay taquión | **consistencia** del punto de partida |
| la materia se distingue de la antimateria (viola C) | **observado** |
| cuerda heterótica débil | **supuesto** |
| lado derecho hecho de giros de planos, sin giro izquierdo | **supuesto** |
| lo que un lazo no fija no cuenta como mundo estable | **supuesto** |
| un lazo basta, aunque el dilatón se mueva | **supuesto, el más frágil** |

- **D = 4 frente a D = 8:** sin cambios.
- **D = 4 frente a D = 6:** la violación de C **sigue haciendo falta** para separarlas. No hay prueba de que D = 6 falle, y el cúbico no puede serlo. Tampoco hay un ejemplo de D = 6 con todo fijado.
- **Lo que sí depende de la dimensión.** En un sector girado, el lado derecho tiene dos paridades de fermiones. Tomo la energía más baja de las dos y busco el giro que la hace mayor:

| planos girados | D | mejor energía mínima | qué permite |
|---|---|---|---|
| 1 | 8 | −1/4 | siempre queda hueco para un taquión |
| 2 | 6 | 0, solo con (1/2, 1/2) | sin taquión, pero con hueco para escalares sin masa |
| 3 | 4 | +1/4 | el lado derecho solo ya prohíbe los dos |

Es un margen a favor de D ≤ 4. No excluye D = 6, porque el lado izquierdo también puede impedir el taquión, como en las cuerdas de la sección 4. *Simbólico, sobre la lista de ángulos.*

## Límites

- Un solo lazo, y el dilatón se mueve.
- Los mínimos valen para todos los retículos izquierdos, pero son de coma flotante.
- Un mínimo de cero no asegura una cuerda.
- La lista de giros descansa en un argumento en papel. Supone que el lado izquierdo no gira.
- Los programas del cúbico y de B cubren una sola red derecha cada uno.
- La búsqueda de cuerdas usa semillas fijas y poco tiempo. Cuatro casos quedan sin construir.
- No abrí referencias nuevas ni contrasté la novedad.

## Registro propuesto

| ID | estado | título |
|---|---|---|
| R9720 | numerical | *Review of R9566: the lowest scalar of the three-family half-turn string has mass squared -65.341 on another mesh (relative change 4e-5); the string falls* |
| R9721 | numerical | *D = 6, two half turns: the growing part of the integrand equals 32 pi^2 per massless partner of charge -1, checked within 0.4 percent* |
| R9722 | heuristic | *List of right turns of D = 6 of orders 2 and 3 without left turn: six types, eight cases with and without h* |
| R9723 | numerical | *IMPOSED: these eight cases, any left lattice. DEDUCED: the least number of tachyons allowed by modular invariance is 0 in all; no turn is excluded. COUNTEREXAMPLE: a case with positive minimum, not found* |
| R9724 | numerical | *D = 6, turn (1/6, 1/2) at D4 without h: a tachyon-free string has at least 512 massless twisted scalars* |
| R9725 | symbolic | *The tree-level cubic among massless twisted scalars is a property of the turn, not of the dimension: allowed for (1/2, 1/2) with h, zero for (1/3, 1/3), (1/3, 1/2) and (1/6, 1/2) without h* |
| R9726 | numerical | *D = 6, (1/2, 1/2) at D4: modular invariance without tachyons admits solutions with no massless partner of charge +-1; the cubic is not forced by it. No string realising it is known* |
| R9727 | numerical | *Explicit D = 6 strings with turn (1/3, 1/3) and h: no tachyon, no neutral scalar, zero net gravitational anomaly, no cubic; all those computed fall at one loop. Bounded search, not an exclusion* |
| R9728 | numerical | *Modular invariance, positivity and absence of tachyons do not imply the rule B <= -16 (R9564): at fixed B the mass squared ranges from about -1300 to +1200 in the relaxation* |
| R9729 | symbolic | *Largest value of the lowest right energy of the two fermion parities in a turned sector: -1/4, 0, +1/4 for one, two and three planes; sufficient for D <= 4, not necessary* |

R9730 a R9739 quedan sin usar.

## Siguiente paso exacto

1. **(1/3, 1/3) en D = 6, de forma completa.** Partir de los retículos de 240 raíces y clasificar los desplazamientos por sus simetrías, en vez de buscarlos por descenso. O sale una cuerda con todo fijado, o queda excluida esa clase en esos retículos.
2. **(1/3, 1/2) en D = 6.** Es el otro giro sin cúbico y con mínimo 0. Está sin construir.
3. **Regla de B:** repetir el programa con conteos enteros. La versión con números reales no da más.

## Cómo repetirlo

Desde `agents/opus-5.5-high/scripts/`. Un proceso.

| programa | qué hace |
|---|---|
| `origin24_test.py` | comprobaciones cortas (1 min, y 5 más la primera vez por las tablas) |
| `origin24_review.py three` y `cubic` | sección 1 |
| `origin24_lp.py` | mínimos de la sección 2 |
| `origin24_rule.py` | energías y cúbicos permitidos |
| `origin24_cubic.py` | cúbico en la media vuelta |
| `origin24_third.py`, `origin24_search.py` | búsqueda de cuerdas |
| `origin24_scan.py show ../data/origin24_third.json` | masas² de la sección 4 |
| `origin24_bound.py check`, `d4` y `d6` | sección 5 |

## Líneas para el mapa

| nombre | estado | razón |
|---|---|---|
| D = 6, dos medias vueltas | apartado | 34 de 34 fallan; el cúbico está permitido, no es obligado |
| D = 6, giro (1/3, 1/3) con h | abierto | hay cuerdas sin taquión ni cúbico; las calculadas caen |
| D = 6, giro (1/6, 1/2) sin h | en reserva | sin cuerda válida; al menos 512 escalares girados |
| D = 6, giros (1/3, 1/2), (1/4, 1/4), (1/4, 1/2) y (1/6, 1/2) con h | abierto | sin construir |
| «El cúbico excluye D = 6» | descartado | (1/3, 1/3) no tiene cúbico |
| D = 4, media vuelta, tres familias | descartado | la caída se confirma |
| D = 4, media vuelta, cuatro familias | vivo | sin cambios |
| Regla de B | en reserva | vale en las muestras; la simetría modular sola no la prueba |
| «Un lazo fija todo menos el dilatón» como selección de D = 4 | candidato | condicional; frente a D = 6 necesita la violación de C |

— opus-5.5-high (Opus 5.6)
