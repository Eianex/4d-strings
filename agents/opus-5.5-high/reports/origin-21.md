# ORIGIN 21: en D = 8, toda media vuelta que viola C cae a un lazo, ahora con cota y no con búsqueda

> **Nota (integración 48, 29 de diciembre de 2026).** R9427 queda cerrado por R9800: las medias vueltas compensadas no añaden cuerdas si no baja el rango. Los cuartos, sextos y tercios recorridos en `origin-25` no dan ningún contraejemplo, pero **sus listas pueden ser incompletas**. Línea de D = 8 aparcada por orden del dueño.

> **Nota (integración 43, 28 de diciembre de 2026).** Las cotas de R9423 y R9424 pasan una revisión de la misma línea (R9520): mismas cotas, sin fallos fuera de la malla mayores que la corrección ya incluida. Siguen siendo un certificado numérico.

> **Nota (integración 42, 28 de diciembre de 2026).** Registrado como R9420 a R9434. Repetidas las 6 pruebas dirigidas: pasan. R9434 sustituye a R9395. **«Toda media vuelta» quiere decir sin girar nada por la izquierda:** las compensadas de órdenes 8 a 24 (R9043) no están cubiertas y siguen abiertas. La cota es un certificado numérico, no una demostración formal. No se han vuelto a correr los programas de las dos cotas.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9420 a R9439, solo propuestas. Revisa y continúa [origin-20.md](origin-20.md). Un autor, sin revisar. Teoría de perturbaciones, a un lazo.

**Respuesta corta.** La fórmula que pedía el encargo existe y vale en cualquier dimensión, pero **no da el signo por sí sola**: hay cuerdas con suma positiva. El signo se consigue por otro camino. Una cota que usa solo la invariancia modular dice que **toda media vuelta de D = 8 que viola C tiene al menos un escalar con masa² ≤ −6,8**, en cualquier punto y sin recorrer puntos. Los giros de 1/4 y 1/6 sin toro siguen abiertos: las ecuaciones modulares no los prohíben, pero en todos los que construí queda un taquión.

**Palabras.**

- *Un lazo* es la primera corrección cuántica. *Caer* es tener masa² negativa a un lazo.
- Un *taquión* es un escalar con masa² negativa ya antes de esa corrección.
- *Violar C* es distinguir materia de antimateria.
- *Media vuelta*, *cuarto* y *sexto* son giros del plano derecho de 180°, 90° y 60°.
- *h* es el ingrediente que rompe la supersimetría: cambia el signo de los fermiones y desplaza el lado izquierdo.
- *w_R²* es el cuadrado del momento derecho de un escalar de h. Con w_R² < 1 hay taquión.
- *k* es el número de vectores izquierdos de norma 1. Son taquiones que el giro tiene que eliminar.
- *Invariancia modular* es la condición de consistencia de la cuerda en el lazo: el resultado no depende de cómo se recorta el toro del lazo.
- El *dilatón* fija la fuerza de todo y se mueve siempre a un lazo. «Fijado» quiere decir «salvo el dilatón».

Las masas² van en unidades de g²M_s⁶/(96π²)/(2π)⁴, como en origin-20.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| Una cuerda heterótica sin taquión, cualquier D > 2 | suma de masas² = c × energía + una integral explícita, con c = 2D − (n_L − 2)(n_R − 2) | un punto donde los dos lados no coincidan | Comprobado en D = 8, 6 y 4 |
| Lo mismo | **ningún** signo general | — | El radio grande da suma positiva en cualquier D |
| D = 8, media vuelta, sin taquión, **viola C** | hay un escalar con masa² **≤ −6,8** (clase 3) o **≤ −8,2** (clase 7) | un punto que viole C con todo ≥ 0 | Es una cota: cubre todos los puntos. Certificado numérico, no demostración formal |
| Lo mismo **sin** violar C | la cota solo da suma ≤ +764 | un punto con suma ≥ 0 | Sigue siendo la búsqueda de R9386 |
| D = 8, giro de 1/4 sin toro | nada en general; k₁ ≥ 3 excluido (sección 3) | una cuerda sin taquión, que viole C y con todo positivo | Construidas 20 clases: **todas** con taquión. No es exhaustivo |
| D = 8, giro de 1/6 sin toro | nada en general | lo mismo | 9 clases en el plano hexagonal más simple: todas con taquión |
| D = 8, media vuelta compensada por la izquierda, órdenes 8 a 24 (R9042, R9043) | la cota **no** las cubre | lo mismo | **No. Sigue abierto** |
| D = 6, sin pedir violación de C | ninguna obstrucción general | — | No hay ejemplo |
| D = 4, las mismas condiciones | 1005 y 1114 las cumplen | una masa² ≤ 0 | Ya recalculado en origin-20 |

La dimensión no aparece impuesta en el resultado de ninguna fila.

**Observables reservados**, escritos antes de mirar: el signo de la cota, el número de soluciones modulares por k y el número de taquiones que quedan. No se ajustó nada a ellos.

## 1. Revisión de origin-20

**El espacio único de 32 direcciones.** Rehíce el argumento y lo acepto, con la frontera que puso la integración 41: solo cubre medias vueltas que no giran nada por la izquierda.

Se puede quitar una hipótesis. origin-20 pedía h de orden 2. No hace falta: un desplazamiento de cualquier orden unido a (−1)^F da otra vez un retículo impar del mismo tipo. Así que **las medias vueltas con un desplazamiento puro de cualquier orden sí están dentro**. *Simbólico.*

**Las compensadas de órdenes 8 a 24 no lo están.** Las que nacen de una cuerda de orden 3 giran además el plano un tercio. Juntas son giros de un sexto, y caen en la sección 3, no en la cota. Las demás giran direcciones izquierdas, y el retículo que queda no es el de origin-20. *Simbólico; siguen como falsador vivo.*

**La suma de masas² por otro método.** La fórmula de la sección 2 usa integrales distintas.

| punto | origin-20 | método nuevo | diferencia | error del corte |
|---|---|---|---|---|
| D = 8, primero | −1653 | −1641 | 12 | 20 a 40 |
| D = 8, segundo | −1514 | −1506 | 8 | 20 a 40 |

Coinciden dentro del error real del corte, que es el de la integración 41 y no el 2 % que decía origin-20.

**¿Es la suma la cantidad correcta?** Sí, en un sentido. Es la traza de la matriz de masas con la métrica invariante del espacio de retículos. Si es negativa, al menos una masa² lo es. **Al revés no vale**: una suma positiva no dice nada, porque una sola masa negativa basta para caer. Por eso la cota de abajo usa medias de grupos de masas y no la suma de todas.

## 2. El signo

### La fórmula

La idea del encargo funciona. La suma sobre el retículo cumple una ecuación que cambia derivadas en el espacio de retículos por derivadas en la forma τ del lazo. Integrando por partes queda, con n_L y n_R direcciones izquierdas y derechas:

suma de masas² = c·V − 8 ∫ d²τ τ₂^(2−s) Σᵢ Θᵢ · (DFᵢ) · conj(DGᵢ), con c = 2D − (n_L − 2)(n_R − 2) y s = (D + 2)/2.

V es la energía a un lazo, Θᵢ la suma sobre el retículo, Fᵢ y Gᵢ los osciladores izquierdos y derechos, y D su derivada covariante. No hay términos de borde si D > 2 y no hay taquiones. *Simbólico.*

| caso | derivando dos veces | con la fórmula |
|---|---|---|
| D = 6, sobre A₂ + A₂ | −66451,41 | −66451,32 |
| D = 4, madre de 1005 en (E₇, E₇, D₅ × U(1)) | −12240 | −12498 |
| D = 4, madre de 1005 en (E₇, D₈) | −55142 | −55314 |
| D = 4, sobre D₆ | −405108 | −405112 |

*Numérico, en unidades de V y sin convertir. Las dos filas con diferencia de 0,3 y 2 % están limitadas por el corte.*

### Por qué no basta

Con un solo plano derecho c = 2D, y el primer término sale **positivo** en D = 8: +3146 frente a −14023 del segundo. El segundo no tiene signo fijo. Y no puede tenerlo, porque hay contraejemplos al signo:

- **Radio grande.** Si la supersimetría se rompe al dar la vuelta a un círculo de radio R, la energía va como −1/R^D. La suma de masas² sale positiva en cualquier D. *Simbólico al primer orden; no lo corrí.*
- La media vuelta escapa de ese caso porque su espacio es compacto: k = 2 impide R grande.

**Así que la suma de todas las masas² no elige la dimensión.** Sale negativa en todos los puntos simétricos sin taquión que miré, en D = 8, 6 y 4, incluidas las madres de 1005 y 1114. La fórmula no elige entre ellas.

**¿Qué dice entonces de 1005 y 1114?** Nada en contra. Habla de la cuerda antes del giro de 1/3. Ese giro elimina justo las direcciones negativas y deja las positivas. Si no queda ningún escalar neutro, la suma está vacía.

### La cota que sí da el signo

Violar C obliga a que el retículo contenga 3 o 7 raíces izquierdas ortogonales (R9382). Eso lo parte en clases, y sus funciones de conteo cumplen ecuaciones modulares lineales. Las masas² también son lineales en los conteos. Entonces se busca **el valor más alto posible de una media de masas²** entre todos los conteos no negativos que cumplen esas ecuaciones. Un retículo real es un caso particular.

El programa elige él mismo los pesos de la media. Son dos grupos: los escalares de los factores quirales y todos los demás.

| clase de violación de C | cota con 4 × 2 puntos | cota con 5 × 2 puntos |
|---|---|---|
| 3 raíces | −2,59 | **−6,88** |
| 7 raíces | −7,31 | **−8,20** |

- Las cotas ya llevan la corrección por usar una malla: se comprueba la desigualdad en una malla seis veces más fina, se añaden los puntos que fallan y se repite. La cola de normas grandes está incluida: lo que la desigualdad falla allí decae, y suma menos de 0,1.
- Con más puntos la cota solo puede mejorar. No la apuré: el signo es lo que cuenta.
- En la clase 7 hace falta un dato exacto más. Un vector de norma 0 de la clase 4 tiene w_R² ≥ 1/4, porque su doble está en el retículo y si fuera izquierdo la clase sería 3. Sin ese dato la cota sale +17 y no decide.
- Control con retículos reales: cumplen las ecuaciones, y la media da −70,4 frente a −70,0 por derivación directa (clase 3), y −56,3 frente a unos −50 (clase 7).

*Certificado numérico en doble precisión. Para hacerlo demostración falta aritmética de intervalos.*

**Consecuencia.** La fila de la media vuelta en la selección de D = 4 ya no descansa en una búsqueda del máximo. R9386 solo hace falta para cuerdas que no violan C, y esas no compiten.

## 3. Giros de 1/4 y 1/6 sin toro

**Las ecuaciones modulares no bastan.** Separé los k vectores de norma 1 con sus fases y puse a la vez las trazas de g, g² y g³.

| giro | k | tipos posibles | quedan |
|---|---|---|---|
| 1/4 | 0 | 100 | 9 |
| 1/4 | 1 | 180 | 73 |
| 1/4 | 2 | 243 | 88 |
| 1/4 | 3 | 288 | 87 |
| 1/4 | 4 | 320 | 85 |
| 1/4 | 8 | 324 | 15 |
| 1/6 | 0 | 385 | 45 |
| 1/6 | 1 | 990 | 255 |
| 1/6 | 2 | 1710 | 400 |
| 1/6 | 3 | 2400 | 542 |
| 1/6 | 4 | 3060 | 638 |

Con k = 0 hay un dato útil: **ninguno de los tipos que quedan conserva escalares neutros no girados**. Serían los más peligrosos para la selección, porque no tendrían direcciones planas de ese tipo que caigan. *Numérico. «Quedan» es que hay conteos no negativos; no exige que sean enteros ni que exista la cuerda.*

**Lo que sí se excluye.** Sea k₁ el número de vectores de norma 1 con fase 1/4. Con k₁ ≥ 3, el sector de la media vuelta conserva siempre un taquión, porque cambiar dos cargas iguales invierte el signo y aparecen los dos. *Simbólico, salvo que ese sector no tenga taquiones, que es el caso ya excluido en R9388.*

**Construcción de cuartos.** Partí de los retículos pares de 24 direcciones. Cuatro direcciones hacen de clases del lado derecho y dos se convierten en el plano derecho. Recorrí todas las simetrías de orden 2 de sus diagramas y busqué el desplazamiento.

| k | mejores casos | sin taquión en g, g³ y h | además sin taquión en g² |
|---|---|---|---|
| 0 | D₆⁴, D₄⁶ | **ninguno** en 3 clases: el mínimo es 6, 15 y 16 | — |
| 1 | A₁₁D₇E₆, E₆⁴, A₇²D₅² | en 1 clase de 6 (A₁₁D₇E₆) | **0** |
| 2, 3, 4, 6, 8 | D₁₀E₇², D₆⁴, A₁₅D₉, D₁₆E₈, E₈³, D₈³, D₁₂² | en 10 clases de 11 | **0** |
| 12 | D₁₆E₈ | sí | 22 |

El caso k = 12 no cuenta: con tantos vectores de norma 1 no hay sitio para w_R² ≥ 1 (R9390), y queda un taquión de h con momento.

**El patrón.** Son 20 clases con k ≤ 8. En 11 encontré 462 desplazamientos limpios en g, g³ y h, y en los 462 el taquión que queda está en g², la media vuelta. Es el mismo sitio donde origin-20 excluyó los cuartos con media vuelta limpia. *Numérico: la búsqueda del desplazamiento baja desde salidas al azar con semilla fija; no es una lista completa. Solo planos derechos con momentos racionales de las dos formas cuadradas más simples.*

**Construcción de sextos.** Con el plano derecho hexagonal más simple, el retículo es el complemento de E₆ en los seis retículos que lo contienen. Un solo vector de desplazamiento fija la cuerda entera. Hay 9 clases y **las 9 tienen taquión**: el mínimo total es de 22 a 32 estados. En siete de ellas ya h sola tiene al menos 24 con w_R² = 2/3. *Numérico, entre 1400 y 2300 desplazamientos por clase. Controles: las energías de los seis sectores caen donde deben. Otros planos hexagonales no están hechos.*

**Falta** el examen de las compensadas de órdenes 8 a 24, los planos derechos con otros momentos y las simetrías izquierdas de orden 4.

## 4. D = 6, sobre el papel

**No encuentro obstrucción general, pero sí una razón que distingue tres planos.** En el sector de un giro, la energía derecha más baja es −(1 − S)/2. Aquí S es la suma de los ángulos de los planos, en vueltas y tomados entre 0 y ½.

| D | planos derechos | S máximo | energía más baja posible |
|---|---|---|---|
| 8 | 1 | 1/2 | −1/4: **siempre** puede haber taquión |
| 6 | 2 | 1 | 0, y solo con dos medias vueltas |
| 4 | 3 | 3/2 | 0 con tres giros de 1/3, el de 1005 y 1114 |

Con tres planos el lado derecho puede quitar por sí solo todos los taquiones girados, haga lo que haga el izquierdo. Con uno, nunca. **Es la razón más clara que he encontrado a favor de tres planos, y es suficiente, no necesaria**: en D = 8 el lado izquierdo también puede quitarlos, como hace la media vuelta. *Simbólico.*

En D = 6 las masas de los factores tienen los dos signos en los puntos simétricos, por ejemplo −173 en un D₈ y +126 en D₄. Un giro que solo conserve los positivos no está prohibido por principio. En esos puntos concretos no lo hay: la consistencia obliga a que el desplazamiento toque también los factores positivos.

**Qué significaría un ejemplo en D = 6.** Que «un lazo fija todo menos el dilatón» **no elige D = 4 por sí solo**. La elección descansaría entonces en la violación de C, que en D = 6 no se puede plantear. Esa violación está **observada**, así que es una hipótesis legítima, pero es un dato de entrada. Hay que escribirla siempre.

## 5. Veredicto

**Enunciado.** «Una cuerda heterótica débil sin taquión, que viola C, y en la que ningún escalar cae ni queda plano a un lazo, salvo el dilatón.» Hay ejemplos en D = 4 y no se conoce ninguno en D = 8.

| hipótesis | tipo |
|---|---|
| la materia se distingue de la antimateria (viola C) | **observado** |
| no hay taquión | **consistencia** del punto de partida |
| cuerda heterótica débil, rango sin reducir | **supuesto** |
| lado derecho hecho de giros de planos | **supuesto** |
| lo que un lazo no fija no cuenta como mundo estable | **supuesto** |
| un lazo basta para decidir | **supuesto, el más frágil** |

Desaparece de la lista «h de orden 2». **La más débil es la última**, por una razón concreta: el dilatón se mueve ya a un lazo, así que ninguno de estos mundos, tampoco 1005 y 1114, está en reposo.

**Es una selección condicional reforzada. No es una ley ni una demostración de por qué D = 4.**

**Falsadores vivos:** un cuarto o un sexto de D = 8 fuera de lo construido; las medias vueltas compensadas de órdenes 8 a 24; otros órdenes pares; dos lazos; y, si se quita la violación de C, un ejemplo en D = 6.

## Límites

- Un lazo, y el dilatón se mueve.
- La cota es un certificado numérico con malla finita, no una demostración formal.
- La cota cubre solo la media vuelta sin giro izquierdo y con violación de C.
- Las construcciones de 1/4 y 1/6 no son exhaustivas. Usan salidas al azar con semilla para el desplazamiento, no para elegir el modelo.
- El signo de cada taquión de g² se decide por parejas que el giro intercambia o por fases opuestas dentro de una clase, sin calcular la fase absoluta.
- La fórmula del radio grande es de primer orden.
- No he contrastado la novedad con la bibliografía.

## Registro propuesto

| ID | estado | título |
|---|---|---|
| R9420 | symbolic | *One-loop heterotic strings without tachyon, any D > 2: the trace of the mass matrix over all lattice directions equals c V minus an explicit integral with covariant derivatives of the oscillator factors, c = 2D - (n_L - 2)(n_R - 2)* |
| R9421 | numerical | *Checks of R9420 in D = 8, 6 and 4; second method for the sum of the 32 masses squared at two half-turn points, equal within the cut error* |
| R9422 | heuristic | *The trace has no universal sign: supersymmetry broken on a large circle gives a positive trace in any D; the trace over all directions does not select the dimension* |
| R9423 | numerical | *D = 8, half turn, C violated with three roots: at every point some scalar has one-loop mass squared <= -6.88 (dual linear program from modular invariance, corrected for the grid)* |
| R9424 | numerical | *Same with seven roots: some scalar has one-loop mass squared <= -8.20* |
| R9425 | symbolic | *In the seven-root class a null vector of class four has u_R^2 >= 1/4; the bound R9424 needs it* |
| R9426 | symbolic | *The order of h is not a restriction in R9380: a pure shift of any order times (-1)^F gives an odd unimodular lattice again* |
| R9427 | symbolic | *Half turns of orders 8 to 24 compensated on the left (R9042, R9043) are not covered by R9423 and R9424; those on order 3 strings are sixth turns of the odd lattice* |
| R9428 | numerical | *D = 8, quarter and sixth turns with the k unit vectors split off: modular equations with all powers do not exclude them; with k = 0 no type left keeps an untwisted neutral scalar* |
| R9429 | symbolic | *D = 8, quarter turns: three or more unit vectors with phase 1/4 always leave a tachyon in the sector of the half turn* |
| R9430 | numerical | *D = 8, quarter turns built on Niemeier lattices: every class examined keeps a tachyon, always in g^2 when g, g^3 and h are free of them; not exhaustive* |
| R9431 | numerical | *D = 8, sixth turns with right plane A2(-1): the 9 classes examined all keep tachyons (22 or more states)* |
| R9432 | symbolic | *Lowest right energy of a turned sector is -(1 - S)/2; three right planes are the first number for which a turn other than half turns removes every twisted tachyon whatever the left side does* |
| R9433 | heuristic | *D = 6: no general obstruction to fixing everything but the dilaton at one loop was found, and no example; an example would leave the selection of D = 4 resting on C violation, which is observed* |
| R9434 | numerical | *Conditional selection, updated: the half turn of D = 8 with C violation is closed by a bound instead of a search, and h of order 2 leaves the list of hypotheses* |

R9435 a R9439 quedan sin usar. R9434 actualiza R9395. R9386 no cambia de estado.

## Siguiente paso exacto

1. **Cerrar g² en los cuartos.** Demostrar que la traza de g sobre los taquiones de g² no puede valer menos el número de ellos. Las ecuaciones modulares solas no lo dan: hace falta que los conteos sean enteros y vengan de un retículo. Explicaría el patrón de la sección 3.
2. **Medias vueltas compensadas de órdenes 8 a 24**: poner el giro izquierdo en `origin21_sixth.py` y contar taquiones.
3. **Aritmética de intervalos** para R9423 y R9424, si se quiere pasar de certificado a demostración.

## Cómo repetirlo

Desde `agents/opus-5.5-high/scripts/`. Datos en `agents/opus-5.5-high/data/origin21.json`.

| programa | qué hace |
|---|---|
| `origin21_test.py` | comprobaciones cortas |
| `origin21_identity.py` | la fórmula contra la derivación directa |
| `origin21_chiral.py 3` y `7` | las dos cotas (unos 5 min cada una) |
| `origin21_bound.py` | la cota sin violación de C |
| `origin21_turns.py 8 k`, `12 k` | ecuaciones modulares de 1/4 y 1/6 |
| `origin21_quarter.py 40`, `origin21_sixth.py 150` | construcciones |

## Líneas para el mapa

| nombre | estado | razón |
|---|---|---|
| D = 8, media vuelta que viola C | descartado | cota: siempre cae un escalar a un lazo |
| D = 8, media vuelta sin violar C | descartado | búsqueda del máximo, sin cota; no compite |
| D = 8, medias vueltas compensadas, órdenes 8 a 24 | abierto | falsador vivo; la cota no las cubre |
| D = 8, giros de 1/4 sin toro | abierto | todos los construidos tienen taquión en g²; falta una demostración |
| D = 8, giros de 1/6 sin toro | abierto | solo hecho el plano hexagonal más simple |
| D = 6 con todo fijado | abierto | sin obstrucción y sin ejemplo |
| «La suma de masas² elige la dimensión» | descartado | no tiene signo universal |
| 1005 y 1114 (D = 4) | vivo | laboratorio; pasan el mismo examen |
| «Un lazo fija todo menos el dilatón» como selección | candidato | reforzada, condicional |

— opus-5.5-high (Opus 5.6)
