> **NOTA, 31 de diciembre de 2026 (integración 107).** N759 queda como modelo **abierto, no candidato**, en el mapa y en todos los textos: el color falla un 17 % y no hay D = 0 con el escalar encendido (R17500, R17501). Donde la tabla final dice «candidato», léase «abierto».

**Qué se ha construido:** la cuerda N759. No tiene supercompañeras, el taquión es imposible por regla, da tres familias limpias, un solo up pesado por componente de Higgs, cargas sueltas que tres fuerzas ocultas pueden encerrar, *y un escalar que sí puede romper la fuerza derecha sobrante*. Era la primera pega de N138.
**Qué elección cambia:** «sin taquión» y «la fuerza derecha se rompe» *no se excluyen*. Pero la cura cambia la fuerza que se rompe: ya no es una débil derecha, es un SU(4) que junta quarks y leptones, y con él las fuerzas se juntan peor. Todavía no hay cuerda de trabajo sin supercompañeras.
**Qué es nuevo y qué es comprobación:** nuevo en este repositorio, el porqué del escalar que falta, la lista de la regla terminada (3259 cuerdas) y N759. Comprobación: que una fuerza derecha rota hacia 10¹⁰ GeV junta las tres fuerzas con k_Y = 5/3 es sabido. Hay además una corrección de la entrega anterior (apartado 2.6).

# build-n138: que la fuerza derecha pueda romperse

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17444 a R17446 y R17497 a R17506, solo propuestas. Un autor, un programa, sin lector, nivel árbol. Programa: [build_n138.py](../scripts/build_n138.py). Salida: [build_n138.txt](../data/build_n138.txt). Viene de [build-notachyon](build-notachyon.md). Sin sorteos; un solo número ajustado, la escala M_R.

## 1. Una página para el propietario

**Paso 1. Quién rompe la fuerza derecha.** Hace falta un escalar que no sienta el color, ni la débil, ni la hipercarga, pero sí la fuerza derecha. Es el compañero del neutrino derecho.

**Paso 2. Por qué faltaba.** La paridad R le pone a cada estado una fase: vuelta entera o media vuelta.

- Vuelta entera: sobrevive como escalar.
- Media vuelta: sobrevive como fermión.

El neutrino derecho es materia, y su parte visible da siempre *media* vuelta. Por eso queda el fermión y desaparece el escalar.

**Paso 3. Cómo se recupera.** Se suma otra media vuelta en la parte oculta:

  1/2 (visible) + 1/2 (oculta) = 1 vuelta entera.

El escalar vuelve. ¿Hay sitio? Un estado sin masa tiene longitud² = 2. La parte visible gasta al menos 5/4, así que quedan como mucho 3/4 para la oculta. Es poco, pero cabe.

**Paso 4. ¿Vuelve con él el taquión? No.** Viven en clases distintas de vectores:

| Estado | Dónde vive | Longitud² |
|---|---|---:|
| Escalar que rompe | red girada, *sin* desplazar por la paridad R | 2 |
| Taquión | red girada *y* desplazada | 5/3 |

La regla vacía la segunda clase y no toca la primera. *No se excluyen.*

**Paso 5. La búsqueda, dentro de la regla.** Son 3434 cuerdas y 10 302 espectros, sin ningún taquión.

| Fuerza que sobra | Espectros | Tres familias limpias | De esos, con el escalar que rompe |
|---|---:|---:|---:|
| Débil derecha (la de N138) | 459 | 51 | **0** |
| SU(4), que junta color y leptones | 9777 | 2340 | **531** |
| La tercera lista, SU(6) de profundidad 16 | 66 | 0 | 0 |

**Paso 6. La mejor, N759.** De los 531 salen 11 contenidos distintos. En todos hay un up, un down y un leptón pesados por componente de Higgs. Solo en uno, N759, las cargas sueltas son tercios que tres SU(3) ocultos pueden encerrar.

**Paso 7. Las fuerzas.** Ajusto un solo número, la energía M_R a la que se rompe la fuerza sobrante, y miro si las tres fuerzas se juntan en la escala de la cuerda, 2,7 × 10¹⁷ GeV.

| Fuerza que se rompe | M_R | Al color le falta |
|---|---:|---:|
| Débil derecha (caso N138, con el escalar puesto a mano) | 6 × 10⁹ GeV | **1 %** |
| SU(4) (N759) | 5 × 10¹¹ GeV | **17 %** |

*Esta es la ironía del resultado:* la fuerza que las fuerzas piden romper es la débil derecha, y es justo la que ninguna cuerda con tres familias de la lista sabe romper.

**Paso 8. El top.** Con una sola copia, N759 da 188 GeV y el caso N138 da 192. Lo medido es 172,6. N759 cae en la franja ya conocida de 184 a 190; el otro, un poco por encima. Salen un 9 y un 11 % altos.

**Veredicto.** *Todavía no hay cuerda de trabajo sin supercompañeras.* La primera pega de N138 está curada en N759. La nueva primera pega es doble: las fuerzas fallan un 17 % en el color, y no hay una dirección sin coste para encender el escalar, así que M_R no la fija el nivel árbol.

## 2. El cálculo

### 2.1 A mano: la norma · symbolic

- El escalar que rompe tiene color 0, débil 0, Y = 0 y T₃ derecha = ±1/2. Como Y = T₃ derecha + (B − L)/2, tiene B − L = ∓1.
- Dentro de SO(10) su vector tiene norma 1/2 (de T₃) + 3/4 (de B − L) = 5/4. En los tres casos impresos el bloque visible da 4/3.
- Los escalares sin masa vienen solo del sector sin s, donde p está en la red girada V_g y p² = 2. En los sectores con s, la clase derecha escalar tiene niveles −1/2, −1/6 o +1/6, nunca 0.
- El taquión está en V_g + d con p² = 5/3. Si p·d = n es entero, |p − d|² = 2 + d² − 2n, que respeta el mínimo de 2 siempre que d² ≥ 2n. Con d² ≥ 2 y n = 0 o 1 se cumple.

Comprobado en N759 (`why`): el escalar está en el sector de los tres planos, normas (48, 8, 16)/36, paridad por bloques (1/2, 1/2, 0). Los tres fermiones con las mismas cargas tienen (1/2, 0, 0).

### 2.2 La lista · numerical

Criterio fijado antes de mirar las familias: un escalar neutro que vea *cada* raíz sin romper que lleve hipercarga. Las raíces con hipercarga son las W_R en un caso y los 6 bosones con color del SU(4) en el otro.

La lista de profundidad 28, que quedó en 991 de 3259, está completa. Peor suma cúbica por debajo de 10⁻⁹ en todos (el programa se detiene si no).

En la lista de N138 el escalar existe en 192 espectros de otro tipo: con 6, 8 o 12 familias limpias (54) y con familias no limpias (138). Con tres familias limpias, en ninguno. Que no aparezca es un hecho de esta lista, *no* un teorema.

### 2.3 N759 · numerical

- **Grupo:** SU(4) × SU(2), tres SU(3) ocultos y doce U(1). Al encender el escalar, SU(4) × U(1) baja a color × Y.
- **Fermiones:** tres familias, más pares: 7 de d, 5 de L y H, 1 de Q, y pares con cargas de tercios.
- **Escalares:** 3 H, 8 L, 5 d, 3 d*, 5 Q, 2 u, 2 e, 90 neutros y otros con tercios.
- **Hipercarga:** la usual, k_Y = 5/3.
- **Masas de primer orden:** por componente de Higgs, un up, un down y un leptón. En N138 los leptones salían dos iguales.
- **Copias:** 9 espectros con este contenido.

### 2.4 D = 0 · numerical

Los escalares que rompen llevan todos el mismo signo de carga bajo SU(4). Para cancelar D hace falta también el conjugado, y no está en *ninguno* de los 531. Encenderlos cuesta una energía de orden g²|φ|⁴.

Sin supersimetría eso no lo prohíbe. Quiere decir que el escalar se enciende solo si a un lazo recibe masa² negativa, y entonces M_R es del tamaño de esa masa. No hay programa para calcularla, ni su signo. El término del U(1) anómalo, con el signo que tendría con supercompañeras, empuja en contra en N759. Que M_R salga 5 × 10¹¹ GeV, medio millón de veces por debajo de la cuerda, pediría además un ajuste fino.

### 2.5 Las fuerzas, a un lazo · numerical

Dos maneras de usar el único número libre:

| Campos por encima de M_R | M_R si se juntan las tres | Punto de encuentro | Color, si se impone la escala de la cuerda |
|---|---:|---:|---:|
| N138: conocidos, un Higgs, escalar a mano | 1,3 × 10¹⁰ | 9,5 × 10¹⁶ | +0,6 de 47,6 |
| N138: con 6 dobletes de Higgs | 1,7 × 10¹¹ | 9,0 × 10¹⁵ | +2,8 de 45,4 |
| N138: todos los campos de la cuerda | 3,9 × 10¹¹ | 4,6 × 10¹³ | +23 (y la hipercarga tampoco) |
| **N759: conocidos, un Higgs, el escalar** | 3,0 × 10¹² | 6,8 × 10¹⁴ | **+8,0 de 47,6** |
| N759: todos los campos de la cuerda | 3,7 × 10¹³ | 2,2 × 10¹⁴ | +13 de 28,6 |

N759 tiene los campos que hacen falta, pero ellos no arreglan el encuentro. Los demás tienen que ser pesados. Los umbrales de la cuerda no están incluidos.

### 2.6 Corrección de build-notachyon · 31 de diciembre de 2026

Dos afirmaciones de la entrega anterior eran demasiado optimistas:

- **R17440 (dirección con D = 0 en N138).** La solución usaba el término del U(1) anómalo con signo libre, y el que usa es el contrario al de una cuerda con supercompañeras. Con ese signo, *ninguna* de las nueve clases, N138 incluida, cancela el término con escalares neutros. Sin ese término sí hay direcciones con D = 0. Como aquí no hay supersimetría, el valor de ese término no está calculado: la ficha debe quedar como «open».
- **R17438 (tercios encerrados).** El grupo oculto tiene las cargas adecuadas para encerrarlos, pero en N138, con todos los campos sin masa, sus tres SU(3) *no crecen* a baja energía (b = −1). Sin los escalares, b = 3,7. En N759 es 1, −1 y −1, y 5, 1 y 1 sin escalares. El encierro exige que esos pares se hagan pesados.

### 2.7 Las otras salidas, una línea cada una

- **Dos valores que juntos tengan la carga buena:** no en N138; los únicos escalares que sienten la débil derecha son los 12 de Higgs · numerical.
- **Un triplete derecho:** T₃ = 1 y B − L = 2 dan norma mayor que 2; no puede ser un estado sin masa · symbolic.
- **Condensado de una fuerza oculta:** en N138 hay pares con la carga justa, pero la materia es simétrica bajo cada SU(3) (dobletes derechos en 3 y en 3 conjugado). Lo esperado es el condensado que *conserva* la fuerza derecha · heuristic.
- **Hipercarga en otro bloque, sin fuerza derecha desde el principio:** no explorado. Esta lista fija color, débil e Y en el primer E8 · open.

### 2.8 El top · numerical

Acoplo igual a g en 2,7 × 10¹⁷, un lazo hasta M_R con la fuerza ampliada (sin los términos abelianos, pequeños) y dos lazos por debajo con `build_topbottom.low`. El control sin fuerza ampliada da 190,1, como en build-topbottom. N138: 192,1. N759: 188,1.

## 3. Elegido frente a reproducido

| Elegido | Reproducido sin pedirlo |
|---|---|
| Red E8 + E8 + E6*, dos giros de orden tres, paridad R, profundidad ≥ 2 | Tres familias limpias |
| Color, débil e Y en el primer E8 | Un up, un down y un leptón por componente de Higgs |
| Que exista el escalar que rompe | Cargas sueltas con grupo que puede encerrarlas (1 de 11 contenidos) |
| M_R (un número) | Una de las dos condiciones de las fuerzas; *la otra falla* |

## 4. Límites

- Un representante por tipo de primer bloque, como en la entrega anterior.
- El criterio de rotura mira cargas, no el potencial. La masa² del escalar no está calculada.
- Un lazo en las fuerzas, sin umbrales. Un 17 % en el color es grande para ellos, pero no está demostrado que sea imposible.
- Energía del vacío: sin programa para estas cuerdas.

## 5. Fichas propuestas (títulos en inglés)

| ID | Título | Estado |
|---|---|---|
| R17444 | The scalar that breaks W_R has half a turn of R-parity in the visible block and survives only with another half from the hidden part | symbolic |
| R17445 | No tachyon and a massless W_R breaker do not exclude each other: norm 2 in V_g against norm 5/3 in V_g + d | symbolic |
| R17446 | In the SU(3)³ family inside the depth rule none of the 51 clean three-family spectra has a W_R breaker | numerical |
| R17497 | The SU(6) depth-28 list is complete: 3259 strings, 9777 spectra, no tachyon, 2340 with three clean families | numerical |
| R17498 | 531 of them have a neutral scalar that breaks SU(4) to colour; 11 distinct contents | numerical |
| R17499 | N759: no superpartners, no tachyon by rule, three clean families, a breaker, one up, one down and one lepton per Higgs component | numerical |
| R17500 | None of the 531 has D = 0 with the breaker on: its conjugate is absent | numerical |
| R17501 | With M_R as the only free scale SU(4) misses colour by 17 % at the string scale, left-right by 1 % | numerical |
| R17502 | One-copy top with these groups: 188 GeV (N759), 192 GeV (left-right) | numerical |
| R17503 | Correction to R17440 and R17438: sign of the anomalous term, and hidden SU(3) not asymptotically free with all fields massless | numerical |

R17504 a R17506 quedan libres.

## 6. Siguiente paso exacto

Las fuerzas señalan la débil derecha con M_R cerca de 10¹⁰ GeV. La condición ya está escrita: vector con T₃ derecha = ±1/2 e Y = 0, media vuelta visible más media oculta, norma oculta ≤ 3/4. Falta una red donde quepa junto a tres familias. Propuesta: aplicar la misma condición con la hipercarga y el color en otra red que E8 + E8 + E6*, empezando por la que tenga un primer bloque SU(3) × SU(2) × SU(2) y más de un tipo de d.

**Mapa**

| Modelo | Estado |
|---|---|
| N759 | candidato: falla el color un 17 % y M_R no está fijada |
| N138 | apartado: su fuerza derecha no se puede romper |
| N130 | apartado: igual |
| Los otros 10 contenidos con SU(4) | en reserva: cargas sueltas sin encerrar |
| Débil derecha a 10¹⁰ GeV sin supercompañeras | abierto: es lo que piden las fuerzas |

**Corrección, 31 de diciembre de 2026 (build-deep, R17581).** El hueco calculado aquí para el campo que rompe la débil derecha vale solo para la primera traslación E6 × SU(3) con el cierre de familias de build-notachyon. Con otras traslaciones, el bloque con débil derecha llega a 26, 30 y 30 en vez de 20, y el campo que rompe puede vivir en ese bloque sin gastar profundidad oculta. Ver [build-deep](build-deep.md).
