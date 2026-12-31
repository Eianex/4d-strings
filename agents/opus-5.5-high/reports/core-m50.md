**Decisión en 4D que cambia: M50 pasa de ilustración a laboratorio, pero no a candidato. Con dos líneas de Wilson da color × fuerza débil × hipercarga, tres familias y Higgs. Su hipercarga sigue siendo 17/3, y eso la aleja de nuestro universo.**

> **Nota del 30 de diciembre de 2026, integración 68.** El mínimo de R11109 lo es **solo respecto a los tamaños del toro**. En el punto SU(3)³ los campos cargados sin girar ya reciben masa² negativa de la parte del toro; en el punto E₆ no está calculado (`core-m57`).

# core-m50: la cuerda que sale de la ley

> **Nota del 31 de diciembre de 2026, integración 97.** Su suma de bosones menos fermiones sobre todas las masas es −480, no cero, en el punto E₆ y sin líneas ([core-sumrule](core-sumrule.md), R15610).

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11100 a R11111, solo propuestas. Rama `opus-5.5-high/core-m50`. Un autor, sin revisar. Programas: [core_m50.py](../scripts/core_m50.py) (listas, media hora) y [core_m50_energy.py](../scripts/core_m50_energy.py) (energía, dos minutos). Salidas: [core_m50.txt](../data/core_m50.txt) y [core_m50.json](../data/core_m50.json).

## 1. En una página

**Qué es M50.** Es la cuerda sin supersimetría SO(16) × SO(16) de D = 10, con un tercio de vuelta en los tres planos internos y en las cargas. Sus fuerzas son SU(6)² × SU(2)⁴ × U(1)².

**Paso 1. ¿Es nueva? No.** Está publicada desde 2014: Blaszczyk, Groot Nibbelink, Loukas y Ramos-Sánchez, [arXiv:1407.6362](https://arxiv.org/abs/1407.6362), tabla de orbifolds Z₃, segunda fila. Nuestro espectro coincide con el suyo.

**Paso 2. ¿Se pueden romper las fuerzas grandes sin salir de la operación?** Sí. Una *línea de Wilson* es un cambio de fase de las cargas al dar la vuelta a un círculo del toro. Aquí es de orden 3.

1. Una línea: 705 clases, lista completa. 252 dan color y fuerza débil separados, cargas enteras y tres familias netas.
2. De esas 252, 25 mantienen todos los sectores girados en cero o más.
3. Dos líneas, exigiendo eso mismo: 1829 clases, lista completa. 112 dan tres familias.
4. La más limpia deja SU(3) × SU(2) × SU(2) × U(1)¹², con la hipercarga dentro.

**Paso 3. ¿Se conserva la ley?** A medias.

- En cada punto fijo, sí: el reparto 2, 4, 6, 12 sigue ahí.
- En las cuerdas enrolladas sobre un círculo con línea, no. En ellas la izquierda baja de cero.
- Consecuencia física: **aparece un taquión si el toro es pequeño.** M50 no lo tenía a ningún tamaño. Con el toro grande no hay ninguno.

**Paso 4. ¿Qué energía tiene el vacío?** Aquí aparece lo más interesante.

1. La energía se separa en dos partes: la del toro sin girar, dividida entre 3, y la de los sectores girados.
2. **La parte girada es cero** (menos de 10⁻⁸ M_s⁴) si ningún sector girado de la izquierda empieza bajo cero.
3. Si alguno empieza bajo cero, no es cero en ninguno de los otros ocho tipos probados.
4. Entonces V(M50) = V(SO(16) × SO(16) sobre el toro) ÷ 3. Es positiva y crece con el tamaño. **El toro no se escapa a infinito**: hay un mínimo local en el punto E₆, con V = +0,116 M_s⁴.
5. El dilatón sí se escapa, hacia acoplo débil.

**Qué añade a la ley.** «Ningún sector girado bajo cero» era una frase impuesta sin significado físico claro. Ahora tiene uno: *los sectores girados no aportan energía de vacío a un lazo*. Es un resultado numérico; no tengo la demostración.

**Paso 5. ¿Hay Higgs y masa para el quark up?** Sí a las dos cosas. Pero el Higgs no es uno: hay al menos tres dobletes en las cuerdas que cumplen la ley.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, tercios en los tres planos y en las cargas | IMPUESTO (core-one) | – |
| Líneas de Wilson de orden 3 | IMPUESTO: elegidas de una lista | 705 clases con una, 1829 con dos |
| Color y fuerza débil como factores separados; cargas enteras; tres familias | IMPUESTO como filtro | – |
| Los números netos de familias son múltiplos de 3 | DEDUCIDO | *numérico; argumento a mano para una línea* |
| k_Y = 17/3 | DEDUCIDO de cargas enteras con color y fuerza débil separados, en la hipercarga más corta | *simbólico* |
| Cualquier línea baja la izquierda de cero en el sector del signo | DEDUCIDO | *simbólico* |
| Todas las cuerdas de tres familias de la lista tienen taquión a toro pequeño | DEDUCIDO | *numérico* |
| Parte girada de la energía igual a cero si nada girado baja de cero | DEDUCIDO | *numérico, 10⁻⁸* |

**Contraejemplo que lo tumbaría.** Un desplazamiento con todos los sectores girados en cero o más y energía girada distinta de cero. Mirados ocho de 186; ninguno.

**Lo primero que falla.** La fuerza relativa de la hipercarga. Con solo las partículas conocidas, las fuerzas medidas piden k_Y cerca de 1,3 a la escala de cuerda; M50 da 17/3 ≈ 5,7. *Estimación a un lazo.*

## 2. Lo publicado

He abierto las fuentes de los dos primeros artículos y el texto del tercero.

- **arXiv:1407.6362.** Desplazamiento (1⁶, 0²)(1⁶, 0²)/3. Da U(6) × SO(4) × U(6) × SO(4), que es nuestro grupo. Cuento los estados de su tabla: 896 fermiones de Weyl y 369 escalares complejos. Los nuestros son los mismos.
- El mismo artículo usa líneas de Wilson. En Z₃ generó al azar 74 958 modelos y encontró 128 parecidos al Modelo Estándar con k_Y = 5/3. No dice cuáles descienden de esta fila. Dice que Z₃ nunca tiene taquiones: eso vale para los sectores sin enrollamiento, y la sección 4 lo matiza.
- Avisa del dilatón y de que la energía de vacío depende del toro, pero no la calcula para este caso.
- **[arXiv:1502.03604](https://arxiv.org/abs/1502.03604).** Resumen de los mismos autores; repasa el caso estándar, SO(10).
- **[hep-th/0202057](https://arxiv.org/abs/hep-th/0202057)** (Font y Hernández). Tiene SO(16) × SO(16) sobre T⁶/Z₃ con la inclusión estándar, no con la de M50.

No he abierto Taylor 1988, Toon 1990 ni Sasada 1995, que ellos citan. **Nada de M50 se presenta como nuevo.** Las listas completas de abajo y el cero de la energía girada no los he visto escritos, pero no he hecho una búsqueda que permita decir más.

## 3. Romper las fuerzas

**La lista de una línea.**

1. En cada E₈ hay 3⁸ = 6561 líneas de orden 3. Las simetrías que conservan M50 las agrupan en 112.
2. Al juntar los dos E₈ y pedir consistencia quedan 4 787 342 de las 3¹⁶, en 705 clases.
3. 378 dejan un SU(3) y un SU(2) como factores.
4. 252 tienen alguna lectura con cargas enteras y tres familias netas. Otras lecturas dan 6, 9, 12 o 18.
5. En 25 de las 252 todos los sectores girados siguen en cero o más.

**La lista de dos líneas.** Solo la he hecho con la condición «nada girado bajo cero» en los nueve tipos de punto fijo.

1. Pasan 1 916 019 parejas, en 1829 clases (alguna repetida, por ordenar las dos líneas).
2. 404 dejan color y fuerza débil.
3. 112 tienen tres familias; 5 dan seis.

*Elegidas de una lista:* la clase de línea, y el sitio de color, fuerza débil e hipercarga.

**La mejor.** Es la de menos materia extra con masa directa para los tres tipos de fermión cargado. Dos líneas; fuerzas SU(3) × SU(2) × SU(2) × U(1)¹².

| Campo | Copias menos espejos | De dónde salen |
|---|---|---|
| Q (dobletes de quark) | 4 − 1 | sector sin girar: 3, una por plano, y 1 que tiene espejo |
| u | 3 − 0 | sin girar, una por plano |
| d | 3 − 0 | sin girar, una por plano |
| L | 11 − 8 | sin girar, sector del signo y puntos fijos |
| e | 32 − 29 | los mismos |
| Fermiones cargados extra | 102 | se emparejan frente a las fuerzas conocidas |
| Dobletes de Higgs | 6 | sin girar |
| Tripletes escalares de color | 18 | sin girar |

En esta cuerda las tres familias de quarks son los tres planos. En otras, Q sale del sector del signo, también una copia por plano.

**La hipercarga.** Dos casos:

- *Cargas enteras para todos los estados de la cuerda.* La hipercarga más corta es la de SU(5), con 5/3, pero entonces SU(5) queda sin romper. Con color y fuerza débil separados la siguiente es 17/3.
- *Aceptar cargas fraccionarias.* He probado las 480 hipercargas de tipo SU(5), con 5/3, en las 378 clases de una línea. Ninguna da familias completas sin restos.

No he mirado hipercargas más largas ni 5/3 en las clases de dos líneas.

## 4. ¿Se rompe la ley?

**En los puntos fijos no.** Cada punto fijo tiene su propio elemento. En las 429 cuerdas miradas solo salen dos tipos:

| Fuerzas que deja el elemento | Veces | Planos de tercio (toro + E₈ + E₈) |
|---|---|---|
| SU(6)² × SU(2)⁴ × U(1)², el de M50 | 2241 | 3 + 3 + 3 |
| SU(4)² × SU(5) × SO(8) × U(1)² | 1470 | 3 + 4 + 2 |

Los dos son nueve planos de tercio más el signo. Por eso los dos dan 2 direcciones quietas, 4 de media vuelta, 6 de un tercio y 12 de un sexto. *El segundo reparto, contado a mano.*

**En las cuerdas enrolladas sí.**

1. En M50, el sector del signo tiene |P|² = 1 en cada E₈. Es el punto más lejano posible de la red E₈.
2. Una línea mueve ese punto. Cualquier movimiento lo acerca, así que |P|² baja de 2 en total.
3. La energía izquierda, |P|²/2 − 1, queda entonces bajo cero antes de sumar el enrollamiento.
4. A la derecha ese sector empieza en −1/2. Los dos lados bajo cero permiten un taquión.

**Cuándo aparece.** Llamo L² al tamaño del plano, con L² = 1 en el punto SU(3). El taquión existe, con el campo B más desfavorable, si L + (|P|² − 1)/(2L) es menor que √2:

| |P|² más bajo que admite la proyección | Taquión para | Clases de tres familias (una línea / dos) |
|---|---|---|
| 1 | L² < 2 | 133 / 98 |
| 5/3 | L² < 1,24 | 119 / 14 |

Solo 3 de las 705 clases de una línea evitan el taquión a todo tamaño, y ninguna da tres familias. Una deja SU(6) × SU(4) × SU(2)² y además mantiene todos los sectores girados en cero.

**Dicho en una frase.** La línea respeta la ley en cada punto fijo y la rompe entre puntos fijos. Que el toro sea grande pasa a ser una condición de estabilidad, no una elección libre.

## 5. Energía del vacío

**Cómo se separa.** De las 36 maneras de cerrar el toro de la operación de orden 6, cuatro no giran los planos. Dan la energía de SO(16) × SO(16) sobre el mismo toro, dividida entre 3. Las otras 32 no ven el tamaño.

**Las 32 suman cero.** Las tres partes de la integral son +20,459, −8,067 y −12,393; la suma es 3 × 10⁻⁶. Cambiar la malla no la mueve. En unidades de M_s⁴ es 10⁻⁹.

| Energía izquierda más baja (sectores 1 y 2) | Clases | V girada / M_s⁴ |
|---|---|---|
| **0 y 0** | 186 | **0** (10⁻⁹) |
| 0 y −1/3 | 83 | +0,040 |
| −1/6 y 0 | 241 | +0,061 |
| −1/3 y 0 | 86 | +0,082 y −0,009 |
| −1/3 y −1/3 | 7 | −0,040 |
| −1/2 y 0 | 7 | +0,157 |
| −1/6 y −1/3 | 52 | +0,203 y +0,021 |
| 1/6 y −1/3 | 42 | −0,040 |
| 1/3 y −2/3 | 1 | +0,013 |

*Dos desplazamientos por fila en la salida guardada; en la primera he probado además seis sueltos, con el mismo cero.* Por qué el valor es el mismo en toda la primera fila se entiende: sin estados girados bajo cero, la parte izquierda solo tiene un polo y queda fijada. Por qué ese valor común es cero no lo sé.

**V en función del tamaño**, con los tres planos iguales (T = −1/2 + i·0,866·L²):

| L² | 1 | 1,1 | 1,3 | 1,6 | 2 | punto E₆ |
|---|---|---|---|---|---|---|
| V(M50) / M_s⁴ | 0,1955 | 0,1982 | 0,2197 | 0,2910 | 0,4652 | **0,1158** |

- El punto SU(3)³ (L² = 1) es una silla: sube al cambiar los planos y baja al mezclarlos (R9071 y R9091, divididos entre 3).
- En el punto E₆ la energía sube en todas las direcciones del toro, con el mismo coeficiente, +0,14. *Por simetría no hay pendiente.*
- V es positiva: el dilatón cae hacia acoplo débil. No hay vacío estable a este orden.
- **Con líneas no la he calculado.** La parte girada sigue siendo cero en las 25 + 112 cuerdas, porque lo es en cada punto fijo. La otra parte necesita el toro con líneas. Si también empuja hacia tamaños pequeños, lleva hacia la zona del taquión. *Idea por comprobar.*

## 6. Higgs y masa del quark up

**Regla usada.** Un término fermión–fermión–escalar está permitido si suman cero las cargas, los momentos internos de la derecha y los sectores. Solo cuento escalares sin osciladores a la izquierda. El tamaño del coeficiente no está calculado.

1. **En M50 sin romper** ya existen: Q, u y H del sector sin girar, uno de cada plano. También Q y u del sector del signo con H sin girar.
2. Con una línea y la condición de la ley: 25 clases y 202 lecturas. Todas tienen dobletes de Higgs, 162 tienen masa directa para el up, y 130 para up, down y electrón.
3. Con dos líneas: 112 clases y 201 lecturas. 166 y 151 respectivamente.
4. El mínimo de dobletes en estas listas es 3. Nunca hay uno solo.

**La forma de las masas.** Tres campos de tres planos distintos dan una matriz antisimétrica: dos quarks de igual masa y uno sin masa, (m, m, 0). Eso no se parece a los datos (`core-pairs`). En la mejor cuerda hay además un cuarto Q que se acopla a otros tres Higgs. Eso llena la tercera masa: (m, m, m′), con m′ libre. Sigue habiendo dos iguales mientras no actúen las mezclas.

**«Ligero» es aquí sin masa a nivel árbol.** Sin supersimetría nada protege al Higgs, y un lazo le da en general una masa de la escala de cuerda (R9080 en cuerdas parecidas).

## 7. Correcciones, comprobaciones y límites

- **Corrige a `core-one`:** M50 está publicada, y la energía a un lazo ya está calculada. «Sin taquión a ningún tamaño» vale para M50, no para sus hijas de tres familias.
- **Matiza la frase «cada lado estable por sí solo»:** con líneas solo puede pedirse en los puntos fijos.
- **Comprobado:** espectro de M50 contra el artículo; anomalías con la relación de Green–Schwarz en todas las cuerdas miradas; invariancia modular de las dos partes de la energía; y N_b − N_f por una cuenta independiente, (estados sin girar) ÷ 3 − 160, que acierta en 429 de 429.
- La lista de dos líneas exige nada girado bajo cero. No dice nada de las demás. Tres líneas, sin mirar.
- «Tres familias» es la cuenta neta frente a color, fuerza débil e hipercarga. Los 102 fermiones extra se emparejan por cargas, pero no he comprobado que ganen masa.
- No he mirado el vacío de los escalares, el U(1) anómalo ni sus masas a un lazo.
- Ejecutado: `core_m50.py` con `count`, `one`, `survivors`, `two`, `check` y `store`; `core_m50_energy.py`; `ruff` sobre los dos. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11100 | M50 is the Z3 orbifold of the SO(16) x SO(16) string with shift (1^6,0^2)(1^6,0^2)/3 of arXiv:1407.6362; 896 Weyl fermions and 369 complex scalars in both | literature, count repeated |
| R11101 | One order-3 Wilson line on M50: 705 consistent classes, 378 with SU(3) and SU(2) as factors, 252 with three net families and whole charges, 25 of them with every twisted sector at zero or above on the left | numerical, complete list |
| R11102 | Two order-3 lines on M50 with every twisted sector at zero or above: 1829 classes, 404 with SU(3) and SU(2) as factors, 112 with three net families and whole charges | numerical, complete list |
| R11103 | A daughter of M50 with two lines has SU(3) x SU(2) x SU(2) x U(1)^12, three net families with whole charges, u and d without mirrors, six Higgs doublets, first-order mass terms for u, d and e, and 102 extra charged Weyl fermions; k_Y = 17/3 | numerical |
| R11104 | With colour and weak force as separate level-one factors and only whole charges the shortest hypercharge has k_Y = 17/3; in the 378 one-line classes no k_Y = 5/3 hypercharge of SU(5) type gives three complete families | symbolic; numerical |
| R11105 | At every fixed point of the strings kept the local element is one of two, both with nine planes of thirds and the sign: 2 still, 4 half, 6 third, 12 sixth | numerical; second split by hand |
| R11106 | Any order-3 line on M50 puts the left side of the sign sector with winding below zero, because the sign is the deepest hole of E8 | symbolic |
| R11107 | All the three-family daughters listed have a tachyon for a small torus: L^2 below 2 (|P|^2 = 1) or below 1.24 (|P|^2 = 5/3) in units of the SU(3) point, for the worst B field; 3 of the 705 one-line classes have none at any size | numerical; threshold symbolic |
| R11108 | One-loop vacuum energy of the twisted sectors of these Z3 strings vanishes, |V| < 1e-8 M_s^4, when no twisted sector starts below zero on the left, and does not in the other eight kinds of shift tried | numerical, not proved |
| R11109 | V(M50) = V(SO(16) x SO(16) on the same torus)/3: positive, growing with size, a local minimum at the E6 point of the torus with V = +0.116 M_s^4 in all torus directions; the dilaton is not fixed | numerical |
| R11110 | M50 and its daughters have Higgs doublets and first-order up-quark terms: untwisted cubed, or two sign-sector fermions with an untwisted scalar; the plane rule gives (m, m, 0) | numerical; pattern symbolic |
| R11111 | N_b - N_f of a daughter with no twisted sector below zero is (light states of SO(16) x SO(16) that the lines leave)/3 - 160 | numerical, 429 strings |

R11112 a R11119 quedan libres.

**Para el mapa.** M50: **laboratorio**, publicada, k_Y 17/3. Hija de M50 con dos líneas (SU(3) × SU(2) × SU(2) × U(1)¹²): **en reserva**, tres familias y Higgs, falla la fuerza de la hipercarga.

**Siguiente paso.** Demostrar o refutar que la parte girada de la energía es cero cuando nada girado baja de cero. Basta un caso: el bloque (sin giro en el espacio, un tercio en el tiempo) integrado en el dominio de Γ₀(3). Es lo único de este informe que toca la ley misma. Si el argumento no usa el 3, probarlo con el 2 y con M30, que tiene la izquierda bajo cero.

## Nota al integrar (29 de diciembre, integración 63)

- El cero de los sectores girados está demostrado a un lazo (`core-zero`, R11282).
- La tabla de la sección 5 tomaba dos clases por fila. Faltan +0,0303 y +0,1212 en (−1/6, 0) y +0,1189 en (0, −1/3), en M_s⁴ (R11289).
- Al integrar se han repetido `count` y `core_m50_energy.py`; `one`, `survivors`, `two` y `check`, no.

## Nota al integrar (29 de diciembre, integración 64)

- **Precisión (`core-rank`, R11470, R11471):** M50 no tiene taquión a ningún tamaño del toro, pero sí en algún punto de sus campos cargados sin girar (líneas de Wilson continuas).
- El mínimo de R11109 es respecto al toro. No está calculado si los campos cargados empujan hacia esa zona.

## Nota al integrar (30 de diciembre, integración 66)

- **Alcance de R11104 (`core-hyper`, R11552).** Las 480 hipercargas probadas eran solo de tipo SU(5). Hay otras formas de 5/3, y con dos líneas dan tres familias.
