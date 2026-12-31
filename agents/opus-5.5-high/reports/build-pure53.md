# build-pure53 · k_Y = 5/3, fuerza oculta pura y un solo top no salen juntos

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18023 a R18029 y R18050, solo propuestas. Un autor, un proceso cada vez, nivel árbol; sin pytest ni Lean.

**Qué se construye:** la lista de cuerdas con fuerza pura en la red que faltaba, N(A5⁴D4) sin un A2 de un A5, y la regla que dice de dónde salen las dos copias.

**Qué cambia:** el diseño «k_Y = 5/3, fuerza pura, un top» se aparta. En lo mirado, sin anomalía y con k_Y = 5/3 salen dos tops o ninguno. M71 sigue viva: tiene *un* top. No hay M74.

**Nuevo y comprobación:** *Nuevo*: el origen de las copias, las tres familias como 2 + 1, la lista y la pauta sin anomalía. *Comprobación*: el top único de M71, que ya daba build-nine31. *Elegido*: el giro (1,1,2)/6, D = 4, las redes y que el bloque puro esté entero.

## En una página

**1. La pregunta.** Queremos tres cosas a la vez:

- k_Y = 5/3: la hipercarga pesa como en SU(5), y las fuerzas se juntan bien.
- Una fuerza oculta sin materia, que fija la escala de las supercompañeras.
- Un solo top.

**2. Quién hace las copias.** El giro de un sexto lleva dentro un tercio y una media vuelta. El tercio pone cada partícula en tres sitios. La media vuelta los separa en 2 + 1. *Según su carga, una partícula ocupa el par o el sitio suelto.* El 3 pone los sitios y el 2 los reparte.

**3. Tres familias = 2 + 1.** Si k_Y = 5/3 viene de una SU(5) que rompe la media vuelta, hay dos clases de bloque:

- Bloque a: dos Q, una u, una e.
- Bloque b: una Q, dos u, dos e.
- Suma: tres, tres y tres.

Es una razón limpia para el 3. Pero ese reparto da *dos tops iguales o ninguno*, salvo con pares de más. Está demostrado a mano.

**4. Sin una SU(5) entera.** A mano no hay obstáculo. Por eso abrimos la red que faltaba: 336 896 desplazamientos, en cinco posiciones.

- Con un bloque puro: 2872.
- Con tres Q netas y un bloque puro: 160 elecciones de nuestras fuerzas, todas con una SO(8) pura.
- Lecturas con hipercarga y Higgs hasta k_Y = 2,2: 740.

**5. Lo que sale.** Con k_Y = 5/3 hay 91 lecturas: 58 con dos tops, 33 sin top y *ninguna con uno*. El top único empieza otra vez en 19/9, como en la red anterior.

**6. Quién lo impide.** Parece que no es la pureza, sino *no tener anomalía*. En las otras listas, las cuerdas con anomalía dan un top a menudo con k_Y = 5/3. Las que no la tienen, nunca. Es una pauta en listas completas; no conozco la razón.

**7. La mejor con un top.** La cuerda (29,90,254,0,445), con k_Y = 13/6, mejora a M72 en casi todo:

- Solo dos pares d de más.
- Ningún u d d, Q L d ni L L e al primer orden.
- D = 0 deja solo nuestras fuerzas y la SO(8).
- Las fuerzas y el freno cierran: error 0,01 en 1/α a 4·10¹⁰ GeV.

Falla en el protón. No tiene ninguna paridad que separe materia y Higgs, y con un solo valor delante ya se permiten a la vez u d d y Q L d. *Por eso no recibe nombre.*

**8. La duda sobre M71.** build-nine31 tiene razón: M71 tiene *un* top. La frase de build-m73 era un error mío y está corregida. Los dos tops iguales son de otras 20 cuerdas de aquel informe.

**9. Qué decisión permite.** No abrir más redes con este diseño. Hay que elegir: o k_Y = 5/3 con anomalía, como M71, o fuerza pura con k_Y = 13/6, como M72. *Las dos piden una paridad exacta sin otra fuerza de más; ahí está ahora el problema común.*

# Cálculo

## 1. De dónde salen las copias

Un campo de un tercio de vuelta tiene tres sitios. Al girar media vuelta, dos se comportan igual y uno al revés. Las cargas izquierdas p deciden cuál pasa:

- 6 p·V par: una copia.
- 6 p·V impar: dos copias.

(V es el desplazamiento de la cuerda.) *Numerical:* sin excepción en 1867 campos de diez cuerdas de N(A4⁶) − A2. *Lo que decide es la media vuelta, es decir, el 2 dentro del sexto.*

En una unión de tres, las p suman cero, así que hay dos impares y una par: es la regla 2 · 2 · 1.

## 2. k_Y = 5/3 como en SU(5)

Sea X la partícula que en SU(5) convierte una Q en una u. Hay dos casos.

**a. X es una raíz de la red izquierda.** El desplazamiento tiene que quitarla. Si X·V fuera 1/6, 1/3, 2/3 o 5/6, X quedaría como materia exótica. Solo sirve X·V = 1/2: *la fuerza SU(5) la rompe la media vuelta.* Entonces 6 p·V cambia de par a impar entre Q y u de la misma familia:

- Familia de tipo a: Q dos copias; u y e, una.
- Familia de tipo b: Q una copia; u y e, dos.

Para tener 3 Q, 3 u y 3 e sin pares de más hace falta 2a + b = 3 y a + 2b = 3. La única solución es a = b = 1. *Tres familias salen como 2 + 1.* Es bonito, pero decide el top:

- Un top único pide unir Q y u del mismo tipo.
- Con un solo bloque de cada tipo, Q y u llevan la misma carga oculta h. El tamaño de h está fijado: h² = 2 − 6/5 = 4/5. El Higgs llevaría −2h, de tamaño 16/5, y solo puede tener 2 − 4/5 = 6/5. **No existe.**
- Q de un tipo con u del otro da un Higgs de una copia o ninguno. Son *dos tops iguales, o ninguno.*

`symbolic`. Comprobación: en N(A5⁴D4) − A2 hay 34 lecturas con X y X·V = 1/2. Doce tienen dos tops y 22 ninguno; *ninguna uno.*

**b. X no es una raíz.** La hipercarga reparte su peso entre varios bloques y Q y u llevan cargas ocultas distintas. No hay obstáculo: en esas redes hay cientos de lecturas con k_Y = 5/3 y un top.

## 3. ¿Y la fuerza pura?

Un bloque puro no lleva ninguna carga. No entra en 6 p·V. *No hay razón general en contra* (`symbolic`). Las 24 lecturas de build-pure8 con el Higgs solo vienen de dos desplazamientos nada más. Es poca muestra, no una ley.

**Conclusión a mano.** Caben, con una de estas dos condiciones: que k_Y = 5/3 no venga de una raíz X de la red, o que haya pares de más de Q o de u.

**La regla de 9 a 3.** No hace falta aquí. Era para una línea que reparte nueve familias. Aquí las tres salen de 2 + 1, sin línea.

## 4. M71 con la regla (`numerical` las uniones; `symbolic` el rango)

Datos: madre (13,26,31), línea (36,56,51), fase 2, lugar 1. Uniones de primer orden:

| Unión | Copias |
|---|---|
| Q₂₉ u_B H | 1 · 2 · 2 |
| Q₁₀₆ u_A H | 1 · 2 · 2 |
| ū u_A N₃₀ | 2 · 2 · 1 |
| ū u_B N₉₄ | 2 · 2 · 1 |

La copia suelta es la Q, no el Higgs. Paso a paso:

- Los pares ū se llevan una combinación de u_A y u_B. Queda ligera u′, con u_A = N₉₄ u′ y u_B = −N₃₀ u′, salvo signos.
- Queda W = g (N₉₄ Q₁₀₆ − N₃₀ Q₂₉)(u′ × H), salvo signos. Es *una sola* combinación de Q: un top, para cualquier mezcla de H₉₈ y H₁₀₀.
- El Q̄ de más no se come esa Q. Hasta tres valores no se une ni a Q₂₉ ni a Q₁₀₆; se une a las otras dos, Q₂₂₀ y Q₂₅₉.

*Dónde podría fallar:* si el Higgs ligero apuntara en la misma dirección de copias que u′, el producto sería cero. O si productos más largos unieran el Q̄ a esa Q con más fuerza que a las otras. No lo he calculado.

## 5. La red que faltaba (`numerical`)

**Qué estaba cubierto.** En N(D4⁶) − A2 y N(A4⁶) − A2 todos los pares de bloques enteros son equivalentes por las simetrías del código (`heuristic`: no lo he comprobado aquí). En N(A5⁴D4) sin el A2 del D4 también, para color en un A5. Faltaba quitar el A2 de un A5. Queda un trozo J5, con raíces A2 y una U(1).

| Color en | Bloque puro | Desplazamientos | Con bloque puro | Elecciones con tres Q netas | Lecturas hasta k_Y 2,2 |
|---|---|---:|---:|---:|---:|
| A5 | D4, SO(8) | 145 056 | 2098 | 140 | 740 |
| J5 | D4, SO(8) | 12 107 | 191 | 20 | 0 |
| A5 | A5, SU(6) | 121 512 | 397 | 0 | – |
| J5 | A5, SU(6) | 15 258 | 76 | 0 | – |
| D4 | A5, SU(6) | 42 963 | 110 | 0 | – |

Ninguna búsqueda de hipercarga se cortó. Una muestra al azar de 60 desplazamientos por caso está entera en las listas (ver el fichero de datos).

**Lecturas de la primera fila por k_Y y tops:**

| k_Y | ninguno | uno | dos |
|---:|---:|---:|---:|
| 5/3 | 33 | 0 | 58 |
| entre 1,77 y 2,05 | 74 | 0 | 32 |
| 19/9 | 55 | 4 | 25 |
| 2,147 | 6 | 0 | 0 |
| 13/6 | 329 | 15 | 109 |

Vuelven a aparecer los contenidos de M72: probablemente son las mismas cuerdas escritas de otra manera (`conjecture`).

**Con y sin anomalía, k_Y = 5/3.** Desplazamientos distintos:

| Lista | Anomalía | Ninguno | Uno | Dos | Tres |
|---|---|---:|---:|---:|---:|
| D4⁶, un D4 entero | sí | 297 | 155 | 131 | 38 |
| D4⁶, un D4 entero | no | 7 | **0** | 1 | 0 |
| A5⁴D4, segundo A5 entero | sí | 325 | 135 | 147 | 34 |
| A4⁶, segundo A4 entero | sí | 600 | 414 | 161 | 81 |
| Esta red | no | 15 | **0** | 26 | 0 |

(Un desplazamiento puede salir en varias columnas. En las tres listas viejas la búsqueda de hipercarga se cortó en unas pocas elecciones.)

En las 91 lecturas sin anomalía no hay ningún par de más de Q ni de u, y por sectores Q y u llegan como 2 + 1.

## 6. Las lecturas con un solo top (`numerical`)

Son 19. Contenidos distintos:

| Desplazamiento | k_Y | Pares u, d, e | u d d, Q L d, L L e a primer orden | Error y escala (GeV) | Paridad exacta |
|---|---:|---|---|---|---|
| **(29,90,254,0,445)** | 13/6 | 0, 2, 0 | 0, 0, 0 | **0,01 a 4·10¹⁰** | **ninguna** |
| (39,39,358,6,668) | 13/6 | 0, 2, 4 | 0, 2, 2 | 0,31 a 2·10⁹ * | ninguna |
| (29,37,238,0,874) | 19/9 | 0, 3, 2 | 0, 0, 4 | 0,43 a 2·10⁹ * | quedan 11 pares sin masa |
| (29,90,111,6,433) | 13/6 | 0, 7, 0 | 0, 0, 0 | 1,75 a 2·10⁹ * | sí, con dos U(1) de más |
| (29,44,276,6,8), como M72 | 13/6 | 1, 4, 0 | 4, 0, 0 | 0,5 a 2·10¹⁰ | sí, con B − L de más |
| el mismo | 13/6 | 0, 6, 3 | 4, 0, 2 | 0,54 a 4·10¹⁰ * | sí, con una U(1) de más |

(* : barrido grueso, que se para en el primer error menor de 0,5 o en el mínimo.)

**La primera, en detalle.** 322 campos; 81 neutros, todos encendidos en D = 0; 10 L y 7 H_u; 156 fraccionarios, de carga 1/6 y 1/2, todos con masa permitida por cargas. Un top: Q con dos copias, u con una, H con dos.

| Freno respecto a la estimación | Error mínimo | Escalas con error menor de 0,3 (GeV) |
|---:|---:|---|
| ÷ 5 | 0,47 | ninguna |
| ÷ 2 | 0,21 | 5·10⁹ a 6·10¹⁰ |
| 1 | 0,01 | 3·10⁹ a 8·10¹⁰ |
| × 5 | 0 | 8·10⁸ a 10¹¹ |

COSTE a 4·10¹⁰ GeV: 57 pares de tripletes × décadas, 36 y 17 de dobletes. Los ocho pares de tripletes de carga 1/6 tienen que ser casi tan ligeros como las supercompañeras.

**El protón.** Número mínimo de valores delante, por cargas y momentos enteros: u d d, 1; Q L d, 1; L L e, 1; L por H_u, 1. Con todos encendidos, el producto de los dos primeros sería del orden de x², con x entre 0,1 y 0,4. Haría falta 10⁻¹¹ o menos (cota de memoria, `heuristic`). Q Q Q L no aparece hasta cuatro valores.

He buscado solo paridades de orden dos con los números buenos de campos. *No he mirado simetrías de orden tres ni conjuntos más pequeños de campos encendidos.*

## 7. Límites

- La pauta «sin anomalía, k_Y = 5/3, nunca un top» no está demostrada. Muchas lecturas pueden ser la misma cuerda.
- Solo bloques enteros. No están los bloques que una media vuelta deja puros, como SU(5) dentro de A5 o SO(8) dentro de D5.
- Redes de Niemeier sin mirar con fuerza pura: las que tienen A6⁴, A7²D5², D6⁴ y mayores.
- F = 0 no está resuelto en ninguna. El freno es una estimación con factor 5.

## 8. Títulos propuestos

| ID | Title | Status |
|---|---|---|
| R18023 | With the turn (1,1,2)/6 a third-turn field has two copies when 6 p.V is odd and one when it is even; checked on 1867 fields of ten strings of N(A4^6) - A2 | numerical |
| R18024 | If k_Y = 5/3 comes from an SU(5) of the left lattice, the shift must break it by one half, and three families with no extra Q, u or e come as blocks (2Q,u,e) + (Q,2u,2e) | symbolic |
| R18025 | Such a string has two equal tops or none at first order unless it has extra Q or u pairs; 34 stored readings agree | symbolic, checked |
| R18026 | M71 has exactly one first-order top: the lone copy is Q, and the extra u pairs leave one combination of Q coupled | numerical couplings, symbolic rank |
| R18027 | N(A5^4 D4) minus an A2 of an A5: 336896 shifts with one block whole and colour in another, 2872 with a pure one; only pure SO(8) carries three net quark doublets, in 160 choices | numerical |
| R18028 | In that lattice the 91 pure readings with k_Y = 5/3 have two tops (58) or none (33); a single one starts at k_Y = 19/9 | numerical |
| R18029 | In the lists with a whole D4, A5 or A4 block, every single first-order top at k_Y = 5/3 sits in a string with an anomalous U(1) | numerical, no reason known |
| R18050 | The pure SO(8) string (29,90,254,0,445), k_Y = 13/6, has one top, no first-order u d d, QLd or LLe, and forces that meet the brake within 0.01 at 4e10 GeV, but no matter parity of order two | numerical |

## 9. Siguiente paso exacto

En (29,90,254,0,445), buscar una simetría exacta de orden tres (o seis) que prohíba u d d y deje encendidos bastantes neutros para que queden solo nuestras fuerzas. El programa de paridades sirve cambiando el módulo 2 por 3. Si existe, la cuerda pasa a M74 y se resuelve F = 0. Si no existe, se aparta.

Reproducir: `build_pure53.py half | grade | lists | check | tables | cand | one | proton`, `sixth_lattices_orbits.cpp`, `sixth_lattices_scan.cpp` con `PURE`; `build_pure8.py meet`. Datos: `data/build_pure53.txt`.

**Mapa**

| Modelo o idea | Estado | Razón |
|---|---|---|
| k_Y = 5/3 + fuerza pura + un top | apartada | 0 casos en dos redes; la razón general falta |
| (29,90,254,0,445) | en reserva, sin nombre | fuerzas y freno cierran; no tiene paridad |
| M72 | viva por poco | paridad con B − L, fuerzas a 0,5 |
| M71 | sigue | un top confirmado |

**Nota posterior (build-lepton, 31 de diciembre):** el encuentro de las fuerzas de esta cuerda a 0,01 dejaba libre la masa de cada pareja. Con un solo tamaño de valores falla por 9 a 10 unidades de 1/α. Ver [build-lepton](build-lepton.md).
