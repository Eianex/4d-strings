# build-m1late: ¿qué campos de M1 mantienen W = 0 más tiempo, y qué cuesta?

**Construido:** el orden de ruptura de W = 0 en M1 como un solo programa de números enteros, con D = 0, F y masas dentro, y la fórmula que da el tamaño de W una vez conocidos los choques.
**Qué cambia:** *que la regla dure mucho no hace pequeña a W.* Lo que la hace pequeña es que un choque se equilibre con varios casi igual de largos. M1 tiene conjuntos que duran 18 a 33 campos, pero en los hallados W sale del tamaño de la cuerda. El gravitino de M1 no sale así.
**Nuevo y comprobación:** nuevos, los conjuntos tardíos de M1 y la condición de los "varios casi iguales". Comprobación: los órdenes de los conjuntos hallados se han recalculado con un programa aparte de la búsqueda. **Elegido:** fuerzas de tamaño uno.

## Página para el propietario

**Paso 1. Qué buscamos.** Un número muy pequeño que sirva de freno: la masa del gravitino. En M1 la regla W = 0 se rompía demasiado pronto con todos los campos encendidos, entre 5 y 11. Con menos campos podía durar más.

**Paso 2. Dura más.** Sí. Hemos encontrado conjuntos en los que el primer choque que rompe la regla tiene:

- 25 partículas, si solo pedimos masa para la materia oculta;
- 33, si pedimos también masa para el octeto y el triplete;
- 18, si pedimos masa para todas las parejas de más.

**Paso 3. Pero W no sale pequeña.** Un choque largo necesita otro que lo frene. En el equilibrio, los dos pesan lo mismo. Si uno es de 10 partículas y el otro de 25, los campos tienen que crecer hasta que 25 pese como 10. Eso ocurre en el borde, donde nada es pequeño.

**Paso 4. Qué haría falta.** Un choque de n partículas contra *varios* de n + 1. Si son m, los campos se paran en 1/m del borde:

- contra 1: en el borde; W nunca es pequeña;
- contra 2: en la mitad; sirve con unas 24 partículas;
- contra 3: en un tercio; sirve con 15 o 16;
- contra 4: en un cuarto; sirve con 12 o 13.

Aquí el número pequeño sale de *contar*, sin ajustar ninguna fuerza.

**Paso 5. ¿Lo tiene M1?** No lo hemos encontrado. En ninguna de las 9 paridades que dan masa a la materia oculta hay un choque de hasta 8 partículas frenado así por otros de hasta 9. Más allá no está mirado.

**Paso 6. El precio.** Con pocos campos, las primeras parejas que se quedan sin masa son las de quarks d y las de leptones L. Con masas para todas, las ecuaciones de equilibrio dejan de cuadrar a partir de siete partículas en los conjuntos hallados.

## A. A mano, antes de contar

**A1. El tamaño x lo pone la anomalía** (`numerical` las cargas, `heuristic` la conversión). En M1, D = 0 pide Σ X_a q_a = −A ÷ 12, con |φ_a|² = X_a M_P² ÷ (4π y) e y = (1/α) ÷ 2, entre 10.4 y 11.6. Multiplicando por A, con |A|² = 480 y q·A entre −24 y 20:

    Σ_a X_a · (−q_a·A) = 40        así que la suma de los X es al menos 40 ÷ 24 = 1.67

El valor entre el borde es x = 4 · |φ|/M_P ≈ 0.35 · √X (el 4 es el de build-anombrake, entre 3.2 y 4.9).

- Un campo solo con todo: X = 1.67, x = 0.45.
- Repartido entre 12 campos: X ≈ 0.2 a 0.3, x ≈ 0.15 a 0.2.
- Repartido entre 20: x ≈ 0.12 a 0.16.

**Corrige la petición de build-longweak:** x = 0.4 no es lo natural en M1. Es más pequeño.

**A2. Pares (x, n) que sirven** (`heuristic`). El gravitino pedido, de 4·10⁷ a 10⁹ GeV, es W entre 1.6·10⁻¹¹ y 4·10⁻¹⁰ M_P³. Con W = f · xⁿ, f entre 0.002 y 0.09 (fuerza de tamaño uno, con el factor 1 − n₁/n₂ o sin él):

| x | 0.12 | 0.15 | 0.2 | 0.3 | 0.4 |
|---|---|---|---|---|---|
| n | 7 a 11 | 8 a 12 | 10 a 14 | 13 a 19 | 17 a 25 |

*La ventana baja a 8–14 campos.* Pero el segundo choque tiene que ser 1/x^(n₂ − n₁) veces más fuerte que el primero: con x = 0.15 y un campo de diferencia, unas 7 veces.

**A3. El máximo sin más condiciones no existe: es "nunca"** (`symbolic`). Romper doce direcciones pide al menos 12 campos de cargas independientes. Con 12 justos no hay ningún producto neutro, de ninguna longitud, y W es cero para siempre. Cada campo de más añade un producto independiente. Así que la pregunta tiene sentido solo con lo que obliga a poner más campos: F = 0 y las masas.

- Para que haya constante hacen falta al menos f + 1 productos con f = (campos − 12).
- Con esas f direcciones, los productos cortos encendidos deben tener un peso común q; los dos primeros largos, otro.

**A4. Cómo se resuelve sin sorteos.** Un solo programa de números enteros por paridad. Incógnitas: campo encendido sí o no, X, y los pesos q. Condiciones:

1. D = 0 y las doce direcciones rotas;
2. todo producto encendido más corto que n pesa 1 con q (es r = r', exacto);
3. ninguna ecuación F con un solo producto;
4. masas: la materia oculta y las parejas de más.

Los productos hasta seis campos entran todos; los más largos se añaden cuando aparecen en una solución. Si el programa dice "imposible", es una demostración para esas condiciones; si encuentra un conjunto, su orden se comprueba aparte. Se cuentan componentes con una sola componente encendida por doblete oculto, donde un producto es un invariante.

**Qué cuenta como fallo.** Que ninguna paridad admita n₁ ≥ 8 con 1, 2 y 3. Después se añade 4, en orden: materia oculta, parejas de más, octeto. *La primera condición que lo haga imposible es la razón del cierre.*

**A5. Corrección a A2, escrita después.** A2 da por buena W = f·xⁿ con x puesto por D = 0. No es así: el tamaño de W lo fijan las fuerzas (build-w0) y D = 0 solo elige el punto. A2 dice en qué zona *debería* estar x, no que esté ahí. La condición verdadera es la de la sección B.

## B. El tamaño de W cuando la regla se rompe

**B1. Todos los choques del equilibrio pesan lo mismo** (`symbolic`). Cuando r' = r + 1, hay una sola combinación c con Σ c_j n(j,a) = 0. F = 0 da T_j = c_j · t, y multiplicando los T_j elevados a c_j desaparecen los campos:

    t^(Σc) · Π |c_j|^(c_j) = Π (fuerza_j)^(c_j)        W = t · Σc

Los productos que no entran en la combinación tienen que valer cero, y con ellos algún campo.

**B2. El reparto de longitudes** (`symbolic`). Como cada campo se cancela, también Σ c_j L_j = 0, con L_j el número de campos. Si todas las longitudes caen en una franja de ancho δ alrededor de L:

    |Σc| ÷ Σ|c_j| ≤ δ ÷ (2L)

Longitudes vecinas piden coeficientes grandes, y son los coeficientes grandes los que hacen pequeña a W.

**B3. Un choque contra m** (`symbolic`; fuerzas iguales en la unidad del borde). Uno de n campos y m de n + 1 con el mismo peso en la mezcla:

    y = n ÷ [(n + 1) m]        W = yⁿ ÷ (n + 1)

Con el factor 0.0885 de la parte 475 y el gravitino pedido (4·10⁷ a 10⁹ GeV):

| m | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| n que sirve | ninguno | 22 a 26 | 15 y 16 | 12 y 13 | 10 y 11 |
| valor ÷ borde | 1 | 0.5 | 0.33 | 0.25 | 0.2 |

El valor 0.2 a 0.33 es justo el que la anomalía de M1 permite. (`heuristic`: el factor es de M65, no de M1.)

## C. Los conjuntos de M1

**El tamaño de los valores** (`numerical`, programa lineal, todos los campos pares encendidos). El menor "mayor valor" que permite D = 0 va de X = 0.23 (x = 0.17, paridades 2 y 77) a X = 0.65 (x = 0.28) en las 39 paridades. La suma de los X es al menos 2. A1 queda confirmada: M1 puede trabajar lejos del borde. En los conjuntos de abajo el mayor X es de 1 a 2 (x de 0.35 a 0.5), porque hay menos campos para repartir.

**Qué se ha resuelto y cómo.** Un programa de números enteros por paridad y condición, sin sorteos. "Imposible" es una prueba numérica del programa, sin certificado exacto. "Hallado" es un ejemplo, no el máximo. **El máximo no está demostrado**: el programa responde a "¿hay uno que dure al menos 17?", y la respuesta es sí. Los pesos q se buscan entre −30 y 30.

**Masas de la materia oculta (7 parejas), con F sin productos solos hasta cuatro campos** (`numerical`):

| masas con a lo sumo | paridades 12 y 92 | 72, 3 y 78 | 2, 76, 77 y 79 |
|---|---|---|---|
| 4 valores | imposible | imposible | en 79 hay uno que dura 7 o más; el resto, sin decidir |
| 6 valores | imposible | **existe, dura 17 o más** | sin decidir (demasiado grande) |

Las otras 30 paridades dejan materia oculta sin masa a cualquier orden (build-m1su3; no repetido).

**La paridad 72, la que responde rápido.** Se exige que la regla dure 17 campos y masas con seis valores o menos:

| masas pedidas | F sin productos solos hasta | campos | primera ruptura | longitudes en el equilibrio | W con fuerzas uno, en el borde |
|---|---:|---:|---:|---|---:|
| ocultas | 9 | 17 | 25 | 10, 25 | 0.33 |
| ocultas, octeto y triplete | 9 | 18 | 33 | 15, 18, 21, 33 | 0.21 |
| ocultas y L (*) | 9 | 18 | 26 | 10, 14, 14, 15, 26 | 0.75 |
| ocultas y e | 9 | 16 | ninguna hasta 40 | – | 0 |
| ocultas y d | 9 | sin decidir | | | |
| todas | 6 | 24 | 18, y otra a 19 | de 7 a 18 (diez choques) | 0.21 |
| todas | 7 o más | sin decidir | | | |

(*) Una pareja de Higgs se deja ligera, y cada conjunto cumple solo las masas que se le piden.

Lectura, conjunto a conjunto:

- *La ruptura tardía es una potencia de un choque corto.* En el primero, 2.5 veces el de 10 campos es el de 25. Por eso el tamaño vuelve a ser el de la cuerda.
- *Los choques que no entran deben apagarse.* En el primero, los de 14 y 20 campos. Alguno de sus campos vale cero, y con él pueden caer masas. No lo he seguido.
- *El conjunto con todas las masas falla ya en F.* Con choques de siete campos hay productos que nada equilibra, y a diez campos hay 16 ecuaciones de campos apagados para 12 combinaciones libres. Pedir F bien hasta siete no terminó en el tiempo dado.
- *El octeto cuesta dos valores* cuando se pide. Es corto, así que saldría pesado, no ligero. Que las fuerzas lo admitan es cosa de build-m1su3.

**¿Hay en M1 un choque contra varios?** (`numerical`, listas completas hasta nueve campos, programa lineal.) En las 9 paridades, de 134 a 4052 productos cada una, busqué un choque T de n campos que se equilibre con otros de n + 1, n + 2 o n + 3 hechos de los campos de T. *Ninguno.* Mira solo la forma más sencilla y n de hasta 8. Los n que sirven, de 10 a 26, quedan fuera.

**¿Explica el orden una simetría de tercios?** No por la longitud total: en la paridad 72 hay productos de 3, 5, 6, 7, 8, 9 y 10 campos. Las reglas de cada plano ya están dentro del programa. No he buscado otra simetría exacta.

## D. ¿El factor de la materia oculta y la constante, de los mismos choques? (punto 5)

No de los mismos: el producto de masas ocultas lleva la carga de la anomalía y la constante es neutra. (`symbolic`)
Sí de los mismos *campos*, y tiran en sentido contrario: en los conjuntos tardíos las siete masas ocultas llevan 19 o 20 valores entre todas en la paridad 72, no los 7 del mínimo, y eso baja el techo de 1/α en varias unidades. (`heuristic`)

## E. Decisión

- **M1 no se cierra por una prueba.** Se cierra *esta forma de sacar el gravitino* en los conjuntos hallados: la regla puede durar, pero W sale del tamaño de la cuerda. Primera condición que falla: el tamaño, no el orden.
- **Recomendación:** apartar M1 con la constante como resultado. Si place 2 sigue con M1, la constante vuelve a ser un número elegido.
- **Para la próxima madre, corregido:** no basta "primera ruptura hacia 17–22". Hay que pedir *un choque de n campos equilibrado por tres o cuatro de n + 1, con n entre 12 y 16, y ninguno más corto hecho solo de esos campos*. Se comprueba con `inside`, en segundos, si la lista de productos llega a esa longitud.

## Límites

- Fuerzas de tamaño uno: las de M1 no están calculadas a esas longitudes. Un cociente de fuerzas de 10⁹ también daría W pequeña, y sería un número sin explicar.
- Cargas y reglas de la cuerda, no un vacío. No se ha resuelto D = F = 0.
- Cuatro de las nueve paridades sin decidir con masas de seis valores.
- "Invariante" se cuenta con una sola componente encendida por doblete oculto; una alineación más general no está mirada.
- No se ha roto ninguna de las 32 frases. Sin pytest, Lean ni CI. `ruff` pasa.

## Títulos propuestos para el registro (sin tocarlo)

- R17967 · En el equilibrio que da W ≠ 0 todos los choques pesan T_j = c_j t; |Σc|/Σ|c| ≤ δ/(2L). `symbolic`
- R17968 · Un choque de n campos contra m de n + 1, con fuerzas uno: W = yⁿ/(n + 1), y = n/[(n + 1)m]; el gravitino pedido sale con (m, n) = (2, 22–26), (3, 15–16), (4, 12–13). `symbolic` la fórmula, `heuristic` los números
- R17969 · M1, paridad 72: conjuntos con toda la materia oculta con masa y regla W = 0 hasta 25 y 33 campos. `numerical`
- R18000 · En esos conjuntos W sale del tamaño de la cuerda, porque la ruptura equilibra longitudes muy distintas. `numerical`, con fuerzas uno
- R18001 · M1, paridades 12 y 92: masa para toda la materia oculta imposible con seis valores o menos por pareja, con F sin productos solos hasta cuatro campos. `numerical`
- R18002 · M1, nueve paridades: ningún choque de hasta ocho campos equilibrado por otros de uno a tres campos más hechos de los suyos, hasta nueve. `numerical`

R18003 a R18009 quedan libres.

## Reproducir

`agents/opus-5.5-high/scripts/build_m1late.py` con `late`, `equal`, `output`, `inside` y `price`. Conjuntos en `data/build_m1late.json`, salidas en `data/build_m1late.txt`. Necesita `build_m1su3.py` y sus ficheros de trabajo (rama build-m56brake @ bb9f1d7a).

## Paso siguiente

Ampliar `inside` a 13–16 campos en *una* cuerda con pocas combinaciones libres (de 4 a 6), donde la lista se puede hacer entera. En M1 los conjuntos de 16 a 18 campos de la paridad 72 son ese caso. Si ninguno tiene un choque contra tres o cuatro, la constante de M1 no sale de contar.
