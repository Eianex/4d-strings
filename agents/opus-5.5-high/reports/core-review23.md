**SE SOSTIENE CON CAMBIOS. M50-26 es un ejemplo de que la lista de la ley no está vacía, a orden más bajo. Un segundo programa da las mismas partículas, y los 48 estados con color pesan. Los cambios: faltaba escribir la definición de la cuerda, las dos líneas aguantan mejor de lo que se decía, la carga eléctrica entera es imposible con esas líneas, y ningún quark puede pesar más que la W.**

- **Eslabón de la ley:** la frase «al menos una cuerda en D = 4 cumple las 12 condiciones y los cuatro hechos, a orden más bajo». **Decisión en 4D que cambia:** la frase se queda; cambian su letra pequeña y tres afirmaciones de core-exists.
- **Impuesto:** la lista tal como está, y la cuerda, elegida de una tabla.
- **Deducido:** nada nuevo sobre el 4. Se confirma el ejemplo con otro programa.
- **Seguir o cerrar:** **se cierra**, salvo una casilla: la frase nueva de la condición 2 (acoplo regular) sigue sin mirar en esta cuerda.

# core-review23: ¿de verdad cumple M50-26 la lista?

> **Nota del 31 de diciembre de 2026, integración 98.** **«Sin mirar», la casilla del tirón regular (R15709), queda cubierta** por un argumento general sobre vértices, también en sectores girados ([core-regular](core-regular.md), R15863). *No se ha calculado ningún acoplo de M50-26.*

## Una página para el propietario

**La pregunta.** La ley dice «hay al menos una cuerda que lo cumple todo». Se apoyaba en una sola cuerda y en un solo autor. La he vuelto a calcular con un programa mío.

**Paso 1. Las partículas.** *Salen las mismas:* 504 estados que son bosones, 912 que son fermiones y las mismas fuerzas. Con color hay 3 dobletes de quarks zurdos y 2 quarks sueltos: 3 × 2 + 2 = **8**. Hay **8** antiquarks zurdos, y ninguno siente la W.

**Paso 2. Que pesen.** Se encienden dos grupos de tres campos. El primero da masa a 4 quarks. El segundo, a los otros 4: **4 + 4 = 8**. No gasta energía por mucho que se encienda, *a orden más bajo y exactamente*.

**Paso 3. Cuánto pesan.** Los cuatro de una carga pesan lo mismo, m₁. Los cuatro de la otra, m₂. La W cumple

> M_W² = m₁² + m₂²

*Ningún quark puede pesar más que la W.* En nuestro mundo el top pesa 173 y la W 80. **M50-26 es un ejemplo de la lista, no nuestro mundo.**

**Paso 4. El fotón.** Queda sin masa y el color sigue entero. *Precio:* siempre hay partículas sin color con carga fraccionaria. He probado que con estas líneas no se puede evitar.

**Confianza.** *Partículas, cargas y masas: dos programas distintos. Los pasos sobre cuerdas giradas: a mano, con literatura conocida. Un segundo lector de la misma línea; ningún otro modelo.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15700 a R15709, propuestas. Leído: core-exists @ 91518f75. Programa: [core_review23.py](../scripts/core_review23.py), números enteros, tres segundos; salida: [core_review23.txt](../data/core_review23.txt). No reclamo novedad.

**Notación.** P = carga de un estado a la izquierda. V = desplazamiento. A = línea de Wilson. v₁, v₂ = valores encendidos. L² = tamaño del toro, 1 en el punto SU(3).

## 1. El programa, y un hueco en la definición (R15700)

**Cómo de independiente.** Escribí el programa entero sin abrir `core_m50.py` ni `core_exists.py`. Sí conocía los resultados, porque están en el informe.

**El hueco.** Los informes no escriben V ni el signo en los mismos ejes que la línea guardada. Mi primera suposición (el signo como vector (1, 0⁷)) dio otra cuerda. *Tenía los mismos 504 y 912 y las mismas fuerzas, pero 0 dobletes de quarks en el sitio guardado.* **Los totales no bastan para identificar una cuerda.**

Después de eso miré dos cosas: las líneas de `core_m50.py` que definen V, y la función `shifts` de `core_one.py`, que ejecuté una vez. Esta es la definición que faltaba:

    X = (−1, 1, 1, 1, 1, 1, 3, 9)/12 en cada E₈;  la operación g desplaza por (X, X)
    a la derecha gira (1, 1/3, 1/3, −2/3): el 1 es el signo de los fermiones
    g³ = signo;  g⁴ = tercio de vuelta;  A = la línea de la fila 26, en el primer plano

*La V que cita R11100, (1⁶, 0²)(1⁶, 0²)/3, es la misma salvo un cambio de ejes; con la A guardada, tal cual, no casa.*

**Consistencia.** Los dos lados casan en los tres tipos de punto fijo. La fase de cada estado bajo g sale siempre múltiplo de 1/6; con el orden equivocado el programa se para.

**Controles.**

| Cuerda | Publicado | Mi programa |
|---|---|---|
| Z₃ con la inclusión estándar | E₆ × SU(3) × E₈, 36 familias | igual; 3120 bosones y 3120 fermiones, como pide la supersimetría |
| M50, tabla de [arXiv:1407.6362](https://arxiv.org/abs/1407.6362) | 896 fermiones de Weyl (los he sumado en su tabla), 369 escalares | 896; 378 = 369 + 9 tamaños del toro |

## 2. Comparación (R15701)

| | core-exists | Aquí |
|---|---|---|
| Bosones, fermiones | 504, 912 | 504, 912 |
| Fuerzas | SU(3)² × SU(2)⁶ × U(1)⁶ | igual, 40 fuerzas |
| Fermiones de Weyl zurdos | 456 | 456 = 102 + 126 + 126 + 102 |
| Dobletes de quarks | 3 | 3 |
| Quarks sueltos | 2 | 2 |
| Antiquarks zurdos | 5 + 3, sin carga débil | 5 + 3, los 24 estados con carga débil 0 |
| Otros colores | ninguno | ninguno |
| Escalares con color sin masa | 0 | 0 |
| Suma de cargas que no paga el campo de dos índices | 10⁻¹² | 4 · 10⁻¹⁵ |
| Mayor suma de una carga | 36 | 36 |

Todo lo que lleva color sale del sector del signo. *Hay otro SU(3) y otros cinco SU(2) además de los nuestros.*

## 3. Las dos líneas (R15702 a R15705)

**Lista.** Hay 20 líneas de este tipo, como en core-exists. De sus 100 parejas perpendiculares, **4** dan masa a los 48 estados con color. Cada estado lo toca una sola de las dos.

**¿Está permitido el acoplo?** *No hace falta usar reglas de selección.* El escalar es el gluon de diez dimensiones a lo largo de un plano, y el acoplo es su fuerza sobre un fermión cargado. Cumple a la vez cargas, sectores (3 + 3 + 0), giro interno y punto del espacio.

**¿Dan masa de verdad?** «p · a distinto de cero» no basta en general: si el fermión llevara la carga de una fuerza, podría quedar alguno sin masa. Aquí lo he comprobado antes de dividir:

1. Los 256 + 256 fermiones de diez dimensiones son neutros bajo la línea o van en ciclos de tres: p, p + a₁, p + a₁ + a₂.
2. En un ciclo, el valor encendido actúa como una permutación cíclica con fases. Su cubo es un número distinto de cero.
3. Luego los tres pesan, y pesan lo mismo.

**Masa de los estados con color.** 24 de 48 pesan m₁ y 24 pesan m₂, con m₁ proporcional a v₁ y m₂ a v₂. La W está en un ciclo de tres de las dos líneas. Con las líneas en planos distintos,

    M_W² = m₁² + m₂²,  luego  m₁, m₂ < M_W

*F4 vale: quarks y W pesan poco si v₁ y v₂ son pequeños, y nunca cero.* Las dos líneas deben ir en planos distintos; en el mismo, los efectos sobre la W podrían restarse.

**«Plana», ¿qué quiere decir sin supersimetría?** A nivel árbol, más que «el término cuártico es cero»:

1. A = v (E₁ + E₂ + E₃) conmuta con su conjugado. Es una línea de Wilson continua, un cambio exacto de los datos del toro. *No gasta energía a ningún orden en v.*
2. El potencial a nivel árbol de los campos sin girar es el del caso con supersimetría: una suma de cuadrados.
3. *Lo que no está calculado:* los términos cuárticos de los escalares **girados** pueden tener el otro signo. No mueven la solución, porque en ella esos campos valen cero y su masa² no baja. Podrían abrir otra salida lejos de ella.
4. A un lazo no hay nada que la mantenga plana.

**Taquiones, mejor que «por continuidad».**

1. En los sectores que giran el espacio, la derecha empieza en 0. Sus masas no dependen de v ni del tamaño. *No hay taquión, con cualquier v.*
2. En el sector del signo solo puede haberlo enrollado, y solo si su vuelta mide menos de 1 + √(2 − X), con X = |P|².
3. Con v = 0, X vale 1 como poco: no hay taquión si L² > 2.
4. Con cualquier v, X no baja de 0: **no hay taquión si L² > (1 + √2)²/2 = 2,914**, por mucho que se encienda.

*El punto 4 pide que esa sea la vuelta más corta de todo el toro, no solo del primer plano.*

**Lo que queda sin masa.** De los 456 fermiones zurdos, 360 siguen exactamente sin masa en las líneas a nivel árbol: 252 girados y 108 sin girar. *Con la carga de abajo, 288 de ellos llevan carga eléctrica.* La lista no lo prohíbe; nuestro mundo sí.

## 4. La carga eléctrica (R15706)

**Confirmado, con fracciones exactas.** Con las líneas encendidas hay una carga con quarks 2/3 y −1/3, neutra para las dos líneas, sin masa a un lazo por el campo de dos índices y con tantos zurdos como diestros en cada valor. Mide e · e = 14/9. El color no se toca, y la carga de la W es 1.

**No son dos opciones, es obligado.** La carga guardada no es neutra para ninguna de las 4 parejas.

**Nuevo: las cargas enteras son imposibles.** core-exists decía «no he buscado». Lo he resuelto con números enteros sobre toda la red de cargas:

| Se pide | Menor denominador posible en partículas sin color |
|---|---:|
| color, débil y quarks bien | 1 (enteras) |
| y fotón sin masa a un lazo | 1 |
| y las dos líneas neutras | **3** |

Vale para las 4 parejas. *Siempre quedan partículas sin color con tercios de carga o algo peor.*

## 5. Las casillas a mano

**Una corrección de partida:** el encargo habla de giros asimétricos. *M50-26 no lo es.* El toro gira igual por los dos lados; la diferencia está en las cargas y en el signo de los fermiones. Es un orbifold corriente, la clase publicada en arXiv:1407.6362. Eso contesta la pregunta final de core-exists para esta cuerda.

| Casilla | ¿Estándar? | Fuente abierta |
|---|---|---|
| **4** | sí: g no toca ∂X, y el interior es compacto | a mano; ninguna frase de la fuente hace falta |
| **5 y 11** | sí para el 24: con interior compacto y unitario, sin estados malos, con cualquier sector | [hep-th/0005002](https://arxiv.org/abs/hep-th/0005002), hipótesis (i) y (ii). *Trata la bosónica; para el lado de 12 remite a otros que no he abierto.* La suma de trozos: *supuesta* |
| **6** | sí: el sector g⁵ trae las conjugadas del g. Comprobado en todo lo que no pesa | programa; en lo pesado, teorema CPT, sin fuente abierta |
| **9** | sí: solo entra el tamaño del interior (22 y 9) | la misma, para los estados. *Para los choques, supuesto* |
| **12**, gravitón con dos giradas | sí: el gravitón no lleva giro y su operador es el mismo en todo sector | a mano, el paso 4 de core-exists es correcto aquí |
| **12**, tres giradas | sí: se escriben con campos de giro en un punto y sus choques se calculan. *Lo cubre para choques covariantes, no para la frase «sin marca» de la condición* | [arXiv:1107.2137](https://arxiv.org/abs/1107.2137), sección 2: orbifolds con supersimetría; el signo solo añade fases |
| **2**, frase nueva | **sin mirar** | – |

**Un matiz para la 12.** Tres cuerdas giradas unidas a la vez llevan etiqueta de punto fijo. La condición dice «sin marca». *La prueba de la ley solo usa el caso del gravitón, y ahí no hay marca.*

## 6. Correcciones a R15460 a R15468

| ID | Veredicto |
|---|---|
| R15460 | **se sostiene, con una hipótesis más:** los fermiones han de ser neutros o ir en ciclos de tres. Aquí se cumple. Es exacta en v |
| R15461 | **se sostiene**, ahora con dos programas. Añadir la definición de la sección 1 |
| R15462 | **se sostiene y se refuerza:** exacta, y las cargas fraccionarias son obligadas |
| R15463 | *no repetido.* Solo la fila 26, donde coincide |
| R15464 | **se sostiene con cambio de palabras:** falta la frase nueva de la 2. La cuerda no es asimétrica |
| R15465 | *no repetido*; el paso de «a un lazo falla» no lo toco |
| R15466 | **se sostiene para M50-26:** 36, no 0, y cierra. M1, no mirado |
| R15467, R15468 | *no mirados* |

**Frase que propongo para la ley:** «Una cuerda guardada, M50-26, cumple a orden más bajo lo que se ha mirado de la lista, comprobado con dos programas. Sin mirar: el acoplo regular de la 2. Es un ejemplo: sus quarks pesan menos que la W, y trae cargas fraccionarias.»

## 7. Límites

- La cuerda sigue siendo una elegida de una tabla, y v₁, v₂ y el tamaño son libres.
- No he calculado su energía a un lazo ni el potencial de los campos girados.
- No he mirado las filas 28, 71 y 73.
- La relación M_W² = m₁² + m₂² es a nivel árbol y con las líneas en planos distintos.
- Fuentes abiertas en su texto TeX, solo las partes citadas. [hep-th/0512270](https://arxiv.org/abs/hep-th/0512270) dice que una línea continua es una dirección plana *con supersimetría*, y que sin ella debería dejar de serlo. Coincide con «solo a nivel árbol».
- Ejecutado: `core_review23.py all` y `ruff` sobre él. Ni pytest ni Lean.

## 8. Propuestas de registro

| ID | Claim (in English) | Status |
|---|---|---|
| R15700 | M50-26 is fixed by the shift (X, X) with X = (-1,1,1,1,1,1,3,9)/12, right turn (1,1/3,1/3,-2/3) and the stored line of row 26; a string with the sign placed at (1,0^7) has the same totals 504 and 912 but no quark doublet for the stored colour and weak roots | numerical, exact |
| R15701 | A second program reproduces the massless content of M50-26: SU(3)^2 x SU(2)^6 x U(1)^6, 456 left Weyl fermions, three quark doublets, 2 + 8 colour singlet-weak quark fields, no left antiquark doublet, charge sums paid by the two-index field | numerical, exact; second program |
| R15702 | Of the 20 colourless flat lines of M50-26, 4 perpendicular pairs give mass to all 48 coloured states; every ten-dimensional fermion is neutral or in a cycle of three under each line | numerical, exact |
| R15703 | On such a pair in different planes, 24 coloured states have mass m1, 24 have m2, and M_W^2 = m1^2 + m2^2 at tree level, so no quark is heavier than the W | symbolic, by hand on computed charges |
| R15704 | The lines are exactly flat at tree level to all orders in the value; quartic terms of the twisted scalars are not computed | symbolic, by hand |
| R15705 | M50-26 has no tree-level tachyon for any value on these lines if the shortest winding of the torus has L^2 > (1 + sqrt 2)^2 / 2 = 2.914 | symbolic, by hand; right energies numerical |
| R15706 | With colour, weak charge and quark charges as observed and the two lines neutral, colourless states of M50-26 always include charges that are not whole; the least common denominator is at least 3 | numerical, exact whole-number system |
| R15707 | On the lines 360 of the 456 left Weyl fermions stay massless at tree level, 288 of them electrically charged for the shortest charge | numerical; twisted part by hand |
| R15708 | M50-26 is a symmetric orbifold of the SO(16) x SO(16) string, so the steps by hand of conditions 4, 5, 6, 9 and 12 are the standard ones, except the clause "without a label" for three twisted strings | heuristic, literature opened in part |
| R15709 | The regular-coupling clause of condition 2 has not been checked on M50-26 | open |

**Dependencias.** R15701 a R15707: R15700. R15703 y R15704: R15460. R15708: R11100. R15710 a R15719 quedan libres.

**Mapa.** M50-26: sigue como ejemplo de la lista, no candidata. Razón añadida: ningún quark por encima de la W y cargas fraccionarias obligadas.

**Siguiente paso.** Ninguno en esta línea. Al integrar: la frase de la sección 6 y la definición de la sección 1 junto a R15461.
