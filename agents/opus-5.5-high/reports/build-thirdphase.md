**Qué se ha construido:** la respuesta, a mano, a si F = 0 con coeficientes reales puede fijar una fase útil por tercios de vuelta. También la regla de las copias, ya puesta en el programa común.
**Qué predicción cambia:** *el tercio de vuelta exacto deja de ser candidato a la fase de los quarks en estas cuerdas.* O se quita con una simetría exacta, y J = 0, o no es exacto y se mueve con los coeficientes. La fase tiene que salir de tamaños calculados, no de un giro. D17 y D18 no cambian.
**Qué es nuevo y qué es comprobación:** nuevo aquí, que el tercio de vuelta de *un solo plano* es simetría exacta en el punto E6 y convierte en reales las direcciones complejas que se conocen con Δ(27); y la prueba para ecuaciones de dos términos. Conocido: esas direcciones ([1106.5477](https://arxiv.org/abs/1106.5477), [1205.3780](https://arxiv.org/abs/1205.3780)) y que CP es una simetría de la cuerda ([hep-th/9205011](https://arxiv.org/abs/hep-th/9205011)); de los tres, solo he leído el resumen. **Elegido:** nada nuevo. **Supuesto:** coeficientes reales.

# build-thirdphase: ¿fijan las ecuaciones del vacío una fase por tercios de vuelta?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17767 a R17769 y R17780 a R17783, solo propuestas. Un autor, sin lector. Programa: [build_thirdphase.py](../scripts/build_thirdphase.py). Salida: [build_thirdphase.txt](../data/build_thirdphase.txt). Viene de [build-phase3](build-phase3.md).

**Escrito antes de calcular (31 de diciembre de 2026). No se compara con el ángulo medido hasta decidir esto.**

- *Pasa* si, con todos los coeficientes reales, una solución de F = 0 da J distinto de cero, ninguna simetría exacta de la cuerda la une a una solución real, y sus fases invariantes siguen en el mismo tercio o sexto de vuelta (a menos de 1 grado) al cambiar los coeficientes reales.
- *Falla* si toda solución con tercios viene de una real por una simetría que actúa también sobre los quarks (entonces J = 0), o si las fases se mueven con los coeficientes, o si los coeficientes no son reales y la fase es la suya.
- Primer fallo, parar. Los rangos de D17 y D18 con la regla de las copias van aparte y no cuentan para este juicio.

**Resultado: falla en el punto 2.** Por eso no he calculado los puntos 4 (vacíos de M65) y 5 (J de los quarks).

## 1. Una página para el propietario

**Paso 1. La idea.** Una ecuación como x³ + y³ = 0 tiene coeficientes reales y soluciones complejas. La razón y ÷ x vale −1 girado cero, uno o dos tercios de vuelta. Parecía una fase regalada por el número 3.

**Paso 2. Dos términos.** Escribo a x³ + b y³ = 0, con a y b reales:

- Primera solución: y = −(a ÷ b)^(1/3) x. *Es real.*
- Segunda: la misma, girada un tercio.
- Tercera: la misma, girada dos tercios.

Siempre hay una real, porque −1 tiene raíz cúbica real. Las otras son la real más un giro. La pregunta pasa a ser si ese giro es una simetría.

**Paso 3. Dos posibilidades, y las dos fallan.**

- *El giro es simetría exacta.* Entonces actúa también sobre los quarks, y ese mundo es el real con otros nombres. J = 0.
- *El giro no es simetría exacta.* Entonces nada prohíbe otro término, por ejemplo c x² y. Al añadirlo con c = 0,2 la fase pasa de 0,167 a 0,176 vueltas. Ya no es un sexto: depende de c.

O el tercio es exacto y no se ve, o se ve y no es exacto.

**Paso 4. La salida que existe en la literatura.** Hay una excepción. Si las tres copias, además de girar, se pueden *permutar*, la dirección (1, 1, w), con w un tercio de vuelta, queda fija para cualquier coeficiente. Y las permutaciones no la vuelven real. Se llama violación geométrica de CP. Nuestras copias se permutan, así que había que mirarlo.

**Paso 5. Nuestra cuerda tiene una simetría más.** El lado derecho son tres planos. Girar *uno solo* de ellos un tercio de vuelta deja igual la red y respeta las dos operaciones de la cuerda. Sobre las copias actúa como el cambio (1, 1, 1) → (1, 1, w). Justo lo que faltaba:

| Simetrías | Familias de direcciones | Sin ningún miembro real |
|---|---|---|
| solo permutar y girar copias | 4 | 2 |
| más el giro de un plano | 2 | *ninguna* |

La dirección compleja es la real con otros nombres. La excepción se cierra por la propia simetría del 3.

**Paso 6. Tres términos.** 1 + p u + q u² = 0, con p y q reales, tiene soluciones complejas que ningún cambio de nombres quita. *Aquí sí puede nacer una fase.* Pero el ángulo depende de p y q: con p = q = 1 es un tercio exacto, y con p = 0,7 es 0,307 vueltas. El tercio exige tamaños iguales.

**Paso 7. Productos que comparten campos.** Era la duda que dejé abierta. Con a + b = 0, b + c = 0 y c + a = 0, la única solución es a = b = c = 0. La pelea de signos anula los productos. No los gira.

**Qué decide esto.** No vale la pena buscar la fase de los quarks como un ángulo impuesto por el 3. Queda un camino: ecuaciones con tres o más términos, donde la fase la fijan los tamaños de los acoplos. Para predecirla hay que *calcular* esos tamaños en la cuerda. Con tamaños escogidos no sería una predicción.

**Aparte: las copias en D17 y D18.** La regla quita términos, pero *ninguna masa publicada desaparece*. En los 51 vacíos de D18 y en el de D17 las cuentas con un escalar son las mismas. Sigue en pie que las fuerzas no se juntan.

## 2. El cálculo

**Dos términos, caso general** (simbólico). Sean m₁, …, m_k los productos que aparecen, y cada ecuación a m_i + b m_j = 0 con a y b reales.

1. Las fases θ cumplen θ · (n_i − n_j) = 0 o ½ vuelta, módulo 1. Es un sistema lineal.
2. Sus soluciones son una particular más el grupo H de giros que no cambian ninguna razón m_i ÷ m_j.
3. Descompongo una solución en parte de orden potencia de 2, parte de orden impar y parte continua. El lado derecho solo tiene ½, así que la parte impar está siempre en H. *Por eso un tercio nunca es obligatorio.* Un cuarto de vuelta sí puede serlo: x² + y² = 0.
4. Sea h de orden tres en H. Si h respeta todos los productos que la cuerda permite, es simetría exacta: J no cambia y coincide con el de la solución sin h. Si no los respeta, hay un producto permitido que h cambia, y ese término mueve la fase.

*Nota sobre 4:* que el término esté permitido no dice lo grande que es. Un tercio puede ser casi exacto si ese producto tiene muchos campos. No lo cuento como éxito, porque habría que calcular el error. (Argumento físico.)

**El grupo de las copias** (numérico, órdenes `planes` y `lines`; la parte de A2 se ve a mano). La red E6 es tres redes triangulares A2, una por plano, más el pegamento (1, 1, 1).

- Girar una A2 un tercio de vuelta es el producto de dos reflexiones en sus raíces. Es un elemento del grupo de Weyl de E6. Conserva E6 y no toca las tres clases E6\*/E6, así que se extiende a toda la cuerda con la izquierda quieta. Conmuta con t = (1, 1, 1)/3 y con w = (0, 1, 2)/3.
- Hay 9 traslaciones que conmutan con t, salvo una fase común a las tres copias. Son los giros y las permutaciones de Δ(27). Con w conmutan exactamente 3 y las 9 salvo esa fase.
- El giro de un plano fija 3 de las 9 y mueve las otras 6. Con la base adecuada es diag(1, 1, w).
- Un vacío forzado por simetría es una dirección propia de una de esas traslaciones: hay 4 grupos de 3 direcciones, 12 en total. Con traslaciones solas forman 4 familias, y dos no tienen miembro real. Con el giro de un plano forman 2, y las dos lo tienen.
- Si solo son exactas las 3 traslaciones que conmutan con w, el grupo es menor, protege menos direcciones y manda el caso de dos términos.

Es una simetría que gira también las supercargas. Por eso actúa sobre todos los campos, quarks incluidos. No cambia J.

**¿Son reales los coeficientes?** (literatura, resúmenes; el resto, supuesto.)

- Dine, Leigh y MacIntire (hep-th/9205011): CP es una simetría gauge de la cuerda y no se puede romper a mano. Las fases vienen de los vacíos.
- Choi, Kaplan y Nelson ([hep-ph/9205202](https://arxiv.org/abs/hep-ph/9205202)) plantean lo mismo al reducir dimensiones.
- Nilles, Ratz, Trautner y Vaudrevange ([1808.07060](https://arxiv.org/abs/1808.07060)): CP puede quedar rota por la presencia de estados pesados y su relación con la simetría de familias. *Es una vía distinta de F = 0.* No la he evaluado aquí.
- En el repositorio, relations-14 (R9763) da una simetría de tipo CP exacta en el punto E6. Que todos los coeficientes de más de tres campos sean reales en una misma base es un *supuesto*.

**M65** (lectura de build-m65two, sin cálculo nuevo). Sus coeficientes se sortean reales y sus vacíos tienen valores complejos. Pero sus vacíos buenos conservan 22 direcciones libres además de 17 giros de fase. Con direcciones libres, las fases no están fijadas en general. *No he medido ninguna fase de M65.*

**La regla de las copias** (numérico, orden `copies`). Está en `Terms` de build_nosusytop y la heredan build_deep, build_color, build_tie6 y build_few2. Cambia los términos de tres campos t; la columna de masas son parejas que pesan con un solo escalar.

| | Términos t · t · t antes | Con las copias | Masas en los vacíos publicados | Quarks y leptones pesados por Higgs |
|---|---|---|---|---|
| D17 | 74 | 50 | iguales (23 escalares) | iguales |
| D18 | 100 | 78 | iguales (51 vacíos) | iguales |

- La última columna está mirada con todos los escalares neutros encendidos, y cuenta qué Higgs acoplan sin escribir el signo ε: es una cota superior.
- Solo cambia un número: en D18, con *todos* los escalares neutros encendidos, pesan 10 parejas (6) en vez de 12. Ese caso no es ninguno de los vacíos publicados.
- Las distancias entre fuerzas de build-tie6 y build-few2 usan también masas con más escalares. Sus órdenes no miran las copias, así que son cotas inferiores. *No las he rehecho.*
- En D17 la distancia aumenta al bajar las partículas débiles de un escalar, y esas cuentas no cambian. En ningún caso la regla añade masas. No espero que junte las fuerzas, pero eso es un argumento, no un cálculo.
- build_phase3.py fija la regla antigua para su columna «antes». Su salida sale idéntica a la guardada.

## 3. Límites

- Coeficientes reales: supuesto más allá de los tres campos.
- El caso de las permutaciones está cerrado para *un* triplete, o varios en direcciones de una misma familia real. Con varios tripletes en direcciones distintas de la misma traslación, y términos de seis campos, no lo he demostrado.
- La identificación del giro de un plano con diag(1, 1, w) sale de su acción sobre las 9 traslaciones. No he escrito los operadores de vértice.
- No trato fases que lleguen por estados pesados, por el tamaño de un toro o por la ruptura de la supersimetría.
- D16, N138, N759 y las demás cuerdas no están rehechas con la regla de las copias.
- No se ha pasado ningún test, ni Lean, ni CI.

## 4. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17767 | Two-term equations F = 0 with real coefficients: the odd-order part of the phases is always a symmetry of the equations, so a phase of a third is never forced | symbolic |
| R17768 | Such a third is either an exact symmetry of the string, and J equals that of the solution without it, or an allowed product moves it | symbolic; size of the shift not estimated |
| R17769 | Three products sharing fields with a+b = b+c = c+a = 0 all vanish: conflicting signs give zero, not a phase | symbolic |
| R17780 | At the E6 point of the right side a third of a turn of one plane alone is a Weyl element of E6 that commutes with t and w and leaves E6*/E6 alone: an exact R-type symmetry | symbolic, checked numerically |
| R17781 | On the three copies that turn acts as diag(1,1,w): with it the twelve directions fixed by Delta(27) form two families, both with a real member, so geometrical CP violation with one triplet is removable there | numerical |
| R17782 | Three-term equations with real coefficients give physical phases that move with the sizes; the exact third needs equal sizes | symbolic |
| R17783 | With the rule of the copies the one-scalar masses of D17 (23 scalars) and D18 (51 stored vacua) and the first-order quark and lepton masses do not change; t t t mass terms go from 74 to 50 and from 100 to 78 | numerical |

R17784 a R17789 quedan libres.

## 5. Siguiente paso exacto

*Un sistema pequeño de tres términos con los tamaños que da la cuerda, no escogidos.* En el punto E6 los acoplos de tres campos salen de una red sin tamaño libre, así que su valor se puede calcular. A mano: escribir los de un solo grupo de campos neutros de clase 0 y ver si alguna ecuación F tiene tres productos. Si todas tienen dos o menos, la fase no nace a tres campos y el camino se cierra también ahí.

**Mapa**

| Modelo o idea | Estado | Razón |
|---|---|---|
| Fase de los quarks por tercios exactos de F = 0 | *cerrada* en el punto E6 | es simetría exacta o no está protegida |
| Fase de los quarks por tres o más términos | abierta | da fases físicas, pero hacen falta tamaños calculados |
| D17 | sin cambios | ninguna masa publicada cae con las copias |
| D18 | sin cambios | igual en sus 51 vacíos |
