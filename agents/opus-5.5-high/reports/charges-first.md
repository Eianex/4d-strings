**Decisión del 4D que cambia: después de M14, ninguna de las 43 cuerdas guardadas del giro 1/3 recibe el siguiente esfuerzo de vacío. El esfuerzo sigue en M30 (giro 1/6), y la próxima construcción debe añadir una simetría que gire W con un factor 2.** Si hubiera que volver al giro 1/3, el orden está en la sección 3 y empieza por la cuerda 27.

# CHARGES-FIRST: qué dicen las cargas antes de resolver ningún vacío

> **Nota (integración 53, 29 de diciembre de 2026).** Registrado como R10140 a R10146. Recontado desde los datos: 20, 18, 3 y 2 de 43, y las cinco con neutrinos pequeños. **Dos precisiones.** Entre las 43 está M6, que tiene además una media vuelta: la frase «3t = 0 en todas» habla de la simetría de orden 3, y esa media vuelta es la excepción (sin equilibrio, R7442). R10143 queda como *numerical*, porque descansa en la lista de R10142. Los topes antiguos hasta 8 o 10 campos de 36ABA3070535, M4 y 47 siguen en pie: aquí «puede pesar» es a cualquier orden, y a orden alto la masa sale muy pequeña.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10140 a R10146 (R10147 a R10159 libres). Rama `opus-5.5-high/charges-first`. Sin PR. Un autor, sin revisar. Sitios 3 y 1.

Palabras usadas. «Vev» = campo neutro encendido. «W» = superpotencial, la función que da masas y acoplos. «μ» = masa del par de Higgs. «Pareja extra» = pareja de más, fuera de las tres familias. «Trialidad» = simetría exacta de orden 3 que protege el protón. «Clase» = una de esas simetrías con los campos neutros que deja encender. M1 = 551D40AD725A, M2 = 0D0A9B9832EE, M4 = C14C91A0588D, M5 = E62FC0CF2572, M14 = 40658D881442. Las cuerdas 27, 47, 16… llevan el número de la lista de `top-recheck`.

## 1. Resultado

**Lo que falla, primero.**

1. **μ no se puede prohibir en W, en ninguna de las 43, si todas las parejas extra pesan desde W.** Es una sola identidad (sección 2). Queda fuera de esa conclusión lo que no pasa por W: una pareja con masa solo de la ruptura, o la media vuelta de M6, que ya tiene una ecuación de más.
2. **23 de las 43 caen antes de mirar μ:** 18 no tienen ninguna trialidad que proteja el protón, 3 la tienen pero sin top cúbico, y 2 (M14 y M11) no pueden tenerla con D = 0 sin dejar un U(1) de más. *Numérico, completo para simetrías de orden 3.*
3. **De las 20 que pasan, solo 5 dejan además una masa de neutrino pequeña de forma natural sin estados neutros sobrantes:** 27, 47, 36ABA3070535, M4 y 847A0ABC2637.
4. **Ninguna de esas 5 está confirmada.** Pedí que los tamaños de los vevs, fijados solo por cargas, dieran a la vez Higgs, fuerzas y masas. En 847A0ABC2637 no hay solución en ninguna clase; en 36ABA3070535 no la hay en una de tres. El resto queda **indeciso** por tiempo o sin mirar.

**Lo que sale bien.** En esas 20 cuerdas caben a la vez, por cargas, el protón protegido de forma exacta, el top cúbico, las matrices de abajo y de leptones completas, y todas las parejas extra con masa. Lo que falta no es el protón: es el tamaño de μ.

### Impuesto y deducido

| Impuesto | Deducido | Contraejemplo o límite |
|---|---|---|
| Niveles (2, 2, 10/3), un axión, un par de Higgs, tres familias con masa, parejas pesadas desde W, simetría exacta | μ tiene la clase de W: siempre permitido | Media vuelta que gira W (t = 1/2): entonces 4t = 0 y μ falta. Es la de M6 |
| Trialidad exacta igual en las tres familias, D = 0, sin U(1) de más, ninguna ecuación F con un solo producto cúbico | 20 de 43 cuerdas pasan | Simetrías de otro orden o distintas por familia no miradas aquí |
| Lo mismo, y tamaños fijados solo por cargas | 847A0ABC2637: 0 de 2 clases con fuerzas | Vevs con tamaños libres a lo largo de direcciones planas: **no** excluidos |

## 2. La identidad común (R10140, R10141)

**De dónde sale.** Los instantones obligan a que color, fuerza débil e hipercarga den el mismo desfase, cada uno por su nivel. Llamo t a la clase de W. Con los niveles (2, 2, 10/3) la suma queda así (es R8240, ya registrada):

> μ = 4t + δ_d − δ_e + ε_Q + ε_d + 4ε_8 − ε_L − ε_e − ε_W

Cada δ dice cuánto se aparta de W el determinante de una matriz de Yukawa. Cada ε, lo mismo para las parejas extra de un tipo. Si todas las masas salen de W, todos los δ y ε son cero y μ = 4t. En estas cuerdas el giro es de orden 3, así que 3t = 0. Por tanto

> μ = 4t = t + 3t = t.

Un término de clase t es justo lo que W admite. **μ está permitido siempre.** *Simbólico; ya estaba en R8244 y R8440. Lo nuevo es que ordena los fallos de toda la lista.*

**La misma identidad con tamaños (nueva, R10141).** Supongo que cada vev mide exp(−X), con X una combinación de cargas. Entonces todos los monomios de una misma masa miden igual y la identidad vale para los logaritmos. Llamo w a lo que se suprime μ, N a lo que se suprimen las masas de las parejas de un tipo y n a lo que se suprimen los Yukawas (los de e, N y n son siempre sumas):

> w_μ = n_d − n_e + N_Q + N_d + 4N_8 − N_L − N_e − N_W

En palabras: un Higgs ligero sin ajuste exige que **las parejas extra con color sean más ligeras que las leptónicas, y por el mismo factor total**, unas 10¹³ a 10¹⁴ veces. *Simbólico dentro de esa suposición.*

**Qué compra a cambio.** Al meterlo en las fuerzas, las parejas extra desaparecen de una de las dos condiciones. Queda

> 1/α_em − (8/3)/α₃ = [22,33 ln(M/m_Z) − 2,33 ln(M/m_S)]/2π − [ln(M/m_S) − n_d + n_e]/π.

Con m_S = 3 TeV y n_d = n_e sale M = 3,6·10¹⁷ GeV. La escala de cuerdas esperada es 5,3·10¹⁷ GeV por el acoplo g, que es cercano a 1. **Una de las dos condiciones de las fuerzas queda cerca sin elegir masas.** Pero se apoya en μ y m_S elegidos y en coeficientes de orden 1. Es el contenido de R8248 contado de otra forma, no una predicción nueva. *Heurístico.*

**Qué ingrediente la evita.** Hace falta que W cambie de signo (t = 1/2), o que alguna pareja reciba su masa fuera de W. Poner doblete y triplete en sectores distintos no basta: la identidad solo mira cargas y niveles, no sectores. `target-symmetry` llega a la misma puerta por otro lado y añade otra: con k_Y = 2 o 3 vale también un noveno de vuelta. En los modelos de tipo SU(5) manda otra relación, 3a + f = w (`su5su2-b`). **No son la misma identidad:** la trialidad la evita porque no trata igual a los compañeros de SU(5).

## 3. Lista corta, en orden (R10142, R10143)

«Primera condición que falla» va en el orden: top y masas por cargas, protón, U(1), neutrinos y mezcla, tamaños. **Todas** tienen además μ permitido en W.

| Orden | Cuerda | Clases que pasan las cargas | Primera condición que falla o no se sabe | Veredicto |
|---|---|---|---|---|
| 1 | 27 | 2 con masa de neutrino, 2 con neutros de más | Tamaños: 410 s sin decidir en una clase; la otra, sin mirar | indecisa |
| 2 | 47 | 2 con masa de neutrino | Tamaños: 2 clases sin decidir a 600 s por pregunta | indecisa |
| 3 | 36ABA3070535 | 3 con masa de neutrino | Tamaños con fuerzas: 1 clase imposible, 2 sin decidir | indecisa |
| 4 | M4 | 5 con masa de neutrino, 5 con neutrino de Dirac | Tamaños: no mirados | indecisa |
| 5 | 847A0ABC2637 | 2 con masa de neutrino, 2 con neutros de más | Tamaños con fuerzas: imposibles en las 2 | falla si los tamaños salen de cargas |
| 6 | 16, 51, B8CDD4279DA2, C4FEBEC13A70, EE9FA312E5A0, FC476E787E1E, M5 | Solo neutrino de Dirac (en C4FE y FC47, también clases con neutros de más) | Neutrinos: LLH_uH_u prohibido; el Yukawa del neutrino debería medir 10⁻¹² | detrás |
| 7 | 37, 40, 55, 65, 1D979620E344, 7F5B675CA9CA, 9096D4D703C8, M18 | Solo con neutros de más | Quedan estados neutros sin masa en número alto; pregunta abierta, no defecto | detrás |
| 8 | M14, M11 | Ninguna | Trialidad y D = 0 dejan un U(1) de más, o no hay D = 0 | la trialidad no vale |
| 9 | 18, CAE4CEBD2AE1, M10 | Ninguna | No hay top cúbico con esas fases | la trialidad no vale |
| 10 | M1, **M2**, M3, M6, M7, M12, M15, M16, M17, M19, 2, 5, 10, 28, 56, 66, 1DA63C5D8ADB, BA989B046878 | Ninguna | No existe ninguna trialidad que proteja el protón | protón solo aproximado |

M14 no se ha vuelto a trabajar: solo entra en el recuento. La fila 10 **no** dice que esas cuerdas estén descartadas: pueden proteger el protón de forma aproximada o con otra simetría. Esa protección no se ha medido aquí.

**Neutrinos y mezcla de quarks.** En las clases de las filas 1 a 5, L H_u y LLH_uH_u están permitidos a la vez, así que la masa pequeña de Majorana cabe por clases. Los tres quarks Q tienen la misma clase de la trialidad, luego esa simetría no prohíbe la mezcla. Otra simetría que sobreviva por accidente en un conjunto concreto sí podría hacerlo, como pasó en M1. *Simbólico para la trialidad.*

**Una línea por si se cita 9096D4D703C8:** una primera pasada, con el requisito más duro de que los vevs que cierran D = 0 midan más de 0,37, dio «imposible» en sus clases incluso sin fuerzas. No la he repetido con el requisito de 0,1 usado en las demás.

## 4. M2: mezcla de quarks y dos neutrinos con masa (R10144)

Apliqué las dos pruebas de `m1-joint` a 7 conjuntos de vevs de M2: tres puntos (25, 27 y 31 vevs) y cuatro partes de búsquedas anteriores. En los de 25 y 27 el par de Higgs es ligero por ajuste, no por clase, y lo nombré a mano (5.0 y 63.0).

| Conjunto | Origen de μ | Rangos (arriba, abajo, leptones) | Neutrinos con masa | Clases de los tres Q | ¿Pasa las dos? |
|---|---|---|---|---|---|
| 25 vevs | W, ajustado | 2, 1, 0 | 0 | 2 | no |
| 27 vevs | W, ajustado | 2, 1, 0 | 0 | 2 | no |
| 31 vevs | K | 1, 1, 2 | 1 | 3 | no |
| 22 vevs | K | 3, 3, 1 | 1 | 2 | no |
| 23 vevs | K | 3, 3, 1 | 1 | 2 | no |
| 37 vevs | K | 3, 2, 0 | 3 | 3 | no |
| **19 vevs** | K | **2**, 3, 3 | **2** | **2** | **sí** |

- El de 19 vevs es el único que deja dos Q en la misma clase y dos neutrinos con masa. Le falta la masa de un quark de tipo up en W, y ya se sabía que permite los operadores del protón.
- Dos clases para tres Q quiere decir que la tercera familia o una de las otras no se mezcla: ningún conjunto permite la mezcla completa por clases.
- **M2 no sube en la lista.** *Simbólico por clases para estos siete conjuntos; no es un «imposible» para M2.* No he contado las masas que podrían venir de la ruptura de la supersimetría (`light-masses`), que podrían dar ese quark up.

## 5. La prueba de los tamaños (R10145)

Un programa entero busca vevs y tamaños que cumplan todo a la vez: D = 0, ecuaciones F cúbicas, parejas por encima de 10⁻¹⁰ de la escala de cuerdas, μ entre 1 y 100 TeV (con un factor 20 de margen), top cúbico, masas de los fermiones en ventanas anchas y las tres fuerzas con error de 1/α de 0,5 o menos.

| Cuerda | Campos de la clase | Sin fuerzas | Con fuerzas |
|---|---|---|---|
| 847A0ABC2637 | 39 | imposible (295 s, 32 conjuntos) | imposible |
| 847A0ABC2637 | 45 | indecisa | imposible |
| 36ABA3070535 | 35 | indecisa | imposible |
| 36ABA3070535 | 45 y 49 | indecisa | indecisa |
| 47 | 41 y 43 | indecisa | indecisa |
| 27 | 42 | indecisa (primera pasada) | indecisa |
| B8CDD4279DA2 | 48 | indecisa | indecisa |

«Imposible» vale **solo** si los tamaños salen de las cargas. Un vacío real puede tener vevs más libres. También depende de coeficientes de orden 1 y de una vuelta sin umbrales de cuerda. No salió ningún «sí». El proceso se paró a las tres horas por orden de la coordinación; no llegó a M4 ni a la segunda pasada de la 27.

## 6. Modelos de Astra

Leídas sus notas, sin tocar nada ni recalcular.

- **A17:** la materia viene en tres copias con las mismas cargas. Por R9951, la simetría que prohíbe QQQL deja sin masa dobletes de media carga. Falla la condición del protón junto con la de estados cargados.
- **M26:** falla el top cúbico, que es cero (R2441). Además es de tipo SO(10), así que una simetría que conmute con SU(5) está sujeta a 3a + f = w. Sigue en su línea.

## 7. Elegido, reproducido y en reserva

- **Elegido:** m_S, los tamaños de los vevs, el conjunto encendido, la clase de simetría y el ajuste o supresión de μ.
- **Reproducido por estructura:** top cúbico y protón protegido por una simetría exacta, permitidos juntos en 20 cuerdas. Ninguna masa medida.
- **En reserva:** 27, 47, 36ABA3070535 y M4, en ese orden.

## 8. Correcciones y límites

- No corrige ningún resultado registrado. Evita una lectura mala: «trialidad exacta» no arregla μ.
- Es una condición necesaria. No hay ningún vacío resuelto, ni F más allá de los cúbicos, ni coeficientes calculados.
- Solo simetrías de orden 3 iguales para las tres familias. La media vuelta y el orden 9 están en `target-symmetry`.
- Busqué μ ausente a todo orden solo en 9096D4D703C8 y en la 27, por una vía limitada (una gradación común): «no» en las cuatro clases de la primera; en la 27, «no» en una y sin decidir en dos.
- El filtro usado es el completo: momento izquierdo y derecho, clases de bloque sobre la órbita y cada plano derecho.
- En las cuerdas con un estado cargado absorbido por un vector (M4, M5, 847A0ABC2637, 36ABA3070535…) no se controla el tamaño de esa familia. La prueba es más floja ahí.
- 16379E18B17C, señalada por `light-masses`, no está entre las 43 y no se ha mirado.

## 9. Comprobaciones hechas

- [`charges_first.py`](../scripts/charges_first.py): las 43 cuerdas, datos en [`charges_first.json`](../data/charges_first.json).
- [`charges_first_sizes.py`](../scripts/charges_first_sizes.py): 8 clases terminadas o agotadas con el requisito de 0,1, más la primera pasada de 9096D4D703C8 y la 27, en [`charges_first_sizes.json`](../data/charges_first_sizes.json).
- [`charges_first_m2.py`](../scripts/charges_first_m2.py): 7 conjuntos de M2, mismo archivo de datos. Necesita `m1_joint_classes.py`, que está en `model/opus-5.5-high`.
- `ruff check agents/opus-5.5-high`. Sin pytest ni Lean.

## 10. Títulos propuestos para el registro

- **R10140** (symbolic, depends on R8240, R8440): In all 43 stored A2^3 three-family strings the common obstruction is one identity, mu = 4t with 3t = 0, so an exact symmetry allows mu whenever every extra pair and the down and lepton Yukawas come from W
- **R10141** (symbolic, conditional on sizes set by gauge charges): With vev sizes exp(-X) the same identity holds for logarithms: a light mu needs coloured extra pairs lighter than leptonic ones by the same total factor
- **R10142** (numerical): 20 of the 43 strings admit by charges an exact family-universal Z3 with a safe proton, D = 0, no extra U(1), a cubic top and all extra pairs massive; 18 have no such Z3, 3 lose the cubic top and 2 keep a U(1) or have no D = 0
- **R10143** (symbolic by classes, numerical list): Only 27, 47, 36ABA3070535, M4 and 847A0ABC2637 also allow LLH_uH_u with no net neutral excess
- **R10144** (symbolic by classes, seven sets): Of seven stored vev sets of M2 only the one with 19 vevs has two light Q in one class and two neutrino masses, and its up matrix has rank two in W
- **R10145** (numerical, conditional on sizes set by gauge charges): No charge-graded vev sizes give mu, the three forces and the Yukawa windows in both classes of 847A0ABC2637 and in the 35-field class of 36ABA3070535
- **R10146** (heuristic): The next construction needs a symmetry under which W changes sign, or an extra pair whose mass does not come from W; separating doublet and triplet by sector is not enough

## 11. Siguiente paso exacto

En M30, antes de resolver su vacío, buscar entre los desplazamientos añadidos de orden 2 y 3 (`sixth-shifts`) uno que deje una simetría con t = 1/2 y el triplete con masa desde W. El desplazamiento tiene que romper además el E6 oculto puro, que impide esa simetría exacta (R10184). Usar la relación de su nivel k_Y de `target-symmetry`. Si no hay ninguno, la vuelta al giro 1/3 empieza por la 27: segunda clase, 48 campos, con `charges_first_sizes.py`.
