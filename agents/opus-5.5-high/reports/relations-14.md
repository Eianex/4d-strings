# Ninguna simetría residual de la cuerda puede fijar las masas de los quarks: la que gira las copias borra la mezcla, y la que no la borra no dice nada de ellas

> **Nota (integración 48, 29 de diciembre de 2026).** Registrado como R9760 a R9766. Repetidas las 6 pruebas dirigidas: pasan. R9760 entra como *numerical*, un escalón por debajo. Las 13 cuerdas de la sección 6 son 16 (R9896).

Tarea `relations-14`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9760 a R9766, solo propuestas (R9767 a R9779 libres). Un autor, sin revisar. Declaración previa en el commit 5a00523f, anterior a cualquier búsqueda, masa o mezcla (copiada al final). Continúa [relations-13.md](relations-13.md). a 17 = A5⁴D4 a 17, k_Y = 11/3.

| Impuesto | Deducido | Contraejemplo que lo tumbaría, y si se buscó |
|---|---|---|
| Giro derecho (1/3, 1/3, 1/3), punto E6, sin giro izquierdo | El grupo que gira las copias tiene 648 elementos en los planos. Es exacto a todo orden de perturbación | Un acoplo que no lo respete. Comprobados los tres tensores de 3 y 4 campos |
| Lo mismo, 276 cuerdas | Sus anomalías con las fuerzas simples coinciden siempre; en a 17 son **cero** | Una cuerda con anomalías distintas. Buscada en las 276: ninguna |
| Un vacío que conserva H; H_u y H_d ligeros son un estado cada uno; los tres quarks de cada tipo tienen masas distintas | Si H gira las tres Q, **V tiene al menos cuatro ceros exactos**. Si no las gira, no fija nada de los quarks | Un H que gire Q y deje las nueve entradas de V. Imposible: demostración corta, y miradas las 20 clases |
| a 17, D = 0, tres familias de u y d, un solo par de Higgs | **Ningún H deja como única elección el tamaño de los vevs.** No hay punto fijo aislado | Un soporte que pase la cuenta. Búsqueda completa: ninguno |
| Residuos distintos arriba y abajo | 34 matrices \|V\| posibles; el menor elemento no nulo es **0,110** | Una con V_us y V_cb medidos. Ninguna |

**D = 4, el giro, tres familias y un Higgs ligero están impuestos.**

# Resultado

**Es un «no», y es más general que la pregunta.** No depende de a 17 ni de coeficientes.

1. **No hay lista de ternas predichas.** El encargo pedía puntos fijos con (y_t/g, m_c/m_t, V_cb) como números. No existe ninguno en a 17 con tres familias y un Higgs, así que no he calculado ninguna terna. Aciertos: 0 de 0.
2. **Aunque existieran, fallarían.** Un H que gire las Q da V_cb = 0 o 1, o deja solo una entrada libre y las otras dos nulas. Los quarks medidos no tienen ningún cero.
3. **Lo único compatible con los datos es que toda simetría residual actúe igual sobre las tres familias.** Entonces no puede relacionar sus masas.

Queda la versión aproximada: una simetría que casi se conserva. Ahí los ceros pasan a ser pequeños, pero su tamaño vuelve a ser un vev elegido.

## 1. Los símbolos

- *Plano* y *punto*: estados sin girar y girados. Los dos vienen en tres copias.
- Q: doblete de quarks izquierdos. En esta clase las tres Q son siempre las tres copias de un solo estado de los planos.
- H: *simetría residual*. Giros de las copias, cada uno con el giro de gauge que haga falta, que dejan quieto todo el vacío.
- V: matriz de mezcla de los quarks. V_us = 0,225, V_cb = 0,042, V_ub = 0,0037.

## 2. El grupo

**Qué es.** La parte derecha de la cuerda en el punto E6 es una red de seis dimensiones, o de tres números complejos. Los giros de esa red que conmutan con el tercio de vuelta son 648. *Numérico, construidos con las 72 raíces; coincide con el que sale de los tensores.*

**Por qué es exacto.** Los 648 dejan fijas las dos clases de la red derecha (E6*/E6). Por eso se pueden aplicar solo a la derecha, sin tocar la izquierda. Giran a la vez cada coordenada y su fermión, así que conservan la supercorriente. Son simetrías de toda la teoría de la superficie, y por tanto de todas las amplitudes, a todo orden. *Symbolic.*

**Cómo actúa.**

- En los planos, como matrices 3 × 3. W se multiplica por el determinante, que vale 1 o una raíz cúbica de 1. **Dos tercios del grupo son simetrías R.**
- En los puntos, proyectivamente. Contando planos y puntos hay 52 488 elementos.
- 81 de ellos no mueven los planos: son traslaciones de la parte derecha, más la regla «el número de puntos es múltiplo de tres».
- Añadiendo la conjugación compleja y cambiando el signo de la red izquierda sale además una simetría de tipo CP, también exacta. *Symbolic; comprobado que la conjugación conserva las raíces.*

**¿Es de gauge? ¿Tiene anomalía?** Para un giro g y una fuerza simple G la fase anómala es (arg det g / 2) · b′, con b′ = 2h − Σ 2T, sumando sobre las ternas de copias. Coinciden si los b′ son iguales módulo 6, y se anulan si son múltiplos de 6.

| | b′ |
|---|---|
| a 17: tres SU(2), tres SU(3), SO(8) | −12, −6, +12: **anomalía cero** |
| 276 cuerdas de la clase | iguales módulo 6 en las 276; cero en 91 |

En las otras 185 un solo axión puede cancelarla, y entonces los efectos no perturbativos la rompen un poco. *Numérico.* No he calculado las anomalías con la gravedad ni con los U(1).

**Subgrupos.** Olvidando la fase común quedan 216 elementos y **20 clases** de subgrupos, no las 17 que ponía la declaración: mi programa se saltaba algunos. La predicción por tipos no cambia.

| cómo parte las tres Q | órdenes | consecuencia exacta |
|---|---|---|
| no actúa | 1 | ninguna |
| dos iguales + 1 | 2, 3 | una fila y una columna de V triviales: cuatro ceros |
| tres distintas | 3, 3, 4, 6, 9 | V es una permutación: seis ceros |
| pareja + 1 | 6, 8, 18, 24 | dos quarks u con la misma masa, y dos d también |
| terna | 9, 9, 18, 27, 36, 54, 72, 216 | tres masas iguales |

## 3. El teorema

**Enunciado.** Sea H una simetría residual exacta. Si el Higgs ligero de cada tipo es un solo estado y V no tiene ceros ni hay quarks de igual tipo con la misma masa, H multiplica las tres Q por la misma fase.

**Prueba.** H actúa sobre las tres Q con una matriz ρ, **la misma arriba y abajo**, porque u_L y d_L van juntos en Q. El Higgs solo recibe una fase. Entonces Y_u Y_u† e Y_d Y_d† conmutan con ρ. Si ρ no es una fase común, sus subespacios separan los quarks, los mismos para u y para d, y V queda partida en bloques. Los términos cinéticos y las correcciones de lazo también conmutan con ρ. ∎

- **No es nuestro.** El núcleo es el teorema de Low y Volkas ([hep-ph/0305243](https://arxiv.org/abs/hep-ph/0305243), leído el resumen). Lo que añade la clase es que Q es siempre la terna de planos y que el grupo es este, sin elegirlo.
- **Vale en todas las cuerdas de la clase** con tres familias exactas (R9551: ninguna tiene Q de más).
- **Corolario.** Si además las tres masas de cada tipo no son cero, H también da una fase común a los u y a los d. No puede distinguir familias ni relacionar masas.
- **CP.** Si el vacío conserva una simetría de tipo CP, no hay violación de CP en los quarks. Se mide que sí la hay, luego el vacío debe romperla.
- *Symbolic. Comprobado además con matrices al azar promediadas sobre cada una de las 19 clases no triviales.*

## 4. a 17: no hay punto fijo aislado

**La cuenta.** Multiplicar un multiplete neutro por un número conmuta con cualquier H y con las fuerzas ocultas. Por eso el conjunto fijo de H contiene siempre esas 22 escalas, menos las que deshace un giro de gauge. Pido que quede una como mucho (el tamaño). Además exijo D = 0 y rangos 6, 6 y 17 en las masas de u, d y dobletes.

**Resultado.** Partiendo de los 44 soportes mínimos que dan masa a los u y d sobrantes, 329 162 casos: **ninguno sirve**. *Numérico; ramificación completa, con rangos en un punto genérico y programas lineales.* No usa F = 0 y no depende de H, así que cubre todos los subgrupos a la vez.

Hay además una razón a mano cuando H no gira las Q: hace falta algún vev de plano para dar masa a los d sobrantes, y ese vev puede girarse en sus tres copias sin que H lo note.

**Lo que no he podido cerrar.** La declaración decía algo más amplio: vacíos aislados por F = 0, con simetría o sin ella. Con términos de 3 y 4 campos sobreviven 11 escalas y no 22. Esa cuenta **no decide**: encontré nueve soportes que la pasan, en la segunda de 46 clases, y paré ahí. Que la pasen no quiere decir que sean vacíos. En los dos vacíos conocidos quedan 55 direcciones complejas sin masa.

## 5. Residuos distintos arriba y abajo

Si los acoplos de los u conservan un subgrupo y los de los d otro, V sale como número. En una sola cuerda esto solo puede ser aproximado: el vacío es único y el teorema manda. *Numérico, lista completa.*

- 91 bases posibles, 8281 parejas, **34 matrices |V|** distintas.
- **Aciertos: 0. Corregibles: 0.** La más próxima tras la identidad falla en 0,23; la identidad, en 0,225.
- El menor elemento no nulo es 0,110. V_cb = 0,042 y V_ub = 0,0037 **solo pueden venir de un cero corregido**.
- Aparecen 0,228 y 0,230, cerca de V_us. Son 2 de unos 60 valores, y el resto de sus matrices falla por 0,4. No cuenta.
- Si cada lado fija una sola dirección, el único elemento determinado vale 0, 0,5, 0,577, 0,707 o 1.

Esto vale para este grupo venga de la cuerda que venga.

## 6. Otras cuerdas con el mismo grupo

Las 276 tienen el mismo grupo, porque depende solo de la parte derecha. De las 222 hipercargas con cargas enteras o confinables, 42 pueden juntar las fuerzas, en 13 cuerdas (cuentas de R9551 y siguientes, a un lazo):

| k_Y | 1/α máximo | cuerdas |
|---|---:|---|
| 8/3 | 8 | A5⁴D4 b 10; A7²D5² a 58, b 55 |
| 11/3 | 5 | A5⁴D4 b 10, b 13, c 28, c 36, c 39, **c 45 (M25)**; A7²D5² a 58, b 55 |
| 14/3 | 3 o menos | A5⁴D4 a 9, c 34; A7²D5² a 66, b 38, c 5 |

El teorema vale en las 13. Cambiar de cuerda no reabre esta vía. La búsqueda de la sección 4, en cambio, es solo de a 17.

## 7. Qué cambia para el objetivo

- La vía «una simetría de la cuerda fija las masas de los quarks» queda **cerrada en toda la clase** como afirmación exacta.
- Un orden cero razonable sí existe: H de orden 2 o 3 deja V_cb = V_ub = 0 y V_us libre, parecido a lo medido. Pero los tres números dependerían entonces de cuánto se rompe H.
- Para tener una relación hace falta otra cosa que fije los tamaños: un potencial calculado, no una simetría.

## 8. Límites

- El teorema supone un solo doblete ligero de cada tipo. Con varios pares que formen una pareja o terna de H no se aplica. En a 17 no se ha mirado.
- H debe conservarse también al romper la supersimetría.
- Exacto quiere decir a todo orden de perturbación. Fuera de ella solo tengo la prueba de las anomalías con las fuerzas simples.
- Los rangos de la sección 4 usan masas con uno y dos vevs. Un término con cuatro o más podría subir un rango.
- La búsqueda es en doble precisión, con umbral 10⁻⁷ en matrices de números pequeños.
- No declarado: el uso de las 22 escalas, elegido cuando la cuenta de 11 resultó no decidir. La nota de CP también es posterior.
- Datos y fuerzas de a 17: siguen sin juntarse. El resultado es sobre el mecanismo.

**Elegidos frente a reproducidos:** ninguno y ninguno.

## 9. Títulos propuestos

| ID | estado | título |
|---|---|---|
| R9760 | symbolic + numerical | *Right turn (1/3,1/3,1/3) at the E6 point: the turns of the three copies form a group of order 648 on the planes (52488 with the points, 81 trivial on the planes), an exact symmetry of the worldsheet theory; two thirds of them are R-symmetries* |
| R9761 | numerical | *Its mixed anomalies with all simple gauge factors agree in the 276 strings of the class (b' equal modulo 6) and vanish in 91 of them, a 17 included; gravitational and U(1) anomalies not computed* |
| R9762 | symbolic | *In that class, with one light doublet of each kind and no equal quark masses, an exact residual symmetry that turns the three Q gives at least four zeros in the quark mixing matrix; compatible with the data only if it acts on every quark kind as a common phase (20 classes of subgroups; core known, hep-ph/0305243)* |
| R9763 | symbolic | *In that class a residual CP-type symmetry of the vacuum forbids CP violation in the quark mixing* |
| R9764 | numerical | *A5^4 D4 a 17: no residual symmetry has a fixed set with only the size of the vevs left free and D = 0, three families of u and d and one light Higgs pair (complete search by supports; F = 0 not needed)* |
| R9765 | numerical | *Same string: with F = 0 of three and four fields 11 scalings of the multiplets survive, 8 of them gauge; the count alone does not exclude isolated vacua* |
| R9766 | numerical | *Different subgroups of the group of order 648 for up and down quarks give 34 mixing matrices; the least non-zero element is 0.110, none has V_us within 10 % and V_cb within 20 %* |

R9762 y R9763 dependen de R9760; R9762, también de R9551; R9764 y R9765, de R9743.

## 10. Mapa

- «Un punto fijo de la simetría de las copias predice y_t/g, m_c/m_t y V_cb»: **descartado** en toda la clase, por el teorema.
- «Restos distintos arriba y abajo dan la mezcla»: **descartado** para este grupo, a orden cero.
- Simetría residual aproximada (orden 2 o 3, V_us libre): **en reserva**; no da números sin un potencial.
- A5⁴D4 a 17: **apartado**, sin cambio. M25: **en reserva**, sin cambio.

## 11. Siguiente paso exacto

Dejar las simetrías y preguntar por el **potencial que fija los tamaños**. En esta clase hay algo calculable sin sorteos: 185 cuerdas tienen anomalía común no nula y muchas un U(1) anómalo, que sí fija un tamaño. La pregunta: en una de las 13 cuerdas de la sección 6, ¿cuántas direcciones quedan después de F, D y el U(1) anómalo, y cuántas levanta el primer término permitido de seis campos? Si quedan decenas, como las 55 de a 17, las relaciones de masas a nivel árbol se cierran también por la cuenta.

## 12. Qué se ejecutó

En `scripts/`, con `PYTHONPATH=.:../../../src`:

```
python relations14_group.py                                       # sección 2, 20 s
python asym_planes_scan.py scan2.json 5.7 2                       # 5 min
python relations14_anomaly.py scan2.json                          # las 276, 1 min
python relations14_isolated.py out.json                           # sección 4, 43 min
python relations14_mixing.py ../data/relations14_mixing.json      # sección 5, 30 s
python -m pytest -c /dev/null --rootdir . relations14_test.py     # 6 pruebas, pasan
```

Datos: [relations14_isolated.json](../data/relations14_isolated.json) (con los nueve soportes que la cuenta de 11 no excluye), [relations14_mixing.json](../data/relations14_mixing.json). `ruff check agents/opus-5.5-high` pasa. No ejecuté la batería general ni Lean. La tabla de fuerzas de la sección 6 es de asym-planes-2, no repetida.

## 13. Declaración previa, tal como se subió

(El «17» de clases es el error corregido en la sección 2.)

**Qué es una simetría residual H.** Un conjunto de giros de las copias, cada uno acompañado del giro de gauge que haga falta, que deja quieto **todo** el vacío. Q viene de los planos y de una sola clase de carga; hay un solo par ligero de Higgs.

**Candidatos: 17 clases de H, por cómo parten las tres Q.** Lo que espero antes de calcular, por simetría sola (Y Y† conmuta con H, arriba y abajo a la vez):

| cómo parte las Q | clases (orden) | y_t/g | m_c/m_t | V_cb |
|---|---|---|---|---|
| triplete | 9, 9, 18, 27, 36, 54, 216 | — | 1 | sin sentido |
| pareja + 1 | 6, 18, 24 | — | 1, o m_u = m_c | sin sentido o 0 o 1 |
| tres distintas | 3, 3, 4, 6 | no fijado por H | no fijado por H | 0 o 1 |
| dos iguales + 1 | 2, 3 | no fijado | no fijado | 0, 1, o libre con V_us = V_ub = 0 |
| no actúa sobre Q | 1 | no fijado | no fijado | no fijado |

Si esto se confirma ninguna de las 16 clases no triviales puede dar los datos, y se dirá así. La expectativa es, por tanto, **negativa**.

**D1. Puntos aislados.** ¿Tiene a 17 algún vacío (F = 0 con 3 y 4 campos, D = 0) aislado salvo gauge y como mucho una escala, con rangos de masas que dejen tres familias de u y de d y un solo par de Higgs? Búsqueda por soportes, sin sorteos de puntos. Si no hay, lo que se ha buscado no existe en a 17 y no se calcula ninguna terna.

**D2. Observables.** Para cada superviviente de D1, una sola evaluación de (y_t/g, m_c/m_t, V_cb) a nivel árbol en la escala de la cuerda. Intervalos a escala alta, los de relations-13: y_t/g entre 0,4 y 0,78; m_c/m_t entre 0,0025 y 0,0036; V_cb entre 0,040 y 0,048. Acierta si caen los tres; se divide por el número de supervivientes.

**D3. Residuos distintos arriba y abajo.** Lista finita de matrices |V| con H_u y H_d subgrupos cualesquiera del grupo de 648, cada uno con tres autovectores definidos. Comparación con |V_us| = 0,225, |V_cb| = 0,0418, |V_ub| = 0,0037:
- *acierto*: V_us a menos del 10 % y V_cb a menos del 20 % en la misma matriz, con cualquier orden de filas y columnas;
- *corregible*: todos los |V_ij| a menos de 0,05 del dato.
Se informa del número de matrices distintas. Si solo un lado está fijado del todo, se dan los números sueltos que quedan fijados.
