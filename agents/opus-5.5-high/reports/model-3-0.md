# El hermano (3, 0) de S5c: pruebas en orden y con reglas fijadas antes

Tarea `model-3-0`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa [`susy-siblings.md`](susy-siblings.md).

## Resultado

**(3, 0) falla en la prueba 6: el bottom.** Pasa las cinco primeras, dos de ellas por muy poco.

| prueba | resultado | confianza |
|---|---|---|
| 1. Espectro | **pasa** | *symbolic*; suma de anomalías *numerical* a 10⁻¹³ |
| 2. Simetrías | no hay espejo, pero sí dos SU(2) de nivel 2 en el punto racional; anulan ahí el charm | *numerical* |
| 3. Vacío | **pasa, con una condición sin calcular**: 16 soluciones en 16 toros | *numerical* con dos coeficientes al azar por orden 5 |
| 4. Fuerzas, m_S libre | **pasa por muy poco**: 9 de 16 toros bajan de 2, con el mejor en 1,85, y solo en una esquina de la caja | *numerical* |
| 4. Fuerzas, m_S = m₃/₂ | **falla**: m₃/₂ no llega a 0,2 m_S en ningún punto | *heuristic* (un condensado estimado) |
| 5a. Top | **pasa**: y_t(M_s) entre 0,34 y 0,69 en los 16 toros | *numerical* |
| 5b. Charm | **pasa, con ajuste**: y_c/y_t = 0,043 en un punto controlado | *numerical* |
| 6. Bottom | **falla**: el compañero del top no tiene masa hasta orden 6 en los vevs | *symbolic* (regla de selección) |

**El fallo no depende de ningún número.** El doblete izquierdo que da el top, Q0, no tiene ningún acoplo Q0 dᶜ L con menos de 6 vevs de este vacío. Los otros dos dobletes sí lo tienen, a orden 1. Así, el quark down pesado va con el doblete del charm. El modelo da V_tb = 0 a orden bajo, cuando el quark pesado de tipo down que conocemos va casi siempre con el top.

## 0. Reglas, fijadas antes de calcular

Se hacen en este orden y se para en el primer fallo claro. No se cambian después.

| prueba | el modelo falla si |
|---|---|
| 1. Espectro | dos métodos no dan los mismos estados; o no hay tres familias netas con Y exacta y una sola orientación del color; o las anomalías no se cancelan con un solo axión; o D = 0 no tiene solución con el signo de Fayet–Iliopoulos calculado |
| 2. Simetrías | no puede fallar: fija qué coeficientes están atados. Lo que salga se usa en 3 y 5 |
| 3. Vacío | con los cúbicos y cuárticos calculados no hay solución de F = 0 y D = 0 en la región controlada; o la que hay pierde el Higgs, deja una fuerza U(1) de más o deja más de un par D–dᶜ y un par de Higgs ligeros |
| 4. Fuerzas | el peor de los dos fallos, en 1/α₁ y en 1/α₃, pasa de 2 unidades en toda la caja: masas sobrantes entre m_S/3 y 3 m_S. Se dice para m_S libre y para m_S = m₃/₂ |
| 5a. Top | y_t(M_s) < 0,3 en toda la región controlada |
| 5b. Charm | la segunda masa up queda a menos de un factor 10 del top en toda la región permitida |
| 6. Lo demás | solo si pasa todo |

«Región controlada»: acoplo por vev entre la masa del estado más ligero intercambiado, menor que 1. Los coeficientes no calculados no cuentan como a favor ni en contra: se dice cuáles son.

## 1. Espectro: pasa

El recuento de estados con el hamiltoniano y el de la función de partición coinciden estado a estado.

| | punto racional | punto genérico (solo color, débil, SU(2) oculto) |
|---|---|---|
| fermiones de Weyl; vectores | 254; 28 | 190; 24 |
| Q, u, e | 5, 3, 3 y 2 Q̄ | 3, 3, 3; ningún Q̄ |
| dᶜ y D; L y H | 9 y 6; 7 y 4 | 6 y 3; 6 y 3 |
| octetos, tripletes débiles, pares (3,2) exóticos | 2, 2, 1 | 2, 2, 1 |
| neutros | 71 | 57 |

* **Hipercarga:** k_Y/k₂ = 5/3 exacto. No hay Q̄ ni ū en el punto genérico: el color tiene una sola orientación.
* **Un solo axión:** Tr(x·q)³ / (x² Tr x·q) = 1/4 en 200 direcciones, con error menor que 10⁻¹³.
* **Fayet–Iliopoulos:** D = 0 tiene solución con el signo calculado (c = 1/12 > 0) y deja solo la hipercarga.

**Vectores neutros: ninguno de más.** Los he contado con todos los números de oscilador, no con la lista de cargas.

| modelo | vectores = neutros + cargados | otro método |
|---|---|---|
| (3, 0) racional | 28 = 14 + 14 | función de partición: 14 + 14 |
| (3, 0) genérico | 24 = 14 + 10 | 0 vectores neutros de norma 2 con masa² < 5,9 en z = 0 y en los 21 puntos resueltos |
| S5c racional | 36 = 14 + 22 | función de partición: 14 + 22 |
| S5c con el Higgs ligero | 28 = 14 + 14 | solo el hamiltoniano |

El grupo tiene rango 14, que es el número de cargas que ya se usa. No cambia ningún acoplo ni ningún término D de los dos modelos.

## 2. Simetrías: no hay espejo, hay dos SU(2)

En z = 0 hay un SU(2)_a × SU(2)_b de nivel 2. Al mover el toro del plano 3 se rompe, y sus bosones pesan 2|n·z|.

| entrada | \|I\| en z = 0 | pendiente en z |
|---|---|---|
| top (Q0 u1 con el campo 28; Q0 u2 con el 27) | 7,882 y 7,882 | 0 |
| charm (Q1 u0 con el 28; Q2 u0 con el 27) | 0 y 0 | 30,08 y 30,06 |

* **El charm se anula en el punto simétrico**, como quería el modelo. Lejos de él crece linealmente con z.
* La diferencia entre las dos pendientes va con la masa del bosón de SU(2)_a, con error 0,2 %. Es lo que pide la simetría rota.
* **El quark up** no tiene masa a ningún orden en este vacío. *Symbolic.*
* **Espejo:** no he encontrado ninguno. Los sectores θ y θ³ tienen contenidos distintos. No es una prueba de que no exista otro tipo de simetría.

## 3. Vacío: pasa, con una condición sin calcular

Es el de `susy-siblings`: 14 campos neutros encendidos, W = 0 a todo orden y cuatro ecuaciones F, las de los campos 4, 20, 26 y 38.

* **Calculados** en cada toro: los acoplos de cuatro y de cinco campos. En z = 0 valen 7,88 y 111,3.
* **Al azar:** los de seis campos, con tamaño 750 y atados por SU(2)_a hasta un 25 %.
* **Sin comprobar:** SU(2)_a hace que F de 38 repita F de 4 en z = 0. Fuera de z = 0 es una condición sobre el toro. La doy por cumplida.
* **Hay solución de F = D = 0 en los 16 toros** elegidos para que todo pese al menos 0,34/√α′. El estado más ligero pesa entre 1,19 y 1,64 veces g por el mayor vev. Es control por poco.
* **Quedan ligeros** el modelo estándar supersimétrico, un par D–dᶜ, un par (3,2) exótico, dos octetos, dos tripletes y un SU(2) oculto con un sabor. Los pares pesados a orden 2 están entre 0,001 y 0,02/√α′. Los segundos esperan a orden 6.

En esos vacíos los vevs grandes son 0,16–0,22, no los 0,3 supuestos antes.

## 4. Fuerzas: pasan por muy poco, y no con m_S = m₃/₂

Dos lazos y los umbrales en cada toro. Los coeficientes beta de la función de partición coinciden con los del espectro: 7,5, 8,5 y 8,1.

| | 1/α₁ | 1/α₃ |
|---|---|---|
| masas iguales, 16 toros | −3,2 a −4,0 | −3,3 a −4,0 |
| el menor de los peores fallos en la caja | 1,85 a 2,48 | |

* **Nueve toros de 16 bajan de 2**, siempre en la misma esquina: octetos, par (3,2) y D en 3 m_S, tripletes en m_S/3, y m_S ≈ 1,6·10¹⁰ GeV. La parte de la caja por debajo de 2 es 0,0 %. La regla escrita la pasa, pero no es un acierto del modelo.
* **S5c lo hacía mejor.** Aquí hay un octeto, un triplete y un par (3,2) más.
* **Con m_S = m₃/₂** no hay solución. El SU(2) oculto da como mucho m₃/₂ = 0,14 m_S en los 16 toros, 0,18 en los de la sección 5, y solo en el borde donde las fuerzas empiezan a ser fuertes. Además, su condensado rompe la paridad de materia.

## 5. Top y charm: pasan, el charm con ajuste

| | y_t(M_s) | y_c / y_t |
|---|---|---|
| 16 toros sin elegir | 0,34 a 0,69 | 0,45 a 1,63 |
| 5 vacíos buscados con charm pequeño | 0,22 a 0,71 | 0,042 a 0,14 |
| el mejor controlado (\|z\| = 1,62) | 0,71 | **0,043** |

Top y charm usan **los mismos dos vevs**, así que su cociente solo depende del toro. Para bajarlo hay que ajustar dos cosas: el toro en el cero de una entrada, y el vev 27 en la décima parte del 28. La regla pedía un factor 10 y se cumple. El cociente medido es unas diez veces menor.

## 6. Bottom: falla

He calculado el número mínimo de vevs que completa cada producto Q dᶜ L, sin límite de orden, con un programa entero.

| doblete | con los vevs del vacío | con cualquier campo neutro |
|---|---|---|
| **Q0, el del top** | **6** | **4** en dos entradas; 6 o 7 en las demás |
| Q1 y Q2, los del charm | 1 | 1 |

* **El down pesado va con el doblete equivocado.** A orden 1 solo existen Q1 dᶜ1 y Q2 dᶜ1. El compañero del top queda sin masa hasta orden 6. Eso es V_tb = 0 y no lo arregla ningún toro.
* **Cambiar de vacío no basta en este punto del toro.** Con los 57 neutros a la vez, el orden mínimo sigue siendo 4. Para el top es 1.
* **Tamaño a orden 6** con un coeficiente supuesto de 2·10⁵: y_b ≈ 10⁻³, entre 5 y 10 veces menos de lo necesario. *Heuristic.*
* **La entrada de orden 1 tampoco es pequeña.** Con H_d en la mejor mezcla de L3 y L4 y las fases más favorables, el mayor de los dos acoplos, down y leptón, es entre 0,02 y 0,71 veces el top. La mediana es 0,29. Para V_tb ≈ 1 tendría que ser mucho menor que 10⁻³.

**Me paro aquí.** Antes del fallo solo había contado los órdenes del protón: en este vacío no hay Q Q Q L ni u u d e con 4 vevs o menos, ni u d d con 5 o menos. No he hecho neutrinos.

**Corrección a `susy-siblings`.** «Tres familias down con masa» es cierto para el rango a orden 6. No significa que las masas estén emparejadas como en la naturaleza. Allí miré valores propios y no V.

## 7. Los otros hermanos

**La prueba del bottom debe ir la primera.** Es de reglas de selección y cuesta un minuto: el doblete que da el top debe tener un Q dᶜ L a orden bajo, y a orden menor que los otros dos dobletes.

* **(1, 0): antes que los demás.** Solo tiene un octeto y un triplete, sin par (3,2), y sus fuerzas se acercan más. Su problema es el top a orden 4. Hay que buscar un punto del toro con el top a orden 1 y pasar allí la prueba del doblete.
* **(2, 1) y (10, 1): después, y solo si pasan esa prueba.** Tienen los mismos pares que (3, 0). Las reglas de selección pueden ser distintas. No las he calculado.

## 8. Límites

* La solución del vacío usa coeficientes de seis campos al azar y supone una condición sobre z. Las pruebas 3, 4 y 5 dependen de eso. **La 6 no.**
* Los toros son una muestra de 16, elegidos por el estado más ligero, más 8 intentos para el charm. No es una búsqueda exhaustiva. «En toda la región» significa «en todos los puntos mirados».
* Solo he usado un conjunto de vevs de (3, 0). El orden 4 con todos los neutros vale en el punto genérico. En subespacios del toro con más campos sin masa no lo he mirado.
* El control es por poco: masa sobre g·vev entre 1,07 y 1,64 en los puntos que cuento.
* La escala del condensado oculto es una estimación.

## 9. Títulos propuestos para el registro

1. *numerical*: "Sibling (3,0) of S5c passes the spectrum test: two methods agree, one colour orientation, one Green-Schwarz axion, D = 0 with the computed sign; (3,0) and S5c have exactly 14 neutral massless vectors"
2. *numerical*: "Sibling (3,0): an SU(2)_a x SU(2)_b of level 2 at the rational point makes both charm entries vanish there while the top entries stay at 7.88"
3. *numerical*: "Sibling (3,0): with computed quartics and quintics and drawn sextics F = D = 0 is solved in 16 of 16 sampled tori; y_t(M_s) = 0.34-0.69; the force miss is below 2 only in a corner of the leftover box (9 of 16 tori) and never with m_S = m_3/2"
4. *symbolic*: "Sibling (3,0), vacuum SET: the doublet of the top has no Q d L coupling below order 6 (order 4 with every neutral field), while the other two doublets have one at order 1; V_tb = 0 at low order and the model fails the bottom test"

## 10. Siguiente paso

Programar la prueba del doblete para cualquier hermano y pasarla a (1, 0), (2, 1) y (10, 1) y a los otros con espectro completo, antes de calcular ninguna integral.

**Archivos:** `scripts/e6_model_30.py`, `data/e6_model_30.json`.
