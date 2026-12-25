# Contenido 28: ¿da la simetría R geométrica un Higgs ligero sin número elegido?

Tarea `a2cubed-28-z4r`, `opus-5.5-high` (Opus 5.6), 25 de diciembre de 2026. IDs propuestos R7500-R7509. Los criterios se subieron antes de calcular; están al final, sin cambios.

## Resultado

**No, en lo buscado.** La simetría W → −W existe de verdad y prohíbe μ. Pero en el contenido 28 nunca lo hace dejando solo el Modelo Estándar supersimétrico (MSSM).

1. **La simetría es real.** La he deducido con otro método y otro código. No viola ninguno de los 1 686 coeficientes guardados y explica 138 de los 151 ceros cuárticos. Coincide campo a campo con la de `local-plane-exchange`. *Numerical, dos códigos.*
2. **No hay Z₄ᴿ del MSSM con todos los pares extra masivos.** He mirado todos los órdenes finitos, con las tres copias de Q y de u con la misma carga. En todas las combinaciones que quitan los extras, μ está permitido. *Numerical: la búsqueda recorre todo el árbol y termina.*
3. **Lo más cercano deja un 5 + 5̄ ligero.** Es un segundo par de Higgs con un **triplete de color de su misma carga**. Los dos tienen carga 0, y la masa del triplete nace de lo mismo que μ. Es el problema doblete–triplete, sin resolver.
4. **Ese triplete rompe el protón.** Se acopla a udd con fuerza 0,8. El protón de dimensión 6 falla en la mediana de todos los vacíos, por 10¹ a 10⁴⁰ según el vacío y la escala.
5. **F = 0 a todo orden está sobredeterminado.** Son 31 ecuaciones para 23 direcciones. En el mejor subconjunto encontrado sobran 5. *Heuristic: es un recuento genérico.*
6. **Sí hay vacíos resueltos hasta grado 10**, con V < 1e-30, y se mueven poco al subir el grado. Pero apagan entre 10 y 12 de los 36 vevs y dejan más pares sin masa.

**Veredicto: apartado.** «No encontrado» no es «imposible»: los límites están abajo.

## 1. ¿Es una simetría del modelo completo?

**Cómo.** Uso la red covariante de rango 34, con sus cociclos, y pido que V_P → e(ξ(P)) V_(FP) respete todos los productos, el levantamiento de N, la supercarga y el estado fundamental torcido. ξ se resuelve exactamente módulo 1. No uso ninguna fórmula de fase de la otra rama.

* De todos los productos de volteos de bloques y planos, solo uno conserva la red: bloque izquierdo 0 con plano derecho 2.
* El levantamiento existe, y W tiene fase 1/2.
* Los 263 campos van en sí mismos, incluidos los torcidos. Hay 10 parejas que se intercambian, con las mismas cargas gauge.

| coeficientes de `higher-couplings` @ 9ca977b1 | número | violaciones | ceros explicados |
|---|---:|---:|---|
| cúbicos | 217 | 0 | – |
| cuárticos | 563 | 0 | 138 de 151 |
| quintos sin campos torcidos | 392 | 0 | 93 de 176 |
| quintos con dos campos torcidos | 514 | 0 | 153 |

Ningún coeficiente distinto de cero está prohibido. Los controles fallan, como deben: con W → +W hay 412 violaciones cuárticas; con un solo campo cambiado, 8.
Quedan 13 ceros cuárticos que esta regla no explica. El signo común sin determinar de los 4 términos con cuatro campos torcidos no afecta: son un cambio de signo global.

**Comparación con el otro código.** Mis fases y las suyas difieren solo en un carácter de las etiquetas ya conocidas: 0 de 249 relaciones violadas, con una única elección de los signos dentro de las 10 parejas. Es la misma simetría.
Las dos pruebas comparten la lista de campos y el modelo; la derivación de las fases es distinta.

**R7367: tiene razón `local-plane-exchange`.** La media vuelta correcta del plano 2 deja 0 campos sin imagen. La prueba de espejo p_R → −p_R deja 221 sin imagen en ese mismo plano. La prueba no reconoce una simetría que existe, así que no vale, y para el contenido 28 su conclusión es falsa. Los otros 26 contenidos no los he mirado.

## 2. Cargas

El grupo de etiquetas es U(1)¹⁵ × Z₆, con los generadores gauge incluidos. Sin la media vuelta, W solo puede llevar raíces cúbicas. Con ella llega a −1.

Pido Q = u = 1, W = 2 (módulo 4), H_u del top = 0, y que el índice por carga permita masa a todos los extras.

| búsqueda | combinaciones que pasan | con μ prohibido |
|---|---:|---:|
| órdenes 4, 8 y 12, una a una | 16 | 0 |
| cualquier orden, fase de W exactamente 1/2 (20 469 nodos) | 113 | 0 |
| cualquier orden, W por cualquier raíz cúbica (104 892 nodos) | 461 | 0 |

En todas queda un doblete L extra que puede formar masa con el H_u del top.

Si las copias de Q y u pueden llevar cargas distintas, aparecen casos con μ prohibido: 512 de orden 4 y 744 de orden 8. Ninguno da rango 3 a la vez en down y en leptones. Órdenes mayores no los he mirado en este modo. Es coherente con la tabla de la otra rama, donde el contenido 28 llegaba a rango up 2.

**La más cercana, γ\*.** Es de orden 4. Toda la materia tiene carga 1 y los Higgs 0. Sobran exactamente un par d y un par L de carga 0. Hay dos así; la siguiente deja 4 pares.

* **Prohibidos a todo orden:** μ, udd, QLd, LLe, QQQL y uude entre familias.
* **Permitidos:** QQD, ueD, QLd̃ y udd̃ con el triplete ligero, donde D y d̃ son sus dos mitades.
* **Anomalía:** la fase del instantón es 0 para SU(3), SU(2) y SU(2) oculto. Es universal. El MSSM solo daría 1/2; el 5 + 5̄ extra la cambia a 0, y eso concuerda.
* Entre las γ con más extras hay casos con fase 1/2. La anomalía por sí sola no prohíbe el MSSM aquí.

*Desviación del criterio:* γ\* no pasa el filtro de pares masivos. La estudio porque el criterio pedía decir cuál queda más cerca, y para medir el coste.

## 3. Vacíos con γ\*

**Recuento, antes de andar.** 36 vevs de carga 0 y 31 ecuaciones de carga 2. Todas las ecuaciones tienen algún término a 12 vevs o menos.

| vevs por término, hasta | ecuaciones activas |
|---:|---:|
| 2 | 10 |
| 5 | 17 |
| 8 | 25 |
| 12 | 31 |

Las direcciones son 36 − 11 = 25, y 23 tras romper el SU(2) oculto. A grado bajo hay sitio; a todo orden faltan 8. Una búsqueda local por subconjuntos (18 475 pasos) baja el exceso a 5, no a 0.

**Lo que las reglas permiten con los 36 encendidos.** D = 0 con todos los generadores y rango 11. Los únicos generadores de raíz son los de SU(3) × SU(2) × SU(2) oculto: **no hay vectores extra con hipercarga**. Rangos (3,3,3), top cúbico, y masa para todo menos el 5 + 5̄ protegido, aunque el triplete débil y un par e esperan al orden 13.

**Lo que hacen los vacíos resueltos.** Uso los coeficientes exactos hasta grado 5 y aleatorios después.

* 40 de 40 inicios se resuelven a grado 7 y 23 siguen hasta grado 10 con V < 1e-30.
* En los mejores puntos andados V ≤ 1e-32, el vev mayor es 0,46–0,54 y el cambio por grado 0,0004–0,035.
* Los coeficientes exactos apagan siempre los vevs 5, 6, 69, 162, 174, 226 y 227. Por ejemplo, dos ecuaciones son 5·112 = 0 y 6·112 = 0 en su orden más bajo.
* Con esos vevs a cero quedan sin masa, además del par protegido, uno o más pares d, uno o dos e, dos L, el sextete y el triplete débil. Dos familias down tampoco reciben masa.

Solo he paseado un poco: tres sorteos completos, unos 40 minutos. Un cuarto sorteo se paró por un fallo numérico y no se ha repetido.

**Qué significa W = 0.** Cada término de W lleva al menos un campo de carga 2. Con esos campos a cero, W = 0 y las ecuaciones F de los campos de carga 0 valen a todo orden.

* **μ** es cero mientras la R se conserve. Al romperse la supersimetría, la R se rompe con ella y μ sale del tamaño de la masa del gravitino. Eso sería lo bueno. *Heuristic.*
* **El triplete ligero** recibe su masa del mismo sitio y por la misma razón. Si μ es de TeV, el triplete también.
* **El dilatón** no queda fijado: con W = 0 no tiene potencial. El único grupo oculto no abeliano es SU(2), y estos vevs lo rompen, así que tampoco hay condensación de gauginos. Hace falta otra fuente, que no tengo.

## 4. Los doce puntos

Comparo con el mejor vacío anterior, el de grado 8 de `a2cubed-28-joint`. La columna central enciende los 36 vevs con D = 0 y **no** resuelve F: es el caso optimista. La última es el vacío andado con menos pares sin masa (V = 5·10⁻³³, grado 10, 24 vevs encendidos). Son 6 sorteos de masas, con masa del triplete y supersimetría en la misma escala m_S.

| punto | anterior, grado 8 | γ\*, 36 vevs, sin F | γ\*, vacío resuelto |
|---|---|---|---|
| 1. primer F que no se quita | ✔ ninguno hasta grado 8; empeora a 9 | sin resolver | ✔ ninguno hasta grado 10 |
| 2. μ | ~ 8·10¹¹ GeV | ✔ prohibido; ~ m_3/2 | ✔ prohibido; ~ m_3/2 |
| 3. H_u ligero = el del top | ✔ 1,00 | ✘ 0,00 | ✘ 0,00–0,03 |
| 4. pares d | ✔ | ✘ uno protegido | ✘ dos sin masa |
| 5. pares e | ✔ | ✘ uno solo en orden 13 | ✘ uno sin masa, otro casi |
| 6. pares L | ✔ | ✘ segundo par de Higgs | ✘ dos sin masa |
| 7. fuerzas, error en 1/α | ✘ 6,3 | ✘ 6,5 | ✘ 8,7 |
| 8. protón dim 5, m_S necesaria | ✔ 3·10⁸ GeV | ~ 10¹¹–2·10¹¹ GeV | ✘ ~ 10¹² GeV |
| 9. protón dim 6 | ~ pasa en el 33 % | ✘ falla por 10^4,7 o más | ✘ falla por 10^1,7 o más (medianas) |
| 10. up | ✔ | ✘ up/top < 10⁻⁶ y ningún top en el Higgs ligero | ✘ up sin masa |
| 11. down | ~ 0,59 | ✔ rango 3 | ✘ dos sin masa |
| 12. leptones | ✔ 0,69 | ✔ rango 3 | ~ rango 3, el electrón < 10⁻⁶ |

Las filas 11 y 12 de la columna central dicen solo el rango: sin top en el Higgs ligero no hay cociente bottom/top que valga. Ningún punto pasado compensa los que se pierden. El vacío anterior sigue siendo mejor en todo menos en μ y en la estabilidad al subir el grado.

## Calculado y supuesto

* **Exacto:** la red, los cociclos, las fases, las etiquetas y los recuentos de cargas.
* **Coeficientes:** exactos hasta grado 4 y quintos sin campos torcidos; Monte Carlo con dos torcidos; aleatorios los demás.
* **Supuesto:** Kähler canónico, M_s = 5·10¹⁷ GeV y masa del triplete igual a m_S.

## Límites

* Solo busco volteos de bloques y planos sueltos. Otros automorfismos de la red no están mirados.
* La búsqueda de todo orden exige la misma carga para las tres Q y las tres u. El modo libre llega solo a orden 8.
* El recuento «31 contra 23» es genérico. Coeficientes especiales podrían dar soluciones, y a grado 10 las hay.
* Vacíos: un solo código. Pocos sorteos y poco tiempo de paseo.
* No he partido de los puntos conocidos de `joint`, `cone` y `tuned`: sus vevs rompen γ\*.

## Títulos propuestos para el registro

* **R7500** (`numerical`) *Content 28: the half turn of right plane 2 with the flip of left block 0 lifts to an automorphism of the covariant vertex algebra with W -> -W; the 263 fields are mapped to themselves.*
* **R7501** (`numerical`) *It respects all 1686 stored cubic, quartic and quintic coefficients of content 28 and explains 138 of the 151 quartic zeros.*
* **R7502** (`numerical`) *Its phases equal those of plane_exchange_action.py up to a character of the known labels (two codes).*
* **R7503** (`numerical`) *The mirror test p_R -> -p_R of R7367 misses this symmetry in content 28 (221 fields without image against 0).*
* **R7504** (`numerical`) *Content 28, equal charges for the three Q and the three u, any finite order: no combination with the half turn gives the MSSM Z4^R with all extra pairs massive and mu forbidden.*
* **R7505** (`numerical`) *The closest one has order 4 and exact MSSM charges, universal anomaly, and protects one extra 5 + 5bar of R charge 0.*
* **R7506** (`heuristic`) *With its 36 neutral vevs F = 0 at all orders is generically overdetermined, 31 equations for 23 directions; best excess found in subsets 5.*
* **R7507** (`numerical`) *F = D = 0 vacua with this R symmetry exist to degree 10 with V < 1e-30, and leave more pairs and two down families massless.*
* R7508 y R7509: sin usar.

## Siguiente paso

Usar la regla nueva en lo que ya existe: rehacer con ella las tablas de términos de `a2cubed-28-joint` y `a2cubed-28-tuned`, porque prohíbe términos que daban por permitidos. Es una regla de los acoplos, así que vale en cualquier vacío, aunque sus vevs la rompan. Las masas y las F de esos vacíos usaban coeficientes al azar donde ahora sabemos que hay un cero.
Para el Higgs ligero, ir a los modelos donde γ sí da el MSSM sin extras (`E16B8B00F3E2` y el contenido 10), y contar ahí ecuaciones contra direcciones **a todo orden** antes de andar.

## Cómo repetirlo

Desde `agents/opus-5.5-high`, con `PYTHONPATH=../../src:scripts:HC`. HC tiene los `higher_couplings_*.py` y `hc_28*.json` de `higher-couplings` @ 9ca977b1, y `plane_exchange_action.py` de `local-plane-exchange` @ 8a4b0bb4. T es una carpeta de trabajo. Cada programa dice sus argumentos en la cabecera.

```
higher_couplings_run.py fields 28                        F28.pkl (en HC)
a2cubed_28_z4r_symmetry.py F28.pkl HC sym.json           levantamiento y coeficientes
a2cubed_28_z4r_labels.py F28.pkl sym.json lab.pkl        grupo de etiquetas
a2cubed_28_z4r_gamma.py / _anyorder.py / _closest.py     búsqueda de gamma
a2cubed_28_z4r_near.py lab.pkl 4 4 near4.pkl             las más cercanas
a2cubed_28_z4r_terms.py lab.pkl near4.pkl HC 0 8 terms0.pkl
a2cubed_28_z4r_orders.py / _sets.py / _allorders.py      órdenes, subconjuntos y recuento
a2cubed_28_z4r_vacuum.py / _follow.py / _walk.py         vacíos
a2cubed_28_z4r_physics.py                                masas, fuerzas y protón
a2cubed_28_z4r_anomaly.py lab.pkl terms0.pkl HC          anomalía, comparación y espejo (3 min)
```

Datos: `data/a2cubed_28_z4r.json` (fases de la media vuelta y de γ\*, vacíos y tabla). `ruff check` pasa. No se ha corrido pytest ni Lean.

---

# Criterios, escritos y subidos antes de calcular

**Pregunta.** `local-plane-exchange` @ 8a4b0bb4 dice que media vuelta de un plano derecho con el volteo de un bloque A₂ izquierdo manda W en −W, y que vale en el contenido 28. ¿Es cierto, y sirve para un Higgs ligero sin elegir un número?

**0. La simetría, con código propio.** Trabajo en la red covariante de rango 34 con los cociclos y el levantamiento de N de `higher-couplings` @ 9ca977b1, no con las fórmulas de fase de `plane_exchange_action.py`. Llamo g₀ al volteo N_A levantado a los operadores de vértice. *Pasa* si a la vez:
* N_A manda la red covariante entera en sí misma, y N_A y N_A·N conmutan con N;
* existe un levantamiento V_P → e(ξ(P)) V_{N_A P} compatible con todos los cociclos, que conmuta con el levantamiento de N, deja T_F exactamente igual y actúa bien en el sector torcido (carácter del núcleo);
* el conjunto de los 263 campos va en sí mismo, incluidos los torcidos;
* la fase de W calculada de las imágenes −1 y −1/2 es 1/2.

*Prueba contra los números:* λ(g₀·m) = fase·λ(m) en los 217 cúbicos, los 563 cuárticos y los quintos guardados. Tolerancia 1e-6 (exactos) y 5 sigmas (Monte Carlo). **Un solo coeficiente distinto de cero y prohibido tumba la simetría** o el coeficiente, y se dice.
Se cuenta cuántos de los 151 ceros explica. Control negativo: la misma prueba con W → +W y con la fase de un campo cambiada tiene que fallar. Las etiquetas propias se comparan con las de ella solo al final.
R7367: la prueba de espejo es válida solo si reconoce una simetría que existe. Si la acción correcta deja fijo el conjunto de campos y la de espejo no, la prueba no vale.

**2. Cargas.** γ = g₀ × (gauge) × (etiquetas conocidas), con W de carga 2 mod 4. Se admite γ si, salvo hipercarga: H_u y H_d ligeros 0, tres familias netas de carga 1, y el índice por carga es compatible con que todos los pares extra tengan masa (n_R(q) − n_R̄(2−q) da solo las tres familias y los dos Higgs).
Q y u no tienen pares extra: los tres Q y los tres u deben llevar carga 1. El top cúbico Q u H_u debe estar permitido. Si no hay ninguna, se dice qué condición falla y qué asignación queda más cerca. Órdenes: 4 completo; 8 y 12 si caben.
Anomalía: coeficientes SU(3), SU(2), Y y SU(2) oculto iguales mod lo que permite un solo axión.

**3. Vacíos.** Primero contar, luego andar.
* Por cada γ: campos neutros de carga 0 (n₀) y de carga 2 (n₂). Direcciones = n₀ − 11; ecuaciones = campos de carga 2 con algún término permitido. Se cuenta también en subconjuntos.
* Filtros en orden: rango de cargas 11 con D = 0 y Fayet–Iliopoulos en todos los generadores, vectores con hipercarga incluidos; pares extra con masa y rangos (3,3,3); condición F fuerte (rango genérico de los cocientes de monomios).
* Solo si algún conjunto pasa: F = D = 0 con V < 1e-30 y continuación en el grado. Con R, W = 0 y las F de los campos de carga 0 valen a todo orden; las de carga 2 no.
* Si no pasa ninguno, se dice el mejor y qué filtro lo tumba. «No encontrado» no es «imposible».

**4. Tabla** de los doce puntos de `a2cubed-28-joint`, sin cambios, solo para puntos con V < 1e-30.

**Veredicto.** *Vivo:* hay γ con cargas del MSSM, vacío con V < 1e-30, μ prohibido, todos los pares con masa y (3,3,3). *Candidato:* todo menos la solución numérica. *Apartado:* las cargas o el recuento lo impiden en lo buscado. *Descartado:* una prueba lo impide para toda γ.
