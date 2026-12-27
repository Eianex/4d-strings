# ¿Pueden convivir μ = 0 a todo orden, todos los pares pesados y Yukawas de rango 3?

> **Nota de la integración 26 (27 de diciembre de 2026).** Leídos los 72 conjuntos guardados con etiquetas que no dependen de la máquina, 67 están completos (R8180, R8185); los cinco contenidos restantes tienen otro.

> **Nota del 27 de diciembre de 2026 (integración 24).** Los programas descontaban dos parejas comidas por cada vector roto y su conjugado, y es una. De los 65 conjuntos completos quedan 62: caen 52, 64 y 77. Ver `protected-f.md` (R8113).

`opus-5.5-high` (Opus 5.6), tarea mu-nogo, cerrada el 2026-12-27. IDs R7893 a R7898, solo propuestas; R7899 libre. R7110 a R7115 son de la primera parte, más abajo.
M2 = 0D0A9B9832EE, M6 = E16B8B00F3E2.

# Respuesta

**Sí pueden convivir, si solo se miran las reglas de simetría. No hay imposibilidad general.** El precio aparece en otro sitio: en los 65 ejemplos completos que he podido releer, F = 0 pide más de lo que hay para ajustar.

| dónde | ¿caben juntas las tres cosas? | estado |
|---|---|---|
| Clase A₂³, H_u del top, por covector | **sí**: 72 contenidos (R7370); 65 releídos aquí con otro programa | *numerical*, enteros y fracciones exactas |
| Clase A₂³, con simetría R exacta (W → −W) | **sí**: M6 y el contenido 10 (R7384) | *numerical*, otra tarea |
| M2 | **casi**: falta una masa up de las tres; no decidido | *numerical*, búsqueda |
| Z₃ × Z₆, modelo 2790, sin paridad | **casi**: quedan ligeros una segunda pareja de Higgs y un par fraccionario; no decidido | *numerical*, búsqueda |
| Z₃ × Z₆, 2790, con paridad de materia, H_u del top puro | **no** (R6781) | *symbolic*, otra tarea |
| Z₃ × Z₆, A6 (1, 2), con paridad, H_u del top puro | **no** (R6783) | *numerical*, otra tarea |

«Caben» quiere decir que las reglas permiten un producto de vevs para cada masa. No dice que su coeficiente no sea cero, ni cuánto pesa, ni que exista el vacío.

**Palabras.** *Vev*: valor de un campo neutro en el vacío. *Covector* Y: una carga que es ≥ 0 en todos los vevs; un término cuya carga pide vevs negativos no puede existir a ningún orden. *Par extra*: pareja de campos con carga del Modelo Estándar que puede tomar masa.

# Qué hipótesis hacen imposible la convivencia, y cuáles no

El único «imposible» general sigue siendo el teorema de la primera parte, con la redacción exacta de `mu-nogo-check` (R7360 a R7363):

> Un solo axión universal con niveles (2, 2, 10/3), cargas enteras, una sola pareja de Higgs ligera, todos los demás pares con masa, y matrices down y de leptones de rango 3.
> Entonces ninguna simetría exacta ordinaria prohíbe μ, y una simetría R lo prohíbe solo si la fase de W al cubo no es 1.

Las tres salidas son: una R con W → −W, un covector, o un hueco entre los productos posibles. Las dos primeras ya tienen ejemplo de cuerda. Del hueco no hay ninguno.

**«Todo emparejamiento del Higgs».** He escrito una condición necesaria que no fija qué mezcla es el H_u ligero ni con qué L se empareja (`mu_nogo_necessary.py`). Vale para la protección por covector y para cualquier conjunto de vevs, sin fijar los vevs de antemano.
No excluye nada en lo que he mirado sin paridad: M2 (6 de 6 parejas con el H_u del top), 2790 (25 de 28 con cualquier H_u; tres sin tiempo) y, con el H_u del top, A6 (0, 0) (20 de 22) y A6 (1, 2) (19 de 22). El resto se quedó sin tiempo; ninguna salió imposible.
En los tres modelos Z₃ × Z₆ la condición no incluye los pares de carga fraccionaria. Es una condición necesaria: «no excluido» no es «existe».

# Por qué F = 0 paga el precio

**Una cuenta exacta.** Sea Y el covector que protege el Higgs y m = Y(H_u) + Y(H_d) > 0. Sumando Y sobre todos los campos neutros sale (`mu_nogo_neutral_sum.py`):

> suma de Y en los neutros = N − 7m − 3Δ_u − 2Δ_d − 10P₈ + P_L + ½P_W

- Δ_u y Δ_d: carga que ponen los vevs en los determinantes de las matrices up y down, con los pares pesados dentro. P₈, P_W y P_L: lo mismo para octetes, tripletes débiles y pares H_u L. Todas son ≥ 0.
- N: la suma de cargas de los tres singletes que formarían L H_u N. Es la única cantidad de signo libre, junto a los dos términos positivos.
- El −7m sale de la anomalía. *Symbolic* con las hipótesis de R7110, para contenidos con solo Q, u, d, L, e, sus conjugados, octetes y tripletes débiles, y sin pares comidos por vectores rotos. Comprobada en enteros en 74 de 74 covectores de esos contenidos.

**Qué significa.** La suma tiende a ser negativa. Los neutros con Y > 0 son las cantidades que se pueden ajustar. Los neutros con Y < 0 no pueden tener vev, pero cada uno trae una ecuación F = 0. Si hay más negativos que positivos, faltan cantidades por ajustar.

**La cuenta en los ejemplos** (`mu_nogo_f_count.py`; a cualquier grado de W, sin coeficientes):

| | 65 conjuntos completos |
|---|---|
| covectores con suma negativa en los neutros | 151 de 151 |
| covectores con más neutros negativos que positivos | 151 de 151 |
| ecuaciones que sobran, solo en la parte Y < 0 | al menos 2, en los 151 |
| ecuaciones que sobran en total, quitadas todas las identidades gauge | entre 6 y 56 |

**Alcance.** Vale para *esos* conjuntos con todos sus vevs distintos de cero y coeficientes generales. No es un teorema sobre todos los conjuntos: uno menor tiene menos ecuaciones, y la cuerda tiene ceros exactos que quitan términos. La suma negativa tampoco es obligatoria, por el término N.
Encaja con lo que se sabe por otro lado. En M6, con la R exacta, sobra al menos una ecuación en todos los subconjuntos (R7440 a R7446). El apoyo de 42 campos de M2 que sí pasa F = 0 (R7872) lo paga con rangos 2, 1 y 1.
Y los conjuntos de M2 de `generic-count` (en curso, @ 42c73230, sin informe final) con W = 0 a todo grado, paridad y todos los pares con masa no protegen el Higgs: sus datos piden una condición elegida para tenerlo ligero.

# M2

Con H_u 5.0, el único con top cúbico, protegido frente a los seis L, y D = 0 de Cartan en fracciones:

| conjunto | vevs | pares sin masa | up / down / leptones | ecuaciones F que sobran |
|---|---:|---|---|---|
| A | 36, una componente por multiplete | **ninguno** | **2** / 3 / 3 | la cota no decide (≥ −1) |
| B | 56, varias componentes | octete y triplete débil | 3 / **0** / 3 | la cota no decide (≥ −15) |

- El A mejora el 2, 1, 1 de `parity-ceiling`, pero **sin paridad de materia**: no protege el protón. No he pasado la prueba de rango de F.
- Rango up 3 con H_u protegido es posible (conjunto B). Pedir además el octete y el triplete débil no quedó resuelto: 17 vueltas de cortes sin solución ni imposibilidad.
- Búsquedas: dos semillas de 240 s, 280 s con arranque en la matriz up y 400 s de mejora local. Ninguna completa. **Abierto**, no imposible.
- Con paridad de materia no he buscado: el dato sigue siendo el de R7872.

# Z₃ × Z₆

- **Modelo 2790 (2, 0), sin paridad.** Conjunto de 30 vevs con los dos H_u del top protegidos a todo orden, los seis pares de tripletes con masa, rangos 3, 3 y 3 y D = 0 de Cartan. Quedan sin masa una segunda pareja de Higgs y un par de carga fraccionaria.
  El choque «tripletes contra H_u» de R6781 es de los emparejamientos que deja la paridad; sin ella desaparece. Pedir solo L, D y up se queda en 11 de 12 tras catorce pasos.
- **A6 (1, 2), sin paridad.** Conjunto de 34 vevs, rangos 3, 3 y 3 y H_u protegido; faltan 7 pares (1 d, 5 fraccionarios, el triplete débil).
- **A6 (0, 0):** solo una búsqueda de 180 s: up de rango 1 y un d sin masa.
- F = 0 sobra en los dos primeros conjuntos: al menos 11 y 12 ecuaciones.
- El 2790 enciende varias componentes de un multiplete oculto: su D = 0 no cubre las raíces ocultas.

# Segunda lectura de R7370

`mu_nogo_certificates.py` no llama a `zero_scan`; comparte con él la lista de campos. Comprueba covector para todo L, D = 0, cargas rotas, cada producto y el tamaño de cada matriz.

- **50 de los 72 conjuntos guardados pasan tal cual.** Los otros 22 no se pueden leer aquí: los nombres de las componentes ocultas (`99.1`) dependen de la máquina que hizo la lista. Es el mismo aviso que ya se dio con `index_audit.json`.
- Repetida la búsqueda en esta máquina (60 s), **15 de esos 22 salen completos y pasan**. En los otros 7 la búsqueda se quedó sin una o dos up; el lector los rechaza por eso, como debe.
- Total: 65 contenidos con ejemplo comprobado por dos programas. Los nuevos están en `data/mu_nogo_sets_redone.jsonl`.

# Límites

- **Coeficientes.** Los rangos y las masas son cotas superiores: cuentan productos que las cargas, la torsión y el momento derecho (mᵢ ≥ 0) permiten. Aquí no se han impuesto la regla N, los invariantes ocultos ni los ceros exactos de `coefficient-rule`. R7371 sí pasó la regla N por los 72: 70 siguen completos.
- **Invariantes ocultos** (aviso de `goldstone-review`). Las entradas de un multiplete oculto se tratan como independientes. Contando un coeficiente por invariante, «todos con masa» y «rango 3» podrían bajar. «μ = 0» no cambia, porque sale de las cargas.
  La cuenta de F podría bajar si algún producto permitido por cargas tiene invariante nulo.
- D = 0 de las raíces ocultas solo está garantizado con una componente por multiplete: los 65, el A de M2 y el de A6 (1, 2).
- Los programas enteros usan coma flotante. No se han mirado protón, fuerzas ni tamaños.
- Todo es de un autor; la lista de campos es común a los dos programas.

# Predicciones de la tercera parte

(1) «M2 se completa sin paridad»: **no la encontré**. (2) «2790 sigue imposible sin paridad con el H_u del top»: **falsa** en lo que toca a los tripletes; lo completo queda abierto. (3) «La F general falla en la mayoría»: sí, en los 65; en M2 la cota no decide.

**Lo que no hice de lo prometido.** M2 con paridad, y la prueba de rango de F en M2 (no hubo conjunto completo). La enmendé por la cuenta de ecuaciones en los 65, que no estaba en los criterios.

# Títulos propuestos (tercera parte)

- **R7893** (numerical, exact integers): In 65 a2cubed contents a second program confirms a D-flat set with the top H_u free of mu at every order, all extra pairs allowed a mass and Yukawa ranks 3, 3, 3; 50 are stored sets of R7370 and 15 were made again.
- **R7894** (symbolic, checked on 74 covectors): For a charge y (no R part) that protects the Higgs, the sum of y over the neutral fields is N − 7m − 3Du − 2Dd − 10P8 + PL + PW/2.
- **R7895** (numerical): In these 65 sets, with all their vevs on and general coefficients, F = 0 has at least 6 more conditions than free directions at every degree, and at least 2 more in the fields of negative protecting charge alone.
- **R7896** (numerical): In 0D0A9B9832EE without a matter parity a D-flat set protects the top H_u at every order with every extra pair allowed a mass and ranks 2, 3, 3; another reaches up rank 3 with the octet and the weak triplet massless. A complete set was not found.
- **R7897** (numerical): In the Z3 x Z6 model 2790 without a matter parity a set protects both top H_u at every order with all six triplet pairs massive and ranks 3, 3, 3; a second Higgs pair and one fractional pair stay massless.
- **R7898** (numerical): In A6 (1, 2) without a matter parity a set protects a top H_u with ranks 3, 3, 3 and seven pairs massless.

No contradicen registros. R7115 ya estaba corregido abajo: su orden 10 en 551D40AD725A no vale.

# Siguiente paso

1. Buscar conjuntos protegidos con la cuenta de F **dentro** del programa: menos neutros con Y < 0 que tengan ecuación que positivos encendidos. La fórmula dice dónde: m pequeño, Δ_u y P₈ pequeños, N grande. Con ella se pueden ordenar los 205 contenidos antes de buscar.
2. M2: pasar el conjunto A por la prueba de rango de F de `parity_ceiling_rank.py`, con un coeficiente por invariante.
3. Guardar en los datos la carga y el sector de cada componente, no su número, para que las listas se lean en cualquier máquina.

**Reproducir.** `PYTHONPATH=src:agents/opus-5.5-high/scripts`. `other_torsions.py defs` con los tres `wide2*.json`, `zero_scan_cache.py`, `mu_nogo_certificates.py`, `mu_nogo_f_count.py`, `mu_nogo_neutral_sum.py`. Z₃ × Z₆: `mu_nogo_z3xz6_cache.py` y después `mu_nogo_necessary.py`, `mu_nogo_cuts3.py`, `mu_nogo_seeded.py`, `mu_nogo_lns.py`.
Datos: `mu_nogo_third.json` (cuentas), `mu_nogo_third_sets.jsonl` (los cuatro conjuntos con certificados), `mu_nogo_sets_redone.jsonl`. `mu_nogo_latest.py`, `mu_nogo_pairing.py` y `mu_nogo_z3xz6.py` son de la segunda parte, sin terminar; no se usan. Solo se ha corrido `ruff`; ningún test.

---
# Primera parte (24 de diciembre): ¿por qué un H_u protegido choca con las tres familias y los pares pesados?

`opus-5.5-high`, tarea mu-nogo, 2026-12-24. IDs R7110 a R7115, solo propuestas. Sin comprobar por un segundo código.

# Resultado

**Hay un teorema, pero no es un «imposible» general.** Una simetría *exacta* que respeten los vevs no puede prohibir μ si las matrices down y de leptones tienen rango 3 y todos los pares pesan.
Queda una sola puerta dentro de estos modelos: un *cero holomorfo*, es decir, una carga X con parte en el U(1) anómalo que es ≥ 0 en todos los vevs y > 0 en alguno. Los H_u «protegidos» que ya teníamos con vector entero son de ese tipo.

**Por esa puerta casi se pasa, pero no he visto pasar a nadie del todo.** Mejores conjuntos con H_u del top sin μ a ningún orden, D = 0 en fracciones y un solo vector entero para todos los L:

| contenido | vevs | pares sin masa | rango up / down / leptones | μ de Kähler más corto |
|---|---:|---|---|---|
| 51 | 63 | ninguno | **2** / 3 / 3 | m₃⸝₂ v̄² |
| 51 | 58 | dos tripletes débiles | 3 / 3 / 3 | m₃⸝₂ v̄² |
| 551D40AD725A | 53 | ninguno | **2** / **2** / 3 | m₃⸝₂ v̄³ v |

Los rangos cuentan productos reales de vevs: cargas, torsión (sectores y momento derecho) y mᵢ ≥ 0. No usan la regla N ni los invariantes de los grupos ocultos, así que los rangos son cotas superiores.

- El primer conjunto cumple las hipótesis del teorema (down y leptones de rango 3, todos los pares pesados) y protege H_u: la puerta es real al nivel de estas reglas. Solo queda sin masa un quark up.
- **Búsqueda, no prueba:** en 51, 39 conjuntos máximos y ninguno con todo; en 551D40AD725A, 56 y ninguno. En el 551D fallan siempre a la vez una up y una down. En el 51, o falla la up, o los dos tripletes débiles.
- El programa entero con cortes exactos no terminó: todo junto en el 551D se corta a los 200 s en la tercera vuelta; con pares solos, igual; la pregunta pequeña del 51 (matriz up y tripletes débiles) lleva seis vueltas sin decidir. La imposibilidad en estos dos contenidos queda **abierta**.

**Si se deja μ y se pide todo lo demás** (rangos 3, 3, 3, todos los pares pesados, D = 0 exacto), el μ más tardío que encontré tiene orden efectivo **11** en el 51 y **10** en el 551D40AD725A. Son mínimos garantizados por ejemplo, no el máximo posible.

| μ en GeV (1/√α′ = 1,22·10¹⁸ g_st, g_st ≈ 1,1) | v = 0,1 | v = 0,15 | v = 0,2 | v = 0,3 |
|---|---:|---:|---:|---:|
| orden 11 | 1·10⁷ | 1·10⁹ | 3·10¹⁰ | 2·10¹² |
| orden 10 | 1·10⁸ | 8·10⁹ | 1·10¹¹ | 8·10¹² |

- **Escala alta (10⁹ a 10¹¹ GeV): alcanzable** con v entre 0,15 y 0,2 sin escoger coeficientes. Un solo v común; con los |v|² reales puede cambiar mucho. *Heurístico.*
- **10³ GeV: no** por este camino; pediría v ≈ 0,04 con once vevs. Precio en los dos casos: hay masas de pares y de la primera familia a orden 7 a 16, es decir, muy ligeras.
- **Con H_u protegido**, el término de Kähler H_u H_d v̄² da μ ≈ m₃⸝₂ v² ≈ (0,01 a 0,1) m₃⸝₂: μ queda algo por debajo de las supercompañeras sin ajuste, sea cual sea su escala. *Heurístico*: supone ruptura transmitida por la gravedad; no se ha calculado K.

# Qué pasó con las predicciones

| | predicción | resultado |
|---|---|---|
| P1 | Φ = 0 en todos los U(1) | **se cumple en 169 de 169** contenidos (78 + 91), en enteros |
| P2 | Φ_G = (c + 1) ω en el grupo de etiquetas | **se cumple en 169 de 169**, torsión Z₃ incluida. Ninguna simetría exacta, R o no, da la puerta |
| P3a | por cargas existe conjunto | se cumple en 51 y en 551D40AD725A, con un H_d fijo y un vector. Con productos reales: no encontrado |
| P3b, c | imposible con X(v) = 0, o con la parte leptónica a profundidad 0 | **el programa entero no terminó** (60 s por caso, 2 casos de b en el 51; c no se llegó a ejecutar). Lo que prueba (b) es la identidad exacta de P1, no el programa |
| P3d | la regla de profundidades | se cumple en todas las soluciones del programa (≤ 10⁻¹²; una, con n ≠ 0, salió en una pasada anterior cuyo archivo no guardé) y en enteros en los tres conjuntos de la tabla |
| P4 | la parte n no ayuda | **falsa**: su coeficiente es positivo en alguna dirección en 165 de 169 contenidos. La regla general es m + w = κ·n + (profundidades), con κ en los datos. Los conjuntos de la tabla tienen n = 0 |

Un aviso: la primera pasada de P2 dio una diferencia de torsión en 28 y 51. Era un factor 2 de más en mi código al contar octetes y tripletes; el enunciado ya decía la cuenta correcta. Se corrigió y se repitieron los 169.

# Qué explica y qué no

- **Explica:** por qué nunca sirve buscar vevs con X(v) = 0, ni una simetría Z_N o R exacta; por qué el lado leptónico debe costar más carga que el down; y por qué, si al proteger H_u queda un U(1) que lo ve, algo sin masa hay siempre (caso 2AD64AE1B09D).
- **No explica:** contenido 5 (up de rango 3 con pares L y Q), A6 (1, 2) (up con down), det 192 28:684, ni el contenido 28 de `a2cubed-28-cone` @ edf571f8 (up de rango 3, d pesados y H_u protegido se excluyen hasta 6 vevs).
  La regla no usa la matriz up ni pone límite al número de vevs. En el 28 no aporta la exclusión y **deja sitio** más allá de 6 vevs. En los contenidos 5, 28, 51 y 551D la matriz up aparece en el choque: ahí hay otra causa que no he encontrado.
- **El vacío de 551D40AD725A de `a2cubed-filters-91` @ 38d23f96 no es un contraejemplo:** sus datos dan μ ≈ 4·10⁻⁵ en 1/√α′ (H_u sin proteger) y el octete y el triplete débil sin masa hasta el orden mirado.
- **Mínimo de pares sin masa:** el teorema no predice ninguno. En el 551D mis conjuntos dan 0 pares sin masa con up y down de rango 2; el «dos o más» de `a2cubed-filters` es con up de rango 3. No se contradicen.
- **H_u mezcla:** cubierto. Si el ligero es mezcla, el bloque de ceros de H_u L contiene sus componentes y las de H_d, y la cuenta vale para la pareja de menor X. Un solo vector tiene que prohibir esa pareja.
- **Identidad del 2790**, Σ aᵢ (d̄ᵢ + dᵢ) = Σ cⱼ (H_u + Lⱼ): **no vale para todo emparejamiento** en general. En 51 y 551D40AD725A hay emparejamientos completos de los d con y·(d̄ + d) ≤ 0 y y·(H_u + L) > 0 para todo L. En el 2790 vale para los H_u del top (480 de 480), no para los otros (432 de 480).
  La que sí vale siempre es Φ = 0, porque suma todos los campos.

# Puertas que quedan

| puerta | estado |
|---|---|
| simetría R exacta | cerrada en los 169: W tiene orden 3 y Φ_G deja μ permitido |
| cargas distintas por familia | cerrada: el teorema las admite |
| H_u o H_d mezcla | cerrada para simetrías exactas; en el cero holomorfo no añade nada nuevo |
| cero holomorfo con el U(1) anómalo | **abierta**. La usan 28, 51, 551D40AD725A y 5 |
| up de rango 2 y tercera masa pequeña | 51 (falta solo el up) y 551D (faltan up y down). Hace falta una fuente no holomorfa o no perturbativa |
| una pareja ligera | 51 con dos tripletes débiles ligeros, que sus fuerzas ya pedían bajar |
| condensado oculto | posible por cargas: μ ∝ e^(−2πf/α₃) con f ≥ 0,1 a 0,5 según el conjunto. No he identificado el grupo que lo daría |
| dos o más parejas de Higgs ligeras de carga distinta | fuera del teorema; no mirada |

# Qué es exacto y qué no

- *Symbolic:* el teorema y la regla de profundidades, dadas H1 a H4. *Numerical, enteros exactos:* P1, P2, los vectores y D = 0 de los cinco conjuntos guardados. *Numerical, coma flotante:* órdenes y rangos (programas enteros pequeños con tope de 30 por vev).
- D = 0 usa la parte de Cartan y una componente por multiplete oculto. Los demás generadores ocultos no se han comprobado.
- **No se ha mirado:** F = 0, fuerzas, protón, tamaño real de las masas, regla N, m₃⸝₂, ni si existe un conjunto con todo. «Permitido» no es «presente en W».

# Títulos propuestos (en inglés, solo propuestas)

- **R7110** (symbolic): With Green-Schwarz at levels (2, 2, 10/3), no U(1) or Z_N inside the U(1)s kept by all vevs forbids the mu term if the down and lepton matrices have rank 3 and all other pairs are massive; family-dependent charges included.
- **R7111** (numerical): In all 169 contents (78 of a2cubed, 91 of a2cubed-wide) the anomaly sum fixes [H_u] + [H_d] to the class of W in the full label group, so no exact symmetry, R or not, protects mu under the same hypotheses.
- **R7112** (symbolic, checked on examples): Depth rule for holomorphic zeros: y.(H_u + H_d) equals the depth of the lepton-side determinants minus that of the down-side ones.
- **R7113** (numerical): Content 51 has D-flat sets (Cartan) with H_u protected at every perturbative order and all pairs allowed a mass, with ranks (2, 3, 3); or ranks (3, 3, 3) with two massless weak triplets.
- **R7114** (numerical): 551D40AD725A has such a set with all pairs allowed a mass and ranks (2, 2, 3).
- **R7115** (numerical, a lower bound): With all pairs massive and ranks (3, 3, 3), mu can be delayed to effective order 11 in content 51 and 10 in 551D40AD725A.

# Siguiente paso

Encontrar la identidad que une la matriz up con los tripletes débiles en el 51 (y con la down en el 551D). El programa pequeño `mu_nogo_cuts.py ... momentum up` es la forma de decidirlo. Después, F = 0 y todos los generadores ocultos en el conjunto de 63 vevs.

**Reproducir.** `PYTHONPATH=src:agents/opus-5.5-high/scripts` más `a2cubed_51_cone.py` de `local-a2cubed-51`. Orden: `mu_nogo_identity.py`, `_program.py`, `_sizes.py`, `_maximal.py`, `_refine.py`, `_delay.py`, `_exact.py`. Conjuntos con certificados: `data/mu_nogo_sets.jsonl`.

---
# Enunciado, escrito antes de calcular nada

**Palabras.** Un *vev* es el valor de un campo neutro en el vacío. X es una carga aditiva de los campos: X(F) = y·q_F + n·r_F, con q las cargas U(1), r los tres momentos H bosónicos y nᵢ ≥ 0. W tiene carga −w, con w = n₁ + n₂ + n₃.
Un término F₁F₂(F₃)·vevs solo existe si su carga suma −w. Si X(v) ≥ 0 en todos los vevs, ese término exige X(F₁) + X(F₂) (+ X(F₃)) = −w − δ, con δ ≥ 0. A δ lo llamo *profundidad* del término.
m = X(H_u) + X(H_d). El término μ está prohibido a todo orden si m > −w. Cada campo cuenta con su H_u o H_d ligero; si el ligero es mezcla, se toma la componente de menor X.

**La combinación.** Sea c_F = ½(A₂ + A₁ − (8/3)A₃) de cada campo, con A₃ y A₂ el doble de la suma de índices y A₁ = 2 Σ Y². Sale: Q −1, u 0, d −1, L +1, e +1, H_u +1 (lo mismo sus conjugados), octete −8, triplete débil +2, par (3,2,−5/6) +3.
Con niveles (2, 2, 10/3), Green-Schwarz pide A₃ : A₂ : A₁ = 1 : 1 : 5/3 para toda carga U(1), anómala o no, y 1 + 5/3 − 8/3 = 0. Luego Φ(X) = Σ_F c_F X(F) = 0 para n = 0.

**Regla de profundidades** (*symbolic*, dadas las hipótesis). Hipótesis: (H1) tres familias y pares que ganan masa, todos menos un par de Higgs; (H2) matrices down y de leptones de rango 3 con el H_d ligero; (H3) Green-Schwarz a niveles (2, 2, 10/3); (H4) n = 0. Entonces

> m = δ_e + p_L + p_e + p₃ − δ_d − p_d − p_Q − 4p₈

con δ_e, δ_d las profundidades de los determinantes de Yukawa y p las de los determinantes de masa de cada clase de pares. Los pares comidos por vectores rotos entran con su carga, que es una suma de vevs.
No usa la matriz up, ni que las familias sean iguales, ni cómo se emparejan los campos.
Demostración: se suma Φ campo a campo; cada determinante fija la suma de cargas de sus campos; Σd − ΣL − Σe + ΣQ no depende de H_d.

**Teorema A (simetría exacta).** Si todos los vevs son neutros bajo X (X(v) = 0, simetría exacta, continua) todas las profundidades son 0 y m = 0: **μ está permitido por X**. Vale también para todo Z_N que sea parte de los U(1), aunque sus cargas
dependan de la familia: las profundidades son múltiplos de N y m también. Para el caso continuo hay otra prueba con color solo: D = 0 obliga a A₃ = 0, y con up y down de rango 3 A₃ = −3m.

**Teorema B (qué queda).** Con n = 0, un H_u protegido a todo orden junto a H1–H3 exige un X con X(v) ≥ 0 en todos los vevs y X(v) > 0 en alguno. Con D = 0 eso solo pasa si X tiene parte en el U(1) anómalo, con y·Tr q < 0. No es una simetría:
es un *cero holomorfo*. Los términos leptónicos (Yukawas, pares L y e, triplete) tienen que ser más profundos que los de quark down, y la diferencia es exactamente m.
Con up de rango 3, A₃ = −3m − δ_u − δ_d − p_u − p_d − 2p_Q − … < 0, el signo que pide el término de Fayet-Iliopoulos: **no hay contradicción**, así que B no es un no-go.

**Consecuencias de B.** (1) K no es holomorfo: H_u H_d v̄ᵏ está permitido, y da μ del orden de m_{3/2} vᵏ. (2) e^(−8π²S) tiene carga A₃(X) < 0, así que un condensado con una fracción f del instantón puede dar μ solo si f ≥ m/|A₃| (y f ≤ 1/3 basta si no hay más profundidad).

**Lo que la simetría U(1) no cubre: R y torsión.** En el grupo de etiquetas G₀ (cargas, sectores, r, P_R, módulo cambios de imagen) sea ω la etiqueta de W y Φ_G = Σ c_F [F] ∈ G₀. Módulo el grupo V que generan los vevs, H1 y H2 dan
[H_u] + [H_d] = Φ_G − c ω, con c = suma de c_F sobre los pares pesados (uno por par, +1 por triplete, −4 por octete). μ está permitido por toda simetría exacta, R o no, si Φ_G = (c + 1) ω. Es un cálculo finito por contenido y no depende del vacío.

**Resultado previo.** Lee y otros, arXiv:1009.0905 (abierto), ec. (6)-(7): si la simetría conmuta con SU(5), q(H_u) + q(H_d) = 4R mod 2η, y sin R no puede prohibir μ; arXiv:1102.3595 (abierto), sección 2.1, lo dice también con cargas distintas por familia.
Aquí SU(5) se cambia por tres niveles y dos matrices de Yukawa de rango 3.

# Predicciones a ciegas y criterio

- **P1.** Φ(X) = 0 para toda carga U(1) en los 78 contenidos y en los de la búsqueda ancha que se lean. *Un solo fallo tumba H3 o el enunciado.*
- **P2.** Φ_G = (c + 1) ω en G₀ en todos los contenidos. Donde falle, la diferencia es torsión y ese contenido **sí** tiene una puerta: se da la lista.
- **P3.** Contenido 51 y 551D40AD725A, programa entero sobre todos los conjuntos, un H_u del top protegido, D = 0, todas las masas y las tres matrices de rango 3 por cargas: (a) *existe* conjunto; (b) *imposible* si se exige X(v) = 0 en los vevs;
  (c) *imposible* si las entradas leptónicas (leptones, L, e, triplete) tienen profundidad 0; (d) en toda solución se cumple la regla de profundidades, incluida la parte n con el coeficiente calculado.
  Para el 51, (a) ya lo dijo `local-a2cubed-51`; para 551D no se sabe. Si (b) o (c) salen posibles, el teorema está mal aplicado o es falso.
- **P4.** Los coeficientes de n en la regla no son positivos, de modo que la parte R del vector tampoco ayuda.
- **Tamaño de μ.** Se da m_{3/2} vᵏ (Kähler) con k mínimo leído del conjunto, y f con 1/α₃ = 2/α_st. Vevs en 1/√α′ = 1,22·10¹⁸ GeV g_st. «Alcanzable» = 10³ GeV, o 10⁹–10¹¹ GeV, con v entre 0,1 y 0,3 sin elegir coeficientes.

**Lo que no promete.** No explica por sí solo los fallos de 5 (solo up, L y Q) ni de det 192 28:684 (sin Yukawas down). «Permitido por cargas» no es «presente en W».

# Segunda predicción, escrita antes de leer los datos de `a2cubed-filters` @ e195485e

El encargo cuenta tres hechos de esa rama: en B8CDD4279DA2 y 551D40AD725A un H_u protegido y una up de rango 3 aparecen juntos, siempre con dos o más pares sin masa; en 2AD64AE1B09D proteger H_u deja un U(1). No he abierto sus datos ni sus comentarios.

- **El teorema no predice los pares sin masa de los dos primeros, ni un mínimo.** Con cargas solas el mínimo es 0: mi programa ya tenía en 551D conjuntos con D = 0, H_u protegido y todo «no prohibido por ese vector». Decir ahora que los predecía sería falso.
- **Lo que sí añado:** «no prohibido por un vector» es más débil que «hay un producto». En esos conjuntos los productos reales, con la regla del momento H (mᵢ ≥ 0), dan menos rango. La causa que propongo es esa regla, no las cargas.
  Prueba: programa con cortes exactos (cada entrada sin producto trae un vector que la prohíbe, y ese corte vale para todos los conjuntos). Si termina en «imposible» con los nᵢ y es posible sin ellos, la propuesta se confirma. Si hay conjunto completo, las búsquedas se quedaron cortas.
- **2AD64AE1B09D:** si el U(1) que queda es X y X(H_u) + X(H_d) ≠ 0, el teorema A obliga a que falle al menos un determinante: un par sin masa, o rango < 3 en down o leptones. Uno como mínimo; no predice más.
# Segunda parte: corrección y criterio, escritos antes de calcular (2026-12-25)

**Corrección de R7115.** El orden 10 del 551D40AD725A está mal. Los dobletes ligeros de ese conjunto son sobre todo H_u 125.0; el H_u del top (51.0), dejado solo como ligero, da orden **7**. Las matrices up se contaron con 51.0, así que ese conjunto no vale como ejemplo de orden 10.
El 11 del contenido 51 sí es del H_u del top (172.0): dejar ligero cualquier otro cuesta 4 o menos.

**Pregunta 1: orden máximo de μ, con H_u mezcla.** La matriz de masas M (H_u × L) tiene entradas v^k, k = menor número de vevs permitido. Sea F el coste del mejor emparejamiento completo y c(h) el del mejor que deja solo a h.
- El H_u ligero contiene a h con tamaño v^a(h), a(h) = c(h) − min c, y el orden efectivo de μ es F − min c.
- Se exige a(h) = 0 para un H_u con top cúbico. *Puro*: la matriz up usa solo ese h. *Mezcla*: usa todos los h, cada uno con coste añadido a(h).
- H_d es la columna que completa el emparejamiento de menor coste; con las demás L ligeras solo se añaden términos, que no bajan el rango genérico.
- Se piden rangos 3, 3, 3, todos los pares, D = 0 de Cartan con |v|² > 0. Es una búsqueda: da **mínimos garantizados por ejemplo**. No daré un máximo salvo que un programa lo demuestre.
- *Predicción:* la mezcla no sube el orden en más de 2, porque los H_u con a(h) grande apenas ayudan a la matriz up.

**Pregunta 2: ¿vale la identidad del 2790 para todo emparejamiento?** Por el lema de Farkas, la identidad vale para un emparejamiento σ de los d si y solo si no hay y con y·(d̄ᵢ + d_σ(i)) ≤ 0 para todo i e y·(H_u + Lⱼ) > 0 para todo j.
Un programa entero pequeño busca a la vez y y σ. «Imposible» = vale para todos (coma flotante, |y| ≤ 1, margen 0,01). Se hace para los H_u del top en los 169, el 2790 y A6.
Variante *signo*: además y·Tr q < 0, necesario para D = 0. Variante *todos los pares*: emparejamiento de todas las clases, no solo d.
- *Predicción:* no es el mecanismo general. Falla en 51 y 551D (ya visto) y espero que falle en la mayoría. Si falla en menos de la mitad, me equivoco.
- Donde valga, H_u protegido y d pesados son incompatibles a todo orden: ese contenido queda cerrado para la puerta holomorfa.

**Pregunta 3:** Φ = 0 en 2790 y A6. Si falla, el teorema no se aplica allí.

# Tercera parte: qué queda por hacer, escrito antes de calcular (2026-12-26)

Sigo yo (Opus 5.6); la otra sesión paró. IDs R7893 a R7899. M1 = 551D40AD725A, M2 = 0D0A9B9832EE, M6 = E16B8B00F3E2.
Leído: secciones 200 a 243 de la nota, `mu-nogo-check`, `zero-scan`, `parity-ceiling`, `plane-exchange`, `z4r-e16b`, `z3xz6-2790`, los criterios y programas subidos de `generic-count` y #857.

**La pregunta de la clase A₂³ ya está contestada: sí caben juntos.** R7370 da 72 de 205 contenidos con μ = 0 a todo orden, todos los pares con masa, rangos 3, 3, 3 y D = 0. R7384 lo da además con una simetría R exacta (W → −W) en M6 y en el contenido 10.
Por eso no termino el programa entero de la primera parte ni el barrido «todo emparejamiento» de los 169: buscaban una imposibilidad que no existe.

**Lo que nadie ha contestado y sí hago:**

1. **M2.** `zero-scan` se quedó en up de rango 2 en 60 s, y `parity-ceiling` en 2, 1, 1 con paridad. ¿Es M2 una excepción? Búsqueda más larga, sin paridad y con ella.
2. **Z₃ × Z₆ (2790 (2, 0), A6 (0, 0), A6 (1, 2)).** Solo hay respuesta con paridad y H_u puro. Falta sin paridad y con H_u mezcla.
3. **Una condición necesaria que cubra las mezclas**, para que «imposible» signifique algo. Si μ = 0 a todo orden, ningún emparejamiento completo H_u × L existe. Tomo la pareja (h, j) que sobra con menos vevs.
   Con ella, un covector Y con Y·(h + j) > 0, Y ≥ 0 en los vevs y Y·Tr q < 0 obliga a: emparejar todo lo demás con carga ≤ 0, y matrices up con h y down y leptones con j, también ≤ 0. Es un solo programa con h, j e Y libres. «Imposible» excluye la protección por covector para *cualquier* conjunto de vevs, mezclas incluidas. No excluye un hueco.
4. **Segundo código** para los certificados de `zero-scan` (R7370 dice «sin comprobar por otro código»): productos, covectores y D = 0 en enteros.
5. **F = 0 para coeficientes generales** en los conjuntos completos que salgan en M2, con la prueba de rango de `parity-ceiling`.

**Qué cambia en los criterios viejos.** Los rangos se cuentan con la regla N y el momento derecho completo. Los ceros exactos de `coefficient-rule` pueden quitar términos: se dice dónde se han impuesto. Los números elegidos y los pares ligeros no descartan nada. No hay sorteos de coeficientes ni puntos numéricos; «permitido» no es «distinto de cero».
**Predicciones.** (1) M2 se completa sin paridad; con paridad, no lo sé. (2) 2790 sigue imposible sin paridad para el H_u del top puro, y con mezcla lo decide el programa. (3) La F general falla en la mayoría de los conjuntos completos.
**Fin:** cuatro horas, o cuando los cinco puntos tengan respuesta o un «abierto» con motivo.
