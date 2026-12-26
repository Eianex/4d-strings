# ¿Por qué un H_u protegido choca con las tres familias y los pares pesados?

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
