# Masas a un lazo de los escalares del 2532, protón y B − L

Tarea `scalar-masses-2532`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Punto: el racional interior con 226 fermiones («plane»), sin taquiones a nivel árbol.

## 1. Resultado

1. **Conflicto con el experimento, si B − L queda sin romper.** El fotón extra sin masa se acoplaría con g_X ≈ 0,40 (para g_a = 0,5), más que el electromagnetismo. El límite para una fuerza de largo alcance de tipo B − L es de 0,9 · 10⁻²⁴ e (arXiv:1809.04991). Sobran 24 órdenes de magnitud. Ningún vev D-plano y neutro lo evita.
2. **El 2532 no es estable a un lazo en este punto: rompe color.** Los escalares con la masa² más negativa son dos uᶜ de cargas opuestas (−53 y −47 en unidades de g_a² M_s²/48π²). Juntos forman una dirección D-plana, así que los términos D no los frenan. Los siguen un neutro (−45), dos eᶜ (−40) y un doblete (−38). *numerical*
3. **El método sirve para otros modelos.** La función a dos puntos de los escalares con giro Z₂ se calcula exacta en el toro, sin cortes ni estimaciones en la parte de cuerdas. Da toda la torre de estados. La receta está en la sección 3.
4. **El cálculo fija el signo y el tamaño del término de Fayet e Iliopoulos (FI): es el estándar, m² = + g_a² (M_s²/48π²) q·Tr q.** Es una deducción propia, sección 4. Coincide con `fi-sign-p`.
5. **Protón contra pares extra.** Con W y la carga anómala T solos no hay ningún Z_N intermedio. Con las demás reglas de selección sí hay elecciones intermedias, pero ninguna de las encontradas es D-plana. La mejor deja sin masa 1 par d, 1 L y 1 eᶜ y prohíbe los cuatro contactos.
6. **El N del modelo S existe en el 2532:** es el neutro (1,0), con carga U(1)′ igual a 5. **No he calculado el signo de su masa.** Encenderlo solo no basta: siguen sin masa los 3 pares d y los 3 L.

## 2. Las masas

Unidades: g_a² M_s²/48π², con g_a el acoplo de SU(3) y M_s² = 1/α′. El **polo** es la parte del término D (R6078). El **resto** es lo nuevo. El margen viene de la parte τ₂ > 3 de la integral.

| campo (índice, sector) | T | polo | resto | **m²** |
|---|---:|---:|---:|---:|
| **uᶜ** (292) | 0 | −2,4 | −50,2 | **−52,7 ± 4** |
| **uᶜ conjugado** (228) | 0 | +2,4 | −49,8 | **−47,4 ± 4** |
| neutro (276) | −24 | −18,0 | −26,5 | **−44,5** |
| eᶜ y su conjugado (289, 231) | 0 | 0 | −39,9 | **−39,9 ± 6** |
| doblete tipo Higgs (192) | 18 | −4,0 | −33,7 | **−37,8 ± 4** |
| neutros (237, 280) | −24 | −15,4 | −15,9 | **−31,3** |
| doblete (208) | −18 | +4,0 | −26,4 | **−22,4 ± 3** |
| neutros (251, 272) | 0 | 0 | −18,4 | **−18,4 ± 5** |
| dᶜ (261, 275) | 12 | +7,8 | −15,1 | **−7,3 ± 1** |
| dᶜ (285) | 12 | +5,2 | −12,0 | **−6,8** |
| neutros (252, 265) | 0 | −0,7 | −5,9 | **−6,6 ± 3** |
| neutro con W = 6 (274) | 0 | −7,8 | +3,8 | **−4,0 ± 1** |
| Q (222) | −6 | −0,4 | −2,7 | **−3,2** |
| neutros (255, 263) | 0 | +0,7 | −3,8 | −3,1 ± 3,5: **sin signo** |
| Q (198, 206) | −6 | +2,2 | −0,3 | **+1,9 ± 1** |
| neutros (259, 267) | 0 | −1,1 | +14,4 | **+13,4** |
| neutros (250, 273) | 0 | +0,9 | +18,3 | **+19,2** |
| neutros (253, 264) | 0 | +0,2 | +25,1 | **+25,2** |

Son todos los escalares sin masa de θ³ y θ³h: 28 multipletes. Los módulos del toro van de −90 a +6 en estas mismas unidades.

**La lista de `cubics-2532`.** Sus B son, con los índices de aquí:

| B | índice aquí | m² |
|---|---:|---:|
| 227, 248 | 251, 272 | −18,4 |
| 228, 241 | 252, 265 | −6,6 |
| 231, 239 | 255, 263 | sin signo |

Con m² < 0 en cuatro de los seis, **el origen cae ya a segundo orden** en este punto. Sus A (23, 25, 27) son los (1,0). No los he calculado: tienen un giro de orden 6. Su parte del polo es positiva, de +4,2 a +4,5, pero el resto va de −50 a +25 en los campos calculados. **El signo de A sigue abierto.** Tampoco están los (5,1) ni los (0,0). No he hecho para ellos la estimación con estados ligeros.

**Por qué caen los que caen.** En los campos con margen grande la integral crece con τ₂. Es la señal de un lazo con un escalar sin masa y uno ligero, los H de θ²h. A este punto les corresponde α′m² = 1/12. Es el mismo intercambio que da el cuártico negativo de `cubics-2532`. *heuristic.*

## 3. El método

**Qué se calcula.** Dos vértices del escalar en el toro, con momento cero. Cada uno lleva un campo de giro Z₂ para 8 direcciones izquierdas y 4 derechas, y una exponencial con la carga q (q² = 1).

1. **Vértice.** En la imagen 0 y a momento cero es la suma de dos piezas: excitar el plano 1 o excitar el plano 3. Cada una pesa ½.
2. **Direcciones giradas.** El peso de un momento p pasa de e^{iπτp²} a e^{iπΠ(z)p²}. Π sale de integrar una razón de funciones theta desde z = 0. Los periodos del corte se calculan con la regla del trapecio.
3. **Suma de la red.** 248.832 clases, agrupadas en dos factores. Toda la torre entra, también los estados con masa de cuerda.
4. **Otros sectores.** Bastan los pares sin θ y con θ². Los demás salen por invariancia modular. Los desplazamientos z → z + 1 y z → z + τ dan las potencias impares de θ.
5. **Integrales.** Primero en z, con continuación analítica en z = 0. Después en τ.
6. **Escala.** La energía del vacío del mismo modelo, derivada dos veces respecto a los módulos del toro, fija el factor y el signo. No queda ninguna constante libre.

**Cuatro trampas.** Cada una me dio números equivocados antes de corregirla:

* **El estado del campo de giro.** En el plano 1 hay dos y θ² los distingue. Cada escalar usa uno. Lo decide q·h: 0 o ⅓, módulo ½. Con el equivocado, la función no vuelve a su valor en z → z + 2τ. Falla por un factor √3.
* **Potencias fraccionarias en z = 0.** Además de |z|⁻⁴ hay |z|^{p²−4}, con p² los momentos nulos cortos de la red. Aquí el primero es p² = 3/2. Ignorarlo movía las masas unas 5 unidades.
* **Puntos de integración fijos.** Los puntos z no deben depender de τ₁. Así se cancelan uno a uno los términos no físicos, que llegan a 10⁷ frente a un resultado de 10⁴.
* **La cola τ₂ > 3.** Con un H ligero no es constante. La extrapolo con α′m² entre 1/12 y 1/3. Es el mayor error de la tabla.

**Comprobaciones**

| prueba | resultado |
|---|---|
| identidades de funciones theta | 2 · 10⁻¹⁶ y 5 · 10⁻¹⁴ |
| orbifold supersimétrico: el resto debe ser cero | 7 · 10⁻¹⁵ y 4 · 10⁻¹⁴ |
| invariancia modular, T y S | 4 · 10⁻⁸ y 2 · 10⁻⁸ |
| las dos componentes de un doblete y las tres de un triplete | iguales a 2 · 10⁻⁹ |
| parte del término D, función a dos puntos frente a la de un punto | −519,0 y −520,7; 61,8 y 62,3 |
| seis pares de campos equivalentes, calculados en dos tandas | iguales, a la precisión de la tabla |
| el doble de puntos en z, un nodo de τ, cuatro campos | cambia menos del 0,5 %, unas 0,1 unidades de masa |

**Qué hace falta en P2, P3 y S5.** El código sirve tal cual si el escalar viene de un sector con giro Z₂ y el modelo es de esta familia: cambia la red, las fases y la lista de momentos cortos. Con giros de orden 3 o 6 el esquema es el mismo, pero los periodos del corte son otros y hay más de un término en la integral de Π. *conjecture hasta hacerlo.* Coste: de 5 a 10 minutos por punto τ, 14 puntos, un proceso y menos de 1 GB para 14 campos.

## 4. El signo del término FI

**Cómo se fija.** Con momento k, el vértice añade una pieza con peso √(α′k²/2). Su función a dos puntos contiene

(α′k²/2) · 4π² ⟨(q·p)(r·n)⟩ · |z|^{−2−α′k²},

con q·p la corriente izquierda y r·n la derecha. La integral en z da −2π/(α′k²). El momento se cancela y queda un número finito, con signo. Las dos piezas del vértice tienen norma positiva, así que el signo relativo no es una elección. El signo global es el de la energía del vacío. Resultado:

**m² = + g_a² (M_s²/48π²) Σ r_i (q·D_i).**

En un modelo supersimétrico los tres D_i valen −Tr q y el escalar de un multiplete izquierdo tiene Σr = −1. Queda **m² = + g_a² (M_s²/48π²) q·Tr q**: un campo con q·Tr q < 0 tiene masa² negativa. *symbolic, con el término 4π²⟨(q·p)(r·n)⟩ comprobado por código.* No he abierto una referencia de cuerdas para el tamaño.

**Aviso sobre R6078.** Su fórmula es correcta si g es el acoplo gauge. La energía del vacío usa g² = 2g_a², porque las corrientes tienen nivel 2. Por eso su comparación «los módulos van de −45 a +3 en las mismas unidades» no era justa: en unidades de g_a² van de −90 a +6.

**Con el signo contrario** cambiarían las columnas del polo, no las del resto. Los dos uᶜ, los dos eᶜ y el doblete seguirían por debajo de −29. Los neutros de T = −24 quedarían en −8,5 y −0,5. **La conclusión de que rompe color no depende de este signo.**

## 5. Qué vevs se encienden

Minimizo Σ m²|φ|² más los términos D, con como mucho una componente encendida de cada multiplete. *heuristic: faltan los términos F, los cuárticos a un lazo y los campos (1,0), (5,1) y (0,0).*

| campos permitidos | resultado |
|---|---|
| todos los calculados | cae por uᶜ + uᶜ conjugado (228 y 292), sin freno D: rompe color e hipercarga |
| solo neutros | cae por 251 + 272, también sin freno; conserva color, débil, Y, B − L, W y T |
| solo el uᶜ 292 | V = −1387, |φ|² = 53 M_s²/48π² |
| solo el neutro 276 | V = −992, |φ|² = 45 M_s²/48π² |

* **Primero va el uᶜ, no un neutro.** Y y color no se conservan.
* **Entre los neutros,** los que mandan (251, 272 y los tres de T = −24) conservan W. El campo que rompe W, el 274, tiene −4. De las dos familias de vevs, el lazo prefiere la que **conserva W**: la que protege el protón y deja sin masa 3 d y 3 L. No arregla el modelo, porque caen antes los campos con color.
* **Dónde acaba la caída no lo sé.** En las direcciones sin freno hacen falta los cuárticos a un lazo.

## 6. Protón contra pares extra

Todas las reglas de selección forman un grupo exacto, Z¹¹ × Z₁₂. Un operador está permitido si su clase está en el subgrupo que generan los vevs. Lo miro para las combinaciones que de verdad quedan sin masa.

**Solo con T y W: imposible.** Las masas de los pares piden (T, W) = (24, −2) para d y (24, 2) para L.

* Su diferencia es (0, 4), que es la carga de QLūᶜd̄ᶜ.
* Dos veces la de L menos la de d da (24, 6), que es la de QQQL.
* Quedan prohibidos uᶜuᶜdᶜeᶜ y QQūᶜēᶜ, por una paridad.

Cualquier Z_N de T y W que deje pesar a los dos tipos de pares permite QLūᶜd̄ᶜ y QQQL. *symbolic.*

**Con todas las etiquetas.** Q, uᶜ, dᶜ, L, eᶜ: pares que siguen sin masa.

| vevs | Q, uᶜ, dᶜ, L, eᶜ | contactos entre los fermiones sin masa | Yukawas up, down, leptón (un doblete) |
|---|---|---|---|
| A (D-plano, conserva W) | 1, 0, 3, 3, 1 | QQūᶜēᶜ, solo con el eᶜ extra | 2, 2, 3 |
| todos los D-planos | 0, 0, 0, 0, 0 | los cuatro | 3, 3, 3 |
| A + los tres (1,0) | 0, 0, 3, 0, 1 | uᶜuᶜdᶜeᶜ, solo con los d extra | 3, 3, 3 |
| **ejemplo 1**, ocho vevs | **0, 0, 1, 1, 1** | **ninguno** | 2, 3, 3 |
| ejemplo 2, ocho vevs | 0, 0, 0, 2, 1 | ninguno | 0, 0, 3 |

Ejemplo 1: campos 14, 48, 50, 136, 140, 146, 237, 241. Ejemplo 2: 17, 46, 50, 142, 158, 162, 237, 294.

* **D-planos.** He hallado 958 conjuntos mínimos. Los 912 con un campo (5,1), necesario para las masas, llevan el de W = 6 y permiten algún contacto. Tampoco encontré ninguna unión limpia en 4.000. *numerical, búsqueda no exhaustiva.*
* **No D-planos.** Los dos ejemplos usan dos neutros (1,0) y uno de T = −24. No sé si algún potencial los elige.
* No he encontrado ningún conjunto que dé masa a todos los pares y prohíba los cuatro contactos. No está demostrado que no exista.

**El U(1)′ del modelo S.** Se escribe con las cargas del 2532: 3U′ = (5/24) T − 3Y + (15/4)(B − L). Da 2 para Q, uᶜ, eᶜ, −1 para dᶜ, L y 5 para νᶜ.

* Entre los neutros solo lo llevan los tres (1,0), con +5, y los tres (3,1) de T = −24, con −5. Los demás tienen 0.
* **El N es el (1,0):** tiene las cargas del νᶜ. Son los A de `cubics-2532`.
* N solo, con cualquier conjunto D-plano sin T, deja sin masa los 3 d y los 3 L en 3.000 pruebas de 3.000. Faltan los campos de T = −24. Con los dos sí hay elecciones intermedias, que son los ejemplos de la tabla. **No se repite aquí lo que se esperaba en el vacío I de S.**
* De los dos portadores de U′, los de T = −24 tienen masa² negativa. El signo del (1,0) está abierto.

## 7. B − L

**Acoplo.** k_Y = 10/3 y k_{B−L} = 16/3. La combinación sin mezcla con Y es X = B − L − (4/5) Y, con k_X = 16/5. Entonces g_X = g_a √(2/k_X): 0,40 si g_a = 0,5 y 0,55 si g_a = 0,7. Son de 1,3 a 1,8 veces e.

**Quién la rompe sin tocar el Modelo Estándar.** Solo los tres neutros (1,0). Llevan todos B − L = +1 y no hay otro neutro con el signo contrario, así que no son D-planos: queda un término D. Los dobletes con B − L también la rompen, pero solo a la escala débil. Eso daría un Z′ ligero con acoplo grande; no he abierto los límites de aceleradores.

**Masa de νᶜ.** Con los (1,0) solos, el término de Majorana está prohibido a todo orden. Con los vevs de A y los (1,0) está permitido para las nueve entradas, y ningún νᶜ queda sin masa (68 fermiones neutros, 21 sin masa, ninguno con parte de νᶜ). Con un solo (1,0) también basta. Los cuatro contactos de las familias siguen prohibidos. *numerical, reglas de selección: cotas superiores de los rangos.*

## 8. Estado y límites

| afirmación | estado |
|---|---|
| masas de los 28 multipletes de θ³ y θ³h | numerical, un lazo, un punto |
| cola τ₂ > 3 | heuristic, con el margen de la tabla |
| signo y tamaño del FI | symbolic, con comprobación numérica |
| qué vevs se encienden | heuristic |
| no hay Z_N intermedio con T y W solos | symbolic |
| ejemplos intermedios | numerical, reglas de selección |
| ningún conjunto D-plano limpio | numerical, no exhaustivo |
| conflicto de un B − L sin romper | numerical el acoplo; literature el límite |

* Todo es en el punto de 226 fermiones. En un punto genérico cambian las masas; no lo he calculado.
* Las masas suponen que el origen es un punto estacionario en los módulos del toro.
* `quartic-ec` deja aparte el 2532 como vacío estable ya a nivel árbol. Esto lo confirma por otra vía, a un lazo.

## 9. Para el registro

> *Model 2532 at the point with 226 fermions: full one-loop masses of the 28 massless scalar multiplets of the theta^3 and theta^3 h sectors, from the exact torus two-point function of Z2 twist fields. The most negative are two u^c-like triplets with opposite charges, a D-flat pair, so the origin breaks colour.* — numerical

> *The momentum pole of the same two-point function fixes the one-loop D-term mass m^2 = +g_a^2 M_s^2/(48 pi^2) sum_i r_i q.D_i, which for D_i = -Tr q is the standard Fayet-Iliopoulos sign and size.* — symbolic

> *Model 2532: no Z_N of the anomalous charge T and W allows masses for both the extra d and L pairs and forbids QQQL and QLu\*d\*. With all selection rules there are non-D-flat sets of vevs that forbid the four contacts and leave one d, one L and one e pair.* — symbolic (T, W); numerical (examples)

> *Model 2532: unbroken B-L gives a massless vector with coupling above e, excluded by 24 orders of magnitude (arXiv:1809.04991). Only the three (1,0) scalars break it without breaking the Standard Model group; together with the D-flat set A they allow Majorana masses for the three right-handed neutrinos.* — numerical, literature

## 10. Reproducir y siguiente paso

`PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/e6_scalar_masses_2532.py` imprime la tabla y los vevs en segundos. `--check CACHE` hace las comprobaciones. `--build CACHE` rehace los datos en unas 4 horas. `CACHE` necesita `orb0.pkl` y `energy2532.pkl`. El protón: [`e6_proton_masses_2532.py`](../scripts/e6_proton_masses_2532.py), unos 5 minutos. Datos: [`e6_scalar_masses_2532.json`](../data/e6_scalar_masses_2532.json) y [`e6_proton_masses_2532.json`](../data/e6_proton_masses_2532.json). Parte de los nodos se calculó con una primera versión del disco en z = 0 y se corrigió después; los campos repetidos con la versión final dan lo mismo.

**Siguiente paso exacto:** aplicar `Corr` a un escalar con giro Z₂ de P2, P3 o S5: cambiar `Lattice`, la regla de `state` y `POWERS`, y pasar primero `check`. Si el escalar que decide tiene giro de orden 3 o 6, escribir los periodos de ese corte en lugar de `line` y `arc`.
