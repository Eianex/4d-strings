# El valle del modelo P: cuártico, masas a un lazo, umbral del taquión y protón

Rama `opus-5.5-high/valley-p`. Unidades: M_s² = 1/α'; m₃/₂ es la masa del gravitino; g, el acoplo gauge.

## 1. Resultado

1. **El valle no es el fondo del potencial completo.** Sigue siendo un mínimo en los 15 módulos del toro, y se conserva el Modelo Estándar. Pero el cuártico a nivel árbol tiene direcciones de bajada lejos del origen y, si el término FI tiene el signo habitual, hay escalares cargados con masa² negativa: un eᶜ (selectrón derecho) y un doblete con número leptónico. *numerical, orden dominante en m₃/₂*
2. **La causa de esas masas es el término de Fayet–Iliopoulos (FI) del U(1) anómalo. Su signo está sin comprobar y decide este punto.** Da masas² de orden g² M_s²/48π² que no dependen de m₃/₂. La rotura de supersimetría empuja en sentido contrario, pero solo con g² m₃/₂². Encender escalares neutros no lo arregla en el valle.
3. **El cuártico falla en direcciones D-planas.** Par a par, el peor valor es λ = −0,894 en el valle, y cruza el límite de −1 en m₃/₂ ≈ 0,339 M_s. Pero con dos B de cargas opuestas encendidos por igual, la masa² de A es negativa a nivel árbol: −0,144 g² (|B|² + |B′|²) en el valle. Es pequeña y se anula cuando m₃/₂ → 0. *numerical*
4. **El taquión neutro empieza en m₃/₂ ≈ 0,404 M_s y no fija la masa del gravitino.** Conserva el Modelo Estándar y B − L. Cerca del umbral no hay punto estacionario: las dos fuerzas empujan en el mismo sentido. *heuristic, con números calculados*
5. **Protón: ninguna simetría Z₂, Z₃, Z₄ o Z₆ lo protege si todas las parejas sobrantes ganan masa.** Es un barrido completo de esas simetrías, con vevs neutros D-planos. No es una demostración para cualquier orden. *numerical*

> **Corrección del 23 de diciembre, al integrar.** El programa del cuártico tenía otros dos fallos, comunes con el del 2532: faltaba un trozo finito, q_A·q_B/12, y una función de `scipy` falla cerca de x = e^{±iπ/3}. Los λ de la sección 2 están recalculados: −0,894 en vez de −0,955 en el valle. Además, λ > −1 no basta: con pares D-planos la suma sale negativa. El punto 3 lleva ya las dos cosas.

> **Segunda corrección del 23 de diciembre.** Faltaba el término |A|²BB′ sobre el par D-plano. En el valle la suma pasa de −0,144 a **−0,211**, y al bajar m₃/₂ se apaga como una exponencial. Además, θ con θh también intercambia el H ligero de θ²h, no solo estados de h. Detalle: [`quartic-ec.md`](quartic-ec.md).

## 2. Cuártico a nivel árbol

Los escalares de θ y θ³ viven en los dos extremos de un segmento. Los de un extremo conservan una supersimetría y los del otro, otra distinta. Para un par A, B de extremos opuestos el potencial es

V₄ = ½ g² (|A|⁴ + |B|⁴) + g² λ |A|² |B|².

Si λ < −1, V₄ baja sin límite cuando crecen los dos a la vez.

λ tiene dos partes. La primera viene de las cargas y vale −q_A·q_B. La segunda viene de intercambiar escalares H de θ²h, que se enrollan en la dirección ligera. Siempre es negativa, y crece al bajar la masa de H.

| m₃/₂ / M_s | λ más negativo | con un par D-plano, (λ + λ′)/2 | α′ m² del H más ligero |
|---:|---:|---:|---:|
| 0,158 | −0,750 | −0,0004 | |
| 0,224 | −0,761 | −0,010 | |
| 0,300 | −0,848 | −0,098 | |
| **0,316** | **−0,894** | **−0,144** | 0,890 |
| 0,332 | −0,958 | −0,208 | 0,675 |
| 0,339 | −1,001 | −0,251 | |
| 0,346 | −1,053 | −0,303 | 0,497 |
| 0,354 | −1,118 | | 0,420 |
| 0,374 | −1,478 | −0,728 | 0,224 |
| 0,400 | −7,50 | | 0,025 |

* **Un control nuevo:** con m₃/₂ pequeña λ tiende a −q_A·q_B = −0,75, el valor supersimétrico, con error 5 · 10⁻⁴. La primera versión daba −0,813.
* Par a par, λ = −1 en m₃/₂ = 0,339 M_s.
* El par peor tiene q_A·q_B = 0,75. Aparece igual con dos neutros, (5,1) y (3,0), y con dos dobletes.
* Los pares se eligen con una estimación (cargas más polo de H) y se calculan exactos los tres primeros de cada masa. No he calculado los 1.000 y pico pares.

**Las direcciones D-planas.** Un B y un B′ de θ³, neutros bajo el Modelo Estándar y con cargas q y −q, encendidos por igual, no cuestan energía a cuarto orden. Ningún campo de θ⁰ tiene las cargas para acoplarse a ellos, así que tampoco hay término F de ese tipo. Sobre esa dirección las cargas se cancelan, q_A·q − q_A·q = 0, y queda solo el intercambio, que es negativo: **la suma siempre sale negativa.** Hay tres pares neutros así, (215, 223), (216, 222) y (217, 219), y también con campos con carga en los dos extremos. El valor es −0,144 en todos.

**Qué significa.** m²(A) = −0,288 g² b², con |B| = |B′| = b. Si un lazo da a A una masa² de c · g²M_s²/48π², la bajada empieza en b ≈ 0,09 √c M_s. El valle puede ser un mínimo local cerca del origen, pero hay caída detrás de una barrera baja. *No he calculado ni la barrera ni el final.*

* **Falta:** los pares θ con θh y θ³ con θ³h. Sus H, de θ⁰h, son más pesados cerca del umbral (0,71 frente a 0,02 con m₃/₂ = 0,400), así que espero menos peligro. *conjecture*

Comprobaciones: los dos canales coinciden a 10⁻⁵; el resultado no depende del corte a 10⁻⁹; cambiar la cota de momentos de 12 a 16 mueve λ en 0,002.

## 3. Masas a un lazo

**Qué se suma.** Con m₃/₂ pequeña solo circulan por el lazo los campos de cinco dimensiones. Cada escalar A recibe tres trozos:

m_A² = (acoplos a esos campos, siempre positivo) + (término D, con las cargas de esos campos) + (g² M_s²/48π²) q_A·T.

T es la suma de las cargas de todos los fermiones, T = Tr q, y T² = 48. El último trozo es el de Fayet–Iliopoulos (FI). Los dos primeros van con m₃/₂².

Para un solo vector sin masa, el primer trozo es 7ζ(3) g² C/(16π⁴) · (1/R)², con 1/R = 2 m₃/₂. Coincide con la fórmula publicada para escalares del borde (hep-ph/9810410, abierta; también da signo positivo al Yukawa entre borde e interior).

**En el valle, m₃/₂ = 0,316 M_s.** Unidades: g² M_s²/48π².

| campo (sector) | q·T | rotura SUSY | total en el origen | con vevs neutros |
|---|---:|---:|---:|---:|
| **doblete, B − L = −1 (3,1)** | −3 | 0,42 | **−2,58** | **−2,84** |
| **eᶜ (1,0)** | −2 | 0,50 | **−1,50** | **−1,32** |
| neutro, B − L = 1 (1,0) | −2 | 0,97 | −1,03 | se enciende |
| doblete, B − L = 0 (5,1) | −1 | 0,91 | −0,09 | 0,51 |
| L (1,0), dos | −2 | 2,2 y 3,6 | 0,21 y 1,59 | −0,14 y 1,07 |
| uᶜ, dᶜ (1,0) | −2 | 2,6 | 0,56 y 0,60 | 0,73 y 0,60 |
| otros dᶜ y uᶜ | de −1 a 2 | de 0,9 a 4,4 | de 0,94 a 6,4 | de 0,94 a 6,6 |
| Q, las 18 componentes | 1 | 4,88 | 5,88 | 5,97 |

* **Ningún squark es negativo en el valle.** Sí lo son los uᶜ y dᶜ de (1,0) con m₃/₂ ≤ 0,25 M_s, porque el término FI no baja y la rotura de supersimetría sí.
* **El eᶜ excluye el valle como mínimo.** Si se enciende, el fotón gana masa.
* **¿Se rompe la fuerza débil por radiación?** El escalar cargado bajo SU(2) más negativo es un doblete, pero tiene número leptónico: se parece a un sneutrino, no a un Higgs. El Higgs más ligero de verdad (B − L = 0) está casi en cero. El signo lo pone el término FI, no el quark top.

**Vevs neutros.** He minimizado el potencial de términos D, masas y FI encendiendo solo neutros. Es un problema convexo, con un único mínimo.

| m₃/₂ | V (24 = nada encendido) | negativos que quedan |
|---:|---:|---|
| 0,02 | 0,36 | L, dᶜ, eᶜ y dobletes, de −0,003 a −0,03 |
| 0,10 | 8,9 | los mismos, hasta −0,67 |
| 0,20 | 21,4 | los mismos, hasta −2,4 |
| **0,316** | **23,5** | eᶜ −1,32; doblete −2,84; L −0,14 |
| 0,40 | 23,9 | eᶜ −0,98; doblete −2,60 |

* En el valle solo se enciende un neutro. La rotura de supersimetría hace caros los demás, y el FI se queda casi sin cancelar.
* Los vevs que se encienden no dan masa a los campos negativos: ningún acoplo de tres campos lo permite, a ninguna de las masas de la tabla.
* Si se permiten también los componentes neutros de los dobletes, el eᶜ baja a −1,92.
* Si se permite todo, se encienden eᶜ, el doblete y cuatro neutros (V = 12,5), sin color. Esto último es orientativo: faltan los términos F y los términos D no diagonales.
* En el punto genérico salen los mismos dos campos negativos: eᶜ −0,95 y doblete −1,33 con 0,316.
* **Con m₃/₂ ≲ 0,03 M_s el caso queda abierto.** Los negativos son tan pequeños que una masa supersimétrica con dos vevs podría taparlos. Pero V no se detiene en esas masas.

**Tamaño.** Este potencial es unas 10⁻⁵ g² M_s⁴; la V del valle es −3 · 10⁻³ M_s⁴. Por eso no mueve apenas los módulos.

**Lección para otros modelos.** Con un U(1) anómalo hay que pedir una de estas dos cosas: que cada escalar cargado con q·T < 0 tenga bastantes acoplos a campos 5D ligeros, o que los neutros cancelen el FI sin coste. Un modelo con Tr q = 0 no tiene el problema.

## 4. El taquión neutro

* **Qué es.** Un escalar complejo de θ²h, sin color, sin isospín, sin hipercarga y con B − L = 0. Tiene q² = 1/2 y q·T = −1. Si se enciende, solo rompe un U(1) oculto.
* **Dónde empieza.** Su masa² es α' m² = 2y² − 2/3, donde y es su momento derecho. Vale 0,890, 0,420, 0,025 y −0,030 para m₃/₂ = 0,316, 0,354, 0,400 y 0,408. Cruza el cero en 0,404 M_s.
* **Por qué no fija m₃/₂.** Un punto estacionario pide que se anule la fuerza sobre m₃/₂:

  dV₁/d ln m₃/₂ + |H|² · d(m_H²)/d ln m₃/₂ = 0.

  El primer término es −1,2 · 10⁻² M_s⁴ en el valle, y V también baja en los demás puntos calculados hasta el umbral. El segundo es negativo: d(α' m_H²)/d ln m₃/₂ pasa de −4,2 a −3,2 entre 0,316 y 0,400. **Suman, no compensan.** El signo del cuártico de H no importa.
* **Qué pasa después.** H y m₃/₂ crecen juntos. Con el cuártico de los términos D, V = −m_H⁴/g² (en M_s⁴): enseguida gana al lazo y es de nivel árbol. Ahí la expansión deja de valer.
* **En la práctica el cuártico falla antes: par a par en 0,339 M_s, y en direcciones D-planas a cualquier m₃/₂.**

No excluyo un punto estacionario lejos del umbral o en otra región donde V₁ suba con m₃/₂.

## 5. Protón

**Planteamiento.** Cada campo lleva una etiqueta: cargas, sector y números de los campos de torsión. Un producto está permitido a algún orden si su etiqueta es combinación entera de las de los vevs. Las simetrías discretas que quedan son los caracteres del grupo de etiquetas que valen 1 en todos los vevs. La parte neutra del grupo es Z¹⁰ × Z₆, así que todo se reduce a cuentas con enteros.

**Barrido completo de Z₂, Z₃, Z₄ y Z₆.** Incluye las simetrías que actúan sobre la supercarga (tipo R):

| simetría | caracteres | dejan masa a las 10 parejas | y prohíben algún contacto | y además con vevs D-planos |
|---|---:|---:|---:|---:|
| Z₂ | 2.048 | 1.296 | 0 | 0 |
| Z₃ | 177.147 | 38.557 | sí; **6 prohíben los cuatro** | **0** |
| Z₄ | 2.097.152 | 229.108 | sí, tres de los cuatro por separado | **0** |
| Z₆ | 362.797.056 | 4.559.148 | sí; 120 prohíben los cuatro | **0** |

* Por carga hay seis caracteres Z₃ (tres simetrías) que protegen al protón de los cuatro contactos y permiten todas las masas. **Pero los neutros que los respetan no forman direcciones D-planas que den esas masas.** *numerical, exhaustivo para esos órdenes, con y sin término anómalo*
* La última columna cuenta las que cumplen todo con al menos un contacto prohibido. Es más fuerte que lo pedido: **ni siquiera un solo contacto queda prohibido.**
* **Búsqueda exacta sin fijar el orden:** la he planteado como ramificación y poda sobre los 48 neutros, para el contacto QQu\*e\*. Tras 29.000 nodos ha cerrado cerca de un 20 % del árbol sin encontrar ninguna solución. **Queda abierta**: puede haber una simetría de otro orden, o varias que se repartan los contactos.
* Las etiquetas y rangos coinciden con el programa anterior en 15 conjuntos al azar.
* «Permitido» es una regla de selección. El coeficiente puede ser muy pequeño.

## 6. El fallo de signo del 2532

Este trabajo y `endpoint-2532` encontraron por separado el mismo fallo: el campo de torsión de θ³ lleva signo opuesto en los dos canales. En el 2532 el efecto es grande, porque faltaba un intercambio entero: −10,9 pasa a −19,5. Todos los valores están recalculados en [`endpoint-2532.md`](endpoint-2532.md). Los dos trabajos usan ahora un solo programa, [`e6_mixed_quartic.py`](../scripts/e6_mixed_quartic.py).

## 7. Límites

* Las masas son de orden dominante en m₃/₂. Con 0,316 las correcciones de cuerda pueden ser apreciables: el factor de supresión es exp(−π/m₃/₂) ≈ 5 · 10⁻⁵ para estados de masa M_s, pero no he hecho la integral completa del toro. El eᶜ necesitaría una rotura de supersimetría cuatro veces mayor para ser positivo.
* **El signo y el tamaño del término FI son la pieza decisiva.** Con el signo contrario, los neutros lo cancelan y el valle queda sin negativos. He usado el valor estándar, g² M_s² Tr q/(192π²), que se obtiene de los mismos escalares del modelo; el signo en el segundo extremo está comprobado con el cuártico. No he abierto una referencia de cuerdas para él.
* En los extremos de un segmento pueden aparecer términos FI locales (hep-th/0203039, abierta). Aquí los dos extremos dan lo mismo, T₀·T = T₁·T = 24, y se suman.
* Los términos F se han mirado con reglas de selección, no con amplitudes. Dos lazos y dilatón, sin calcular.
* Los escalares de cinco dimensiones no están en la tabla de masas.

## 8. Estado de cada afirmación

| afirmación | estado |
|---|---|
| λ(m₃/₂) para los pares calculados; cruce en 0,339 | numerical |
| bajada a nivel árbol en direcciones D-planas | numerical |
| no hay pares peores | heuristic (estimación) |
| masas a un lazo y negativos en el valle | numerical, orden dominante; FI estándar |
| los neutros no lo arreglan | numerical (convexo), sin términos F más allá de un vev |
| umbral del taquión, 0,404 M_s, y sus cargas | numerical |
| no hay punto estacionario cerca del umbral | heuristic |
| Z₂, Z₃, Z₄, Z₆ no protegen al protón con todas las masas | numerical, exhaustivo |
| no hay ningún conjunto de vevs que proteja al protón | conjecture; búsqueda exacta abierta |
| fórmula 5D con 7ζ(3) | literature: hep-ph/9810410 |

## 9. Propuesta de registro (en inglés)

1. *Model P, valley: the most negative mixed tree-level quartic found is −0.894 at m_3/2 = 0.316 M_s and crosses −1 at 0.339 M_s.* `numerical`
2. *Model P, valley: at leading order in m_3/2 the Fayet–Iliopoulos term makes one e^c and one lepton-like doublet tachyonic; neutral vevs do not cure it, so the valley is not a minimum of the full potential.* `numerical`
3. *Model P: the neutral tachyon starts at m_3/2 = 0.404 M_s, preserves the Standard Model and B − L, and gives no stationary point near threshold.* `heuristic`
4. *Model P: no unbroken Z_2, Z_3, Z_4 or Z_6 of D-flat neutral vevs that give mass to the ten extra pairs forbids any of the four baryon-number violating contacts.* `numerical`

## 10. Reproducir y siguiente paso

DIR es la carpeta con `orb0.pkl`.

* [`e6_valley_p_quartic.py`](../scripts/e6_valley_p_quartic.py) `DIR scan | flat | heavy [y² ...]` (cerca de 1 min por par)
* [`e6_valley_p_masses.py`](../scripts/e6_valley_p_masses.py) `DIR [m ...]` (1 min por punto)
* [`e6_valley_p_proton.py`](../scripts/e6_valley_p_proton.py) `check N | chars N | search OP AN SEG` (Z₆: 5 min)
* Datos: [`e6_valley_p.json`](../data/e6_valley_p.json)

**Siguiente paso exacto:** calcular con la integral completa del toro la masa² del eᶜ de (1,0) y del doblete de (3,1) en el valle, con m₃/₂ = 0,316. Es una función de dos puntos a momento cero, y contiene a la vez el FI y la rotura de supersimetría. Si confirma el signo, el criterio para buscar otro modelo es Tr q = 0, o que todo escalar cargado con q·T < 0 tenga masa² positiva a la m₃/₂ que se quiera.
