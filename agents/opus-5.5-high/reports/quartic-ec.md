# El cuártico de P y el eᶜ del 2532

Tarea `quartic-ec`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Continúa [`valley-p.md`](valley-p.md) y [`endpoint-2532.md`](endpoint-2532.md). m₃/₂ es la masa del gravitino; g, el acoplo gauge; M_s² = 1/α′. En P: A = 127, de (5,1), y el par D-plano B, B′ = 215, 223, de (3,0).

## 1. Resultado

1. **P no tiene un valor crítico exacto de m₃/₂.** La masa² a nivel árbol de A sobre el par D-plano es negativa en todos los puntos calculados, de 0,16 a 0,37 M_s. **Pero no cae como m₃/₂²: cae como una exponencial, aproximadamente e^(−1,7 M_s/m₃/₂).** Las masas a un lazo sí van con m₃/₂², así que con m₃/₂ pequeña ganan ellas.
2. **En la práctica el límite está en m₃/₂ ≈ 0,16 M_s.** Por debajo, la bajada de árbol solo empezaría con |B| ≳ M_s/g, donde el cuártico ya no vale. Supone g² = 0,5 y el signo de Fayet–Iliopoulos (FI) contrario al habitual. *heuristic*
3. **En el valle (0,316 M_s) el cuártico es peor de lo que decíamos, pero no es urgente.** El término |A|²BB′, que faltaba, lleva la suma de −0,144 a −0,211. Aun así, la vida del origen es larga: S ≈ 1.200/g² en la estimación con todos los campos, sin ese término, frente a los 400 necesarios. *heuristic*
4. **En el 2532 el empate entre νᶜ y eᶜ no es una simetría del modelo en un punto dado.** Hay una simetría de las cargas que cambia νᶜ por eᶜ y uᶜ por dᶜ, pero también tiene que mover los módulos. El empate se rompe en otros puntos.
5. **Hay un punto donde gana el neutro.** Allí νᶜ cae con −17,0 y el mejor eᶜ con −4,3. Pero ese eᶜ, un uᶜ y un dᶜ siguen siendo negativos allí. En otro punto, buscado para frenar al eᶜ, gana un uᶜ. **No he encontrado un punto con d, L y eᶜ estables.**
6. **Con A = 23 y B = 227, 248 encendidos, un eᶜ tiene masa² negativa:** −4,7 g²R², con R² la suma de los |φ|² encendidos. También son negativos otro eᶜ, un uᶜ y un dᶜ. Al incluir los χ como campos, el peor eᶜ sigue negativo en los tres casos probados.
7. **Los contactos |χ|²|A|² y |χ|²|B|² no se pueden calcular con los bloques actuales.** La sección 5 dice qué falta.

## 2. Modelo P

**Qué se suma.** Sobre |B| = |B′| = b, con la fase relativa más desfavorable,

m_A² = g² b² (λ + λ′ − 2|μ|),

donde μ es el coeficiente nuevo: V ⊃ g² μ |A|² B B′ + c.c. Las reglas de selección lo permiten.

| m₃/₂ / M_s | λ + λ′ | 2\|μ\| | suma | suma / 2 |
|---:|---:|---:|---:|---:|
| 0,158 | −0,0009 | 0,0012 | −0,002 | −0,001 |
| 0,200 | −0,0089 | 0,0122 | −0,021 | −0,011 |
| 0,224 | −0,0224 | 0,0244 | −0,047 | −0,023 |
| 0,265 | −0,080 | 0,028 | −0,108 | −0,054 |
| 0,300 | −0,195 | 0,051 | −0,246 | −0,123 |
| **0,316** | **−0,288** | **0,135** | **−0,423** | **−0,211** |
| 0,332 | −0,417 | 0,265 | −0,681 | −0,341 |
| 0,346 | −0,605 | 0,462 | −1,067 | −0,534 |
| 0,374 | −1,456 | 1,348 | −2,804 | −1,402 |

La última columna usa la normalización de `valley-p`, que daba −0,144 en el valle.

* **Por qué es exponencial.** A y B están en extremos opuestos de un segmento de longitud πR, con 1/R = 2m₃/₂. Los campos sin masa de cinco dimensiones dan exactamente los términos D supersimétricos. El resto pide que algo con masa cruce el segmento, y eso cuesta e^(−πRM). El ajuste da M ≈ 1,1 M_s. *Argumento físico; el ajuste es numerical.*
* **De 0,316 a 0,158** la suma baja 200 veces; m₃/₂² solo baja 4.

**Contra el lazo.** En unidades g²M_s²/48π², A tiene a un lazo 5,57 en el valle por la rotura de supersimetría, más ∓1 por el término FI. b* es el |B| donde el árbol gana:

| m₃/₂ / M_s | masa² a un lazo de A, FI habitual / contrario | b* / M_s, habitual / contrario |
|---:|---:|---:|
| 0,316 | 4,6 / 6,6 | 0,15 / 0,18 |
| 0,200 | 0,95 / 2,9 | 0,31 / 0,54 |
| 0,158 | 0,12 / 2,1 | 0,35 / 1,5 |

M_s/g es 1,4 M_s con g² = 0,5. El par B, B′ tiene masa² media positiva, 2,8 en el valle, así que el origen es un mínimo local en este plano de campos. Con el signo FI habitual, A misma se vuelve negativa hacia 0,15 M_s, por el lazo y no por el árbol.

**Vida del origen.** Con el cuártico solo y V = −c g²R⁴, S = 8π²/(3 c g²). Para este trío c = 0,016 en el valle y S ≈ 1.700/g². Con todos los escalares de los extremos, estimados por el polo del estado más ligero y sin μ, c = 0,022 y S ≈ 1.200/g². Con 0,374 M_s baja a 125/g²: ahí sí es peligroso. *heuristic*

**Comprobaciones de μ.** Se escribe con los mismos bloques ([`e6_pair_quartic.py`](../scripts/e6_pair_quartic.py)); solo cuenta la parte clásica, lineal en los momentos de los planos 1 y 3.

* Se anula idénticamente si A y B conservan la misma supersimetría.
* Los canales coinciden a 10⁻³ o mejor entre 0,2 y 0,374, salvo en 0,265 (2 · 10⁻³). En 0,158, solo al 8 %.
* El residuo factoriza: 0,00927 frente a √(0,01417 · 0,00607) = 0,00927.

**Las parejas que faltaban.**

| pareja | qué se intercambia | suma/2 en el valle, sin μ | estado |
|---|---|---:|---|
| θ con θ³h, y θ³ con θh | θ²h, el campo ligero de siempre | −0,144 | numerical |
| θ³ con θ³h (257, con 263 y 283) | estados enrollados de h | −0,055 o +0,039 | numerical, con un signo sin fijar |
| θ con θh | **θ²h, el mismo campo ligero**, y h | ≈ −0,04 | heuristic, solo el polo |

* **Corrección a `valley-p`:** θ con θh no intercambia solo estados de h. También llega al H ligero de θ²h, y las etiquetas lo permiten. Aun así pesa menos, porque sus direcciones D-planas necesitan muchos campos.
* En θ³ con θ³h queda un signo η, el de los dos dobletes de puntos fijos. Con los dos signos λ tiende a −q_A·q_B al bajar m₃/₂.
* **Un control de esa pareja falla en parte.** En el caso supersimétrico salen bien cuatro de seis combinaciones, a 3 · 10⁻³; las otras dos dan exactamente una unidad de más. La regla de etiquetas que probé para fijar η elige una de las dos malas. Por eso no la uso y doy los dos signos.

## 3. Modelo 2532: eᶜ contra νᶜ

**Qué es el empate.** λ(A, B) solo depende de q_A·q_B y de la clase del momento de χ en la red de los módulos. Los números son los de `classes`; en cursiva, las clases de un solo lado.

| par D-plano | νᶜ 23 | νᶜ 25 | νᶜ 27 | eᶜ 43 | eᶜ 41 | eᶜ 45 |
|---|---|---|---|---|---|---|
| (227, 248) | **0** | 3 | *6* | 1 | 5 | *11* |
| (228, 239) | 1 | *4* | **7** | **0** | *9* | 8 |
| (231, 241) | *2* | **5** | 8 | *10* | 3 | **7** |

* **Las clases 0, 1, 3, 5, 7 y 8 aparecen en los dos lados y coinciden en toda la región**, no solo en el punto con 202 fermiones: es la misma suma de momentos. Cuando mandan, el empate es exacto. *symbolic, dadas las clases*
* **Las clases 2, 4, 6 solo aparecen con νᶜ, y las 9, 10, 11 solo con eᶜ.** Son independientes, y rompen el empate.
* **La simetría.** Hay una isometría de las 14 cargas que lleva la lista completa de estados sin masa en sí misma y cambia los tres νᶜ por los tres eᶜ, y uᶜ por dᶜ. Es la reflexión izquierda-derecha que se esperaría de un resto de SU(2)_R. No es un U(1), y no hay un bosón W_R sin masa. Intercambia, entre otras, las clases 0 y 1, así que tiene que mover también los módulos: relaciona dos puntos distintos de la región. *numerical; que se extienda a toda la teoría es conjecture*

**Otros puntos** (suma/2 sobre el mejor par simple, cálculo exacto):

| campo | punto 1 | punto 2 |
|---|---:|---:|
| νᶜ 23, 25, 27 | −0,17; −16,95; −0,17 | −1,58; −8,34; −0,74 |
| eᶜ 41, 43, 45 | −4,30; −0,48; −0,49 | −0,73; −1,16; −0,80 |
| uᶜ 29, 31, 33 | −1,69; −0,18; −0,20 | −0,89; −0,38; −9,16 |
| dᶜ 53, 55, 57 | −0,46; −1,63; −0,73 | −1,28; −0,97; −0,34 |
| L 47, 49, 51 | −0,08; −0,08; −0,08 | −0,45; −0,45; −0,37 |

* **En el punto 1 gana el neutro 25**, cuatro veces más rápido que el mejor eᶜ. Pero siguen negativos el eᶜ 41, el uᶜ 29 y el dᶜ 55, todos con el mismo par (228, 239).
* **El punto 2 lo elegí para debilitar al eᶜ.** Lo consigue a medias (−1,58 el neutro 23, −1,16 el peor eᶜ, −8,34 el neutro 25), pero allí **gana el uᶜ 33**, con −9,16. No sirve.
* Los dos puntos son «nu wins» y «nu wins, e^c weaker» en el JSON.
* **Junto al muro de las clases 2, 4 o 6 gana el νᶜ a los eᶜ**, porque su intercambio diverge y el de ellos no. Con uᶜ y dᶜ no lo he demostrado. Por la misma razón, junto al de 9, 10 u 11 gana un eᶜ.
* La caída no desaparece. Al lado de ese muro la energía a un lazo no tiene un mínimo conocido; no lo he estudiado.

**Con A y B encendidos.** He minimizado el cuártico de los 19 neutros. La bajada más rápida es A = 23 con (227, 248): |φ|²/R² = 0,49, 0,26 y 0,26, con V = −4,75 g²R⁴. Las masas² de los demás ahí, en g²R²:

| campo | 202 fermiones | 194 |
|---|---:|---:|
| los otros dos νᶜ | 10,1 y 8,7 | 10,7 y 9,2 |
| **eᶜ 41, 45, 43** | **−4,7; −2,3;** 0,2 | **−5,4; −2,5;** 0,2 |
| uᶜ 33, 29, 31 | **−2,3;** 0,2; 0,2 | **−2,5;** 0,2; 0,2 |
| dᶜ 57, 53, 55 | **−1,3;** 0,1; 0,1 | **−1,6;** 0,1; 0,1 |
| L 47, 49, 51 | −0,04; −0,14; 0,07 | −0,05; −0,13; 0,05 |
| eᶜ y uᶜ de (3,1) | de −1,3 a −0,8 | de −1,6 a −1,0 |

* A esta escala el campo más rápido sigue siendo el neutro: mientras R crece, los cargados crecen menos. Pero son inestables, y **un νᶜ encendido no estabiliza a los eᶜ**.
* **Al orden siguiente**, con χ y χ′ como campos y el contacto supuesto κ de `endpoint-2532`, α′m² del eᶜ 41 en el mínimo es −0,60, −0,35 y −0,09 para κ = 0,5, 1 y 3. El dᶜ 57 da −0,48, −0,17 y +0,06. Faltan los contactos de los otros χ, así que el signo con κ grande es incierto. *heuristic*
* **No faltan términos F.** Entre dos campos de θ⁻¹ solo los daría W ⊃ νᶜ eᶜ X, con X sin masa de θ² (sectores (2,0) o (4,0)), y subirían estas masas. En los dos puntos de la tabla no hay ningún escalar ni fermión sin masa en esos sectores. Un X con masa no deja término a momento cero: es el grupo ⟨θ⟩, supersimétrico, quien lo protege. Para los cargados de (3,1) hace falta un X no torcido con la carga de B + campo, y tampoco existe. *La lista es numerical; el paso a masa cero, argumento de supersimetría.*

## 4. Qué cambia

* `endpoint-2532` suponía que caen los neutros y se conserva el fotón. La primera parte puede ocurrir. **La segunda no se sostiene a cuarto orden:** con los neutros encendidos, un eᶜ y dos tripletes de color quieren encenderse.
* `valley-p` daba el cuártico como un fallo a cualquier m₃/₂. Es cierto en signo. En tamaño, es despreciable por debajo de 0,16 M_s.

## 5. Los contactos |χ|²|A|² y |χ|²|B|²

**No se pueden calcular con los bloques actuales**, que piden que uno de los dos campos tenga torsión ½ en los planos 1 y 3. χ tiene torsión 1/3 y 2/3 en los planos 1 y 2, y ninguna en el plano 3. Hace falta:

1. bloques con torsiones 1/3 y 1/6, o 1/3 y ½: funciones ₂F₁(1/3, a; 1; x), y su par excitado;
2. los coeficientes de punto fijo de θ² en la red de los planos 1 y 2, con las fases que unen los dos canales;
3. la parte finita cuando se intercambian B sin masa, que dan un polo a momento cero: hay que restarlo con momento externo;
4. χ sobre su capa de masas fuera del muro, o trabajar en el muro, donde no tiene masa.

La parte izquierda es sencilla: χ no tiene torsión allí. Me detengo aquí, como pide la tarea. **El final de la caída sigue sin cota.**

## 6. Veredicto

**P merece más trabajo.** Su cuártico negativo es una corrección exponencialmente pequeña y se apaga al bajar m₃/₂. En el valle deja un origen local de vida larga. El cálculo que lo excluiría es el que ya está en marcha: el signo del término FI. Con el signo habitual el eᶜ tiene masa² negativa y P cae en el valle. Con el contrario, queda explicar por qué m₃/₂ se detiene donde se detiene, porque el potencial a un lazo empuja hacia el taquión.

**El 2532, como vacío cerca del origen, no.** Cae a nivel árbol en todos los puntos calculados, sin parámetro pequeño, y la caída arrastra un eᶜ y tripletes de color. El cálculo que cerraría el caso es el contacto |χ|²|A|² en el muro, junto con el de los χ que se acoplan a eᶜ. Si deja negativo el eᶜ 41, el modelo rompe el electromagnetismo y queda excluido.

## 7. Estado y límites

| afirmación | estado |
|---|---|
| tabla de P; sin valor crítico entre 0,16 y 0,37 | numerical |
| caída exponencial con m₃/₂ | numerical en ese rango; heuristic por debajo |
| límite práctico 0,16 M_s; vida del origen | heuristic |
| θ³ con θ³h | numerical, salvo un signo; un control falla en parte |
| θ con θh | heuristic |
| clases y empate en toda la región | symbolic, dada la lista de clases |
| isometría que cambia νᶜ por eᶜ | numerical (búsqueda exacta sobre 403 cargas) |
| punto donde gana νᶜ | numerical |
| masas² con A y B encendidos, a cuarto orden | numerical; los términos F faltantes son cero por la lista de estados |
| lo mismo con χ dentro | heuristic |

* En P no he recorrido otras direcciones con cálculo exacto: solo el trío de la tabla y una pareja θ³ con θ³h.
* La masa a un lazo es de orden dominante en m₃/₂.
* La búsqueda de puntos del 2532 es local. No demuestra que no haya uno con todos los cargados estables.

## 8. Para el registro (en inglés)

1. *Model P: along the D-flat pair the tree-level mass of A is g^2 b^2 (lambda + lambda' - 2|mu|), with the |A|^2 B B' term included. It is negative at every gravitino mass computed between 0.16 and 0.37 M_s (-0.42 at the valley) and vanishes exponentially, about exp(-1.7 M_s/m_3/2), not as m_3/2^2.* `numerical`
2. *Model 2532: the equal quartic of nu^c and e^c comes from identical classes of exchanged momenta and holds in the whole region for those pairs; the classes that differ break it, and there are a point where nu^c falls four times faster, with one e^c, one u^c and one d^c still unstable.* `numerical`
3. *Model 2532: with A = 23 and B = 227, 248 on, two e^c, one u^c and one d^c have negative mass squared at quartic order; no massless field of theta^2 exists there to give an F-term.* `numerical`

R6108 debe corregirse: −0,144 pasa a −0,211 con el término |A|²BB′.

## 9. Reproducir y siguiente paso

[`e6_quartic_ec.py`](../scripts/e6_quartic_ec.py) `p DIR 1/80 … | mirror DIR | classes DIR | point DIR | ray DIR`; [`e6_pair_quartic.py`](../scripts/e6_pair_quartic.py) (μ); [`e6_theta3_quartic.py`](../scripts/e6_theta3_quartic.py) (θ³ con θ³h). Datos: [`e6_quartic_ec.json`](../data/e6_quartic_ec.json).

**Siguiente paso exacto:** en P, esperar el signo FI. Si es el contrario al habitual, calcular la masa² a un lazo completa del eᶜ de (1,0) con m₃/₂ entre 0,16 y 0,32. En el 2532, el contacto |χ|²|A|² en el muro, con los bloques de la sección 5.
