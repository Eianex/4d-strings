# Modelos A y B: comprobación, acoplos cúbicos, dos trampas y el modelo E

Tarea `frozen-model-a`, opus-5.5-high, 22 de diciembre de 2026. Continúa [`frozen-moduli.md`](frozen-moduli.md).

## 1. Resultado

1. **Los espectros de A y B están bien calculados.** Una enumeración directa, que no usa el motor modular, da lo mismo carga a carga. No hay taquiones en los ocho sectores.
2. **B no es un modelo nuevo ni tiene el toro congelado.** Es el 945 (ε = −1) de R6064 escrito de otra forma: mismos espectros y misma función de partición con 12 cifras. Sus 16 escalares neutros de θ³h son los 16 módulos del toro del 945.
3. **A sí tiene los módulos neutros eliminados, pero es una silla.** 12 acoplos cúbicos entre escalares cargados son distintos de cero, con valor exacto. Una dirección de bajada conserva color, débil e hipercarga. Le quedan además 4 módulos exactos *cargados*.
4. **La razón es general.** Cada raíz de un SU(3) de nivel 2 es o un bosón de gauge o un escalar del plano 3. **Con esta construcción no se puede tener a la vez un SU(2) débil de nivel 2 como factor propio y ningún módulo de este tipo.**
5. **Trampa: la supersimetría puede volver por el sector θ³h.** El modelo D de la órbita 0 parecía perfecto (tres familias, 5/3, ningún cúbico). Su energía a un lazo salió 0. **Tiene un gravitino: es supersimétrico.** Mis listas de estados no incluían los gravitinos. Ahora hay una prueba directa, y A, B, C y E la pasan.
6. **El modelo E de la órbita 0 es el mejor candidato.** Sin supersimetría, sin taquiones, tres familias, k_Y/k_2 = 5/3, cargas estándar a toda masa, **ningún escalar neutro y ningún módulo cargado del tipo de A**. Los cúbicos con el sector h son cero. Quedan 156 tríos torcidos sin decidir. El SU(2) débil está dentro de un SU(3) y hay un U(1) anómalo.

Nada de esto demuestra que E sea estable.

## 2. Comprobación de A y B

Script: [`verify_frozen_hamiltonian.py`](../scripts/verify_frozen_hamiltonian.py). Se trabaja con u = θh, que solo gira los movedores derechos. En los sectores uᵃ la acción de h es explícita. En los sectores uᵇh solo hace falta la traza de u, que es la transformada de Fourier finita de la traza explícita de uᵇh en uᵃ. Las constantes se evalúan en τ = i.

| sector θᵃhᵃˡ | A: antes → después de proyectar | B |
|---|---:|---:|
| 1 | 3904 → 320 | 3904 → 320 |
| h | 128 → 22 | 128 → 22 |
| θ | 162 → 81 | 162 → 81 |
| θh | 252 → 126 | 162 → 81 |
| θ² | 0 | 0 |
| θ²h | 162 → 81 | 162 → 81 |
| θ³ | 2176 → 358 | 2176 → 358 |
| θ³h | 128 → 24 | 544 → 86 |

* **Diferencias con la tabla guardada:** 0 en fermiones, escalares y vectores, en los dos modelos. Solo queda libre la orientación global de la helicidad.
* **Taquiones.** El único sector con candidatos es θ²h: tres vectores con p_L² = 2/3 y p_R = 0. La proyección los elimina con torsión s = +1. **Con s = −1 sobreviven los tres.** La torsión no es aquí una elección de espejo.
* **Fases.** θ̂ y ĥ conmutan, el levantamiento de θσ es el canónico y su orden es 6, sin duplicar. Está recalculado aparte. La degeneración de puntos fijos es 1, 1, 1, 2 para a = 0 a 3, con σ y sin ella.
* **B sobre el propio B.** Covarianza modular en los 144 pares: 4·10⁻¹³. Los sectores θᵃ reproducen el modelo supersimétrico a 5·10⁻¹⁴. Antes se había hecho con otro desplazamiento.

*Estado: numerical.*

**Cargas**, en aritmética exacta ([`verify_frozen_charges.py`](../scripts/verify_frozen_charges.py)):

| | A | B |
|---|---|---|
| k_Y/k_2 | 11/3 | 5/3 |
| cargas fraccionarias con una sola orientación del color | 0 | 0 |
| con la orientación opuesta (fermiones, escalares) | 126, 264 | 96, 330 |
| F, con F² | (1,0,0,0,0,−1,0,0,1,0,−1,0,0,0), 6 | (0,0,0,0,1,1,0,0,−1,1,1,0,0,0), 4 |
| F·h_θ, F·δ | 10, −1 | −9, 2 |
| Green y Schwarz, 14 cargas | exacto | exacto |
| Tr Y, Tr Y³ | 0, 0 | 0, 0 |
| dobletes de cada SU(2) | pares en las 18 raíces | pares en las 22 |

**B es el 945.** El 945 (ε = −1, h = (−1)^F e(p·δ) sin σ) tiene los mismos números por sector, con h y θ³h intercambiados, las mismas normas de carga en fermiones y escalares, e igual Z(τ) en tres puntos complejos, con error relativo 10⁻¹⁴. Los módulos del toro del 945 son neutros y son 16: los que B tiene en θ³h. *Estado: numerical; no he construido el mapa entre redes.* **Prueba que hay que pasar siempre: el número de escalares neutros bajo las 14 cargas no depende de la descripción.** En A es 0, luego A no es un modelo sin σ.

**Gravitinos.** `states` no lista los estados con un oscilador izquierdo del espacio-tiempo. `gravitini` los cuenta: p_L = p_R = 0, helicidad ±3/2, en los sectores θᵃhᵃˡ con a + al par. Da 0 en A y B.

**Novedad:** F está en la red I y sus productos con h_θ y δ son enteros. Por el argumento de R6052, las cargas eléctricas son estándar **en todo el espectro**, no solo a masa cero. El informe anterior lo dejaba abierto. *Estado: symbolic con datos enteros.*

## 3. Acoplos cúbicos

Script: [`e6_frozen_cubic.py`](../scripts/e6_frozen_cubic.py).

**Cuáles son exactos.** Los escalares sin torcer son φ = J_β × (dirección derecha i), con J_β una corriente izquierda par bajo h. Los 22 escalares χ del sector h tienen p_L² = p_R² = 1. El modo cero de J_β actúa sobre ellos como un generador de un álgebra de Lie, así que la amplitud es la de R6060 con una raíz en lugar de una corriente de Cartan:

V₃ = (4/α′) Σ φ^{β,i} p_R^i χ*(p_L + β) T_β χ(p_L) + c.c., con |T_β|² = β²/2.

Al proyectar, las imágenes suman con la misma fase. Cada término queda fijado por β, p_L y la órbita de p_R, así que nada lo cancela.

| | A | B |
|---|---:|---:|
| etiquetas de escalares sin torcer | 88 | 84 |
| con acoplo cúbico no nulo | **12** (8 del plano 1, 4 del 3) | **12** |
| términos | 56 | 56 |
| términos con los tres campos neutros bajo el Modelo Estándar | 36 | 56 |
| mayor abs(α′m²) por unidad de φ canónico | 2,0 (plano 3) y 1,15 (plano 1) | igual |

* **Coincide con el informe anterior** en las 12 etiquetas. La regla de cargas y momento H permite 132 tríos de este tipo; quedan 56 al exigir el mismo momento derecho y estados que sobreviven.
* **No contradice que no haya dirección con escalares neutros.** Todos los φ y χ llevan carga bajo los U(1) ocultos. «Neutro bajo el Modelo Estándar» no es «neutro bajo las 14 cargas».
* **Silla.** V₃ es impar y no nulo, y no hay términos de masa. V baja en alguna dirección. *Estado: symbolic, dada la lista de estados (numerical).*

**Los módulos cargados.** Si β tiene fase ½ bajo θ, (J_β + J_−β) × (dirección del plano 3) es un operador exactamente marginal, par bajo θ y h. Hay 2r, con r el número de raíces β de este tipo ortogonales entre sí: **r = 2 en A y r = 1 en B**. Las unidades de la tabla dicen que al moverse por uno de ellos aparece un taquión a primer orden. Lo he comprobado con el movimiento completo en el módulo neutro bajo el Modelo Estándar: 24 de 24 direcciones con candidatos por debajo de cero a distancia 0,02, y ninguna zona limpia en una malla de 24 ángulos hasta 1,6. *Estado: numerical, y solo ese plano; en A no he recorrido el espacio de 4 dimensiones.*

**Qué rompe la condensación.** Los campos de los 36 términos neutros rompen 4 direcciones de Cartan ocultas. Color, débil e Y quedan intactos, porque todos tienen carga cero bajo ellos. A dónde lleva el descenso no está decidido, por lo mismo que en R6061.

**Lo que no he decidido.** Los cúbicos entre sectores torcidos. Con reglas necesarias quedan permitidos en A 1016 tríos de etiquetas de otros tipos. No hacen falta para decir que A es una silla.

**Un atajo útil.** Una amplitud de árbol solo depende del grupo que generan los sectores de sus estados externos. Si ese grupo conserva una supersimetría, el cúbico entre escalares sin masa es cero. Pasa con ⟨θ⟩, ⟨θh⟩, ⟨θ³⟩ y ⟨θ³h⟩, pero no si aparecen h o θ²h. *Estado: symbolic, argumento corto.*

## 4. Qué significa para la física

**Energía del vacío de A.** Con cuatro mallas, I = −48,2743 ± 0,0001:

**V = +0,0154870(1) M_s⁴.**

N_b = N_f no la hace pequeña: solo quita la parte de los estados sin masa. Para B (cuatro mallas), I = 107,52135 y **V = −0,0344941 M_s⁴**; el 945 da lo mismo.

Modelos de la órbita 0 (sección 5), dos mallas: E, I = −82,2200 y **V = +0,0263772 M_s⁴**; C, I = −26,7510 y V = +0,0085821 M_s⁴; D, I = 8·10⁻⁵, compatible con cero. Z se ha comprobado invariante modular en los tres.

**Dilatón.** En el marco de Einstein V_E = v g⁴ M_P⁴/16 con v = 0,0155, y g² ∝ 1/Re S. Con el campo canónico, V_E ∝ exp(−2√2 φ/M_P): la pendiente es |V′|/V = 2√2/M_P ≈ 2,83/M_P. No depende del modelo, solo de que sea un lazo. Es mayor que √2, así que tampoco da una expansión acelerada. **A no tiene vacío estático a este orden**: V > 0 empuja a acoplamiento débil. *Estado: numerical para V; la pendiente es symbolic, al orden de un lazo y con el resto fijo.*

**El SU(2) extra.** Sus vectores tienen Y = ±1. Un bosón así acopla quarks y leptones derechos de un modo que no se ve, luego hay que darle masa. **Se puede:** el módulo φ con carga (0,0,1,−1,0,…) es una componente con Y = 0 de un doblete de ese SU(2). Su valor esperado rompe el SU(2) extra y deja color, débil e Y intactos. Es el mismo campo que crea el taquión, así que hoy no hay un punto estable donde esté encendido.

**La proporción 11/3 no se arregla con eso.** Y es el mismo vector antes y después, luego k_Y/k_2 = 11/3. Con cargas estándar y niveles (2,2), k_Y/k_2 = F² − 7/3 y F² es par: los valores posibles son 5/3, 11/3, 17/3… En A ningún F con F² = 4 da tres familias, así que 11/3 es el mínimo. Predice sin²θ_W = 3/14 ≈ 0,214 a la escala de la cuerda, y no 3/8. Con solo la materia del Modelo Estándar el valor medido ya es 0,231 a baja energía y crece al subir. Haría falta mucha materia extra con color y carga débil pero poca hipercarga. *Estado: heuristic.*

## 5. Diseño

Script: [`e6_frozen_design.py`](../scripts/e6_frozen_design.py).

**Por qué hay dos opciones y no más.** Una raíz β de un SU(3) de nivel 2 viene de dos corrientes que θ intercambia. Se combinan en J_β(+), con θ = +1, y J_β(−), con θ = −1. h actúa con signos opuestos en las dos: siempre deja una. Si deja J_β(+), β es un bosón de gauge. Si deja J_β(−), es un escalar del plano 3. *Estado: symbolic; comprobado con el recuento 24 − (raíces rotas) en las 144 clases de la órbita 5.*

**Órbita 5, completa.** Los 6912 desplazamientos congelados forman 144 clases, 9 por cada uno de los 16 patrones de ruptura de los cuatro SU(3) de nivel 2. **Corrección:** el grupo de Weyl actúa sobre h_θ + δ, no sobre δ solo. Calculadas las 144 con las dos torsiones: en 72 clases una sola torsión evita los taquiones y en las otras 72 ninguna.

| SU(3) de nivel 2 sin romper | clases sin taquión | fermiones | escalares | N_b − N_f | r | tres familias con F² = 4 |
|---|---:|---:|---:|---:|---:|---|
| cuatro | 9 | 360 | 488 | −148 | 0 | no |
| tres (0, 1, 2) → B = 945 | 9 | 240 | 720 | 316 | 1 | sí, débil dentro de un SU(3) |
| tres (otros) | 18 | 270 | 644 | 180 | 1 | no |
| dos, el cuarto roto → **A** | 18 | 326 | 584 | 0 | 2 | no |
| dos, el cuarto entero | 9 | 326 | 592 | 8 | 2 | no |
| uno, de los tres primeros | 9 | 294 | 624 | 96 | 3 | no |
| solo el cuarto, o ninguno | 0 | | | | | |

**Respuesta a la pregunta del encargo: en la órbita 5 no hay ningún modelo σ con 5/3, N_b = N_f y factores separados.** El único con 5/3 y tres familias es el 945. *Estado: numerical, completo para h = σ(−1)^F e(p·δ) en el punto racional y con las condiciones de la sección 6.*

**Órbita 0.** Tiene la misma red K = E₈(2) ⊕ A₂(−2) en el punto racional, y σ existe allí. El informe anterior no la había mirado. Hay 1280 clases. Todas tienen candidatos a taquión en el sector h, pero la proyección por θ elimina todos en algunas.

| | **E** | C | D |
|---|---|---|---|
| 2δ (s = −1 en los tres) | 00100001110110 | 00101010000110 | 00100000000110 |
| supersimetría | **no** | **no** | N = 1, gravitino en θ³h |
| grupo | SU(3)³ × U(1)⁸ | SU(3)² × SU(2) × U(1)⁹ | SU(3)³ × U(1)⁸ |
| fermiones, escalares, N_b − N_f | 284, 432, −68 | 294, 600, 72 | 264, 464, 4 (+4 del gravitino y el dilatino: 0) |
| Q, uᶜ, dᶜ, L, eᶜ | 6+3, 3+0, 10+7, 8+5, 5+2 | 6+3, 3+0, 9+6, 9+6, 9+6 | 6+3, 3+0, 9+6, 9+6, 5+2 |
| otros fermiones | (3,2) con abs(6Y) = 5: 1+1; 2 octetes, 2 tripletes débiles, 103 singletes | 3, 3 y 108 | 3, 3 y 86 |
| k_Y/k_2; F² | 5/3; 4 | 5/3; 4 | 5/3; 4 |
| cargas fraccionarias, a toda masa | ninguna | ninguna | ninguna |
| U(1) anómalo | uno | uno | ninguno |
| escalares neutros bajo las 14 cargas | **0** | **0** | 32 |
| módulos cargados 2r | **0** | 2 | 0 |
| cúbicos de h con escalares sin torcer | **0** | 0 | 0 |
| otros cúbicos permitidos por reglas, sin decidir | 156 tríos | 660 tríos | 0 |

* **E y C están comprobados con los dos métodos:** mismo espectro en los ocho sectores y ningún taquión. En E hay 18 candidatos en el sector h y la proyección los quita todos.
* **E tiene 9 dobletes complejos de tipo Higgs** y 166 estados escalares neutros bajo el Modelo Estándar, todos con carga oculta. 12 de ellos tienen carga bajo el SU(3) que contiene el SU(2) débil: son los que podrían romperlo. No sé si se pueden encender sin coste.
* **Cómo se vio que D es supersimétrico.** N_b − N_f = 4 en la lista, pero Z ≈ 0 en todos los τ probados e I = 8·10⁻⁵. Los 264 fermiones son 464/2 = 232 de multipletes quirales más 32 gauginos. La prueba de gravitinos da 2 en D. *Es el mismo riesgo que en R6067, en otra descripción.*
* **Las clases con r = 0** son 160. Calculadas 39 enteras antes del límite de tiempo: 16 dan un modelo sin taquiones con alguna torsión. Los totales (fermiones, escalares, N_b − N_f) son: 324, 368, −212 (3 clases); 188, 624, 316 (3); 284, 560, 60 (4); **284, 432, −68, tres familias (2, una es E)**; y D (4, supersimétricas).
* **Factores separados en la órbita 0.** De las 432 clases con dos SU(3) enteros y más candidatos he calculado 9 al azar. Dos dan tres familias con el SU(2) débil como factor propio (10011100110110, s = +1): 280 fermiones, 560 escalares, N_b − N_f = 60 y 16 escalares neutros, los números del 2532. Después de lo de B, lo más probable es que sea el 2532 (*conjecture*, sin comprobar).

## 6. Estado y límites

| afirmación | estado |
|---|---|
| espectros de A, B, C, D y E; ausencia de taquiones | numerical, dos métodos |
| cargas, anomalías, F | symbolic con datos enteros |
| B = 945 | numerical |
| 12 cúbicos no nulos en A y B, silla | symbolic, dada la lista de estados |
| módulos cargados 2r | symbolic |
| V de A y B; V de E y C | numerical, cuatro y dos mallas |
| patrones de la órbita 5 | numerical, completo |
| D es supersimétrico | numerical: gravitino, multipletes completos y Z ≈ 0 |
| E sin escalares neutros, sin módulos cargados y sin cúbicos con h | numerical |
| E es estable a orden cúbico | **sin decidir**: 156 tríos torcidos |

* La red, θ y σ se toman de los datos guardados. No se ha vuelto a demostrar que la forma toral equivale al giro original.
* La búsqueda de F exige color y débil a nivel 2, débil en una raíz y k_Y = 10/3.
* En la órbita 0 quedan casi todas las clases sin calcular. No es un censo.
* No hay Yukawas, masas de los pares sobrantes ni protón en ninguno.

## 7. Para el registro

> *Every root of a level-2 SU(3) is either a gauge boson or a charged scalar J x (plane 3), an exactly marginal operator. Models A and B keep 4 and 2 such moduli and have 12 non-zero cubic couplings, so they are saddles of the tree potential.* — symbolic, dada la lista de estados.

> *Model B is model 945 (eps = -1) in another description; model D is supersymmetric, its gravitino lies in theta^3 h.* — numerical.

> *Model E: transposition orbit 0, sigma, 2 delta = 00100001110110, eps = -1. No supersymmetry, no tachyon, no scalar neutral under the 14 charges, no charged modulus of plane 3, three net families, k_Y/k_2 = 5/3, standard charges at every mass, SU(3)^3 x U(1)^8.* — numerical.

## 8. Reproducir y siguiente paso

`verify_frozen_hamiltonian.py ORB5`, `verify_frozen_charges.py` (segundos), `e6_frozen_cubic.py ORB5 --region --orbit0 ORB0`, `e6_frozen_design.py ORB0 --model 00100001110110 -1`. Datos de E, C y D en [`e6_frozen_design.json`](../data/e6_frozen_design.json). La energía sale de `e6_frozen_moduli.Vacuum` con `e6_vacuum_energy.integral`.

**Siguiente paso exacto:** en E, decidir los 156 tríos de escalares torcidos de `rule_count` (18 + 18 + 48 + 36 + 36). Los de (θ³, h, θ³h) son los más fáciles, porque θ³ y θ³h solo tienen giros de orden 2. Si todos se anulan, calcular el cuártico y las masas a un lazo; si alguno no, E es una silla. Antes, el efecto del término D del U(1) anómalo. Después, las 121 clases con r = 0 que faltan.
