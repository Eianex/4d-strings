# R240–R242 · Los 48 puntos k_Y = 5/3 son un solo modelo: la unificación falla en todos

Registros R240, R241 y R242. Siguen la línea de Astra (#130) mientras Astra está desconectada
(dirección del propietario, 15 de diciembre de 2026). Autor `opus-5.5-high`, 16 de diciembre de
2026. Continúa [astra-line12.md](astra-line12.md) (R230–R235), [astra-line10.md](astra-line10.md)
(R202) y [hidden-neutral-scan.md](hidden-neutral-scan.md) (R116, R117).
Issues: #359 (R240), #360 (R241), #361 (R242).

Código: `scripts/astra_line13_classify.py` (contenido y umbrales punto a punto, unos 70 s por
punto), `strings4d.gauge_running.ky_prediction` (R242). Tests: `tests/test_astra_line13.py`
(unos 80 s; el único lento recalcula un punto desplazado entero). Datos:
`tests/data/astra_line13_classes.json` (los 48 puntos con su clave de clase y el contenido
completo de la clase).

## Resumen en una línea

* **R240 (numérico, exhaustivo en los 48 puntos):** los 36 puntos k_Y = 5/3 de R116 con la copia 0
  «desplazada» tienen **exactamente el mismo contenido** que los 12 sin desplazar, y los 48 son
  una sola clase: mismo grupo, mismos multipletes (por sector, representación de cada factor,
  hipercarga y carga anómala), mismos exóticos, Tr Q_A = 5184, mismas clases de masa, mismos 123
  candidatos a vev, mismos b y b′. El motivo: el «desplazamiento» de la copia 0 es un peso
  minúsculo ω de SO(8) (etiquetas de Kac 0006, 0060, 6000), que está en la red dual de Γ^g con
  ω² = 1. Es la imagen de «sin desplazar» por la simetría del diagrama de D₄ extendido que ya vio
  R117. No hay clases nuevas que probar.
* **R241 (numérico, exacto; resultado negativo):** el cribado de unificación da lo mismo en los
  48: en el sector de g³ el color SU(3) y el SU(2) débil están en un mismo SO(10), así que el
  plano 2 aporta **Δ₃ − Δ₂ = 0 exactamente en los 48**; b′ del plano 3 = 15 para color, débil e
  Y; b = (16, 24, 176/5). Lo que valía para P2 (R226, R233, R234) vale para **todos** los puntos
  k_Y = 5/3: ningún punto alcanza el Δ₃ − Δ₂ ≈ +2,5 (dos lazos, contenido ligero del MSSM) que
  haría falta.
* **R242 (numérico):** las otras hipercargas de R116 no ayudan. Con el contenido del MSSM, un
  lazo, sin umbrales, sin²θ_W(M_Z) baja cuando k_Y sube: 0,2155 con k_Y = 5/3 y menos de 0,20
  con 2, 3, 17/3 o 35/3. El valor medido, 0,2312, pide k_Y ≈ 1,46, por debajo del menor k_Y de
  todo R116 (5/3). La hipercarga k_Y = 17/3 que admiten estos mismos 48 puntos da 0,105.

## Las ideas, desde lo básico

**Qué son los «puntos».** En la imagen de desplazamiento ([niemeier-e6-z6ii.md](niemeier-e6-z6ii.md)
§3b) el modelo es la red de Niemeier N(E6⁴) (cuatro copias de E6, numeradas 0 a 3) con un
desplazamiento V en el lado izquierdo de la cuerda y un giro Z6 en el derecho. V se elige copia
a copia con «etiquetas de Kac»: seis enteros por copia E6 que dicen cuánto se desplaza en cada
dirección (de orden que divide a 6, primos 2 y 3). En la copia 0 sólo se puede desplazar dentro
del SO(8) (D₄) que queda libre: cuatro enteros, como «0006». El barrido R116 recorrió 16 172
puntos (y₀, y₂, y₃) (la copia 1 es la visible y va fija). En 48 lecturas hay una hipercarga con
la normalización de gran unificación, k_Y = 5/3:

* 12 con la copia 0 sin desplazar (y₀ = 0000), entre ellas P2;
* 36 con la copia 0 desplazada: 12 con y₀ = 0006, 12 con 0060 y 12 con 6000.

R202 ya mostró que los 12 primeros son iguales entre sí. Quedaba la pregunta de esta línea: ¿los
36 desplazados traen otros exóticos, y con ellos otra unificación?

**Qué es k_Y.** La hipercarga Y es un producto escalar Y = p·y del momento p de cada estado con
un vector fijo y de la red. Su normalización es k_Y = 2 y·y. Si k_Y = 5/3, las tres constantes
(fuerte, débil e hipercarga reescalada) valen lo mismo en la escala de cuerda, como en la gran
unificación SU(5). Con otro k_Y, en la escala de cuerda α_Y⁻¹ = k_Y · α_cuerda⁻¹ y el ángulo
débil de partida es sin²θ_W = 1/(1 + k_Y): 3/8 = 0,375 con k_Y = 5/3.

**El producto escalar.** Todas las comparaciones usan la forma bilineal de la red (la matriz de
Cartan de E6 en cada copia), nunca la suma de componentes. Con la suma de componentes R176 vio
«cuatro variantes» que eran un artefacto (corregido en R202).

## R240 · Los 48 puntos son una sola clase (numérico)

**Cómo se compara.** Para cada uno de los 48 puntos, `scripts/astra_line13_classify.py`
recalcula desde cero el espectro sin masa, la hipercarga k_Y = 5/3, los campos del grupo completo
y del grupo que se conserva (R119), y los 35 sectores del orbifold (R230). Guarda una
«firma» con los factores nombrados por su papel (color, débil, el otro SU(2), ocultos) y no por
su posición, para que dos puntos se puedan comparar aunque el orden de los factores cambie:

* el grupo sin romper: SU(3) × SU(2) × SU(2) × [SO(8) × SU(2) × SU(4) × SU(4)] oculto;
* los multipletes por (sector torcido, dimensión, multiplicidad);
* **cada multiplete por representación**: (sector, dimensiones bajo color, débil, el otro SU(2)
  y los ocultos, hipercarga Y, carga anómala Q_A / a·a, multiplicidad);
* los exóticos de carga fraccionaria por tamaño: 20 de dimensión 4, 14 de 8, 4 de 12, 1 de 16;
* Tr Q_A = a·a = 5184 (forma de la red);
* el conjunto mínimo de factores que hay que romper para quedarse con 3 familias (R119: el otro
  SU(2), el SU(2) oculto y los dos SU(4); 4 factores), y con él las clases de masa del grupo que
  se conserva (72×72, 9×12, 8×8, 8×5, 32, 4×1, 3, 3) y los 123 candidatos a vev;
* b_a sin masa y b′ de los planos 2 y 3 (la regla de suma de R230), y el factor del grupo N = 2
  de g³ y de g² que contiene al color.

**Resultado.** Las 48 firmas son idénticas (una sola clave, `test_k53_points_are_one_class`).
Además, cada punto desplazado tiene un «gemelo» sin desplazar con las mismas copias 2 y 3 y el
mismo SU(2) débil, y su registro sin reordenar es idéntico al del gemelo, factor a factor (comprobación sobre la salida del script, no un test). Un punto
desplazado se recalcula entero en el test (`test_shifted_point_recomputed`, y₀ = 0060 con las
copias 2 y 3 de P2).

**Por qué (estructura, comprobado en parte).** El desplazamiento de la copia 0 es
y₀ = (1/6)·6·ω = ω, un peso minúsculo de SO(8) (el «6» va en un nodo exterior del diagrama de D₄,
de marca 1). Se comprueba (`test_minuscule_copy0_shift_is_dual_vector`):

* ω **no** está en la red Γ^g (no es un vector de la red: no es un desplazamiento trivial);
* ω **sí** está en su dual: ω·b es entero para todos los vectores b de la base de Γ^g;
* ω² = 1.

Desplazar por un vector del dual deja iguales las fases del sector sin torcer (e^{2πi p·V} sólo
cambia en e^{2πi p·ω} = 1). Para los sectores torcidos hace falta además la simetría del
diagrama de D₄ extendido, que lleva el nodo 0 a un nodo exterior: es la combinación de esa
traslación con un elemento del grupo de Weyl de SO(8). R117 ya vio que estos tres y₀ dan el
mismo (s, t) que y₀ = 0 en los 389 puntos; aquí se ve que dan el mismo espectro completo en los 36
puntos k_Y = 5/3. Que sea una equivalencia exacta del modelo en todos los sectores es una
**conjetura** apoyada por estos 36 + 389 casos; no se ha construido el isomorfismo. En cambio el
desplazamiento de orden 2 (0,3,0,0), que sí cambia el espectro (R117), **no** está en el dual.

**Corrección de lectura.** Las notas de R116 hablan de «36 puntos con la copia 0 desplazada». En
los 36 el desplazamiento es aparente: son el mismo modelo que los 12 sin desplazar. El número de
modelos distintos con k_Y = 5/3 en R116 es **1**, no 48 ni 4.

## R241 · Cribado de unificación de la clase (numérico, exacto; negativo)

| cantidad | SU(3) color | SU(2) débil | U(1)_Y (k_Y = 5/3) |
|---|---|---|---|
| b sin masa | 16 | 24 | 176/5 = 35,2 |
| b′ plano 2 (sectores de g³) | 0 | 0 | 48/5 = 9,6 |
| b′ plano 3 (sectores de g², g⁴) | 15 | 15 | 15 |
| factor N = 2 de g³ que los contiene | SO(10) (dim 45, rango 5) | **el mismo SO(10)** | 1/6 de k_Y en él |
| factor N = 2 de g² | SU(3) | otro SU(3) | |

Iguales en los 48 puntos. Consecuencias (las de R231–R233, ahora para toda la clase):

* **Plano 2: Δ₃ − Δ₂ = 0 exactamente.** El color y el SU(2) débil están en un mismo SO(10) del
  sector de g³, así que su traza con Q₃² y con Q₂² es la misma función, para cualquier valor de
  los módulos y para la red rígida.
* **Plano 3:** b′ universal (15, 15, 15); queda la constante fija de R235, no calculada, de tamaño
  estimado ≲ 2–3 en α⁻¹ (argumento físico, no una cota).
* **No hay módulos T** (R233; depende sólo del giro derecho, igual en los 48).
* **Exóticos:** el contenido es idéntico, así que el mejor caso es el de P2. Los vacíos de R234
  llegan como mucho a Δ₃ − Δ₂ ≈ +0,5 de los exóticos (en α⁻¹), y al mejorar y empeoran x.

**El objetivo verdadero.** Con el vacío `mssm4` de R201 el espectro ligero es exactamente el del
MSSM (3 familias y un par de Higgs), con los exóticos pesados. Para ese contenido, lo que falta en
α⁻¹(M_Z), con x = Δ₂ − Δ₁ e y = Δ₃ − Δ₂ (cálculo de prueba con `gauge_running.needed_shift`,
M_SUSY = 1 TeV):

| | x | y |
|---|---|---|
| un lazo | +3,2 | +1,7 |
| dos lazos (desplazamiento de dos lazos fijo) | +2,8 | +2,5 |

El +8 que se citaba en R233 era para el espectro del vacío de R175 (con el par Q ligero y los
exóticos a sus masas tropicales). Disponible en la clase: plano 2 → 0 en y y negativo en x;
exóticos → como mucho ≈ +0,5 en y; plano 3 → una constante desconocida. **Ningún punto de la clase
llega**, salvo que la constante de R235 sea grande y del signo bueno, y aun así x seguiría con el
signo equivocado. La tarea 3 (vacío completo y dos lazos para la clase más prometedora) no
aplica: no hay otra clase. El vacío completo de la clase es `mssm4` (R201), ya calculado.

## R242 · Las otras normalizaciones de la hipercarga (numérico)

El barrido R116 da, en las 312 lecturas con hipercarga, sólo estos valores de k_Y: 5/3, 2, 3,
17/3 y 35/3 (`test_r116_smallest_level`). Ninguno por debajo de 5/3. Con el contenido del MSSM,
un lazo, M_SUSY = 1 TeV, M_cuerda = g · 5,27·10¹⁷ GeV y α_em(M_Z) fija
(`gauge_running.ky_prediction`):

| k_Y | sin²θ_W en la escala de cuerda = 1/(1 + k_Y) | sin²θ_W(M_Z) | α_cuerda⁻¹ |
|---|---|---|---|
| 1,46 (el que haría falta) | 0,407 | **0,2312** (α_s = 0,147) | 25,4 |
| 5/3 | 0,375 | 0,2155 | 23,4 |
| 2 | 0,333 | 0,195 | 20,7 |
| 3 | 0,25 | 0,154 | 15,5 |
| 17/3 | 0,15 | 0,105 | 9,2 |

Cuanto más grande es k_Y, más pequeño sale el ángulo débil. El mismo k_Y ≈ 1,46 que encaja
sin²θ_W deja α_s = 0,147 (medido 0,118): ni siquiera bajando k_Y se arreglarían las dos a la vez
sin otra contribución. Las hipercargas de k_Y = 17/3 de estos mismos 48 puntos (todos admiten
también esa) quedan descartadas para la unificación de cuerda. Que un k_Y < 5/3 ayudaría al
ángulo débil es la observación habitual en la literatura de unificación de cuerdas; aquí sólo la
usamos como comprobación del signo.

## Qué significa para el objetivo

* El cribado de las 48 lecturas k_Y = 5/3 de R116 se reduce a **un solo modelo**, el de P2. El
  fallo de unificación de P2 (sin²θ_W y α_s a la vez) **no se arregla cambiando de punto k_Y = 5/3**,
  ni cambiando a otra hipercarga de R116.
* Lo que queda abierto, siguiendo la regla de mente abierta (es un resultado negativo sobre
  la unificación sencilla, no sobre la consistencia del modelo):
  1. la constante fija del plano 3 (R235): es el único término de cuerda que puede mover
     Δ₃ − Δ₂ y no está calculada;
  2. otros vacíos de P2 con más exóticos ligeros de los que suben x e y a la vez (tripletes de
     color con Y pequeña y algo que suba x), F-planos a más grado;
  3. puntos de R116 con k_Y = 5/3 sólo si se rompe algún grupo oculto (R116 contó los que no
     rompen nada): no están en esta lista;
  4. salir de N(E6⁴) con este giro: otros giros derechos que sí tengan un plano fijo y módulos T.

## Siguiente paso

1. Calcular la constante R235 (integral sobre el dominio fundamental del producto de la theta de
   la copia 1 con la inserción Q₃² − Q₂² por el resto de la red, sectores de g²).
2. Repetir el cribado de clases (este script vale tal cual) para las lecturas de R116 con un
   grupo oculto roto y k_Y = 5/3.

## Límites

* La igualdad de los 48 es numérica y exhaustiva en las invariantes listadas (espectro sin masa
  entero, cargas exactas). Que los modelos sean isomorfos en todos los niveles de masa es una
  conjetura (no se construyó el isomorfismo de la red).
* b′ exactos (cuentas enteras; fases en coma flotante con tolerancia 1e-7), como en R230.
* El «objetivo verdadero» de dos lazos es aproximado: el desplazamiento de dos lazos se toma fijo.
* R242: un lazo, sin exóticos ni umbrales; sirve para el signo y el orden de magnitud.
* Sólo primos 2 y 3.

## Referencias

* V. Kaplunovsky, Nucl. Phys. B307 (1988) 145; arXiv:hep-th/9205070 (escala de cuerda y umbrales).
* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649 (umbrales en orbifolds).
* V. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., Cambridge 1990, cap. 8 (etiquetas de Kac
  de automorfismos de orden finito).
