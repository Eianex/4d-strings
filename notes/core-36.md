# R710–R715 · Romper el su(6)₁ por geometría: ni las líneas de Wilson discretas de orden 2 y 3 ni los móduli continuos dejan el Modelo Estándar con k_Y = 5/3

Registros R710–R715. Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-32.md](core-32.md) (R620–R625: tres familias con k_Y = 5/3 dentro de un su(6)₁ que los vevs
no rompen) y responde a la parte «geométrica» de la tarea #130. Sólo usamos los primos 2 y 3.

Código: [`src/strings4d/core_thirtysix.py`](../src/strings4d/core_thirtysix.py); datos:
[`scripts/core36_geometric.py`](../scripts/core36_geometric.py) → `tests/data/core36.json`
(unos 15–30 minutos según la carga); pruebas rápidas:
[`tests/test_core_thirtysix.py`](../tests/test_core_thirtysix.py) (6 pruebas, unos 7 s).

No tocamos lo que llevan otros agentes: el espectro con pares vectoriales y la evolución a dos lazos
(astra-line24) ni el Yukawa del top (core-35).

## Respuesta corta

**Veredicto: no.** En los cuatro puntos con tres familias a k_Y = 5/3 (D4 + E7 + E8,
A2 + D4 + E6 + E8, A2² + D4 + E6 + E8 y D4 + E8²) **no hay ninguna ruptura geométrica de orden 2 o
3, ni discreta ni continua, que deje SU(3)_c × SU(2)_L del su(6)₁ con la hipercarga de 5/3 libre
de bosones gauge cargados**. Como no queda ningún candidato, no hay espectro que recalcular: las
preguntas de familias, cargas fraccionarias y anomalías no llegan a plantearse.

1. **R710 · Todo pasa dentro de un E8 (comprobado por código, exacto).** En los cuatro puntos el
   su(6)₁ vive dentro de una componente E8 de Γ_L. Como E8 es unimodular, la red entera se parte
   en E8 ⊕ (resto), y el giro σ actúa sobre ese E8 como un automorfismo **interior**: tiene las
   mismas trazas (0, −4, 24, −4, 0) que el desplazamiento de Kac de orden 6 con etiquetas
   s₂ = s₇ = 1, y es la única clase de Kac que las tiene. Dicho de otro modo: en el E8 el giro
   es un «desplazamiento gauge» de libro, que deja su(3) ⊕ su(6) ⊕ u(1). Además las raíces de ese
   E8 no tienen componente en el bloque B2 (el plano ℤ2) ni en el retículo fijo de σ. En D4 + E8²
   hay dos E8 con su(6): el del Modelo Estándar de core-32 es el que viene con el su(3)₁ (la misma
   clase); el otro, con un su(6) «espectador», es la clase s₃ = s₈ = 1 (su(2)² + su(6) + u(1)).
2. **R711 · Los móduli continuos son campos del espectro, y todos son minúsculos bajo su(6)
   (comprobado por código).** Mover los planos de la red (los móduli T, U y las líneas de Wilson
   continuas) es dar vev a campos sin torcer de E₁, E₂ y E₃. En los cuatro puntos, **todas** las
   representaciones de su(6) del espectro, móduli vectoriales incluidos, son minúsculas (etiquetas
   de Dynkin en {−1, 0, 1}), y los únicos estados sin torcer de peso cero son singletes de todo g0
   (entre 1 y 5 según el punto). No hay adjunta de su(6). Por eso el teorema de R622 cubre
   también los móduli: **un módulo que conserva SU(3) × SU(2) × U(1)_Y conserva SU(5)**.
   Comprobación directa en la red: mover el plano B2 no toca el E8 del Modelo Estándar, y mover el plano B3 nunca deja
   un su(3) del E8 (como mucho su(2)³ + u(1)³).
3. **R712 · Cambiar el desplazamiento gauge del E8 no sirve (comprobado por código, exhaustivo,
   y argumento de Kac).** Recorrimos los 6⁸ = 1 679 616 elementos δ de orden 1, 2, 3 o 6 del toro
   del E8 (σ̂ → σ̂·e^{2πiδ}). 7776 conservan las raíces del Modelo Estándar del su(6); **ninguno**
   deja un álgebra gauge sin raíces cargadas bajo Y. El motivo es la clasificación de Kac: un
   álgebra fija con SU(3)_c, SU(2)_L y Y central tendría que ser su(3) + su(2) + (algo de rango 4
   dentro del su(5) compañero) + u(1), y la más pequeña de esas aparece con orden **7**. Con los
   primos 2 y 3 es imposible.
4. **R713 · Las líneas de Wilson discretas tampoco (comprobado por código, exhaustivo).** Una línea
   de Wilson discreta es, en el lenguaje de la red de Narain, un grupo A de traslaciones de orden 2
   o 3 compatible con σ. Lo que hace con el E8 lo fija un subespacio W de caracteres del E8 módulo
   p estable bajo σ. Hay **80** (p = 2) y **528** (p = 3) y los recorrimos todos. El álgebra gauge
   sin torcer que queda en el E8, Fix(σ̂) ∩ Fix(A), **nunca contiene a la vez un su(3) y un su(2) de
   nivel 1**. El caso más cercano (un único W con p = 2) deja su(3) + su(2) + u(1), pero los dos de
   **nivel 3** (raíces de longitud² 2/3 en el E8): no son el color ni el su(2)_L del su(6)₁. Los
   sectores torcidos por A sólo pueden **añadir** bosones gauge, así que no arreglan nada. Mezclar
   desplazamientos y líneas de Wilson tampoco: el álgebra resultante está dentro de Fix(σ̂) ∩
   Fix(A). En el E8 espectador de D4 + E8² sí hay 3 + 3 líneas (p = 2 y 3) que dejan
   su(3)₁ + su(3)₁ + su(2)₁, pero los dos su(3) están dentro del su(6) **espectador** y el su(2) fuera
   de él: no tocan el su(6) del Modelo Estándar. Son una pista para otro modelo (punto 5).
5. **R714 · Lo que queda abierto (idea por comprobar).** Esto no cierra la puerta a un **modelo
   distinto** en el que el color de nivel 1 salga de estados nuevos (de los sectores torcidos por
   A) o de otra forma de la red. Pero eso ya no es «romper el su(6)₁ del punto 5/3»: es otro punto
   que habría que pasar por el barrido de core-32 desde el principio. La pista más concreta son las
   6 líneas de Wilson del E8 espectador de D4 + E8²: sus caracteres se pueden realizar con
   traslaciones isótropas de la red (muestra aleatoria, sin el ajuste de nivel de los sectores
   torcidos) y dejan un color su(3)₁ nuevo, al estilo de la trinificación, fuera del su(6) del SM.
6. **R715 · Consecuencia para la línea (idea con apoyo de código).** Con R622 (vevs) y R711–R713
   (geometría) **el su(6)₁ de los puntos 5/3 no se rompe con nada de orden 2 o 3**. El escenario de
   astra-line23 (unificación a ~1,5·10¹⁶ GeV con ruptura de su(6)) necesita un mecanismo que no
   tenemos: un vev fuera del presupuesto de k_Y (R622: k_Y ≥ 2,19) o un elemento de orden 7 (fuera
   de la regla de los primos 2 y 3).

| Registro | Contenido | Confianza |
|---|---|---|
| R710 | En los 4 puntos el su(6)₁ del SM está en un E8 que parte la red; σ actúa en él como el desplazamiento de Kac s₂ = s₇ = 1 (trazas 0, −4, 24, −4, 0, clase única); sus raíces no tocan B1, B2 ni el retículo fijo; el E8 espectador de D4 + E8² es la clase s₃ = s₈ = 1 | comprobado por código (exacto) |
| R711 | Todas las representaciones de su(6) del espectro (sin torcer E₁–E₃ y torcidos) son minúsculas; los estados sin torcer de peso cero son singletes; R622 se extiende a todos los móduli; mover B2 no toca el E8 del SM y mover B3 no deja ningún su(3) | comprobado por código |
| R712 | 6⁸ desplazamientos del E8 (órdenes 1, 2, 3, 6): 7776 conservan las raíces del SM del su(6), 0 dejan Y sin raíces cargadas; Kac: ninguna clase de orden que divide a 6 tiene la forma su(3) + su(2) + … + u(1) con Y central | comprobado por código (exhaustivo) + argumento estándar (Kac) |
| R713 | Líneas de Wilson discretas (grupos de traslaciones de orden 2 y 3 estables bajo σ): 80 y 528 clases en cada E8 del SM; ninguna deja su(3)₁ + su(2)₁; la más cercana deja su(3)₃ + su(2)₃ + u(1). En el E8 espectador de D4 + E8², 3 + 3 dejan su(3)₁² + su(2)₁ sin tocar el su(6) del SM | comprobado por código (exhaustivo en el E8) |
| R714 | Un color de nivel 1 hecho de estados nuevos sería otro modelo, no una ruptura del su(6)₁; pista: las 6 líneas del E8 espectador de D4 + E8² | idea por comprobar |
| R715 | El su(6)₁ de los puntos 5/3 no se rompe con elementos de orden 2 o 3 (vevs: R622; geometría: R711–R713) | idea con apoyo de código |

## 1. Lo básico

**Qué queremos.** En core-32 encontramos cuatro puntos con tres familias exactas y k_Y = 5/3, el
valor de la GUT SU(5). Allí el color SU(3)_c y el SU(2)_L viven dentro de un su(6) de nivel 1,
igual que el Modelo Estándar dentro de SU(5) ⊂ SU(6). La hipercarga es

  Y = diag(1/2, 1/2, −1/3, −1/3, −1/3, 0)

sobre las seis componentes de la representación 6 (las dos primeras son el doblete débil, las tres
siguientes el color, la sexta va aparte). Su normalización es k_Y = 2|Y|² = 2 · (2 · 1/4 + 3 · 1/9)
= 2 · 5/6 = 5/3. El problema (R622) es que ningún vev que conserve el Modelo Estándar rompe los
bosones X e Y de SU(5) (los «leptoquarks», con Y = ±5/6). Aquí miramos la otra vía de la cuerda:
romperlo **con la geometría**, sin campos de Higgs.

**Dos tipos de geometría.**

* **Discreta.** En un orbifold la vuelta alrededor de un ciclo puede ir acompañada de un giro en
  el grupo gauge (una «línea de Wilson»). En los modelos de libro (Ibáñez, Nilles y Quevedo, Phys.
  Lett. B187 (1987) 25) así se rompe SU(5) o SO(10) en el Modelo Estándar. Las únicas compatibles
  con ℤ6-II son de orden 2 y 3.
* **Continua.** Mover los móduli de la red (el tamaño y la forma de los toros, y las líneas de
  Wilson continuas) cambia qué vectores de la red son raíces sin masa. Es lo que pasa en el círculo
  a radio autodual, donde SU(2) se rompe a U(1) al cambiar el radio.

**Cómo se mide «queda el Modelo Estándar con su Y».** El álgebra gauge nueva tiene que contener el
su(3)_c y el su(2)_L del su(6) (de nivel 1) y **ninguna raíz con carga Y ≠ 0**. Si quedara una raíz
con carga Y, Y dejaría de ser un U(1) aparte: estaríamos otra vez dentro de un grupo mayor que hay
que romper por otro lado. Llamamos a esa condición «Y limpia».

## 2. R710: el su(6)₁ vive en un E8 donde el giro es un desplazamiento

* **La red se parte.** En los cuatro puntos Γ_L contiene un E8 entero (dos en D4 + E8²; allí el
  su(6) del Modelo Estándar es el factor 1 de core-32, el que aparece junto al su(3)₁ en los
  estados sin torcer, y está en el E8 de la clase de abajo). El E8 es
  **unimodular** (su determinante es 1). Un subretículo unimodular de una red unimodular siempre
  se separa: Γ = E8 ⊕ E8^⊥. Por eso podemos estudiar el E8 por separado.
* **Qué hace σ en el E8.** Calculamos las trazas de σ̂^k (k = 1, …, 5) sobre las 248 corrientes del
  e8 (8 de Cartan más 240 raíces, con los signos del levantamiento estándar):
  Tr σ̂^k = 0, −4, 24, −4, 0. De ahí, la dimensión de lo que queda fijo es
  (248 + 0 − 4 + 24 − 4 + 0)/6 = 264/6 = 44 = 8 + 35 + 1, es decir su(3) ⊕ su(6) ⊕ u(1).
  Entre todas las clases de Kac de orden 6 (los automorfismos interiores del e8 de orden 6, que se
  leen en el diagrama de Dynkin extendido), la **única** con esas trazas es la de etiquetas
  s₂ = s₇ = 1: el desplazamiento x = (ω₂ + ω₇)/6, con ω_i los pesos fundamentales. Quitar los nodos
  2 y 7 del diagrama extendido deja A2 (nodos 0 y 8) y A5 (nodos 1, 3, 4, 5, 6), más un u(1).
* **Dónde están las raíces del E8.** Ninguna tiene componente en el bloque B1 ni en el B2 (el plano
  sobre el que σ actúa como −1). 216 de las 240 la tienen en B3 y 216 en B6. Además el retículo
  fijo de σ (rango 2) es ortogonal a todo el E8: un desplazamiento en el retículo fijo conmuta con
  todo el su(6).
* **El E8 espectador de D4 + E8².** Sus trazas son 1, 5, −8, 5, 1: la clase de Kac s₃ = s₈ = 1, que
  deja su(2) ⊕ su(2) ⊕ su(6) ⊕ u(1) (dimensión 42). Sus raíces sí tienen componente en B2 (168 de
  240) y en B6 (234), ninguna en B3. Su su(6) no lleva ni el color ni el su(2)_L de core-32.

Confianza: **comprobado por código** (aritmética entera; `test_r710_structure`). La identificación
del su(6) del SM en D4 + E8² se hizo con el espectro guardado de core-32 (datos locales, no en las
pruebas).

## 3. R711: los móduli continuos

**Los móduli son campos del espectro.** Mover el plano derecho de un bloque es una deformación
marginal J·∂̄X, con J una corriente izquierda de σ̂-autovalor adecuado. Es lo mismo que dar vev a un
multiplete quiral sin torcer: E₃ para el plano B2 (el ℤ2), E₂ para el B3 y E₁ para el B6. Así que
**cualquier deformación continua es un vev de campos que ya están en el espectro** (los vectoriales
incluidos: en E₃ cada peso β viene con −β).

**Todos son minúsculos bajo su(6).** Miramos las etiquetas de Dynkin de su(6) en todos los estados
guardados (403 en D4 + E7 + E8; 379, 382 y 460 en los otros puntos; incluyen todo E₁ + E₂ + E₃, no
sólo el neto). La mayor etiqueta, en valor absoluto, es **1** en los cuatro puntos. Una
representación cuyos pesos tienen todos las etiquetas en {−1, 0, 1} es minúscula (o trivial). Por
ejemplo, la adjunta 35 tiene el peso α₁ = (2, −1, 0, 0, 0), con etiqueta 2; aquí no aparece. Los
estados sin torcer de peso cero son pocos (2, 4, 5 y 1) y todos son singletes de todo g0: son los
módulos T de los planos.

**Consecuencia.** El argumento de R622 pedía exactamente eso: en una representación minúscula, un
peso ortogonal a una raíz γ es un singlete del su(2) de γ. Como los 238 singletes del Modelo
Estándar con Y = 0 son ortogonales a las raíces de su(5), **ningún vev de un módulo (ni de ningún
otro campo) que conserve SU(3) × SU(2) × U(1)_Y rompe SU(5)**. Ahora sabemos que eso incluye los
móduli vectoriales.

**Comprobación en la red.**

* **Plano B2** (el ℤ2, con dos móduli T, U y las líneas de Wilson continuas): el E8 del Modelo
  Estándar no tiene componente en B2, así que mover ese plano **no toca su su(6)**. (Sí toca el E8
  espectador de D4 + E8²; no lo calculamos, porque el argumento minúsculo ya lo cubre.)
* **Plano B3** (el ℤ3): la parte izquierda de B3 es C². Una deformación en la dirección w sólo deja
  las raíces cuya proyección es ortogonal (hermítica) a w: las de proyección nula o proporcional a
  una fija. Recorrimos todas las direcciones posibles. Lo que queda del e8 es su(2)³ + u(1)³
  (72 raíces) o su(2) + u(1)² (30 raíces), y en una deformación genérica su(2) de nivel 3.
  **Nunca queda un su(3)**: mover B3 rompe también el color.
* **Plano B6**: lo cubre el argumento general (E₁ es minúscula). Una muestra de direcciones da lo
  mismo: nunca su(3) + su(2) de nivel 1.

Confianza: **comprobado por código** (`test_r711_minuscule_moduli`, `test_r714_plane_moduli`).
Hipótesis: la identificación «deformación = vev de un campo sin torcer» (argumento estándar;
Chaudhuri y Schwartz, Phys. Lett. B219 (1989) 291, para la marginalidad exacta de J∂̄X con
corrientes que conmutan).

## 4. R712: cambiar el desplazamiento gauge del E8

**Qué probamos.** El giro en el E8 es e^{2πi x}. Una elección distinta de «desplazamiento gauge»
es σ̂ → σ̂ · e^{2πiδ}, con δ en el toro del E8. Para que el nuevo elemento siga teniendo orden que
divide a 6, 6δ tiene que estar en la red E8. Escribimos δ = (c₁α₁ + … + c₈α₈)/6 con c_i ∈ {0, …, 5}:
son 6⁸ = 1 679 616 elementos, que cubren órdenes 1, 2, 3 y 6. Una raíz ρ del e8 sigue sin masa si
ρ·(x + δ) es entero.

**Resultado.**

| condición | número de δ |
|---|---|
| todos | 1 679 616 |
| conservan las raíces del SM del su(6) (β₁ débil; β₃, β₄ color) | 7776 |
| … y además cumplen el ajuste de nivel 3((x + δ)² − x²) ∈ ℤ | 1440 |
| … con Y limpia (ninguna raíz fija con carga Y) | **0** |

**Por qué (Kac).** Si Y es central en el álgebra fija, el álgebra fija está dentro del centralizador
de Y en el e8. Bajo su(5) × su(5)′ ⊂ e8, 248 = (24, 1) + (1, 24) + (10, 5) + (10̄, 5̄) + (5, 10̄) +
(5̄, 10), y ningún estado de (10, 5) ni de (5, 10̄) tiene Y = 0. Así que el centralizador es
su(3) + su(2) + su(5)′ + u(1)_Y, y el álgebra fija tendría componentes A2 y A1 separadas y al menos
un u(1). Recorrimos las 36 clases de Kac de orden 1, 2, 3 o 6: **ninguna** tiene esa forma. La más
pequeña con esa forma quita los nodos 4 y 0 del diagrama extendido (marcas 6 y 1): A4 + A2 + A1 +
u(1), de orden 6 + 1 = **7**. El orden 7 está fuera de la regla de los primos 2 y 3.

Confianza: **comprobado por código** (barrido exhaustivo; `test_r712_gauge_shifts`) y argumento
estándar (clasificación de Kac de los automorfismos de orden finito; Kac, *Infinite dimensional Lie
algebras*, cap. 8).

## 5. R713: las líneas de Wilson discretas

**Qué es una línea de Wilson aquí.** En la red de Narain, una traslación del toro con un giro gauge
es una traslación por un vector v de Γ ⊗ ℚ, que actúa sobre un estado de momento P como
e^{2πi v·P}. Una línea de Wilson de orden p es un grupo A de esas traslaciones con pv en la red.
El modelo nuevo es el orbifold por A y σ, y A tiene que ser estable bajo σ. Sobre una raíz α del E8,
A actúa con los caracteres α ↦ α·u mod p. Lo que importa es el subespacio W de caracteres del E8
(módulo p) que produce A, y W es estable bajo σ.

**El álgebra que queda.** Los bosones gauge sin torcer son los que fijan a la vez σ̂ y A:
Fix(σ̂) ∩ Fix(A). En el E8 eso es g0 ∩ (Cartan + raíces α con α·u ≡ 0 para todo u de W). Los
sectores torcidos por A sólo pueden **añadir** bosones gauge nuevos (estados que no estaban), nunca
devolver los que A proyecta. Así que, si el color y el su(2)_L del su(6)₁ han de sobrevivir, tienen
que estar en Fix(σ̂) ∩ Fix(A).

**Resultado** (los mismos números en los cuatro E8 del Modelo Estándar, uno por punto):

| p | subespacios W estables | con su(3) y su(2) | con su(3)₁ y su(2)₁ |
|---|---|---|---|
| 2 | 80 | 1: su(3)₃ + su(2)₃ + u(1) | **0** |
| 3 | 528 | 0 | **0** |

Detalles que ayudan a entenderlo:

* Las 4 líneas de orden 3 que **conmutan** con σ son elementos del propio grupo de g0, y sus
  álgebras fijas tienen rango 8: dejan su(2)³ + u(1)⁵. El su(6) se rompe en trozos su(2), no en
  su(3) + su(2).
* Las que no conmutan (σ las invierte) dejan su(3) + su(3) + u(1) (rango 5), sin su(2).
* El único caso con su(3) + su(2) (p = 2, |W| = 4) los tiene de **nivel 3**: sus raíces miden
  2/3 en la forma del e8. Es un subgrupo diagonal, no el color del su(6)₁.
* Hay un detalle que conviene decir. Con una inclusión **fija** del Modelo Estándar, los elementos
  del color y de Y, escritos en la base de la red, tocan las 240 raíces del E8. Eso obligaría a que
  A fuera trivial sobre el E8. Pero ese argumento depende de la inclusión, y una inclusión
  conjugada podría ser más «estrecha». Por eso hicimos el barrido sobre **todos** los W, que no
  depende de la inclusión.

**El E8 espectador de D4 + E8².** Allí el retículo de subespacios estables es mucho mayor (con
p = 3 no cabe en memoria), así que hicimos una búsqueda podada desde las líneas cíclicas: ampliar W
sólo puede encoger el álgebra, así que se poda en cuanto deja de haber su(3) + su(2). La búsqueda es
completa (109 nodos con p = 2, 1085 con p = 3). Hay **3 + 3** subespacios que dejan su(3)₁ + su(3)₁ +
su(2)₁ + u(1)³ (dimensión 22 o 21). Los dos su(3) están dentro del su(6) espectador (se rompe a
su(3) + su(3) + u(1)) y el su(2)₁ es uno de los su(2) de fuera. No son una ruptura del su(6) del
Modelo Estándar, que está en el otro E8. En una muestra aleatoria, sus caracteres se realizan con
traslaciones u de Γ/pΓ isótropas (u² ≡ 0 mod 4 con p = 2; u·σᵐu ≡ 0 mod p), así que podrían definir
modelos consistentes. No comprobamos el ajuste de nivel de los sectores torcidos ni el espectro.

Combinaciones (δ y A a la vez, o un A de orden 6 = 2 · 3): el álgebra sigue dentro de
Fix(σ̂) ∩ Fix(A), que ya no contiene su(3)₁ + su(2)₁. Las líneas de Wilson que no tocan el E8 (A
trivial sobre él) no rompen el su(6)₁.

Confianza: **comprobado por código** (exhaustivo en el E8; `test_r713_wilson_lines`). Hipótesis: el
álgebra gauge sin torcer del orbifold por ⟨σ̂, A⟩ es Fix(σ̂) ∩ Fix(A) (estándar). No hace falta
comprobar el ajuste de nivel ni construir las redes vecinas: ningún candidato pasa la condición
gauge, que es necesaria.

## 6. Qué es conocido y qué es nuestro

**Conocido:** las líneas de Wilson discretas en orbifolds (Ibáñez, Nilles y Quevedo, Phys. Lett.
B187 (1987) 25) y su uso para romper SU(5)/SO(10) en el Modelo Estándar en ℤ6-II (por ejemplo,
Buchmüller, Hamaguchi, Lebedev y Ratz, hep-th/0511035; no releído); la clasificación de Kac de los
automorfismos de orden finito; que un subretículo unimodular se separa; la marginalidad de J∂̄X
(Chaudhuri y Schwartz, 1989); la ausencia de Higgs adjuntos a nivel 1 (Font, Ibáñez y Quevedo,
Nucl. Phys. B345 (1990) 389).

**Nuestro:** la identificación del giro en el E8 de los puntos 5/3 con la clase de Kac s₂ = s₇ = 1;
la extensión de R622 a los móduli (todo minúsculo); los dos barridos exhaustivos (desplazamientos y
líneas de Wilson de orden 2 y 3) y el argumento de orden 7.

**Una diferencia con los modelos de libro.** En los modelos ℤ6-II con SO(10) o SU(5) rotos por una
línea de Wilson de orden 2, el grupo grande vive en los puntos fijos y la línea de Wilson lo rompe
en el «bulk». Allí el Modelo Estándar se queda con k_Y = 5/3 porque el grupo de 4D ya no es SU(5).
Aquí el su(6)₁ es un factor del grupo de 4D sin romper, y el giro en el E8 es una clase de Kac fija.
Lo que muestra R712–R713 es que, con esta clase y los primos 2 y 3, no se puede llegar al Modelo
Estándar con Y limpia.

## 7. Lo que no está hecho

* **Modelos vecinos con color nuevo** (R714): las redes vecinas por A tienen bosones gauge nuevos
  en los sectores torcidos por A. Algún vecino podría tener un su(3)₁ de color hecho de esos
  estados. Sería un punto nuevo, que habría que construir (red vecina, raíces, g0) y pasar por el
  barrido de core-32.
* **Otras formas de la red** con el mismo giro en el lado derecho pero otro E8 (otra clase de Weyl
  en el E8): no son líneas de Wilson del punto 5/3. Las cubre, en parte, el censo de core-26 y
  core-32.
* **Orden 7**: el elemento que sí deja su(3) + su(2) + su(5)′ + u(1)_Y existe, pero viola la regla
  de los primos 2 y 3. No lo estudiamos.

## Siguiente paso

1. Con el su(6)₁ irrompible en los puntos 5/3, la pregunta pasa a ser si **otro** punto tiene tres
   familias a k_Y ≤ 1,7 fuera de un SU(5) (la conjetura R623 dice que no). Hay que terminar el censo
   ℤ6-II de core-32 (47 clases sin calcular) y atacar R623 con la cota de R624.
2. **La pista nueva:** construir el modelo con una de las 6 líneas de Wilson del E8 espectador de
   D4 + E8² (ajuste de nivel completo, espectro) y mirar si un color su(3)₁ fuera del su(6) del SM
   (lectura tipo trinificación) da tres familias con k_Y ≤ 1,7.
3. Construir las redes vecinas por el único W de orden 2 que deja su(3) + su(2) (aunque sean de
   nivel 3) y mirar si los sectores torcidos por A traen un su(3)₁: es la única puerta que deja
   abierta R714.
4. Para astra-line23: el ajuste de los acoplamientos con ruptura de su(6) a ~1,5·10¹⁶ GeV no tiene
   todavía mecanismo de ruptura. O se acepta k_Y ≈ 2,2 (R622), o hace falta un mecanismo de orden 7.
