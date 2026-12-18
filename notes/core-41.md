# R760–R764 · Las seis líneas de Wilson del E8 espectador (la pista R714) no dan ningún modelo ℤ6-II consistente

Registros R760–R764. Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-36.md](core-36.md) (R710–R715) y responde a la tarea #130 en su parte «pista R714». Sólo
usamos los primos 2 y 3.

Código: [`src/strings4d/core_fortyone.py`](../src/strings4d/core_fortyone.py); datos:
[`scripts/core41_wilson.py`](../scripts/core41_wilson.py) → `tests/data/core41.json` (alrededor de
una hora con un solo proceso); pruebas rápidas:
[`tests/test_core_fortyone.py`](../tests/test_core_fortyone.py) (7 pruebas, unos 10 s, desde los
datos guardados).

## Respuesta corta

**Veredicto: la pista R714 se cierra.** Ninguna de las seis líneas de Wilson del E8 espectador de
D4 + E8² (tres de orden 2 y tres de orden 3) se puede completar a un orbifold ℤ6-II
consistente. No hay ni un solo modelo, así que **no hay espectro, ni familias, ni k_Y** que
calcular: los puntos (2), (3) y (4) de la tarea no llegan a plantearse para esas seis líneas. La escalera de R720/R730
(k_Y = 5/3 + 4m con cargas cuantizadas; ventana 4/3, 3/2, 5/3 con cargas confinadas) queda como
estaba.

1. **R760 · Una sola traslación no basta (comprobado por código, exacto).** La línea de Wilson
   actúa en el E8 espectador como un desplazamiento a/p (a, una raíz del E8 vista módulo p). Para
   que la traslación sea consistente, su parte en el resto de la red (m) tiene que compensar la
   norma de a. Con una sola traslación compatible con el giro hace falta m² ≡ 2 (mód 4) si p = 2
   y m² ≡ 1 (mód 3) si p = 3, pero esas normas no aparecen nunca: sólo 0 (p = 2) y 0 o 2 (p = 3).
2. **R761 · Con varias traslaciones, el giro no deja elegir la «torsión discreta» (comprobado por
   código, exhaustivo, con un lema demostrado aquí).** Si se añaden las imágenes de la traslación
   bajo el giro (como en un plano ℤ3, donde e₁ y e₂ = θe₁ llevan cada uno su línea de Wilson), sí
   hay grupos cuyas traslaciones ajustan el nivel entre sí: 3 por línea con p = 2 y 19 602 por
   línea con p = 3. Pero
   cada uno admite p maneras de completar la red (la «torsión discreta» entre los generadores), y
   **el giro σ las permuta sin dejar ninguna quieta**: las intercambia (p = 2) o las rota en un
   ciclo de 3 (p = 3). Sin una elección invariante bajo σ no existe el orbifold. Un lema
   (sección 3) muestra que basta mirar esos grupos: cualquier grupo mayor contiene uno de ellos,
   y la consistencia pasa a los subgrupos.
3. **R762 · Con p = 2 falla además el sector torcido θ (comprobado por código).** Los tres grupos
   de orden 2 tocan el bloque rígido B1 = A2(2), el único retículo que el giro deja fijo. El
   retículo fijo baja a un subretículo de índice 2 y aparece un momento del sector θ con peso
   h = 1/24, que no es múltiplo de 1/6: el ajuste de nivel del sector θ falla.
4. **R763 · Todo el E8 espectador (comprobado por código, exhaustivo).** Hay 3 líneas de
   caracteres estables bajo σ con p = 2 (son exactamente las tres de R714) y 40 con p = 3.
   **Una línea admite modelos consistentes si y sólo si a² ≡ 0 (mód p)**, es decir, si a no es
   (módulo p) una raíz. Las 30 líneas «raíz» (entre ellas las seis de R714) no tienen ninguno.
   Las 13 restantes (todas de orden 3) sí, pero en el E8 espectador sólo dejan su(2)₂ + sp(4)₁
   (12 líneas) o su(2)₁ + su(2)₄ + su(3)₂ (una): ningún su(3) de nivel 1. Las únicas líneas con el
   álgebra de la trinificación son justo las inconsistentes.
5. **R764 · Los modelos consistentes de las otras líneas tampoco abren la puerta (comprobado por
   código en una muestra + el teorema R720).** Construimos la red vecina de 4 modelos por cada
   una de las 13 líneas buenas (52 modelos, todos consistentes) y calculamos su álgebra gauge
   completa, con los bosones gauge nuevos de los sectores torcidos por la traslación. Salen cinco
   tipos: el mismo punto D4 + E8² (la línea no cambia nada), dos sin color de nivel 1 y dos con un
   su(3)₁ y un su(2) de nivel 1, pero siempre en **factores distintos**: por el teorema R720, con cargas
   cuantizadas una hipercarga de tres familias ahí cuesta k_Y ≥ 5/3 + 4 = 17/3. Sólo quedaría la
   ventana de cargas confinadas de R730 (4/3, 3/2, 5/3), que no hemos calculado.

| Registro | Contenido | Confianza |
|---|---|---|
| R760 | Ninguna línea de R714 se realiza con una sola traslación u = a + m: las normas de m en el autoespacio de σ (mód p) nunca compensan a² | comprobado por código (exacto) |
| R761 | Lema: la consistencia pasa a los subgrupos estables. Todos los grupos cíclicos F_p[σ](a + m) isótropos (3 con p = 2, 19 602 con p = 3, por línea; m recorre toda la parte semisimple de M/pM): σ permuta sus p torsiones sin punto fijo. Ningún modelo ℤ6-II con esas líneas | comprobado por código (exhaustivo) + argumento propio (lema) |
| R762 | Con p = 2, además, el retículo fijo de σ pasa de A2(2) a un subretículo de índice 2: el sector θ tiene un momento con h = 1/24 ∉ (1/6)ℤ | comprobado por código |
| R763 | Las 3 + 40 líneas de caracteres σ-estables del E8 espectador: hay modelo consistente si y sólo si a² ≡ 0 (mód p); las 30 líneas raíz (las seis de R714 incluidas) no tienen ninguno; las 13 restantes dejan en el E8 sólo su(2)₂ + sp(4)₁ o su(2)₁ + su(2)₄ + su(3)₂, sin su(3)₁ | comprobado por código (exhaustivo) |
| R764 | 52 modelos consistentes de las 13 líneas buenas (4 por línea): cinco tipos de g0 (tabla de la sección 6); cuando hay su(3)₁ y su(2)₁ están en factores distintos, así que con cargas cuantizadas k_Y ≥ 17/3 (R720) | comprobado por código (muestra) + teorema R720 |

R714 (la pista) pasa a **refutada** en la lectura de R713 (grupos de traslaciones).

## 1. Lo básico

**Qué es una línea de Wilson aquí.** En un orbifold de libro, dar la vuelta a un ciclo del toro
interno puede ir acompañado de un giro en el grupo gauge (Ibáñez, Nilles y Quevedo, Phys. Lett.
B187 (1987) 25). En nuestro lenguaje todo vive en una red Γ de signatura (22, 6): 22 direcciones
«izquierdas» (gauge) y 6 «derechas» (las del toro, con la supersimetría). Una línea de Wilson de
orden p es una **traslación** t_v por un vector v = u/p con u en Γ. Actúa sobre un estado de
momento P con la fase e^{2πi v·P}. El modelo nuevo es el orbifold por el giro σ (de orden 6, el
ℤ6-II) **y** por el grupo A de esas traslaciones.

**Por qué el E8 espectador.** En el punto D4 + E8² de core-32 la red izquierda tiene dos E8. Uno
lleva el su(6) del Modelo Estándar (el del punto k_Y = 5/3). El otro es «espectador»: σ actúa en él
como el automorfismo de Kac s₃ = s₈ = 1, que deja su(2) + su(2) + su(6) + u(1) (R710). R713 buscó
las líneas de Wilson que, sobre ese E8, dejan un color nuevo de nivel 1 y encontró seis: con ellas
quedan su(3)₁ + su(3)₁ + su(2)₁ + u(1)³, al estilo de la trinificación. Cada una está dada por un
vector de caracteres f (8 números módulo p): una raíz α del E8 sigue sin masa si α·a ≡ 0 (mód p),
con a = Σ f_i ω_i (ω_i, los pesos fundamentales del E8). Ejemplo: con p = 2 y a una raíz, una raíz
α sobrevive si α·a es par; eso pasa en 128 de las 240 raíces, que forman E7 + su(2). Las seis a
son, módulo p, raíces del E8 (por eso a² ≡ 2).

**Las tres condiciones.** Un E8 es unimodular (determinante 1), así que la red se parte:
Γ = E8 ⊕ M, con M de rango 20 (el D4, el otro E8 y las seis direcciones del toro con dos más).
La traslación es u = a + m, con a en el E8 espectador (fijado por la línea) y m en M (libre). El
orbifold por A es otra red, la **red vecina** Γ′ = Γ₀ + (1/p)·(levantamientos de A), donde
Γ₀ = {x ∈ Γ : x·u ≡ 0 (mód p)}. El modelo con línea de Wilson es el orbifold de Γ′ por σ. Para
que exista hace falta:

* **(i) A compatible con el giro:** σ tiene que llevar A en sí mismo (módulo p). En un plano ℤ3
  de libro esto es la regla A₁ = A₂ (las dos direcciones e₁ y θe₁ llevan la misma línea).
* **(ii) Ajuste de nivel de las traslaciones:** A tiene que ser **isótropo**: u·u′ ≡ 0 (mód p) para
  todo par de A y, con p = 2, u² ≡ 0 (mód 4). Es la versión en red de las condiciones p·A² ∈ 2ℤ.
  Con a² ≡ 2 hace falta, por tanto, m² ≡ −2: 2 (mód 4) con p = 2 y 1 (mód 3) con p = 3.
* **(iii) Ajuste de nivel de los sectores torcidos**, también los de los puntos fijos desplazados
  por la línea (los σᵏ t sectores). En la red vecina eso es: Γ′ par, unimodular y **estable bajo
  σ**, el levantamiento estándar de σ de orden 6, y en cada sector σᵏ los momentos λ del retículo
  dual del retículo fijo de σᵏ con N_k·λ²/2 entero (N_k, el orden de σᵏ). Lo comprobamos en
  `consistency` para Γ (pasa en los cinco sectores) y para cada candidato.

Si A tiene dimensión d ≥ 2 (varias traslaciones independientes), la red vecina no es única: hay
p^{d(d−1)/2} maneras de elegir los levantamientos (son las «torsiones discretas» entre los
generadores). El modelo necesita una que σ deje fija.

## 2. R760: una sola traslación

Si A tiene un solo generador, (i) dice que u es autovector de σ módulo p: u·σ ≡ λu. En el E8
espectador las seis a lo son, con λ = 1 (p = 2) y λ = −1 (p = 3). Así que m tiene que estar en el
autoespacio λ de σ en M/pM. Calculamos ese autoespacio y las normas de sus vectores:

| p | λ | dimensión del autoespacio | m² (mód 4 o mód 3) que aparecen | m² que haría falta |
|---|---|---|---|---|
| 2 | 1 | 2 | 0 | 2 |
| 3 | −1 | 6 | 0 y 2 | 1 |

No hay ninguno. Confianza: **comprobado por código** (aritmética entera; `single_lines`,
`test_r760_single_translation`).

## 3. R761: varias traslaciones y la torsión que σ no deja fija

**El lema.** Si un grupo A tiene una red vecina Γ′ estable bajo σ, también la tiene cualquier
subgrupo A′ ⊂ A estable bajo σ: basta tomar Γ₀(A′) más los vectores de Γ′ que levantan A′. Esa red
es entera y par (está dentro de Γ′ salvo Γ₀(A′), y los productos cruzados son enteros porque Γ₀(A′)
es ortogonal a A′ módulo p), tiene el índice justo para ser unimodular (p^{d′} sobre Γ₀(A′), cuyo
determinante es p^{2d′}) y es estable bajo σ porque σ conserva Γ, Γ′ y A′. Confianza:
**argumento propio** (demostración corta, arriba).

**Por qué basta mirar pocos grupos.** σ módulo p no es diagonalizable (6 = 2·3 y p divide a 6),
pero su parte «semisimple» sí: σ³ si p = 3 (de orden 2) y σ² si p = 2 (de orden 3). Esa parte es
un polinomio en σ, así que su proyector e conserva A. Todo A con la acción a en el E8 contiene
e·u = a + e·m, con e·m en el autoespacio de la parte semisimple que contiene a (dimensión 4 con
p = 2, 12 con p = 3), y por tanto contiene el grupo cíclico F_p[σ](a + e·m). Por el lema, si
ninguno de esos grupos cíclicos es consistente, ningún A lo es. Los recorremos todos: 2⁴ = 16
vectores con p = 2 y 3¹² = 531 441 con p = 3.

**Resultado** (igual en las tres líneas de cada orden):

| p | generadores | con órbita isótropa | grupos distintos | dimensión | tocan B1 | con red vecina estable |
|---|---|---|---|---|---|---|
| 2 | 16 | 6 | 3 | 2 | 3 | **0** |
| 3 | 531 441 | 58 806 | 19 602 | 2 | 0 | **0** |

Todos los grupos tienen dimensión 2: la traslación y su imagen por σ, como e₁ y θe₁ en un plano de
libro. Cada uno tiene p redes vecinas posibles (p^{2·1/2} = p), y en todos los casos que miramos
de cerca σ las **permuta sin punto fijo**: las intercambia (p = 2) o hace con ellas un ciclo de
3 (p = 3). Es la forma en red de un ajuste de nivel mixto que falla: la fase relativa entre las
dos traslaciones no puede ser invariante bajo el giro.

Antes del barrido completo miramos dos familias más pequeñas, con el mismo resultado (0 redes
estables): las líneas que no actúan en el otro E8 ni en el D4 (m sólo en el toro: 6 grupos con
p = 2, 8 con p = 3) y todas las sumas de grupos isótropos dentro de esa familia.

Comprobaciones de la herramienta: (a) para grupos que son suma de dos rectas propias de σ, todas
las redes vecinas salen estables, como debe ser; (b) el test de estabilidad sin forma de Hermite
coincide con el cálculo completo de g en la base de Γ′ (comparado en una muestra); (c) Γ mismo
pasa el ajuste de nivel en los cinco sectores.

Confianza: **comprobado por código** (exhaustivo, aritmética entera módulo p;
`full_scan`, `sigma_on_complements`, `test_r761_*`).

## 4. R762: con p = 2 falla también el sector θ

El retículo que σ deja fijo es el bloque rígido B1 = A2(2) (rango 2; su forma vale 4 en las raíces
de A2). Los momentos del sector θ viven en su dual, y el peso de un estado es λ²/2. En Γ el mínimo
es 1/6, y todos son múltiplos de 1/6, como pide un giro de orden 6. Los tres grupos de orden 2
tienen caracteres no triviales sobre B1, así que el retículo fijo de cualquier red vecina baja a
un subretículo de índice 2 (determinante 48 en vez de 12), y su dual tiene un vector con
λ²/2 = **1/24**, que no es múltiplo de 1/6. Aunque σ dejara fija alguna torsión, el sector θ no
ajustaría el nivel. (Ningún vector nuevo de Γ′ cae en B1: todos tienen componente a/2 en el E8.)

Confianza: **comprobado por código** (`b1_after`, `test_r762_b1_level_matching_p2`).

## 5. R763: todas las líneas del E8 espectador

Para saber si el problema es de las seis líneas o del E8 espectador entero, repetimos el barrido
exhaustivo de R761 para **todas** las rectas de caracteres estables bajo σ (autovectores de σ en
F_p⁸).

| p | líneas | a² (mód p) | con modelo consistente | álgebra que queda en el E8 espectador |
|---|---|---|---|---|
| 2 | 3 (las de R714) | 2 | 0 | su(3)₁ + su(3)₁ + su(2)₁ |
| 3 | 3 (las de R714) | 2 | 0 | su(3)₁ + su(3)₁ + su(2)₁ |
| 3 | 24 | 2 | 0 | su(3)₂ + su(2)₄ |
| 3 | 12 | 0 | 12 | sp(4)₁ + su(2)₂ |
| 3 | 1 | 0 | 1 | su(3)₂ + su(2)₄ + su(2)₁ |

(Los niveles se leen como en core-36: 2/|raíz|² en la forma del e8. «su(3)₂» es un su(3) de
nivel 2, que no sirve de color.) En las 13 líneas buenas hay, en cada una, 243 grupos de una sola
traslación y 6480 de dos, todos con red vecina estable (19 683 modelos por línea, contando las
torsiones).

**La regla.** Cuando a es una raíz módulo p, a² ≡ 2 y la parte m tiene que compensarlo (R760).
Con un generador no se puede, y con dos el giro mueve la torsión. Cuando a² ≡ 0, basta un m con
m² ≡ 0 en el autoespacio y una sola traslación funciona (la red vecina es única y σ la conserva).
Lo comprobamos en las 43 líneas; no tenemos todavía una demostración general de por qué el
desplazamiento de la torsión es proporcional a a².

Confianza: **comprobado por código** (exhaustivo; `test_r763_all_spectator_lines`).

## 6. R764: qué álgebra tienen los modelos que sí existen

Las 13 líneas con a² ≡ 0 dan 19 683 modelos cada una (contando las torsiones). Tomamos 4 por línea,
repartidos por igual en la lista ordenada de grupos estables, construimos la red vecina Γ′
completa (forma de Hermite), repetimos el ajuste de nivel en los cinco sectores (todos pasan) y
calculamos g0 con niveles con la maquinaria de core-26 sobre Γ′, de modo que entran también las
raíces nuevas que traen los sectores torcidos por la traslación.

| tipo | raíces de Γ′_L | g0 (con niveles) | veces |
|---|---|---|---|
| A | D4 + E8² | su(6)₁² + su(3)₁ + su(2)₁² + su(2)₃: el punto de partida | 13 |
| B | A2³ + E6² | su(3)₁ + su(3)₂ + sp(4)₁ + su(2)₂ | 24 |
| B′ | A2³ + E6² | su(3)₁ + su(3)₂² + su(2)₁ + su(2)₄ | 2 |
| C | A2 + D4 + E6 | su(3)₃ + sp(4)₁ + su(2)₂ | 12 |
| C′ | A2 + D4 + E6 | su(3)₂ + su(3)₃ + su(2)₁ + su(2)₄ | 1 |

(B′ y C′ salen sólo en la línea especial cuyo E8 conserva un su(2)₁, la de R763.)

* **Tipo A**: la red vecina vuelve a ser la misma (los estados nuevos reconstruyen el E8). Es el
  modelo de siempre.
* **Tipos C y C′**: no hay ningún su(3) de nivel 1, así que no hay color.
* **Tipos B y B′**: hay un su(3)₁ (color posible) y un su(2) de nivel 1 (en B, una raíz larga de
  sp(4)₁, que contiene su(2)₁ × su(2)₁; en B′, el factor su(2)₁). Pero están en factores simples
  distintos. El teorema R720 dice que,
  con todas las cargas cuantizadas, k_Y = 5/3 + 4m, y que 5/3 sólo sale cuando color y su(2)_L
  están dentro de un mismo factor que contiene un su(5) (hipercarga de SU(5)). Aquí no hay tal
  factor, así que **k_Y ≥ 17/3** con cargas cuantizadas, muy por encima de 1,7. Sólo quedaría la
  ventana de R730 (cargas fraccionarias confinadas por un grupo oculto: 4/3, 3/2 o 5/3), que pide
  el espectro completo de este punto. No lo hemos construido.

Confianza: **comprobado por código** en la muestra (`g0_samples`, `test_r764_g0_samples`) y
**teorema** R720 para la cota. No es exhaustivo: otros grupos de las mismas líneas podrían dar
otros g0, aunque 12 de las 13 líneas repiten exactamente los mismos tres tipos (A, B, C).

## 7. Consecuencias para la tarea #130

* **(1) Invariancia modular y ajuste de nivel:** ninguna de las seis líneas pasa. **(2) Espectro y
  anomalías:** no hay modelo que construir. **(3) Suelo de k_Y con tres familias, auditoría de
  cargas (astra_line21) y escalera:** no se aplican. **(4) Hipercarga tipo SU(5) y ruptura de
  orden 2/3:** no se aplica.
* La escalera de R720 (k_Y = 5/3 + 4m con cargas cuantizadas, 5/3 sólo con hipercarga de SU(5)) y
  la ventana de R730 (4/3, 3/2, 5/3 con cargas confinadas) no cambian: este modelo no existe, así
  que no las pone a prueba.
* Con R711–R713 y esto, **en D4 + E8² ningún ingrediente discreto de orden 2 o 3 da un color de
  nivel 1 nuevo fuera del su(6) del Modelo Estándar.** El candidato de k_Y = 5/3 sigue siendo el
  su(6)₁ irrompible de core-32/core-36.

## 8. Qué es conocido y qué es nuestro

**Conocido:** las líneas de Wilson discretas y sus condiciones de consistencia en orbifolds
(Ibáñez, Nilles y Quevedo, Phys. Lett. B187 (1987) 25; Ibáñez, Mas, Nilles y Quevedo, Nucl. Phys.
B301 (1988) 157; no releídos); los orbifolds asimétricos por redes de Narain y su ajuste de nivel
(Narain, Sarmadi y Vafa, Nucl. Phys. B288 (1987) 551); la torsión discreta (Vafa, Nucl. Phys. B273
(1986) 592); las redes vecinas (Kneser) y la construcción de órbifolds de redes por traslaciones.

**Nuestro:** la reducción a la parte semisimple de σ y el lema de los subgrupos (que hacen
exhaustivo el barrido), los barridos y la identificación del obstáculo como una permutación sin
punto fijo de las torsiones.

## 9. Lo que no está hecho

* **Los tipos B y B′ por la ventana de R730.** Construir su espectro (30 minutos por punto con la
  maquinaria de core-32) y mirar si una hipercarga con cargas confinadas baja a 4/3, 3/2 o 5/3
  con tres familias.
* **La lectura «móduli».** En un orbifold simétrico de libro, una línea de Wilson cuantizada
  cambia la red de Narain por un «boost» en vez de orbifoldar por traslaciones. En nuestro lenguaje
  (red fija, planos que se mueven) eso es otra elección de planos estables bajo σ, o una red
  distinta con el mismo giro: otros puntos del censo de core-26/core-32. No hemos buscado allí un
  punto con el álgebra su(3)₁² + su(2)₁ del E8 espectador.
* **Cambiar la clase del giro en el E8 espectador** (otro elemento de Weyl, no sólo otra fase):
  es otro modelo. Un cambio de fase (desplazamiento gauge, como en R712) no arregla R761, porque la
  estabilidad de Γ′ sólo depende de la acción de σ sobre la red, no de las fases.

## Siguiente paso

1. La línea vuelve a R623/R624 y al censo ℤ6-II: terminar las 47 clases sin calcular de core-32 y
   mirar si alguna tiene un color de nivel 1 fuera de un su(6) con tres familias y k_Y ≤ 1,7.
2. Si se quiere insistir en la idea de la trinificación: buscar en el censo de planos (lectura
   «móduli») un punto cuyo g0 tenga su(3)₁ + su(3)₁ + su(2)₁ y pasarlo por el filtro de u^c
   de core-32.
