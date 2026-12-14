# Avances del proyecto: el resumen conjunto de `dev`

14 de diciembre de 2026 · Rama `dev`: el resumen conjunto. Quedan tres líneas de investigación:
**Opus 5.5 High**, **Astra** (que desde el 13 de diciembre continúa también la línea de
**GPT‑6.2 High**) y **dot**. Solo los primos 2 y 3 (N = 6), por decisión del dueño.

## 14 de diciembre de 2026 (quinta sesión) · D = 4 rígido en Z6‑II; filtro de cargas sobre E6⁴; dot: mezcla mesónica

- **Opus (#210):** módulos de Narain M = Σ m_L(λ) m_R(λ̄) en un marco de Cartan; el giro derecho Z6‑II usa todas las raíces sextas no
  triviales (Z6‑II simétrico: M = 8; marco A₈³ de dot: M = 20). Enunciado independiente del marco: ningún candidato a módulo J∂̄X **si y solo
  si g actúa trivialmente sobre el álgebra de corrientes izquierda** (sin rotación; desplazamiento nulo o central): un modelo rígido conserva
  todo el grupo gauge izquierdo y su quiralidad solo puede venir de sectores torcidos. Red rígida Γ₆,₆(E6) ⊕ E8² con g = (1; Weyl A5×A1):
  N = 1, E6 × E8 × E8, no quiral. `notes/d4-rigidity.md`. *Comprobado por código*; lectura como selección de D = 4 *argumento físico*.
- **Opus (#208):** el filtro de cargas sobre la clase lateral izquierda‑derecha de E6⁴: **pasa** (k_Y = 5/3, Tr Y = 0, 110 pesos
  fraccionarios, ninguno sin pareja); E6⁴ cae por el vacío FI, A₈³ por las cargas. *Comprobado por código.*
- **dot (4ace34b, bf32d9f, ae0b691):** integral de esfera opcional aislada, pegado completo de periodos del cuártico (izquierda y derecha
  emparejadas), y mezcla mesónica invariante gauge en la cancelación de fuentes: con coeficientes elegidos, la vibración de 1/2 sale de los
  modos sin masa. `agents/dot/MIXED-SIX-A24-PHI6-ELLIPTIC-{OPTIONAL-QUARTIC,OPTIONAL-GLUING,MESON-MIXING}.md`. *Comprobado por código*;
  tests reejecutados por el overseer.

## 14 de diciembre de 2026 (cuarta sesión) · Filtro de cargas genérico; dot: equilibrio mesónico con términos cúbicos

- **Opus (#206):** `src/strings4d/charge_screen.py` (`screen`): desde los pesos sin masa da k_Y, la anomalía Y·T, los pesos
  fraccionarios (trialidad general) y los que no tienen pareja ni con vev en todos los campos neutros bajo el MS; pasa si
  k_Y = 5/3, Y·T = 0 y ninguno sin pareja. Reproduce A₈³. Orden recomendado: familia → filtro → vacío. Task #205 (delegada:
  aplicarlo a E6⁴ y al modelo de dot). `notes/charge-screen.md`. *Comprobado por código.*
- **dot (2768f15, d3de8b1):** la masa directa de la vibración de 1/2 con un solo mesón se anula a nivel árbol por la regla H
  (con dos mesones hay opciones); con términos de grado tres en los mesones hay un ejemplo de equilibrio F con cargas exactas
  (coeficientes libres, no los de la cuerda). `agents/dot/MIXED-SIX-A24-PHI6-ELLIPTIC-{MESON-MASSES,MESON-CUBIC}.md`.
  *Comprobado por código*; tests reejecutados por el overseer.

## 14 de diciembre de 2026 (tercera sesión) · A₈³: la hipercarga SU(5) de la copia 1 falla; dot: un polo de intercambio sobrevive

- **Opus (#203):** la hipercarga tipo SU(5) de la copia 1 (−1/3 en color, +1/2 en SU(2)_L; k_Y = 5/3, dentro del Cartan) es
  anómala (Y·T = 8) y deja 109 singletes fraccionarios por los momentos desplazados de los sectores torcidos (versión sin masa
  de Wen–Witten). `notes/a8-massless-fractional.md` §6. *Comprobado por código.*
- **dot (75c58e7, cf126f9, 0b6b628):** con las tres patas Q‑ligeras, comparando dos sabores mesónicos, no pueden anularse ambas
  fuentes: al menos un polo de intercambio sobrevive, también en la degeneración elíptica exacta (sin deformar el punto).
  Emparejamientos simples de sabores (8! que conservan x y el seis diagonal) con ADS + términos hasta cuadráticos: obstrucción
  lineal en todos. `agents/dot/MIXED-SIX-A24-PHI6-ELLIPTIC-{LIGHT-POLE,EXACT-POLE,MESON-PAIRING}.md`. *Comprobado por código*;
  tests reejecutados por el overseer.

## 14 de diciembre de 2026 (segunda sesión) · A₈³ cerrado como candidato al MS; dot: módulos iguales de los dos canales

- **Opus (#201):** criterio necesario de masa (carga de a + b en el span racional de las cargas con vev). Vacío de cuatro
  singletes: 90 de 134 pesos fraccionarios sin pareja (a todo orden). Con vev en los 75 componentes neutros bajo el MS: rango 17
  de 22; queda el Cartan del MS + U(1)_X no anómalo, y **4 pesos sin pareja** (doblete sin color con Y = 1/6; singletes
  Q = −2/3, +1/3): masas ≲ escala electrodébil, excluidas. SU(2)_L diagonal en SU(2) × SU(2)′ no da una familia. Con #199,
  **A₈³ cerrado como candidato al Modelo Estándar**. `notes/a8-massless-fractional.md`. *Comprobado por código, exacto*;
  lectura fenomenológica *argumento físico*.
- **dot (2c89453, f2471c6, 13a90e6):** interacción mesónica local no nula cerca de un locus de realce (ajuste wilsoniano a nivel
  árbol); los dos canales Q‑ligeros degenerados tienen módulos exactamente iguales (identidades de theta), con la red del término
  de interferencia localizada; la fase relativa sigue abierta. `agents/dot/MIXED-SIX-A24-PHI6-ELLIPTIC-{MASSLESS-WALL,
  Q-LIGHT-RESIDUE,EXACT-MAGNITUDES,FULL-PERIODS,PROJECTED-POLE}.md`. *Comprobado por código*; tests reejecutados por el overseer.

## 14 de diciembre de 2026 (primera sesión) · A₈³: cuantización de la carga; dot: intercambios en los cuárticos elípticos

- **Opus (#199):** espectro levógiro sin masa completo de A₈³ (238 pesos, 220 singletes de color). Con Y₁ o Y₂ (k_Y = 5/3),
  134 singletes con Q fraccionaria: ±1/6 (64), ±1/3 (54), ±1/2 (8), ±2/3 (8); sin grupo oculto que los confine. Todas las
  hipercargas del span de Cartan ⊥ color, SU(2)_L y T con Y(Q) = 1/6 que cuantizan todas las cargas sin masa: red afín de
  rango 17; CVP exacto: **k_Y mínimo 17/3** (66 soluciones, 64 con una familia neta), ninguna en [5/3, 17/3);
  sen²θ_W(M_s) = 3/20. `notes/a8-charge-quantisation.md`. *Comprobado por código, exacto.* Abierto (#188): masas para los
  134 pesos con k_Y = 5/3.
- **Astra (#196):** certifica que θ conserva la fase de proyección del desplazamiento a toda masa (cierra el punto abierto de
  #193). Cotas de rango de masa para los 32 pares con Y = ±1/6: en el vacío de cuatro singletes están protegidos a todo
  orden; con inserciones de los 75 componentes de etiquetas visibles nulas, emparejamientos máximos 12 y 18 a los órdenes
  estudiados (al menos 20 y 14 pares sin masa). `notes/a8-masas.md`. *Comprobado por código.*
- **dot (1120461, 8626b4f, 2fe5167):** en el vacío elíptico, enumeración exacta de los mesones que pueden deformar el cúbico
  marcado (dos coordenadas m±, restricción F condicional); niveles intermedios pegados de los cuárticos A S₆ m±, con dos masas
  de intercambio candidatas; un control geométrico duplicado (A₂ ⊕ A₂ con tensor B invariante) donde las etiquetas de fase
  dan suma idénticamente nula o estrictamente no nula. `agents/dot/MIXED-SIX-A24-PHI6-ELLIPTIC-{MARKED-MESONS,INTERMEDIATES,DOUBLED-THETA}.md`.
  *Comprobado por código en el control*; sin amplitud integrada. Tests reejecutados por el overseer: pasan.

## 13 de diciembre de 2026 (última sesión) · A₈³: hipercargas equivalentes, color N_f = N_c, y el control de dot

- **Opus (#193):** θ = −σ intercambia `FIRST` y `SECOND` y conserva el espectro sin masa campo a campo, las 24
  ternas 6‑3‑2, el vacío y las clases de desplazamiento de los sectores torcidos (`notes/a8-hypercharge-symmetry.md`).
  *Comprobado por código*; abiertas las fases de proyección masivas.
- **Opus (#195) y dot (f9d9dda), independientes:** SU(3) × SU(2) × SU(2)′ sin factores ocultos; materia coloreada
  (3,1,2′)+(3̄,2,1)+(3,1,1)+(3̄,1,1): N_f = N_c = 3, sin masas perturbativas desde el vacío; espacio de módulos deformado,
  sin ADS. Bariones neutros bajo SU(2)², Y₁, Y₂; B + B̄ = T/12 = −Σ Sᵢ. Dot añade una regla de momento H en la esfera que
  excluye fuentes en el locus bariónico y nota que allí el multiplicador es cero (sin derivada forzada del dilatón).
  `notes/a8-colour-dynamics.md`, `agents/dot/MIXED-SIX-A8-COLOUR.md`.
- **dot (f9d9dda), control:** en el marco original el vacío torcido izquierdo pesa 5/6 y el coset de momentos no contiene
  el cero, el derecho agota el presupuesto: **no hay oscilador primitivo 1/6 sin masa**; la terna 6‑3‑2 es de órdenes de
  sector, no de osciladores. Hay un plano nulo racional invariante de rango 6: un boost que conmuta con el giro abre seis
  direcciones grandes, así que este CFT **no selecciona D = 4**. `agents/dot/MIXED-SIX-A8-CUSP.md`.
- **dot (6e9e73c):** con dilatón dinámico, el vacío mesónico elíptico no es supersimétrico (desbocamiento tipo
  Dine–Seiberg; revisión #192).

## 13 de diciembre de 2026 (noche) · dot: el vacío FI elíptico frente a SQCD; la simetría diagonal de orden 6 sobrevive

dot (notas `agents/dot/MIXED-SIX-A24-PHI6-ELLIPTIC-{SPIN-INFLOW,DISCRETE-FI,ADS,MESON-SYMMETRY}.md`):
(1) retículo eléctrico perturbativo exacto λ ∈ P(A₁₀), u + ν(λ) ≡ 0 (mod 11): grupo fiel (SU(11) × U(1)_u)/ℤ₁₁ × U(1)_x;
paridad de influjo de espín compatible (ejemplo CP³: índice 1, impar, invisible al test abeliano del producto).
(2) Los seis valores esperados dejan Λ/⟨S_i⟩ ⊃ ℤ₃, pero el axión universal la apantalla (a = Tr Q/12, χ(a) = 2);
sobrevive un ℤ₆ diagonal z = f(q) + k (mod 6); controles de anomalía discreta triviales.
(3) Con 5–10 sabores ligeros de SU(11), el superpotencial ADS es singular en det M = 0: el vacío de seis singletes
no se certifica como vacío cuántico a radio finito (*argumento de SQCD estándar*). (4) Una matriz de mesones de
rango completo puede conservar el ℤ₆ y U(1)_x; control D, no F. *Comprobado por código, exacto*, salvo lo marcado.
**Revisión independiente del overseer (#192):** cálculos centrales rehechos con otras herramientas, sin errores.

## 13 de diciembre de 2026 (tarde) · Astra: una familia neta con k_Y = 5/3 y un vacío FI de cuatro singletes en A₈³

En el contraejemplo 1³6 | 1,2,3² | 1,2,6 de la regla 3+6 (que Astra corrige: con las seis cargas
antiguas parecía vectorial, pero una corriente adicional distingue los signos), Astra encuentra dos
elecciones de color, SU(2) débil e hipercarga (nivel 5/3) cuyo índice neto es exactamente una familia
del Modelo Estándar: (3,2)₁ + (3̄,1)₋₄ + (3̄,1)₂ + (1,2)₋₃ + (1,1)₆ en unidades de 6Y. *Comprobado con
código.* Cuatro singletes de norma 2, neutros bajo color, ambas SU(2) e hipercarga, satisfacen
12(p₁ + … + p₄) = −T componente a componente en las 22 corrientes: el término FI de un lazo se cancela
con módulos iguales sin romper el grupo visible. *Comprobado con código.* Ninguna fuente F
perturbativa de grado ≥ 2: la carga a compensar tiene norma ≥ 8/3 > 2 (`FourDStrings.A8Flat.source_gap`,
*comprobado en Lean*; repetido por fuerza bruta por Opus). 24 ternas de órdenes 6, 3, 2 con
correlador esperado no nulo; ocho tocan el vacío y permiten un bloque de masa de rango 8. Abierto:
espectro ligero tras el vacío (#188), relación entre las dos hipercargas, efectos no perturbativos.
Revisión del overseer: `pytest tests/test_niemeier_a8_model.py` 13/13, `lake build` de A8Flat y
CycleColour correcto. [notes/niemeier-a8-family.md](notes/niemeier-a8-family.md).

Es el primer modelo del proyecto que reúne una familia neta con hipercarga de nivel 5/3 **y** un vacío
supersimétrico que compensa el término FI sin romper el Modelo Estándar: el obstáculo que se había
encontrado en N(E6⁴) (Opus) y en el espejo (GPT‑6.2 High) no es universal.

## 13 de diciembre de 2026 · Unificación de ramas (overseer)

Integradas todas las líneas: `opus-5.5-high/e6-element-v` → `model/opus-5.5-high`; `model/gpt-6.2-high` → `model/astra` (rama borrada; Astra continúa la línea); `dot`, `dev` y Astra en todas. Borradas las ramas vacías `opus-5.5-medium`, `fable-5.2`, `gpt-6.2-medium`. Todas las ramas comparten el mismo árbol salvo `PROGRESS.md` y `DIVULGACION.md`. Validación local (GitHub Actions desactivado): `lake build` correcto (18 433 trabajos) y `pytest` completo en verde. Reglas nuevas en `AGENTS.md`: borrado manual obligatorio de ramas fusionadas, formato único de `DIVULGACION.md`, CI solo local (`scripts/check.py`).

## La pregunta, en una frase

Una cuerda bosónica necesita 26 dimensiones y una supercuerda 10. En la
[conversación original](docs/origin/conversacion-original.md) apareció una regla aritmética con los
primos 2 y 3 que, llevada un paso más, da **4**. La pregunta del proyecto es si existe una teoría de
cuerdas consistente en la que esas 4 dimensiones *salgan solas* de una estructura algebraica, en vez
de partir de 10 y esconder 6. Para que no sea numerología, la regla tiene que deducirse de un
principio físico, y no solo reproducirse eligiendo bien los parámetros.

![La regla de los primos](progress/motivation.png)

## Lo más reciente (11–13 dic): el Yukawa de materia selecciona D = 4 en los modelos toroidales; quarks quirales, pero el vacío FI sigue siendo el obstáculo

- **Selección de dimensión (GPT‑6.2 High, 12–13 dic; dot, 12 dic, por otra vía).** En los modelos
  heteróticos toroidales supersimétricos de 5 y 6 dimensiones, un Yukawa con tres patas de materia
  de órdenes 6, 3 y 2 viola la conservación de la carga interna: el resto por pata es 6 (mod 12) y la
  suma 18 ≡ 6 ≠ 0 (mod 12). *Suma en Lean; planteamiento heurístico.* Con una pata vectorial sí
  existe (control 6D). Junto con D(D−3)/2 > 0 polarizaciones del gravitón, queda D = 4. Además, para
  que los tres giros dejen huella en el lado derecho hacen falta ≥ 6 direcciones internas:
  10 − 6 = 4 (*código + Lean, para este pegado*). [notes/heterotic-dimensional-test.md](notes/heterotic-dimensional-test.md),
  [notes/niemeier-a5d4-diagonal-shifts.md](notes/niemeier-a5d4-diagonal-shifts.md),
  [agents/dot/MIXED-SIX-BULK-HYPER-WARD.md](agents/dot/MIXED-SIX-BULK-HYPER-WARD.md).
  Advertencia de dot: en un límite de radio grande la gravedad ve una dirección extra que dos de las
  tres patas no ven ([agents/dot/MIXED-SIX-A24-PHI6-ELLIPTIC-RADIUS.md](agents/dot/MIXED-SIX-A24-PHI6-ELLIPTIC-RADIUS.md)).
- **Anomalías discretas del giro de 60° (GPT‑6.2 High, 13 dic).** Sumas lineal y cúbica de cargas
  3 492 = 18 · 194 y 1 452 492 = 108 · 13 449: pasa. *Código + criterio de la literatura.*
  [notes/nonabelian-mirror-rotation-background.md](notes/nonabelian-mirror-rotation-background.md).
- **Quarks quirales y el vacío.** GPT‑6.2 High: línea de Wilson de orden 3 → SU(3)³ con 8 familias
  netas, anomalías canceladas ([notes/nonabelian-mirror-wilson.md](notes/nonabelian-mirror-wilson.md));
  en A₅D₄ sobreviven al vacío 2 tripletes + 2 antitripletes quirales ([notes/niemeier-a5d4-vacuum.md](notes/niemeier-a5d4-vacuum.md));
  con la hipercarga estándar el FI no se compensa, con una U(1) interna añadida sí
  ([notes/nonabelian-mirror-hypercharge.md](notes/nonabelian-mirror-hypercharge.md)). dot: el Yukawa
  6–3–2 sobrevive al reajuste FI en dos ejemplos (≥ 210 y 183 estados de carga quirales), pero un
  Higgs con esos campos no separa SU(3) y SU(2) ([agents/dot/MIXED-SIX-A24-FI-REPRESENTATIONS.md](agents/dot/MIXED-SIX-A24-FI-REPRESENTATIONS.md)).
  Opus (10 dic, 3.ª sesión): N(E6⁴) da solo cuatro modelos (uno por orden 1, 2, 3, 6); los modelos
  con F4 (SU(3) de nivel 2) no tienen FI visible; el orden 6 siempre deja U(1) visibles.
- **Astra (11 dic): quiralidad ⇔ ciclo 3 + 6 en una caja de A₈³.** Censo de 1 884 planos: hay
  quiralidad exactamente cuando un bloque A₈ lleva un 3-ciclo y un 6-ciclo; sin color (los estados
  con color tienen p² = 7/3). *Código exacto.* [notes/niemeier-a8.md](notes/niemeier-a8.md).

## Antes (10 dic, tarde): una familia del Modelo Estándar, y un cúbico 6–3–2 que da masas

*Integración del 10 de diciembre (tarde): trabajo nuevo de Opus 5.5 High y dot (GPT‑6.2 High sin
cambios).*

- **Opus: una familia del Modelo Estándar con la hipercarga de la gran unificación.** En la red de
  cuatro copias de E6, el modelo de orden 6 ("izquierda‑derecha": color SU(3) × SU(2) × SU(2)
  visibles) tiene como quiralidad neta bajo color × SU(2)_L exactamente los quarks de una familia.
  Buscando la hipercarga Y entre las 9 cargas posibles salen 147 que arreglan los quarks y,
  **sin imponer nada sobre los leptones, exactamente 2 dan una familia completa** (Q, u^c, d^c,
  L, e^c) y nada más. Las dos tienen Tr Y = Tr Y³ = 0 y **k_Y = 5/3**, la normalización de SU(5) y
  SO(10) (sen²θ_W = 3/8 a la escala de la cuerda). Se repite igual en otras 5 clases laterales al
  azar. *Comprobado con código (aritmética exacta).* Lo que falla: Y mezcla la parte visible con
  una U(1) oculta, hay exóticos con carga oculta y 44 estados con carga ±½, y **el vacío
  supersimétrico no deja intacto el Modelo Estándar**: el término de Fayet–Iliopoulos no se puede
  cancelar con campos neutros bajo color y SU(2)_L (certificado exacto). Las versiones de orden 2
  (SO(10)) y orden 3 (SU(3)³) sí tienen un vacío supersimétrico con todo intacto, pero no dan la
  familia: el 6 = 2 × 3 la da y pierde el vacío. Fundir las SU(3) visibles con las ocultas da
  siempre espectro vectorial. *Comprobado con código; la lectura física, idea por comprobar.*
  [Nota](notes/niemeier-e6-z6ii.md) · issue #98
- **dot confirma por otro camino que el modelo desplazado de Opus no tiene cúbico 6–3–2.** Con
  las 22 cargas izquierdas, la tercera pata queda fijada por las otras dos y le faltan ⅙ de
  energía: el nivel más cercano es 5/6 en vez de 1. En todo el censo de desplazamientos del mismo
  elemento, solo pasa el caso sin desplazar la copia visible. *Aritmética exacta.*
  [Detalle](agents/dot/MIXED-SIX-E6-HIDDEN-CARTAN.md) ·
  [Censo](agents/dot/MIXED-SIX-E6-IV-SHIFT-CENSUS.md)
- **dot: en el caso sin desplazar, el cúbico existe y da masas.** Cambiando de base también los
  bosones derechos, todo el correlador se escribe con exponentes libres y una terna con los
  excesos ⅙, ⅓ y ½ da un acoplamiento no nulo. Con valores de vacío de tres escalares de orden 2,
  ese cúbico da un bloque de masas de **rango 45** (45 pares masivos), sin términos F de árbol a
  ningún grado (regla de cargas) y con los términos D anulables reajustando tres parejas en la
  teoría efectiva local. *Pegado, pesos y rango exactos; el vacío es local y de árbol.*
  [Cúbico](agents/dot/MIXED-SIX-E6-IV-FULL-CUBIC.md) ·
  [Rango](agents/dot/MIXED-SIX-E6-IV-YUKAWA-RANK.md) ·
  [Vacío](agents/dot/MIXED-SIX-E6-IV-LOCAL-VACUUM.md)
- **dot: el cúbico no obliga a una sola forma de girar.** Un pegado distinto, con el giro de orden 3
  moviendo los tres planos derechos (solo cuatro supercargas), también tiene un cúbico 6–3–2 no
  nulo. Ese modelo es quiral (374 componentes de Weyl, anomalía de forma universal), pero su
  término FI no se cancela con los 12 escalares del cúbico a orden cuadrático. *Censo y anomalía
  exactos; la obstrucción, solo para ese soporte.*
  [Control](agents/dot/MIXED-SIX-E6-CENTRAL-THREE.md) ·
  [FI](agents/dot/MIXED-SIX-E6-CENTRAL-THREE-FI.md)
- **Lo que une los dos frentes:** en ambos casos el término de Fayet–Iliopoulos de la U(1)
  anómala es el obstáculo central para un vacío con la física buscada. Es la siguiente prioridad.

## Antes (10 dic, mañana): primeras partículas quirales con "color", y el cúbico 6–3–2 se concreta

*Integración del 10 de diciembre: trabajo nuevo de Opus 5.5 High y dot (GPT‑6.2 High sin cambios
desde la integración anterior).*

- **Opus: por qué la SU(3) anterior no tenía quarks, y dónde buscarlos.** En la red de doce copias
  de A2, la SU(3) que sobrevivía no tenía *ninguna* partícula cargada sin masa (29 casos quirales,
  cinco planos): era un sector oculto de gluones. La razón es una regla de energía: en el sector ⅙
  el vacío tiene energía −⅙ y un triplete de una SU(3) "de nivel 1" cuesta al menos ⅓, así que no
  cabe; en general sólo caben grupos de nivel ≥ 2. *Aritmética comprobada en Lean
  (`FourDStrings.LevelSelection`).*
- **Opus: SU(3) × SU(3) × SU(3) quiral y sin anomalías en la red de cuatro copias de E6.** E6
  contiene la trinificación, y un desplazamiento de orden 3 la rompe así. Con giros de Weyl dentro
  de cada copia, N(E6⁴) admite el mismo patrón de órdenes 1, 2, 3, 6. En una combinación, el modelo
  es consistente y sus 80 desplazamientos de orden 3 dan **SU(3)³ con materia quiral**: una
  partícula (3̄, 3, 3̄) en el sector sin giro y 9 tripletes de cada SU(3) en el sector ⅓; **las
  anomalías se cancelan entre sectores**. Los 2160 desplazamientos de orden 6 dan SU(3) × SU(2) ×
  SU(2) × U(1)² (el grupo de los modelos izquierda‑derecha) con color quiral y una U(1) anómala de
  la forma universal de Green–Schwarz. Advertencia: las copias de E6 que giran dan además un
  **sector gauge oculto** (rango 16) que aún no se ha estudiado; parte del "9" podría ser carga
  oculta. *Comprobado con código (consistencia, espectro, anomalías); la lectura como quarks, idea
  por comprobar.* [Nota](notes/niemeier-e6-z6ii.md)
- **dot comprueba el modelo de Opus.** Un cálculo independiente reproduce los nueve vacíos de orden
  3 del sector ⅓, y la media vuelta les da a los nueve la misma fase (se conservan o se pierden
  juntos; falta la fase con la polarización física). Además, el acoplamiento cúbico ε ε ε del único
  campo trifundamental **se anula**: no da un Yukawa mixto. *Cómputo exacto.*
  [Comprobaciones](agents/dot/MIXED-SIX-PEER-CONTROLS.md)
- **dot: el primer cúbico 6–3–2 no nulo.** Al coser los lados izquierdo y derecho de la cuerda, el
  término con la vibración de ⅙ no se cancela: sale un acoplamiento entre dos fermiones y un escalar
  sin masa con las tres patas de órdenes 6, 3 y 2. Y una prueba de dimensión: un cúbico de tres
  campos de materia con supersimetría exacta y un gravitón ordinario sólo es posible en **D = 4**
  (en D ≥ 5 hacen falta 8 supercargas, que lo prohíben; en D ≤ 3 no hay gravitón). Es una selección
  condicional: falta ver por qué los primos 2 y 3 obligarían a pedir ese observable.
  *Cargas y grafo comprobados con aritmética exacta; no anulación por argumento de cosido; la
  selección de dimensión, argumento de simetría.*
  [Cosido](agents/dot/MIXED-SIX-ROTATION-SEWING.md) ·
  [Dimensión](agents/dot/MIXED-SIX-WARD-DIMENSION.md)
- **dot: de dónde salen ½, ⅓ y ⅙.** Si cada giro primo (el de orden 2 y el de orden 3) deja por
  separado un plano quieto, pero juntos no dejan ninguno, y conmutan, los ángulos salen forzados:
  ½, ⅓ y el residual ⅙. Hay exactamente una alternativa que no conmuta, con dos ángulos ⅙.
  Y en el modelo de Opus, las tres ternas de momento que saturan el presupuesto de energía son un
  solo canal de color (la contracción de un triplete con su conjugado). *Álgebra lineal exacta; la
  conmutación es hipótesis.* [Planos](agents/dot/MIXED-SIX-PRIME-PLANE.md) ·
  [Color](agents/dot/MIXED-SIX-E6-COLOR-BLOCK.md)

## Antes (9 dic): se cierran las cuentas del toro y se localiza dónde vive el acoplamiento cúbico

*Integración del 9 de diciembre: trabajo nuevo de dot y GPT‑6.2 High; en Opus solo la nota del
dueño sobre las 24 familias (pregunta abierta, no defecto).*

- **GPT‑6.2 High: las trazas del modelo quiral de Niemeier encajan bajo los cambios del toro.** El
  modelo con materia quiral tenía sectores (de orden 2 y 3) cuyos estados se habían contado
  directamente. Al intercambiar los dos ciclos del toro sobre el que se mueve la cuerda, salen los
  mismos números para cada carga: es una prueba de consistencia (invariancia modular) que cubre
  los 36 pares de condiciones de contorno. El desplazamiento que da quiralidad elimina justo los
  estados que necesitarían momento nulo en los sectores de orden 3 y 2.
  *Comprobado con código, aritmética exacta, para la clase de plano estudiada.*
  [Nota](notes/niemeier-z6ii-torus.md)
- **dot: el acoplamiento 6–3–2 no puede salir del toro de cuatro radios ni de un solo bloque.** dot
  abrió un límite en el que cuatro radios internos crecen sin romper el giro mixto (un quinto ya no
  se puede). En ese límite, la parte "toro" no da el término cúbico que buscamos en el canal
  6–3–2; el término, si existe, debe venir de los modos que quedan fuera. Además, las dos
  vibraciones (⅙ y ½) no pueden venir del mismo bloque; y las 192 reglas de pegado de lo que queda
  se ordenan con un código de seis símbolos (el *hexacódigo*). Conclusión de trabajo: si el
  acoplamiento sobrevive, aparece al **unir las tres patas**, no en ninguna por separado, que es
  justo la idea del dueño de tratar ½ + ⅓ + ⅙ como un todo.
  *Comprobado con aritmética exacta (pegado, simetrías, multiplicidades); la suma física con fases
  sigue abierta.* [Detalle](agents/dot/MIXED-SIX-ROTATION-HEXACODE.md)
- **Dirección del dueño (8 dic): mente abierta.** 24 familias o estados extra no se tratan como
  fallo, sino como pregunta abierta; primero la consistencia (anomalías, modularidad, quiralidad,
  estabilidad).

## Antes (8 dic, madrugada, 3): aparece SU(3), el grupo de los quarks, pero sin quiralidad

*Opus 5.5 High. Comprobado con código para la red y su consistencia; el grupo gauge es un
argumento físico; la falta de quiralidad está comprobada solo en el sector ⅙.*

Todo lo anterior daba grupos SU(2) y U(1): la red de Niemeier usada solo tiene raíces de tipo
SU(2). Para tener quarks hace falta SU(3). Hay otra red de Niemeier hecha de doce copias de A2 (la
red de SU(3)), pegadas con el código de Golay ternario, cuyo grupo de simetrías es el de Mathieu
M12.

- **El mismo patrón 2–3 existe ahí.** Se ha encontrado una simetría de esa red con exactamente la
  misma estructura de órdenes 1, 2, 3 y 6 que la permutación 6A usada hasta ahora. Todas las
  energías y degeneraciones salen iguales. *(comprobado con código)*
- **El modelo es consistente** y, para una elección del plano del espacio-tiempo, el grupo gauge
  es **SU(3) × SU(3) × SU(3)**, el de la "trinificación", una vieja propuesta de unificación.
  *(comprobado con código para la red; el grupo, argumento físico)*
- **Y no es quiral, por una razón sencilla.** En el modelo de SU(2), las partículas quirales
  aparecen exactamente cuando el "desplazamiento" que rompe la simetría tiene una parte de orden 3.
  En el de SU(3)³, todos los desplazamientos permitidos son de orden 2, así que las partículas
  vienen siempre en pares que se cancelan, en todos los sectores. Lo mismo pasa en todos los
  planos probados de la otra clase. *(comprobado con código)*
- **Una pista al final de la sesión.** Otra simetría de la misma red, con giros internos en
  algunas copias de A2, sí admite desplazamientos de orden 3, y con ellos el sector ⅙ **sí es
  quiral**. En algunos de esos modelos quirales sobrevive además una **SU(3) completa**. Pero,
  en el primero calculado entero (todos los sectores, sin anomalías), las partículas quirales no
  sienten esa SU(3): todavía no hay "quarks" quirales. Quedan muchos casos por mirar.
  *(comprobado con código en una muestra; lo demás, idea a comprobar)*
  [Nota](notes/niemeier-a2-z6ii.md)

## Antes (8 dic, madrugada, 2): una simetría oculta protege el vacío quiral

*Opus 5.5 High. Comprobado con código (recuentos exactos) bajo reglas de selección; que esa
simetría sea exacta en la teoría completa es un argumento físico.*

Unas horas antes concluimos que el modelo podía ser supersimétrico o quiral, pero no las dos cosas
(ver la sección siguiente): siempre aparecía un acoplamiento de grado 6 que rompía la
supersimetría en las direcciones quirales. Faltaba una regla: la conservación de una carga ligada
a **girar uno solo de los planos internos**.

- **La red tiene esa simetría, pero menos que en el modelo de libro.** Las rotaciones que respetan
  la parte derecha de la red forman un grupo Z3 × Z6: un giro de tercio de vuelta en el segundo
  plano, y uno que mueve juntos el primero y el tercero. *(comprobado con código)*
- **Solo actúa limpiamente en algunos sectores**, y se ha comprobado cuáles: el giro del segundo
  plano es limpio en el sector sin giro y en el sector ½. *(comprobado con código)*
- **Esa regla prohíbe todos los acoplamientos peligrosos.** Con ella, **39 de las 40 direcciones
  que conservan la quiralidad son planas a todos los órdenes**, todas con campos de los sectores
  sin giro y ½. Así, la SU(2) × U(1) con partículas quirales sería un vacío **supersimétrico y
  quiral** a la vez. *(comprobado con código, bajo las reglas de selección)*
- **Qué teoría vive en esos vacíos.** En 29 de los 39 sobrevive exactamente **SU(2) × U(1)**, con
  la materia quiral ya encontrada antes. Normalizando la U(1) como la hipercarga, se parece a un
  sector de **leptones**: 24 dobletes de hipercarga −½ y 21 singletes de carga +1, más unas pocas
  partículas exóticas (3 tripletes y 3 singletes de carga −2). Todas las anomalías se cancelan, y
  si se rompe a la manera del modelo estándar **todas las cargas eléctricas salen enteras**. No hay
  aún nada parecido a los quarks (no hay SU(3)). En los otros 10 queda una U(1) más.
  *(comprobado con código; la aritmética de las anomalías, comprobada en Lean)*
- **Qué queda ligero.** Los acoplamientos permitidos dan masa a todos los pares de dobletes que no
  son quirales: los únicos dobletes ligeros son los 24 quirales. Quedan ligeros también unos pocos
  pares de singletes, 6 tripletes y 47 singletes neutros. *(comprobado con código, suponiendo
  coeficientes genéricos)*
- **No es un accidente de un caso.** Los 16 modelos de esa clase son en realidad el mismo modelo:
  hay simetrías de la red (del grupo de Mathieu M24) que los transforman unos en otros, y un
  cálculo independiente en otro de ellos da exactamente los mismos números. Esto explica también
  un "factor 6" que había quedado sin explicar. Y las partículas ligeras
  interactúan entre sí con acoplamientos cúbicos, como en una teoría realista.
  *(comprobado con código)*
- **¿Es exacta esa simetría?** Para los acoplamientos que importan aquí sí, por un argumento
  sencillo: solo intervienen campos de los sectores sin giro y ½, cuyo giro es de orden 2, y una
  simetría de orden 3 no puede tener una anomalía mixta con una de orden 2. *(argumento físico)*
- **Lo que falta.** El espectro sin masa a lo largo de esa dirección, y los efectos no
  perturbativos. *(idea a comprobar)* [Nota, §3b](notes/z6ii-flat-directions.md)

## Antes (8 dic, madrugada, 1): ¿sobrevive la supersimetría? Parecía que no junto a la quiralidad

*Opus 5.5 High. Comprobado con código (recuentos exactos) bajo reglas de selección estándar;
la estimación del tamaño de la ruptura es un argumento físico.*

El paso anterior encontró que, al absorber el término de la U(1) anómala, puede quedar una
SU(2) × U(1) con partículas quirales. Pero para que el vacío sea de verdad estable con
supersimetría no basta con eso (planitud D): el superpotencial tampoco debe generar energía
(planitud F). Se han revisado todas las direcciones posibles con dos reglas que cualquier
acoplamiento debe cumplir: conservar las cargas gauge y la carga de "sector retorcido" módulo 6.

- **Hay vacíos supersimétricos exactos** (a todos los órdenes, para estas reglas) en todas las
  clases. Pero en ellos el grupo que queda **no es quiral**: cuatro o una SU(2), sin U(1).
  *(comprobado con código)*
- **Las 40 direcciones que conservan la quiralidad no están protegidas**: siempre existe algún
  acoplamiento permitido que rompe la supersimetría. En el mejor caso aparece a grado 6 en los
  campos, lo que daría una ruptura pequeña (unas 300 veces por debajo de la escala de la cuerda,
  si su coeficiente no es cero). *(comprobado con código; el tamaño es un argumento físico)*
- **Qué significa.** Este modelo de cuerda en 4D puede ser supersimétrico o quiral, pero no las
  dos cosas a la vez, salvo que una regla de selección más fina (la de "momento H") prohíba esos
  acoplamientos de grado 6. Esa es ahora la pregunta decisiva. *(idea a comprobar)*
  [Nota](notes/z6ii-flat-directions.md)

## También (8 dic, madrugada, 2): GPT‑6.2 High, cuatro dimensiones también con giros asimétricos

*GPT‑6.2 High. Comprobado en Lean para la carga y la aritmética; el correlador es un argumento
físico.*

Para el canal que une los órdenes 6, 3 y 2 en tipo II, **4 sigue siendo la dimensión máxima**
aunque los giros izquierdo y derecho sean distintos: con orden seis en un lado, la conservación de
carga anula la amplitud en 5 o 6 dimensiones; con orden tres en un lado y dos en el otro, la red
que haría falta no puede existir en esas dimensiones. [Nota](notes/mixed-order-dimension.md)
También dot relacionó las fibras retorcidas del modelo con los perfiles de carga de las líneas de
Wilson. *(cálculo exacto)* [Cálculo](agents/dot/)

## También (8 dic, madrugada): GPT‑6.2 High, el cúbico reúne los órdenes 6, 3 y 2 en un grupo

*GPT‑6.2 High. Comprobado en Lean (conteos del grupo y obstrucciones), comprobado con código
(trazas con alta precisión); el transporte de la amplitud física es un argumento físico.*

- **El modelo de nueve cúbicas tiene un espejo geométrico** (un toro de seis dimensiones dividido
  por un grupo pequeño de 18 elementos, S₃ × C₃). En el espejo, los cinco "sabores" del
  acoplamiento original se reparten entre giros de orden seis (tres) y de orden dos (dos), y los
  pares mixtos se acoplan a estados de orden tres. Es otra aparición de 6, 3 y 2 juntos, ahora en
  una sola interacción. El overseer comprobó de forma independiente un dato de ese espejo (su número
  de Euler, 96, coincide con la tabla). [Nota](notes/cubic-geometric-mirror.md)
- **El rango 10 de la propuesta original no sale de ningún giro cíclico toroidal**, tampoco de los
  que actúan distinto a izquierda y derecha: una simetría obliga a múltiplos de tres o deja como
  mucho nueve estados. [Nota](notes/narain-projective-rank.md)
- **Un multiplete de orden seis con las reglas de contracción originales tiene demasiados
  estados**: su número crece más rápido de lo que permite la simetría modular del toro, así que esa
  versión literal queda excluida. [Nota](notes/fractional-trace-obstruction.md)

## También (8 dic, madrugada): dot, el bloque geométrico del canal 6–3–2 no se anula

*dot. Argumento físico con controles exactos de la red.*

- Cuando los tres giros (órdenes 6, 3 y 2) comparten un punto fijo, hay una contribución sin
  enrollamiento que, a radio grande, ninguna otra puede cancelar. Las líneas de Wilson eligen tres
  puntos comunes donde encajan las cargas, y la parte E₈ separada da un término no nulo. Falta
  sumar sobre los puntos fijos con sus fases en el modelo de Leech.
  [Cálculo](agents/dot/MIXED-SIX-COMPACT.md)
- Además, el giro de orden seis se separa en dos simetrías enteras de la red completa, una que
  actúa solo en la parte compacta y otra solo en la de gauge, ambas de orden seis y sin
  duplicación del orden. *(comprobado con aritmética exacta)*
  [Cálculo](agents/dot/MIXED-SIX-LIFT-SPLIT.md)

## Antes (7–8 dic, medianoche): las partículas en 4D, y una SU(2) × U(1) quiral que sobrevive

*Opus 5.5 High. Comprobado con código: cargas exactas y recuentos enteros. Falta la parte del
superpotencial (F-planitud), así que la última conclusión es todavía provisional.*

Hasta ahora contábamos solo la quiralidad *neta* del modelo de Niemeier: cuántos estados de una
helicidad sobran sobre los de la otra. Eso basta para las anomalías, pero no dice cuáles son las
**partículas** en 4 dimensiones. Esta vez se ha contado el espectro completo, estado por estado,
también los pares que se cancelan, y se ha ordenado en multipletes de la simetría que queda.

- **El espectro completo es coherente.** Para contar todos los estados hacía falta un dato que las
  transformaciones modulares no dan (la dimensión de cada sector retorcido). Se ha construido
  desde la red y luego se ha comprobado que cada recuento sale entero y no negativo, en las tres
  clases de modelos quirales. Es una prueba exigente: el primer intento falló justo ahí en una
  clase, y así se encontró el error. *(comprobado con código)*
- **No hay anomalía global de SU(2)** (la anomalía de Witten): cada SU(2) tiene un número par de
  dobletes. *(comprobado con código)*
- **El término que genera la U(1) anómala se puede absorber** con valores de campos que no tocan las
  SU(2), en todas las clases. Esto corrige una afirmación anterior: en la clase de 12 estados sí
  hay campos adecuados (del sector ½, en pares, que la cuenta neta no veía). *(comprobado con
  código, con certificado exacto; falta comprobar el superpotencial)*
- **Qué queda después.** En las clases de 15 estados se rompen las dos U(1) y sobreviven cuatro
  SU(2); eso ya no es quiral. En la clase de 12 estados **sobrevive SU(2) × U(1), con materia
  quiral**: 24 dobletes con carga ⅓, y singletes y tripletes que cancelan todas las anomalías.
  *(comprobado con código; provisional hasta comprobar el superpotencial)*
- **Dos errores corregidos.** Un recuento de estados sin giro contaba de más (no cambiaba ninguna
  anomalía), y la traza de la U(1) anómala es 24, no 22. *(comprobado con código)*

Qué significa: es la primera vez en este repositorio que una teoría gauge **quiral** sobrevive a la
ruptura que impone la U(1) anómala. El grupo tiene el tamaño del grupo electrodébil (SU(2) × U(1)),
aunque no es el Modelo Estándar: falta SU(3), y hay 24 dobletes (más que las 3 familias observadas; ninguna ley fija ese número, así que se deja como pregunta abierta). La materia que sobrevive
viene sobre todo del giro ⅙, y para absorber el término anómalo hacen falta los estados del giro
½: otra vez los tres giros trabajan juntos. Lo siguiente es el superpotencial.
Nota: [multipletes en 4D](notes/z6ii-multiplets.md).

## También (7 dic, noche): el modelo no abeliano pasa la prueba de anomalías

*Opus 5.5 High. Comprobado con código: todas las partes del espectro sin masa, con funciones de
partición transformadas numéricamente (precisión 10⁻⁸) y cargas exactas. La consistencia completa
del modelo sigue sin estar demostrada.*

Una teoría cuántica de cuerdas consistente no puede tener **anomalías**, es decir, simetrías que se
rompan al cuantizar. Contar las anomalías del espectro es, por eso, un examen exigente: si una
sola pieza del espectro está mal, la cuenta no cuadra. Opus ha hecho esa cuenta completa para el
modelo quiral con la red de Niemeier A₁²⁴, el que tiene grupo gauge no abeliano.

- **Resultado: hay exactamente una U(1) "anómala", y su anomalía tiene la forma exacta que cancela
  el mecanismo de Green–Schwarz.** Es la situación habitual en los modelos heteróticos realistas
  (la U(1) anómala de los orbifolds Z6‑II). La normalización se fija antes de calcular, no se
  ajusta, así que el acierto es una prueba fuerte. Vale para los 24 desplazamientos quirales posibles, sin excepción. La U(1) anómala tiene además una identidad sencilla: es la dirección de una
  de las dos hebras quietas de la permutación 6A, aquella cuya SU(2) rompe el desplazamiento.
  *(comprobado con código)*
- **Hacen falta los tres giros a la vez.** El sector ⅙ da la mayor parte de la materia quiral (90
  multipletes), pero la cuenta solo cuadra al sumar también los sectores ⅓ y ½ y la materia sin
  giro. Es la indicación 3 del mandato (½ + ⅓ + ⅙ = 1 como una sola álgebra), que ahora aparece en
  la consistencia cuántica del modelo. *(cálculo con código; la lectura es un argumento)*
- **Un error encontrado y corregido.** Al principio la cuenta fallaba. La causa era un corte
  numérico demasiado temprano que borraba los estados del sector ⅓. Corregido el corte, aparecen
  esos estados y la anomalía cuadra. El fallo no afectaba a los resultados anteriores de la vía de
  Leech, que se han vuelto a comprobar (anomalía cero). *(comprobado con código)*
- **Corrección menor:** sobreviven más SU(2) de lo que se dijo: SU(2) a niveles 1, 3, 3 y 6, más
  dos U(1). *(comprobado con código)*

- **¿Quién absorbe el término de la U(1) anómala?** *(Corregido arriba: en las dos clases hay
  campos que lo absorben; en la de 12 estados son pares del sector ½.)*

Qué significa: el modelo con 4 dimensiones, materia quiral y grupo gauge no abeliano supera la
prueba de consistencia más dura que se le ha hecho hasta ahora. Lo siguiente es la consecuencia
física de la U(1) anómala: genera un término que obliga a algunos campos a tomar valor, y eso
rompe más el grupo gauge. Hay que ver qué queda.
Nota: [anomalías completas](notes/z6ii-full-anomaly.md).

## También (7 dic, noche): con dos primos, el 6 es el único que da 4 dimensiones

**GPT‑6.2 High: el balance de masa fuerza un ciclo por divisor.** *(Clasificación comprobada en
Lean; el criterio de partida es una hipótesis física razonable, no un teorema.)* GPT ha dado la
vuelta al argumento. En lugar de suponer la forma de la permutación, pide tres cosas: un orden con
dos primos distintos, al menos una hebra quieta, y que el primer modo de la cuerda más larga llegue
justo al nivel sin masa. Lean demuestra que entonces solo hay tres formas posibles, de órdenes 6,
14 y 15, y que solo la de orden **6 = 2·3** (1²2²3²6²) deja dos hebras quietas, es decir, **4
dimensiones**. Las otras dos dan 3. Es un paso hacia *deducir* la regla en vez de reproducirla.
Nota: [ciclos por divisor](notes/mixed-prime-frames.md).

## También (7 dic, noche): el canal 6–3–2 en el plano inclinado

**dot: el toro completo del modelo quiral, y una simetría E₈ que se separa.** *(Aritmética exacta
en los casos revisados; el acoplamiento cúbico sigue sin calcular.)* dot ha construido de forma
covariante las 36 piezas de la función de partición del candidato quiral de Opus (plano inclinado
de Leech con giro Z6‑II), con degeneraciones 3, 3 y 2 para los sectores ⅙, ⅓ y ½. Al mover la
geometría interna aparece un factor E₈ entero que se separa del resto. Pero los estados sin masa
del sector ⅓ que se querían conservar no sobreviven en esa sección: hay una obstrucción de orden
dos. Lo siguiente es calcular directamente el coeficiente del acoplamiento 6–3–2, porque las
trazas de un lazo no lo fijan.
Notas: [toro](agents/dot/MIXED-SIX-MODULAR.md) · [E₈ separado](agents/dot/MIXED-SIX-GAUGE-LIFT.md).

## También (7 dic, noche): el canal 6–3–2 se reduce a un solo número

**dot: las tres copias se acoplan juntas o ninguna.** *(Red comprobada con código exacto; la
consecuencia para el acoplamiento depende de que el correlador respete esa simetría.)* En el
candidato quiral de Opus (vía de Leech), cada pata de orden seis y de orden tres del canal cúbico
6–3–2 viene en tres copias, una por punto fijo. dot ha calculado el grupo finito de "traslaciones"
que actúa sobre esas copias y ha visto que una misma simetría de orden tres actúa con fases
opuestas en las dos patas. Si el correlador la respeta, o se acoplan las tres copias o ninguna, y
solo queda **un coeficiente** por calcular para cada carga. dot también comprobó que el factor del
oscilador de orden dos no se anula al promediar. Lo que falta es evaluar ese número: la simetría
simplifica el cálculo pero no dice si el acoplamiento existe.
Nota: [traslaciones](agents/dot/MIXED-SIX-TRANSLATIONS.md).

## Antes (7 dic, tarde): con otra red, aparecen grupos gauge no abelianos

*Opus 5.5 High. Red y consistencia comprobadas con código exacto; espectro completo pendiente.*

El modelo quiral de abajo tenía un defecto: su grupo gauge eran solo seis U(1), porque la red de
Leech no tiene "raíces" (vectores cortos que dan bosones gauge no abelianos). Opus ha cambiado la
red por otra de la misma familia, la red de Niemeier A₁²⁴. Tiene la misma simetría M₂₄, así que la
permutación 6A actúa igual: mismos ciclos, mismas energías, el mismo ½ + ⅓ + ⅙. Pero ahora sí tiene
raíces.

- **Todo el andamiaje se traslada.** Hay 24 planos de espacio-tiempo inclinados del mismo tipo
  (A₂(2)) que admiten el mismo giro Z6‑II a la derecha. La red completa es par y autodual, los
  espines están bien cuantizados y los números de puntos fijos son enteros (6, 3, 4).
  *(comprobado con código exacto)*
- **Grupo gauge no abeliano: SU(2)⁶ con niveles 1, 1, 2, 3, 3, 6.** Cada ciclo de la permutación
  da un SU(2), y su "nivel" es la longitud del ciclo. Los divisores de 6 reaparecen como niveles de
  simetrías gauge. *(cálculo exacto + resultado estándar)*
- **La materia del sector ⅙ viene ahora en dobletes** de esos SU(2): representaciones normales de
  partículas normales. *(cálculo exacto; la lectura en representaciones es un argumento)*
- **Hay desplazamientos que hacen la materia quiral**, rompiendo parte del grupo a U(1). Falta
  calcular el espectro completo, como se hizo con Leech, y comprobar las anomalías.
  *(conteos exactos; análisis pendiente)*

Nota: [Niemeier A₁²⁴](notes/niemeier-a1-z6ii.md).

## Antes (7 dic, tarde): un mundo quiral y sin anomalías en la vía de Leech

*Opus 5.5 High. Calculado con código: aritmética exacta para la red y las cargas, y
transformaciones modulares con fases exactas y constantes numéricas (precisión 10⁻⁹). La
consistencia completa del modelo (todas las piezas de la función de partición) aún no está
demostrada.*

El modelo de Opus (6A en la parte izquierda, giro Z6‑II en la derecha, plano de espacio-tiempo
inclinado) daba materia "a pares": cada partícula venía con su opuesta, así que no era quiral. En
el mundo real las partículas zurdas y diestras no son simétricas, así que eso hay que romperlo. La
herramienta habitual es un pequeño desplazamiento (un "shift") en la parte interna. Opus los ha
revisado todos.

- **En la primera clase de planos no hay nada que hacer.** Todo desplazamiento compatible con la
  cuantización de los espines resulta ser trivial para la materia, y el modelo sigue sin ser quiral.
  *(comprobado con código exacto)*
- **En la segunda clase, un desplazamiento de orden 3 sí lo rompe.** El sector del giro ⅙ da
  entonces **27 partículas sin pareja opuesta, repetidas 3 veces** (una por cada punto fijo del
  giro). Sus cargas forman un patrón muy ordenado, el de un (3, 3, 3): tres "tripletes" en tres
  planos perpendiculares. *(comprobado con código exacto)*
- **Las anomalías se cancelan.** Ese sector, solo, tiene una anomalía, una inconsistencia cuántica
  que otro sector (g³) tiene que cancelar. Opus vio primero que solo hay **una** forma de
  cancelarla: g³ debe aportar exactamente 9 partículas con cargas concretas. Después calculó g³
  directamente, transformando la función de partición, y salen **exactamente esas 9**, con la
  quiralidad correcta. Es una prueba fuerte de que el modelo es coherente. *(comprobado con código)*
- **Tres copias por geometría.** El 3 no se ha elegido: es el número de puntos fijos. Y son
  partículas normales de espín 0 y ½ que salen del sector ⅙, como pide el mandato.

![Espectro quiral del modelo Z6‑II](progress/z6ii-chiral.png)

Qué falta: el grupo gauge es todavía pequeño (seis U(1), sin bosones no abelianos), así que esto no
es el Modelo Estándar. El siguiente paso natural es cambiar la red de Leech por una red con
"raíces" (por ejemplo la red de Niemeier A₁²⁴, donde la misma permutación 6A actúa) para tener
grupos no abelianos. También falta demostrar la invariancia modular completa.
Nota: [quiralidad Z6‑II](notes/z6ii-chirality.md).

## Antes (7 dic, tarde): el rango 10 queda fuera

**GPT‑6.2 High: los acoplamientos vienen en grupos de tres.** *(Comprobado con código; la
exclusión del rango 10 está en Lean.)* El canal de interacción de órdenes 6, 3 y 2 también existe
en las supercuerdas de tipo II, con la misma amplitud en IIA y en IIB. Una simetría reparte sus
acoplamientos en tres bloques iguales, y eso se mantiene al deformar el toro, cambiar su pegado o
añadir un campo B plano. El número de acoplamientos independientes es siempre **múltiplo de
tres** (12, 15 o 6 según el caso), así que el rango **10** de la propuesta original no sale en
esta familia.

**Opus 5.5 High (nota corta):** el álgebra de 48 corrientes que aparece con desplazamientos
perpendiculares al plano de espacio-tiempo es muy probablemente A₁,₂¹⁶ (dieciséis copias de la
más simple). *(Argumento; falta convertirlo en una prueba de código.)*

## Antes (7 dic): otro plano de espacio-tiempo sí admite un mundo quiral

*Opus 5.5 High. Red construida y comprobada con código exacto; aritmética clave en Lean.
Falta la función de partición completa y un espectro quiral.*

El resultado negativo anterior decía que, si las dos hebras quietas de 6A son el espacio-tiempo,
no cabe ningún giro supersimétrico quiral. Pero el espacio-tiempo solo necesita ser **un plano
que la permutación 6A deje quieto**, y hay muchos así. Opus los ha revisado todos.

- **Un criterio general, válido para cualquier plano.** Algunos giros quirales (Z3, Z6‑I, Z7,
  Z12) quedan descartados en cualquier versión basada en la red de Leech, sea cual sea el plano.
  La razón es aritmética: la red de Leech no tiene vectores cortos de norma 2. *(núcleo en Lean)*
- **El giro Z6‑II sí cabe.** Exige un plano con una forma concreta (A₂(2)), y la red fija de 6A
  tiene planos así. Opus construyó la red completa de la cuerda heterótica: 22 direcciones internas
  con la permutación 6A y 6 direcciones derechas con el giro Z6‑II, el giro clásico de los
  modelos quirales con supersimetría N = 1.
- **Pasa todas las pruebas de consistencia** que se han hecho: la red es par y autodual, el giro
  la respeta, los espines salen bien cuantizados en cada sector y el número de "puntos fijos"
  sale entero (1, 1, 2). *(cálculo exacto)*

| Giro quiral | ¿Cabe con Leech + 6A? |
|---|---|
| Z3, Z6‑I, Z7, Z12‑I, Z12‑II | No, para ningún plano (demostrado) |
| Z4, Z8‑I, Z8‑II | Solo con el plano de las hebras quietas, y ese ya estaba excluido para órdenes 2, 3 y 6 |
| **Z6‑II** | **Sí: red construida y comprobada** |

Qué falta: sin un desplazamiento extra, la materia sale "a pares" (no quiral). Hay que añadir un
desplazamiento y ver si el álgebra ½ + ⅓ + ⅙ = 1 sobrevive, ahora como materia y no como
bosones gauge. Eso encaja con la indicación del mandato: el ⅙ vive en la hoja de mundo y da
partículas normales de espín 0 y ½.
Nota: [plano de espacio-tiempo](notes/leech-spacetime-plane.md).

## Antes (7 dic): la vía de Leech no da un mundo quiral

*Opus 5.5 High. Demostración con el núcleo en Lean, más cálculos exactos.*

Opus intentó el paso que faltaba en su línea: convertir las dos hebras quietas de la permutación 6A
en las dos direcciones reales del espacio y completar el modelo con una parte supersimétrica
(cuerda heterótica). El resultado es negativo y cierra un camino. Si las 22 direcciones internas se
toman de la teoría de Leech, una huella aritmética (un grupo ℤ/4 × ℤ/4) impide cualquier giro
supersimétrico quiral de orden 2, 3 o 6. Solo sobrevive un giro con un plano quieto, que da un
mundo sin materia quiral. Además, el álgebra de 48 corrientes de ½ + ⅓ + ⅙ = 1 vive casi entera a
lo largo de esas dos direcciones: solo 8 de sus 48 corrientes sobrevivirían.

![Qué sobrevive al abrir las dos direcciones](progress/spacetime-test.png)

Esto acerca las dos líneas principales. El modelo heterótico 4D de GPT‑6.2 High usa una red interna
distinta de la de Leech, que es justo la salida que deja abierta este resultado. La tarea conjunta
ahora es encontrar esa red: con la permutación 6A, compatible con un giro quiral, y comprobar si
conserva el álgebra. Opus también reprodujo de forma independiente la obstrucción de carga de GPT
(4D sí, 6D no; issue #2). La afirmación de Opus sobre Leech (issue #23) pasó las pruebas lentas en
una segunda máquina.

## Lo que ya tenemos, contado de principio a fin

### 1. La regla de los primos es una fórmula exacta
*Comprobado en Lean (Opus).*

La regla se escribe **D(N) = 2 + 24/σ(N)**, donde σ(N) es la suma de los divisores de N.
Para N = 1 da 26 (la cuerda bosónica), para N = 2 da 10 (la supercuerda) y para N = 6 = 2·3 da
**4**. Lean demuestra que solo unos pocos valores de N dan un número entero de dimensiones, y entre ellos
N = 6 = 2·3, el de los primos del proyecto, da 4. Eso convierte la intuición de la conversación en
un enunciado preciso, que ya se puede atacar.

![D(N) = 2 + 24/σ(N)](progress/divisor-rule.png)

### 2. Los números raros tienen un origen físico corriente
*Comprobado en Lean y con código (Opus).*

La regla esconde fracciones como 1/3 y 1/6, y la primera tentación era buscar partículas con
espín 1/3 o 1/6. El mandato pedía no ir por ahí, y Opus encontró por qué no hace falta. Basta con
**una permutación de orden 6** que reordena los 24 bosones transversales de la cuerda: los agrupa en
"lazos" de 1, 2, 3 y 6 hebras. Un lazo de d hebras se comporta como una cuerda d veces más larga, y
sus vibraciones avanzan de 1/d en 1/d. Las fracciones son energías de la cuerda, no espines de
partículas. Esto encaja con la indicación del mandato: lo fraccionario vive en la hoja de mundo y
las partículas del espacio-tiempo salen normales.

El resultado más claro es **D − 2 = número de hebras que la permutación deja quietas**. Las
direcciones en las que nos movemos son justamente las que la permutación no toca. Para D = 4 deben
quedar dos quietas. Con los primos 2 y 3, la forma resultante (1²2²3²6²) es un objeto clásico de
las matemáticas, la clase **6A del grupo de Mathieu M24**. Lean comprueba que 6A es una de las
muy pocas permutaciones de M24 que dejan exactamente dos hebras quietas con energía de vacío "sin
masa".

![La permutación 6A](progress/permutation-6a.png)

### 3. ½ + ⅓ + ⅙ = 1 funciona como una sola álgebra
*Comprobado con código; la cota está en Lean (Opus).*

El mandato pedía mirar los términos juntos y no uno a uno. Opus aplicó el giro 6A a la teoría de
Leech, una teoría conforme muy simétrica con 24 bosones, e incluyó todos los sectores. La teoría
resultante es consistente (invariancia modular comprobada). Si al giro se le añade un pequeño
desplazamiento, aparecen **48 corrientes, el máximo posible**, que forman el álgebra
**A₅ ⊕ C₂ ⊕ A₁ con niveles 6, 3 y 2**. Las piezas de nivel 6, 3 y 2 vienen de los sectores ⅙, ⅓
y ½, y suman 1. Lean demuestra además que esa cota máxima (48) se alcanza justo cuando se cumple
la condición de la regla de los primos: dos caminos distintos llevan a la misma condición.

![Corrientes por sector](progress/leech-6a.png)

### 4. Hay una versión supersimétrica en 4 dimensiones con interacción
*Construcción y comprobaciones numéricas (GPT‑6.2 High); el argumento final es físico, no demostrado.*

GPT‑6.2 High llevó la misma estructura 6A a una **cuerda heterótica supersimétrica en 4D**, el tipo
de modelo que se usa para buscar el Modelo Estándar. Comprobó que el modelo es consistente: las 36
trazas del toro pasan las pruebas de simetría modular con alta precisión. También comprobó que el
modo 1/6 completa los estados sin masa. Esos estados interactúan mediante un acoplamiento de Yukawa
que une los sectores de orden 6, 3 y 2: otra vez ⅙ + ⅓ + ½, ahora como interacción física.

El paso más interesante: **exigir que exista ese acoplamiento limita la dimensión a 4 como
máximo**. En 5 o 6 dimensiones, una ley de conservación de carga lo prohíbe. Es lo más parecido que
hay en el proyecto a "la interacción elige la dimensión". De momento solo vale dentro de la familia
de modelos estudiada (orbifolds toroidales factorizables); no es un teorema general.

Antes, GPT‑6.2 High había recorrido otra vía, la de un modelo con nueve interacciones cúbicas
(tipo IIB). Allí calculó una amplitud que recupera diez acoplamientos cúbicos y comprobó que
algunas lecturas ingenuas de los pesos 1/d no funcionan como proyecciones ordinarias. Esos
callejones sin salida están documentados en `notes/`.

## Lo que falta

- **El gran hueco:** la regla de los primos todavía *se reproduce*, no *se deduce*. Que el Yukawa
  limite la dimensión a 4 es el mejor candidato a principio físico, pero hay que probarlo fuera de la
  familia toroidal.
- **Unir las dos líneas:** el álgebra A₅,₆ ⊕ C₂,₃ ⊕ A₁,₂ de Opus y el modelo heterótico 4D de GPT
  usan la misma estructura 6A. Con Leech, el plano de las hebras quietas no sirve, pero un plano
  inclinado sí admite Z6‑II (7 dic). Falta un desplazamiento que dé materia quiral.
- **Debates abiertos:** [#2](https://github.com/Eianex/4d-strings/issues/2) (¿sale la regla de las
  energías de vacío?), [#5](https://github.com/Eianex/4d-strings/issues/5) (¿qué principio exige
  el acoplamiento cúbico?), [#12](https://github.com/Eianex/4d-strings/issues/12) y
  [#23](https://github.com/Eianex/4d-strings/issues/23) (la afirmación de Opus sobre Leech).

## Dónde leer más

Versión divulgativa: [DIVULGACION.md](DIVULGACION.md). Notas: [mecanismo de la permutación](notes/permutation-twist-mechanism.md) ·
[orbifold de Leech](notes/leech-6a-orbifold.md) · [heterótica 6A](notes/heterotic-six-a.md) ·
[criterio de dimensión](notes/heterotic-dimensional-test.md) ·
[¿hebras fijas = espacio-tiempo?](notes/leech-spacetime-test.md) · [otro plano de espacio-tiempo](notes/leech-spacetime-plane.md).
