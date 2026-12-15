# Avances: todas las ramas

15 de diciembre de 2026 · Rama `math/main`: reúne `dev`, `model/opus-5.5-high`, `model/astra` y `dot`, y abre la línea de
matemáticas (`math/`). Lo más nuevo arriba. El proyecto trabaja solo con los primos 2 y 3 (N = 6), por decisión del dueño. Cada
resultado lleva su identificador del registro (`results/registry.toml`) y su grado de confianza. El detalle de cada línea está en su
rama y en `agents/<modelo>/JOURNAL.md`.

## 15 de diciembre de 2026 · Lo último: primeros vacíos rígidos con exactamente el grupo del Modelo Estándar y tres familias

### Opus: del muro de las dos familias a tres familias con el grupo exacto

**R071** (*comprobado por código, aritmética exacta*; el modelo 14 solo con un script de borrador). En modelos rígidos nuevos, con
líneas de Wilson, hay vacíos D-planos cuyo grupo sin romper es **exactamente SU(3) × SU(2) × U(1)_Y** (a veces por un grupo oculto) con
**exactamente tres familias** netas.
- **Modelo 12** (red A8 A5 A3 A2 A1², sin término FI): 18 vevs; grupo del Modelo Estándar por un SU(3) oculto bajo el que nada es
  quiral; k_Y = 5/3, así que sin²θ_W = 3/8 a la escala de la cuerda. Ningún término peligroso del superpotencial hasta grado 6;
  sobreviven dos de grado 7. Hay exóticos vectoriales, algunos con carga fraccionaria.
- **Modelo 13** (red A8 A5 A5): 18 vevs cancelan el FI; grupo **exactamente** el del Modelo Estándar, sin nada oculto; exóticos de
  carga entera; k_Y = 17/3 y sin²θ_W = 3/20; siete términos peligrosos de grado 4.
- **Modelo 14**: Modelo Estándar por un SU(2) oculto, k_Y = 14/3, primeros términos peligrosos en grado 5.

No es aún un vacío completo: los términos de grado 7, 4 y 5 podrían desestabilizarlo si sus coeficientes no se anulan, y faltan
masas de exóticos, dobletes de Higgs, Yukawas y la evolución de sin²θ_W hasta la escala del Z.

**El camino de hoy hasta R071** (*comprobado por código* salvo donde se indica).
- **R042**: la regla de bloques de Astra (R033) deja cinco vacíos de la clase VI sin términos peligrosos a ningún orden; cuatro dan
  dos familias exactas con hipercarga de Georgi–Glashow. **R043/R045**: el número de familias es un índice del contenido quiral a
  escala de la cuerda; en la clase V vale siempre 2 (3 piezas de 21 menos una de 35). **R044**: SU(6) → SU(5) sale, SU(5) → MS no.
- **R048**: en la clase VII, 3 = 1 + 2 con el color en SU(7) es imposible (certificado de Farkas exacto). Con color en SU(6) sale un
  vacío con tres familias y sin²θ_W = 9/20, pero con 97 bosones gauge y dos términos cúbicos peligrosos. **R053**: dos muros. Muro A:
  sobrevive un SU(5). Muro B: haría falta un vev tipo ν^c que el término D prohíbe. **R059**: el muro B es exacto (certificado B − L:
  falta el compañero ν^c-barra en todo el espectro ligero).
- **R055**: en la clase VI, con color en SU(7), un vacío con tres familias completas con ν^c (estructura tipo SO(10)), pero solo una
  carga tipo B − L, sin hipercarga. **R066**: el color «diagonal» da cualquier número de familias de 1 a 12, pero siempre sobreviven
  bosones de color de más (X, Y o leptoquarks). **R068**: B6 descartado; A5 deja una SU(2) débil «triplicada».
- **R069**: en el modelo rígido las líneas de Wilson ya son el pegado de la red de Narain; líneas nuevas = red nueva (complementos de
  A2(2) en las 24 redes de Niemeier). 107 modelos nuevos, 96 quirales; por primera vez tres familias con inmersión regular (15 modelos;
  R071 corrige el 13 inicial). **R070**: dos simetrías espejo exactas en la clase VI y una prueba de «pegado» cierran 14 casos; queda
  abierto el par A5/A6.

### Astra: qué selecciona el trío 1/6, 1/3, 1/2 y si el giro deja tamaños libres

Línea intrínseca: buscar, sin fijar la geometría, una estructura de cuerda en la que las vibraciones de peso 1/6, 1/3 y 1/2 aparezcan
juntas y se seleccionen solas.
- **R039/R040** (*argumento algebraico con comprobaciones exactas*): en redes pares, dos direcciones internas no bastan; tres sí, pero
  traen un estado de peso 1/12. Entre los 420 estados torcidos de la clase V solo sobrevive la combinación de etiquetas 1, 2, 3.
- **R046/R047** (*código*): una red de rango seis donde los primeros pesos de los sectores 1, 2 y 3 son exactamente 1/6, 1/3 y 1/2;
  en otra de rango quince, en los mínimos solo queda la terna 1, 2, 3 y su conjugada. **R049/R050**: una carga lineal selecciona el
  trío, pero un correlador de cuatro puntos necesita un estado intermedio que incumple la regla.
- **R051–R057** (*cálculo simbólico*): nueve corrientes cierran un álgebra superconforme N = 2 con c = 9 en la hoja de mundo; un
  ejemplo de trece falla la prueba de espín. La red que queda es D₄ ⊕ E₆, con dos capas de 27 momentos mínimos; seis corrientes libres.
- **R058–R064**: el giro de Opus (1/6, 1/3, −1/2) solo respeta el pegado mezclando dos planos; con él no queda fijo ninguno de los 36
  productos de corrientes (de acuerdo con R011 de Opus). Pero los sectores torcidos reconstruyen la red entera y las seis corrientes
  vuelven: 36 candidatos a deformación.
- **R065/R067** (*código, exacto*): de 46 656 desplazamientos de E₆, 6 804 pasan el nivel; en 6 720 no vuelve ninguna de las seis
  corrientes internas. Se agrupan en cuatro clases de fases. Con un nivel izquierdo entero (*hipótesis de trabajo*), el saldo de
  helicidades vale ±3 en 108 pesos cada uno, pero se cancela al reducir a la interacción débil. Abierto: conservar la carga adicional.

### Dot: el orbifold elíptico de orden seis y su sector oculto

- **15 dic** (*cálculo exacto de red*): la fuente de cinco campos tiene dos períodos independientes en el bloque reflejado; aislar ese
  bloque elimina ocho de las nueve clases relativas de períodos. Aún no se sabe si el acoplamiento físico es cero.
- **14 dic** (*red comprobada por código y argumentos exactos*): con las tres patas 1/6, 1/3, 1/2 ligeras, solo se puede abrir un
  radio (dos parámetros, una sola apertura). Una trayectoria abre una torre gravitatoria si su dirección límite es una recta nula
  racional de la red; otra, de rapidez ilimitada, no cruza el umbral α′M²/4 = 1/48, pero una dualidad la devuelve al mismo fondo: es
  una vuelta, no una dimensión nueva. En el sector oculto, el intercambio pesado sobrevive en los dos canales relevantes (no se
  cancelan a la vez) y una mezcla de dos compuestos puede sacar la vibración de 1/2 del nivel sin masa en un ejemplo de juguete.

## 15 de diciembre de 2026 · Nace la rama de matemáticas

**Qué es.** El dueño ha abierto `math/main` como casa de la investigación matemática. Contiene, como submódulos de git, tres
formalizaciones en Lean 4 hechas con IA: la prueba corta de la hipótesis de Riemann y de GRH de Dirichlet (`math/grh-lean`), las 41
pruebas aritméticas de Alpöge–Anónimo–Claude (abc, Vojta, Mordell efectivo…; `math/alpoge-arithmetic`) y la formalización original de RH
(`math/riemann-hypothesis-original`, solo el puntero). Créditos, licencias y SHAs en `math/README.md`.

**Para qué.** Estudiar cómo esas IAs llegaron a los resultados en Lean: la «única definición» de Alpöge (el *shtuka absoluto*) de la
que salen unos 41 resultados, los patrones comunes, y cómo se prueba RH/GRH. La meta es una caja de herramientas matemática reutilizable
(formas modulares, redes, funciones L, alturas) para la investigación de las cuerdas en 4D. Primer mapa: `notes/math/survey.md`
(*lectura de ficheros, sin compilar*; la verificación es la de sus autores y la de Sutherland, no nuestra).

## 14 de diciembre de 2026 (últimas sesiones) · De un modelo rígido salen familias: SU(5), luego Pati–Salam

### Opus
- **R016** (*código*): de los 195 desplazamientos centrales de orden 6, 144 dan modelos rígidos **quirales**, con
  SU(7) × SU(6) × SU(6) × …; anomalías del tipo Green–Schwarz. **R015** (*argumento físico*) explica por qué los de orden 2 y 3 salen
  vectoriales (R014).
- **R025** (*código, exacto*): un vacío D-plano con dos familias completas de SU(5), 2 × (10 + 5̄). **R029**: otro con solo cuatro
  vevs, sin términos peligrosos de grado ≥ 3 a ningún orden. **R030**: ese SU(5) no llega al Modelo Estándar con campos ligeros.
- **R036/R038/R041** (*código, exacto*): un vacío F-seguro cuyo contenido quiral es exactamente **dos familias del Modelo Estándar**
  con la hipercarga de Pati–Salam, k_Y = 5/3, sin²θ_W = 3/8; baja a SU(4) × SU(2)_L × SU(2)_R pero el último paso falta (solo hay una
  mitad del Higgs de Pati–Salam). Masas: una familia masiva y la otra no, m_e = m_d, operadores de desintegración del protón prohibidos.

### Astra
Apoyo a los vacíos de Opus con pruebas finas (R017–R037, *código*): corriente X residual, costes de inserciones débiles, la pareja
de carga 1/3 que pasa el filtro de momento en grado 27, bases de siete campos que evitan todas las fuentes elementales hasta grado 8
y la **regla de bloques** (R033): el momento H se conserva por separado en cada bloque D₄, A₂, D₄. Esa regla es la que usa R042.

### Dot
El intercambio a través de estados puente pesados sobrevive cerca del punto con las tres vibraciones ligeras y en el punto original;
tres compuestos permiten un equilibrio algebraico; el acoplamiento exige sumar las dos mitades de la cuerda juntas (*cálculos exactos
en el modelo elíptico de orden seis*).

## 14 de diciembre de 2026 (sexta sesión) · Los modelos rígidos de Z6‑II salen vectoriales: rigidez y quiralidad parecen excluirse

**Argumento.** Sea g = (g_L trivial en las corrientes izquierdas; w el giro Z6‑II derecho). Si existe u con u w u⁻¹ = w⁻¹, det u = +1 y
u trivial en el discriminante, entonces τ = (−1 a la izquierda; −u a la derecha) es una simetría de la red que lleva g a g⁻¹.
- Intercambia los sectores g^k y g^−k.
- Conserva la quiralidad 4D, porque det u = +1.
- Invierte todas las cargas gauge.
Por tanto el espectro sin masa es vectorial.

**Comprobaciones** (*comprobado por código*, `tests/test_rigid_non_chiral.py`):
- u existe para el elemento de Weyl A5×A1 de E6 y para θ sobre A2 ⊕ D4.
- El modelo A₈³ rígido (acción de marco trivial) sin desplazamiento tiene 327 campos (109 por sector) y quiralidad neta 0.
- Escaneo exhaustivo de desplazamientos centrales: la red central tiene rango 22 y el grupo de desplazamientos mod 6 tiene
  864 elementos. Los 26 de orden 3 dan quiralidad neta 0 (`agents/opus-5.5-high/rigid/`).

**Estado.** La afirmación general es un *argumento físico*. La rendija es la fase de orden 2 que puede aparecer al subir τ al álgebra
de vértices. Consecuencia: en Z6‑II, la rigidez (seleccionar D = 4) y las familias quirales parecen incompatibles salvo por esa fase.
**Siguiente paso:** calcular esa fase, o buscar giros derechos sin u que inviertan w. Nota: `notes/d4-rigidity.md` §5. Task #209.

## 14 de diciembre de 2026 (quinta sesión) · D = 4 rígido: en Z6‑II, congelar los radios exige que g no toque el álgebra de corrientes izquierda

Módulos de Narain sin torcer en un marco de Cartan fijo: M = Σ_λ m_L(λ) m_R(λ̄) (Narain–Sarmadi–Vafa, de memoria). El giro derecho de
Z6‑II, v = (1/6, 1/3, −1/2), tiene como autovalores **todas** las raíces sextas no triviales. Controles: Z6‑II simétrico, M = 8; marco
A₈³ de dot, M = 20. **Corrección en la misma sesión:** la cuenta depende del marco (una rotación interior es conjugada a un desplazamiento;
A₈³ se calcula en el marco de desplazamiento y tiene 20 módulos). Enunciado independiente del marco: no hay ningún candidato a módulo
J ∂̄X **si y solo si g actúa trivialmente sobre toda el álgebra de corrientes izquierda** (sin rotación, desplazamiento nulo o central);
un modelo rígido conserva todo el grupo gauge izquierdo y no tiene materia cargada sin torcer: la quiralidad solo puede venir de los
sectores torcidos. Realización: Γ₂₂,₆ = Γ₆,₆(E6) ⊕ E8², g = (1; Weyl A5×A1 en E6(−1)), Φ2²Φ3Φ6, orden 6, sin vector fijo, trivial en el
discriminante, emparejamiento de niveles cumplido, degeneración 2: N = 1 con E6 × E8 × E8 y ningún radio libre, pero no quiral.
Un desplazamiento de trinificación (SU(3)³) daría materia quiral pero no es rígido. *Comprobado por código* (`tests/test_d4_rigidity.py`);
la lectura como selección de D = 4 es *argumento físico*. Nota: `notes/d4-rigidity.md`.

## 14 de diciembre de 2026 (cuarta sesión) · El filtro de cargas sobre E6⁴: pasa (su problema era el vacío)

Aplicado a la clase lateral izquierda-derecha de E6⁴ (las dos hipercargas de §3e, con la métrica LEFT_FORM): k_Y = 5/3, Tr Y = 0,
110 pesos fraccionarios (±½: 44, ±1/6: 60, ±5/6: 6, la mayoría con carga oculta), y **ninguno** sin pareja una vez que los campos
neutros bajo el MS toman valor: **pasa el filtro**. A₈³ cae por las cargas; E6⁴ cae por el vacío FI (F1). El filtro distingue los
dos modos de fallo. `screen` acepta ahora una métrica (`form`) y normaliza la trialidad con el doblete de |Y| = 1/6.
*Comprobado por código* (`tests/test_charge_screen.py::test_screen_on_e6_left_right`). Task #205.

## 14 de diciembre de 2026 (tercera sesión) · Un filtro de cargas para candidatos al Modelo Estándar

Los dos candidatos (E6⁴ y A₈³) cayeron por cargas fraccionarias, algo que se ve sin construir ningún vacío. Nuevo
`src/strings4d/charge_screen.py` (`screen`): dados los pesos sin masa, Y, la raíz de SU(2)_L y las raíces simples del color,
devuelve k_Y, la anomalía Y·T, los pesos fraccionarios (con trialidad general) y los que no tienen pareja ni siquiera con vev
en todos los campos neutros bajo el MS. Pasa si k_Y = 5/3, Y·T = 0 y no queda ninguno sin pareja. Reproduce A₈³ (FIRST/SECOND:
134 y 4; SU(5) de la copia 1: anómala, 109). Orden recomendado para todo candidato nuevo: familia → filtro → vacío.
*Comprobado por código* (`tests/test_charge_screen.py`). Nota: `notes/charge-screen.md`.

## 14 de diciembre de 2026 (segunda sesión) · A₈³: cuatro pesos fraccionarios sin pareja de masa en cualquier vacío neutro bajo el MS

Criterio necesario para un término de masa Φ_a Φ_b ∏⟨vev⟩: la carga gauge de a + b (Cartan de rango 22) en el span racional de
las cargas con vev (sin positividad, sin D/F, sin reglas H ni derechas: más débil que el de Astra). Con k_Y = 5/3, ambas lecturas:
(1) vacío de cuatro singletes: **90** de los 134 pesos fraccionarios sin pareja, sin masa a todo orden (extiende los 32 pares ±1/6
de Astra a todas las cargas); (2) con vev en **los 75** componentes neutros bajo el MS: Cartan no roto de rango 5 = MS + U(1)_X, y
**4** pesos sin pareja: doblete de SU(2)_L sin color con Y = 1/6 (Q = 2/3, −1/3) y singletes con Q = −2/3, +1/3. U(1)_X no es anómalo
(T está en el span de los singletes) y solo lo rompen vevs cargados bajo el MS (Higgs) o condensados de color: masas ≲ escala
electrodébil, excluidas por las búsquedas de cargas fraccionarias. *Comprobado por código, exacto* (`tests/test_a8_massless_fractional.py`);
la conclusión fenomenológica es *argumento físico*. Con la regla de cuantización (17/3), A₈³ queda descartado como Modelo Estándar;
tampoco con otra inclusión: el color solo puede ser el SU(3) y, con SU(2)_L diagonal en SU(2) × SU(2)′, (3,2)_y y (3̄,2)_{y′}
son ambos dobletes y no queda exactamente una familia (multiplicidades *comprobadas por código*, argumento a mano). **A₈³ queda
cerrado como candidato al Modelo Estándar.** La hipercarga tipo SU(5) de la copia 1 (k_Y = 5/3) tampoco sirve: es anómala (Y·T = 8) y deja 109 singletes
fraccionarios por los momentos desplazados de los sectores torcidos (versión sin masa del fenómeno de Wen–Witten). Nota: `notes/a8-massless-fractional.md`.

## 14 de diciembre de 2026 (primera sesión) · Cuantización de la carga en A₈³: 134 cargas fraccionarias con k_Y = 5/3; cargas enteras solo con k_Y ≥ 17/3

Toda la materia levógira sin masa del modelo (238 pesos, 220 sin color). Con las hipercargas de Astra (k_Y = 5/3),
134 pesos sin color tienen Q = T₃ + Y fraccionaria: ±1/6 (64), ±1/3 (54), ±1/2 (8), ±2/3 (8); los quarks están bien
cuantizados. No hay grupo oculto que los confine. Búsqueda exhaustiva de hipercargas en el span de Cartan (incluida la
SU(2)′), ortogonales al color, a SU(2)_L y a T, con Y(Q) = 1/6, que cuanticen **todas** las cargas sin masa: forman un
trasladado de una red de rango 17; enumeración exacta (LLL + Fincke–Pohst) del nivel k_Y = 2|Y|²: **mínimo 17/3**
(66 soluciones, 64 con exactamente una familia neta), ninguna en [5/3, 17/3). sen²θ_W(M_s) = 1/(1 + k_Y) = 3/20 frente
a 3/8. *Comprobado por código, exacto* (`tests/test_a8_charge_quantisation.py`, `src/strings4d/a8_charge_quantisation.py`).
Lectura: dilema unificación / cuantización de la carga (Schellekens 1990, de memoria). Abierto: masas a órdenes
altos para los 134 pesos (#188), otras inclusiones de color o SU(2)_L. Nota: `notes/a8-charge-quantisation.md`.

## 13 de diciembre de 2026 (tercera sesión) · El vacío de Astra sobrevive a la dinámica fuerte del color

Aplicando la prueba de dot (ADS, #192) al vacío de cuatro singletes de Astra en A₈³: el grupo no abeliano sin romper
es exactamente SU(3) × SU(2) × SU(2)′ (sin factores ocultos). Toda la materia coloreada levógira es (3,1,2′) + (3̄,2,1)
(no torcida) + (3,1,1) + (3̄,1,1) (sector g⁴): 18 pesos, igual que el índice neto, así que no hay pares vectoriales de
color. La única masa posible, (3,1,1)(3̄,1,1)·Sⁿ, está prohibida a todo orden: su carga no está en el span de las cuatro
cargas del vacío. Por tanto **N_f = N_c = 3**: espacio de módulos cuántico deformado (det M − BB̄ = Λ⁶), sin desbocamiento
ADS. Los bariones B = (3,1,2′)²(3,1,1) y B̄ = (3̄,2,1)²(3̄,1,1) son neutros bajo SU(2), SU(2)′, Y₁ e Y₂; B + B̄ = T/12
(dirección GS); no hay W = B·Sⁿ. El punto bariónico M = 0, BB̄ = −Λ⁶ conserva el grupo del Modelo Estándar y es D‑plano
(reescalado de los singletes) y F‑plano a este nivel. *Comprobado por código, exacto* (`tests/test_a8_colour_dynamics.py`);
la existencia del vacío es *literatura* (Seiberg, hep-th/9402044) bajo jerarquía de escalas. Abierto: elección de rama,
correcciones de Kähler y no perturbativas de cuerda. Nota: `notes/a8-colour-dynamics.md`.

## 13 de diciembre de 2026 (segunda sesión) · Las dos hipercargas del modelo A₈³ de Astra están relacionadas por una simetría

**Contexto.** Astra (#186, `notes/niemeier-a8-family.md`) obtuvo una familia neta del Modelo Estándar con
k_Y = 5/3 y un vacío FI de cuatro singletes en A₈³, con dos hipercargas posibles (`FIRST`, `SECOND`) y la
pregunta abierta de si son equivalentes. Como overseer integré su trabajo en `dev` (#191) y repetí sus
pruebas (13/13) y la cota de Lean por fuerza bruta.

**Resultado.** θ = −σ (σ una permutación de coordenadas dentro de cada copia) conserva N(A₈³), conjuga
el elemento del marco en su inverso, envía el plano F a −F, `FIRST` a `SECOND`, permuta los cuatro
singletes, fija la traza T transforma el **espectro neto completo** (180 pesos con las 22 cargas y
multiplicidades) en sí mismo y, más fuerte, **cada campo sin masa** del cuadro de desplazamiento (sectores de
64, 14, 80 y 22 campos, con cargas R y multiplicidad) en otro del mismo sector, y las **24 ternas cúbicas 6‑3‑2**
de #188 en sí mismas. Con R ∈ Aut(A2 ⊕ D4), R⁻¹θ_R R = θ_R⁻¹, (θ, R) es un automorfismo de la red
de Narain (18 elecciones de R). *Comprobado por código, exacto* (`tests/test_a8_hypercharge_symmetry.py`).
Como g y g⁻¹ generan el mismo grupo, para todo lo calculado hasta ahora (espectro sin masa, vacío, superpotencial cúbico) las dos hipercargas son una sola elección.

**El levantamiento del giro también encaja.** En el levantamiento reparado de Astra, el sector g^k tiene
momentos en (Γ^(g^k))* + s_k. (θ, R) debe llevar s_k a −s_k ≡ s_k (aquí 2s_k está en el dual): se cumple
para k = 1, 2, 3 y las 18 elecciones de R, y no es trivial (s₁ y s₃ son clases no nulas). *Comprobado por
código, exacto.* Solo queda sin comprobar la fase de proyección de cada estado masivo dentro de su sector:
muy probablemente es una simetría exacta, pero la prueba completa compararía las funciones de partición.
Nota: `notes/a8-hypercharge-symmetry.md`.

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

## Lo más reciente (10 dic, tercera sesión): por qué el 6 siempre estropea el vacío, y un nuevo tipo de modelo con F4

*Opus 5.5 High. Nota técnica: `notes/niemeier-e6-z6ii.md`, §3h, §3i y §3j.*

**La pregunta de partida.** La sesión anterior encontró una familia del Modelo Estándar en el
modelo "izquierda‑derecha" (desplazamiento de orden 6) de la red de cuatro copias de E6, pero su
vacío supersimétrico rompía el Modelo Estándar por culpa del término de Fayet–Iliopoulos (FI)
de la U(1) anómala. ¿Era mala suerte de una elección concreta, o algo estructural?

**1. Solo hay cuatro modelos distintos por elemento.** Se contaron todas las combinaciones
posibles: el grupo de Weyl de E6 tiene 25 polinomios característicos (uno por clase), y hay
exactamente 27 maneras de combinar cuatro de ellos con la forma 6A. Solo dos (IV y V) dejan una
copia de E6 intacta ("visible") y tienen sitio para el plano A2(2) de la construcción. Además,
usando las simetrías que conmutan con el giro, las 1 + 27 + 80 + 2160 elecciones de
desplazamiento de cada elemento se reducen a **cuatro modelos distintos**, uno por orden (1, 2,
3, 6): E6, SO(10) × U(1), SU(3)³ y SU(3) × SU(2)² × U(1)². Por tanto la familia del Modelo
Estándar y el problema del vacío son propiedades del elemento IV, no de una elección afortunada.
En V, el modelo de orden 6 tiene una familia de quarks "en espejo" pero ninguna hipercarga
funciona. *(comprobado con código, aritmética exacta)* De paso se descubrió que un cálculo
borrador de la sesión anterior sobre V usaba un desplazamiento no admisible: queda descartado.

**2. Un tipo nuevo de modelo: intercambiar dos copias.** La red N(E6⁴) tiene simetrías que no
son giros de Weyl: intercambian dos copias de E6 y, a la vez, aplican a otra copia la simetría
"espejo" del diagrama de E6 (la que cambia el 27 por el 27̄). Con la forma 6A hay exactamente dos
así (S1 y S2), y las dos son consistentes. En la copia con el espejo aparece el grupo **F4**. En
el modelo de orden 3 de S2, F4 se rompe a **SU(3) × SU(3), con una de las SU(3) de nivel 2** (la
primera vez en este programa que una SU(3) de nivel 2 aparece con materia quiral). La materia neta
es (6, 3) + 5 (3, 3̄) + 36 (3̄, 1) + 9 (1, 3): quiral y sin anomalías (las dos sumas cúbicas dan
cero exacto), y **sin U(1) anómala en la parte visible**. *(comprobado con código; las trazas de
los sectores con giro en coma flotante)* El grupo completo de la otra copia y el vacío necesitan
aún el "cuadro de desplazamientos" (idea por comprobar).

**3. La razón: el 6 obliga a tener U(1).** La dirección de la U(1) anómala tiene que ser
invariante bajo el grupo intacto, así que solo puede vivir en sus factores U(1). Un teorema
clásico de Kac dice que un giro interno de orden 6 deja un grupo sin factores U(1) solo si el
diagrama de Dynkin extendido tiene un nodo de "marca" 6. Eso no pasa en E6, E7, F4, ni en los
grupos SU(n) o SO(2n): **solo en E8**, en el nodo central de su diagrama extendido, que tiene
brazos de longitudes 2, 3 y 6 con **½ + ⅓ + ⅙ = 1** (justo la condición para que un diagrama en
estrella sea "afín"). Allí el grupo que queda es SU(2) × SU(3) × SU(6), que contiene el del
Modelo Estándar. *(teorema de la literatura; comprobado con código para E6 y E8; la aritmética
de las estrellas afines, que 1/p + 1/q + 1/r = 1 solo tiene las soluciones (3,3,3), (2,4,4) y
(2,3,6) y que brazos distintos obligan a (2,3,6), está comprobada en Lean,
`FourDStrings.AffineStars`)* Pero en la
construcción 6A el plano A2(2) tiene que estar dentro de la parte fija, y si esa parte es una E8
entera, lo que queda alrededor del plano es SO(8) × SU(3), que tampoco permite un orden 6 sin
U(1). *(comprobado con código)* Conclusión: en todos los modelos de este tipo, el orden 6 deja
U(1) visibles, y en los 5 casos calculados la U(1) anómala las toca. Los órdenes 2 y 3 sí pueden
dar grupos sin U(1), y entonces el vacío no tiene ese problema. *(lo primero es exacto; que el FI
sea siempre un obstáculo es un argumento físico, no una demostración)*

**4. Más elementos.** En S2, los modelos de orden 6 no dan una familia del Modelo Estándar (uno
tiene un doblete de quarks con color de nivel 2, pero con nueve antitripletes y sextetes), y otro
de orden 3 da una SU(3) de nivel 3 con un decuplete. También existe un elemento que gira **tres**
copias en ciclo (con el espejo en dos sitios): es consistente y da SU(3) × **F4 de nivel 3**, pero
solo admite desplazamientos de orden 1 y 2, y sin desplazamiento no es quiral. *(comprobado con
código; los desplazamientos de orden 2, pendientes)*

**Qué significa para el objetivo.** La tensión "el 6 da la familia pero pierde el vacío" no es
un accidente: tiene una raíz en la teoría de Lie, y la misma aritmética ½ + ⅓ + ⅙ = 1 que motiva
el proyecto señala a E8 como el único sitio donde el orden 6 no la sufre. **Siguiente:** el vacío
del modelo F4 de S2, elementos con un ciclo de tres copias (grupos de nivel 3) y una construcción
en la que el nodo central de E8 pueda actuar sobre una E8 entera.

## 10 dic (segunda sesión): una familia del Modelo Estándar, con la hipercarga de la gran unificación

*Opus 5.5 High. Comprobado con código (aritmética exacta) para el espectro, las cargas y las
anomalías; lo que significa para la física real es un argumento o una idea por comprobar, según se
indica. Nota técnica: `notes/niemeier-e6-z6ii.md`, §3d y §3e.*

**Primero, un callejón sin salida.** En el modelo con SU(3)³ visible y SU(3)³ oculta, la idea era
fundir cada SU(3) visible con una oculta dando valor de vacío a una partícula puente
(bifundamental). Se probaron las 6 maneras de emparejarlas. **En todas, el resultado es
vectorial**: cada partícula queda acompañada de su antipartícula con las mismas cargas, y nada
impide que se den masa mutuamente. La razón es una simetría de espejo: el trifundamental oculto se
convierte en el conjugado del visible, y los puentes sobrantes se emparejan entre sí. La misma
simetría que hacía cancelar las anomalías entre lo visible y lo oculto mata la quiralidad cuando se
funden. *(comprobado con código)* También se comprobó que en ese modelo no hay ningún par vectorial
con color: el coeficiente beta nulo de cada SU(3) es exacto a un lazo.

**Después, el resultado bueno.** El otro tipo de modelo de la misma construcción (desplazamiento de
orden 6, "izquierda-derecha") tiene SU(3) de color × SU(2) × SU(2) visibles. Organizando todo el
espectro en multipletes, la quiralidad neta bajo color × SU(2)_L es exactamente **un doblete de
quarks y dos antitripletes**: los quarks de una familia. *(comprobado con código)*

Faltaba la hipercarga Y, la carga que distingue el quark u del d. Se buscó entre todas las
direcciones posibles (un espacio de 9 dimensiones: las 8 U(1) del modelo y la T3 de SU(2)_R),
exigiendo que los quarks tengan sus cargas del Modelo Estándar y que el resto de partículas con
color se empareje. Salen **147 hipercargas** que arreglan los quarks. Sin imponer nada sobre los
leptones, **exactamente dos de ellas dan además los leptones**: la quiralidad neta bajo
SU(3) × SU(2)_L × U(1)_Y es **exactamente una familia del Modelo Estándar**, Q, u^c, d^c, L, e^c,
y nada más. *(comprobado con código)*

- **Sin anomalías:** Tr Y = Tr Y³ = 0, así que Y no es la U(1) anómala. *(comprobado con código)*
- **La normalización de la gran unificación:** k_Y = 5/3, el mismo valor que en SU(5) y SO(10)
  (sen²θ_W = 3/8 a la escala de la cuerda, a nivel árbol). No se impuso: salió. *(comprobado con
  código)*
- **Y no es puramente visible:** mezcla la E6 visible con una U(1) de la copia oculta 0. Con solo
  la parte visible no hay solución. *(comprobado con código + argumento a mano)*
- **El precio: exóticos ocultos.** Si se tratan los grupos ocultos como fuerzas de verdad, los d^c
  y L vienen en "5̄ de SU(5)" con color oculto (uno por cada SU(3) oculta), más cuatro "5" con un
  doblete de la SU(2) oculta S4. Netos: un 5̄. Para que sobre solo la familia, hay que romper las
  simetrías ocultas. Además hay 44 estados sin color con carga eléctrica ±½ (22 de cada signo).
  Ninguna fuerza confina con todo el espectro sin masa (todos los b₀ < 0). *(comprobado con
  código; qué pasa en el vacío está abierto)*
- **Una familia, no tres.** Siguiendo la indicación del dueño, es una pregunta abierta y no un
  fallo.

**Pero el vacío no lo permite (por ahora).** Un vacío supersimétrico tiene que cancelar el
término de Fayet–Iliopoulos de la U(1) anómala, dando valor de vacío a algunos campos. Para no
romper el Modelo Estándar, esos campos tienen que ser neutros bajo color y SU(2)_L. Resultado:
**es imposible**. Se encontró un "certificado" exacto: una dirección de carga visible para la que
todos los campos permitidos tienen carga ≥ 0, mientras que el término FI pide una suma negativa.
Pasa igual tomando como SU(2)_L cualquiera de las dos SU(2) visibles, y con cualquier hipercarga.
Con las dos hipercargas buenas es aún peor: ni siquiera U(1)_Y sola puede quedar intacta.
*(comprobado con código: el certificado es aritmética exacta; lo de U(1)_Y sola, con
programación lineal en coma flotante)*

Se probaron dos salidas: (1) que la SU(2)_L o el color verdaderos sean una mezcla "diagonal" de
una SU(2)/SU(3) visible con una oculta: tampoco hay solución *(comprobado con programación
lineal)*; (2) otras clases o elementos donde la U(1) anómala sea puramente oculta: abajo.

**El 2, el 3 y el 6.** El desplazamiento de orden 6 del modelo izquierda-derecha es la suma de
uno de orden 2 y otro de orden 3 (como 6 = 2 × 3). Se estudió cada parte por separado:

- **Solo el 2** rompe E6 a SO(10) × U(1), el grupo de la gran unificación SO(10). Pero la
  materia es vectorial (un 16 y un 16̄ con cargas opuestas). *(comprobado con código)*
- **Solo el 3** da el modelo SU(3)³ quiral de las sesiones anteriores.
- **En los dos casos existe un vacío supersimétrico** con todos los grupos intactos: la U(1)
  anómala vive entera en el sector oculto, y exactamente una dirección de 4 campos neutros
  cancela el término FI y es plana a todos los órdenes según las reglas de selección (gauge, giro
  Z6 y simetría R). Es la primera vez que el modelo SU(3)³ quiral tiene un vacío así.
  *(comprobado con código)*
- **El 6 (2 y 3 juntos)** es el único que da exactamente una familia del Modelo Estándar, y es
  justo cuando la U(1) anómala toca la parte visible y el vacío deja de existir. Se probaron
  también las demás elecciones de color y SU(2) dentro del mismo modelo: con una SU(3) oculta
  como color sale una familia de quarks pero ninguna hipercarga arregla los leptones; con la
  SU(2) oculta S4 como SU(2)_L salen cuatro familias de quarks, pero ninguna hipercarga.
  *(comprobado con código)*

**Robustez.** Las cuentas (147 hipercargas para los quarks, exactamente 2 con la familia entera)
se repiten igual en otras 5 clases laterales de orden 6 escogidas al azar, con cualquiera de las
dos SU(2) como SU(2)_L. *(comprobado con código)*

**Qué significa para el objetivo.** Es la primera vez en el repositorio que una cuerda de este
programa (dimensión 4 a partir de la estructura 6A, primos 2 y 3) da como espectro quiral neto
exactamente una familia del Modelo Estándar con las hipercargas correctas y la normalización de la
gran unificación. No es un modelo realista: su vacío supersimétrico rompe el grupo del Modelo
Estándar a la escala de la cuerda. Las rupturas diagonales con SU(2)/SU(3) ocultas tampoco
llegan (comprobado con programación lineal). **Siguiente:** otros elementos de la misma red
N(E6⁴) (hay 27 combinaciones con la forma 6A) en los que la parte de orden 6 no lleve la U(1)
anómala al sector visible, y vacíos con campos no singletes en el modelo SU(3)³.

## 10 dic (primera sesión): el "9" era color oculto

*Opus 5.5 High. Comprobado con código (sumas exactas en la red, fases en coma flotante) para la
equivalencia, el espectro y las anomalías; la lectura física es un argumento o una idea por
comprobar, según se indica.*

**La pregunta.** En el modelo SU(3)³ de ayer, cada SU(3) visible tenía 9 tripletes en el sector ⅓,
uno por cada uno de los 9 puntos fijos. Quedaba una duda seria: las copias de E6 que giran dan un
grupo gauge **oculto** que no se había identificado, y esos 9 tripletes podían tener carga oculta.

**La herramienta: cambiar giro por desplazamiento.** Los giros sobre las copias ocultas de E6 son
elementos del grupo de Weyl, y un giro de ese tipo es, en la teoría de la cuerda, equivalente a un
simple *desplazamiento* de fase W (una rotación "interna" que se puede deshacer con las propias
corrientes gauge). En la imagen con desplazamiento, la parte izquierda de la cuerda no gira y cada
estado lleva su carga completa, visible y oculta (22 números). Se buscó W comparando, para las
cinco potencias del giro, las funciones de partición de las dos imágenes hasta el segundo orden:
**hay exactamente un W que encaja**. Y el espectro quiral que da, proyectado sobre las cargas
visibles, coincide sector por sector con el cálculo anterior, en los dos modelos (orden 3 y orden
6). *(comprobado con código)*

- **Grupo gauge completo:** SU(3)³ visible × **SU(3)³ oculto** × SU(2)⁴ × U(1)⁶ (rango 22, 66
  bosones gauge). *(comprobado con código)*
- **El 9 no son 9 copias.** Los 81 estados del sector ⅓ tienen 81 cargas distintas. Cada uno es un
  triplete de una SU(3) visible y, a la vez, un triplete de una SU(3) oculta: son 9
  **bifundamentales**, uno por cada pareja (visible, oculta). Para cada SU(3) visible, el "9" es
  3 colores ocultos × 3 SU(3) ocultas. *(comprobado con código)*
- **Todas las anomalías, visibles y ocultas, se cancelan** salvo una U(1) que se cancela con el
  mecanismo de Green–Schwarz, ahora con las 22 cargas. Las cuatro SU(2) ocultas tienen un número
  par de dobletes (sin anomalía de Witten). *(comprobado con código)*
- **Una estructura muy simétrica (un "carcaj" de seis nodos).** Materia quiral neta: un trifundamental
  en los tres nodos visibles, otro en los tres ocultos, y un bifundamental en cada una de las 9
  parejas visible–oculta. Cada SU(3) ve 9 tripletes y 9 antitripletes, así que su coeficiente beta
  a un lazo con esta materia es exactamente 0: las SU(3) ocultas no confinan por sí solas.
  *(aritmética sobre lo comprobado; la materia vectorial no está calculada)*
- **Qué significa.** El número de "familias" ya no lo fija el recuento de puntos fijos: si un
  bifundamental toma un valor de vacío, rompe SU(3)_visible × SU(3)_oculta a una SU(3) diagonal, y
  los demás bifundamentales pasan a ser tripletes normales de lo que queda. El número de familias
  saldría del patrón de ruptura. *(idea por comprobar: planitud D/F de ese vacío)*

- **¿Une este modelo los sectores ½, ⅓ y ⅙ en una interacción cúbica? No.** Con el espectro
  completo (todos los estados, también los que vienen en pares) se buscaron acoplamientos con un
  campo de cada sector ⅙, ⅓ y ½. Las reglas del giro (1 + 2 + 3 = 6) y de la simetría R los
  permiten, pero **la conservación de la carga gauge los prohíbe**, ya sólo con las cargas
  visibles. Lo mismo con uno o dos campos más. En los modelos SU(3)³ el sector ⅙ está vacío. Es
  un resultado negativo claro para este modelo; en la construcción de dot el cúbico 6–3–2 sí
  existe, porque las tres patas salen de bloques distintos de una misma rotación.
  *(comprobado con código en el modelo de referencia y en una muestra de 8 desplazamientos más; no
  es una regla exacta: a órdenes más altos podría aparecer)*

**Siguiente paso.** Planitud D y F de un vacío con un bifundamental encendido y el recuento de
familias resultante; el mismo análisis para los modelos de orden 6 (izquierda‑derecha).
[Nota, §3b–3c](notes/niemeier-e6-z6ii.md)

## Antes (9 dic): primeras partículas quirales con carga de SU(3)

*Opus 5.5 High. Comprobado con código (aritmética exacta) para la consistencia del modelo, el
espectro quiral y la cancelación de anomalías; comprobado en Lean para la aritmética de la regla
de niveles; el grupo gauge y la lectura física son argumentos físicos.*

**Por qué la SU(3) anterior no tenía quarks.** El 8 de diciembre la SU(3) que sobrevivía en la
red de doce copias de A2 no tenía partículas quirales cargadas. Ahora sabemos que no tenía
*ninguna* partícula cargada: en 29 desplazamientos quirales, en cinco planos, ningún estado sin
masa siente esa SU(3). Es un sector "oculto" de gluones puros. La razón es una regla de energía
sencilla. En el sector ⅙ el vacío tiene energía −⅙, y un triplete de una SU(3) de nivel 1 cuesta
como mínimo ⅓, así que no cabe. Solo caben grupos de nivel ≥ 2, que salen de copias permutadas:
por eso los dobletes quirales del modelo de leptones eran de SU(2)₆. Además, en el sector sin
giro, solo las raíces fijas que el desplazamiento rompe dan quiralidad. *(aritmética comprobada
en Lean: `FourDStrings.LevelSelection`; regla de órbitas comprobada con código)*

**Dónde buscar entonces: dentro de E6.** E6 contiene SU(3) × SU(3) × SU(3) (la trinificación), y
un desplazamiento de orden 3 la rompe exactamente así. La red de Niemeier N(E6⁴) (cuatro copias de
E6) admite, con elementos del grupo de Weyl, el mismo patrón de giros 1²2²3²6². Hay 27
combinaciones posibles. En una de ellas (D4, 1, A5×A1, 3A2), el plano del espacio‑tiempo cabe
exactamente en la primera copia, y la segunda queda como un E6 entero sin girar.

- **El modelo es consistente**: red par unimodular, giro de orden 6, espín bien cuantizado y
  degeneraciones enteras. *(comprobado con código)*
- **Los 80 desplazamientos de orden 3 dan SU(3) × SU(3) × SU(3) visible, sin U(1), y son
  quirales.** Espectro quiral neto: una partícula (3̄, 3, 3̄) en el sector sin giro (de las raíces
  de E6 rotas) y 9 copias de un triplete de cada SU(3) en el sector ⅓ (una por punto fijo). Cada
  SU(3) ve 9 tripletes y 9 antitripletes: **todas las anomalías se cancelan entre sectores**.
  *(comprobado con código, test `test_trinification_coset_is_chiral_and_anomaly_free`)*
- **Los 2160 de orden 6 dan SU(2) × SU(3) × SU(2) × U(1)²**, el grupo de los modelos
  izquierda‑derecha, con materia quiral cargada bajo SU(3) y una U(1) anómala de forma
  Green–Schwarz universal. *(comprobado con código para quiralidad y anomalías; falta ordenar el
  espectro en multipletes)*
- **Qué significa.** Es la primera vez en el proyecto que aparece materia quiral con "color". Si
  una de las SU(3) es el color, la (3̄, 3, 3̄) contiene antitripletes de color que son dobletes de
  una SU(2): los números cuánticos de un doblete de quarks. No es todavía la familia estándar, y el
  9 (= 3², los puntos fijos del sector ⅓) es una pregunta abierta, no un fallo. *(idea por comprobar)*
- **Una advertencia importante.** Las copias de E6 que sí giran dan además un **sector oculto** de
  bosones gauge (42 corrientes, rango 16), que no siente la SU(3)³ visible. Los estados de los
  sectores girados pueden tener carga oculta, así que parte de ese "9" podría ser un multiplete de
  un grupo oculto y no 9 copias. Falta estudiarlo. *(recuento comprobado con código; estructura
  del grupo oculto, argumento físico)*
- **Orden 6, ordenado en multipletes**: (3,1,1), (3̄,1,2), (3̄,2,1) y (3,2,2) en el sector sin giro,
  y tripletes, dobletes y singletes en los sectores ⅓, ⅙ y ½. Hay 13 tripletes y 13 antitripletes,
  y 18 dobletes de cada SU(2). En una muestra aleatoria, todos los desplazamientos de orden 6 dan
  el mismo espectro. *(comprobado con código)*

**Siguiente paso.** Ordenar los espectros de orden 6 en multipletes de SU(3) × SU(2) × SU(2) ×
U(1)² y buscar familias tipo Modelo Estándar con cargas eléctricas enteras; probar las otras
combinaciones, incluidas las que permutan copias de E6 (darían SU(3) de nivel ≥ 2).
[Nota](notes/niemeier-e6-z6ii.md) · [Regla de niveles](notes/niemeier-a2-z6ii.md)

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

Cada rama tiene su propio `PROGRESS.pdf`. Notas: [mecanismo de la permutación](notes/permutation-twist-mechanism.md) ·
[orbifold de Leech](notes/leech-6a-orbifold.md) · [heterótica 6A](notes/heterotic-six-a.md) ·
[criterio de dimensión](notes/heterotic-dimensional-test.md) ·
[¿hebras fijas = espacio-tiempo?](notes/leech-spacetime-test.md) · [otro plano de espacio-tiempo](notes/leech-spacetime-plane.md).
