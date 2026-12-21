# Frente A-20 · Un solo filtro para romper al Modelo Estándar, y por qué casi todo muere en él

Registros R1900–R1909 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a20.py`](../src/strings4d/front_a20.py); pruebas:
[`tests/test_front_a20.py`](../tests/test_front_a20.py) (las rápidas, unos seis minutos con una
CPU: E₈³(a), D₁₀E₇²(a) y el modelo E₆; `STRINGS4D_SLOW=1` añade E₈³(b), los dos modelos SO(10) y
las seis lecturas de D₁₀E₇²(a)); tabla completa:
[`scripts/front_a20_filter.py`](../scripts/front_a20_filter.py) (unos 15 minutos). Sin Lean.
Continúa [front-a-18.md](front-a-18.md) (R1825–R1826), [front-a-17.md](front-a-17.md)
(R1780–R1785) y [front-a-15.md](front-a-15.md) (R1545).

## Resumen en siete frases

1. **Un filtro, una sola cuenta.** Las condiciones de front-a-17 y front-a-18 caben en un único
   programa lineal entero: vevs en singletes de SU(3) × SU(2), planos D (con el término FI),
   que rompan todas las raíces visibles que no son del Modelo Estándar, y planos F a orden cúbico.
   Sin hipercarga es una prueba **necesaria** que ninguna Y puede salvar; con hipercarga, Y se
   resuelve a la vez que los vevs. Reproduce R1822–R1825 exactamente. *(Código: R1900.)*
2. **Lema de la fuga.** Si la hipercarga vive entera dentro del grupo visible, las raíces que
   están en el plano (Cartan de SU(3) × SU(2), Y) no se rompen con ningún vev: la Y tiene que
   «fugarse» a los U(1) o a factores ocultos. Es el «no hay adjunto» de R1823, para cualquier grupo.
   *(Demostración en papel + código: R1901.)*
3. **E₈³(b) es dos veces E₈³(a)**: en sus dos SU(6), Georgi–Glashow se atasca y las dos
   invertidas (k_Y = 8/3) son D-planas pero no F-planas. *(Código: R1902.)*
4. **SO(10) y SU(9) (los modelos de R1545) solo admiten la Y de Georgi–Glashow**, que se atasca.
   **E₆ ni siquiera es D-plano**: solo hay 27, ningún 27̄ (una sola orientación). *(Código:
   R1903, R1904.)*
5. **D₁₀E₇²(a) pasa el filtro entero** (D y F cúbico) en sus seis lecturas, con cargas limpias y
   siempre con un campo del sector ⅓; sin el sector ⅓ ni siquiera hay dirección D-plana. Es el
   primer modelo del frente que lo pasa. *(Código: R1905.)*
6. **Pero muere en los dos pasos siguientes**: k_Y = 17/3 no cabe en los acoplamientos medidos
   (≤ 1,29 sin supercompañeros, ≤ 1,50 con ellos) y no hay ningún Yukawa cúbico de quarks: Q sale
   del sector sin girar y u^c del sector ⅙ (o ⅓), y las reglas de sectores lo prohíben.
   *(Código: R1906, R1907.)*
7. **El patrón**: en todos los modelos calculados, un invariante cúbico de campos visibles es
   término del superpotencial **exactamente** cuando sus tres campos no están en el mismo plano.
   Con eso, tres preguntas baratas (¿fuga?, ¿dos orientaciones?, ¿invariante de un solo plano o
   del sector ⅓?) predicen el resultado de los seis modelos sin el MILP. *(Código: R1908;
   argumento físico: R1909.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1900 | El filtro (D-plano + F cúbico + rotura de las raíces visibles), con y sin Y; reproduce R1822–R1825 | comprobado con código |
| R1901 | Lema de la fuga: Y dentro del grupo visible ⇒ raíces atascadas; en los datos, Y sin fuga = Georgi–Glashow, 6 pares atascados | demostración en papel + código |
| R1902 | E₈³(b), los dos SU(6): GG atascada; dos invertidas 8/3, D sí, F no; 148 estados sin color con carga ±½ | comprobado con código (prueba lenta + script) |
| R1903 | SO(10) (D₁ = 36 y 6) y SU(9): solo Y de Georgi–Glashow (5/3), atascada | comprobado con código (prueba lenta + script) |
| R1904 | E₆ (D₁ = 12): solo (27, 3̄); cono sin el 0, ni D-plano; su lectura SU(6): solo GG | comprobado con código |
| R1905 | D₁₀E₇²(a): pasa D + F cúbico en las seis lecturas, Y limpia k_Y = 17/3; el sector ⅓ es imprescindible | comprobado con código |
| R1906 | D₁₀E₇²(a): con sus pares propios (21 E, 5 D, 4 L), k_Y ≤ 1,29 (SM) o ≤ 1,50 (MSSM): 17/3 no cabe | comprobado con código (un lazo) |
| R1907 | D₁₀E₇²(a): ningún Yukawa cúbico Q u^c H_u ni Q d^c H_d para ninguna Y de tres familias | comprobado con código |
| R1908 | Invariante cúbico visible ∈ W ⇔ campos en planos distintos (E₈³(a), D₁₀E₇²(a), E₆; también E₈³(b), SO(10) en el script) | comprobado con código |
| R1909 | Cuadro grande: tres preguntas baratas en lugar de un modelo cada vez | argumento físico |

## 1. Lo básico

* **El modelo** (como en front-a-16/17/18): cuerda heterótica en 4 dimensiones; a la izquierda una
  red L de 22 dimensiones (una red de Niemeier sin el plano del espacio-tiempo), a la derecha el
  giro Z6-II, que gira tres planos internos con ⅙, ⅓ y −½ de vuelta. Sectores θᵏ: sin girar
  (k = 0), ⅙ (k = 1, 5), ⅓ (k = 2, 4) y ½ (k = 3).
* **Supercampo quiral**: un estado con un peso x (vector de 22 componentes: sus cargas bajo todo el
  grupo gauge), su sector k y su «momento H» q_b, que dice en qué plano interno vive (sin girar:
  (1,0,0), (0,1,0) o (0,0,1); θ³: (½,0,½); θ⁵: (⅙,⅓,½); θ²: (⅔,⅓,0); θ⁴: (⅓,⅔,0)).
* **Lectura**: dónde ponemos el color SU(3)_C y el SU(2)_L. Los factores que los contienen son
  los **visibles** (un SU(6), un SO(10), un E₆, o dos SU(3) en trinificación). Hay que romper los
  visibles hasta dejar solo SU(3) × SU(2) × U(1)_Y.
* **Términos D** (supersimetría N = 1): para cada generador, D = Σ (carga) × |vev|². Un vacío
  supersimétrico necesita todos a cero. Al nivel de Cartan: Σᵢ nᵢ xᵢ = λ u_A, con nᵢ = |vᵢ|² ≥ 0 y
  λ u_A el término de Fayet–Iliopoulos del U(1) anómalo.
* **Términos F**: si el superpotencial W contiene φ_i φ_j φ_l y φ_i, φ_j tienen vev, entonces
  F_l = ∂W/∂φ_l ≈ ⟨φ_i⟩⟨φ_j⟩ ≠ 0. Versión estricta (sin cancelaciones): dos vevs nunca pueden
  estar juntos en un término cúbico.
* **Reglas de selección** de un término cúbico (condiciones necesarias): pesos que suman 0,
  sectores que suman 0 mód 6 y momentos H que suman (1, 1, 1).

## 2. R1900: el filtro

**Las cuatro condiciones.** Buscamos un conjunto S de campos con vev:

1. cada uno es **singlete de SU(3)_C × SU(2)_L** (ortogonal a sus raíces y sin vecinos x ± α en el
   mismo multiplete) y, si fijamos Y, con **Y = 0**;
2. **D-plano**: Σ nᵢ xᵢ = λ u_A, nᵢ > 0;
3. **rompe** cada raíz visible α que no es del Modelo Estándar: alguna xᵢ con xᵢ·α ≠ 0 (una raíz
   sobrevive si y solo si es ortogonal a todos los vevs);
4. **F-plano a orden cúbico**: ningún par (i, j) de S (incluido i = j) aparece en un término cúbico
   permitido con un tercer campo cualquiera. Esto incluye el caso de R1825: si el invariante que
   rompe es φ_i φ_j φ_l ∈ W con los tres en S, entonces F_l ≠ 0.

`breaking_filter` resuelve las cuatro con un MILP (variables nᵢ ≥ 0 y zᵢ ∈ {0, 1} = «tiene vev»),
y minimiza |S|.

* **Etapa A (sin hipercarga)**: quita la condición Y = 0. Es una prueba **necesaria**: si falla,
  ninguna hipercarga la salva.
* **Etapa B (con hipercarga)**: las hipercargas de tres familias forman familias afines
  Y = y₀ + N t (t libre: las direcciones que no cambian las cargas de los estados coloreados y
  dobletes). La condición Y·xᵢ = 0 solo se impone si zᵢ = 1 (restricción de «big M»), y Y se
  resuelve junto con los vevs.

**Las hipercargas** (`hypercharges`): un árbol como el de front-a-14, pero en el espacio pequeño
«conmutante de SU(3) × SU(2) dentro de los visibles + cargas U(1) de los campos visibles» (las
componentes fuera de ese espacio solo cambian la Y de singletes del Modelo Estándar, así que no se
pierde ninguna solución), aceptando también las cargas exóticas vectoriales habituales, y al final
la prueba exacta de «tres familias sin ningún exótico quiral» (`families_ok`).

**Comprobación (E₈³(a), lectura SU(6))**: etapa A, D-plana con 3 vevs y D + F con 4. Tres
hipercargas de tres familias: Georgi–Glashow (k_Y = 5/3) sin ninguna rotura D-plana (R1823) y dos
invertidas (k_Y = 8/3) con rotura D-plana de 3 vevs (el 15 · 20 · 6 de R1825) pero ninguna F-plana.
52 estados sin color con carga ±½ en las invertidas, como en R1824. **Es exactamente front-a-18.**
Lo nuevo: **la etapa A pasa con F**: la muerte del SU(6) depende de la hipercarga, no del espectro
solo.

## 3. R1901: el lema de la fuga

**Enunciado.** Sea V el plano generado por las raíces de SU(3)_C × SU(2)_L y por Y. Si un peso x
es ortogonal a las raíces de H y a Y (un singlete con Y = 0), es ortogonal a todo V. Así que **toda
raíz visible α que esté en V sobrevive a cualquier vev** de esos campos. Sin adjuntos (todos los
estados sin masa tienen peso x ≠ 0 en sus componentes cargadas; a nivel 1 no hay adjuntos), esas
raíces no se rompen nunca.

**Cuándo pasa.** Si Y tiene una componente fuera del Cartan de los factores visibles (en los U(1)
o en un factor oculto), V no contiene ninguna raíz visible más: no hay raíces atascadas. Si Y vive
entera dentro de los visibles, puede haberlas. En SU(5) ⊂ SU(6): Y₅ = diag(−⅓, −⅓, −⅓, ½, ½) y la
raíz e₁ − e₄ (un bosón X) tiene en el conmutante la dirección de Y₅ exactamente
(Y₅(e₁ − e₄) = −⅓ − ½ = −⅚ y ninguna otra carga), así que e₁ − e₄ ∈ V.

**En los datos** (`stuck_roots`, `leak`): toda hipercarga de tres familias sin fuga es la de
Georgi–Glashow (k_Y = 5/3) y tiene **6 pares de raíces atascadas** (los 12 bosones X, Y de SU(5)):
en el SU(6) de E₈³(a) y (b), en el SO(10) y el SU(9) de los modelos de R1545 y en el E₆ y el SU(6)
del modelo E₆. Las demás (invertidas, trinificación) tienen fuga y 0 raíces atascadas. La fuga
2|Y − P_vis Y|² es la parte de k_Y que se paga fuera: 2 en las invertidas (8/3 = ⅔ + 2) y entre
10/3 y 16/3 en D₁₀E₇²(a).

**Por qué importa.** Explica R1823 y el «tres familias de gran unificación no bastan» de una vez:
una familia completa de nivel 1 dentro de un grupo simple fija Y = Y₅ de algún SU(5), que se
atasca. **La única salida es una Y que se fuga, y la fuga cuesta k_Y.** Es el origen común de la
pared de k_Y (R1784).

## 4. R1902–R1904: E₈³(b), SO(10), SU(9) y E₆

| modelo (D₁) | lectura | etapa A: D / D + F | Y de tres familias | qué la mata |
|---|---|---|---|---|
| E₈³(a) (3) | SU(6) | 3 / 4 | GG 5/3; 2 × invertida 8/3 | GG: fuga (atasco); invertidas: F cúbico |
| E₈³(b) (3) | SU(6) n.º 1 | 3 / 4 | GG 5/3; 2 × invertida 8/3 | igual |
| E₈³(b) (3) | SU(6) n.º 2 | 3 / 4 | GG 5/3; 2 × invertida 8/3 | igual |
| SO(10) (36) | SO(10) | 4 / 4 | solo GG 5/3 (dos) | atasco |
| SO(10) (36) | SU(9) | 7 / 7 | solo GG 5/3 | atasco |
| SO(10) (6) | SO(10) | 4 / 4 | solo GG 5/3 (dos) | atasco |
| E₆ (12) | E₆ | **no / no** | solo GG 5/3 (tres) | una sola orientación (y atasco) |
| E₆ (12) | SU(6) | 3 / 4 | solo GG 5/3 | atasco |

(Las cifras son el número mínimo de vevs.)

* **E₈³(b)**: cada SU(6) se comporta como el de E₈³(a); las invertidas tienen 148 estados sin
  color con carga ±½ (52 en E₈³(a)).
* **SO(10) y SU(9)**: el espectro completo sí trae 16 y 16̄ (o 9 y 9̄), así que la etapa A pasa;
  pero ninguna hipercarga con fuga da tres familias limpias.
* **E₆**: todos los campos cargados bajo E₆ son un solo (27, 3̄) del plano 2 del sector sin
  girar; no hay ningún 27̄. Los singletes de SU(3) × SU(2) del 27 (e^c, ν^c y N) se proyectan en
  el conmutante de E₆ como **tres vectores linealmente independientes** (tres copias de cada
  uno), así que el 0 no está en su cono: ni siquiera hay dirección D-plana. Es R1553 («una sola
  orientación») en versión E₆.

## 5. R1905: D₁₀E₇²(a) pasa el filtro

Lecturas de front-a-17: color y SU(3) débil W en dos de los tres SU(3) del E₇ girado por 3A₂
(seis lecturas ordenadas). En las seis:

* **etapa A**: D-plana con 3 vevs, **D + F con 6**;
* **sin el sector ⅓** (quitando θ² y θ⁴ de los candidatos) **no hay ni dirección D-plana**: el
  sector ⅓ es imprescindible, ya sin hipercarga (R1782 lo había visto con hipercargas concretas);
* **hipercargas de tres familias** (según la lectura): k_Y = 11/3 (100 estados sin color con carga fraccionaria),
  14/3 (28) y **17/3 (cargas limpias)**;
* **con Y limpia** (17/3) hay rotura D + F en cada lectura, con 6–8 vevs, siempre con un campo del
  sector ⅓. Ejemplo (color = SU(3) n.º 3, W = n.º 4): vevs en θ², θ³, θ⁴ y tres de θ⁵; ninguna raíz
  visible de más sobrevive; ningún par de vevs forma término F; Y = 0 en los seis.

Es la primera vez en el frente A que un modelo con tres familias pasa a la vez la planitud D y la
planitud F cúbica. *Lo que no cubre*: F a órdenes superiores (cuárticos y más) y las
cancelaciones entre términos F (la versión estricta las excluye: es más exigente, no menos).

## 6. R1906–R1907: pero D₁₀E₇²(a) muere en los pasos siguientes

**Acoplamientos (R1906).** Con la Y limpia, los pares vectoriales cargados del propio modelo son
21 E, 5 D y 4 L (ningún Q ni U). Método de core-64 (un lazo, umbrales |δ| ≤ 1, α_cuerda ≤ ¼,
masas libres entre 2 TeV y la escala de la cuerda):

| contenido | k_Y permitido |
|---|---|
| MS + pares propios | ≤ 1,29 |
| MSSM + pares propios | ≤ 1,50 |

**17/3 ≈ 5,67 no cabe** en ninguno (R1784 ya lo anticipaba). Solo cabría con supercompañeros y
quarks vectoriales Q, U ajenos al modelo (≤ 7,28, R1784).

**Yukawas (R1907).** Para todas las hipercargas de tres familias de la lectura (3, 4):

* los tres Q vienen del **sector sin girar**; los u^c del **sector ⅙** (θ⁵) o del ⅓ (θ²);
* **no hay ningún término cúbico Q u^c H_u ni Q d^c H_d**. Razón: Q (k = 0) · u^c (k = 5) · H
  necesita H en θ¹, y en este modelo los supercampos quirales del par ⅙ están todos en θ⁵; con
  u^c en θ² haría falta H en θ⁴ y la regla de los momentos H no se cumple.

Así que la pregunta de la degeneración ε_ijk (m, m, 0) de front-a-18 **no llega a plantearse**:
aquí no hay ni siquiera un Yukawa cúbico de quarks; las masas de los quarks, incluida la del top,
vendrían de órdenes superiores, suprimidas. Para el top eso es un problema grave.

## 7. R1908: cuándo un invariante es un término de W

Para cada modelo contamos los monomios cúbicos invariantes gauge (pesos que suman 0) de campos
cargados bajo los factores visibles, y miramos si cumplen las reglas de W:

| modelo, factores | invariantes (sectores) | en W | fuera de W |
|---|---|---|---|
| E₈³(b), un SU(6) | (0,0,0): 450; (0,3,3): 360 | 360 + 360, **todos con campos en planos distintos** | 90, **todos con los tres campos en un plano** |
| SO(10) (36), SO(10) | (0,0,0): 320; (0,3,3): 960 | 240 + 960 | 80, de un plano |
| E₆, E₆ | (0,0,0): 270 | 0 | 270 (el 27³, de un plano) |
| D₁₀E₇²(a), C × W | (0,0,0): 36 | 0 | 36, de un plano |

**Regla observada**: un invariante cúbico de campos visibles está en W **si y solo si** sus campos
no están en el mismo plano. Un argumento (idea a comprobar): la proyección Z6 ata la carga x·V de
un campo sin girar a su plano (⅙, ⅓ o ½ de vuelta), y un invariante tiene Σ x·V entero; con un
campo de cada plano, ⅙ + ⅓ + ½ = 1, que es justo la regla de los momentos H de W. En los bloques
E₈ los campos visibles vienen de θ⁰ y θ³, así que **el invariante que cerraría el cono D-plano
casi siempre es un término de W**: es el mecanismo de R1825, ahora como regla general.

## 8. R1909: el cuadro grande

**Tres preguntas baratas, en este orden**, antes de cualquier MILP:

1. **¿Fuga?** ¿Hay una hipercarga de tres familias con componente fuera de los factores visibles?
   Si no, las raíces de un SU(5) se atascan (R1901). Mata a GG en SU(6), SO(10), SU(9) y E₆.
2. **¿Dos orientaciones?** ¿Las cargas en el conmutante de los singletes disponibles rodean el 0?
   La graduación ℤ₃ de front-a-17 (R1783) dice de dónde pueden venir: θ⁰ y θ³ (sin graduar) o el
   par θ²/θ⁴ (orientaciones opuestas); θ⁵ solo da una. Mata a E₆ (solo 27) y a la trinificación
   de E₈³(a) (R1553).
3. **¿El invariante que cierra es de un solo plano o usa el sector ⅓?** Por R1908, los invariantes
   de campos visibles de θ⁰ y θ³ en planos distintos están en W. Mata a las invertidas de E₈³.

| modelo | 1. fuga | 2. orientaciones | 3. invariante fuera de W | resultado del MILP |
|---|---|---|---|---|
| E₈³(a) trinificación | sí (≥ 11/3) | **no** (solo θ⁵) | — | muere (R1553) |
| E₈³(a), (b) SU(6) GG | **no** | sí | — | muere |
| E₈³(a), (b) SU(6) invertida | sí (8/3) | sí | **no** (θ⁰, θ³) | muere (F) |
| SO(10) ×2, SU(9) | **no** | sí | — | muere |
| E₆ | **no** | **no** | — | muere |
| D₁₀E₇²(a) | sí (≥ 11/3) | sí (θ²/θ⁴) | sí (sector ⅓) | **pasa** |

Las tres preguntas predicen las seis filas. **Lo que hace pasar a D₁₀E₇²(a) es el sector ⅓** (dos
orientaciones y vevs que no forman términos de W), la misma puerta que señalaba R1785. **Lo que lo
mata es el precio de la fuga**: k_Y ≥ 17/3 con cargas limpias. Las dos cosas salen de lo mismo: el
color y el SU(2) en dos SU(3) de un bloque 3A₂ dan poca Y dentro (⅓ de k_Y) y obligan a ponerla casi
toda en los U(1).

**Conjetura (idea a comprobar).** Para pasar el filtro y además tener k_Y ≲ 3, un modelo necesita
a la vez: (i) visibles con un sector ⅓ cargado (para orientaciones y F), y (ii) una Y que se fugue
poco, es decir, familias en un factor grande (SU(6), SO(10)) con una asignación invertida. Ninguno
de los seis modelos tiene las dos cosas: los de bloques E₈ tienen (ii) pero el sector ⅓ vacío o
neutro bajo el factor visible; D₁₀E₇²(a) tiene (i) pero no (ii). **La próxima búsqueda debería
pedir las dos cosas a la vez**, por ejemplo modelos con un SU(6) o SO(10) cargado en θ²/θ⁴.

## 9. Callejones y avisos tempranos

* **E₈³(b)** (los dos SU(6)): igual que E₈³(a); no hace falta mirar más (R1902).
* **SO(10) y SU(9) de R1545**: solo GG, atascada (R1903).
* **E₆ con 3 × 27 del sector sin girar**: sin 27̄ no hay ni dirección D-plana (R1904).
* **D₁₀E₇²(a)**: pasa la rotura pero falla en k_Y (R1906) y no tiene Yukawas cúbicos de quarks
  (R1907).

## 10. Siguiente paso concreto

1. **Buscar las dos cosas a la vez** (conjetura de §8): en el censo de front-a-15, modelos con un
   factor SU(6)/SO(10)/SU(9) que tenga campos cargados en θ² o θ⁴. Pasarles primero las tres
   preguntas (segundos) y solo después el MILP.
2. **Demostrar R1908** a partir de la proyección Z6 (la cuenta de §7) y extenderla a θ², θ⁴, θ⁵.
3. **Con la supersimetría rota a una escala M_S** (permitido por el propietario): las condiciones
   D y F dejan de ser exactas; ver si el invariante 15 · 20 · 6 de las invertidas puede tomar vev
   cerca de M_S. No calculado.

## Referencias

* M. A. Luty, W. Taylor, *Varieties of vacua in classical supersymmetric gauge theories*,
  arXiv:hep-th/9506098 (direcciones D-planas = invariantes holomorfos).
* A. Font, L. E. Ibáñez, F. Quevedo, *Higher-level Kac–Moody string models and their
  phenomenological implications*, Nucl. Phys. B345 (1990) 389 (a nivel 1 no hay adjuntos).
* I. Antoniadis, J. Ellis, J. S. Hagelin, D. V. Nanopoulos, *The flipped SU(5) × U(1) string
  model revamped*, Phys. Lett. B 231 (1989) 65.
* V. S. Kaplunovsky, *One-loop threshold effects in string unification*, arXiv:hep-th/9205070.
