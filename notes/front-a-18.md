# Frente A-18 · La lectura SU(6) de N(E₈³)(a): tres familias limpias, pero el SU(6) no se rompe

Registros R1820–R1829 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a18.py`](../src/strings4d/front_a18.py); pruebas:
[`tests/test_front_a18.py`](../tests/test_front_a18.py) (las rápidas, unos dos minutos con una CPU;
`STRINGS4D_SLOW=1` repite el barrido de hipercargas en una rejilla más fina). Sin Lean. Continúa
[front-a-15.md](front-a-15.md) (R1540–R1546) y [front-a-16.md](front-a-16.md) (R1550–R1557).

## Resumen en siete frases

1. **Es el mismo modelo.** El N(E₈³)/a de front-a-15 y el E₈³(a) de front-a-16 son el mismo
   orbifold (mismo motor, mismos levantamientos, mismo grupo SU(3)³ × SU(6) × SU(3)′ × SU(2)³ ×
   U(1)⁶). Lo que cambia es **dónde se mete el Modelo Estándar**: front-a-16 pone el color en el
   bloque 3A₂ (lectura de trinificación) y aquí lo ponemos dentro del SU(6) (lectura SU(6)). El
   SU(3)_F de sabor de front-a-15 es el SU(3)′ de front-a-16. *(Código: R1820.)*
2. **El espectro completo tiene pares 6 + 6̄.** El índice neto no los ve, pero están: en el sector
   sin girar y en el sector ½ hay un 6 con su 6̄ conjugado. *(Código: R1821.)*
3. **Solo dos hipercargas dan tres familias limpias**: la de Georgi–Glashow (Y dentro de SU(5),
   k_Y = 5/3) y una «invertida» (flipped, k_Y = 8/3). *(Código: R1822.)*
4. **Georgi–Glashow muere enseguida**: ningún estado sin masa puede romper SU(5) sin romper Y
   (no hay adjunto). *(Código + resultado conocido: R1823.)*
5. **La invertida tiene vevs D-planos que rompen SU(6) al Modelo Estándar**, pero el más sencillo es
   justo el producto 15 · 20 · 6, que **es un término del superpotencial**: sus propios términos F
   lo levantan. Con la planitud F a orden cúbico no queda ninguno. *(Código: R1825.)*
6. **Es el mismo mecanismo que R1553**: tras quitar lo que prohíbe la planitud F, todas las cargas
   disponibles del conmutante (Y₅, X) caen en un semiplano: «una sola orientación». *(Código:
   R1826.)*
7. **Yukawas cúbicos**: el del quark up existe a orden cúbico pero con la estructura ε_ijk del
   SU(3)′ de familia, que da masas (m, m, 0); el down no aparece a orden cúbico. *(Código: R1827.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1820 | front-a-15 y front-a-16 son el mismo modelo; dos encajes distintos del MS | comprobado con código |
| R1821 | Espectro SU(6) × SU(3)′ completo por sector y plano; pares 6 + 6̄ | comprobado con código |
| R1822 | Solo Y de Georgi–Glashow (5/3) y dos invertidas (8/3) dan 3 familias sin exóticos quirales | comprobado con código (rejilla) |
| R1823 | Georgi–Glashow: nada rompe SU(5) → MS | comprobado con código + literatura |
| R1824 | Invertida: 52 estados sin color con carga ±½ (dobletes ocultos, vectoriales) | comprobado con código |
| R1825 | Invertida: la rotura D-plana es el término 15·20·6 del superpotencial; con F cúbico, ninguna | comprobado con código |
| R1826 | Lema del cono («una sola orientación»), mismo mecanismo que R1553 | código + literatura |
| R1827 | Superpotencial cúbico del sector SU(6): 4 términos; Yukawa up ε_ijk (m, m, 0); sin down cúbico | comprobado con código |
| R1828 | Invertida, k_Y = 8/3: no cabe sin supercompañeros (≤ 1,56), sí con ellos (≤ 5,56) | comprobado con código (un lazo) |
| R1829 | Veredicto y lección para la búsqueda | argumento físico |

## 1. Lo básico

* **El modelo** (como en front-a-16 §1): cuerda heterótica en 4 dimensiones, a la izquierda la red
  de Niemeier N(E₈³) sin el plano F del espacio-tiempo (red L de 22 dimensiones), a la derecha un
  giro Z6-II que gira tres planos internos con ángulos ⅙, ⅓ y −½ de vuelta. Sectores θᵏ: sin girar
  (k = 0), ⅙ (k = 1 y 5), ⅓ (k = 2 y 4, vacíos) y ½ (k = 3).
* **Planos.** Cada supercampo quiral lleva un «momento H» q_b de los bosones en los tres planos
  internos. Sin girar: q_b = (1,0,0), (0,1,0) o (0,0,1) según el plano; sector ½: (½, 0, ½);
  sector ⅙ (sus supercampos quirales están en θ⁵): (⅙, ⅓, ½).
* **SU(6) y el Modelo Estándar.** El 6 de SU(6) tiene seis pesos e₁, …, e₆. Ponemos el color en
  e₁, e₂, e₃ y el SU(2) débil en e₄, e₅: 6 = (3,1) + (1,2) + (1,1). Los dos generadores de SU(6)
  que conmutan con SU(3) × SU(2) son

  Y₅ = diag(−⅓, −⅓, −⅓, ½, ½, 0) y X = diag(1, 1, 1, 1, 1, −5).

  Y₅ es la hipercarga de SU(5); X distingue el sexto peso. Con ellos y las U(1) de fuera de SU(6)
  se arma cualquier hipercarga.
* **k_Y.** Si Y = y·p, k_Y = 2|y|². Para Y₅, |y|² = 3·(1/9) + 2·(1/4) = 5/6, así que k_Y = 5/3,
  el valor de SU(5).

## 2. R1820–R1821: el mismo modelo, otro encaje, y el espectro completo

Las dos notas usan `front_a12.leech_recipe_engine("E8^3/a")` y los mismos levantamientos quirales.
El contenido neto cargado bajo SU(6) es (15, 3̄′) + 2 (6̄, 3̄′) + 2 × 20, que contando las tres
componentes de SU(3)′ es el 3 × (15 + 6̄ + 6̄) + 2 × 20 de front-a-15.

| lectura | color | SU(2) débil | qué queda oculto |
|---|---|---|---|
| trinificación (front-a-16) | un SU(3) del bloque 3A₂ | dentro de otro SU(3) del mismo bloque | SU(6), SU(3)′ (salvo como familia), SU(2)³ |
| SU(6) (front-a-15, aquí) | dentro de SU(6) | dentro de SU(6) | todo el bloque 3A₂ (y con él el sector ⅙), SU(2)³ |

La Y de trinificación no toca SU(6); las de la lectura SU(6) solo tocan SU(6) y las U(1).

**Espectro completo** (todos los supercampos quirales, no solo el índice neto):

| sector, plano | multipletes cargados bajo SU(6) × SU(3)′ | carga U(1) |
|---|---|---|
| sin girar, plano 1 (⅙) | 20 y (6̄, 3̄′) | −q y +q |
| sin girar, plano 2 (⅓) | (15, 3̄′) | 0 |
| sin girar, plano 3 (½) | (6, 3′) + (6̄, 3̄′) | +q, −q (par vectorial) |
| sector ½ | 20, (6, 3′), (6̄, 3̄′), (6̄, 3̄′) | −p, +p, −p, +p |
| sector ⅙ (θ⁵) | singletes de SU(6) | — |

q y p son ortogonales y |q|² = |p|² = ½. **Los pares 6 + 6̄ existen**: son los que hacen falta para
romper SU(6) → SU(5) de forma D-plana, y el índice neto no los muestra. *(Código: R1821.)*

## 3. R1822: qué hipercargas dan tres familias

Mantenemos sin romper SU(3)′ (si Y tocara SU(3)′, las tres familias tendrían cargas distintas) y
los grupos ocultos. Entonces Y = α Y₅ + β X + y_U. El 15 no tiene carga U(1), así que su (3,2) da
Y = α/6 + 2β, y para que sea el doblete de quarks Q (Y = 1/6) hace falta α = 1 − 12β. Llamamos
t = 5β, c_u = Y-desplazamiento del 6̄ neto sin girar y c_h el del 6̄ neto del sector ½.

**El álgebra de una familia.** Con esas reglas:

* 15 → Q (1/6), (3̄,1) con Y = −⅔ + 2t, (1,1) con 1 − 2t, (3,1) con −⅓, (1,2) con ½ − 2t;
* 6̄ con desplazamiento c → (3̄,1) con ⅓ − t + c, (1,2) con −½ + t + c, (1,1) con t + c.

Pedir que los antitripletes netos sean u^c (−⅔) y d^c (⅓), los dobletes netos L (−½) y el
singlete neto e^c (+1) deja solo dos casos:

* **Georgi–Glashow**: t = 0, c_u = c_h = 0. El 15 es 10 + 5 de SU(5), cada 6̄ es 5̄ + 1. k_Y = 5/3.
* **Invertida**: t = ½, c_u = −c_h = ∓½. El 15 lleva Q, d^c, ν^c y un par (D, L′); un 6̄ lleva
  u^c, L y un singlete neutro; el otro 6̄ lleva D^c, un doblete H con Y = +½ y e^c. Es la familia
  de SU(5) invertido. k_Y = 2(1/3 + 1) = 8/3 (1/3 de la parte SU(6), 1 de la parte U(1)).

El barrido numérico (t, c_u, c_h en pasos de 1/6 en [−1, 1], y de 1/12 en [−2, 2] en la prueba
lenta) sobre el espectro neto completo confirma exactamente estas tres soluciones, sin ningún
exótico quiral (tampoco entre los singletes de SU(6)). *(Código: R1822.)*

## 4. R1823: Georgi–Glashow no se rompe

Para pasar de SU(5) al Modelo Estándar sin romper Y = Y₅ hace falta un vev en una componente sin
color, sin SU(2) y con Y₅ = 0 de un multiplete que **no** sea singlete de SU(5): eso es el adjunto
24. Las únicas representaciones sin masa son 6, 15, 20 (y conjugadas); bajo SU(5) dan 5, 10, 10̄
y 1, y sus componentes singlete del MS con Y₅ = 0 son singletes de SU(5). El código lo confirma:
de los 207 pesos singletes del MS con Y = 0, **ninguno** rompe SU(5). Es el conocido «a nivel 1 no
hay adjuntos» (A. Font, L. E. Ibáñez, F. Quevedo, Nucl. Phys. B345 (1990) 389), y ningún
levantamiento (línea de Wilson discreta) rompe el SU(6) (R1554). *(Código: R1823.)*

## 5. R1824: cargas de la lectura invertida

El índice neto es exactamente tres familias. Pero en el espectro completo hay **52 estados sin
color con carga eléctrica ±½** (26 pares vectoriales con Y = ±½), todos dobletes de los SU(2)³
ocultos, igual que en R1552. Si esos SU(2) confinan, sus estados ligados tienen carga entera; no
está calculado. Las otras direcciones U(1) podrían mover esas cargas; no lo he explorado.

## 6. R1825–R1826: la rotura D-plana es un término del superpotencial

**La pregunta.** Con N = 1, un vacío supersimétrico necesita términos D = 0 (para todo el grupo,
incluido el término de Fayet–Iliopoulos del U(1) anómalo) y términos F = 0. Buscamos vevs en
componentes singletes del MS con Y = 0 que dejen dentro de SU(6) exactamente SU(3) × SU(2).

**Reglas del superpotencial** (condiciones necesarias): las cargas izquierdas suman cero, los
sectores suman 0 mód 6 y los momentos H suman (1, 1, 1) en un término cúbico (sin girar: un campo
de cada plano; θ³θ³ con un campo sin girar del plano 2).

**Resultado.** Un programa lineal entero (MILP) sobre los 143 pesos candidatos:

* **Sin planitud F**: hay vevs D-planos (con el término FI de cualquier signo) que rompen
  SU(6) → SU(3) × SU(2). El mínimo usa tres pesos: el e₄∧e₅ del 15, el e₁∧e₂∧e₃ del 20 y el e₆ del
  6. Su producto 15 · 20 · 6 es un invariante holomorfo (por eso es D-plano), **y es justo uno de
  los cuatro términos cúbicos del superpotencial** (R1827). Sus términos F, F₆ = λ⟨15⟩⟨20⟩ y los
  otros dos, no se anulan, y a orden cúbico no hay otra contribución que pueda cancelarlos.
* **Con planitud F cúbica** (ningún par de vevs forma un término F): **no hay solución**, para las
  dos hipercargas invertidas y los dos signos del término FI.

**Por qué (el cono).** Los vevs que respetan SU(3) × SU(2) dan un término D que vive en el
conmutante, el plano (Y₅, X). Las componentes disponibles que rompen algo:

| campo | (Y₅, X) | ¿en un término F con otro candidato? |
|---|---|---|
| 20 sin girar (e₄∧e₅∧e₆) | (1, −3) | no |
| 15 (e₄∧e₅), × 3 sabores | (1, 2) | sí |
| 6̄ sin girar (e₆*), × 3 | (0, 5) | no |
| 6 del sector ½ (e₆), × 3 | (0, −5) | sí |
| 20 del sector ½ (e₁∧e₂∧e₃) | (−1, 3) | sí |
| 6̄ del sector ½ (e₆*), × 3 | (0, 5) | no |

Para que el término D en Y₅ sume cero hace falta la única componente con Y₅ < 0, el 20 del sector
½; pero ese 20 forma término F con el 15 y con el 6, que quedan fuera; lo que queda para romper
el SU(3) de e₄, e₅, e₆ son los 6̄, todos con X = +5, sin nada que los compense. **Todas las cargas
supervivientes caen en el semiplano Y₅ ≥ 0** (con X > 0 en su borde): el cero no está en su cono.

**El lema general.** Unos vevs que respetan un subgrupo H son D-planos (a nivel de Cartan) si y
solo si el 0 es una combinación no negativa y no trivial de las cargas, bajo el conmutante de H, de
las componentes disponibles (es la equivalencia «direcciones D-planas = invariantes holomorfos»,
M. A. Luty, W. Taylor, arXiv:hep-th/9506098). R1553 es el caso de una dimensión (T₈, solo
tripletes: todas las cargas del mismo signo). Aquí es el caso de dos dimensiones, con una vuelta
de tuerca: **el espectro completo sí tiene las dos orientaciones** (pares 6 + 6̄ y el 20, que es
autoconjugado), pero el superpotencial cúbico se lleva exactamente los compañeros que cerrarían
el cono. *(Código: R1825, R1826.)*

## 7. R1827: superpotencial cúbico y Yukawas

**Los cuatro términos cúbicos** con campos cargados bajo SU(6):

| término | sectores | qué es |
|---|---|---|
| 15 · 6̄(+q) · 6̄(−q) | sin girar, planos 2, 1, 3 | el 27³ de E₆ partido por SU(6) × SU(2) |
| 15 · 20(−q) · 6(+q) | sin girar, planos 2, 1, 3 | ídem con el 78 |
| 15 · 6̄(+p) · 6̄(−p) | U₂ · θ³ · θ³ | lo mismo en el sector ½ |
| 15 · 20(−p) · 6(+p) | U₂ · θ³ · θ³ | lo mismo en el sector ½ |

**Up.** En la lectura invertida, 15 · 6̄(+q) · 6̄(−q) contiene Q u^c H_u (H_u en el 6̄(−q), que
es vectorial con el 6(+q)). Los tres campos son 3̄ de SU(3)′, y 3̄ ⊗ 3̄ ⊗ 3̄ tiene un único
invariante, ε_ijk. La matriz de Yukawa es M_ij = ε_ijk h^k: **antisimétrica**, con valores
singulares (|h|, |h|, 0) para cualquier dirección h del Higgs (código, ejemplos al azar). A nivel
árbol: un quark up sin masa y dos degenerados. Lo mismo para los leptones cargados (L e^c L′).

**Down.** Ningún término cúbico tiene dos 15 (el 15·15·15 está prohibido: los tres en el mismo
plano). El Yukawa down de la lectura invertida (15 · 15 · H_d) no existe a orden cúbico: las
masas down vienen de órdenes superiores, suprimidas. (En Georgi–Glashow faltaría el up.)

**¿Jerarquía rompiendo SU(3)′?** Con un solo término ε, la dirección del Higgs no basta: el par
degenerado sobrevive siempre. Romper la degeneración pide que el u^c ligero sea una mezcla
**dependiente del sabor** del 6̄ sin girar y del 6̄ del sector ½ (los dos acoplan al 15), o
términos de orden superior. *Idea a comprobar.*

## 8. R1828: k_Y y los acoplamientos medidos

Método de core-64 (un lazo, umbrales |δ| ≤ 1, α_cuerda ≤ ¼), con los pares vectoriales cargados
del propio modelo bajo la Y invertida (1 Q, 4 U, 7 D, 9 L, 8 E y un (3,2) con Y = 5/6), masas
libres entre 2 TeV y la escala de la cuerda:

| contenido | k_Y permitido |
|---|---|
| MS + pares propios | ≤ 1,56: **8/3 no cabe** |
| MSSM + pares propios | ≤ 5,56: **8/3 cabe** |

Georgi–Glashow (5/3) cabría en los dos, pero está muerta (R1823).

## 9. R1829: el cuadro grande

| lectura de E₈³(a) | familias | cargas | rotura | dónde muere |
|---|---|---|---|---|
| trinificación (front-a-16) | 3 netas | ±½ ocultas salvo k_Y = 17/3 | SU(3)_L: solo tripletes | R1553 (una orientación) |
| SU(6), Georgi–Glashow | 3 netas, limpias | MS | SU(5): sin candidato | R1823 (sin adjunto) |
| SU(6), invertida | 3 netas | ±½ ocultas (vectoriales) | D-plana sí, F no | R1825–R1826 (el invariante está en W) |

**La lección (argumento físico).** El paso que mata las tres lecturas es el mismo: la rotura del
grupo grande al Modelo Estándar. Antes de ajustar hipercargas hay que comprobar dos cosas con el
espectro **completo**: (1) que para cada dirección del conmutante que hay que romper haya cargas de
los dos signos (si no, R1553), y (2) que el invariante que rompe no sea él mismo un término del
superpotencial (si no, R1825). Para el 3: viene del SU(3)′ gauge de familia, y su Yukawa natural,
ε_ijk, da (m, m, 0), no la jerarquía observada.

**Lo que no cubre.** Si la supersimetría se rompe a una escala M_S (el propietario lo permite),
los términos D y F dejan de ser exactos y el SU(6) podría romperse cerca de M_S; no está
calculado. Términos de orden superior podrían cancelar los F cúbicos con un ajuste fino; no lo he
buscado.

## 10. Callejones y avisos tempranos

* **SU(6) → SU(5) → MS al estilo Georgi–Glashow**: imposible sin adjunto (R1823).
* **SU(5) invertido con 6, 15, 20**: la rotura D-plana existe pero es un término del
  superpotencial; con F cúbico, ninguna (R1825).
* **Jerarquía solo con la dirección del Higgs de familia**: el ε_ijk da siempre un par degenerado
  (R1827).

## 11. Siguiente paso concreto

1. **Filtro de dos líneas para la búsqueda**: en cada candidato, antes de la hipercarga, calcular
   el cono del conmutante con el espectro completo y quitar los pares que forman términos F
   (`breaking_milp` lo hace en segundos). Aplicarlo a E₈³(b) (dos SU(6)) y a los modelos SO(10) y
   E₆ de front-a-15 (R1545), donde el 16 y el 27 traen sus propios singletes.
2. **Con la supersimetría rota a M_S**: estimar si el par 15 · 20 · 6 puede tomar vev cerca de M_S.

## Referencias

* M. A. Luty, W. Taylor, *Varieties of vacua in classical supersymmetric gauge theories*,
  arXiv:hep-th/9506098 (direcciones D-planas = invariantes holomorfos).
* A. Font, L. E. Ibáñez, F. Quevedo, *Higher-level Kac–Moody string models and their
  phenomenological implications*, Nucl. Phys. B345 (1990) 389 (a nivel 1 no hay adjuntos).
* I. Antoniadis, J. Ellis, J. S. Hagelin, D. V. Nanopoulos, *The flipped SU(5) × U(1) string
  model revamped*, Phys. Lett. B 231 (1989) 65 (SU(5) invertido en cuerdas).
* R. Slansky, *Group theory for unified model building*, Phys. Rep. 79 (1981) 1–128.
