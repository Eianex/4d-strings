# R110 · El punto de tres familias: espectro completo y búsqueda de hipercarga

Registro R110. Continúa la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código en
`tests/test_three_family_hypercharge.py`, con el módulo nuevo
`src/strings4d/three_family_point.py`. Los datos de red y la descomposición en
representaciones son exactos; las trazas con giro se calculan en coma flotante y
se redondean a semienteros (tolerancia 1e-6). La tabla completa está en el
[apéndice](three-family-spectrum-table.md).

> **Corrección y novedad (R114 y R115, 15 de diciembre, más tarde).** La búsqueda de
> esta nota emparejaba un (3,2) con un (3̄,2) imponiendo Y_i = Y_j. Un par vectorial
> es (R, Y) + (R̄, −Y), así que la ecuación correcta es **Y_i + Y_j = 0** (igual para
> (3̄,1) con (3,1)). Corregido en `three_family_point.py`. Repetidas las búsquedas con
> la corrección: **sigue sin haber hipercarga con los ocultos sin romper** (las dos
> lecturas), ni con SU(5) roto y SU(2)_s débil, y el criterio débil sigue sin solución
> (4586 estratos). Pero **rompiendo SU(4) con SU(2)_t débil sí hay hipercarga**: ver
> [R115](hidden-neutral-scan.md).

## La pregunta

[R099](three-family-scan.md) encontró un punto con **3 dobletes netos de quarks
para cada SU(2) visible**: desplazamiento visible 000123 (copia 1), etiquetas de
Kac (1,0,1,0,0,0) en la copia 2 y (0,1,0,0,1,1) en la copia 3. Solo contó el
color y los SU(2). Faltaba:

1. el espectro completo con las 22 cargas;
2. romper un SU(2) y buscar una **hipercarga** Y que dé las cargas del Modelo
   Estándar a 3 familias (Q, u^c, d^c, L, e^c);
3. identificar leptones, candidatos a Higgs y exóticos.

## Qué es una hipercarga aquí

En la imagen de desplazamiento todo estado sin masa tiene un momento izquierdo
p de 22 componentes (seis coordenadas por copia de E₆, menos el plano F de la
copia 0). Un generador del Cartan es un vector y. Su carga sobre el estado es el
producto escalar Q = p·y. Una hipercarga es un y que:

* conmuta con SU(3) de color y con el SU(2) débil: y es ortogonal a sus raíces;
* **es ortogonal al U(1) anómalo**. Ese U(1) adquiere masa por el mecanismo de
  Green–Schwarz y no puede formar parte de la hipercarga;
* da a los fermiones netos las hipercargas del Modelo Estándar.

La normalización es k_Y = 2 y·y. En una gran unificación SU(5) o SO(10) vale
k_Y = 5/3.

## 1. El espectro (numérico, exacto)

**Grupo gauge** (R099): visible SU(3) × SU(2)_s × SU(2)_t × U(1)²; oculto
SO(8) (copia 0) × SU(5) (copia 2) × SU(4) (copia 3) × U(1)⁵. Las siete U(1) son
2 visibles, 2 de la copia 2 y 3 de la copia 3. Ninguna está en la copia 0.

**Fermiones.** Cada peso del índice tiene quiralidad neta ±1. Los de
quiralidad +1 forman **94 multipletes irreducibles con 496 estados**. El
apéndice da las 22 cargas de cada uno: las de los grupos no abelianos como
representación y las 7 U(1) como números. El U(1) anómalo es Σ n·p, con
componentes en las copias 1, 2 y 3.

**Contenido visible**, sumando las representaciones ocultas. Convenio de R088:
los dobletes de quarks salen como 3̄; el conjugado CPT da la lectura habitual.

| (SU(2)_s, SU(3), SU(2)_t) | multipletes (representación oculta) |
|---|---|
| (2, 3̄, 2) | 1 (singlete) |
| (2, 3̄, 1) | 2 (singletes) |
| (2, 3, 1) | 1 (singlete) |
| (1, 3̄, 2) | 2 (singletes) |
| (1, 3, 2) | 1 (singlete) |
| (1, 3̄, 1) | 7 singletes + 1 × 5 de SU(5) |
| (1, 3, 1) | 5 singletes + 1 × 4 de SU(4) + 1 × 6 de SU(4) + 1 × 5 de SU(5) |
| (2, 1, 2) | 1 (singlete) |
| (2, 1, 1) | 6 singletes + 4 × (4 o 4̄ de SU(4)) + 3 × (5 o 5̄ de SU(5)) |
| (1, 1, 2) | 10 singletes + 2 × 4̄ de SU(4) + 3 × (5 o 5̄ de SU(5)) |
| (1, 1, 1) | 12 singletes y 30 multipletes ocultos: 6 × 8 de SO(8) (dos de cada uno de los tres 8), 4, 4̄, 6, 5, 5̄, 10, 10̄ y (5̄, 4) |

El índice neto de R099 se recupera: (3̄,2,1) neto 1, (3̄,1,2) neto 1,
(3̄,2,2) neto 1 y (3,1,1) neto 8, contando los ocultos con su dimensión.

## 2. Romper un SU(2)

**Lectura izquierda-derecha.** Uno de los SU(2) es el débil (SU(2)_L) y el otro
se rompe (SU(2)_R). Se permite que la hipercarga tenga componente T₃ del SU(2)
roto, como en Y = T₃R + (B − L)/2. Probamos las dos elecciones: SU(2)_s débil y
SU(2)_t débil.

**Lectura diagonal (numérico).** Con el SU(2) diagonal, los (3̄,2,1) y (3̄,1,2)
dan 2 dobletes netos. El bidoblete (3̄,2,2) da un **triplete débil coloreado**
más un singlete. Quedan 2 familias y un quark exótico triplete; no 3. La lectura
diagonal no sirve para tres familias.

## 3. La búsqueda de hipercarga

**Criterio estricto.** El contenido neto bajo SU(3) × SU(2)_L × U(1)_Y debe
ser exactamente:

* 3 × (3,2)_{1/6};
* 3 × (3̄,1)_{−2/3} y 3 × (3̄,1)_{1/3};
* 3 × (1,2)_{−1/2};
* 3 × (1,1)_{1}.

Además se admiten singletes con Y = 0 y pares vectoriales (R, Y) + (R̄, −Y) de
cualquier carga. Es el «tres familias más cosas que pueden ganar masa».

**El algoritmo (completo).** Y se escribe como combinación lineal c de una base
del espacio permitido. La hipercarga de cada estado es entonces lineal en c. Se
ramifica sobre el primer estado cuya Y aún no está fijada. Las opciones son:

* toma un valor del Modelo Estándar de su clase;
* toma Y = 0, si es singlete;
* forma par vectorial con otro estado de su clase.

Cada opción añade una ecuación lineal. Cualquier solución cumple una de las
opciones en cada nudo, así que la búsqueda no se deja ninguna. Los subespacios
repetidos se descartan. Una cota (la parte ya fijada debe poder corregirse con
los estados libres) poda ramas.

**Resultado (numérico, búsqueda completa).** Con los grupos ocultos sin romper,
Y vive en un espacio de dimensión 8: 7 U(1) más T₃ del SU(2) roto. Tras quitar la
dirección anómala quedan 7.

* SU(2)_s débil: **ninguna hipercarga**. El sector de dobletes de quarks solo
  admite una solución (un plano de dimensión 2), y ahí el sector (3̄,1) ya
  falla.
* SU(2)_t débil: **ninguna hipercarga**.

**Criterio débil.** Exigimos solo que haya 3 familias netas en los valores del
Modelo Estándar y dejamos libres los exóticos quirales, aunque tengan carga
fraccionaria. Probado de forma completa en el plano que deja el sector de
dobletes con SU(2)_s débil: se evalúan todos los estratos de la disposición de
rectas, 5954 puntos. **Tampoco hay solución.**

**La causa concreta.** El sector de dobletes de quarks fija la hipercarga del
sextete (3,1,6) de SU(4) en −1/6, con la Q en 1/6. Es un triplete de color con
carga eléctrica ∓1/6, seis veces, y no tiene compañero vectorial. Con él no
salen los 3 + 3 antiquarks.

**Rompiendo grupos ocultos.** Y puede tener componentes en el Cartan de un grupo
oculto si ese grupo se rompe (como SU(2)_R, necesita un Higgs). Esta búsqueda
quedó en parte abierta en esta sesión, porque el espacio crece a 10–18
dimensiones. Caso cerrado (búsqueda completa): rompiendo además SU(5), con
SU(2)_s débil, **tampoco hay hipercarga**. Los demás casos no terminaron. En el
punto P0 de [R112](copy0-shift-scan.md) la búsqueda sí se cerró para todas las
elecciones de ocultos rotos, y no hay hipercarga en ninguna.

## 4. Leptones, Higgs y exóticos (lectura sin hipercarga)

Sin hipercarga solo se puede leer el contenido por SU(3) × SU(2)_s × SU(2)_t.
Lectura **heurística** en el modelo izquierda-derecha con SU(2)_s débil:

* **leptones izquierdos:** dobletes (2,1,1) singletes ocultos, 6;
* **leptones derechos:** (1,1,2) singletes ocultos, 10;
* **Higgs:** un bidoblete (2,1,2), el candidato natural de izquierda-derecha;
* **exóticos con color:**
  * (1,3,1) con 4 y 6 de SU(4) y con 5 de SU(5);
  * (1,3̄,1) con 5 de SU(5);

  tripletes de color con carga oculta, típicamente de carga eléctrica
  fraccionaria;
* **exóticos sin color:** dobletes con 4, 4̄, 5 o 5̄ ocultos, y 30 multipletes
  totalmente ocultos (entre ellos seis 8 de SO(8), dos de cada uno de los tres
  8 de la trialidad).

Siguiendo la dirección del propietario, estos extras son preguntas abiertas, no
defectos.

## Lectura

El punto de tres familias de R099 tiene el **color** de tres familias, pero
**ninguna hipercarga del Cartan sin romper los ocultos** le da las cargas del
Modelo Estándar. Tampoco si se admiten exóticos quirales (comprobado con SU(2)_s
débil). El obstáculo es concreto: exóticos de color con carga oculta, cuya
hipercarga queda fijada por la de los quarks. Las dos salidas naturales son:

* romper parte del sector oculto (búsqueda en curso);
* buscar otros puntos de tres familias. [R112](copy0-shift-scan.md) encuentra
  muchos con desplazamientos en la copia 0.

## Límites

* Solo el índice quiral neto; no se calcula el espectro vectorial.
* Hipercargas con los ocultos sin romper: búsqueda completa en las dos lecturas
  izquierda-derecha. Criterio débil: solo en el plano de SU(2)_s débil.
* Rompiendo ocultos: sin resultado cerrado.
* No se estudian rupturas con líneas de Wilson ni direcciones planas.
