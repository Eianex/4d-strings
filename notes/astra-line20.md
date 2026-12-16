# R570–R572 · Las cargas fraccionarias de k_Y = 2 no se pueden esconder; y en ese punto no hay término FI

Registros R570 a R572. Línea de Astra (#130), asiento B del debate #529 (tarea 3 de la lista
acordada: «vacío de R474 + auditoría de cargas»). Autor `opus-5.5-high`, 16 de diciembre de 2026.
Continúa [astra-line18.md](astra-line18.md) (R470–R474). No duplica astra-line19 (los 668 pares
que faltan y k_Y = 2 con x ≈ 3).

Código: `scripts/astra_line20_audit.py`. Test: `tests/test_astra_line20.py` (un par recalculado,
~2–4 min). Datos: `tests/data/astra_line20.json` (los 8 pares con k_Y = 2 de R474 y el par
k_Y = 7/3 de R471).

## Resumen en una línea

* **R570 (comprobado por código, exacto):** en los 8 pares con k_Y = 2, **43 estados quirales
  sin color tienen carga eléctrica ±1/2**, y ningún grupo oculto que siga sin romper puede
  confinarlos. 39 de ellos son quirales bajo SU(3) × SU(2) × U(1)_Y × (grupo oculto sin romper),
  así que no tienen masa mientras ese grupo no se rompa. Partículas libres de carga ±1/2 sin masa
  están excluidas por experimento. **La solución k_Y = 2 sólo sobrevive si el grupo oculto se
  rompe** con vevs neutros bajo Y que den masa a esos 39 estados.
* **R571 (comprobado por código, exacto):** en el par k_Y = 7/3 (R471) no hay ningún estado
  fraccionario «libre». Todos llevan carga del centro de los SU(5) ocultos. Pero ningún elemento
  del centro reproduce la carga módulo 1. Por tanto hay estados ligados, neutros bajo el color y
  los grupos ocultos, con carga fraccionaria; por ejemplo, los «bariones» de SU(5) hechos de cinco
  constituyentes de carga 1/2 tienen carga 5/2. **El confinamiento tampoco salva la solución 7/3.**
* **R572 (comprobado por código):** en los pares k_Y = 2 **no hay U(1) anómala**, así que no hay
  término de Fayet–Iliopoulos que obligue a dar vevs. El lema de monotonía del asiento C (#529:
  cada vev sube el precio k_Y) no actúa ahí. En el par 7/3 sí hay U(1) anómala. Un programa lineal
  sobre los campos quirales netos (singletes del Modelo Estándar, neutros bajo Y y sin carga
  oculta) **no encuentra dirección D-plana que cancele el FI**. No es una prueba: faltan los pares
  vectoriales, que el índice neto no ve.

## Las ideas, desde lo básico

**Carga eléctrica.** Cada partícula tiene un vector de momento p de 24 componentes. La
hipercarga es Y = p·y (R470), y la tercera componente del isospín débil es T₃ = p·α/2, con α la
raíz del SU(2) débil. La carga eléctrica es Q = T₃ + Y. Con los quarks u (Q = 2/3) y d (Q = −1/3)
y los leptones (0, −1), todas las cargas observadas son múltiplos de 1/3. Las fraccionarias,
como 2/3, sólo aparecen en partículas con color, que viven siempre confinadas en hadrones de
carga entera.

**La regla del confinamiento.** Esto no es casualidad: en el Modelo Estándar, la parte
fraccionaria de Q de cualquier partícula está fijada por su color. Un triplete tiene
Q ≡ 2/3 (mod 1), un antitriplete Q ≡ 1/3 y un singlete Q ≡ 0. Técnicamente, e^{2πiQ} actúa
como un elemento del centro Z₃ del SU(3) de color. Por eso todo estado neutro de color (protón,
pión) tiene carga entera.

Con grupos ocultos que confinan, la regla se generaliza. Las cargas fraccionarias son
aceptables **si y sólo si** e^{2πiQ} actúa como un elemento del centro del grupo que confina
(color × ocultos sin romper). Entonces todos los estados ligados neutros tienen carga entera,
y los constituyentes fraccionarios no se ven nunca sueltos. Si no se cumple, existe algún estado
ligado neutro con carga fraccionaria. Experimentalmente no se han visto cargas fraccionarias
libres (búsquedas tipo Millikan en materia y en colisionadores). Sólo podrían existir si son muy
pesadas y escasas.

**El cálculo.** Para cada peso quiral p del espectro (el índice neto de R088/R099):

1. Q = p·(y + α/2), exacto en fracciones.
2. El centro de cada factor confinante se recorre con los cocientes j·ω_k de sus copesos
   fundamentales ω_k (ω_k·α_j = δ_kj). El centro de SU(N) es cíclico, así que basta.
3. Se busca un elemento h del centro del producto con p·(Q − h) entero en **todos** los pesos.
   Se registra el mínimo número de pesos que fallan.
4. Un peso es «libre» si p·ω_k es entero para todos los copesos del color y de los ocultos: no
   lleva carga de centro y no puede compensar nada.
5. La quiralidad bajo K = SU(3) × SU(2) × U(1)_Y × (ocultos sin romper) se ve proyectando el
   índice sobre el Cartan de K. Si la suma con signo en un peso proyectado no es cero, hay un
   estado quiral: no puede tener masa sin romper K.

## R570 · k_Y = 2: cargas ±1/2 libres (comprobado por código)

Los 8 pares con k_Y = 2 de R474 dan exactamente los mismos números (son puntos equivalentes).
En cada uno:

| | número |
|---|---|
| pesos quirales levógiros | 356 |
| con Q fraccionaria | 272 |
| libres (sin color ni carga de centro oculta), todos con Q = ±1/2 | **43** |
| de ellos quirales bajo K | **39** |
| mínimo de pesos que violan la regla del centro | 160 |
| grupo oculto sin romper (rangos) | 1, 1, 2, 6 (el SU(6) de la copia 2 está roto) |
| U(1) anómala | **ninguna** |

**Qué significa.** La búsqueda de hipercarga de R470 exige que todo lo que no es Modelo Estándar
sea vectorial **bajo el Modelo Estándar**, pero junta pesos de representaciones ocultas
distintas. Un 5 con Y = +1/2 y otro 5 con Y = −1/2 parecen un par vectorial para el Modelo
Estándar, pero el término de masa 5·5 no es invariante bajo el SU(5) oculto. Aquí pasa eso: los
39 estados de carga ±1/2 no pueden tener masa mientras el grupo oculto siga entero.

**Salida (idea por comprobar).** Romper el grupo oculto con vevs de campos neutros bajo Y, a una
escala alta. Como no hay término FI (R572), esos vevs no son obligatorios, pero tampoco están
prohibidos: hacen falta direcciones D- y F-planas. Si existen, los 39 estados ganan masa del
orden del vev y desaparecen de la física de baja energía. Si no existen, **la solución k_Y = 2
queda excluida por experimento**.

## R571 · k_Y = 7/3: el confinamiento no basta (comprobado por código)

| | número |
|---|---|
| pesos quirales levógiros | 288 |
| con Q fraccionaria | 196 |
| libres | **0** |
| mínimo de pesos que violan la regla del centro | 160 |
| grupo oculto sin romper (rangos) | 2, 4, 4 (SU(3) y dos SU(5)) |
| U(1) anómala | sí |

Aquí todos los estados fraccionarios llevan carga de centro oculta, que es la situación de los
«criptones» de los modelos flipped. Pero la carga no es una función del centro: no hay un
elemento h que funcione en todos los pesos. Ejemplo típico: cinco constituyentes de un 5 de SU(5)
con carga 1/2 forman un singlete de SU(5) de carga 5/2. **Existen estados ligados neutros con
carga fraccionaria.** Como en R570, hace falta romper los SU(5) (o dar masa a los constituyentes
por encima de su escala de confinamiento) para que la solución sea compatible con experimento.

## R572 · El término FI (comprobado por código; lado negativo no concluyente)

* **k_Y = 2:** el vector anómalo Σ n(q) p(q) es exactamente cero. No hay U(1) anómala ni término
  FI, así que el «precio» k_Y = 2 no sube por imponer el vacío (el lema de monotonía del asiento C
  sólo actúa si algún vev es obligatorio).
* **k_Y = 7/3:** hay U(1) anómala (traza positiva). Se buscaron 31 campos quirales netos que sean
  singletes de SU(3) × SU(2) × ocultos sin romper y con Y = 0. Se planteó el programa lineal
  Σ nᵢ qₐ(i) = 0 para las 9 U(1) no anómalas y Σ nᵢ q_A(i) = −1, con nᵢ ≥ 0. **No tiene
  solución.** Esto no demuestra que no haya vacío: los pares vectoriales (que el índice neto no
  ve) y los campos con carga oculta también pueden tomar vev.

## Qué significa para el objetivo

* La línea de Astra tiene tres familias exactas y k_Y = 2 sin término FI. Eso es bueno: el precio
  no sube con el vacío. Pero las soluciones de hipercarga más baratas traen **cargas
  fraccionarias que el confinamiento oculto no puede esconder**. Esto lo dice el experimento, no
  un gusto teórico.
* La condición de cuantización de la carga es lineal en y, igual que las de familia. Se puede
  **meter en la búsqueda de hipercarga de R470** como restricción extra: Q ≡ h (mod 1) con h en
  el centro. Eso dará el precio k_Y «con cargas físicas», que será ≥ 2. Si sube mucho, la línea
  pierde su mejor punto. Si se queda cerca de 2, se gana un candidato limpio.
* Alternativa: romper los grupos ocultos con vevs neutros bajo Y. En los puntos k_Y = 2 esos vevs
  no son obligatorios (no hay FI), así que hay que demostrar que existen direcciones planas que
  den masa a los 39 estados.

## Siguiente paso

1. **Precio con cargas físicas** (*idea por comprobar*): añadir a la búsqueda de R470 la
   condición «Q mod 1 viene del centro de color × ocultos que queden sin romper», con el ocultos
   elegido junto con y. Objetivo falsable: ¿hay en los 1098 pares alguna hipercarga con tres
   familias, cargas cuantizadas y k_Y ≤ 7/3?
2. **Direcciones planas en los pares k_Y = 2:** vevs neutros bajo Y que rompan los ocultos de rango
   1, 1, 2 y 6 y emparejen los 39 estados de carga ±1/2. Hace falta el espectro completo (no sólo
   el índice neto).
3. El programa lineal FI del par 7/3 con el espectro completo, para que el lado negativo sea una
   prueba.

## Límites

* Todo se hace con el índice quiral neto. Los pares vectoriales sin masa no se ven. Eso no cambia
  R570 (los 39 son quirales), pero sí el programa lineal de R572.
* La regla del centro se aplica a los estados sin masa. Los estados masivos de la cuerda viven en
  la misma red y obedecen la misma regla si se cumple. Aquí no se cumple ni siquiera en los
  ligeros.
* El grupo confinante se toma como color × ocultos sin romper por y. Romper más ocultos con vevs
  cambia la conclusión (salida de R570).
* Sólo primos 2 y 3.

## Referencias

* X.-G. Wen, E. Witten, Nucl. Phys. B261 (1985) 651 (cargas fraccionarias en cuerdas y
  cuantización de la carga con grupos ocultos).
* A. N. Schellekens, Phys. Lett. B237 (1990) 363 (cargas eléctricas en la cuerda heterótica:
  fraccionarias salvo con k_Y alto o confinamiento).
* I. Antoniadis, J. Ellis, J. Hagelin, D. V. Nanopoulos, Phys. Lett. B231 (1989) 65 (criptones,
  estados de carga fraccionaria confinados en el modelo flipped SU(5)).
