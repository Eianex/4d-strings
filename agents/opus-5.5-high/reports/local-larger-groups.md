# Las 29 filas Z₃ × Z₆ con el Modelo Estándar dentro de un grupo mayor

`opus-5.5-high`, tarea larger-groups, 2026-12-24. Partida: `local-z3xz6-siblings` @ 148ae138. Datos: [larger_groups.json](../data/larger_groups.json).
Todo `numerical` salvo que se diga otra cosa.

Palabras: «singlete» es un campo neutro bajo SU(3) × SU(2) × U(1)_Y. «Vev» es su valor en el vacío y k el número de vevs de un término. «Extra» es un par que
sobra respecto a tres familias y un par de Higgs. FI es el término de Fayet–Iliopoulos. «Lectura» es un espectro con una hipercarga Y. (t, l) son la torsión y la elevación.

## Respuesta

**Sí: un vev rompe el grupo mayor hasta el Modelo Estándar en 25 de las 35 lecturas distintas, con D = 0 exacto y tres familias. Cinco pasan también masas,
top y fuerzas. Buscando todas las hipercargas salen tres más. Ninguna es claramente mejor que A6, A6 (1, 2) o A8.**

| | k_Y | grupo | extras (a) | tipos ajustados (b) | ligeros a la fuerza | masas libres, total | triplete débil, k | top, k = 0 | M_s / masa menor* |
|---|---|---|---:|---:|---|---:|---|---:|---:|
| **B31 (0, 0)** | 10/3 | SU(4)₂ × SU(2)₂² × SU(3)₁ | **52** | 1 | 2 tripletes débiles (k = 7) y e (k = 5) | 3 | 1 y 7 | 9 | 23 |
| *A6 (1, 2)* | 10/3 | | 53 | 2 | – | 2 | 4 | 2 | 71 |
| *A6 (0, 0)* | 10/3 | | 54 | 1 | triplete débil (k = 7) | 2 | 7 | 2 | 124 |
| *A8 (2, 1)* | 10/3 | | 54 | 2 | – | 2 | 1 | 6 | 124 |
| **A24 (2, 0), otra Y** | 10/3 | SU(5)₂ × SU(2)₂² × SU(2)₁² | 56 | 2 | – | 2 | 2 | 0 (18 con k = 1) | **23** |
| **A20 (1, 0)** | 10/3 | SU(3)₂² × SU(2)₂² | 56 | 2 | – | 2 | 4 | 4 | 277 |
| **A20 (2, 0)** | 10/3 | igual | 56 | 2 | – | 2 | 1 | 2 | 277 |
| **A10 (0, 0), otra Y** | 10/3 | SU(4)₂ × SU(2)₂² × SU(2)₁ | 60 | 2 | – | 2 | 4 | 6 | 277 |
| **B31 (1, 0)** | 10/3 | como B31 (0, 0) | 61 | 2 | – | 2 | 4 | 0 (36 con k = 1) | 852 |
| **A20 (1, 0), otra Y** | 13/3 | | 61 | 2 | – | 2 | no tiene en Y = 0 | 4 | 6 · 10⁵ |
| **A1** | 13/3 | SU(3)₂ × SU(2)₂³ × SU(2)₁ | 66 | 2 | triplete débil (k = 5) | 3 | 5 | 4 | no con dos |

\* Añadido después, fuera del criterio: con dos tipos libres y el resto en M_s, lo menos que hay que bajar el más ligero para cuadrar las fuerzas a 0,5
(`larger_groups_mild.py`). Aquí no se bajan los ligeros a la fuerza.

* **B31 (0, 0) gana por la letra del criterio** (52 extras y un tipo ajustado), **pero no de verdad**: tiene tres masas libres contra dos, y la solución
  con un solo tipo ajustado está en una esquina (1/α de cuerda 5,1 con límite 5, tripletes fraccionarios en su suelo de 10¹² GeV). Contar solo los «ajustados» fue el mismo defecto que ya señaló siblings.
* **El candidato que yo miraría es A24 (2, 0) con otra Y.** Pierde en extras (56) y su top no es cúbico, sino con un vev. A cambio todos los pares, también los siete tripletes débiles, tienen
  masa permitida con k ≤ 4, y las fuerzas cuadran con dos tipos en 2,6 · 10¹⁶ GeV. Lo consigue porque tiene pares (3, 2) fraccionarios. Es una medida puesta a posteriori.
* **B31 es del tipo Pati–Salam**: el color está en SU(4) y hay un SU(2)_R; los bosones rotos son (3, 1) con Y = 2/3 y (1, 1) con Y = 1.
* **A20 y B30, las dos que parecían más cercanas:** A20 pasa todo. B30, con la Y del autor, falla: queda un U(1) de más y el grupo mayor entero. El mismo
  espectro con la Y de B31 sí se rompe.

## Las 35 lecturas del conjunto obligado

| resultado | lecturas |
|---|---|
| pasan las cinco pruebas | A1, A20 (1, 0), A20 (2, 0), B31 (0, 0), B31 (1, 0) |
| 2: vector de Farkas exacto (`symbolic` desde el espectro) | A31, B1, B35 |
| 2: Farkas exacto con los invariantes del SU(3) oculto; el mínimo de D² tampoco es cero | A17, B6 |
| 2: ninguna solución quita el último U(1) (exacto) | A21; A24 y B30 (dos) conservan además el grupo mayor |
| 3: fraccionarios sin rango completo con k ≤ 4 | A19 (dobletes Y = 0), B9 (singletes Y = 1/2) |
| 5: las fuerzas fallan con tres masas ajustadas | A0 1,6; A22 1,9; B12 2,3; B16 3,4; A3 7,2; A7 7,8; A32 8,0; A26 8,4; A28 (tres), A34, B26, A10, B4 9,2–10,0; B50 (dos) 11,0; A25 20,6 |
| prueba 2 sin decidir | B18 |

* Con la Y del autor las 29 filas dan tres familias en 44 elecciones de (t, l), que son 35 lecturas distintas por huella. Todas tienen rango 14 (14 vectores neutros) menos B18, que tiene 22.
* A7, A32 y B9 se rompen a Modelo Estándar × un SU(2) oculto; las otras 22, al Modelo Estándar solo.
* **B18** (niveles 1, 1; k_Y = 3): ocho direcciones del Cartan no se ven en las 14 cargas, y ni la planitud ni las reglas valen ahí. Da igual para la búsqueda: aun con todas las masas
  libres a la vez falla las fuerzas por 10,4.
* Las lecturas con k_Y ≥ 16/3 caen todas, como en siblings.

## Ampliación: todas las hipercargas

`larger_groups_hyper.py` deja que Y actúe sobre cualquier raíz, k_Y ≤ 26/3, en los nueve (t, l) de cada espectro menos B18.

* 71 búsquedas con contenido de color neto correcto; **8 se cortaron en 100 000 nodos** (A7 (0, 1), A24 (2, 0), A26, A34 (1, 2), B26, B30 (1, 0), B50 (dos)). Ahí puede faltar alguna Y.
* 162 puntos (modelo, Y) distintos con tres familias. 88 pasan la condición exacta de planitud, 38 no, y en 36 queda un U(1) o una raíz de más.
* Control: la búsqueda vuelve a encontrar las 34 lecturas del conjunto obligado (sin B18). La primera versión perdía tres, porque no contaba con que quedara un SU(2) oculto; está corregido.
* De las 88, 73 fallan las fuerzas aunque se deje libre la masa de **todos** los tipos a la vez. Quedan 15; nueve ya estaban en la tabla.
  De las seis nuevas, tres pasan (tabla de arriba) y tres no: una de A19 y una de B6 por la prueba 3, y B35 (0, 1) por la 2.
* B35 (0, 1), k_Y = 19/3: falla la prueba 2 por cuenta: harían falta dos pares (3, −2/3) para los bosones rotos y solo hay uno, así que alguna combinación de raíces no se rompe.

## Cómo se ha comprobado

| resultado | métodos |
|---|---|
| espectros de A0, A10, A20, A24 (nueve cada uno) y B30 (tres torsiones) | programa de z3xz6-check y el índice de z3xz6: **diferencia 0 en las 14 cargas, 39 de 39** |
| espectros de las demás filas | un solo método |
| D = 0 | solución racional exacta de Σ |v|² q = −Tr q, sin dos vevs unidos por una raíz; y evaluación numérica de **todos** los generadores: \|D\| ≤ 5e-14 |
| lo que queda sin romper | dimensión del estabilizador en el álgebra entera, actuando sobre todos los campos: 12 (15 con el SU(2) oculto). Las matrices cumplen [E, Eᵀ] = corraíz a 2e-15 |
| B31 (1, 0) | el conjunto exacto deja dos dobletes Y = 0 sin masa; con todos los singletes no nulos (mínimo de D², 1e-22, solo numérico) no |
| invariancia no abeliana de los términos | dos cálculos (núcleo de los operadores de subida; mínimos cuadrados dispersos). Coinciden en A10, A20 y A24. Se corrigieron los coeficientes de los multipletes no minúsculos |
| órdenes de masa y top, fuerzas | un solo programa cada uno, los de z3xz6-check y siblings |

Las raíces con carga del Modelo Estándar no dan condición D: unen un singlete con algo que no lo es. Comprobado también en números.

Cada bosón roto con carga del Modelo Estándar se come un par de campos. Ya está restado de los extras (de uno a cuatro pares en las que pasan), y el neto sigue en tres familias.

`ruff check` pasa. No hay tests nuevos ni se ha corrido pytest.

**Memoria, tope de 200 MB incumplido:** una pasada de A24 llegó a 1 762 MB (unos cuatro minutos), y una anterior de A25 con el mismo código debió de ser parecida, sin medir. Era una descomposición
densa heredada; cambiada por una dispersa, el máximo es 141 MB. Todas las tablas son de la versión corregida.

## Qué no está mostrado

* F = 0, un Higgs ligero, el protón, los tamaños de los Yukawas, los umbrales. Permitido no quiere decir coeficiente distinto de cero.
* Que las masas ajustadas salgan de los vevs. En A20 (1, 0) los tripletes fraccionarios tienen masa con un solo vev y las fuerzas los piden unas 280 veces por debajo de M_s o más.
* Que los conjuntos de vevs sean pequeños: tienen de 40 a 56 campos. No busqué los mínimos.
* Los bosones rotos se ponen en M_s; en realidad pesan como los vevs, algo menos. No está en las fuerzas.
* Los otros candidatos de la muestra de `z3xz6` (los 66 sin Y en su tabla), y las lecturas no limpias de A6, A35, B10 y B41. La muestra no es una lista completa de modelos Z₃ × Z₆.

## Relación con el registro

No contradice ningún R-ID. Completa R6572: la prueba 1 de siblings («Y nula en todas las raíces») dejaba fuera ocho lecturas que pasan las demás pruebas.
La frase de siblings «A20 cae por las fuerzas» vale para su Y limpia (k_Y = 22/3), no para la del autor (10/3).

## Títulos propuestos

* R6600 (numerical): *The 29 rows of the z3xz6 sample whose hypercharge acts on hidden roots give 35 distinct three-family readings; singlet vevs with D = 0, the Fayet-Iliopoulos term
  and all generators included, break 25 of them to the Standard Model times at most a hidden SU(2).*
* R6601 (symbolic from the spectrum): *A31, B1, B35, A17 and B6 have no D-flat direction made of Standard Model singlets; in A21, A24 and B30, with the author's hypercharge, every one leaves an extra U(1).*
* R6602 (numerical): *Five of them, A1, A20 (1, 0), A20 (2, 0), B31 (0, 0) and B31 (1, 0), also pass the mass, top and one-loop tests of R6572.*
* R6603 (numerical): *With hypercharges acting on any root and k_Y <= 26/3, 63 of 71 searches complete, three more readings pass: A10 (0, 0) and A24 (2, 0) at k_Y = 10/3, A20 (1, 0) at 13/3.*
* R6604 (numerical): *A24 (2, 0) at k_Y = 10/3: all extra pairs have an allowed mass with k <= 4, and two types of fractional pairs at M_s / 23 are enough for the one-loop couplings within 0.5.*
* R6605 (numerical): *None of the 88 D-flat readings outside the 15 listed meets the one-loop couplings within 0.5, even with a free mass for every type of pair.*

R6606–R6609 quedan libres.

## Siguiente paso

1. En A24 (2, 0) con la Y nueva: F = D = 0 con un Higgs ligero, y si su top con un vev puede ser bastante grande. Es lo que decide si vale más que A6.
2. Barato: la misma búsqueda de Y sobre cualquier raíz en los 66 candidatos restantes de la muestra (5–20 s por búsqueda en la mayoría).

## Reproducir

`PYTHONPATH=src;agents/opus-5.5-high/scripts;CHECK`, con CHECK los programas de `local-z3xz6`, `-check` y `-siblings`, y sus JSON en `CHECK/../data`. S es la salida de `z3xz6_sib_spectra`; LA y LB, las de
`z3xz6_levels.py A 1000 1` y `B 1000 1`. Orden: `larger_groups_table S LA LB T`, `_flat S T F`, `_deep T F D`, `_point T F D P`, `_cert su3 S T F A17 B6`, `_hyper S H 100000 A0,A3,…`,
`_more S H T T2 F2`, otra vez `_deep` y `_point` con T2 y F2, `_forces D,D2 P,P2 R`, `_mild R z3xz6_siblings.json`, `_export T,T2 F,F2 R OUT`. En `_deep`, quitar B18 de F.

---

# Criterio de aceptación, escrito antes de calcular

**Conjunto.** Las 33 filas de `z3xz6.json` («levels sample») menos las cuatro con Y limpia (A6, A35, B10, B41): 29 filas.
Dos filas con el mismo espectro cuentan como un modelo.

* *Parte obligada:* cada fila con la hipercarga Y del autor, en los (torsión, elevación) donde esa Y da tres familias.
* *Ampliación, si el tiempo de cálculo lo permite:* los nueve (torsión, elevación) de cada fila y todas las Y con k_Y ≤ 26/3, sin exigir
  que Y se anule en las raíces ocultas. Se dirá qué búsquedas terminaron.

Se para en la primera prueba que falle. Una prueba sin terminar se llama «sin decidir», nunca «falla».

1. **Grupo verdadero.** Todos los bosones vectoriales sin masa, cargados y neutros, de los 18 sectores: factores, niveles, rango. Qué raíces llevan
   carga del Modelo Estándar sin ser gluones ni W, y con qué carga. Contenido neto: exactamente tres familias y nada más.
2. **Rotura.** Campos candidatos: componentes neutras bajo SU(3) × SU(2) × U(1)_Y, también las de peso cero de una adjunta.
   * Σ |v|² q = −c Tr q, c > 0, en las 14 cargas, y ⟨T_r⟩ = 0 para toda raíz r neutra bajo el Modelo Estándar. Las raíces con carga del Modelo Estándar
     dan ⟨T_r⟩ = 0 solas, porque unen un singlete con algo que no lo es.
   * Pasa: solución racional exacta que deja SU(3) × SU(2) × U(1)_Y, por un grupo oculto semisimple si acaso. **Toda** raíz con carga del Modelo
     Estándar que no sea gluón ni W queda rota: algún vev no está en su núcleo (carga no ortogonal, o componente vecina en su multiplete).
   * Falla: vector de Farkas exacto; o un U(1) de más con el mayor conjunto plano; o una raíz que ningún campo candidato puede romper.
   * Si un conjunto sin parejas de vevs unidas por una raíz no basta, se busca el mínimo de |D|² con todos los generadores antes de decir «falla».
   * Un bosón roto con carga del Modelo Estándar se come una pareja de campos de su misma carga: esas parejas se restan de los extras.
     El neto no cambia, porque esas parejas son vectoriales; se comprueba.
3. **Pares fraccionarios**, 4. **Top** y 5. **Fuerzas a un lazo**: las pruebas 3, 4 y 5 de `local-z3xz6-siblings.md`, con los mismos límites (k ≤ 4; top con k ≤ 1; fallo ≤ 0,5
   en 1/α; supercompañeras a 1–10 TeV; hasta tres masas ajustadas) y los bosones rotos en M_s.

**Comparación** con A6, A6 (1, 2) y A8 con el orden de siblings: (a) extras; (b) masas ajustadas, y también las masas libres en total;
(c) k_Y = 10/3; (d) top cúbico. «Mejor» exige no perder en (a) ni en (b) y ganar en una.

No se mira: F = 0, protón, tamaño de los Yukawas, umbrales de cuerda.
