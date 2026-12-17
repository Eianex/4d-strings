# R530–R534 · El suelo k_Y ≥ 2 es completo; con y = +1,21 el mínimo es 19/9; y sólo 37/15 tiene cargas físicas

Registros R530 a R534. Línea de Astra (#130), mientras Astra está desconectada. Autor
`opus-5.5-high`, 16 de diciembre de 2026. Continúa [astra-line18.md](astra-line18.md)
(R470–R474) y usa la auditoría de cargas de [astra-line20.md](astra-line20.md) (R570–R572).

Código: `scripts/astra_line19_floor.py`:

* `pass`: la búsqueda exacta de R470 (todos los factores ocultos libres de romperse, poda con el
  mínimo de k_Y en cada nudo) sobre los pares con y > 0, reanudable;
* `couple`: umbrales rígidos y evolución (`astra_line17_hyper.full_solution`) de los mejores
  puntos;
* `quant`: la auditoría de cargas de R570 (`astra_line20_audit`), con el espectro guardado por
  par y aritmética entera, para poder auditar **todas** las soluciones (≈ 0,2–0,5 s cada una).

Tests: `tests/test_astra_line19.py` (rápidos, ~15 s–2 min). Datos: `tests/data/astra_line19.json`.

## Resumen en una línea

* **R530 (comprobado por código, exacto): ningún par tiene k_Y < 2.** Los 1098 pares de tres
  familias con y > 0 han pasado por la búsqueda exacta con corte ≥ 2. Ninguno baja de 2. Ni 5/3
  (lo que pide el MSSM) ni 1,26 (lo que pide el Modelo Estándar sin supersimetría). k_Y = 2 se
  alcanza en **al menos 135 pares**, todos con y = +0,38. Son puntos equivalentes: los 12
  calculados dan exactamente los mismos umbrales que R474.
* **R531 (comprobado por código, exacto): con y = +1,21 nunca sale k_Y = 2.** Los 450 pares con
  y = +1,21 pasaron una búsqueda con corte 53/25 ≈ 2,12. El mínimo es **19/9** y sale en 18
  pares. Ningún par llega a 2. Un par llegó al límite de nudos, pero ya estaba certificado sin
  nada por debajo de 41/20 = 2,05.
* **R532 (comprobado por código):** los 18 pares con 19/9 son equivalentes. Todos dan
  **x = +0,83**, y = +1,21, y con el MSSM a dos lazos sin²θ_W = 0,197 y α_s = 0,39. No existe
  el punto «y = +1,21, k_Y = 2, x ≈ 3» que buscábamos.
* **R533 (argumento con comprobación por código): de dónde sale el 1/3.** Los tres quarks Q
  viven sólo en la copia 1, así que las tres necesitan Y = 1/6. Eso ya obliga a que la copia 1
  aporte al menos 1/3 a k_Y, y en todas las soluciones aporta exactamente 1/3. El resto, ≥ 5/3,
  lo ponen las copias ocultas. Que ese resto no pueda bajar de 5/3 es un **dato de la búsqueda,
  no un teorema**. Las cotas sencillas con pocas partículas (probadas en un par) sólo dan k_Y ≥ 1.
* **R534 (comprobado por código, exacto en lo calculado): cargas físicas.** Ninguna solución con
  k_Y = 2 ni con k_Y = 19/9 tiene cargas eléctricas cuantizadas: hay 43 o 63 estados libres de
  carga fraccionaria. En la muestra de 38 pares, con todas las soluciones por debajo de 5/2
  auditadas (9806), **sólo una pasa: k_Y = 37/15 ≈ 2,47** en el par de R471. En ella todos
  los estados fraccionarios están confinados por SU(3) × SU(5) × SU(5) ocultos, y todo estado
  ligado neutro tiene carga entera. Pero los acoplamientos salen mal: x = −0,56,
  sin²θ_W = 0,175 y α_s no perturbativo.

## Las ideas, desde lo básico

**Qué es k_Y.** La hipercarga Y de cada partícula es un producto escalar Y = p·y. Aquí p es el
«momento» de la partícula (un vector de 24 componentes, seis por cada una de las cuatro copias de
E6) e y es el vector de la hipercarga. Su normalización es k_Y = 2 (y·y), la suma de los
cuadrados de sus componentes multiplicada por 2. Ejemplo: la GUT de libro tiene k_Y = 5/3. Cuanto
más grande es k_Y, más débil sale la hipercarga en la escala de la cuerda. Para que los tres
acoplamientos del Modelo Estándar se unifiquen hace falta k_Y ≈ 5/3 con supersimetría, o
k_Y ≈ 1,26 sin ella (R370–R374).

**Por qué la búsqueda es exacta.** Se exige que las partículas quirales formen exactamente tres
familias del Modelo Estándar: Q (Y = 1/6), u (−2/3), d (1/3), L (−1/2) y e (1). El resto va en
pares (Y, −Y) o tiene Y = 0. Cada «esta partícula tiene esta Y» es una ecuación lineal para y.
La búsqueda ramifica partícula a partícula. En cada rama calcula el k_Y más pequeño compatible
con las ecuaciones ya puestas. Ese mínimo es la distancia del origen a un subespacio, una cuenta
de álgebra lineal. Si ya supera el corte, la rama se descarta entera, sin perder ninguna
solución (R470). Si la búsqueda acaba sin soluciones, el par queda **certificado**: no tiene
ninguna hipercarga por debajo del corte.

**Dos cortes en vez de uno.** R472 usó k_Y < 2 estricto, y así no veía las soluciones con
k_Y = 2 exacto. Aquí se usaron dos cortes:

* 41/20 = 2,05 en los pares con y = +0,38. Certifica «nada por debajo de 2» y además devuelve
  todas las soluciones con k_Y = 2.
* 53/25 = 2,12 en todos los pares con y = +1,21. Ve también el 19/9 = 2,11.

## R530 · El suelo k_Y ≥ 2 en los 1098 pares (comprobado por código)

| y del par | pasada | certificados | sin hipercarga | con soluciones | límite de nudos |
|---|---|---|---|---|---|
| +0,38 | R472 (corte 2) | 272 | — | — | — |
| +0,38 | esta (corte 41/20) | 249 | 0 | 127 (todas k_Y = 2) | 0 |
| +1,21 | esta (corte 53/25) | 359 | 72 | 18 (todas k_Y = 19/9) | 1 |

Total 272 + 376 + 450 = 1098. El par que llegó al límite (s₁ = 000103, copias (0140; 101000;
000011), color 5, débil 4) se había certificado antes con el corte 41/20. Sólo queda abierto si
tiene algo entre 2,05 y 2,12.

**Resultado:** en la clase no protegida SU(3)³ con y > 0, **k_Y ≥ 2 siempre**, y el 2 se
alcanza. La búsqueda es exhaustiva y exacta dentro del marco de R115/R327 (las soluciones se
recalculan con fracciones). Es un teorema por computadora en ese marco.

**Los pares con k_Y = 2.** Son 127 pares nuevos, más los 8 de R474 (que están entre los 272 de
R472; en esos 272 no se miró k_Y = 2 exacto, así que puede haber más). Todos tienen el mismo
reparto: **0 + 1/3 + 5/3 + 0** (o 0 + 1/3 + 0 + 5/3), con 60 subespacios de soluciones cada uno.
Comprobación independiente de un par nuevo (`test_new_k_y_two_is_an_sm_hypercharge`): es
ortogonal al color, al débil y a la U(1) anómala, y da exactamente tres familias. Los 12 pares
con umbrales calculados dan exactamente los números de R474: x = +3,64, y = +0,38,
sin²θ_W = 0,217 y α_s = 0,223 (MSSM, dos lazos). Son el mismo punto físico visto de 135 maneras
(simetrías de las copias y de las etiquetas).

## R531–R532 · Con y = +1,21 el mínimo es 19/9 (comprobado por código)

Los 450 pares con y = +1,21 se pasaron con corte 53/25. Resultado: **ningún k_Y = 2.** El mínimo
es 19/9 y sale en 18 pares, todos con la copia 0 en (1, 1, 1, 1) y reparto
**4/3 + 1/3 + 4/9 + 0**: la copia 0 entra con 4/3. Los 18 dan los mismos umbrales:

| | plano 2 | plano 3 |
|---|---|---|
| b′ (Y, débil, color) | (10,95; 16; 16) | (1,74; 3; 9) |

| evolución | sin²θ_W | α_s(M_Z) |
|---|---|---|
| MSSM, un lazo | 0,193 | 0,33 |
| MSSM, dos lazos | 0,197 | 0,39 |
| sólo Modelo Estándar, un lazo | 0,132 | no perturbativo |
| sólo Modelo Estándar, dos lazos | sin solución perturbativa | — |

x = +0,83 e y = +1,21. Lo medido es 0,2312 y 0,118. **La pregunta de astra-line18 («¿hay un par
con y = +1,21, k_Y = 2 y x ≈ 3?») tiene respuesta negativa**, salvo el par que llegó al límite de
nudos, que no puede tener 2 y como mucho tendría algo entre 2,05 y 2,12.

**El patrón.** En esta clase, el y grande (+1,21) y el k_Y bajo no van juntos. Con y = +0,38 el 5/3
lo pone entero una copia oculta y la copia 0 no entra. En los 18 pares con y = +1,21 y 19/9, la
copia 0 está en (1, 1, 1, 1), y entonces la hipercarga tiene que pasar en parte por
la copia 0, lo que la encarece en 1/9. Es la «tensión» de R405, ahora reducida a un salto de
1/9 (*idea por comprobar*: una explicación por los tipos de ⟨g²⟩ de R473).

## R533 · De dónde sale el 1/3 (argumento con comprobación por código)

**El hecho.** En todas las soluciones encontradas (unas 10⁴ entre esta línea y la anterior), la
copia 1, donde viven el color y el débil, aporta **exactamente 1/3** a k_Y.

**El argumento.** Los quarks Q (triplete de color y doblete débil) salen de tres pesos que viven
sólo en la copia 1. Cada uno tiene multiplicidad 1 y el mismo signo, así que para tener tres
familias netas de Q **los tres** necesitan Y = 1/6 (no hay anti-Q que los cancele). Son tres
ecuaciones lineales. El vector y más corto que las cumple está en la copia 1 y tiene
2 (y·y) = 1/3 exacto (`test_copy_one_share_is_one_third`). Una forma de verlo: el peso de un
triplete de SU(3) tiene norma² 2/3 = 1/2 (la parte de SU(2)) + 1/6 (la parte U(1) que queda).
Pedir Y = 1/6 a lo largo de esa parte da 2 × (1/6)² / (1/6) = 1/3.

**Lo que falta.** El resto de k_Y, en las copias ocultas, nunca baja de 5/3 en los datos. 5/3 es
justamente la normalización de la GUT de libro: es como si la copia oculta tuviera que llevar
una hipercarga «entera» para dar su carga a los leptones. Pero eso **no está demostrado**. Se
probaron cotas de Cauchy–Schwarz con pocas partículas a la vez (un Q, un L y un e; o un Q, un L,
un u y un d; con todos los signos y todas las elecciones de pesos). Dan como mucho k_Y ≥ 1: los estados e de la red, de norma² 2, son
demasiado baratos. El suelo 2 sale de la condición global de que **todo** lo que sobra sea
vectorial, no de unas pocas partículas. Una demostración tendría que usar esa condición entera
(*idea por comprobar*).

## R534 · Cargas físicas: k_Y = 2 y 19/9 no pasan; 37/15 sí (comprobado por código)

**La regla (R570).** La carga eléctrica es Q = T₃ + Y. En el Modelo Estándar la parte
fraccionaria de Q está fijada por el color: un triplete tiene Q ≡ 2/3 (mód 1), y por eso todo
estado sin color (protón, pión) tiene carga entera. Con grupos ocultos que confinan, la regla se
generaliza: las cargas fraccionarias se aceptan **sólo si** e^{2πiQ} actúa como un elemento del
centro del grupo confinante (color × ocultos sin romper). Si no, existe un estado ligado neutro
con carga fraccionaria, y eso está excluido por experimento (búsquedas tipo Millikan).

**Qué se hizo.** La auditoría de R570 se reescribió con el espectro guardado por par
(`Quant` en el script; da los mismos números que `astra_line20_audit` en el par de R474,
`test_quant_matches_r570`) y se aplicó a **todas** las soluciones, en orden creciente de k_Y,
parando en la primera que pasa:

| conjunto | soluciones auditadas | ¿alguna pasa? | estados libres fraccionarios (mínimo) |
|---|---|---|---|
| k_Y = 2, 12 pares (y = +0,38), 60 subespacios cada uno | 720 | no | 43 (Q = ±1/2) |
| k_Y = 19/9, 18 pares (y = +1,21), 120 cada uno | 2160 | no | 63 (Q = ±1/3, ±2/3, ±4/3) |
| muestra de 38 pares, todo por debajo de 5/2 | 9806 | **una** | — |

**La que pasa: k_Y = 37/15** en el par de R471 (s₁ = 000103, copias (1111; 101003; 310000),
color 2, débil 1, y = +1,21). No rompe ningún factor oculto. Recalculada con el script de
referencia `astra_line20_audit`:

* 206 de 288 pesos levógiros tienen Q fraccionaria, pero **ninguno es libre**: todos llevan
  carga del centro de los ocultos SU(3) × SU(5) × SU(5);
* **existe** un elemento del centro que reproduce Q mód 1 en todos los pesos: todo estado ligado
  neutro de color y de los ocultos tiene carga entera;
* hay U(1) anómala, y el programa lineal de R572 no encuentra un vacío plano que cancele su
  término FI con el espectro quiral neto (no concluyente, como en R572).

La otra solución del mismo par, k_Y = 7/3 (R471), no pasa (160 violaciones mínimas, como en
R571). El otro par con 37/15 de la muestra tampoco (24 estados libres).

**Acoplamientos de la 37/15:**

| | plano 2 | plano 3 |
|---|---|---|
| b′ (Y, débil, color) | (2,74; 16/3; 16/3) | (8,51; 3; 9) |

x = −0,56, y = +1,21.

| evolución | sin²θ_W | α_s(M_Z) |
|---|---|---|
| MSSM, un lazo | 0,170 | no perturbativo |
| MSSM, dos lazos | 0,175 | no perturbativo |
| sólo Modelo Estándar, un lazo | 0,097 | no perturbativo |

**Lectura.** Con cargas físicas, el precio sube de 2 a **37/15 ≈ 2,47** en la muestra. Es el
primer punto de la línea con tres familias exactas **y** cargas cuantizadas por confinamiento.
Pero con k_Y = 2,47 la hipercarga sale demasiado débil y los acoplamientos no casan. Es un
precio exacto en la muestra (todas las soluciones por debajo de 5/2 de esos 38 pares), no en los
1098 pares.

## Qué significa para el objetivo

* **El suelo es real:** en la clase no protegida SU(3)³ con y > 0, k_Y ≥ 2 en todos los pares,
  con igualdad. 5/3 no se alcanza. Sin supersimetría (k_Y ≈ 1,26) esta clase no puede unificar.
  Con el MSSM, el mejor punto sigue siendo el de R474 (sin²θ_W = 0,217, α_s = 0,223).
* **No hay atajo con y = +1,21:** allí el mínimo es 19/9, con x pequeño.
* **Las cargas cambian el ranking.** Los puntos más baratos (2 y 19/9) traen partículas libres
  de carga fraccionaria. Para salvarlos haría falta romper los ocultos con vevs neutros bajo Y,
  a escala alta (R570). El primer punto «limpio» de la muestra cuesta 37/15 y unifica mal.
* Consistencia: anomalías, invariancia modular y tres familias exactas no cambian. Las cargas
  fraccionarias confinadas de la 37/15 son como los «criptones» de los modelos flipped: una
  pregunta abierta interesante, no un defecto.

## Siguiente paso

1. **Precio con cargas físicas en los 1098 pares:** meter la condición del centro en la búsqueda
   (Q mód 1 = elemento del centro, lineal en y una vez elegido el elemento) y subir el corte a
   ~5/2. La herramienta `quant` ya audita cada solución en ≈ 0,3 s. El coste es la búsqueda con
   corte 5/2 (≈ 1–6 min por par con y = +1,21).
2. Vevs neutros bajo Y que rompan los ocultos en el punto k_Y = 2 (R570, salida 2): si existen
   direcciones planas, el punto de R474 se salva.
3. Demostrar el «resto oculto ≥ 5/3» (R533) con la condición vectorial completa.
4. El par del límite de nudos, con un límite mayor (sólo puede dar algo entre 2,05 y 2,12).

## Límites

* Todo vale dentro del marco de R115/R327: tres familias netas exactas, el resto vectorial o
  neutro bajo el Modelo Estándar.
* La auditoría de cargas usa el espectro quiral neto. Los pares vectoriales sin masa y los
  estados masivos no se miran.
* 37/15 es el mínimo con cargas físicas **en la muestra de 38 pares**, no en todos.
* Umbrales: estructura de DKL de los sectores N = 2, como en R404–R474.
* Sólo primos 2 y 3.

## Referencias

* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649 (umbrales en orbifolds).
* X.-G. Wen, E. Witten, Nucl. Phys. B261 (1985) 651 (cargas fraccionarias en cuerdas).
* A. N. Schellekens, Phys. Lett. B237 (1990) 363 (cargas eléctricas en la cuerda heterótica).
* K. R. Dienes, Phys. Rept. 287 (1997) 447, arXiv:hep-th/9602045 (niveles de hipercarga).
