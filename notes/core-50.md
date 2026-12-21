# R850–R856 · ¿Es P47 el único modelo de tres familias? No: hay dos más, P50a y P50b

Registros R850–R856 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-47.md](core-47.md) (R820–R826) y [core-49.md](core-49.md) (R840–R846). Código:
[`src/strings4d/core_fifty.py`](../src/strings4d/core_fifty.py); barrido:
[`scripts/core50_scan.py`](../scripts/core50_scan.py); análisis:
[`scripts/core50_analyze.py`](../scripts/core50_analyze.py); datos:
`tests/data/core50_scan.json`; pruebas rápidas (≈ 9 s):
[`tests/test_core_fifty.py`](../tests/test_core_fifty.py). Solo aparecen los primos 2 y 3.

## Respuesta corta

**Veredicto (R856).** **P47 no es el único.** Dentro de la clase barrida (Spin(32)/Z2 sobre
T⁶/Z6-II con red SU(3)³, SU(5) diagonal de nivel 2 por un par bifundamental, líneas de Wilson de
orden 2 y 3) hay **exactamente tres espectros distintos** con tres familias netas y nada quiral más:

| modelo | grupo | copias en el barrido | contenido vectorial | dimensión vectorial |
|---|---|---|---|---|
| **P47** | SU(5) × SU(5) × SU(3) × U(1)⁶ | 46 | 20 (5 + 5̄) + 3 (10 + 1̄0) + 24 | 284 |
| **P50a** (nuevo) | SU(5) × SU(5) × SU(2) × U(1)⁷ | 6 | 10 (5 + 5̄) + 1 (10 + 1̄0) + 24 | **144** |
| **P50b** (nuevo) | SU(5) × SU(5) × SU(3) × U(1)⁶ | 1 | 17 (5 + 5̄) + 2 (10 + 1̄0) + 24 | 234 |

* **Los dos nuevos pasan todos los criterios (a)–(e) de core-49** (R855, *comprobado por código*):
  sin exóticos quirales ni sextetes, 0 cargas fraccionarias libres, k_Y = 10/3, un 24 físico con
  el término FI cancelable, Yukawa del top y del down permitidos.
* **P50a es el más limpio**: tiene la mitad de materia vectorial que P47. En el criterio (e) gana
  a P47.
* **Ninguno mejora la unificación sin supersimetría** (R856, *comprobado por código* con el modelo
  de masas de core-49). Con las masas atadas al vacío, el mejor punto falla por un 23 % (P50a) y un
  18 % (P50b), frente al 17 % de P47. Con supersimetría los tres ajustan al 0,13 %. La vía del
  doblete de quarks vectorial ligero (Q a 1 TeV, 3,4 %) está igual de disponible en los tres, y
  está igual de ajustada. **No hay unificación sin supersimetría sin un Q ligero ajustado.**
* **Por qué core-47 no los vio:** los dos nuevos necesitan a la vez la línea de orden 3 (plano 2)
  y una línea espinorial de orden 2 (plano 3). core-47 solo combinó la línea de orden 3 con líneas
  de orden 2 enteras (etapas w3w2 y w3w2b), y la espinorial con una entera (w2sw2), pero nunca las
  tres juntas.

**Qué es exhaustivo y qué no:**

* **Exhaustivo:** la clasificación de los desplazamientos V (75 clases, R850) y, sobre todas las
  clases con diagonal, todas las líneas de Wilson del ansatz de core-47 con los conjuntos de valores
  de la tabla del §3 (R852, R853).
* **No exhaustivo:** líneas de Wilson que no sean constantes en los dos bloques de la diagonal;
  otros representantes del valor en la diagonal (por ejemplo 2/3 en vez de 1/3); el valor 1 en las
  coordenadas libres de la línea de orden 3; otras redes de Z6-II (G₂ × SU(3) × SU(2)², etc.); y
  otros mecanismos de SU(5) de nivel 2 que no sean la diagonal de dos bloques.

**Confianza:** alta en los espectros y en que P50a y P50b son distintos de P47 (código exacto,
anomalías nulas en los 7379 modelos, universalidad de Green–Schwarz y doble cálculo del índice del
Modelo Estándar en los dos nuevos). Media en «exactamente tres» (vale solo dentro del ansatz).
Media en los Yukawas (reglas de selección, sin coeficientes). Baja en los acoplamientos (un lazo,
coeficientes O(1)).

## 1. La etapa w3w2b de core-47, terminada (R851)

core-47 dejó parada la etapa `w3w2b`: los modelos de orden 3 (del 2.º al 4.º miembro de cada clase)
con dos líneas enteras de orden 2. Se ha rehecho la etapa w3 (709 modelos) y se ha corrido w3w2b
entera con `scripts/core47_scan.py`, 2 procesos, unos 6 minutos:

* 565 modelos con invariancia modular, todos sin anomalías no abelianas y con n(15) = 0;
* familias netas: 0, ±1, ±2, ±4, ±6 y −8;
* **ningún modelo con ±3**.

Esto cierra el hueco que dejaba la muestra de R825. Pero la muestra estaba sesgada por otra razón
(§3): nunca juntaba la línea de orden 3 con una espinorial.

## 2. Todos los desplazamientos V, sin muestrear (R850)

**El problema.** Un desplazamiento de Z6-II en Spin(32)/Z2 es un vector V de 16 componentes con
6V en la red Λ = D16 ∪ (D16 + s), donde s = (½)¹⁶, y con la condición de nivel 6(V² − v²) par, con
v = (1, 2, −3)/6. Dos V dan el mismo modelo si se pasa de uno a otro:

* permutando coordenadas;
* cambiando el signo de un **número par** de coordenadas (el grupo de Weyl de D16);
* sumando un vector de Λ.

**El invariante.** En unidades de 1/d (d = 6 si 6V ∈ D16, d = 12 si 6V ∈ D16 + s), cada coordenada
a_i se puede llevar a un residuo r_i entre 0 y d/2 con dos tipos de movimiento: el cambio de signo F
y la traslación T por d (sumar 1 a la coordenada). Weyl y D16 solo mueven **por parejas**, así que
la clase queda fijada por:

* el multiconjunto de residuos r_i;
* la paridad del número de movimientos F y la del número de movimientos T.

Hay dos excepciones: una coordenada con r = 0 libera la paridad de F (cambiarle el signo no hace
nada), y una con r = d/2 libera la suma de las dos (allí F y T coinciden). La traslación por el
espinor s se trata aparte, tomando el mínimo de la forma canónica de V y de V + s. La invariancia
se comprueba con palabras aleatorias del grupo (prueba `test_r850`).

**El resultado** (*comprobado por código*):

* **75 clases**: 51 con 6V ∈ D16 y 24 con 6V ∈ D16 + s;
* los 56 desplazamientos de core-47 son en realidad **17 clases** (había repeticiones);
* **20 clases** tienen dos bloques unitarios de tamaño ≥ 5 (22 parejas de bloques), y **10** de
  ellas tienen el par de vevs bifundamental de la diagonal;
* sin líneas de Wilson, **todas** las diagonales tienen n(15) = −1, como decía el lema de R825, y
  ninguna da tres familias.

## 3. El barrido completo dentro del ansatz (R852, R853)

**El ansatz** es el de core-47: cada línea vale w por los signos de los bloques en las 10
coordenadas de la diagonal (así no rompe las dos SU(5) ni el par de vevs) y es libre en las demás
coordenadas, agrupadas por su valor de V.

**Los valores:**

| línea | plano | valor en la diagonal | valores libres |
|---|---|---|---|
| W, orden 3 | 2 | 1/3 | 0, ±1/3, ±2/3 |
| W₅ o W₆ espinorial, orden 2 | 3 | 1/4 | ±1/4, ±3/4 |
| W₅ o W₆ entera, orden 2 | 3 | 0 o 1/2 | −1/2, 0, 1/2, 1 |

**Las estructuras.** Por R825, hacen falta dos cosas a la vez:

* un número impar de familias exige **dos líneas de orden 2** que separen los 4 puntos fijos del
  plano 3;
* n(15) = 0 exige **una línea con 2w ∉ ℤ** en la diagonal: W de orden 3, o una espinorial.

Así que hay cuatro estructuras posibles, y se han recorrido **todas**, con **todas** las bases (sin
tope por clase y sin muestreo):

| etapa | estructura | modelos | con 3 familias | espectro |
|---|---|---|---|---|
| shifts | sin líneas | 20 | 0 | — |
| w3 | W | 281 | 0 | — |
| w2s | W₅ espinorial | 118 | 0 | — |
| w2sw2full | W₅ espinorial + W₆ entera | 945 | **34** | P47 |
| w2s2s | dos espinoriales | 374 | **12** | P47 |
| w3w2full | W + dos enteras | 1613 | 0 | — |
| w3w2s | W + W₅ espinorial + W₆ entera | 203 | **4** | 3 × P50a, 1 × P50b |
| w3w2s2s | W + dos espinoriales | 28 | **1** | P50a |
| core-47 w3w2b | W + dos enteras | 565 | 0 | — |

**Bloques más generales (R853).** Además de los dos bloques unitarios del propio V, se han probado
otras 58 parejas de bloques:

* un bloque de 5 dentro de un factor SO de V, que se vuelve unitario con una línea de 2w ∉ ℤ;
* dos bloques de 5 dentro de una misma clase de tamaño ≥ 10, separados por las líneas.

De esas 58, 9 tienen el par de vevs. Las mismas siete etapas dan 297, 170, 1105, 472, 1058, 114 y 16
modelos. Solo hay tres familias en W + W₅ espinorial + W₆ entera: **2 modelos, los dos P50a**.

**Las validaciones:**

* los **7379 modelos** tienen invariancia modular y ninguna anomalía no abeliana;
* con líneas de orden 2 enteras solamente (con W o sin W), nunca salen tres familias;
* P47 reaparece solo, con la misma huella que en core-49.

## 4. ¿Cuántos modelos distintos? (R854)

**La prueba.** Se usa la huella de core-49: los multipletes sector a sector, con los osciladores,
los movimientos derechos, la parte abeliana y su producto con la dirección anómala. Si dos huellas
son distintas, los espectros sin masa son distintos, así que es una prueba segura de «modelo
nuevo». core-49 suponía que el grupo oculto era SU(3); aquí la dimensión del irrep oculto se saca
de la fórmula de Weyl para cualquier grupo simplemente enlazado. En P47 da exactamente la huella de
core-49 (prueba `test_r854_live_p47_hit_and_generic_fingerprint`).

**El resultado** (*comprobado por código*). De los 53 modelos de tres familias:

* **46 son P47.** Todos caen además en la misma clase de columnas de la red (la prueba de core-49,
  ampliada con la línea de orden 3), que es la de P47.
* **6 son P50a.** Tienen la misma huella pero caen en tres clases de columnas: el mismo espectro,
  sin la equivalencia de red demostrada.
* **1 es P50b.**

**Representante de P50a:**

* V = (1, 0, 1/6⁶, 1/3⁸);
* W = (−1/3, 0, 1/3⁵, −1/3⁶, 2/3³);
* W₅ = (3/4, −3/4, 1/4⁵, −3/4, −1/4⁵, −3/4, −1/4²);
* W₆ = (−1/2, 0, 1/2⁵, −1/2⁶, 1³).

**P50b** tiene los mismos V, W y W₆, y W₅ = (3/4, 1/4⁶, −3/4, −1/4⁵, −3/4, −3/4, 1/4).

## 5. Los criterios de core-49 en P50a y P50b (R855)

| criterio | P50a | P50b | P47 (core-49) |
|---|---|---|---|
| (a) familias del Modelo Estándar | exactamente 3 × (Q, u^c, e^c, d^c, L) | igual | igual |
| (a) exóticos quirales, sextetes, 15 + 1̄5 | ninguno | ninguno | ninguno |
| (b) pesos fraccionarios / libres | 138 de 276 / **0** | 198 de 360 / **0** | 234 de 416 / 0 |
| (b) k_Y | 10/3 (cuantizado, suelo) | 10/3 | 10/3 |
| (c) 24 y FI | dos 24, uno físico; FI cancelable en SU(5)₂ y en el Modelo Estándar | igual | igual |
| (d) top θθθ⁴ / θ³θ³U2 | 30 / 15 | 45 / 15 | 405 / 15 |
| (d) down θθ²θ³ | 40 | 40 | 360 |
| (e) pares vectoriales | 10 (5 + 5̄), 1 (10 + 1̄0) | 17 (5 + 5̄), 2 (10 + 1̄0) | 20, 3 |
| (e) dimensión vectorial | **144** | 234 | 284 |
| masas cúbicas de los 5 + 5̄ | 7 de 10 | 13 de 17 | 11 de 20 |
| masas cúbicas de los 10 + 1̄0 | 0 | 0 | 0 |
| grupo oculto | SU(2), 4 dobletes (singletes de SU(5)₂) | SU(3), 3 + 3 | SU(3), 3 + 3 |

Los Yukawas y las masas son reglas de selección, igual que en core-49: no hay coeficientes.

**Validaciones de los dos nuevos:**

* **universalidad de Green–Schwarz:** la anomalía mixta de T dividida por la dimensión vale 50/3
  en cada factor, y las trazas de los otros U(1) son menores que 2 · 10⁻¹⁴;
* **índice del Modelo Estándar** calculado de dos formas, desde los pesos y desde la ramificación
  de SU(5)₂: coinciden.

## 6. Unificación (R856)

Se usa el modelo de masas atadas al vacío de core-49 (R845):

* los módulos v₃ y v₂ del par bifundamental fijan todas las masas;
* los operadores son los de orden más bajo, con coeficientes O(1);
* los números de pares son los de cada modelo: pares 5 + 5̄ cúbicos y cuárticos, y pares
  10 + 1̄0.

La función es `core_fifty.tied_scan`, que con los números de P47 reproduce el 17,1 % de core-49.

| modelo | sin supersimetría (mejor dev) | sin²θ_W, α_s | con supersimetría |
|---|---|---|---|
| P47 | 17,1 % | 0,192, 0,137 | 0,13 % |
| P50a | 23,2 % | 0,184, 0,145 | 0,13 % |
| P50b | 18,0 % | 0,190, 0,138 | 0,13 % |

**Por qué no ayuda tener menos materia** (*argumento físico*). Sin supersimetría, lo que falla es
que hacen falta fragmentos coloreados ligeros que no vienen en multipletes enteros (R844). Con
menos pares hay **menos** fragmentos que ajustar, no más.

**La vía de un solo Q ligero** (3,4 %, R844) usa solo un doblete de quarks vectorial de un
10 + 1̄0. Está en los tres modelos y pide el mismo ajuste fino.

**Respuesta llana a la pregunta (4):**

* **sí** hay modelos nuevos, y P50a supera a P47 en contenido vectorial;
* **ninguno** da unificación sin supersimetría sin un Q ligero ajustado.

## 7. Siguiente paso

1. **P50a como candidato principal de la familia.** Repetirle lo que core-48 hace con P47:
   * masas a orden alto de los 10 pares 5 + 5̄ y del par 10 + 1̄0;
   * planitud F;
   * dobletes de Higgs;
   * coeficientes del Yukawa.

   Tiene menos campos, así que debería costar menos.
2. **Cerrar los huecos del ansatz:**
   * el valor 1 libre en la línea de orden 3;
   * el valor 2/3 en la diagonal;
   * líneas que no sean constantes en los bloques.

   Son baratos con `scripts/core50_scan.py`, ampliando los conjuntos de valores.
3. Demostrar la equivalencia de red de las tres clases de columnas de P50a, o encontrar el
   automorfismo explícito.

Los datos crudos están en `local/core50/` (no se suben al repositorio). Se rehacen con:

```
python scripts/core47_scan.py w3 local/core50/w3.jsonl 2
python scripts/core47_scan.py w3w2b local/core50/w3w2b.jsonl 2
for s in shifts w3 w2s w2sw2full w2s2s w3w2full w3w2s w3w2s2s g_w3 g_w2s g_w2sw2full g_w2s2s g_w3w2full g_w3w2s g_w3w2s2s
do python scripts/core50_scan.py $s local/core50/c50 1; done
python scripts/core50_analyze.py local/core50/c50 local/core50/w3w2b.jsonl 2
```

En total son unas 2 horas de reloj, con 1–2 procesos.

## Referencias

* G. Aldazabal, A. Font, L. E. Ibáñez, A. M. Uranga, *Building GUTs from strings*,
  hep-th/9508033 (el punto de partida de core-46/47).
* Las fases con líneas de Wilson y las condiciones de invariancia modular son las de core-47 (§5);
  esta sesión no ha vuelto a leer hep-th/0702176.
