# R325–R331 · Otra copia 1: color y débil separados en ⟨g³⟩, k_Y = 5/3 posible, y un obstáculo de signo en los umbrales

Registros R325 a R331. Siguen la línea de Astra (#130) mientras Astra está desconectada
(dirección del propietario, 15 de diciembre de 2026). Autor `opus-5.5-high`, 16 de diciembre de
2026. Continúa [astra-line14.md](astra-line14.md) (R245–R248), [astra-line13.md](astra-line13.md)
(R240–R242) y [astra-line12.md](astra-line12.md) (R230–R235). Issues: #398 (R325), #399
(R326), #400 (R327), #401 (R328), #402 (R329), #403 (R330), #404 (R331).

A mitad de la sesión el agente padre cambió el objetivo, a petición del propietario y siguiendo
un consejo de Astra. Antes de ampliar el barrido había que buscar un **obstáculo estructural** a
la unificación. La pregunta concreta era:

* ¿obliga «color y débil separados en ⟨g³⟩» a k_Y > 5/3?
* ¿o bien saturar k_Y = 5/3 obliga a la estructura unificada que hace universales los umbrales
  del plano 3?

R325–R328 son el barrido original. R329–R331 responden a la pregunta nueva.

Código:

* `scripts/astra_line15_scan.py`:
  * clasifica los 139 puntos de Kac de E6 para la copia 1;
  * comprueba el ajuste de niveles con la copia 1 variable;
  * barre los pares;
  * enumera las hipercargas «unificadas» de la copia 1 (R329).
* `scripts/astra_line15_stage2.py`: búsqueda de hipercarga, b′ de los dos planos y cribado.
* `scripts/astra_line15_bprime.py`: b′ de color y débil en los desplazamientos SU(3)³.
* `scripts/astra_line15_kmin.py`: el mínimo racional de k_Y de cada embebimiento (R330).
* `strings4d.string_thresholds`:
  * lee la escala de pesos `three_family_point.SCALE` en vez de un 6 fijo;
  * gana `plane_betas`, que calcula sólo los once sectores N = 2, el doble de rápido.

Tests: `tests/test_astra_line15.py` (12 tests, unos 3 min). Datos:

* `tests/data/astra_line15.json`: el barrido por desplazamiento y los 31 registros de la etapa 2;
* `tests/data/astra_line15_kmin.json`: los 43 análisis de k_min y la muestra de b′.

## Resumen en una línea

* **R325 (numérico, exacto):** de los 139 puntos de Kac de E6, sólo **9** dejan en la copia 1 un
  SU(3) y un SU(2) en factores distintos de ⟨g³⟩. En los 9, ⟨g³⟩ deja SU(6) × SU(2) en la copia
  1, con el color en el SU(6) y el débil en el SU(2). ⟨g²⟩ deja dos patrones:
  * en 6 de ellos, SU(5) × SU(2) con color y débil **juntos** en el SU(5);
  * en 3 de ellos, SU(3)³ con color y débil **separados**.

  Seis de los nueve no están en la red de raíces de E6. Por eso los momentos tienen
  denominador 18 y el código necesitaba una escala de pesos 18 en vez de 6.
* **R326 (numérico, barrido acotado):** recorrimos todos los puntos con y₀ = 0 de los 9
  desplazamientos: 3030 puntos con ajuste de niveles. Hay **660 pares separados con
  exactamente tres familias**, en 636 puntos.
* **R327 (numérico, etapa 2 parcial):** se buscó la hipercarga en los 31 primeros pares. 6
  admiten una hipercarga exacta del Modelo Estándar, siempre rompiendo un factor oculto. Los
  valores de k_Y son 19/9, 8/3 y **5/3**. El de 5/3 está en el punto
  s₁ = 100100, y₀ = 0, s₂ = 000013, s₃ = 001003.
* **R328 (numérico):** en el plano 2, b′₃ − b′₂ < 0 (−8 o −24) en **todas** las muestras: 37
  pares. Es el signo malo. En el plano 3, b′₃ = b′₂ en todas, también en los desplazamientos
  SU(3)³ (18 muestras, siempre 15 = 15), donde el color y el débil no comparten factor.
* **R329 (exacto, racional):** en la copia 1 sola, las hipercargas que dan a un 27 de E6 una
  familia completa del Modelo Estándar tienen **siempre k_Y = 5/3**, en los 9 desplazamientos, y
  están dentro del SU(6) de ⟨g³⟩ que contiene al color. Separar el color y el débil en ⟨g³⟩
  **no** obliga, por teoría de grupos, a k_Y > 5/3.
* **R330 (numérico, exacto):** el mínimo racional k_min (la fórmula del propietario) se calculó
  en 43 embebimientos: P2, los 36 pares de R247 y 6 de esta línea.
  * Nunca baja de 5/3.
  * Coincide con el k_Y encontrado en 38 de los 43.
  * Romper factores ocultos no lo baja nunca.
  * En **ninguno** de los 43 puede la hipercarga vivir sólo en la copia 1.
  * Los dos k_Y = 5/3 (P2 y el nuevo) reparten k_Y entre tres copias igual:
    0 + 1/3 + 2/3 + 2/3. **No son unificaciones de GUT**: el 5/3 sale de mezclar tres E6.
* **R331 (exacto dentro de la forma Δ = Σ b′X; es un argumento físico):** supongamos que la
  hipercarga y el color comparten factor en ⟨g³⟩ y que el color y el débil lo comparten en
  ⟨g²⟩. Entonces el plano 2 se cancela en x + y, y queda x + y = (b′₂ − b′_Y)⁽³⁾ X₃ / 4π. Los
  datos piden x + y = 4,97 > 0. Si además la hipercarga está en ese factor de ⟨g²⟩, el lado
  derecho es 0: **imposible para cualquier valor de los umbrales**. El candidato k_Y = 5/3
  necesita X₂ = −2,7 y X₃ = −7,7, los dos negativos.

## Las ideas, desde lo básico

**Qué es la copia 1 y qué se cambia.** El modelo es la red de Niemeier N(E6⁴), con cuatro copias
de E6 numeradas de 0 a 3 ([niemeier-e6-z6ii.md](niemeier-e6-z6ii.md)). Lleva un desplazamiento V
en el lado izquierdo y un giro Z6 en el derecho.

V se fija copia a copia con **etiquetas de Kac**. Son seis enteros s₁ … s₆, uno por nodo del
diagrama de Dynkin de E6, con la condición

  1·s₁ + 2·s₂ + 2·s₃ + 3·s₄ + 2·s₅ + 1·s₆ ≤ 6.

Los coeficientes 1, 2, 2, 3, 2, 1 son las «marcas» de E6: los coeficientes de la raíz más alta.
El desplazamiento es V = (s₁ω₁ + … + s₆ω₆)/6, con ωᵢ los pesos fundamentales. Como 6·V cae en
la red de pesos, V tiene orden que divide a 6. Sólo intervienen los primos 2 y 3. Hay 139
puntos así.

Hasta ahora la copia 1 (la «visible») llevaba siempre el mismo V. En coordenadas de raíces era
000123, y en etiquetas de Dynkin (0, 6, 0, −4, 0, 3), que no es un punto de Kac. R245 vio el
problema: con ese V, el color y los dos SU(2) visibles caen siempre en un mismo SO(10) de ⟨g³⟩.
Aquí la copia 1 recorre los 139 puntos de Kac, como ya hacían las copias 2 y 3.

**Qué son ⟨g³⟩ y ⟨g²⟩.** El orbifold es de orden 6. Sus elementos g³ (orden 2) y g² (orden 3)
dejan fijo un plano interno cada uno: el plano 2 y el plano 3. Ahí la teoría tiene N = 2
supersimetrías y produce los **umbrales de cuerda**, unas correcciones Δ_a a las tres constantes
de acoplamiento (R230).

* Los bosones gauge de ⟨g³⟩ son las raíces α con 3·V·α entero.
* Los de ⟨g²⟩ son las raíces con 2·V·α entero.
* La pieza de Δ_a que viene del plano i es proporcional a b′_a⁽ⁱ⁾: el coeficiente beta de la
  teoría N = 2 de ese plano, con a = Y, 2 (débil) o 3 (color).

Si dos grupos están en el mismo factor simple de esa teoría, reciben el mismo b′, y el plano no
puede separarlos.

**Qué hace falta (R241, R248).** La fórmula a un lazo es

  α_a⁻¹(M_Z) = k_a·α_cuerda⁻¹ + (b_a/2π)·ln(M_cuerda/M_Z) + Δ_a/4π.

* b_a es el coeficiente de la evolución: cuántas partículas sienten la fuerza a.
* k_a es el nivel: 1 para SU(3) y SU(2), y k_Y para la hipercarga.

Con el contenido del MSSM, M_SUSY = 1 TeV y los valores medidos (sin²θ_W = 0,2312,
α_s = 0,118), con k_Y = 5/3 hacen falta

  x = (Δ₂ − Δ_Y)/4π = +3,24 e y = (Δ₃ − Δ₂)/4π = +1,73.

Las dos son positivas: x + y = 4,97.

**Qué es k_Y y su mínimo.** La hipercarga es una dirección y del subálgebra de Cartan (la parte
diagonal del grupo gauge). Su normalización en la cuerda es k_Y = 2·y·y, en la métrica donde
las raíces miden 2. Por ejemplo, la hipercarga de la GUT SU(5) estándar da 2·y·y = 5/3.

El propietario propuso escribir y en una base u₁, …, u_n de las corrientes abelianas que
sobreviven, con matriz de Gram G. Sea Q la matriz de cargas de los estados que hacen de
partículas observadas, de modo que hay que imponer Q·c = q_SM. Entonces el mínimo continuo es

  k_min = 2·q_SMᵀ (Q G⁻¹ Qᵀ)⁺ q_SM,

donde ⁺ es la pseudoinversa. Es la solución de mínima norma de un sistema lineal. Ejemplo de una
dimensión: si sólo hubiera un electrón de momento p y hubiera que imponer p·y = 1, el mínimo
sería y = p/|p|² y daría k = 2/|p|².

## R325 · Los nueve desplazamientos que separan el color y el débil (numérico, exacto)

Para cada punto de Kac s₁ calculamos tres álgebras de la copia 1: la de V₁ (N = 1), la de 3V₁
(⟨g³⟩, plano 2) y la de 2V₁ (⟨g²⟩, plano 3). Sólo en 9 de los 139 hay un SU(3) y un SU(2) del
álgebra N = 1 en factores **distintos** de ⟨g³⟩ (`test_copy1_split_classification`).

| s₁ | N = 1 en la copia 1 | ⟨g³⟩ | ⟨g²⟩ |
|---|---|---|---|
| 000100, 000103, 300100 | SU(3)² × SU(2) × U(1) | SU(6) × SU(2) | SU(3)³ |
| 000101, 000102, 100100, 100102, 200100, 200101 | SU(3) × SU(2)² × U(1)² | SU(6) × SU(2) | SU(5) × SU(2) |

* En los 9 el color está en el SU(6) y el débil es el SU(2) suelto.
* Es lo que pasa en E6 ⊃ SU(6) × SU(2) con SU(6) ⊃ SU(3)_color × SU(3)_R: el SU(2) débil queda
  fuera del SU(6).

**Ajuste de niveles.** Generalizamos la prueba de R112 (6V en la red invariante y a·g₁·a
múltiplo de 12) a una copia 1 cualquiera. Con el V viejo reproduce los 16172 puntos (389 con
y₀ = 0). Con los nuevos da (`test_level_matched_census`):

* 15956 puntos (362 con y₀ = 0) para los tres desplazamientos en la red de raíces;
* 13392 (324) para los otros seis.

**Una corrección técnica.** Seis de los nueve tienen s₁ − s₃ + s₅ − s₆ no divisible por 3. Están
fuera de la red de raíces de E6, y los momentos de los estados tienen denominador 18. El código
guardaba los pesos como 6p enteros. Ahora la escala es un parámetro: 18 en estos scripts, 6 por
defecto. Comprobamos el espectro rápido de R114 contra el lento en un punto fuera de la red de
raíces: coinciden (`test_fast_spectrum_outside_root_lattice`).

## R326 · 660 pares separados con tres familias (numérico, barrido acotado)

`astra_line15_scan.py scan` recorre, por turnos entre los 9 desplazamientos, **todos** los
puntos con y₀ = 0: 3030 puntos, a 1,1 s el punto. En cada punto cuenta, como en R246, los (3,2)
netos de cada par (SU(3) de la copia 1, SU(2) de la copia 1) separado en ⟨g³⟩.

* 660 pares con exactamente 3 familias, en 636 puntos (`test_scan_summary`).
* Por desplazamiento son 100 pares en cada uno de los tres de la red de raíces y 60 en cada uno
  de los otros seis. Los números se repiten en grupos: los desplazamientos parecen
  emparejarse por simetrías.
* La cuenta |neta| de todos los pares separados va de 0 a 12. El 3 aparece 660 veces.

Quedan sin barrer unos 120 000 puntos con la copia 0 desplazada.

## R327 · Hipercargas: 19/9, 8/3 y una con 5/3 (numérico, parcial)

La búsqueda por etapas de R115/R247 es completa: primero los dobletes de quarks Q, luego los
tripletes D, luego L y E. Se hizo así:

* primero con todos los demás factores sin romper;
* luego rompiendo cada otro factor por turno.

La etapa 2 tarda de 1 a 4 min por par, así que se paró tras 31 pares.

* Con todo sin romper no hay **ninguna** solución. Falla en la etapa D, como en R247: los
  tripletes de color llegan en bloques que no pueden repartirse en u^c, d^c y pares vectoriales.
* Rompiendo un factor oculto (de la copia 3) hay solución en 6 pares:
  * k_Y = 19/9 ≈ 2,11 en tres pares (12 soluciones cada uno);
  * k_Y = 8/3 en dos pares, ambos en desplazamientos SU(3)³;
  * **k_Y = 5/3 en uno**: el punto 100100 / 0000 / 000013 / 001003, con 4 soluciones que
    sólo difieren en la parte de la copia 3.
* En ningún caso basta romper el otro SU(2) de la copia 1, que sería la vía «izquierda-derecha».

Las tres familias son exactas, más pares vectoriales y estados de carga fraccionaria. Siguiendo
la regla de mente abierta, esos estados quedan como preguntas abiertas.

## R328 · Los b′: el plano 2 separa, pero con el signo malo (numérico)

Con `plane_betas` calculamos los b′ exactos del color y del débil en los dos planos. Coinciden
con el cálculo de los 35 sectores en el punto de prueba. Las muestras son 24 pares de la etapa 2
y 18 pares de los desplazamientos SU(3)³ (`astra_line15_bprime.py`; 5 ya estaban en la etapa 2): 37 pares distintos.

| ⟨g²⟩ | muestras | plano 2: (b′₂, b′₃) | plano 3: (b′₂, b′₃) |
|---|---|---|---|
| SU(5) × SU(2) | 19 | (12, 4) o (28, 4) | (9, 9) |
| SU(3)³ | 18 | (12, 4) o (28, 4) | (15, 15) |

* **Plano 2:** el color y el débil están separados, y b′₃ − b′₂ = −8 o −24. Pero R248 vio que
  hace falta **+**. Un argumento físico de por qué: en N = 2, b′ = −2·C(G) + Σ T(hipers). El
  color vive en el SU(6), cuyo término de vector es −2·6 = −12. El débil vive en un SU(2), con
  −2·2 = −4. Sólo los hipermultipletes no torcidos de la copia 1, en la representación (20,2),
  dan ya −12 + 6 = −6 al SU(6) y −4 + 10 = +6 al SU(2).
* **Plano 3, patrón SU(5):** el color y el débil comparten factor, así que b′₃ = b′₂ es
  obligatorio.
* **Plano 3, patrón SU(3)³:** no comparten factor, pero en las 18 muestras sale igual (15 = 15).
  Parece venir de la simetría Z3 que permuta los tres SU(3) de la trinificación. No está
  demostrado: es una idea por comprobar.

Para el candidato k_Y = 5/3, los b′ en orden (Y, SU(2), SU(3)) son:

* plano 2: (4, 12, 4);
* plano 3: (17,1, 9, 9).

Sin umbrales predice sin²θ_W = 0,2155 y α_s = 0,21. El ajuste geométrico de R248 pide
X₂ = −2,71 y X₃ = −7,70: **negativos**.

## R329 · En la copia 1 sola, toda familia en un 27 tiene k_Y = 5/3 (exacto)

Pregunta de teoría de grupos: ¿cuánto cuesta una hipercarga que viva sólo en la copia 1, sea
perpendicular al color y al débil, y dé a un 27 de E6 una familia completa? Esa familia son
Q con Y = 1/6, u^c con −2/3, d^c con 1/3, L con −1/2 y e^c con 1. Los otros 12 estados del 27
quedan libres.

`unified_hypercharges` resuelve las ecuaciones lineales exactas para cada par separado
(`test_unified_copy1_hypercharges_are_five_thirds`):

* las soluciones existen en los 9 desplazamientos, y **todas tienen k_Y = 5/3**;
* todas están dentro del SU(6) de ⟨g³⟩ que contiene al color, así que en el plano 2 sale
  b′_Y = b′₃;
* en los seis SU(5) × SU(2), una de las dos soluciones está además dentro del SU(5) de ⟨g²⟩. Es
  la hipercarga de tipo Georgi–Glashow, y conmuta con el otro SU(2) de la copia 1. La otra
  solución lo rompe;
* en los tres SU(3)³ ninguna está dentro del factor de ⟨g²⟩ del color, y todas rompen el otro
  SU(3).

**Respuesta a la primera pregunta: no.** Separar el color y el débil en ⟨g³⟩ es compatible, por
teoría de grupos, con k_Y = 5/3 (el embebimiento estándar de E6 ⊃ SU(6) × SU(2)). R327 lo
confirma con un espectro real: un k_Y = 5/3 exacto con separación en ⟨g³⟩.

## R330 · El 5/3 de estos modelos es una mezcla, no una GUT (numérico, exacto)

Tomamos los 43 embebimientos con hipercarga exacta: P2 (R116), los 36 pares de R247 y 6 de
esta línea. Para cada uno, `astra_line15_kmin.py` construye:

* las corrientes abelianas U que sobreviven y su matriz de Gram G;
* la matriz Q de los estados identificados con partículas observadas: los de valor de Y igual al
  del Modelo Estándar para su clase;
* una fila más que pide Y ⟂ U(1) anómalo, para que la hipercarga no tenga masa de Stückelberg.

Después calcula k_min exacto en tres variantes:

* (a) con los factores que la solución deja sin romper;
* (b) con todos los factores ocultos rotos, que es la mezcla máxima con las corrientes ocultas;
* (c) con y restringido a la copia 1.

Resultados (`test_kmin_summary`, `test_five_thirds_is_mixed_not_unified`):

* (a) = (b) en los 43: dejar que se rompan factores ocultos no baja nunca el mínimo.
* k_Y = k_min en 38. En los otros 5 la solución de verdad cuesta más que el mínimo racional:
  * 2 frente a 11/6 (dos pares de R247);
  * 19/9 frente a 49/24 (tres de esta línea).

  Ahí el obstáculo no está en la red, sino en los estados exóticos: los tripletes y dobletes
  que deben formar pares vectoriales.
* **El menor k_min es 5/3**, y sólo lo alcanzan P2 y el candidato nuevo.
* (c) es **imposible en los 43**: las cargas observadas no salen de ninguna hipercarga de la
  copia 1 sola. Los estados visibles vienen de sectores torcidos, cuyo momento en la copia 1
  está desplazado (λ + kV₁). La mezcla con las copias ocultas es obligatoria.
* Reparto de k_Y por copias, 2|y_c|² para c = 0, 1, 2, 3:
  * P2 y el nuevo 5/3: (0, 1/3, 2/3, 2/3);
  * los 19/9: (0, 1/3, 0, 16/9);
  * los 8/3 de esta línea: (0, 1/3, 2/3, 5/3).

  La copia 1 aporta sólo 1/3 en todos los modelos de esta línea.
* Cuantización: hay estados de carga eléctrica fraccionaria en 34 de los 43.

**Respuesta a la segunda pregunta: tampoco.** Saturar 5/3 no obliga a la estructura unificada.
Los dos 5/3 conocidos están repartidos entre tres E6.

* P2 tiene el color y el débil en el SO(10) de ⟨g³⟩ (R245).
* El nuevo los tiene separados en ⟨g³⟩, pero juntos en el SU(5) de ⟨g²⟩. Su Y no está dentro
  de ese SU(5): b′_Y⁽³⁾ = 17,1 ≠ 9.

## R331 · El obstáculo de signo (exacto, dentro de la forma Δ_a = Σ b′_a X; argumento físico)

Escribimos los umbrales como en la referencia geométrica de R233: Δ_a = b′_a⁽²⁾X₂ + b′_a⁽³⁾X₃,
más una constante igual para las tres. Tomamos un embebimiento con dos propiedades:

* (i) b′_Y⁽²⁾ = b′₃⁽²⁾: la hipercarga y el color en el mismo factor de ⟨g³⟩, o con el mismo b′;
* (ii) b′₃⁽³⁾ = b′₂⁽³⁾: el color y el débil en el mismo factor de ⟨g²⟩, o con el mismo b′.

Entonces

  4π·y = (b′₃ − b′₂)⁽²⁾X₂ y 4π·x = (b′₂ − b′₃)⁽²⁾X₂ + (b′₂ − b′_Y)⁽³⁾X₃,

y sumando: **4π(x + y) = (b′₂ − b′_Y)⁽³⁾X₃**. El plano 2 desaparece de x + y.

* Si la hipercarga también está en el factor de ⟨g²⟩ del color (el caso Georgi–Glashow de
  R329), el lado derecho es 0. Pero los datos piden x + y = 4,97. **Es imposible para
  cualquier X₂, X₃**, positivos o negativos.
* En el candidato k_Y = 5/3 se cumplen (i) y (ii) (`test_threshold_structure_obstruction`):
  * (b′₂ − b′_Y)⁽³⁾ = 9 − 17,1 < 0, así que hace falta X₃ < 0;
  * (b′₃ − b′₂)⁽²⁾ = −8, así que y > 0 pide X₂ < 0.
* En las 37 muestras de R328, (ii) se cumple siempre y (b′₃ − b′₂)⁽²⁾ < 0 siempre. Con X₂ > 0,
  y sale con el signo malo en toda la clase muestreada.

**Estado.** El álgebra es exacta. Que los umbrales tengan la forma Δ = Σ b′X, con X > 0, es la
referencia geométrica de R233. Aquí no hay módulos T, y las constantes de verdad de la red
rígida no están calculadas. Por tanto R331 es un **argumento físico**: dice qué signo haría
falta, no lo que valen los umbrales.

## Qué significa para el objetivo

* La pregunta del propietario tiene respuesta negativa en sus dos formas:
  * separar el color y el débil en ⟨g³⟩ no fuerza k_Y > 5/3 (R327, R329);
  * k_Y = 5/3 no fuerza una GUT (R330).
* El 5/3 de P2, que parecía «de GUT», es en realidad una mezcla de tres E6, y el nuevo también.
* El obstáculo de verdad que aparece es de **signo**, y no de normalización:
  * en los nueve desplazamientos que separan, el plano 3 no separa el color del débil (siempre
    en el patrón SU(5); en todas las muestras del patrón SU(3)³);
  * el plano 2 los separa, pero empuja a α_s en la dirección contraria a la que pide el
    experimento.
* Ningún candidato escapa a la vez de k_Y > 5/3 y de los umbrales universales con el signo
  bueno.
* No se toca la consistencia: anomalías, quiralidad e invariancia modular están bien. Los
  exóticos de carga fraccionaria son preguntas abiertas.

## Siguiente paso

1. **Demostrar** que b′₃⁽³⁾ = b′₂⁽³⁾ en los desplazamientos SU(3)³: probar que la simetría Z3
   de la trinificación es una simetría de los sectores ⟨g²⟩. Si fuera falsa en algún punto,
   ese punto sería el primer candidato con el plano 3 no universal.
2. Calcular la constante de la red rígida del plano 2 (como R235) en el candidato k_Y = 5/3.
   Es lo único que podría cambiar el signo de R331.
3. Probar o refutar que «la hipercarga nunca vive sólo en la copia 1» para toda la
   construcción, con un argumento sobre el momento desplazado λ + kV₁ de los sectores torcidos.
4. Terminar la etapa 2: faltan 629 pares. Barrer la copia 0 desplazada (unos 120 000 puntos)
   sólo si (1) o (2) dejan una puerta abierta.

## Límites

* Barrido: los 3030 puntos con y₀ = 0 de los 9 desplazamientos. Ninguno con la copia 0
  desplazada.
* Etapa 2: 31 de los 660 pares. La búsqueda es completa con los factores elegidos sin romper, y
  5 de las búsquedas de un factor roto llegaron al límite de 20000 nudos. Romper dos o más
  factores a la vez no se intentó.
* b′: 37 pares con valores exactos (fases con tolerancia 1e-7).
* k_min se calcula para la identificación «estados con el valor de Y del Modelo Estándar» de
  cada solución encontrada, no para todas las identificaciones posibles.
* Un lazo, MSSM, M_SUSY = 1 TeV. Las constantes de los umbrales no están calculadas.
* Sólo primos 2 y 3.

## Referencias

* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649 (umbrales en orbifolds).
* V. Kaplunovsky, arXiv:hep-th/9205070 (escala de cuerda y umbrales).
* K. R. Dienes, A. E. Faraggi, J. March-Russell, Nucl. Phys. B467 (1996) 44,
  arXiv:hep-th/9510223 (normalizaciones exóticas de la hipercarga).
* V. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., Cambridge 1990, cap. 8 (etiquetas de Kac).
