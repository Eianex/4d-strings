# R1150–R1157 · Frente A-6: el 25/3 no era del modelo B, sino del SU(6) oculto

Registros R1150–R1157 (issue #605). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_a6.py`](../src/strings4d/front_a6.py), que usa el motor exacto de
[`front_a3.py`](../src/strings4d/front_a3.py) y los modelos de [`front_a5.py`](../src/strings4d/front_a5.py).
Pruebas: [`tests/test_front_a6.py`](../tests/test_front_a6.py). Las rápidas tardan unos 2 s; los
espectros completos y las búsquedas exhaustivas necesitan `STRINGS4D_SLOW=1` (unos minutos). Lean:
[`lean/FourDStrings/FrontA6.lean`](../lean/FourDStrings/FrontA6.lean), sin `sorry`. Continúa
[front-a-5.md](front-a-5.md) y responde a su §9.

## La idea en un párrafo

En front-a-5 el modelo B daba exactamente tres familias del Modelo Estándar, pero con un precio
muy alto: k_Y = 25/3. Aquí k_Y es el número que fija cuánto pesa la hipercarga frente a SU(2) a la
escala de la cuerda (sin²θ_W = 1/(1 + k_Y) cuando SU(2) tiene nivel 1). Con 25/3 sale
sin²θ_W = 3/28 ≈ 0,11, lejos del 0,231 medido. Aquella búsqueda no era exhaustiva. Ahora lo es: he
escrito un algoritmo **exacto y completo** que encuentra la hipercarga de norma mínima. El
resultado tiene dos caras. Si la hipercarga respeta el SU(6) oculto del bloque 2, **25/3 es
obligatorio**: no hay ninguna lectura con k_Y menor, ni mezclando Y con los U(1) extra, ni con los
Cartan de SU(3)_F. Pero si la hipercarga rompe ese SU(6) oculto en SU(3) × SU(3) × U(1), **el
mínimo exacto baja a k_Y = 3**, es decir, **sin²θ_W = 1/4 a la escala de la cuerda**, con tres
familias exactas y ningún exótico quiral. Con supersimetría a 2 TeV y unos pocos quarks vectoriales
del propio modelo, ese 3 encaja con los acoplamientos medidos a un lazo; el 25/3 no encaja nunca
con acoplamientos perturbativos. Los 72 estados de carga fraccionaria llevan todos carga de un grupo
oculto que puede confinarlos. Y el modelo B no viene de un elemento 6A: su «3» de familias es un
triplete gauge, no una órbita libre como el τ de front-b-10.

| Registro | Contenido | Confianza |
|---|---|---|
| R1150 | Algoritmo exacto de la hipercarga mínima (ramificación sobre subespacios afines) | comprobado con código; la completitud es un argumento en papel (§2) |
| R1151 | Con el SU(6) oculto intacto, el mínimo es 25/3 en B y en D, también mezclando con SU(3)_F | comprobado con código, búsqueda completa |
| R1152 | Rompiendo el SU(6) oculto: mínimo exacto k_Y = 3 (sin²θ_W = 1/4); 20 lecturas, una sola órbita; la siguiente es 10/3 | comprobado con código; aritmética en Lean |
| R1153 | A un lazo: k_Y = 3 encaja con SUSY + 2 pares (3,1,⅓) + 1 par (3,2,⅙) del modelo; 25/3 queda fuera | comprobado con código, a un lazo |
| R1154 | Vacío: las 72 cargas fraccionarias tienen carga oculta no abeliana; hay U(1) anómalo; la ruptura del SU(6) oculto no está prohibida | comprobado con código (condiciones necesarias) |
| R1155 | Yukawas con reglas gauge y de sectores: top cúbico solo para el doblete extra; bottom cúbico simétrico en SU(3)_F; sin tau hasta orden 4 | comprobado con código (reglas necesarias; regla R sin imponer) |
| R1156 | B no es el levantamiento de un elemento 6A del plano diagonal; el 3 de familias es un triplete gauge, no el τ | comprobado con código y en Lean (aritmética) |
| R1157 | Veredicto | argumento físico |

## 1. Lo básico: qué es k_Y y por qué importa

**La hipercarga es una dirección.** En la cuerda heterótica las cargas de una partícula son las
coordenadas de un vector p (su «momento» en la red de 22 dimensiones de los bosones izquierdos). Un
grupo U(1) es una dirección Y en ese espacio, y la carga de la partícula es el producto escalar
Y·p. La hipercarga del Modelo Estándar tiene que ser una de esas direcciones, perpendicular a las
raíces del color y del isospín (si no, no conmutaría con SU(3) × SU(2)).

**k_Y es la longitud al cuadrado.** Con las raíces normalizadas a longitud al cuadrado 2,
k_Y = 2·Y² = 2·(suma de los cuadrados de las componentes de Y). Ejemplo: la hipercarga de SU(5) en
un bloque de seis coordenadas es Y = (−⅓, −⅓, −⅓, ½, ½, 0), y
2·(3·⅑ + 2·¼) = 2·(⅓ + ½) = 5/3.

**Por qué importa.** A la escala de la cuerda, el acoplamiento de la hipercarga es el de SU(2)
dividido por k_Y, así que sin²θ_W = k₂/(k₂ + k_Y) = 1/(1 + k_Y). Con k_Y = 5/3 sale 3/8; con
k_Y = 3 sale 1/4; con k_Y = 25/3 sale 3/28. Después, al bajar en energía, los acoplamientos cambian
según qué partículas hay (§4). **El valor de k_Y no es un dato experimental**: el dato es el ángulo
medido a la masa del Z (0,231), y qué k_Y lo reproduce depende de las partículas ligeras del modelo
(core-64, R991).

## 2. R1150: un algoritmo exacto para la hipercarga mínima

**El problema.** Buscamos Y tal que, mirando solo SU(3) × SU(2) × U(1)_Y, el espectro quiral neto
sea exactamente tres familias (Q, u^c, d^c, L, e^c), y todo lo demás venga en pares vectoriales
(una partícula y su conjugada, que pueden tomar masa juntas) o sea neutro. Y entre todas esas Y,
la de menor k_Y.

**Por qué es finito.** Cada partícula e tiene un número y_e = Y·p_e que depende linealmente de Y.
La condición «tres familias exactas» solo depende de qué números y_e coinciden entre sí, de cuáles
son opuestos y de cuáles valen ⅙, −⅔, ⅓, −½, 1 o 0. Cada coincidencia es un hiperplano en el
espacio de las Y. Así que el conjunto de soluciones es una unión finita de subespacios afines
(trozos planos de dimensión variable).

**Dos observaciones lo hacen exacto.**

1. *El conjunto de soluciones es cerrado.* Si en un subespacio la cancelación vale en un punto
   genérico, vale en todos sus puntos: las parejas que se cancelan lo hacen por una igualdad que
   se cumple en todo el subespacio. Así que basta encontrar los subespacios válidos y, en cada uno,
   su punto más cercano al origen.
2. *Ramificar es completo.* Si un subespacio no es válido, hay una función y_e cuyo recuento no
   cuadra. En cualquier solución, y_e tiene que coincidir con otra y_f (o con −y_f, para los
   dobletes y singletes, que son su propia conjugada), con un valor objetivo, o con 0. Son
   finitas opciones, cada una un hiperplano, y no se pierde ninguna solución.

Con eso, una búsqueda «el mejor primero» (siempre se abre el subespacio de menor norma mínima) da el
mínimo exacto: el primer subespacio válido que sale es el óptimo. Todo se hace con fracciones
exactas. *(Código: `ky_floor`; test con un problema de juguete: `test_r1150_toy_floor_is_exact`.)*

**Comprobación.** En el espacio abeliano de B (8 U(1)) reproduce el k_Y = 25/3 de front-a-5, ahora
con la garantía de que no hay nada por debajo (313 nodos). *(Comprobado con código.)*

## 3. R1151–R1152: el 25/3 lo impone el SU(6) oculto

El grupo gauge de B es SU(3)_c × SU(2)_L × SU(6)_oculto × SU(3)_F × SU(3)_b3 × SU(3)_b4 × U(1)⁸.
SU(3)_F vive en D₄ (es el grupo de familia de front-a-5); SU(3)_b3 y SU(3)_b4 viven en los bloques
3 y 4, los que contienen el plano del espacio-tiempo; SU(6)_oculto es el bloque 2 entero, al que el
desplazamiento no toca.

Si Y debe conmutar con un factor, Y es perpendicular a sus raíces. Si dejamos que Y lo rompa, Y
puede contener sus generadores de Cartan (y ese factor tendrá que romperse por un mecanismo de
Higgs, §5). Resultado de la búsqueda completa *(comprobado con código)*:

| Y puede romper… | dimensión del espacio de Y | k_Y mínimo |
|---|---|---|
| nada (front-a-5) | 8 | **25/3** |
| SU(3)_F | 10 | 25/3 |
| SU(3)_b3 | 10 | 25/3 |
| SU(3)_b3, SU(3)_b4 y SU(3)_F | 14 | 25/3 |
| **SU(6)_oculto** | 13 | **3** |
| todo salvo SU(3)_c × SU(2)_L | 19 | 3 |

**Respuesta a la pregunta 1.** Con el SU(6) oculto intacto, 25/3 es obligatorio. No hay lectura
completa con 5/3, 8/3, 11/3 ni 17/3, tampoco mezclando con los U(1) extra o con los Cartan de
SU(3)_F. El modelo D se comporta igual: 25/3 en el espacio abeliano y 3 rompiendo el SU(6) oculto.

**La hipercarga del mínimo**, bloque a bloque (seis coordenadas por bloque A₅, cuatro de D₄):

* bloque del Modelo Estándar: (0, 0, 0, −⅙, −⅙, ⅓); norma al cuadrado 1/36 + 1/36 + 1/9 = ⅙;
* SU(6) oculto: (⅙, ⅙, −⅙, −⅙, ⅙, −⅙); norma 6·(1/36) = ⅙;
* bloque 3: (⅙, ⅙, ⅙, −⅙, −⅙, −⅙); norma ⅙;
* D₄: (−½, −½, −½, ½); norma 4·¼ = 1.

Así k_Y = 2·(⅙ + ⅙ + ⅙ + 1) = 2·(3/2) = **3** *(Lean: `ky_three`)*. Las 20 lecturas con k_Y = 3 son
las 20 maneras de repartir las seis coordenadas del bloque 2 en 3 + 3 (6!/(3!·3!) = 20): una sola
órbita del grupo de Weyl del SU(6) oculto, es decir, **una única lectura física**. La siguiente es
10/3 (15 lecturas). *(Comprobado con código, búsqueda completa hasta 11/3.)*

**Por qué.** Hay un detalle común a las dos lecturas: en el bloque del Modelo Estándar, Y vale 0 en
las tres coordenadas del color. La hipercarga de los quarks no sale del SU(6) del color, como en
SU(5), sino de los otros bloques: los estados torcidos llevan momentos en ellos, fijados por el
código de pegado de la red. Ese código une el bloque 1 sobre todo con el bloque 2 (las palabras
(2, 2, 2, 0) y (3, 3, 0, 0; 1, 0)). Si Y no puede tocar el bloque 2, tiene que conseguir las mismas
cargas con componentes grandes en los bloques 3 y 4 (hasta −⅚), y eso cuesta norma. Si puede
tocarlo, reparte el trabajo en entradas de ±⅙ y la norma baja a 3. *(Lo estructural está
comprobado con código; la lectura «el pegado obliga» es un argumento físico.)*

## 4. R1153: ¿encaja k_Y = 3 con los acoplamientos medidos?

**La cuenta.** A un lazo, cada inverso de acoplamiento cambia en línea recta con el logaritmo de la
energía: α_a⁻¹(M_Z) = k_a·α_cuerda⁻¹ + (b_a/2π)·ln(M_cuerda/M_Z) + umbrales. Aquí b_a cuenta las
partículas cargadas más ligeras que M_cuerda (ejemplo: b₃ = −7 con solo el Modelo Estándar; cada
par vectorial de quarks (3,1) lo sube en 2/3 sin SUSY). Usamos el programa lineal de core-64 (R991):
masas ≥ 2 TeV, margen |δ| ≤ 1 para umbrales y dos lazos, α_cuerda ≤ ¼ y la escala de Kaplunovsky.
El «menú» ahora son **los pares vectoriales del propio modelo B** bajo la lectura dada: por ejemplo,
con k_Y = 3, 14 pares (3,1,⅓), 4 pares (3,1,⅔), 1 par (3,2,⅙), 7 pares de dobletes (1,2,½) y
47 pares de singletes cargados. *(Comprobado con código, a un lazo.)*

| Contenido entre 2 TeV y M_cuerda | k_Y alcanzable |
|---|---|
| Modelo Estándar + pares vectoriales de B (fermiones) | 1,0–1,56 |
| lo mismo + gluino y wino ligeros | 1,0–3,60 |
| SUSY a 2 TeV + pares vectoriales de B | 1,0–5,56 (3,18 si α_cuerda ≤ 1/10) |
| SUSY a 2 TeV + **2 pares (3,1,⅓) + el par (3,2,⅙)** | 1,32–3,45 |

**Lectura.**

* **k_Y = 3 encaja**: con supersimetría a 2 TeV basta que dos pares de quarks vectoriales de tipo
  «d» y el par extra de dobletes de quarks del modelo estén por debajo de la escala de la cuerda.
  Sin supersimetría, hacen falta un gluino y un wino ligeros (fermiones adjuntos de unos TeV) además
  de los pares vectoriales. Es una predicción comprobable: quarks vectoriales (y, sin SUSY,
  fermiones adjuntos de color) en algún punto entre los TeV y la escala de la cuerda.
* **k_Y = 25/3 no encaja** con ningún contenido del modelo con acoplamiento perturbativo: el máximo
  alcanzable es 5,56. Solo con α_cuerda ≈ ½ se llega a 9,2, y eso ya no es perturbativo.
  **Es una exclusión dentro de estas hipótesis** (un lazo, umbrales acotados por |δ| ≤ 1); no es una
  exclusión experimental directa, porque las hipótesis podrían fallar (umbrales enormes, escala de
  cuerda baja).

## 5. R1154: el vacío del modelo B (lo que se puede decir sin resolverlo)

* **Cargas fraccionarias.** Con cualquiera de las dos lecturas, hay 72 estados sin color con carga
  eléctrica ±⅓ o ±⅔. Son todos vectoriales y **todos llevan carga de algún factor oculto no abeliano
  que sigue sin romper** (con k_Y = 3: los SU(3) que quedan del SU(6) oculto y los SU(3) de D₄ y de
  los bloques 3 y 4). Así que pueden ser pesados o quedar confinados en estados ligados de carga
  entera por una fuerza oculta. Ninguno es un singlete oculto libre. *(Comprobado con código.)*
* **U(1) anómalo.** La suma de los pesos de todos los fermiones quirales no es cero: hay un U(1)
  anómalo, con su término de Fayet–Iliopoulos, que obliga a dar vevs a algunos singletes. Las dos
  hipercargas son perpendiculares a esa dirección (Y sigue libre de anomalías). *(Comprobado con
  código.)*
* **Romper el SU(6) oculto.** La lectura k_Y = 3 exige romper SU(6)_oculto en SU(3) × SU(3) × U(1)
  con vevs neutros bajo Y. Hay 22 pesos de singletes del Modelo Estándar con Y = 0 cargados bajo ese
  SU(6), y cada una de las 18 raíces que hay que romper actúa sobre alguno. **No está prohibido.**
  Que existan direcciones planas en D y en F que lo hagan, junto con el término FI, no lo hemos
  calculado. *(Condición necesaria comprobada con código; la suficiencia es una idea por comprobar.)*

## 6. R1155: el Yukawa del top

Comprobamos dos reglas exactas para un término del superpotencial: **invariancia gauge** (la suma
de los momentos izquierdos de los campos es exactamente cero en las 28 coordenadas, lo que incluye
todos los U(1), el color, el isospín y los grupos ocultos) y la **regla de sectores** (los
índices de sector suman 0 módulo 6). La tercera regla habitual, la conservación de la carga R
(«momento H»), **no la imponemos**: en este orbifold asimétrico necesita las fases de los estados
fundamentales torcidos bajo las rotaciones de Coxeter de A₂ y de D₄ por separado, y no las he
derivado (un intento ingenuo daba fases en novenos, señal de que faltaba esa contribución). Así que
lo que sigue son condiciones necesarias. *(Comprobado con código, con Y de k_Y = 3.)*

* **Top:** hay un término cúbico Q u^c H_u, pero con el doblete de quarks **extra** del sector ⅙
  (singlete de SU(3)_F), no con el triplete de familias del sector ⅓. El triplete de familias tiene
  el término por primera vez a orden cuatro, con un singlete neutro (sectores 2, 2, 4, 4).
* **Bottom:** hay un término cúbico Q_F d^c H_d (sectores 2, 4 y 0) que respeta SU(3)_F: las tres
  familias de quarks d salen degeneradas mientras SU(3)_F no se rompa.
* **Tau:** no hay L e^c H_d ni a orden tres ni a orden cuatro.
* **Masa del par vectorial de dobletes de quarks:** no hay término cúbico; a orden cuatro sí pasa
  las dos reglas.

**Lectura** *(argumento físico)*: el candidato natural a top es el doblete extra del sector ⅙. Si al
romperse SU(3)_F un miembro del triplete se empareja con el doblete sin torcer y toma masa, el
doblete extra pasa a ser la tercera familia ligera, con un Yukawa cúbico, de tamaño del
acoplamiento gauge. Las otras dos familias tendrían Yukawas de orden superior, más pequeños. Es la
jerarquía buscada, pero falta comprobarla con la regla R y con el vacío.

## 7. R1156: de dónde viene B, y qué es su «3»

**B no es el levantamiento de un elemento 6A** *(comprobado con código; aritmética en Lean)*. Un
elemento de Weyl que fija el plano diagonal tiene que dejar quietas las coordenadas 3, 4 y 5 de los
bloques 3 y 4. Así que en esos dos bloques solo puede mover tres coordenadas: tipos (1⁶), (2,1⁴) o
(3,1³). De los 13 perfiles 6A quedan 4, y **ninguno tiene un bloque (1⁶)**. Pero B tiene un SU(6)
sin romper, y un levantamiento V = Kostant + μ solo deja entero un SU(6) en un bloque (1⁶): dentro de
un ciclo de longitud l las entradas de Kostant difieren en 12/l doceavos, que no es múltiplo de 12
(l = 2, 3, 6 dan 6, 4 y 2) *(Lean: `kostant_not_constant`)*. El grupo gauge que sobrevive no cambia
al conjugar, así que B no puede ser uno de esos levantamientos. **B no conecta con la cadena 6A del
frente B por esta vía.**

**El «3» de B no es τ.** En front-b-10, τ es una simetría ℤ₃ discreta que permuta momentos de
bloques rotos y actúa libremente: por eso cada carga quiral sale tres veces. En B, las tres familias
de Q son un triplete de un SU(3)_F gauge sin romper. La permutación cíclica de las tres familias es
un elemento del grupo de Weyl de SU(3)_F. Está dentro del grupo continuo y es conjugada a
diag(1, ω, ω²), con ω = e^{2πi/3}. El centro de SU(3)_F, en cambio, multiplica las tres por la
misma fase ω y no permuta nada. Así que ni τ es el centro de SU(3)_F ni el «3» de B es una órbita
libre. Por eso la regla mód 3 de front-b-10 (N_⅙ y N_⅓ múltiplos de 3) no se aplica: SU(3)_F no
actúa libremente sobre los sectores. En B, el sector ⅙ da un doblete de quarks singlete de familia.
**Son dos mecanismos distintos para el 3**: una órbita libre de una simetría discreta (τ) o un
triplete de un grupo gauge (SU(3)_F). *(Argumento sobre resultados comprobados.)*

## 8. R1157: qué significa

* **Prometedor.**
  * El precio de B era mucho menor de lo que parecía. El 25/3 no es del modelo, sino de exigir que
    el SU(6) oculto quede intacto. Rompiéndolo una vez (3 + 3), el mínimo exacto es k_Y = 3 y
    sin²θ_W = 1/4 a la escala de la cuerda, un valor que los acoplamientos medidos aceptan a un lazo
    con partículas del propio modelo.
  * La lectura de k_Y = 3 es única salvo simetría: un solo objeto.
  * Las cargas fraccionarias llevan todas carga oculta.
  * El top tiene un Yukawa cúbico (con el doblete extra), y eso apunta a una jerarquía natural.
* **No prometedor / abierto.**
  * Hay que romper el SU(6) oculto con vevs neutros, y no sabemos si hay direcciones planas que lo
    hagan.
  * La regla R de los acoplamientos no está derivada.
  * No hay Yukawa del tau hasta orden cuatro.
  * B no viene de un elemento 6A.
* **Callejones señalados.**
  * k_Y < 25/3 con el SU(6) oculto intacto: imposible (búsqueda completa).
  * 25/3 con los acoplamientos medidos: excluido a un lazo con acoplamiento perturbativo.
  * B como levantamiento 6A del plano diagonal: imposible.

## 9. Siguiente paso concreto

1. **Direcciones planas** para romper SU(6)_oculto → SU(3) × SU(3) × U(1) y cancelar el término FI
   con los 22 singletes neutros (planitud D exacta; planitud F a orden bajo).
2. **Regla R del orbifold asimétrico:** derivar las fases de los estados fundamentales torcidos bajo
   las rotaciones de Coxeter de A₂ y D₄ por separado (por ejemplo, desde la función de partición con
   esa rotación insertada) y repetir §6.
3. **Romper SU(3)_F** con un triplete de familia y comprobar el mecanismo «top = doblete extra».

## Referencias

* D. Tong, *Line Operators in the Standard Model*, JHEP 07 (2017) 104, arXiv:1705.01853 (comprobada
  en front-a-5).
* V. Kaplunovsky, *One-Loop Threshold Effects in String Unification*, arXiv:hep-th/9205070
  (comprobada: versión de 1992 del artículo publicado en Nucl. Phys. B en 1988; da la escala de
  cuerdas usada en core-64).
* Las cotas de quarks vectoriales y el programa lineal de la §4 son los de
  [core-64.md](core-64.md) (R991), que cita ATLAS, arXiv:1808.02343.
