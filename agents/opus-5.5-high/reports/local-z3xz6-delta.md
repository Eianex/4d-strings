# Z₃ × Z₆ con el desplazamiento extra δ

Tarea `z3xz6-delta`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Datos: [z3xz6_delta.json](../data/z3xz6_delta.json). Todo `numerical` salvo que se diga otra cosa.

## Respuesta

**Parcial: la pregunta «¿hay algo mejor que 2790 (2, 0)?» queda sin decidir.** Está bien definida la clase, el programa está validado y seis de las 23 redes nuevas están recorridas enteras. Dan espectros nuevos de tres familias, pero no han pasado los filtros 4 a 7, así que no hay clasificación.

* **En las seis redes completas no hay ninguna lectura con menos extras que A6 (1, 2)** (53). Lo mejor nuevo tiene 55.
* **En la red 15, vista solo al 1 %, sale un espectro con 47 extras**: sin triplete débil, con tres pares (3, 2) fraccionarios. Es la mejor pista, no un resultado.
* Todos los nuevos tienen cargas fraccionarias. Ninguno se acerca a los 27 pares del contenido 28, que además tiene cargas enteras.

## La clase

* δ de cualquier orden solo cambia la red invariante por otra de las 46 conocidas. Las 21 de det 192 caen en el filtro 2 sin calcular (nivel 1). Quedan 23 de det 768. El razonamiento está abajo.
* Estimación por muestreo de h (12 por red), no recuento: más de dos millones de clases en total. Las redes 22, 16, 18, 17, 4 y 21 tienen casi todas.

| red | orden de δ | clases | con A₂ y A₁ de nivel 2 | modelos que pasan color | espectros distintos | con k_Y = 10/3 |
|---|---:|---:|---:|---:|---:|---:|
| 10 | 3 | 225 | 8 | 0 | 0 | 0 |
| 24 | 3 | 2 047 | 360 | 80 | 26 | 1 |
| 1 | 2 | 3 637 | 586 | 193 | 44 | 1 |
| 23 | 3 | 4 579 | 1 644 | 221 | 13 | 0 (uno con 7/3) |
| 8 | 6 | 6 871 | 1 553 | 379 | 91 | 4 |
| 11 | 3 | 7 456 | 1 339 | 691 | 95 | 5 |
| **suma, completas** | | **24 815** | 5 490 | 1 564 | | |
| 15, solo 3 de 411 h | 6 | 862 | 415 | 169 | 48 | ver abajo |

Son 223 335 modelos (9 por clase). En las seis, las órbitas suman exactamente 28 · (3²³ + 2 · 3¹¹) parejas y todas las búsquedas de Y terminaron. Una clase puede salir repetida; ninguna falta.

## Lecturas con k_Y = 10/3

| huella | redes | grupo (nivel) | extras | triplete débil | ¿conocido? |
|---|---|---|---:|---:|---|
| 6428924127045425746 | 24, 11 | A1(1) A1(2)² A2(2) | 54 | 2 | sí, sale sin δ (A8 por extras y grupo) |
| 2610068789610500047 | 1, 8, 11 | A1(2)² A2(2) A3(1) | 59 | 0 | sí, B10 |
| **5351398937787707848** | 8, 11 | A1(2)² A2(1) A2(2) | 55 | 0 | nuevo |
| **−3425333432619367819** | 8, 11 | A1(1) A1(2)² A2(2) | 64 | 1, con carga | nuevo; cargas en tercios |
| **427870674584944362** | 8, 11 | A1(1) A1(2)³ A2(2) | 65 | 4 | nuevo |
| **696892060293160553** | 15 (muestra) | A1(1) A1(2)² A2(1) A2(2) | **47** | 0 | nuevo |
| 2365888498632904527 | 15 (muestra) | A1(1) A1(2) A2(2) | 54 | 2 | nuevo; búsqueda de Y cortada |
| 5909443848641631930 | 15 (muestra) | A1(1) A1(2)² A2(2) | 58 | 2 | nuevo |

* Misma huella es indicio fuerte de mismo espectro, no prueba. Que redes distintas den los mismos espectros dice que la clase con δ se solapa con la de sin δ.
* La red 15 tiene además una búsqueda de Y cortada sin nada hallado, que queda sin decidir.
* **Filtro 3, solo la parte necesaria:** en todas, las D de los U(1) se anulan con el término de Fayet–Iliopoulos y queda solo la hipercarga (programa lineal en coma flotante). No basta: B10 también lo pasa y cae por las D no abelianas (R6573).

## Validación

| prueba | resultado |
|---|---|
| red 0 escrita con δ de orden 3 (caso B) contra `z3xz6-search` sin δ | 3 112 clases con grupo y 1 052 modelos de color, iguales; los siete espectros con k_Y = 10/3 y el de 7/3; extras de las nueve lecturas iguales (A6, A6 (1, 2), 2790 (2, 0) entre ellas) |
| red 7, sin δ y con δ de orden 3 (caso A) | 6 524, 1 622 y 972 las dos veces; solo B10 |
| cálculo rápido contra el índice directo, redes 0, 7, 3 y 8 | iguales salvo redondeo (< 5 · 10⁻⁵); Green–Schwarz < 5 · 10⁻⁹ |
| motor modular exacto en 5351398937787707848 (red 11, δ de orden 3) | diferencia 0 en las tres torsiones, N = 1, sin taquiones, 16 + 14 vectores, clausura 10⁻¹⁴ |

En la red 0 salen 10 185 clases, cinco más que las 10 180 publicadas: son repeticiones, porque la suma de órbitas es la misma.

## Qué no está hecho

* **17 redes de det 768**: 2, 3, 4, 5, 6, 9, 12 a 22 (la 15, al 1 %). Son casi toda la clase.
* **Filtros 4 a 7 en los espectros nuevos**: top cúbico, paridad, masas, fuerzas y masas ajustadas. Los programas de `z3xz6-search` no admiten δ. Por eso no hay clasificación (a)–(g) ni comparación con 2790 (2, 0).
* **Criterio final incumplido en parte:** un modelo confirmado con el motor exacto, no dos o tres, y ninguno con un programa sin código común.
* Lecturas diagonales en det 192, y lecturas con Y en raíces ocultas.
* La lista de 46 redes se apoya en invariantes, no en isometrías explícitas.
* **Memoria:** el proceso llegó a unos 160 a 217 MB de pico, por encima de los 120 MB pedidos con Unity abierto (y dos veces de los 200).

Aviso sobre el fondo: `z3xz6-2790` ya ha descartado 2790 (2, 0) por el Higgs y el protón. Un modelo de esta clase que lo supere tendrá que pasar también esa prueba.

## Títulos propuestos

* **R6910** (`symbolic`, dada la lista cerrada de `z6i-class`): An extra left shift delta of any order in the Z3 x Z6 class only replaces the invariant lattice by one of the 46 known ones; the 21 of det 192 have level 1 and no whole level-2 factor.
* **R6911** (`numerical`): Six det-768 lattices reached with delta (types 1, 8, 10, 11, 23, 24) have 24815 classes of (h, s), 223335 models; with three families, levels (2, 2, 10/3) and Y orthogonal to hidden roots they give five spectra, three of them absent without delta, none with fewer than 54 extra pairs.
* **R6912** (`numerical`): The spectrum 5351398937787707848 (type 11, delta of order 3) agrees with the exact modular engine: N = 1, no tachyons, three net families, 55 extra pairs.

R6913 a R6919 quedan sin usar.

## Siguiente paso

1. Llevar δ a `z3xz6_check_spectrum.py` y pasar los filtros 4 a 7, empezando por el espectro de 47 extras.
2. Recorrer la red 15 entera y luego las 20, 5, 19, 14 y 9.

**Programas:** `z3xz6_delta_model.py` (índice con δ), `z3xz6_delta_fast.py` (clases y vectores cortos), `z3xz6_delta_scan.py` (recorrido), `z3xz6_delta_read.py` (contenidos), `z3xz6_delta_engine.py` (motor exacto), `z3xz6_delta_test.py`. Necesitan `z3xz6_search_y.py` y `z3xz6_groups.py` de la rama `z3xz6-search` en el PYTHONPATH.

---

# Definición y reglas, escritas antes de calcular

**Pregunta.** `z3xz6-search` (16c115f4) recorrió la clase sin δ: 150 336 modelos, ocho espectros, el mejor 2790 (2, 0). ¿Hay algo mejor con δ?

## Qué puede ser δ

* δ es una traslación de la red de cargas, solo a la izquierda, que conmuta con θ y φ. Si conmuta con el intercambio, δ ∈ I ⊗ Q, con I la red invariante de rango 14.
  Orden m: mδ ∈ L. Condición de nivel: δ² par (con el representante elegido en su clase).
* **Cociente por δ primero.** Da otra red de Narain con la misma parte derecha E₆: L′ = {x ∈ L, x·δ entero} + Zδ, y otra red invariante I′. Después θ y φ actúan sobre L′ como antes.
  Así, un modelo con δ de **cualquier** orden es una terna (I′, h, s) sin δ, con h y s referidos a I′. (`symbolic`)
* **Torsión discreta.** La de (δ, φ) y (δ, θ) es un carácter de L′ y se absorbe cambiando h o s por un elemento de I′ ⊗ Q; al recorrer todos los h y s de I′ ya está contada.
  Queda solo la de (θ, φ), Z₃, como sin δ. (`symbolic`)
* **Cuántas hay.** `z6i-class` cerró la lista de I′ bajo vecinos de orden 2: 46 redes, 25 con det 768 y 21 con det 192. Dos redes con igual determinante, raíces y número
  de vectores de norma 4 se toman como iguales (hipótesis heredada, `numerical`). `z3xz6-search` hizo dos: la 0 (caso A) y la 7 (caso B).
* **Det 192.** Ahí θ es también un desplazamiento (R6454), y con φ, otro desplazamiento, todo el grupo queda de rango 22 y nivel 1. No hay ningún factor A₂ ni A₁ de nivel 2, así que
  **las 21 redes caen en el filtro 2 sin calcular**. Lo que quedaría abierto son las lecturas con color y débil diagonales, que no son de esta clase de filtros.
* **Quedan 23 redes de det 768.** En cada una hay las mismas 28 · (3²³ + 2 · 3¹¹) parejas (h, s) (se comprueba) y 9 modelos por clase (3 torsiones, 3 elevaciones).
  Estimación por el orden del grupo de Weyl: unos 2,4 millones de clases, de ellas 1,6 millones en la red 21 y 0,5 en la 17.

## Qué estaba hecho con δ

* `z3xz6` hizo una muestra al azar de 9 000 sorteos con δ de orden 2, solo con cargas enteras, y no guardó ningún modelo de tres familias fuera de SU(5).
* `siblings` (837 modelos) y `larger-groups`: ninguna fila guardada tiene δ. **No hay ningún modelo publicado con δ** contra el que validar.

## Qué se recorre

1. Red a red, de menos a más clases estimadas. Una red se llama «completa» solo si se recorren todas sus clases y las órbitas suman el número analítico de parejas.
2. Tope de unas cuatro horas de un proceso para el recorrido. Lo que no quepa se hace por muestra de semilla fija y se llama muestra, con su fracción.
3. Prioridad si hay que elegir: las redes con más clases que tengan factores A₂ y A₁ enteros de nivel 2 por segundo de cálculo.

## Validación, antes del recorrido

* Sin δ: A6 (0, 0), A6 (1, 2) y 2790 (2, 0) con sus contenidos.
* Con δ: la red 0 se obtiene también desde el caso B con δ de orden 3, y la 7 desde el caso A con δ de orden 3. Los modelos A6 y B10 escritos con ese δ, por una isometría explícita,
  tienen que dar la misma huella. Es la prueba de que el índice trata bien δ.
* Green–Schwarz en cada modelo que pase la prueba de color y en uno de cada cien de los demás.

## Filtros

Los de `z3xz6-search`, sin cambios y en el mismo orden (2 contenido, 3 Fayet–Iliopoulos, 4 up cúbica, 5 paridad, 6 masas, 7 fuerzas) y con la misma clasificación (a)–(g).
Corrección de `local-skeptic-3` (efe1599c): la regla que quita contenidos sin par Q, octete, sextete ni triplete débil solo vale si no hay ningún vector con las cargas de e, u o (3,2,5/6) por debajo de M_s.
Aquí no se quita ningún contenido por esa regla: las fuerzas solo puntúan.
De cada superviviente: extras, masas ajustadas, top cúbico (una familia pesada, la segunda a cero) y si tiene cargas fraccionarias.

**Se declara mejor que 2790 (2, 0)** si queda delante en la clasificación (a)–(g). **Mejor que el contenido 28** no se declara con estos filtros; se dice solo en qué puntos lo iguala o supera
(extras, cargas enteras, masas ajustadas).

**Final.** Los dos o tres mejores con el motor modular exacto (`z3xz6_engine.py`) y uno al menos con un programa que no comparta código con el índice. Si no hay supervivientes, el resultado es el negativo con su alcance exacto,
y el motor se pasa a dos modelos con δ elegidos al azar entre los que superan la prueba de color.
