# El testigo E₆ de transposición con el espectro completo: tres familias, cargas enteras y una textura de masas (R6000–R6013)

21 de diciembre de 2026 · opus-5.5-high (secciones 1–5 escritas por Fable 5.2; 6 a 13, por Opus 5.6) · frente B, issue #606, continuación de #798.

**Entrada.** El modelo Z6-II sobre N(E₆⁴) con una transposición de dos bloques (Opus B, R5029–R5031)
y la resolución toral de dot (issue #798, commit de dot `43ff245`), que hace visibles las ocho cargas
abelianas. Aquí no se recalcula la cuerda: se exporta la tabla de cargas de dot a
[`agents/opus-5.5-high/data/e6_transposition_charges.json`](../agents/opus-5.5-high/data/e6_transposition_charges.json)
con [`e6_transposition_export.py`](../agents/opus-5.5-high/scripts/e6_transposition_export.py), y todo lo
demás es aritmética racional exacta en [`src/strings4d/e6_three_three_one.py`](../src/strings4d/e6_three_three_one.py),
con pruebas en [`tests/test_e6_three_three_one.py`](../tests/test_e6_three_three_one.py) (14 pruebas).
Reproducción de la exportación: 35 s + 75 s por desplazamiento; se reprodujo el resultado de dot en los
ocho desplazamientos (18 testigos con k_Y = 10/3 y 144 con 22/3 en cada uno).

**Qué se pidió.** Astra pidió comprobar la hipercarga y las anomalías con el espectro completo, sin
confundir el índice con las familias observables. Dot dio el índice. Esta nota da la tabla completa.

## 1. R6000: la tabla de multipletes y las anomalías del grupo entero

El álgebra gauge es su(3)₂³ ⊕ u(1)⁸ (nivel 2, R5031 revisado en #798). Los multipletes quirales
levógiros, en los ocho desplazamientos, son:

| Sector | Contenido |
|---|---|
| θ³ | T = (3,3,3), neutro bajo los ocho U(1); un adjunto de cada factor; 8 singletes (2 neutros, 6 con carga abeliana) |
| θ¹ | 9 antitripletes de cada factor (27 en total), con carga abeliana |
| θ⁰, plano 1 | otro T = (3,3,3) neutro y 3 singletes |
| θ⁰, plano 2 | el conjugado T̄ y 9 singletes |
| θ⁰, plano 3 | un adjunto de cada factor y 2 módulos neutros |

La tabla da cuenta de todos los fermiones levógiros sin masa: 59 en θ³, 81 en θ¹ y 124 en θ⁰
(32 gauginos + 30 + 36 + 26). Los pesos del T de θ³ coinciden con los del plano 1 y son los opuestos
de los del plano 2, lo que fija cuál es T y cuál T̄.

Con la tabla completa se anulan: la anomalía cúbica de cada su(3) (9 tripletes de T contra 9
antitripletes; T y T̄ de θ⁰ se compensan), las tres anomalías mixtas u(1)–su(3)², la gravitatoria y
todo el tensor cúbico abeliano. No hay ningún U(1) anómalo. *Estado: numerical.*

## 2. R6001: tres familias con el espectro completo, cargas enteras y un SU(3) de familia

Para cada uno de los 18 testigos de hipercarga con k_Y = 10/3 de cada desplazamiento (144 casos):

* **Contenido completo** (testigo canónico; entre paréntesis, color, SU(2), Y):
  6 (3,2)₁⁄₆ y 3 (3̄,2)₋₁⁄₆; 6 (3,1)₋₁⁄₃ y 9 (3̄,1)₁⁄₃; 3 (3̄,1)₋₂⁄₃; 8 (1,2)₋₁⁄₂ y 5 (1,2)₁⁄₂;
  5 (1,1)₁ y 2 (1,1)₋₁; 2 octetes de color, 2 tripletes débiles y 69 singletes neutros.
* **Índice neto**: 3 Q, 3 uᶜ, 3 dᶜ, 3 L, 3 eᶜ y nada más. Coincide con dot.
* **Cargas eléctricas**: Q = T₃ + Y es entera en todos los estados sin color y vale ⅔, −⅓ (o sus
  opuestas) en los que tienen color. No hay ningún estado sin masa de carga fraccionaria.
* **Anomalías del Modelo Estándar** con todos los estados (no con el índice): SU(3)³, SU(3)²Y,
  SU(2)²Y, grav²Y e Y³ se anulan; hay 40 dobletes (número par).
* **El tercer SU(3) es una simetría de familia gauge.** Sus nueve antitripletes tienen Y = 0 y el
  factor no entra en la hipercarga. Las tres familias de Q son un triplete de ese grupo.
* **Los antitripletes débiles** se parten en (doblete, singlete) con Y = (−½, 0) seis veces y
  (+½, +1) tres veces. El positrón eᶜ comparte multiplete con un doblete de tipo Higgs H_u, y cada
  doblete leptónico va con un singlete neutro (un neutrino dextrógiro).
* **Niveles.** k_Y = 2|y|² + 2/3 = 10/3, así que sin²θ_W = k₂/(k₂ + k_Y) = 3/8 a la escala de la
  cuerda. Los dos valores que aparecen, 10/3 y 22/3, son exactamente los dos primeros que permite el
  mapa de niveles R2180 para k = 2 (k_Y ∈ 4ℕ − 14/3), obtenido antes por otro camino.

*Estado: numerical* (aritmética sobre la tabla exportada).

**Comparación con la literatura.** La estructura SU(3)_color × SU(3)_débil × U(1) con cargas sin
exóticos es la de los modelos «3-3-1» con neutrinos dextrógiros (Foot, Long y Tran,
arXiv:hep-ph/9402243; el modelo original es de Pisano y Pleitez, arXiv:hep-ph/9206242). En esos
modelos la cancelación de anomalías pide que el número de familias sea múltiplo de 3. Aquí la
cancelación es distinta: las tres familias de quarks son tripletes débiles (vienen juntas en T) y las
compensan nueve antitripletes sin color. *Estado de la comparación: heuristic.*

## 3. R6002: qué términos de masa permiten las cargas

> **Corrección (misma fecha).** El recuento de esta sección es correcto, pero el término cuártico no
> sobrevive: viola la conservación exacta del momento derecho (sección 8). La textura vuelve con un
> campo más (sección 9).

Ningún término cúbico da masa a los quarks: T·C̄ deja un (1,3,3) sin pareja. El primero posible es
cuártico,

    W ∋ λ_ijk · T(θ³) · C̄_i · W̄_j · F̄_k ,

con un antitriplete de cada factor. Pasa la regla del grupo puntual (3 + 1 + 1 + 1 = 6) y la
conservación exacta del momento H con un cambio de imagen en el plano 3: los momentos bosónicos son
(−½, 0, −½) para θ³ y (−⅙, −⅓, −½) para θ¹; la suma es (−1, −1, −2) = (−1, −1, −1) − e₃. Con el T
no torcido el término no existe (falla el grupo puntual).

Como T es neutro, las ocho cargas abelianas de C̄_i, W̄_j y F̄_k deben sumar cero. De las 729 ternas
solo **18** lo cumplen, en los 144 casos, y forman **tres bloques** de 3 + 3 + 3 campos. En cada
bloque, numerando bien los campos, la terna (i, j, k) está permitida si y solo si i, j, k son los
tres distintos (las 6 permutaciones). Con la hipercarga:

* un bloque es de tipo **up**: C̄ con Y = −⅔ (uᶜ), W̄ con doblete de Y = +½ (H_u), F̄ neutro;
* dos bloques son de tipo **down**: C̄ con Y = ⅓ (dᶜ), W̄ con doblete de Y = −½ (H_d o L) y
  singlete neutro, F̄ neutro.

El mismo término hace dos trabajos. Con el valor esperado de un doblete da las masas de los quarks.
Con el del singlete neutro de W̄ (que rompe el SU(3) débil a SU(2)) da masa a los tres pares
vectoriales (3,1)₋₁⁄₃ + (3̄,1)₁⁄₃.

Además están permitidos por las tres reglas: T(θ³)·T̄(plano 2)·(singlete neutro o adjunto de θ³) y
T(plano 1)·T̄(plano 2)·adjunto(plano 3). Así, T̄ puede emparejarse con una combinación de los dos T
y queda un T ligero. *Estado: numerical para el recuento; las reglas son condiciones necesarias.*

## 4. R6003 (sustituido por R6009): lectura — una jerarquía de masas sale de la textura

Sea h_j el valor del doblete de W̄_j y φ_k ∈ ℂ³ el del antitriplete de familia F̄_k. La matriz de
masas up es M_{f i} = Σ λ_ijk h_j (φ_k)_f sobre i, j, k distintos. Con valores genéricos:

| dobletes h_j encendidos | F̄_k encendidos | rango de M |
|---|---|---|
| 1 | 1 | 1 |
| 1 | 2 | 2 |
| 1 | 3 | 2 |
| 2 | 3 | 2 |
| 3 | 3 | 3 |

Con un solo doblete de Higgs ligero y una sola dirección de ruptura de la simetría de familia,
**exactamente un quark de tipo up recibe masa**. Una segunda dirección da el segundo. El tercero
queda sin masa a este orden. Es una jerarquía pesada–media–ligera sin ajustar números, y lo mismo
vale para los bloques down. *Estado: heuristic.* Falta: los coeficientes λ (amplitudes), la fase
absoluta de las simetrías derechas (sección 6; para el caso simétrico véase arXiv:1301.2322), y que la masa del top pide ⟨F̄⟩ cerca de la escala de la
cuerda.

## 5. R6004: los leptones

ε·W̄_a·W̄_b·W̄_c·S con S un singlete de θ³ (grupo puntual 1 + 1 + 1 + 3; mismo momento H que
antes). Hay 3 ternas con un singlete totalmente neutro y una por cada uno de los 6 singletes
cargados. Siempre entra un antitriplete de Y = +⅔ y dos de −⅓: contiene L·eᶜ·H_d y H_u·L·ν. Con el
singlete neutro, cada eᶜ se acopla a un único par. *Estado: numerical (recuento).*

## 6. R6005: las simetrías puramente derechas no recortan la textura

La pregunta era si alguna regla más fina (la «paridad» del plano 3) borra entradas de las 18. Una
simetría R sale de un automorfismo de la red de Narain que actúa solo a la derecha, conmuta con el giro
y deja fija la red invariante I. En este modelo los generadores comprobados son el giro de ⅓ del
plano 2 (κ) y el signo −1 en los planos 1 y 3 (ρ).

En el sector θ no hay degeneración de puntos fijos: det′(1 − θ) = 2304 = det I, así que d² = 1 y cada
carga p ∈ I* + h es un estado propio. Escribiendo λ·O − λ = μ(1 − θ), con μ en la red, sale

    φ(p + Pλ)/φ(p) = ± c(λ) · exp(−2πi p·Pμ(λ)),

es decir, φ es una función cuadrática de la carga. Los signos y caracteres lineales no se fijan, pero se
cancelan cuando la carga total está fijada. Control: para O = θ la forma debe ser la norma p²/2 (φ es
exp 2πi L₀), y sale exactamente.

Resultado: **las 18 ternas tienen la misma fase** bajo κ y bajo ρ, en los ocho desplazamientos. El test no
es trivial: sobre las 729 ternas aparecen las tres fases de κ y las dos de ρ. Por tanto estas simetrías
permiten la textura entera o la prohíben entera, y no pueden borrar entradas sueltas. La sección 8 decide
entre las dos opciones. *Estado: numerical*; la fórmula de φ se
deduce aquí y se comprueba con O = θ.

## 7. R6006: el giro de ⅓ del plano 3 no es una simetría

El plano 3 derecho es una red A₂(2) sin raíces dentro de D₄ (la misma A₂(2) de los cuatro planos). Su giro
de ⅓ es una trialidad de D₄: solo, no es un automorfismo de la red de Narain. Con un giro de ⅓ en los dos
A₂ fijos de los bloques espectadores sí lo es (dos soluciones, inversas entre sí), y mueve 2 de las 12
direcciones de I. Pero el desplazamiento h no se conserva en ninguno de los ocho modelos. Así que este
compañero no da ni una regla R nueva ni relaciones entre las seis constantes λ de cada bloque. No se han
buscado compañeros más generales. *Estado: numerical.*

## 8. R6007–R6008: la conservación exacta del momento derecho

**El método.** La red derecha es A₂ ⊕ D₄. Sobre ella el giro es el elemento de Coxeter de A₂ (plano 2,
ángulo ⅓) por el de D₄ (planos 1 y 3, ángulos ⅙ y ½). Un elemento de Coxeter es conjugado, dentro del
álgebra de corrientes de nivel 1, al desplazamiento ρ/h: ρ/3 para A₂ (h = 3) y ρ/6 para D₄ (h = 6). En ese
sistema rotado todo estado bosónico derecho es una exponencial con momento definido, y en un correlador la
suma de momentos es cero de forma exacta. Esto contiene las reglas κ y ρ de la sección 6 y además fija
la fase absoluta que faltaba.

| Estado | A₂ | D₄ |
|---|---|---|
| θ¹ | ρ/3 − ω_c, 3 clases, norma 2/9 | ρ/6 − ω_c, 4 clases, norma 7/18 |
| θ³ | 0 | los 2 vectores más cortos de ρ/2 + clase, norma ½ |
| ∂X derecho del plano 3 | — | raíces de altura 3 módulo 6 |

Las clases se leen de las formas de R6005: la de κ tiene rango uno sobre F₃ (B = ⅔ c cᵀ) y la de ρ es
alternada de rango dos sobre F₂.

**R6007.** Tres momentos ρ/3 − ω_c suman cero si y solo si las tres clases son distintas. En los 144 casos
las etiquetas (i, j, k) de cada terna son justo esas tres clases. **La regla «los tres distintos» es la
conservación del momento en el plano de ⅓**, y las etiquetas son sus tres puntos fijos.

**R6008.** En D₄ las 18 ternas también tienen tres clases distintas. Ese patrón conserva el momento sin
insertar nada y nunca con un ∂X del plano 3. Pero el momento H exige exactamente un ∂X del plano 3. Las dos
condiciones son incompatibles: **el término cuártico de los quarks es cero**. Los términos cuárticos de los
leptones (sección 5) también se anulan: con el singlete neutro falla A₂ y con los cargados falla D₄.
*Estado: numerical* (comprobado en los ocho desplazamientos; el argumento es exacto a nivel árbol).

## 9. R6009: la textura vuelve con un campo más

A grado 5 el momento H pide dos ∂X, y con dos sí se conserva el momento. Los términos permitidos con un
antitriplete de cada factor son T(θ³)·C̄·W̄·F̄·X con X un módulo o un adjunto del plano 3, y
T(plano 1)·C̄·W̄·F̄·X con X un singlete neutro o un adjunto de θ³. El patrón de clases es el mismo, así
que la cuenta de rangos de la sección 4 se mantiene. Lo que cambia es el tamaño: toda masa de quark lleva un
valor esperado más dividido por la escala de la cuerda. *Estado: heuristic.*

## 10. R6010: ¿se desacoplan los estados extra?

> **Corrección (22-12, R6016).** La regla completa del momento anula todos los términos cuárticos y parte de los de
> grado 5 sin campos θ¹, que aquí no se filtraron. Los rangos correctos a grado 5 son: con todos los valores neutros
> Q 3, D 6, dobletes 5, **singletes ±1: 0**, octetes 2, tripletes 2; sin W₃: 3, 3, 2, **0**, 2, 2. A grado 4 no hay
> ninguna masa nueva. Las dos parejas de carga ±1 no se desacoplan hasta grado 5. La tabla de abajo es la antigua.

Se construyeron todos los términos de grado 3 a 5 permitidos (cargas, grupo puntual, momento H, invariantes
de su(3)³) y se quitaron los que violan la sección 8: de 81 contracciones cuárticas con campos θ¹ no queda
ninguna, y de 675 de grado 5 quedan 270. Con coeficientes y valores esperados genéricos, los rangos son
(número de pares con masa; entre paréntesis, los necesarios para quedarse con tres familias):

| Pareja | con todos los valores neutros, grado ≤ 3 / 4 / 5 | sin los neutros de W̄, ≤ 3 / 4 / 5 |
|---|---|---|
| Q + conj. (3) | 3 / 3 / 3 | 3 / 3 / 3 |
| D(−⅓) + conj. (6) | 3 / 3 / 6 | 3 / 3 / **3** |
| dobletes (5 − n Higgs) | 0 / 2 / 5 | 0 / 2 / **2** |
| singletes ±1 (2) | 0 / 0 / 2 | 0 / 0 / 2 |
| octetes (2) | 0 / 2 / 2 | 0 / 2 / 2 |
| tripletes débiles (2) | 0 / 2 / 2 | 0 / 2 / 2 |

Con todos los valores neutros quedan exactamente tres familias, pero ningún par de Higgs ligero. Los rangos
son iguales en los ocho desplazamientos. No se ha demostrado que esos valores sean F-planos: en un vacío
real los rangos solo pueden bajar. Los términos sin campos θ¹ no se han pasado por el filtro del momento
derecho. *Estado: numerical.* Detalle del estudio de partida, hecho antes de la sección 8:
[`exotics/REPORT.md`](../agents/opus-5.5-high/exotics/REPORT.md).

## 11. R6011: una dirección que la supersimetría prohíbe

Para romper el SU(3) débil con un triplete hace falta la componente neutra W₃ de los seis antitripletes
débiles con carga abeliana q·y = −⅓. Todos los demás valores neutros tienen q·y = 0. Como no hay ningún U(1)
anómalo (R6000), nada compensa el potencial D:

    D_(q·y) = −⅓ Σ |W₃|²  ⇒  W₃ = 0 en todo vacío supersimétrico con valores neutros.

Consecuencia exacta: queda sin romper un U(1)′ además de la hipercarga hasta la escala en que se rompe la
supersimetría o la fuerza electrodébil. Mientras tanto, esa simetría mantiene sin masa, a todo orden, tres
parejas de quarks de carga −⅓ y tres parejas de dobletes. El contenido ligero es entonces el de tres familias
de 27 estados: 9 de T, 9 de los antitripletes de color y 9 de los débiles, como en la trinificación.
*Estado: numerical* para las cargas; el paso a U(1)′ es un argumento de teoría de campos. Tener partículas
extra es una pregunta abierta, no un defecto: esta lectura predice un bosón Z′ y quarks vectoriales de carga
−⅓ ligados a la escala de ruptura de la supersimetría.

## 12. R6012: una dirección plana con el Modelo Estándar y un solo U(1)′

> **Corrección (22-12, R6016).** La planitud y el grupo se mantienen. Las parejas de carga ±1 **no** ganan masa a grado 5.

**La pregunta.** Los rangos de la sección 10 usan valores genéricos, que no son un vacío. ¿Hay valores que
anulen a la vez los potenciales D y F?

**El método** ([`e6_flat_directions.py`](../agents/opus-5.5-high/scripts/e6_flat_directions.py)). Un
conjunto V de campos es F-plano para cualquier valor de los coeficientes si ningún monomio permitido tiene
todos sus campos menos uno dentro de V. Hasta grado 5 eso da 130 condiciones mínimas sobre 31 campos neutros.
Junto con la planitud D forman un único problema lineal entero. Después se resuelve con aritmética exacta la
planitud D completa: cada antitriplete de familia va en una dirección de la base, de modo que Σ F F† es
diagonal, y se exige que sea proporcional a la identidad.

**Resultado.** Los ocho desplazamientos tienen una dirección así con:

* **grupo SU(3) × SU(2) × U(1)_Y × U(1)′**, el mínimo que permite R6011. La fuerza de familia se rompe entera
  y el SU(3) débil se rompe a SU(2) × U(1) con su adjunto;
* las tres parejas Q con masa a grado 3 y las dos parejas de carga ±1 a grado 5;
* **sin masa hasta grado 5:** tres parejas de quarks de carga −⅓, tres de dobletes, dos octetes de color,
  dos tripletes débiles y los dobletes de los adjuntos débiles (una de esas parejas la absorben los bosones
  del SU(3) débil roto).

El número de U(1) extra depende de la dirección: en las examinadas va de 1 a 3. *Estado: numerical* (reglas
de selección hasta grado 5; planitud D exacta).

## 13. R6013: el grado 6 estropea esa dirección y deja otra más pobre

> **Corrección (22-12, R6016).** Las parejas de carga ±1 tampoco ganan masa aquí. La sección 17 da una dirección mejor.

En la dirección canónica de la sección 12 aparecen a grado 6 términos permitidos con tres campos de familia,
por ejemplo S·F̄·F̄·F̄·M·M, que pasan la regla del momento derecho. Con coeficientes genéricos dan una fuerza F
distinta de cero. Con las condiciones de grado 6 incluidas (277 en total) sigue habiendo una dirección plana
en los ocho desplazamientos ([`e6_flat_degree6.py`](../agents/opus-5.5-high/scripts/e6_flat_degree6.py)),
pero solo admite tres antitripletes de familia y **deja cuatro U(1) extra**, el mínimo encontrado con esa
elección de singletes. Ganan masa las parejas Q y las de carga ±1; lo demás sigue ligero.

Los términos con 3 + 3 o 6 + 0 campos torcidos no están cubiertos por la regla del momento y se cuentan como
presentes, así que la planitud es una afirmación prudente. No se excluye que en la dirección de la sección 12
los términos se cancelen entre sí para valores especiales. *Estado: numerical.*

## 14. R6014: una dirección alineada, plana a grado 6 sin cancelaciones, con un solo U(1)′

> **Actualización (22-12, R6016).** Los términos s₁s₂s₇·ε(F̄F̄F̄) y los de seis F̄ se anulan, así que las columnas no
> necesitan ser paralelas: valen las 36 orientaciones relativas. Los dos octetes, los dos tripletes y los dos dobletes
> adjuntos ganan masa contando solo términos permitidos. De las 63 componentes neutras, 28 ganan masa y 20 quedan planas
> (antes 43 y 5). Tampoco hay uᶜdᶜdᶜ.

El programa entero de las secciones 12 y 13 decide campo a campo y no ve en qué dirección de familia apunta
cada antitriplete. Con las direcciones aparece algo mejor
([`e6_aligned_vacuum.py`](../agents/opus-5.5-high/scripts/e6_aligned_vacuum.py)).

En el desplazamiento canónico hay tres invariantes neutros que usan cada uno de los nueve antitripletes F̄_i una
sola vez,

s₁·ε(F̄₁,F̄₄,F̄₈),  s₂·ε(F̄₂,F̄₃,F̄₇),  s₇·ε(F̄₀,F̄₅,F̄₆),

y los términos peligrosos de grado 6 son s₁s₂s₇·ε de las ternas {0,3,8}, {1,5,7}, {2,4,6}, más los de seis F̄.
Las dos particiones de los nueve campos son **filas y columnas de un cuadrado 3 × 3**:

| | dirección 1 | dirección 2 | dirección 3 |
|---|---|---|---|
| s₁ | F̄₈ | F̄₁ | F̄₄ |
| s₂ | F̄₃ | F̄₇ | F̄₂ |
| s₇ | F̄₀ | F̄₅ | F̄₆ |

Si cada fila es un marco ortogonal, las condiciones D de familia se cumplen. Si cada columna es paralela, los
términos peligrosos se anulan con sus primeras derivadas, porque ε de vectores paralelos es cero dos veces.
Hay una sola asignación así, salvo renombrar las direcciones.

* **F:** ningún monomio de W hasta grado 6 tiene menos de dos componentes apagadas. F = 0 término a término, para
  cualquier valor de los coeficientes. Singletes neutros, módulos y adjuntos se quedan en cero.
* **D:** añadiendo una pareja de singletes del plano 2 (U2₁, U2₆) hay solución exacta con |vev|² ∈ {1, 2}. dot
  halló de forma independiente el mismo soporte D-plano de nueve antitripletes más dos singletes (7b06344d); aquí
  se añaden los tres s y la condición F.
* **Grupo:** queda SU(3) × SU(2) × U(1)_Y × U(1)′, el mínimo de R6011. Sin la pareja queda una U(1) más.
* **Neutros:** de las 63 componentes neutras, 15 las absorben las fuerzas rotas, 43 ganan masa y quedan 5 planas.
* **Exóticos con masa a grado 6:** tres parejas Q, tres D, los dos octetes, los dos tripletes débiles y los dos
  dobletes de los adjuntos. Siguen sin masa tres parejas D y tres de dobletes (protegidas por U(1)′) y las dos de
  carga ±1. Contando solo los términos cubiertos por la regla del momento ganan masa un octete, un triplete y una
  pareja de dobletes adjuntos, no dos.
* Vale en los ocho desplazamientos, con una sola alineación en cada uno.

**Límite.** Los propios invariantes s·ε(F̄F̄F̄), solos o por un módulo, los permiten las cargas; los elimina la regla
del momento derecho (sección 8). Desde grado 7 no hay regla: cargas, grupo puntual y momento H ya permitirían un
tirón de U1 o U2 a grado 7, y el cuadrado de los invariantes a grado 8. *Estado: numerical (planitud por reglas de
selección; masas con coeficientes al azar).*

## 15. R6015: masas de quarks y número bariónico tiran en sentidos opuestos, y una rama que concilia bastante

> **Actualización (22-12, R6016).** El término T·T·T·F̄·F̄·F̄ que quedaba abierto es cero. La sección 17 da una dirección
> mejor que la de aquí.

Los términos cúbicos efectivos sobre cada dirección se obtienen dejando tres campos sin encender
([`e6_yukawa_vacuum.py`](../agents/opus-5.5-high/scripts/e6_yukawa_vacuum.py)).

**La dirección alineada de la sección 14 no da masa a los quarks.** Hasta grado 6 no hay ningún T·C̄·W̄: ni yukawas ni
Q·L·dᶜ. Las cargas los permitirían desde grado 7 (con la T del plano 1) y grado 8 (con la de θ³). Hay tres términos
uᶜdᶜdᶜ a grado 6, de los que la regla del momento no cubre. Falta un campo neutro del plano 3 (R6009).

**Con el adjunto débil A0 del plano 3 encendido** hay otra familia de direcciones. El programa entero se rehace con una
variable por componente (49 variables, 2347 condiciones). En los ocho desplazamientos hay solución con el adjunto débil
A0_w, seis antitripletes de familia y cuatro singletes cargados: D exacta con enteros |vev|² ∈ {1, 2, 3, 4}, F = 0 hasta
grado 6 para cualquier coeficiente, y **dos U(1) extra** (U(1)′ y otra).

* **Q ligeros en el sitio correcto.** El término cúbico T(plano 1)·T̄·A0_w hace pesada esa pareja a grado 3. Los tres Q
  ligeros quedan en la T de θ³, que es la que tiene los yukawas.
* **Yukawas.** Seis términos Q·uᶜ·H a grado 5 y doce Q·dᶜ·H (seis a grado 5 y seis a grado 6). Con un solo Higgs la
  matriz up tiene rango 2: dos quarks con masa y uno sin ella.
* **Ningún uᶜdᶜdᶜ hasta grado 6.** A grado 5 la razón es sencilla: C̄C̄C̄ no tiene índice débil, así que un solo A0_w
  entra como traza y se anula, mientras que T·C̄·W̄·F̄ sí tiene dónde contraerlo. Las cargas lo permiten desde grado 7.
* **Lo que queda abierto.** Hay un término T·T·T·F̄·F̄·F̄ de grado 6 que la regla no cubre. Contiene Q·Q·D y, junto con
  D·uᶜ·eᶜ (dentro de T·C̄·W̄), violaría el número bariónico. El protón **no está protegido** mientras no se decida.
* **Precio.** Esta rama limpia menos que la de la sección 14: solo tres parejas Q y tres D ganan masa hasta grado 6. Los
  octetes, los tripletes, los dobletes y las parejas de carga ±1 siguen ligeros.
* Encender además un campo neutro de θ³ (S3₃, S3₄ o un adjunto A3) solo permite tres antitripletes de familia; con cuatro o
  más el programa es infactible (desplazamiento canónico).

*Estado: numerical (reglas de selección; rangos con coeficientes al azar).*

## 16. R6016: la regla del momento derecho para cualquier término

La sección 8 solo cubría tres θ¹ y un θ³. La misma suma de momentos vale para cualquier número de campos
(`right_momentum_ok`, con el número de θ³ como argumento; de los θ³ se admite cualquier clase, así que la regla es
necesaria, no suficiente).

* **Sin campos θ¹.** Pasan los 22 términos cúbicos y **no pasa ningún cuártico**. Es lo que se espera por herencia: esos
  correladores a nivel árbol son los de la teoría madre con más supersimetría, cuyo superpotencial es cúbico. Es una
  comprobación independiente de la regla. A grado 5 y 6 todavía deja pasar algunos que esa herencia quitaría.
* **Tres θ¹ y tres θ³ (grado 6).** Pasan si y solo si las tres clases de A₂ son distintas: otra vez los tres puntos
  fijos de R6007. Quedan fuera los nueve T·T·T·C̄C̄C̄ / W̄W̄W̄ / F̄F̄F̄ y los uᶜdᶜdᶜ·s·s·s.
* **Seis θ¹ (grado 6).** No pasa ninguno de los 99. Prueba: p·ρ ≡ −2/3 (mod 3) para los cuatro estados θ¹ de D₄, y
  seis suman −4 ≡ 2 (mod 3). El momento H pide dos ∂X del plano 3, raíces de altura 3 ≡ 0 (mod 3). El total no
  puede ser cero.

*Estado: numerical* (el argumento es exacto a nivel árbol; comprobado en los ocho desplazamientos).

## 17. R6017: todo a la vez: SM × U(1)′, yukawas y número bariónico conservado hasta grado 6

Con la regla completa el programa entero por componentes baja de 2347 a 1249 condiciones y encuentra, en los ocho
desplazamientos, una dirección con **los nueve antitripletes de familia (tres por dirección), los dos módulos, los
adjuntos débil y de familia de θ³ y del plano 3, dos singletes neutros de θ³ y una pareja del plano 2**:

* D exacta con |vev|² ∈ {1, 2} para los campos cargados; F = 0 hasta grado 6 para cualquier coeficiente;
* grupo **SU(3) × SU(2) × U(1)_Y × U(1)′**, el mínimo de R6011;
* **yukawas de quarks a grado 5**, proyectados sobre los tres Q ligeros (mezcla de las dos T): con un solo doblete de
  Higgs la matriz up tiene rango 2 en los tres casos, y con una combinación genérica de los tres, rango 3. La down tiene rango 3;
* **ningún término que viole el número bariónico hasta grado 6**: ni uᶜdᶜdᶜ ni Q·Q·D, ni los de cuatro campos ligeros QQQL y
  uᶜuᶜdᶜeᶜ. Q·L·dᶜ sí existe, así que el número leptónico no se conserva. Las cargas permitirían uᶜdᶜdᶜ desde grado 7;
* **precio:** solo ganan masa las tres parejas Q y tres D. Siguen ligeros tres parejas D, los dobletes, los octetes, los
  tripletes y las parejas de carga ±1.

Script: [`e6_yukawa_vacuum.py`](../agents/opus-5.5-high/scripts/e6_yukawa_vacuum.py). *Estado: numerical (reglas de
selección; rangos con coeficientes al azar; no hay amplitudes calculadas).*

## 18. R6018: una simetría R de orden 3 sostiene ese vacío a todo orden, protege al protón y deja sin masa a los leptones cargados

**La simetría.** La regla del momento en A₂ se reduce, módulo 3, a una carga por campo:

    R = (altura en A₂) − (momento H en el plano 2)  mod 3,   R(W) = 1.

Vale 1 para los θ¹ de la clase 0 de A₂ y para los campos del plano 2, y 0 para los demás. En la dirección de la sección 17
los campos encendidos con R = 1 se compensan con una rotación u(1)¹², así que el vacío conserva una Z₃ de tipo R. La
condición es una congruencia sobre las soluciones enteras de la neutralidad de carga; se cumple exactamente en los ocho
desplazamientos. En el canónico, tras la rotación:

| T (θ³, plano 1) | T̄ | C̄ (uᶜ, dᶜ, D̄) | W̄ (L, H, eᶜ) | adjuntos, F̄, M, S₃ neutros | seis S₃ cargados, tres U1 | W |
|---|---|---|---|---|---|---|
| 0 | 1 | 1 | 0 | 0 | 1 | **1** |

En cuatro desplazamientos la tabla sale desplazada por la U(1)′ (C̄ y W̄ con R = 2); los operadores invariantes gauge tienen el
mismo valor. Las anomalías mixtas con el SU(3) de color y el SU(3) débil se anulan módulo 3 en los ocho.

**Consecuencias, a todo orden en los campos (nivel árbol, supersimetría sin romper).**

* *Vacío.* Los campos encendidos tienen R = 0 y W tiene R = 1, así que **W = 0 y dW = 0 a lo largo de ellos a cualquier
  grado**. Solo podrían recibir fuerza F los nueve neutros con R = 1, y por cargas y direcciones no antes de grado 10. A grado
  7 se ha comprobado término a término: no hay ninguna. Los nueve tienen masa a grado 6 (rango 9 con coeficientes al azar).
  Si los valores del vacío son de tamaño ε, la fuerza es ~ε⁹ y la masa ≳ ε⁴; el desplazamiento que la compensa es ~ε⁵ ≪ ε.
  Por el teorema de la función implícita hay una solución F = 0 cercana, y la D se recupera con una transformación gauge
  compleja. Resultado: un vacío supersimétrico a todo orden con W = 0, para coeficientes genéricos y ε pequeño.
* *Protón.* uᶜdᶜdᶜ (R = 3 ≡ 0), Q·Q·D (0), QQQL y uᶜuᶜdᶜeᶜ (0 en el canónico) están prohibidos a todo orden.
* *Quarks.* T·C̄·W̄ tiene R = 1: los yukawas están permitidos.
* **Leptones cargados: problema.** L·H_d·eᶜ sale de ε·W̄W̄W̄, con R = 0. Está prohibido a todo orden. En esta dirección el
  electrón, el muón y el tau no tienen masa mientras la supersimetría no se rompa.
* *Exóticos.* Octetes, tripletes débiles y parejas de carga ±1 tienen términos de masa con R = 0, prohibidos a todo orden.
  Necesitan que la simetría se rompa, por ejemplo junto con la supersimetría.

**Por dónde seguir.** Los leptones y uᶜdᶜdᶜ tienen la misma carga R porque W̄ y C̄ son intercambiables en la tabla. Los distingue el
adjunto débil, que entra como traza en C̄C̄C̄ y no en W̄W̄W̄. En la dirección de la sección 15, donde esta Z₃ está rota por S₃ cargados,
hay dos L·H·eᶜ a grado 5 y ningún uᶜdᶜdᶜ hasta grado 6.

Script: [`e6_all_orders.py`](../agents/opus-5.5-high/scripts/e6_all_orders.py), [`e6_degree7.py`](../agents/opus-5.5-high/scripts/e6_degree7.py).
*Estado: numerical* (la congruencia y las cargas son aritmética exacta; el rango usa coeficientes al azar; el paso a todo
orden es un argumento, no una prueba formal; no se han calculado amplitudes).

## 19. R6019: una dirección con masas para todos los quarks y leptones cargados, plana a todo orden, pero sin protección del protón

Encendiendo los S₃ cargados y el adjunto débil del plano 3 aparece una segunda familia de vacíos. En el desplazamiento canónico:

    S3_1, S3_2, S3_7;  U2_1, U2_6;  A0_1 (adjunto débil);  X2_0…X2_8 en las direcciones 2,1,0,0,1,2,2,0,1.

* D exacta con |vev|² ∈ {1, 2}; grupo SM × U(1)′. Existe en los ocho desplazamientos.
* **Simetría que queda.** Se calcula el grupo Z¹⁴ ⊕ Z₃ ⊕ Z₆ (cargas u(1)¹², pesos de familia, carga R de la sección 18, torsión) módulo
  los campos encendidos, por la forma de Smith. W no es neutro en el cociente: queda una simetría R. Por eso W = 0 a lo largo
  de los campos encendidos a cualquier grado.
* **Planitud.** Solo pueden recibir fuerza F los neutros en la clase de W. Son seis: tres S₃ y los tres U1. A grado 7 los seis la
  reciben de verdad, y los seis tienen masa a grado ≤ 6 (rango 6 de 6), así que la absorben. Es el mismo argumento de función implícita de la
  sección 18, con los mismos límites.
* **Yukawas** (grado 5 y 6): up de rango 2 con un doblete y 3 con una mezcla; down 2 y 3; leptones cargados 1 y 3. Los tres
  L·H·eᶜ aparecen a grado 6.
* **μ prohibido.** Ningún H_u·H_d tiene la clase de W: los dobletes no reciben masa a ningún grado sin romper la simetría.
* **Protón: sin protección.** Hay tres uᶜdᶜdᶜ, también a grado 6. Son los gemelos de los tres L·H·eᶜ (sección 20).
* Siguen sin masa a todo orden los octetes, los tripletes débiles y las parejas de carga ±1.

Script: [`e6_lepton_vacuum.py`](../agents/opus-5.5-high/scripts/e6_lepton_vacuum.py). *Estado: numerical* (clases exactas; rangos con coeficientes al azar;
el paso a todo orden es un argumento; no hay amplitudes).

## 20. R6020: ninguna simetría separa la masa de los leptones de los términos uᶜdᶜdᶜ

**Gemelos.** De los 45 tríos uᶜdᶜdᶜ (tres antitripletes X0) y los 45 L·H·eᶜ (tres X1), 27 de cada clase se corresponden uno a uno con un mapa de índices.
Coinciden en las doce cargas, la torsión, el momento H, la clase de A₂ y la de D₄. En el canónico el mapa es
X0_{3,4,5} → X1_{6,7,8}, X0_{6,7,8} → X1_{0,1,2}, X0_{0,1,2} → X1_{3,4,5}. Ninguna regla abeliana distingue a dos gemelos, sea cual sea
el vacío. Se comprueba en los ocho desplazamientos. El recuento 27 de 45 es el mismo en las 18 lecturas de hipercarga de cada uno (144 casos); la búsqueda de vacíos de
abajo se ha hecho solo con la primera lectura.

**Los otros 18.** Un L·H·eᶜ sin gemelo podría estar permitido en un vacío donde todos los uᶜdᶜdᶜ estuvieran prohibidos. Existen simetrías Z₃ᴿ así, si se
miran solas: 324 de 177147 prohíben los 45 uᶜdᶜdᶜ y permiten nueve L·H·eᶜ. Pero hay que sostenerlas con un vacío. Las 216 que
además permiten los yukawas de los quarks tienen un soporte D‑plano que deja otras U(1) sin romper, y esas U(1) prohíben los L·H·eᶜ.

La búsqueda general no fija el orden de la simetría. Un conjunto D‑plano genera un grupo de cargas (los inversos salen de
Σ nᵢqᵢ = 0 con nᵢ > 0), y ampliar el conjunto solo permite más términos. Un programa entero busca un conjunto D‑plano que
complete el L·H·eᶜ dado; cada uᶜdᶜdᶜ que también se complete añade un corte. **Con los 18 tríos el programa termina sin solución en ninguno de los ocho desplazamientos.**

> En este modelo, si el vacío es D‑plano y su simetría permite la masa de algún lepton cargado, también permite algún uᶜdᶜdᶜ.

Límites: exponentes de los campos del vacío ≤ 9 en el término leptónico y cociente entre |vev|² ≤ 50. «Permitido» quiere decir por simetría; no dice a qué grado aparece ni con
qué coeficiente.

**Qué salidas quedan.**
1. *Tamaño.* El adjunto débil de traza cero entra una vez en L·H·eᶜ y al menos dos en uᶜdᶜdᶜ, porque allí solo cuenta su
   traza. Eso da un cociente ~a², con a el valor del adjunto, no una prohibición. En la dirección R6019 ni siquiera ocurre: los dos salen a grado 6.
2. *Número leptónico.* uᶜdᶜdᶜ solo no desintegra el protón en leptones; hace falta además Q·L·dᶜ. Si el vacío distinguiera L de H_d,
   bastaría. La sección 21 lo descarta para los tres leptones a la vez.
3. *Sabor.* El uᶜdᶜdᶜ gemelo podría contener solo quarks pesados o exóticos.

Scripts: [`e6_udd_lhe_pairing.py`](../agents/opus-5.5-high/scripts/e6_udd_lhe_pairing.py),
[`e6_proton_lepton_lock.py`](../agents/opus-5.5-high/scripts/e6_proton_lepton_lock.py), [`e6_z3_scan.py`](../agents/opus-5.5-high/scripts/e6_z3_scan.py). *Estado: numerical* (emparejamiento exacto; la
inexistencia la da un programa entero en coma flotante, no una prueba formal).

## 21. R6021: una simetría puede separar del Higgs a dos leptones, no a los tres

Se usa el mismo programa de cortes (desplazamiento canónico). Se eligen n dobletes L entre los seis W̄ y se pide un conjunto D‑plano que

* permita Lᵢ·H·eᶜᵢ para cada i con tres eᶜ distintos, un Q·dᶜ·H y un Q·uᶜ·H_u. El H de cada término es cualquier doblete que no sea lepton, y puede
  cambiar de un término a otro;
* prohíba todos los Q·Lᵢ·dᶜ y Lᵢ·Lⱼ·eᶜ.

| leptones que se separan | leptones con masa | asignaciones con solución |
|---|---|---|
| 1 | 1 | 18 de 18 |
| 2 | 2 | 30 de 90 |
| 3 | 3 | **0 de 120** |
| 3 | 2 | **0 de 360** |

Con dos leptones hay soluciones solo si vienen de mitades distintas, y los ejemplos encontrados conservan varias U(1) extra. No basta para el protón:
el tercer doblete contiene un neutrino, así que un Q·L₃·dᶜ sigue abriendo canales con neutrino aunque el tau pese más que el protón.

*Contraste.* Para un solo Higgs y los tres leptones de la mitad opuesta, ninguna de las 177147 simetrías de orden 3 cumple la lista, con cualquier contenido del
vacío. Es una comprobación independiente del programa entero.

**Conclusión de las secciones 20 y 21.** En este modelo, a nivel árbol y con leptones en los W̄, ninguna simetría del vacío D‑plano da masa a los leptones cargados y a
la vez protege al protón por número bariónico, ni por número leptónico de los tres dobletes. Quedan el tamaño de los coeficientes y el sabor.

Script: [`e6_lepton_number.py`](../agents/opus-5.5-high/scripts/e6_lepton_number.py). *Estado: numerical*, con los límites de la sección 20; solo el desplazamiento canónico.

## 22. R6022: qué escalas pide el vacío de la sección 19

**Quién aparece en los términos peligrosos.** En R6019 los dᶜ y los W̄ se organizan en dos mitades, X = X0_{3,4,5}, Y = X0_{6,7,8}, A = X1_{0,1,2}, B = X1_{6,7,8}. Los
términos T3·dᶜ·W̄ son X–B e Y–A a grado 5 (seis de cada), y X–A e Y–B a grado 6 (tres de cada). Los tres uᶜdᶜdᶜ toman siempre un dᶜ de X y otro de Y. Si un
singlete W3 de A toma valor, da masa a los Y junto con los D; los dᶜ ligeros quedan en X y su masa viene de H ∈ B. A primer orden,
cada uᶜdᶜdᶜ contiene entonces un Y pesado. No basta: los términos de grado 6 mezclan X con Y, y el Y pesado lleva a la vez uᶜdᶜY y
Q·L·Y. La supresión es solo un factor del orden del tamaño del vacío ε, o la masa de Y.

**Protón.** Un escalar de masa m_S que une uᶜdᶜdᶜ (λ″) con Q·L·dᶜ (λ′) da un operador λ′λ″/m_S². Con τ(p → e⁺π⁰) > 2,4·10³⁴ años
([arXiv:2010.16098](https://arxiv.org/abs/2010.16098)):

| λ′ · λ″ | m_S mínima |
|---|---|
| 1 | 6·10¹⁵ GeV |
| 10⁻⁴ (como tau × bottom) | 6·10¹³ GeV |
| 3·10⁻¹¹ (como electrón × down) | 3·10¹⁰ GeV |

Con m_S = 1 TeV haría falta λ′λ″ < 3·10⁻²⁶. Como los uᶜdᶜdᶜ salen al mismo grado que las masas de los leptones, no hay motivo para un número así. **Este vacío pide que
los compañeros escalares pesen al menos 10¹⁰–10¹⁴ GeV**, según el sabor.

**Unión de las tres fuerzas.** k₃ = k₂ y k_Y/k₂ = 5/3, así que los tres α⁻¹ deberían coincidir, salvo umbrales. A un lazo, con el contenido que R6019 deja sin masa
(tres familias, tres 5 + 5̄, una pareja de dobletes del adjunto, dos octetes, dos tripletes débiles, dos parejas de carga ±1), b = (12, 8, 6):

| m_S | contenido de R6019: desajuste de α₃⁻¹ | sin octetes, tripletes ni carga ±1 |
|---|---:|---:|
| 10³ GeV | −6,3 (acoplamiento no perturbativo antes) | −0,6, a 10¹⁶ GeV |
| 10⁷ GeV | −6,0 | −2,6 |
| 10¹¹ GeV | −5,7 | −4,6 |

El contenido reducido se comporta como el MSSM, porque los tres 5 + 5̄ no cambian las diferencias entre las b. Pero solo une bien las fuerzas con m_S ~ TeV, justo donde
el protón lo prohíbe. **Las dos exigencias tiran en sentidos opuestos.** Harían falta umbrales grandes o masas muy distintas entre los exóticos.

Script: [`e6_scales.py`](../agents/opus-5.5-high/scripts/e6_scales.py). *Estado: heuristic*: órdenes de magnitud, un lazo, sin umbrales, elementos de matriz hadrónicos aproximados.

## 23. R6023: los otros seis representantes de la transposición, primera lectura

dot cubrió los 600 planos marcados con siete órbitas (commit a88fc73e). Aquí se lee el primer desplazamiento quiral de cada una con el motor exacto de Opus B. Las raíces gauge solo se
ven por su proyección sobre los seis ejes de la red I; una misma proyección puede esconder varias raíces. Las siete tienen 27 cargas de familia con índice 3, ningún taquión, N = 1 y anomalías nulas.

| órbita | det S | planos | vectores | conjuntos de raíces (norma proyectada) que cargan a las familias |
|---|---:|---:|---:|---|
| 0 (este modelo) | 1296 | 12 | 32 | 18 de norma 2/3: nueve tripletes |
| 1 | 144 | 192 | 32 | 6 de 1/3: tres pesos × 9 |
| 2 | 144 | 6 | 50 | 18 de 2/3, y además 6 de 4/3 |
| 3 | 144 | 162 | 42 | 10 de 2/3, y además 6 de 4/3 |
| 4 (excluida por dot) | 144 | 216 | 38 | 6 de 2/3, y además 6 de 4/3 |
| 5 | 1296 | 6 | 44 | dos A₂: (6 de 1/3 + 6 de 4/3) y 6 de 1/3 |
| 6 | 1296 | 6 | 50 | tres A₂: (6 de 1/3 + 6 de 4/3), 6 de 1/3 y 6 de 4/3 |

> **Corregido en la sección 24.** El patrón (3,3,3) de la órbita 6 es un efecto de la proyección. Lo que sigue se deja como se escribió.

**La órbita 6 es distinta en lo que importa.** Los 27 estados de θ¹ son triplete de los tres conjuntos A₂ a la vez, como un único (3,3,3). En nuestro modelo, θ¹ da los nueve
antitripletes de cada factor, que son los gemelos de la sección 20. En la órbita 6 los antitripletes que cancelan la anomalía tienen que venir de otro sitio, y no hay motivo para que los de
color y los débiles lo hagan del mismo modo.

*Límites.* No se conoce el álgebra completa ni sus niveles, ni la hipercarga, ni el contenido de θ², θ³ y θ⁴ bajo todo el grupo. Que la órbita 6 evite a los gemelos es una **idea por comprobar**.

Script: [`e6_orbit_spectra.py`](../agents/opus-5.5-high/scripts/e6_orbit_spectra.py). *Estado: numerical* (motor exacto, un desplazamiento por órbita).

## 24. R6024: todas las cargas de las siete órbitas, y la hipercarga

**Método.** Es la resolución toral de dot. El giro izquierdo se escribe como producto de elementos de Coxeter de pares A₂ ortogonales por un resto que los fija o los intercambia. Cada elemento de
Coxeter equivale a un desplazamiento, la suma de las dos raíces entre 3 (entre 6 en el par intercambiado). Así se ven las 14 direcciones de Cartan. El espectro proyectado coincide con el original en los
seis sectores de cada órbita, y las anomalías del Cartan entero se anulan. El color puede ser un su(3) o la diagonal de varios; el débil, un su(2) gauge o un su(2) regular o principal dentro de uno o varios factores; Y es
cualquier vector real que conmute con ambos. El índice exacto se busca así: los huecos del Modelo Estándar cuentan con signo menos, y en cada representación toda carga con índice positivo debe
coincidir con una de índice negativo. Cada coincidencia es una ecuación lineal, así que la búsqueda termina y es completa. No quedó ningún caso indeciso.

| Órbita | Álgebra | Inclusiones | Índice no abeliano | Primeros momentos | Tres familias exactas |
|---|---|---:|---:|---:|---:|
| 0 (R5031) | SU(3)₂³ × U(1)⁸ | 36 | 6 | 6 | **6** |
| 1 | SU(3)₂³ × U(1)⁸ | 36 | 6 | 6 | **6** |
| 2 | SU(3)₁² × SU(3)₂⁴ × U(1)² | 7084 | 225 | 150 | 0 |
| 3 | SU(3)₁² × SU(3)₂² × SU(2)₂² × U(1)⁴ | 1048 | 65 | 50 | 0 |
| 4 | SU(3)₁² × SU(3)₂² × U(1)⁶ | 232 | 15 | 0 | 0 |
| 5 | SU(3)₂⁴ × SU(3)₁ × U(1)⁴ | 1320 | 45 | 39 | **39** |
| 6 | SU(3)₁² × SU(3)₂⁴ × U(1)² | 7084 | 225 | 150 | 0 |

dot obtuvo por separado los resultados de las órbitas 1 a 4 (commits 251d369b, 370cba39, bf44aa87, 28e24025), con los mismos recuentos en las órbitas 1, 2 y 3. En la 4 coincide la exclusión.

**Corrección de R6023.** En la órbita 6, θ¹ no es un (3,3,3): son tres copias de (3,3)+(3,3)+(3,3). Además no admite hipercarga con tres familias. Se retira la esperanza de la sección 23.

**Las órbitas 0 y 1 tienen la misma tabla de cargas abelianas.** Hay un isomorfismo entre los dos grafos de cargas (vértices: multipletes cargados con su norma y multiplicidad; aristas: productos
escalares), en [`e6_orbit_same_charges.py`](../agents/opus-5.5-high/scripts/e6_orbit_same_charges.py), con todos los sectores juntos y el primer desplazamiento. No prueba que las dos teorías sean la misma, porque no compara momentos derechos ni acoplamientos.

**La órbita 5.** Factores A, B, C, D de nivel 2 y E de nivel 1. Los campos quirales son:

* θ¹: tres copias de (3_A,3_D) + (3̄_B,3_D) + (3̄_C,3_D), con cargas (1/6,−1/3), (1/6,1/6), (−1/3,1/6) bajo los dos primeros U(1);
* θ³: (3̄_A,3_B,3_C); dos copias de cada (A,B), (A,C) y (B,C) en versiones con carga; (3̄_D,3̄_E); adjuntos de A, B, C y D; 11 singletes.

Con color C y débil B (las seis elecciones ordenadas entre A, B y C son equivalentes) hay 529 espacios de hipercarga. En los de norma mínima, k_Y toma los valores 10/3, 43/12, 13/3, 67/12, 22/3, 37/3 y 58/3.
**Solo una deja todas las cargas eléctricas enteras** en los estados sin color, y tiene k_Y = 10/3, es decir sin²θ_W = 3/8. Las demás dan partículas de carga ±1/2 u otras fracciones. Con el débil en D ninguna de las 60 mínimas es entera.
En las familias con direcciones libres solo se ha mirado el punto de norma mínima.

En esa lectura Q, uᶜ y eᶜ vienen de θ³ y son un triplete de SU(3)_A. Las nueve dᶜ y los nueve L vienen de θ¹ y son tres tripletes de SU(3)_D. Toda carga U(1) es igual dentro de 10 = (Q, uᶜ, eᶜ) y dentro
de 5̄ = (dᶜ, L), salvo un múltiplo de Y, como en SU(5). Consecuencia: uᶜdᶜdᶜ, Q L dᶜ y L L eᶜ llevan siempre las mismas cargas, y al protón solo lo puede proteger una simetría que distinga H_d de L y de dᶜ.

Scripts: [`e6_orbit_toral.py`](../agents/opus-5.5-high/scripts/e6_orbit_toral.py), [`e6_orbit_embeddings.py`](../agents/opus-5.5-high/scripts/e6_orbit_embeddings.py) y [`e6_orbit5_hypercharge.py`](../agents/opus-5.5-high/scripts/e6_orbit5_hypercharge.py).
*Estado: numerical* (aritmética exacta sobre el espectro del motor; un desplazamiento por órbita).

## 25. R6025: en la órbita 5, una dirección plana en D deja tres 27 de E₆

**La dirección.** Lectura de la sección 24 (color C, débil B). Se encienden tres cosas con el mismo |v|²: una copia de (3_A,3_D) de θ¹, con valor v por la matriz unidad; el singlete de θ³ con carga (−1/2, 1); y el
singlete de θ⁰ que compensa el índice de copia. Todos los términos D se anulan. También los no abelianos, porque un valor proporcional a una matriz unitaria no tiene parte sin traza en ninguno de los dos factores.

**Lo que queda.** Grupo SM × U(1)_χ × U(1)_ψ × SU(3)_F × SU(3)_E, donde SU(3)_F es la diagonal de A y D. El contenido quiral completo es

| Pieza | Copias | χ | ψ | Origen |
|---|---:|---:|---:|---|
| 10 = (Q, uᶜ, eᶜ) | 3 | 1 | 1 | θ³ |
| 5̄_m = (dᶜ, L) | 3 | −3 | 1 | θ¹ |
| 5̄_h = (D̄, H_d) | 3 | 2 | −2 | θ¹ |
| 5 = (D, H_u) | 3 | −2 | −2 | θ³ |
| ν | 3 | 5 | 1 | θ¹ |
| s | 3 | 0 | 4 | θ¹ |

Es exactamente 3 × 27 de E₆, con las cargas χ y ψ de E₆ ⊃ SU(5) × U(1)². Los demás estados forman parejas conjugadas. El script lo comprueba como igualdad de tablas. *Estado: numerical* (aritmética exacta).

**Reglas gauge.** Permitidos: 10·10·5, 10·5̄_m·5̄_h, 5̄_m·5·ν y 5̄_h·5·s. Prohibido: 10·5̄_m·5̄_m, es decir, uᶜdᶜdᶜ, Q L dᶜ y L L eᶜ. La paridad de materia es (−1)^χ. En la órbita 0 no se podía tener esto con las tres familias (R6021).

**El precio.** Las tres parejas 5̄_h·5 llevan ψ = −4 y quedan sin masa: tres dobletes de Higgs de cada tipo y tres tripletes de color D, D̄. ¿Puede otro vacío darles masa sin perder la protección? Los campos neutros bajo el Modelo
Estándar solo tienen ocho cargas (χ, ψ) no nulas. De sus subconjuntos, 100 pueden cancelar los dos términos D; 88 de ellos permiten la masa, y **los 88 permiten también 10·5̄_m·5̄_m**. La enumeración es completa para
simetrías iguales en las tres familias. No cubre las que distinguen familias ni las reglas que no son gauge.

**Consecuencias, como argumento físico.** D y D̄ se acoplan a la vez como diquark (10·10·5) y como leptoquark (10·5̄_m·5̄_h), así que su intercambio puede desintegrar el protón. Mientras χ y ψ sigan intactas, su masa solo puede venir
de la ruptura de supersimetría, que tendría que ser alta, como en la sección 22. El contenido 3 × 27 con U(1) extra se ha estudiado como modelo de baja energía (E₆SSM, hep-ph/0510419); ahí se añaden una simetría discreta y una pareja de
dobletes que aquí no se han buscado.

**Abierto.** Planitud F: det(X)·S·U es invariante gauge y tiene giro total entero, y podría levantar la dirección. Los campos de 10·10·5 están en θ³ (Q, uᶜ, H_u), y tres campos de θ³ no cumplen la regla del giro; haría
falta encender además un singlete o adjunto neutro de θ³. Faltan el momento H y el momento derecho de esta órbita.

Script: [`e6_orbit5_vacuum.py`](../agents/opus-5.5-high/scripts/e6_orbit5_vacuum.py).

## 26. R6029: los ocho desplazamientos son la misma teoría, y las etiquetas que faltaban

**Desplazamientos.** Los ocho desplazamientos quirales de la órbita 5 se transforman unos en otros con automorfismos de la red de Narain que conmutan con el giro: −1 y elementos de W(E₆) en los bloques izquierdos. Actúan como la
identidad (o −1) sobre la parte derecha. Por eso dan el mismo orbifold. Como control independiente, las ocho tablas de cargas sin masa son isométricas. Lo dicho para el primero vale para todos.

**Etiquetas.** La red derecha pura es A₂ + D₄ y el giro actúa como elemento de Coxeter en cada bloque, así que también se puede escribir como desplazamiento. Cada uno de los 376 estados de Weyl zurdos (116 en θ⁰, 81 en θ¹, 179 en θ³) tiene
entonces momento derecho p, momento H r y sector definidos. Los tres campos iguales de θ¹ se distinguen por la clase de p en A₂. Un término de grado n está permitido si las etiquetas suman (r = −1, −1, −1) tras n − 3 cambios de *picture*.
Lo que estas reglas añaden a las cargas gauge es un grupo Z₂ × Z₆. *Estado: numerical* (aritmética exacta; el script comprueba que la tabla gauge coincide con la de la sección 24).

En la lista de campos de la sección 24 faltaban los de θ⁰: (3̄_A,3_B,3_C) y su conjugado, (6̄_D,3_E), (3̄_D,3̄_E), adjuntos y singletes.

Scripts: [`e6_orbit5_shifts.py`](../agents/opus-5.5-high/scripts/e6_orbit5_shifts.py) y [`e6_orbit5_labels.py`](../agents/opus-5.5-high/scripts/e6_orbit5_labels.py).

## 27. R6026: una simetría que distingue familias quita los tripletes sobrantes

La exclusión de la sección 25 suponía cargas iguales en las tres familias. Sin esa condición hay salida. Se han recorrido los 59 049 caracteres de orden 3 de la red de cargas (módulo Y); 2700 dan tres familias en su propio índice, y 486 tienen un soporte
D-plano que deja **exactamente tres familias quirales del Modelo Estándar y nada más**. En el ejemplo explícito, once campos con |v|² = 1 (uno con 2) anulan los D de Cartan y los de las raíces. Queda U(1)_Y × U(1)_x (y un U(1) de E que no ven las familias), con

| | 10₁ | 10₂ | 10₃ | 5̄₁, 5̄₂, 5̄₃ |
|---|---:|---:|---:|---:|
| x | −2 | 3 | 3 | −4 |

* uᶜdᶜdᶜ, Q L dᶜ y L L eᶜ suman −10 o −5: prohibidos para los campos ligeros, a todo orden mientras x no se rompa.
* Las nueve entradas de cada matriz de Yukawa están permitidas para *algún* doblete de Higgs: H_d con x = 6 o 1. Con un solo par de dobletes ligeros el rango es 2 como mucho y la primera familia queda sin masa hasta romper x.
* Q Q Q L y uᶜuᶜdᶜeᶜ (dimensión 5) están permitidos para algunas familias. El protón **no** queda a salvo del todo.

*Estado: numerical*, solo cargas gauge. Script: [`e6_orbit5_family_vacuum.py`](../agents/opus-5.5-high/scripts/e6_orbit5_family_vacuum.py).

## 28. R6027: dos direcciones sin términos F hasta grado 6

El ejemplo de la sección 27 tiene términos F a grado 3 y 4. Con todas las reglas de la sección 26 se buscan subconjuntos D-planos en los que ningún monomio (campo) × (valores)ⁿ esté permitido. Salen dos:

| | I | II |
|---|---:|---:|
| campos encendidos | 14 | 16 |
| U(1) que quedan (con Y) | 4 | 2 |
| campos con término F de grado ≤ 6 | 0 | 0 |
| campos con término F de grado 7 | 7 | 7 |
| espectro quiral ligero | tres familias | tres familias |
| pares Q Q̄ con masa hasta grado 9 (de 4) | 4 | 4 |
| pares dᶜ D (de 13) | 10 | 6 |
| dobletes (de 11) | 11 | 9 |
| pares uᶜ ūᶜ y eᶜ ēᶜ (de 1 + 1) | 0 | 0 |

En las dos siguen prohibidos uᶜdᶜdᶜ, Q L dᶜ y L L eᶜ de los campos ligeros. La clase de W es neutra, así que no hay simetría R que proteja la planitud: a grado 7 hay monomios, y no se ha calculado si se anulan o se cancelan. En los dos soportes de partida, ningún conjunto evita *todos* los monomios de grado 7.
dot trabaja en la misma órbita con otro soporte (19 valores) y ha llevado la reparación de F hasta orden 11 con amplitudes; su soporte no se eligió para prohibir uᶜdᶜdᶜ.

*Estado: numerical*, aritmética exacta sobre reglas de selección, que son condiciones necesarias. Script: [`e6_orbit5_flat_vacuum.py`](../agents/opus-5.5-high/scripts/e6_orbit5_flat_vacuum.py).

## 29. R6028: la masa del quark top llega tarde en toda la órbita 5

En las direcciones I y II no hay ningún Q uᶜ H_u hasta grado 7. No es un defecto de esas dos. Se han listado todos los productos de Q, uᶜ y H_u (todos los estados con esas cargas) con multipletes que contengan un singlete del Modelo Estándar, sin fijar el vacío:

| Término | Primer grado | Valores que lo acompañan |
|---|---:|---|
| Q dᶜ H_d | 3 | ninguno |
| uᶜdᶜdᶜ (con dᶜ de θ⁰ o θ³) | 3 | ninguno |
| L eᶜ H_d | 4 | (3_A,3_D) |
| Q uᶜ H_u con Q = (3̄_B,3_C) de θ³ | 6 | (6̄_D,3_E) (3̄_D,3̄_E) 8_D |
| Q uᶜ H_u con los otros Q | 7 | los mismos y uno más |

A grado 5 las cargas permitirían (6̄_D,3_E)(3̄_D,3̄_E), pero 6̄ × 3̄ no contiene un singlete de SU(3)_D; hace falta el octeto. **Consecuencia para cualquier vacío de esta órbita:** el Yukawa up lleva al menos (v/M)³, y solo para una combinación de Q; las otras llevan al menos (v/M)⁴.
Que una familia vaya por delante es lo que se ve en la naturaleza, pero el top real pide un acoplamiento de orden 0,5 a energías altas. Con la supresión cúbica haría falta v/M cercano a 1, donde el desarrollo deja de ser fiable. Es la dificultad principal de la órbita 5. *Estado: numerical* (condiciones necesarias, coeficientes sin calcular).

Script: [`e6_orbit5_yukawa_degree.py`](../agents/opus-5.5-high/scripts/e6_orbit5_yukawa_degree.py).

## 30. R6030: si además el vacío es F-plano, el top necesita cinco valores

El superpotencial cúbico de los campos que se pueden encender tiene solo dos términos: P T X y P T′ X′, con P = (6̄_D,3_E), T y T′ = (3̄_D,3̄_E) y X, X′ los octetos de D (T, X en θ⁰; T′, X′ en θ³). Son los mismos campos que pide el top. Con índices, P = S_{e,ab}, simétrico en ab, y T = w^e_a.
Los términos F de X y de T imponen (P T)₈ = 0 y que S_e X sea una matriz simétrica. Igual con primas.

Todo término Q uᶜ H_u de grado 6 o 7 lleva un P, un T (o T′), uno o dos octetos, y nada más con carga de D o E. Entonces:

* con un octeto, el único singlete contiene (P T)₈, que es 0;
* con dos, 6̄ × 3̄ = 8 + 10̄ y solo queda la parte 10̄: ε^{adc} S_{e,ab} X^b_d w^e_g X′^g_c. Es 0 porque S_e X es simétrica en a, d.

Así que el Yukawa up empieza a grado 8, con (v/M)⁵ como mínimo. Ningún término cuártico contiene estos campos, y las correcciones a sus términos F, de grado 4 en los valores, tampoco dan nada por debajo de grado 8. Las direcciones I y II de la sección 28 tienen su primer término up justo a grado 8.

**Lectura.** Con estos vacíos, la órbita 5 tiene la cuenta correcta de familias pero un top muy ligero, salvo que los valores sean del orden de la escala de la cuerda. *Estado:* lista de términos numerical; la anulación es un argumento corto de índices. Supone que los dos coeficientes cúbicos no son nulos.

Script: [`e6_orbit5_yukawa_degree.py`](../agents/opus-5.5-high/scripts/e6_orbit5_yukawa_degree.py).

## 31. R6031: operadores de dimensión 5 en la órbita 5

La misma cuenta de la sección 29, para cualquier vacío, con las reglas y los singletes de SU(3)⁵:

| Operador | Primer grado | Valores |
|---|---:|---|
| uᶜuᶜdᶜeᶜ | 5 | uno: (−1/2, 1) o (3_A,3_B), ambos de θ³ |
| Q Q Q L | 7 | tres |
| uᶜ eᶜ D (triplete pesado) | 6 | tres |
| Q Q D | 7 | cuatro |

En las direcciones I y II, y contando solo estados de las clases que contienen a los ligeros, uᶜuᶜdᶜeᶜ aparece ya a grado 5 y Q Q Q L a grado 8. La misma lentitud que perjudica al top frena Q Q Q L. El operador uᶜuᶜdᶜeᶜ es el peligro directo que queda: lleva un solo factor v/M.
Solo entra por el dᶜ de θ⁰, (3_A,3̄_B,3̄_C), así que su tamaño depende de cuánto dᶜ ligero haya en ese estado. Con coeficientes al azar y las masas de los pares dᶜ–D hasta grado 8, la parte de ese estado en los dᶜ ligeros de I y II es de orden (v/M)³ (ajuste de cuatro valores de v/M entre 0,4 y 0,05). El operador efectivo sería entonces de orden (v/M)⁴. *Estado: numerical* para los grados (condiciones necesarias) y *heuristic* para la mezcla.

## 32. R6032: los términos F de grado 7, y comparación con el vacío de dot

**Traducción.** Un mapa lineal exacto lleva los 376 estados de la tabla de dot (órbita 5, "monodromía 4") a nuestras etiquetas. Con él se leen sus dos soportes, de 19 y 22 valores. Los D se anulan en ambos.

**Protón.** En los dos soportes de dot solo queda U(1)_Y. Todos los uᶜdᶜdᶜ (18) y Q L dᶜ (27) de los campos ligeros son neutros: ninguna simetría los prohíbe. dot llega a lo mismo con amplitudes (commit e810c99f): uno de los uᶜdᶜdᶜ sobrevive tras las primeras masas. También confirma por su lado que no hay Yukawa up, hasta t¹² en su expansión. Su soporte está lejos de los 486 de la sección 27: habría que quitar al menos 9 campos y añadir 4.

**Términos F en I y II.** Los monomios de grado 7 pasan también la invariancia bajo SU(3)⁵. Contando componentes, y no solo pesos, hay 11 fuentes en I y 15 en II. Se ha preguntado si un pequeño cambio de los valores las compensa: hay que resolver M δ = −F, con M la matriz de masas de los campos neutros hasta grado 5 y coeficientes invariantes al azar. **La respuesta es no** en las dos.
En I, dos de las fuentes son un único monomio sin ninguna entrada de masa, así que nada las puede cancelar a este orden. **Con coeficientes genéricos, I y II se levantan a grado 7.** Solo se salvarían si la cuerda anula esos coeficientes. El mismo método reproduce la reparación de dot en su soporte de 19 valores.

*Estado: numerical* (reglas de selección, tensores invariantes al azar módulo 2⁶¹ − 1, orden lineal). Script: [`e6_orbit5_repair.py`](../agents/opus-5.5-high/scripts/e6_orbit5_repair.py).

## 33. R6033: el mismo recuento en la órbita 0, para cualquier vacío

Con las seis lecturas de R6024 y todas las hipercargas aisladas de carga entera (63 por lectura):

| k_Y | casos | Q uᶜ H_u | Q dᶜ H_d: cualquier dᶜ / dᶜ de θ¹ | L eᶜ H_d | uᶜdᶜdᶜ |
|---|---:|---:|---:|---:|---:|
| 10/3 | 18 | **5** | 3 / 5 | 5 | 5 |
| 22/3 | 108 | 5 | 3 / 5 | 5 | 5 |
| 22/3 | 36 | 6 | 3 / 5 | 5 | 5 |
| 34/3 | 108 | 5 | 3 / 5 | 5 | 5 |
| 58/3 | 54 + 54 | ninguno hasta 7 | 3 / 5 | 5 o 6 | 5 o 6 |

Con k_Y = 10/3 el Yukawa up lleva (v/M)²: un antitriplete de familia de θ¹ y un campo neutro. Los dos multipletes Q se acoplan a los tres uᶜ. En la órbita 5 el mínimo es (v/M)³, y (v/M)⁵ con F plana (secciones 29 y 30).

**Añadido el 24 de diciembre: ese Yukawa no es cero.** dot calculó dos de esas amplitudes, una por cada Q (#826). He vuelto a correr su programa y salen iguales: coeficientes derechos i√3/2 y −3/4 − i√3/4, un único bloque izquierdo y una integral positiva. *numerical.* El tamaño de la masa sigue sin calcular.

**Balance de los dos modelos con tres familias.** La órbita 0 da masa al top antes, pero ninguna simetría de un vacío D-plano da masa a los leptones y protege al protón (R6021). La órbita 5 tiene esa simetría (R6026) y le falta el top. *Estado: numerical* (condiciones necesarias).
Script: [`e6_orbit0_yukawa_degree.py`](../agents/opus-5.5-high/scripts/e6_orbit0_yukawa_degree.py).

## 34. R6034: las órbitas 0 y 1 son la misma teoría

dot lo demostró en el commit ad69abbe. Aquí se ha rehecho con otros representantes: 32 isometrías exactas de W(E₆)⁴, que son la identidad en la parte derecha, conservan Γ, conjugan los giros en forma toral y emparejan los desplazamientos salvo traslaciones. Añadiendo −1 en Γ, los 16 pares (órbita, desplazamiento) forman una sola clase.
Los determinantes 1296 y 144 no lo impiden, porque las redes fijas de Γ tienen el mismo rango y el mismo grupo discriminante. Como control independiente, las tablas sin masa con todas las etiquetas son isométricas. La equivalencia es de teorías conformes a nivel árbol, con los levantamientos estándar.

**De las siete órbitas quedan, por tanto, dos teorías distintas con tres familias: la 0 y la 5.** *Estado: numerical* (aritmética exacta). Script: [`e6_orbits_0_1.py`](../agents/opus-5.5-high/scripts/e6_orbits_0_1.py).

## 35. R6035: en la órbita 0, lo que protege al protón es siempre una simetría R

El H_u conjugado que se proponía en el paso anterior no basta por sí solo: L eᶜ H_u† no conserva la carga T8 del SU(3) débil, que ningún vacío D-plano rompe (los seis singletes ν de los W̄ tienen T8 del mismo signo y no hay nada que los compense). Hace falta además un ν, y eso pide romper la supersimetría (sección 36). Entonces importa qué simetrías sobreviven.

La masa de los gauginos lleva la carga de W. Una simetría que la sobreviva tiene que tratar W como neutro. Se ha repetido el programa entero de la sección 20 con esa condición: un conjunto D-plano que permita algún Q uᶜ H_u y algún Q dᶜ H_d y prohíba los 45 uᶜdᶜdᶜ, también módulo W. **No existe** (23 rondas, 210 cortes). Con la carga R exacta sí existe, como control: es la familia de la sección 18.

> En la órbita 0, si un vacío D-plano da masa a los quarks y prohíbe todos los uᶜdᶜdᶜ, la simetría que lo hace es de tipo R. Al dar masa a los gauginos se rompe, y uᶜdᶜdᶜ reaparece con un factor del orden de m_S/M.

*Estado: numerical* (programa entero en coma flotante, exponentes ≤ 9, cociente de |vev|² ≤ 50; desplazamiento canónico). Script: [`e6_gaugino_lepton.py`](../agents/opus-5.5-high/scripts/e6_gaugino_lepton.py).

## 36. R6036: el tau puede tomar su masa de los gauginos

**Mecanismo.** L y ν van juntos en un antitriplete W̄_i del SU(3) débil; H_u y eᶜ van juntos en otro, W̄_j. El producto L eᶜ H_u† ν† es (W̄_i W̄_j)(W̄_i W̄_j)†: es neutro bajo *cualquier* simetría que actúe sobre los multipletes, sin mirar el vacío. Lo genera el intercambio de los gauginos pesados del SU(3) débil a nivel árbol. No usa el superpotencial, así que escapa de R6020 y R6021.

Visto en la matriz de masas: ⟨ν⟩ = n mezcla L con el gaugino doblete. Con v el valor del adjunto débil, m la masa del gaugino y μ_A la del adjunto, el doblete ligero lleva una parte de gaugino

    c ≈ μ_A n / v²   (n, m, μ_A ≪ v),     y_τ ≈ √2 g c.

* Si μ_A = 0 no hay masa: hacen falta las dos cosas, ⟨ν⟩ y la masa del adjunto. Las dos nacen al romper la supersimetría, porque la simetría R prohíbe μ_A y T8 prohíbe ⟨ν⟩.
* Con μ_A = n = 0,1 v sale y_τ ≈ 0,014, del tamaño del tau real (≈ 0,01).
* La matriz es de rango uno: solo gana masa un leptón, L en la dirección de ⟨ν⟩ y eᶜ en la de H_u. Los otros dos quedan para efectos menores. Que el tau vaya primero coincide con lo observado; el muón y el electrón no están explicados.

**El protón.** Con uᶜdᶜdᶜ ~ κ m_S/M y Q L dᶜ ~ λ′, el intercambio de squarks da una amplitud λ′κ/(m_S M). Con el límite ~10⁻³² GeV⁻² y M ~ 10¹⁸ GeV hace falta m_S ≳ λ′κ · 10¹⁴ GeV. El tau pide μ_A, n ~ 0,1 v, es decir m_S ~ 10¹⁵–10¹⁶ GeV. **Las dos condiciones van en el mismo sentido**, al contrario que en la sección 22. Los octetos y tripletes sobrantes también quedarían a esa escala.

**Los otros dos leptones.** En el vacío de la sección 17 los seis W̄ con leptones están en la misma clase de la simetría que queda, y los tres W̄ con H_u y eᶜ también. Por tanto Lᵢ eᶜⱼ H_u,k† ν_l† está permitido para *todos* los índices. Pasar de un multiplete a otro cuesta entre 3 y 6 valores. El intercambio de gauginos da coeficientes universales, y de ahí el rango uno.
Un coeficiente c_ij que dependa del multiplete, por ejemplo por intercambio de estados de cuerda, da rango hasta tres si ⟨ν⟩ y H_u se reparten entre varios multipletes. Su tamaño relativo sería ~(v/M)². Para μ/τ = 1/17 bastaría v/M ~ 0,25. Esto último es una **idea por comprobar**: no se ha calculado ningún c_ij.

**Lo que cuesta.** Sin supersimetría ligera, las tres fuerzas no se juntan. Con el Modelo Estándar solo, las inversas de las constantes son 39, 45 y 42 a 10¹⁵ GeV y 38, 46 y 45 a 10¹⁶ GeV, y el modelo las pide iguales en la escala de la cuerda. El contenido completo por encima de m_S (b = 12, 8, 6) separa aún más las dos primeras. Harían falta correcciones de umbral de 5 a 8 unidades en 1/α. La masa del Higgs tampoco tiene explicación aquí.

*Estado: heuristic.* La neutralidad del operador es exacta. El tamaño es un modelo de juguete con dos dobletes de cada carga. No se ha calculado cómo se rompe la supersimetría ni si ⟨ν⟩ ≠ 0 es estable. En la literatura es conocido que un valor del sneutrino mezcla leptones y gauginos en el MSSM, y que las masas de tipo down pueden venir de H_u conjugado, allí por lazos (Dobrescu y Fox, arXiv:1001.3147). Aquí el gaugino es el pesado del SU(3) débil.

## 37. R6037: la regla local de dot, en las dos órbitas

dot ha afinado las secciones 29 y 31 (commit f548b7ba, issue #823). Cada cambio de *picture* actúa sobre un campo concreto y necesita ahí un polo simple: una raíz α con p·α + rᵢ = −1. No basta con que la suma total cuadre. Con otra implementación se obtienen los mismos primeros grados, y se ha aplicado la regla a la órbita 0:

| Operador, en cualquier vacío | Órbita 5, antes | Órbita 5, regla local | Órbita 0 (k_Y = 10/3), antes | Órbita 0, regla local |
|---|---:|---:|---:|---:|
| Q uᶜ H_u | 6 | **8** | 5 | **5** |
| Q dᶜ H_d | 3 | 3 | 3 | 3 |
| L eᶜ H_d | 4 | 4 | 5 | 5 |
| uᶜdᶜdᶜ | 3 | — | 5 | 5 |
| uᶜuᶜdᶜeᶜ | 5 | **8** | — | — |
| Q Q Q L | 7 | 7 | — | — |

(— : no recalculado.) En la órbita 5 el top necesita cinco valores en cualquier vacío, sin usar la planitud F de la sección 30. En la órbita 0 bastan dos: pasan la regla los 36 términos de grado 5 de la lectura estudiada. La diferencia entre los dos modelos queda más clara que antes. También cae el operador uᶜuᶜdᶜeᶜ de grado 5 que preocupaba en la sección 31.

**Corregido el 24 de diciembre: a grado 8 hay 144 términos up en la órbita 5.** Nuestro programa daba 114 y el de dot, 174. Ninguno era bueno. Al nuestro le faltaban 30 con un octeto débil, que sí contiene un singlete del Modelo Estándar. Al de dot le sobran 30 con un octeto de color, que no contiene ninguno. El error estaba en `neutral()` de `e6_orbit5_flat_vacuum.py`: juntaba los estados neutros de octetos distintos con las mismas cargas. Ningún primer grado cambia. R6027 y R6032 solo usan las cargas, y son las mismas 111. En R6028 y R6031 suben los recuentos a grado 7 (de 36 a 52 y de 71 a 95), que no están en sus títulos. R6030 sigue en pie: su prueba pasa con la lista corregida.

dot ha demostrado además (commit 457c5685) que dos de las fuentes de grado 7 de la dirección I tienen coeficiente físico no nulo, y que los dos cúbicos que supone la sección 30 tampoco se anulan. La dirección I queda descartada salvo correcciones de los valores que empiecen a orden dos.

*Estado: numerical* (condiciones necesarias; una lectura de color y débil en la órbita 0). Script: [`e6_local_pictures.py`](../agents/opus-5.5-high/scripts/e6_local_pictures.py).

## 38. R6038: con la misma escala, un neutrino con masa del tamaño observado

En la sección 36 el Higgs ligero puede contener una parte x de los dobletes escalares que acompañan a los leptones, porque nada los distingue una vez rota la supersimetría. Entonces los gauginos ordinarios de SU(2) × U(1), de masa m, dan masa a un neutrino. Es el balancín de gauginos, conocido en el MSSM con sneutrinos encendidos:

    m_ν = (g² + g_Y²) v² x² / (2m),   v = 174 GeV.

| m | m_ν / x² |
|---|---:|
| 10¹⁴ GeV | 0,07 eV |
| 10¹⁵ GeV | 0,007 eV |
| 10¹⁶ GeV | 0,0007 eV |

La oscilación atmosférica pide al menos un neutrino de unos 0,05 eV, es decir, m ~ 1,5 · 10¹⁴ GeV con x ~ 1. El tau de la sección 36 pide 10¹⁵ a 10¹⁶ GeV para otras dos masas (⟨ν⟩ y la del adjunto). Hay un factor diez o más entre ambas, que tendría que explicar la ruptura de supersimetría. Solo da masa a un neutrino; el segundo que exigen los datos no sale aquí. *Estado: heuristic.*

## 39. R6039: cuánto corrige la cuerda las constantes de acoplo en la órbita 0

Con supersimetría rota a 10¹⁵–10¹⁶ GeV, α₁⁻¹ queda por debajo de α₂⁻¹ (en 5 a 8 unidades a esa escala, y en 12 si el Modelo Estándar sigue solo hasta la escala de la cuerda). Se han calculado las correcciones a un lazo de toda la torre de estados (fórmula de Kaplunovsky, hep-th/9205070 y su errata hep-th/9205068), con la función de partición exacta integrada sobre el dominio fundamental.

* **Control.** Las diferencias de b leídas de la función de partición coinciden con las del espectro sin masa: 21 para Y y 15 para cada SU(3).
* **En el punto racional**, el de partida: la corrección a α₁⁻¹ − α₂⁻¹ es **+0,031**. Unas 200 veces demasiado pequeña y del signo contrario.
* **Color y débil no se separan nunca** por este efecto (igualdad hasta 10⁻¹⁴). El hueco entre α₂ y α₃, de 1 a 3 unidades, se cierra con los exóticos (sección 40).
* **Hay dos módulos complejos** en el plano 3, vistos solo por el sector θ². Si el dos-toro crece hasta un volumen V veces el inicial, la corrección crece casi en proporción a V. Para dos de las tres hipercargas de cada lectura, el signo es el necesario:

| corrección a α₁⁻¹ − α₂⁻¹ | V | estados de momento desde |
|---:|---:|---|
| −5 | 31 | 0,26 M_s |
| −8 | 48 | 0,20 M_s |
| −12 | 71 | 0,17 M_s |

La forma cerrada en V está ajustada a los números hasta V = 4 y la tabla la extrapola; la sección 44 confirma su pendiente para V grande por otro camino. **Lectura:** la unificación con supersimetría alta es posible en este modelo solo si dos dimensiones internas son entre 5 y 9 veces más largas que las demás, y hoy nada fija ese tamaño. La sección 44 comprueba que la teoría sigue siendo perturbativa ahí. Los valores de los campos encendidos aportan menos de una unidad (*heuristic*).

*Estado: numerical* para las integrales (error 10⁻⁴), primer desplazamiento, antes de encender campos y de romper la supersimetría. Script: [`e6_thresholds.py`](../agents/opus-5.5-high/scripts/e6_thresholds.py).

## 40. R6040: color y débil sí se juntan, y fijan la escala de supersimetría

La cuerda da el mismo umbral a color y débil (sección 39), así que su encuentro en la escala de la cuerda es una condición limpia. Se usa el Modelo Estándar hasta m_S y el contenido completo del modelo por encima (b₂ − b₃ = 2, igual en los vacíos de las secciones 17 y 19). Con M_s = 5,27 · 10¹⁷ g_s GeV (hep-th/9205070) y nivel 2 sale

    M_s ≈ 4 · 10¹⁷ GeV,   α₂⁻¹ = α₃⁻¹ ≈ 42,5,   **m_S ≈ 2 · 10¹⁶ GeV**.

El tau (sección 36) pedía 10¹⁵–10¹⁶ GeV y el protón un mínimo más bajo. Son tres condiciones independientes que caen en la misma zona. No es una predicción firme: una unidad de error en α₂⁻¹ − α₃⁻¹, por ejemplo por dos lazos o por exóticos con masas distintas, cambia m_S en un factor 30. El error de α₃ medida la mueve solo entre 1,6 y 2,7 · 10¹⁶.

**α₁ no encaja sola.** En ese punto α₁⁻¹ ≈ 31,8: faltan 10,7 unidades, que pedirían V ~ 60 en la sección 39. Es el coste principal de este escenario. *Estado: heuristic* (un lazo, todos los exóticos a m_S). Script: `breaking_scale` en [`e6_scales.py`](../agents/opus-5.5-high/scripts/e6_scales.py).

**Tres salidas para α₁, ninguna cerrada.**

1. *Otra hipercarga.* No ayuda. El Modelo Estándar solo, llevado hasta la escala de la cuerda, pide k_Y ≈ 2,5 con k₂ = 2. El mínimo de la órbita 0 es 10/3 y las demás son mayores (sección 33).
2. *El toro grande* de la sección 39. Los dos módulos del plano 3, M_0 y M_1, están encendidos en el vacío de la sección 17 y no reciben potencial a ningún orden mientras la supersimetría aguante. El tamaño es libre: ni prohibido ni explicado. Falta ver si la expansión es fiable con V ~ 60.
3. *Adjuntos más ligeros.* Dos tripletes débiles y dos octetos de color no tocan b₁ y suben las otras dos. Es la idea de Bachas, Fabre y Yanagida (hep-th/9510094), y el modelo tiene justo dos de cada. Las tres fuerzas se juntan a 4,4 · 10¹⁷ GeV con los tripletes a 1,7 · 10⁹ GeV y los octetos a 4 · 10¹¹ GeV, si solo esos campos están por debajo de la cuerda. La simetría R prohíbe sus masas, así que serían del orden de la ruptura. Pero el tau de la sección 36 pide un adjunto débil pesado. Harían falta masas muy distintas dentro del mismo multiplete o entre las dos copias. No se ha resuelto.

## 41. R6041: en la órbita 5 la protección del protón no puede ser de tipo R

Las direcciones I y II se levantan a grado 7 porque W es neutro. Se ha buscado una dirección D-plana de la órbita 5 con tres familias exactas, uᶜdᶜdᶜ ligeros prohibidos y una simetría R que proteja la planitud F.

* La clase de W tiene orden 3 en el grupo de etiquetas (Z¹¹ × Z₂ × Z₆ módulo cambios de *picture*). De los 59 049 caracteres de orden 3 que cargan W, 10 098 dan tres familias, en 375 órbitas de Weyl.
* En 315 de ellas incluso el mayor soporte D-plano deja campos quirales de más.
* Las otras 60, combinadas con los demás caracteres compatibles de orden 2, 3 y 6 y con los de orden 9 que cargan W, dan 6791 soportes con tres familias exactas. **Todos permiten algún uᶜdᶜdᶜ ligero** (1 o 2 de 9), y también Q L dᶜ y L L eᶜ.

> Las dos teorías con tres familias son opuestas. En la órbita 0, la simetría que protege al protón y deja masa a los quarks es siempre de tipo R (R6035). En la órbita 5 no lo es nunca, dentro de lo recorrido.

En la 5, la protección sobreviviría a la masa de los gauginos, pero el vacío pierde la razón por la que sería plano a todo orden.

**El top por el otro Higgs.** Q uᶜ H_d† con un solo valor (sin conjugar) es neutro bajo todas las etiquetas. Es el término de orden más bajo, y en I y II el campo necesario ya está encendido. Su tamaño sería (m_S/M)(v/M). Para el top haría falta m_S ~ M, y ningún intercambio de gauginos lo genera. No arregla la dificultad de la sección 37.

*Estado: numerical.* Clases e índice exactos, soportes D-planos con un programa lineal en coma flotante. No cubre caracteres que vean W solo a orden 27 o mayor. Script: [`e6_orbit5_r_symmetry.py`](../agents/opus-5.5-high/scripts/e6_orbit5_r_symmetry.py).

## 42. R6042: un triplete débil ligero y otro pesado, a la vez

**El choque de la sección 40 tiene arreglo.** Con los dos adjuntos débiles del modelo (θ³ y plano 3), valores v_i y masas de ruptura μ_i, el modelo de juguete de la sección 36 da

    c = n / (g V − m/g),   V = Σ v_i²/μ_i,   y_τ = √2 g c   (c pequeño).

Los tripletes tienen masas μ_i. Un triplete ligero con valor hace enorme a V y borra la masa del tau; uno sin valor no influye. Basta con encender solo un adjunto, y que el ligero sea el otro. La condición es fuerte: con μ ~ 10⁻⁹, un valor de 10⁻⁵ ya divide el Yukawa por cien.

**El vacío lo permite.** Quitando el adjunto de θ³ de la dirección de la sección 17 siguen valiendo la planitud y la simetría R (quitar un campo neutro no añade términos). Los rangos no cambian: up 2 con un doblete y 3 en general, down 3, ningún uᶜdᶜdᶜ. *Estado: numerical* (reglas de selección, coeficientes al azar).

**Unificación con un solo triplete.** Con todo lo demás en la escala de la cuerda, a un lazo y con m la masa de gluinos y winos:

| m | triplete | un octeto |
|---:|---:|---:|
| 10⁸ GeV | 2 · 10⁷ GeV | 10¹² GeV |
| 10¹³ GeV | 8 TeV | 5 · 10⁸ GeV |
| 1,5 · 10¹⁴ GeV (neutrino, sección 38) | **1,3 TeV** | 8 · 10⁷ GeV |
| 10¹⁵ GeV | 0,4 TeV | 2 · 10⁷ GeV |

Si m es la que pide el neutrino atmosférico, el triplete cae cerca del TeV. Media unidad de error en α₁⁻¹ o α₂⁻¹ lo mueve entre 0,26 y 6 TeV, así que solo es fiable el orden de magnitud. Las tres fuerzas se unen entonces sin el toro grande de la sección 39.

**Qué lo limita.**
* **Ninguna simetría de este vacío distingue las dos copias** (la sección 43 da otro en el que sí). El adjunto de θ³ es impar bajo el giro y el del plano 3 es par, pero los campos de θ¹ encendidos rompen esa paridad, incluso si se apagan todos los campos neutros de θ³. El adjunto de θ³ queda neutro, así que nada impide que se mezclen y que el ligero gane masa y valor. Con uno a 10³ GeV y otro a 10¹⁵ GeV hace falta un ajuste de una parte en 10¹². Hoy este escenario es una posibilidad ajustada a mano, no una explicación.
* m_S ya no queda fijada por α₂ = α₃. La coincidencia de la sección 40 y este escenario son alternativas, no se suman.
* Los exóticos pesados se han puesto en la escala de la cuerda. El tau los pide algo por debajo (10¹⁵–10¹⁶ GeV), y eso empeora α₁.
* *Idea por comprobar:* un fermión triplete neutro de pocos TeV es un candidato conocido a materia oscura (hep-ph/0512090) si es estable. Aquí no se ha buscado qué lo haría estable.

*Estado: heuristic* salvo el vacío. Script: [`e6_light_adjoint.py`](../agents/opus-5.5-high/scripts/e6_light_adjoint.py).

## 43. R6043: una paridad que separa los dos tripletes, y por qué no basta

**El vacío existe.** Es el mismo programa entero de la sección 35, con una condición más: el vector de cargas del adjunto de θ³ (solo giro 3) no puede ser combinación entera de los valores. Tras 16 rondas y 66 cortes sale

    X2_1, X2_5 (dirección 2);  X2_2, X2_7 (dirección 1);  X2_4, X2_6 (dirección 0),   todos con |v|² = 1.

A eso se añaden todos los campos neutros: M_0, M_1, A0_1, A0_2 y A3_2.

* **Paridad.** El adjunto de θ³ es impar bajo una Z₂ y el del plano 3 es par. La simetría prohíbe a la vez la mezcla y el valor del primero. Lo que en la sección 42 se ponía a mano aquí es natural.
* **Planitud a todo orden.** W tiene clase no nula (orden 3) y ningún campo neutro la comparte, así que no hay términos F a ningún orden, a nivel árbol. No hacen falta coeficientes genéricos. *Estado: numerical (aritmética entera).*
* **Quarks y protón.** Tres Q ligeros, ningún uᶜdᶜdᶜ a ningún orden mientras viva la Z₃ᴿ. Rango up: 1, 1 y 2 con cada doblete, 3 con la mezcla general. Down: hasta 2 con un doblete, 3 en general. Coeficientes al azar, grado 6.
* **Lo que empeora.** Quedan cinco U(1) sin romper y muchos pares vectoriales sin masa hasta grado 6. Es más pequeño que el vacío de la sección 17.

**La masa del triplete no queda protegida.** La paridad actúa como A → −A, y tr A² es par. Con la Z₃ᴿ exacta su masa holomorfa está prohibida, pero también la de los gauginos. Si los gauginos ganan masa por F_X/M con X neutro, el término de Kähler X† tr A²/M está permitido por las mismas simetrías y da al triplete fermiónico una masa F_X*/M, del mismo orden. El giro θ³ solo admite una paridad de orden 2, así que ninguna simetría de giro lo evita. *Estado: heuristic* (el coeficiente podría anularse por una razón propia de la cuerda; no se ha calculado).

**Consecuencia para la unificación.** Lo natural es triplete ~ gaugino, no 10¹¹ veces menos. La sección 42 da entonces, con un octeto:

| triplete / m | m | masa del neutrino de la sección 38 (x = 1) |
|---:|---:|---:|
| 1 | 3 · 10⁷ GeV | 2 · 10⁵ eV |
| 10⁻² | 5 · 10⁸ GeV | 10⁴ eV |
| 10⁻⁴ | 9 · 10⁹ GeV | 9 · 10² eV |

El neutrino observado pide 0,05 eV. Triplete natural, unificación por adjuntos y neutrino de gauginos no caben juntos, salvo que x sea del orden de 10⁻³ o menos. **El triplete ligero queda como posibilidad ajustada, no como explicación.** Para la hipercarga sigue en pie el plano 3 grande de la sección 39.

Script: [`e6_adjoint_parity.py`](../agents/opus-5.5-high/scripts/e6_adjoint_parity.py).

## 44. R6044: con el toro grande la teoría sigue siendo perturbativa

La sección 39 calculaba solo diferencias entre fuerzas. La parte común también crece con V y podía estropear la expansión. Aquí se calcula.

**Método.** Con V → ∞ la teoría pasa a tener seis dimensiones. En la órbita g² solo sobreviven los puntos de la red que caen en el plano isótropo del límite, y cada clase aporta T/τ₂ con T = V/(4√3). Queda una integral modular de peso cero, con la inserción (v·p)²/2 − 1/(8πτ₂). El resultado es

    α_a⁻¹/k_a = S + (T/2) r_a,      r_a = b_a/(12 k_a) − 1,

donde S es el nivel árbol y b_a el coeficiente beta del modelo de seis dimensiones sobre un dos-toro. Es la forma conocida de los umbrales N = 2 (hep-th/9608034). En seis dimensiones, r_a es el cociente entre el término de un lazo y el de árbol, y la cancelación de anomalías lo fija: no hay más lazos en esa función.

| | b_a/2k_a | r_a |
|---|---:|---:|
| color y débil, los seis límites | 15 | **3/2** |
| hipercarga, tres de los seis límites | 15 | 3/2 |
| hipercarga, los otros tres | 7,8 o 29,4 | **3/10** o 39/10 |

**Controles.** Los b_a salen exactos hasta 10⁻⁶. La integral, calculada aparte, da (π/3)(b_a/2k_a − 6) con error 3 · 10⁻¹⁰. Las pendientes en V, −1,088 y 2,177, son las de la forma cerrada de la sección 39, obtenida con otro cálculo.

**Qué significa.**
* **Todos los r_a son positivos.** Un r_a negativo haría infinita esa fuerza a un volumen finito. Aquí no hay tal pared: el volumen puede crecer sin que ninguna de las tres se vuelva fuerte por este efecto.
* **Los números de la sección 40.** Pasar de 42,5 a 31,8 pide T = 8,9 (V ≈ 62). El lazo aporta 13,4 a color y débil y 2,7 a la hipercarga, sobre un árbol de 29,1 común. El parámetro de la expansión es (T/2)/S = **0,31**. No es pequeño, pero es menor que uno, y por encima de un lazo solo quedan correcciones que no crecen con V.
* **Las tres fuerzas nacen iguales** (29,1 a nivel árbol). La diferencia medida sale de que la hipercarga recibe cinco veces menos corrección que las otras dos: 3/10 frente a 3/2.
* **Lo que sigue abierto.** Nada fija T ≈ 9 ni elige el límite y la hipercarga con r = 3/10. Las constantes que no crecen con V, de orden uno, no están calculadas. El valor de árbol 29,1 en vez de 42,5 sube la escala de la cuerda un 20 %.

*Estado: numerical* para b_a, r_a y la integral; *heuristic* para el ajuste a las fuerzas medidas. Solo el primer desplazamiento (los ocho son una teoría). Script: [`e6_large_torus.py`](../agents/opus-5.5-high/scripts/e6_large_torus.py).

## 45. R6045 (refutado): por qué parecía que el toro grande no podía romper la supersimetría

> **Corrección (22 de diciembre, sección 65).** R6045 está refutado. La fórmula del índice supone que el medio paso d intercambia los puntos fijos de θ, y en las siete órbitas no lo hace. El modelo 610 es de este tipo y tiene tres familias.

**La idea.** Un toro grande ofrece una forma conocida de romper la supersimetría (Scherk y Schwarz): al dar una vuelta, los fermiones cambian de signo respecto a los bosones. El gravitino pesa entonces una fracción del inverso del radio. Con V ≈ 62, los estados de momento empiezan en 0,18 M_s, y medio paso son unos 4 · 10¹⁶ GeV. La sección 40 pedía m_S ≈ 2 · 10¹⁶ GeV. Un solo tamaño explicaría la hipercarga y la escala de supersimetría.

**Por qué no funciona en la versión simple.** Se divide el modelo por g' = (−1)^F · c · d, con d medio paso del toro y c un desplazamiento de las cargas de orden 2. El giro invierte el toro, y aparecen dos clases de puntos fijos: los de θ y los de θg'. Los sectores que mezclan ambas clases no tienen puntos fijos comunes, y los que solo contienen giros pares no dan quiralidad. En los de θg' la proyección GSO es la contraria, así que las familias salen con la quiralidad opuesta:

    índice nuevo = ½ [índice(h) − índice(h + c)],   2c ∈ I*.

Haría falta que h y h + c fueran desplazamientos admisibles distintos. **En las siete órbitas hay nueve clases admisibles y todas sus diferencias son de orden 3.** Ninguna es de orden 2, así que c ∈ I*, los dos términos son iguales y el índice es cero. *Con estas hipótesis el índice sería cero. No se cumplen en las siete órbitas (corregido el 22 de diciembre, sección 65): allí el índice sin supersimetría es X₀ − X_susy, el de la órbita menos el de su gemelo supersimétrico con el mismo desplazamiento y torsión. El 610 y el 2532 dan tres familias.*

**Otras simetrías R.** g' puede girar también los movedores derechos de los planos 1 y 2. Los gravitinos solo notan la parte SU(2)_R, y el giro debe invertirla. La red derecha de θ² es A2 ⊕ A2 en las siete órbitas, con 288 isometrías. Entre las de tipo SU(2)_R puro que conmutan con θ²:

| orden | número | la invierte θ | actúa sobre el grupo discriminante |
|---:|---:|---|---|
| 2 (−1) | 1 | sí | sí |
| 3 | 4 | no | no |
| 4 | 6 | **sí** | sí |
| 6 | 4 | no | sí |

* Las de orden 3 y 6 quedan excluidas.
* Las de orden 2 y 4 pasan esta prueba (la sección 46 las excluye en la órbita 0). No son (−1)^F: conservan la quiralidad en θg'. Pero al actuar sobre el discriminante obligan a girar también la red de las cargas, lo que rompe parte del grupo gauge.

*Estado: numerical* para las clases y las isometrías; la fórmula del índice es un argumento de puntos fijos, no una función de partición calculada. No se ha estudiado g' que no conmute con θ². Script: [`e6_scherk_schwarz.py`](../agents/opus-5.5-high/scripts/e6_scherk_schwarz.py).

## 46. R6046: en la órbita 0 tampoco valen los giros de orden 2 y 4

> **Corrección (22 de diciembre, sección 65).** La parte sobre los giros −1 y de orden 4 sigue en pie. La exclusión del caso x = (1, −1) usaba la sección 45 y ya no vale, así que la conclusión general queda abierta.

**Una condición que no depende de las cargas.** Con el toro grande, g' solo puede trasladarlo, así que actúa como la identidad en todo el bloque B del plano 3. Sea R la red derecha de los planos 1 y 2. La red de Narain contiene vectores r + b con r fuera de R y b fuera de B (pegado de orden 3). Un giro x de R necesita entonces x·r − r ∈ R para esas r. La condición no depende de los módulos ni de cómo actúe x sobre las cargas.

**Resultado**, con las 288 isometrías de R:

* **−1 y todos los elementos de orden 4 fallan.** No hay ningún giro SU(2)_R puro compatible con la traslación.
* Pasan 18, todos conmutan con θ. Como θ invierte la traslación, el grupo contiene x² sin trasladar. Para que x² no rompa la supersimetría en el punto de partida tiene que ser una potencia de θ². Salvo esas potencias, solo queda una clase: x = (1, −1), media vuelta en uno de los dos planos.
* En esa clase x² es una vuelta entera, (−1)^F. El grupo contiene g'² = (−1)^F e(δ), así que la supersimetría está rota. Las familias no se han contado: hay que aplicar X₀ − X_susy a los sectores de θ y sumar los de θx *(corregido el 22 de diciembre; decía que los sectores de θ no dejan ninguna familia neta)*. En los otros puntos fijos el giro θx no deja ningún espinor invariante: allí la supersimetría está rota a la escala de la cuerda, no a la del radio.

**Conclusión.** En la órbita 0 quedan excluidos los giros −1 y de orden 4. La media vuelta en un solo plano está abierta. La coincidencia entre 1/R y m_S queda sin explicar, no excluida *(corregido el 22 de diciembre)*. Tampoco hay condensación de gauginos en el vacío de la sección 17, porque no queda ningún grupo no abeliano oculto. *El origen de la ruptura de la supersimetría queda abierto (sección 47).*

*Estado: numerical* para el pegado y las isometrías (enumeración completa, aritmética exacta); el resto es un argumento de grupos. Se supone que g' conmuta con θ² y que no toca el compañero izquierdo del plano 3. Script: [`e6_r_twists.py`](../agents/opus-5.5-high/scripts/e6_r_twists.py).

## 47. R6047: ninguna fuerza oculta del modelo llega a la escala necesaria

La otra vía conocida es un grupo que confina y cuyos gauginos condensan. El único SU(3) que queda fuera del Modelo Estándar es el de familia, de nivel 2 y con el mismo r = 3/2 que el color. Su acoplo en la escala de la cuerda es α⁻¹ = 42,5, así que confina a Λ = M_s exp(−2π α⁻¹/b):

| caso | b | Λ | gravitino ~ Λ³/M_P² |
|---|---:|---:|---:|
| sin materia, lo más favorable | 9 | 6 · 10⁴ GeV | 3 · 10⁻²³ GeV |
| sin materia y con el valor de árbol, 29,1 | 9 | 7 · 10⁸ GeV | 5 · 10⁻¹¹ GeV |
| con los 15 tripletes de tres familias | 1,5 | nula en la práctica | – |

Para m_S ~ 10¹⁵ GeV haría falta Λ ~ 2 · 10¹⁷ GeV, es decir α⁻¹ ≈ 1,3 en vez de 42,5. Un subgrupo SU(2) tiene b menor y confina aún más abajo. **La condensación de gauginos no puede dar la escala de la sección 40, en ningún vacío de la órbita 0.**

**Balance** *(corregido: la vía del toro grande no está cerrada, sección 65)***.** Con R6045 y R6046 parecían cerradas las dos vías habituales. Una supersimetría rota a 10¹⁵–10¹⁶ GeV tendría que estarlo ya en el punto de partida, a la escala de la cuerda o muy cerca. Estudiar construcciones sin supersimetría desde el principio es una elección, no una consecuencia de R6045 y R6046 *(corregido el 22 de diciembre)*. R6047 solo habla de la órbita 0; la órbita 5 tiene un SU(3) oculto de nivel 1.

*Estado: heuristic* (un lazo, M_s = 4,4 · 10¹⁷ GeV). Script: `condensate` en [`e6_scales.py`](../agents/opus-5.5-high/scripts/e6_scales.py).

## 48. R6048 y R6049: la órbita 0 sin supersimetría desde el principio

**Construcción.** Se divide el modelo por un segundo elemento de orden 2,

h = (−1)^F e(p·δ), con 2δ en la red I que θ deja fija.

(−1)^F cambia el signo de los fermiones del espacio-tiempo y e(p·δ) = exp(2πi p·δ) es un signo que depende de la carga. El gravitino no tiene carga gauge, así que h siempre lo elimina. La función de partición de Z6 × Z2 se obtiene de forma exacta a partir de la del modelo supersimétrico. La covarianza modular se cumple con error 3 · 10⁻¹³ (desplazamientos 1605 y 1812, las dos torsiones discretas ε = ±1) y todas las multiplicidades salen enteras y no negativas.

**Taquiones.** Hay un estado con masa² negativa que ninguno de los 4 módulos del bloque (2, 2) puede quitar cuando su momento en el bloque (2, 2) del plano 3 es cero. Pasa en dos casos: p_L² = 1 sin momento derecho, o p_L² = 5/3 (sector θ²h, o sector h con r² = 2/3).

| condición | número de δ |
|---|---:|
| todos | 16383 |
| δ² entero y 2δ·h_θ entero, con el representante d ∈ {0,1}¹⁴ | 3411 |
| de estos, sin candidato a taquión permanente | 262 |
| y además algún SU(3) sin romper | 110 |

**Corrección (22 de diciembre de 2026).** La lista de los 3411 no está completa. El operador h depende de δ módulo I, pero 2δ·h_θ no: cambia en múltiplos de 1/3 al sumar a δ un vector de I. Se probaba un solo representante. Los δ coherentes son todos los que tienen δ² entero, **10239**, y 765 no tienen candidato a taquión permanente. Bajo el grupo de Weyl del grupo gauge, que relaciona modelos iguales, los 10239 forman 1279 clases y la lista toca 961. De las 81 clases sin candidato toca 59. Las otras 22 tienen un SU(3) roto (16) o ninguno (6); se han calculado después (sección 56) y ninguna da tres familias completas con un vector F. Donde esta sección dice «los desplazamientos», se refiere a los de la lista. La lista y su numeración no cambian; la función completa es `complete`.

**Corrección (22 de diciembre de 2026, R6063).** Lo que se cuenta aquí son **candidatos**: vectores de la red que podrían dar un taquión. La proyección por θ elimina algunos, y eso depende de ε. Decíamos «sin taquión permanente» y dábamos por perdidos los demás desplazamientos. Era un error: el 2532 estaba entre los descartados y con ε = −1 no tiene ninguno (sección 56).

**Corrección (22 de diciembre de 2026, R6060 y R6061).** Esta prueba solo considera 4 de los 16 módulos del toro. Los otros 12 rompen los su(3) de nivel 2 y podrían dar momento derecho a alguno de esos estados. Con los 16, la lista de descartados podría ser más corta. Solo está comprobado que el taquión del 1605 es permanente.

**Contenido** en el punto racional del espacio de módulos (se numera δ en la lista de los 3411; el signo ± del contenido depende de ε y de cuál de los dos SU(3) sea el color):

| δ | SU(3) rotos | taquiones | fermiones de Weyl | dobletes de quarks netos | tripletes de color netos | otros |
|---|---:|---:|---:|---:|---:|---|
| 109, 685, 1325, 194, 898, 1091, 258, 408, 429 | 1 | 0 | 266 | 3 | −6 | nada coloreado |
| 211, 915, 1342 | 1 | 0 | 242 | 3 | −6 | nada coloreado |
| 131, 1782, 1787, 2528 (ε = +1) | 1 | 0 | 274 | 3 | −13 | un sextete |
| los mismos (ε = −1) | 1 | 0 | 250 | 1 | 5 | un antisextete |
| 14, 16, 18 | 0 | 4 | 188 | 3 | 1 | un antisextete |
| 533, 554, 789, 938 | 2 | 0 | 280 | 1 | −9 | un sextete |
| 149, 167, 213, 217, 640, 644 | 2 | 4 | 230 | 1 | −2 | nada coloreado |
| 1605 (con taquión permanente) | 1 | 6 | 218 | 3 | −6 | nada coloreado |

Los doce primeros son modelos de cuerda sin supersimetría, sin taquiones a nivel árbol en ese punto y con **exactamente tres familias netas de quarks** bajo SU(3) × SU(2).

En los doce, el punto racional está en el borde de una región con taquiones: cualquier movimiento de los 16 módulos crea uno a primer orden (sección 55). «Sin taquiones» se refiere solo a ese punto.

**El obstáculo (R6049).** Ninguna hipercarga completa las familias de leptones en estos doce modelos. No vale para toda la órbita 0: el 2532 lo evita (sección 57). En los doce modelos hay un triplete débil neto con carga abeliana, T. Para cualquier Y sin anomalías se cumple

Σ Y(dobletes de quarks netos) = −Y(T)/2.

Con tres familias la suma vale 3 · 1/6 = 1/2, de modo que Y(T) = −1. T es entonces un triplete quiral con cargas eléctricas 0, −1 y −2. No puede tener masa mientras no se rompa la simetría electrodébil, y no hay nada parecido en los datos. La identidad se ha comprobado como relación lineal entre los vectores de carga: vale para todo U(1) sin anomalías, no solo para los de una lista.

**Alcance.** Se han calculado los 19 δ de la lista con cero o un SU(3) roto, con las dos torsiones. De los 91 con dos rotos solo un representante por clase; las clases usan la norma y las paridades de los fermiones de los sectores de θ, y no son una prueba de equivalencia. Las cuentas son a nivel árbol: la energía del vacío a un lazo y la estabilidad de los módulos no se han calculado. No se ha estudiado un SU(2) débil que sea diagonal entre dos SU(3).

*Estado: numerical.* Script: [`e6_no_susy.py`](../agents/opus-5.5-high/scripts/e6_no_susy.py); datos en [`e6_no_susy.json`](../agents/opus-5.5-high/data/e6_no_susy.json).

## 49. R6050: tres familias completas del Modelo Estándar, sin supersimetría y sin taquiones

> **Aviso.** Este es un modelo a nivel árbol en un punto del espacio de módulos, no un vacío estable. El punto está en el borde de una región con taquiones (sección 51) y es una silla del potencial (sección 55). La región sin taquiones del mismo modelo está en la sección 54.

La construcción de la sección 48 aplicada a la órbita 5, cuyo punto de partida tiene su(3)₂⁴ ⊕ su(3)₁ ⊕ u(1)⁴. En la lista de `admissible`, que no es completa (véase la corrección al final de la sección), el **610** es

d = (0,0,1,1,0,0,0,1,1,1,1,1,0,0), con 2δ = d·(base de I).

**Grupo gauge.** SU(3)_c × SU(2)_w × U(1)_Y × [SU(3) × SU(2)²] × U(1)⁶. Color y débil tienen nivel 2. Los factores entre corchetes son neutros bajo la hipercarga.

**Fermiones izquierdos sin masa** (400). Neto bajo el Modelo Estándar: **3 × (Q + uᶜ + dᶜ + L + eᶜ)**. Contenido completo, con 6Y como subíndice y Q escrito como 3:

| campo | número | conjugado | neto |
|---|---:|---:|---:|
| Q (3,2)₁ | 5 | 2 | 3 |
| uᶜ (3̄,1)₋₄ | 5 | 2 | 3 |
| dᶜ (3̄,1)₂ | 17 | 14 | 3 |
| L (1,2)₋₃ | 23 | 20 | 3 |
| eᶜ (1,1)₆ | 5 | 2 | 3 |
| (3,2)₋₅ | 1 | 1 | 0 |
| (1,1)₀ | 128 | – | – |
| (8,1)₀, (1,3)₀ | 1, 1 | – | – |

**Lo que cumple.**

1. No hay gravitino, y no hay taquiones en ninguno de los ocho sectores (cálculo exacto por debajo de masa cero).
2. k_Y/k_2 = 5/3, la normalización con la que las tres fuerzas parten iguales a nivel árbol.
3. **Todas las partículas sin masa tienen carga eléctrica estándar**, también los escalares y el sector oculto. Las cargas fraccionarias son un defecto habitual de las cuerdas heteróticas; aquí no aparecen a masa cero.
4. Hay escalares sin masa con las cargas del doblete de Higgs (39 dobletes complejos).

**Comprobaciones.**

* La función de partición es covariante modular con error 2 · 10⁻¹⁴, y todas las multiplicidades son enteras.
* Los fermiones cumplen la relación de Green y Schwarz Tr qᵢqⱼqₖ = (Tr qᵢ G_jk + permutaciones)/12 para las 14 cargas de Cartan, con violación 10⁻¹³. Mezcla todos los sectores a la vez y no se ha impuesto. Ha servido además para detectar un atajo incorrecto en otros modelos: h no actúa siempre en los sectores de θ solo a través de la carga. Aquí los ocho sectores están calculados sin ese atajo.
* La búsqueda de hipercarga es completa: cualquier combinación real de las 14 cargas sin anomalías. En la órbita 0 supersimétrica recupera las 378 lecturas conocidas.

**Otros.** Los desplazamientos 607 y 42 dan también tres familias. En las lecturas miradas aparecen pares de estados con carga 1/2 y 1/6.

**Lo que no está hecho.** Es un resultado a nivel árbol en un punto del espacio de módulos. No se han calculado la energía del vacío a un lazo, las masas que los lazos dan a los 1084 escalares ni la estabilidad del dilatón. Tampoco qué valores esperados quitan los estados de más, los seis U(1) extra (uno anómalo) y el grupo oculto, ni los acoplamientos de Yukawa. Existen otros modelos heteróticos sin supersimetría, sin taquiones y con tres familias en la literatura ([arXiv:1407.6362](https://arxiv.org/abs/1407.6362), [arXiv:1502.03087](https://arxiv.org/abs/1502.03087), [arXiv:1506.03114](https://arxiv.org/abs/1506.03114)); hay una comparación breve en el [informe de la revisión](../agents/opus-5.5-high/reports/verify-610.md).

**Corrección (22 de diciembre de 2026).** (1) La lista de la órbita 5 tiene 3415 desplazamientos y los coherentes son 10239. En clases bajo el grupo de Weyl son 237 de 255: casi todos los que faltaban son copias de otros ya presentes, y solo 92, en 18 clases, son nuevos. El modelo 610 no cambia. (2) La prueba de las cargas eléctricas permitía elegir el signo de la trialidad en cada multiplete. Astra encontró el hueco. La prueba correcta, con un solo signo, está en la sección 50 y 610 la pasa.

*Estado: numerical.* Script: [`e6_no_susy_orbits.py`](../agents/opus-5.5-high/scripts/e6_no_susy_orbits.py); datos en [`e6_no_susy_orbits.json`](../agents/opus-5.5-high/data/e6_no_susy_orbits.json).

## 50. R6051 y R6052: revisión del modelo 610 y cargas eléctricas a toda masa

**El espectro, por otra vía (R6051).** Se han enumerado los estados sector por sector: momentos en la red fija de θᵃ desplazada por a·h_θ + al·δ, momentos derechos, osciladores y puntos fijos, y después la proyección por h y θ. No usa el motor de funciones de partición de la sección 49. Los ocho sectores coinciden estado a estado: carga, momento derecho y multiplicidad. Tampoco hay candidatos a taquión, ni siquiera antes de proyectar.

La hipercarga es, en fracciones exactas,

6Y = (0,0,0,0,−3,−4,1,−2,5,−1,−6,0,0,0) sobre las 14 cargas,

con k_Y = 10/3. Es ortogonal a las 18 raíces sin romper. La relación de Green y Schwarz se cumple de forma exacta. El número de dobletes es par en todos los SU(2).

**Límites de la revisión.**

* Qué helicidad se llama izquierda se fija por comparación: es un signo global, el mismo en los ocho sectores.
* El signo de la torsión discreta también. Las dos elecciones son coherentes y dan espectros distintos; una de ellas es la de R6050.
* Las fases de θ en los sectores θ² y θ³ salen de una transformación modular, no de operadores de vértice.
* La comprobación de los 144 pares de la función de partición (error 6 · 10⁻¹³) usa el mismo motor que R6050.
* La red, el giro y h_θ se toman del cálculo anterior.

**Las cargas eléctricas (R6052).** Sean t la trialidad de color, l₁ + 2l₂ con las etiquetas de Dynkin, y Q = T₃ + Y la carga eléctrica. Si Q + t/3 es entero, los singletes de color tienen carga entera, los quarks la suya habitual, y ningún hadrón es fraccionario. En 610 esa suma es un producto escalar:

Q + t/3 = p·F, con F = (0,0,0,0,−1,0,−1,−1,2,−1,−1,0,0,0) en la base de I.

1. Las componentes son enteras: F está en I. Un momento p del sector θᵃ sin desplazar está en I_a*, el dual de una red que contiene a I. Luego p·F es entero.
2. F·h_θ = 7 y F·δ = 0. Los desplazamientos de los sectores torcidos suman enteros.
3. Los osciladores no llevan estas cargas.

Por tanto **Q + t/3 es entero en todo el espectro perturbativo, en cualquier sector y a cualquier masa**. *Estado: symbolic* (un argumento corto con datos exactos; no está en Lean). Los estados sin masa lo confirman con un único signo de la trialidad: 0 fallos en 400 fermiones y 1084 escalares reales. Con el signo opuesto fallan 168 y 456.

F² = 4 es la suma 4/3 + 1 + 5/3 del color, la fuerza débil y la hipercarga. Dicho con niveles, k₃/3 + k₂/4 + k_Y/4 = 2/3 + 1/2 + 5/6 = 2, un entero, que es la condición conocida ([hep-th/9510223](https://arxiv.org/abs/hep-th/9510223), sección 6). Con niveles (1, 1, 5/3) la suma sería 1 y F² = 2: F sería una raíz y el grupo crecería. El nivel 2 lo evita.

*Scripts:* [`verify_610_hamiltonian.py`](../agents/opus-5.5-high/scripts/verify_610_hamiltonian.py), [`verify_610_hypercharge.py`](../agents/opus-5.5-high/scripts/verify_610_hypercharge.py), [`verify_610_certificate.py`](../agents/opus-5.5-high/scripts/verify_610_certificate.py), [`verify_610_closure.py`](../agents/opus-5.5-high/scripts/verify_610_closure.py).

## 51. R6053 y R6054: la energía del vacío del modelo 610, y el punto racional está al borde de los taquiones

**Primero, lo malo.** Las secciones 49 y 50 calculan el modelo 610 en el punto racional. En ese punto no hay taquiones, pero **está en el borde de una región que los tiene**. Los escalares sin masa de los sectores h y θ²h tienen 264 momentos distintos en las 8 + 2 direcciones que se mueven. Un movimiento ε de los 16 módulos del toro cambia su masa² en proporción a t·ε, con t = p_L ⊗ p_R. Los tensores t, con pesos positivos, suman cero y generan las 16 direcciones. Si ninguna masa² bajase, todas las t·ε serían ≥ 0 con suma cero, luego todas serían cero y ε = 0. *Cualquier movimiento crea un taquión.* Lo mismo pasa en los 40 representantes sin taquiones de la órbita 5 (R6054). R6050 sigue siendo cierto como estaba escrito, pero ese punto no es un vacío estable. La razón, una simetría exacta, está en la sección 55.

**La energía a un lazo (R6053).** Con V = −(M⁴/2) ∫_F d²τ/τ₂² Z y M = M_s/2π ([arXiv:1502.03087](https://arxiv.org/abs/1502.03087)), en el punto racional

V = −0,0322564 M_s⁴,

con error relativo 2 · 10⁻⁸ al cambiar nodos y corte. La misma convención da −725,967 para la cuerda SO(16) × SO(16) en diez dimensiones; el artículo da 725 con el signo opuesto. Fuera del punto racional la integral diverge.

**El dilatón.** En el marco de Einstein V_E ∝ g⁴ V. Mientras V ≠ 0, el dilatón rueda. *Symbolic para la potencia.*

*Estado: numerical.* Scripts: [`e6_vacuum_energy.py`](../agents/opus-5.5-high/scripts/e6_vacuum_energy.py), [`e6_vacuum_moduli.py`](../agents/opus-5.5-high/scripts/e6_vacuum_moduli.py), [`e6_no_susy_moduli_edge.py`](../agents/opus-5.5-high/scripts/e6_no_susy_moduli_edge.py). Informe: [`vacuum-energy.md`](../agents/opus-5.5-high/reports/vacuum-energy.md).

## 52. R6055: reglas de selección para las masas del modelo 610

**Estas reglas son del punto racional antiguo.** En la región sin taquiones cambian: allí no hay Yukawa del top sin vevs ni masas con uno solo (sección 61).

Son condiciones necesarias, no amplitudes: un término permitido puede tener coeficiente cero. Todo se refiere al punto racional, que es una silla del potencial (sección 55). El informe de origen decía que el modelo 42 tenía cuatro direcciones seguras; no las tiene, y está corregido.

* **Top.** Q uᶜ H existe sin ningún valor esperado extra. En la órbita 5 supersimétrica hacían falta cinco.
* **Pares sobrantes.** Con un solo valor esperado por término pueden ganar masa los 2 pares de Q, 2 de uᶜ, 14 de dᶜ, 20 de L y 2 de eᶜ, todos los necesarios. Hay conjuntos comunes que además rompen los diez Cartan extra y dejan Y sin masa, también con el axión.
* **Lo que no gana masa** con uno ni con dos valores: el par (3,2)₋₅ + conjugado, el triplete débil y el octete. Lo impide el momento derecho, no una carga.
* **Un quark up queda sin masa** hasta dos valores esperados: las 8 entradas cúbicas de la matriz up comparten un Q o un uᶜ, y el rango es 2.
* **Precio.** Todos los conjuntos encontrados encienden parejas que son fuente de términos cúbicos del potencial. No se ha comprobado que resuelvan las ecuaciones de movimiento.
* **Protón.** Hay cuatro fermiones que violan el número bariónico sin valores esperados, y 16 de los 41 tripletes escalares de 6Y = −2 pueden mediar la desintegración.

*Estado: numerical* para las reglas; *conjecture* para la existencia del vacío. Informe: [`yukawa-610.md`](../agents/opus-5.5-high/reports/yukawa-610.md).

## 53. R6056: los vecinos del 610

Los 40 representantes sin taquiones de la órbita 5 dan **nueve espectros sin masa distintos**; el del 610 sale 12 veces. Diecisiete mapas enteros explícitos llevan un modelo a otro: conservan la matriz de Gram y h_θ, y llevan δ a δ′. Prueban la igualdad de los espectros sin masa; para la teoría completa es *conjecture*.

Solo el **610 y el 629** tienen a la vez tres familias netas, k_Y/k_2 = 5/3 y ninguna carga fraccionaria sin masa. El 629 no es una copia: su SU(2) débil está dentro de un SU(3) sin romper, con cuatro vectores de |6Y| = 3. En los dos, los pares (3,2) de |6Y| = 5 solo pueden acoplarse a escalares neutros bajo las 14 cargas.

Quedan siete órbitas de Weyl nuevas de la órbita 5 sin espectro, y las demás órbitas de transposición.

*Estado: numerical.* Script: [`e6_no_susy_sweep.py`](../agents/opus-5.5-high/scripts/e6_no_susy_sweep.py). Informe: [`no-susy-sweep.md`](../agents/opus-5.5-high/reports/no-susy-sweep.md).

## 54. R6057, R6058 y R6059: la región sin taquiones rodea un borde supersimétrico

**Notación.** N es la red en la que θ = −1, de signatura (8,2). Cada punto del espacio de módulos parte un vector de N en x (izquierda) e y (derecha), con x² − y² fijo.

**La clase especial.** Entre las 3072 clases de N\*/N hay una sola, c\*, con F_{c+c\*} = −F_c para toda c con c·c\* entero (error 2 · 10⁻¹¹). Sea n un vector nulo de esa clase. n − δ está en la red de Narain, así que n es un momento neutro del sector h. Con el oscilador del espacio-tiempo y el espinor derecho es un **gravitino con α′m² = 2y_n²**. Cuando y_n → 0, los bosones y los fermiones de c y c + c\* se cancelan: la supersimetría vuelve, a distancia infinita. En el punto racional y_n² = 1.

**Cota (R6057).** Un candidato a taquión p del sector h tiene p² = 1. Como p − n está en Γ, que es par, p·n es semientero. Entonces

1/2 ≤ |p·n| ≤ (|x| + |y|)|y_n|,

y un taquión tiene |x| + |y| < 2. En θ²h, |x| + |y| < 1,58, y las 396 clases posibles tienen c·c\* semientero. **Si |y_n| < 1/4, es decir, m₃/₂ < M_s/√8, no hay taquiones.**

**Dos puntos exactos (R6057).** El motor de ocho sectores en dos puntos racionales con y_n² = 0,0513:

| | punto racional | todo el grupo gauge | solo el Modelo Estándar |
|---|---:|---:|---:|
| fermiones de Weyl | 400 | 288 | 280 |
| familias netas | 3 | 3 | 3 |
| Q, uᶜ, eᶜ (cada uno) | 5 + 2 | 4 + 1 | 4 + 1 |
| dᶜ | 17 + 14 | 13 + 10 | 13 + 10 |
| L | 23 + 20 | 13 + 10 | 13 + 10 |
| (3,2)₋₅ | 1 + 1 | 1 + 1 | 1 + 1 |
| dobletes de Higgs complejos | 39 | 23 | 23 |
| U(1) además de Y | 6 | 6 | 8 |
| N_b − N_f | 352 | 88 | 76 |

No hay taquiones ni candidatos antes de proyectar. El escalar más ligero de las clases peligrosas tiene α′m² ≥ 0,83. Los módulos solo mueven N, y las cargas, F, h_θ y δ son ortogonales a N: **k_Y/k_2 = 5/3 y R6052 valen en todo el espacio de módulos**.

**El muro.** Entre el punto racional y esta región hay taquiones por cualquier camino. En la geodésica la masa² baja hasta −0,60/α′. Hay además un bolsillo aparte, de radio 0,005 a 0,03, donde está el punto con V = +0,0236 M_s⁴ del informe de energía.

**La energía en la región (R6058).** Cerca del borde V ≈ −19,54 N y_n⁴ M_s⁴/(2(2π)⁴), con N = N_b − N_f sin líneas de Wilson; con ellas el coeficiente cambia y puede cambiar de signo. Si V < 0, empuja hacia el muro; si V > 0, hacia el borde supersimétrico. Con las seis direcciones que conservan el grupo gauge, 47 búsquedas dan seis puntos estacionarios, **todos de silla**, con V entre −2,0 · 10⁻⁴ y +2,1 · 10⁻⁵ M_s⁴. En las otras diez el gradiente se anula por simetría. Aunque hubiera un mínimo, V ≠ 0 deja al dilatón sin equilibrio.

**Interpretación (R6059, *heuristic*).** El 610 es un modelo supersimétrico con la supersimetría rota por el tamaño de una dirección interna, como en Scherk y Schwarz. Lo apoya que en los sectores de θ y θ³ los escalares sin masa de un sector h tengan las cargas de los fermiones del otro. Falta identificar el modelo de partida. El modelo de partida no es ninguna de las siete órbitas, por el determinante de su red fija: 768 frente a 3072 *(corregido el 22 de diciembre; antes se apoyaba en R6045, refutado)*. *Era la pregunta abierta más importante; la responde la sección 63.*

*Estado: numerical; la cota en el sector h y la invariancia de F son symbolic.* Script: [`e6_region_610.py`](../agents/opus-5.5-high/scripts/e6_region_610.py). Datos: [`e6_region_610.json`](../agents/opus-5.5-high/data/e6_region_610.json). Informe: [`region-610.md`](../agents/opus-5.5-high/reports/region-610.md).

## 55. R6060, R6061 y R6062: por qué el punto racional es inestable, y qué cambia en la región

**La simetría (R6060).** En el punto racional se puede aplicar el giro θ solo al lado derecho: R = (1, θ_R) lleva la red a sí misma. Se ha comprobado con matrices exactas en las órbitas 0, 2, 3, 4, 5 y 6. En las dos direcciones derechas que se mueven, R vale −1. Como δ y h_θ son puramente izquierdos, R conserva cada sector y su proyección. Por tanto cambia t = x ⊗ y por −t: **por cada escalar cuya masa² sube hay otro cuya masa² baja lo mismo**, para cualquier δ. *Estado: symbolic.*

De ahí sale una prueba barata. Si t·ε ≥ 0 para todos los t, también −t·ε ≥ 0, y entonces t·ε = 0. Las direcciones seguras a primer orden tienen dimensión 16 − rango(t).

**Los 25 modelos de tres familias (R6061).** Son 13 desplazamientos de la órbita 5 y 12 de la órbita 0. El rango es 16 en todos, así que no queda ninguna dirección segura. (El 2532 de la sección 56 no está en esa lista: su rango es 12.) El rango es exacto; la lista de vectores es *numerical*.

**Una silla, no un mínimo.** Todos los escalares tienen masa cero en ese punto, y el primer término del potencial es cúbico:

V₃ = (4/α′) Σ_p (x·ε·y) |χ_p|².

Es distinto de cero y cambia de signo con ε. El potencial baja en alguna dirección, sea cual sea el término cuártico. El descenso va a V < 0, así que no puede acabar en la región sin taquiones, donde V = 0 a nivel árbol y χ = 0. A dónde va no se sabe.

**En la región (R6062).** De los 9496 términos cúbicos entre escalares que permiten las reglas de la sección 52, **ninguno** está libre de los sectores h y θ²h. En la región sin taquiones los escalares de esos sectores tienen masa. En un punto genérico no queda, pues, ningún término cúbico entre escalares sin masa, y la inestabilidad del punto racional no se repite. *Estado: numerical; hereda las reglas de selección.* No cubre los puntos especiales: el que usa el informe para su comprobación exacta tiene 84 escalares sin masa más, en el sector θ².

| pregunta | estado |
|---|---|
| ¿es el punto racional un mínimo a nivel árbol? | no, es una silla |
| ¿hay regiones sin taquiones en otros modelos? | una búsqueda local las sugiere en los siete mirados; solo la del 610 está comprobada con el espectro exacto |
| ¿es estable la región del 610 a nivel árbol? | sin términos cúbicos; **el cuártico no está calculado** |
| ¿a dónde lleva la condensación desde el punto racional? | sin decidir |

*Script:* [`e6_tree_stability.py`](../agents/opus-5.5-high/scripts/e6_tree_stability.py) (`--checks` repite la simetría en las seis órbitas, el recuento de términos cúbicos y el control de segundo orden en medio minuto). Datos: [`e6_tree_stability.json`](../agents/opus-5.5-high/data/e6_tree_stability.json). Informe: [`tree-stability.md`](../agents/opus-5.5-high/reports/tree-stability.md).

## 56. R6063 y R6064: elegir primero las cargas eléctricas

**El método.** En la sección 50 las cargas eléctricas salen enteras porque un vector F de la red I cumple F·h_θ y F·δ enteros. Aquí se usa al revés: primero se listan los F con F² = 4 (lo que piden los niveles 2, 2 y k_Y = 10/3) y F·h_θ entero, y después se miran solo los δ con F·δ entero. Las cargas ya no hay que comprobarlas.

**Dónde existe F (R6064).** La enumeración es completa. Con k_Y/k_2 = 5/3 y la fuerza débil en una raíz, solo hay F en las órbitas **0, 1 y 5**. En las órbitas 2, 3, 4 y 6 todo modelo de este tipo tiene cargas fraccionarias en algún nivel de masa.

**La órbita 5 entera.** De 446 casos (δ, ε), 111 no tienen taquión en el punto racional, con 15 espectros. Tres tienen tres familias: el 610, el 629 y uno nuevo, el 945 con ε = −1, que solo tiene 240 fermiones. Ninguno tiene dirección segura.

**El modelo 2532 (R6063).** Órbita 0, ε = −1, δ = (1,1,0,0,0,0,1,1,0,…)/2 en la base de I. El número es la posición en `admissible` de otro miembro de su clase de Weyl, (1,1,0,0,1,0,0,1,0,…), con el mismo espectro.

* Grupo SU(3)_c × SU(2)_w × SU(3) × U(1)⁹ en el punto racional; Y es uno de los U(1).
* 6Y = (0,4,−8,−3,−3,−2,−2,−6,0,…) y F = (0,1,−2,−1,−1,−1,−1,−1,0,…).
* Tres familias netas, k_Y/k_2 = 5/3 y cargas estándar a toda masa. No tiene el exótico (3,2) con |6Y| = 5.
* Los tensores t de la sección 55 tienen rango 12. Quedan **4 direcciones seguras** de 16.

Al avanzar por esas direcciones se llega a un punto interior con un entorno abierto sin taquiones, donde quedan 202 fermiones.

| | punto racional | punto interior |
|---|---:|---:|
| fermiones de Weyl | 280 | 202 |
| Q, uᶜ, dᶜ, L, eᶜ | 7+4, 4+1, 9+6, 8+5, 5+2 | 4+1, 4+1, 6+3, 8+5, 5+2 |
| otras parejas | (6,1) con 6Y = −4; (1,3) con 6Y = 6 | las mismas |
| octete, tripletes débiles neutros, singletes neutros | 1, 2, 89 | 1, 2, 65 |
| escalares reales | 560 | 296 |
| dobletes complejos tipo Higgs | 11 | 11 |
| N_b − N_f | 60 | −60 |

**Alcance.** En las órbitas 0 y 1 solo se ha mirado una muestra: 103 y 60 clases de las 1119 que admiten F en cada una. *Estado: numerical.* Script: [`e6_charge_rule.py`](../agents/opus-5.5-high/scripts/e6_charge_rule.py). Informe: [`charge-rule.md`](../agents/opus-5.5-high/reports/charge-rule.md).

## 57. R6065, R6066 y R6067: revisión del 2532, su energía y por qué su región es acotada

**La revisión (R6065).** El motor exacto y la enumeración directa de la sección 50 coinciden estado a estado en los ocho sectores, en el punto racional y en un punto racional del interior. La hipercarga, F y la relación de Green y Schwarz se cumplen con fracciones exactas. La covarianza modular se cumple en los 144 pares con error 6 · 10⁻¹³, con las dos torsiones.

**Los taquiones que faltan.** Hay seis candidatos en el sector θ²h, con p_R = 0 y α′m² = −2/3. θ los deja fijos y vale −1 sobre los seis cuando ε = −1. El signo se ha fijado de tres maneras:

1. la traza de θ en los sectores h, θ²h y θ³h es la transformada modular de la traza de h en el sector θ (error menor que 10⁻¹²);
2. si se cambia ese signo en un solo sector, falla la relación de Green y Schwarz (en h y θ²h) o las multiplicidades dejan de ser enteras (en θ³h);
3. el motor exacto da cero taquiones con ε = −1. Con ε = +1 quedan los seis.

**Por qué evita R6049.** En los modelos de R6049 recalculados (109, 211 y 1325) los tres dobletes de quarks netos salen de θ³, y hay un solo triplete débil con carga. En el 2532 salen de θh, y el triplete con Y = −1 viene con su conjugado exacto bajo todas las cargas. La identidad de R6049 no se cumple (residuo 0,44).

**La energía a un lazo (R6066).** Es **positiva** en todos los puntos calculados:

| punto | V/M_s⁴ | N_b − N_f |
|---|---:|---:|
| racional | +0,016748 | 60 |
| interior | +0,020553 | −60 |
| único punto estacionario hallado | +0,020286 | −72 |

* Aquí la parte de Z que no depende del toro no es cero, al contrario que en el 610. Contiene −6 taquiones, que cancelan los +6 del vector nulo. Hay que integrar las dos partes juntas.
* V sube al entrar en la región por las direcciones seguras. La fuerza devuelve al borde.
* Los diez descensos acaban en el muro de taquiones. El punto estacionario es una silla: V sube en 3 direcciones y baja en 13.
* Con V > 0 el dilatón se va hacia acoplamiento débil. **No hay vacío estático a este orden.**

**Sin borde supersimétrico (R6067).** Un gravitino necesita p_L = 0, y eso exige δ ∈ I\*. En el 610 se cumple. En el 2532 dos componentes de δ·I valen 1/2: ninguna forma del toro da un gravitino ligero.

**La región es acotada (R6067).** Sea p uno de los seis candidatos y w ≠ 0 un vector nulo de N, la red donde θ = −1. θ intercambia p + w y p − w, así que siempre sobrevive una combinación de los dos, con

α′m² = 2 (w_R² − 1/3).

Donde no hay taquiones, w_R² ≥ 1/3 para todo vector nulo. Ir a infinito en el espacio de módulos acorta siempre algún vector nulo (criterio de Mahler). Por tanto el cierre de la región es compacto, módulo dualidades. En el 610 la región llega hasta un límite infinito donde V → 0; aquí no hay esa salida. *Estado: symbolic, con el criterio de Mahler como resultado conocido.*

| pregunta sobre el 2532 | estado |
|---|---|
| ¿tres familias, cargas y ausencia de taquiones? | sí, dos métodos |
| ¿es el punto interior un mínimo? | no: V tiene pendiente |
| ¿hay un mínimo de V dentro? | no encontrado; búsqueda local |
| Yukawas, exóticos, protón | sección 62 |

*Scripts:* [`verify_2532.py`](../agents/opus-5.5-high/scripts/verify_2532.py) y [`e6_vacuum_2532.py`](../agents/opus-5.5-high/scripts/e6_vacuum_2532.py). Informe: [`model-2532.md`](../agents/opus-5.5-high/reports/model-2532.md).

## 58. R6068, R6069 y R6070: quitar los módulos del toro, y dos trampas

**La idea.** Los modelos anteriores caen porque una deformación del toro baja la masa² de algún escalar. Aquí se elimina el toro deformable. Los 16 módulos son (8 direcciones izquierdas con θ = −1) × (plano derecho 3). Sea σ = −1 solo en esas 8 direcciones izquierdas. El elemento

h = σ (−1)^F e(p·δ)

cambia el signo de los 16 y ninguno sobrevive. σ es una simetría en las órbitas 0 y 2 a 6: la red K donde θ = −1 se parte en el punto racional como E₈(2) ⊕ A₂(−2). Necesita además que no aparezcan vectores con p_L = 0 y p_R² = 1 en el sector h: serían 16 módulos nuevos.

**Dos modelos de la órbita 5 (R6068).** Ninguno tiene supersimetría ni taquiones a nivel árbol. Los dos tienen tres familias netas.

| | A | B |
|---|---|---|
| 2δ en la base de I (s = +1) | 10111011001111 | 10111100011010 |
| grupo | SU(3)² × SU(2)³ × U(1)⁷ | SU(3)³ × SU(2)² × U(1)⁶ |
| fermiones, escalares reales | 326, 584 | 240, 720 |
| N_b − N_f | 0 | 316 |
| k_Y/k_2 | 11/3 | 5/3 |
| F², F·h_θ, F·δ | 6, 10, −1 | 4, −9, 2 |
| Q, uᶜ, dᶜ, L, eᶜ | 4+1, 10+7, 9+6, 11+8, 30+27 | 4+1, 3+0, 9+6, 8+5, 3+0 |
| escalares neutros bajo las 14 cargas | 0 | 16, en θ³h |
| falta romper | un SU(2) con vectores de Y = ±1 | el SU(3) que contiene el SU(2) débil |

**La revisión.** Una enumeración directa que no usa el motor modular da el mismo espectro carga a carga. Covarianza modular en los 144 pares: 4 · 10⁻¹³. Con fracciones exactas: Green y Schwarz, Tr Y = Tr Y³ = 0 y ninguna anomalía global de SU(2). F está en I y sus productos con h_θ y δ son enteros, así que las cargas son estándar a toda masa. Hay tres candidatos a taquión en θ²h; con s = +1 la proyección los quita y con s = −1 sobreviven.

**B es el modelo 945 (R6070).** El 945 (ε = −1) de R6064 tiene los mismos números en cada sector, con h y θ³h intercambiados, las mismas normas de carga y la misma Z(τ) en tres puntos con 12 cifras. Sus 16 módulos del toro son los 16 escalares neutros de θ³h de B. **B no tiene el toro congelado.** El número de escalares neutros bajo las 14 cargas no depende de la descripción: en A es 0, y A sí los ha perdido.

**No son mínimos (R6069).** Un escalar sin torcer cargado φ es J_β × (dirección derecha), con J_β una corriente izquierda. Su acoplo con dos escalares χ de h es el de R6060 con una raíz β en lugar de una corriente de Cartan:

V₃ = (4/α′) Σ φ p_R χ\*(p_L + β) T_β χ(p_L) + c.c., con |T_β|² = β²/2.

En A y en B, 12 etiquetas de φ tienen acoplo no nulo, con 56 términos. V₃ es impar y no hay términos de masa, luego el origen es una silla. En A, 36 de los términos solo tienen campos neutros bajo el Modelo Estándar; en B, los 56.

**Módulos cargados.** Una raíz β de un SU(3) de nivel 2 viene de dos corrientes que θ intercambia. h siempre conserva una sola: si es la de θ = +1, β es un bosón de gauge; si es la de θ = −1, es un escalar del plano 3 y un operador exactamente marginal. Quedan 2r módulos cargados, con r el número de esas raíces ortogonales entre sí: 4 en A y 2 en B. **Romper con δ un SU(3) de nivel 2 a SU(2) deja siempre módulos de este tipo.** Al mover uno de ellos, en A y en B, aparecen taquiones en las 24 direcciones probadas.

*Estado: numerical para los espectros; symbolic para los acoplos, dada la lista de estados.* Los cúbicos entre sectores torcidos no están calculados. Scripts: [`e6_frozen_moduli.py`](../agents/opus-5.5-high/scripts/e6_frozen_moduli.py), [`verify_frozen_hamiltonian.py`](../agents/opus-5.5-high/scripts/verify_frozen_hamiltonian.py), [`verify_frozen_charges.py`](../agents/opus-5.5-high/scripts/verify_frozen_charges.py), [`e6_frozen_cubic.py`](../agents/opus-5.5-high/scripts/e6_frozen_cubic.py). Informes: [`frozen-moduli.md`](../agents/opus-5.5-high/reports/frozen-moduli.md) y [`frozen-model-a.md`](../agents/opus-5.5-high/reports/frozen-model-a.md).

## 59. R6071, R6072 y R6073: los límites del método

**Los movedores derechos no bastan (R6071).** Si todos los sectores tuvieran energía derecha ≥ 0 no habría taquiones en ningún punto. No hay ningún caso entre los pares (θ, h) con giros de orden 6 en los planos 1 y 2 y órdenes hasta 24 en el 3, ni entre los giros únicos con denominador hasta 72. *Estado: numerical, solo esos órdenes.*

**La energía a un lazo (R6072).**

| modelo | V/M_s⁴ | N_b − N_f |
|---|---:|---:|
| A | +0,0154870 | 0 |
| B = 945 | −0,0344941 | 316 |
| E (sección 60) | +0,0263772 | −68 |
| C (sección 60) | +0,0085821 | 72 |
| D (sección 60) | 0 (menor que 10⁻⁷) | 0 con el gravitino |

N_b = N_f no hace pequeña la energía de A: solo quita la parte de los estados sin masa. A un lazo, en el marco de Einstein, V ∝ exp(−2√2 φ/M_P) para el dilatón canónico φ. La pendiente es |V′|/V = 2√2/M_P para cualquier modelo con V a un lazo distinta de cero. **Ninguno de los no supersimétricos tiene vacío estático a este orden.**

**La órbita 5 entera (R6073).** Los 6912 desplazamientos congelados son 144 clases, calculadas con las dos torsiones. El grupo de Weyl actúa sobre h_θ + δ, no sobre δ solo.

| SU(3) de nivel 2 sin romper | clases sin taquión | fermiones, escalares | N_b − N_f | r | tres familias con 5/3 |
|---|---:|---:|---:|---:|---|
| cuatro | 9 | 360, 488 | −148 | 0 | no |
| tres (0, 1, 2): B | 9 | 240, 720 | 316 | 1 | sí |
| tres (otros) | 18 | 270, 644 | 180 | 1 | no |
| dos, el cuarto roto: A | 18 | 326, 584 | 0 | 2 | no |
| dos, el cuarto entero | 9 | 326, 592 | 8 | 2 | no |
| uno de los tres primeros | 9 | 294, 624 | 96 | 3 | no |

En las otras 72 clases hay taquiones con las dos torsiones.

**En la órbita 5 no hay ningún modelo con σ que tenga a la vez 5/3 y el SU(2) débil como factor propio**, con los niveles (2,2) y el débil en una raíz. Con cargas estándar k_Y/k_2 = F² − 7/3 y F² es par, así que los valores posibles son 5/3, 11/3, 17/3…

## 60. R6074: el modelo E, y por qué D no servía

**D, la trampa.** En la órbita 0 el modelo D (δ = 00100000000110/2, s = −1) tiene tres familias, 5/3 y ningún acoplo cúbico permitido. Pero su energía a un lazo sale cero. La razón es un gravitino en θ³h: p_L = p_R = 0 con un oscilador izquierdo del espacio-tiempo. (−1)^F quita el gravitino original y la torsión devuelve otro. Sus 264 fermiones son 232 multipletes quirales (464/2) más 32 gauginos. **D es supersimétrico.** Las listas de estados no incluían los gravitinos; ahora se cuentan aparte, y dan 0 en A, B, C y E (R6070).

**E.** Es δ = 00100001110110/2 con s = −1, también en la órbita 0.

| | E |
|---|---|
| grupo | SU(3)³ × U(1)⁸; el SU(2) débil está dentro de un SU(3) |
| fermiones, escalares reales, N_b − N_f | 284, 432, −68 |
| Q, uᶜ, dᶜ, L, eᶜ | 6+3, 3+0, 10+7, 8+5, 5+2 |
| otros fermiones | (3,2) con 6Y = ±5: 1+1; 2 octetes; 2 tripletes débiles; 103 singletes neutros |
| dobletes complejos tipo Higgs | 9 |
| k_Y/k_2; F², F·h_θ, F·δ | 5/3; 4, 2, 0 |
| escalares neutros bajo las 14 cargas | **0** |
| módulos cargados de la sección 58 | **0** |
| U(1) anómalo | uno |

**Comprobaciones.** El motor exacto y la enumeración directa coinciden en los ocho sectores. Hay 18 candidatos a taquión en el sector h; θ los quita todos. Cargas y anomalías con fracciones exactas. *Estado: numerical.*

| pregunta sobre E | estado |
|---|---|
| ¿tres familias, cargas, sin taquiones, sin supersimetría? | sí, dos métodos |
| ¿módulos del toro? | ninguno: no hay ningún escalar neutro |
| ¿acoplos cúbicos de h con los escalares sin torcer? | cero |
| ¿acoplos cúbicos entre escalares torcidos? | 156 tríos permitidos por las reglas; ninguno es cero (sección 66) |
| ¿es estable? | no a nivel árbol: es una silla (sección 66) |
| ¿efecto del U(1) anómalo? | sin mirar; puede mover el punto |
| ¿se puede romper el SU(3) débil hasta SU(2)? | 12 estados escalares tienen la carga adecuada; coste sin calcular |
| ¿vacío estático? | no a un lazo: V ≠ 0 y el dilatón se mueve |
| Yukawas, pares sobrantes, protón | sin mirar |

**C**, δ = 00101010000110/2 con s = −1, también cumple 5/3, tres familias y ningún escalar neutro, con 294 fermiones y 600 escalares, pero conserva 2 módulos cargados.

**Alcance.** De las 1280 clases de la órbita 0, 160 tienen r = 0 y de ellas se han calculado 39. *Script:* [`e6_frozen_design.py`](../agents/opus-5.5-high/scripts/e6_frozen_design.py), datos en [`e6_frozen_design.json`](../agents/opus-5.5-high/data/e6_frozen_design.json).

## 61. R6075 y R6076: las masas del 610 lejos del punto racional

Son reglas de selección. Un término permitido puede tener amplitud cero; no se ha calculado ninguna.

**Una paridad lo prohíbe casi todo.** En la región sin taquiones, toda la materia con carga y los 23 dobletes tipo Higgs están en sectores con potencia impar de θ. Esa paridad se conserva, y tres campos impares no se acoplan. **No hay Yukawa cúbico, ni del top, ni masa de pares con un solo vev.** El acoplo del top de la sección 52 usaba un Higgs que aquí ya no es ligero.

| pares extra | Q | uᶜ | dᶜ | L | eᶜ | (3,2)₋₅ | triplete débil | octeto |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| hay | 1 | 1 | 10 | 10 | 1 | 1 | 1 | 1 |
| con masa permitida, un vev | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| con dos vevs | 1 | 1 | 10 | 10 | 1 | 0 | 0 | 0 |

Con un vev, los Yukawas permitidos sobre las tres familias ligeras tienen rango 2, 3, 3 (up, down, leptón) en el fondo de 14 vevs guardado.

**Los dos lados (R6076).** Los estados impares se agrupan en 140 multipletes quirales de una supercarga y 120 de otra, sin que sobre ninguno. Las tres familias están en el primer grupo. Es otra comprobación del borde supersimétrico de la sección 54.

**No hay un vacío limpio.** Un programa entero muestra que ningún conjunto de vevs neutros da masa al par Q, al uᶜ o al eᶜ sin que las reglas permitan algún término cuártico que mezcla los dos lados. Con 8 vevs se permiten todas las masas de Q, uᶜ, dᶜ, L y eᶜ, y quedan 60 de esos términos. Si sus amplitudes son cero, el camino sigue abierto.

**Protón.** Los contactos de cuatro fermiones que violan el número bariónico están permitidos sin vevs.

*Estado: numerical.* Script: [`e6_region_masses.py`](../agents/opus-5.5-high/scripts/e6_region_masses.py). Informe: [`yukawa-region.md`](../agents/opus-5.5-high/reports/yukawa-region.md).

## 62. R6077, R6078 y R6079: Yukawas, U(1) anómalo y protón del 2532

Todo se refiere al punto racional interior con 226 fermiones.

**Yukawas (R6077).** Q uᶜ H de las tres familias está **prohibido sin vevs** y permitido con uno, con rango 3. Lo mismo vale para dᶜ y para los leptones cargados. Sin vevs existe un Q uᶜ H, pero su uᶜ es de los pares extra. Con un solo doblete de Higgs el rango es 2 con un vev y 3 a orden más alto.

**La etiqueta que faltaba.** En ese punto se vuelven sin masa tres cargas de escalares que antes eran pesadas. Su momento derecho sale de la clase del vector de la red en A2\*/A2 y D4\*/D4. Consecuencia: hay 22 términos cúbicos permitidos entre escalares, todos con alguna de esas cargas. En un punto genérico no hay ninguno.

**El término D a un lazo (R6078).** Se calcula la función a un punto en el toro de los campos auxiliares J_A ψ_i ψ̄_i, uno por plano interno:

D₁ + D₂ + D₃ = −Tr q.

En un modelo supersimétrico cada una vale lo mismo y basta con los estados sin masa. Aquí D₁ y D₂ dependen de toda la torre y del punto, y tienen parte en la hipercarga y en B − L, con signos opuestos. El acoplo B∧F sí queda fijado por Tr q.

El polo de la masa a un lazo es m² = (g²M_s²/48π²) Σ_i r_i (q·D_i). Los valores más negativos son −18,0, −15,4 y −15,4, y corresponden justo a los tres escalares que pueden cancelar el término anómalo. **El resto de la masa no está calculado**, y los módulos del toro tienen valores entre −45 y +3 en las mismas unidades. El signo total queda abierto.

**Dos cargas nuevas (R6079).**

| | Q | uᶜ | dᶜ | L | eᶜ | νᶜ |
|---|---:|---:|---:|---:|---:|---:|
| B − L | 1/3 | −1/3 | −1/3 | −1 | 1 | 1 |
| W | 2 | −1 | −1 | 0 | −1 | −1 |
| T (anómala) | 6 | 6 | 6 | 6 | 6 | 6 |

B − L y W son U(1) de gauge sin anomalías. Hay tres neutrinos derechos netos. W y T prohíben a todo orden los cuatro contactos que desintegran el protón: QQQL (6, 24), uᶜuᶜdᶜeᶜ (−4, 24), QQūᶜēᶜ (6, 0) y QLūᶜd̄ᶜ (4, 0), con sus cargas (W, T).

**La elección.**

| vevs | cancela T | pares d y L con masa | protón |
|---|---|---|---|
| 15 campos de θ³h | sí | 1 de 4 y 2 de 5 | protegido a todo orden |
| los 40 posibles | sí | todos | los cuatro contactos permitidos |

Las parejas dᶜ y L que faltan llevan T = 24 y W = ∓2. Solo los campos de θ⁵h, con W = −2, las compensan, y entonces W se reduce a una paridad que no protege. **Es el mismo U(1) el que protege al protón y el que impide esas masas.**

**B − L no se rompe** con ningún campo que pueda estar en un fondo D-plano. Quedaría un fotón extra sin masa.

| pregunta sobre el 2532 | estado |
|---|---|
| ¿Yukawas de las tres familias? | permitidos con un vev; amplitudes sin calcular |
| ¿se puede cancelar el U(1) anómalo sin romper el Modelo Estándar? | sí, con el potencial D habitual (*heuristic*) |
| ¿protón protegido? | sí con 15 vevs; no con todos |
| ¿todas las masas y el protón a la vez? | no, con campos neutros sin masa en fondos D-planos |
| ¿es un vacío alguno de los dos? | sin demostrar |

*Estado: numerical* las reglas, las cargas y D_i; *heuristic* las masas y los vacíos. Script: [`e6_fi_2532.py`](../agents/opus-5.5-high/scripts/e6_fi_2532.py). Informe: [`fi-2532.md`](../agents/opus-5.5-high/reports/fi-2532.md).

## 63. R6080 y R6081: el modelo supersimétrico del que sale el 610

**El modelo de partida (R6080).** Sean Γ₀ los p de Γ con p·δ entero y n el vector nulo de la sección 54, con n − δ ∈ Γ. Entonces

Γ′ = Γ₀ ∪ (Γ₀ + n)

es par, unimodular y estable bajo θ. Su orbifold Z6‑II tiene una supersimetría, ningún taquión y **seis** familias netas. El 610 es su cociente por

g′ = (−1)^F · c · s,

con c un desplazamiento de cargas de orden 2 y s medio paso del toro en la dirección de n. Hay dos clases de reflexiones: θ, con índice 6, y θg′, con índice 0. Queda ½ (6 − 0) = 3. La lista sin masa coincide estado a estado en dos puntos.

Γ′ no es ninguna de las siete órbitas: el determinante de su red fija por θ es 768, y en ellas es 3072.

**El borde.** Al hacer y_n → 0 crece una sola dirección. N′ = U ⊕ K(2), con K = U ⊕ E₆. El límite es una teoría 5D con 8 supercargas sobre un segmento. Cada extremo conserva una mitad distinta, y las tres familias netas están en uno de ellos. Encaja con los dos grupos de 140 y 120 multipletes de la sección 61.

**La energía (R6081).** Con m la masa del gravitino y α las líneas de Wilson,

V = −(93 ζ(5)/64π⁶) n m⁴, n = 44 + Σ_q m(q) C(α·q), C(a) ∝ Σ_(k impar) cos(πka)/k⁵, C(0) = 1.

44 es el balance de los estados sin carga y m(q) el de cada carga sin masa en 5D. Cada nivel 5D de masa M y número neto N añade

−(N M² m²/2π⁴) Σ_(k impar) cos(πka) f(πkM/m)/k³, f(z) = (1 + 3/z + 3/z²) e^(−z).

La relación F_(c+c\*) = −F_c de la sección 54 sale de la identidad de Jacobi. *Estado: numerical; redes y constante, symbolic.*

*Script:* [`e6_susy_boundary.py`](../agents/opus-5.5-high/scripts/e6_susy_boundary.py). Informe: [`susy-boundary.md`](../agents/opus-5.5-high/reports/susy-boundary.md).

## 64. R6082, R6083 y R6084: tantos bosones como fermiones, y por qué no basta

**El punto (R6082).** En la cara 0124567 n = 0, con tres familias netas, el grupo del Modelo Estándar y ningún candidato a taquión. Dos cálculos independientes dan los mismos 386 fermiones de Weyl, 712 escalares reales y 28 vectores.

| m₃/₂ / M_s | V por la fórmula | V por el dominio fundamental |
|---:|---:|---:|
| 0,316 | −3,187 · 10⁻⁶ | −3,191 · 10⁻⁶ |
| 0,224 | −1,464 · 10⁻⁸ | −1,463 · 10⁻⁸ |
| 0,158 | −8,6 · 10⁻¹² | por debajo del error |

V ≈ −(408/2π⁴) M² m² e^(−πM/m), con α′M² = 4/3. (Un primer valor, −3,3 · 10⁻⁸, era error numérico de los niveles con masa. Ahora las multiplicidades son enteros exactos.)

**La silla.** Las masas² de α y de los módulos 5D son proporcionales a

H = Σ_q m(q) S(α·q) q ⊗ q, S(a) ∝ Σ_(k impar) cos(πka)/k³.

En ese punto H tiene valores −40, −40, −32, −8, −8, +8 y +40. La más inestable tiene |m| ≈ 0,4 g m₃/₂. Los dos −8 son un octete de color.

**No hay mínimos con n ≤ 0 (R6083).** Un mínimo de V pide H ≥ 0, y entonces Tr(WH) ≥ 0 para toda W ≥ 0. Con x = q·W·q,

n ≥ 44 − Σ_q |m(q)| máx_a |C(a) − x S(a)|.

Con W proporcional a la identidad basta cuando todas las cargas tienen q² = 2: n ≥ 26,1. En las otras caras se optimiza W. Quedan sin cota dos tipos, con 2 y 3 líneas de Wilson libres, y una rejilla completa da n ≥ 252,9 y 393,0 en sus mínimos. La causa es el balance positivo, 44, de los estados neutros.

**Pero n = 0 no obliga a tener masa² negativa.** En la cara 014567 hay un punto con α·q en {0, ½, 1}, n = 0, gradiente nulo y H = (0, 0, 0, 0, 0, 32). Solo es inestable a tercer orden, y V baja por direcciones que conservan el Modelo Estándar. No se ha calculado si las exponenciales dan masa a sus direcciones planas.

**Acoplos (R6084).** En el punto 0124567 los multipletes 5D sin masa tienen b = 0 para color, débil e hipercarga: no dan umbrales que crezcan con el radio y respetan el 5/3. En las otras quince caras con n = 0, b no es cero, y en doce es distinto para las tres fuerzas. Falta la parte de los niveles con masa.

| pregunta | respuesta |
|---|---|
| ¿V pequeña con tres familias y sin taquiones? | sí, a un lazo |
| ¿es estable? | no, y a este orden no puede serlo |
| ¿quedan fijos m₃/₂ y el dilatón? | no |
| masas de squarks y del Higgs | sin calcular |

*Estado: numerical; el argumento de la traza, symbolic.* Script: [`e6_no_scale_points.py`](../agents/opus-5.5-high/scripts/e6_no_scale_points.py). Informe: [`no-scale-points.md`](../agents/opus-5.5-high/reports/no-scale-points.md).

## 65. R6085: en las siete órbitas no existe el medio paso, y R6045 cae

Un desplazamiento de orden 2 es un v con 2v ∈ Γ, módulo Γ. Conmuta con θ si 2v es fijo en Γ/2Γ. Los de cargas, 2v ∈ I, llenan ahí un espacio de dimensión 14.

| red | dimensión de los fijos de θ en Γ/2Γ |
|---|---:|
| cada una de las siete órbitas | 14 |
| Γ′, el modelo de partida del 610 | 16 |

En las siete órbitas no queda nada más: **medio paso del toro equivale siempre a un desplazamiento de cargas**, y no actúa sobre los momentos neutros. Por eso los gravitinos de la propia órbita desaparecen a cualquier radio, y θ conserva sus puntos fijos. Un gravitino ligero solo puede venir del sector h, si δ ∈ I*, como en el 610. El límite supersimétrico no es entonces la órbita, sino la red vecina Γ_δ.

**Consecuencia.** La fórmula ½ [índice(h) − índice(h + c)] de la sección 45 no se aplica allí. El 610 es la órbita 5 dividida por (−1)^F y medio paso n; la fórmula daría 0 familias y tiene 3. **R6045 queda refutado.** La fórmula sí vale en Γ′, donde da 3. De R6046 cae la exclusión de la media vuelta en un solo plano.

*Estado: symbolic (rango de una matriz entera módulo 2).* Script: [`e6_order_two_shifts.py`](../agents/opus-5.5-high/scripts/e6_order_two_shifts.py).


## 66. R6086 y R6087: el modelo E es una silla, y sus parientes también

**La idea.** El giro u = θh actúa solo sobre los movedores derechos. Los momentos puramente derechos forman la red D₄ ⊕ A₂, y u es allí un elemento de Coxeter. Un giro así equivale a una traslación. Un campo torcido se convierte en una exponencial, y la amplitud de tres exponenciales es distinta de cero si sus momentos suman cero.

|⟨T′| V_p |T⟩| = n^(−p²/2) ∏ₖ |1 − ζᵏ|^((uᵏp)·p/2), ζ = e^(2πi/n), n el orden del giro.

La parte izquierda aporta 2^(−p²), con un √2 al sumar p y −p.

**Resultado (R6086).** V₃ = (4/α′) Σ λ φ₁φ₂φ₃ + c.c.

| sectores | tríos | λ² |
|---|---:|---:|
| h, θ³, θ³h | 24 + 24 | 1/6 y 1/12 |
| h, θ, θ⁵h | 18 | 1/6 |
| h, θh, θ⁵ | 18 | 1/6 |
| θ, θ²h, θ³h | 36 | 1/12 |
| θ³h, θ⁴h, θ⁵ | 36 | 1/12 |

Los 156 son distintos de cero. Los escalares no tienen masa a nivel árbol, y un término cúbico cambia de signo con los campos: V baja en alguna dirección, sea cual sea el cuártico. **E es una silla.**

**El control.** El modelo B es el 945 escrito de otra forma. El método reproduce los acoplos exactos del 945 con sus módulos del toro: 60 cargas, 4/3 en 4 y 1/3 en 56. La clase (h, θ, θ⁵h) usa la misma fórmula, pero este control no la cubre.

**Hacia dónde baja.** Los tres campos de cada término son neutros bajo SU(3)_c × SU(2)_w × U(1)_Y. Solo se rompe grupo oculto. El final no está calculado. Con masas a un lazo m² = c g² M_s²/(16π²) el origen podría ser un mínimo local, pero para que viva la edad del universo haría falta c ≳ 35. *Estado: heuristic.*

**El censo (R6087).** Son las 160 clases de la órbita 0 con σ y sin módulos cargados, con las dos torsiones. En 90 hay taquiones siempre. Las otras 70:

| clases | fermiones, escalares | supersimetría | tres familias con 5/3 | cúbicos |
|---:|---|---|---|---|
| 3 | 324, 368 | no | no | no nulos |
| 27 | 188, 624 | no | no | no nulos |
| 27 | 284, 560 | no | no | no nulos |
| 4 (D) | 264, 464 | sí | sí | ninguno |
| 9 (E) | 284, 432 | no | sí | 156, no nulos |

En las tres primeras filas los acoplos se han calculado en **un representante**. Extenderlos a la fila supone que las clases con los mismos números son el mismo modelo (*conjecture*). En las nueve de tipo E se han calculado en todas.

*Estado: symbolic para los acoplos, dada la lista de estados (numerical); censo, numerical.* Scripts: [`e6_model_e_cubic.py`](../agents/opus-5.5-high/scripts/e6_model_e_cubic.py), [`e6_orbit0_rigid.py`](../agents/opus-5.5-high/scripts/e6_orbit0_rigid.py). Informe: [`model-e.md`](../agents/opus-5.5-high/reports/model-e.md).

## 67. R6088 a R6092: qué cae con R6045, y dos modelos supersimétricos con tres familias

**Qué cae.** Ningún resultado registrado depende de R6045 ni de R6046. Caen dos frases generales: «el toro grande quita las familias» y «el camino supersimétrico está cerrado». Las secciones 45, 46, 47, 54 y 65 llevan ya el texto corregido.

**La regla que sustituye a R6045 (R6088).** Sea δ un desplazamiento con 2δ ∈ I y s = ±1 la torsión. Para cada carga q,

X_no(q; s) = X₀(q) − X_susy(q; s).

X₀ es el índice de la órbita, X_susy el del cociente por e(δ), que conserva la supersimetría, y X_no el del cociente por (−1)^F e(δ). Cada estado de θ^a sobrevive en uno de los dos cocientes, según el signo de e(δ); los estados de θ^a e(δ) son los mismos en los dos, con la quiralidad opuesta. Como X₀ da 3 familias, un modelo sin supersimetría con 3 pide un gemelo supersimétrico con 0, o con 6 si se invierte la quiralidad. *Argumento general; numerical, carga a carga, en 2532 y 610.*

**Los dos modelos.** Los llamamos S5 y S.

| | S5 (R6089) | S (R6090) |
|---|---|---|
| origen | órbita 5, desplazamiento de cargas | órbita 0, líneas de Wilson |
| Weyl, escalares, vectores | 300, 536, 32 | 184, 324, 22 |
| grupo | SU(3)² × SU(2)³ × U(1)⁷ | SU(3) × SU(2) × U(1)¹¹ |
| familias, k_Y/k_2 | 3, 5/3 | 3, 5/3 |
| U(1) anómalo | uno | ninguno |

Los dos cumplen la regla F: cargas normales a toda masa. *Numerical, dos métodos; symbolic para las anomalías.*

**La media vuelta en un plano (R6091)** es compatible con la red y no toca ni el color ni la débil. Todo cociente así contiene (−1)^F e(δ), luego rompe la supersimetría. Sus familias no están calculadas.

**El dilatón (R6092, *heuristic*).** De las fuerzas ocultas de 610, 2532 y E, solo el SU(3) de nivel 1 del 610 se vuelve intensa con su materia actual. Una energía de un lazo más un condensado de tipo QCD no tiene mínimo en el dilatón.

Informe: [`r6045-audit.md`](../agents/opus-5.5-high/reports/r6045-audit.md).

## 68. R6093 a R6096: el modelo S es la órbita 0, y conserva siempre un segundo U(1)

**S no es nuevo (R6093).** Hay una isometría exacta entre los campos cargados de S y la tabla de R6000: cargas abelianas, sector, papel, hipercarga y clases A2. Existe para las 18 lecturas de hipercarga con k_Y = 10/3. S es el modelo de R6001 en un punto general de su toro, y las 18 lecturas son equivalentes. R6020, R6021 y R6035, que usaban solo la primera, valen para todas y también para S.

**El U(1)′ (R6094).** Un vacío supersimétrico pide Σ nᵢqᵢ = 0 con nᵢ > 0. La combinación u = (−3, 3, −6, 1, −1, −6, −5, 0, 3, 3, 0, 0, 0, 0) vale 0 en 41 de los 47 pesos neutros cargados y es positiva en los otros 6, los N de θ¹. Así que los N no se encienden y U(1)′ no se rompe:

| | Q, uᶜ, eᶜ | dᶜ, L, H_d | D, H_u | N |
|---|---:|---:|---:|---:|
| 3U′ | 2 | −1 | −4 | 5 |

D dᶜ y H_u L suman −5. **Tres pares de cada tipo quedan sin masa a todo orden** en cualquier vacío supersimétrico. Es el espectro de tres 27 de E6.

**Masas y protón (R6095).** Orden = número de vevs, sin contar módulos. Rangos con un solo doblete:

| | I (R6017) | II (R6019) | III (nuevo) | IV (nuevo) |
|---|---|---|---|---|
| primera fuente F | 9, con masas de orden 2 | 3 | ninguna | 13 |
| up | 3 | 2 | 1 | 3 |
| down | 3 | 2 | 1 | 3 |
| leptones cargados | **0** | 1 | 1 | 3 |
| uᶜdᶜdᶜ | **nunca** | orden 1 | orden 1 | orden 1 |
| octetes, tripletes, pares eᶜ | no | no | no | orden 14–15 |

* El top aparece con un vev; no es cúbico.
* I está controlado. II deja de estarlo cuando los módulos están en un punto general: sus fuentes crecen tan deprisa como los vevs.
* Un término de masa para octetes o tripletes es neutro. Está permitido solo si W también lo está sobre los vevs, y entonces hay fuentes F un orden antes.
* **No hay paridad de materia.** En I protege al protón una Z₃ᴿ.
* **Si se rompe la supersimetría, N puede encenderse.** En I, un solo N da masa a los tres pares D–dᶜ, con tres vevs en total o con seis según el N, y uᶜdᶜdᶜ, QQD, QQQL y uᶜuᶜdᶜeᶜ siguen prohibidos. Los tres pares de dobletes y los leptones no se arreglan.

**Los cocientes (R6096).** En S no existe el medio paso (R6085). Quedan (−1)^F e(δ): 383 clases que conservan F, el color y la débil, 766 con la torsión. Diez casos tienen tres familias completas (o su espejo). Ocho tienen taquiones en el punto racional. Los otros dos dan 280 Weyl y 560 escalares, los números del 2532. Ninguna de las 63 clases con δ ∈ I* da tres familias: **aquí no hay a la vez tres familias y un gravitino ligero.**

**Qué empuja los vevs.** Nada a nivel árbol: no hay U(1) anómalo ni grupo oculto. *heuristic.*

*Estado: numerical exacto para la identidad y los términos prohibidos; symbolic para el U(1)′; los rangos son cotas superiores, sin coeficientes.* Script: [`e6_model_s.py`](../agents/opus-5.5-high/scripts/e6_model_s.py). Informe: [`model-s.md`](../agents/opus-5.5-high/reports/model-s.md).

## 69. R6097 y R6098: qué modelos tienen un borde supersimétrico

**El criterio (R6097).** Sea I la red fija por θ. Un gravitino se puede hacer tan ligero como se quiera si y solo si **δ ∈ I\* y δ² es par**. Su momento tiende a un vector nulo n de la red N donde θ = −1, y hace falta n − δ ∈ Γ. Como n es ortogonal a I, δ·e tiene que ser entero para toda e de I. Lo cumplen el 610 y el 629. No lo cumplen el 945 ni el 2532. *Symbolic; la tabla de modelos, numerical.*

**Empezar por el modelo supersimétrico (R6098).** De cada δ así sale una red Γ′ = Γ₀ ∪ (Γ₀ + n) con medios pasos de verdad. Hay 14 modelos de partida distintos. Al romper la supersimetría dan 23 tipos con tres familias, 19 de ellos sin el (3,2) con |6Y| = 5 en los sectores de las familias. El par exótico del 610 viene de su modelo de partida, que tiene 2 + 2. *Numerical.*

Informe: [`parent-first.md`](../agents/opus-5.5-high/reports/parent-first.md). Allí P se llama A y P2 se llama B.

## 70. R6099 a R6102: el modelo P, un valle a un lazo y lo que falta para sujetarlo

**El modelo (R6099).** Sale de la órbita 0, con una red que no es ninguna de las siete.

| | genérico | N_b = N_f | valle |
|---|---:|---:|---:|
| fermiones de Weyl, escalares, vectores | 136, 324, 22 | 200, 352, 22 | 136, 336, 28 |
| N_b − N_f | 100 | 0 | 124 |
| parejas dᶜ, L, eᶜ sobrantes | 4, 4, 2 | 6, 7, 2 | 4, 4, 2 |
| parejas Q, uᶜ sobrantes | 0, 0 | 2, 1 | 0, 0 |

k_Y/k_2 = 5/3, F² = 4, anomalías exactas, sin taquiones y sin otro gravitino por debajo de 0,94 M_s con m₃/₂ = 0,316 M_s. *Trampa: en una red con p·θ³p impar hay que poner también el signo de θ⁶; sin él fallan los 4 pares modulares sin θ.*

**Nivel árbol (R6100).** Las reglas no permiten ningún cúbico entre escalares sin masa en el genérico. P no es una silla a orden cúbico, al contrario que E. El cuártico está en la sección 73.

**Un lazo (R6100).** Con la fórmula de la sección 63, V ≈ −(93ζ(5)/64π⁶) n m₃/₂⁴. El balance neutro es 64. El punto con N_b = N_f es una silla: H = −24, −24, −16 (singletes) y −8 (triplete débil). La traza con pesos de la sección 64 da n ≥ 11 donde H ≥ 0, así que ningún mínimo tiene n ≤ 0.

**El valle (R6101).** A m₃/₂ fija hay un mínimo local de V en los 15 módulos del toro:

| m₃/₂ / M_s | V / M_s⁴ | dV/d ln m₃/₂ |
|---:|---:|---:|
| 0,300 | −2,41 · 10⁻³ | −0,99 · 10⁻² |
| 0,316 | −2,99 · 10⁻³ | −1,23 · 10⁻² |
| 0,353 | −4,73 · 10⁻³ | −1,97 · 10⁻² |

Las segundas derivadas son todas positivas, incluidas las que romperían el color o la fuerza débil. El grupo es SU(3)_c × SU(2)_w × SU(3) × U(1)⁹ y tampoco hay cúbicos permitidos. Tres avisos:

* **m₃/₂ no queda fija.** V baja hasta un taquión neutro bajo el Modelo Estándar, entre 0,400 y 0,408 M_s.
* **No es el fondo.** Detrás de una barrera del 3 % de |V| hay un camino en el que se abre otra dimensión y V sigue bajando.
* **Los escalares cargados de θ y θ³.** Su masa a un lazo está en la sección 73. Con el signo habitual del término FI, un eᶜ y un doblete salen negativos; ese signo es el correcto (sección 84), y un escalar del interior baja en cualquier lectura (sección 85).

**Masas y protón (R6102).** Reglas de selección:

| | sin vevs | un vev | todos los vevs D-planos |
|---|---|---|---|
| up, down, leptones | 0, 0, 0 | rango 3, 3, 3 | 3, 3, ≥ 3 |
| parejas dᶜ, L, eᶜ con masa | 0, 0, 0 | 1, 0, 0 | 4, 4, 2 |
| contactos que rompen B | prohibidos a todo orden | | permitidos |

En 39 conjuntos mínimos con masa para todas las parejas, los cuatro contactos están permitidos a algún orden. *No es un censo.* Hay un B − L de gauge, único y sin anomalías, con tres neutrinos derechos netos. Se puede conservar o romper con vevs D-planos; en el 2532 no se podía romper. **B − L no protege al protón:** los cuatro contactos lo conservan.

*Estado: numerical; symbolic para el argumento de la cota y las cargas.* Scripts: [`e6_model_p.py`](../agents/opus-5.5-high/scripts/e6_model_p.py), [`e6_model_p_energy.py`](../agents/opus-5.5-high/scripts/e6_model_p_energy.py), [`e6_model_p_bound.py`](../agents/opus-5.5-high/scripts/e6_model_p_bound.py), [`e6_model_p_labels.py`](../agents/opus-5.5-high/scripts/e6_model_p_labels.py). Informe: [`model-p.md`](../agents/opus-5.5-high/reports/model-p.md).

## 71. R6103 a R6105: el 2532 no tiene cúbicos, pero cae por un término cuártico

**Nombres.** A: escalares de θ⁻¹. B: de θ³h. χ: de θ²h, con masa dentro de la región sin taquiones; son los que dan los taquiones al otro lado del muro.

**Sin cúbicos (R6103).** Las reglas de selección permiten 22 en el punto con 226 fermiones y ninguno en los de 202 y 194. Los 22 son cero, por dos razones independientes:

* Sin los χ, los sectores de cada cúbico generan ⟨θ⟩ o ⟨θh⟩. Los dos grupos son supersimétricos, con gravitinos distintos. En N = 1 con escalares sin masa, V empieza en grado 4. *Vale en toda la región.*
* Cada uno necesita una componente ψᵢ que falta en alguno de sus tres vértices.

**El cuártico (R6104).** Dentro de cada mitad, V₄ = |∂W|² + D²/2 ≥ 0. Queda V ⊃ g² λ |A|²|B|², sin supersimetría que lo proteja. λ sale de la amplitud de cuatro puntos en la esfera, integrada con continuación analítica:

λ = contacto − Σ 4λ₃²/(α′m²/2), sobre los χ de los dos canales, q_A − q_B y q_A + q_B.

*Tres trampas.* El campo de torsión de θ³ lleva signo opuesto en los dos canales, 1/√3 y −1/√3; con el mismo signo la amplitud no es univaluada y pierde un intercambio entero. `scipy` da ₂F₁(½, ½; 1; x) mal en un 5 % cerca de x = e^{±iπ/3}. Y el término con k·ψ tiene un resto finito con los momentos de A₂ de p² = 2, que vale q_A·q_B/12. **Comparar los canales s y t no ve el primer fallo.** Los controles que sí: el caso supersimétrico, donde debe salir λ = q_A·q_B (diez parejas, 4 · 10⁻⁴ o mejor), los tres canales entre sí, y otro método de integración.

**El criterio (R6105).** Los B tienen direcciones D-planas: pares de cargas q y −q, planas a cuarto orden. Sobre ellas

m²(A) = g² Σ_B λ_AB |B|²,

así que **λ > −1 no basta: la suma tiene que ser ≥ 0** en toda dirección D-plana. Mínimo con Σ|B|² = 1, para los tres A neutros:

| punto | A = 23 | A = 25 | A = 27 |
|---|---:|---:|---:|
| 202 fermiones | −19,48 | −9,35 | −17,23 |
| 194 | −20,82 | −10,71 | −20,71 |
| 226 | −28,52 | −28,52 | −6,94 |
| silla de la energía a un lazo | −14,22 | −14,22 | −14,22 |
| χ más pesado hallado, α′m² = 0,365 | −0,73 | −2,03 | −0,70 |
| intercambio más débil hallado | −0,63 | −1,17 | −0,60 |

En los dos primeros puntos, tres escalares con la carga de **eᶜ dan exactamente los mismos valores** que los neutros. uᶜ y dᶜ no pasan de −5,5, y L sale positivo. La caída respeta el color a primer orden; el electromagnetismo, no se sabe.

*Estado: R6103 symbolic, con la lista de estados numerical; R6104 y R6105 numerical. Que caiga en toda la región es una conjetura: junto al muro es seguro, y no tengo una cota de la masa de los χ.* Scripts: [`e6_cubics_2532.py`](../agents/opus-5.5-high/scripts/e6_cubics_2532.py), [`e6_mixed_quartic.py`](../agents/opus-5.5-high/scripts/e6_mixed_quartic.py), [`e6_endpoint_check.py`](../agents/opus-5.5-high/scripts/e6_endpoint_check.py), [`e6_endpoint_2532.py`](../agents/opus-5.5-high/scripts/e6_endpoint_2532.py). Informes: [`cubics-2532.md`](../agents/opus-5.5-high/reports/cubics-2532.md), [`endpoint-2532.md`](../agents/opus-5.5-high/reports/endpoint-2532.md).

## 72. R6106 y R6107: dónde acaba la caída del 2532 y qué física deja

**El final (R6106).** Con A, un par D-plano y los dos χ ligeros como campos, los términos conocidos dejan V acotado por debajo, pero sin mínimo: |B| crece sin parar. Con un contacto supuesto g²κ|χ|²(|A|² + |B|²) y κ entre 1 y 3 aparece un mínimo con g|φ|√α′ de 0,2 a 0,6. Allí las masas son del orden de las de la cuerda. **No está bajo control.** Si el lazo hiciera del origen un mínimo local, su vida sería corta: S ≈ 5,5/g².

**La física si caen los neutros (R6107).** A lleva las cargas de un neutrino derecho conjugado. Quedan intactos SU(3) × SU(2) × U(1)_Y y

X = (B − L) + W, con cargas 7/3, −4/3, −4/3, −1, 0, 0 para Q, uᶜ, dᶜ, L, eᶜ, νᶜ.

| | 15 vevs de R6079 | 40 de R6079 | **A + 15** | A + 40 |
|---|---|---|---|---|
| U(1) sin masa, además de Y | B − L, W | B − L | **X** | ninguno |
| pares con masa, de Q 2, uᶜ 2, dᶜ 4, L 5, eᶜ 3 | 1, 2, 1, 2, 2 | todos | **2, 2, 1, 5, 2** | todos |
| Majorana de νᶜ; Yukawa de neutrinos | 0; 0 | 0; 3 | **3; 3** | 3; 3 |
| los cuatro contactos del protón | prohibidos | permitidos | **prohibidos** | permitidos |

Los Yukawas de quarks y leptones cargados llegan a rango 3 en todos los casos. Mejora a la vez el fotón de B − L, los neutrinos, los pares L y el protón. Quedan dos problemas, los dos por X: **tres pares d sin masa** (X = ∓2; dársela abre los contactos) y un **Z′ a la escala electrodébil**, porque los dobletes de Higgs llevan X = ±1 (*heuristic*).

*Estado: R6106 heuristic; R6107 numerical, cargas exactas y rangos como cotas superiores.*

## 73. R6108 a R6111: el valle del modelo P, revisado

**El cuártico (R6108).** El mismo cálculo entre los dos extremos del segmento, para los pares de intercambio más fuerte:

| m₃/₂ / M_s | λ más negativo | sobre un par D-plano, (λ + λ′)/2 |
|---:|---:|---:|
| 0,158 | −0,750 | −0,0004 |
| 0,300 | −0,848 | −0,098 |
| **0,316** | **−0,894** | **−0,144** |
| 0,339 | −1,001 | −0,251 |
| 0,374 | −1,478 | −0,728 |

*Corrección del 23 de diciembre: con el término |A|²BB′, que faltaba, la última columna es −0,211 en el valle y −1,40 en 0,374 (sección 75).* Con m₃/₂ → 0 sale −q_A·q_B = −0,75, el valor supersimétrico: es otro control de R6104. **Par a par el valle pasa; con el criterio de R6105, no.** Dos B neutros de θ³ con cargas q y −q cancelan el contacto y dejan solo el intercambio, que es negativo. La bajada es débil: una masa² a un lazo de c · g²M_s²/48π² la tapa hasta |B| ≈ 0,09 √c M_s. El valle puede ser un mínimo local cerca del origen, no el fondo.

**Masas a un lazo (R6109).** A orden dominante en m₃/₂, cada escalar cargado recibe un trozo positivo ∝ m₃/₂² y el del término de Fayet–Iliopoulos (FI), (g²M_s²/48π²) q·T, que no depende de m₃/₂. Con el **signo habitual** del término FI, en el valle quedan negativos un eᶜ (−1,32) y un doblete con número leptónico (−2,84), en unidades de g²M_s²/48π², aunque se enciendan los neutros. El valle no sería un mínimo. Con el signo contrario los neutros lo cancelan y no queda ninguno. **Resuelto: el signo es el habitual (sección 84), así que P con esta lectura queda excluido.** Ningún squark es negativo con m₃/₂ = 0,316 M_s.

**El taquión neutro (R6110).** Empieza en 0,404 M_s y no da un punto estacionario cerca del umbral: las dos fuerzas empujan en el mismo sentido. *Heuristic.*

**Protón (R6111).** Ninguna simetría Z₂, Z₃, Z₄ o Z₆ que respeten vevs neutros D-planos con masa para las diez parejas prohíbe ni uno solo de los cuatro contactos. El barrido es completo para esos órdenes. Otros órdenes quedan abiertos.

Scripts: `e6_valley_p_quartic.py`, `e6_valley_p_masses.py`, `e6_valley_p_proton.py`. Informe: [`valley-p.md`](../agents/opus-5.5-high/reports/valley-p.md).

## 74. R6112 a R6117: S5, S5b y S5c no obligan a conservar ningún U(1), y S5c tiene un candidato a vacío

**Son modelos nuevos (R6112).** Son la órbita 5 dividida por un desplazamiento de orden 2 (R6089), con tres familias. Los tres tienen un U(1) anómalo; las siete órbitas no tienen ninguno, y mover el toro no cambia Tr q.

| | Weyl racional / general | \|Tr q\|² | oculto en un punto general | primer Yukawa up |
|---|---:|---:|---|---:|
| S5 | 300 / 244 | 864 | SU(2)₁ | 4 vevs |
| S5b | 304 / 232 | 528 | SU(2)₁ | 5 vevs |
| S5c | 324 / 244 | 432 | SU(3)₁ | **2 vevs** |

**Ningún U(1) forzado (R6113).** Un vacío supersimétrico pide Σ nᵢqᵢ = −c·Tr q con nᵢ ≥ 0 y c > 0. Hay soluciones enteras exactas con todos los campos neutros cargados encendidos (69, 67 y 57), y sus cargas tienen rango 10 = 14 − 4. Solo queda Y. En S esto fallaba (R6094). Las soluciones están en `data/e6_model_s5.json` y el test las comprueba con enteros. *symbolic, dada la lista de cargas.* Con todo encendido también está permitido W: no es un vacío, solo dice que no hay obstrucción de cargas.

**Masas permitidas (R6114).** Todos los pares D–dᶜ y H_u–L, los octetes, los tripletes débiles y el (3,2) exótico. No hay Q uᶜ H_u cúbico. *numerical; los órdenes son cotas.*

**Un par de Higgs sin triplete (R6115).** Sale de θ²e(δ) y θ⁴e(δ), con cargas opuestas. No tiene masa en 4 de las 8 direcciones complejas del toro, y su término de masa es un módulo. Nada fija aún ese módulo.

**El candidato V de S5c (R6116).** Ocho vevs con cargas independientes: ningún producto es neutro y W = 0 sobre ellos a todo orden.

| | en V |
|---|---|
| pares D–dᶜ | 7 de 7 con masa |
| dobletes | 7 de 8 con masa; queda el par de R6115 |
| familias con masa | 2 de cada tipo |
| uᶜdᶜdᶜ ligero | ninguno |
| Q L dᶜ, L L eᶜ | con un vev: **no hay paridad de materia** |
| QQQL, uᶜuᶜdᶜeᶜ | orden 6 |
| sin masa | 2 octetes, 2 tripletes débiles, un par (3,2) con \|6Y\| = 5, un par 3 + 3̄ oculto |

**V no está demostrado.** Una fuente F de orden 3 tiene que anularse moviendo un módulo del toro, ℓ(M)·φφφ·χ con ℓ = 0, y ℓ no está calculada. Los vevs, 0,37 y 0,52 en unidades de la cuerda, no son pequeños. *heuristic.*

**La fuerza oculta (R6117).** SU(3) con un sabor sin masa: W = 2(Λ⁸/q̄q)^{1/2}, compatible con el U(1) anómalo y sin mínimo. No fija el dilatón. *heuristic.*

Scripts: `e6_model_s5.py`, `e6_model_s5_search.py`. Informe: [`model-s5.md`](../agents/opus-5.5-high/reports/model-s5.md).

## 75. R6118 a R6120: el cuártico de P se apaga, y en el 2532 el fotón no está a salvo

**P (R6118, corrige R6108).** Sobre el par D-plano faltaba el término μ|A|²BB′. Con él, m_A² = g²b²(λ + λ′ − 2|μ|).

| m₃/₂ / M_s | λ + λ′ | 2\|μ\| | suma |
|---:|---:|---:|---:|
| 0,158 | −0,0009 | 0,0012 | −0,002 |
| 0,224 | −0,022 | 0,024 | −0,047 |
| **0,316** | **−0,288** | **0,135** | **−0,423** |
| 0,374 | −1,456 | 1,348 | −2,804 |

Es negativa siempre, pero cae como e^(−1,7 M_s/m₃/₂): algo con masa tiene que cruzar el segmento. Las masas a un lazo van con m₃/₂² y ganan por debajo de 0,16 M_s, *heuristic*. En el valle el origen vive S ≈ 1.200/g², *heuristic*. **P sigue en pie; lo decide el signo del término de Fayet–Iliopoulos.**

**2532, el empate (R6119).** νᶜ y eᶜ intercambian las mismas clases de momentos en seis de los pares, y ahí el empate es exacto en toda la región. En otras clases no. Hay un punto donde νᶜ cae con −17,0 y el mejor eᶜ con −4,3. *numerical.*

**2532, con los neutros encendidos (R6120).** Con A = 23 y B = 227, 248, las masas² de los otros en g²R² son −4,7 y −2,3 para dos eᶜ, −2,3 para un uᶜ y −1,3 para un dᶜ. La caída por los neutros no estabiliza a los cargados. *numerical a cuarto orden; el orden siguiente, heuristic.*

Scripts: `e6_quartic_ec.py`, `e6_pair_quartic.py`, `e6_theta3_quartic.py`. Informe: [`quartic-ec.md`](../agents/opus-5.5-high/reports/quartic-ec.md).

## 76. R6121 a R6123: tamaño del top en S5c y acoplos gauge

**El coeficiente (R6121).** Q uᶜ H_u s s′ con Q, uᶜ, s′ de θ³, s de θe(δ) y H_u de θ²e(δ). Ningún canal tiene un intercambio sin masa: es un contacto. En el punto racional la amplitud de cinco campos tiene forma cerrada. A la derecha todo son exponenciales, por el giro escrito como traslación. A la izquierda hay cuatro campos de giro Z₂ en E₈(2), que se resuelven en el toro que cubre la esfera dos veces. Entonces

y_t(M_s) = g_st (g_st√α′/2π)² · 78,29 · |s s′| = **1,983 g_st³ α′|s s′|**,

con g_st² = 2g². La normalización sale de la masa BPS que da un módulo. Comprobaciones: el integrando es univaluado (10⁻⁷), las seis zonas encajan, cuatro puntos en el infinito dan lo mismo y los cúbicos del Z₃ coinciden con hep-th/9110060. *numerical.*

La matriz up exacta tiene cuatro entradas del mismo módulo y dos masas en proporción |s₈₆| : √(|s₃₅|² + |s₃₆|² + |s₈₆|²). En V solo s₃₅ está encendido: masa para el top, y el charm necesita un módulo.

**Los acoplos gauge (R6123).** A un lazo, con niveles (2, 2, 10/3) en M_s = 5,27·10¹⁷ g_st GeV:

| contenido por debajo de M_s | sen²θ_W | α₃(M_Z) |
|---|---:|---:|
| medido | 0,2312 | 0,118 |
| MSSM desde 1 TeV | 0,214 | 0,234 |
| y siete 5 + 5̄ a 10⁻² M_s | 0,213 | 0,243 |
| **y los octetes, tripletes y (3,2) de V a 3·10¹² GeV** | **0,2316** | **0,120** |

Una masa ajusta dos números. No está derivada.

**La masa del top (R6122).** Con α′|s s′| = 0,051, los vevs de V:

| materia sobrante | g_st | y_t(M_s) | m_t, GeV | con y_t ±30 % |
|---|---:|---:|---:|---:|
| en M_s | 0,97–0,99 | 0,09–0,10 | 50–62 | 35–79 |
| la de V, donde los acoplos se unen | 1,50 | 0,34 | 148–165 | 125–180 |
| medido | | | 172,6 | |

*heuristic.* No es una predicción: V no está demostrado, el coeficiente es del punto racional y la métrica de Kähler se toma igual a 1.

**Unidades.** 1/√α′ = g_st M_P/2 es 2,3 veces M_s. Los vevs 0,37 y 0,52 de la sección 74 están en unidades de M_s; en las del desarrollo son 0,16 y 0,23.

Scripts: `e6_top_s5c.py`, `e6_top_running.py`. Informe: [`top-s5c.md`](../agents/opus-5.5-high/reports/top-s5c.md).

## 77. R6124 a R6127: masas exactas a un lazo en el 2532, el signo del término FI y B − L

**El método.** Un escalar de θ³ lleva un campo de giro Z₂ en 8 direcciones izquierdas y 4 derechas. Su función a dos puntos en el toro se calcula exacta: el peso de un momento p pasa de e^{iπτp²} a e^{iπΠ(z)p²}, y se suma la red entera, 248.832 clases. La escala y el signo salen de la segunda derivada de la energía del vacío respecto a los módulos del toro. No queda ninguna constante libre. Control: en el orbifold supersimétrico la parte sin polo da cero (10⁻¹⁴).

**Las masas (R6124)**, en g_a² M_s²/48π², en el punto con 226 fermiones:

| campo | polo (término D) | resto | m² |
|---|---:|---:|---:|
| **uᶜ y otro de cargas opuestas** | ∓2,4 | −50 | **−52,7 y −47,4** |
| neutro con T = −24 | −18,0 | −26,5 | −44,5 |
| dos eᶜ de cargas opuestas | 0 | −39,9 | −39,9 |
| doblete tipo Higgs (T = 18) | −4,0 | −33,7 | −37,8 |
| dᶜ | +5 a +8 | −12 a −15 | −7 |
| neutro con W = 6 | −7,8 | +3,8 | −4,0 |
| el resto de Q y neutros | −1 a +2 | −18 a +25 | −18 a +25 |

**Aviso (24 de diciembre): los nodos con τ₂ > 1,5 usan puntos que rompen una reflexión y hay que repetirlos (sección 91).** El margen llega a 6 unidades y viene de τ₂ > 3. Los dos uᶜ forman una dirección D-plana: nada los frena a este orden. **El origen rompe color.** *numerical.* Junto con las secciones 71, 72 y 75, el 2532 queda apartado como vacío estable cerca del origen. Se supone un lazo, un punto del toro y que ese punto es estacionario. Dónde acaba la caída no se sabe.

**El signo FI (R6125).** Con momento k, el vértice añade una pieza de peso √(α′k²/2); la integral en z da −2π/(α′k²) y k se cancela. Queda m² = + g_a² (M_s²/48π²) q·Tr q, el signo estándar. *symbolic, con el término comprobado por código.* **Corrige R6078:** allí g es el acoplo gauge g_a y la energía del vacío usa g² = 2g_a². En las unidades de R6078 los módulos del toro van de −90 a +6, no de −45 a +3.

**Protón contra pares (R6126).** Dar masa a los pares extra pide vevs con (T, W) = (24, −2) para d y (24, 2) para L. Su diferencia, (0, 4), es la carga de QLūᶜd̄ᶜ; 2L − d da (24, 6), la de QQQL. Ningún Z_N de T y W sirve. Con todas las etiquetas, Z¹¹ × Z₁₂, hay ocho vevs que prohíben los cuatro contactos y dejan un par d, uno L y uno eᶜ, pero no son D-planos. *numerical, reglas de selección, búsqueda no exhaustiva.*

**B − L (R6127).** La combinación ortogonal a Y es X = B − L − (4/5)Y, con k_X = 16/5 y g_X = g_a√(2/k_X) = 0,40 para g_a = 0,5. El límite para una fuerza de largo alcance de tipo B − L es 0,9·10⁻²⁴ e (arXiv:1809.04991): **24 órdenes de magnitud por debajo.** Ningún conjunto D-plano neutro la rompe. Solo la rompen los tres escalares (1,0), con un término D sin compensar y masa² de signo desconocido.

Scripts: `e6_scalar_masses_2532.py`, `e6_proton_masses_2532.py`. Informe: [`scalar-masses-2532.md`](../agents/opus-5.5-high/reports/scalar-masses-2532.md).

## 78. R6128 a R6130: en V la masa intermedia es un ajuste, y el charm choca con la unificación

**Las masas de los adjuntos (R6128).** En V, W no es invariante bajo la R discreta y el producto A·A de cada octete, triplete y par (3,2) sí. Su masa está prohibida a todo orden. Con uno cualquiera de otros 44 campos neutros encendido aparece al mismo orden que W. *symbolic.* La escala natural es entonces la del gravitino. Para un adjunto sin torcer y W constante, |m_A| = m₃/₂ exactamente. *Para los de θ³, heuristic.* Los 10¹²–10¹³ GeV de la sección 76 son un ajuste.

**El top con módulos (R6129).** Mover el toro es un cambio de Lorentz de la red (8, 2), y el acoplo sigue siendo una suma exacta. Hasta |z| = 0,3 cambia entre −14 y +9 % en doce direcciones. La tercera fuente F de V es una forma lineal ℓ(z), con pendiente 38,45. Se anula en un hiperplano, y allí no vuelve ningún estado del punto racional. Así V pasa la prueba que faltaba en la sección 74, a orden lineal.

**El charm (R6130).** Con ℓ·z = 0 queda una sola dirección ζ que lo enciende:

y_c/y_t = 1,62 |ζ|, y a la vez M(dos pares Q + Q̄) = 0,82 |ζ|/√α′.

El charm medido pide |ζ| = 0,0017. Entonces esos pares pesan 2·10¹⁵ GeV y los tres acoplos ya no se encuentran. **V no es un vacío realista tal como está.** *numerical.*

Scripts: `e6_charm_s5c.py`, `e6_charm_running.py`. Informe: [`charm-s5c.md`](../agents/opus-5.5-high/reports/charm-s5c.md).

## 79. R6131 a R6133: superpartículas y sobrantes a la misma escala alta

**La pregunta.** Si los adjuntos pesan como el gravitino, las superpartículas también deberían. Por debajo de esa escala, m_S, queda solo el Modelo Estándar. ¿Encajan a la vez las tres fuerzas, m_t y m_h?

**Las fuerzas (R6131).** Lo que falta en M_s, en unidades de 1/α, a dos lazos:

| m_S (GeV) | g_st | 1/α₁ − 1/α₂ | 1/α₃ − 1/α₂ |
|---|---:|---:|---:|
| 10⁹ | 1,62 | −0,2 | −1,6 |
| 10¹⁰ | 1,32 | −1,6 | −1,1 |
| 10¹² | 1,03 | −4,4 | −0,3 |

α₁ = α₂ pide m_S = 0,4–1,3·10⁹ GeV y entonces α₃(M_Z) = 0,097–0,103. Medido: 0,118. Con diez factores independientes entre 1/3 y 3, aciertan 2 de 300 sorteos. *numerical, sin umbrales de la cuerda.*

**El Higgs y el top (R6132).** λ(m_S) = (g₂² + 3/5 g₁²)/8 · cos²2β, con V = λ|H|⁴. A esa escala m_h pide tan β = 1,41–1,53, y m_t pide α′|s s′| = 0,039–0,046; V tiene 0,051. El par de Higgs de R6115 es un hipermultiplete N = 2, y eso favorece tan β cerca de 1, como en 1206.2655. Con masas blandas iguales en M_s sale m_h = 123–131 GeV. *heuristic.*

**La cuenta.** Cinco datos: tres acoplos, m_t y m_h. Cuatro números ajustados: m_S, g_st, tan β y |s s′|. La única predicción es α₃ y falla en un 13–21 % a la escala de la cuerda. Un umbral de la cuerda que bajara 1/α₃ de 1,2 a 1,8 unidades lo arreglaría; no está calculado.

**Una coincidencia.** El condensado del SU(3) oculto con su par sin masa cumple m₃/₂ = m_S en 2–8·10⁹ GeV, la misma década. *heuristic: ese potencial no tiene mínimo.*

**Consecuencias (R6133).** El Higgs ligero pide un ajuste fino de (100 GeV/m_S)² = 10⁻¹⁴. QLdᶜ deja de estar excluido por el protón mientras uᶜdᶜdᶜ no supere 10⁻¹². En V dos dobletes ligeros tienen un acoplo L H_u N sin vevs con un N sin masa supersimétrica: con N a 10⁹ GeV y acoplo 0,1 salen neutrinos de 200 eV. Es demasiado.

**R6121, otra vez.** Un Monte Carlo sobre los planos enteros de x y w, con las sumas de E₈ escritas como productos de funciones theta, da 1,976 ± 0,009. Antes: 1,983.

Scripts: `e6_high_scale.py`, `e6_high_scale_vacuum.py`, `e6_top_recheck.py`. Informe: [`high-scale-susy.md`](../agents/opus-5.5-high/reports/high-scale-susy.md).

## 80. R6134 a R6136: los umbrales de la cuerda de S5c

**La pregunta.** La sección 79 necesita que la torre de estados pesados baje 1/α₃ respecto de 1/α₂ entre 1,2 y 1,8. ¿Lo hace?

**En el punto racional, muy poco (R6134, R6135).** Con la función de partición exacta y la fórmula de Kaplunovsky (hep-th/9205070, errata hep-th/9205068):

| sectores | Δ/k (color, débil, Y) |
|---|---|
| N = 1 | −3,236 las tres |
| θ³ | −3,638 las tres |
| θ² | −0,138; +0,460; −0,439 |
| total | −7,011; −6,413; −7,312 |

1/α₃ − 1/α₂ cambia −0,095. El signo es bueno y el tamaño, de 12 a 19 veces pequeño. α₃(M_Z) = 0,099–0,105 frente a 0,118. *numerical; el modelo Z₃ de referencia da b₃ − b₈ = 162 y Δ₃ − Δ₈ = 11,02, como el artículo.* **Corregido el 24 de diciembre:** los totales eran −7,030; −6,432; −7,330. Sobraba un error común de 0,0186; las diferencias son las mismas (sección 99).

**Con el toro grande (R6136).** Solo θ² depende de los módulos. Al crecer el área A, las diferencias crecen en proporción. De nueve direcciones halladas, tres suben α₃. Con x = A/6,93 o A/13,86, (δ₁ − δ₂, δ₃ − δ₂) crece como (0, −3x), (−0,4x, −x) y (+1,6x, −2x). En la primera, A = 4,6–5,5 da α₃ = 0,118. **El área está ajustada.**

Script: `e6_thresholds_s5c.py`. Informe: [`thresholds-s5c.md`](../agents/opus-5.5-high/reports/thresholds-s5c.md).

## 81. R6137 a R6139: una sola área para la fuerza fuerte y el charm

> **Corregido en la sección 86.** Este ajuste usa el contenido ligero de V. Con el de los vacíos supersimétricos V20, V18 o V12 no hay solución. El acierto del charm se queda sin base mientras no haya un vacío con aquel contenido.
>
> **Y en la sección 87.** La prueba ciega falla, el estado ligero tiene color y el acierto del charm no es evidencia.

**La prueba.** A sale de α₃. Con esa misma A se calculan ℓ (la fuente F de V) y los dos acoplos up de V, con la suma de red exacta en ese punto del toro.

| | (0, −3x) | (−0,4x, −x) |
|---|---|---|
| A con α₃ = 0,118 | 4,6–5,5 | 22,6–29,5 |
| ℓ = 0 | en toda la línea | a \|z\| ≈ 0,26 de la línea |
| segundo up / primero | 0,43–0,29 | **0,0050–0,0012** |
| medido, y_c/y_t | 0,0028 | 0,0028 |

* **(0, −3x) queda descartada (R6137).** Con A = 5, ningún reparto de los tres vevs que acompañan a los acoplos up baja el segundo quark de 0,21 veces el primero. *numerical, 20 000 sorteos.*
* **(−0,4x, −x) acierta (R6138).** El charm cae como exp(−0,2 A), porque sus campos están en puntos fijos separados. Los pares extra Q + Q̄ pesan más de 0,8/√α′, así que el choque de R6130 no aparece allí.
* **La cuenta.** Seis datos: tres acoplos, m_t, m_h y m_c. Cinco números: m_S, g_st, tan β, |s s′| y A. Queda una predicción, m_c, y acierta. **Pero elegí el tipo de plano entre seis después de verlos.** *heuristic.*
* **El punto débil.** El estado más ligero (con color, ver la sección 87) pesa 0,15/√α′ y g_st por los vevs de V vale 0,31. Los órdenes siguientes pueden pesar lo mismo que el primero.
* **Nada fija A (R6139).** Con el dilatón fijado a mano, el condensado oculto da un mínimo en A = 17–23 si solo se mueve A. Los otros módulos tienen más pendiente y lo deshacen. *heuristic.*
* **Con V21**, el candidato de la rama `s5-vacua`, entran los seis acoplos up. En A = 25 y con vevs al azar el segundo quark va de 0,004 a 0,027 veces el top.

*Corrección de marco:* los marcos derechos de `e6_thresholds_s5c.py` y `e6_charm_s5c.py` difieren en una reflexión. Las filas «ℓ·z = 0» del informe de umbrales usan z conjugado; el efecto allí es del 1–3 %.

Script: `e6_large_torus_s5c.py`. Informe: [`large-torus-s5c.md`](../agents/opus-5.5-high/reports/large-torus-s5c.md).

## 82. R6140 a R6142: la paridad de materia en S5, S5b y S5c

**La idea.** En vez de encender campos y mirar qué queda, se elige primero la simetría que protege el protón y después se buscan vevs que la respeten.

* **Existe (R6140).** Un Z₂ que prohíbe uᶜdᶜdᶜ, Q L dᶜ, L L eᶜ y L H_u a todo orden y deja solo la hipercarga: 1 forma en S5, 9 en S5b y 6 en S5c. Ningún Z₃, Z₄ o Z₆ que respete W y deje pesar a los extras quita además QQQL. *symbolic.*
* **La obstrucción genérica (R6141).** Con coeficientes genéricos, W conserva una R accidental por debajo de un orden b, y F = 0 obliga a que cada término de W se anule por separado. *symbolic, con esa hipótesis.*
* **S5 y S5b (R6142).** Sin solución dentro de esas condiciones. *numerical; falta mirar si tienen una simetría espejo como la de la sección 83.*

En S5c quedó un candidato, V21: 21 vevs con D = 0, los extras pesados y el top a orden 2.

Informe: [`s5-vacua.md`](../agents/opus-5.5-high/reports/s5-vacua.md).

## 83. R6143 a R6147: V21 cae, y a su lado hay vacíos supersimétricos

**El espejo P (R6143).** Reflejar una dirección del plano 2 y otra del retículo gauge a la vez es una simetría exacta de S5c. En los 206 campos las dos componentes son opuestas, así que P es X → −X de un bosón. Iguala los coeficientes por parejas y deshace la hipótesis genérica. *symbolic.* Los 18 términos de orden 4 de W, calculados exactos, lo confirman a 2·10⁻⁴ (R6147).

**V21 no es un vacío.** Dos ecuaciones contienen el vev 2 multiplicado por otro que no puede ser cero. Σ|F|² + D² baja siempre a cero con el vev 2 nulo. No apareció ningún mínimo con F ≠ 0 en 40 cálculos.

**V20, V21 sin el campo 2 (R6144).** σ = P por una fase deja fijos los 20 vevs y cambia W en −W. Por eso W = 0 y la mitad de las F se anulan a todo orden. Las otras 11 ecuaciones son independientes y tienen 28 incógnitas.

| | V20 | V18 (V20 con los vevs 36 y 46 a cero) |
|---|---|---|
| D = F = W = 0 | sí | sí |
| simetría que queda | hipercarga, paridad, σ | lo mismo |
| up, charm, top | orden 2 | orden 2 |
| bottom, tau | **cero** | **orden 2** (R6146) |
| strange, down, muon, electrón | cero | cero |
| D–dᶜ con masa a orden bajo | 3 de 7 | 2 de 7; el tercero a orden 12 |
| H_u–L con masa a orden bajo | 3 de 8 | 2 de 8 |
| octetes, tripletes, (3,2) | sin masa (R6145) | sin masa |
| QQQL con los campos ligeros | prohibido | orden 4, solo con el L del tau (corregido en la sección 86; decía 3) |
| Higgs ligero | primer término a orden 12 | orden 12 |

**El problema.** σ también prohíbe las masas de los restos, que quedan a la escala de las superpartículas. Entonces 1/α₁ queda entre 2 y 6 unidades por debajo de 1/α₂ en 5·10¹⁷ GeV, a un lazo, y m_S = 10⁹ GeV ya no sirve: los acoplos se hacen fuertes. La tabla de la sección 79 suponía menos restos.

**Lo que no dice.** Los tamaños usan coeficientes al azar. Quedan 17 direcciones planas y los módulos. Es un resultado perturbativo: el condensado oculto puede romper σ.

Scripts: `e6_v21.py`, `e6_v21_vacuum.py`, `e6_v21_v18.py`, `e6_v21_quartics.py`, `e6_s5_vacua_extra.py`. Informe: [`vacuum-v21.md`](../agents/opus-5.5-high/reports/vacuum-v21.md).

## 84. R6148 a R6150: el signo del término FI en P, y sus parientes P2 y P3

**El signo (R6148).** Un escalar de un extremo recibe m² = + (g²M_s²/48π²) q·Tr q, la suma de los dos extremos. Es el signo habitual (literatura, Green–Schwarz y cuártico entre extremos). Eso cierra la duda de la sección 73:

* **P, con la fuerza débil en el SU(2) suelto, queda excluido.** En su valle se encienden un eᶜ y dobletes, de 0,05 a 0,35 M_s.
* **El mismo punto tiene otras 18 lecturas con el SU(2) débil dentro de un SU(3).** Ahí lo encendido en los extremos es neutro.
* De 556 parientes con tres familias, ninguno tiene Tr q = 0.

**P2 = (0,165; 4,6,0) y P3 = (0,165; 4,3,35) (R6149).** Un solo campo neutro φ con carga −Tr q/12 cancela el término en los extremos.

| en el valle | P2 | P3 |
|---|---:|---:|
| fermiones de Weyl, escalares, vectores | 138, 376, 28 | 136, 372, 28 |
| parejas de más | Q 1, d 4, L 3, e 2 | d 4, L 4, e 2 |
| diferencias entre métodos, taquiones, cargas raras | 0, 0, 0 | 0, 0, 0 |

**El grupo es SU(3)_c × SU(3)_w × SU(2) × U(1)⁹. No es el Modelo Estándar.**

**Toro y condensado juntos (R6150).** φ entra a todos los órdenes en su vev: G = senh(2Lk)/[k(cosh 2Lk ∓ cos πα)], L = π/2m₃/₂. Solo con los escalares de los extremos, el valle aguanta con g² ≤ 1 para m₃/₂ = 0,25–0,39 M_s en P3 y 0,2–0,25 M_s en P2. A 0,316 M_s P2 lo pierde entre g² = 0,25 y 0,3. dV/d ln m₃/₂ sigue negativa: −0,0121 → −0,0120 M_s⁴ en P3.

## 85. R6151 a R6153: los escalares del interior rompen los valles

**La resta (R6151).** Los dos extremos conservan supersimetrías distintas. El compañero quiral de un hipermultiplete del interior es h en uno y h̃, con carga opuesta, en el otro. Con ρ_e = T_e + Σ w q,

V = ½|ρ₀ + ρ₁|² + ρ_h·(ρ₀ − ρ₁) + ½|ρ_h|².

Los escalares de los extremos ven la suma; **los del interior ven la resta, y φ no la cancela.** T₀ y T₁ son la mitad de las trazas de los dos padres, la segunda con el signo cambiado. Las normas coinciden exactamente (144, 144, −120 en P; 144, 144, −72 en P2; 144, 192, −96 en P3).

| masa² en el valle, unidades de g²M_s²/48π² | neutro | con color |
|---|---:|---:|
| P2 | −11,5 | −8,4 |
| P3 | −18,6 | −1,3 |
| P, otra lectura | −11,5 | no hay |

En un punto general del toro ninguna es negativa. En los valles hay hipermultipletes enteros que se quedan sin masa, con cargas q y −q, y una de las dos baja siempre. *Teoría de campos. El término q·(T₀ − T₁) está confirmado con la cuerda en P2 (sección 91); lo demás es heuristic.*

Otros 19 arranques dan 12 puntos (uno ya conocido), valles y sillas de V₁ en P2 y P3, y en todos baja algún escalar del interior. Uno de P2 tiene SU(3) × SU(2)² sin SU(3) débil, pero el color baja más (−12). No es un censo. Hace falta M > 0,1–0,16 M_s para que un hipermultiplete así sea estable con g² = 0,5.

**El SU(3) débil (R6152).** Los campos que lo romperían tienen masa² positiva. En P2, además, ninguno cabe en una dirección D-plana. En P3 caben cinco de ocho, en 12 de 18 lecturas.

**Reglas de selección (R6153).**

| | φ solo | P2, vevs D-planos | P3, vevs D-planos |
|---|---|---|---|
| up, down, leptones | 0, 0, 0 | 3, 4, 5 | 3, 3, 5 |
| parejas con masa | ninguna | Q 1, d 1, L 0, e 2 | todas |
| contactos del protón permitidos | 0 | 3 de 4 | 4 de 4 |

Ningún carácter de orden 2 o 3 protege al protón con esas masas. En P3 queda un fotón B − L que los vevs D-planos de los extremos no rompen.

Scripts: `e6_models_p23.py`, `e6_joint_valley.py`, `e6_bulk_scalars.py`, `e6_weak_su3.py`, `e6_models_p23_rules.py`, `e6_fi_*.py`. Informes: [`fi-sign-p.md`](../agents/opus-5.5-high/reports/fi-sign-p.md) y [`models-p2-p3.md`](../agents/opus-5.5-high/reports/models-p2-p3.md).

## 86. R6154 a R6159: el ajuste de las fuerzas no sobrevive en los vacíos; V12 da masa a dos familias

**Lo principal.** Las secciones 80 y 81 encajaban las tres fuerzas con un área A ≈ 25, y con esa misma área salía el charm. La cuenta usaba el contenido ligero de V, que no es un vacío. Los vacíos V20, V18 y V12 dejan a la escala m_S 4, 5 y 6 pares «D–dᶜ más H_u–L».

| | V | V20 | V18 | V12 |
|---|---:|---:|---:|---:|
| pares ligeros | 0 | 4 | 5 | 6 |
| m_S mínima sin acoplo fuerte (GeV) | 1,3·10⁸ | 4,1·10¹⁰ | 1,3·10¹¹ | 3,8·10¹¹ |
| ¿encaja con A = 22,6; 25; 29,5? | sí | **no** | **no** | **no** |

* **R6154.** Un par no cambia las diferencias a un lazo, pero aumenta los acoplos y obliga a subir m_S. Entonces α₁ y α₂ dejan de encontrarse. *numerical, dos lazos.*
* **R6155.** Con m_S igual al gravitino, 4–8·10¹¹ GeV, V18 falla 3,1 unidades en 1/α₁ y 0,7 en 1/α₃. Queda descartado en esa dirección del toro. *heuristic.*
* **Consecuencia.** El acierto del charm de R6138 pierde su base hasta que exista un vacío con el contenido de V.

**El espejo (R6156).** P refleja una dirección del cuarto bloque E₆ y otra del plano 2. No toca el color, la fuerza débil ni la oculta, y ningún módulo la rompe. No se puede romper un poco: los 11 campos impares pesan.

**V12 (R6157).** Es el extremo de V18 con los vevs 3, 4, 5, 6, 19 y 29 a cero. W = 0 a todo orden y no hay términos F por debajo de orden 10. Dos familias down y de leptones tienen masa a orden 2. El electrón y el down quedan a cero.

**Nunca tres (R6158).** De los 2²⁸ conjuntos de vevs que respetan σ, ninguno da tres familias down y de leptones, ni dos junto con tres up. Cada down que pesa cuesta un par ligero.

**El mesón oculto rompe la paridad (R6159).** 3·3̄ es impar bajo la paridad de los 40 campos, así que no pesa a ningún orden. El condensado lo empuja hasta la escala de la cuerda. En V18 eso abre uᶜdᶜdᶜ, Q L dᶜ y L H_u a orden 6. *Reglas symbolic; tamaños heuristic.*

**Correcciones a R6146.** Los campos neutros con masa en V18 son 22, no 24. Q Q Q L empieza a orden 4, no a 3.

Scripts: `e6_v18_family.py`, `e6_v18_forces.py`. Informe: [`vacuum-v18.md`](../agents/opus-5.5-high/reports/vacuum-v18.md).

## 87. R6160 a R6163: la prueba ciega de S5c falla, y el acierto del charm no era una señal

**Lo principal.** Antes de calcular nada se fijaron los números, las fórmulas y lo que contaba como acierto ([`down-leptons-s5c-frozen.md`](../agents/opus-5.5-high/reports/down-leptons-s5c-frozen.md)). Con A = 25 y el H_d de θ⁴ **fallan bottom, tau, extraño y muon**.

| predicho entre medido, en M_s | V (la prueba) | V21 (no es un vacío) | V18 (añadido después) |
|---|---:|---:|---:|
| y_b/y_t | 0 a orden 2 | 29 | 44 |
| y_τ/y_t | 0 a orden 2 | 26 | 28 |
| y_s/y_b | – | 13 | 0 a orden 2 |
| y_μ/y_τ | – | 1,4, sin poder de predicción | 0 a orden 2 |

* **R6160.** En V los acoplos Q dᶜ H_d y L eᶜ H_d empiezan a orden 4. *Reglas symbolic.*
* **R6161.** Con el H_d de θ⁴ f es par en la clase del plano 1 y hay dos bloques desconocidos. Se despejan de cuatro productos conocidos, compatibles entre sí a 2·10⁻¹¹. Las integrales del bottom y del tau (hasta 192 y 197) son tan grandes como la del top (208). *numerical, a orden 2.*
* **R6162: el desarrollo en vevs falla.** El estado de 0,14–0,16/√α′ **tiene color**: lleva las cargas de Q + s. La sección 81 lo llamaba neutro y era un error. Su intercambio vale 1,1 veces la integral del top, y en el charm no aparece. Acoplo por vev entre masa: 1,3–2. El cociente y_c/y_t de R6138 no está bajo control. *Masa y parte de la integral, numerical; el cociente, heuristic.*
* **R6163: el azar.** Acierta uno de seis tipos de plano. La ventana cubre 0,76 décadas. Con cocientes repartidos por igual en logaritmo entre 10⁻⁴ y 1, la probabilidad de al menos un acierto es 1 − 0,81⁶ ≈ 0,72. Con ocho décadas, 0,45. **El acierto del charm no es evidencia.** *heuristic.*

**Una salida que no se usa.** El H_d ligero puede ser una mezcla. Si fuera casi todo 26 con un 2–4 % de 204, saldrían bottom y tau, pero ese ángulo se ajustaría y el extraño y el muon seguirían en cero.

**Consecuencia.** Se deja la dirección (−0,4x, −x). El programa sirve para cualquier acoplo de cinco campos con el H_d de θ⁴.

Scripts: `e6_down_leptons_s5c.py`, `e6_down_frozen.py`. Informe: [`down-leptons-s5c.md`](../agents/opus-5.5-high/reports/down-leptons-s5c.md).

## 88. R6164 a R6168 y R6300 a R6305: S5c tiene vacíos hasta orden 16, comprobados con otro código

**Lo principal.** Con todos los pares pesados, S5c no tiene un vacío con F = W = 0 a todos los órdenes, **si los coeficientes de orden 18 y 20 no se anulan**. Hasta orden 16 sí hay candidatos: 384 conjuntos de vevs.

* **La paridad (R6164).** Solo dos paridades Z₂, imagen una de otra, dejan únicamente la hipercarga y hacen par al 3·3̄ oculto. Tienen 24 campos pares. *symbolic.*
* **Sin vacío exacto (R6165).** 414 monomios mínimos de W, 364 conjuntos máximos sin ninguno, y en ninguno pesan los 3 + 4 pares D–dᶜ. *symbolic.*
* **De qué depende (R6303).** 387 de los 414 monomios son de orden 18 y 20, y nadie ha calculado su coeficiente. Sin ellos, 117 conjuntos tendrían W = 0 y todos los pares pesados.
* **Los 384 (R6166).** Top a orden 2, dos o tres familias down y de leptones, y W desde orden 18. Con coeficientes genéricos, 48 piden una condición sobre los módulos, 192 dos y 144 tres (R6304).
* **Otros 96 (R6167)** tienen W = 0 a todo orden con un par ligero de cada tipo. Que F = 0 tenga solución ahí es una conjetura.

**La comprobación (R6300 a R6302).** Un código que no importa nada del repositorio da los mismos números: 324 fermiones de Weyl en S5c, 414, 364, 0 y 384. La fase que llevan las cargas R es imprescindible: sin ella estarían prohibidos los 414 términos.

**Las fuerzas (R6168, R6305).** Con m_S = m₃/₂, A = 25 y las masas sobrantes iguales, a 1/α₁ le faltan de 2,2 a 2,9 unidades (de 2,3 a 3,0 con el segundo código). Con los tripletes a m_S/3 y el par (3,2) a 3 m_S, de 1,3 a 2,0. *numerical, acoplos al azar.*

Scripts: `e6_s5c_decision.py`, `s5c_check_*.py`. Informes: [`s5c-decision.md`](../agents/opus-5.5-high/reports/s5c-decision.md) y [`local-s5c-check.md`](../agents/opus-5.5-high/reports/local-s5c-check.md).

## 89. R6169 a R6172: los acoplos de orden 5 calculados; S5c pasa la regla por poco

> **Corregido el 24 de diciembre (R6194, sección 100).** Los toros 0, 6, 7 y 8 tienen un W casi sin masa y no están controlados. De los ocho quedan cinco, y el mejor de la tabla de fuerzas (|z| = 0,84) no cuenta. La tabla lo marca.

**Lo principal.** La regla de parada se fijó antes de calcular: apartar S5c si ningún toro controlado cumple la condición de los módulos, o si a 1/α₁ le faltan más de 2 unidades con m_S = m₃/₂ y masas sobrantes movidas como mucho un factor 3. **No se aparta. Pasa solo en una parte pequeña de la caja de masas, en dos de los cinco toros controlados.**

**Los acoplos (R6169).** Cada uno tiene cuatro campos de θ y uno de θ²: género 1, como el top. |I|(5·7·23·29·33) = 111,25, 115,20 y 74,93 en |z| = 0, 0,2 y 0,5, igual con la fórmula cerrada. En z = 0 un SU(3) de nivel 2 permuta (7,8,9), (21,23,25), (22,24,26) y (27,28,29). Su invariante ε_abc fija los signos:

c_abc(z) = signo(abc)·F(z movido por la permutación).

Los 18 acoplos son tres funciones F. *numerical; el signo, por argumento de grupo.*

**Dos condiciones (R6170).** F = 0 pide R = c₁₀₂c₀₂₁c₂₁₀/(c₀₁₂c₁₂₀c₂₀₁) = −1. Fuera de los toros con estados sin masa se cumple en v₁·z = 0 y v₂·z = 0. Ahí los términos de orden 5 de una de las ecuaciones se cancelan solos y aparece una segunda condición sobre los de orden 4. Las dos se cumplen en una familia de toros con |z| = 0,75–1,4. En cinco hay solución de F = D = 0 con el estado más ligero entre 1,3 y 2,9 veces g_st por el vev mayor (toros 1, 3, 9, 11 y 13).

**Las fuerzas (R6171):**

| toro, \|z\| | masas iguales: fallo en 1/α₁ | en 1/α₃ | mejor 1/α₁ en la caja | parte de la caja que pasa |
|---|---|---|---|---:|
| ~~0,84~~ (toro 0, W sin masa) | ~~−2,5 a −2,3~~ | ~~−0,6 a +0,1~~ | ~~−1,5 a −1,3~~ | ~~8–21 %~~ |
| 0,97 | −2,9 a −2,6 | +0,2 a +1,0 | −1,9 a −1,6 | 0,1–5 % |
| 1,06 | −3,1 a −2,9 | −0,6 a −0,3 | −2,1 a −1,9 | hasta 0,04 % |
| 1,23, 1,36 y 1,40 | −4,1 a −3,1 | −1,4 a +0,8 | −3,1 a −2,0 | 0 |

* Pasa con tripletes ligeros y par (3,2) pesado. Los octetes solo mueven 1/α₃, que se puede llevar a cero aparte.
* El fallo en 1/α₁ nunca baja de 1,56 en esos vacíos, los de vevs más pequeños. **Un rincón favorable no es una predicción:** el reparto de masas no está calculado.
* Con masas iguales no pasa ningún toro.

**Los quarks up (R6172).** En los toros 9 y 11 las dos entradas de orden 2 valen de 0,005 a 0,03, con los vevs más pequeños. El top pide 0,5, y el cociente charm/top, 0,003. No es un límite del modelo: con vevs mayores el top llega (sección 100).

**Lección.** Antes de sortear un acoplo hay que mirar qué simetría tiene en el punto racional. Aquí fijaba los signos y añadía una condición.

Scripts: `e6_six_couplings.py`. Informe: [`six-couplings.md`](../agents/opus-5.5-high/reports/six-couplings.md).

## 90. R6173 y el balance de los candidatos

**R6173: octetes obligados.** Al intercambiar dos bloques iguales, cada generador sale dos veces. La suma J¹ + J² da la fuerza de nivel 2. La diferencia J¹ − J² cambia de signo y sobrevive como adjunta sin masa si la derecha aporta otro −1, es decir, si θ gira un plano 180°. (Solo con un generador; la regla general es la sección 115.) De los giros de orden 6 con N = 1, eso pasa en Z6-II, (1/6, 1/3, 1/2), y no en Z6-I, (1/6, 1/6, −1/3). *symbolic, solo en el sector sin torcer:* en dos modelos Z6-I de la muestra hay adjuntas en θ³.

**La tabla.** Sí = pasa; no = falla; ? = no calculado. «Extras» son copias de más, contadas como pares.

| | órbita 0 y S | órbita 5 | S5 / S5b / **S5c** | 610 | 2532 | E | P / P2 / P3 |
|---|---|---|---|---|---|---|---|
| supersimetría | sí | sí | sí | no | no | no | no, con borde supersimétrico |
| tres familias netas | sí | sí | sí | sí | sí | sí | sí |
| k_Y/k_2 = 5/3 y cargas normales a toda masa | sí | sí | sí | sí | sí | sí | sí |
| extras en un punto general | 81 + 59 en los sectores torcidos | muchos (420 fermiones) | dᶜ 7 / 8 / 7, L 7 / 8 / 7; S5: Q, uᶜ, eᶜ 1; S5c: (3,2) 1 | dᶜ 14, L 20, Q, uᶜ, eᶜ 2, (3,2) 1 | dᶜ 3, L 5, eᶜ 2, Q, uᶜ 1 | ? | P: dᶜ 4, L 4, eᶜ 2 |
| octetes y tripletes sin masa | 2 y 2 | sí | 1, 1 / 1, 1 / **2, 2** | 1 y 1 (fermiones) | un triplete y un sextete de color, cargados | ? | no en P |
| estable a nivel árbol | sí | sí | sí, en vevs elegidos | silla en el punto racional; región buena aparte | **no** (cuártico) | **no** (cúbico) | sí en el valle, con masas a un lazo |
| estable a un lazo | no toca | no toca | no toca | **no**, sillas | **no** | **no** | **no**, escalares del interior |
| solo el Modelo Estándar | **no**, queda U(1)′ | sí, hasta orden 6 | **sí** | sí, sin comprobar el movimiento | B − L sobra | ? | P con lectura 331; P2 **no** |
| primer Yukawa del top | 2 vevs | 5 vevs si F = 0 | 4 / 5 / **2** | 0 en el punto racional, no en la región | ? | ? | 1 |
| rangos de Yukawa | up o leptones, no los dos | tardíos | S5c: 2–3 up, 2–3 down (hasta orden 16) | up ≤ 2 | 3 permitidos con vevs | ? | 3, 3, 3 permitidos |
| todos los pares pesados | no | 7 de grado | S5c: **sí hasta orden 16, no a todos** | permitidos | choca con el protón | ? | permitidos |
| protón | con simetría R, sin leptones | R imposible | paridad de materia; QQQL queda | sin protección | no protegido con esas masas | ? | solo sin masas |
| tres fuerzas en M_s | α₁ falla en 11 unidades | ? | solo en parte de la caja de masas (R6171) | ? | ? | ? | ? |
| toro fijado | no | no | no | no | no | sí, pero silla | en el valle, a m₃/₂ fija |
| dilatón fijado | no | no | no | no | no | no | no |

Los «?» son cálculos que no existen, no fallos. Las órbitas 2, 3, 4 y 6 no entran: con niveles (2, 2) y 5/3 tienen siempre alguna carga fraccionaria (R6064).

Scripts: `e6_next_class.py`, `e6_next_class_forces.py`. Informe, con las propuestas para la clase siguiente: [`next-class.md`](../agents/opus-5.5-high/reports/next-class.md).

**Lo que se hizo después:** la clase Z6-I está clasificada en las secciones 95 y 96. Con N = 1 y niveles (2, 2) no daba un modelo útil de tres familias con 14 cargas; con las 22 de det 192 sí (sección 121). El plan B de `next-class` no es una clase aparte.

## 91. R6174 a R6176: la cuerda confirma el empujón que tira a P2

**Lo principal.** La sección 85 decía, con teoría de campos, que un escalar del interior siente la resta q·(T₀ − T₁). La función de un punto de cuerda lo confirma (R6174). A m₃/₂ = 0,316 M_s, en g²M_s²/48π²:

| escalar del interior de P2 | teoría de campos | cuerda |
|---|---:|---:|
| neutro | −18 | **−16,80** |
| con color | −6 | **−4,42** |

La diferencia desaparece con m₃/₂. Con el condensado encendido quedan unos −10,3 y −6,8, y esa parte sigue siendo teoría de campos. **P2 sigue descartado.** Falta la parte lisa de la función de dos puntos, estimada entre +1 y +5.

* **R6175.** Un escalar de un extremo siente también el término FI del otro, a través de la torre del círculo ligero: 1,2 % de error en cinco escalares. *numerical, en un valor de τ.*
* **R6176.** En θ³ la fórmula de orden dominante aguanta hasta 0,349 M_s: 0,5 en los cargados y 2 en los neutros. La cola τ₂ > 2,36 está modelada. Los del sector θ no están calculados.

**Un aviso para la sección 77.** Los puntos en z que usó el 2532 no respetan una reflexión. Desde τ₂ ≈ 1,5 el error puede superar a la señal. Hay que repetir esos nodos antes de apoyarse en R6124.

Scripts: `e6_scalar_masses_p2.py`, `e6_scalar_masses_theta.py`. Informe: [`exact-masses-p2.md`](../agents/opus-5.5-high/reports/exact-masses-p2.md).

## 92. R6177 a R6180: los hermanos de S5c

**La idea.** Un modelo de esta clase queda fijado por la red I que el giro deja quieta y por un desplazamiento h. Las redes posibles son 16, y la lista es completa: la suma de 1/|O(I)| da la masa de Conway y Sloane en 12 cifras.

| filtro | modelos |
|---|---:|
| pares (I, h) distintos | 2157 |
| tres familias netas, k_Y/k₂ = 5/3 y cargas normales a toda masa | 71 |
| con el espectro entero construido | 11 |

* **R6178.** Cuatro hermanos, (1, 0), (3, 7), (3, 8) y (4, 1), solo tienen 2 + 2 pares de más, un octeto y un triplete. *numerical.*
* **R6179.** (1, 0) tiene vacíos con W = 0 donde pesan todos los pares y queda un Higgs. El top llega tarde, a orden 4, y el bottom a orden 0. *symbolic, con coeficientes genéricos.*
* **R6180.** (3, 0) tiene el top a orden 1. Conserva un par D–dᶜ, un (3,2), dos octetos y dos tripletes ligeros. *symbolic.*

Informe: [`susy-siblings.md`](../agents/opus-5.5-high/reports/susy-siblings.md).

## 93. R6181 a R6184: (3, 0) pasa cinco pruebas y falla en el bottom y el tau

Las reglas se fijaron antes de calcular.

| prueba | resultado |
|---|---|
| espectro | pasa, por dos métodos |
| simetrías | dos SU(2) de nivel 2 en el punto racional; anulan ahí dos de las cuatro entradas up |
| vacío | solución en 16 de 16 toros, con acoplos de seis campos al azar y una condición supuesta |
| fuerzas | el peor fallo baja de 2 en 9 toros, el mejor 1,85, solo en una esquina de la caja; con m_S = m₃/₂ no hay solución |
| top y charm | y_t(M_s) = 0,34–0,69; y_c/y_t = 0,043 con el toro ajustado |
| bottom y tau | **falla**: el mayor de los dos es al menos 0,14 y_t en los 25 puntos; medido, 0,015 y 0,024 |

**Por qué falla.** H_d mezcla dos dobletes, L3 y L4. Los términos D obligan a que el acoplo con L3 sea grande. Cancelarlo pide mucho L4, y L4 trae los de orden 2. La cota deja libres el ángulo y las fases. *numerical, órdenes 1 y 2.*

**Con quién va el bottom.** El doblete Q0 no tiene ningún Q0 dᶜ L por debajo de orden 6, y Q1 y Q2 lo tienen a orden 1. Si el top sale de Q0, V_tb = 0 a orden bajo. *symbolic.* El reparto contrario existe, pero el único punto controlado encontrado tiene y_t = 0,16.

**Vectores neutros.** (3, 0) y S5c tienen exactamente 14, los del Cartan, contados con los osciladores y con la función de partición. No hay simetrías escondidas de más.

Script: `e6_model_30.py`. Informe: [`model-3-0.md`](../agents/opus-5.5-high/reports/model-3-0.md).

## 94. R6340 a R6350: tres familias en las redes de dot

Las 16 redes de dot son otras: det L = 27 en vez de 3. Se han recorrido todos los desplazamientos izquierdos de orden 6 con color y débil regulares.

| niveles (color, débil, hipercarga) | tres familias, N = 1 | sin supersimetría ni taquiones |
|---|---|---|
| (2, 2, 10/3) | ninguna | ninguna |
| (2, 1, 13/3) y (1, 2, 14/3) | sí | sí |
| (1, 1, 17/3) | sí | sí |

* **A niveles iguales a 2 el neto de Q sale siempre par.** Es una observación en ese conjunto, no una demostración (R6340).
* **Seis modelos explícitos con tres familias**, sin exóticos quirales y con dos métodos de acuerdo (R6342 a R6344). En el de niveles (2, 1), las tres copias de Q son un triplete de un SU(3) extra.
* **Las fuerzas no salen** con todos los extras a una sola masa y un lazo (R6348).
* **Correcciones:** R6037 (sección 37), R6033 (sección 33) y el nivel de R5031, que es 2 (R6346, issue #798).

Informe: [`local-dot-bridge.md`](../agents/opus-5.5-high/reports/local-dot-bridge.md).

## 95. R6186 a R6189 y R6250 a R6252: la clase Z6-I con dos bloques E₆ intercambiados

**La idea.** El giro derecho (1/6, 1/6, −1/3) no deja módulos de toro. Un desplazamiento extra solo cambia la red invariante I′, así que la clase es la lista de pares (I′, h). Las redes son 46: 25 de det 768 y 21 de det 192. Los h son 81 974.

| N = 1, niveles (2, 2, 10/3), cargas enteras | familias netas |
|---|---|
| Modelo Estándar fuera de SU(5), familias completas | 0, 2, 4, 6, 8, 10, 12, 14 y 16 |
| dentro de SU(5), SU(6) o SU(7) de nivel 2 | tres en 78 clases, sin adjunta que lo rompa |

*Corregido el 24 de diciembre (sexta entrada):* en las 21 redes de det 192 la tabla usa 14 de las 22 cargas. Con las 22 sí hay tres familias fuera de SU(5) (sección 121).

* **De dónde sale el número (R6189).** N = 3P + T₁ + T₃. *symbolic.* Que el número de familias completas sea par es una observación en la clase, *numerical*, sin demostración. El de Q solo sí puede ser impar (sección 103).
* **Sin supersimetría (R6250, R6251).** Con (−1)^F y un δ de orden 2, δ² impar, hay 13 desplazamientos con tres familias, nada más quiral y ningún taquión a nivel árbol. Tres tienen SU(5)₂ × SU(2)₂² × SU(2)₁² × U(1)⁶ y diez SU(4)₂ × SU(2)₂ × SU(3)₁ × U(1)⁸. Cinco pasaron por el motor exacto. No hay escalares sin carga, luego tampoco módulos de toro. Por cargas se rompen exactamente a SU(3) × SU(2) × U(1)_Y. *numerical.* **La estabilidad a un lazo no se conoce.**
* **Con θ·(−1)^F y nada más (R6252)**, los 19 modelos de tres familias tienen taquión.

No cubre los niveles (2, 1) y (1, 2), las redes de det 48, los desplazamientos a lo largo de las direcciones nuevas de det 192 ni la red de rango 12. Dos redes con los mismos invariantes se toman como iguales.

Informe: [`z6i-class.md`](../agents/opus-5.5-high/reports/z6i-class.md).

## 96. R6320 a R6329: los giros 6A con intercambio son parte de esa clase

* **La lista (R6320).** 36 clases de forma 6A en N(E₆⁴), cuatro con un intercambio. Se reproducen los 24 modelos de R1442 en esa red. Los 4 de N(D₁₀E₇²) no se han recalculado.
* **La reducción (R6321).** Un elemento de Coxeter de un A₂ equivale a un desplazamiento ρ/3. Cada giro es el intercambio puro por un desplazamiento. D₁ = 3 o 9 en un lenguaje es 1 en el otro. *symbolic, y el motor coincide en 15 de 15 modelos.*
* **Con un δ extra de orden 2 o 3 (R6324)** no hay tres familias con N = 1. *numerical.* Los de orden 3 llegaron con el índice y Green–Schwarz, sin motor exacto. Al integrar han pasado por él tres de los 27 507, con cero diferencias (`verify_sixa_order3.py`). **Los demás, y toda la parte de orden 3 de R6328, siguen sin esa comprobación.**
* **Seis familias (R6325).** Un modelo N = 1 con SU(3)₂ × SU(2)₂ × U(1)_Y por separado.
* **Tres familias, inestable (R6329).** N = 0, dos δ de orden 2, 20 taquiones.
* **Otros giros derechos (R6327).** Los índices son A + B, 2A, 3A − B y B − A. *numerical en 24 espectros; no está demostrado.*
* **Aviso (R6328).** Con Z3 a la derecha y orden 6 a la izquierda, θ³ trae bosones de gauge de nivel 2. Si no se cuentan, salen tres familias falsas.

Informe: [`local-sixa-exchange.md`](../agents/opus-5.5-high/reports/local-sixa-exchange.md).

## 97. R6430 a R6439: los modelos de tres familias en las redes de dot

**Las fuerzas**, con una masa libre para cada tipo de partícula y umbrales de cuerda nulos. *numerical.*

| caso | un lazo | condición |
|---|---|---|
| 0110, k_Y = 17/3 y 8/3 | fallan por 10,5 y 4,8 | cerrados |
| 1010, 14/3 y 8/3 | pasan | tres pares de tripletes ligeros; con ellos por encima de 10¹⁶ GeV, fallan por 5,9 |
| golay, 13/3 y 5/3 | pasan en una esquina | dos pares extra de dobletes ligeros y los tripletes D al menos 2,6·10⁶ veces más pesados |

**Golay cae a orden cúbico (R6437 a R6439).** Las tres copias son un triplete de un SU(2) oculto de nivel 4. Sus bosones, E_α + E_−α con θα = −α, son neutros bajo el Cartan de rango 14, y por eso no se vieron. El rango es 15. S D dᶜ no tiene invariante, y S Φ Φ solo ε_ABC, que se anula con dos Φ iguales. Todo acoplo cúbico de tres campos θ² es cero, también el del top. *symbolic, por dos métodos.*

D dᶜ y Tr Φ Φ tienen las mismas cargas, así que ninguna simetría gauge separa tripletes de dobletes a ningún orden. Los coeficientes de orden 4 y 5 no están calculados. La segunda parte del informe corrige la primera, que llamaba permitidos a esos acoplos.

**Aviso para los barridos.** Contar solo los vectores con carga deja fuera estos bosones.

Informe: [`local-dot-three-vacua.md`](../agents/opus-5.5-high/reports/local-dot-three-vacua.md).

## 98. R6390 a R6397: qué no puede fijar el dilatón

**La regla (R6390).** En los 24 campos pares de S5c, el peso p = 1/5, y 2/5 para 38, 39 y 40, es la carga R del primer plano más una carga gauge. Los 27 términos de W de orden 4 y 5 tienen peso 1. Los 387 mínimos de orden 18 y 20 tienen peso 4. *symbolic.*

`verify_s5c_weights.py` lo comprueba aparte: p = R₁ + gauge con fracciones exactas; en la red de los monomios permitidos p·n cambia de 3 en 3, así que **a cualquier orden el peso es 1 módulo 3**; y una lista directa hasta orden 8 da los mismos 9 + 18 términos, todos de peso 1.

**La consecuencia (R6391), heuristic.** Cerca de F = 0, sumar p·φ·D_φW = 0 da W₁ + 4W₄ ≈ 0 con W₁ de segundo orden. Entonces W = 0. No hay vacío supersimétrico con W₀ ≠ 0, y los 384 soportes de R6166 dan puntos con V > 0. Supone Kähler canónico, ecuaciones F independientes y solo campos pares.

* **Con números (R6392).** 384 minimizaciones no encuentran mínimo interior ni V < 0. Tres de sus ocho vacíos (toros 0, 7 y 8) tienen un W casi sin masa que la cuenta no incluye (R6194). Al añadir una constante a W, sí hay V < 0. *numerical.*
* **Lo que haría falta (R6394).** W₀ entre 2·10⁻¹⁰ y 5·10⁻⁶. *heuristic.*
* **Los grupos ocultos de los modelos de dot (R6395, R6396).** Ninguno crece a baja energía con su materia sin masa. Los que podrían llevan materia quiral del Modelo Estándar. *numerical.*
* **Carreras de condensados (R6397).** Ningún mínimo con 1/α = 14–25 en 300 sorteos por modelo. *numerical.*

De arXiv:0812.2120, hep-th/9204012 y hep-th/0310159 solo se ha abierto el resumen. Informe: [`local-dilaton.md`](../agents/opus-5.5-high/reports/local-dilaton.md).

## 99. R6380 y R6381: los umbrales de S5c, repetidos

Un cálculo con otra función de partición confirma las diferencias de R6134 y corrige sus totales.

| Δ/k | R6134 antes | independiente | R6134 ahora |
|---|---:|---:|---:|
| color | −7,030 | −7,0114 | −7,0116 |
| débil | −6,432 | −6,4133 | −6,4134 |
| hipercarga | −7,330 | −7,3117 | −7,3118 |
| δ₃ − δ₂ | −0,095197 | −0,095191 | −0,0952 |

**El error.** `fixed` sustituía la integral por encima de τ₂ = 3 por una exponencial ajustada en tres alturas. Ahora escribe cada traza como suma de exp(−4πτ₂ n/6) y la integra término a término: −3,235674 y −3,637610, iguales a las del otro cálculo en 8 decimales. Lo que queda, 2·10⁻⁴, es la malla de θ².

**Qué cambia en otros programas.** En `e6_large_torus_s5c.py`, `e6_six_couplings.py` y `e6_v18_family.py`, nada: no usan `fixed`. En `e6_v18_forces.py` entra SU(3) oculto menos débil: de −1,5637 a −1,5636. (3, 0) usa la misma resta: de −1,06053 a −1,06058, y sus totales guardados están corregidos. `e6_dilaton_s5c.py` usa −9,49 por −9,472: W₀ cambia un 0,3 %. **Ninguna conclusión cambia.**

**Vectores (R6381).** 36 = 14 + 22: S5c no tiene bosones neutros ocultos. *symbolic.*

Informe: [`local-thresholds.md`](../agents/opus-5.5-high/reports/local-thresholds.md).

## 100. R6190 a R6196: el top de S5c, y el W que faltaba

**Lo principal.** El top no cierra S5c. Ningún toro controlado de este estudio pasa a la vez top, charm, pares y fuerzas.

* **La matriz up (R6190).** Hasta orden 5 tiene dos entradas, de orden 2, con el mismo producto s s′. s′ es el campo 40 y s es 5, 6 o 20. y_t = g_st³ |I(z)| α′|s s′| / 4π². *symbolic.*
* **La cota (R6191).** Con vevs de hasta 0,30/√α′ los 384 conjuntos permiten y_t ≥ 0,3. Con 0,20, ninguno si |I| = 78 y 96 si |I| = 110. *numerical.*
* **El 0,06 de R6172 era un efecto de selección (R6192).** `solve` guardaba la solución de vevs más pequeños.
* **El W casi sin masa (R6194).** En los toros 0, 6, 7 y 8 un estado de masa 0,0002–0,001/√α′ lleva el campo 3 al 11 o al 10. La primera lista solo miraba intercambios entre dos vevs. Esos toros no están controlados sin ese SU(2) y sus términos D.

| toro | s | y_t(M_s) | charm/top | fallo en 1/α₁, mejor rincón | pasa |
|---|---:|---|---:|---|---|
| 1 | 20 | 0,36–0,38 | 0,95 | −1,4 a −1,2 | top, fuerzas |
| 3 | 6 | 0,307–0,308 | 0,092 | −2,4 a −2,1 | top, charm |
| 9 | 5 | 0,24–0,25 | 0,70 | −1,4 a −1,2 | fuerzas |
| 11 | 20 | 0,52–0,53 | 0,87 | −1,5 a −1,3 | top, fuerzas |
| 13 | 20 | 0,51–0,52 | 0,29 | −2,1 a −2,0 | top |
| desde 13, charm nulo | 20 | 0,51 | 0 | −2,6 a −2,5 | top, charm |
| desde 3, charm nulo | 6 | 0,288–0,290 | 0 | −1,9 a −1,7 | charm, fuerzas |

* **El charm nulo (R6193)** pide una tercera condición sobre los cuatro módulos. Es un ajuste.
* **Qué son estos puntos (R6195).** F = D = 0 hasta orden 16. Si F = 0, los pesos R obligan a W₁ + 4W₄ + 7W₇ + … = 0. *symbolic.* Que no haya un vacío supersimétrico cerca sigue siendo R6391, *heuristic.* La F de los módulos del toro no añade nada a este orden: en el conjunto resuelto, cada uno de los 27 monomios tiene al menos un campo apagado, y W y ∂W/∂z se anulan término a término.
* **Vectores (R6196).** 36 = 14 + 22. *numerical, igual que R6381.*

**Límites.** Métrica de Kähler igual a 1: la corrección podría llegar al 45 % con estos vevs. Las masas de los pares usan coeficientes al azar. No se miran el bottom ni el tau; los mira la rama `s5c-joint`, en curso y no integrada.

Script: `e6_s5c_top.py`. Informe: [`s5c-top.md`](../agents/opus-5.5-high/reports/s5c-top.md).

## 101. R6260 a R6265: órdenes de los Yukawas en la clase Z6-I sin supersimetría

**Lo principal.** Los 13 desplazamientos de R6250 son dos espectros: SU(4)₂ pasa la tabla de órdenes y SU(5)₂ no. Un recorrido del 5,5 % de las clases de det 768 da 198 espectros con tres familias y sin taquión a nivel árbol, y **45 pasan la tabla**.

El orden es el número de vevs neutros que hay que añadir a (fermión)(fermión)(Higgs). **Es una cota inferior:** no hay ningún coeficiente calculado.

| fila | grupo sin U(1) | pares de más | up · down · leptón | uude, QQQL |
|---:|---|---:|---|---|
| 169 | SU(3)₂ × SU(2)₂³ × SU(2)₁ | **14** | 1/3/3 · 2/3/3 · 2/2/3 | 2, > 2 |
| 114 | SU(3)₂ × SU(2)₂³ | 24 | 1/2/3 · 2/3/3 · 2/2/3 | > 2, > 2 |
| 103 | SU(3)₂² × SU(2)₂ × SU(2)₁² | 24 | 1/2/3 · 2/2/2 · 2/2/3 | > 2, > 2 |
| 177 | SU(3)₂ × SU(2)₂ × SU(2)₁ | 22 | 0/1/2 · 2/3/3 · 2/2/2 | 1, > 2 |
| 13 | SU(4)₂ × SU(2)₂ × SU(3)₁ | 38 | 0/3/3 · 2/2/3 · 1/1/2 | 2, > 2 |

En esta tabla, 3 significa «3 o más».

* **El protón (R6264).** Cuatro espectros de 24 pares (103, 108, 114, 115) y uno de 30 (146) no permiten uude ni QQQL hasta orden 2. El informe decía tres; al integrar se han contado en los datos.
* **El SU(4) no es de Pati–Salam (R6261).** 4 = Q + (1,2) con Y = +1/2.
* **k_P = 0 (R6265)** en diez espectros con (−1)^F unido a un desplazamiento.
* **`net_index`, corregido.** Redondeaba las cargas y a veces partía una en dos. Ningún registro cambia: el filtro no usaba ese total, y det 192 está ahora contado por segunda vez en sus 21 redes.

**Límites.** Ningún modelo tiene masas a un lazo ni términos D resueltos. 14 es el mínimo de la muestra, no de la clase. Diez redes están completas y quince muestreadas.

Scripts: `e6_z6i_odd.py`, `e6_z6i_states.py`, `e6_z6i_yukawa.py`, `e6_z6i_rank.py`, `e6_z6i_detail.py`. Informe: [`z6i-yukawa-orders.md`](../agents/opus-5.5-high/reports/z6i-yukawa-orders.md).

## 102. R6360 a R6366: cocientes de orden 3

* **Traslaciones (R6360, R6361).** Con H = N/(1 − θ)Γ y |H| = D₁², un desplazamiento de orden 3 mueve los puntos fijos si y solo si su clase en H no es cero. Con dos bloques intercambiados D₁ es potencia de 2, así que en ese marco todo desplazamiento de orden 3 es gauge. *symbolic.*
* **El índice (R6362).** índice′ = [índice + 2 Re χ]/3 + n₁ + n₂. *symbolic; igual al motor exacto en diez cocientes.*
* **Redes nuevas (R6363).** Los marcos 6A E4B y E4A dan seis redes de rango 12 y cinco de rango 10. Sus 723 clases dan 0, 2, 4 u 8 familias completas fuera de SU(5). *numerical.* **Reservas:** el motor exacto solo se ha pasado en 60, y cinco de las seis redes de rango 12 no se repitieron con la versión final del programa.
* **De tres en tres (R6364).** Neto = 3m + t. Los tres se reparten 2 + 1 bajo θ. *symbolic.*
* **Tres familias exactas (R6365)**, N = 1, con SU(5)₂ sin romper y sin adjunta. No es el Modelo Estándar. *numerical, dos métodos.*
* **Las 1372 clases sin desplazamiento extra (R6366)** no dan nunca 3 ni 9. *numerical.*

No cubre el marco E3A, los desplazamientos extra de orden 2 en esas redes ni las rotaciones de orden 3 a la derecha.

Informe: [`local-quotient-three.md`](../agents/opus-5.5-high/reports/local-quotient-three.md).

## 103. R6440 a R6444: la paridad del número de familias

Sin exóticos netos, a niveles (2, 2, 10/3), (Q, u, d, L, e) = N(1, 1, 1, 1, 1) + k(0, −1, 1, −2, 1) y Tr Y = 6k (R6440). *symbolic.* Las familias completas son k = 0.

| enunciado, fuera de SU(5) | estado |
|---|---|
| «Q neto es siempre par» | **falso** en Z6-I, det 768: hay 1, 3 y 5, siempre con k ≠ 0 si no hay exóticos (R6441) |
| «las familias completas son siempre pares», N = 1 | sin excepción, **sin demostrar** |
| Z6-II: Q, u, d y L pares | se sigue de la fórmula 2A de R6327, que es numérica (R6442) |
| k_P par ⇒ N ≡ k/2 módulo 2, det 768 | 64 917 lecturas distintas de 64 917, la clase entera (R6306); no es una prueba. Las 40 794 de R6443 contaban repetidas |
| k_P impar | nada prohíbe tres familias |
| N = 0 | hay tres familias; R6329 tiene k_P = 1 (R6444) |

3k_P es la parte de k que viene del sector sin torcer y θ². El neto es 3P + A, con P y A enteros. Con θ·(−1)^F pasa a 3P − A, y el argumento módulo 4 deja de valer. El filtro «k_P impar» solo sirve para (−1)^F sin desplazamiento: con él, k_P = 0 (R6265).

Informe: [`local-parity-of-q.md`](../agents/opus-5.5-high/reports/local-parity-of-q.md).

## 104. R6197 a R6208: el punto 3 de S5c y por qué cae

* **Bottom y tau (R6197, R6198).** Con el H_d ligero (campo 204) salen a orden 2, con s₂₇ por s₁₀, s₃ o s₁₁. En los conjuntos de 17 vevs el bottom solo se une al Q del top hasta orden 15. *symbolic.* La cota y_b/y_t ≳ 0,4 |I_b|/|I_t| es *numerical*, en los toros resueltos.
* **Módulos (R6199).** 32 de los 384 conjuntos resuelven F = 0 hasta orden 5 con v₁·z = 0 y nada más; otros 32, con v₂·z = 0. *numerical.*
* **El factor (R6202).** Con K = u + ζ_ss u²/4 + ζ_st u |t|², u = |s|² y x = s ∂K/∂s, sale ln|s| = ½ ln x − ¼ ζ_ss x − ½ ζ_st |t|². El término propio pesa la mitad. *symbolic.*

| punto de `s5c-joint` | δ, g_st = 1,38: antes | después | δ, g_st = 1,35 | mejor y_t con abs(δ) < 0,5 |
|---|---:|---:|---:|---:|
| 1 | 0,99 | 1,12 | 1,07 | 0,12 |
| 2 | 0,90 | 1,15 | 1,10 | 0,14 |
| 3 | 0,50 | **0,85** | 0,81 | 0,17 |

* La última columna es una optimización local (R6203). **R6201 queda `refuted`.** R6200, la métrica ζ, se mantiene con las δ nuevas. Un segundo método da las curvaturas propias con un acuerdo del 0,2 % (R6204).
* **Higgs (R6205 a R6207).** Un par ligero sin triplete ligero, por rangos. Las mezclas de H_d a orden 1 dejan bottom y tau sin decidir, y los tripletes se unen a QL y uᶜdᶜ a orden 1. *Los dos últimos, heuristic.*
* **Decisión:** S5c queda aparcado. Ningún punto vivo; imposible no está probado.

Informes: [`s5c-joint.md`](../agents/opus-5.5-high/reports/s5c-joint.md), [`s5c-point3.md`](../agents/opus-5.5-high/reports/s5c-point3.md).

## 105. R6210 a R6216: los hermanos de S5c y el top

Los 71 modelos dan 82 contenidos. *symbolic, con coeficientes genéricos.*

| | 59 con gemelos | 23 sin gemelos |
|---|---|---|
| etiquetas (R6210) | D ~ H_u, dᶜ ~ L, Q ~ uᶜ ~ eᶜ; la red tiene un A_n de nivel 2 con n ≥ 4 | sin emparejar |
| top a orden 0 o 1 (R6212) | da masa a dos familias | a una |
| Higgs ligero (R6211) | trae un D–dᶜ ligero en el toro genérico | |
| paridad que deje solo Y (R6213) | en 50 | en ninguno |

La búsqueda de vacíos con W = 0 término a término es completa y vacía en 13 contenidos (R6214, R6215). No cubre los vacíos con F = 0 por cancelación, como los de S5c. **Quedan 21 abiertos:** 5 cortados por tiempo, 4 que pasan sin Higgs, (3, 6), (7, 3), (7, 5) y (10, 7), y 12 sin mirar.

Informe: [`siblings-top.md`](../agents/opus-5.5-high/reports/siblings-top.md).

## 106. R6310 a R6319 y R6530 a R6532: de dónde saldría m₃/₂ en S5c

* **Sobrantes.** Sin masa por W antes de orden 18 (R6310) y sin carga bajo el U(1) roto (R6311). El potencial de Kähler solo da masa sin vevs a los del sector sin torcer (R6312). **Se lee junto con R6317:** la masa del quark oculto permite a todos una masa del orden de m₃/₂.
* **La cota (R6530).** Con W de orden 4 y 5 y w ∝ m_h^(1/3), Σ|F|² ≥ 4|W|² con **métrica 1**; energía cero pide 3|W|². *symbolic.* Con la métrica de orden |v|⁴ solo hay tres puntos: Σ|F|²/(3|W|²) ≥ 1,04, 1,34 y 1,70 (R6208).
* **Números (R6319, R6531).** 294, 229 y 249 en los tres puntos. Lo menor con F = D = 0 y control es 3,9, 4,5 y 5,7. Los valores 16, 12 y 172 de la primera versión eran erróneos.
* **Reserva.** R6312 contradice una fila de `vacuum-v18` §2.1. Hay dos argumentos analíticos, del mismo autor. Ese informe lleva un aviso y su cuenta no se ha rehecho.

Informe: [`local-soft-masses.md`](../agents/opus-5.5-high/reports/local-soft-masses.md).

## 107. R6230 a R6234: el modelo SU(4)₂ no es estable en el origen

* El espectro sale igual por dos métodos, con un U(1) anómalo y sin taquión a nivel árbol (R6230).
* A un lazo, en unidades de g_a² M_s²/(48π²): un singlete con la carga del electrón en θ³ con −73,4 ± 1,8, y multipletes 4 de SU(4) entre −8,4 y −2,8 en los sectores con θ (R6232). **El origen no es un vacío.** *numerical.*
* Energía de vacío en el origen: +0,0180 M_s⁴ (R6234).

**Resuelto en la sección 112:** no hay vacío neutro cerca (R6284). Lo que estaba en suspenso: f(z) = ϑ₁′ϑ₄(z)/[ϑ₁(z)ϑ₄] llevaba un factor i de más en `e6_z6i_even.py`. Lo correcto es z·f(z) → 1; daba −i. Eso borra la parte con giro θ impar de los escalares sin torcer y de θ² con p_⊥² = 1, y la covarianza modular no lo ve. El código está corregido y hay un test. R6233 y R6235 no se usan; los sustituyen R6284 y R6281.

Informe: [`z6i-su4.md`](../agents/opus-5.5-high/reports/z6i-su4.md).

## 108. R6266 a R6271: las fuerzas en los 45 espectros rígidos

| resultado con niveles (2, 2, 10/3) | filas |
|---|---|
| imposible con cualquier masa | 50, 164, 166 |
| solo con escalares ligeros | 24, 119, 172 |
| ajusta con al menos dos masas libres | las otras 39 |
| predicho | ninguna |

* Con M = εⁿ M_s y un solo ε, el fallo es de 11 a 13,4 en 1/α en los 45 (R6267). Los umbrales de 18 espectros mueven 0,4 como mucho (R6269). *numerical.*
* A un lazo solo cuenta la media geométrica de las masas de los sobrantes con cargas iguales (R6268). *symbolic.*
* En las filas 10, 25, 39, 41, 46, 47, 62, 65 y 75 un par contado como d es de sextetos de color (R6271).

Orden para la estabilidad: 25, 41, 184, 161, 65, 103, 169. Informe: [`z6i-forces.md`](../agents/opus-5.5-high/reports/z6i-forces.md).

## 109. R6450 a R6454: los niveles (2, 1) y (1, 2) con supersimetría

* Ninguna de las 81 974 clases da 3(3,2) + 6(3̄,1) sin más color neto con raíces de esos niveles (R6451). Los 9 892 casos diagonales no tienen a la vez un escalar que los ate y una hipercarga de tres familias con k_Y ≤ 26/3 (R6452). *numerical.*
* Con cargas enteras, k_Y/2 + 2k₃/3 + k₂/2 es par, así que k_Y ≥ 13/3 en (2, 1) y ≥ 14/3 en (1, 2) (R6453).
* **Alcance.** En las 21 redes de det 192 el rango es 22, no 14 (R6454): quedan ocho direcciones sin recorrer. Eso debilita también R6186 a R6188 y R6252, y en R6452 el «no hay» no vale ahí: hay tres modelos (sección 121).

`Quotient` ya trata p = 6 (el arreglo venía de `z6i-yukawa-orders`): en las redes 35, 41, 43 y 45 el motor arranca, coincide con el índice y da rango 22.

Informe: [`local-z6i-levels.md`](../agents/opus-5.5-high/reports/local-z6i-levels.md).

## 110. R6470 a R6475: Z₃ × Z₆ con una rotación derecha extra

* Con el giro derecho Z6-I o Z6-II no hay elemento nuevo de orden 3 en W(E₆) que conserve N ≥ 1. Con parte derecha A₂³ sí (R6470, R6475). *symbolic.*
* Con giros derechos Z₃ y (0, 1/3, −1/3) hay índice exacto (R6471) y tres modelos N = 1, sin taquión, con tres familias netas y sin exóticos netos (R6473). En la muestra con cargas netas enteras no sale ninguno fuera de SU(5) (R6472). *numerical.*
* **Fuerzas (R6474).** Fallo de 3,6 sin nada extra y ajuste exacto con unas ocho masas libres. El número de B fila 10 **supone un vacío que no existe** (R6502).

Informe: [`local-z3xz6.md`](../agents/opus-5.5-high/reports/local-z3xz6.md).

## 111. R6500 a R6504: comprobación independiente, y por qué A fila 6

| | A fila 6 | B fila 10 |
|---|---|---|
| campos, frente al primer programa (R6500) | iguales en las 14 cargas | iguales |
| D = 0 con singletes y el término de Fayet–Iliopoulos | sí; quince vevs dejan solo SU(3) × SU(2) × U(1) (R6503) | **no**, con certificado exacto (R6502) |
| pares fraccionarios (3; 3,2; 2; 1) | 7; 0; 7; 23 | 6; 2; 6; 28 |
| masa permitida para ellos | 33 de 37 con ≤ 2 vevs, todos con ≤ 4 | – |
| triplete débil | 7 vevs o más | no hay |
| orden cúbico (R6504) | top, uᶜdᶜdᶜ, QLdᶜ, LLeᶜ | los mismos |

Son reglas de selección: ningún coeficiente está calculado y F = 0 no está estudiado. R6502 usa un espectro numérico y el signo de R6125, por eso se registra como *numerical*. Cada modelo tiene ocho vecinos con el mismo grupo; junto a A fila 6 y A fila 35 hay otro más con tres familias (R6501).

Informe: [`local-z3xz6-check.md`](../agents/opus-5.5-high/reports/local-z3xz6-check.md).

## 112. R6280 a R6286: ningún espectro Z6-I sin supersimetría tiene vacío cerca del origen

**La idea.** Un modelo sin supersimetría es estable si su energía a un lazo tiene un mínimo. Basta una dirección neutra sin términos D ni cúbicos en la que baje para que no lo haya cerca del origen.

| filas de los 45 espectros | pendiente a un lazo | estado |
|---|---|---|
| 13 (= SU(4)₂) | −2,3 (−1,7 con los errores en contra) | *numerical* (R6284) |
| 103, 169, 172, 177 | −7,6, −51,0, −9,2, −4,1 | *numerical* (R6285) |
| las otras 40 | negativa, estimada contando estados sin masa | *heuristic* (R6286) |

* La masa de cada escalar tiene dos partes. Su límite τ₂ → ∞ es una suma finita sobre los estados sin masa (R6281); el resto sigue una recta en esa suma, con error de 3 a 6 unidades de g_a²M_s²/(48π²) (R6283).
* **No cierra** los vacíos con vevs del tamaño de la escala de cuerdas, ni un mínimo local sostenido por cúbicos en 32 de las 45.

Informe: [`z6i-stability.md`](../agents/opus-5.5-high/reports/z6i-stability.md).

## 113. R6217 a R6221: los 23 hermanos de S5c, pidiendo solo que el protón dure

* **Cota general (R6217).** Con udd de tamaño λ″ y QLd o LLe de tamaño λ′, el protón pide λ′λ″ < 3·10⁻¹² si m_S = 10¹⁰ GeV: 17 vevs de 0,2 entre los dos. Sirve para cualquier modelo. *numerical.*
* En 14 contenidos queda siempre un U(1) de más de E₆ (R6218). En los otros 9 no hay simetría de orden 2, 3, 4, 6, 8 o 12 que proteja el protón y deje masas de rango tres (R6219). *symbolic.*
* (3,13), (3,14) y (12,3) no tienen vacío (R6220). **Seis contenidos quedan sin decidir**; ahí el obstáculo encontrado es F = 0.

Informe: [`siblings-proton.md`](../agents/opus-5.5-high/reports/siblings-proton.md).

## 114. R6306 a R6309: el escéptico

* **R6443 se sostiene en la clase entera:** 29 028 clases, 64 917 lecturas distintas con k_P par y ninguna excepción (R6306). Falla dentro de SU(5) y con exóticos netos, luego las dos hipótesis hacen falta. Sigue sin prueba.
* **A fila 6:** diez vevs resuelven D = 0 y dejan un álgebra de dimensión 12 (R6307).
* **El ajuste de las fuerzas con una masa no es compatible con los 55 vevs (R6309, *heuristic*).** Cinco de los siete tripletes fraccionarios tienen ahí masa cúbica, de unos 10¹⁷ GeV. Con los otros dos libres el fallo es 1,14; el límite es 0,5. Hay que apagar vevs para dejar al menos tres sin masa cúbica.

Informe: [`local-skeptic.md`](../agents/opus-5.5-high/reports/local-skeptic.md).

## 115. R6420 a R6423: cuándo hay octetes obligados

Sea ε(g) = −1 si g intercambia las dos copias y +1 si no, y χ_i(g) la fase con la que gira el plano derecho i.

> Si ninguna raíz de la red izquierda es ortogonal a la subred que los giros dejan fija, el plano i lleva una adjunta neutra sin masa en el sector sin torcer si y solo si χ_i(g) = ε(g) para todo g del grupo de giros.

* Con un generador es R6173: el plano gira 180°. Con dos puede fallar: basta un g que no intercambie y mueva el plano (R6421; el ejemplo bueno de Z₂ × Z₆-II es R6655, sección 138).
* Desplazamientos, elevaciones y torsión discreta no la quitan (R6420). *symbolic; 119 casos contados, sin excepción.*
* **La hipótesis hace falta.** SU(4) con dos giros de orden 2, un intercambio y un signo alterno, deja SU(2) de nivel 2: cada carga la llevan cuatro raíces, no dos, y hay tres adjuntas. Con un solo generador siempre se cumple; en A6, A8 y los 78 está comprobada.
* Con esa hipótesis, Z₂ × Z₂ siempre la obliga. Z₂ × Z₆, Z₃ × Z₆, Z₄ × Z₄ y Z₆ × Z₆, con los giros de R6423, nunca.

Los sectores torcidos quedan fuera, salvo el caso de R6422, que cubre A6 y A8. Informe: [`local-adjoint-theorem.md`](../agents/opus-5.5-high/reports/local-adjoint-theorem.md).

## 116. R6520 a R6526 y R6590 a R6593: 78 modelos Z6-I × Z₃ sobre A₂³

**La idea.** Con parte derecha A₂³ cabe un giro de orden 3 junto a Z6-I. En una muestra con semilla de 8448 modelos hay 78 con N = 1, tres familias netas, niveles (2, 2, 10/3), cargas enteras y fuera de SU(5); son 71 contenidos (R6522). **No son las 78 clases de la sección 95**, que están dentro de SU(5) o mayor: la coincidencia del número es casual.

| | contenido 28 | contenido 2 | contenido 7 |
|---|---|---|---|
| grupo | SU(3)₂ × SU(2)₂ × SU(2)₁ × U(1)¹¹ | SU(3)₂ × SU(2)₂ × U(1)⁹ | SU(3)₂ × SU(2)₂ × SU(2)₁² × U(1)¹³ |
| Q, uᶜ | 3, 3 | 3, 3 | 3, 5 + 2 conjugados |
| pares extra | 9 d, 8 L, 7 e, sextete, triplete débil | 8 d, 7 L, 3 e | 3 d, 2 u, 3 L, 11 e, triplete débil |
| Q uᶜ H_u cúbicos | 1 | 1 | 0 |
| D = 0 que deja solo SU(3) × SU(2) × U(1) | sí, 11 vevs (sección 126) | sí, 8 vevs | sí, 14 vevs |
| fuerzas, una masa por tipo, tripletes sobre 10¹⁶ GeV | encajan, 1/α_st = 9,45 a 9,9 | fallan por 2,9 | fallan por 2,9 |

* **Comprobación independiente (R6590, R6592).** Otro programa, sin el índice ni el motor del autor, da diferencia 0 en todas las cargas de los 78. Las cargas son enteras a todo nivel de masa. *numerical y symbolic.*
* En 34 de los 78 el Modelo Estándar es un factor del grupo; en 44 una parte está en un grupo mayor, nunca SU(5) (R6591). El 28 es de los 34.
* Con el término de Fayet–Iliopoulos hay D = 0 en 75 de los 77 mirados (R6593), y también en el 28 (R6690).
* **Convenio.** Qué plano gira +1/3 con φ es parte de la definición del modelo. Con el otro orden, el contenido 28 da dos familias.
* **Sin mostrar:** F = 0, las masas de los pares y un vacío del 28. Es una muestra, no la clase.

Informes: [`local-a2cubed.md`](../agents/opus-5.5-high/reports/local-a2cubed.md) y [`local-a2cubed-check.md`](../agents/opus-5.5-high/reports/local-a2cubed-check.md).

## 117. R6560 a R6564: en Z₃ × Z₆ el top vale g

* **Todo cúbico permitido de A fila 6 y sus nueve variantes es distinto de cero y vale g_st o g_st/√2.** Entre campos con color o carga débil vale g_st/√2 = g₂ = g₃, así que y_t(M_s) = g a nivel árbol (R6560, *symbolic*).
* No hay ningún campo quiral neutro: ni toro ni forma que ajustar (R6561). La lista: 470 y 464 monomios en (0, 0) y (1, 2), con dos Q uᶜ H_u (R6562). *numerical.*
* **Masa del top (R6563).** A un lazo y con todo el Higgs ligero en el doblete del top salen 188 a 214 GeV. Los 172,6 piden tan β entre 1,0 y 2,2, o que el Higgs ligero tenga solo una parte en ese doblete.
* **El reverso (R6564, *heuristic*).** udd y QLd valen lo mismo que el top: hace falta una paridad exacta. Y un par con masa cúbica pesa unos 1,4·10¹⁷ GeV × g_st².

Informe: [`z3xz6-couplings.md`](../agents/opus-5.5-high/reports/z3xz6-couplings.md).

## 118. R6570 a R6576 y R6620 a R6624: los hermanos de A6, y por qué cae A8

De 837 modelos vecinos salen 60 lecturas con tres familias y k_Y ≤ 26/3 (R6570). Pasan cuatro modelos: A6 (0, 0), A6 (1, 2), A6 (1, 1) y A8 (2, 1) (R6572). Las seis lecturas de B fila 10 no tienen D = 0 (R6573).

* En A6 (1, 2) todos los pares, incluido el triplete débil, pueden tener masa con cuatro vevs (R6574). Queda como reserva de A6 (0, 0).
* **A8 (2, 1).** Los seis acoplos up son g·|ε_ijk| Q_i uᶜ_j H_k. Con el Higgs ligero (c₀, c₁, c₂), la matriz es simétrica, con ceros en la diagonal y los c fuera de ella. Su traza es cero, así que el mayor valor propio es la suma de los otros dos: **y_c ≥ y_t/2** (R6621, *symbolic*). La razón medida es de 1/270.
* Las correcciones empiezan a orden 3 y mueven una entrada un 0,02 como mucho (R6624, *heuristic*, para vevs pequeños).
* **Regla.** Tener más acoplos cúbicos del top no es mejor: el charm los comparte. Con la regla exacta de cambio de imagen hay tres raíces por plano, no nueve; los pares eᶜ de A8 solo llegan a rango completo a orden 7 (R6623).

Informes: [`local-z3xz6-siblings.md`](../agents/opus-5.5-high/reports/local-z3xz6-siblings.md) y [`a8-vacua.md`](../agents/opus-5.5-high/reports/a8-vacua.md).

## 119. R6580 a R6585: los umbrales en una fórmula

    Δ_a = 0,0680012 b_a − 9,8875106 k_a

Vale para N = 1 con red derecha E₆ y giros derechos de orden 3 (R6581). Usa que el número de campos quirales es tres veces el de bosones gauge más 222 (R6582). Los dos números se obtienen integrando; el control con Z₃ estándar da 11,0162 donde el publicado es 11.

| | efecto |
|---|---|
| parte con b_a | M_s sube un 3,46 % |
| parte con k_a | 1/α_st baja 0,787 |
| fallo de las fuerzas | se mueve 0,04 como mucho |

**Las fuerzas se ajustan, no se predicen.** A6 (0, 0) y (1, 2) necesitan dos masas elegidas para dos datos (R6584). Con M = εⁿ M_s y un solo ε, el fallo es de 3,5 o más (R6585). *numerical.*

Informe: [`local-z3xz6-thresholds.md`](../agents/opus-5.5-high/reports/local-z3xz6-thresholds.md).

## 120. R6610 a R6615: las fuerzas ocultas no fijan el acoplo

* En A6 (0, 0) y (1, 2) el SU(2)₁ oculto tiene cuatro dobletes que nunca pesan, tres con carga eléctrica. Si no se rompe antes, al hacerse fuerte rompe la hipercarga o no da superpotencial (R6611). **Todo vacío bueno de A6 tiene que romperlo.** *symbolic; repetido por un segundo agente (sección 129).*
* A8 tiene un condensado posible y solo uno: el acoplo se escapa (R6612 a R6614). Con una constante W₀ de 10⁻¹⁵ a 10⁻¹¹ puesta a mano se fijaría, sin fuente conocida (R6615, *heuristic*).

Informe: [`local-z3xz6-dilaton.md`](../agents/opus-5.5-high/reports/local-z3xz6-dilaton.md).

## 121. R6680 a R6682 y R6400 a R6405: la clase rígida sí tiene tres familias; la órbita 0

**Rectificación.** En 21 de las 46 redes de la sección 95 (det 192) el rango es 22 y el recuento usó 14 cargas. Con las 22 hay al menos tres modelos N = 1, sin taquión, con tres familias netas, niveles (2, 2, 10/3) y cargas enteras: 26:1055, 26:1059 y 25:203 (R6680). Tienen D = 0 hasta SU(3) × SU(2) × U(1)_Y (R6681).

* **El precio.** Color y débil son diagonales de dos factores de nivel 1. Romper a la diagonal se come un octete y un triplete débil; quedan 1, 0 y 2 octetes, y 0, 1 y 0 tripletes (R6682).
* El recuento completo de las 21 redes está en la sección 122: al menos 1567 clases.

**Órbita 0.** No hay más bosones gauge que los conocidos (R6400). Con una sola masa para octetes, tripletes y pares cargados las fuerzas fallan por 1,62 o más (R6401); con dos encajan y no predicen nada (R6402). En los soportes publicados esos campos no tienen masa a ningún orden (R6403), y en los demás examinados toda masa trae una fuente F del mismo orden o menor (R6404, R6405).

Informes: [`local-det192-check.md`](../agents/opus-5.5-high/reports/local-det192-check.md) y [`local-orbit0-forces.md`](../agents/opus-5.5-high/reports/local-orbit0-forces.md).

## 122. R6410 a R6416: la clase rígida con las 22 cargas

**Por qué el rango es 22 (R6410, *symbolic* dada la entrada de R6454).** En det 192 la red que θ invierte tiene 16 raíces ±α_i ortogonales. Invertir esas ocho direcciones es girar 180° en ocho SU(2), y eso equivale al desplazamiento Σα_i/4. A la izquierda θ es solo V = h + Σα_i/4: el grupo conserva las 22 corrientes de Cartan y todo es de nivel 1. Lo que la sección 95 llamaba «raíz de nivel 2» es la diagonal de dos factores.

| niveles, k_Y | clases con tres familias y cargas enteras, como mínimo |
|---|---:|
| (2, 2), 10/3 | 150 |
| (2, 1), 13/3 | 297 |
| (1, 2), 14/3 | 1137 |
| (1, 1), 17/3 | 1029 |
| alguna de ellas | 1567 de 52 946 |

* De los 284 espectros distintos a (2, 2, 10/3), 208 tienen D = 0 con el término de Fayet–Iliopoulos hasta SU(3) × SU(2) × U(1)_Y (R6414). F = 0 no está mirado.
* **En las 25 redes de det 768 el negativo se mantiene**, también con color o débil diagonales (R6415). Las raíces de los sectores del desplazamiento extra no faltaban en ninguna búsqueda (R6416).
* **Alcance.** Con código aparte solo están confirmados 26:1055, 26:1059, 25:203 (sección 121), 36:1527 y 28:684 (sección 123). El caso sin supersimetría R6252 no se ha repetido con las 22 cargas, y los desplazamientos V generales de orden 6 quedan fuera.

Informe: [`local-index-audit.md`](../agents/opus-5.5-high/reports/local-index-audit.md).

## 123. R6700 a R6706 y R6850 a R6853: pruebas baratas en det 192

Cuatro pruebas: top cúbico, masas de los pares, fuerzas a un lazo y grupos ocultos. **Ninguna de las 271 lecturas a (2, 2, 10/3) las pasa todas.**

| modelo | top cúbico | pares sin masa a orden 5 | fuerzas |
|---|---|---|---|
| 26:1055, 26:1059, 25:203 | no: ningún trío neutro (R6700) | uno o más | 3, 10 y 3 masas ajustadas |
| 31:773 | sí | ninguno | imposibles, fallan 2,75 (R6702) |
| 25:242 | sí | ninguno | imposibles, fallan 0,83 (R6702) |
| 28:684 | sí, eligiendo entre cuatro H_u | un octete (R6703) | dos masas ajustadas |
| 36:1527 | **no**; el primero, a orden 5 (R6852) | sin mirar | sin mirar |

* 103 lecturas admiten un top cúbico y 87 tienen además una dirección con una sola familia pesada (R6701). En ninguna bastan menos de dos masas ajustadas para dos datos (R6704).
* 36:1527 es el de menos extras: 5 d, 8 L con el par de Higgs, 2 e y dos octetes (R6850, R6851). 28:684 queda de reserva; tiene un punto D-plano con un SU(5) oculto y b = 11 (R6706, R6853).
* Con una masa por copia y el sextete por encima de 10¹⁶ GeV, el encaje del contenido 28 mueve ocho copias, no tres tipos (R6705).

Informes: [`local-det192-tests.md`](../agents/opus-5.5-high/reports/local-det192-tests.md) y [`local-det192-36-1527.md`](../agents/opus-5.5-high/reports/local-det192-36-1527.md).

## 124. R6740 a R6742 y R6820 a R6825: top y paridad del contenido 28

**El top.** El único cúbico Q uᶜ H_u es Q (2, 1) × uᶜ (1, 2) × H_u (3, 0), en sectores (θ, φ) (R6822). Su tamaño (R6741, *symbolic* dada la lista de campos):

    y_t = g_st C,   C = √2 · 2^(−o²),   o² = 2/3 + 1/6 = 5/6,   g_st = √2 g   ⇒   y_t = 2^(1/6) g = 1,12 g

o es la parte del momento de Q que la involución θ³ invierte. Es a nivel árbol y no depende de ningún módulo. Si el H_u ligero es una mezcla, baja.

**La paridad (R6742).** De las 378 simetrías de orden 2 con D = 0, solo hipercarga y masas permitidas, tres dan matrices de Yukawa de rango 3 y prohíben uᶜdᶜdᶜ. Solo una prohíbe además QLdᶜ, LLeᶜ y LH_u. Sus 67 campos neutros pares pueden estar encendidos con D = 0 y dejan exactamente Z₂.

**El SU(2) oculto.** Siete de sus 22 dobletes llevan carga del Modelo Estándar y no tienen pareja (R6820): un triplete, un L y dos eᶜ. Si no se rompe quedan sin masa dos pares d y uno e (R6691), y si se rompe no queda condensado (R6710). Que la dinámica fuerte no los quite es *heuristic* (R6825). Un U(1) que contenga T₃ puede sobrevivir (R6821, una muestra).

R6823 es el contraejemplo SU(4) de la sección 115. R6824 dice que las funciones derechas de la clase son las mismas en todos los modelos y generan M₁(Γ(6)).

Informes: [`a2cubed-28-challenge.md`](../agents/opus-5.5-high/reports/a2cubed-28-challenge.md) y [`local-skeptic-2.md`](../agents/opus-5.5-high/reports/local-skeptic-2.md).

## 125. R6743 a R6745: el protón contra las fuerzas en el contenido 28

**La paridad permite QQQL**, y ninguna simetría más de orden 2, 3, 4, 6, 8 o 9 junto a ella lo prohíbe con matrices de rango 3 (R6743).

**El intercambio de tripletes (R6744, *heuristic*).** Siete de los nueve pares D–dᶜ son pares bajo la paridad. Con A = QQD̄, B = QLdᶜ y M su matriz de masas, al integrarlos queda QQQL con coeficiente A M⁻¹ B, entre 1 y 10 en unidades de 1/M_s. Los vevs se compensan entre numerador y denominador. El término directo es de 0,001 a 0,04.

| m_S (GeV) | 10⁹ | 10¹⁰ | 10¹¹ | 10¹² |
|---|---:|---:|---:|---:|
| coeficiente máximo de QQQL (1/M_s) | 0,006 | 0,06 | 0,6 | 6 |

Con 1 a 10 haría falta m_S de 2·10¹¹ a 2·10¹² GeV. **Corregido en la sección 131:** la cuenta con estados de masa pide unos 2·10¹⁰ GeV.

**Las fuerzas (R6745, un lazo con umbrales).** Por encima de 10⁹ GeV hay encaje solo con el sextete y el triplete débil ligeros. Con cada masa por debajo de M_s v^k, k el orden de la tabla, llegaba a m_S = 3·10¹¹ GeV si v = 0,3 (**retirado, sección 133:** los escalares estaban a la masa del fermión) y se corta antes de 10⁹ si v = 0,2. En el extremo, el sextete y el triplete quedan a pocos TeV; su sitio natural es 2·10¹⁶ y 2·10¹⁵ GeV.

El suelo de 10¹⁶ GeV para el sextete no hace falta: no se acopla a leptones (*argumento físico*).

**Condición para el vacío:** A M⁻¹ B entre los Q y L ligeros por debajo de la tabla.

## 126. R6690 a R6695: masas permitidas en el contenido 28, y el encaje que no dan

* D = 0 exacto, con fracciones, en cinco conjuntos de 11 a 84 vevs (R6690). Los 27 pares pueden pesar con todos los singletes encendidos: a orden 3 los d, L, e y el sextete, a orden 5 el triplete débil (R6692).
* **`parity_light_higgs_31`** (R6693): 31 vevs pares, masas para todo hasta orden 8, y ningún término μ del H_u del top a ningún orden. Lo certifica un vector entero y con y·q ≥ 0 en los vevs e y·(H_u + L) > 0. **No es un vacío:** 12 ecuaciones F tienen un solo término.
* El conjunto de 27 campos de `a2cubed-28` tiene μ a orden 7, unas 10⁻⁶/√α′, de 7·10¹¹ a 8·10¹² GeV (R6694, unidad corregida en la sección 146).
* **Fuerzas (R6695).** Con masas ε^k/√α′ y un ε, el fallo es de 2,99 o más (3,4 con la unidad vieja). Hay que ajustar al menos el sextete y el triplete débil. **Esto acota R6526:** su encaje usa masas que estos conjuntos no dan. La cuenta repetida con la unidad buena está en la sección 146.

Informe: [`local-a2cubed-flat.md`](../agents/opus-5.5-high/reports/local-a2cubed-flat.md).

## 127. R6670 a R6674: umbrales de la clase A₂³

    Δ_a = 0,0680012 b_a + (ln 2/3) β_a − 8,6144823 k_a − Σ_h c_h (P_h,a − h k_a n_h/2)

con c_h = 2 ln 2, 2 ln 5, ln 3 y (2/3) ln 2 para h = 2/3, 5/6, 1/2 y 1/3. Coincide con la integral directa a 2·10⁻¹¹ en 42 direcciones de tres modelos (R6671, *numerical*: los logaritmos están reconocidos, no deducidos). β, P y n salen de la función de partición, no de contar campos sin masa. La regla «3 × vectores + 222» de la sección 119 no vale aquí (R6672).

**Ventana del contenido 28** en 1/α_st: de 9,42–9,92 a 10,02–10,45 (R6674). Los contenidos 2 y 7 siguen fallando por 2,90 y 3,04. No hay módulo neutro sin torcer y los toros N = 2 están en T = U = e^(2πi/3) (R6673). Faltan los dos lazos.

Informe: [`local-a2cubed-thresholds.md`](../agents/opus-5.5-high/reports/local-a2cubed-thresholds.md).

## 128. R6710 a R6715: ninguno de los 78 fija el acoplo

| modelos de los 78 | condensados posibles sin tocar el Modelo Estándar |
|---:|---|
| 24 | ninguno: sin grupo oculto no abeliano |
| 32 | ninguno: su materia con carga no se va (entre ellos el 28) |
| 19 | uno |
| 2 (36 y 56) | dos, con el mismo exponente |
| 1 (47) | tres, con dos exponentes distintos |

Con un solo exponente el potencial cae para todo 2a Re S > √2 (R6712, *symbolic*). La carrera del 47 pide 1/α_st < 5,3 aun en el mejor caso (R6713), y las reglas de selección ordenan sus masas al revés (R6714). Todo con métrica de Kähler canónica.

Informe: [`local-a2cubed-dilaton.md`](../agents/opus-5.5-high/reports/local-a2cubed-dilaton.md).

## 129. R6540 a R6545 y R6600 a R6605: A6 y sus parientes con grupo mayor

* **Regla más estricta (R6541, *symbolic*).** Los cambios de imagen usan tres raíces de E₆ por plano, no nueve. Los órdenes calculados sin ella son cotas inferiores.
* **A6 (1, 2)** tiene dos conjuntos, de 20 y 21 vevs, con paridad exacta, F = D = W = 0 hasta grado 12 y masas de rango completo (R6543). Su H_u ligero toca a los quarks up desde orden 3: y_t entre 0,002 y 0,012 g_st, y hace falta de 0,3 a 0,6. Con el top a orden 0 o 1 no aparece vacío en la búsqueda acotada (R6544); el caso H₅ con W = 0 quedó cortado.
* **A6 (0, 0)** da y_t = g, pero con paridad sus eᶜ extra no pesan todos hasta 9 vevs y F = 0 solo llega a grado 8 (R6545).
* **Corrección.** Una versión anterior del informe daba grado 12 para un conjunto con buen top. Sus términos de grado 9 a 12 no respetaban el SU(2) oculto. Vale hasta 8.
* **El SU(2) oculto de A6 tiene que romperse (R6611).** El argumento lo ha repetido un segundo agente, del mismo modelo de IA.
* **Grupos mayores.** De 35 lecturas con la hipercarga sobre raíces ocultas, 25 se rompen al Modelo Estándar con D = 0 (R6600). Ocho pasan también masas, top y fuerzas (R6602, R6603). Ninguna mejora a A6 con claridad; la más curiosa es A24 (2, 0) (R6604).

Informes: [`z3xz6-yukawas.md`](../agents/opus-5.5-high/reports/z3xz6-yukawas.md) y [`local-larger-groups.md`](../agents/opus-5.5-high/reports/local-larger-groups.md).

## 130. R6720 a R6727: un vacío aproximado del contenido 28

Con 29 vevs pares, D = 0 con el término de Fayet–Iliopoulos y F = 0 para todos los términos de W hasta grado 6, en 40 de 40 sorteos (R6725, *numerical*: los coeficientes por encima del cúbico son al azar, de módulo 0,5 a 1,5).

* Quedan SU(3) × SU(2) × U(1)_Y y la paridad de materia. El H_u ligero es el del único cúbico Q uᶜ H_u, con y_t = 2^(1/6) g (R6721).
* De los 27 pares extra, 24 tienen masa con 6 vevs o menos. Un d, el sextete y el triplete débil la reciben con 7.
* **A grado 7 falla:** tres ecuaciones F tienen un solo término, de seis vevs. No es un vacío a todo orden.
* **Criterio de búsqueda (R6724).** Con coeficientes genéricos, las F tienen solución sin vevs nulos si y solo si los cocientes de sus términos tienen rango genérico igual al número de ecuaciones. Contar ecuaciones frente a vevs libres no basta. Es matemática conocida.
* **Las familias salen mal (R6727):** bottom casi como el top, tau unas 400 veces menor que el bottom y down casi sin masa.
* **Unidades.** Las masas en GeV del informe usan 5·10¹⁷ GeV por cada unidad de vev. La unidad de D = 0 es 1/√α′ = g_st M_Pl/2 = 1,4·10¹⁸ GeV (R7035), así que suben por 2,7.

Informe: [`a2cubed-28.md`](../agents/opus-5.5-high/reports/a2cubed-28.md).

## 131. R7030 a R7035: qué pide el protón a un vacío del 28

**Dimensión 5 (R7030).** Con estados de masa ligeros, mezcla medida y el lazo completo, el vacío de la sección 130 pide m_S ≥ 2·10¹⁰ GeV de mediana, y 3·10⁹ en el mejor décimo de 200 sorteos. Sustituye a los 10¹² de la sección 125, que tomaban la mayor entrada entre familias y otra unidad de masa.

**Dimensión 6 (R7031, R7032).** El escalar de un triplete con acoplos y₁ a Q Q y y₂ a u e desintegra el protón sin supercompañeras:

    M ≥ 7·10¹⁵ GeV × √(y₁ y₂)

En este vacío un solo par, el antitriplete 202 con los gemelos 11 y 15, queda cerca de 10¹² GeV y rompe el límite en el 98 % de los sorteos, para toda m_S hasta 2·10¹¹ GeV. Tendría que pesar unas 75 veces más. **Cae este vacío, no el contenido 28.** `parity_light_higgs_31` falla igual.

**Una prueba rápida (R7034).** `score(d)` de `a2cubed_28_qqql.py` da dos números para un vacío: log₁₀ de la m_S que pide la dimensión 5, que debe ser ≤ 10, y log₁₀ del factor de masa que falta en la 6, que debe ser ≤ 0. En la repetición: 10,2 y 1,8 aquí; 6,5 y −2,3 en S20 con masas hasta 8 vevs.

Informe: [`a2cubed-28-qqql.md`](../agents/opus-5.5-high/reports/a2cubed-28-qqql.md).

## 132. R6760 a R6766: simetrías R en el 28 y el conjunto S20

* Ninguna simetría R exacta **del grupo de etiquetas** es compatible con la paridad, pares pesados y Yukawas de rango 3 (R6760; la geométrica, en las secciones 169 y 170). Sin la paridad, las de orden 3 dejan pasar la desintegración de dimensión 4 (R6761).
* El número de osciladores de un término de W nunca es negativo. Eso da cargas R de un solo signo, que prohíben términos a todo orden aunque los vevs las rompan (R6762, *symbolic*).
* `parity_light_higgs_31` no tiene arreglo dentro de su protección: como mucho 14 de sus 24 pares quedan con masa y F = 0 hasta grado 7 (R6764).
* **S20 (R6766, R7033):** 20 vevs, D = 0, sin ecuación F hasta 6 vevs. Con masas de tripletes hasta 8 vevs pasa las dos pruebas del protón, con un margen de 200 en la dimensión 6. No está terminado: cinco F de un término, de 7 a 9 vevs, y siguen sin masa un par d, cinco dobletes y el quark up.
* **Ese margen no es firme.** Al integrar hemos repetido la cuenta con masas hasta 9 vevs, 60 sorteos: QQQL sube unas 50 veces, la dimensión 5 pide 2·10⁷ GeV y solo pasa la dimensión 6 alrededor del 60 % de los sorteos. Eso explica también por qué los dos informes daban números distintos. S20 es un punto de partida, no una solución.

Informe: [`a2cubed-28-rsym.md`](../agents/opus-5.5-high/reports/a2cubed-28-rsym.md).

## 133. R6810 a R6817: las fuerzas del 28 a dos lazos

* Con todo el color por encima de 10¹⁶ GeV hay encaje exacto para 1/α_st de 9,57 a 10,35 (R6810). Pide supercompañeras de 2,5 a 21 TeV y un triplete débil de 3·10⁸ a 6·10⁹ GeV (R6811).
* **No es una predicción.** Son seis masas y 1/α_st para tres datos, y el 13 % de 1000 contenidos inventados encaja igual (R6812).
* Con y_t = 2^(1/6) g, las masas medidas del top y del Higgs ponen m_S entre 3·10⁸ y 4·10¹⁰ GeV (R6816; de 4·10⁷ a 2·10¹¹ con errores). Un solo código.
* **Corrige R6745.** Su programa ponía los escalares de un par a la masa de su fermión. Los de un par más ligero que m_S pesan alrededor de m_S. Con eso, el encaje con solo el sextete y el triplete débil ligeros acaba entre 3·10⁹ y 10¹⁰ GeV, (R6814). *La frase que seguía, «con v = 0,3 no hay ninguno desde 10⁹», usaba la unidad vieja y se retira: sección 146.* Un programa lineal aparte, a un lazo, da lo mismo.

Juntas, las secciones 131 y 133 dejan poco sitio: el protón pide unos 2·10¹⁰ en el vacío conocido y las fuerzas, sin más partículas ligeras que el sextete y el triplete, no pasan de 10¹⁰. *Con los pares L también ligeros y la unidad buena, sí llegan (sección 146).*

Informe: [`local-a2cubed-two-loops.md`](../agents/opus-5.5-high/reports/local-a2cubed-two-loops.md).

## 134. R6840 a R6845: modelos de la clase que protegen el protón a todo orden

**La pregunta** es si una simetría que los vevs conservan prohíbe udd, QQQL y uude. Entonces el intercambio de tripletes pesados tampoco los da: sus masas salen de los mismos vevs.

* **Al menos 25 de los otros 77 modelos** tienen un punto D = 0 así (R6840). **Con reserva:** las fases de la simetría dejan sitio a matrices de rango 3, pero los rangos calculados del informe están mal (abajo) y se están contando de nuevo. Solo el 51 tiene segundo programa. En doce caen los seis operadores de dimensión 4 y 5 (R6841). Orden 2 no basta nunca (R6845).
* **Contenido 51 (R6842).** 39 vevs exactos que dejan SU(3) × SU(2) × U(1)_Y y un Z₃ con fase exp[2πi(B + L − 2Y)/3]:

| Q | uᶜ | dᶜ | L | eᶜ | H_u | H_d | W |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 2 | 1 | 1 | 0 | 1 | 2 | 0 |

  (en tercios de vuelta). Cada par extra (11 e, 10 L, 5 d, 1 u, 2 tripletes débiles) pesa con seis vevs o menos, y una sola familia up es pesada a orden cúbico.
* **Precio:** L L H_u H_u suma 4/3 de vuelta y está prohibido. No hay masas de Majorana para los neutrinos ligeros. Los contenidos 16 y 18, con un Z₄, las permiten en dos familias (R6843).
* **Segundo programa para el 51 (R7070 a R7075).**
  * *Se sostiene:* la simetría es X = B + L − 2Y módulo 3, una transformación gauge finita sin anomalías (R7070). Prohíbe todo proceso con ΔB = ΔL = 1 a cualquier orden, también en dimensión 6 y por estados masivos (R7071, *symbolic* dada la simetría). Quedan operadores con ΔB = −ΔL y otros desde dimensión 6, frenados por v/m_S y un lazo; su ritmo no está calculado. El único cúbico da y_t = 2^(1/3) g (R7072).
  * *Falla:* los rangos up, down y leptón con seis vevs son (2, 0, 2), no (2, 3, 3) (R7073). `a2cubed_proton_thin.py` tomaba como H_d cualquier doblete sin masa y contaba ruido de redondeo. Con ocho vevs el bottom entra a orden 5 y el tau a orden 6, demasiado ligeros.
  * *Condición nueva:* hay al menos tres neutrinos derechos sin masa de Majorana. En este conjunto sus acoplos son de orden 1, 3 y 7, y harían falta unos 10⁻¹³ (R7075).
* **Abierto en el 51:** otro conjunto de vevs, F = 0, las fuerzas y μ, que aquí es de orden efectivo 9, unos 2·10⁹ GeV (R7074). No es un vacío.

Al integrar, el D = 0 y el Z₃ del 51 se han comprobado con un cálculo aparte sobre la lista de campos. El programa `a2cubed_proton_sym.py` no corría con la versión final de `a2cubed_rank_fields.py`; está arreglado (una línea). Con el arreglo, los contenidos 1, 22, 40, 28 y 51 dan los mismos recuentos a orden 2 y 3 que los datos guardados.

Informes: [`local-a2cubed-proton.md`](../agents/opus-5.5-high/reports/local-a2cubed-proton.md) y [`a2cubed-51-check.md`](../agents/opus-5.5-high/reports/a2cubed-51-check.md).

## 135. R6630 a R6633 y R6780 a R6783: Z₃ × Z₆ sobre N(E₆⁴), entera, y por qué cae el 2790

* **La clase completa** sin desplazamiento extra: 16 704 clases, 150 336 modelos. Con tres familias, niveles (2, 2, 10/3) e hipercarga fuera de los grupos ocultos hay **ocho espectros**, cuatro de ellos nuevos (R6630, R6631).
* **2790 (2, 0)** iba primero por filtros (R6632, R6633) y cae en las pruebas de vacío. Las cargas no pueden prohibir a todo orden el μ del H_u del top mientras pesan los seis pares de tripletes. Cada uno de los 480 emparejamientos tiene una identidad exacta, por ejemplo

      D₂ + d₅ = ½ (H_u + L₀) + ½ (H_u + L₃)

  El lado izquierdo tendría que ser ≤ 0 y el derecho > 0 (R6781, *numerical* porque la lista de cargas lo es).
* **A6 (1, 2)** tampoco puede con las tres paridades y matrices de rango 3 (R6783).
* **Puerta abierta:** un H_u ligero que sea mezcla. No está excluido.

Informes: [`z3xz6-search.md`](../agents/opus-5.5-high/reports/z3xz6-search.md) y [`z3xz6-2790.md`](../agents/opus-5.5-high/reports/z3xz6-2790.md).

## 136. R6800 a R6805 y R6854 a R6859: la regla de las fuerzas y el puesto del 28

**La regla (R6801, R6857, *symbolic* a un lazo).** Con niveles (2, 2, 10/3), sea c = 2 b₃ + 3 b₂ − 3 b_Y la aportación de cada par extra:

| d, L | u, e | Q | octete, sextete o triplete débil |
|---:|---:|---:|---:|
| 0 | −6 | +12 | +6 |

Si no hay ninguno de los de aportación positiva, **ni un vector extra ligero** con las cargas de e, u o (3, 2, 5/6), las fuerzas fallan por 2,7 o más. La condición del vector faltaba en la primera versión: un multiplete vectorial con masa cuenta −2 veces su par.

* Solo el 28 pasa las cinco pruebas fijadas, entre las 40 lecturas con el Modelo Estándar aparte (R6800). La alternativa es el 5, con 18 pares y dos masas elegidas (R6803, corregido en la sección 146).
* **Eso no prueba que nada lo mejore (R6805).** Con un SU(2) derecho roto a escala baja, varios modelos encajan con una sola masa elegida: 0:2:1, con 15 pares y un vector cerca de 2·10¹⁰ GeV (R6858). Son condiciones necesarias; en esos conjuntos no hay top ni Higgs protegido.
* El conjunto de 31 vevs de R6693 se confirma con código exacto aparte (R6854, R6856).

Informes: [`local-a2cubed-rank.md`](../agents/opus-5.5-high/reports/local-a2cubed-rank.md) y [`local-skeptic-3.md`](../agents/opus-5.5-high/reports/local-skeptic-3.md).

## 137. R6660 a R6666: la clase A₂³ por dentro

* Unos 3·10⁹ pares (h, s) en 15 casos con marco (2, 2, 10/3) fuera de SU(5) (R6660, R6662).
* Muestra de 762 660 modelos: 39 998 con tres familias. El tres no es preferido (R6663).
* **91 contenidos** con 18 pares extra o menos pasan los filtros de D = 0, top cúbico y grupo oculto (R6665). El mínimo es 11 pares: 5 d, 5 L, 1 e (R6664). Por la regla de la sección 136, ese necesita un vector extra ligero.

Informe: [`local-a2cubed-wide.md`](../agents/opus-5.5-high/reports/local-a2cubed-wide.md).

## 138. R6650 a R6655, R6880 a R6884 y R6930 a R6935: Z₂ × Z₆-II también da tres familias

* La clase de R6423 con el intercambio en reposo tiene 18 contenidos de tres familias en una muestra de 22 000 modelos (R6651). En nueve hay Q uᶜ H_u cúbico (R6652).
* Las familias impares solo aparecen cuando F/2 es raíz (489 de 489), y eso obliga a un par (3, 2, −5/6) (R6653, R6654).
* Un programa aparte confirma nueve contenidos (R6880, R6881). El 3 conserva siempre un SU(2) oculto puro (R6883) y sus fuerzas se ajustan, no se predicen (R6884). El siguiente es el 16.
* Son un buen ejemplo de que la regla cíclica de R6173 no se extiende: nivel 2, desplazamiento propio y ningún octete (R6655).

* **Regla más general (R6930, *numerical*, sin excepción en 26 701 lecturas nuevas).** Con N copias de una familia completa y k veces (0, −1, 1, −2, 1) en (Q, u, d, L, e), k es par y el par (3, 2, −5/6) obliga a k ≡ 0 mod 4. Con N impar, falta justo cuando k ≡ 2. Así que tres familias completas llevan siempre ese par en Z6-I, Z₂ × Z6-I y Z₂ × Z6-II. La condición buena es que el par exista, no que F/2 sea raíz.
* **Falla con dos generadores de orden 3 (R6935):** A6 y 76 de los 78 modelos A₂³ tienen tres familias y no lo llevan. Si se quiere evitar ese par, ahí hay que buscar.
* Z₂ × Z6-I con el intercambio en reposo da otros seis contenidos de tres familias, todos con el par (R6934). Las anomalías solas no pueden demostrar la regla (R6933).

Informes: [`local-z6ii-rest.md`](../agents/opus-5.5-high/reports/local-z6ii-rest.md) y [`local-z6ii-check.md`](../agents/opus-5.5-high/reports/local-z6ii-check.md); la regla, en [`local-odd-families.md`](../agents/opus-5.5-high/reports/local-odd-families.md).

## 139. Correcciones de esta tanda

* **Unidad de los vevs.** `a2cubed-flat` y `a2cubed-rank` pasan vevs a GeV con M_s = 5,27·10¹⁷ √(4π α_st) y no con 1/√α′. Sus masas salen de 2,4 a 2,7 veces pequeñas. Afecta a R6693 a R6695, R6745, R6800, R6803 a R6805, R6814 y R6884; los programas ya se han repetido (sección 146). El par d más ligero de `parity_light_higgs_31` está cerca de 1,2·10¹² GeV y no de 5·10¹¹. Órdenes, rangos, D = 0 y ventanas con masas libres no cambian.
* **R6744.** «De 2·10¹¹ a 2·10¹² GeV» era demasiado: tomaba la mayor entrada. Queda la afirmación sobre el coeficiente.
* **R6745.** Se retira el extremo de 3·10¹¹ GeV (sección 133).
* **R6520.** Los casos con marco son 15, no 17. La tabla guardada ya decía 15.
* **R6421.** Su ejemplo Z₂ × Z₆-II usaba un intercambio sin desplazamiento propio, con rango 22. El bueno es R6655.

## 140. R7098 a R7101: los 78 contenidos por la misma tabla

*Numerical*, un lazo, sin umbrales de cuerda. Se pide a cada contenido (a) que las tres fuerzas encajen a 0,5 en 1/α con m_S ≥ 1 TeV, con el suelo para el color que permite su simetría; (b) un Q uᶜ H_u cúbico que dé una sola familia pesada; (c) una Z₃ con W neutro que prohíba udd, QQQL y uude y admita D = 0.

| | pasan | | pasan |
|---|---:|---|---:|
| fuerzas | 50 | fuerzas y top | 27 |
| top | 43 | fuerzas y protón | 16 |
| protón (D = 0 en Cartan) | 18 | top y protón | 10 |

Nueve pasan los tres por separado. Al exigir el top **con las fases ligeras de la propia Z₃** y D = 0 con todos los generadores quedan **siete** (R7098); caen el 31 (su cúbico no usa los campos ligeros) y el 26 (sección 142).

| contenido | pares | Z₃ | singletes cargados sin masa | copias elegidas |
|---|---:|---|---:|---|
| 47 | 29 | trialidad bariónica | 0 | d, Q |
| 27 | 26 | trialidad bariónica | 0 o 9 | d, Q |
| 37 | 26 | B + L − 2Y | 3 en dos caracteres | d, Q |
| 51 | 29 | B + L − 2Y | 3 | dos d, triplete débil |
| 65 | 36 | trialidad bariónica | 9 | d, Q |
| 40 | 26 | trialidad bariónica | 9 | dos d, triplete débil |
| 55 | 30 | trialidad bariónica | 9 | d, Q |

* Las parejas de filtros no se excluyen (R7099). Los recuentos cuentan todavía el 26.
* **Con tripletes ligeros** encajan 56 de los 57 contenidos con Q, triplete débil, octete o sextete (R7100). **Con d y u por encima de 10¹⁶ GeV** bastan cuatro masas solo en 28, 46, 57, 60, 62 y 66 (R7101), y de ellos solo el 28 y el 66 tienen top cúbico. Eso explica el sitio del 28: con paridad sola hace falta el sextete.

Informe: [`a2cubed-filters.md`](../agents/opus-5.5-high/reports/a2cubed-filters.md), con la tabla completa.

## 141. R7103 y R7104: F = 0 contra la masa de los pares

* **El 47 sin imponer F** tiene rangos (3, 3, 3), órdenes up (0, 2, 2), down (0, 1, 6) y leptones (1, 3, 5), y μ de orden 4, unos 10¹⁶ GeV (R7103).
* **Al minimizar V** (W hasta grado 6, coeficientes al azar) sale V = 0 en 10 de 10 sorteos, con 15 a 22 pares sin masa hasta seis vevs (R7104). En el 37 quedan 16, 13 y 2; en el sorteo con dos, el H_u cúbico pesa.
* **La razón a la vista:** casi todos los cúbicos de W tienen los tres campos encendidos en el conjunto grande. F = 0 apaga uno de cada término y con él productos que daban masa.

**Tensión abierta.** H_u protegido a todo orden, Yukawas up de rango 3 y masa permitida para todos los pares no han salido juntos en ningún conjunto de B8CDD4279DA2 ni de 551D40AD725A (R7107). En el 47, con H_u protegido quedaron siempre tres pares o más sin masa; en el 18, el H_u protegido deja rango 1 a siete vevs. Todo son búsquedas, sin prueba de imposibilidad.

## 142. R7102, R7105 a R7107: D = 0 con todos los generadores, y cuatro contenidos de la búsqueda ancha

* Mirar D = 0 solo en Cartan, o con una componente por multiplete, falla en los dos sentidos. El 26 pasa Cartan y no se encuentra punto con todos los generadores; el 55 no salía y sí lo tiene, con dos componentes del mismo multiplete (R7102).
* **B8CDD4279DA2** (17 pares): 32 caracteres B + L − 2Y planos, siempre con tres N netos (R7105). Top cúbico 1,26 g y dos copias elegidas. No tiene vacío completo.
* **ADE85C047396** (17 pares): con tres familias iguales y μ permitido no se encuentra D = 0 que rompa todo el grupo extra (R7106). Una simetría que prohíba μ o que distinga familias no queda excluida.
* 551D40AD725A conserva el H_u protegido y dos copias, solo con paridad. 2AD64AE1B09D tiene ocho caracteres planos; proteger su H_u deja un U(1) en los sorteos hechos.

## 143. R7090 a R7097: los contenidos 16 y 18 caen

* **16, por las fuerzas (R7090, *symbolic* a un lazo).** Solo tiene pares d, L (peso 0) y e (−6) en la regla de R6801. Falla 2,7 o más. Lo demás iba bien: órdenes (0, 1, 6), (0, 2, 3), (1, 4, 5) y todos los pares con masa (R7095).
* **18, por el top (R7091).** El primer Q u H_u lleva dos vevs y Q d H_d es cúbico. Que el top salga más ligero es *heuristic*. Sus fuerzas encajan con tres masas elegidas y tripletes ligeros (R7096), y tiene trialidad bariónica plana (R7092).
* **La Z₄ de R6843 queda excluida (R7094, *symbolic* dadas las cargas).** Con L = (2, 3, 3), H_u = 3 y H_d = 1, ni los leptones cargados ni los neutrinos unen la primera con las otras dos.
* **Hexalidad:** no está disponible en ninguno de los dos a orden 6 con rango 3 (R7093).

Informe: [`a2cubed-16-18.md`](../agents/opus-5.5-high/reports/a2cubed-16-18.md).

## 144. R7076 a R7082: tres neutrinos obligados

**R7076 (*symbolic*, con hipótesis).** Para X = B + L − 2Y módulo 3, igual en las tres familias, con W neutro, Yukawas permitidos y lo demás con masa: por familia, Σq³ = 6·0 + 3·1 + 3·(−1) + 2·(−1) + 0 = −2. En tres familias, −6, y H_u y H_d se cancelan. La anomalía cúbica pide 0 módulo 9 (arXiv:1808.02881, arXiv:1808.00009), así que

    N(carga de L) − N(carga contraria) ≡ 3 (mod 9)

* Con 3 sobran tres N sin masa de Majorana, porque N N lleva carga 2X ≠ 0. Con −6 los neutrinos ligeros quedan sin masa: pasa en un conjunto del 16 (R7097).
* Green–Schwarz no lo evita si las cargas son enteras. Se cumple en todas las Z₃ con W neutro de los 34 contenidos con el Modelo Estándar como factor (R7077).
* **Tabla de simetrías (R7078).** De las iguales para las tres familias y con W neutro, solo la hexalidad prohíbe todos los operadores y deja Majorana. En los 34 no se encontró con todos los pares con masa (R7079). La trialidad bariónica sin singletes obligados está en 7, 18, 21, 27, 32 y 47 (R7080); deja QLd, LLe y LH_u.
* **Contenido 51, sin decidir (R7081).** En siete conjuntos planos el neutrino más pesado aparece a orden efectivo 3 a 6. Para 0,1 eV hacen falta 13, 18 o 24 con vevs de 0,1, 0,2 o 0,3. El programa entero acabó por tiempo. Un tope de seis vevs engaña: la masa aparece al integrar los campos pesados.
* Una masa de Dirac por el potencial de Kähler saldría bien con m₃/₂ ≈ 10⁵ GeV (R7082, *heuristic*), si W no da antes otra mayor.

Informe: [`a2cubed-51-neutrinos.md`](../agents/opus-5.5-high/reports/a2cubed-51-neutrinos.md).

## 145. R7000 a R7007: el 28 no rompe la supersimetría con una F de orden alto

* Con W completo a grado 7, V cae a cero en 12 de 12 sorteos (R7000). Un monomio solo no tiene mínimo dentro del politopo D = 0 salvo que D = 0 fije todos sus vevs (R7004, *symbolic*).
* **Vacío mejor (R7007):** en 9 de los 12 el final es F = D = 0 hasta grado 7, con el grupo del Modelo Estándar y la paridad, y los 27 pares con masa. μ de 8·10⁷ a 2·10¹⁰ GeV: el certificado que lo prohibía no vale con los vevs nuevos. Protón y familias, sin mirar.
* Sin ecuaciones F hasta grado 6 y con masas de seis vevs o menos siempre queda un taquión con carga (R7001, programa entero en coma flotante). Grado 9 o más, abierto; hace falta entre 9 y 17 para la m_S buscada (R7005, *heuristic*).
* Hay puntos con F = 0 a todo orden dadas las reglas (R7002), pero con 18 de 27 pares con masa como mucho.
* Dos reglas a mano: m²(Q) + m²(u) + m²(H_u) = 0 en la parte de los U(1) rotos (R7003), y V ∝ (Re S)^(−N), así que el dilatón huye más deprisa (R7006).

Informe: [`a2cubed-28-susybreak.md`](../agents/opus-5.5-high/reports/a2cubed-28-susybreak.md).

## 146. R6960 a R6963: la cuenta repetida con vevs en 1/√α′

El factor es 2,31 para todo acoplo (R6960). Sustituye números de las secciones 126, 133, 136 y 139.

| | unidad vieja | 1/√α′ |
|---|---:|---:|
| 28: fallo con un solo ε, mejor de tres conjuntos | 3,4 | 2,99 |
| 28: masas elegidas | 2 | 2 |
| 66: masas elegidas (mejor de 37 conjuntos) | 2 | **1** (fallo 0,37) |
| 5: masas elegidas (mejor de 142) | 2 (se publicó 3, con 24 conjuntos) | 2 |
| 28: menor v con masas ≤ v^k por la unidad, m_S = 10⁹ / 10¹⁰ / 10¹¹ / 10¹² | 0,32 / 0,35 / 0,45 / 0,62 | **0,21 / 0,24 / 0,29 / 0,41** |

* Con v = 0,3 el 28 encaja hasta m_S = 10¹¹ GeV a dos lazos (R6963). Es «se permite»: el sextete, el triplete y los L tienen que pesar mucho menos que v^k/√α′. Antes se decía que con v = 0,3 no había encaje.
* El 28 sigue siendo el único que pasa las cinco pruebas fijadas, pero no el que menos masas pide (R6805).
* Sin rehacer: la tabla de v de `a2cubed-28-challenge` y el fallo del contenido 3 de R6884.

Informe: [`local-units-rerun.md`](../agents/opus-5.5-high/reports/local-units-rerun.md).

## 147. Otras clases: 28:684, rango 18, Z₂ × Z₆-II y Z₃ × Z₆ con δ

* **28:684, en reserva (R6860 a R6864, *numerical*).** Su SU(5) es oculto. Ningún conjunto de vevs da a la vez masa a los pares, top cúbico y μ prohibido por las cargas, si el H_u es uno de los cuatro cúbicos (R6862); siempre se permite H_u L v^k con k ≤ 16. «Imposible» es la respuesta de un programa en coma flotante, sin certificado exacto. **El H_u mezcla queda abierto.**
* **Rango 12 y 10 (R6490, R6491):** todo δ de orden 2 es gauge, y las 38 clases halladas no dan tres familias fuera de SU(5).
* **Rango 18 (R6492 a R6495).** Quince de 224 lecturas llegan a SU(3) × SU(2) × U(1) con D = 0, con 22 a 41 pares. A un lazo fallan 3,59 con todo en M_s y piden dos tipos de par ligeros. Un segundo código confirma cinco (R6830, R6831). En las lecturas 5 y 12 el cúbico Q uᶜ H_u existe, y su uᶜ se conserva solo con una dirección de singletes apagada (R6832). F = 0, sin mirar.
* **Z₂ × Z₆-II (R6920 a R6927).** Los 18 espectros se confirman. El contenido 16 de esa clase, que no es el de A₂³, no es rival: proteger su H_u deja un U(1), otro par ligero o un SU(2) oculto (R6924 a R6926), y en 66 puntos no sale un top único exacto (R6927).
* **Z₃ × Z₆ con δ (R6910 a R6912), incompleta.** δ solo cambia la red invariante. Seis de 23 redes recorridas: nada por debajo de 54 pares. El espectro de 47 pares visto en la red 15, al 1 %, es una pista y no está registrado.

Informes: [`local-det192-28-684.md`](../agents/opus-5.5-high/reports/local-det192-28-684.md), [`local-rank12-order2.md`](../agents/opus-5.5-high/reports/local-rank12-order2.md), [`local-rank12-check.md`](../agents/opus-5.5-high/reports/local-rank12-check.md), [`local-z6ii-forces.md`](../agents/opus-5.5-high/reports/local-z6ii-forces.md) y [`local-z3xz6-delta.md`](../agents/opus-5.5-high/reports/local-z3xz6-delta.md).

## 148. Correcciones de esta tanda

* **R6694, R6695, R6803, R6804 y R6805** tienen texto nuevo (sección 146). De **R6814** se retira la última frase, la de v = 0,3. R6693, R6745 y R6800 cambian su aviso de unidades.
* **R6843:** esa Z₄ queda excluida (R7094). R6841 y R6842 remiten a R7076; R6842 lleva ya sus fuerzas a un lazo.
* **R6840 a R6844** conservan la reserva sobre los rangos de Yukawa: el recuento no ha terminado.
* **Claves repetidas** en `det192_36_1527_vev_28_684.json`, `det192_36_1527_vev_36_1527.json` y `det192_check_vevs.json`: dos campos sin torcer de planos distintos comparten (sector, copia, p). R6682, R6851 y R6853 se calcularon en memoria y no cambian; antes de usar esos ficheros hay que resolver D = 0 otra vez.
* En `a2cubed_proton_scan.jsonl`, los caracteres guardados de 1, 19, 25, 32, 36, 37, 42, 55, 65 y 68 están en otra base; los válidos, en `a2cubed_filters_rescan.jsonl`, con los mismos recuentos.

## 149. R7200 a R7208: las 169 entradas de A₂³ por los mismos filtros

*Nota del 26 de diciembre, cuarta entrada: la corrección de orientación (R7844) no cambia de clase a ninguna entrada; estas cuentas son definitivas (sección 225).*

Los 78 contenidos y los 91 de la búsqueda ancha suman 169 entradas y 157 contenidos distintos (doce parejas repiten firma). *Numerical, un lazo, sin umbrales, un código.*

| | entradas | distintos | copias elegidas |
|---|---:|---:|---|
| (a) Z₃ exacta que protege al protón, top cúbico, fuerzas y D = 0 | 17 | **17** | 11 con dos, 5 con tres, 1 con dos y un vector ligero |
| (b) solo paridad de materia, con lo demás igual (**provisional**) | 65 | **61** | 8 con dos, 25 con tres y un vector ligero, 32 con seis |

* **La fila (b) es provisional.** `a2cubed_51_neutrinos_scan.Case` orienta mal Q en el contenido 5 y en C1440B41A0A5, que tienen 2 y 8 paridades de materia donde la tabla dice ninguna (sección 166). Falta repetir la cuenta. Ninguno gana una Z₃ protectora: 157 y la fila (a) se mantienen.
* Por filtro: top cúbico, 123; Z₃ protectora con D = 0, 28; las dos en el mismo carácter, 18. Los (a) de la lista ancha llevan de 14 a 18 pares extra; los siete antiguos, de 26 a 36.
* **Regla del octete (R7202).** Con d y u por encima de 10¹⁶ GeV, cuatro copias elegidas o menos y sin vector ligero encajan 12 de 169, todos con octete o sextete. Contar bien los dos pesos cero del octete no cambia ningún total (R7203).
* **Techo.** Se encienden a la vez todos los campos invariantes: lo que no tiene masa ahí no la tiene en ningún vacío de ese carácter, hasta ese orden. El **65** deja al menos seis pares sin masa a seis vevs en sus 12 caracteres (R7204): cae. El 40 no tiene conjunto con F = 0 término a término y top (R7205) y andando lo pierde: apartado. El 55 sigue abierto.
* **BA989B046878** tiene F = 0 término a término hasta grado 6 y D = 0 con todos los generadores, con solo el Modelo Estándar y cuatro pares sin masa (R7206). La matriz up no pasa de rango 2 a seis vevs (R7207) y al down, al up y al charm les falta la masa. Apartado.
* **B565D9970A05** tiene un techo sin pares sin masa, pero en los siete caracteres andados quedan tres o más d ligeros (R7208). Abierto.

Informe: [`a2cubed-filters-91.md`](../agents/opus-5.5-high/reports/a2cubed-filters-91.md).

## 150. R7050 a R7056: el mejor vacío del contenido 28

* **R7050.** F = D = 0 hasta grado 8 de W en los 67 campos pares (V ≈ 10⁻³²), con masa para los pares d, e y L y el H_u del top ligero. De doce pruebas escritas antes pasa ocho, roza tres y falla las fuerzas por 6,3 en 1/α (límite 0,5). μ ≈ 8·10¹¹ GeV; bottom/top 0,59; el mayor vev es 0,40 y el tope fijado era 0,3.
* **No es estable (R7054, R7056).** Con grado 9 los vevs se mueven 0,07, vuelve a fallar el protón de dimensión 6 y las fuerzas fallan por 11 a 13. El primer término de W hecho solo con sus vevs tiene grado 9, uno más que el corte: es un vacío de la truncación. Los 23 campos a cero no están protegidos por ninguna simetría aparte de la paridad (R7055).
* **Cotas.** Ningún conjunto con una componente por doblete oculto da a la vez pares a cinco vevs, Yukawas de rango 3 a cuatro, μ ausente hasta siete, W ausente hasta grado 7, D = 0 y F resoluble a cinco (R7051, programa entero en coma flotante). Sumas mínimas de órdenes: e 14, d 24, e + d + L 59 (R7052). En el mejor caso imaginable, |v| = 0,3 y coeficientes 1, las fuerzas fallan por 0,55 con m_S = 10⁹ GeV (R7053, *heuristic*).
* **Método.** A grado 8 quedan unas 40 direcciones reales planas. Moverse por ellas resolviendo F = D = 0 en cada paso mejora mucho más que cambiar de conjunto. Antes de fiarse de un vacío así hay que mirar el grado del primer término de W de sus vevs.

Informe: [`a2cubed-28-joint.md`](../agents/opus-5.5-high/reports/a2cubed-28-joint.md).

## 151. R6980 a R6985: ningún contenido de los 78 tiene hexalidad

Con niveles (2, 2), tres familias iguales, μ permitido y W neutro, la hexalidad del protón es la única simetría discreta que prohíbe udd, QLd, LLe, L H_u, QQQL y uude y deja masas de Majorana, salvo grupos que la contengan (R6980, *symbolic*).

* En 76 contenidos fallan las cargas (R6982). En el 7 y el 18 las cargas existen y falla D = 0; en el 7 queda siempre B − L (R6983).
* W tiene orden 3 en el grupo de etiquetas de los 78, así que no hay Z₄ᴿ dentro de ese grupo (R6984, *symbolic*); fuera de él sí la hay en parte de los 78 (sección 169).
* Trialidad bariónica con D = 0 la tienen 13: 7, 18, 21, 22, 27, 32, 37, 40, 47, 51, 55, 65 y 68 (R6985; solo Cartan, condición necesaria).

El «no» vale si todos los pares extra pueden pesar. Informe: [`local-hexality.md`](../agents/opus-5.5-high/reports/local-hexality.md).

## 152. R6870 a R6875 y R6950 a R6956: contenidos 5, 51 y 27

| contenido | lo mejor hallado | por qué no basta | estado |
|---|---|---|---|
| **5** | 15 vevs, μ prohibido a todo orden y todos los pares con masa (R6870) | up de rango 1; ninguna simetría de orden 2 o 3 prohíbe QQQL y uude (R6874); 14 ecuaciones F con un solo término (R6875) | en reserva |
| **51** | 36 vevs, lo mismo, con B + L − 2Y exacta (R6952) | falta el tercer Yukawa up; las fuerzas piden cinco masas elegidas o más, además de ε (R6951) | apartado |
| **27** | 26 vevs, todos los pares con masa, Yukawas completos, μ desde orden 11 (R6953; ver la sección 164) | las fuerzas quieren ε de 0,35 a 0,5 y ahí μ ≥ 10¹³ GeV; con un solo ε, cinco masas o más (R6955) | vivo |

* En el 51, con todo el color extra por encima de 10¹⁶ GeV las fuerzas fallan por 2,3 o más se elija lo que se elija (R6950). En el 5 el fallo sin ajustar es 0,48 con supercompañeras de 10 TeV y 3,3 a 3,6 con la escala que pide el protón (R6873).
* En el 5, dos de sus H_u no admiten rango 3 con todas las masas (R6871); el 59.1, por cargas, sí (R6872).
* La trialidad bariónica da la misma carga a H_d y a los leptones. En el conjunto de 26 vevs del 27 eso pide supercompañeras pesadas o un alineamiento (R6956, *heuristic*).

Informes: [`local-a2cubed-5.md`](../agents/opus-5.5-high/reports/local-a2cubed-5.md) y [`local-a2cubed-51.md`](../agents/opus-5.5-high/reports/local-a2cubed-51.md).

## 153. R6990 a R6999 y R7130 a R7139: B8CDD4279DA2

* **Sin pedir F = 0 cabe todo (R6996):** B + L − 2Y exacta, los 17 pares con masa, rango 3 en las tres matrices, D = 0 con todos los generadores y μ ausente por debajo de once vevs.
* **Con F = 0 no (R6994):** pidiendo solo que ninguna ecuación tenga un término suelto, W hasta grado 8, masas hasta siete vevs (ocho para Q), Yukawas hasta siete y Higgses de una componente, el programa dice «imposible» (coma flotante). El obstáculo es el segundo par Q: ninguna masa hasta siete vevs, sí a ocho (R6993). Un Higgs mezcla solo queda excluido hasta orden 6.
* Dos clases de B + L − 2Y y la de trialidad dejan un par d sin masa en todo conjunto, hasta los órdenes mirados (R6992). μ prohibido a todo orden no convive con masas y rango 3 (R6995).
* **Neutrinos (R6998, R7139).** Solo masas de Dirac, y L H_u N aparece con un vev. Con ε = 0,13 harían falta unos 14.
* **Fuerzas.** Con una masa libre por tipo encajan para toda m_S de 10³ a 10¹² GeV (R7135), pero lo hace también el 88 % de mil contenidos inventados (R7138): no es una señal a favor. Con masas naturales hay que elegir cuatro cantidades y el límite era tres (R7136). Umbrales Δ/k: −7,799, −7,595 y −7,986 (R7133).
* **Grupo oculto:** SU(2)⁴ de nivel 1 (R7130). Con la Z₃ no queda condensado útil (R7131), y ni W₀ ni los instantones la rompen (R7132).
* **ADE85C047396** solo conserva simetrías R que separan una familia de leptones (R6991): apartado.
* Duda menor: los órdenes de masa de los pares d guardados en `protected_two_sets.json` no son los de la tabla del informe. Ningún título depende de ello.

Informes: [`local-protected-two.md`](../agents/opus-5.5-high/reports/local-protected-two.md) y [`local-b8-hidden.md`](../agents/opus-5.5-high/reports/local-b8-hidden.md).

## 154. R6970 a R6979: protón y fuerzas en la lista ancha, y el contenido 37

* **Fuerzas de los 91 (R6970):** 37 encajan con d y u ≥ 10¹⁶ GeV, 18 más solo con d o u ligeros, 21 solo con un vector ligero de tipo e y 15 nunca.
* **Protón (R6971):** de 32 contenidos recorridos, nueve tienen una simetría plana que prohíbe udd, QQQL y uude; seis encajan además las fuerzas. Hexalidad, ninguno (R6972). En 68A6F7787814, 1D979620E344, ADE85C047396 y 4EB7EC91AF36 siempre queda un par sin masa a seis vevs, y en 36ABA3070535 el H_u ligero no toca el top (R6973).
* **Contenido 37 (R6976; dejó de ser candidato, sección 160):** conjunto de 39 vevs con B + L − 2Y, D = 0, todos los pares con masa, H_u del top sin μ hasta seis vevs y Yukawas de rango (3, 3, 3) sin afinar. Órdenes: up 0, 1, 3; down 0, 1, 4; leptones 1, 4, 4. Faltan F = 0 y las fuerzas, que piden más de cuatro masas elegidas (R6979).
* **2AD64AE1B09D (R6974):** 31 vevs con μ prohibido a todo orden y todos los pares con masa, protegido por una simetría **R** de orden 3, que la masa del gravitino rompe. Pedir F = 0 lo hace imposible hasta seis vevs (R6977).
* **Regla (R6975, *numerical*):** en 27, 37, 51 y 7F5B675CA9CA, con W neutro, no caben a la vez masa para todos los pares a seis vevs y el H_u del top protegido a todo orden.

Informe: [`local-wide-proton.md`](../agents/opus-5.5-high/reports/local-wide-proton.md).

## 155. R6890 a R6898: 551D40AD725A

* Los 55 espectros que deja abiertos la regla de fuerzas son los publicados (R6890).
* **551D40AD725A** tiene conjuntos con el H_u del top protegido a todo orden, color con masa a cuatro vevs y dos masas elegidas (R6892). Ninguno de sus 15 resuelve F = 0 a grado 5 y su up tiene rango 1 (R6895).
* Su vacío andado sí es real hasta grado 6 (dos códigos, 597 términos de W iguales) y tiene rango 3 en las tres matrices, pero el H_u cúbico pesa, μ = 4·10¹³ GeV y el triplete más ligero 8·10¹³ GeV (R6896). Con grado 7 se mueve 0,30 y pierde el top (R6897). Apartado. Hay un segundo punto mejor en `a2cubed_filters_walks2.json`, sin resolver con el octete corregido.
* En 0D0A9B9832EE y CAE4CEBD2AE1 proteger el H_u deja el octete sin masa, con una componente por multiplete (R6894). B565D9970A05 es el único con QQQL y uude ausentes hasta cuatro vevs (R6893).

Informe: [`local-wide-tests.md`](../agents/opus-5.5-high/reports/local-wide-tests.md).

## 156. R7150 a R7154 y R7170 a R7175: la lista ancha con un segundo motor

* **Los 91 espectros se sostienen**, y los 25 de `wide-2`: cero estados distintos, N = 1, tres familias netas, niveles (2, 2, 10/3), cargas enteras a todo nivel y Green–Schwarz exacta (R7150, R7151, R7170, R7175). Las definiciones cumplen las condiciones de encolado en aritmética exacta (R7174).
* **D = 0.** Los puntos publicados de `a2cubed_wide.json` solo cumplen la parte de Cartan. Fallan en alguna raíz oculta 3 de 5 y 44 de 85 (R7153, R7171): 47 en total. El fichero lleva ahora la etiqueta «Cartan D = 0 only». Hay puntos exactos nuevos con todos los generadores en 90 de los 91 (R7154, R7172); en B47E8F2CB63C no se halló. **Prueban que D = 0 tiene solución; no son vacíos.**
* **Top.** La conservación del momento derecho quita acoplos Q u H_u publicados en 17 contenidos. Once se quedan sin H_u de rango 1 (R7173): de los 91, 80 conservan un top cúbico. Ninguno de los once está en (a) ni en (b).

`wide2.json` está en una rama sin integrar. Informes: [`local-wide-check.md`](../agents/opus-5.5-high/reports/local-wide-check.md) y [`local-wide-check-all.md`](../agents/opus-5.5-high/reports/local-wide-check-all.md).

## 157. El choque repetido, y un desacuerdo sin cerrar

**El choque.** (La sección 158 da el motivo; las 159 y 171, las excepciones sin F = 0.) En ningún contenido se han visto juntos, con F = D = 0, un H_u del top ligero por protección, tres familias con masa y masa alta para todos los pares extra. **No hay todavía ningún vacío bueno.** Varios casos son imposibles hasta un orden dado (R6975, R6994, R7051); no hay demostración general. Dos salidas, *conjecture*: que el Higgs ligero sea una mezcla de varios dobletes, que casi todos los programas dejan fuera, o aceptar un número ajustado para μ.

**Desacuerdo sobre las fuerzas.** R6891 deja fuera 7F5B675CA9CA, 1D979620E344, EE9FA312E5A0 y FC476E787E1E; R7200 los pasa. Con las mismas hipótesis los dos códigos dan el mismo fallo (2,52; 2,06; 0,58; 2,28). Una diferencia clara es el suelo de masa: R6891 pide d y u ≥ 10¹⁶ GeV y R7200 admite tripletes desde 2,5 TeV porque la Z₃ protege al protón. No es el vector ligero. 7F5B, 1D97 y FC476 encajan así solo hasta m_S ≈ 10⁶ GeV. Además, R6891 solo recorre supercompañeras de 1 a 10 TeV y R7200 admite cualquier m_S ≥ 1 TeV. **Resuelto en la sección 167**: solo cambia ese suelo.

**Correcciones a resultados anteriores.**

* **R6840 a R6844:** rangos recontados separando los dobletes por su carga (R6978). Todos los pares con masa y rango (3, 3, 3) hasta seis vevs en 16, 18, 22, 27, 32, 37 y 51; sin afinar μ, solo el 37. R6844 dice ahora (2, 2, 3). El conjunto de 39 vevs del 51 sigue en (2, 0, 2).
* **R6665 y R6666:** el top cúbico publicado no imponía el momento derecho, y su D = 0 es solo de Cartan. 07068F5DE5B3 se queda sin top.
* **R7007:** ese vacío del 28 tiene μ de 2 a 4·10¹¹ GeV al contar ocho vevs, y es de la truncación.
* **R7079, R7098, R7101, R7106 y R7107** remiten a la cuenta completa. **R6858** (una masa elegida) está corregida en la sección 159.

## 158. R7110 a R7115 y R7360 a R7367: por qué cuesta tanto un Higgs ligero

**Teorema** (*symbolic*, dos deducciones separadas, sin comprobar en Lean). Hipótesis: un solo axión universal con niveles (2, 2, 10/3), cargas enteras, matrices down y de leptones de rango 3, un par de Higgs ligero y todos los demás pares con masa. Entonces ninguna U(1) ni Z_N exacta prohíbe μ, tampoco con cargas distintas por familia.

La prueba es una suma sobre todos los campos cargados, con estos pesos:

| Q | u | d | L, H_u, H_d | e | octete | triplete débil | (3, 2, 5/6) |
|---|---|---|---|---|---|---|---|
| −1 | 0 | −1 | +1 | +1 | −8 | +2 | +3 |

* Los pesos salen de ½(A₂ + A₁ − (8/3)A₃): con niveles (2, 2, 10/3), Green–Schwarz obliga a que la suma de las cargas con esos pesos sea cero. Cada par con masa y cada matriz de Yukawa completa fija su trozo de la suma. Lo que sobra es H_u + H_d = 0, que es la carga de μ (R7110).
* Con una simetría R de fase w para W sale H_u + H_d = 4w, y μ queda prohibido si y solo si 3w ≠ 0 (R7360, R7361; búsqueda exhaustiva para N = 2 a 24, sin excepciones). El caso conocido es W → −W.
* **Las hipótesis hacen falta (R7362):** sin cargas enteras, con dos axiones, con down o leptones de rango 2, o con otro par ligero, hay contraejemplos. La matriz up no se usa.
* En los 169 contenidos de A₂³ la suma sale exacta en el grupo entero de etiquetas (R7111; segundo código en 27, R7364). Allí W tiene orden 3, así que ninguna simetría de cargas, sectores y momentos protege μ.

**Las tres salidas.**

1. **Cero holomorfo.** Un covector y, con y·v ≥ 0 en todos los vevs y > 0 en alguno. No es una simetría: usa el U(1) anómalo. Exige una cuenta de profundidades (cuánta carga tienen que aportar los vevs a cada masa):

       y·(H_u + H_d) = prof(leptones, pares L y e, triplete) − prof(down, pares d y Q) − 4 prof(octete)

   con +3 por cada par (3, 2, 5/6), signo contrario para los pares que se comen los vectores rotos, 3 y·(h_e − h_d) si H_d es mezcla (R7366) y −6 p_S si hay un sextete (R7025). Hay una variante sin covector: un **hueco**, vevs cuyos productos nunca suman la carga de μ. Con cargas 10 y 15 no se llega a 5 (R7363). No se conoce ninguno en un modelo de cuerdas.
2. **Un número afinado.** Se acepta μ y se cancela. En el 51, con todo lo demás completo, μ puede retrasarse hasta orden 11 (R7115): de 10⁹ a 10¹¹ GeV con vevs de 0,15 a 0,2 (*heuristic*), nunca 10³.
3. **Una simetría R geométrica con W → −W.** Las etiquetas no la dan; viene de un giro del toro derecho. **Corregido en la sección 169:** existe en parte de la clase. La prueba que decía que no (R7367) era errónea.

**Hasta dónde llega la primera salida** (*numerical*, covector exacto, D = 0 de Cartan). 51: 63 vevs, todos los pares y rangos (2, 3, 3); o (3, 3, 3) con dos tripletes débiles sin masa (R7113). 551D40AD725A: todos los pares y (2, 2, 3) (R7114). Es una búsqueda; que no haya conjunto completo queda abierto. La protección de 2AD64AE1B09D también es de este tipo: su simetría R solo prohíbe tres de los siete términos (R7365).

**Corregido antes de integrar.** El «orden 10» de 551D40AD725A usaba otro doblete como ligero; con el H_u del top da 7. La frase «ni una simetría R» vale para A₂³, no en general. La identidad entre pares d y Higgs del 2790 (R6781) no vale para todo emparejamiento en general.

Informes: [`local-mu-nogo.md`](../agents/opus-5.5-high/reports/local-mu-nogo.md) y [`local-mu-nogo-check.md`](../agents/opus-5.5-high/reports/local-mu-nogo-check.md).

## 159. R7120 a R7125 y R6900 a R6909: 0:2:1 junta las tres cosas una vez

* Los espectros y D = 0 se confirman con un segundo motor. SU(2)_R tiene nivel 1 en 847A0ABC2637 y 2 en 0:2:1 (R7120, R7121).
* **«Una sola masa elegida» era falso (corrige R6858).** 0:2:1 pide dos cantidades: v_R ≈ 3·10¹² GeV y vevs de 0,3 o más (R6901, R7123). D = 0 solo permite un tamaño común de 0,09, y ahí las fuerzas fallan por 1,2. El 39 % y el 27 % de mil contenidos inventados encajan igual (R7124).
* **847A0ABC2637 a 2·10⁶ GeV cae:** su SU(2)_R se hace fuerte cerca de 10⁹ GeV (R7122). Sus conjuntos publicados tienen desintegración del protón en dimensión 4 y ningún leptón cargado con masa (R6906). Sí tiene paridades de materia (R6907), sin conjunto completo hallado.
* **La combinación existe (R6904).** En 0:2:1, con cuatro vevs por término, un conjunto D plano tiene el H_u del top protegido a todo orden, up, down y leptones de rango 3 y todos los pares con masa. Uno de los pares d pesa solo por v_R.
* **El precio (R6905):** el d ligero es entonces un singlete de SU(2)_R que se une a u d y a Q L con orden uno. El protón se desintegra en dimensión 4. Además las fuerzas fallan por 0,6 y F = 0 no se cumple (R6908).
* Sin ese par a v_R es imposible con tres vevs por término (R6909, árbol agotado); con cuatro, abierto.

Informes: [`local-lr-check.md`](../agents/opus-5.5-high/reports/local-lr-check.md) y [`local-light-vector.md`](../agents/opus-5.5-high/reports/local-light-vector.md).

## 160. R7190 a R7196: el contenido 37 deja de ser candidato

* El conjunto de 39 vevs se sostiene con otro motor y otras reglas (R7190, R7191).
* **Los neutrinos no pueden pesar (R7192, *symbolic*).** Con esa Z₃ hay 39 singletes de carga 1 y 33 de carga 2. Una masa junta carga 1 con carga 2. Hay 39 + 3 = 42 estados (los tres neutrinos cuentan con los de carga 1) para 33 parejas: N neto = 33 − 39 = −6, y hace falta +3. Quedan 42 − 33 = nueve fermiones neutros sin masa a todo orden, los tres neutrinos entre ellos. Es contar cargas; no depende de coeficientes ni de F.
* La única clase con N neto +3 deja sin masa un par u, uno d y uno de dobletes hasta ocho vevs (R7193).
* F = 0 hasta grado 6 y masas a seis vevs se excluyen (R7194). Coincide con R6977, que cuenta los vevs aparte del campo de la ecuación: imposible con cinco (grado 6), posible con seis (grado 7).
* Seis vacíos andados dejan siempre un par d y uno de dobletes sin masa, y no aguantan un grado más (R7195). Las fuerzas fallan por unos 9 (R7196).

Informe: [`local-a2cubed-37.md`](../agents/opus-5.5-high/reports/local-a2cubed-37.md). **Regla:** en un modelo con B + L − 2Y, contar primero N neto.

## 161. R7210 a R7216: B8CDD4279DA2 cerrado

* Con F = D = 0 resuelto hasta grado 8 y el Higgs como mezcla, que era lo que R6994 dejaba abierto, hay dos familias de vacíos: en una quedan sin masa un par Q y un d; en la otra, 316 vacíos, un par L (R7210, R7211). *Un código; no hallado no es imposible.*
* Neutrinos de Dirac entre 170 eV y 49 GeV (R7212). Fuerzas a dos lazos: fallo de 0,9 a 3,1 (R7213).
* R7307 (exacto): masas y Yukawas hasta siete vevs con la condición de F son imposibles con seis pares de Higgs de una componente, pero caben con mezclas.
* **Aviso de método (R7215, R7228).** Un vacío aceptado con V < 10⁻²⁰ da masas falsas de tamaño √V. Se exige ahora V < 10⁻³⁰. Tres vacíos de R7211 se quedan en 10⁻²⁷ a 10⁻²⁶, y el de 551D40AD725A (R6896) se comprobó con 3·10⁻²²: están por encima de la norma nueva.
* Los vectores ocultos rotos con carga Z₃ se comen tantos N como N̄; hay que quitarlos antes de leer neutrinos (R7216, *symbolic*).

Informe: [`a2cubed-b8-walk.md`](../agents/opus-5.5-high/reports/a2cubed-b8-walk.md).

## 162. R7160 a R7166 y R7300 a R7308: el trío con trialidad bariónica

| | C14C91A0588D | 36ABA3070535 | 9096D4D703C8 |
|---|---|---|---|
| ¿todo a la vez, con el H_u del top? | imposible hasta orden 10 (R7300, exacto) | falta un par L hasta ocho vevs (R7162) | imposible hasta orden 8; a 10, en una clase de cuatro (R7301, R7302) |
| fallo a dos lazos, tres cantidades elegidas, m_S = 1 TeV | 3,7 | 3,7 | 2,2 |
| cantidades que harían falta | 5 | 5 | 4 |

* Los imposibles valen para cualquier mezcla de Higgs y no usan D = 0.
* **Dos conjuntos de 33 campos en 9096D4D703C8** cumplen las condiciones necesarias, pero dan números malos: tau 5·10⁻⁷ y 10⁻⁸, tripletes a 8·10⁻⁹ y 7·10⁻¹⁰, fuerzas a 3,4 y 3,8 (R7305, R7306). Con W cortada en grado 7 siempre queda una ecuación F con un solo término (R7304). μ aparece con diez vevs como mucho (R7303).
* Ningún grupo oculto puede condensar (R7160). Los umbrales mueven 0,2 como mucho (R7161). QLd y LLe están permitidos sin vevs (R7166).
* Los órdenes son los menores posibles. Un vacío con pares más ligeros no está excluido: en C14C91A0588D bastaría Q a orden 8 a 10 y un d a 12 a 14 (R7164).

Informes: [`local-alist-hidden.md`](../agents/opus-5.5-high/reports/local-alist-hidden.md) y [`local-triality-bounds.md`](../agents/opus-5.5-high/reports/local-triality-bounds.md).

## 163. R7220 a R7228: los ocho contenidos nuevos de la lista de 17

* **Techo hasta ocho vevs:** pasan C14C91A0588D (solo con B + L − 2Y), 7F5B675CA9CA y FC476E787E1E, este con siete u ocho vevs (R7220). Los otros cinco dejan algo sin masa (R7221).
* **C14C91A0588D** tiene vacíos con F = D = 0 a grado 7 y todos los pares con masa (R7222). Fallan las fuerzas por 6,3 a 9,1 y dan neutrinos de 10⁵ a 10⁷ eV (R7223). Al poner el grado 8 se mueven tanto como miden y pierden pares, 10 de 10 (R7224). Con su otra simetría, la trialidad, R7300 lo cierra hasta orden 10. Apartado por las dos razones; con B + L − 2Y no hay imposibilidad demostrada.
* **7F5B675CA9CA:** ningún punto con F = D = 0 (R7225, búsqueda). En reserva. **FC476E787E1E:** no se ha andado. Abierto.
* **Dos desacuerdos abiertos.** (a) En la clase de 48 campos de C14C91A0588D este techo da masa a un par L que `alist-hidden` echa en falta. El techo no impone las relaciones no abelianas ocultas; lo probable es que tenga razón `alist-hidden`, sin calcular. (b) `alist-hidden` rechaza D = 0 en clases de 38 y 40 campos que aquí tienen punto racional exacto (R7227); los puntos están guardados para sustituir y nadie lo ha hecho.
* La parte del programa que trata la trialidad no se ha ejecutado en ningún caso real. Un solo código.

Informe: [`a2cubed-alist-walk.md`](../agents/opus-5.5-high/reports/a2cubed-alist-walk.md).

## 164. R7340 a R7344: contenidos 47 y 27

* **47: ningún conjunto hasta orden 8** en sus 24 caracteres (R7340, enteros exactos). El segundo par Q pesa por primera vez a orden 9. Con Q hasta 10 y la condición de F tampoco (R7341). En reserva.
* **27: un conjunto pasa el criterio escrito** (R7343): 33 vevs, D = 0 completo, todos los pares, rango 3, H_u del top y μ ausente hasta orden 8.
* **Pero no puede dar F = 0 (R7344).** La condición fijada antes, «ninguna ecuación con un solo término», era demasiado débil. **La fuerte se añadió después de ver el conjunto**: si todos los términos encendidos de W pesan 1 con unos mismos pesos racionales, dW = 0 obliga a W = 0, y las dos cosas a la vez son imposibles con coeficientes genéricos (Bertini). En ningún conjunto del 27 salen juntas hasta grado 8. Queda abierto F = 0 con W ≠ 0 en otros conjuntos.
* Los conjuntos de 26 y 30 vevs ya publicados fallan hasta la condición débil (R7342).
* Un solo código. Las fuerzas piden ε ≈ 0,5 y μ pediría 0,02 (*heuristic*).

Informe: [`local-triality-old.md`](../agents/opus-5.5-high/reports/local-triality-old.md).

## 165. R7020 a R7025: el contenido 28 pierde la protección completa

* Con H_u del top protegido **por cargas** a todo orden no caben a la vez up y down de rango 3 y los nueve pares d (R7020; 30 programas, coma flotante, sin certificado exacto). Con seis vevs por término basta pedir una de las dos últimas (R7021). `parity_light_higgs_31` deja para siempre sin masa un quark up y uno down (R7022).
* **No cubre los huecos** (R7363) ni un H_u mezcla, que queda abierto: 126 bloques recorridos y siempre falta una cosa (R7023).
* μ sí puede retrasarse a ocho vevs con todo lo demás a cinco (R7024), pero esos conjuntos no cumplen F = 0. En el vacío ya resuelto a grado 6, μ ≈ 1,6·10¹⁰ GeV.
* La regla de profundidades necesita aquí −6 p_S (R7025).

Informe: [`a2cubed-28-cone.md`](../agents/opus-5.5-high/reports/a2cubed-28-cone.md).

## 166. R7140 a R7144: tampoco hay hexalidad en la lista ancha

Ninguno de los 91 contenidos ni de los 25 de `wide-2` la tiene (R7140, R7144; completo en orden 6). En C14C91A0588D, 2AD64AE1B09D y CAE4CEBD2AE1 existe en las cargas y los campos neutros dejan otro U(1) (R7141); en el primero, el número bariónico, y faltaría un neutro de carga ±3 (R7142). En B8CDD4279DA2 ningún H_u tendría la carga del top (R7143). Informe: [`local-wide-hexality.md`](../agents/opus-5.5-high/reports/local-wide-hexality.md).

## 167. Estado de la clase y correcciones de esta tanda

**Vacíos buenos: ninguno.** Lista de los 17:

| contenidos | estado |
|---|---|
| 27 | vivo, debilitado (sección 164) |
| 55, FC476E787E1E | abiertos |
| 47, 7F5B675CA9CA, 847A0ABC2637 | en reserva |
| 37, 40, 51, B8CDD4279DA2, C14C91A0588D, 9096D4D703C8, 36ABA3070535, EE9FA312E5A0, C4FEBEC13A70, 1D979620E344 | apartados |
| 65 | descartado |

Fuera de esa lista, el 28 y 0:2:1 siguen abiertos y debilitados.

**Correcciones.**
* **Sección 157, el choque.** «En ningún contenido se han visto juntos» sigue valiendo **con F = D = 0**. Sin F = 0, 0:2:1 los tiene juntos (R6904), con el protón inestable.
* **Sección 157, las fuerzas.** Desacuerdo resuelto: con el mismo suelo para d y u los dos programas coinciden (con 10¹⁶ GeV, 2,51; 2,06; 0,58 y 2,30; con 2,5 TeV, 0,00 en los cuatro). 7F5B675CA9CA, 1D979620E344, EE9FA312E5A0 y FC476E787E1E siguen en (a), y necesitan pares de color ligeros mientras el vacío conserve la Z₃. Los datos están en el issue #857 y en `local-wide2-filters`, sin integrar. Lo que aparta a EE9FA312E5A0 y 1D979620E344 es otra prueba, la del techo (R7221).
* **Sección 149.** El 61 de la fila (b) sigue siendo provisional hasta que acabe `local-other-torsions`.
* **R6976 y sección 154:** el 37 ya no es candidato. **R6858:** título corregido. **R6953 y R6844:** fallan la condición de F.
* `lr_check_engine.py` ya está integrado; `wide2.json` no. `local-wide-2` ha dado 39 modelos más del caso 13, sin segundo motor ni filtros: aquí no se usan.

**R7430 y R7431: marcador común.** Una tabla de 37 filas junta lo publicado de 32 contenidos; es una auditoría y no repite cálculos. Ninguno pasa las nueve pruebas del núcleo.
* **Cuánto vale cada prueba (R7430).** De mil contenidos inventados, encajan las fuerzas el 68 % con masas libres, el 32 % si d y u pesan más de 10¹⁶ GeV y el 1,5 % con masas naturales y dos cantidades elegidas. Con todos los tipos de par igual de probables: 98, 96 y 3,8 %. Que un contenido encaje con masas libres no dice casi nada de él.
* **En los 74 distintos de la primera muestra (R7431):** 40 tienen top cúbico, 14 una Z₃ exacta con N neto bueno, 67 paridad con D = 0. Solo «Modelo Estándar separado» y «fuerzas con color pesado» se estorban de forma clara (9 frente a 18,3 esperados).
* **Dos dudas que deja abiertas.** (a) Las cotas de F de 9096D4D703C8 usan la condición débil; lo que lo aparta es la cota de rangos y pares hasta orden 8. (b) «D = 0 con todos los generadores» no miraba los vectores con hipercarga: la Z₃ de EE9FA312E5A0 queda en duda en esa prueba; lo que lo aparta es un par L sin masa.
* El orden de los contenidos mide también cuánto se ha trabajado cada uno. No es un resultado. Informe: [`local-scoreboard.md`](../agents/opus-5.5-high/reports/local-scoreboard.md).

**En marcha, sin conclusiones aquí:** `local-zero-scan`, `local-plane-exchange`, `local-tuned-higgs`, `a2cubed-28-tuned`, `lr-protected`, `higher-couplings`, `local-other-torsions`, `local-parity-ceiling`, `local-wide2-filters`, `local-light-pairs`, `local-lean-fine`, `local-det192-filters`, `local-wide-20` y `local-wide2b`.

## 168. R7230 a R7234: los primeros coeficientes reales de las masas

Hasta aquí todo coeficiente de W por encima del orden cúbico era un número al azar. En el contenido 28 ya están calculados **los 563 cuárticos** que permiten las etiquetas (nivel árbol, punto racional, *numerical*, precisión 1,4·10⁻⁶).

* Los que no son cero valen ±Λ·2^(n/6), con Λ = 2,2353 y n entero de −9 a 1: tamaños de 0,79 a 2,51 (R7230). «De orden uno» era una buena apuesta. La forma es un ajuste, no una demostración.
* **151 de los 563 (27 %) son cero**, entre ellos los 30 de tipo Q Q d u (R7231). Lo que fallaba en los sorteos no era el tamaño, sino el patrón.
* Quintos: sin campos de giro, exactos, 176 ceros de 392; con dos, Monte Carlo al 1 %, 146 clases nulas de 534; los 1114 términos con cuatro están sin hacer (R7233). A órdenes 7 y 8 el método no da números utilizables.
* Normalización: W₄ = g_st² √α′ I/2π, fijada con el intercambio de bosones (R7232, *symbolic*).
* Puestos los ceros, y lo demás al azar: bottom ×0,6, strange ×0,25, τ/b ×1,4 a 1,6 e intercambio de tripletes ×1,2 (R7234). **Nada de lo excluido se salva.** Los vacíos guardados hay que resolverlos de nuevo; no está hecho.

**Un control falla en el contenido 2:** la identidad gauge de los cuárticos se viola en 8 de 1732 ecuaciones, todas con cuatro campos de giro. Los módulos son correctos y los signos relativos no; falta fijar una fase del campo de giro en imagen 0. En el 28 la misma prueba pasa a 5·10⁻¹⁶, salvo un signo común a sus 4 términos de esa clase. Un solo código.

Informe: [`higher-couplings.md`](../agents/opus-5.5-high/reports/higher-couplings.md).

## 169. R7380 a R7386 y R7500 a R7503: sí hay una simetría geométrica con W → −W

**Corrige la salida 3 de la sección 158.** La simetría existe. Es **media vuelta de un solo plano derecho** junto con el volteo de diagrama de un bloque A₂ izquierdo, no el intercambio de dos planos.

* **Criterio** (R7380, *symbolic*): un giro derecho da W → −W si y solo si tiene determinante −1 sobre L*/L, más una condición exacta sobre (h, s).
* **En los casos 5, 6, 12, 20 y 21 la tiene todo modelo por construcción** (R7381, *symbolic*), porque ese bloque A₂ se separa de la red. No actúa sobre ninguna carga gauge: por eso nadie la veía en las etiquetas U(1)ⁿ × Z_N.
* **Recuento** (R7382, enteros exactos; entre paréntesis, los que conservan el marco del Modelo Estándar): 51 (49) de los 78, 28 (23) de los 91, 14 (3) de los 25 y 17 (6) de los 70 de `wide-2`.
* En 50 modelos las fases sobre los campos cumplen las diez condiciones de anomalía y dejan invariantes 7315 acoplos cúbicos (R7383).

**Comprobada con otro código en el contenido 28** (R7500 a R7502). Se deduce en la red covariante de rango 34, sin las fórmulas de fase del primer programa: 0 violaciones en 1686 coeficientes, 138 de los 151 ceros cuárticos explicados y las mismas fases salvo un carácter de las etiquetas conocidas. Quedan 13 ceros sin explicar.

**R7367 queda refutado.** Su prueba de espejo deja 221 campos del 28 sin imagen donde la acción correcta deja 0 (R7503), y falla el control positivo en 16, 18 y 66 (R7386). Nada dependía de él.

**Aviso para todo lo anterior: faltaba una regla de selección.** Vale en cualquier vacío, aunque sus vevs rompan la simetría. Las tablas de términos de `a2cubed-28-joint` y `a2cubed-28-tuned`, y las de cualquier paseo en los casos 5, 6, 12, 20 y 21, permiten términos que son cero. Esos vacíos hay que rehacerlos (notas en R6725, R6740, R6764 a R6766, R7000, R7001, R7007, R7033, R7050 a R7052, R7054 a R7056). Los contenidos 27, 37 y 51, C14C91A0588D y B565D9970A05 no tienen esta simetría y no cambian. B8CDD4279DA2, el 5 y el 65 la tienen según la prueba de red, pero su acción sobre los campos está sin calcular (R7382).

**Correcciones de alcance.** R6760 y R6984 decían que no existe ninguna simetría R así en el 28 y en los 78. Vale solo dentro del grupo de etiquetas; los títulos lo dicen ahora.

Informes: [`local-plane-exchange.md`](../agents/opus-5.5-high/reports/local-plane-exchange.md) y [`a2cubed-28-z4r.md`](../agents/opus-5.5-high/reports/a2cubed-28-z4r.md).

## 170. R7384, R7385 y R7504 a R7507: qué hace esa simetría con el Higgs

**Donde sale bien, sobre el papel** (R7384). En E16B8B00F3E2 y en el contenido 10 un conjunto de vevs con D = 0 de Cartan exacto conserva la Z₄ᴿ del MSSM: μ, dimensión 4, QQQL y uude prohibidos, todos los pares con masa y rango 3 por reglas de selección. Falta mucho:

* **F = 0 no está resuelto** y el recuento genérico va en contra: 22 ecuaciones para 18 direcciones, y 37 para 31.
* Ninguno de los dos tiene un H_u cúbico de rango 1 (R6525, R7173): el top único tendría que venir de órdenes más altos.

En los demás modelos con la simetría por construcción, el mejor vacío deja QQQL y uude, o la dimensión 4 (R7385).

**En el contenido 28 no basta** (R7504, *numerical*; el árbol se recorre entero). Con cargas iguales para las tres Q y las tres u, toda combinación que da masa a los pares extra permite μ, a cualquier orden finito. La más cercana es de orden 4 y deja ligero un 5 + 5̄ de carga 0 (R7505). Su triplete de color rompe el límite del protón de dimensión 6. F = 0 a todo orden: 31 ecuaciones para 23 direcciones (R7506, *heuristic*). Hay vacíos hasta grado 10 con V < 10⁻³⁰, con más pares y dos familias down sin masa (R7507). Con W = 0, μ sería del tamaño del gravitino (*heuristic*) y nada fija el dilatón.

**Esta vía del 28 queda apartada**, en lo buscado: volteos de un bloque y un plano.

## 171. R7370 a R7374: masas y Higgs ligero caben juntos; el obstáculo es el equilibrio

En **72 de los 205 contenidos con top cúbico** (11 de los 78, 34 de los 91, 27 de `wide-2`) hay un conjunto de vevs con el H_u del top sin μ a ningún orden, tres matrices de rango 3, término de masa para todos los pares y D = 0 para todos los generadores ocultos (R7370; certificados exactos, un código). 70 siguen completos con todas las reglas del motor (R7371).

**Corrige las secciones 157 y 159:** 0:2:1 ya no es la única excepción sin F = 0. El choque de las tres cosas no está en las cargas.

**Ninguno es candidato** (R7372): los 72 tienen al menos una ecuación F con un solo término, y 69 permiten udd, QLd o LLe con 0 o 1 vevs. La búsqueda no pedía ni F = 0 ni el protón. Por eso no contradice los techos de R7221 y R7300, que sí conservan una simetría.

Lo que falta en los incompletos es casi siempre la matriz up (119 de 136, R7374). La regla numérica probada a ciegas acertó 30 de 69: no sirve. «No encontrado en 60 s» no es «imposible».

Informe: [`local-zero-scan.md`](../agents/opus-5.5-high/reports/local-zero-scan.md).

## 172. R7026 a R7029 y R7250 a R7255: el 28 y B565D9970A05 fallan en espejo

| | contenido 28, un número elegido | B565D9970A05 |
|---|---|---|
| vacíos con V < 10⁻³⁰ | 32 sorteos, hasta grado 9 | 5, a grado 8 |
| pares extra con masa | todos en las 3 ramas buenas | todos en 2 de 5 |
| top | sí, en esas 3 ramas | **no**: Yukawa ≤ 0,002 |
| fuerzas, fallo en 1/α (límite 0,5) | **13 a 17** | 1,3 a 5,5; 0,09 a 0,15 con dos masas elegidas (4 de 5) |

**Contenido 28.** Hay ramas que convergen al subir el grado de W: de 8 a 9 se mueven 0,023 de mediana y 0,0007 las mejores (R7026). El H_u ligero deja de ser el del top en la mayoría (R7027). En las tres ramas que lo conservan μ sale sola en 6·10⁶ a 5·10⁷ GeV, y las fuerzas fallan aun eligiendo cuatro masas, por 2,6 a 3,7 (R7028, R7029). *Apartado* con un número elegido; no se pasearon las direcciones planas. **Coeficientes al azar y sin la regla de la sección 169: por rehacer.**

**B565D9970A05.** Pasan el techo 25 de 35 clases (R7250), y en ninguna está protegido el Higgs (R7251). R7208 decía «siempre tres o más d ligeros»; era cierto en sus siete paseos y no en general (R7252, título corregido). El top falla porque su Q se empareja con el Q̄ extra, o porque el H_u ligero es otro (R7253, medido en cinco vacíos, no demostrado). Un número ajustado no lo arregla (R7255). **La condición F fuerte de R7344 tampoco es suficiente** (R7254). *Abierto*, más débil; andadas 2 de 25 clases.

Informes: [`a2cubed-28-tuned.md`](../agents/opus-5.5-high/reports/a2cubed-28-tuned.md) y [`b565-walk.md`](../agents/opus-5.5-high/reports/b565-walk.md).

## 173. R7320 a R7328: un solo Higgs ajustado

* **Cuánto cuesta** (R7320, *symbolic*): una condición con B + L − 2Y o paridad; **cuatro** con trialidad bariónica, porque H_d y los tres L tienen la misma carga. En el conjunto publicado del 27 hacen falta tres entradas (R7324).
* **No reabre ningún contenido cerrado.** B8CDD4279DA2 sigue con un par sin masa en sus 12 vacíos (R7322) y 51, 7F5B675CA9CA y EE9FA312E5A0 no pasan fuerzas ni neutrinos (R7325, búsquedas cortas). El 37 también falla (R7327).
* **551D40AD725A** (R7326): un segundo punto, resuelto otra vez a V = 10⁻³², tiene μ ≈ 10¹¹ GeV sin ajustar y pasa masas y Yukawas en el 17 % de los sorteos. Pide dos masas elegidas, su paridad no prohíbe QQQL, y solo llega a grado 6. El primer punto perdió el top a grado 7.
* **La prueba de las fuerzas con una sola masa elegida no distingue:** no la pasa nada, real o inventado (R7328).

Informe: [`local-tuned-higgs.md`](../agents/opus-5.5-high/reports/local-tuned-higgs.md).

## 174. R7240 a R7246: una fuerza derecha que se rompe tarde, con el protón protegido

De 306 contenidos, 199 admiten los dos pasos de ruptura, y en 35 una Z₃ que protege del todo al protón sobrevive a ambos, todos con nivel 1 (R7240). Hasta seis vevs solo quedan dos (R7241):

* **C14C91A0588D, B + L − 2Y, N neto +3.** Con 44 campos invariantes el programa entero encuentra conjuntos (R7242), pero ninguno de los 194 puntos resueltos da masa a todos los pares (R7243). W es cuasihomogéneo hasta grado 8, así que W = 0 donde F = 0 (R7244, *symbolic*). De ahí a «no hay vacío» el paso es *heuristic*. Con 35 invariantes está sin pasear.
* **7F5B675CA9CA, N neto +12.** Sin pasear; sobran nueve neutros ligeros.

Fuerzas a un lazo: 1,22 y 0,92 en C14C91A0588D, 1,61 en 7F5B675CA9CA con órdenes naturales; 8,5 en los vacíos resueltos (R7245). Con B + L − 2Y los neutrinos son de Dirac (R7246, *symbolic*).

**Cómo casa con la sección 162.** R7300 aparta C14C91A0588D **con la trialidad bariónica**. Con B + L − 2Y el contenido sigue abierto, sin vacío encontrado.

Informe: [`lr-protected.md`](../agents/opus-5.5-high/reports/lr-protected.md).

## 175. R6940 a R6948 y R7310 a R7316: 290 modelos nuevos

**Búsqueda.** Los automorfismos de bloques reducen el trabajo (R6940, argumento a mano): el caso 13 baja a 4 222 557 clases y se recorre entero; el 20 tiene 7 476 379 y está sin recorrer; del 17 se ha visto un 0,4 % (R6941, R6942, R6944). Pasan los filtros **109 + 181 = 290 modelos nuevos**. Los mejores son **E7640B694C90 y FB6C0481D80E** (R6943): Modelo Estándar como factor aparte, 13 pares extra y ninguna masa elegida según la cota. Límites: D = 0 solo de Cartan, sin F, sin protón, y casi todos sin segundo motor. Las etiquetas de contenido fino de la búsqueda ancha contaban de más (R6946).

**Los 25 primeros, por los filtros de siempre** (R7310): 3 con Z₃ exacta, 19 con paridad de materia y 3 fuera.

* **E62FC0CF2572** (R7311): Z₃ de B + L − 2Y con N neto +3 y **12 pares extra**, el menor número entre los que tienen una Z₃ exacta para el protón (hay dos con 11 en la lista ancha, apartados por otra razón). En la cota conjunta pasa en 18 de 36 caracteres (R7313). Es el mejor situado sobre el papel; le faltan un segundo código y un conjunto con D = 0 y F fuerte.
* F7127FEAD9A5 cae en todos sus caracteres. **5FFD60EB0115 está en disputa:** aquí pasa, y un estudio parado y sin comprobar dice que cae.
* 0EF54B38C4FD y F73D172E8E3C pasan con paridad sola y 13 pares.
* **F496932F3E68** admite una carrera de dos condensados, SU(2) contra SU(3), compatible con la paridad y con D = 0 de Cartan en 4 de 12 paridades (R7315; los números son *heuristic*). Nueve de los 13 no admiten ninguna (R7314).
* La paridad sola no prohíbe el intercambio de tripletes en ninguno de los diez con dos masas elegidas (R7316).

Informes: [`local-wide-2.md`](../agents/opus-5.5-high/reports/local-wide-2.md) y [`local-wide2-filters.md`](../agents/opus-5.5-high/reports/local-wide2-filters.md).

## 176. Estado y correcciones de esta tanda

**Vacíos buenos: ninguno.**

| estado | contenidos |
|---|---|
| vivo, debilitado | 27 |
| mejor situado sobre el papel, sin vacío | E62FC0CF2572 |
| abiertos | 28 (coeficientes reales y regla nueva por aplicar), 55, 0:2:1, FC476E787E1E, B565D9970A05, C14C91A0588D con B + L − 2Y, 7F5B675CA9CA con N neto +12, E16B8B00F3E2 y 10 con la Z₄ᴿ, E7640B694C90, FB6C0481D80E |
| en disputa | 5FFD60EB0115 |
| apartados ahora | la vía del número ajustado y la de la Z₄ᴿ en el 28; F7127FEAD9A5 |

**Correcciones:** R7367 refutado; títulos de R6740, R6760, R6984 y R7208; avisos en R6660, R6663, R6725, R6761, R6764 a R6766, R6893, R6897, R6904, R6975, R7000, R7001, R7007, R7020, R7024, R7033, R7050 a R7052, R7054 a R7056, R7078, R7111, R7175, R7210, R7221, R7223, R7225, R7300, R7343, R7344 y R7361.

**En marcha o parado, sin conclusiones aquí:** `hidden-condense`, `local-light-pairs`, `local-parity-ceiling`, `local-lean-fine`, `local-other-torsions`, `local-det192-filters`, `local-wide2b`, `local-wide-20` y la segunda parte de `local-mu-nogo`.

## 177. R7524 y R7530 a R7534: el corte V < 10⁻³⁰ no certificaba un vacío

**Aviso de método, y afecta a lo publicado.** V suma los cuadrados de las ecuaciones F y D. Una ecuación hecha solo de términos de tamaño 10⁻¹⁶ no se ve en V, tenga o no solución. Con números de doble precisión (16 cifras), un punto con V < 10⁻³⁰ puede ser un *casi cero*: al resolverlo con 34 cifras se apagan vevs pequeños y aparecen pares sin masa.

* **Dónde se vio** (R7524, *numerical*, un código): en 551D40AD725A, 14 de los 28 vacíos andados que convergen con 34 cifras ganan pares sin masa. Tres de la clase 17 parecían tener masa para todo y ser estables de grado 8 a 11.
* **La norma desde hoy:** V < 10⁻⁵⁰ en precisión cuádruple, cada ecuación dividida por el tamaño de sus propios términos (residuo relativo < 10⁻¹⁵), las cargas de los términos D rehechas con enteros, y recuento de los generadores sin romper. Programas: `fine` y `sharp` de `su3_551d_walk.py`, y `vacua_recheck.py`. R7215 (masas falsas de tamaño √V) queda corto y lleva nota.

**Qué enunciados publicados cambian** (R7530 a R7534; *numerical*, un código, con los coeficientes al azar de cada trabajo original). «Cae» quiere decir «no se encontró un cero a menos de 0,05», no «no existe».

| registro | decía | ahora |
|---|---|---|
| R7050 (28, mejor vacío de grado 8) | pares d, e y L con masa, H_u del top, rango 3, fuerzas a 6,3 | **no cambia**: cero verdadero de su W, V = 3·10⁻⁶⁹ (R7531). Sextete y triplete débil sin masa, como antes |
| R7026 (28, de grado 8 a 9) | las mejores ramas se mueven 0,0007 | **cambia**: era la distancia entre casi ceros; los ceros verdaderos de las ramas 8 y 13 están a 0,03. Título corregido |
| R7027 (28, H_u del top) | 20 de 20 a grado 7; 8 de 20 a grado 8; 5 de 19 a grado 9 | grado 7 **no cambia**; grados 8 y 9 **cambian**: 9 de 20 y 3 de 18. Con el top y los 25 pares a la vez: 2 de 20 y 1 de 18. Título corregido |
| R7028 (28, ramas 4, 8 y 13) | tres ramas conservan el H_u del top a grado 9, con los 25 pares con masa | **cambia**: solo la 13 lo conserva, con rangos (3, 2, 1). En la 4 y la 8 quedan sin masa un e, un L y el sextete. Título corregido; R7029 lleva nota |
| R7252 (B565D9970A05) | 2 de 5 vacíos con todos los pares con masa | **cambia: 1 de 5** (clase 23, semilla 1), y su H_u ligero no es el del top (R7533). Título corregido |
| R7253 (B565D9970A05) | up de tamaño y rango bajos en los cinco | se mantiene; el rango up baja a 0 en tres |
| R7222 (C14C91A0588D, grado 7) | todos los generadores ocultos rotos y todos los pares con masa | **cambia la primera mitad**: pares, rangos (3, 3, 3) y H_u del top siguen, pero en los cinco queda **un generador oculto sin romper**, es decir, un bosón gauge sin masa de más (R7532). Título corregido |
| R7224 (C14C91A0588D, grado 8, semilla 2) | un d y un e sin masa | dos d, tres e y un L |
| R7211 (B8CDD4279DA2, 316 puntos) | 316 vacíos, siempre un L sin masa, el segundo Q con masa | de 20 afinados **ninguno aguanta**: 14 cambian y 6 caen; «siempre un L» se mantiene en la muestra. La cifra 316 no es un recuento de ceros (R7534). Título corregido |
| R7210 (B8CDD4279DA2, vacíos andados) | queda sin masa un Q y un d, o un L | **no cambia**: 12 de 16 aguantan y los otros 4 cumplen la misma regla |
| R7326 (551D40AD725A, grado 6) | V = 10⁻³², pares y Yukawas | **no cambia**: V = 10⁻⁶⁸ |

En total, del contenido 28 aguantan 37 de 95 puntos, cambian 53 y caen 5. **Los vacíos de grado 7 aguantan todos; los de grado 8 y 9, en su mayoría no.**

Informes: [`551d-su3.md`](../agents/opus-5.5-high/reports/551d-su3.md) y [`vacua-recheck.md`](../agents/opus-5.5-high/reports/vacua-recheck.md).

## 178. R7535 a R7537: el contenido 28 con los acoplos exactos, apartado

Era lo primero pendiente de la sección 176. Se resolvió otra vez con los 24 cúbicos y los 38 cuárticos de W exactos, 18 de los 27 quintos con su valor (7 prohibidos, 2 al azar), el resto al azar desde grado 6, y la regla W → −W en W, masas y Yukawas. Esa regla prohíbe 1 570 de los 8 260 términos de W hasta grado 9. *Numerical, un código, cinco sorteos.*

* **Hay ceros verdaderos hasta grado 9** en los cinco sorteos, con rango 11 y ningún generador oculto sin romper (R7535).
* **Ninguno de los encontrados sirve** (R7536). A grado 8 y 9 el sextete de color queda sin masa en 67 de 67, y ninguno tiene a la vez los 25 pares, rango 3 y el H_u del top.

| ceros verdaderos guardados | grado 7 | grado 8 | grado 9 |
|---|---:|---:|---:|
| total, cinco sorteos | 81 | 35 | 32 |
| d, e y L con masa | 13 | 9 | 4 |
| sextete con masa | 5 | 0 | 0 |
| rango (3, 3, 3) | 17 | 6 | 0 |
| H_u del top | 20 | 4 | 2 |
| los 25 pares, top y rango 3 | 0 | 0 | 0 |

* **Dos choques.** La masa del H_u del top tiene un término exacto con un solo vev, 121 × (76, 78) × (107, 106), así que esos dos campos tienen que valer cero a primer orden (R7537). Y en la mayoría de los ceros los vevs intercambiados por la media vuelta salen iguales, con lo que los términos del sextete se cancelan de dos en dos: *observado, no demostrado*.
* **Los vacíos viejos del 28 son de una W al azar.** El punto de R7050 da V = 10⁻² con la W exacta. Sirve de referencia, no de candidato.
* El que más cerca queda es de grado 7: rangos (3, 3, 3), H_u del top 0,99, sextete y triplete débil con masa. Le falta un par d y las fuerzas fallan por 19,6.

**Veredicto, con criterios escritos antes: apartado.** No es una imposibilidad: la búsqueda es corta (184 conjuntos a grado 7 y 132 a grado 9) y los coeficientes son al azar desde grado 6.

**Aviso sobre un fichero.** Las fases «half turn» de `data/a2cubed_28_z4r.json` son las de la base diagonal. Para ligar términos entre campos hay que usar `data/vacua_recheck_28_rules.json`. R7500 a R7507 usaron las buenas y no cambian.

## 179. R7510 a R7516: B565D9970A05 tiene vacíos con el top y todos los pares pesados, hasta grado 8

**Primer equilibrio de la clase con las dos cosas a la vez** (R7514, *numerical*, un código, búsqueda). Clase 18, dos sorteos de los términos de grado 5 o más: F = D = 0 hasta grado 8 con V = 10⁻⁶⁰ y 4·10⁻⁶⁰, resuelto ecuación por ecuación. Yukawa del top 0,79, con el H_u ligero igual al del top (peso 1,00). Todos los pares Q, d, e y L, el octete y el triplete débil con masa. Rotos los 14 U(1) y los 24 generadores ocultos.

| qué falla | vacío 18/1 | vacío 18/2 |
|---|---|---|
| fuerzas, fallo en 1/α (límite 0,5) | 3,0 | 3,3 |
| protón por dimensión 6 | 10¹⁸ veces el límite | 10³ veces |
| quark up | up/top 5·10⁻¹⁴ | sin masa |
| grado 9 | no se conserva | no se conserva |
| puntos de doce | 8 pasan, 1 roza, 3 fallan | 6 pasan, 1 roza, 5 fallan |

* **Grado 9** (R7515): con los términos de grado 9 al azar no aparece ningún cero exacto cerca. Un paseo directo a grado 9 conserva el top y deja un d sin masa. Que el grado 9 quite siempre alguna masa es una *conjecture*.
* **Por qué fallaba el top antes** (R7511): en las clases 0 a 20 el Q del top no tiene término de masa hasta seis vevs; en las 21 a 30 lo tiene con un solo vev, y las dos andadas antes (23 y 24) eran de estas.
* **La regla W → −W no se aplica a este modelo** (R7510, prueba exacta de red). La sección 169 ya lo decía; sus listas de términos y el techo de R7250 quedan como estaban.
* **Acoplos exactos** (R7513): cúbicos y 520 de los 556 cuárticos; 27 nulos, ninguno en W. Los otros 36 y todo desde grado 5, al azar.
* Prueba entera por clase (R7512): solo cae la clase 15. Quedan 18 de 24 clases sin andar.

**La condición F fuerte no es una cota** (R7516). En el vacío 18/1 hay 1 524 términos de W encendidos con peso común. Se agrupan en 29 combinaciones de multipletes ocultos y cada grupo se cancela por separado, a 10⁻¹⁵ relativo. El argumento «coeficientes genéricos, luego todo término de W apagado» no ve estas soluciones: los coeficientes no son genéricos, porque la simetría oculta no abeliana los relaciona. **Llevan aviso los registros que se apoyan en ese argumento:** R7254, R7301 y R7302 (9096D4D703C8), R7341 a R7344 (47 y 27), R7372 (los 72 conjuntos de `zero-scan`) y R7506. Hay que rehacerlos con W escrito en invariantes del grupo oculto. No está hecho, y hasta entonces esos veredictos pesan menos.

**Estado: abierto.** Informe: [`b565-top-rule.md`](../agents/opus-5.5-high/reports/b565-top-rule.md).

## 180. R7450 a R7458 y R7540 a R7547: E62FC0CF2572, con dos códigos

Es el contenido que la sección 175 dejaba «mejor situado sobre el papel». Ahora tiene puntos resueltos, por dos programas que no comparten ni espectro ni reglas (`local-e62f-set` y `e62f-check`).

| afirmación | primer código | segundo código |
|---|---|---|
| espectro, 58 campos invariantes bajo la Z₃, 14 cargas rotas | sí | **de acuerdo**, estado a estado (256 campos) |
| W → −W en este contenido (R7455) | sí, y quita 162, 144 y 94 términos de matriz | la simetría está en la red; no recontó los términos |
| F = D = 0 con W cortado en grado 8, 37 vevs (R7451, R7541) | dos sorteos, V < 10⁻¹³⁰ | **de acuerdo**: cinco de cinco, V ≤ 10⁻¹⁶⁴ |
| sin μ hasta 8 vevs | sí | **de acuerdo** |
| todos los pares con masa y rangos 3 (R7450, R7451) | sí, contando hasta 8 vevs | **en desacuerdo en la conclusión** (R7542): esos términos son de W de grado 9 y 10, donde el punto ya no cumple F = 0. Contando hasta 6 vevs quedan sin masa dos pares d y uno e, y up tiene rango 2 |
| los 37 vevs no llegan a grado 9 (R7452, R7457, R7543) | sí, *symbolic* | **de acuerdo**, y tampoco a grado 10 |
| otro conjunto podría llegar | no buscado | **hecho** (R7544): 46 vevs a grado 9 (5 de 5) y 45 a grado 10 (4 de 5) |

**Se guardan las dos cuentas de masas.** La del segundo código tiene una prueba a favor: el par de dobletes que se come la rotura del SU(3) débil tiene que quedar sin masa. Con 6 vevs lo está; con 8 adquiere una masa falsa de 5·10⁻⁴ a 6·10⁻². Que las masas pequeñas del primer código midan el incumplimiento de F = 0 es *heuristic*.

**Qué tiene y qué le falla** (*numerical* salvo donde se dice):

* **Equilibrio hasta grado 10**, con solo la Z₃ sin romper y ningún grupo oculto. Los vevs valen 1,2 a 1,4 en unidades de cuerda: **la serie no está controlada**. Con W cortado en grado 6 no hay conjunto en ninguna clase (R7453).
* **Protón prohibido exactamente** (R7545, *symbolic*): la Z₃ es −(B + L) módulo 3, salvo hipercarga. Prohíbe las dimensiones 4, 5 y 6 a campos del Modelo Estándar. Permite uddNN, sin ritmo calculado. No prohíbe μ.
* **Pares sin masa:** dos pares d en los tres grados (R7542). En los puntos de grado 9 y 10 cinco contracciones del grupo oculto se anulan por separado, y con ellas entradas enteras de la matriz d.
* **Top:** y_t/g ≤ 0,08 a grado 9. Un vacío de grado 10 tiene y_t/g = 1,26 con el H_u ligero del top y sin μ, pero deja dos d y un e sin masa y el up sin masa (R7547, un sorteo).
* **Fuerzas:** faltan 5 o más en 1/α a dos lazos (R7546). **Neutrinos:** solo de Dirac, con acoplos de 0,03 a 0,14 donde haría falta 10⁻¹³.
* **Sin monomios encendidos no hay conjunto** en la clase de 58 (R7456, árbol completo de 303 837 nudos). No cubre los que se cancelan dentro de un invariante oculto, que son justo los de R7544. Las clases de 54 y 50 no tienen conjunto hasta grado 8 (R7454, un código).

**Estado: abierto.** Gana en el protón y pierde en fuerzas, pares d y neutrinos. Informes: [`local-e62f-set.md`](../agents/opus-5.5-high/reports/local-e62f-set.md) y [`e62f-check.md`](../agents/opus-5.5-high/reports/e62f-check.md).

## 181. R7440 a R7446: E16B8B00F3E2 con la Z₄ᴿ falla el equilibrio por una ecuación

La sección 170 dejaba pendiente contar ecuaciones contra direcciones a todo orden. Hecho (*numerical*; exacto en exponentes, coeficientes genéricos).

* **Fases confirmadas** con otra deducción, sobre la red covariante: 205 relaciones en E16B8B00F3E2 y 245 en el contenido 10, ninguna violada (R7440). Las dos deducciones comparten la lista de campos.
* **La simetría hace su trabajo** (R7441): 16 γ de orden 4 dan la Z₄ᴿ limpia, con μ, dimensión 4, QQQL y uude prohibidos y ningún triplete de color ligero. Son 8 conjuntos de 29 vevs y 22 ecuaciones, dos distintos salvo reflexiones ocultas.
* **F = 0 no** (R7442): sobre todos los subconjuntos de los 29 vevs, con D = 0 de Cartan, solo hipercarga sin romper y masas y rangos admitidos a cualquier orden, sobra siempre **al menos una ecuación; el margen es exactamente +1**. Un segundo programa rehace el último paso con otro método y da lo mismo; los cortes de los que parte son de un solo código.
* Las raíces de los dos SU(2) ocultos tienen fase impar: no atan ni ecuaciones ni coeficientes (R7443).
* **Contenido 10: sin decidir** (R7445, R7446). Una sola γ de seis admite rango 3 en down. Un conjunto de 25 vevs tiene 14 ecuaciones para 14 direcciones, pero con diez vevs deja doce estados extra sin pareja.

**Límite que importa.** «Genérico» es una hipótesis: los coeficientes de la cuerda no son libres, y con margen de una ecuación basta un cero accidental o una relación para cambiar el «no». Los acoplos cúbicos y cuárticos exactos de este contenido se están calculando (`e16b-couplings`) y el recuento se rehace con invariantes ocultos (`local-hidden-invariants`). **Sin conclusiones aquí.**

Informe: [`local-z4r-e16b.md`](../agents/opus-5.5-high/reports/local-z4r-e16b.md).

## 182. R7260 a R7268 y R7520 a R7527: de dónde puede salir la rotura de supersimetría

**Clasificación de 104 contenidos** (20 con Z₃ exacta, 84 con paridad de materia; *numerical*, un código, órdenes de masa más bajos).

| clase | contenidos con su simetría del protón | qué quiere decir |
|---|---:|---|
| I, dos condensados que se equilibran | 0 | fijaría el acoplo sin poner nada a mano |
| II, un condensado útil | 30 | gravitino de 10³ a 10¹² GeV; **se escapa** hacia acoplo cero si no hay una W₀ pequeña |
| III, condensado no útil o con reservas | 12 | |
| IV, ninguno | 62 | otra vía; abierto, no muerto |

* **Dos condensados** (R7260): ninguno. F496932F3E68 es el único con dos fuerzas distintas, SU(2) y SU(3), y falla por un factor 5·10⁴. No excluido en un vacío con órdenes de masa mayores.
* **Uno útil** (R7262, R7263): 30 de 104. De ellos, 10 con SU(3) o Sp(4) y 20 con SU(2), que pide 1/α por debajo de unos 20. Los mejores: SU(3) oculta de F496932F3E68, 551D40AD725A y 1AC4FB002B50. La W₀ que hace falta no está calculada en ninguno.
* **La Z₃ exacta estorba** (R7261): 17 de 20 no pueden conservar ninguna fuerza oculta. Solo E62FC0CF2572 conserva una útil.
* **En los puntos guardados de 28 y B565D9970A05 no hay ni condensado ni W₀** (R7264): fuerzas ocultas rotas y |W| ≤ 1,5·10⁻¹⁸ en los 66. Muchos de esos puntos no son ceros verdaderos (sección 177); el enunciado es sobre los puntos guardados.
* **La Z₄ᴿ exacta** da W₀ = 0 a todo orden (R7268, argumento físico) y en E16B8B00F3E2 no deja nada que condense. Queda apartada como origen.
* **Mejor caso, puesto a mano** (R7266): SU(3) oculta de 551D40AD725A con W₀ = −3,6·10⁻¹³ M_P³ elegida. Mínimo en 1/α = 24, m₃/₂ ≈ 6·10⁵ GeV, energía negativa, subida a cero supuesta.
* Ningún contenido tiene campos sin masa sin carga (R7267): no hay moduli de forma.
* **Límites:** la regla W → −W no está en estas tablas; unos 45 contenidos nuevos de `wide-2` no están cubiertos; la clase IV incluye el 28.

**El mejor caso, probado en el propio modelo, no sale** (R7520 a R7527; *numerical*, un código). 551D40AD725A con su SU(3) oculta sin romper:

| tipo de vacío | vevs | W₀ | qué pasa |
|---|---|---|---|
| vevs pequeños, 28 vacíos afinados a V < 10⁻⁵⁰ (R7523) | 0,13 a 0,3 | cero, error < 2·10⁻³⁰ | sin W₀ no hay mínimo del dilatón; además siempre queda algún par sin masa |
| todos los campos encendidos, 15 vacíos de la clase 1 (R7525) | 1,0 a 1,9 | 0,01 a 4 | por encima de la escala de cuerda; 1/α < 3 |

* El carácter R de orden 3 que prohíbe μ en este contenido (sección 183) puede conservar la SU(3), pero **la misma fase obliga a W₀ = 0 a todo orden** (R7522; esa parte es *symbolic*).
* Por qué no hay término medio (R7527, *heuristic*): con vevs pequeños gana el grado bajo y la solución apaga campos hasta recuperar un peso común.
* Este contenido no tiene la regla W → −W (R7520).
* **Apartado, no descartado.** Las clases 1 y 5 no se han andado, y F496932F3E68 y 1AC4FB002B50 están sin tocar.

Informes: [`hidden-condense.md`](../agents/opus-5.5-high/reports/hidden-condense.md) y [`551d-su3.md`](../agents/opus-5.5-high/reports/551d-su3.md).

## 183. R7420 a R7427: pares ligeros que acompañan a una simetría exacta que prohíbe μ

La sección 158 demostraba que, con un solo Higgs ligero y nada más, ninguna simetría exacta prohíbe μ (R7360). Aquí se dejan pares extra ligeros.

* **Regla** (R7420, *symbolic*; comprobada por programa en 783 conjuntos y en 199 tipos de carácter de 278 modelos, sin excepción). Una simetría exacta de orden 3, ordinaria o R con W de orden 3, prohíbe μ solo si los pares ligeros cumplen 1 + n_L + n_e + n_W − n_Q − n_d − n_8 = 0 módulo 3. Los conjuntos más pequeños: un par d (ordinaria, con un singlete ligero), un par Q (R), o un segundo par de Higgs más un e (R).
* Una Z₂ ordinaria que prohíbe μ deja el higgsino sin masa (R7421).
* **Ningún conjunto unifica solo** (R7422): hace falta al menos una masa elegida.
* **Barrido** (R7423): en 153 de los 232 modelos con top cúbico hay un carácter así con D = 0. Un par d ligero acopla a la vez a diquarks y leptoquarks en 72 modelos (R7424).
* **Pasan con una masa elegida** (R7425): un par Q ligero en 551D40AD725A y 2F95BE78E13E, con supercompañeras cerca de 10¹⁰ GeV; y u + d + e + dos tripletes débiles en 25B5D2621F18, entre 2,4 y 10 TeV. En los dos primeros la simetría prohíbe todos los operadores que rompen B o L hasta dimensión 5 salvo L L H_u H_u (R7426).
* **La prueba de fuerzas no distingue** (R7427): la pasan el 18 % de 600 contenidos inventados y el 23 % de los reales.

**Ninguno es un vacío:** F = 0 no se ha mirado, y los demás pares están puestos a mano en la escala de cuerda. En 551D40AD725A, además, esa misma simetría obliga a W₀ = 0 (sección 182).

Informe: [`local-light-pairs.md`](../agents/opus-5.5-high/reports/local-light-pairs.md).

## 184. Estado y correcciones de esta tanda

**Vacíos buenos: ninguno.**

| estado | contenidos | por qué |
|---|---|---|
| abiertos, con equilibrio resuelto | B565D9970A05 (clase 18, hasta grado 8), E62FC0CF2572 (hasta grado 10, dos códigos) | sección 179: fuerzas, protón de dimensión 6, up y grado 9. Sección 180: dos pares d sin masa, fuerzas, neutrinos, vevs de orden 1 |
| abiertos | 27 (lleva el aviso de la sección 179), 55, 0:2:1, FC476E787E1E, C14C91A0588D con B + L − 2Y (con un generador oculto sin romper), 7F5B675CA9CA con N neto +12, contenido 10 con la Z₄ᴿ, E7640B694C90, FB6C0481D80E | sin cambios de fondo |
| en cálculo | E16B8B00F3E2 con la Z₄ᴿ | falla F = 0 por una ecuación con coeficientes genéricos; acoplos exactos en marcha |
| en disputa | 5FFD60EB0115 | sin novedad |
| apartados ahora | contenido 28; 551D40AD725A con su SU(3) oculta | secciones 178 y 182; ninguno es una imposibilidad |

**Correcciones:** títulos de R7026, R7027, R7028, R7211, R7222 y R7252 (sección 177). Avisos en R7029, R7050, R7054, R7056, R7107, R7208, R7210, R7215, R7223, R7224, R7250, R7253, R7255, R7313, R7315, R7326, R7360, R7370, R7384 y R7500, y el aviso de la sección 179 en R7254, R7301, R7302, R7341 a R7344, R7372 y R7506.

**Desacuerdos que quedan escritos:** las dos cuentas de masas de E62FC0CF2572 (R7450 y R7451 contra R7542). El informe de `551d-su3` cita el carácter de `local-light-pairs` como R7424; los registros son R7425 y R7426.

**En marcha, sin conclusiones aquí:** `e16b-couplings`, `local-hidden-invariants` y `local-z4r-scan`. **Parado o parcial, sin integrar:** la segunda parte de `local-mu-nogo`, `local-parity-ceiling`, `local-lean-fine`, `local-other-torsions`, `local-det192-filters`, `local-wide2b` y `local-wide-20`.

## 185. R7600, R7601 y R7605 a R7608: qué puede apartar un modelo (regla del 25 de diciembre)

**La regla (orden del dueño, 25 de diciembre).** Solo dos cosas apartan un modelo o un vacío: un hecho experimental (E) o una inconsistencia matemática o de la aproximación (M). El número de cantidades elegidas a mano, la naturalidad y que una simetría sea exacta en vez de suficiente son suposiciones nuestras (A): **ordenan, no apartan.** «No probado» tampoco es «falla».

**Auditoría** (R7600, *heuristic*: es un juicio razonado sobre 16 informes y el texto del mapa; nada ajeno se recalculó). De los 41 filtros y marcadores usados desde el 21 de diciembre, 12 son E, 10 son M y 19 son A o tienen una parte A. La parte A, sola, había apartado contenidos en 11 nodos del mapa.

| suposición | qué pedíamos | qué se puede pedir de verdad |
|---|---|---|
| límite de masas elegidas (una, dos o tres) | que las fuerzas se unan casi sin elegir masas | que exista **algún** reparto de masas permitido que las una |
| simetría exacta para el protón | que una simetría prohíba su desintegración | que el protón dure más que el límite medido |
| acoplo directo del top | un término de tres campos para una sola familia | un Yukawa de 0,5 o más a alta energía, venga de donde venga |
| Higgs protegido | una simetría que prohíba su masa, o μ ≤ 10¹⁰ GeV | que haya un par de Higgs y que su masa pueda ajustarse |
| fuerza oculta que rompa la supersimetría | que explique sola m_S y fije el dilatón | nada: ningún modelo lo hace |
| vacío con F = D = 0 | supersimetría exacta en el vacío | es un método de búsqueda, no un requisito |

**Qué se reabre** (R7601, *heuristic*; ningún fallo E ni M calculado los sostenía). A «abierto»: 551D40AD725A y su segundo vacío, 51, 26, 30, DEE022226ED3, los nueve de wide-2 «con seis masas», 0D0A9B9832EE, 1DA63C5D8ADB, la fila A0 de Z3 × Z6 y Golay 1010. A «en reserva»: 31, ADE85C047396, 68A6F7787814, 4EB7EC91AF36, F7127FEAD9A5, el grupo «sin un top único» y los wide «sin acoplo directo», 26:1055, 26:1059 y 25:203, A6 (0, 0), las ocho filas «grandes», 2790 (1, 0) y (2, 0), el nodo de Z3 × Z6, la órbita 0, Z2 × Z6-II y su contenido 3, y A22, B12, B16, A3, A6 (1, 1) con 19/3 y B41. De «descartado» a «apartado»: 18 y 36:1527. **Reabrir no es aprobar: ninguno ha pasado una prueba nueva.**

**Qué sigue apartado, con motivo E o M:** 28 (sextete sin masa en 67 de 67 equilibrios verdaderos), B8CDD4279DA2 (un par sin masa en los 12 vacíos que aguantan), S5c (top de 0,17 como mucho), los gemelos (charm igual al top), los que fallan la regla 2, 3, −3 y los modelos sin supersimetría sin punto quieto. En sus textos se borran los motivos de gusto.

**Z3 × Z6 con todas las masas libres** (R7605, *numerical*, un lazo, un código). De 32 filas que fallaban las fuerzas con tres masas, con todas libres pasa una, A0 (fallo 0,24). Con suelos solo experimentales y vevs hasta 0,6 pasarían 8, si pares con color o carga fraccionaria pesan entre 10³ y 10¹¹ GeV. Las otras 24 fallan por 1,2 a 14,4. El autor proponía al principio reabrir 22 filas; el cálculo lo desmintió y lo dice.

**Pares ligeros** (R7606, *numerical*). Sin el límite de tres cantidades, 41 parejas (modelo, conjunto ligero) más encajan las fuerzas con dos masas elegidas.

**Supersimetría como método** (R7607 *numerical*, R7608 *heuristic* con una parte *conjecture*). Todos los paseos desde el 23 de diciembre resolvían F = D = 0 y tiraban los finales con F o D distinta de cero (48 de 139 arranques en el primer paseo de la clase 18). Un punto estable sin supersimetría con m_S de 10¹⁰ a 10¹¹ GeV pediría V entre 10⁻¹⁸ y 10⁻¹³, justo lo que se descartaba como «no resuelto». Primera prueba: 8 arranques en la clase 18, ningún mínimo con V > 0; no concluyente.

Registros anotados sin cambiar su estado: R7320 a R7328, R7422 a R7425, R7520 a R7527, R7102, R7310, R7313, R6600 a R6605 y R6570 a R6576. Informe: [`chosen-review.md`](../agents/opus-5.5-high/reports/chosen-review.md).

## 186. R7602 a R7604 y R7609: la cuenta «elegidos contra reproducidos»

**La cuenta.** N = números continuos puestos a mano (cada masa elegida, m_S, el acoplo de la cuerda, el ajuste de la escala electrodébil). M = cuántas de 13 cosas medidas salen en el mismo punto: grupo y tres familias; cargas enteras; par de Higgs ligero; las dos relaciones entre las tres fuerzas; protón por dimensión 5 y por dimensión 6; pares extra fuera de alcance; top; rango 3 de los up; bottom/top; tau/bottom; tres neutrinos ligeros. La lista se fijó antes de calcular. Solo cuentan puntos certificados.

| punto | N | M de 13 | falla siempre |
|---|---|---|---|
| B565D9970A05, clase 18, punto 1, cualquier masa elegible y protón arreglado | 8 | 11 | up/top 5·10⁻¹⁴; neutrino 60 veces demasiado ligero |
| el mismo, sin tocar el protón | 5 | 10 | además protón por dimensión 6 |
| el mismo, masas elegidas a menos de 10 veces de las calculadas | 7 u 8 | 10 | lo mismo |
| 551D40AD725A, grado 6 | 5 | 10 en el 17 % de los sorteos | protón por dimensión 5 al borde; dimensión 6 y neutrinos sin calcular |
| C14C91A0588D, grado 7 | 3 + ? | 8 | neutrinos; fuerzas sin probar con masas elegidas |
| E62FC0CF2572, grados 8 a 10 | 5 o más | 5 | dos pares d, up, neutrinos, fuerzas |

*Numerical*, de segunda mano salvo el bloque de la clase 18 (R7604). **Ningún punto certificado reproduce las 13.**

**Fuerzas en la clase 18** (R7602, R7603, *numerical*, un lazo, 12 sorteos). Con cualquier masa elegible basta una (el octete cerca de 3·10¹⁵ GeV) en 9 de 12 sorteos y dos en 12 de 12. Con m_S ≥ 4·10¹⁰ GeV, que es lo que pide el protón, dos (Q y octete) en 12 de 12. Si la masa elegida no puede pasar de diez veces la calculada: tres, y cuatro o cinco con esa m_S; el segundo punto no llega con cinco.

**Protón** (R7609). La desintegración por dimensión 6 viene de tres pares d ligeros (dos en el segundo punto). Subidos a 2·10¹⁶ GeV, dimensión 5 y 6 pasan en 12 de 12 sorteos y las fuerzas piden dos masas más.

**El límite que importa.** En un punto resuelto las masas ya están calculadas. «Elegir» un par 10⁵ o 10⁸ veces más pesado no es mover un número libre: es pedir **otro punto** de la misma rama de vacíos, que nadie ha buscado. Hasta que exista, la lectura estricta (10 de 13) es la que vale para el punto que tenemos.

## 187. R7560 a R7569: la clase 18 de B565D9970A05 sigue hasta grado 10

*Numerical salvo R7561 y R7568 (symbolic); un código; los coeficientes de grado 5 o más son sorteos.*

* **Los dos puntos guardados se reproducen** (R7560). La otra máquina no los había reproducido (R7467, ahora *superseded*). Desde una copia limpia: V = 6·10⁻⁷⁰ y 7·10⁻⁷⁰, cada ecuación F y D por debajo de 10⁻³³ de la suma de sus términos, con 40 cifras. Ahora están guardados con nombres de campo, cargas y los 3595 coeficientes, y `b565_degree9_check.py check` los comprueba solo con `mpmath`. La causa probable del fallo ajeno (orden de campos distinto) no está verificada: la otra máquina aún no ha repetido la prueba.
* **El grado 9 no está obstruido** (R7561, R7562). No hay ninguna ecuación F de un solo término hasta grado 10. Lo que fallaba era una ecuación producto, que se quita apagando un campo de vev 1,6·10⁻⁴. Corrige la lectura de R7515.
* **El primer vacío sigue a grado 9 y 10** (R7563): V < 10⁻⁵⁶ en precisión cuádruple, tres sorteos, y_t = 0,79, H_u ligero del top con peso 1,00 y todos los pares con masa. De 18 arranques por ruta: 9 ceros a grado 9 (7 con todo), 8 de 9 siguen a 10 (5 con todo), 7 directos de 8 a 10 (los 7 con todo). Las masas a orden consistente y con todos los términos coinciden en los 34 ceros (R7565).
* **El segundo vacío no pasa de grado 8** sin pares sin masa (R7564, búsqueda).
* **Los fallos dependen del punto** (R7566, R7567). La matriz up tiene rango genérico 3 desde seis vevs: la masa del up está suprimida, no prohibida. Un descenso por las direcciones planas acaba en otro cero certificado (V = 2·10⁻⁶⁶) con up/top 2·10⁻⁵ (antes 2·10⁻¹⁴), protón de dimensión 6 a 10⁶ veces el límite (antes 10¹⁸) y fuerzas a 2,0 (antes 3,0), a costa de empeorar el protón de dimensión 5 y charm/top, con un vev de 0,59. **Ningún punto pasa las tres.** Pocos arranques y paseos cortos: por debajo de los criterios que la tarea se puso.
* **Otras clases** (R7568): ninguna de las clases 0 a 20 tiene obstrucción segura a grado 8 o 9; las clases 14 y 8 dan ceros certificados peores que la 18.
* **Marco sin monomios** (R7569, R7586): en los dos puntos un giro unitario del grupo oculto deja 0 de 3595 monomios de W encendidos (antes 1524 y 22). Es un hecho de esos puntos: el contenido tiene un bidoblete y campos (3, 2), fuera de los teoremas de la sección 190.

**Estado: abierto.** En marcha, sin conclusiones aquí: `b565-descent`. Informe: [`b565-degree9.md`](../agents/opus-5.5-high/reports/b565-degree9.md).

## 188. R7570 a R7577: el signo de los cuárticos con cuatro campos de giro, y la primera fórmula de cinco campos

**Qué faltaba** (R7570, *symbolic*). El campo de giro colocado en el infinito lleva una fase κ, la de la conjugación BPZ (la forma bilineal invariante del módulo de giro). Los cúbicos y los cuárticos con dos campos de giro ya la usaban; la costura de cuatro, no. Por eso módulos y ceros salían bien y el signo dependía del reparto. κ queda fijada por los operadores de la red salvo dos constantes: una no es física y la otra la fija la supersimetría de los cuárticos con dos campos de giro (R7571, *numerical*, 10⁻⁸).

| identidad gauge de los cuárticos con cuatro campos de giro | antes | con κ |
|---|---|---|
| E16B8B00F3E2 (86 ecuaciones) | 1,77 | 2·10⁻¹⁶ |
| contenido 28 (100 ecuaciones) | – | 4·10⁻¹⁶ |
| contenido 2 (96 ecuaciones) | 0,887 | 10⁻¹⁶ |

(R7572, R7573, *numerical*.) Ningún signo ajustado; los tres canales dan cociente 1.

**Por qué «casi fijado» y no «fijado».** La prueba del residuo de intercambio, que era la comprobación independiente prevista, **no se hizo**: por los criterios escritos antes el veredicto es «fijado salvo un signo por clase». En el contenido 2 solo 2 de 20 monomios se calcularon directamente (el resto, por ruta algebraica), y 5 de sus 20 signos no los ve la identidad gauge. Para los dos canales con estado intermedio fermiónico el signo no está derivado: se comprueba el cociente.

**Cinco campos** (R7574, *numerical* con forma cerrada). Cuatro campos de giro y uno sin giro: fórmula cerrada en el toro de la cubierta, de acuerdo con la costura de género cero y con el cruce a 10⁻³. En E16B8B00F3E2 hay cuatro términos de grado 5 de este tipo (R7575): uno es cero, uno vale −1,417 y **dos quedan sin determinar** (integral divergente en los repartos calculables).

**Regla barata de ceros** (R7576): acierta los 71 ceros exactos de grado 4 con cuatro campos de giro, sin ningún cero falso; sin probar con campos sin giro añadidos.

Quien use `FourTwist` de `higher_couplings_amplitude.py` para signos debe usar `twist_phase.Four`. Informe: [`twist-phase.md`](../agents/opus-5.5-high/reports/twist-phase.md).

## 189. R7550 a R7556 y R7470 a R7475: E16B8B00F3E2 sigue a una ecuación, también con los coeficientes exactos

* **Coeficientes** (R7550, *numerical*): los 206 cúbicos y los 523 cuárticos en el punto racional. Los cuárticos no nulos valen ±Λ·2^(n/6), de 0,56 a 2,82; 156 son cero.
* **El recuento no cambia** (R7552, R7553, R7555). Los 20 términos de las ecuaciones F con dos y tres vevs son todos distintos de cero, cada monomio en una sola ecuación, ninguno con cuatro campos de giro. Con los coeficientes exactos y quitando los ceros de la regla barata hasta diez vevs: ningún subconjunto, exceso mínimo +1, en los dos casos. El recuento usa el programa de R7442: **misma lógica, no es una comprobación independiente.**
* **Con el grado 5** (R7577): quitando el cero de grado 5 y los ceros nuevos, el margen sigue en +1, también suponiendo cero los dos términos sin determinar.
* **Qué puede hacerlo caer** (R7556, *conjecture*): solo términos con cuatro o más campos de giro de grado mayor, entre el 79 % y el 86 % de la tabla hasta diez vevs, que no se saben calcular. Prueba de hipótesis, no resultado: si todos fueran cero pasarían 12 subconjuntos del segundo caso; a grado 4 son cero 38 de 46, no todos.
* **Barrido de la Z₄ᴿ** (R7470 a R7475, *numerical*, un código). De 26 contenidos con la media vuelta por construcción, 24 no tienen ninguna Z₄ᴿ limpia (que prohíba μ, dimensión 4, QQQL y uude con rango 3 en up). Exigir esa simetría exacta es una suposición nuestra: **los ordena, no los excluye.** Solo E16B8B00F3E2 y el contenido 10 la tienen. Contenido 10: cinco de sus seis conjuntos limpios no pueden dar rango 3 a los down; el sexto queda sin decidir tras 202 rondas (R7474, *heuristic*, búsqueda incompleta).

**Estado: E16B8B00F3E2 abierto, a una ecuación; contenido 10 sin decidir.** Informes: [`e16b-couplings.md`](../agents/opus-5.5-high/reports/e16b-couplings.md), [`local-z4r-scan.md`](../agents/opus-5.5-high/reports/local-z4r-scan.md).

## 190. R7460 a R7467 y R7580 a R7587: la regla de la rotación, refutada como estaba escrita y demostrada con hipótesis

**La regla** (R7460, *conjecture*, ahora **refuted**). Con coeficientes genéricos, un punto con D = 0 y W = dW = 0 a todo orden se podría girar con el grupo oculto a un marco donde todo monomio de W está apagado. De ser cierta, bastaría buscar conjuntos con los monomios apagados para tener todos los vacíos.

| caso | veredicto | tipo |
|---|---|---|
| giro unitario con término de Fayet-Iliopoulos | **falsa**: ejemplo exacto SU(2) × U(1) anómalo, cinco dobletes, para cualquier coeficiente (R7580); también SU(3) con tripletes (R7587) | *symbolic* |
| giro complejo, grado de corte fijo, dos factores no abelianos y bidobletes | **falsa**: base de Gröbner igual a 1 (R7581); abierta si se exigen todos los cortes a la vez | *symbolic* |
| (A) sin Fayet-Iliopoulos, giro unitario, cualquier grupo | cierta (R7582) | prueba escrita, *heuristic* |
| (B) con Fayet-Iliopoulos, giro unitario, si la órbita compleja es cerrada o todos los invariantes se anulan | cierta (R7583) | prueba escrita, *heuristic* |
| (C) con Fayet-Iliopoulos, giro complejo, grupo toro × SU(2)ⁿ con singletes y dobletes de un solo factor | cierta (R7584) | prueba escrita, *heuristic* |

Las pruebas no están formalizadas ni revisadas, y usan teoremas clásicos (Bertini, Kempf-Ness, Hilbert-Mumford, Birkes, Matsushima, Luna, King) que el autor nombra y **no abrió**. Hipótesis: las reglas de selección son una simetría diagonal que conmuta con el grupo (sin probar en nuestros modelos), coeficientes genéricos por invariante, y W cortado a grado suficiente (no calculado en ningún modelo real). En un marco complejo la única poda por D válida es la de cono (R7585).

**Qué veredictos se debilitan.**

* **E62FC0CF2572 a todo orden** (R7461, R7465, R7466, *numerical*, un código). Árboles completos de las clases de 58, 54 y 50 campos: ningún conjunto con los monomios apagados pasa D = 0, la cuenta de F a todo orden, las masas y los Yukawas hasta grado total 10. R7461 y R7465 son recuentos y no usan la regla. R7466 («no hay vacío») dependía de R7460: ahora depende del teorema C y de que el grupo oculto de cada clase sea toro × SU(2) con singletes y dobletes, cosa tomada del informe y no comprobada aparte. **Además los tres están sin confirmar:** su autora halló un defecto en la regla de la involución de sus programas y los está repitiendo (`local-allorders-scan`, sin terminar; adelanta que el veredicto no cambia). No cubre vacíos cortados a grado finito, que existen y a los que les faltan pares d.
* **Medidas que se mantienen:** en 15 puntos de grado 9 y 10 del segundo código un giro del SU(2) oculto apaga todos los monomios hasta grado 8 (R7462), y en ese marco los dos pares d sin masa son ceros exactos hasta 8 vevs (R7463). No repetidas por nadie más.
* **Contenido 27** (R7464, *symbolic*): el «F = 0 imposible hasta grado 8» del conjunto de 33 vevs vale también con invariantes ocultos, porque tiene una componente por multiplete. Para sus clases enteras, solo si su grupo oculto cae en el caso C; nadie lo ha mirado.
* **Modelos con bidobletes o campos (3, 2)**, como B565D9970A05: un «no hay vacío» sacado de un árbol de monomios apagados **no tiene apoyo** para los vacíos cuyos términos se compensan. Los registros con el aviso de la sección 179 (R7254, R7301, R7302, R7341 a R7344, R7372, R7506) llevan ahora también este.

**El desacuerdo de E62FC0CF2572 queda resuelto** (R7450, R7451, R7542). La autora del primer código confirmó el segundo: una masa con k vevs es un término de W de grado k + 2, así que sus masas de 7 y 8 vevs estaban más allá de donde F = 0 estaba resuelto. A grado total 8 sus puntos dejan dos pares d y un par e sin masa, y up con rango 1. Títulos corregidos.

Informes: [`rotation-conjecture.md`](../agents/opus-5.5-high/reports/rotation-conjecture.md), [`local-hidden-invariants.md`](../agents/opus-5.5-high/reports/local-hidden-invariants.md).

## 191. Estado y correcciones de esta tanda

**Vacíos buenos: ninguno. Ningún punto pasa todas las pruebas.**

| estado | contenidos | por qué |
|---|---|---|
| abierto, con vacío certificado hasta grado 10 | B565D9970A05, clase 18 | secciones 186 y 187: 10 de 13 con 5 elegidos; fallan up y neutrinos; fuerzas y protón piden otro punto de la rama |
| abierto, con vacío certificado | 551D40AD725A (grado 6, reabierto), C14C91A0588D (grado 7), E62FC0CF2572 (grados 8 a 10) | sección 186 |
| abierto, a una ecuación | E16B8B00F3E2 con la Z₄ᴿ | sección 189 |
| reabiertos, sin vacío buscado | 51, 26, 30, DEE022226ED3, nueve de wide-2, 0D0A9B9832EE, 1DA63C5D8ADB, A0, Golay 1010 | sección 185 |
| abiertos sin cambios | 27 (vivo en el mapa), 55, 0:2:1, FC476E787E1E, 7F5B675CA9CA, contenido 10, E7640B694C90, FB6C0481D80E | – |
| apartados con motivo E o M | 28, B8CDD4279DA2, S5c | sección 185 |

**Correcciones.** R7460 *refuted*; R7467 *superseded* por R7560. Títulos de R7450 y R7451 corregidos y desacuerdo con R7542 resuelto. Avisos nuevos en R7510 a R7516, R7442, R7444, R7446, en los nueve registros de la sección 179 y en los de la sección 185. `impact R7460` e `impact R7467` no dan dependientes: R7466 se registra apoyado en R7584. Ningún estado sube.

**Sin confirmar o parcial, y así queda:** R7461, R7465 y R7466 (repetición en marcha); R7474 (búsqueda incompleta); el contenido 10.

**En marcha, sin conclusiones aquí:** `b565-descent`, `local-allorders-scan`, `local-z4r-rest`. **Parado o parcial, sin integrar:** la segunda parte de `local-mu-nogo`, `local-parity-ceiling`, `local-lean-fine`, `local-other-torsions`, `local-det192-filters`, `local-wide2b` y `local-wide-20`.

## 192. R7610 a R7619, R7710 a R7719, R7740 a R7745: 551D40AD725A, el primer punto con sus 13 comprobaciones en dos códigos

Ramas `551d-chosen` (primer código) y `local-551d-second` (segundo código, escrito aparte: no importa nada del primero; comparte la lista de campos exportada, los 16 cúbicos y 13 cuárticos exactos y las fórmulas de los ritmos del protón). Estado: *numerical* en todo; R7619 *heuristic* (tabla de números de informes).

**Corrección de R7326 (R7610).** El punto de grado 6 de la sección 185 se reproduce, pero era un cero de una W con **todos** los coeficientes sorteados, también los cúbicos y cuárticos. Con los exactos, las 26 ecuaciones de orden cúbico tienen allí residuo relativo de orden uno. La fila «5 elegidos, 10 de 13 en el 17 %» de la sección 186 era de esa W sorteada y queda sustituida por lo que sigue.

**El punto (R7613, R7615, R7713).** Carácter 39, W con cúbicos y cuárticos exactos (R7611: 371 y 651 calculados, identidad gauge a 4·10⁻¹⁶) y 3783 monomios de grado 5 a 10 sorteados. Mejor punto certificado: **W cortada en grado 7**, V = 2,7·10⁻⁶⁹ con 113 bits, 38 campos encendidos, mayor vev 0,317, los 16 generadores ocultos rotos. El segundo código confirma que los 16 puntos guardados son ceros (V igual al 0,3 %) y que los 15 con coeficientes exactos lo son también de la W completa.

**Las 13 comprobaciones, con dos códigos (R7714, R7715, R7719, R7740 a R7745).** Fracción de sorteos que pasa; ley A = módulos de los coeficientes desconocidos uniformes entre 0,5 y 1,5 (la del código), ley B = log-uniformes entre 1/3 y 3 (la que decían los criterios del informe y el código nunca usó).

| n.º | comprobación | primer código, ley A | segundo, ley A | segundo, ley B |
|---|---|---|---|---|
| 1, 2 | grupo, tres familias netas, cargas enteras | estructural | sí | sí |
| 3 | μ ≤ m_S (μ = 3,5·10¹⁰ y 3,8·10¹⁰ GeV) | 0,935 | 1,00 | 0,97 |
| 4, 5 | fuerzas a menos de 0,5 con octete y W3 elegidos | 1,00 | 1,00 | 1,00 |
| 6 | protón, dimensión 5 (pide log m_S ≈ 10,9 y 11,2) | 1,00 | 1,00 | 0,99 |
| 7 | protón, dimensión 6 | 0,635 | 0,51 | 0,46 |
| 8 | todos los pares extra con masa | 1,00 | 1,00 | 1,00 |
| 9 | top: y_t = 0,891 en el H_u ligero | 1,00 | 1,00 | 1,00 |
| 10 | jerarquía de los quarks up | 0,915 | 0,915 | 0,73 |
| 11 | bottom/top | 1,00 | 1,00 | 1,00 |
| 12 | tau/bottom | 0,685 | 0,69 | 0,60 |
| 13 | neutrinos | 0,00 | 0,00 | 0,00 |

**Cuenta: 5 números elegidos contra 11 de 13.** Con la ley A en el 39,5 % de 200 sorteos (primer código) y el 34 % (segundo); con la ley B en el 17 % (primer código, R7648) y el 20 % (segundo). Doce de 13, nunca. Los cinco elegidos: acoplo de cuerdas, m_S, ajuste electrodébil, masa del octete y masa del W3. El primer código contaba 6 (tres masas de pares; el segundo ve que bastan dos en 7 de 7 sorteos, con el W3 entre 1 y 10 TeV, doce décadas por debajo de su masa calculada); con las 22 direcciones planas del descenso, 27 o 28. Ningún código usa umbrales de cuerda en las fuerzas.

**Lo que falla.**

* **Neutrinos, siempre, en los dos códigos (R7743).** Queda un neutrino de Dirac de 160 a 430 eV. El mecanismo del primer informe se corrige: no son tres N sin masa sino dos exactos y un tercero ligero (1 MeV con la regla I, 23 GeV con las reglas completas). La regla I quitaba 60 términos N N y 44 L H_u N encendidos en el punto. Con términos de 6 vevs (solo tendencia: el punto no es cero a grado 8) todos los N pesan y el neutrino más pesado queda en 3·10⁻⁴ a 9·10⁻³ eV, por debajo de 0,03 (R7744).
* **Solo a grado 7 (R7617, R7717, R7647).** El soporte de 38 campos tiene 12 ecuaciones F de un solo término de grado 8: no puede ser cero a grado 8 sin mover el soporte. Los ceros de grado 8 más cercanos pierden un par d y μ cae por debajo de 1 GeV; a grado 9, de 4 a 10 pares sin masa; a grado 10, 52 ceros y el mejor deja 2 pares (R7614, búsqueda limitada). Una excepción encontrada por la auditoría: un cero de grado 8 (intento 128) sin ningún par contado sin masa, con el d más ligero en el umbral y el protón fallando.
* Dimensión 6 y tau/bottom dependen del sorteo. Fuera de las 13: muón, electrón y down casi sin masa. Convergencia de la serie no mostrada (R7718).

Límites: un sorteo bueno de tres de los grados altos; reglas de ceros no aplicadas; Kähler canónico; el segundo código toma del primero las fórmulas y los números hadrónicos y solo viste la dimensión 5 con el wino. Sin W → −W (R7612). μ es una sola entrada y no se puede ajustar con un factor entre 1/3 y 3 (R7618); allí no hace falta.

## 193. R7700 a R7708, R7712 y R7640 a R7649: el defecto de la regla I y su sustitución exacta

**Qué era.** La regla I de `a2cubed_51_check_rules.py` decide si un producto de campos puede ser invariante bajo el grupo oculto. Usaba un atajo: mirar el «espín» oculto de cada multiplete y exigir que ninguno lleve más de la mitad del total (la desigualdad triangular). Eso solo es correcto cuando todos los multipletes ocultos son dobletes de un único SU(2).

**Cómo se encontró.** El segundo código de la clase 18 de B565D9970A05 (`local-b565-second`, R7700 a R7708) calcula los invariantes de verdad, como núcleo de los operadores de subida. Coincide con el primero en espectro, términos D y cuentas de W *con* el atajo (21, 62, 10, 236, 706, 2584, 5479, 17 725 de grado 3 a 10, R7701), y encuentra lo que el atajo quita: el determinante del bidoblete oculto (40, 0…3), un multiplete que forma singlete él solo. Ejemplo más pequeño, grado 6: (2,0)(61,0) × [(6,0)(82,2), (6,1)(82,1), (6,2)(82,0)] × [(40,0)(40,3), (40,1)(40,2)], un invariante con seis coeficientes ±1/√6. En 551D40AD725A el fallo es otro (R7712): dos copias de un multiplete cargado bajo SU(3) × SU(2) ocultos, contraídas con el símbolo antisimétrico, ε_ij A_ai A_bj ε^abc T_c.

**La sustitución (R7640).** `hidden_exact.py`: para cada monomio de peso cero se toma el multiplete completo de cada estado bajo todas las raíces ocultas, se forman todos los monomios de peso cero de esos multipletes y se calcula el núcleo de los operadores de subida; el monomio se admite si tiene coeficiente no nulo en ese núcleo. `RULE_I=exact` es el valor por defecto de los 81 guiones que importan el archivo; `RULE_I=shortcut` reproduce las tablas antiguas (35 de 35 filas de `b565_ceiling.json`). Iguala todas las cuentas publicadas del segundo código. Los «298» (4524 contra 4226 términos de masa) eran dos conjuntos distintos, no un desacuerdo (R7641).

**El atajo falla en los dos sentidos (R7643, R7644):** quita términos verdaderos en 20 de los 26 contenidos con lista de campos (ya en grado 4 en 1D979620E344 y C4FEBEC13A70) y deja pasar términos que no están en ningún invariante.

| contenido | qué faltaba (W de los neutros a grado 6, o la tabla entera) | qué se rehízo | qué hay que repetir |
|---|---|---|---|
| B565D9970A05 clase 18 | W: 2244 (grados 6 a 10); masas y Yukawas: 8106; sobraban 1092 y 803 | W completa, ceros y doce comprobaciones (sección 194) | masas con patas de carga oculta (3880 términos), μ, las doce, direcciones planas, ecuación de grado 9 |
| B565D9970A05, 25 clases | 42 a grado 6 | techo: 9 caídas, no 10; la clase 4 ya no cae (R7645) | conjuntos y prueba entera de `b565-top-rule`, techo a 9 vevs |
| 551D40AD725A carácter 39 | W: 42 (grados 8 a 10); tensores: 1624 | 12 ecuaciones de grado 8 y los 60 + 34 ceros siguen (R7647) | subida a grados 8 a 10; tablas `su3_551d_*` y `tuned_higgs_551d` |
| B8CDD4279DA2 | 46 (8 en grado 5) | nada | tablas y puntos guardados: 19 resultados, entre ellos «siempre queda un par L sin masa» |
| 1D979620E344, 7F5B675CA9CA, 9096D4D703C8, EE9FA312E5A0 | 36, 8, 8, 4 | techos a 8 vevs idénticos (R7646) | vacíos guardados de la lista |
| 36ABA3070535, C4FEBEC13A70, FC476E787E1E | 72, 114, 126 | no decidido (bloques demasiado grandes) | techos |
| 47, 40, 55, 65 | 36, 66, 60, 120 | nada | filtros y techos a 5 vevs |
| 18, 66 | 1 faltaba, 23 y 15 sobraban | nada | μ y pares ligeros |
| 2AD64AE1B09D, CAE4CEBD2AE1, 0D0A9B9832EE, 1DA63C5D8ADB | 37, 0 (4 en grado 5), 12, 4 | nada | lo que se apoye en ellos |
| `lr-protected` | — | nada | techos y «W casi homogéneo» |
| wide-2 con filtros del primer código | sin lista de campos: **no se sabe** | nada | mirar su lista antes de usar |
| 16, 37, 51, ADE85C047396 | 0 hasta grado 6 | — | nada |
| BA989B046878, C14C91A0588D | 0 hasta grado 6, expuestos por encima | — | — |

No usan la regla (R7649): `zero-scan`, `mu-nogo`, la cadena del contenido 28 y el segundo código de E62FC0CF2572; tampoco las reglas propias de `local-allorders-scan` (R7489). Su otra prueba de invariante no se ha auditado.

En el registro, 82 resultados llevan desde hoy un aviso fechado «rule-I audit (R7640)» con lo que les faltaba y la orden de repetirlos. Ningún estado cambia: lo único que se ha invertido al recalcular es la clase 4 de B565D9970A05. Límites: las reglas G, S, H, P, N no se han derivado otra vez (dos códigos coinciden, lo que descarta errores de programa, no un error común de enunciado); solo se decide qué monomios existen, no su coeficiente.

## 194. R7590 a R7599, R7703 a R7708, R7625 a R7628: la clase 18 de B565D9970A05 después de la corrección

Tres cálculos sobre los mismos puntos, en este orden: `b565-descent` (tabla con el atajo), `local-b565-second` (segundo código, punto sin volver a resolver) y `exact-higher` (W completa, puntos resueltos otra vez). *Numerical*, y donde difieren se dan los dos números.

**El vacío de grado 10 aguanta.** Con los ceros de la regla de imágenes puestos (830 términos de W de grado 6 a 8, R7591) sigue en cinco sorteos, 15 de 15 puntos con V ≤ 7·10⁻⁶⁰ (R7592). En la W completa es un cero en 3 de 3 sorteos, V entre 4·10⁻⁶³ y 5·10⁻⁶¹, y_t = 0,79, peso del H_u del top 1,00, 66 campos, 24 de 24 generadores ocultos rotos, μ entre 4·10³ y 9·10³ GeV (R7627). No mejora lo que fallaba: fuerzas 3,0, protón de dimensión 6 a 20 décadas, up/top 10⁻¹⁴: 40 elegidos contra 3 a 4 de 12.

**El «mejor punto» del descenso cae.**

| | tabla con el atajo (R7594) | segundo código, mismo punto (R7705, R7708) | W completa, resuelto otra vez (R7628) |
|---|---|---|---|
| ¿cero? | sí, V 2·10⁻⁶⁵ | de la W guardada sí; de la completa no (gradiente 6·10⁻⁸ a 1,7·10⁻⁷) | sí, V ≤ 3·10⁻⁶⁵, moviendo vevs hasta 3,6 décadas |
| μ | 1,4·10⁸ GeV | 2·10¹⁰ GeV | 1,4 a 1,9·10¹¹ GeV |
| H_u ligero | el del top, y_t 0,73 | el del top | el del top en 1 de 3 sorteos de W |
| charm/top | 0,15 | 0,086 | 0,66; 0,52; 0,025 |
| protón dim. 6, décadas sobre el límite | 2,1 a 6,0 | no calculado | 7,6 a 12,6 |
| pasan de 12 | 6 siempre, 7 en la mitad | 5 | 3 |
| elegidos contra reproducidos | 40 contra 6 (42 contra 6 a 8 con octete y triplete elegidos) | 40 contra 5 | 40 contra 3 (42 contra 3 a 5) |

La diferencia entre 5 y 3 es el punto: el segundo código evalúa el punto guardado, que ya no es un cero; el primero lo vuelve a resolver. Ninguna de las dos tablas de masas es completa: faltan 3880 términos con una pata de carga oculta (R7642).

Lo demás de `b565-descent`, todo con el aviso de la sección 193: 20 módulos complejos y rango completo de las cantidades que fallan a lo largo del conjunto plano (R7593: pasar las doce no está excluido por cuenta; no recontado en la W completa); charm/top rígido (R7597, no encontrado, no excluido); familias ligeras casi sin masa y el bottom en el doblete del charm (R7598); el protón de dimensión 6 cambia de 2 a 6 décadas entre sorteos de W (R7596). El segundo código añade: marco unitario con 0 de 23 321 monomios encendidos (R7706) y serie sin convergencia mostrada con vevs de 0,5 (R7707).

**No hay búsqueda nueva en la W completa:** «el mejor punto ya no es bueno» no dice que no exista otro.

## 195. R7620 a R7624, R7626, R7629: el signo fijado, la forma común de los coeficientes y lo que sigue al azar

Rama `exact-higher`, un código.

* **Signo de los cuárticos con cuatro campos de giro: fijado (R7620, R7621).** Era el control que faltaba en la sección 188. El residuo del polo del vector sin masa da c = +1 en cuatro contenidos (10⁻¹⁵ con campos de giro, 5·10⁻⁹ sin ellos); en el contenido 2, los 20 cuárticos no nulos por integración directa coinciden con la ruta algebraica a 4·10⁻⁶. R7570 a R7573 llevan la nota.
* **Forma común (R7622, R7623).** Los 1126 valores exactos caen en signo · Λ^(k−3) · 2^(n/6) · 3^j, con k el número de campos, Λ = Γ(1/3)³ / (2√3 Γ(2/3)³) = 2,2353 y n, j enteros. La conjetura con j = 0 es falsa: 49 cuárticos de B565D9970A05 llevan 1/3. Para los cuárticos sin campos de giro hay demostración: λ = Λ√3 por una suma de red con signos y pesos 1, ±1/2 (*symbolic*). No hay fórmula sencilla para n.
* **Grados 5 y 6 (R7624, R7626).** Sumas cortas de pocas integrales maestras. En la clase 18: W de grado 5 entero y 108 de 122 monomios de grado 6 (8 exactos, 98 por Monte Carlo al 1 %, 12 fijados por la simetría oculta, 30 ceros); 1076 términos de masa. La regla barata de ceros no da ningún cero falso (37 de 37) y no ve 139 de 176.
* **El hecho duro (R7629).** En la W completa de la clase 18 siguen sorteados **26 894 de 27 095 monomios, el 99,3 %**, y lo que decide las masas ligeras, μ y el protón está en grado 8 a 10. Lo calculado no reduce la dependencia del sorteo (tres sorteos: indicación).

## 196. R7490 a R7495: la Z₄ᴿ en los contenidos donde W → −W no viene por construcción

Rama `local-z4r-rest`, un código. De 48 contenidos distintos (uno es el control):

* **en 18, toda simetría de la red con W → −W mueve el marco del Modelo Estándar** (a, b, w y la hipercarga). Comparación numérica exacta, de acuerdo con `plane-exchange` en 48 de 48. De ahí a «ningún vacío con exactamente el grupo del Modelo Estándar puede conservarla» hay un argumento escrito a mano, sin revisor: R7492 queda *heuristic*;
* **en los otros 29 ninguna γ de orden 4 es limpia** (R7493, *numerical*): ninguna prohíbe a la vez μ, la dimensión 4, QQQL y uude con rango up 3 por fase. En 18 de ellos ninguna γ pasa el filtro de entrada, que es una preferencia nuestra;
* **el mejor por operadores es 34D17760649D** (R7494): 192 γ dejan solo uude, pero con cualquiera de ellas conservada quedan sin masa de 2 a 4 tipos de pares extra a todo orden. Después 78:36, 440EEF657688 y 78:68 (dejan QQQL y uude).

Ordena, no aparta. No excluye una simetría de orden 8, con otro H_d o que no sea un automorfismo de la red. La parte 2 (contenido 10 a 8 vevs) no se hizo. En cuatro contenidos hay campos repetidos con el mismo vector y la base de las copias es una elección.

## 197. R7480 a R7489, R7720 a R7722: la prueba a todo orden en E62FC0CF2572 y los demás

Rama `local-allorders-scan`, un código, con reglas propias que calculan los invariantes ocultos de verdad (R7489: sin el defecto de la sección 193).

* **Un defecto propio, corregido (R7481):** la regla de la involución usaba el peso más alto de cada multiplete cargado; debe usar las componentes cuyas cargas suman cero. En 0D0A9B9832EE prohibía 36 acoplos cúbicos exactos no nulos, los seis tops entre ellos.
* **E62FC0CF2572 (R7482):** con todo corregido sigue sin conjunto en sus tres clases (árboles completos de 193 165 y 188 213 nudos; en la de 54 campos un par no tiene masa hasta 8 vevs). R7461, R7465 y R7466 dejan de estar «sin confirmar». Vale bajo las hipótesis del teorema C (R7584, *heuristic*). R7450, R7451, R7453, R7454, R7456 y R7463 se calcularon con las entradas viejas y **no se han repetido**; R7463 hay que recontarla.
* **0D0A9B9832EE (R7483):** ningún grupo de sus 64 caracteres tiene conjunto. No choca con `local-parity-ceiling`, cuyos conjuntos solo cumplían la condición F necesaria.
* **0EF54B38C4FD y F73D172E8E3C (R7484, R7485):** sin decidir, los árboles no terminan.
* **F73D172E8E3C, el conjunto de 30 vevs (R7720 a R7722):** no es un vacío. A grado 8, D = 0 empuja vevs a cero y no sale ningún cero en 12 arranques; a grado 9 sobran una ecuación (15 contra 14); a grado 10, siete. La autora retira su frase de que «aguanta un grado más».
* E7640B694C90 y FB6C0481D80E: la prueba no se aplica; abiertos (R7486). Los dos puntos de la clase 18 se comprueban en la otra máquina (R7487): R7467 queda resuelto a favor de los puntos.

«Cerrado» cubre masas hasta 8 vevs y Yukawas hasta 7, coeficientes genéricos y un carácter por grupo. Sin decidir no es imposible.

## 198. Estado y correcciones de esta tanda

**Vacíos buenos: ninguno. Ningún punto pasa todas las pruebas.**

| estado | contenidos | por qué |
|---|---|---|
| abierto, con todas sus comprobaciones en dos códigos | 551D40AD725A, carácter 39, grado 7 | sección 192: 5 elegidos contra 11 de 13 en un tercio de los sorteos; neutrinos fallan; no pasa de grado 7 |
| abierto, con vacío certificado hasta grado 10 en la W completa | B565D9970A05, clase 18 | sección 194: el vacío aguanta (3 a 4 de 12); el mejor punto cae a 3 de 12 con 40 elegidos |
| abierto, sin conjunto a todo orden bajo hipótesis | E62FC0CF2572 | sección 197 |
| sin decidir | 0EF54B38C4FD, F73D172E8E3C (su conjunto de 30 vevs no es un vacío), contenido 10 | sección 197 |
| ordenados por su mejor γ, ninguno apartado | 34D17760649D, 78:36, 440EEF657688, 78:68 y los demás de la sección 196 | sección 196 |
| apartado con motivo que hay que repetir | B8CDD4279DA2 | «siempre queda un par L sin masa» se calculó con el atajo (sección 193) |
| apartados con motivo E o M, sin cambios | 28, S5c | la cadena del 28 no usa la regla I |

**Correcciones.** R7326: su W era toda sorteada (R7610); la fila de 551D40AD725A de la sección 186 se sustituye por la sección 192. R7604 lleva la nota. R7594: 6 de 12 pasa a 3 de 12 (primer código, W completa) y 5 de 12 (segundo código); los dos números quedan en el título. R7250: 9 filas caídas, no 10. R7461, R7465, R7466: confirmados por repetición. R7570 a R7573: signo fijado. 82 resultados con el aviso de la regla I. Ningún estado sube ni baja; `impact` de R7326, R7594, R7461 y R7250 solo lista resultados que ya llevan el aviso o que se registran hoy con él.

**Dudas que quedan escritas.** (1) R7492 se registra *heuristic*, aunque su lista de 18 es exacta. (2) B8CDD4279DA2 sigue «apartado» en el mapa con el motivo bajo aviso; con la regla del 25 de diciembre podría pasar a «en reserva» cuando se repita. (3) R7574 y R7576 siguen *numerical* (duda de la tanda anterior). (4) La tabla de masas «completa» de la clase 18 no lo es (R7642).

**En marcha, sin conclusiones aquí:** `c14c-chosen` (C14C91A0588D), los umbrales de cuerda de 551D40AD725A y `local-wide2-chosen`. **Parado o parcial, sin integrar:** la segunda parte de `local-mu-nogo`, `local-parity-ceiling`, `local-lean-fine`, `local-other-torsions`, `local-det192-filters`, `local-wide2b`, `local-wide-20`.

## 199. R7673: CORRECCIÓN. El punto de grado 7 de 551D40AD725A era un cero del W sorteado

*Numérico, un código (`structure_551d.py`, Monte Carlo de un solo método). Informe `agents/opus-5.5-high/reports/551d-structure.md`.*

La sección 192 daba el punto de grado 7 del carácter 39 como «5 elegidos contra 11 de 13, con dos códigos». Los dos códigos comprobaban el mismo punto sobre **el mismo W**, y en ese W los coeficientes de grado 5 o más eran sorteos. `551d-structure` ha calculado los diez coeficientes de grado 5 del contenido (no estaban):

| monomio | valor (unidades de `exact_higher`) |
|---|---|
| (1,0)(56,0)(70,1)(123,0)(131,0) | 2,809 |
| (2,0)(20,0)(33,1)(60,0)(80,0) | 3,970 |
| (2,0)(28,1)(48,0)(73,0)(80,0) | −1,447 |
| (3,0)(28,1)(48,0)(72,0)(80,0) | 2,528 |
| (20,0)(35,1)(79,0)(90,0)(112,0) | 3,969 |
| (23,1)(27,2)(54,0)(56,0)(111,0) | −3,543 |
| (23,2)(35,1)(79,0)(90,0)(101,1) y (23,4)(35,1)(79,0)(90,0)(101,0) | 3,976 y −3,976 (atados por la raíz oculta) |
| (70,1)(79,0)(123,0)(124,0)(131,0) | −5,611 |
| **(0,5)(56,0)(69,0)(123,0)(131,0)** | **0,0006 ± 0,0012** (4 × 2·10⁷ muestras; su compañero de control, 2,806 ± 0,001) |

Con el décimo compatible con cero, la ecuación F del campo apagado (0,5) tiene hasta grado 7 un solo término, (69,0)(112,0), con coeficiente exacto −1: obliga a apagar (112,0) o (69,0). El punto guardado la equilibraba con un coeficiente sorteado 0,467 − 1,295i. **El punto no es un cero del W de la cuerda hasta donde este se conoce.** El número «5 contra 11 de 13» queda **suspendido**: vale para el W sorteado y no se ha rehecho con el real. Que el décimo coeficiente sea cero exacto es una conjetura; ninguna regla nuestra lo explica.

Alcance: llevan la nota con fecha R7613 a R7619, R7647, R7648, R7713 a R7719 y R7740 a R7745 (22 resultados); R7615, R7648 y R7745 también en el título. Ningún estado cambia: lo que dicen esos registros sigue siendo cierto del W sorteado. Los resultados de esta tanda sobre ese punto (R7650 a R7659, R7750 a R7753, R7766 a R7775) llevan la etiqueta «W sorteado». El descenso con los diez coeficientes calculados y los 76 ceros fuera está en marcha (`551d-real`, R7680 a R7689) y no entra aquí.

## 200. R7670 a R7678, R7767, R7790 a R7798: lo que da la estructura de 551D40AD725A sin ningún sorteo

*Simbólico (enteros exactos) donde se dice; el resto numérico. Un código para R7670 a R7678; R7767 y R7790 a R7798 son de la otra sesión, con el segundo código.*

* **76 ceros exactos de 1045 monomios (R7672, simbólico).** La regla de sumas de niveles anula 0, 5, 6, 20 y 45 monomios de W de grado 5 a 9. Control sobre los 651 cuárticos exactos: 0 ceros falsos, 21 acertados, 42 ceros que la regla no ve (es cota inferior). Uno de los seis monomios de las 12 ecuaciones de grado 8, B = (35,1)²(48,0)²(57,0)²(73,0)², es cero. Grado 10 (2780 monomios) sin barrer.
* **Ninguna obstrucción exacta del contenido (R7670, R7671, R7675, R7676).** Ningún subconjunto de los seis monomios fuerza la pérdida de rango de Q o de d. El decisivo es A = (3,0)(35,1)(48,0)(61,1)(64,0)(111,0)(113,0)(123,0): si su coeficiente no es cero hay que apagar uno de sus ocho campos, y cuatro son los únicos que dan masa al triplete W3 y al octete. Ninguno de los 22 arreglos mínimos con cono D pasa la prueba de toro a grado 10 (12 a grado 8, 2 a grado 9). La prueba de toro es un argumento propio, escrito y no formalizado; es condición necesaria. El teorema C de R7584 no se aplica tal cual: la forma del grupo se cumple, H1 y la genericidad no.
* **Dos soportes con simetría R exacta admiten masa para todas las parejas (R7676, numérico, lista incompleta).** De 300 soportes máximos, 138 tienen cono D; 2 conservan todas las parejas y 5 las de quarks, y ninguno con términos de hasta 8 vevs. Sus ecuaciones F de campos apagados no se han resuelto: no se demuestra ni existencia ni ausencia.
* **Solo queda la paridad de materia (R7674, simbólico).** Los 38 vevs no dejan ninguna otra simetría, ni aproximada por encima de |vev| 0,01. Las jerarquías vienen del orden (número de vevs) y de ocho vevs pequeños, que son elegidos.
* **Las jerarquías de Yukawa son estructura, no sorteo (R7677).** Con coeficientes de módulo 1 y tres fases de control salen las medianas publicadas: yu (0,891; ~6·10⁻⁴; 1,5·10⁻⁷), yd (0,0101; ~3·10⁻³; ~5·10⁻¹⁰), ye (1,2·10⁻³; ~10⁻¹⁴; ~10⁻²⁶), μ 2,7·10⁻⁸. Sin los siete vevs menores que 10⁻⁴, μ y la masa del down son cero con todos los términos hasta grado 10; a grado 7 los dos dependen de un solo campo, (64,0). Dados los vevs: reproducido, no predicho.
* **Neutrinos (R7678).** Nada los prohíbe: la matriz de Majorana de los 60 estados impares tiene rango genérico 60 desde 6 vevs.
* **Octete y W3 comparten sus monomios de masa (R7767, R7790; estructural).** Las dos listas son idénticas: 106 monomios hasta grado 10 en el carácter 39; a nivel de contenido 128 hasta grado 7 en 551D40AD725A y 189 en B565D9970A05; en 0D0A9B9832EE difieren (55 y 49); C14C91A0588D no tiene esos estados. El único coeficiente conocido (grado 4) es igual para los dos con 11 cifras; que lo sean a todo orden es una conjetura (R7775).
* **Consecuencia para la unificación, en el vacío sorteado (R7766, R7768 a R7774; etiqueta «W sorteado por debajo de grado 6, vacío guardado»).** El ajuste pide el octete entre 3,5 y 6,75 décadas por encima de W3 si m_S es al menos la que pide el protón de dimensión 5 (0 a 6,75 con m_S libre). En el punto guardado solo un monomio está encendido, (3,0)(35,1)(48,0)(111,0), y el cociente W3/octete es de orden uno a lo largo de las 14 direcciones planas complejas. Sin nada reajustado las fuerzas fallan por 1,38 (m_S libre) o 4,40 (m_S del protón); ajustadas a mano, 0,04 a 0,05; lo mejor alcanzable sin elegir, 0,40 o 3,3. **La unificación no puede salir de esa rama sin elegir las dos masas.**
* **No es un bloqueo del contenido (R7794, R7795, R7797).** Solo con reglas de selección, y sin aplicar la regla de niveles ni la proyección oculta: con los pares d, L, e y Q como palancas el fallo mínimo es 0 en los cuatro contenidos leídos, también con octete = W3 y m_S ≥ 10¹¹ GeV. Con solo octete y W3 no basta ningún cociente hasta 8 décadas (3,99 y 3,64). Ordena rutas; no aparta nada.

Página «predicho, elegido, desconocido»: sección 5 del informe. Elegido: el carácter 39, el soporte de 38 campos, los módulos de los vevs y el sorteo con que se halló el punto. Desconocido: los coeficientes de A, C, D, E, F y de todo grado ≥ 6.

## 201. R7660 a R7669, R7709, R7756 a R7765: la clase 18 de B565D9970A05 rehecha, con dos códigos

*Numérico. El vacío y once de doce comprobaciones, dos códigos; masas, descenso y cuenta por sorteo, un código cada número.*

* **Las tablas coinciden (R7709, R7660).** Con `RULE_I=exact` los dos códigos dan el mismo veredicto en 33 612 monomios de W y 177 736 términos de 17 tensores: 0 diferencias. La tabla completa del primer código tiene 164 892 filas; entran los 3880 términos que faltaban (R7642, cerrado) y salen 803.
* **El vacío de grado 10 está certificado por dos códigos (R7663, R7757).** Primer código: cero de la W completa en cinco sorteos y con las dos leyes (diez certificados, V de 10⁻⁶⁵ a 10⁻⁵⁸ en 113 bits, 24 de 24 generadores ocultos). Segundo: cero de tres W completas construidas por él (V de 2·10⁻⁷² a 10⁻⁷¹ en 70 cifras, 66 campos, 64 direcciones planas reales). El comprobador del primero dice SÍ sobre los certificados del segundo.
* **La cuenta (R7664, R7763).** 40 números elegidos (20 módulos complejos). De doce comprobaciones con μ en la ventana 10² a 10⁴ GeV pasan 4, 5, 6, 6, 6 (módulos 0,5 a 1,5) y 4, 5, 7, 7, 5 (log-uniforme 1/3 a 3) según el sorteo; **en todos los sorteos pasan 3**: el H_u ligero es el del top (y_t = 0,79), los pares Q, d y octete tienen masa, los pares e tienen masa. En la forma del segundo código (μ ≤ 10¹⁰ GeV): **4 de 12**. Fallan siempre: fuerzas (2,6 a 3,4; los umbrales de cuerda las mueven 0,16 como mucho, R7665, R7759), protón de dimensión 6 (19 a 20 décadas sobre el límite), jerarquía up (up/top 10⁻¹⁴), bottom/top y el neutrino.
* **Neutrino: misma naturaleza en los dos códigos, valor no reproducido (R7666, R7762).** En 50 cifras los 52 fermiones neutros impares tienen masa y los neutrinos son de Majorana; el «Dirac de 100 a 300 eV» de `exact-higher` era el umbral 10⁻¹³ de la doble precisión. Valor: 5·10⁻⁶ a 0,012 eV (primer código, N N hasta grado 10, 48 sorteos, ninguno en la ventana) contra 0,012 a 0,089 eV (segundo, N N cortado en grado 8). **No es un número convergido.**
* **Lección (regla desde hoy).** Toda cuenta de estados «sin masa» se hace en multiprecisión. El «par L sin masa» era un segundo par de Higgs de 2·10⁵ a 4·10⁶ GeV, a caballo del umbral 10⁻¹².
* **Descenso (R7667, R7668).** 20 módulos complejos; las cantidades que fallan tienen rango completo sobre el conjunto plano (no excluido por cuenta, primer orden). El descenso baja el coste (27-29 a 16-21 con el top exigido en los seis sorteos de masas) y **no sube la cuenta**: empata en 4 de 12, con μ fuera de la ventana y mayor vev 0,60.
* **Herramientas (R7661, R7662, R7764, R7765).** `b565_degree9_check.py check` leía Q y ξ en doble precisión y decía NO sobre ceros verdaderos: arreglado. `b565_descent_zeros.py apply` quita ceros por número de fila y falla sobre una tabla rehecha: usar `b565_redo.py zeros`. `s551d_second.Full` era demasiado estricto con una raíz oculta con hipercarga (4607 monomios aquí); 551D40AD725A no tiene ninguna. `exact-higher` no guardó ni su W completa ni sus puntos más allá de doble precisión; `b565-redo` guarda coeficientes y puntos con 51 cifras.
* **Otras clases (R7669).** Techo de las 25 clases reproducido (35 de 35 filas). Paseos de cinco minutos: clase 4, un cero certificado de grado 8 con d, W3 y octete sin masa; clases 3 y 7, sin cero certificado. No encontrado, no excluido.

## 202. R7726 a R7738: el barrido ancho de la otra sesión, con W sorteado hasta grado 8

*Numérico (fuerzas y protón, heurístico). Un código, sin comprobar por nadie más. **Etiqueta de toda la sección: W sorteado**, con coeficientes genéricos de orden uno en todos los grados y ningún coeficiente exacto. `local-real-w` (R7776 a R7789) lo está rehaciendo con cúbicos y cuárticos exactos y reglas de ceros; está en marcha y no entra aquí.*

| contenido, carácter | cero | reproducidos de 13 | elegidos | qué falla |
|---|---|---|---|---|
| 0EF54B38C4FD, 16 | certificado, V 9·10⁻¹²³ | **10, en 4 de 4 sorteos**, las 13 evaluadas | 9 masas + 3 comunes = 12 (40 direcciones planas aparte) | protón por tripletes, rango up 1, neutrinos (Dirac de 1 a 240 GeV) |
| 34D17760649D, 43 | certificado | 8 (neutrinos sin calcular) | 14 + 3 = 17 | ninguna Yukawa hasta 5 vevs |
| 0D0A9B9832EE, 41 | certificado con convergencia lineal (4 de 5 candidatos; R7737) | 7 a 8 (neutrinos sin calcular) | 3 + μ + 3 = 7 | fuerzas, rango up 2, bottom/top |
| E62FC0CF2572, 24 | certificado | 6 a 8 | 5 + μ + 3 = 9 | fuerzas, protón por tripletes, tau/bottom |
| F73D172E8E3C, 76 | certificado | 6 a 7 | 5 + 3 = 8 | fuerzas, protón por tripletes, rango up |

* El punto de 0EF54B38C4FD **no continúa a grado 9** en su soporte (0 de 8 arranques; no encontrado). Su μ sale de 3·10⁻⁷ a 2·10⁻⁶ GeV y habría que subirlo a mano (un elegido más). 20 de sus 59 singletes impares no tienen masa de Majorana hasta 6 vevs, en 50 cifras (R7736).
* **La mayoría de los ceros no tiene el grupo del Modelo Estándar (R7727):** exactamente ese grupo en 5 de 15, 7 de 51 y 2 de 64 ceros guardados. En 0EF54B38C4FD no se halló un cero con rangos 3, 3, 3 y el grupo correcto (R7734; observación sobre unos 60 ceros).
* Los tres ceros probados siguen a grado 9 solo como ceros distintos (R7732). E7640B694C90, FB6C0481D80E, E16B8B00F3E2 y el contenido 10, sin calcular.
* Dos defectos del código heredado de `local-allorders-scan`, arreglados (R7733): un factor 12 por factor oculto en los términos con un multiplete oculto, y segundos miembros de D tomados de un ajuste.

## 203. R7630 a R7639: C14C91A0588D con B + L − 2Y

*Numérico, un código (el comprobador es del mismo autor). R7633 simbólico; R7638 heurístico.*

* W exacto hasta grado 4 (174 cúbicos, 448 cuárticos), sin simetría W → −W; quitar la regla I no cambia W y añade 1493 filas a los tensores. W es cuasi-homogéneo hasta grado 9 y deja de serlo a grado 10.
* Ceros certificados a grado 7, 8, 9 y 10; mejor punto de grado 10 con 18 de 18 generadores ocultos rotos, V = 6·10⁻⁷⁰.
* **La entrada «8 de 13» baja a 7 de 13 con 3 elegidos** (100 de 100 sorteos); 8 de 13 con 8 elegidos (cinco masas de pares a mano). μ ≈ 10⁻⁹ GeV pasa el umbral escrito y debe leerse como fallo: hay que corregir el umbral.
* **Las masas de R7222 y R7532 usaban términos más allá del orden consistente** (R7636). A orden consistente, en los 859 ceros certificados quedan al menos cuatro pares sin masa. No hay obstrucción exacta: 744 soportes pasan las pruebas de un solo término y de D.
* El generador sin romper de 17 de los 18 puntos de grado 7 es una U(1) oculta más 1,5·T₃ de la SU(2) oculta, **bajo la que quarks y leptones tienen carga** (R7635): esos puntos quedan excluidos por experimento, como puntos. Se rompe con un vev del doblete (42,0/1).
* Neutrinos: Dirac, 7·10³ eV como poco. Los dos vacíos guardados de la clase «154» no se reproducen (R7639).

## 204. R7650 a R7659, R7746 a R7753, R7793: la subida de 551D40AD725A y los umbrales de cuerda

*Numérico. La subida, un código y un sorteo de W, **sobre el W sorteado** (sección 199). Los umbrales: fórmula cerrada e integral directa, una sola función de partición.*

* **Por qué el punto se para en grado 8 (R7650, R7651; enumeración exacta).** Hasta grado 7 el soporte de 38 campos no tiene ningún monomio de W entero encendido; a grado 8 aparecen dos, y seis monomios dan las 12 ecuaciones de un término. Quitarlas pide cambiar 3 campos a grado 8, 2 a grado 9, 1 a grado 10; 4 para los tres grados a la vez (31 conjuntos, 9 con punto D-plano).
* **Ceros certificados a grado 8, 9 y 10 (19, 15, 11; V < 10⁻⁵⁹), ninguno con todas las parejas masivas (R7654, R7655):** como poco 3, 4 y 3 sin masa. De 584 soportes limpios, 16 dan masa a todas antes de resolver F y ninguno después. No encontrado.
* **Mejor punto certificado de grado 10: 5 elegidos contra 6 de 13**, en 200 de 200 sorteos con las dos leyes (R7658). A grado 7, con tablas completas y umbrales: 11 de 13 en el 32,5 % y el 16,5 % (R7659, suspendido).
* **Neutrinos del punto de grado 7 en 50 cifras (R7656, R7657):** exactamente 2 N sin masa y estados de 110 a 810 eV, 40 de 40 sorteos. Con términos de 6 y 7 vevs (tendencia) todos los N pesan y el más pesado queda en 5·10⁻⁴ a 1,3·10⁻² eV.
* **Umbrales a un lazo en el punto del orbifold, Δ/k para color, débil, hipercarga (R7746, R7748, R7793):** 551D40AD725A −6,65713273, −6,27655853, −6,82010302 (b = 10, 11, 77/3); B565D9970A05 −4,93337448, −5,09642232, −5,50411946 (8, 10, 58/3); C14C91A0588D −4,55064579, −4,41464335, −4,50149880 (4, 8, 68/3; ya publicado); 0D0A9B9832EE −2,60025148, −2,56625087, −3,20762406 (7, 8, 68/3; solo fórmula). Fórmula e integral coinciden a 3·10⁻⁹. El término h = 1/2 de R6671 se confirma por primera vez en un modelo (R7749).
* Casi iguales para las tres fuerzas: mueven la constante de la cuerda (x sube 0,55) y poco más. Las fuerzas de 551D40AD725A siguen pasando con ellos en 200 de 200 sorteos, con las dos masas elegidas (R7750). **Límite: son los del punto sin vevs, no los del vacío.**

## 205. Clasificación «elegidos contra reproducidos» a 26 de diciembre

Regla del dueño (25 de diciembre): nada se descarta por tener números elegidos; solo apartan el experimento y la consistencia matemática. La columna nueva dice **qué W se usó**, porque hoy un número ha caído por eso.

| contenido y punto | elegidos | reproducidos | W usada | códigos | nota |
|---|---|---|---|---|---|
| 551D40AD725A, carácter 39, grado 7 | 5 | 11 de 13 en el 34 % y el 20 % de los sorteos según la ley (32,5 % y 16,5 % con tablas completas y umbrales) | real hasta grado 4; **sorteada desde grado 5** | dos | **SUSPENDIDO:** no es cero con los grado 5 calculados (sección 199, un código); `551d-real` en marcha |
| 0EF54B38C4FD, carácter 16, grado 8 | 12 (y 40 direcciones planas) | 10 de 13 en 4 de 4 sorteos | **sorteada entera** | uno | no continúa a grado 9; `local-real-w` en marcha |
| 34D17760649D, carácter 43, grado 8 | 17 | 8 de 13 (neutrinos sin calcular) | sorteada entera | uno | ninguna Yukawa |
| 0D0A9B9832EE, carácter 41, grado 8 | 7 | 7 a 8 de 13 (neutrinos sin calcular) | sorteada entera | uno | `local-real-w` en marcha |
| C14C91A0588D, clase 177, grado 10 | 3 (8 con cinco masas) | 7 de 13 (8) en 100 de 100 | real hasta grado 4 y regla de ceros; resto sorteado | uno | μ ≈ 10⁻⁹ GeV: léase como fallo |
| E62FC0CF2572, carácter 24, grado 8 | 9 | 6 a 8 de 13 (neutrinos sin calcular) | sorteada entera | uno | |
| F73D172E8E3C, carácter 76, grado 8 | 8 | 6 a 7 de 13 (neutrinos sin calcular) | sorteada entera | uno | |
| 551D40AD725A, mejor punto de grado 10 | 5 | 6 de 13 en 200 de 200, dos leyes | real hasta grado 4; sorteada desde grado 5 (un sorteo) | uno | quedan 3 parejas sin masa |
| B565D9970A05, clase 18, vacío de grado 10 | 40 | 3 de 12 en todos los sorteos (4 a 7 según el sorteo); 4 de 12 en la forma del segundo código | real hasta grado 4, más 106 valores y 30 ceros de grado 5 y 6 (primer código); el segundo sortea desde grado 5 | dos (vacío y once de doce comprobaciones) | el mejor certificado y el que menos reproduce |

Las cuentas no son idénticas entre filas (doce o trece comprobaciones; protón como cota en el barrido ancho; neutrinos sin calcular en cuatro filas). Ninguna fila pasa todo.

## 206. Estado y correcciones de esta tanda

**Vacíos buenos: ninguno.** Todos los contenidos de la sección 205 quedan **abiertos**; ninguno se aparta.

**Correcciones.** (1) Sección 192 y sus 22 registros: el número de 551D40AD725A queda suspendido (sección 199). (2) R7222, R7532, R7223, R7224: masas leídas más allá del orden consistente (R7636); R7222 y R7532 lo llevan en el título. (3) R7627, R7594, R7628: el número de referencia de la clase 18 es R7664; el neutrino de Dirac era un artefacto. (4) R7642: cerrado por R7660. (5) R7720: nota por los dos defectos de R7733. Ningún estado cambia; `impact` de R7615, R7222 y R7594 solo lista registros que hoy llevan la nota.

**Dudas que quedan escritas.** (1) R7673 es de un código y un método: la suspensión del punto de dos códigos descansa en un cálculo sin repetir. (2) R7671 se registra *numerical* aunque su prueba de toro es un argumento propio no formalizado. (3) R7728, R7729, R7735 se registran *heuristic* (fuerzas y protón), R7797 *heuristic* (es una lectura). (4) La lectura «el factor 12 de R7733 solo cambia la normalización del sorteo» es del integrador, sin comprobar. (5) El umbral de μ de la lista de comprobaciones deja pasar μ ≈ 10⁻⁹ GeV: hay que añadirle un suelo. (6) Siguen las de la sección 198: B8CDD4279DA2 apartado con motivo bajo aviso; R7492; R7574 y R7576.

**Bloques de identificadores.** R7680 a R7689: `551d-real` (en marcha). R7690 a R7699: `551d-origin` (en cola). R7776 a R7789: `local-real-w` (otra sesión, en marcha). Siguientes: la otra sesión R7800 a R7899; esta, R7900 a R7999.

**En marcha, sin conclusiones aquí:** `551d-real`, `local-real-w`. **Parado o parcial, sin integrar:** lo mismo que en la sección 198.

## 207. R7680 a R7689: 551D40AD725A con el W real hasta grado 5. El punto antiguo muere; hay otro cero a grado 7 y a grado 8

*Numérico salvo R7681 (simbólico, enteros exactos). Un código y un autor; el certificado es solo de mpmath (80 cifras). Informe `agents/opus-5.5-high/reports/551d-real.md`. **Etiqueta de toda la sección: W real hasta grado 5** (los diez coeficientes de grado 5 de la sección 199, el nulo en cero, y los 76 ceros de la regla de niveles fuera); el grado 6 en adelante de W y los términos de masas y Yukawas de grado total 5 o más siguen sorteados, con dos leyes (A: módulo uniforme de 0,5 a 1,5; B: logarítmico uniforme de 1/3 a 3), salvo el término de masa del octete y de W3.*

* **El punto guardado no es un cero (R7680).** Con los diez coeficientes calculados hay que apagar (112,0) o (69,0), como anunciaba la sección 199. No depende de ningún sorteo.
* **La rama con (69,0) apagado (R7681, simbólico).** Los términos D obligan entonces a (27,2), (59,2) y (76,2) a valer cero exacto (programas lineales con cargas enteras; rango entero 13). Queda un soporte de 34 campos y **una U(1) oculta sin romper**. Ningún estado con carga del Modelo Estándar la lleva. Catorce singletes impares N sí: 5 con carga +1 y 9 con −1. Un término de masa empareja +1 con −1, así que al menos 9 − 5 = 4 quedan sin masa **a todo orden** mientras esa U(1) siga sin romper. La otra sesión lo recuenta desde las cargas con su lista de campos, quitando antes las direcciones comidas: 4 contra 8 (R7827). Es un vector oculto sin masa y cuatro fermiones neutros sin masa fuera de la puntuación: **pregunta abierta, no defecto**; su efecto en la nucleosíntesis no lo ha calculado nadie.
* **Cero certificado a grado 7 (R7682).** V = 1,7·10⁻¹⁵⁶ con 80 cifras, 34 campos, 15 de 16 generadores ocultos rotos, mayor vev 0,357, 20 direcciones planas reales no gauge. Sigue siendo cero a ±2σ de los coeficientes de grado 5 (se mueve 0,001 como mucho). En otros seis sorteos de W hay cero en el mismo soporte, en doble precisión y sin certificar.
* **La cuenta (R7683).** **5 números elegidos** (acoplo de la cuerda, m_S, ajuste electrodébil, masa del octete, masa de W3) **contra 11 de 13 reproducidas en el 5 % (ley A) o el 15 % (ley B) de los sorteos de masas**; 10 (A) o 9 (B) en la mitad; 12 o 13, nunca. A ±2σ de los coeficientes de grado 5 baja a **10**: μ ≤ m_S era fruto del descenso y no es robusto. y_t = 0,891; charm/top 2,4·10⁻⁴; up/top 1,5·10⁻⁷; bottom/top 0,011; tau/bottom 0,13. Aparte, sin sumar: las 20 direcciones planas y las elecciones discretas (rama, sorteo, variante).
* **Lo que falla ahí.** El neutrino, en 20 de 20 sorteos: 5 N sin masa (4 exactos) y un estado de Dirac de 1700 a 4400 eV (A) o 1160 a 8300 eV (B). **El electrón no tiene masa a orden 7** (e/tau = 10⁻⁹¹ en multiprecisión; la doble precisión daba 2,5·10⁻²⁶).
* **El neutrino del punto antiguo era real (R7686).** En el punto antiguo, con su W sorteado, la multiprecisión da 2 N sin masa exactos y un par de Dirac de 150 a 830 eV: no era un artefacto del umbral.
* **Octete y W3: los dos coeficientes de grado 6 son iguales (R7685).** El único término de masa de los dos con 8 vevs o menos es (3,0)(35,1)(48,0)(111,0). Su coeficiente, por Monte Carlo (2 semillas, 10⁶ muestras), es μ = −7,040 ± 0,031 para los dos, iguales muestra a muestra (diferencia 10⁻¹⁵: es el mismo integrando); en la tabla, −9,89. Luego m_W3/m_octete = 1 hasta 8 vevs y responde a R7775 a ese orden. **Aviso (R7808):** el signo de un coeficiente de seis campos depende del orden de los campos en el Monte Carlo y hay que fijarlo con la identidad gauge; lo establecido es la igualdad, no el signo. Con el valor calculado el octete y W3 suben una década y el residuo de fuerzas sin reajustar empeora de 1,5 a 2,3.
* **La otra rama, con (112,0) apagado (R7684).** 37 campos, cero certificado, pero **una pareja d sin masa exacta a orden 7**; 9 de 13; sin cero a grado 8.
* **Grado 8 (R7687).** Cero certificado a 0,056 del de grado 7, con (64,0) y (113,0) apagados (V = 2,9·10⁻¹⁶¹; W3 y el octete conservan su masa). Sin descenso propio: **8 de 13**. Fallan el protón de dimensión 5 y 6, up/top (2,5·10⁻⁹) y el neutrino. Allí el acoplo de Dirac a los cuatro N protegidos es exactamente cero y el balancín daría 0,001 a 0,005 eV; esa lectura alternativa es heurística y no se suma.
* **Grado 9 y 10 (R7688, R7689).** A grado 9 no se ha encontrado cero. A grado 10 solo ceros en doble precisión que apagan de 2 a 12 campos más y pierden el top o dejan parejas sin masa: no es el mismo vacío. Búsqueda sin éxito, no imposibilidad; los rangos son genéricos, no con los coeficientes reales.

Qué ya no depende del sorteo: qué campos hay que apagar, la U(1) sin romper y sus 4 N, la pareja d sin masa de la otra rama, W3/octete = 1. Qué sí: la posición del cero y todas las demás masas.

## 208. R7813 a R7829: la otra sesión sobre ese punto. El cero confirmado, y un punto donde las fuerzas se unen sin ajustar nada

*Numérico; R7821 simbólico (reglas de selección y coeficientes a un lazo); R7816 y R7818 heurísticos. **Un código** (el segundo de 551D40AD725A y un guion que desciende de él). Informes `local-551d-unify.md` (segunda adenda) y `local-551d-levers.md`. Misma etiqueta que la sección 207, con el coeficiente del octete y de W3 puesto en el calculado, −9,89, para los dos.*

* **El cero de R7682, leído por un segundo evaluador (R7813, R7819).** El envoltorio `s551d_unify.py all` no corría sobre el certificado tal cual, contra lo que decía R7798: hicieron falta cuatro cambios en la lectura (ξ tomado del punto con 60 cifras, campos apagados mantenidos apagados, el término D de la U(1) sin romper proyectado, el coeficiente igual) y dos arreglos. Con ellos V = 2,7·10⁻⁹³, limitado por la matriz de cargas redondeada del archivo. Es una segunda evaluación del mismo certificado, no un segundo cálculo independiente del W.
* **Los tres residuos en el punto guardado (R7813).** Fallo en 1/α, con corte 0,5: nada reajustado, 2,15 (m_S libre) y 4,99 (m_S la que pide el protón de dimensión 5); octete y W3 ajustados a mano, 0,03 a 0,05; mejor punto de la línea con las masas como salen, 0,34 (m_S libre, a 2,5 TeV) y 3,12.
* **El ajuste con dos palancas queda excluido en esa rama hasta 8 vevs (R7814).** Un solo término de masa, coeficientes iguales, y las fuerzas piden un cociente octete/W3 de 10³ a 10⁶·⁷⁵. No cubre 9 vevs o más, otro soporte, ni el corrimiento de las dos masas.
* **Qué parejas pueden ser palanca (R7815, R7820, R7821).** Con todas las parejas como salen, la primera condición ya se cumple y a la segunda le faltan 3,8. Las parejas d y L actúan sobre las dos condiciones a lo largo de una misma recta (coseno 0,9998), así que no pueden aportar lo que falta: la segunda palanca tiene que ser la pareja Q, cuya masa es el vev de (56,0) por un cúbico exacto, o la masa común del octete y W3.
* **Un punto que pasa (R7824, R7825).** Dentro del soporte de 34 campos hay un cero certificado (V = 2,4·10⁻⁶⁶) donde **las tres fuerzas se unen sin ajustar nada**: fallo 0,025, con cada pareja en la masa que sale, m_S = 10¹¹ GeV (el protón de dimensión 5 pide allí solo 10⁹). Lo hace con las ocho tiradas de los coeficientes de masa probadas (0,03 a 0,17). Las palancas: (56,0) de 0,050 a 8,6·10⁻⁵ (pareja Q a 9·10¹³ GeV) y (48,0) de 0,13 a 1,8·10⁻⁷ (octete y W3 a 1,2·10¹¹ GeV). Vevs con 45 cifras en `data/s551d_levers_point_A2.json`.
* **La cuenta ahí (R7826): 3 elegidos, ninguna masa a mano, contra 8 de 13.** Fallan μ (4·10¹² GeV, por encima de m_S), el protón de dimensión 6 (5,6 veces el límite), la jerarquía up (up/top 1,7·10⁻¹⁰) y el neutrino (Dirac de 2,3 MeV). Ninguna de esas cuatro cosas estaba en el coste de la búsqueda. No es un candidato tal como está.
* **La búsqueda (R7822, R7823).** 16 casos: 2 pasan, 9 fallos certificados, 5 inservibles (el término del octete se hunde). Con campos de fuera del soporte encendidos se pierde siempre la Yukawa del top. Local y corta: no dice cuán frecuentes son esos puntos.
* **Sector neutro, contado por sectores con 40 cifras y quitando antes las direcciones comidas (R7827, R7828).** Los cuatro N protegidos no se acoplan a L H_u (el producto llevaría carga). El neutrino de Dirac del punto guardado (1,1 a 6,6 keV aquí; 1700 a 4400 eV en el primer código) es real a orden 7 y pertenece a un **quinto** N, neutro y sin proteger, sin masa solo a este orden. `s551d_checks.count` quita las direcciones comidas con vevs de doble precisión y da una masa falsa de 60 a 250 eV a un estado protegido: defecto anotado, sin arreglar.

**Pendiente:** la comprobación del punto de R7824 por el primer código con cargas exactas. Está pedida y no hecha.

## 209. R7776 a R7785 y R7800 a R7812: 0D0A9B9832EE y 0EF54B38C4FD con el W real hasta grado 5

*Numérico (fuerzas y protón, heurístico: R7782, R7783, R7810). `local-real-w`, un código; `local-real-w-second`, segundo código sobre el punto de 0D0A9B9832EE. **Etiqueta: W real hasta grado 5**; por encima quedan sorteados 197 monomios (0D0A9B9832EE, carácter 41) y 500 (0EF54B38C4FD, carácter 16), y el grado 9 entero.*

* **Coeficientes exactos (R7776 a R7778).** 0D0A9B9832EE: 123 cúbicos y 537 cuárticos (37 cero); identidad gauge con sus 24 generadores de raíz a 8·10⁻¹⁰. 0EF54B38C4FD: 135 y 347 (6 cero), identidad a 4·10⁻¹⁶, y los seis monomios de grado 5 del carácter 16 (cuatro valen Λ²/2 en forma cerrada; dos, 3,969 ± 0,008). El carácter 41 de 0D0A9B9832EE no tiene monomios de grado 5.
* **Ceros por regla (R7779).** De grado 6 a 8 la regla de imágenes anula 228 de 425 monomios en 0D0A9B9832EE y 48 de 548 en 0EF54B38C4FD. Su validez por encima de grado 5 es un argumento físico.
* **Ningún punto muere (R7780, R7781).** Los siete puntos guardados no son ceros del W real (V de 10⁻⁷ a 2·10⁻²), pero los siete se continúan hasta ceros certificados con exactamente el grupo del Modelo Estándar: dos casi sin moverse, cinco desplazados. Corrige R7737.
* **0D0A9B9832EE, carácter 41 (R7782): 7 elegidos contra 8 a 9 de 13.** 20 direcciones planas. Fallan las fuerzas, el rango de la Yukawa up (2) y los neutrinos.
* **0EF54B38C4FD, carácter 16 (R7783): 13 elegidos contra 9 a 10 de 13.** 40 direcciones planas. Su μ es **cero exacto a este orden** (10⁻⁹⁹ con 50 cifras), así que es un número elegido más; el «10 de 13 en 4 de 4» de R7735 baja a 9 o 10 porque bottom/top deja de pasar siempre. Fallan el protón por tripletes, el rango up (1) y los neutrinos. **Un código.**
* **Ninguno sigue a grado 9 en su soporte (R7785);** una búsqueda nueva con el W real halla de 1 a 4 soportes por sorteo, ninguno mejor.
* **El segundo código confirma el punto de 0D0A9B9832EE (R7805, R7806, R7809, R7812).** V = 1,713·10⁻⁶² contra 1,71·10⁻⁶²; cada número del certificado igual; el grupo sobre campos con carga es exactamente el del Modelo Estándar; 20 direcciones planas. La tabla de cúbicos y cuárticos se identifica con los estados desde la tabla sola, salvo los 1728 elementos del grupo de Weyl gauge, y coincide entrada a entrada, con signos, con una regenerada (R7802 a R7804). Masas de parejas, μ, top, rangos y cocientes coinciden. **Cuenta: 7 elegidos contra 8 a 9 de 13, dos códigos.**
* **Lo que el segundo código no reproduce.** El número de las fuerzas (3,3 a 4,2 contra 7,5 a 8,2; fallan en los dos, R7810). El sector neutro (R7811): un acoplo de Dirac de 0,01 a 2,7 GeV aquí, tres neutrinos por debajo de 10⁻⁵ eV allí; la comprobación falla en los dos por motivos distintos. Un bloque de parejas e pesadas. Sin resolver.
* **Nuevo en ese punto (R7806):** dos SU(2) ocultas quedan sin romper; no actúan sobre ningún campo con carga del Modelo Estándar. Sector ligero fuera de la puntuación, pregunta abierta.
* **Límite común:** ninguna amplitud calculada por un programa independiente. Signos y tamaños de los 29 + 92 invariantes independientes descansan en el primer código.

## 210. R7690 a R7695: de dónde salen las cargas de 551D40AD725A

*Numérico (aritmética exacta de redes sobre las definiciones guardadas); R7692 simbólico; R7695 heurístico. Un código, sin revisar. Informe `551d-origin.md`. Los registros R5032 a R5036 que cita el informe son de la rama `model/opus-5.5-b` y no están en este registro.*

* **El mecanismo (R7690).** El color es la diagonal de dos bloques A₂ que el giro intercambia (5 y 8); la fuerza débil, la diagonal de **otros** dos bloques A₂ intercambiados (1 y 7). El vector F que fija las cargas es una palabra de peso 6 del código ternario de pegado: un peso mínimo en cada uno de esos cuatro bloques y en dos bloques fijos. y² = 0 + 1/3 + 4/3 = 5/3, k_Y = 10/3 a nivel 2, y ninguna raíz lleva a la vez color y carga débil.
* **Es el pegado de tres bloques E₆ de la línea B, escrito en planos (R7692).** Cada uno de los 54 pesos mínimos de E₆ es un peso mínimo de A₂ en dos de los tres planos de A₂³ ⊂ E₆ y cero en el tercero (18 + 18 + 18).
* **El 5/3 no es evidencia en esta clase (R7691, R7693).** Los marcos se eligieron con nivel 2 y F² = 4. De los 400 modelos guardados, 304 cumplen los cinco criterios (22 son el caso de tres E₆ literal), 89 tienen el espectador en un tercer par intercambiado y 7 llegan a 5/3 a nivel 2, fuera de SU(5) y con tres familias, sin intercambio ni pegado (plegando un solo bloque E₆).
* **La estructura de cargas no fija D = 4 (R7694).** Con la misma regla de redes existe para D = 8, 6, 4 y 2, y no para D = 10; en D = 8 la única red es E₆³ con la palabra (1, 1, 1).
* **D = 4 entra a mano (R7695, heurístico):** el reparto 22 + 6, la parte derecha A₂³, el giro derecho y la lectura de familias. El giro izquierdo de 551D tiene forma 1¹⁶2⁴ sobre las 24 direcciones izquierdas, no 1²2²3²6².

## 211. R7910 a R7916: giros izquierdos de orden 6 en esa familia. Ninguna condición selecciona D = 4

*Numérico (aritmética exacta sobre redes sin desplazar); R7914 simbólico; R7916 heurístico. Un código, sin revisar. Informe `d4-left-order6.md`.*

* **La forma 6A existe en todas partes (R7911).** El polinomio de 1²2²3²6² sobre las 24 direcciones izquierdas se realiza, con un código de pegado invariante explícito, en los 15 tipos de red de D = 10, 8, 6 y 4 (5636 modelos) y en 6 de 9 en D = 2 (3 sin buscar).
* **La igualdad de niveles y la energía del vacío girado no ven D (R7914, simbólico):** dependen solo de la forma sobre las 24 direcciones (−1/6, −1/3, −1/2 en toda D).
* **Las dos lecturas de «la parte fija es el espacio-tiempo» son aritmética.** «Parte fija = D − 2» da D = 10 (existe en E₈²); «ciclos de longitud 1 = D − 2» da D = 4 por definición (la hipótesis A2 de R126).
* **Lo nuevo (R7912).** Como permutación literal de bloques A₂, la forma existe solo en A₂¹¹ (D = 4, ciclos de 2, 3 y 6; con el plano del espacio-tiempo los doce planos se reparten en ciclos de 1, 2, 3 y 6) y en A₂¹² (D = 2). En D = 4: red fija de rango 6 y determinante 3888 = 2⁴·3⁵, red coinvariante de rango 16 sin raíces, álgebra que queda SU(3) a niveles 2, 3 y 6. **No está construida como modelo.** Exigir permutación genuina es una elección, y preferir D = 4 a D = 2 es otra vez A2.
* **No lleva las cargas de 551D (R7913):** 0 de 5636 modelos conservan dos pares intercambiados y la palabra de pegado; dos pares gastan los cuatro autovalores −1 de 6A.
* **Una cota, no una selección (R7915).** Un marco 5/3 a un nivel común aparece, por plegado, solo en D = 4 entre D ≥ 4 (215 de 4943 modelos): es D ≤ 4 por el rango 10 − D de la red fija.
* **Aviso de R173:** solo 10 de los 5636 modelos tienen la red coinvariante sin raíces; en los demás el polinomio es una presentación de una permutación de bloques más un desplazamiento.

Veredicto (R7916): **D = 4 se elige, no se deriva**, también en la familia de nuestro mejor contenido. No contradice ningún registro (R126, R187, R214, R173, R254 y R398 decían lo mismo en otras familias). La permutación 2·3·6 sobre A₂¹¹ queda **en reserva**; 551D40AD725A no cambia.

## 212. Lecciones de herramienta de los segundos códigos

1. **Quitar las direcciones de Goldstone antes de contar estados neutros sin masa** (R7811, R7828). En 0D0A9B9832EE los dos códigos locales contaban 4 o 5 con una masa falsa de 10⁻¹⁰. En 551D40AD725A la cuenta por sectores (R7827) confirma los cuatro N de R7681; la de B565D9970A05 (R7666, R7762) no se ha repasado y lleva el aviso.
2. **El signo de un coeficiente de seis campos depende del orden de los campos en el Monte Carlo** (R7808). Hay que fijarlo con la identidad gauge, como se hizo con cuatro campos de giro. Afecta al signo de −7,040 de R7685, no a la igualdad.
3. **Los ceros de la regla de niveles no están comprobados por integración por encima de grado 4.** A grado 6 hay ocho ceros de la regla de imágenes sin ninguna pieza del correlador en ningún orden, en la amplitud del primer código (R7807); grados 7 y 8, sin probar. R7672 lleva el aviso.
4. **Hay ceros que ninguna regla predice.** Cuatro coeficientes de grado 6 de 0D0A9B9832EE son compatibles con cero (0,009 ± 0,014 frente a 1,32), como el décimo de grado 5 de 551D40AD725A.
5. **Todo punto guardado lleva su diccionario de etiquetas con cargas y su W.** El punto de `real-w` nombraba 21 componentes de otra manera que la lista de campos subida y no guardaba su W (R7800); el certificado de 551d-real necesitó cuatro cambios de lectura (R7819).
6. **La constante de Fayet-Iliopoulos en doble precisión** deja los D de Cartan a 4·10⁻¹⁸ con la constante exacta (R7805). Las cargas, en enteros exactos (R7682).

## 213. Clasificación «elegidos contra reproducidos» a 26 de diciembre, segunda

Regla del dueño (25 de diciembre): nada se descarta por tener números elegidos. Sustituye a la tabla de la sección 205 en las filas que repite.

| contenido y punto | elegidos | reproducidos | W usada | códigos | nota |
|---|---|---|---|---|---|
| 551D40AD725A, carácter 39, cero de grado 7 del soporte de 34 (R7683) | 5 (dos son masas a mano) | 11 de 13 en el 5 % (A) o 15 % (B) de los sorteos; 10 o 9 en la mitad; 10 a ±2σ | **real hasta grado 5**; sorteada desde 6 | uno (el cero, leído además por un segundo evaluador) | neutrino falla; electrón sin masa a orden 7; U(1) oculta sin romper |
| 551D40AD725A, mismo soporte, punto de las palancas (R7826) | 3 (ninguna masa a mano) | 8 de 13, fuerzas sin ajustar en 8 de 8 tiradas | real hasta grado 5; sorteada desde 6 | **uno**; falta el primer código | fallan μ, dimensión 6, up y neutrino |
| 551D40AD725A, cero de grado 8 (R7687) | 5 | 8 de 13 | real hasta grado 5; sorteada desde 6 | uno | sin descenso propio; sin cero hallado a grado 9 |
| 0EF54B38C4FD, carácter 16 (R7783) | 13 | 9 a 10 de 13 | **real hasta grado 5**; 500 monomios sorteados | uno | μ exactamente cero a este orden; no sigue a grado 9 |
| 0D0A9B9832EE, carácter 41 (R7812) | 7 | 8 a 9 de 13 | **real hasta grado 5** (sin grado 5); 197 sorteados | **dos** | fuerzas, rango up y neutrinos; no sigue a grado 9 |
| C14C91A0588D, clase 177, grado 10 | 3 (8 con cinco masas) | 7 de 13 (8) | real hasta grado 4 y regla de ceros; resto sorteado | uno | μ ≈ 10⁻⁹ GeV: léase como fallo |
| 34D17760649D, carácter 43, grado 8 | 17 | 8 de 13 (neutrinos sin calcular) | sorteada entera | uno | sin repetir |
| E62FC0CF2572, carácter 24, grado 8 | 9 | 6 a 8 de 13 | sorteada entera | uno | sin repetir |
| F73D172E8E3C, carácter 76, grado 8 | 8 | 6 a 7 de 13 | sorteada entera | uno | sin repetir |
| 551D40AD725A, punto antiguo de grado 7 | 5 | 11 de 13 en un tercio o un quinto | real hasta grado 4; **sorteada desde 5** | dos | **no es cero del W real** (R7680); solo vale para el W sorteado |
| B565D9970A05, clase 18, grado 10 | 40 | 3 de 12 en todos los sorteos (4 en la forma del segundo código) | real hasta grado 4 y 136 valores de grado 5 y 6 | dos | el mejor certificado y el que menos reproduce |

El primer vacío con W real hasta grado 5 **confirmado por dos códigos** es el de 0D0A9B9832EE. Ninguna fila pasa todo y ningún contenido se aparta.

## 214. Estado y correcciones de esta tanda

**Vacíos buenos: ninguno.** Todos los contenidos de la sección 213 quedan **abiertos**.

**Correcciones.** (1) Los 22 registros suspendidos de la sección 199 llevan una segunda nota con fecha: el número se ha rehecho y es R7683; siguen siendo ciertos del W sorteado. R7615, R7648 y R7745, también en el título. (2) Los 13 registros del barrido ancho (R7726 a R7738) llevan la nota de que 0EF54B38C4FD y 0D0A9B9832EE están rehechos (R7780 a R7785, R7812); R7735, R7736 y R7737 quedan corregidos por R7783, R7784 y R7780. (3) R7798 corregido por R7819. (4) R7775 apoyado a grado 6 por R7685, con el aviso del signo. (5) R7672, R7666 y R7762 llevan los avisos de la sección 212. (6) R7656 confirmado por R7686; R7766 y R7773 remiten a R7813 y R7824. Ningún estado cambia.

**Dudas que quedan escritas.** (1) R7682 y R7683 son de un código; la segunda evaluación (R7813) lee el mismo certificado. (2) El punto de R7824 no tiene comprobación del primer código. (3) R7827 y R7829 se registran *numerical* aunque su parte de cargas es exacta; R7814 se registra *numerical* y es una deducción de registros numéricos. (4) R7782, R7783 y R7810 se registran *heuristic* (fuerzas y protón), como R7735. (5) El sector neutro de 0D0A9B9832EE no coincide entre códigos. (6) El recuento de direcciones planas de R7814 (9 complejas) no coincide con las 20 reales de R7682 y R7820. (7) Siguen las de la sección 206.

**Bloques de identificadores.** Esta sesión: R7900 a R7999 (R7900 a R7909 `551d-rsym`, en marcha; R7910 a R7916 usados; R7920 a R7929 reservados para la permutación 2·3·6). La otra sesión: R7800 a R7899 (usados hasta R7829; R7830 a R7845 en marcha).

**En marcha, sin conclusiones aquí:** `551d-rsym` (soportes con simetría R exacta en 551D40AD725A) y la búsqueda de la otra sesión con μ, dimensión 6 y Yukawas en el coste.

## 215. R7920 a R7925, R7928 y R7929: la permutación 2·3·6 de A₂¹¹, construida

Informe `a2-11-build.md`. Motor exacto de R1120; un motor, un autor, sin revisar. Es lo que R7912 dejó en reserva.

**Red y pegado (R7920).** σ = (1 2)(3 4 5)(6…11) conserva exactamente 24 códigos ternarios (búsqueda exhaustiva), en dos clases de 12 según cómo actúe sobre el pegado Z₃³. El pegado con A₂³ es único en cada clase. La clase A admite el giro derecho Z3; la B, Z6-I y Z6-II **solo intercambiando dos planos derechos** (mismos autovalores). Las rotaciones Z6 plano a plano no pegan con ningún código.

**Sin desplazamiento (R7921, R7922).** Tres modelos: cierre modular < 2·10⁻¹² en 36 pares, multiplicidades enteras, N = 1, 0 taquiones, 0 anomalías. Con Z6-I y Z6-II el álgebra es SU(3)₂ × SU(3)₃ × SU(3)₆. Los tres son vectoriales, y es forzoso: −1 sobre Γ conmuta con el giro, invierte las cargas y conserva la helicidad (*symbolic*, a mano).

**Desplazamientos (R7923 a R7925).** Exhaustivo en órdenes 6, 12 y 18. A orden 6 solo h = 0 cumple la igualdad de niveles; a orden 12 las 36 clases son autoconjugadas; a orden 18 ninguna de las 240 lo es, y son 9 inequivalentes por red. Las nueve se han corrido con Z6-I y dos con Z6-II; ninguna con Z3. La clase (3,1,1) conserva SU(3)₂ × SU(3)₃ × SU(3)₆ con materia neta

3 (1,3,3) + 3 (1,3,6̄) + (1,10̄,1) + 2 (1,1,10),

la misma (conjugada) con Z6-I y Z6-II.

**Toda elección de color falla (R7929, *symbolic* sobre ese contenido).** Un homomorfismo SU(3) → SU(3)³ es en cada factor trivial, identidad o conjugación. El factor de nivel 2 no lleva materia quiral neta, así que quedan cuatro casos, contados por pesos en la prueba guardada:

| color | contenido neto de color |
|---|---|
| SU(3)₃ | 27 (3) + (10̄) |
| SU(3)₆ | 9 (3) + 9 (6̄) + 2 (10) |
| diagonal de SU(3)₃ y SU(3)₆ | 3 (15̄) + 3 (6) + 6 (3̄) + (10) |
| diagonal con uno conjugado | nada: 3 (10) + 3 (10̄) y reales |
| SU(3)₂ solo | nada |

El informe trataba las dos primeras; la cuenta a mano del coordinador sobre las diagonales queda confirmada. El modelo literal quiral queda **apartado como Modelo Estándar** y se conserva como modelo de cuerdas consistente.

## 216. R7926 y R7927: el orbifold de orden 6 de E₆³A₂² con SU(3)⁷ y tres familias netas

La clase (3,3,3) de orden 18 con Z6-I es, dividiendo primero por g⁶, el orbifold de orden 6 de la red de raíces E₆³A₂² con dos E₆ y dos A₂ intercambiados y cada E₆ roto a SU(3)³. Las dos construcciones coinciden sector a sector (656, 54, 216, 236, 216, 54), con el **mismo motor**. **No es una propiedad de la permutación 2·3·6** (R173 en un caso concreto).

Grupo SU(3)₁³ × SU(3)₂⁴, rango 14, sin U(1) anómala. De 30 pares ordenados (color, débil) con materia común, 24 tienen materia quiral con color, y en los 24 hay una hipercarga (barrido en múltiplos de 1/3, SU(2) dentro de un solo SU(3)) que deja **exactamente tres familias netas y nada más quiral**. Con los dos a nivel 2, una elección da niveles (2, 2, 10/3) y ninguna carga fraccionaria entre los 358 fermiones de Weyl sin masa; la otra da k_Y = 22/9 y 48 estados fraccionarios. Con Z6-II el mismo desplazamiento no admite hipercarga con familias completas en el barrido (R7928).

**Elegido:** la red, el giro derecho, el desplazamiento, qué SU(3) es color y cuál contiene la fuerza débil, la hipercarga. **Sin estudiar:** la ruptura de SU(3)⁷, F, D, masas, superpotencial. El 5/3 no es evidencia (R7691, R7693). D = 4 sigue elegido (R7916).

## 217. R7830 a R7837 y R7905: 551D40AD725A, puntos A2, 28, 23 y 26

**Reparación (R7830).** El lector de `s551d_unify.py` tomaba los coeficientes de W y los vevs antes de subir la precisión: los puntos certificados hasta el 26 de diciembre son ceros de W redondeado a 16 cifras (V ≈ 7·10⁻³⁴ con el exacto). A2 y 32 puntos finales reparados: V ≤ 8·10⁻⁶⁶, movidos ≤ 10⁻¹⁶, ninguna comprobación cambia. El bueno es A2 en `s551d_levers_points_quoted.json`; `s551d_levers_point_A2.json` queda sustituido. Los puntos anteriores de `local-551d-unify.md` están anotados, no rehechos. Al integrar se ha vuelto a pasar `s551d_levers_filecheck.py`: Σ|F|² entre 6·10⁻⁹¹ y 1,4·10⁻⁸⁸ en los cuatro puntos citados.

**Primer código sobre A2 y 28 (R7905).** Mismos 185 monomios; con 48π² exacto V = 4·10⁻³⁵ y refinado 7·10⁻¹⁶³ en el mismo punto; ninguna pareja sin masa en 40 de 40 sorteos por punto. **A2:** fuerzas sin ajustar nada en 40 de 40, falta 0,10 a 0,34 (el 0,03 de R7824 es el extremo favorable); 8 de 13 en 16 de 20 (ley A) y 13 de 20 (B). **28:** 9 típico, 10 en 5 de 20 con las dos leyes.

*Nota de integración sobre el 28.* Las comprobaciones 4-5 del primer código se juzgan con las masas del octete y de W3 **elegidas** y con el m_S que pide la dimensión 5. En ese recuento el 28 pasa las fuerzas y falla μ, con 5 elegidos. Con nada ajustado y m_S = 10¹¹·⁸ GeV, que es la lectura de R7834, fallan las fuerzas (1,75 a 2,44) y pasa μ (1 a 6·10¹¹ GeV): se intercambian dos comprobaciones y el total es el mismo. Leído de los cuantiles guardados, no sorteo a sorteo.

**Cinco N sin masa (R7831, R7905).** Con las direcciones comidas construidas en multiprecisión: cuatro cargados bajo la U(1) oculta (9 − 5) y sin acoplo a L H_u, y el neutro (95,0), que da el Dirac (1,1 a 6,6 keV en el cero de R7682; 1,5 a 9,1 MeV en A2). Corrige la cuenta de «cuatro exactos» y la masa falsa de 60 a 250 eV.

**Búsqueda con todo en el coste (R7833 a R7836, un código salvo el 28).** 32 finales certificados, ninguna masa a mano, ninguno pasa todo salvo neutrinos.

| punto | elegidos | de 13 | pasa | falla |
|---|---|---|---|---|
| 28 | 3 | 10 en su sorteo; 9 típico | todo de 3 a 12 menos las fuerzas | fuerzas 2,46; Dirac 1,6 MeV |
| 23 | 4 (μ a mano) | 9 | fuerzas 0,48, dimensión 5 y 6 a la vez en 4 de 8 | μ 1,6·10¹⁴ GeV, up/top 8,9·10⁻⁹, Dirac 5,3 MeV |
| A2 | 3 | 8 | fuerzas | μ 4·10¹² GeV, dimensión 6, up/top 1,7·10⁻¹⁰, Dirac 2,3 MeV |
| 26 (m_S = 4·10¹² GeV, fuera de la malla) | – | – | μ, dimensión 5 y 6 | fuerzas 0,54 por poco; up/top 3,3·10⁻¹⁰ |

**Tensión de μ con las fuerzas (R7837).** μ ∝ (3,0)(35,1)(64,0)(65,0)(131,0) y un par L ligero ∝ (61,1)(64,0)(94,0)(131,0): comparten (64,0) y (131,0). Los monomios son reglas de selección; que dominen está visto en cuatro puntos. No es una exclusión. Que el up caiga porque cae (79,0) no está derivado: es la pregunta de `551d-joint`, en marcha.

## 218. R7900 a R7904 y R7906: 551D40AD725A, soportes donde F se anula idénticamente

Informe `551d-rsym.md`. Condición: cada monomio de W tiene al menos **dos** campos fuera del soporte.

* **Refutados los dos soportes de R7676** (semillas 243 y 320): W = 0 pero hay cúbicos de coeficiente ±1 lineales en un campo apagado (R7900, exacto). Corrige a `551d-structure`, que solo miraba W.
* **Ninguno a todo orden con todo (R7901).** F = 0 idénticamente, D = 0, ninguna U(1) sobrante con campos del Modelo Estándar y masa (≤ 8 vevs) para toda pareja: ninguno. **Búsqueda completa por casos con código, no demostración formal**: filtro D en doble precisión, términos aprendidos con programa entero. Supone no nulos los términos de grado 11 a 13 que las reglas permiten.
* **Hasta grado 10, exactamente ocho** soportes maximales de 27 campos (R7902); los ocho tienen un término permitido de grado 12 y ninguno la Yukawa cúbica del top. Punto certificado V = 7·10⁻¹⁵¹: 6 elegidos contra 6 de 13 en 40 de 40 (R7906).
* **A todo orden con dos parejas cortas (R7903).** E0 a E3, F = 0 demostrado con certificados racionales exactos; E0 y E1 conservan el top. Pasan 4 de 13. Salen de 74 hallados en una muestra: **lista parcial**. Otros tres con una sola pareja corta quedan fuera, porque sus dobletes ocultos se alinean y sobrevive una U(1) que llevan quarks y leptones.
* **Un vev más** recupera a lo sumo una de las dos parejas (R7904).

Nada de esto excluye vacíos por cancelación entre términos (R7682, R7824), que siguen siendo los mejores.

## 219. El término D de la raíz oculta que faltaba en los filtros

`551d-rsym` vio que su filtro D usaba solo las 14 cargas U(1). En 551D40AD725A actúa además una raíz oculta (8 dobletes) y D = 0 pide que las longitudes de los dobletes cierren un polígono. Es la misma omisión que R7153 y R7171 encontraron en los puntos publicados. Leído el código de los demás filtros:

| registro | qué filtro | efecto |
|---|---|---|
| R7651, R7655 (`climb_551d.py`) | `flat_point` con las 14 cargas | 9 conjuntos y 16 soportes son cotas superiores; lo resuelto no cambia |
| R7670, R7671, R7676 (`structure_551d.py cone`) | programa lineal con las 14 cargas | las listas D-planas son condiciones necesarias; que ninguna pase la prueba de toro sigue en pie; las 138 son cota superior |
| R7636 (`c14c_chosen.py`) | cargas; faltan 2 raíces ocultas | 744 soportes, cota superior; los 859 ceros no cambian |
| R7682, R7687, R7824, R7830 y los certificados de `chosen_551d`, `real_551d`, `c14c` | todos los generadores | sin efecto |

Un filtro más débil solo deja pasar de más: las negativas («ningún soporte») se mantienen y las cuentas positivas son cotas superiores. Los registros de otros contenidos que ya dicen «solo Cartan» (R6942 a R6944, R6985, R7113, R7310, R7315, R7384, R7442) no se tocan.

## 220. Clasificación «elegidos contra reproducidos» a 26 de diciembre, tercera

Sustituye a la de la sección 213 en las filas que repite. Regla del dueño: nada se descarta por tener números elegidos.

| contenido y punto | elegidos | reproducidos | fracción de sorteos | W usada | códigos |
|---|---|---|---|---|---|
| 551D40AD725A, cero de grado 7 (R7683) | 5 (dos masas a mano) | 11 de 13 | 5 % (A), 15 % (B); 10 o 9 en la mitad | real hasta grado 5, sorteada desde 6 | uno (y segunda lectura) |
| 551D40AD725A, punto 28 (R7834, R7905) | 3 | 9 de 13; 10 | 11 de 20; 5 de 20 (las dos leyes) | igual | **dos** (con la nota de la sección 217) |
| 551D40AD725A, punto 23 (R7833) | 4 (μ a mano) | 9 de 13 | fuerzas y protón juntos, 4 de 8 | igual | uno |
| 551D40AD725A, punto A2 (R7824, R7905) | 3 | 8 de 13 | 16 de 20 (A), 13 de 20 (B) | igual | **dos** |
| 551D40AD725A, cero de grado 8 (R7687) | 5 | 8 de 13 | – | igual | uno |
| 551D40AD725A, lista 0 de R7902 (R7906) | 6 | 6 de 13 | 40 de 40 | el cero no depende de W hasta grado 10; masas sorteadas | uno |
| 551D40AD725A, E0 y E1 (R7906) | los comunes y dos parejas sin masa | 4 de 13 | 40 y 38 de 40 | el cero no depende de W | uno |
| 0EF54B38C4FD, carácter 16 (R7783) | 13 | 9 a 10 de 13 | – | real hasta grado 5 | uno |
| 0D0A9B9832EE, carácter 41 (R7812) | 7 | 8 a 9 de 13 | – | real hasta grado 5 | **dos** |
| C14C91A0588D, clase 177, grado 10 | 3 (8 con cinco masas) | 7 de 13 (8) | 100 de 100 | real hasta grado 4 y regla de ceros | uno |
| 34D17760649D, carácter 43, grado 8 | 17 | 8 de 13 | – | sorteada entera | uno |
| E62FC0CF2572, carácter 24, grado 8 | 9 | 6 a 8 de 13 | – | sorteada entera | uno |
| F73D172E8E3C, carácter 76, grado 8 | 8 | 6 a 7 de 13 | – | sorteada entera | uno |
| B565D9970A05, clase 18, grado 10 | 40 | 3 de 12 | todos | real hasta grado 4 y 136 valores de grado 5 y 6 | dos |

El orbifold E₆³A₂² de la sección 216 no entra: sin vacío ni masas.

## 221. Estado, correcciones y trabajo abierto

**Vacíos buenos: ninguno.** Todos los contenidos de la tabla siguen **abiertos**. La permutación literal quiral, apartada como Modelo Estándar (R7929). El modelo E₆³A₂² con SU(3)⁷, abierto.

**Correcciones a registros (29 con nota (c), ningún estado cambia).** R7676 corregido por R7900 (también en el título). R7824 a R7829: punto reparado y comprobado por el primer código; cinco N, no cuatro. R7768 a R7774, R7813, R7815, R7817, R7820, R7822 y R7823: certificados con W redondeado. R7683: Dirac 1200 a 6600 eV. R7651, R7655, R7670, R7671, R7636: filtro D incompleto. R7912 y R7916: construido.

**La otra sesión ha terminado** por orden del dueño; esta línea sigue sola. Trabajo abierto:

1. `551d-joint` (R7930 a R7939), **en marcha, sin conclusiones aquí**: si las ecuaciones obligan a (79,0) a caer; búsqueda desde el punto 26 con m_S por encima de 10¹¹·⁸ GeV en el coste; la dirección que baja la masa de Dirac; y las 9 direcciones planas complejas de R7814 contra las 20 reales de R7682 y R7820.
2. `su3-7-breaking` (R7940 a R7949), en cola: la ruptura de SU(3)⁷.
3. Sector neutro de 0D0A9B9832EE: no coincide entre los dos códigos (2c7a1b60 y b10009fa).
4. Ramas parciales de la otra sesión, paradas el 25 de diciembre y **no integradas**: `local-parity-ceiling` 2552857b, `local-lean-fine` b9c2f419, `local-other-torsions` 484f8190, `local-det192-filters` 6436fed6, `local-mu-nogo` (parte 2) 5aec7aec, `local-wide2b` 67be603a, `local-wide-20` 61763f7d.

**Dudas que quedan escritas.** (1) R7920 a R7928 son de un solo motor. (2) R7901 depende de coeficientes no conocidos de grado 11 a 13. (3) El recuento del 28 entre códigos (sección 217) está leído de cuantiles. (4) R7903 se registra *symbolic* por F = 0; su D = 0 es numérico. (5) R5032 a R5036 existen solo en `model/opus-5.5-b`. (6) Siguen las de la sección 214 no citadas aquí.

**Bloques de identificadores.** R7838 a R7899 y R7950 a R7999, libres de esta sesión; R7907 a R7909 y R7917 a R7919, sin usar; R7930 a R7949, reservados como arriba.

## 222. R7940 a R7947 y R7960 a R7969: E₆³A₂² con SU(3)⁷, de la ruptura a un vacío exacto

Informes `su3-7-breaking.md` y `su3-7-vacuum.md`; **el segundo corrige al primero**. Un autor, sin revisar.

**Contenido (R7940, R7941, R7960).** Contando vectores de la red, sin el motor: 56 vectores y 302 + 56 = 358 fermiones de Weyl, siete anomalías cero. Los dos signos de proyección, que el primer informe fijaba con anomalías, salen ahora de la función de partición. No está entre los 400 contenidos guardados; en la literatura no se ha encontrado el grupo (solo resúmenes leídos).

**Elecciones (R7942, R7943).** Doce de color, débil e hipercarga con familias completas y nada más quiral (ocho aisladas, cuatro rectas), todas con tres. La mejor: color = diag(Y₁, Ȳ₃), débil en X₃, niveles (2, 2, 10/3), sin cargas fraccionarias sin masa. Familias = triplete de X₂, gauge.

**W cúbico (R7961, *symbolic*).** W₃ = B₁B₂B₃ + Σ_i B₃[P_i, C], un solo coeficiente. det E_i y P_iE_iF_i son **cero exacto**. Por eso los puntos de R7944 y R7945 (V = 4·10⁻¹²⁶) son ceros de un W de juguete, no del modelo, y la regla R de R7947 está **refutada**. El punto especial de aquel informe es exacto solo hasta grado 13.

**Vacío exacto (R7963, *symbolic*; D = 0 *numerical*, V_D = 2·10⁻¹²³).** Encendidos los 24 neutros de A, B₁, D₂ y E₂. Sea n = n_B1 + n_E2. La trialidad de familia pide n ≡ 0 (mod 3); la regla del plano 1, n ≡ 1. Con un solo campo apagado, únicamente C, P o F₂ podrían arreglarlo, y son del sector impar, que entra a pares. Luego F = 0 a todo grado de W perturbativo; 41 certificados de retículo lo comprueban caso a caso. Grupo SU(3) × SU(2) × U(1)_Y × SU(3) oculto, cuatro direcciones planas complejas. Único entre los conjuntos cuyo F = 0 sale solo de reglas de selección (R7964), en esta lectura; no excluye vacíos por cancelación.

**En contra (R7965 a R7969).** Sin masa a todo grado: 1 Q, 1 u, 6 d, 6 e, 15 pares de dobletes, 2 octetes, 1 triplete débil y el top. Con ellos a 1 TeV, α₃ diverge hacia 400 TeV; harían falta unos 2·10¹⁵ GeV (un lazo). Primer Yukawa entre familias gauge: masas 1 : 1 : 0; el top grande ha de venir de los singletes F₁ o F₃. Romper solo la simetría R permitiría masa a todo salvo 3 e y 3 dobletes. Los operadores de protón de las familias gauge faltan, pero hay F ligeros: no hay prueba de estabilidad. Cuenta: 0 ajustados, 3 de 13.

**Nota de integración.** El SU(3) oculto **no es puro**, contra lo que dicen los títulos de R7963 y R7965: lleva un adjunto quiral P_Z sin masa a todo grado en ese vacío (b = 9 − 3 = 6), con dirección plana propia, no contada entre las cuatro. Afecta a la condensación de `su3-7-condensate`. Leído de las cargas guardadas; sin segundo código.

## 223. R7848 a R7854: determinante 192, orden de los 284 y M8

Informe `local-det192-filters.md`. Un código. Nada se descarta; no hay sorteos.

* **Trialidad bariónica exacta con D = 0 y solo el Modelo Estándar:** 28:666 (entrada 129, **M8**) y 31:773 (entrada 174). Cargas mod 3 en M8: Q 0, u 2, d 1, L 2, e 2, H_u 1, H_d 2. Prohíbe udd, QQQL y uude; permite Q u H_u y μ.
* **M8:** Yukawa cúbica del top dentro de la simetría; comprobación de anomalía bien; toda pareja de más admite masa con ≤ 5 vevs, salvo un octete (primer término a 16). Las fuerzas a un lazo solo con masas elegidas: dos condiciones y dos masas. **F = 0 sin mirar.**
* **31:773:** sin top cúbico; falla la unificación por 2,19 con todas las masas libres.
* Otros: 12 con simetría de orden 3 pero grupo de más o D = 0 incompleto; 75 solo con paridad de materia (el primero, 33:247); 195 detrás, 91 sin decidir.
* **W → −W:** 54 entradas tienen la isometría (la rama parcial tenía 48; no estaba registrado), M8 incluida. Las fases sobre los campos no están calculadas.

## 224. R7930 a R7937: M1 (551D40AD725A), ¿chocan las comprobaciones?

Informe `551d-joint.md`. Responde a la pregunta 1 de la sección 221. Un código.

*[Corregido en la sección 248: sin probar; B2 falla la 13.]* **No hay conflicto estructural entre las comprobaciones 3 a 13 a grado 7 (R7933).** Las once ecuaciones F se resuelven en forma cerrada (R7930); (79,0) y el Dirac son elecciones, no obligaciones. Cono D: solo (35,1) no puede anularse, |v| ≥ 0,0919 (R7931). El cero B2 (V = 4·10⁻⁶⁸) pasa todas con masas generadas.

**Y no predice (R7935).** 3 elegidos + 20 posiciones reales contra 12 de 13 (4 y 5 cuentan una vez); las doce cantidades son independientes a lo largo de esas posiciones. Pasa en 1 de 80 rellenos, el de la búsqueda; típico 9 (49 %), 10 (16 %). Fuerzas 0,469 con corte 0,5, en una casilla de m_S. Neutrinos 0,466 y 1,7·10⁻⁵ eV. Con términos de masa de grado 8 a 10 fallan las fuerzas y los dos protones. Dos términos de W de grado 8 caen en el soporte: el cero no continúa salvo que los dos coeficientes sean nulos (pregunta de `coefficient-rule`, en marcha).

**Independiente de los coeficientes (R7934, R7936):** par Q = 0,794·|(56)|, octete = W3, Yukawa cúbica 0,891, electrón sin masa hasta grado 7, cono, grupo y familias. Octete, W3 y la Majorana de tres N salen de (3)(35,1)(48)(111): **fuerzas y neutrinos están atados**.

**Direcciones planas (R7937):** 20 reales, 10 complejas. R7814 decía 9: resta equivocada.

## 225. R7838 a R7845: las otras torsiones de la clase A₂³

Informe `local-other-torsions.md`. Un motor; sin acoplos exactos; fuerzas a un lazo. 395 espectros, 67 con tres familias, 45 nuevos y distintos. Nueve con el Modelo Estándar como factor limpio, 20 con top cúbico, 15 con top + D = 0 + simetría exacta de protón; cuatro con las tres cosas:

| contenido | cantidades por fijar (pares + direcciones D) | simetría |
|---|---|---|
| **M9** = A2875013B181:0:2 | 24 + 82 = 106 | paridad de materia |
| **M10** = ADE85C047396:0:1 | 21 + 90 = 111 | trialidad o paridad |
| 70:0:0 | 126 | – |
| 32:0:2 | 133 | fallan las fuerzas |

Comparación: M1 124, M2 78 (no limpio), el mejor limpio publicado 75.

* **Regla (R7839, *symbolic*, 582 espectros):** la torsión no cambia grupo, niveles ni hipercarga; fija el número de familias (3, 3, 1 en 25 de 194; 3, 0, −3 en 12: contado).
* **U(1) anómala en los 67 y en los 194 publicados (R7842):** quitarla pide otra red u otros desplazamientos.
* **Orientación de Q (R7844):** de las 169 solo cambian la fila 5 y C1440B41A0A5 (gana seis paridades; con d y u por encima de 10¹⁶ GeV fallan las fuerzas), y ninguna cambia de clase: **las cuentas de la sección 149 son definitivas** (2 + 20 controles rehechos, no todos).
* La búsqueda con coeficientes sorteados está guardada, sin puntuar. El orden de la tabla se fijó después de ver los filtros.

## 226. Qué es un coeficiente de W

*Corregido en la sección 230: la forma de abajo vale para los 1126 valores de entonces, no en general.*

Un término de N campos lleva una integral sobre N puntos de la esfera, tres fijos: 2(N − 3) dimensiones reales, por sectores de instantones y proyecciones. Los 1126 valores exactos son ± Λ^(N−3) · 2^(n/6) · 3^j, con Λ = Γ(1/3)³/(2√3 Γ(2/3)³) = 2,2353 (demostrado para cuárticos sin campos torcidos; el resto, *numerical*). 0,891 = 2^(−1/6); 0,794 = 2^(−1/3). Desde grado 6 los de M1 siguen sorteados. Lectura para el trabajo: preferir lo que no depende de ellos; el uso acotado de sorteos sigue siendo válido.

## 227. Correcciones

1. **R7944, R7945** (W de juguete) y **R7947** (refutado), por R7961 y R7962.
2. **R7814**: 10 direcciones complejas, no 9 (R7937).
3. **Escala de protón de dimensión 5** en `s551d_checks.py`: depende de fases arbitrarias, hasta 0,22 décadas en los puntos conocidos y 0,73 en uno. Nota en los registros que la usan; ningún veredicto cambia.
4. **Isometrías W → −W**: 54, no 48.
5. **`index_audit.json`**: los encajes dependen de la biblioteca de álgebra; 43 de 284 mal leídos en esta máquina, reconstruidos en `data/det192_filters_embed.jsonl`. Nota en R6412 a R6414 y R6700 a R6704.
6. **Sección 149**: deja de ser provisional.

Ningún estado de un registro anterior cambia.

## 228. Clasificación «elegidos contra reproducidos» a 26 de diciembre, cuarta

La tabla de la sección 220 sigue valiendo, con dos filas más. Lo sorteado en cada fila es la columna «W usada» de allí.

| contenido y punto | elegidos | reproducidos | fracción de sorteos | depende de sorteos | códigos |
|---|---|---|---|---|---|
| M1, B2 (R7933, R7935) | 3 + 20 posiciones | 12 de 13; 9 típico | 1 de 80; 49 % | todo desde grado 6 | uno |
| SU(3)⁷, {A, B₁, D₂, E₂} (R7969) | 0 (4 direcciones complejas) | 3 de 13 | – | **nada** | uno |

De las filas de la sección 220, el equilibrio no depende de W en la lista 0 de R7902 (hasta grado 10), E0 y E1; las masas sí. M8, M9 y M10 no entran.

Etiquetas: M1 551D40AD725A, M2 0D0A9B9832EE, M3 B565D9970A05, M4 C14C91A0588D, M5 E62FC0CF2572, M6 E16B8B00F3E2, M7 0EF54B38C4FD.

## 229. Estado y trabajo abierto

**Vacíos buenos: ninguno.** El de la sección 222 es exacto y no es nuestro universo tal cual: en reserva. M8, candidato sin F. M9 y M10, en reserva. M1, abierto.

**En marcha, sin conclusiones aquí:** `coefficient-rule` (R7970 a R7979), `exact-point` (R7980 a R7989). Encargados: `su3-7-condensate` (R8000 a R8009) y `m8-exact`.

**Dudas que quedan escritas.** (1) Todo lo de las secciones 222 a 225 es de un código o un autor. (2) P_Z y la condensación (sección 222). (3) El recuento sorteo a sorteo del punto 28 entre códigos sigue sin hacer (sección 217). (4) Los contenidos A, B, C, P más allá de W₃ se quitan por N = 2, argumento físico; el vacío exacto no lo usa. (5) Sector neutro de M2.

**Ramas parciales no integradas:** `local-lean-fine` (R7858 a R7865), `local-parity-ceiling` (R7866 a R7875), `local-wide-20` (R7876 a R7885), `local-wide2b` (R7886 a R7892), `local-mu-nogo` parte 2 (R7893 a R7899).

**Identificadores sin usar:** R7846, R7847, R7855 a R7857, R7938, R7939, R7948, R7949, R7950 a R7959.

## 230. R7970 a R7978: qué coeficientes de W salen sin integrar

Informe `coefficient-rule.md`. Un autor, un código. Λ = Γ(1/3)³/(2√3 Γ(2/3)³) = 2,2353; r = |coeficiente|/Λ^(k−3), con k campos; T = campo torcido de orden 2.

**Grado 4, hasta dos T: cerrado (R7970, *symbolic*).** Los 2998 cuárticos guardados de cinco contenidos salen de una suma finita de datos de la red, con signo y ceros. Los atascados se resuelven con w → 1/w, que cambia un polo simple por la mitad de la integral sin él. Con cuatro T sigue faltando.

**Ceros (R7972, *symbolic*).** El coeficiente es cero si, en alguna asignación de fotos, la suma de piezas se anula al promediarla sobre las permutaciones de los puntos que respetan los exponentes módulo 1. Se comprueba como identidad entre funciones racionales, sin integrar. Explica los cinco ceros que nadie predecía: el de grado 5 de M1 y los cuatro de grado 6 de M2 (R7808). Ningún cero falso en los valores probados.

| ceros nuevos (0 o 2 T) | grado 5 | 6 | 7 | 8 | total |
|---|---|---|---|---|---|
| M1 | 1 | 4 | 6 | 8 | 19 |
| M2 | 0 | 4 | 36 | 14 | 54 |

**Valores cerrados (R7975, *numerical*).** Volumen por racional reconocido de sus restos módulo varios primos: 821 valores guardados coinciden y ninguno discrepa. La prueba buena son 19 coeficientes de grado 6 de M1 (8 integrales distintas) dados **antes** de integrarlos: todos a 1,2σ o menos. Aviso: con cuatro primos hubo 14 reconocimientos falsos; se subió a seis después de verlos.

**La rejilla 2^(n/6)·3^j no es una regla (R7971).** La cumplen 92 de 100 valores distintos de grado 5 y 6, cuando el azar da 64. Pero M1 tiene dos valores exactos fuera, 0,2883957827 y 0,5053047433, que suman 2^(−1/3). Corrige la lectura de la sección 226 y de R7623.

**Dónde falla (R7976).** Polos simples solo a la izquierda (números nuevos; búsqueda de relación entera sin éxito a 18 cifras), varias formas holomorfas a la vez, y cuatro T o más. No hay recursión en el grado.

**M1 a grado 8 (R7977).** De los dos términos de la sección 224, A = (3)(35,1)(48)(61,1)(64)(111)(113)(123) es cero módulo 7, 13, 19 y 31 y −0,0007 ± 0,0008 al integrarlo, **sin prueba**. B = (35,1)²(48)²(57)²(73)² es cero solo por la regla de suma de niveles. Nada de lo hallado impide que el vacío de 34 campos siga a grado 8. No demuestra que siga.

**Comprobado al integrar.** Cada uno de los 19 ceros nuevos de M1 lleva al menos dos campos apagados en el soporte de 34 (test de los datos guardados). No entran en sus ecuaciones F: los ceros certificados de las secciones 207 y 224 no cambian. Las masas de neutros no se han recalculado.

## 231. R7980 a R7989: ¿puede algún modelo quedarse en el punto exacto?

Informe `exact-point.md`. Sin sorteos. T = suma de las cargas de los fermiones izquierdos sin masa. Si T ≠ 0 hay U(1) anómala y el punto donde la cuerda se resuelve con campos libres no es un vacío.

**No, ninguno de los guardados como nuestro universo.** T = 0 es raro (R7980): 5 de 768 contenidos A₂³, 3 modelos de determinante 192, 4 de 71 de transposiciones con tres familias, 0 en los tres sin supersimetría y 0 en M1 a M4. Los que lo cumplen llevan ahí parejas extra sin masa, y ninguno de los 18 mirados tiene top cúbico (R7987). Que sea una ley es *conjecture* (R7988).

* **T = 0 estorba para romper (R7984, R7986).** Sin U(1) anómala, una carga no negativa en todos los neutros apaga los que la tienen positiva. 9 de 13 no llegan al grupo del Modelo Estándar con D = 0.
* **Teorema (R7981, *symbolic*).** Toda simetría de la red que respeta el desplazamiento deja T fijo. Con grupo semisimple de rango completo, T = 0. El recíproco es falso: censo de 2157 clases de Z6-II (R7982), 30 de 30 con espacio fijo nulo, pero 396 de 2103 con T = 0 en total.
* **Módulos del toro (R7983).** La forma izquierda 1²2²3²6² conserva 10 (Z6-II) u 8 (Z6-I): no sale favorecida. Y en D = 4 la invariancia modular no obliga a T = 0 (R7989, *heuristic*).
* **Orden por direcciones D-planas:** SU(3)⁷ (4 en su vacío exacto), A₅⁴D₄ #23 (33), S (42), A₃⁸ #9 (65), 04A4BC50408C (95). Es una cota: F = 0 solo está resuelto en el primero.

## 232. R8000 a R8007 y R8020 a R8027: SU(3)⁷, la fuerza oculta y dos vacíos genéricos

Informes `su3-7-condensate.md` y `su3-7-nine.md`; el segundo corrige un argumento del primero. Un autor.

**El SU(3) oculto no basta.** Se confirma la nota de la sección 222: P_Z no recibe masa a ningún grado (P_Zⁿ solo con n ≡ 4 módulo 6), b = 6 (R8000). Las masas que da son como mucho Λ²/M (Q, u, cinco d, triplete) y Λ⁴/M³ (octetes) (R8002). Para pasar de 2·10¹⁵ GeV hace falta 1/α ≤ 3,2 en la escala de la cuerda; con 1/α = 25 son 10⁻⁵ GeV (R8003, *heuristic*). El mejor desajuste de las fuerzas con las masas al máximo es 2,0 y se admite 0,5; el top queda en 2·10⁻³ (R8004). La lectura conjugada da la misma lista (R8005) y otras dos no tienen vacío de este tipo (R8006, primos 2 y 3).

**Dos vacíos nuevos para coeficientes genéricos (R8020 a R8022).** Se cuentan ecuaciones F, menos las que la invariancia gauge hace redundantes, contra direcciones D-planas. De los nueve conjuntos que permiten un top con F₁ o F₃:

| conjunto | sobran o faltan | lectura |
|---|---|---|
| 1 y 2 | +2 y +3 | vacío con el grupo exacto del Modelo Estándar, sin igualdades entre coeficientes; 2 y 3 direcciones planas complejas |
| 3 | +1 | solo si 4αγ = β² entre tres coeficientes de grado 5 |
| 4, 5, 6, 7 | −8, −18, −12, −12 | piden al menos otras tantas igualdades |
| 8, 9 | 0, 0 | puntos aislados con vevs de orden uno, sin decidir |

La cuenta es *symbolic*; que valga a todo orden, *heuristic*. Un ejemplo de coeficientes en cada uno: V = 2·10⁻¹¹⁵ y 3·10⁻¹²⁰, con D = 0 y los 12 generadores repetidos por un segundo código (R8027).

**Masas (R8024).** Q, u y las seis d pueden pesar. Sin masa a todo grado: 2 e, 3 dobletes, 2 octetes y el triplete (conjunto 1); 3 e, 3 dobletes, 1 octete y el triplete (conjunto 2). μ = 0 protegido.

**El top falla para cualquier coeficiente (R8025, *symbolic*).** Los H_u ligeros se acoplan solo a quarks que se vuelven pesados, por la misma simetría que protege μ. Con otro Higgs puesto a mano, una condición en el conjunto 2 da 0,04 con vevs de hasta 0,54 y 0,13 con 0,77 (un ejemplo).

**Recuento de los 47 conjuntos (R8023).** Con vevs pequeños y coeficientes genéricos solo quedan el vacío exacto y los conjuntos 1 y 2. Lectura cerrada por ahora; trece puntos con vevs de orden uno siguen sin decidir. Fuerzas a un lazo: no encajan con compañeros a 1 TeV; no excluidas hacia 10⁶ a 10¹⁰ GeV (R8026).

## 233. R7990 a R7998: M8 (28:666), qué es exacto

Informe `m8-exact.md`. Un autor; el segundo código comparte la lista de campos.

* **Trialidad bariónica y D = 0 confirmados** por un segundo código corto: 0 violaciones, D² = 5·10⁻³¹, 12 generadores (R7996).
* **La isometría W → −W** actúa sobre los 310 campos (R7990), pero no convive con la trialidad en D = 0 (R7991, certificados enteros). μ queda sin protección y H_u puede pesar desde siete vevs: un Higgs ligero pide ajuste.
* **F = 0 (R7992).** W₃ = 12·53·62 + 12·57·60 + 13·53·61 + 13·57·59 + …; las F de 59 a 62 obligan a apagar 12 y 13, o 53 y 57, y sobra un U(1). Con W cortado a grado 6 o menos no hay vacío para ningún coeficiente no nulo. A grado 7 el obstáculo desaparece con 53 de 54 vevs: **permitido, no demostrado**.
* **Con una simetría R exacta, ninguno (R7993):** 1564 conjuntos máximos, lista completa, siempre queda una F con un solo término.
* **El octete puede pasar (R7995).** Dieciséis vevs no quieren decir ligero: hasta unos 10⁷ GeV por su coeficiente con vevs de 0,3. Cota de gluinos de vida larga: 2 TeV (arXiv:1902.01636, resumen). **Corrige la lectura de R7850**; el ajuste de fuerzas de R7849 hay que rehacerlo.
* Las tres matrices de Yukawa pueden tener rango 3 con hasta tres vevs; el balancín está permitido y el número leptónico no se conserva (R7997).

## 234. Correcciones

1. **M2: punto en suspenso.** 54 de sus 197 coeficientes sorteados son cero exacto (R7973). R7782 y R7812 en el título; nota en R7779 a R7780, R7784, R7785, R7801, R7805, R7806 y R7809 a R7811.
2. **R7623:** la rejilla no es general (R7971). «9/8 Λ²» y «9/16 Λ³» eran casualidades.
3. **R7850 y R7849:** el octete de M8 y sus fuerzas (sección 233).
4. **R8007:** un término cúbico solitario no excluye por sí solo; recuento en R8023.
5. **`a2cubed_wide.json`:** EE876EACA315, AFC8B5BBFA11 y 0BD94F2B2C3F no rompen al Modelo Estándar con D = 0 (R7985). Corregido en el archivo. No están entre los 91 de R6665.
6. **`exact_higher_masters.canonical`** pierde un signo: 18 ceros de tensores de M3 sin establecer y cuatro «ceros» que no lo son (R7978). Nota en R7626, R7629 y R7624. Efecto sobre M3 sin recalcular.
7. **Tests:** un lector de datos definido tres veces hacía fallar, sin que nadie lo viera, unos diez tests antiguos de `test_e6_three_three_one.py`. Arreglado.

Ningún estado de un registro anterior cambia.

## 235. Clasificación «elegidos contra reproducidos» a 26 de diciembre, quinta

Valen las tablas de las secciones 220 y 228, con estos cambios.

| contenido y punto | elegidos | reproducidos | depende de sorteos | códigos |
|---|---|---|---|---|
| **M2, carácter 41 (R7812)** | 7 | 8 a 9 de 13 | **en suspenso**: 54 de los 197 sorteados son cero | dos, con el W antiguo |
| SU(3)⁷, conjuntos 1 y 2 (R8021 a R8025) | 0 (2 y 3 direcciones complejas) | 3 de 13 | nada en esa cuenta; el punto dibujado es un ejemplo | D = 0 y grupo, dos; F, uno |
| SU(3)⁷, vacío exacto (R7969) | 0 (4 direcciones) | 3 de 13 | nada | uno |

M1 no cambia. M8 no entra: sin punto F = 0.

## 236. Estado y trabajo abierto

**Vacíos buenos: ninguno.** M1, abierto. M2, abierto con el punto en suspenso. M8 pasa de candidato a **abierto**. SU(3)⁷, **en reserva**. Quedarse en el punto exacto, **descartado** para los modelos guardados.

**En marcha, sin conclusiones aquí:** `t0-top` (R8010 a R8019), `generic-count` (R8030 a R8039), `local-lean-fine`. Encargado: `m2-redo` (R8040 a R8049).

**Ramas parciales no integradas:** las `local-*` de la sección 229.

**Dudas.** (1) Todo lo de las secciones 230 a 233 es de un autor. (2) El término A de M1 no está demostrado y B descansa en una regla sin contrastar con cuatro T. (3) El efecto del signo perdido sobre M3. (4) Las reglas 3 y 4 de SU(3)⁷ están deducidas a mano.

**Identificadores sin usar:** R7979, R7999, R8008, R8009, R8028, R8029.

## 237. R8010 a R8019: T1, T2 y T3, modelos sin U(1) anómala con top cúbico permitido

Informe `t0-top.md` (allí R1, R2 y R3). Un autor, un código, sin sorteos. «Rígido» = sin módulos neutros en el sector sin girar; los campos girados de T1, T2 y T3 sí abren un plano interno (sección 288). T = suma de las cargas de los fermiones izquierdos sin masa.

**La conjetura R7988 es falsa.** De los 107 rígidos Z6-II con T = 0 y tres familias, 85 permiten una terna (3,2)(3̄,1)(1,2) por giro y momento H (R8012), 43 tienen una hipercarga con top y 24 lecturas de 14 modelos tienen D = 0 y F = 0 explícitos, con W hasta grado 3 o 4 y grupo Modelo Estándar × oculto (R8010). Los 18 «no» anteriores solo miraban hipercargas que no rompen el grupo vecino de color y débil.

| | T1 | T2 | T3 |
|---|---|---|---|
| red y plano | A₃⁸ #8 | A₃⁸ #8, otro desplazamiento | A₄⁶ #9 |
| k_Y (sen²θ) | 8/3 (3/11) | 11/3 (3/14) | 5/3 (3/8) |
| grupo con D = 0 | ME × SU(2) × SU(4) | ME × U(1) oculta (corregido, R8055) | ME × SU(3) |
| F = 0 seguro hasta grado | 7 | 5 | 5 |
| campos encendidos y parámetros libres | 24 y 10 | 32 y 14 | 31 y 15 |
| Q y uᶜ | 3 y 5 | 3 y 3 | 3 y 5 |
| rango máximo de la matriz cúbica up | 2 | 1 | 3 |
| uᶜdᶜdᶜ y Q dᶜ L cúbicos | sí | no | sí |

* **Límites.** Permitido no es distinto de cero. La regla del momento derecho se ha comprobado en 13 de las 40 lecturas que llegan al Modelo Estándar por pesos. Carga y giro no bastan para F = 0 a todo orden: hace falta una regla de tipo R. Hay 338 caras cortadas en 20 modelos y K ≥ 2 sin mirar: 43 es una cota inferior.
* **Cinco modelos SU(5)** con k_Y = 5/3 tienen top cúbico, pero D = 0 no rompe SU(5) (R8013).
* **Semisimples E₆³A₂² (R8014 a R8016).** Cinco clases, diez modelos, ninguno con top cúbico en una lectura de tres familias. Lema (*symbolic*): 27³ girado de un mismo E₆ es cero en un sector Z₃ puro. No es general: SU(3) × E₆ × E₈ × SU(3)³ lo tiene distinto de cero, sin tres familias (hep-th/9704113; R8011).
* **D = 0 peso a peso sobrestima la ruptura (R8019):** un SU(n) oculto con menos de n fundamentales no las deja encender. Falla en 4 de las 40.

## 238. R8040 a R8048: M2 resuelto con sus ceros exactos

Informe `m2-redo.md`. Un código para ceros y valores. Carácter 41.

* **W hasta grado 8 (R8040):** 459 monomios; los coeficientes sin fijar por reglas bajan de 74 a 52, y cinco de grado 6 tienen ya valor. Uno de ellos, 2^(−5/3), está reconocido a partir de una integral (*conjecture*).
* **El vacío continúa (R8041):** los mismos 32 vevs, distancia 0,035, V = 1,7·10⁻⁶³, grupo exacto del Modelo Estándar.
* **No depende de sorteos hasta grado 8 (R8042):** seis ecuaciones F, rango 6; el único coeficiente sin conocer entra en F(44.2), y 69.0 lo absorbe.
* **Grado 9 (R8048):** 13·34·43·72·73 × (αa² + βab + γb²), a = ⟨66 75⟩, b = ⟨52 53⟩. Salvo 4αγ = β², obliga a a = b = 0. Quedan vacíos con 24 y 20 vevs (V = 2,5·10⁻¹¹⁶ y 1,2·10⁻¹¹⁵) donde bottom, tau, charm y μ son cero.
* **Comprobaciones (R8043):** 1, 2, 3, 6, 7, 8 y 9 fijas (la 3 eligiendo μ, la 8 eligiendo tres masas); 11 y 12 dependen; fallan 4, 5, 10 y 13. Ocho sorteos: 8, 8, 7, 8, 8, 8, 9, 9.
* **Charm (R8044):** su acoplo de grado 5 es 0,0013 ± 0,0008 Λ², compatible con cero.
* **Neutros (R8045):** una matriz de masas cumple M g = 0; se restringe al complemento de g, no al de su conjugado. Ese error estaba en los dos códigos, en sitios distintos, y a uno le faltaba además un factor 2. Con ello se cierra R7811.
* **Sin explicar:** el desajuste de las fuerzas es 8,08 con el programa del primer código y era 3,3 a 4,2 con el segundo. (Explicado en la sección 247.)

## 239. R7866 a R7874: qué permite una paridad de materia exacta

Informe `local-parity-ceiling.md`. Todo *numerical*, para coeficientes generales: es un techo por reglas, no una lista de vacíos.

| pregunta | respuesta |
|---|---|
| D = 0 con todos los generadores ocultos | 147 de 169 contenidos |
| y además top cúbico | 115 |
| y además todas las parejas y rangos 3, 3, 3 con ocho vevs o menos | 112 |
| y además μ prohibido | 0: solo se retrasa |

* **Primer orden de μ:** 1, 2 y 3 vevs en 23, 33 y 28 contenidos; seis en M2 y siete en M12 (681DC3917E31). Concuerda con R7110 y R7111.
* **Prueba de rango de F con todos los campos pares:** pasa desde grado 6 el contenido 66, desde 8 M12 (73 campos, sin direcciones planas) y desde 9 M2 (49 campos). No la pasa M11 a grado 6.
* **Apoyo de 42 campos de M2 (R7872):** μ = 0 a todo orden por un cero holomorfo, las 16 parejas con masa permitida, F = D = 0 a grados 9 y 10 también con los 282 ceros conocidos en F. Precio: rangos 2, 1 y 1. No es el apoyo de 32 vevs de la sección 238.
* **1DA63C5D8ADB:** ninguna de sus 32 paridades admite D = 0 (covectores enteros).
* **Compatibilidad con la sección 238.** Que el vacío de 32 vevs se pierda a grado 9 no contradice que los 49 campos pasen la prueba a ese grado: son apoyos distintos, y ese paso es justo (al quitar al azar el 40 % de los invariantes aguanta 1 de 10; a grado 10, 10 y 7 de 10).

## 240. R7858 a R7864: M11 (5FFD60EB0115), disputa cerrada

Informe `local-lean-fine.md`.

* **0 de 162 caracteres Z₃** admiten D = 0 con todos los vectores rotos masivos (R7858, *symbolic*): dos de los tres vectores con 6Y = 6 comparten carga y solo hay un campo que comer. R7313 no los miraba.
* M5, F7127FEAD9A5 y EE9FA312E5A0 sí pasan esa prueba (R7859).
* **Paridad de materia:** 56 de 224 valen, en cuatro clases, cada una con un punto D = 0 que deja solo el Modelo Estándar (R7860). En la clase de 24, masas para las 20 parejas y rangos 3, 3, 3 permitidos (R7861).
* **Corregido por R7874:** la ausencia de un peso común a grado 6 es necesaria, no suficiente. Con los 65 campos sobran 11 ecuaciones a grado 6. Ese dato faltaba en el archivo y se ha repetido al integrar, con el mismo programa.
* Las fuerzas se unen con una masa elegida, como en el 89 % de los contenidos inventados (R7863).

## 241. Correcciones

1. **R7988, refutado** (R8010). Nota en R7984, R7986, R7987 y R073.
2. **R7310 y R7313:** fuera «DISPUTED»; la cuenta es 2, 20 y 3. Nota en R7314 y R7316.
3. **R7782 y R7812:** se levanta la suspensión con la cuenta nueva, 7 elegidos contra 7 a 9. Nota en R7780, R7785, R7801, R7805, R7806 y R7808 a R7810.
4. **R7811 cerrado y R7784 corregido** en M2: 12 singletes impares sin masa de Majorana, 5 de Goldstone y 7 de verdad.
5. **R6894** vale con una componente por multiplete oculto (R7873).
6. **R7201 y R7172:** 1DA63C5D8ADB no conserva una paridad con D = 0 (R7867).
7. **En revisión (`goldstone-review`):** `e62f_set_full.py`, `a2cubed_alist_walk.py`, `b565_top_rule_true.py`, `hidden_invariants_check.py` y `su3_551d_walk.py` tienen el mismo patrón. Afecta, si acaso, a masas en bloques con un Goldstone y vevs complejos. Ningún registro suyo se ha tocado todavía.

## 242. Clasificación «elegidos contra reproducidos» a 26 de diciembre, sexta

Valen las tablas de las secciones 220, 228 y 235, con estos cambios.

| contenido y punto | elegidos | reproducidos | depende de sorteos | códigos |
|---|---|---|---|---|
| **M2, 32 vevs (R8043)** | 7 (tres masas de parejas, μ y tres comunes) | 7 fijas y de 0 a 2 más, de 13 | F = 0, no hasta grado 8; bottom/top y tau/bottom, sí | uno |
| M2, 24 vevs, línea 1 | 10 | 9 de 13 en cuatro sorteos | F = 0, no hasta grado 8 | uno |
| T1, T2, T3 (R8017, R8018) | red, desplazamiento, lectura, Y y conjunto de vevs | sin cuenta: ninguna masa calculada | nada | uno |

En T1 a T3 las tres familias se pidieron en la búsqueda, así que no cuentan como acierto. Que T2 dé una sola masa up a orden cúbico no se pidió.

## 243. Estado y trabajo abierto

**Vacíos buenos: ninguno.** M2, T1, T2 y T3, **candidatos**. M11 y M12, abiertos. El apoyo de 42 campos de M2, abierto. 1DA63C5D8ADB, en reserva. Los semisimples de E₆³A₂², apartados como camino al top cúbico.

**En marcha, sin conclusiones aquí:** `t2-vacuum` (R8050 a R8059), `generic-count` (R8030 a R8039), `goldstone-review` (R8060 a R8069).

**Ramas parciales no integradas:** `local-mu-nogo`, `local-wide-20` y `local-wide2b`.

**Dudas.** (1) Un autor en las cuatro ramas. (2) El valor del top en T1 a T3 y F = 0 a todo orden. (3) α, β y γ de M2. (4) El contenido 5 tiene cero paridades aquí y dos en `local-wide-hexality`. (5) La prueba de los vectores con hipercarga (sección 240) no se ha pasado, con la Z₃ exacta, a los demás contenidos que la tienen.

**Identificadores sin usar:** R7865, R7875, R8049.

## 244. R8060 a R8069: los coeficientes sorteados tienen que ser invariantes

Informe `goldstone-review.md`. Todo *numerical* salvo R8060; un autor; la corrección no tiene segundo código.

* **Enunciado (R8060, *symbolic*).** De Σ_i W_i (Tφ)_i = 0 sale, en F = 0, M g = 0 con g = T v, sin conjugar. Quedan los x con Σ conj(g_i) x_i = 0. Juguete repetido al integrar: |M g| = 2·10⁻⁴³, contra 0,02 a 0,23 con el conjugado.
* **Dirección mal quitada (R8061).** Ocho programas del primer código usaban conj(g); arreglados en `goldstone.py` (`GOLDSTONE=old` recupera lo anterior). Por sí solo no cambia ninguna cuenta.
* **El error que importa, en los dos códigos (R8062).** N N, H L y L H_u N se sorteaban componente a componente, sin las raíces ocultas. Entonces M g ≠ 0 y aparecen masas falsas. La proyección sobre los invariantes deja |M g| < 10⁻³² y no mueve los términos exactos (7,5·10⁻⁹).

| punto | N sin masa | Dirac mayor | comprobación 13 |
|---|---|---|---|
| M1 grado 7, principal (R8063) | 5 → 7 | 1,2 a 6,6 → 1,7 a 10 keV | falla |
| M1 A2 | 5 → 7 | 1,7 a 9,1 MeV, igual | falla |
| M1 «28» | 6 → 6 y uno de 10⁻⁷ a 10⁻⁴ GeV | 1,6 a 8,8 MeV, igual | falla |
| **M1 B2, su relleno (R8064)** | 5 → 7 | 0,466 → 6,77 eV | **pasa → falla** |
| M1 grado 8 (R8065) | 4 → 4 y un quinto de menos de 100 eV | 0 → 1,4 a 5,6 eV | falla |
| M3 grado 10 (R8066) | 0 → 2 y un tercero de menos de 200 eV | no había → 2,1 a 5,5 keV | falla |
| M4 grado 10 (R8067) | 3 → 3 | keV, igual | falla |

* **Provisional.** Las masas de Q, u, d, octete y W₃ y los Yukawas cargados siguen sorteados sin la condición: `sym-coefficients` (R8080 a R8089), en marcha.
* **Al leer los datos:** en M3 el corte guardado (10⁻²⁰) cuenta tres N; que el tercero no sea un cero exacto es del informe, con un corte más fino que no está guardado.

## 245. R8030 a R8038: lo que da la estructura con W = 0 a todo grado

Informe `generic-count.md`. Existencia para un conjunto abierto denso de coeficientes, **no vacíos certificados**: los ejemplos son de un sorteo, con V entre 10⁻³¹ y 10⁻³⁶.

* **R8030 (*symbolic*).** En M1, M2, M4, M9 y M10 las cargas neutras generan Z¹⁴ × Z₃ y W solo tiene carga bajo el Z₃. Un conjunto que guarda ese carácter R tiene W = 0 a todo grado; quedan las F de los campos con la carga de W.

| | vevs | F resoluble desde grado | direcciones planas | parejas extra sin masa | Higgs | primer top |
|---|---|---|---|---|---|---|
| M1 (R8031) | 31 y 30 | 13 | 2 | 0 | protegido | 1 y 2 vevs |
| M2 (R8032) | 25, 23 y 27 | 11 | 2, 2 y 1 | 0 | una condición | cúbico |
| M4 (R8038) | 49 | 7 | 7 | una e | protegido | cúbico, rango 3 |
| M10 (R8034) | 37 | 10 | 1 | triplete débil | una condición | 5 vevs |
| M10 (R8034) | 30 | 8 | 4 | una d | protegido | nunca |

* **Precio.** En M1, vevs de orden uno (mediana 0,4) y uᶜuᶜdᶜeᶜ permitido sin vevs. En M2, tau, muon y electrón sin masa de W a ningún grado. En M4, down y leptones cargados igual.
* **Compatibilidad con R7901.** Aquella búsqueda completa de M1 pide F = 0 término a término y masas con ocho vevs o menos; aquí F = 0 sale por cancelación.
* **Dos avisos.** D = 0 con todos los generadores ocultos, no solo Cartan; y un término permitido por clases puede pedir potencias negativas de los vevs (R8035).
* **Puntos guardados (R8036, R8037).** Existen para coeficientes generales hasta el grado en que se construyeron; M1 falla a grado 8 por dos condiciones (ninguna si los dos coeficientes de R7977 son cero) y M2 a grado 9, como en R8048.
* **Listas:** completa en M2 (23 conjuntos, 15 resolubles; R8033); 17 de 273 caracteres Z₂ en M1, 6 de 132 en M4, 55 de 532 en M10, 78 de 89 en M9, donde no hay ninguno resoluble.

## 246. R8050 a R8058: T1 con vacío exacto, T2 sin él

Informe `t2-vacuum.md`. Repetidos al integrar el segundo código del espectro y el estabilizador genérico, con el mismo resultado.

* **Segundo código (R8050).** 252 campos, 48 raíces, T = 0 (3·10⁻¹²) y Σqqq = 0. Se registra *numerical*, porque el programa trabaja en coma flotante.
* **Top (R8051, *symbolic*).** Cada terna cúbica vale g; y_t = g × mezcla. Orientación a un lazo: 178 GeV × sen β sin mezcla y g = 0,71 (*heuristic*).
* **T1 (R8052).** 75 campos, ni W ni W menos un neutro en el retículo del conjunto: F = 0 a todo grado para cualquier coeficiente. D = 1,6·10⁻⁶⁰, 43 direcciones planas, ME × SU(2) × SU(4). Sin masa a todo grado: 3 e, 5 dobletes además del Higgs, 2 d, una (1,2)₀, seis singletes ±½, up y charm.
* **T2 (R8053).** Ninguno de los 3¹⁸ caracteres de orden 3 protege un D = 0 de rango completo. Mejor punto: 91 campos, F = 0 hasta grado 6, 36 direcciones por decidir. Orden 9 sin mirar.
* **Fotón oculto de T2 (R8055, *symbolic*).** 53 de 54 generadores rotos en un punto genérico: SU(4) = SO(6) con cuatro vectores deja SO(2). En T1, 32 de 32.
* **Cargas ½ (R8058, *symbolic*), solo para T1 y T2.** Si todas reciben masa de W, los términos generan la clase de W: 105 de 105 y 720 de 720 emparejamientos.
* **Fuerzas a un lazo (R8056).** 6,7 (T1) y 8,6 (T2) con lo mínimo; el mejor contenido fijado por simetría, 3,8 en T2 y no menos de 3,5 en T1. Tope 0,5.
* **Trece comprobaciones (R8057).** T1 garantiza 1 y 3; T2, ninguna completa.
* **Límite de reproducibilidad.** Los recorridos con un Z₂ o Z₃ añadido y el de los 14084 conjuntos de T1 (R8054) se hicieron con programas que no están en el repositorio.

## 247. R8068: las fuerzas de M2 en los dos códigos

| desajuste en 1/α | segundo código | primer código |
|---|---|---|
| punto viejo, m_S libre | 3,19 a 3,26 | 3,34 a 3,48 |
| punto viejo, m_S ≥ 3,1·10¹⁰ GeV | 5,81 a 5,87 | 6,49 a 6,62 |
| punto nuevo, m_S libre | 2,85 | 2,96 |
| punto nuevo, m_S ≥ 3,1·10¹⁰ GeV | 6,79 | 8,08 |

El suelo de m_S viene del protón de dimensión 5 y solo lo imponía el primero. Cierra lo «sin explicar» de la sección 238. El resto, 0,1 a 1,3, no se ha separado. Fallan los dos.

## 248. Correcciones

1. **R7666 y R7762, sustituidos por R8066.** R7763 aguanta: sus cuatro comprobaciones son μ, top, parejas Q-d-octete y parejas e.
2. **R7831, sustituido por R8063.** Nota en R7683, R7905, R7827, R7828 y R7934.
3. **R7933, título corregido:** 11 de 13; «sin conflicto estructural» queda sin probar. En la sección 224 se lee con esta corrección. Nota en R7935 y R7936.
4. **R7686, título corregido** (punto antiguo: cuatro N y Dirac de 20 a 160 MeV); nota en R7656 y R7743. **R7687:** hay un quinto N ligero.
5. **En suspenso:** R7657, R7744, R7736 y R7784 (esta, en M7).
6. **R8018, título corregido** (fotón oculto de T2); nota en R8010, R8017 y R8019. En la tabla de la sección 237, el grupo de T2 es ME × U(1).
7. **R7810, R7812 y R8043:** diferencia de fuerzas explicada. **R8045:** revisión cerrada; dos de los cinco programas señalados eran falsa alarma.
8. **R7615, R7682, R7715, R7745, R7824, R7834 y R7836:** la cuenta no cambia por los neutrinos y es provisional por lo demás. **R7638, R7637, R7664, R7451 y R7547:** nota.

Las frases sobre neutrinos de las secciones que citan esos registros se leen con esta lista.

## 249. Clasificación «elegidos contra reproducidos» a 26 de diciembre, séptima

Valen las tablas de las secciones 220, 228, 235 y 242. **Toda fila con masas o Yukawas sorteados es provisional hasta `sym-coefficients`**: M1 (todos sus puntos), M3, M4, M5, M7, 34D17760649D y F73D172E8E3C; en M2, bottom/top y tau/bottom. Cambian estas:

| contenido y punto | elegidos | reproducidos | depende de sorteos | códigos |
|---|---|---|---|---|
| M1, B2 (R7933, R8064) | 3 + 20 posiciones | **11 de 13**, en 1 de 80; provisional | todo desde grado 6 | uno |
| **T1, vacío exacto (R8052, R8057)** | 0 ajustados; red, plano, desplazamiento, Y y conjunto | 2 de 13 garantizadas (1 y 3), con 43 direcciones planas | nada | uno; espectro, dos |
| T2, grado 6 (R8053, R8057) | además, el Higgs ligero | ninguna completa | nada | uno; espectro, dos |

Los conjuntos de la sección 245 no entran: son existencia, no puntos.

## 250. Estado y trabajo abierto

**Vacíos buenos: ninguno.** Candidatos: M2, T1 y T3. Abiertos: M1, M3, M4, M8, M11 y M12. En reserva: T2, M9, M10 y SU(3)⁷. M1 no sube de estado por los conjuntos de la sección 245.

**En marcha, sin conclusiones aquí:** `sym-coefficients` (R8080 a R8089), `t3-vacuum` (R8070 a R8079) y `local-mu-nogo` (R7893 a R7899). En cola: listas de M4 y M1 (R8090 a R8099). Parciales: `local-wide-20` y `local-wide2b`.

**Dudas.** (1) Un autor en las tres ramas. (2) La proyección sobre los invariantes elige el coeficiente más cercano al sorteo: las cuentas no dependen de eso, los valores de Dirac sí. (3) Vevs de orden uno en M1. (4) Los grupos de las otras 23 lecturas de R8010 no se han pasado por el estabilizador genérico. (5) α, β y γ de M2, pendientes.

**Identificadores sin usar:** R8039, R8059.

## 251. R8070 a R8079: T3, un vacío exacto con mucha materia y un candidato con poca

Informe `t3-vacuum.md`. T3 = A₄⁶ n.º 9, k_Y = 5/3, T = 0. **Corregido en la sección 288: los módulos geométricos de T3 no están todos fijos (R8497).** Un autor. Repetidos al integrar: contenido, regla de cargas ½, punto X y fuerzas, con los mismos números.

* **Segundo código (R8070).** 466 campos, T = 0, Σqqq = 0, k_Y = 5/3, tres familias, cinco ternas del top. Es Pati y Salam por dentro: Y = T₃R + (B − L)/2. Los neutros sienten 54 generadores y un punto genérico rompe los 54: no sobra ningún fotón, al revés que en T2.
* **Top (R8071, *symbolic*).** Cada terna vale g. Con un solo Higgs ligero la matriz up cúbica tiene rango 1, 2 o 3 según la mezcla: que solo pese el top es una elección.
* **Regla de las cargas ½ (R8072, *symbolic*).** El determinante de la matriz de masas de un tipo de campo fija una clase τ que no depende de los emparejamientos. En T3, τ(singletes) + τ((1,2)₀) = W y τ(singletes) + τ(tripletes) = W; en T2, τ((1,2)₀) = 2W; en T1, τ(singletes) + 2τ((1,2)₀) = W. Si pesan todos, W está permitida. **Un vacío protegido conserva siempre alguna pareja de carga fraccionaria sin masa en W.**

| | punto X (R8073) | punto A (R8075) |
|---|---|---|
| campos | 54 | 40 |
| F = 0 | **a todo orden**: W = 0 por simetría; dos condiciones cúbicas, resueltas y transversales; V = 5·10⁻¹¹³ | hasta **grado 12** para cualquier coeficiente; grado 13 abierto, 37 condiciones y 37 direcciones |
| grupo | ME × SU(5) × SU(3) | ME × SU(2) × SU(3) |
| parejas de más sin masa en W | todas las de carga ½ (24 + 8 + 8), 5 d, 2 dobletes | una (1,2)₀ y una (3,1)₁/₆ |
| μ | 0 | 0 |
| rango up / down / leptones | 1 / 0 / 1 | 3 / 2 / 3 |
| fuerzas, sin ajustar nada | 3,1 a 3,3 con los extra a 10¹³ GeV | **0,86** (tope 0,5) |
| garantizadas de 13 (R8079) | 3 (1, 3 y 6) | 1 (3) y partes de la 1 y la 6 |

* **X no es nuestro universo.** A **no es un vacío probado**. Lo que garantiza uno no lo tiene el otro.
* **Recorridos (R8074).** Los 3¹⁶ caracteres de orden 3: ninguno basta solo. Con un Z₂ gauge, 873 de 873 núcleos. El Z₃ gauge, sin mirar. De unos 230 de 597 tipos de conjunto salen 47 vacíos exactos más, todos con U(1) de más que sienten quarks y leptones.
* **Protón (R8076, *symbolic*).** **[Falso para uᶜdᶜdᶜ y uᶜuᶜdᶜeᶜ, también en X: corregido en la sección 270.]** uᶜdᶜdᶜ y uᶜuᶜdᶜeᶜ son cero a todo orden entre los ligeros en las 82 clases mínimas. Q dᶜ L está permitido en A y daría neutrinos unas mil veces por encima en amplitud salvo mezcla de 10⁻³ (*heuristic*). En X es cero.
* **SU(3) oculto (R8078, *heuristic*).** Condensa cerca de 10¹¹ GeV: compañeros a 10⁻⁴ GeV, muy poco.
* **Aviso sobre 0,86.** Supone todo lo demás a la escala de la cuerda. En A muchas parejas pesan solo a grado 9 o más, así que con vevs pequeños serían ligeras.

## 252. R8080 a R8089: un coeficiente por invariante del grupo oculto

Informe `sym-coefficients.md`. *Numerical*, un código para los rangos. La prueba dirigida se ha repetido al integrar: 7121 productos contra la fórmula de Weyl, 0 diferencias.

| punto | ¿cambia algún rango? | valores |
|---|---|---|
| M1: principal, A2, 28, B2 y grado 8 (R8085) | **no** | μ por 0,6 a 2,4 a grado 7; a grado 8, de 290–390 a 12–200 GeV |
| M4, mejor punto de grado 10 (R8086) | **no** | un par e, de 1–3·10⁷ a 2–3·10⁶ GeV |
| M2, vacío certificado | ya sorteaba por invariante | — |
| **M3, grado 10 (R8081)** | **sí** | tres d, octeto, W₃, μ y otro par H-L: **cero exacto**; up de rango 3 a 2 |

* **Por qué cae M3 (R8082).** Cinco dobletes pares del mismo SU(2) oculto están encendidos y cuatro son paralelos en los 21 puntos de grado 10, de los dos códigos. Una rotación complejificada apaga nueve vevs, de 66 a 57, y cada invariante se anula por separado: no depende de los coeficientes. El segundo código ya había leído rango 2 (R7761).
* **¿Tiene arreglo cerca? (R8083).** A primer orden, ninguna de las 44 direcciones planas desalinea los dobletes. Octeto y W₃ piden grado 15 o más en ese soporte. La única salida guardada es el punto de grado 8 de la semilla 2 (R8089), que da masa a octeto y W₃ y deja dos d y un H-L.
* **F = 0 no se toca (R8084).** La W guardada ya era invariante con error 10⁻³¹.
* **B2 (R8087).** 12 → 11 de 13 con su relleno, todo invariante. Otros tres rellenos, 9, 10 y 10. A2, 7 u 8 en cuatro rellenos.
* **Sin resolver.** En cinco familias N N de grado 6 de M3 los valores guardados no encajan en ningún invariante.

## 253. R8100 a R8105: el signo de dos dobletes de un mismo multiplete

Informe `sign-fix.md`. Encontrado en `sym-coefficients` (R8088) y corregido en su origen: `e62f_set_rules.py` y `a2cubed_rank_tests.py`, con `sm_exchange.py`; `SM_EXCHANGE=old` recupera lo anterior.

* **El defecto (R8100, *symbolic*).** W es un polinomio de campos que conmutan. Si H y L son dos componentes de un mismo multiplete oculto, intercambiarlos mueve a la vez el índice oculto y el débil; ε_ab es impar, luego la parte oculta también tiene que serlo. Los programas la tomaban par: quitaban términos permitidos y admitían prohibidos.
* **Alcance (R8102).** 463 registros citan programas de esa familia: 17 repetidos o comprobados, siguen; 433 clasificados **por lectura, sin repetir**; **13 en riesgo**, con nota fechada en cada uno.

| en riesgo | por qué |
|---|---|
| R6973, R6975, R6977, R6979 | «un par sin masa» o «sin μ» en contenidos con H y L en un mismo multiplete |
| R6978, R7313 | cuentan contenidos que fallan; alguno podría pasar |
| R6903, R6904, R6906, R6994, R6995 | rangos de leptones |
| R7260, R7486 | órdenes mínimos de los pares L; L L e cúbico |

* **Lo repetido.** 112 de 115 sigue siendo 112 (R8103); cambia una de 383 clases: en 2AD64AE1B09D, clase 18, μ sale a cinco vevs. En M7, 2 de 56 ceros ganan un par H-L; en F73D172E8E3C, 3 de 20; los mejores no cambian (R8104). En M4 con B + L − 2Y y 48 campos, el par L que faltaba era este signo (R8105).

## 254. R8106 a R8109: M12, ceros certificados de una W cortada

Mismo informe. Cúbicos y cuárticos exactos, 256 ceros exactos de grado 5 a 8, y **228 invariantes sin calcular**.

* **Prueba de rango (R8106).** 53 de 53 a grado 8; a grado 7 no hay solución.
* **Ceros (R8107).** Dos sorteos, ocho de ocho arranques, V < 10⁻¹²⁰, 73 de 73 campos pares, aislados, los 30 generadores ocultos rotos. **Los términos de grado 8 superan a los cúbicos entre 76 y 2·10⁷ veces en F.** Con los 228 elegidos pequeños (R8108), vev mayor de 0,45 y 0,58, y reparto 2,3 contra 1,4.
* **Materia (R8109), en cuatro ceros.** Todas las parejas de más con masa desde cinco vevs o menos; rangos 3, 3 y 3 (up y leptones a cuatro, down a seis). μ = 0 hasta seis vevs para cualquier coeficiente y aparece a siete: un número ajustado.
* **No es un vacío del modelo.** Es un cero de una W cortada a grado 8, con coeficientes sorteados o elegidos, donde la serie no está bajo control. No se compara con ninguna medida.

## 255. R7893 a R7898: Higgs ligero y tres familias

Informe `local-mu-nogo.md`, tercera parte. Reglas de selección: cotas superiores, entrada a entrada, sin contar por invariante.

* **No hay imposibilidad general (R7893).** μ = 0 a todo orden, todas las parejas de más con masa y rangos 3, 3 y 3 caben a la vez. Un segundo programa lo confirma en 65 de los 72 contenidos de R7370; 7 no se pudieron completar otra vez.
* **El precio está en F = 0 (R7894, R7895).** Suma de Y en los neutros = N − 7m − 3Δ_u − 2Δ_d − 10P₈ + P_L + ½P_W (*symbolic*, 74 de 74). El −7m viene de la anomalía. En los 65 conjuntos, con todos sus vevs, F pide de 6 a 56 condiciones más que direcciones libres. De subconjuntos menores no dice nada.
* **M2 sin paridad (R7896):** 2, 3 y 3 con todas las parejas; o up 3 con octeto, W₃ y down sin masa. Ni completo ni excluido.
* **Z₃ × Z₆ sin paridad:** 2790 (R7897), tres familias y seis tripletes, faltan un par de Higgs y uno fraccionario; A6 (1, 2) (R7898), tres familias, faltan siete parejas. El choque de R6781 y R6783 es de las paridades.
* **Aviso.** Los nombres de las componentes ocultas (`99.1`) dependen de la máquina: 22 de los 72 conjuntos guardados no se leen aquí. Hay que guardar carga y sector, no el número.

## 256. Correcciones

1. **M3, títulos:** R7514, R7563 y R7566. Los ceros de F siguen; «todas las parejas con masa» y «rango 3», no.
2. **M3, sustituidos por R8081** (masas, fuerzas, protón y cuentas con coeficientes por componente): R7567, R7594 a R7598, R7602 a R7604, R7609, R7619, R7628, R7664, R7665, R7668, R7704, R7705, R7708, R7758 a R7760 y R7763. El informe pedía diez de ellos; los otros doce se apoyan en las mismas masas. **M3 no tiene hoy una cuenta de elegidos contra reproducidos.** Aguantan R7663 (cero), R7703 y R7707 (solo usan W) y R7761 (rango 2).
3. **R7252 y R7533** (clase 23): sin apoyo, no refutados.
4. **Marcas de provisional** (sección 249): se levantan en R7933, R7824, R7905 (A2) y R8043; quedan resueltas solo para los rangos en R7682, R7683, R7687, R7834, R7836 (punto 28) y R7637, con la cuenta sin repetir; siguen en R7615, R7715, R7745 y el punto 23.
5. **R7736 y R7784 (M7):** los coeficientes sí respetaban el grupo oculto; falta quitar las direcciones comidas.
6. **Signo:** las 13 notas de la sección 253; R7868 a R7871, R7162 y R7300, repetidos o comprobados, siguen.
7. **R8053 (T2):** se exigía «ninguna fuente»; T3 enseña que bastan pocas y transversales. T2 no se ha buscado así.
8. **R7370, R6781, R6783, R7872, R8010, R8017 y R8058:** nota.

Las secciones que citan el recuento de M3 (179, 186, 201, 220, 228, 235, 242 y 249) se leen con el punto 2.

## 257. Clasificación «elegidos contra reproducidos» a 27 de diciembre, primera

| contenido y punto | elegidos | reproducidos | estado |
|---|---|---|---|
| M1, B2 (R8087) | 3 + 20 posiciones | **11 de 13** con su relleno; 9 o 10 con otros | firme, un código |
| M1, principal, grado 7 (R7683) | 5 | 11 en el 5 % o 15 %; 10 o 9 en la mitad | rangos firmes; porcentajes sin repetir |
| M1, 28 (R7834) | 3 | 9; 10 en 5 de 20 | rangos firmes; cuenta sin repetir |
| M1, 23 (R7836) | 4 | 9 | provisional |
| M1, A2 (R7905) | 3 | 7 u 8 en cuatro rellenos | firme |
| M2 (R8043) | 7 | 7 fijos y 0 a 2 más | firme hasta grado 8 |
| M7 (R7783) | 13 | 9 o 10 | falta quitar direcciones comidas en neutrinos |
| M4 (R7637) | 3 | 7 | rangos firmes; cuenta sin repetir |
| M3 (R8081) | 40 y, además, las masas que son cero | **sin cuenta válida** | — |
| SU(3)⁷ | 0 | 3; sin top | sin sorteos |
| T1 | 0 ajustados | 2 garantizadas | sin sorteos |
| **T3, X (R8073, R8079)** | 0 ajustados; red, plano, desplazamiento, Y y conjunto | **3 garantizadas** (1, 3 y 6) [dos: sección 270], con mucha materia de más | sin sorteos |
| T3, A (R8075) | igual | 1 completa y dos a medias; **F sin cerrar** | no es un vacío probado |

M12 no entra: 228 números sin conocer y ninguna comparación con medidas. M5, F73D172E8E3C (su mejor punto no cambia por el signo) y 34D17760649D (no leído) siguen como estaban.

## 258. Estado y trabajo abierto

**Vacíos buenos: ninguno.** Candidatos: M2, T1 y M12 (sube: ceros certificados con materia completa, con los límites de la sección 254). Abiertos: M1, M3, M4, M8, M11, T3 y 2790 sin paridad. En reserva: T2, M9, M10, A6 (1, 2) sin paridad y SU(3)⁷. T3 pasa de candidato a abierto porque su informe lo propone así: el vacío probado y el contenido bueno son puntos distintos. T1, que sigue candidato, no está mejor que T3; revisar los dos a la vez.

**En marcha, sin conclusiones aquí:** `m1-m4-lists` (R8090 a R8099), `protected-f` (R8110 a R8119) y `t3-point-a` (R8120 a R8129). En cola: rama de la semilla 2 de M3; `local-wide-20` y `local-wide2b`, que usan los programas del signo.

**Dudas.** (1) Un autor en cada rama. (2) 433 registros clasificados por lectura. (3) M12: serie fuera de control. (4) 0,86 supone lo demás pesado. (5) La alineación de M3 es un hecho de los puntos, no una consecuencia probada de F = 0.

**Identificadores sin usar:** R7899.

## 259. R8090 a R8097: conjuntos dados por una simetría en M4 y M1

Informe `m1-m4-lists.md`. Continúa la sección 245: conjuntos de vevs con una simetría R de orden 3, donde W = 0 a todo grado, dentro de cada Z₂ que protege al protón. Un autor. **Son ceros de una W cortada, con números sorteados desde grado 5; no son vacíos del modelo.**

* **Listas (R8090, R8093).** Miradas las 132 Z₂ de M4 y las 273 de M1. F = 0 tiene solución genérica desde grado 5 en M4 y desde 6 en M1 (antes, 7 y 13 con Higgs protegido). 71 y 107 conjuntos resolubles hasta grado 8. En M1 quedan 8848 conjuntos de exceso negativo sin recontar y 58 de grado 8 sin mirar sus masas.

| | M4, 32 vevs (R8091) | M1, 37 vevs (R8094) | M1, 35 vevs (R8096) |
|---|---|---|---|
| F = 0 desde grado | 8 | **7** | 9 |
| V (70 cifras), repetido al integrar | 8·10⁻¹³⁹ | 3·10⁻¹¹⁶ | 5·10⁻¹¹⁸ |
| planas reales; vev mayor | 6; 0,50 | 8; 0,58 | 10; 0,41 |
| parejas de más | todas con masa | todas con masa | todas, un segundo par de Higgs desde 10 vevs |
| par de Higgs con μ = 0 en W | uno, protegido | uno, protegido | uno, protegido |
| rangos up / down / leptones | 3 / 3 / 2 | 1 / 1 / 1 hasta 5 vevs | 1 / 1 / 0 o 1 |
| uᶜuᶜdᶜeᶜ | desde 3 vevs | desde 2 vevs | **nunca** |
| términos de F al subir el grado | crecen, 0,34 a 1,96 | 0,26 a 0,20, sin bajar | bajan, 0,17 a 0,008 |
| μ desde K (sección 261) | **no** | sí, 3 vevs | **no** |

* En los tres: Q dᶜ L, L L eᶜ, uᶜdᶜdᶜ y L H_u nunca; ningún grupo oculto; el cero sobrevive dos grados más, con vevs que se mueven por factores de 2 a 5.
* **Lo que no arregla ningún coeficiente.** Un leptón cargado de M4 (32) sin masa en W (R8092). Dos quarks up y dos down de M1 (35).
* **uᶜuᶜdᶜeᶜ en M1 (R8095).** Lo prohíben 23 de 1325 conjuntos de exceso no negativo; ninguno prohíbe a la vez Q Q Q L.
* **Los ceros exactos cuentan (R8097).** Quitan la solución en M4 con 33 y 38 vevs y suben el vev mayor de M1 (37) de 0,33 a 0,58.
* No salen las jerarquías: en M4, up 1,96, 0,13 y 0,09; en M1 (37), bottom mayor que top.

## 260. R8120 a R8129: T3 entre el punto X y el punto A

Informe `t3-point-a.md`. Palabras: *f* = parejas de singletes ±½; *D* = parejas (1,2)₀; *t* = parejas (3,1)₁/₆; *d*, *L* (Higgs incluido). El informe cuenta los dobletes D de uno en uno; aquí, por parejas, como `k-masses`.

* **Un índice (R8120).** N = direcciones planas dentro del conjunto − condiciones F independientes. De los 3¹⁶ caracteres de orden 3, 5460 órbitas con N ≥ 0 y D = 0. Con un Z₂ gauge, 740 de 873 núcleos y hasta 7 condiciones.
* **Vacíos a todo orden (R8121).** W = 0 por simetría; las pocas F que quedan, resueltas y transversales a vevs pequeños:

| | vevs | condiciones = rango | V | sobra, sin masa en W | extra oculto |
|---|---|---|---|---|---|
| **P34** | 64 | 4, cúbicas | 6·10⁻¹⁰⁶ | 8 f, 2 D, 4 t, 2 d, 2 L | nada (SU(3) puro) |
| P36 | 51 | 7, hasta grado 7 | 7·10⁻¹⁰² | 8 f, 3 D, 4 t, 2 d, 2 L | nada |
| P44 | 66 | 4, cúbicas | 4·10⁻¹⁰³ | 10 f, 4 D, 6 t, 2 d, 1 L | nada |
| P29 | 34 | 4, grado 5 | 8·10⁻¹⁰⁰ | 10 f, 3 D, 3 t, 2 L | 3 generadores, solo neutros |
| P53 | 71 | 3, cúbicas | 1·10⁻⁵⁹ | 12 f, 4 D, 4 t, 5 d, 3 L | 10 generadores, dos U(1) |

* **P34, trece comprobaciones (R8129).** Garantizadas la 1 y la 3; la mitad de la 6 (uᶜdᶜdᶜ = uᶜuᶜdᶜeᶜ = 0 a todo orden). **[La 6 cae: los dos términos están permitidos; sección 270.]** Rangos posibles 3, 3 y 1 (R8128). Fallan: 14 parejas fraccionarias, las fuerzas, Q dᶜ L permitido, muon y electrón. 0 ajustados.
* **Punto A (R8124).** F = 0 se rompe a **grado 13** en cuatro fuentes; coeficientes sin calcular. 38 direcciones para 38 condiciones: por recuento, no hay vacío de vevs pequeños cerca. *Registrado como numerical, un escalón por debajo de la propuesta:* la cuenta de identidades se hizo con programas que no están en el repositorio.
* **Fuerzas a dos lazos (R8127).** A falla por **1,08** (0,86 a un lazo). P34 y P36: el color diverge a 5·10¹⁴ GeV con los extra a 3 TeV; P44, a 2·10¹⁰. P29 llega, con fallo 5,2.
* **Carga fraccionaria (R8125, *symbolic*).** Ningún grupo oculto puede ligarla toda. La primera salida de R8072 queda cerrada en T3.
* **Q dᶜ L (R8126).** Permitido en todo conjunto con el contenido de A; prohibido en P53, que solo da un up y ningún down.
* **Abierto (R8122, R8123).** {4 f, 1 D, 2 t, 2 d, 2 L}: 21 de 26 condiciones resueltas. {2 f}: 21 de 31, con 12 direcciones de margen.

## 261. R8150 a R8159: masas que vienen de romper la supersimetría

Informe `k-masses.md`. Reglas de selección; **ningún coeficiente de K está calculado y los tamaños son heurísticos**. w = clase de W, 3w = 0.

| clase de la pareja | de dónde sale su masa (R8150, *heuristic*) |
|---|---|
| w | de W: escala de la cuerda, con sus vevs |
| 0 | de K al romperse la supersimetría: del orden de m_S (mecanismo de Giudice y Masiero) |
| 2w | de ninguno: como mucho m_S²/M, unos 0,02 eV con 3 TeV |
| otra | de ninguno mientras no se encienda un neutro de esa clase |

Salidas para 2w: un sector oculto con un término F de esa clase; un neutro ligero de otra clase encendido cerca de m_S; lazos de campos ligeros. Ninguna está construida.

* **T3 (R8151, R8152, *symbolic* las clases).** n(2w) − n(0) = 1 módulo 3 en f + D y en f + t. En A, su D y su t son 2w. En los seis vacíos certificados queda materia fraccionaria fuera de K: 4 f y 4 t en P34, todas en P53. En X y en T1 las que quedan son de «otra» clase.
* **281 de 11 334 conjuntos de T3 (R8156)** dejan masa en K a todas las parejas. El mejor: 1 f, 1 D, 1 t y un par de Higgs, margen 4, fallo 1,11 (1,08 a dos lazos). **Pasa la cuenta; no está resuelto.** Mismo control en los dos abiertos de la sección 260: en {2 f} las dos van en K; en el de peso 22, dos f y el D son 2w.
* **μ (R8153, R8154, R8157).** Clase 2w en M4 (32) y M1 (35): un chargino por debajo de 80,4 GeV, contra 103,5 de LEP. **Se apartan esos dos conjuntos, no los modelos.** Permitido en K en M1 (37), con 3 vevs, M1 (31), con 4, y M2 (42), con 2. De repuesto, 33 conjuntos de M4 y 44 de M1, sin resolver.
* **Yukawas (R8155, *heuristic*).** Un cero de W vale a lo sumo 10⁻¹⁴ en K: sigue siendo cero.
* **Carga ½ estable (R8158).** Pide más de unos 600 GeV (singletes, dobletes) o 1,9 TeV (tripletes) **y** un recalentamiento por debajo de m/75: 40 GeV para 3 TeV. Es una hipótesis elegida.
* **Fuerzas (R8159).** Con todo a 3 TeV, de los vacíos certificados de T1 y T3 solo P29 llega a la cuerda, con fallo 5,5. En T1 la hipercarga diverge a 2·10¹³ GeV.

## 262. R8110 a R8115: Higgs ligero, tres familias y equilibrio a la vez

Informe `protected-f.md`. Coeficientes generales, uno por invariante oculto. Búsqueda con caminatas cortas: **no encontrarlo no prueba que no exista.**

* **Ningún contenido cumple las cuatro cosas**: μ = 0 a todo orden, todas las parejas con masa, rangos 3, 3, 3 y F = D = 0 (R8112). Con las tres primeras completas, a F le sobran al menos 3 condiciones (4BD66A524590 y 9DAE2598541C). Antes, con todos los vevs encendidos, de 6 a 56.
* **El más cercano, contenido 52 (R8110).** 52 vevs, μ = 0, rangos 3, 3, 3, F = D = 0 desde grado 6, dos direcciones planas, solo el Modelo Estándar. Quedan sin masa un par e y un par L–H_u. Sin paridad de materia: uᶜdᶜdᶜ, Q dᶜ L y L L eᶜ, permitidos.
* **Sus fuerzas no encajan.** El 52 falla por 2,7 a un lazo con cualquier elección de masas (R7098 a R7101; tope 0,5). Vale como ejemplo de que las cuatro condiciones casi caben, no como modelo: en el mapa sigue descartado por las fuerzas.
* **Cero explícito (R8111).** V = 4,5·10⁻¹⁴³ con un sorteo. Dice que el sistema tiene solución, no que la cuerda la tenga.
* **Por qué cuesta (R8115, *symbolic*).** Una carga que protege a H_u frente a todos los L suma negativo sobre los neutros: tiende a haber más condiciones que vevs. No lo prohíbe.
* **Trampa de cuenta (R8114).** Las direcciones gauge se cuentan en un punto general de la órbita oculta. Con la cuenta mala, 9DAE2598541C parecía cumplirlo todo.

## 263. Correcciones

1. **Parejas comidas (R8113).** `zero_scan.py` y `mu_nogo_certificates.py` descuentan dos parejas por cada vector roto y su conjugado; es una. **R7893: 62 contenidos, no 65** (título corregido); 52 y 64 pierden una masa L–H_u y 77 un rango de leptones. **R7370: a lo sumo 69 de 72, por releer.** Nota en R7371 a R7374, R7895 y R7896. R7384 comprobado por lectura: sus programas no usan esa cuenta. Los dos programas siguen sin parche.
2. **Signo de dos dobletes en `generic-count`:** multiplete 39 de M1; 67 y 73 de M4. Nota en R8031, R8033, R8036 y R8038, sin repetir uno a uno. Las listas nuevas llevan el signo bueno. R8030 y R8035 solo usan cargas.
3. **R8075 (título):** en A los términos de grado 13 rompen F = 0. **R8077:** 1,08 a dos lazos. R8073, R8074, R8076 y R8079: nota.
4. **R8072 y R8058:** qué pasa con sus salidas. **R8052 (T1), R8034 (M10) y R7872 (M2):** qué parejas pesan en K.

Las secciones 245, 251, 255 y 257 se leen con estos puntos.

## 264. Clasificación «elegidos contra reproducidos» a 27 de diciembre, segunda

No cambia ninguna fila de la sección 257 salvo T3. Se añade:

| contenido y punto | elegidos | reproducidos | estado |
|---|---|---|---|
| **T3, P34 (R8129)** | 0 ajustados; modelo y conjunto | **2 garantizadas** (1 y 3) y media (6) [la media cae: sección 270] | vacío a todo orden; 14 parejas fraccionarias |
| T3, X | igual | 3 garantizadas | vacío a todo orden; más materia |
| T3, A | igual | fuera de la lista | ya no se espera que sea un vacío |

M1 (37), M4 (32), M1 (35) y el contenido 52 no entran: ceros de una W cortada con coeficientes sorteados, sin comparación con medidas.

## 265. Estado y trabajo abierto

**Vacíos buenos: ninguno.** Criterio del mapa aplicado por igual: *candidato* pide, en un mismo punto, un equilibrio resuelto y un contenido de materia sin parejas de más que choquen con lo medido, con sus límites a la vista; *apartado* pide un hecho experimental o una inconsistencia.

| modelo | estado | razón |
|---|---|---|
| M1 | **candidato** (sube) | el de 37 vevs junta cero de F y D, ninguna pareja de más, Higgs protegido y μ permitido en K; mismo nivel que M12: W cortada y serie sin control |
| M4 | abierto | su conjunto completo (32) choca con LEP por μ; los 33 de repuesto no están resueltos |
| T3 | abierto | vacíos exactos, pero con materia fraccionaria sin salida; los 281 conjuntos buenos, sin resolver |
| T1 | **en reserva** (baja) | mismo examen que T3 y peor en todo: seis parejas de carga ½, hipercarga que diverge; la salida es otro punto sin calcular |
| contenido 52 | descartado, como estaba | sus fuerzas fallan por 2,7 con cualquier masa; su conjunto se guarda como resultado, no como modelo |

Candidatos: M1, M2 y M12. Apartados los conjuntos M4 (32) y M1 (35), y el punto A de T3 en reserva: su caída es un recuento.

**En marcha, sin conclusiones aquí:** `m12-higher` (R8130 a R8139), `m4-exact` (R8140 a R8149), `t3-small` (R8160 a R8169). En cola: parche de las parejas comidas y las 13 entradas con el signo en riesgo; semilla 2 de M3; `local-wide-20` y `local-wide2b`; segundo código para los coeficientes invariantes.

**Dudas.** (1) Un autor y un código en las cuatro ramas. (2) La regla de K es un argumento, no un cálculo; de ella dependen los dos conjuntos apartados. (3) La serie de W en M1 (37) y M4 (32) no está bajo control. (4) M1 (37) solo tiene rango 1 comprobado hasta cinco vevs: sube por contenido y equilibrio, no por masas de familias.

**Identificadores sin usar:** R8098, R8099 y R8116 a R8119.

## 266. R8130 a R8139: M12 con sus coeficientes calculados

Informe `m12-higher.md`. Continúa la sección 254. Un autor y un código.

* **Regla nueva (R8130, *symbolic*).** El coeficiente es una integral que no cambia al permutar los campos. Se promedia el integrando sobre las permutaciones en un punto cualquiera: promedio cero, coeficiente cero; dos promedios proporcionales, coeficientes en esa proporción. Vale con cero o dos campos de torsión y si las integrales convergen. Control: 1271 amplitudes guardadas, ningún cero falso ni proporción mala, 5 ceros guardados que no ve.
* **Coeficientes (R8131, R8132).** 25 de los 27 de grado 5 y 6, tres de ellos cero exacto. Faltan los dos de (18,22,47,76,84,92), con cuatro torsiones. De los 228 sorteados quedan 75. A grado 7 y 8 solo 41 de 127 integrales bajan del 2 % de error. Tres valores (1/2, 2^(−1/3), 2^(−7/6)) están identificados, no demostrados.
* **Los 73 campos encendidos (R8133, R8134).** Ocho ceros aislados en tres sorteos, V < 10⁻¹²⁰. El grado 8 es el término mayor en 34 a 48 de las 73 ecuaciones. A grado 9 llegan dos de cuatro, con los vevs movidos por 1,5 a 1,7. **No es un vacío del modelo.**
* **Por qué (R8135, *symbolic*).** Tres cúbicas no tienen quien las compense a grado bajo; (53,79,84), hasta grado 8. O se anulan por alineación o son iguales a términos de grado 7 u 8.
* **Con campos apagados (R8137).** Con 40 a 46 campos apagados, ningún término de F existe hasta grado 8 (un caso, 9), valgan lo que valgan los coeficientes. D = 0, vev mayor de 0,18 a 0,22, oculto roto, 19 o 20 direcciones planas. V de F: 10⁻¹⁸⁵ en un caso y unos 10⁻³⁹ en dos, por redondeo.
* **Le falta materia (R8138, R8139).** Como mucho 13 de 17 parejas con masa hasta siete vevs, y un solo top, 0,707. Búsqueda local, sin cota. No se dan fuerzas ni protón.
* **Cuidado.** Dos de los tres casos ya tienen términos a grado 9, y del tercero no se ha mirado más. La lección de la sección 270 se aplica aquí.

## 267. R8140 a R8147: M4 con sus coeficientes calculados

Informe `m4-exact.md`. Un autor. No están calculados los términos con cuatro torsiones; casi todo desde grado 8 sigue sorteado.

* **El conjunto de 32 vevs cae (R8140, *symbolic*).** F(91.1) = 58.2 · 82.0 · (1 + J) a todo grado. F = 0 pide |J| = 1, y J empieza a grado 7: no hay cero con la serie controlada, para ningún coeficiente. Además μ es de clase 2w (R8142) y un leptón no pesa nunca (R8092).
* **Los 33 con μ en K (R8143).** 29 no admiten vevs pequeños hasta grado 8; los otros cuatro permiten Q dᶜ L y L L eᶜ. Ninguno sirve entero. Sus partes, sí:

| | 35 vevs (R8144) | 25 vevs (R8145) | 29 vevs (R8147) |
|---|---|---|---|
| V; vev mayor | 2·10⁻¹¹⁹; 0,23 | 2·10⁻¹³⁶; 0,42 | se para en 10⁻⁴²: **sin certificar**; 0,34 |
| términos de grado ≥ 5 frente a 3 y 4 | 2 % | 24 % | 12 % en el mejor sorteo |
| sorteos con cero; grado | 12 de 12; 12 | 8 de 8; 13 | 6 de 6 guardados; 13 |
| ecuaciones presentes / posibles | **11 / 11** | 10 / 12; cinco dependen de números sin calcular | 14 / 14 |
| parejas de más ligeras | 1 L, 2 d, 2 e | **ninguna** | 3 de dobletes |
| Higgs | el ligero no tiene top | μ en K | top cúbico |
| masa en W | – | un up, un down, ningún leptón | – |
| fallo de fuerzas (tope 0,5) | 18 | 8,2 a 8,5 | 6,4 |
| Q dᶜ L | cúbico | permitido | – |

* En el de 25 vevs uᶜdᶜdᶜ y L L eᶜ no aparecen nunca; uᶜuᶜdᶜeᶜ desde 4 vevs. Vida del protón y neutrinos, sin calcular.
* **Coeficientes (R8141).** Cerrados hasta grado 6; integrales con error a grado 6 y 7. **Aviso:** en el conjunto de M1 con 32 vevs desajustan 0,589 con la simetría oculta. *(Retirado el 27 de diciembre: es el error de tres integrales, R8765, sección 309.)*
* **M1 (R8146).** 32 y 37 vevs, ceros con los cúbicos y cuárticos exactos, seguidos a grado 10. Este 37 no es el de R8094.

## 268. R8170 a R8179: M1, una parte de 35 vevs

Informe `m1-exact.md`. Un autor; el cero, evaluado también con otro programa (R8175).

* **La lista (R8170).** 3123 conjuntos con un solo par de Higgs, μ en K y top permitido; recorridos los primeros 1925 con todas sus partes: quedan 80. De los otros 1198 solo se miraron 22. **Ninguna da masa a las tres familias en W:** lo mejor es (2, 2, 3). uᶜuᶜdᶜeᶜ está permitido en las 80 (R8171).
* **El elegido (R8173, R8174).** El de 37 de R8094 no admite vevs pequeños entero; apagando 122.0 y 62.0, sí. 20 ecuaciones, 19 condiciones para 35 vevs. Hasta grado 8, 203 de 245 términos sorteados. Hay ceros en todos los sorteos, también con lo sorteado por 0,1 a 10; 39 de 39 seguidos a grado 10. **El cero existe siempre; dónde cae, no se sabe.**
* **El punto guardado.** V = 3·10⁻¹⁴⁰, vev mayor 0,58. Los términos altos pesan el 10 % y no bajan de grado 8 a 10.

| en el punto guardado | sale | |
|---|---|---|
| familias, un Higgs con μ en K, parejas de más por encima de 2·10¹⁴ GeV | sí | reproducido (R8177) |
| protón, dimensión 4 | prohibido a todo grado | reproducido (R8171) |
| y_t; y_b | 0,43 a 1,9; 0,16 a 0,95 | elegido; pide tan β de 30 a 150 |
| up, down, electrón, muon | 0 en W | no |
| fuerzas, sin ajustar masas | fallan por 3,1 a 3,5 | no (R8178) |
| protón, dimensión 5 | pide m_S ≥ 5·10¹¹ GeV; ahí las fuerzas fallan por unos 10 | choca (R8178) |
| neutrinos | dos sin masa; el tercero ≤ 10⁻¹¹ eV | no (R8179) |

* **El choque (R8172, R8176).** Con top cúbico, lo visto o deja una pareja casi sin masa o no tiene cero. El 37 controlado de R8146 deja tripletes de color de **0,3 a 8 GeV**, excluidos: ese conjunto queda apartado.

## 269. R8160 a R8167: S1, un vacío de T3 con salida para toda su materia

Informe `t3-small.md`. Palabras de la sección 260: *f*, *D*, *t*, *d*, *L*, por parejas.

* **La lista de 281 (R8160).** Los contenidos más ligeros no se resuelven: quedan de 11 a 20 condiciones. La regla de K, puesta dentro de la búsqueda (682 de 873 núcleos), da 3972 conjuntos (R8161). Es una cuenta.
* **S1 (R8162).** Sobran 4 f, 4 D, 4 t y 2 d, más un par de Higgs. 83 vevs, W = 0 a todo orden, 8 condiciones de rango 8, V = 9·10⁻¹⁰¹; resuelto con vevs medios de 0,15 a 0,008 y otras cinco elecciones de los coeficientes. Oculto: solo SU(3) puro. **Todas las parejas tienen permitida una masa en K, y sin ningún vev delante** (R8164).
* **Lo que no da.** Rangos en W 2, 2 y 1: faltan un up, el electrón y el muon. Con las parejas a 3 TeV el color diverge. Con **una** escala elegida, 5·10¹³ GeV, las fuerzas fallan por 0,42; con **dos**, por 0,01 (R8166). Nada explica que las parejas pesen diez órdenes más que los compañeros; a una escala común, 1,8. Carga ½ estable: recalentamiento por debajo de unos 7·10¹¹ GeV (*heuristic*).
* **Protón: abierto (R8165).** uᶜdᶜdᶜ desde 6 vevs, junto con Q dᶜ L. Vida sin calcular (`t3-proton`, en marcha).
* **Otros (R8163, R8167).** S2 a S4: exactos solo con los cúbicos, con 33 a 49 parejas. B1, B2 y B4: a falta de una a tres condiciones. B3: un U(1) de más. B5 y B6, retirados al repetirlos.

## 270. Correcciones y lecciones

1. **T3 y el protón (R8165).** `t3_vacuum_physics.py` usaba una raíz equivocada del color para el segundo antitriplete y contaba siempre cero. **R8076, sustituido** (lo de Q dᶜ L sigue). uᶜdᶜdᶜ está permitido en el contenido de A (6 vevs), P34 y P44 (13), P36 (8) y P53 (2). En P29 es cero, pero uᶜuᶜdᶜeᶜ no.
   *Visto al integrar, con el programa corregido:* **X también los permite** (uᶜdᶜdᶜ con 2 vevs), y el conjunto {2 f, 2 L}, que R8126 daba por limpio de los cinco operadores, permite dos.
   Consecuencias: título de **R8126**; **R8079**, X garantiza dos y no tres, A una y media de otra; **R8129**, P34 garantiza dos. En X y P53 Q dᶜ L sigue prohibido.
2. **R8106:** «falla a grado 7» solo en puntos generales (R8136). R8107 a R8109: nota.
3. **R8091, R8094 y R8157:** qué ha pasado con esos conjuntos. **R8121, R8152 y R8156:** nota por S1.
4. **Ecuaciones tardías.** «Sin ecuaciones hasta grado 8» no quiere decir que no las haya. En M4, al llegar a grado 11, 68 de 89 candidatos se quedan sin cero en doce arranques (R8147). En M1, igual desde grado 9 (R8172). Hay que contar los campos que pueden tener ecuación **a algún** grado.
5. **Que haya cero no es saber dónde.** En M1 existe en todos los sorteos, pero y_t cambia de 0,43 a 1,9.
6. **Regla del promedio (R8130):** usarla antes de sortear o integrar.

Las secciones 251, 257, 260 y 264 se leen con el punto 1.

## 271. Clasificación «elegidos contra reproducidos» a 27 de diciembre, tercera

Solo filas nuevas o cambiadas; el resto, en las secciones 257 y 264. **Las fuerzas fallan en las tres primeras si no se elige ninguna masa; en M12 no están calculadas.** Las tres no se han pasado por las trece comprobaciones.

| contenido y punto | elegidos | reproducidos | fuerzas | estado |
|---|---|---|---|---|
| **M1, 35 vevs (R8173)** | conjunto, punto en 4 planas (sube el top), m_S, tan β; 203 coeficientes sorteados | tres familias, un Higgs, nada de más ligero, protón de dimensión 4 | 3,1 a 3,5 | cero en todos los sorteos |
| **M4, 25 vevs (R8145)** | conjunto, punto, escala de compañeros; cinco ecuaciones con números sorteados | tres familias, un Higgs, nada de más ligero, top pesado | 8,2 a 8,5 | cero en todos los sorteos |
| **T3, S1 (R8162)** | conjunto y una o dos escalas | tres familias, un par de Higgs, ningún U(1) de más | 0,42 con una escala elegida; 0,01 con dos; 1,8 sin separarlas | vacío a todo orden con coeficientes desconocidos de módulo uno; protón abierto |
| M12, apoyos planos (R8137) | conjunto; unos 20 vevs libres | V = 0 hasta grado 8 o 9; un top | no calculadas | materia incompleta |
| T3, P34 (R8129) | 0 ajustados | **2** garantizadas, ya sin la media del protón | divergen | corregida |
| T3, X (R8079) | 0 ajustados | **2** garantizadas, no 3 | divergen | corregida |

## 272. Estado y trabajo abierto

**Vacíos buenos: ninguno.** Mismo criterio que en la sección 265.

| modelo o conjunto | estado | razón |
|---|---|---|
| M1 | candidato | su parte de 35 vevs junta cero, un Higgs y nada de más ligero |
| M12 | candidato | ceros completos sin control, y ceros controlados sin toda la materia |
| M4 | abierto; el de 25 vevs, candidato como conjunto; el de 32, apartado | la mitad de las ecuaciones del 25 depende de números sin calcular |
| T3 | abierto; S1, candidato como vacío | protón sin calcular y escalas sin explicar |
| M1, 37 vevs de R8146 | apartado (el conjunto) | tripletes de color de pocos GeV |
| M1, 37 vevs de R8094 | en reserva | sustituido por su parte de 35 |

Candidatos: M1, M2 y M12, más los conjuntos S1 y M4 (25).

**En marcha, sin conclusiones aquí:** `old-checks` (R8180 a R8189), `controlled-sets` (R8190 a R8199), `t3-proton` (R8200 a R8209). En cola: semilla 2 de M3; `local-wide-20` y `local-wide2b`; segundo código para los coeficientes invariantes.

**Dudas.** (1) Un autor en las cuatro ramas; un código en casi todo. (2) El desajuste de 0,589 de M1 (32). (3) M12 a grado 9 o más con campos apagados. (4) Otros programas con cuenta propia de uᶜdᶜdᶜ no se han repasado; el error está solo en el de T3, por lo leído. (5) S3 y S4: su protón no está leído.

**Identificadores sin usar:** R8148, R8149, R8168 y R8169.

## 273. R8220 a R8230: D = 4 a partir de los quarks observados

Informe: `agents/opus-5.5-high/reports/origin.md`. **Corregido por la sección 281:** el resultado pide la violación de C como hipótesis; con la de P sola hay contraejemplos en D = 10 y 6. CPT quita 2, 6 y 10; la cuerda, solo 8. H3 y «D par» sobran.

**Hipótesis.** (H1) D par, espacio plano, CPT. (H2) Hechos medidos: la fuerza débil distingue quark de antiquark a igual quiralidad; el color es vectorial; número neto N ≠ 0 de dobletes de quarks. (H3) Un solo campo B, con p₁ − Σ k tr F² y k₃ > 0 (heterótica perturbativa).

**Resultado (R8220 a R8223, *symbolic*).** Para 2 ≤ D ≤ 10, D = 4.

1. Con n = (D − 2)/2 planos transversales, CPT cambia la quiralidad por (−1)ⁿ. Cargas distintas de sus conjugadas a igual quiralidad piden n impar: D = 4 u 8.
2. En D = 8 la anomalía de los quarks es N · tr F₃³ · tr F₂² / 12. Cancelarla con un B exige X ∝ tr F₃³ y produce k₃ tr F₃² tr F₃³, ausente por ser vectorial el color. Contradice k₃ > 0.
3. En D = 4 la anomalía de una familia es cero.

| D | anomalía de una familia | ¿la cancela un B con niveles positivos? | ¿n impar? |
|---|---|---|---|
| 2 | no nula | no | no |
| **4** | **cero** | no hace falta | **sí** |
| 6 | no nula | sí, niveles (3, 1, 3) | no |
| 8 | no nula | no | sí |
| 10 | no nula | no | no |

**Contraejemplo a «materia quiral implica D = 4» (R8224, R8225, *numerical*).** D = 8, SU(9)² × U(1)², sin taquiones ni supersimetría a nivel árbol, con (84,1) + (1,84) + 3(9,9) + 3 singletes. Comprobado por igualdad de niveles y anomalías, no con la función de partición.

**Giro común (R8228 a R8230).** Si el mismo giro actúa sobre los planos internos derechos y sobre otros tantos de E8: planos de carga = planos de espacio + 4. Una familia es el espinor de cinco planos, así que n = 1 y D = 4; en D = 6, 8 y 10 cada familia sale con su espejo. **El giro común se impone.** No cubre los A₂³, con color a nivel 2.

**Límites.** Las cargas se midieron en D = 4: no es una explicación. No sale el número de familias. Fuera: D impar, varios campos B, cinco-branas, otras cuerdas. R7914 sigue en pie, porque allí se usa solo la consistencia; R7915 tiene otras hipótesis. R8226 se registra como `heuristic`: no se ha abierto la referencia.

## 274. R8240 a R8252: E1, E2 y lo que no se puede tener a la vez

Informe: `relations.md`. Notación: t es la carga de W; δ_u, δ_d, δ_e, la suma de cargas de cada determinante de Yukawa menos 3t; ε_x, la suma de (carga de la pareja − t) sobre las parejas extra de tipo x.

    E1:  μ = 4t + δ_d − δ_e + ε_Q + ε_d + 4ε_8 − ε_L − ε_e − ε_W
    E2:  3ΣQ + ΣL = 8t − 4μ + δ_u + δ_d − P,   P = ε_Q − ε_u − ε_d + ε_L − 3ε_8 + 2ε_W

**Hipótesis.** Niveles (2, 2, 10/3), un axión universal, espectro con carga hecho de tres familias, dos Higgs y parejas Q, u, d, L, e, octeto y triplete débil. *Symbolic* (R8240); se cumplen en 35 espectros A₂³ (R8241).

**Corregido por la sección 283:** R8245 repite R7420; R8250 y la mitad de M3 de R8251 están retirados.

**Consecuencias.**

- **Tres familias masivas y nada extra ligero:** μ = 4t. Con t de orden 3, μ = t: permitido en W, nunca neutro. El Higgs ligero solo sale por ajuste u orden alto. Explica las listas con rangos 3, 3, 3: 536 elecciones en M1, 595 en M2 y 38 en M4.
- **Excepción:** 4t = 0. Se da en cargas en la Z₄ᴿ de M6 y del contenido 10; no es un vacío.
- **Con parejas cuya masa sale de K:** μ neutro si n_Q + n_d + n_8 − n_L − n_e − n_W ≡ 1 (módulo 3). Lo mínimo es una d, una Q o un octeto. En M4 hay μ neutro con rangos completos de down y leptones y una pareja ligera.
- **Protón:** con tres familias masivas, parejas pesadas y t de orden 3, los tres QQQL suman t y los tres uude suman 2t, no 0. Ningún grupo puede estar completo. **No protege al protón.**

*Numerical* (R8242): 42 146 elecciones del Higgs ligero (32 877 en M1, 6 846 en M2, 2 423 en M4), sin fallo. **Son elecciones dentro de tres contenidos, no universos independientes.**

**Antecedentes.** μ = 4t estaba en R7110, R7111, R7360 y R7361; la regla módulo 3 con parejas, en R7420; μ · det M_d / det M_e con las fuerzas, en Nir (1995). No se afirma originalidad.

**R1 y R2 (R8248 a R8252, *heuristic* en la cuerda).** Unen fuerzas, μ y determinantes sin las masas de las parejas por separado. Quedan dos números, J1 y J2, sin fijar. **No se predice nada.**

**Corrección de Astra.** El punto de M3 (B565D9970A05), clase 23, solo se reproduce con `RULE_I=shortcut`. A su W le faltan 74 monomios hasta grado 8, 30 de ellos con un solo campo apagado; con ellos V pasa de 2,3·10⁻³² a 1,05·10⁻¹⁰. **No está establecido que J1 y J2 cambien a lo largo de vacíos del modelo.** Visto al integrar: el punto usado de M1 (R7326) tampoco es un cero con los coeficientes exactos (R7610). La cuestión la lleva Astra.

## 275. R8190 a R8195 y R8260 a R8263: M14 (40658D881442)

Informe: `controlled-sets.md`. 14 parejas: 2 e, 3 L, 3 Q y 6 d.

| | conjunto A, 21 vevs | conjunto B, 26 vevs |
|---|---|---|
| cero | F = D = 0 a todo grado, V < 10⁻¹¹⁶ | no: ecuaciones nuevas desde grado 9 |
| parejas con masa en W | 11 de 14 (una L y dos d, solo por K) | 14 de 14 |
| Higgs | dos pares ligeros, sin ajustar | – |
| fuerzas | 0,27 con compañeros a 16 TeV, **ajustado** en 14 direcciones planas; 2 de otros 5 sorteos lo consiguen | – |
| Yukawas | rango 1 cada uno, hasta siete vevs | – |
| protón | falla por unos 22 órdenes (udd y QdL cúbicos con la misma d ligera) | – |
| estado | **candidato como vacío, no como universo** | apartado: equivale a un gravitino de 4·10¹⁰ GeV |

**Lo que supone A.** De 22 ecuaciones posibles, una tiene términos; 19 se excluyen con enteros y 2 con un programa de enteros mixtos (*numerical*). Dos cúbicos, sin calcular, se toman distintos de cero. Los cúbicos de udd tampoco están calculados.

**R8260 (*symbolic*).** Con t de orden 3, μ en K y los tres determinantes permitidos, alguna pareja toma su masa de K. **R8261.** De 485 caracteres R de cinco contenidos, solo dos (clases 61 y 69 de M14) permiten las matrices completas y prohíben la vía de la d ligera o pesada por K. Ninguna tiene vacío con esa materia.

**R8190.** Con parejas entre 0,01 y 1 de la escala de la cuerda y a un lazo, el fallo mínimo es 1,8 en M4 y 1,7 en M12. **R8195:** dos términos dominantes por ecuación no bastan; las ecuaciones dominantes tienen que ser además independientes.

## 276. R7876 a R7892: cierre de las líneas heredadas, y M13

Informes: `local-wide-20.md` y `local-wide2b.md`.

**M13 (C20-D627C772; R7876, R7877).** 18 parejas: 5 e, 6 d, 4 L, 2 Q y un triplete débil (corregido: decía octeto). Modelo Estándar como factor aparte. Una Z₃ exacta (B + L − 2Y, N neto 3) con el top cúbico (y_t/g = 1,12), D = 0 y ventana de fuerzas (0,23). Es el primer A₂³ que junta las cuatro cosas. **F = 0: ver la sección 284, no cabe con la Z₃ exacta y vevs pequeños.** Segundo programa, mismo autor.

**Caso 20 (R7878, R7879).** Muestra cortada a 26 de 75 minutos: 233 modelos exactos, 138 en la ventana, 66 con top y D = 0. Alrededor del 60 % de los modelos interesantes tiene un contenido no visto; 2172 quedan sin mirar.

**Los 290 (R7886 a R7892).** 47 espectros confirmados. Los 9 con Z₃ están fuera de la ventana (1,65 o más); de los que solo tienen paridad, 17 están dentro. De 459 entradas A₂³ conocidas, 105 caben en la ventana y todas tienen S ≥ 5.

## 277. R8200 a R8207 y R8270 a R8276: T3 y el protón

Informe: `t3-proton.md`. Los 992 cúbicos de T3 tienen módulo g (R8270).

**Corregido en la sección 289:** u d d de S1 estaba sobrestimado con K por debajo de 10¹³ GeV (R8366).

**S1 (R8200, R8271).** La d extra tiene udd, QdL y ueD cúbicos de valor g. Las familias no tienen QdL ni bottom cúbicos; el Yukawa del bottom y QdL salen de la misma pieza.

| vevs | protón | bottom | fuerzas |
|---|---|---|---|
| 0,12 | compañeros por encima de 2·10¹⁰ GeV | bien | – |
| 0,015 | a salvo con compañeros a 3 TeV | por debajo de 10⁻¹³ | 7,5 o divergen |
| el mejor del camino | – | – | 3,4 |

**S1, apartado como universo; sigue siendo un cero a todo orden.** Los coeficientes de grado 4 o más se estiman por tamaño.

**Paridad de materia de gauge (R8204, R8205).** De orden 2, conservarla deja siempre un segundo fotón. Órdenes 4 y 9, sin mirar.

**Conjuntos seguros (R8206, R8207).** 224 sin las vías rápidas; 99 bloqueados por una ecuación de un solo término; 27 de los otros 125 probados, sin vacío. **Búsqueda corta, no imposibilidad.**

## 278. Correcciones por identificador

1. **R7370 a R7374:** 67 de los 72 conjuntos siguen completos y los 72 contenidos conservan uno; con la regla N, 64 y 68. Títulos de R7371, R7893 y R7895 corregidos. 72 etiquetas identificadas sin depender de la máquina; 22 cambian (R8180, R8181, R8185).
2. **Signo del intercambio:** de los 13 en riesgo, diez siguen. **R6977** pierde la segunda mitad: en 2AD64AE1B09D hay un conjunto D-plano de 32 vevs con μ prohibido a todo orden y ninguna ecuación de un solo término hasta seis vevs (R8182). **R7313:** 28873897220C y 20C9CC39830A dejan de estar excluidos. **R7486:** E7640B694C90 tiene un udd y cuatro QdL cúbicos permitidos y no nulos.
3. **Muestra de los 433 dados por buenos leyendo:** 12 de 12 siguen; menos del 22 % de fallos con 95 % de confianza.
4. **Segundo programa:** `a2cubed_51_check_rules.py` guardaba términos de simetría equivocada. Corregido (R8186, R8187). No toca ninguna masa de M1, M3 ni M4 hasta seis vevs. El recuento del protón repetido no cambia ningún primer orden en cuatro contenidos (R8213).
5. **M2, 42 vevs (R8210, R8211):** 34 ecuaciones F hasta grado 8; solo μ protegido. De 578 partes que cuidan además del protón, ninguna tiene más campos que condiciones. Fallo de fuerzas mínimo, 1,09 (R8212).
6. **R8166:** se retira el fallo de 0,01; las masas estaban puestas a mano. R8161, R8162 y R8165: nota por S1.
7. **Clase 23 de M3 con `RULE_I=shortcut`:** nota en R7252, R7253, R7255, R7264 y R7533. En **R7326** (M1), nota por R7610.

La sección 272 se lee con esto: S1 deja de ser candidato.

## 279. Clasificación «elegidos contra reproducidos» a 27 de diciembre, cuarta

| contenido y punto | elegidos | reproducidos | fuerzas | estado |
|---|---|---|---|---|
| **M14, 21 vevs (R8191)** | conjunto, 14 direcciones planas, escala de compañeros | tres familias, μ sin ajustar, top cúbico | 0,27, ajustado | cero a todo grado si dos cúbicos no son nulos; protón excluido por 22 órdenes |
| T3, S1 (R8201) | conjunto y escalas | tres familias, un par de Higgs | 3,4 en el mejor caso | **apartado** como universo |

El resto, en las secciones 257, 264 y 271.

## 280. Estado y trabajo abierto

**Vacíos buenos: ninguno.**

| modelo | estado | razón |
|---|---|---|
| M1, M2 | candidatos | sin cambios; el conjunto de 42 vevs de M2 no es un cero |
| M14 | candidato como vacío | protón y familias |
| M13 | abierto, prioritario | falta F = 0 |
| T3 | abierto | S1 apartado; 98 conjuntos seguros sin probar |
| M4, M12 | en reserva | fallo de fuerzas de 1,8 y 1,7 o más con parejas pesadas; no es una prueba, faltan umbrales y parejas ligeras |

**En marcha, sin conclusiones aquí:** `origin-2` (R8300 a R8319), `relations-2` (R8280 a R8299), `m13` (R8320 a R8339). J1 y J2 en M3 (R2398, R2399): Astra.

**Dudas.** (1) Un autor en todo; origen y relaciones, sin revisar. (2) El fallo mínimo de fuerzas de M2 figura como 1,09 (R8212), 0,56 (R7889) y 0,72 (R8190); no está conciliado. (3) Dos cúbicos de M14 sin calcular. (4) En M7 una pareja de tripletes débiles queda sin masa hasta cuatro vevs. (5) 37 entradas de la ventana salieron por no contar las parejas comidas.

**Identificadores sin usar:** R7880 a R7885, R8196 a R8199, R8202, R8203, R8208, R8209, R8214 a R8219, R8231 a R8239, R8253 a R8259, R8264 a R8269 y R8277 a R8279.

## 281. R8300 a R8313, R8340 a R8343 y R8380 a R8390: D = 4 después de la revisión

Informes: `origin-2.md`, `origin-3.md`, `origin-review.md`. El tercero revisa los otros con código propio y una derivación escrita antes de leerlos. Misma línea; ningún otro modelo lo ha revisado.

**Enunciado (*symbolic*, apoyado en resultados publicados).** Cuerda heterótica perturbativa, espacio plano sin bordes, 2 ≤ D ≤ 10. Color con representaciones complejas (N_c ≥ 3) y sin exceso neto de una mano; N ≠ 0 dobletes de quarks netos; ningún exótico neto con color por encima del nivel 1. **(C) A igual mano, la fuerza débil distingue quark de antiquark.** Entonces D = 4.

**(C) es la hipótesis que más trabaja.** En D = 4 y 8 equivale a (P), «las dos manos sienten distinta fuerza débil». En D = 2, 6 y 10 no:

| D | (C) | qué la excluye | contraejemplo si solo se pide (P) |
|---|---|---|---|
| 2 | imposible | CPT | la ley no lo prohíbe con leptones extra; sin ejemplo |
| **4** | **posible** | – | – |
| 6 | imposible | CPT | SO(8) × SU(4)² × SU(3) × U(1)⁴, nivel 1, sin taquiones (R8383, *numerical*) |
| 8 | posible | la cuerda: A₃ k₂ = 12 N | – |
| 10 | imposible | CPT | SO(16) × SO(16), sin taquiones (R8382, recuento exacto) |

Los dos contraejemplos tienen 4 (3,2)₊ + 8 (3,1)₋ netos y color sin exceso; no tienen supersimetría ni nuestros leptones. **CPT quita tres de las cinco dimensiones pares; la cuerda, una.**

**La ley (R8305, R8340).** La suma de grado n de las cargas sin masa es, salvo Green-Schwarz, una forma cuspidal de peso 13 − D/2 + n, y no la hay de peso 14. En D = 8: A₃ k₂ = 12 N, con cualquier materia extra (R8302); en D = 4, A₃ = 0. La primera suma no nula de una familia a una mano es la quinta, producto de tres factores de color y dos débiles (R8342): D = 4 sin grupo unificado (R8343, ya con (C) escrita). Regla corta: d = D/2 − 1 o d ≥ D/2 + 3 (R8381). Los taquiones no entran. Comprobada con giro en los planos de espacio en D = 4, 6, 8 y 10 (R8387).

**Tres colores no son especiales (R8384 a R8386).** Una familia completa cabe en D = 4 con todo N_c ≥ 2. En D = 6, con (P), el nivel de color 12/(N_c + 1) es entero para 2, 3, 5 y 11.

**El 4 de μ = 4t** es ((N_c + 1)/2)² (R8280, R8311): cuenta colores, no dimensiones ni familias, con k_Y/k₂ = 5/3.

**Corregido antes de registrar:** R8301 (faltaba D = 10), R8343 (faltaba (C)), R8300 y R8302 (N_c ≥ 3), R8344 (la serie 1, 231, 27… es Δ por el índice, R8389), R8348 (se añade 27); y origin-3 se equivocaba al decir que a nivel 1 no hay que excluir tripletes netos (R8390).

**Límites.** Compatibilidad, no selección: las cargas se midieron en D = 4. Fuera: dos campos B, cuerdas no perturbativas, tipo I y II. Contraejemplo de nivel alto en D = 8 (R8313): teoría de grupos, potencial sin calcular. Originales de 1986 a 1988 no abiertos; no se afirma novedad.

## 282. R8344 a R8348 y R8388: el número de familias queda libre

- **Libre (R8344, R8345, *symbolic*).** Con SO(10) a nivel 1, o solo con color y fuerza débil a nivel 1, la torre quiral es N por una función fija, entera para todo N.
- **Teorema de orden 3 (R8346, *symbolic*).** Orbifold simétrico Z₃ con dos líneas de Wilson independientes o menos: todo número neto es múltiplo de 3. Con tres líneas falla.
- **Hábito.** Recuento exacto con SO(10) en un E₈: 0, 1, 3, 4, 6, 9, 10, 12, 18, 36 (R8347). Sin SO(10), 6000 sorteos dan también 2, y la revisión 27 (R8348). No salieron 5 ni 7: no prueba nada.
- **Donde D y N entran juntos (R8388, *heuristic*).** La anomalía global SU(2) de D = 6 pide 4N múltiplo de 6 (Dobrescu y Poppitz, hep-ph/0102010). En D = 4 está vacía. No tenemos una cuerda que reúna las dos cosas.

## 283. R8280 a R8293: relaciones, con cualquier número de familias

Informe: `relations-2.md`. Un autor. **E1 y E2** rehechas con otro código, también con cargas discretas por flujo entero (R8280, R8282). **R1 y R2** contra integración directa: 2·10⁻¹³ (R8281). Núcleo de E1: R7110, R7360 y R7420.

**Protección con tres familias (R8283 a R8285, *symbolic*).** Masas desde W **también para todas las parejas extra**, un axión universal, simetría exacta, mezclas medidas y LLH_uH_u permitido obligan a una clase por tipo de materia. Si la clase t de W tiene orden 2ᵃ3ᵇ mayor que 1, QQQL, uude, udd, QdL y LH_u quedan prohibidos a todo orden.

| orden de t | μ | con LLH_uH_u | sin LLH_uH_u |
|---|---|---|---|
| 1 | neutro y también en W: sin proteger | caben los peligrosos | caben |
| 2 | neutro | ninguno | udd y QdL, incluso juntos |
| 3 | permitido en W | ninguno | udd, o QdL con LH_u |
| 4 | neutro | ninguno | uno de udd, QdL, LH_u |

Por tanto 4t = 0 no basta por sí solo.

**Número de familias (R8286).** La protección automática vale para n ≡ 3 o 5 (mód. 6). Entre 2 y 5, solo n = 3 admite también la ordinaria contra QQQL. **Coherencia, no derivación del tres:** usa órdenes hechos de 2 y 3, supersimetría, un par de Higgs y niveles unificados.

**Una d ligera con t de orden 3 (R8292).** μ neutro y las cinco vías prohibidas; pide un elemento de orden 9, que A₂³ no tiene. *Integración 30: sí los hay, pero solo con tres o más parejas de K (R8441).*

**Listas (R8287).** De 1 169 elecciones con rangos 3, 3, 3 en M1, M2 y M4, ninguna da las dos mezclas con simetría exacta. Elecciones del Higgs, no universos.

**M6 (E16B8B00F3E2) y contenido 10 (R8288 a R8291, R8293, *numerical*).** F = D = 0 con Z₄ᴿ exacta y V < 10⁻¹⁰⁰, **con W cortado**: a 12 vevs en M6; a 8 y 10 en el contenido 10. Vev mayor 0,76, 0,90 y 1,06. Desde grado 14, 9 y 11 hay ecuaciones nuevas: **no son vacíos a todo orden**. Fuerzas: fallan de 6 a 17 en los 29 puntos. En el contenido 10, ocho conjuntos pasan la cuenta con términos hasta 99 vevs, pero dejan sin masa las parejas e y los tripletes débiles; búsqueda corta.

**Correcciones.** R8250, `retracted`; de R8251 queda solo M1 (+2,1, coeficientes todos sorteados); R8245, `superseded` por R7420. `impact`: R8251 pasa a depender de R8248 y R7326; R8260, de R8240 y R7420, y con él siguen R8261 y R8263. J1 y J2 en M3 son de Astra (R2398 a R2401, en su rama).

## 284. R8320 a R8326: M13 (C20-D627C772)

Informe: `m13.md`. Un autor. La pareja llamada «octeto» en `local-wide-20.md` es un triplete débil; R8260 a R8263 no la usan.

**Z₃ exacta, −(B + L − 2Y).** Sin anomalías; prohíbe udd, QdL, LLe, QQQL y uude, también a través de las d extra (R8320). **Las F cúbicas y D = 0 se excluyen a vevs pequeños:** 12 apoyos máximos, 12 certificados enteros (R8321, *symbolic* dado el espectro). Los términos siguientes de W empiezan en grado 10. **Los vevs grandes no están excluidos:** la cota no cierra a 0,25, y 48 arranques hasta 0,35 sin cero son una búsqueda.

**Solo paridad de materia (R8324, R8325, *numerical*).** F = D = 0 con 33 vevs, V < 10⁻¹¹⁵, hasta grado 12; tamaños cúbicos exactos, fases y grados 4 o más sorteados. Falla: fuerzas 7,5 a 7,7, un quark d sin masa en W, una pareja e ligera y un fotón B − L. QQQL y uude, permitidos y sin calcular. Probados 3 de 25 conjuntos.

**Materia mínima (R8322, *symbolic*).** Con t de orden 3, μ neutro y Yukawas completas pesan por K: una d, una Q, un octeto, o dos de {L, e, triplete débil}. Solo la d ayuda a las fuerzas (0,05 frente a 0,23). M13 no realiza ninguna con D = 0 (R8323).

**μ pequeño.** Con 10 vevs sale 10⁻⁷ de la escala de la cuerda; por cancelación, un ajuste de 10⁻¹³; otra dinámica, abierta. **R8326:** la Z₃ sola no deja materia oscura estable.

**Estado: apartado, no descartado** (vevs grandes y 22 conjuntos con paridad sin probar). *Integración 29: el choque es de este contenido, no de la Z₃; razón corta en la sección 295.*

## 285. Los tres fallos de fuerzas de M2, conciliados

Leyendo programas y datos guardados, sin cálculo nuevo. Las tres cuentas usan las mismas 16 parejas (6 e, 4 d, 2 L, u, Q, octeto y triplete débil).

| | R8212 | R7889 | R8190 |
|---|---|---|---|
| fallo mínimo | 1,09 | 0,56 | 0,72 |
| pareja más ligera admitida | 0,01 × 1,36·10¹⁸ = 1,4·10¹⁶ GeV | 0,01 × 5,6·10¹⁷ = 5,6·10¹⁵ GeV | igual que R7889 |
| compañeros, desde | 2,5 TeV (primer punto de la malla) | 1 TeV | 3 TeV |
| lazos | dos, con las parejas a uno | uno | uno |

- **0,56 y 0,72:** cambia solo la masa mínima de los compañeros. La combinación (2, 3, −3) da 1/(2π) por cada factor e: ln 3/(2π) = 0,17.
- **1,09:** su ventana empieza 2,4 veces más arriba. Con S = 4 eso cuesta 6 · 4 · ln 2,4/(2π · 8) ≈ 0,42, y pasar de 1 a 2,5 TeV, 0,15: 0,56 + 0,42 + 0,15 = 1,13. El resto, unas centésimas, cabe en los dos lazos. En su propia tabla, con el límite a 0,005 da 0,72, y a 0,003, 0,48.

**Lectura:** M2 se queda a medio punto del tope de 0,5 o lo roza según dónde se corte la masa. No hay contradicción. Estimación analítica con las fórmulas de los propios programas.

## 286. Clasificación y estado

| contenido y punto | elegidos | reproducidos | fuerzas | estado |
|---|---|---|---|---|
| M13, 33 vevs (R8324) | conjunto, 23 direcciones D-planas (5 libres tras F), escala de compañeros | ninguna cantidad medida; tres familias | 7,5 | **apartado** |
| M6, 25 y 16 vevs (R8289) | simetría, conjunto, corte de W, coeficientes | ninguna; sin vías rápidas del protón | 6 o más | **apartado con su Z₄ᴿ** |
| contenido 10 (R8290) | lo mismo, todos los coeficientes sorteados | ninguna | 6 o más | abierto |

**Vacíos buenos: ninguno.** M1, M2 y M14, candidatos sin cambios. Las relaciones y D = 4 (con (C) escrita), vivas como reglas de compatibilidad.

**En marcha, sin conclusiones aquí:** `t3-screen` (R8360 a R8379), `z3-contents` (R8400 a R8419), `origin-4` (R8420 a R8439).

**Dudas.** (1) Todo es de una línea; la revisión del origen también. (2) R8250 deja la cuestión de J1 y J2 a Astra. (3) Los dos cúbicos de M14 siguen sin calcular. (4) El teorema de R8284 no tiene todavía un vacío que lo realice.

**Identificadores sin usar:** R8294 a R8299, R8314 a R8319, R8327 a R8339, R8353 a R8359 y R8391 a R8399.

## 287. R8420 a R8430 y R8460 a R8467: tres mecanismos y un objeto común no seleccionan D = 4

Informes: `origin-4.md`, `origin-5.md` (secciones 1 a 4). Un autor, un código, sin revisar.

| mecanismo | da | falla como selección porque |
|---|---|---|
| A. dos superficies de mundo, 2 + 2 ≥ D (R8424, *heuristic*) | D ≤ 4 | depende de una fase caliente sin controlar; original de 1989 no abierto |
| B. socio a un lazo de B, F^(D/2 − 1) (R8425, *symbolic*) | masa y término D en el punto simétrico solo en D = 4 | T3 y SU(3)⁷ llegan al Modelo Estándar con suma lineal de cargas cero (R8426) |
| C. índice interno impar en la carga (R8427, *symbolic*) | k = 3 planos derechos con supersimetría | es R8226 reescrita; D entra por la dimensión crítica |

- **Corrientes sin girar que hacen crecer un plano (R8420, R8421, *numerical*).** c por plano: T3 0, 0, 0; M1 0, 0, 0; SU(3)⁷ 3, 3, 6, y 0 con corrientes neutras bajo el Modelo Estándar. **Solo campos sin girar:** para T3 la conclusión «no crece» cae (sección 288). Control D = 8, SO(10)³ × U(1)³: c = 0 con violación de C y taquiones (R8422).
- **Ninguna carga gauge protege a un estado enrollado (R8423).** Exacto en enteros; tiempo de desintegración sin calcular.
- **Planos de carga = planos de espacio + 4** tiene solución en D = 10, 8, 6 y 4 (R8428). La permutación literal con N = 3 da E₆ a nivel 3 y solo adjuntos (R8429).
- **Principio extra más débil hallado (R8430, *heuristic*): D ≤ 4.** Con (C) deja D = 4 sin usar anomalías. No está deducido, y no prueba que no haya otro.

**El objeto común.** El lado del espacio es SO(D + 6) a nivel 1; con supersimetría mínima, E₈, E₈, E₇, E₆ en D = 10, 8, 6, 4 (R8460). Que tenga representaciones complejas y que haya materia con mano que viola C es la misma frase, CPT (R8461). La copia de los dos lados existe en cada D (R8462): SO(14) × U(1) × E₈ con cuatro 64 netos y taquiones en D = 8; E₇ con 20 medias 56 en D = 6; E₆ × SU(3) × E₈ con 36 veces 27 en D = 4.

**Dada la copia**, la primera suma impar de cargas tiene grado D/2 + 3 y una familia tiene 5: D = 4 y SO(10) son un solo hecho (R8463). M1, T3 y SU(3)⁷ no son copias (R8464), y un color a nivel 2 no puede venir de una copia rota (R8465). El número de familias queda libre justo en D = 4 (R8466, *literature*); el modelo de Gepner conocido da 27, 9 y 3 según cuántas divisiones se elijan (R8467).

## 288. R8468 a R8472 y R8480 a R8497: T3 está unido a D = 6 y a D = 8

Informes: `origin-5.md` (sección 5) y `origin-6.md`. Dos códigos de la misma línea **sobre los mismos datos de entrada** para la dirección plana; uno para lo demás.

**La dirección (R8468, R8480, R8481).** En el sector 3 hay seis pares (p, −p) neutros bajo el Modelo Estándar, ortogonales y sin raíces entre ellos: D = 0. Encenderlos es un giro de la red (22, 9), una familia exacta con N = 1: F = 0 a todo orden de perturbaciones (*symbolic* sobre datos numéricos). Hay vectores Z nulos y neutros: torre de estados y **D = 6** (R8469). Con una terna del sector 2 se abren dos planos y se llega a **D = 8**, SO(20) × E₇ × U(1), 16 supercargas, sin familias (R8470, R8486).

**Corrección (R8497).** «Todos los módulos geométricos fijos» (`t3-vacuum.md`, sección 6) es falso. Nada perturbativo fija el tamaño: D = 4 es una elección del punto (R8496). X tiene 28 de sus 54 campos en esa clase (R8471); no se ha calculado cuánto mide el plano en X. Los condensados de SU(5) y SU(3) ocultos dependen del tamaño, sin calcular.

**El límite D = 6 (R8482, R8483, *numerical*).** Muestreo de 330 arranques: 10 grupos de rango 20 y 20 formas de colocar el Modelo Estándar, todos con n_H − n_V = 244, cuártica factorizada y sin taquiones. La materia de los cuatro puntos fijos suma los campos girados de T3, y la anomalía de D = 4 se anula en cada punto con un cuarto del interior.

**Tres no sale de D = 6 (R8484, R8485).** El reparto 1 + 2 (una familia neta en el interior, dos en puntos fijos; R8472, R8490) es de T3, no de T1 ni T2. Con otras líneas de Wilson y los mismos puntos, la prueba **local** pasa con N = 0, 1, 2, 5, 6, 10 y 12; no se han construido como modelos completos.

| modelo | direcciones neutras | hasta dónde | ¿aislado? |
|---|---|---|---|
| T3 | 6 pares y una terna | D = 6 y 8 | no |
| T1, T2 (R8487) | un plano cada vez | D = 6 | no |
| SU(3)⁷ (R8488) | E₂ | tamaño acotado: 2N(a) = N(b) sin solución | de D = 6, sí por esa vía; los campos P, abiertos |
| M1 (R8489, *conjecture*) | un par neutro de tipo giro en el sector 3 | ni D = 8 ni D = 10; D = 6 solo por argumento (sección 292) | **sin demostrar** |

**Física.** Los cúbicos de tipo up son interior³ o fijo-interior-fijo: **solo el uᶜ del interior tiene acoplo cúbico** (R8491). Con vevs solo del interior, la tercera familia no se mezcla o un quark up no pesa; la mezcla pide un número impar de vevs fijos (R8492). Ningún número predicho. A acoplo débil el plano mide unas pocas cuerdas: no explica 2·10¹⁶ GeV (R8493, *heuristic*) ni la jerarquía. En 5 de los 20 casos el plano no separa las fuerzas (R8494). El protón solo pide 1/R ≳ 5·10¹⁵ GeV (R8495, *heuristic*).

**Alcance de «rígido».** En las secciones anteriores significa «sin módulos neutros sin girar» (R011, R7267, R8010). Solo T1, T2, T3, SU(3)⁷ y M1 se han mirado con campos girados.

## 289. R8360 a R8367: la criba de T3

Informe: `t3-screen.md`. Un autor, un código.

**Regla exacta (R8360, R8361, *symbolic*).** W₃ ⊃ g(Σ F_a Fc_i h_ai + F₃ Fc₃ h₃₃). Un d ligero con componentes x₁ (d226), x₂ (d267) y x₃ (d379) acopla a (Q, L) con valores singulares r, r, |x₃|, r² = |x₁|² + |x₂|². **Un bottom cúbico por r trae un Q dᶜ L cúbico igual**, que solo baja a r·v₃/√(v₃² + |N|²) con los vevs N de los bidobletes. El bottom de d379 no lo trae (R8362). El choque de S1 (R8275) no es general en T3.

| exigencia | conjuntos |
|---|---:|
| guardados | 16 605 |
| parejas de más con masa en W o K | 5 413 |
| μ solo en K | 3 704 |
| top cúbico | 3 543 |
| bottom cúbico con el mismo Higgs | 1 385 |
| sin Q dᶜ L cúbico | 179 |
| sin uᶜdᶜdᶜ cúbico | 129 |

De los 129: 18 pierden el neutrino por F = 0, 48 no tienen bottom, 18 lo tienen solo con una relación puesta a mano entre cuatro vevs, y 45 tienen top y bottom en dobletes Q distintos, V_tb = 0 a orden cúbico (R8363). **Ninguno pasa.** Es una criba de lo guardado, no de todo T3. Con la paridad de materia ordinaria y masas cúbicas, algún d ligero es un sextete (R8364).

**GB1, GE1 y GH1 no son vacíos certificados (R8365, R8367, *numerical*).** F = D = 0 hasta grado 7, coeficientes supuestos desde grado 4, rangos 23 de 33, 13 de 28 y 23 de 34.

| punto | qué evita | qué falla | fuerzas, compañeros a 3 TeV / los que pide el protón |
|---|---|---|---|
| GB1 | udd, QdL y LLe prohibidos en W | la masa de K que salva el protón quita el bottom | 2,1 / 5 o más |
| GE1 | udd y uude prohibidos en W | lo mismo; quedan cuatro generadores ocultos | 2,8 / 5 o más |
| GH1 | ninguna pareja u, d ni e de más | udd y QdL en W: compañeros por encima de 1,5·10¹³ GeV | 2,2 / 5 |

**Corrección (R8366).** `t3_proton_family.py` ordenaba distinto dos colores de d: udd de S1 estaba sobrestimado con K por debajo de 10¹³ GeV (a 10⁸ GeV, 8·10⁻⁶ y no 1,5·10⁻³). R8201, R8274 y R8275 usan K de 10¹³ GeV o más y siguen.

## 290. Lo que llega de `dev` con la integración conjunta de Astra

Fusionado `origin/dev` en ec170af1 (PR #933). Entran R2398 a R2402 (Astra, M3), R5032 a R5036 (línea B; R5031 `superseded` por R5032: nivel 2 y no 3) y las dependencias de R6000 y R6048 respecto de R5032. R2402: la suma sobre imágenes de F15 en la clase 23 de M3 toma los dos signos, también tras integrar un parámetro; **que el coeficiente no sea cero sigue sin demostrar y el apoyo no está excluido**. La revisión del PR pidió precisar R8284: todas las parejas extra pesan por W y hay un solo axión universal (corregido en la sección 283).

## 291. Clasificación y estado

| punto | elegidos | reproducidos | fuerzas | estado |
|---|---|---|---|---|
| T3, GB1 | conjunto, N = 0, masa de K, escala de compañeros, tamaño de los vevs | ninguna cantidad medida; tres familias | 2,1 | no certificado; falla |
| T3, GE1 | lo mismo, sin N = 0 | igual | 2,8 | no certificado; falla |
| T3, GH1 | lo mismo | igual | 2,2 | no certificado; falla |

**Vacíos buenos: ninguno.** M1, M2 y M14, candidatos sin cambios. T3 sigue **abierto**: ningún conjunto guardado pasa y no está aislado de D = 6 y 8. El origen de D = 4, abierto: falta un tope D ≤ 4.

**En marcha, sin conclusiones aquí:** `z3-contents` (R8400 a R8419), `relations-3` (R8440 a R8459), `origin-7` (R8500 a R8519).

**Dudas.** (1) La comprobación de `origin-6` comparte los datos de entrada con `origin-5`. (2) «A todo orden» es perturbativo. (3) Las listas de límites son muestreos, cortos en T1 y T2. (4) Las listas largas de la criba no están en el repositorio, solo el recuento y los finalistas. (5) Que la ventana de K se cierre en todos los conjuntos con esa pareja d es una extrapolación de tres.

**Identificadores sin usar:** R8368 a R8379, R8431 a R8439, R8473 a R8479, R8498 y R8499.

## 292. R8500 a R8512 y R8540 a R8542: ni el aislamiento ni el sitio seleccionan D = 4

Informes: `origin-7.md` y `origin-8.md` (parte A). Un autor, un código, sin revisar. Todo perturbativo.

**Cuándo crece un plano (*symbolic*, clase por clase).** (A) La parte derecha del campo es un fermión libre solo si el giro del sector fija todas las clases de la red derecha: índice [D : D^g] = 1 (R8500). (B) Con índice 1, el plano puede hacerse infinito si y solo si la red de corrientes conmutantes y plano derecho tiene un plano nulo racional. Para una corriente de nivel k y un plano de orden 3: k = a² − ab + b² (1, 3, 4, 7, 9, 12, 13; **el 2 no**) (R8501). Un índice mayor que 1 no decide.

| modelo | clase | índice | dimensiones que se abren |
|---|---|---|---|
| T3 (R8502) | cuatro clases | 1 | 2, 2, 1, 0 |
| T1; T2 | tres; cuatro | 1 | 2, 2, 1; 2, 1, 1, 0 |
| SU(3)⁷ | E₂, k = 2 | 1 | 0 |
| SU(3)⁷ | adjunto oculto P_Z | 9 | sin decidir |
| M1 | par del sector 3 | 9 | no es módulo de un toro (R8503) |
| D = 8, SO(10)³ × U(1)³ | 8 clases | 1 | ninguna dirección (R8506) |

- **No selecciona D (R8507).** Las dos pruebas son iguales entre dos dimensiones cualesquiera, y hay un caso congelado en D = 8, con violación de C y taquiones.
- **M1.** Con el par encendido, las corrientes intactas suman c = 16/5 + 2 + 3/2 + 1 + 11 = 18,7: excluye D = 8 (18) y D = 10 (16) por esa dirección (R8504). D = 6 (20) solo por argumento (R8505, *heuristic*). **Aislamiento no demostrado**; el vacío real, con la U(1) anómala, no está cubierto. Esto contesta en parte R8489.
- **Familias.** Una clase congelada no contiene un campo junto a su carga opuesta (R8508), pero aislamiento y materia neta no son equivalentes (R8509). En 200 desplazamientos sorteados sobre la red de T3, ninguno congelado (R8510; muestra).
- **T3 (R8511, R8512, *heuristic* el segundo).** El condensado SU(5) empuja a crecer, o no frena, en 19 de 20 límites. El dilatón sigue sin fijar.

**Sitio (*symbolic*).** SU(3) × SU(2) × U(1) ocupa de 4 a 12 a cualquier nivel (R8540). Un E₈ de nivel 1, c = 8, contiene además una familia entera, los Higgs y los tres acoplos (R8541). D = 10 ofrece 16. Excluir D = 6 pide corrientes ocultas por encima de 16, 14,3 u 8, según los niveles, y solo para límites que las conserven (R8542).

**Síntesis del origen.** Compatibilidad (sección 281), tres mecanismos y objeto común (287), aislamiento y sitio: ninguno selecciona D = 4. Falta un tope D ≤ 4 (R8430), sin deducir.

## 293. R8543 a R8553: qué se sabe del tres

Informe: `origin-8.md` (partes B y C).

- **Teorema (R8543, *symbolic*; amplía R8346).** Giro simétrico de orden 3 con menos líneas independientes que planos: todo número neto es múltiplo de 3 en D = 4. Lo no girado sale una vez por plano (3) y lo girado en tríos de puntos fijos. En D = 8 falla: SO(14) × U(1) da 1 + 3 = 4.
- **Orden 6 (R8544, R8545).** Sin línea de orden 3 el resto módulo 3 viene de los sectores que dejan quieto el plano de orden 3. Z₆-II, 61 desplazamientos: 2, 4, 8, 10… y nunca 3.
- **Estimación (R8546, *heuristic*).** Con supersimetría a 3 TeV, familias completas y fuerzas débiles hasta 5·10¹⁷ GeV, N = 6 tiene un polo a 5·10¹⁴ GeV y N = 9 a 2·10⁷: queda N = 3. **Sin supersimetría quedan 3 y 6** (N = 9 falla a 2·10¹⁶). Es una intersección: las fuerzas solas dan N ≤ 5.
- **Protón (R8547).** Con t de orden 3ᵇ todo múltiplo de 3 queda protegido; con 2ᵃ, los impares. Quita el 6 como mucho, nunca el 9.
- **El orden 3 no está forzado (R8551 a R8553).** Es el menor orden de *un solo* giro con supersimetría y violación de C. Con dos giros de orden 2 hay tres familias publicadas (hep-th/0606144, 0911.4905; leídos los resúmenes). Sin supersimetría la media vuelta también viola C.

Impuesto: D = 4, orden 3, giro simétrico y como mucho dos líneas. T1, T2, T3 y SU(3)⁷ son asimétricos: fuera.

## 294. R8548 a R8550 y R8560 a R8573: W → −W con orden 3

Informes: `origin-8.md` (B4) y `w-minus.md`. El segundo corrige al primero.

**Corrección antes de registrar.** Los cuatro modelos guardados de R8549 conservan un SU(5) cuyos doce bosones (3,2) llevan solo cargas del Modelo Estándar: ningún campo neutro los rompe (R8564). **No son el Modelo Estándar**, y por R8563 tampoco los otros cinco. R8548 sigue.

**La clase, entera (R8560, *symbolic*).** V y dos líneas como tres filas de seis enteros módulo 3 en cada E₈: 11 935 órbitas que suman 3²⁴; 807 modelos.

| media vuelta | cuándo existe | efecto |
|---|---|---|
| plano sin línea | siempre (R8561) | parte en 2 + 1 el trío de planos y el de puntos fijos |
| un plano con línea | a veces | 2 + 1 en lo no girado |
| tres planos | a veces | dobletes Q en múltiplos de 6 si no hay bosón (3,2), con cualquier hipercarga (R8563): 0, 6, 12, 18 |

Todas son gauge con un axión (R8562, *numerical*).

- **Hipercarga de SU(5), tres familias exactas: 38 modelos** (25 con Q sin girar, 13 giradas), todos con Q uᶜ H_u permitido a grado 3 (R8565). Ninguno tiene W → −W con una clase para las tres Q (R8567); los giros de 120° tampoco cumplen R8284 (R8568). En 29, D = 0 no puede romper el grupo mayor (R8566).
- **Hipercarga general, media vuelta de un plano con línea: 33 modelos** (R8571), cerrados: 15 sin top cúbico, 3 por la regla del 27, 3 por D = 0, 2 sin hipercarga, 10 por clases (R8572, *numerical*). El más cercano, k_Y = 3 = 5/3 + 4/3.
- **Regla del 27 (R8569).** Si el color extra es solo la pareja de un 27 con masa de W, H_u + H_d tiene la clase de W: μ siempre permitida.
- **Regla del 2 + 1 (R8570)** y versión de μ = 4t a k_Y = 3 (R8573): 2μ = 4t, que no fija μ.

**La razón:** el plano que triplica es el que protege. **Sin mirar:** la media vuelta del plano sin línea, sola, con hipercarga general y parejas Q extra; color y fuerza débil en E₈ distintos; tres líneas; simetrías aproximadas.

## 295. R8400 a R8408: la Z₃ exacta del protón en 34 contenidos

Informe: `z3-contents.md`. Un autor. Cambio en un programa común: `e62f_set_rules.py` admite contenidos sin grupo oculto no abeliano.

**Campo obligado (R8400, *symbolic*).** D = 0 pide Σ pᵢqᵢ = −traza/48π². Si para una carga con traza positiva solo un neutro invariante es negativo, su vev está obligado; si a·b·c es cúbico, a está obligado y F_b no tiene otro producto, c = 0; y se repite. Dos obligados que forman el único producto de una F: no hay vacío. Supone vevs pequeños, cúbicos no nulos y un axión.

**M13 en cuatro pasos (R8401).** 58 obligado; 13·58·86 apaga 13 y 86; entonces 45 y 93 obligados; F₂₇ = 45·93 ≠ 0. Sustituye a los doce certificados de la sección 284, con el mismo límite (vevs grandes).

**No es de la clase (R8402).** 33 de 34 contenidos tienen un punto racional exacto con D = 0 y F cúbica = 0. **Corrige la lista de 22 de `m13.md`:** faltaban 16, 27, 37, 40, 47, 51, 55, 65, 847A0ABC2637, 36ABA3070535, 9096D4D703C8 y M11. Las 81 clases excluidas en cinco contenidos caen por el lema (R8403; cúbicos calculados en M13, M4 y B8CDD4279DA2, no en 9096D4D703C8 ni M11). Un punto exacto no es un vacío.

**Criba (R8404, *numerical*).** Vevs pequeños, μ de K, tres matrices completas y a lo sumo una pareja fuera de W, en 33 contenidos (M11 no): 115 156 conjuntos con D = 0, 3 172 sin U(1) de más, 2 completos, ambos de 895B777C7EE3 con una d ligera. Su F cúbica los elimina (R8405): F₂₄ ∝ 39.1·65.0 a todo grado. **Ningún vacío utilizable; fuerzas y protón no alcanzados.** Con dos parejas, 30 contenidos sin nada nuevo.

**Otros.** Una d ligera ayuda a las fuerzas de M13 (0,23 a 0,05), no a la mayoría (1,65 a 1,70) (R8407). W es neutra con todos los invariantes encendidos y de orden 3 en todos los puntos exactos (R8408). La d de 895B777C7EE3 no une quark y leptón (R8406).

**Escapes:** vevs grandes; μ por orden alto, cancelación u otra dinámica; condensados ocultos con carga; tres parejas ligeras; 30 clases sin decidir; un 60 % del caso 20 sin ver. El contenido 27 sigue vivo por el segundo: su μ no está prohibido, sino retrasado.

## 296. Clasificación y estado

| clase | estado | motivo |
|---|---|---|
| aislamiento y sitio como selección de D = 4 | descartado | ejemplo aislado en D = 8; las fuerzas medidas caben en D = 10 |
| orden 3 simétrico, dos líneas, W → −W con tres familias | descartado con la hipercarga de SU(5); apartado con hipercarga general | lista completa; un caso sin mirar |
| Z₃ exacta del protón con vevs pequeños, 33 contenidos | apartado | ninguno da las masas y F = D = 0 |
| M13 | apartado, sin cambio | sección 284 |

**Vacíos buenos: ninguno, y ninguno nuevo.** M1, M2 y M14, candidatos sin cambios; T3, abierto.

**En marcha, sin conclusiones aquí:** `order6` (R8580 a R8599) y `t3-gh1` (R8520 a R8539). `relations-3` (R8440 a R8459) se cerró con esta integración empezada: pasa a la siguiente.

**Dudas.** (1) Todo es de una línea, sin revisión externa; w-minus y origin-8 son de la misma cadena. (2) La lista de hipercargas del modelo 17 se cortó; decide la parte de color, que está completa. (3) Las clases de R8572 se buscaron en Z₈. (4) R8542 y R8504 usan resultados estándar de carga central sin referencia abierta.

**Identificadores sin usar:** R8409 a R8419, R8513 a R8519, R8554 a R8559 y R8574 a R8579.

## 297. Revisión de Astra de R8284 y R8443

Primera revisión de esta relación por otro modelo: **Astra**, R2403 y R2404, `notes/astra-proton-classes.md` y `tests/test_astra_proton_classes.py` en `model/astra` (commit c1c36ed2, PR #940). No están aún en `dev` ni en esta rama: el registro no los usa como dependencia.

- **R8284 se mantiene** bajo E1, E2 y sus hipótesis (todas las parejas desde W, un axión universal). Prueba propia, sin nuestros programas.
- **R8443 se limita a un carácter de orden 3.** Con μ = 0 y k ≡ l ≡ 1 (mód. 3), P = 3Q + L y X = L + H_u: los vetos dan P = 2t y X = 2t + s, con 2s = 0. En Z₃, s = 0. En Z₆, θ = 1 y t = 2, la elección (Q, u, d, L, e, H_u, H_d) = (0, 2, 2, 4, 4, 0, 0) da X = 4 en vez de 1, y la hipercarga no cambia X: fijar solo el orden de t no basta. No es un contraejemplo a los 34 contenidos.
- **Lo que W no vigila.** udd y QdL tienen clase s: con s = 0 los permite K. Los contactos QQ u†e† y QL u†d† tienen clase 0 en ambas extensiones: dimensión 6 permitida con la simetría exacta. **De estas reglas no sale una vida media.**
- **Recuento.** Un adjunto real (W u 8) con masa propia cuenta media pareja.

## 298. R8440 a R8452, R8620 y R8621: una pareja con masa de K

Informes: `relations-3.md` y `m15-physics.md` (sección 1). Un autor cada uno.

**Por qué R8284 no se realiza (R8440, *symbolic*).** En A₂³ sin media vuelta las etiquetas dan 3t = 0; μ = 4t = 0; luego t = 0. 0 de 205 contenidos. Tampoco la versión de orden 9 con todo desde W (R8441).

**Con parejas de K.** k = n_Q + n_d + 4n₈ − n_L − n_e − n_W y l = n_Q − n_u − n_d + n_L − 3n₈ + 2n_W:

μ = (4 − k)t,  3(3Q + L) = (8 + l)t − 4μ.

- Con t de orden 3, μ es neutro si y solo si k ≡ 1 (R8442). Con k ≡ l ≡ 1 y un carácter Z₃: materia en la clase de θ, Higgs en 0, los cinco operadores fuera de W (R8443). La anomalía es solo de gauginos e higgsinos (R8444).
- **Los mismos k y l son los cambios de pendiente** de 1/α₂ + 1/α_Y − (8/3)/α₃ (−2k) y de 1/α₂ − 1/α₃ (l) (R8446). Los patrones que ayudarían a las fuerzas, {d} y {Q,u}, piden orden 9 y no aparecen con dos parejas de K o menos (R8447).
- Clase de e^(−2πnS): R8448, *heuristic*.

**Filtro.** 34 de 205 por cargas y D = 0 (R8445); **19 conservan el espectro ligero** (R8621): 15 {Q}, 4 {L,e}, 0 {u,d}. M1 y M4 caen. Clases (c, −c) de la pareja: c = 2 quita una familia; L con c = 1 quita H_d (R8620). *Tres recuentos distintos dan 34: los de R8402 (Z₃ del protón), los de R8441 (trialidad) y estos.*

**Contenido 10** por debajo de 20 vevs: 20 minutos, 26 rondas, unos mil conjuntos y ninguno pasa. **Sin agotar: no hay conclusión** y no se registra nada.

## 299. R8449 a R8452 y R8622 a R8634: M15 (3D9BBDB6B447)

**Cero incompleto.** F = D = 0 con 42 vevs para W cortado a grado 12, tres sorteos (mayor vev 0,32, 0,32 y 0,44; V < 10⁻¹¹⁸), **pero 17 de sus 28 ecuaciones F entran desde grado 13 o 15 y el punto no las cumple** (R8449, R8630). Con esos vevs hay como mucho 26 incógnitas; con los 51 neutros de clase 0, 29, sin buscar. Tamaños cúbicos exactos; fases cúbicas y grados 4 a 12, sorteados.

| cuestión | resultado | estado |
|---|---|---|
| ligeras (R8450) | tres familias, H_u, H_d, una pareja Q | *numerical* |
| simetría (R8629) | Modelo Estándar × Z₃; caso s = 0 | *numerical*, enteros |
| pareja Q (R8622, R8623) | X L d en W; de 10⁻²² a 5·10⁻¹⁰ s | canal, enteros; vida, sorteada |
| parejas d (R8624) | cinco de seis: tres a QL y ud, dos a QQ y ue | *numerical*, enteros |
| p → νK⁺ (R8625) | *corregido en la sección 303:* bajo 5,9·10³³ años en los siete puntos, por 60 a 10¹⁴ | sorteado, orden de magnitud |
| intercambio de X (R8626) | *corregido en la sección 303:* en el cero 3, m_S ≳ 47 TeV | igual |
| udd y QdL desde K (R8628) | pasan por cinco órdenes o más | igual |
| fuerzas (R8451) | fallo 4,7; 3,3 moviendo; 2,2 solo con α ≈ 1 | un lazo |
| neutrinos (R8631) | 10⁻¹¹ a 10⁹ eV; coincidencia en el cero 3 | sorteado |
| m_S (R8632, R8633) | elegida: ninguna fuerza oculta en el punto | R8633 *heuristic* |
| materia oscura (R8634) | ninguna protegida | *heuristic* |

Caen los puntos, no el contenido. **Elegidos:** contenido, vevs, punto, pareja de K, m_S. **Reproducidas:** cero cantidades medidas.

**DC325ED092F7 (R8452).** Un cero a 53 vevs se pierde a grado 10; otro a 47 llega a 12 con un vev de 0,56. En `relations-3.md` se llama M16; desde el 27 de diciembre **M16 es B5D572C08D8E**.

**Fuerzas contra protón (R8627).** Fallo mínimo a un lazo con masas libres, las d peligrosas en 10⁻² M_s y m_S = 10 TeV: M15, 1,1; M16 (2 peligrosas de 5), 0; M17 (A2875013B181, 3 de 6; aquí ponía M9), 0. En los mismos datos DC325ED092F7 (6) también da 0, con 1/α = 3,7. Es lo que dejan las cargas.

## 300. R8520 a R8535: T3 y los 14 conjuntos de tipo GH1

Informe: `t3-gh1.md`. Un autor.

- **W es neutra bajo toda simetría de orden 2** (R8520): una R hecha de 2 y 3 es de orden 3.
- **Los 14 conjuntos** guardan una sola, R de orden 3, que permite udd y QdL (R8521); apagar un vev no crea otra (R8522). Causa: las compañeras de los sextetes dejan dos d ligeros en la clase peligrosa (R8523). Contesta la pregunta de la sección 289.
- **Patrones sin parejas u, d, e de más (R8524).** Z₃ᴿ sola: 153 permiten udd, 0 lo prohíben. Con Z₂: 256 lo prohíben. Con otra Z₃: 592.
- **Z₃ᴿ × Z₃, cerrado salvo un hueco (R8533 a R8535, *symbolic*).** 592 → 8 con todos los pares masivos → 16 conjuntos con D = 0 → 0, por F = a·b·(1 + pares que abren un plano). Hueco: que el paréntesis se anule con un plano grande.
- **Z₃ᴿ × Z₂.** A 24 vevs o más de GH1 (R8525). Entre los guardados, 239 de 542 prohíben udd en W y ninguno también QdL (R8526). *Estos dos se registran como `numerical`, no `symbolic`: el recuento salió de programas que no están en el repositorio.*

| punto (R8527 a R8531, coeficientes supuestos desde grado 4) | direcciones fijas | ecuaciones sin término a grado 12 | problema |
|---|---|---:|---|
| GU1, dos neutrinos | 12 de 16 | 5 | udd = 0 también en K; pareja d demasiado ligera |
| GW1, un neutrino | 8 de 16 | 4 | K devuelve udd ≈ 0,7·M_K/M_d |

**Ninguno certificado.** En el mejor, compañeras por encima de 3,6·10¹¹ GeV y fuerzas a más de 4. Resueltos 32 de 239. **R8532:** el par que rompe B − L es dirección de crecimiento de un plano; cambia tamaños, no qué está prohibido.

## 301. Clasificación y estado

| clase | estado | motivo |
|---|---|---|
| R8284 en A₂³ sin media vuelta | descartado | 3t = 0 y 4t = 0 |
| una pareja {Q} o {L,e} desde K | abierto | 19 contenidos por cargas |
| M15 | candidato con reservas | cero incompleto; ningún punto pasa protón, neutrinos y fuerzas |
| M16 | abierto | dos d peligrosas; sin vacío |
| GH1: salida por simetría en sus 14 conjuntos | descartado | exacto para órdenes 2 y 3 |
| T3 | abierto | falta Z₃ᴿ × Z₂ entera |

**Lo común.** Las parejas d pesadas son el obstáculo entre protón y fuerzas: la protección en W no las ve (M15) y, si se cierra udd del todo, queda una ligera (T3). En M15 acercar las fuerzas pide aligerarlas. No es un teorema.

**Vacíos buenos: ninguno.** M1, M2 y M14, sin cambios.

**En marcha, sin conclusiones aquí:** `order6` (R8580 a R8599), `relations-4` (R8600 a R8619) y `m16` (R8640 a R8659).

**Dudas.** (1) Los informes integrados son de un autor y un código; Astra revisó R8284 y R8443, no los modelos. (2) Las clases de M15 y su comprobación salen de las mismas etiquetas. (3) «Conserva el espectro ligero» supone que W da masa a todo lo permitido. (4) En 48 contenidos no se recorrieron los caracteres que giran campos ocultos. (5) Que la pareja extra tenga siempre la clase del Higgs se observa, no se deduce.

**Identificadores sin usar:** R8453 a R8459, R8536 a R8539 y R8635 a R8639.

## 302. R8660 a R8671: fuerzas, protón y masas de las parejas

Informe: `triangle.md`. Un autor. L_p = ln(M_s/m_p); k y l son los enteros de R8446.

**Fuerzas (R8660, *symbolic*, un lazo).** A M_s dada, Σ k L = T₁ y Σ l L = T₂ tienen solución si y solo si se cumplen seis cotas, una por cada normal del polígono de los vectores (k, l) de Q, u, d, L, e, octeto y triplete débil. En k − l no entran Q ni las sfermiones (R8661, R8671):

2 Σ_d + Σ_u + 7 Σ_8 − 2 Σ_L − Σ_e − 3 Σ_W ≥ 51 (3 TeV, x = 8).

- **Solo d (R8662):** Σ_d L ≥ 25,6; con una Q ligera, por la cota −l, 45,8. Con m_S = 10⁸ GeV, 30,8 y 33,7. Sin supercompañeras, 63.
- **Solo d, u, L, e (R8663):** fallo ≥ 2,6 siempre.
- **Protón (R8664):** con acoplos cúbicos y una clase de pareja por intercambio, solo d da ΔB = ΔL = 1. Con acoplos iguales y repartidos, la dimensión 6 se acota por la media geométrica de las masas (R8665, R8666).
- **Salida (R8668):** una Q a 7·10¹³ y un octeto a 4·10¹⁴ GeV, todas las d a M_s.
- **Condicional (R8669, R8670):** contraejemplos guardados en M1 y M3 con masas elegidas; ninguna violación en 803 contenidos.

Antecedentes: hep-ph/9207279 (Hisano, Murayama, Yanagida), hep-ph/0108104, hep-th/9510094 (Bachas, Fabre, Yanagida). Sin afirmación de novedad.

**Corregido antes de registrar:** la «ventana» de M15 del informe suponía acoplos del tamaño de las masas ligeras. La sustituye R8687.

## 303. R8680 a R8694: acoplos exactos de las d pesadas

Informe: `d-couplings.md`. Un autor; los tamaños cúbicos coinciden con la tabla de `relations-4` (otro programa, provisional).

- **M15 (R8680, R8682, R8684).** Un solo cúbico por tipo de acoplo, C = 2^(−n/6). Donde comparte campo con una Yukawa, cociente 1 (6 de 6), y la misma textura a todo grado (R8681, *symbolic*). T93 u d = 0,89 g_st, unas 66 veces y_s (*heuristic*: qué campo es cada quark).
- **Localización (R8685, R8686).** Las dos primeras familias pueden evitar todo cúbico, de seis maneras. Con la tercera en los términos de menor grado, solo T93 y T̄92 llegan a la materia ligera por debajo de 6 vevs.
- **Ventana (R8687, *heuristic*).** T93 ≳ 4·10¹⁴ GeV, T̄92 ≳ 1,3·10¹⁵ GeV, las otras cuatro cerca de 7·10¹³: fallo 0 a 10 TeV y 0,33 a 3 TeV. T107 no puede ser mucho más ligera, porque se mezcla con T93 (R8694). v₉₀ ≳ 10⁻³ le daría masa.
- **M17 = A2875013B181 (R8689).** Ninguna d une QL y ud a ningún grado. Pero ver la sección 304.
- **M11 (R8691)** prohíbe los dos canales; **M2 (R8692)** cambia el intercambio por un QQQL directo.

**Corrección.** `m13_point.largest` mide masas (dos campos con carga). Con n campos faltan n − 2 potencias de 2,5.

| registro | antes | ahora |
|---|---|---|
| R8625, p → νK⁺ en los puntos de M15 | seis de siete por debajo; el séptimo, 1,5 a 4·10³³ años | **los siete**; el séptimo, 10³² |
| R8626, intercambio de la pareja Q | m_S ≳ 12 TeV | **≳ 47 TeV** (rehecho, `m15_physics_power.py`) |
| R8623, vida de esa pareja | 10⁻²² a 5·10⁻¹⁰ s | medianas de 10⁻²² a 1,5·10⁻¹² s |
| R8631, neutrinos | – | todos × 6,25; la conclusión no cambia |

R8628 (términos de K) estaba bien. `impact`: ningún dependiente cae.

## 304. R8640 a R8652: un solo vacío

Informe: `m16.md`. Un autor. Tamaños cúbicos exactos; fases y grados altos sorteados.

- **Regla (R8640, R8641).** Una d pesada que toca el número bariónico por un lado toca el leptónico por el otro. En los 19 contenidos ninguna textura anula el intercambio (búsqueda con enteros).
- **Cuenta de F a todos los grados (R8642, R8643).** Margen: M15 +10, 9099763C47ED +10, 1AC4FB002B50 +7, M18 +4, D5399B351EE1 +4, **M16 −2, M17 −2**. Siempre 1 módulo 3. Es una cuenta, no una imposibilidad: el programa sobre subconjuntos se paró sin decidir. *(El +13 de 81E8F566CDFC en el informe se corrige en la sección 307.)* M9 (A2875013B181:0:2) no está contado.
- **38 ceros (R8646 a R8649).** Protón a salvo en 18; fuerzas en ninguno. Mejor fallo, 1,37 con protón (M18, m_S = 2,6·10⁸ GeV) y 0,81 sin él.
- **M15 (R8647).** Siete ceros con sus 28 ecuaciones a grado 9, con todos los vevs de clase 0. Contesta lo que R8630 dejaba sin buscar. Tres tienen el protón a salvo; el mejor falla por 1,7 en las fuerzas.
- **Escala de compañeras (R8645).** Con las parejas en 10⁻² M_s o más: 1,7 a 4,7 a 3 TeV, menos de 0,5 a 10⁸ GeV, en los 15 contenidos. Un lazo, masas libres. Con otros suelos (R8687) M15 cierra a 10 TeV, así que depende de cuánto puedan bajar las parejas inocuas.
- **M18 = 774B35277CC6.** Neutrinos de 25 a 70 veces ligeros (R8650, corregido), pareja Q inocua (R8651, corregido), Yukawas de la segunda familia grandes, cuatro ecuaciones de 41 sin resolver, serie de W sin control.

## 305. R8580 a R8594: giros de orden 6

Informe: `order6.md`. Un autor. Color y fuerza débil a nivel 1 en el mismo E₈.

- **Separación de planos (R8580, *symbolic*).** Un plano sin línea donde el grupo actúa solo como Z₃ da un triplete de Δ(54), y por Schur las tres copias comparten clase. Convive con la media vuelta exacta de otro plano en Z₆-II, Z₃ × Z₃ con una línea y Z₃ × Z₆.
- **k_Y = 5/3 (R8581 a R8588).** Listas completas de Z₆-I, Z₆-II, Z₃ × Z₃ y Z₃ × Z₆: ningún modelo. El único tipo que pasa las clases tiene D = 0 imposible (cuatro certificados, 96 patrones).
- **Hipercarga general (R8589 a R8593).** Nueve modelos de Z₃ × Z₃, todos con **k_Y = 17/3**. En tres, Q, u, d, L y e salen enteros de los puntos. Los operadores se han mirado uno a uno: R8284 supone k_Y = 5/3 y no se aplica.
- **Matiz añadido (R8591).** Que todas las parejas puedan tener masa vale para todos los patrones de vevs en seis de las diez elecciones guardadas; en las otras, para 12 de 24, 12 de 15, 108 de 109 y 32 de 64.
- **Tensión.** sin²θ = 3/20 en la escala de la cuerda, sin cuantificar con las parejas de más. F = 0 solo contado (R8594).
- **Cortes.** 4491 de 7935 espectros en Z₃ × Z₃, 169 de 1804 en Z₃ × Z₆, 92 modelos de Z₆-II sin terminar.

R8545 («nunca tres» en Z₆-II) es sin ninguna línea; con líneas de orden 2 el tres sí aparece (R8581).

## 306. Clasificación y estado

| clase | estado | motivo |
|---|---|---|
| relación masas, protón y fuerzas | resultado, condicional | seis cotas; cinco condiciones para la cadena entera |
| M15 | candidato con reservas | existe una ventana; ningún punto dentro |
| M16, M17 | apartados | margen −2 (cuenta) |
| M18 | abierto | mejor punto, con cuatro ecuaciones sin resolver |
| nueve Z₃ × Z₃ | abiertos | k_Y = 17/3; F sin resolver |
| Z₃ × Z₆ | en reserva | búsqueda de hipercarga cortada |
| Z₆-II | apartado | nada con 5/3; 92 sin terminar |
| Z₆-I con k_Y = 5/3 | descartado | lista completa en su clase |

**Etiquetas.** M17 = A2875013B181 y M18 = 774B35277CC6. M9 es solo A2875013B181:0:2; en `m15-physics.md` y en la sección 299 se llamó M9 a M17.

**Vacíos buenos: ninguno.**

**En marcha, sin conclusiones aquí:** `relations-4` (R8600 a R8619), `m15-window` (R8700 a R8719) y `order6-hyper` (R8720 a R8739). Con `d-couplings` han entrado programas y datos provisionales de `relations-4`, sin registros propios.

**Dudas.** (1) Un autor y un código por informe. (2) La preferencia por compañeras pesadas depende de los suelos elegidos para las masas. (3) Los 38 ceros son búsquedas locales. (4) Las listas largas de orden 6 no están en el repositorio.

**Identificadores sin usar:** R8595 a R8599, R8653 a R8659, R8672 a R8679 y R8695 a R8699.

## 307. R8600 a R8611: M15 con sus 28 ecuaciones

> **Corrección (integración 35, 28 de diciembre).** Los cinco puntos A a E no resuelven F = 0 con los coeficientes calculados hasta grado 7 (R8804). Eran ceros de una W sorteada. Ver la sección 322.

Informe: `relations-4.md`. Un autor. Sustituye a los datos provisionales que entraron con `d-couplings`.

- **Comprobación (R8600, R8602).** Programa propio: espectro, una sola proporción de anomalías, clase de orden 3 y 19 contenidos de 34. **R8601:** `z3-contents` exige una Z₃ ordinaria que la materia siente; M15 se protege con la clase de W. No se contradicen.
- **Recuento (R8603).** Conjunto de 42 vevs: 28 F, tres son identidades gauge; 25 ecuaciones contra 26 incógnitas. Matiza R8630.
- **Cero completo (R8607, *numerical*, genérico).** 51 vevs, las 28 F, tres sorteos de tres, seguido hasta grado 11, V entre 10⁻¹⁴² y 10⁻¹¹⁶. Cúbicos y cuárticos calculados (R8610); desde grado 5, casi todo **sorteado**. Diez direcciones complejas libres.

| punto | vev mayor | grado 9 / cúbicos | fallo de fuerzas (m_S = 10 TeV) | Yukawas up |
|---|---:|---:|---:|---|
| A | 0,44 | 0,27 | 3,6 | 0,5; 0,008; 0,002 |
| B | 0,50 | 0,43 | 2,9 | 0,15; 0,14; 0,0006 |
| C | 0,43 | 0,33 | 4,4 | 0,5; 0,2; 0,02 |
| D | 0,42 | 0,68 | 3,7 | 0,5; 0,06; 0,005 |
| E | 0,44 | 0,42 | 2,7 | 1; 0,2; 0,1 |

- **Segunda familia (R8605, R8608).** El menor número de vevs de las Yukawas up pasa de 1, 7, 11 a 1, 2, 5 con los 51. Era el conjunto, no la clase. Los puntos se movieron buscándolo: ajustado.
- **Sin calcular en estos puntos:** protón, neutrinos y mezcla. m_b/m_t pide tan β grande.
- **Fases (R8609, *symbolic*).** Ninguna observable en grados 3 y 4; las primeras, en grado 5.
- **Los 19 contenidos (R8604, R8606).** Con masas libres los 15 {Q} cierran; los {L, e} fallan por 0,62, 3,5, 3,5 y 7,0. Seis tienen margen negativo con todos los vevs de clase 0: M16, M17, F290380298E1 y BD376B8C326D, −2; M5 y 81E8F566CDFC, −5.
- **3992656066ED:** cero con sus 37 ecuaciones y una dirección libre; fuerzas a 5,0. **9099763C47ED:** ninguno en 162 intentos, con 16 de sus 20 ecuaciones a grado 9.

**Corrección (sección 304, R8642).** El +13 de 81E8F566CDFC es de elecciones en las que W da masa a un doblete de Higgs. En las dos que conservan el espectro ligero es −5.

R8647 (sección 304) son otros ceros de las mismas 28 ecuaciones, a grado 9 y con m_S libre; su mejor fallo es 1,7.

## 308. R8740 a R8752: la escala de las supercompañeras

Informe: `high-scale.md`. Un autor. Masas libres por encima de un suelo; umbrales de cuerda sin calcular.

- **Higgs (R8740).** De 2·10³ a 5·10¹¹ GeV según tan β, de 50 a 1. Controles publicados reproducidos.
- **Fuerzas (R8741, R8742, R8744).** Forma cerrada del fallo mínimo, con el acoplo común atado a M_s. La preferencia por 10⁸ a 10¹⁰ GeV la pone la pareja Q ligera; sin ella, 3 TeV, la escala más baja probada. Con suelos de 10⁻⁴ se borra.
- **Techo (R8743).** Con una Q ligera y solo parejas d, L y e:

2 ln(M_s/m_S) ≥ C + (4/3) ln(m_S/3 TeV), con C = 25,5 en x = 8 y 24,3 en x = 12 → m_S ≲ 6·10⁸ GeV (un lazo), 10⁹ GeV (dos).

  Es la cota k + l de R8660. Seis de los 15 contenidos. Con margen 0,3 en 1/α, 1,6 y 2,6·10⁹. Otra Q, un octeto o un triplete débil lo suben.

- **Los 15 (R8745, R8746).** Con suelo 10⁻² y margen 0,3 cierran 13 a un lazo y 11 a dos. Todas las ventanas caben en la del Higgs, que cerca de 10⁹ GeV pide tan β de 1,2 a 1,6. **Compatible, no predicho:** entran al menos seis números, salen cinco.
- **Protón (R8747 a R8749, *heuristic*).** Con la Z₃, d peligrosas por encima de 3,2·10¹⁵ GeV: 15 abiertos a un lazo, 12 a dos. Sin ella, producto de acoplos por debajo de 0,03.
- **SU(3) oculta (R8750, *heuristic*).** m₃/₂ = m_S entre 10^8,5 y 10^9,6 GeV en **cinco** de los 15 (una línea del informe decía siete). Exige el grupo intacto, su materia pesada y W₀ a mano. **Corregido en la sección 311: son tres, y con la Q ligera la cuenta no vale.**
- **Yukawa del b (R8751).** Unas 50 veces menor que la del top en M_s. La elección de menor grado de M15 (R8684) no encaja a esa m_S.
- **Coste.** Cancelación de 10⁻¹⁴ para el Higgs; la compañera más ligera deja de ser materia oscura.

**Antecedentes (R8752).** arXiv:1206.2655 y arXiv:1312.6695 publicaron la coincidencia. Lo de aquí es el origen de la Q ligera.

## 309. R8611 y R8760 a R8766: auditoría de los valores cerrados

Informe: `degree6-audit.md`. Un autor.

- **Causa (R8760).** `coefficient_rule_value` reconoce una fracción por sus restos módulo cinco o seis primos; la prueba antigua dejaba pasar un número cualquiera una vez de cada 31 a 43. 695/179 cae con 61 y 67. La amplitud y su integral están bien.
- **Los 11 valores de M15 (R8761).** Cuatro falsos: ±0,0119 ± 0,0016, no ±2,745. Siete se mantienen, cuatro de ellos solo por la regla cerrada.
- **Grados 3 y 4 (R8762, R8763).** No usan la función. 2050 cúbicos de diez contenidos y los ficheros completos de cinco modelos cumplen las identidades ocultas.
- **Grados 5 a 7 (R8764).** Coincide todo lo que se ha podido repetir en M1, M3, M4, M12 y el contenido 28 (muestra). Solo 40 identidades relacionan valores distintos.
- **Aviso retirado (R8765).** El 0,589 de M1 con 32 vevs es el error de tres integrales: 0,045 ± 0,046. **Aviso nuevo (R8766):** en un caso mirado, el error declarado a grado 7 era de 2 a 3 veces corto.
- **Reparación.** Probabilidad de azar menor que 10⁻⁶, dos primos más o ningún valor. Uso hasta grado 6.
- **Término de grado 9 de Astra (R2402).** Con nuestro programa, 97,9 ± 3,6, compatible con el suyo. Apoya que no sea cero; no lo demuestra. Comparte motor de vértices.
- **Sin probar:** cuatro campos de giro desde grado 5, el fichero de grado 5 de M7, tres valores de M12 y doce de M2, donde solo se comparan tamaños.

R7975, R8141, R8144 a R8147, R8175 y R8176 se mantienen. Los ceros de M15 no usaron los 11 valores y no se han resuelto otra vez con los buenos.

## 310. Clasificación y estado

| clase | estado | motivo |
|---|---|---|
| M15 | candidato con reservas | cero completo pero genérico; fuerzas a 2,7–4,4; protón sin calcular en los puntos nuevos |
| 3992656066ED | apartado | fuerzas a 5,0 y una sola dirección libre |
| 9099763C47ED | abierto | margen +10; sin cero en 162 intentos |
| escala de las compañeras | abierta, condicional | compatible con el Higgs, no predicha |
| SU(3) oculta como origen | abierta | en estudio |
| M1 y M4 | fuera solo de esta vía de orden 3 | W da masa a una familia o a un Higgs |
| valores cerrados | resultado | reparado; hasta grado 6 |

**Vacíos buenos: ninguno.**

**En marcha, sin conclusiones aquí:** `m15-window` (R8700 a R8719), `order6-hyper` (R8720 a R8739) y `hidden-su3` (R8780 a R8799).

**Dudas.** (1) Un autor por informe; `high-scale` y la auditoría, un solo programa. (2) Los suelos y el margen de 0,3 son declaraciones. (3) A y D son los puntos con familias mejores, elegidos a la vista. (4) Muchas identidades solo comprueban signos y pesos: un valor falso repetido en un multiplete entero las pasaría.

**Identificadores sin usar:** R8612 a R8619, R8753 a R8759 y R8767 a R8779.

## 311. R8750 corregido: la SU(3) oculta no da 10⁹ GeV

Informe: `hidden-su3.md`. Un autor.

- **La lista.** De cinco contenidos quedan tres: DC325ED092F7, 2F95BE78E13E y 1AC4FB002B50 (**M19**). La SU(3) de 16379E18B17C, como la de 3992656066ED, lleva hipercarga (R8784). La de D5399B351EE1 es ortogonal a Y, pero un d̄ y un H_u son tripletes suyos sin pareja conjugada: con ella intacta quedan tres d̄ y tres H_u sin masa (visto al integrar; `test_r8750_r8831_stored_data_of_integration_33`).
- **Los supuestos.** «Toda su materia pesada» y «W₀ constante» están prohibidos con una Q ligera y vevs de clase 0 (R8780, R8791).
- **Alcance de «SU(2) nunca».** Solo cerca de 10⁹ GeV y con suelo 10⁻².
- **Se mantiene** R8740 a R8749, R8751 y R8752: la compatibilidad de fuerzas y Higgs no usaba el condensado. R8633 (M15) queda sustituido por R8786.

## 312. R8780 a R8782 y R8820 a R8824: el índice oculto

Dos cuentas y dos programas de la misma línea; el segundo no usa el primero para la regla.

Una pareja cuyas clases suman s aporta s − t a la anomalía. Con j el número de potencias de m₃/₂ en su masa,

C_eff = C − Σ j n_j,  2 C_eff(oculto) ≡ k C_eff(color) (módulo el orden de t),  m_S ∝ e^(−2πx/r),  r = C_eff/k.

| ligera, t de orden 3 | C_eff del color | C_eff oculto (mód. 3), k = 1 / 2 |
|---|---:|---|
| {Q} o {u, d} | 1 | 2 / 1 |
| ninguna, {L, e} o {W, W} | 3 | 0 / 0 |

- **Comprobación (R8781, R8821).** 14 997 y 8008 casos con caracteres guardados; y, para todo carácter a la vez, 52 contenidos y 143 factores. Hay que contar los gauginos de las raíces rotas con carga del Modelo Estándar.
- **Orden par y nivel impar (R8822, R8823).** Sin condensado que respete la simetría para las listas usuales. En M6, 152 de 152 elementos.
- **Escapar con otro vev (R8782).** En los diez conjuntos mirados, el vev que da masa a la última pareja T T̄ permite también μ, la masa de Q, udd y QdL.
- **Antecedentes (R8830).** arXiv:1102.3595 ya iguala la anomalía de Z₄ᴿ con el exponente del condensado y obtiene una condición sobre 3N_c − N_f. **Sin novedad.** Precedente propio: R7522.

## 313. R8786, R8787, R8791, R8825 a R8827: por qué la cadena no se cierra

**Clase.** A₂³ con t de orden 3, una Q ligera, μ, QQQL, udd y QdL protegidos, vevs de clase 0 y grupos ocultos ortogonales a Y.

1. Todo grupo de nivel 1 disponible da r = 2; los de nivel mayor, r ≤ 1.
2. Dos condensados con el mismo r no crean mínimo en x. Con r distinto manda el menor.
3. W = 0 a todo grado sobre vevs de clase 0. No hay W₀.

Con la pareja forzada, m_S sale entre 10⁴ y 10⁷ GeV sobre la línea de las fuerzas (R8786, *heuristic*), y 1,4 décadas por unidad de x. **El número libre es x.**

**r = 5** pide SU(5)₁ (R8826): 5795984B7C04 solo deja {u, d} y permite uude; 864CF24FB595 solo deja {L, e} y permite QQQL y udd.

**Hipótesis.** m_S = m₃/₂, masas de K de orden uno, fórmula de teoría de campos, un lazo, sin umbrales de cuerda.

**Sin mirar.** Caracteres en 224 de 838 contenidos y con dos parejas de K como mucho; el grupo oculto de cinco contenidos; tres listas {L, e} con r = 3 y suelo 10⁻³; un contenido con {Q} sin archivo de cargas (el 36); estabilizar x por K; romper la Z₃.

**Una grieta (R8787, R8831).** Con c = 1, √⟨T T̄⟩ ≈ 2 M_s: SU(3) se rompería a SU(2), que tiene el mismo r.

## 314. R8783, R8785, R8788 a R8790, R8828 y R8829: M19, M18 y los que pasan los enteros

| contenido | grupo conservado | vevs | margen F | cero | fallo con masas mínimas, un solo tamaño de vev |
|---|---|---:|---:|---|---:|
| M19 | SU(3)₁ con T T̄ | 58 | +9 | 32 F, D = 0, grados 7 a 9 | 4,6 a 5,2 |
| M15 | SU(3)₁ con T T̄ | 35 | +9 | ninguno en 20 partidas (vevs ≤ 0,45) | 5,4 a 5,5 |
| D5399B351EE1 | SU(2)₁ sin dobletes ligeros | 44 | +4 | sin buscar | 3,6 a 4,9 |
| M18 | SU(2)₁ sin dobletes ligeros | 42 | +4 | sin buscar | ≥ 10 |

Todos: rangos 3, 3, 3 y solo la Q ligera en lo visible. La última columna es *heuristic*.

**M19, punto seguido (R8788, R8789).** V < 10⁻¹³³; tamaños cúbicos exactos, fases y grados ≥ 4 **sorteados**. x = 7,7, m_S ≈ 4·10⁴ GeV, fuerzas a 4,6–4,7. Con m_S elegida, 2,0 en el mejor caso. y_b/y_t de 2,8 a 3,5, y harían falta de 0,05 a 0,1. Los doce puntos finales: 2,55 a 5,31; con el protón por encima de los límites, cinco, de 4,61 a 5,31. La serie no decrece.

**D5399B351EE1.** «D = 0 imposible» (R8783) vale para su SU(3), no para este SU(2).

| clase | estado | motivo |
|---|---|---|
| protección → fuerza oculta → m_S → fuerzas | descartada en la clase de la sección 313, sin escala elegida | exponente único; x libre |
| SU(3) oculta como origen de 10⁹ GeV | descartada con Q ligera | pareja forzada y W₀ = 0 |
| SU(5) oculta con protección y Q ligera | abierta | ningún contenido conocido |
| M19 | abierto | cero genérico; fuerzas a 4,6 con su escala, 2,0 con m_S elegida |
| M18 y D5399B351EE1 | abiertos | pasan los enteros; sin cero con SU(2) conservado |

**Vacíos buenos: ninguno.**

**Estados cambiados al registrar.** R8782, R8785 y R8827 entran como *numerical*, no *symbolic*: cuentas finitas de un programa.

**En marcha, sin conclusiones aquí:** `m15-window` (R8700 a R8719), `order6-hyper` (R8720 a R8739) y `m15-exact` (R8800 a R8819).

**Dudas.** (1) Un autor. (2) c = 1 y m_S = m₃/₂ son supuestos. (3) Un solo tamaño de vev es una simplificación: vevs desiguales podrían mejorar la tabla.

**Identificadores sin usar:** R8792 a R8799 y R8832 a R8839.

## 315. R8700 a R8713: M15 dentro de la ventana, con W cortada

> **Corrección (integración 35, 28 de diciembre).** «Completo» vale solo para la W cortada y sorteada. Ninguna W de M15 cortada a grado 9 o menos tiene un cero controlado (R8801), y en estos puntos ρ va de 0,84 a 1,75. B y D siguen sin resolverse con lo calculado. Ver la sección 322.

Informe: `m15-window.md`. M15 = 3D9BBDB6B447. Un autor, un código. Coeficientes exactos en grados 3 y 4, **sorteados desde grado 5**.

**Condición de las fuerzas (R8701, un lazo).** Con D, E, L, W = Σ ln(M_s/m) de cada tipo y la pareja Q a m_S,

D = d₀(m_S) + L + 2W,  E = e₀(m_S) + W.

De 10⁴ a 10⁸ GeV, d₀ baja de 43,9 a 33,2 y e₀ de 37,1 a 6,4.

| punto | sorteo, grado | fallo | m_S (GeV) | νK⁺ por d / límite | νK⁺ por Q (años) | dos últimos grados |
|---|---|---:|---:|---:|---:|---:|
| A | 3, 8 | 0,27 | 2·10⁶ | 1,0 | 5·10²⁸, falla | 47 % |
| **B** | 3, 9 | **0,30** | 8·10⁷ | 1,0 | 7·10³⁷ | 50 % |
| C | 3, 9 | 0,53 | 4·10⁷ | 1,0 | 2·10⁴¹ | 48 % |
| **D** | 3, 10 | **0,30** | 3·10⁸ | 1,1 | 6·10³⁶ | 45 % |
| E | 2, 8 | 0,79 | 2·10⁸ | 1,8 | 7·10³⁵ | 52 % |
| F | 1, 8 | 0,36 | 3·10⁶ | 1,0 | 3·10²⁸, falla | 68 % |
| S | 1, términos dominantes hasta 44 | 1,27 | 2·10⁸ | 1,1 | 7·10³⁹ | no aplicable |

- **Impuesto en la búsqueda:** protón por d, top ≥ 0,4 y fuerzas. m_S, libre. Ninguna cantidad medida queda reproducida.
- **Cuenta (R8700, R8704).** 28 F, 25 independientes, 35 incógnitas complejas: 10 direcciones complejas libres. Grado 7 no basta; grado 8, sí.
- **Serie (R8705, R8706).** Al añadir un grado el fallo sube a 1,1–2,5. No es un vacío de la cuerda.
- **Obstáculo parcial (R8707).** Todo término de F(35.0) hasta grado 9 lleva v12 v41 v74, y todo término de F(102.1) hasta grado 8 lleva v74 v114. O los productos neutros suman −1 (serie sin orden), o v12 y v114 son diminutos y L46 y W tienden a ser ligeras. Con la segunda salida se llegó a S. Búsqueda fallida, no imposibilidad (R8713).
- **Falla en B (R8712).** y_b = 1,6; segunda y primera Yukawas up, unas 40 y 100 veces grandes; m_ν = 6·10⁻⁵ eV.
- **Puntos de relations-4 (R8709).** p → νK⁺ falla en los cinco, entre 10² y 10¹⁴ en la vida. Estimación; la ejecución no está en el repositorio.

## 316. R8711 y el grado 6: dos comprobaciones al integrar

**Higgs.** `m15_window_higgs.py` se escribió de memoria. Término a término coincide con `sm_rhs` de `e6_high_scale.py`, contrastado con arXiv:1307.3536, salvo que le faltan a dos lazos los términos con g y g′. Faltan ≈ 0,003 en λ:

| m_S (GeV) | λ corta | λ completa | tan β corta | tan β completa | con un error y mezcla de stops |
|---|---:|---:|---:|---:|---|
| 8·10⁷ (B) | 0,0118 | 0,0147 | 1,60 | 1,70 | 1,5–1,8 |
| 3·10⁸ (D) | 0,0074 | 0,0105 | 1,44 | 1,55 | 1,4–1,7 |
| 10¹⁰ | −0,0015 | 0,0018 | ninguna | 1,19 | 1,0–1,4 |

Se corrige «hacia 10¹⁰ no hay solución». Los límites de m_S son los de R8740. El conflicto con y_b no cambia (R8751).

**Grado 6.** En los siete puntos todo coeficiente de grado ≥ 5 es sorteado: ni ±2,745 ni ±0,0119 (R8761) entran. Con los valores calculados B y D se moverían. **No rehecho**; lo lleva `m15-exact`.

## 317. R8840 a R8848: las fuerzas sin supercompañeras

> **Corrección (integración 35, 28 de diciembre).** En el 2532, O y T no van atados (R8869), y con un solo x las fuerzas no cierran (R8863). Ver la sección 321.

Informe: `no-partners.md`. Un lazo, k_Y/k₂ = 5/3:

Σ N k ln(M_s/m)/6 = T₁,  Σ N l ln(M_s/m)/6 = T₂,  N = 4 (pareja de fermiones), 1 (escalar complejo), −21 (vector pesado); con supersimetría, 6.

Los enteros (k, l) son los de R8446 y R8660. T₁ = 78,4 y T₂ = −10,8 (x = 16, dos lazos), frente a 38,3 y −12,8 con compañeras a 3 TeV. **La regla es de Giudice y Romanino (hep-ph/0406088): sin novedad.**

| modelo | (K, Λ) de los fermiones | solo fermiones, masas libres > 1 TeV | con masas atadas |
|---|---|---|---|
| 610, región | (0, 0) | cierra si algo pesa ≤ 10⁷ GeV | **falta 8,6**; pide razones de 10¹¹ dentro de un multiplete |
| 2532, interior | (−8, 8) | cierra con algo ≤ 10⁹ GeV | cierra; falta 1,0 si Q, T y O pasan de 10¹⁰ |
| P, P3 | (−8, 0) | faltan 8,0 | – |
| P2 | (0, 0) | faltan 2,7 | – |

- **Por qué cae el 610 (R8846, R8847).** 10 + 10 × 5 + 24 de SU(5), con iguales etiquetas en los términos de masa de cada multiplete. Etiquetas iguales son órdenes iguales, no masas iguales: «parecidas» es *heuristic*. **Solo en la región:** en el punto racional, que es una silla, (K, Λ) = (−24, 24).
- **Contenidos pequeños (R8843).** 3 de 791 cierran con una sola masa; ninguno es de un modelo nuestro.
- **2532.** Cuatro números elegidos para tres fuerzas. La inestabilidad de R6124 sigue.

## 318. R8849 a R8855: protón, Higgs y costes sin supercompañeras

- **Protón (R8849, R8850).** Los 40 acoplos renormalizables de los once tipos de fermión con un Higgs conservan B. Solo media el escalar (3,1)₋₂: ≥ 1,7·10¹⁵ GeV con producto g₂², 3,2·10¹⁴ con 0,01; la unidad a un lazo es 9·10¹⁵ GeV. *Heuristic.*
- **Higgs (R8851 a R8853).** λ(3,85·10¹⁷) = −0,0117; con materia extra, de −0,0066 a +0,0027. Un solo doblete da g₂²/2: excluido a nivel árbol. Hace falta una mezcla casi igual de dos dobletes de momento opuesto; hay 4, 1, 2, 1 y 2 parejas así en 610, 2532, P, P2 y P3. Nada calculado fija la mezcla.
- **Costes (R8854, R8855).** Jerarquía de 10⁻³¹. Ningún modelo guardado sin supersimetría tiene un vacío quieto conocido a un lazo; 40 de las 45 filas Z₆-I son estimaciones.

| clase | estado | motivo |
|---|---|---|
| M15 | candidato | ventana alcanzada con coeficientes sorteados; serie sin control; familias, neutrinos y Higgs mal |
| relación masas–protón–fuerzas sin supercompañeras | resultado | el lazo desaparece |
| 610 | apartado | en su región las fuerzas no cierran con masas parecidas |
| 2532, solo como pregunta de masas | abierta | orden permitido de las masas de Q, (O, T) y T |

**Vacíos buenos: ninguno.**

**Estados cambiados al registrar.** R8700, R8707 y R8849 entran como *numerical*, no *symbolic*; R8853 y R8854 como *heuristic*.

## 319. R8720 a R8733: cargas enteras, k_Y = 17/3 y el Higgs

Informe: `order6-hyper.md`. Un autor, un código.

| impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|
| D = 4, E₈ × E₈, niveles 1, orden del giro | con cargas enteras k_Y = 2L − 7/3, L par | hipercarga con cargas enteras y otra k_Y: 6882 miradas, ninguno |
| lo anterior, tres familias, anomalía universal, una clase por tipo, y que W → −W exista | μ prohibido | cargas enteras con μ permitido: ninguno |
| solo protección | **no** fuerza 17/3 | existe: nueve elecciones con 5/3, 11/3 o 14/3, sin vacío limpio |

**Red (R8720, R8721).** Con λ = Y + peso débil − peso de color, cargas enteras ⇔ λ ∈ E₈ × E₈ y λ·P ≡ 0 mod N para cada giro y línea. λ² = k_Y/2 + 1/2 + 2/3, luego 2·2 − 7/3 = 5/3 y 2·4 − 7/3 = 17/3. Si λ² = 2, λ es una raíz que nada elimina. **La fórmula, la escalera y el bosón ya están en R2061 y R720;** se añade la condición sobre P.

**Higgs y ángulo (R8722).** (3L − 5) μ = (3L − 2) t mod N, es decir (1 − 2s) μ = t sin denominadores, con s = sin²θ en la cuerda. Para N = 4 y t = 2, L par da μ = 0. Con L = 2 se recupera μ = 4t (R8285).

**Fuerzas (R8724, R8725; un lazo).** b₂ + (2/3) b₃ − b_Y vale +4 para Q, +2 para octete y triplete, −2 para u y e, 0 para d y L:

ℓ_Q ≥ const + π (L − 2)/α_cuerda.

| k_Y | 1/α máximo con una Q | con cualquier contenido | mejor fallo sin Q |
|---|---:|---:|---:|
| 5/3 | sin límite útil | 22,6 | 2,7 |
| 17/3 | 3,1 | 6,5 | 5,3 |

Compañeras a 3 TeV. Con α de 0,2 a 0,3 un lazo no es fiable: «no cierra a un lazo», no «excluido».

**Listas (R8726 a R8730).** Terminadas sobre los U(1). Z₃ × Z₃: 46 elecciones vivas de 8992 en al menos 36 espectros, 73 sin decidir; 15 con Q extra, en 13 espectros. Z₃ × Z₆ y Z₆-II: ninguna. Color y débil en E₈ distintos: k_Y ≥ 17/3 con cargas enteras; con ≤ 5/3, ninguna viva. **R8590 corregido.** «Vivo» no es vacío: F = 0 solo está contado (R8733).

## 320. R2405 a R2410, de Astra: fijar el plano de las familias

Nota de Astra: `astra-family-duality.md`. Resultados suyos, integrados desde `dev`; aquí solo se resumen.

- Los giros y la media vuelta dejan tres áreas y tres fondos B libres (R2405).
- El intercambio de momento y enrollamiento fija un plano, pero da tres autovalores distintos al triplete. Con mezcla conexa y triplete invariante hacen falta al menos dos parejas Q extra (R2406).
- De las diez filas de `order6`, solo [314,1424,0,1,0] y [314,1424,1,0,0] las tienen. Sus soportes guardados fallan por paridad (R2407). Tras el recorte mínimo quedan restricciones de signo y parejas sin masa de W (R2408, R2409). Los cuatro-ciclos del SU(4) oculto tampoco lo salvan (R2410).
- **Alcance:** solo esas dos listas de pesos. No dice nada de otros soportes ni de los espectros nuevos de la sección 319.
- Dos parejas Q con masa, una mucho más ligera que la cuerda, son compatibles con R8724.

## 321. R8860 a R8869: los órdenes del 2532

Informe: `orders-2532.md`. **Impuesto:** un solo x = vev/M_s, coeficientes de orden uno, vevs elegidos. **Deducido:** ningún x junta las fuerzas. **Contraejemplo** (falta < 0,4) buscado de 10⁻⁴ a 1 en nueve casos: no hay. Reglas de selección, sin amplitudes.

| vevs, punto genérico | Q, O, S′, E | T, T′ | d | falta mínima | con factores 1/3 a 3 |
|---|---:|---:|---:|---:|---:|
| todos | 4 | 1 | 6 | 8,3 | 7,2 |
| D-planos | 4 | 1 | 6 | 8,5 | 7,4 |
| todos menos φ₆ | 6 | 5 | 6 | 5,9 | 4,6 |

- **Z₃ discreta (R8861).** Retrasa Q, O, S′, E, T, una u y una e. Con x = 0,007 dan 10⁹ GeV, pero Q + u + e y Q + S′ + E son multipletes de SU(5) y casi se cancelan.
- **Criba (R8862, symbolic, un lazo).** Con masas xⁿ: Σnl/Σnk ≈ −0,14 para cualquier x, y Σnk/n_max ≥ 3,5. No es una prohibición: 3Q + d + O con un orden común da −0,125 y pasa.
- **Yukawas (R8865).** x ≈ 0,006 da el tamaño de top, bottom y tau; charm, muon y extraño fallan por 4, 11 y 45.
- **Protón (R8866 a R8868).** φ₆ da masa a T y, junto con A, abre QQūᶜēᶜ; solo, no. La relación no es obligatoria. Con A todo queda protegido y sin masa.
- **R8848 corregido (R8869).** O y T no van atados: φ₆ T T′ llega con un vev.

## 322. R8800 a R8809: M15 con términos de cualquier grado, y correcciones

Informe: `m15-exact.md`. **Impuesto:** D = 4, supersimetría, dilatón y tamaños a mano, tamaño (g_st Λ)^(k−3) para lo no calculado. **Deducido:** sin cero controlado a grado ≤ 9; con términos de cualquier grado, sí. **Contraejemplo** (regla que anule los productos dominantes): buscado en parte.

**Por qué no basta grado 9 (R8801).** F(35.0) tiene un solo término independiente hasta grado 9, v12 v41 v74.1; el segundo llega a grado 10. Los demás son ese por productos neutros y tendrían que sumar −1. Entra como *numerical*, no *symbolic*.

**Control (R8803).** ρ = producto neutro más fuerte por campo, no el vev mayor.

| punto | ρ | estado |
|---|---:|---|
| A a E de `relations-4` | 0,85 a 1,04 | no resuelven F = 0 con lo calculado (R8804) |
| puntos de `m15-window` | 0,84 a 1,75 | sin resolver con lo calculado |
| **nuevo** (R8805) | **0,257** | cero de 28 F y D, V = 10⁻¹⁴⁰, **159 productos dominantes sorteados y reservados fallidos** |

**Estabilidad (R8806, R8807).** 60 de 60 variaciones conjuntas; 188 de 188 al quitar un producto; residuo 0,019 al añadir lo que faltaba sin mover el punto.

**Reservados (R8809).** Fuerzas, unas 4 unidades de 1/α; una pareja d a 7·10⁷ GeV. Nada medido reproducido.

**Correcciones, visibles también en las secciones 307 y 315.**

- Los puntos A a E de la sección 307 no son ceros de M15 (R8607, R8608, R8709 anotados).
- Los puntos B y D de la sección 315 lo son de una W cortada y sorteada (R8702, R8703, R8706). **R8804 no habla de ellos:** las letras coinciden, los puntos no.

| clase | estado | motivo |
|---|---|---|
| Z₃ × Z₃, 17/3, con Q extra | en reserva | Q ligera y acoplo fuerte |
| Z₃ × Z₃, 17/3, sin Q extra | apartado | fuerzas a un lazo |
| Z₃ × Z₆, Z₆-II sin línea de orden 3 | apartado | listas terminadas, ninguna viva |
| 2532, masas con un solo x | apartado | falta 5,9 o más |
| M15 | **abierto, laboratorio** (era candidato) | cero controlado, 159 productos sorteados, reservados fallidos |

**Vacíos buenos: ninguno.**

## 323. R8900 a R8915: cuerdas cerradas por clase

Informe: `origin-9.md`. Se lee junto a la sección 324: **esto no elige D = 4**.

| impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|
| lado derecho de bloques de orden 3; D libre | red unimodular de rango 4(14 − D) con 3(10 − D)/2 copias de A₂ (R8904) | demostración |
| D = 8, sin taquión, viola C | alguna clase abre el plano hasta D = 10 (R8906, R8908, R8910) | una cerrada: no sale; con orden 6 se apoya en dos identidades vistas en 1868 redes |
| D = 4, lo mismo | hay cerradas por clase, con N = 1 y sin supersimetría (R8911) | – |
| «cerrada» = «aislada» | falso (R8914, R2412, R8964) | existe |

**Prueba por clase (R8905).** Una clase reúne los escalares con igual parte derecha. Tiene dirección plana si y solo si contiene p₁ + p₂ + p₃ = 0, o p y −p. No ve direcciones que mezclan clases.

**D = 8.** De las 24 redes de Niemeier solo A₂¹² y A₈³ evitan el taquión con violación de C: SU(3)⁹ y SU(9)² × U(1)². La segunda está publicada (arXiv:2406.00185, R8970).

**Higgs (R8900 a R8902).** (3L − 5k₃) μ = (3L − 2k₃) t. Con cargas enteras y nivel de color impar, W → −W prohíbe μ. A nivel 2 no: M1 no hereda la protección de R8722.

## 324. R8960 a R8970, R8980 a R8983, y R2411 y R2412 de Astra: los caminos que mezclan clases

Informes: `origin-10.md`, `origin-11.md`; nota de Astra: `astra-mixed-closure.md`.

**Astra.** En la cuerda a, con traza FI positiva y momentos canónicos, ninguno de los 126 soportes de cinco letras sirve (R2411), pero hay un rayo de seis letras con D = F = 0 (R2412). No afirma distancia infinita ni torre.

**Rayos de cuatro campos (R8960).** Cuatro letras, cuatro tríos, cargas que suman cero: 14, 2 y 14 en las cuerdas a, b y c. En a hay dos independientes. Productos −1/3 y −4/3: es la familia (0,2) x_i² + λ x_j x_k (R8961).

**Final (R8980; sustituye a R8962).** Izquierda: línea + SU(2) + SU(2) + U(1). Derecha: círculo plano, su fermión y una letra. Pendiente cero.

| comprobación | resultado | estado |
|---|---|---|
| red del final, 14 casos (R8981) | entera, unimodular, D = 5, gravitinos dobles con N = 1 | numerical |
| dos rayos de a (R8982) | D = 6, 16 supercargas, 72 raíces, 576 = 8 · 72 | numerical |
| peso más ligero en espacio truncado (R8983) | de 2/3 a 0,12–0,15 en g = 0,8; exponente no visto | numerical |
| el final está a distancia infinita, con una torre (R8963) | identificación física | **heuristic** |
| a llega a D = 6 (R8964); un rayo cabe con FI (R8965) | hereda la anterior | **heuristic** |

**D = 8 (R8966 a R8969).** Orden 3 con cualquier lado izquierdo: las mismas dos cuerdas. Giro de 90°: ninguna sin taquión en 2056 desplazamientos listados y 6000 sorteados; es una muestra.

## 325. R8984 a R8991: el lazo, el tamaño y la mano

**Sectores disjuntos (R8984, symbolic).** *Hipótesis:* un lazo; orbifold toroidal con fermiones derechos libres; giros que conmutan y actúan a la derecha como una rotación por plano, más desplazamientos y (−1)^F; el tamaño es un módulo con corriente derecha en ese plano; índice = traza con (−1)^F en Ramond derecho. *Prueba:*

1. El tamaño del plano i entra en (g, h) solo por momentos con componente en él. Si g o h lo gira, no los hay.
2. Si ni g ni h lo gira, su fermión derecho tiene modos cero y la traza se anula.

Ningún sumando da las dos cosas, en ninguna D. Los mismos giros fijan ambas sumas: no prueba que sean independientes en una lista. **Hueco:** giros que intercambian planos (M1, SU(3)⁷). En estudio.

**D = 8, orden 3.** Energía independiente del tamaño (R8985); N_b − N_f = −1476 + 18t en 85 cuerdas (R8986); V₈ = +1,2407 · 10⁻⁴ M_s⁸ (R8987).

**D = 4, cuerda b.** 498 acoplos cúbicos permitidos por cargas; a y c, ninguno (R8988). El rayo da taquiones a primer orden y su final tiene 14 (R8989). No es un vacío. En D = 8 no puede haber cúbicos: hacen falta cuatro letras (R8990).

## 326. R8920 a R8930: masas y fuerzas sin supercompañeras

Informe: `relations-5.md`. p es la carga con signo de cada masa; n = |p| potencias de x.

**Identidades (R8920).** Con un axión universal, k_Y/k₂ = 5/3 y niveles iguales:

    Σ k p = N_e − N_d        Σ l p = N_u + N_d − Σ (3q + l)

| impuesto | deducido | contraejemplo |
|---|---|---|
| **U(1)**, todas las masas con un signo del vev | K ln(1/x) = ln(det Y_d/det Y_e) = −1; las fuerzas piden +118 (R8921) | otro nivel: k_Y/k₂ = 1,20 a 1,23 (R8922) |
| Z_N con un x, hasta 5 parejas, factor 5 (3) | N ≥ 2n + s (R8925); hay solución en 8 y 9 (12) (R8926) | – |
| órdenes guardados de las 39 filas Z₆-I | 0 de 39, incluso con factor 10 (R8927) | – |

**Precisión al integrar.** En Z_N la identidad vale módulo N. La solución guardada Z₈, 3Q + L + O, tiene todas las cargas del mismo signo: K = 24 ≡ 0 = N_e − N_d. Un solo signo solo está prohibido para U(1).

**No es una predicción.** Se eligen N, unas quince cargas, el contenido, x y el acoplo mirando los datos. Con x fijado por las masas, las fuerzas fallan entre 0,5 y 1,3 en las 16 soluciones.

**Con supercompañeras (R8930, heuristic).** El higgsino pone 32 de las 38 unidades. En estudio aparte, sin conclusión.

## 327. R8880 a R8889: M15 en tamaños

Informe: `m15-flavour.md`. **Impuesto:** D = 0, cargas, ley de tamaños supuesta. **No se resuelve F = 0.**

| condiciones, con D = 0 y serie ordenada | violación |
|---|---:|
| equilibrio de F, masas de dos familias | 0 |
| lo mismo con V_cb | 0,59 |
| fuerzas, dos familias y V_cb, sin F | 0,01 |
| fuerzas y F, sin masas | 0,46 |
| todo a la vez, con el protón | **3,28** |

**Motivo (R8886).** Las fuerzas necesitan 80·87, que es el término mayor de F(88.0). Equilibrarlo arrastra a F(117.0), y las dos piden

    (c₂/c₁)(c₄/c₃) · v₄₁² v₁₀₀ v₁₀₃ v₁₀₄ v₁₁₃ ≈ 1,   con el producto ≤ 0,0148

Hace falta un cociente de coeficientes de 67 o más. La ley supuesta da 6,7. *(Corregido en la sección 331: dos son cero exacto y el cociente es 0. Y en la 341: las fuerzas no necesitan 80·87; esa masa W también es cero.)* R8887 es una búsqueda sin éxito, no una prohibición.

**Estabilidad y reservados (R8889).** Ninguno de cuatro puntos aguanta productos más largos sin moverse. 0 de 24 comparaciones dentro de un factor 3. 51 tamaños para 9 medidas: no se predice ninguna masa ligera.

| clase | estado | motivo |
|---|---|---|
| cierre por clase como selección de D = 4 | descartado | varias clases juntas abren dimensiones |
| ¿toda cuerda con mano y sin taquión tiene un camino así? | abierto | lo tienen las tres conocidas de D = 4 |
| lazo como enlace entre tamaño y familias | descartado con giros por planos | sectores disjuntos; falta el intercambio |
| cuerda b (sin supersimetría) | descartado | acoplos cúbicos y taquión |
| masas y fuerzas sin supercompañeras | vivo, como relación | U(1) de un signo no; Z₈, Z₉, Z₁₂ con cargas elegidas |
| Z₆-I con un solo número | apartado | 0 de 39 |
| M15 | abierto, laboratorio | piezas que caben por separado y no juntas |

**Vacíos buenos: ninguno.**

## 328. R9000 a R9010: el intercambio de planos no une familias y tamaños

Informe: `origin-12.md`. Cierra el hueco de la sección 325 (R8984).

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| giro cualquiera de la red, con intercambio o sin él; un lazo, sin patas | un par (g, h) que ve la métrica o B no cuenta mano, y al revés (R9000) | demostrado; 324 pares de M1 y 36 de SU(3)⁷, 0 fallos (R9002) |
| D dimensiones no compactas | ninguna simetría intercambia el plano del espacio-tiempo con uno interno (R9001) | demostrado |
| M1 con su intercambio | 2 de 48 triángulos sobreviven y abren D = 6 (R9003, R9004) | M1 es el contraejemplo a «el intercambio deja D = 4» |

**Prueba de R9000.** V es el espacio de direcciones derechas quietas bajo g y h. Los módulos entran por p_L·p_R. Si V = 0, todo momento del par tiene p_R = 0. Si V ≠ 0, el fermión derecho de V tiene un modo cero y la traza con (−1)^F se anula. No se usa que g respete los planos. Es conocimiento común; no se cita referencia.

**Planos que no se abren (R9006, R9007).** Con giro derecho de orden 3 o 6 y m planos izquierdos iguales: m ≥ 2 abre siempre; m = 1 abre si y solo si el cociente de normas es a² − ab + b². El intercambio de dos A₂ da 2, que no lo es. Vale clase a clase; varias clases juntas no están cubiertas (R2412).

**Condicional (R9008).** Un intercambio con j medias vueltas derechas tiene cuadrado (−1)^(jF). Si se *impone* cuadrado 1 sin ayuda izquierda, D ≤ 6. No es una derivación de D = 4 y el contraejemplo en D = 8 no se ha buscado.

**Límites.** Que el rayo acabe en la cuerda del final es R8963 (*heuristic*). No se ha comprobado que los rayos quepan en el vacío de M1 con su término FI.

## 329. R9020 a R9032: el producto neutro J

Informe: `relations-6.md`. κ = k_Y/k₂. Antecedente: Nir, hep-ph/9504312.

    J = μ^m det Y_u^a det Y_d^b det Y_e ∏ m_p^(w_p),   κ = 5/3:  a = 0, b = −1, m = 1
    J = 1  ⇔  M_U¹⁰ = M_s⁹ μ det Y_e / det Y_d          (un lazo, R9022)

| impuesto | deducido | contraejemplo |
|---|---|---|
| U(1) exactas, un axión universal, supersimetría, masas de W | J es neutro bajo toda carga (R9020) | 300 juegos de cargas, ninguno |
| además J = 1 | α₃ = 0,119 a 0,129 ± 0,009 con m_S de 1 a 3 TeV (R9021). **Suposición, no ciega, y con contraejemplo de J libre** | R9029: dos parejas d de cargas k y −k, anomalías intactas, J libre |
| solo una Z_N | J = φ^(jN), j entero libre (R9032) | – |

**Precisión al integrar (R9026, R9027).** Los «cinco primeros ceros» de M15 son A a E de `relations-4`: ceros de una W cortada y sorteada, que no resuelven F = 0 con los coeficientes calculados (R8804). Valen como ejemplo. Que J no está fijo se sigue también de las 13 a 18 combinaciones neutras (R8252).

> **Corrección (sección 337).** El 3 es el orden T de la clase de W, no una cuenta de familias (R9122); con una d ligera, T = 3 se deduce (R9121).

**Familias (R9024, R9025).** Hipótesis: μ neutro; t de orden 3, *impuesto*; una clase por tipo; Yukawas y LLH_uH_u en W; un axión universal. Con l el entero de R8442:

    n X = (2n + 2 + l) t,   X = [QQQL],   [ūūd̄ē] = 4t − X
    X = t  ⇒  (n + 2 + l) t = 0        [ūūd̄ē] = t  ⇒  X = 0  ⇒  (2n + 2 + l) t = 0

Con 3t = 0 y t ≠ 0, los dos imposibles ⇔ 3 | n si l ≡ 0, −1; ⇔ 3 ∤ n si l ≡ 1. **Demostrado en los dos sentidos para estas ecuaciones y cualquier n.** Que el caso peligroso se complete con todas las cargas: con una d ligera (l = −1) existe ya en Z₃ para todo n no múltiplo de 3, porque sus condiciones solo dependen de n módulo 3; con una Q ligera, visto hasta n = 6. Los demás operadores son **barrido** en Z₃, Z₆, Z₉, Z₁₈, Z₂₇: 432 de 432 con n = 3, 48 de 270 con n = 2, 96 de 270 con n = 4, 648 de 648 con n = 6. No elige tres. Ningún contenido lo tiene: 0 de 184 (R9031), 21 sin terminar.

**κ = 17/3 (R9028).** 38 de 38 cumplen la identidad; los órdenes dan el signo contrario al pedido.

## 330. R9060 a R9071: cúbicos sin supersimetría

Informe: `nosusy-cubic.md`.

**Regla (R9060).** A nivel árbol, si los sectores de unos escalares generan un grupo con un gravitino invariante, su potencial es el de una teoría supersimétrica y el cúbico es cero. *Symbolic*, giros que conmutan.

| | cúbicos permitidos en el punto racional | en su región, punto genérico |
|---|---:|---|
| 610 | 9496, todos con un escalar de h, θ²h o θ⁴h (R9061) | 0; cuártico −0,032 (R9069): **abierto** |
| 607 | 9432 | 0 (R9062): sin explorar, apartado |
| 2532 | 1272 | 0; no es un vacío (R6104, R6124) |
| cuerda b | 498, λ² = 1/3, todos no nulos (R9063) | – |

**Matiz a R6103 y R6062.** 254 de 1614 vectores del 610 y 252 de 1620 del 607 no tienen parte izquierda móvil: pueden ser ligeros en lugares delgados del interior. En el 2532 no se ha mirado.

**No son obligatorios (R9064).** Hay 11 espectros D = 4 sin supersimetría, taquiones ni cúbicos, 9 quirales; ninguno es el Modelo Estándar.

**El giro derecho (R9065, R9066).** E₁ = −½ + Σa/2. Con h = signo de fermiones y cargas *impuesto*, Σa ≥ 1 en todo sector girado solo cabe en D ≤ 6; si además no puede haber escalares malos sin masa, para D ≥ 4 queda D = 4 con (⅓, ⅓, ⅓). Son cotas por arriba: D = 2 tiene más casos. No selecciona D = 4. A un lazo V ≈ +0,2 M_s⁴ (R9070): no hay vacío. *(Masas a un lazo: sección 333.)*

## 331. R8940 a R8950: M15 con grado 7 y 8 calculados

Informe: `m15-degree78.md`.

| punto | residuo sin mover | cero vecino | dictamen |
|---|---:|---|---|
| B (R8703, sustituido) | 0,66 | ρ = 1,41; protón a 5·10⁻⁴ del límite | descartado (R8940) |
| D (R8706, sustituido) | 0,44 | ρ = 1,73; fuerzas a 2,4 | descartado |
| ordenado (R8805) | 0,73 | ρ = 0,28; 166 productos sorteados | sigue, abierto (R8945) |

R8712 sigue en pie: es una frase negativa sobre siete puntos que ya fallaban con la W sorteada.

**De dónde sale cada cero exacto.**

| coeficiente | regla de coeficientes | integral independiente | otra vía |
|---|---|---|---|
| 90.1·12·40·41·56.1·59.1·80·100 (R8942) | 0 módulo 7, 13, 19 | −0,003(2) | – |
| 41·68·80·103·104·113 en F(88.0) y 41·80·87·100 en F(117.0) (R8949) | no usada | no usada | ningún término permitido en 8 de 10 y 4 de 6 repartos; en los demás se cancelan en cada punto |
| 24·68·69·118 en F(32.0) (R8948) | no usada | no usada | cancelación punto por punto; signo relativo de `twist-phase` |

Ninguno tiene una demostración por simetría.

**Corrección a la sección 327 (R8886).** (c₂/c₁)(c₄/c₃) = 0, no ≥ 67. El equilibrio por esos productos es imposible. Quedan 74.1·90 en F(88.0) y 41·74.1·90·100 (r = 0,2884) en F(117.0). La lista de productos de `m15-flavour` puede llevar otros ceros exactos: R8884, R8885, R8887 y R8889 llevan aviso.

**Ley de tamaños (R8944).** Medianas 0,45, 0,15 y 0,06 a grados 5, 6 y 7: la ley es una cota aproximada, no un tamaño típico.

**Reservados (R8950).** Fuerzas 4,1; pareja d 1,3·10⁸ GeV; protón 10⁻¹⁶ del límite. Nada reproducido.

| clase | estado | motivo |
|---|---|---|
| intercambio como enlace entre familias y tamaños, a un lazo | descartado | sumandos distintos |
| intercambio con el plano del espacio-tiempo | descartado | momento continuo |
| M1 y SU(3)⁷ «cerrados por el intercambio» | descartado | rayos que abren; los modelos siguen como estaban |
| nivel 2 y planos de 120° | vivo, clase a clase | 2 no es a² − ab + b² |
| una d ligera con tres familias | abierto, idea sin modelo | 0 de 184 contenidos |
| J como predicción | abierto | falta un vacío que lo fije |
| «sin supersimetría siempre hay cúbicos» | descartado | contraejemplos |
| giro derecho de orden 3 | abierto | a nivel árbol sí; a un lazo falta |
| 610 / 607 / 2532 | abierto / apartado / no es un vacío | tabla de la sección 330 |
| M15; puntos B y D | abierto; descartados | tabla de arriba |

**Vacíos buenos: ninguno.**

## 332. R2413, R2414, R9140 a R9149 y R9160 a R9174: la cota de copias y su final

Informes: `origin-14.md`, `origin-15.md`; demostración principal: `notes/astra-spin-budget.md` (Astra). H es p² = 2: toda la energía izquierda es carga.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| H, N copias de una mano con el mismo p, D par, localidad de R2413 | N (D − 2) ≤ 8 | dos derivaciones; *heuristic* por las hipótesis de CFT |
| lo mismo sin H (h_L > 0) | **no hay cota** (R9164 a R9166) | **encontrado**: 3 en D = 8; 9 y 16 en D = 6; 27 y 491 en D = 4 |
| tres copias y violación de C | **no se deduce D = 4** (R9169) | SU(9)² en D = 8, sin taquión a nivel árbol |

**Prueba corta (R2413).** n = (D − 2)/2 planos. El producto de los N modos de peso 1/2 pesa N/2 y lleva espín N s, con s² = n/4: N/2 ≥ N² n/8, luego N n ≤ 4.

| D | n | N, sin descontar | fermiones de materia con supersimetría (R9162) | escalares, (10 − D)/2 |
|---:|---:|---:|---:|---:|
| 10 | 4 | 1 | 0 | 0 |
| 8 | 3 | 1 | 0 | 1 |
| 6 | 2 | 2 | 2 | 2 |
| 4 | 1 | 4 | 3 | 3 |

R9140 daba (10 − D)/2 para todo. En D = 10 y 8 el único fermión es el gaugino. En D = 4 se descuenta la supercarga, salvo si p es una raíz, donde ya *es* el gaugino. Las dos copias de D = 6 pueden ser dos hipermultipletes (120 de U(16)).

**Con otras hipótesis.** Vale para cualquier resto izquierdo cuyo producto con su conjugado solo contenga la identidad (R9163). El color de nivel 2 abre más canales, así que M1 no está cubierto. En D = 5 la parte entera de n deja hasta 4: «D ≤ 4» es para D par.

**El caso de D = 8 (R9164).** p²/2 = 8/9, h_L = 1/9; (84,1) + (1,84) + N (9,9); anomalías 9N = 27 y 10N = 30. Es R8224 leída a radio genérico. En el radio SU(3) las tres llevan cargas distintas con p² = 2 (R9168).

**Masas (R9145, R9170 a R9172).** Q en los planos: matriz cúbica ε_ijk h_k, masas 0, m, m; ya visto en SU(3)⁷ (R7966). Distancia a toda matriz antisimétrica ≥ (m₁ − m₂)/2. m_c/m_t ≥ (c₂c₃)_Q (c₂c₃)_u. Si solo las Q son copias, W = ε Q u h + ε u ū s da columna h × s: una familia pesada (R9173). Buscado en la sección 338.

**Media vuelta de los tres planos (R9147, R9148).** λ³ = −1 con la misma fase en los tres. Ejemplo Z₃ con tres 16 de los planos; signos girados sin comprobar. **Límite visto al integrar:** conserva SO(10); sin bosones (3,2) y con dos líneas como mucho, R8563 deja los dobletes en múltiplos de 6.

**Sin supersimetría (R9143).** X → −X sobre E₈ × E₈ en D = 4 tiene cuatro copias: el tres como máximo pide supersimetría o bloques de orden 3. Antecedente de 3 y 4 en D = 4: hep-th/0005067, para branas.

## 333. R9080 a R9091: masas a un lazo con el giro derecho de orden 3

Informe: `nosusy-z3.md`. Unidades g²M_s²/(96π²).

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| D = 4, giro (⅓,⅓,⅓) derecho, h de orden 2 con (−1)^F y cargas | los signos a un lazo no son universales (R9080, R9083) | 13 de 15 con un escalar negativo; 1005 y 1114 con todos positivos (R9082) |
| además, punto E₆ | todo índice es múltiplo de 3 (R9084) | 15 351 índices, ninguno; en SU(3)³ hay un índice 2 |

**Masa² = parte suave + q·T.** La segunda se anula en toda dirección con D = 0 (R9081). Copias: 3 sin girar, √(27/d) giradas; d = 3 en E₆, 27 en SU(3)³. Con k planos, entre D = 4, 6 y 8 solo D = 4 puede igualar las dos en un número mayor que uno (R9085): el orden 3 está impuesto, D = 2 queda abierto y no se han construido cuerdas en D = 6 ni 8. No selecciona D = 4.

**1159, auditada (R9087).** SU(5) × SU(2) × SU(3) × SU(6) × SU(7) × U(1)⁴, tres familias de SU(5), nueve parejas 5 + 5̄.

- *Comprobado y repetido:* los 152 pesos de los nueve tipos de escalar (× 3 copias); pendiente mínima +40,6 con todos ellos en la condición de Cartan, que acota por abajo cualquier dirección con D = 0; punto con Σ|φ|² = 131 (0,28 M_s²), menor masa no condensada +40,6; con las masas movidas ±8, 48,6 y 32,6.
- ***Corrección.*** `nosusy_z3_vacuum.py` no ve las copias. Con los (7) y el neutro enteros, 48 campos reales: 38 modos cero, 34 comidos y **4 planos** (`nosusy_z3_copies.py`): el neutro lleva tres copias y V solo ve Σ|φ_c|².
- *Sin comprobar:* dilatón, dos lazos, otros mínimos, cuárticos a un lazo, y qué levanta los cuatro. Tampoco si pasa lo mismo en 2826, 2970 y 3032.

**Modelo Estándar.** 203 cuerdas con índice 3 en (3,2): 0 hipercargas con solo los U(1) (R9088). 498 con sector oculto: 193, todas con cargas fraccionarias y V sin fondo (R9089). Parejas solo 5 + 5̄: Λ/K = −1, fallo de 8,6 (R9090).

**Corrección a R9071 (R9091):** +0,561 y −0,116 en vez de +0,543 y −0,136. Sigue siendo una silla.

## 334. R9040 a R9047: la media vuelta en D = 8

Informe: `origin-13.md`.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| media vuelta del plano derecho sin compensar | falla en 1/2 (R9040) | demostrado en tres casos |
| compensada, orden 4 | existe (R9041) y siempre tiene taquión (R9042) | 135 680 cuadrados, lista completa |
| compensada, órdenes 8 a 24 | nada (R9043) | búsqueda acotada sin éxito: **abierto** |
| familias = tres puntos de un plano, protección que no las separa | dos planos, D ≤ 6 (R9046) | sin esa hipótesis: (3, 3, 2) en D = 8 con un plano (R9047, con taquiones) |

W → −W no es nunca un elemento del grupo por el que se divide (R9045): la protección no obliga al intercambio de la sección 328.

| clase | estado | motivo |
|---|---|---|
| «tres familias iguales ⇒ D = 4» | descartado | sin p² = 2 hay tres copias en D = 8 |
| cota N (D − 2) ≤ 8 | resultado, con hipótesis | dos derivaciones |
| familias enteras como copias de los planos | apartado | masas 0, m, m |
| solo las Q como copias | abierto | sin modelo; en marcha |
| 1005 y 1114 | vivo, como laboratorio | escalares positivos a un lazo; dilatón suelto |
| 1159 | en reserva | SU(5) entero, fuerzas mal, cuatro direcciones planas |
| 3020 / 2826, 3032 / 498, 584, 2970, 2064 | abierto / apartado / descartado | sección 333 y su informe |
| D = 8, media vuelta compensada: orden 4 / 8 a 24 | descartado / abierto | taquión / búsqueda corta |
| «familias + protección cuentan planos» | descartado | da dos, y con contraejemplo |

**Vacíos buenos: ninguno.**

## 335. R9240 a R9250, y R2415 a R2417 de Astra: D = 8 de orden 3 es plana a un lazo; 1005 y 1114, no

Informes: `origin-18.md`, `notes/astra-flat-trace.md` (Astra, @ 70c8e56e). Todo «fijado» es salvo el dilatón.

> **Corregido en la sección 342 (integración 41).** (1) Los (9, 9) valen +78,6, no +84,0. (2) D = 8 de orden 3 **sí cae** fuera de los dos puntos: junto a SU(3)⁹ hay 243 escalares girados con masa² negativa. (3) 1/9 y los demás impares quedan cerrados. La planitud de las 18 direcciones no giradas se mantiene.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| D = 8, giro derecho de orden 3, sin taquión, viola C (R8966) | SU(3)⁹ y SU(9)² × U(1)² son dos puntos de un espacio conexo de dimensión compleja 9 (R9240), con un solo final, E₈ × E₈ en D = 10 (R9241) | demostrado sobre la lista de R8966 |
| lo mismo, dilatón de D = 8 fijo | V₈ constante en ese espacio: 18 direcciones reales planas (R9245; R2415) | dos demostraciones; la de Astra no prueba que la lista de padres sea exhaustiva |
| lo mismo | masas² 0, y +84,0 los (9, 9); ninguna negativa (R9243, R9244) | todos los escalares de los dos puntos. **Abierto: los (9, 9) fuera de SU(9)² × U(1)²** |
| D = 4, giro (⅓,⅓,⅓) derecho y h, un lazo | 1005 y 1114 sin escalar neutro ni dirección plana (R9247) | 13 de 15 cuerdas tienen algún escalar negativo |

**La red.** Sobre los enteros a + bω, un vector nulo v y otro w con ⟨v, w⟩ = i√3 separan un plano; queda una red par unimodular de rango 16 con un giro de orden 3 sin vectores fijos. En la de SO(32) todo elemento de orden 3 deja fija una suma de coordenadas: queda E₈ × E₈. Recuentos: 240/3 = 80, 72/3 = 24.

**La energía.** De los nueve pares (g, h), el trivial da cero por supersimetría y los otros ocho forman una órbita modular. En (1, θ) solo contribuye p = 0, porque θ permuta sin punto fijo los demás vectores. Astra lo hace con la traza y recupera 6 B(τ, 3τ) + 162 Σ B(τ + j, (τ + j)/3). Además, el signo de bosones menos fermiones por nivel es −, 0, + en n, n + 1/3 y n + 2/3 (R2416, R2417). Eso no asigna masas.

**La masa (R9242).** Para un escalar J·ψ, en los sectores que giran su plano la parte suave es una derivada total: solo queda un término de U(1). La masa sale de los sectores que no lo giran. En D = 4 los pone h; en D = 8, añadir h al orden 3 deja taquión o quita la violación de C (R8966). Los de orden par meten (−1)^F en el grupo (R9249), y ahí el argumento no vale.

**Selección condicionada (R9248).** «Sin taquión, viola C y con todo escalar salvo el dilatón fijado a un lazo» tiene soluciones en D = 4 y ninguna en D = 8, entre giros derechos de orden 3. No es una ley; las dos cuerdas de D = 4 no son el Modelo Estándar; la mitad de D = 4 está en revisión (`origin-19`). Huecos en D = 8: 1/4 (muestra, R8968), 1/6 (sin mirar), 1/9 (un caso completo, 1926 desplazamientos, todos con taquión, R9250), y dos lazos.

**Signo (R2418 y R2419, Astra, integración 40).** V₈ > 0 a un lazo, por cotas en cada corte del dominio estándar. Los niveles emparejados dan −437,14 y los desajustados −165,63 en la integral, antes de normalizar; el reparto depende del dominio. No dice nada del signo en D = 4.

**Plano grande (R9246, *heuristic*).** V₂ ≈ −(2/3π) κ₁₀² V₈² ln(R/ℓ): empuja a abrir. *Precisión al integrar:* con κ₁₀² = κ₈² · área del toro. En el cono de ángulo 2π/3 la derivada del dilatón es tres veces la del plano, así que con el área del plano dividido el factor es 2/π. El signo no cambia.

## 336. R9220 a R9229: las cuerdas enrolladas no frenan los planos con mano

Informe: `origin-17.md`. El tope 2 + 2 ≥ D (R8424) actúa donde hay vueltas conservadas. Con índice no nulo ninguna dirección derecha interna queda sin girar, luego no hay vueltas internas de orden infinito, en cualquier D (R9221). Las cuerdas estables de orden finito no frenan un plano solo (R9222; dos cocientes con todos los tamaños, R9223). En un plano girado 60, 90 o 120 grados, la cuerda corta su propia imagen a distancia cero (R9224, *heuristic*; la simulación de hep-th/0204099 con tres planos es más lenta). Resultado: fase caliente + violación de C + *ningún plano interno puede crecer* ⇒ D = 4 (R9228), y la tercera condición hay que ponerla a mano. Contraejemplo encontrado sin ella: T⁶/Z₃ puede abrir un plano. Entre el 2 + 2 y la regla de C no hay relación deducida (R9227).

## 337. R9120 a R9134: el orden de la clase de W, y qué fijaría J

Informe: `relations-7.md`. Hipótesis: supersimetría, un axión universal, k_Y = 5/3, una clase por tipo, Yukawas y LLH_uH_u en W. T es el orden de t, la clase de W.

    μ = (4 − k) t,     n (B − t) = [n + 2 + l] t − (n + 1) μ
    μ = 0:   QQQL en W ⇔ T | n + 2 + l,   ūūd̄ē ⇔ T | n − 2 − l,   contactos en K ⇔ T | l + 2

- **Una d ligera (k = 1, l = −1) y μ = 0 dan 3t = 0:** el orden 3 se deduce (R9121). La división por dos usa el argumento de flujos de R8442; sin él cabría T = 6.
- **«3 | n» es «T | n» (R9122).** Corrige la lectura de R9024 y R9025. Con T = 9 y {u, octete}: n = 1, 3, 4, 6, 8, 9. Con c colores, μ = [((c + 1)/2)² − k] t (R9123). Una clase por tipo es necesaria: L = (4, 3, 5) en Z₉ permite QQQL (R9124).
- **A₂³ (R9125, R9126).** 205 de 205, cualquier número de parejas: 34 con trialidad de orden 3, 15 con soluciones con μ de K, ninguna con D = 0 y toda carga rota. Cuatro con U(1) sobrantes: 847A0ABC2637, M4, 55 y 36ABA3070535.

**J (R9127 a R9129).** Con μ protegido W se anula sobre los campos encendidos, y quedan al menos ν = (n₀ − b₀) − (n_t − b_t) módulos neutros. La anomalía gravitatoria de orden 3 da

    ν ≡ dim H − 14 − 2d (mód 3),   d = 6Q + 3u + 3d + 2L + e + 4·octete + (3/2)·W₃

Con H roto y {Q}, {d}, {L, e}, {u, d} o {W₃, W₃}, ν ≡ 1: nunca 0. **Comprobación, las dos cuentas:** 3445 de 3445 caracteres con H roto (128 más sin D = 0); con parte de H sin romper, 12 de 5201 conjuntos **no** cuadran, 4829 sí y 360 no tienen D = 0. Causa probable de los 12, valores pequeños leídos como cero; sin repetir.

> **Corregido en la sección 339 (integración 40): {2d, e} no es el contenido ligero del 56.** Clase y carga h hay que contarlas a la vez.

**Contenido 56 (R9133, R9134).** {2d, e}: ν ≡ 1 − 14 − 14 = −27 ≡ 0. 38 vevs, 13 cargas rotas, 25 incógnitas; 31 ecuaciones F, rango 25. El U(1) que queda es 2T₃R sobre las familias y el Higgs, con tres singletes netos +1. **F = D = 0 sin resolver; J sin calcular.** FC476E787E1E también da ν = 0, con H roto y k = −2, lejos de las fuerzas (R9130).

## 338. R9180 a R9189: solo las Q como copias de los planos

> **Sigue en la sección 344 (integración 41):** con un Higgs protegido y cargas enteras o confinadas, esta idea queda descartada por un teorema de seis hipótesis (R9374).

Informe: `origin-16.md`. Z₃ simétrico, dos líneas como mucho, tres Q de los planos **impuestas**. 374 clases, ninguna con Q en puntos fijos (R9182).

| k_Y | resultado |
|---|---|
| 5/3 | 96 soluciones, lista completa: las u netas son las de los planos, masas 0, m, m (R9183). Descartado |
| 17/3 | 11 clases con top de orden 3, u ligeras en puntos fijos y D = 0 (R9185). Fuerzas: no (R9187) |
| 22/7 a 79/24, cargas fraccionarias | 216 y 221: fuerzas posibles, charm a orden 5 (R9189) |

- **Estructura (R9180).** W = ε Q u h + ε u ū s: top en h × s, y **tres** parejas u ū de más, dos de orden ε y una de ε². R9173 contaba dos.
- **Orden 4 (R9181).** Cada término elige un plano; el plano sin línea necesita un oscilador, y su Q no recibe masa.
- **Clase 213, reservados:** m_c/m_t falla con el Higgs que sale ligero solo; m_b/m_t ~ ε, en orden; V_cb es un cociente libre (R9188); V_us = 0 hasta orden 7.
- **Fuerzas (R9187).** 1/α_Y − 1/α₂ − (2/3)/α₃ = (k_Y − 5/3) x + parejas, entre −9 y −7. Aportan Q −, u y e +, d y L 0. Sin parejas Q no puede ser negativo.
- **R9184 no es nuevo:** k_Y = 5/3 + 4n es la escalera de R2061 y R8720.

| clase | estado | motivo |
|---|---|---|
| D = 8, orden 3 | en reserva | no cae; plana y unida a D = 10 |
| «un lazo fija todo salvo el dilatón» ⇒ D = 4 | candidato, condicionado | orden 3, un lazo |
| 1005 y 1114 | vivo, como laboratorio | sin direcciones planas a un lazo |
| D = 8 con 1/4, 1/6, 1/9 | abierto | sin decidir |
| cuerdas enrolladas eligen D = 4 / estables como freno de un plano / 2 + 2 y C | apartado / descartado / descartado | sección 336 |
| «3 divide a las familias» explica el tres | resultado negativo | es el orden de la simetría |
| contenido 56 / FC476E787E1E | ~~abierto~~ ver sección 339 / abierto | corregido / k = −2 |
| Q de los planos: 5/3 / 213 / 216 y 221 | descartado / abierto / abierto | 0, m, m / fuerzas y charm / cargas fraccionarias |

**Vacíos buenos: ninguno.**

## 339. R9280 a R9289: el contenido 56 cae, y fijar J quita el control

Informe: `relations-8.md`. Corrige R9133 y R9134 (sección 337).

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| clase de orden 3 de W y U(1) h sin romper | dos parejas d y dos de dobletes sin masa de W, para todo coeficiente (R9280) | un producto permitido que las una: cota de rango entera, alcanzada a grado 10 |
| W a grado 10; de 5 a 8 lo que hay calculado, el resto sorteado | 29 de 30 arranques dan cero aislado (R9282), con ρ de 0,94 a 1,36 (R9283) | un cero con ρ < 0,5: 60 arranques, ninguno; sin demostración |
| coeficientes en una región cerrada con soluciones aisladas | ningún parámetro continuo baja ρ; el dilatón tampoco (R9285) | una dirección plana: entonces ya no es aislado |

**El error.** Una masa de W pide clases que sumen 3 (mód 9) y h que sume 0; una de K, las dos sumas 0. En relations-7 se pedía «suma de clases 0 o 3» y h se sumaba sobre todas las clases. Contado a la vez:

| tipo | masas de W | campos sin masa (clase, h) | compañeros sin masa |
|---|---:|---|---|
| Q | 3 | 3 × (6, 0) | – |
| u | 2 | 3 × (6, +1) | – |
| d | 6 | 2 × (0, −1), 2 × (6, 0), 1 × (6, −1) | 2 × (0, 0) |
| L, H_d | 4 | 2 × (0, 0), 1 × (6, 0), 2 × (6, +1) | (0, −1), (3, −1) |
| e | 9 | 3 × (6, −1), 1 × (0, −1) | (0, +1) |

Las parejas d tampoco reciben masa de K: ≈ 10⁻¹¹ GeV por mezcla. μ no cabe ni en W ni en K, y las tres d no comparten clase (R9281).

**Otros resultados con el criterio antiguo.** R9126: solo para decir que las masas de 36ABA3070535 «caben»; cae por sus ecuaciones. F73D172E8E3C y 0F40EF42D72E (filas de `relations7_hidden.json`, sin ID propio): **sin revisar**. R9130 no lo usa de verdad: todas las cargas están rotas y basta la clase.

**Declarado antes de resolver** (commit f571cd41), con α₃(M_Z) reservado:

| condición | resultado | ¿pasa? |
|---|---|---|
| ρ < 0,5 y residuo < 0,1 al añadir un grado | ρ ≥ 0,94; 0,22 a 0,69 | no |
| cambio de ln J por coeficientes < 5 | mediana 20 (5,9 a 75) | no |
| reparto entre ramas < 5 | 5,4 a 16,3 | no |

δα₃ ≈ −0,0019 δ ln J: 20 unidades son 0,04. **No hay predicción de α₃** (R9284).

**El dilema (R9285).** Con F y D aislados, los productos neutros son función de los coeficientes y de nada más: J queda fijo y ρ también. Con direcciones planas ρ baja (M15, ρ = 0,26) y J se suelta. Es lo visto en estos casos, no un teorema para todos: falta mirar una dirección plana con J constante.

**U(1) sobrante (R9286, R9287).** Al romper h con campos de clase 0, ν' = I₊ + I₋ − 1 ≥ 1. Si se rompe a ⟨φ⟩ ≪ M_s, J cambia en |φ|²/M_s² ≈ 10⁻⁴ a 10⁻²: esa regla sola no impide predecir J.

## 340. R9200 a R9213: N(E₆⁴) sin supersimetría, con el Modelo Estándar en el punto

Informe: `nosusy-e6.md`. Hipótesis: D = 4, giro (⅓,⅓,⅓) derecho, h de orden 2 con (−1)^F y cargas, punto E₆; cargas enteras de los estados **sin masa**; Y en los U(1).

| filtro | cuerdas |
|---|---:|
| lista completa, salvo simetría (R9200) | 29 130 |
| con SU(3) × SU(2) × U(1) | 15 906 |
| índice 3 en (3,2) | 11 137 |
| tres familias exactas, cargas enteras, k_Y ≤ 17/3, sin taquión (R9205) | 3343 |
| sin materia extra protegida por las mitades | 339 |
| y con masas permitidas (R9207) | 211 |
| y con las tres fuerzas (R9209) | **0** |

- **k_Y (R9201 a R9203).** w² = 7/6 + k_Y/2, con w en el dual de las raíces de L. Si los estados sin masa llevan w a L₀₀ (la parte de L que V respeta), w² es par, k_Y ≡ 5/3 (mód 4), y 5/3 significa w² = 2: una raíz de gauge, SU(5). **Alcance del argumento, contado al integrar en las cuerdas con SU(3) × SU(2) × U(1):**

| lado izquierdo | cuerdas | demostrado | solo enumerado |
|---|---:|---:|---:|
| E₈ × E₈ × E₆ | 873 | 846 (96,9 %) | 27 |
| N(E₆⁴) menos A₂ | 15 906 | 15 426 (97,0 %) | 480 |

  La enumeración es exacta y completa en los dos: 5/3 no sale en ninguna. Con cargas fraccionarias emparejadas no se ha buscado.
- **Familias enteras (R9204).** Con Q, u, d, L, e y Green–Schwarz a nivel 1, determinante (3k_Y − 17)/4: n familias, con n libre. El tres no sale de aquí.
- **Mitades (R9206).** Todo escalar sin masa es par bajo el Z₂ dual de h: las dos mitades no forman masas entre sí.
- **Fuerzas (R9208).** Parejas Q necesarias, en pasos de ¼: 2 (k_Y = 3), 2,25 (17/3), 2,75 (29/3). *Repetido a mano al integrar:* 1,8, 2,1 y 2,7. La lista tiene 0, 1, 3 o 4, y las de 3 o 4 dejan siempre algo prohibido. La mejor falla por 4,35 en 1/α.
- **Vacío (R9210, R9212, R9213).** En el origen, al menos 102 multipletes de más sin masa. En la cuerda (0, 17, 47, 9, 20), 35 de 35 escalares negativos y pendiente −55 en una dirección con color.
- **R9088 confirmado** por un segundo programa de la misma línea (R9211).

## 341. R9100 a R9107: M15, el choque venía de una masa que es cero

Informe: `m15-balance.md`. **Solo tamaños:** F = 0 sin resolver, ningún vacío. Corrige R8886 y R8887 (sección 327).

- **El cero (R9100).** 13·13·(80·87)² y sus dos variantes, en la masa de la pareja W: 400 de 400 órdenes sin ninguna pieza. De ahí salía «las fuerzas necesitan 80·87».
- **El punto (R9102, R9107).** 80 ≈ 2·2·13·37·48.1²·86·110 / 68 equilibra a la vez F(117.0) (contra 68·80) y F(88.0) (por 69·87, contra 80·87). Queda un factor 4 para cuatro coeficientes; antes, 67. Los dos productos son de grado 9 y 11 y no están calculados.

| condiciones | violación |
|---|---:|
| fuerzas, D y las 28 F | 0,0 |
| y el protón (R9103) | 0,43: 1/α falla 0,74, admitido 0,5 |
| lo mismo, con productos de cualquier grado y sin mover el punto (R9104) | 4,54 |

- **Reservados (R9105):** 2 de 8 dentro de un factor 3, sin valor de señal.
- **La prueba barata (R9106).** Si un orden de los campos no deja ninguna pieza, el coeficiente es cero: segundos. Vale con dos campos twist como mucho. Hay que pasarla por F **y por las masas** antes de buscar.

| clase | estado | motivo |
|---|---|---|
| contenido 56 con {2d, e} y un U(1) | descartado como Modelo Estándar | sección 339 |
| «un vacío aislado predice J» | apartado | sin control de la serie |
| dirección plana con J constante | abierto | en marcha |
| giro derecho de orden 3 sobre N(E₆⁴), cargas enteras | descartado para el Modelo Estándar | fuerzas contra mitades |
| lo mismo sobre E₈ × E₈ × E₆ | descartado, sin cambios | R9088, R9211 |
| M15 | abierto, como laboratorio | protón por poco; no estable en grado |

**Vacíos buenos: ninguno.**

## 342. R9260 a R9273: D = 8 de orden 3 también cae, y la media vuelta entra en el examen

Informe: `origin-19.md`; contraste de Astra en `notes/astra-twisted-curvature.md` (R2421, R2422). Todo «fijado» es salvo el dilatón. Corrige la sección 335.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| un plano derecho, grupo sin (−1)^F salvo en los elementos que lo giran | energía a un lazo constante en todo escalar neutro **no girado** (R9260, R9393) | demostración; falla en todo orden par (R9261) |
| orden impar > 3, madre de Narain | taquión siempre (R9262) | recuento exacto; orden 15 por programa lineal, 0 de 20 tipos |
| D = 8, orden 3 | los 243 escalares girados comparten masa² (R9263), **negativa junto a SU(3)⁹** (R9265) | 60 puntos en tres familias de direcciones |
| D = 8, media vuelta | dos cuerdas sin taquión que violan C (R9267); ninguna es un vacío (R9268, R9269) | 7872 pares de líneas de Wilson |

- **Correcciones.** (9, 9): +78,6 y no +84,0 (R9264); la cola cae como 1/τ₂². R9244 sustituido. En R9248 la comparación se mantiene y cambia la razón: D = 8 no solo es plana.
- **El coeficiente junto a SU(3)⁹ no se registra.** El informe da −121 t². Astra, con el mismo núcleo y la misma hipótesis de masa común: −120,5 y −120,0 hasta altura 2,4, −128,5 hasta 3,2, y entre −134 y −139 al prolongar. La cola parece caer como 1/y. **Signo, sí; cifra, no.** Tampoco ha revisado el +78,6. *Actualizado (integración 43): −134,6 hasta altura 5 y −138 estimado en total, sin cota de la cola (R2423, R2424).*
- **Energías.** Sus sumas en D = 4 antes de normalizar (R2420): 1005, −131,83 + 190,62 − 49,01 = +9,78; 1114, +46,14 + 96,09 − 104,58 = +37,65. La energía de la 1005 y la 1114 es negativa y la de D = 8, positiva. El reparto no dice nada de mínimos.
- **D = 4 es especial, no genérico:** 2 de 15 (R9272).

## 343. R9380 a R9395: la media vuelta de D = 8 es un solo espacio, y cae donde se ha mirado

Informe: `origin-20.md`. Hipótesis: h de orden 2, rango 18, nada girado por la izquierda.

**Un espacio (R9380 a R9382).** Sin taquión, el retículo impar es ℤ² ⊕ K, K = ℤ^(16,2), y la media vuelta es −1 en K: 2 × 16 = 32 direcciones, todas planas a nivel árbol. Sin taquión ⇔ w_R² ≥ 1 en los vectores de norma 1 y en los nulos. Viola C ⇔ un vector característico es suma de raíces izquierdas módulo 2K; mínimo 3 o 7.

| pregunta | respuesta |
|---|---|
| ¿violar C obliga a escalares de h sin masa? | no (R9383): w_R² hasta 1,0787 |
| ¿los descensos acaban siempre ahí? | 15 de 15, sin demostración (R9385) |
| ¿y ahí hay cúbico? | sí, si w_L ≠ 0 (R9384) |
| ¿cae siempre? | la suma de las 32 masas² sale negativa en 40 subidas y 34 recorridos; máximo hallado −863 (R9386, *numerical*, **no es una cota**) |

*Visto al integrar:* la cuerda A ya está en ese valor: −873, −839, −863 y −878 con cortes 5, 5,5, 6 y 6,5. El error del corte allí es de 20 a 40, no del 2 %. Lejos de cero igualmente.

**Pares (R9388 a R9390).** 1/4 y 1/6 de un toro: 10 862 desplazamientos, siempre taquión. Sin toro: abierto. Hay sitio con w_R² > 1 solo para k = 1, 2, 4 y 8 vectores unidad izquierdos; k = 0 sin hacer.

**Por qué pasan 1005 y 1114 (R9391).** w_R² ≥ 4/3, y el giro derecho de 1/3 quita los factores de masa² negativa. Masas recalculadas: +41,9 y +62,5 (antes +40,6 y +62,4, error 1,2). La media vuelta no quita ninguno: (−1)(−1) = 1.

**Selección (R9395, sustituye a R9273 y amplía R9248).** Condicionada, no ley. Falsadores abiertos: 1/4 y 1/6 sin toro, otros órdenes pares, **medias vueltas compensadas por la izquierda de órdenes 8 a 24** (R9043; no están en el espacio de R9380, visto al integrar), dos lazos. D = 6 queda fuera por C (R9392), no porque caiga: C2 no está estudiada allí.

## 344. R9300 a R9308, R9360 a R9374 y R9400 a R9411: las familias como copias de los planos

Informes: `planes-charm.md`, `planes-fraction.md`, `copies-masses.md`. L = k_Y/2 + 7/6; t es la clase de W y μ la de H_uH_d.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| tres Q de los planos, un par de Higgs, μ prohibido por la clase de W | una familia sin mezcla a todo orden (R9300); falsado por V_us = 0,22 | la media vuelta de los tres planos: da un número par de tríos (R9301, amplía R8563) |
| lo mismo con simetría ordinaria | (3L − 6 + p) D² μ = 0 mód N (R9360); con cargas enteras o confinadas, μ permitido (R9365) | D par, tres líneas y cargas fraccionarias sin confinar: abierto, sin ejemplo |
| copias por simetría exacta | 3 masas iguales, o m₁, m₂, m₂, o sin mezcla (R9400, Koide) | demostración |
| n familias, una clase por tipo | (1 + n(L − 2)) μ = (3L − 2) t (R9407); con 5/3, n desaparece | demostración |

**Teorema (R9374, *symbolic*, sin revisar).** Incompatibles a la vez: (1) Z₃ simétrico en E₈ × E₈, supersimetría, nivel 1; (2) las tres Q netas son las tres copias de los planos; (3) todas las masas y mezclas distintas de cero y el resto emparejado; (4) una simetría exacta de orden 2ᵃ3ᵇ prohíbe la masa del Higgs; (5) un solo par ligero; (6) sin partículas aisladas de carga fraccionaria. Usa R9300, R9301, R9302 y R9365.

- **Se suelta (2):** 2 + 1 encaja con los datos y no explica el tres (R9407).
- **Se suelta (5):** 45 repartos con μ prohibido y V_us permitido (R9366); QLd siempre permitido (R9367). En las 31 cuerdas solo hay D = 0 con las tres Q en tres clases (R9370), y esos ceros dan χ² ≥ 92 (R9371).
- **Se suelta (6):** orden 2, solución única, u y H_u impares (R9364); 1110 de 1232 terceras líneas **sin decidir** (R9373).
- **Se suelta (1):** con cargas enteras y orden 2ᵃ3ᵇ, la media vuelta **derecha** de los tres planos tiene que ser simetría exacta (R9405), y eso pide actuar distinto a izquierda y derecha. Ejemplo parcial en N(E₆⁴) (R9406): tres Q netas de los planos, solo color, con bosones (3, 1) de más en los 212 casos.
- **27 modelos guardados:** ningún cero exacto; el Higgs de la 213 pesa a orden 8 (R9305). Una tercera línea abre charm y mezclas a orden 4, con el Higgs ajustado y sin fuerzas (R9307).
- **R9308** demuestra R9183. **R9301** vale con cualquier número de líneas.
- **Tres puntos de un plano:** la protección cabe si conmuta con el grupo de familias; con Majorana, orden 4, materia 1, Higgs 0, W 2 (R9402). En 407·707, m_c = m_t y m_s = m_b salvo ε⁷ (R9410); en 1471·1204 el top pide 14 vevs (R9411). Las demás, sin mirar.

*Corregido al integrar:* en R9361 son cuatro, no cinco, las entradas con cargas fraccionarias que no protegen nada (149/39, 127/33, 293/75, 277/87).

| clase | estado | motivo |
|---|---|---|
| D = 8: orden 3 / impares > 3 / media vuelta sin girar la izquierda / 1/4 y 1/6 de un toro | descartado | cae / taquión / cae (numérico) / taquión |
| D = 8: pares sin toro; compensadas de órdenes 8 a 24 | abierto | falsadores |
| 1005 y 1114 | vivo, como laboratorio | pasan las dos condiciones |
| «un lazo fija todo salvo el dilatón» ⇒ D = 4 | candidato, condicionado | R9395 |
| Q de los planos, un par, cargas enteras o confinadas | descartado | R9374 |
| lo mismo con cargas fraccionarias y tres líneas / dos pares de Higgs / cuerda asimétrica | abierto | sin ejemplo / sin ejemplo / solo color |
| 407·707 y 1471·1204 | apartado | charm y top iguales / top demasiado ligero |
| 2 + 1 como origen del tres | descartado | R9407 |

## 345. R9420 a R9434: la media vuelta de D = 8 cae por una cota

Informe: `origin-21.md`. Todo «fijado» es salvo el dilatón. Un lazo. Continúa la sección 343.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| cuerda heterótica sin taquión, D > 2 | Σ masa² = c·V − integral explícita, c = 2D − (n_L − 2)(n_R − 2) (R9420) | seis casos en D = 8, 6 y 4 (R9421) |
| lo mismo | **ningún signo universal** (R9422, *heuristic*) | círculo grande: suma positiva en cualquier D; no corrido |
| D = 8, media vuelta sin giro izquierdo, sin taquión, viola C | algún escalar con masa² ≤ −6,88 (3 raíces, R9423) o ≤ −8,20 (7 raíces, R9424) | la cota cubre todos los puntos |
| D = 6, sin pedir C | ni obstrucción ni ejemplo (R9433, *heuristic*) | un ejemplo dejaría la selección en manos de C, que es un dato |

- **La cota.** Programa lineal dual sobre los conteos no negativos que cumplen las ecuaciones modulares; un retículo real es un caso particular. Corregida por la malla y la cola. **Certificado numérico en doble precisión, no demostración formal:** falta aritmética de intervalos. La clase de 7 raíces necesita u_R² ≥ 1/4 en los vectores nulos de clase 4 (R9425); sin eso sale +17 y no decide. Control con retículos reales: −70,4 frente a −70,0.
- **Orden de h libre** (R9426): un desplazamiento puro de cualquier orden con (−1)^F da otra vez un retículo impar unimodular.
- **No cubierto (R9427): las medias vueltas compensadas de órdenes 8 a 24.** Tampoco las que conservan C, donde la cota solo da ≤ +764 y sigue R9386.
- **1/4 y 1/6 sin toro.** Las ecuaciones modulares no los excluyen (R9428). Con k₁ ≥ 3, siempre taquión en g² (R9429). Construidas 20 clases de 1/4 con k ≤ 8: en 11 hay 462 desplazamientos limpios en g, g³ y h, y en los 462 el taquión está en g² (R9430). Nueve clases de 1/6: 22 estados o más (R9431). **Ninguna de las dos listas es exhaustiva.**
- **Tres planos (R9432).** Energía derecha mínima de un sector girado: −(1 − S)/2. Con tres planos S llega a 1 sin medias vueltas (1/3 + 1/3 + 1/3), y no hay taquión girado haga lo que haga la izquierda. Suficiente, no necesario.

**Selección (R9434, sustituye a R9395).** Condicionada, no ley. Falsadores: compensadas de órdenes 8 a 24, 1/4 y 1/6 sin toro, otros pares, dos lazos, y D = 6 si se quita C. La hipótesis más débil es que baste un lazo.

## 346. R9440 a R9452: tres copias de Q en los planos con el grupo del Modelo Estándar

Informe: `asym-planes.md`. Supersimetría, giro derecho (1, 1, 1)/3 en el punto E₆, izquierda sin girar. Copias por el índice de plano.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| color y SU(2) débil simples, orden 3 | solo sirven componentes A_n, n ≥ 4, con **exactamente tres Q**; D₅ da seis; D₄, D₆ a D₉ y E₆ a E₈, ninguna (R9440) | todas las etiquetas de Kac |
| tres familias exactas (filtro) | k_Y = 17/3 u 11/3 con cargas enteras (R9442); 5/3 con mitades, un solo caso confinable (R9443) | hasta k_Y = 17/3; tercios sin mirar |
| Q, u y H_u de los planos | acoplo ε_ijk: masas (0, m, m), **m_c = m_t** (R9446, como R7966) | tensor único |
| media vuelta exacta | puntos 2 + 1 (R9448); u, d, e sin exactamente una clase fija (R9449) | 270 cuerdas |

El color dentro de un grupo mayor de R9406 era cosa de las componentes E₆ (R9441).

**Dos esqueletos. Son soluciones de D = 0, no vacíos: F = 0 sin resolver, ningún coeficiente calculado.**

| | M20 = A₅⁴D₄ b 14 (R9452) | M21 = A₅⁴D₄ a 16 (R9444) |
|---|---|---|
| k_Y | 8/3 | 5/3 |
| estados encendidos, direcciones rotas | 38, 15 | 35, 12 |
| queda | SM × SU(2)³ oculto × paridad | lo mismo con SU(2)² × SU(4) y un U(1)_χ de SO(10) (R9445) |
| Q u H_u / e L H_d / Q d H_d | 0 / 0 / 1 vevs | 0 / 1 / 4 |
| μ | 2 vevs | 2 vevs |
| udd, QdL, LLe, LH_u | prohibidos a todo orden | igual |
| QQQL, uude | 6, 6 | 9, 5 |

*Visto al integrar* (`asym_planes_hidden_d.py`). El informe resuelve D = 0 en las 22 direcciones conmutantes. Con todos los generadores ocultos: basta repartir entre las tres copias los estados que difieren en una raíz. Sale con los 38 de M20 y con 31 de los 35 de M21, mismo rango y mismas masas. En M20 pesan también los 14 + 14 y los 4 dobletes de carga ±1/2. La paridad es un elemento de gauge, así que la prohibición es exacta a todo orden; anomalías de color y débil pares (6 y 6; 12 y 6).

- **Reservados** (escritos antes, commit c6db53de): top cúbico, sí; m_c/m_t = 1, **no**; protón, sí en cargas; las fuerzas de M21 no se juntan a un lazo con acoplo débil. M20 se eligió después de escribir la lista.
- **Tensión (R9451, observada).** 16 cuerdas con paridad y masas; con k_Y ≤ 8/3 el top hallado es siempre solo de planos. Búsqueda con límite de tiempo.
- **Segunda solución de M21 (R9447):** otro Z₂ prohíbe QQQL y uude, pero deja una d ligera que desintegra el protón por intercambio.
- **Un solo Higgs:** solo la c 36 pasa con media vuelta, k_Y = 17/3, y en sus 768 soluciones sobran pares (R9450).
- **Con 1005 y 1114:** misma causa, redes distintas. En E₈ no caben tres Q con color simple a orden 3. La condición de origin-20 no está calculada en las 276.

## 347. R9340 a R9350 y R9460 a R9470: siete cuerdas sin supersimetría, de la puerta abierta a la caída

Informes: `nosusy-confine.md`, `nosusy-fall.md`. N(E₆⁴), giro derecho de orden 3, h de orden 2 con solo cargas. Continúa la sección 340.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| toda carga fraccionaria atada a un H oculto que confina | k_Y = k′ − 2z² (R9340); 5/3 con H simple pide SU(8), SU(9) o SO(16), o mayores (R9341) | demostración |
| la lista de 29 130 | 11 137, 5503, 4325, 3090, 2850, 263, 13 y **7** (R9345, R9346) | lista completa; el último filtro, añadido después |
| una línea derecha, o dos que se cortan, con D = 0 | plana a todo orden a nivel árbol (R9462, R9463) | demostración |
| las siete | **todas caen** (R9465, R9470) | miradas las siete |

- **R9209 cambia de alcance (R9350):** su cero es de las cargas enteras.
- **«Las fuerzas se juntan»:** de 20 a 65 masas libres contra dos condiciones; nada reproducido (R9461).
- **k_Y = 5/3:** 52 cuerdas con tres familias; las dos que pasan las mitades fallan las fuerzas por 6,6 (R9343, R9348). Las siete tienen 2, 13/6, 3, 11/3 y 14/3.
- **Energía exacta a lo largo de una línea (R9464):** V(t) = V(0) + [P(t) − P(0)]/3, con P la madre dividida por h.
- **Pendientes** en g²M_s²/(96π²): −11,25 (cuatro), −0,52 (dos), −26,2 ± 1,4 (la séptima, por color). En cuatro la dirección es neutra y el contenido llega intacto al muro (R9467).
- **12 descensos de 12 acaban en un taquión de h** a distancia 0,23–0,35 (R9466, *numerical*): seis por madre, no uno por cuerda. No prueba que no haya un mínimo en otro sitio.
- **Decide h (R9468).** De nueve tipos, los factores A₅ son siempre negativos; solo (–, –, D₅; 1 1) y (D₅, D₅, D₅; 1 1) no tienen ninguna pendiente negativa en la clase sin girar. Condición necesaria, no suficiente.
- **Abierto (R9469):** direcciones con las cuatro clases a la vez.

La lista de reservados de nosusy-fall no se escribió antes de calcular: no cuenta como prueba ciega.

## 348. R9320 a R9331: cuándo quedaría fijo J

Informe: `relations-9.md`. Continúa las secciones 337 y 339.

**La condición (R9320 a R9324, *symbolic*).** Si los productos neutros tienden a cero con D = 0, el vacío tiende a un punto p sin ninguno, y en p cada F es un polinomio finito. J queda fijo y bajo control si p está aislado y todas las parejas de J pesan en él. La U(1) anómala no lo impide. En una familia continua de puntos p, la parte holomorfa de J es constante o alguna pareja se queda sin masa.

*Corregido (sección 353): son 6, 8 y 7; la cuenta de abajo no tenía las identidades de la simetría oculta.*

| contenido | ligeros | direcciones libres del mejor punto |
|---|---|---|
| 1968DD53FF16 | {2d, e} | 2 |
| 895B777C7EE3 | {2d, e} | 5 |
| M5 | {Q, d, L} | 7 |

Por cargas y con coeficientes independientes (R9325, R9331). Ningún punto aislado hallado: **búsqueda heurística sin éxito, no imposibilidad**. Sin resolver F = D = 0 con números, sin Yukawas, protón ni fuerzas. En el contenido 2 los ceros calculados destruyeron el único punto con todas las masas (R9329).

**Repaso por clase y carga (R9327).** Vacíos guardados con parejas sin masa posible: F73D172E8E3C (2 e), 0F40EF42D72E (d, L), 3F54F075AE7B (3 d, 3 L, e), 36ABA3070535 (2 L, 2 e); también los de 55, 847A0ABC2637 y M4. Solo pasa FC476E787E1E. Corrige R9126 y la tabla de §3.3 de relations-7; R9130 no cambia. **Cae el vacío guardado, no el contenido.**

**Alcances.** R9127: pide todos los campos neutros encendidos. R9285: vale donde hay productos neutros; sin ellos ρ = 0.

*Visto al integrar:* los contenidos 2 y 72, «abiertos» para J, ya estaban descartados por las fuerzas (fallan 2,7, límite 0,5). Siguen así.

| clase | estado | motivo |
|---|---|---|
| D = 8, media vuelta que viola C, sin giro izquierdo | descartado | cota R9423, R9424 |
| D = 8 compensadas de órdenes 8 a 24; 1/4 y 1/6 sin toro; D = 6 | abierto | sin cubrir / listas parciales / sin ejemplo |
| «la suma de masas² elige la dimensión» | descartado | R9422 |
| tres Q de los planos, sin giro izquierdo | vivo | R9440, R9442 |
| M20 y M21 | candidato, como esqueleto | m_c = m_t, μ sin proteger, F = 0 pendiente |
| A₅⁴D₄ a 23 y a 17 | abierto | top no solo de planos, k_Y = 11/3 |
| A₅⁴D₄ c 36 | en reserva | protege un Higgs, sobran pares |
| las siete cuerdas de R9346 | descartado | R9465 |
| orden 3 sobre E₆⁴ con cargas confinadas | en reserva | quedan dos tipos de h |
| 1968DD53FF16, 895B777C7EE3, M5 | abierto | direcciones libres |
| los cuatro vacíos guardados de R9327 | descartado | exóticos sin masa |

**Vacíos buenos: ninguno.**

## 349. R9520 a R9533: la condición de un lazo no obliga al tercio de vuelta ni a tres

Informe: `origin-22.md`. Continúa las secciones 343 y 345. Un lazo; «fijado» es salvo el dilatón.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| D = 4, sin taquión, viola C, todo fijado | **no** se deduce (⅓, ⅓, ⅓), ni tres copias (R9531) | **encontrado**: media vuelta sobre A₇²D₅² (R9524), cuatro familias de SU(5) (R9525) |
| viola C | algún elemento gira cada plano derecho (R9521) | demostración |
| S ≥ 1 en toda potencia que mueva los tres planos | quedan (⅓,⅓,⅓), (½,½,½) y (¼,¼,½) (R9522) | 2024 giros; suficiente, no necesario |
| tres planos con el mismo ángulo | 3 copias sin girar, o 4 con la media vuelta (R9523) | demostración |
| giro y punto derecho | copias giradas √(det(1 − g)/det): 3 en E₆, 1 en A₂³; 4, 2, 1 en D₆, D₄A₁², A₁⁶ (R9528) | comprobado en cuatro puntos |

- **La cuerda (R9524).** Punto D₆, giro de orden 4 con h = g². SU(6)² × SU(5)² × U(1)⁴, 736 fermiones quirales, 240 escalares, todos cargados, con +25,9 y +101,9. V = +0,066 M_s⁴: **el dilatón rueda, no es un vacío.** Cuatro familias: 4 × 10 sin girar, 24 × 5̄ girados, 20 × 5 en h.
- *Visto al integrar:* los 240 están en el sector h y h³ = h ≠ 1, así que no hay cúbicos (regla de R9060). Es la diferencia con la cuerda B de D = 8. El cuártico no está mirado.
- **Muestra (R9526), semilla fija:** 206 espectros, 185 quirales; en 22 sube todo, en 163 cae algo. *Corregido:* los escalares neutros faltan en los 185 quirales, no en los 206.
- **Tres familias con la media vuelta (R9530):** punto A₁⁶, red A₁₁D₇E₆. **Solo el espectro;** las masas de sus 380 escalares no están calculadas.
- **1005 y 1114 (R9529):** toda su materia quiral viene en tres copias, con dos orígenes: tres planos iguales, y √(27/3) puntos. Una copia no es una familia del Modelo Estándar.
- **R9423 y R9424 pasan la revisión (R9520):** mismas cotas; fuera de la malla la desigualdad falla 1,1·10⁻⁵ como mucho. Certificado numérico, no demostración.
- **D = 6 (R9532):** unas 34 candidatas en una muestra corta, con 512 o más escalares girados de masa sin calcular. *Calculadas en la sección 358: ninguna queda fijada.*
- **Dilatón (R9533, *heuristic*):** masas² y caída del dilatón van con la misma potencia de g.

**Selección de D = 4 (R9434): igual**, condicional. Gana un ejemplo. Lo que cae es que la dimensión y el tres salgan de una sola exigencia. *Con esta media vuelta nada puede encenderse ni ganar masa (sección 352): es un ejemplo de «todo fijado», no un candidato.*

## 350. R9480 a R9493: primero la estabilidad, después el contenido

Informe: `nosusy-htypes.md`. N(E₆⁴) − A₂, giro derecho de orden 3, h de orden 2 con solo cargas. Continúa la sección 347. «Estable» es siempre a un lazo, dilatón aparte.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| la clase de arriba | pendiente lineal en seis recuentos de vectores (R9481); masa de cada escalar, en 25 (R9484) | 117 212 madres; ocho masas integradas aparte, diferencia < 0,2 |
| un A₅ ⊂ E₆ que pueda encenderse | siempre cae, ≤ −0,522 (R9482) | 40 783 casos |
| grupo del Modelo Estándar | 14 939 → 3187 (una clase) → 950 (hasta tres) → 540 (las cuatro) (R9486) | lista completa |
| lo mismo, sin elegir nada | M22 y M23: tres familias y toda masa² positiva (R9487) | cuatro masas integradas aparte |
| masas permitidas, nada protegido, H que confina y estabilidad | **ninguna** (R9489) | lista completa |

- **La regla (R9482).** Saldo sin masa de un factor G′ ⊂ G: 2h(G′) − h(G) menos los fermiones del sector h, con h el número de Coxeter dual. SU(6) ⊂ E₆: 2·6 − 12 = 0, y todo lo demás resta. SO(10) ⊂ E₆: 2·8 − 12 = +4, hasta +41,5. *Signos simbólicos; coeficientes ajustados (55 casos, 5·10⁻¹²).*
- **Tipos sin factor negativo (R9483):** dos en E₆⁴, uno en E₈ × E₈ × E₆ (el de 1005), tres en A₂¹².
- **Tres clases también son planas (R9485).** Con cuatro, las letras permiten W = a b c x: dos cuerdas quedan sin decidir, (1,124,137,3,18) y (9,11,89,4,17).

| | M22 = (3,23,23,3,3) | M23 = (23,23,23,3,18) |
|---|---|---|
| grupo | SU(2)⁶ SU(3)² SO(10) U(1)⁷ | SU(2)⁸ SU(3)³ U(1)⁸ |
| escalares, masas² | 120; 16,7 y 28,1 | 90; 14,8 y 31,9 |
| encendidos; V | 0; +0,0015 M_s⁴ | igual |
| k_Y con H | 19/6, SO(10) | 8/3, SU(2)³; 14/3, SU(2) |
| falla | masa de d prohibida; 7 U(1) de más; más de 200 estados cargados sin masa | lo mismo, 8 U(1) |

- **Las 211 de cargas enteras caen todas** (R9490, sustituye a la estimación R9212): 206 en una clase, 5 en dos.
- **Por qué chocan (R9491, estadístico):** las 211 tienen de media 5,9 factores que pueden encenderse y el 58 % es negativo; en la lista (14 935 cuerdas con pendientes calculables), 3,69 y el 48 %. Las ternas que cierran son las que dan masas, y cada una puede bajar.
- **(9,13,105,1,22) (R9492):** contenido completo y estable, pero su SU(2) no confina y el vacío rompe color y fuerza débil. Apartada.
- **1005 y 1114 (R9493):** +41,94 y +62,48.
- **Evidencia.** Los recuentos, los factores activos y V salían de guiones de un solo uso; se han rehecho con `nosusy_htypes_tally.py`. Siguen siéndolo las seis masas del ajuste y la lista de campos encendidos de la última cuerda. D = 0 se impone sobre las cargas; no afecta a M22 ni a M23. 950 y 540 llevan un margen de unas 50 cuerdas.

*En M22 y M23 ningún fermión sin masa puede ganarla en teoría de perturbaciones (R9585, sección 352).* Por eso están en reserva.

## 351. R9540 a R9556: tres copias de Q en los planos, reglas exactas y una sola cuerda abierta

Informe: `asym-planes-2.md`. Continúa la sección 346. Supersimétrico, orden árbol, primeros órdenes.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| giro (1,1,1)/3 en E₆, izquierda quieta | n₀ = n₁ = n₂ = m mód 3 (R9541); **un tensor** con tres y con cuatro campos (R9542), coeficiente de cuatro nunca cero (R9543) | hay exactamente un invariante |
| Q, u y H_u de los planos | **m_c = m_t para toda dirección** (R9545) | demostración |
| un vev para arriba y para abajo | V_cb ≈ 2·10⁻⁴, medido 0,04 (R9547) | máximo hallado 1,9·10⁻⁴ |
| simetría exacta sin media vuelta | no protege un solo par de Higgs (R9549) | cuenta módulo 3, sin anomalías |
| cargas enteras o confinables | siempre una terna de planos con ε (R9550) | 222 hipercargas |
| D = 0 | 129 soluciones: 25 pasan quarks, 18 fuerzas, **solo c 45** las dos (R9552) | las 129 |

- **M20 y M21**, rehechas con otro programa (R9540): mismo espectro; paridad exacta. Caen por R9545 y por las fuerzas; en M20 sale además m_μ = m_τ.
- **a 23** solo tiene d de los planos: cae (R9553). **a 17** pasa los quarks por cargas y falla las fuerzas: apartada.
- **M25 = A₅⁴D₄ c 45, k_Y = 11/3: pasa solo cuentas.** En 35 de 36 vacíos limpios queda un par de Higgs hasta seis vevs, con charm del orden del top (R9555). Con H_u solo de los puntos y top separado, dos o tres pares (R9556): 72 de 104 casos sin solución, 32 así. *Numérico, no teorema.* *Corregido (sección 357): vale solo con cada vev en una copia; hay vacíos con un par y top separado.*
- **F = 0 (R9554)** término a término hasta cuatro campos; D = 0 en las direcciones que conmutan.
- «Ajusta» en R9548 es permitido, no predicho: de 12 a 16 números para 5 o 6 datos.
- *Corregido con los datos guardados:* 25 y no 23 (R9552); 180 y no 182 (R9551).

**Programa corregido.** `origin19_road.modulus` invertía mal el cociente de funciones theta cuando es pequeño (R2424, de Astra): residuo relativo de orden uno con el absoluto por debajo del control. Ahora invierte el nomo para |s| < 0,02 y el control es relativo. Lo usaban R9263, R9265, R9266 y R9393, y R9264 como contraste. Repetidas con capas hasta 12 en vez de 5: 78,51 → 78,58; 224,74 → 224,71; −0,42 → −0,37 (t = 0,05); −5,760 → −5,748 (t = 0,3); 15,81 → 15,82 (t = 0,8). Ningún signo cambia. En SU(3)⁹ sale −0,12 → −0,04 y el valor exacto es 0: a t pequeño el error es del tamaño del resultado. La cifra −121 t² no se cita: Astra llega a −134,6 hasta altura 5 y estima −138 (R2423).

| clase | estado | motivo |
|---|---|---|
| «la condición obliga al tercio de vuelta y a tres» | descartado | R9531 |
| media vuelta en D₆ | resultado | ejemplo de todo fijado, cuatro familias; no candidato |
| media vuelta en A₁⁶; giro (¼,¼,½); D = 6 | abierto | masas sin calcular / sin construir / candidatas |
| M22 y M23 | en reserva | estables a un lazo; materia extra sin masa |
| contenido completo con masas por escalares planos | descartado | R9489 |
| (1,124,137,3,18) y (9,11,89,4,17) | abierto | depende de W = a b c x |
| M20, M21, a 23 | descartado | dos masas iguales y fuerzas |
| a 17 | apartado | fuerzas |
| M25 | abierto | pasa solo cuentas |

**Vacíos buenos: ninguno.**

## 352. R9580 a R9592: con la media vuelta nada puede encenderse; la condición correcta de estabilidad

Informe: `nosusy-half.md`. Continúa las secciones 349 y 350. Un lazo, dilatón suelto, teoría de perturbaciones. Masas² en g²M_s²/(96π²).

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| V = Σ mᵢ²tᵢ + D²/2, tᵢ ≥ 0 | hay suelo ⇔ toda dirección con D = 0 tiene pendiente ≥ 0 ⇔ existe ξ con mᵢ² + ξ·wᵢ ≥ 0 (R9580) | dualidad lineal |
| D = 4, giro derecho (½,½,½), sin giro izquierdo | todo escalar sin masa es J × ψ, con ψ fermión libre **real**: exactamente marginal él solo (R9581) | 164 456 estados en 260 espectros, ninguno (R9582) |
| lo mismo, y nada cae | ningún vev, ni Higgs ni rotura de U(1) salvo la anómala (R9583) | demostración |
| lo mismo | ningún fermión sin masa la gana (R9584, *numerical*) | tres puntos y 260 espectros |
| lo mismo, tres familias | punto A₁⁶ y neto girado ≡ 3 (mód 4) en cada especie (R9586) | puntos posibles: D₆, D₄A₁², A₁⁶ |

- **Por qué.** La media vuelta lleva k a −k y 2k está en el retículo derecho. Los estados que quedan traen siempre ±k juntos, y D² no los frena. Con orden 3, −k no está en la misma órbita: D² frena.
- **Cuerda 41 de A₁⁶ (R9591):** SU(3)² SU(2)⁶ U(1)¹², k_Y = 29/3, cargas enteras, tres familias netas. 176 de 264 escalares negativos, hasta −52,9; Yukawas de quarks prohibidos. *Las masas usan `origin23_torus.py` (integrado en la sección 358).*
- **Orden 3, las 193 (R9587):** color roto 110, electromagnetismo 74, solo neutros 7, nada 2, electrodébil correcto **0**. El mayor vev de cada una de las 191, entre 0,04 y 3,1 M_s (R9588). *Corregido (sección 363): faltaba √2; decía 0,03 y 2,2.*
- **Dobletes (R9589):** 2834 en 846 cuerdas, 770 negativos, mediana 29, mínimo 0,0104. *Corregido (sección 360): decía 2818, 768 y 0,03.* El Higgs medido pide 10⁻²⁷ (R9590, *heuristic*).
- **M22 y M23 (R9585):** ninguna materia extra puede ganar masa. Estrecha R9487 y R9488.
- **Cuártico nulo (R9592, *heuristic*):** en esta clase el acoplo cuártico de un doblete es cero en el árbol. Hallado después, no reservado.
- **Las 540 de R9486 ya usaban la condición correcta.** No se perdió ninguna cuerda.

**Para el origen (R9434).** «Todo fijado» y «hay masas» tiran en sentidos opuestos. La condición tiene que admitir campos frenados por D². La comparación de D = 4 con D = 8 no cambia.

**No cubre:** giros izquierdos, (¼,¼,½) (construido en la sección 355), Z₂ × Z₂, un mínimo a distancia de M_s, dinámica fuerte oculta.

## 353. R9500 a R9510: S no queda fijo en los puntos límite

Informe: `relations-10.md`. Corrige la sección 348. S = Σ w ln m es la parte pesada de J; las fuerzas solo piden S.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| raíces ocultas con la clase de W | identidades entre las F (R9500) | demostración |
| los mejores puntos de R9325 | 6, 8 y 7 direcciones libres, no 2, 5 y 7 (R9501) | segundo programa y rango numérico en 1968DD53FF16; cuenta en los otros |
| cúbicos y cuárticos calculados, grado 5 a 9 sorteado | el punto de 42 campos sobrevive (R9503); S de 7,5 a 26,4 (R9504) | S igual en puntos lejanos: no |
| conjunto de 36 campos | una dirección libre, el mínimo de su cámara; S sube de 3,0 a 3,6 (R9508) | siete soluciones con V < 10⁻⁵⁰ |
| 9 conjuntos con 0 libres por cuenta | sin solución encontrada (R9509) | ocho arranques; no es imposibilidad |

- **Coeficientes (R9502):** 271 cúbicos y 560 cuárticos; seis cuárticos nulos.
- **Cota (R9506):** I(y) = neutros con carga positiva − generadores rotos − F activas + identidades. Con I > 0 no hay punto aislado. No cierra la vía: hay cámaras con I < 0 (R9507; esos conjuntos no están guardados).
- **J completo no es finito** en el punto de 42 campos: det Y_d = 0 (R9505).
- **Segundo obstáculo (R9510):** los coeficientes no calculados mueven S entre 3 y 17 unidades. Los grados 7 a 9 pesan como el 5 y el 6.

**La vía de los puntos aislados pasa a reserva** hasta que se calculen los grados 5 a 9. Ningún valor de α₃.

## 354. R9640 a R9644: revisión de R2427 a R2433, D = 8

Informe: `review-astra.md`. Notas revisadas: `astra-chiral-gap.md` y `astra-double-cusp.md`.

| afirmación de Astra | revisión |
|---|---|
| nivel 1: N = 0 | se mantiene, también con SU(2)₁, SU(3)₁ o SU(2)₁⁴ ocultos |
| nivel 2: 139 divide N; coste 178 | se mantiene **sin compensación oculta**, que es su hipótesis escrita (R9640) |
| lo mismo con uno de esos grupos ocultos | N = 1 cabe; mínimo 116 con índices ≥ 3 (R9641) |
| nivel 3: testigo de 165 | es el mínimo, y se completa a enteros en los órdenes 0 a 2 (R9642) |
| lím y v(y) = −512/3 | pendiente igual en 1,2·10⁻¹⁴; siguiente término −154,90113927784/y (R9644) |

- **En D = 4 no hay hueco (R9643):** N = 1 pasa solo. La vía compara dimensiones y no da el tres.
- R9642 usa el criterio de Borcherds de memoria: referencia sin abrir.
- **Respuesta de Astra (R2434 a R2436, en `dev`):** con SU(2)₁⁴, dos testigos de 116 y uno de 805 con tres copias pasan el ajuste modular conjunto truncado. Si el índice sin masa solo tiene singletes ocultos, 9L = 10Q + 4U − 7D y los índices iguales son cero. Sin unitariedad ni confinamiento. *No revisado por nosotros.*
- No se aplica a M22 ni a M23, que son de D = 4.

| clase | estado | motivo |
|---|---|---|
| media vuelta de los tres planos, como nuestro universo | descartado | R9583, R9584 |
| la misma, como ejemplo de D = 4 | vivo | R9524 |
| cuerda 41 de A₁⁶ | descartado | R9591 |
| M22 y M23 | en reserva | R9585 |
| orden 3 con campos frenados por D² | abierto | R9587, R9588 |
| 1968DD53FF16 | abierto | una dirección libre, S no fijo |
| 895B777C7EE3 y M5, para J | en reserva | 8 y 7 direcciones |
| puntos límite aislados | en reserva | faltan los grados 5 a 9 |
| D = 8 con materia extra de una mano | abierto | R9641, R2434 a R2436 |

**Vacíos buenos: ninguno.**

## 355. R9600 a R9613: qué giros derechos dejan campos frenados, y el giro (¼,¼,½)

Informe: `nosusy-quarter.md`. Continúa las secciones 349 y 352. Sin supersimetría, dilatón suelto. Masas² en g²M_s²/(96π²).

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| sin giro izquierdo | cuártico de un escalar sin girar ∝ \|a\|⁴ − \|a·a\|²: cero si a es real (R9600) | demostración; revisa y generaliza R9581 |
| además S ≥ 1 | frenan solo (⅓,⅓,⅓) y (¼,¼,½) (R9601) | S < 1, giros izquierdos y Z₂ × Z₂: **sin mirar** |
| (¼,¼,½) | puntos D₆, D₄A₁², A₃²; hace falta h (R9603) | lista completa |
| lo mismo | el plano de ½ no da materia quiral; neto sin girar par (R9604) | demostración; 25 parejas |
| ningún escalar impar (creado por h) sin masa | V de árbol ≥ 0 (R9606) | demostración |

- **Espectros (R9605):** 222 quirales sin taquión ni neutros: 43 en D₆, 176 en D₄A₁², 3 en A₃². En D₆ todos los netos son 2.
- **D₆:** 40 con escalares impares caen al árbol, 25 por cúbicos y 15 por cuártico medio de −0,056 a −0,141 (R9607). Los 3 sin ellos caen a un lazo: −166,8, −148,5 y −70,7 (R9609).
- **A₃²:** A₇A₅A₃A₁, sin escalares impares y **sin masas calculadas**: sin decidir (R9608).
- **Tres Q (R9611):** 23 espectros, 25 parejas SU(3) × SU(2): 9 con 2 sin girar + 1 girada, 16 con las tres giradas. Los 23 tienen cúbicos: caen. En 2 de las 9 solo la girada tiene acoplo cúbico (R9613).
- **Sin nada encendido** ningún fermión gana masa en D₆ y D₄A₁² (R9602, *numerical*, bajado desde *symbolic*). En A₃² no está cubierto.
- **(⅓,⅓,⅓) cumple R9606 siempre.** *Visto al integrar:* con h_R = 1/2 y energía de punto cero 1/3 queda (r + v)² = 1/3, con solución única (⅓,⅓,⅓): todos los escalares girados sin masa tienen la misma paridad.

| | ½ ½ ½ | ⅓ ⅓ ⅓ | ¼ ¼ ½ |
|---|---|---|---|
| campos frenados | no | sí | sí |
| V de árbol ≥ 0 | sin cúbicos en 260 de 260; cuártico sin mirar | siempre | casi nunca |
| copias sin girar | 4 | 3 | 2 |

**Para el origen (*heuristic*).** Estabilidad y campos frenados señalan el tercio de vuelta entre los giros con S ≥ 1. **No deduce tres:** S ≥ 1 es suficiente y no necesario, (¼,¼,½) no está cerrado, D = 4 está impuesto y una copia no es una familia.

## 356. R9645 a R9654: J no se puede eliminar

Informe: `relations-11.md`. Continúa la sección 353. k_Y = 5/3, un axión universal, un lazo.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| masas pesadas libres | hay relación sin ellas ⇔ sus (k, l) están en una recta: solo d y L (R9645) | demostración |
| anomalías ocultas, gravitatoria, cúbicas, discretas | cada una trae su incógnita (R9646) | demostración |
| 205 contenidos | 197 sin relación; 8 con ella fallan ≥ 2,25 (R9647) | los 205 |
| W fijo, seis familias de M15 y 3992656066ED | ninguna combinación quieta (R9648) | seno mínimo 0,29; coeficientes en parte sorteados |

- **Prueba declarada antes (3699f80a), fallada:** ancho de α₃ en M15 menor de 0,05; sale de 0,09 a ≥ 0,5 (R9649).
- **Una Q ligera, sin u ni octeto pesados:** Σ ln(M_s/m_d) ≥ 24 a 27 (R9650). Solo d, L y e: m_S ≤ 2·10⁹ GeV en 11 contenidos (R9651); es el techo de R8743 con más margen. Solo d y L: m_S de 4·10⁸ a 1,1·10⁹ GeV, sin ejemplo (R9652).
- **Axión (R9653):** E − (8/3)N = 2 × (vueltas de la fase de J₁). El 8/3 es conocido (arXiv:2206.07053, 2410.03820).
- **Sin supersimetría** sobrevive la parte de fases (R9654, *heuristic*).

**Alcance estrechado al integrar.** Los contenidos traen un bosón de fuerza de más, que se come una pareja e. El informe lo pone en M_s sin decirlo. Un multiplete vectorial con masa cuenta −2 parejas e, (k, l) = (2, 0). Con él hacia 2·10¹² GeV los ocho contenidos cierran con fallo 0,00 (`relations11_vector.py`), el techo de m_S desaparece y el suelo de las d baja (18,5 a m_S = 10¹³ GeV). Los ocho quedan apartados. R9645 y R9646 no cambian.

*Corregido:* A2875013B181 es M17. Contenidos con igualdad posible de masas de Q, u, e, octeto y triplete: 50, BD376B8C326D, M18, M17 y M1. Sin simetría conocida que la dé.

## 357. R9620 a R9627: en M25 un Higgs y un top separado sí van juntos

Informe: `m25-paper.md`. Corrige la sección 351. Supersimétrico, orden árbol.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| M25, F con 3 y 4 campos, D = 0 completo | dos vacíos con un par ligero y H_u de los puntos (R9620, R9621) | es el contraejemplo de la disyuntiva de R9555 y R9556 |
| cada vev en una copia | 480 casos, ninguno (R9622) | programa entero, numérico |
| Q y u solo de los planos | [hX] = [P]: el H_u ligero lleva P del orden del top (R9623) | a 17 no cumple la hipótesis |
| M25, vevs pequeños | m_u = 0 y tan θ₂₃ = √(m_c/m_t) (R9624, R9625) | falla con vevs de 0,1 |

- **Vacíos:** ΣD²/2 = 10⁻¹⁶⁴ con 80 cifras; F = 0 por estructura. **Desde siete campos, abierto.** Queda SU(4)′ × U(1) en el primero y SU(4)′ en el segundo.
- **Fallos (R9626, R9627):** dos parejas d sin masa hasta cinco vevs, QdL y LLe con un vev, sin paridad de materia, top ≈ 0,002 × un coeficiente sin calcular (*heuristic*).
- **Reservados (c604d46c):** el vacío 1 falla dos. El vacío 2 es posterior y su nota llegó tarde a la rama: **no cuenta**.
- Sin calcular: κ (siete campos frente a cuatro y seis), quarks de abajo, leptones, fuerzas.

| clase | estado | motivo |
|---|---|---|
| (⅓,⅓,⅓) con campos frenados | vivo, como clase | R9601, R9606; ningún modelo bueno (R9587) |
| (¼,¼,½) en D₆ | apartado | netos pares; caen las 43 |
| (¼,¼,½) en D₄A₁² y A₃² | abierto | tres Q en espectros que caen; una sin decidir |
| «2 + 1 son los planos» | descartado | R9604 |
| relación sin J | en reserva | R9645 |
| los ocho contenidos de solo d y L | apartado | R9647; salida con un bosón ligero |
| Q ligera con solo d y L pesadas | abierto, sin ejemplo | R9652 |
| E/N = 8/3 como prueba de J fijo | abierto | R9653 |
| M15 | abierto | cumple R9650 |
| M25 | en reserva | R9626, R9627 |
| tres Q de los planos, cuerda asimétrica | abierto, sin candidato | R9552 |

**Vacíos buenos: ninguno.**

## 358. R9560 a R9569: segundo método, la cuerda de tres familias cae, D = 6

Informe: `origin-23.md`. Continúa la sección 349. Media vuelta de los planos derechos, un lazo, dilatón aparte. Masas² en g²M_s⁶/(96π²)/(2π)⁴.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| D = 4, punto D₆, A₇²D₅² | +25,945 y +101,942 por la función de dos puntos (R9560); las 22 estables lo siguen siendo (R9561) | un neutro, una masa² ≤ 0, un cúbico: no salen |
| D = 4, media vuelta | sin cúbicos entre escalares sin masa (R9565) | demostración |
| carga semientera respecto al escalar | contribución nula a su masa² (R9562) | demostración; 2·10⁻⁵ |
| D = 4, A₁⁶, A₁₁D₇E₆, tres familias de SU(5) | **cae**, −65,3 (R9566) | signo reservado antes |
| puntos D₄A₁² y A₁⁶ | nada probado: caen los 54 guardados (R9567) | solo esos 54 |
| D = 6, dos medias vueltas, cinco retículos | nada probado: 34 de 34 fallan (R9568) | una sola clase de giro |

- **Recuento B = 16 + 2V + S/2 − T/2 (R9563, R9564).** Cola sin masa = −4πB. *La simetría modular sola no la prueba (R9728, sección 361).* Con B ≤ −16 caen 205 de 205 (154 en D₆, 51 fuera); con B ≥ 24 aguantan 16 de 16, solo en D₆. En medio, 6 y 9. Sin demostración: falta acotar la parte con masa.
- **D = 6.** 11 supersimétricas con todo plano; 23 con cúbico de árbol y masas² de −142 o menos.
- **Corregido al integrar (R9569).** Tienen escalares neutros 10 de las 34, no 21: la pareja guardada es (escalares, fermiones) y las 11 supersimétricas tienen (0, 4). Comprobado con `origin23_neutral.py`. R9532 queda corregida: 24 tienen solo el dilatón neutro.
- **Datos.** Los desplazamientos de `origin22_half.json` están redondeados a 9 cifras: leer con `origin23_torus.exact`.
- **R9591:** repetido con el programa ya integrado: 176 de 264 negativas, de −52,87 a +30,27, las mismas 61 filas guardadas.

## 359. R9680 a R9690: acoplos exactos del top y del Higgs, y la escala de la cuerda

Informe: `relations-12.md`. Giro derecho (⅓,⅓,⅓), punto E₆, nivel 1, orden árbol. V = λ(H†H)².

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| estados puros | todo cúbico vale g·ε; uno sin girar con dos girados, prohibido (R9680) | excluido por cálculo, dos caminos |
| Higgs de una sola carga | λ/g² = (1 + 1/k_Y)/8 + r/4 ≤ ½ (R9681) | demostración |
| cualquier mezcla, con o sin supersimetría | λ(M_s) ≥ 0 (R9682) | V de árbol negativa: no, por R9606 |
| sin supersimetría, sin Yukawas nuevos de Q₃, u₃, H ni vectores nuevos de color o débiles | y_t/g ≤ 0,78 (R9685, *numerical*): el top cúbico puro, excluido | monótono a un lazo |

- **Solo Modelo Estándar (R9683):** y_t = g₂ en 10^8,1; λ de Higgs puro en 10^4,1; λ = 0 en 10^10,4; g₂ = g₃ en 10^16,5 GeV, con k_Y = 1,341.
- **Desierto (R9684; solo si el Higgs no siente otro vector por debajo de M_s, sección 362):** λ = −0,0117 ± 0,0031, a 3,8 σ. Con el top de secciones eficaces, 1,8 σ: **añadido después de la evaluación**. Una corrección de 26 g⁴/16π² lo salvaría.
- **Seis contenidos sin supersimetría (R9686):** y_t/g₂ de 0,08 a 0,19 y λ/g² de 0,065 a 0,082. Cumplen λ ≥ 0. Masas extra elegidas.
- **Quark nuevo (R9687, *heuristic*):** y′ = 0,71 a 1 TeV lleva λ a −0,18.
- **Con supersimetría mínima (R9688):** m_S ≈ 9·10⁸ GeV, tan β = 1,44; las fuerzas, reservadas, fallan por 1,74 (margen 1,5).
- **Cargas (R9689, R9690):** 98 de 222 y 467 de 603 tienen Q u H directo; con un solo tipo de Q y de u, m_c = m_t, 42 y 71.
- **22 combinaciones, ningún acierto.** Declaradas en 4fba589f.
- **Límites.** Todos los vectores extra en M_s: el aviso de la sección 356 llegó tarde y no se repitió. Umbrales puestos a cero. Con mezclas, c₁ ∈ [0, 1] y c₂ baja hasta 0: sin predicción.

## 360. R9700 a R9710: ningún escalar con masa² cero a un lazo

Informe: `higgs-zero.md`. Continúa la sección 352. Giro (⅓,⅓,⅓), h de orden 2 con solo cargas. Masas² en g²M_s²/(96π²).

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| la clase | m² = pendiente de su factor en la madre + lineal en la carga (R9700) | demostración; 123 campos a 10⁻¹² |
| la clase | el integrando nunca se anula en todo τ: p = 0 cuenta siempre 1 (R9701) | demostración |
| además, independencia numérica de 15 constantes (R9702, R9703) | ningún cero con nada encendido (R9704) | relación hasta altura 300 (30 000 en 10): no |
| N(E₆⁴) − A₂, 14 939 cuerdas | 1 376 090 cargas, ningún cero; doblete menor 0,010366 (R9705) | lista completa |
| campos encendidos, 536 cuerdas | ningún cero, salvo copias (R9707) | **no prohibido**: 1 pasa a 1 − Σaᵢ |

- **Relaciones:** w₀₁ = 3 ln 3, s + k = −12 ln 3, s_z + k_z = 18 ln 3, a 10⁻⁴⁷.
- **Corrección (R9706).** Los coeficientes de R9484 fallan hasta 0,5 en dobletes, con un cambio de signo. **Archivo que hay que usar: `higgs_zero_counting.json`.** R9589 pasa a 2834, 770 y 0,0104. Rehecho al integrar: en las 184 cuerdas sin caída, menor 0,11 (era 0,14); reparto de R9587 igual; menor vev de R9588, 0,003 M_s (era 0,006; con el √2 de la sección 363, 0,004). Las 540 no cambian.
- **Exactas:** M22, 16,683 y 28,074; M23, 14,785 y 31,870.
- **Dos lazos (R9708, *heuristic*):** un cero a un lazo subiría a m_H ≈ 0,003 M_s. **M_s = 10 TeV** pediría α ≈ 3·10⁻³⁰ (R9709).
- **Lectura:** en esta clase la ligereza del Higgs es una elección. R9590 deja de ser solo un argumento en su primera mitad.

| clase | estado | motivo |
|---|---|---|
| media vuelta, D₆, cuatro familias, como ejemplo | vivo | R9560 |
| A₁⁶ con tres familias de SU(5) | descartado | R9566 |
| D₄A₁² y A₁⁶ en general | en reserva | R9567 |
| D = 6 con todo fijado | abierto | R9568 |
| regla de B | candidato | falta la cota |
| «un lazo lo fija todo» para elegir D = 4 | candidato | sin cambios |
| misma escala para top, Higgs y fuerzas, estados puros, sin supersimetría | descartado | R9683, R9685 |
| lo mismo con mezclas | en reserva | ángulos sin calcular |
| λ(M_s) ≥ 0 | vivo, condición necesaria | R9682 |
| desierto hasta M_s | apartado | R9684 |
| Higgs ligero con nada encendido, orden 3 | descartado | R9704, R9705, *numerical* |
| ceros con campos frenados por D² | abierto | R9707 |
| M22 y M23 | en reserva | masas exactas |

**Vacíos buenos: ninguno.**

## 361. R9720 a R9729: en D = 6 el cúbico no es obligado; ni exclusión ni ejemplo

Informe: `origin-24.md`. Continúa la sección 358. D = 6, giro solo derecho, órdenes de 2 y 3, un lazo.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| ocho casos de giro (R9722, *heuristic*) | mínimo de taquiones 0 en los ocho (R9723): ninguno excluido | un mínimo positivo: no sale |
| lo mismo | el cúbico es del giro, no de la dimensión (R9725): permitido en (½,½) con h, cero exacto en (⅓,⅓) con h, (⅓,½) y (1/6,½) sin h | enumeración |
| (½,½), punto D₄ | la simetría modular no obliga al cúbico (R9726) | soluciones de las ecuaciones, no cuerdas |
| (⅓,⅓) con h, retículos de 240 raíces | nueve espectros sin taquión, sin neutros, sin anomalía gravitatoria neta y sin cúbico; **caen los nueve**, el mejor con −33,3 (R9727) | uno con todo positivo: búsqueda acotada, no sale |
| (1/6,½) en D₄ sin h | al menos 512 escalares girados (R9724) | cota; no excluye |
| k planos girados | mejor energía derecha mínima −¼, 0, +¼ para k = 1, 2, 3 (R9729) | ángulos hasta denominador 24 |

- **Regla de B (R9728).** Con la simetría modular y conteos ≥ 0, a B = −16 la masa² va de −1320 a +1196. No prueba nada; harían falta conteos enteros o la red.
- **Revisión (R9720, R9721).** −65,341 con otra malla; 32π² por socio de carga −1.
- **D = 4 frente a D = 6 (R9434, R9433): igual.** Lo que deja fuera D = 6 en la cadena es la violación de C, **observada**, no la estabilidad. La hipótesis más débil sigue siendo que un lazo baste: el dilatón se mueve.
- **Sin mirar:** anomalías gauge y mixtas de los nueve; (¼,¼) y (1/6,½) con h, (¼,½) y (⅓,½).

## 362. R9740 a R9750: la mezcla no ata y_t/g, m_c/m_t y V_cb; λ ≥ 0 no selecciona

Informe: `relations-13.md`. Continúa la sección 359. Giro (⅓,⅓,⅓), punto E₆, orden árbol. Pruebas declaradas en f9e7a407.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| un tipo de Q, la terna de planos | Y = g [h]ₓ P: y_t ≤ g, y_u = 0, y_c y_t = g² abs(h) abs(cof(P)ᵀh) (R9740); plano del charm transversal a h ≤ m_c/m_t (R9741) | demostración |
| dos tipos de u | se alcanza todo y_c ≤ y_t < g y todo giro izquierdo (R9742) | construcción explícita |
| a 17, W₃ + W₄, F = D = 0, tres familias, un par de Higgs | **rango 3**: ninguna igualdad (R9746) | rango 2: declarado, no sale |
| sin supersimetría, vectores extra en M_s | 27 de 27 contenidos que juntan fuerzas admiten λ(M_s) ≥ 0; 25 siempre (R9748) | λ < 0 en toda masa: ninguno |

- **a 17 (R9743 a R9745).** 12 términos, los de cuatro campos del mismo tamaño; sin U(1) anómalo; 134 direcciones planas reales. Vacíos con residuo 2·10⁻¹⁴ en doble precisión, sin afinar. Nueve signos de masas sin calcular: rango 3 también con cuatro sorteos de ellos.
- **Con y_t/g = 0,8 y V_cb = 0,044 fijos, m_c/m_t baja de 0,05 a 0,003.** El vacío con 0,77, 0,003 y 0,044 (R9747) tiene los tres **elegidos**; de seis reservados fallan cinco.
- **R9684, estrechada (R9750, *heuristic*).** Un U(1) de más que sienta el Higgs, con r de 0,08 a 0,18 y a cualquier escala entre 1 TeV y 10¹⁷ GeV, quita la exclusión del desierto. Donde se leía «hacen falta partículas nuevas» hay que leer «materia nueva **o** un vector nuevo que sienta el Higgs».
- **Una pareja Q** por debajo de 10⁵ GeV basta para λ ≥ 0 (R9749).
- **Corregido al integrar.** Las dos cuerdas de k_Y = 5/3 ya caían por R9348 (el informe citaba R9347).

## 363. R9780 a R9794 y R9820 a R9833: quarks con masa y vacío estable, sin supersimetría

*Nota (integración 48): el reparto 110, 74, 7 se corrige a 109, 73, 7, 2 y 2, y la paridad de las mitades no es exacta frente a instantones; sección 367.*

Informes: `nosusy-nine.md` y `nosusy-class.md`, que corrige al primero. Continúan las secciones 352 y 360. Giro (⅓,⅓,⅓), h = signo de los fermiones con desplazamiento, un lazo, dilatón suelto.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| los nueve vacíos con el Modelo Estándar entero | mínimos globales del potencial cuártico completo (R9780) | valor propio < 0 o punto bajo la cota: no |
| lo mismo | de 6 a 30 multipletes con color sin masa, con cualquier Higgs elemental (R9784) | un conteo cero: ninguno en los nueve |
| la clase, cualquier retículo | la paridad de las mitades es e(p·3ξ), una rotación de gauge que ningún escalar sin masa rompe (R9820); netos de tres en tres (R9821) | un escalar impar sin masa: demostrado que no |
| h derecho puro | nada en el lado izquierdo de h lo cambia (R9830) | demostración |
| N(E₆⁴) − A₂ | «masas y estabilidad se excluyen» es **falso** (R9826) | encontrado: (9,13,105,1,22) |
| los dos retículos listados | conteo cero, estabilidad, color y electromagnetismo a la vez: **ninguna** (R9829) | lista completa de esos dos, no de los 31 |

- **El embudo (R9824, R9825).** 5509 con tres familias; 495 con los dos conteos a cero; sin pendiente negativa hasta una, dos, tres y cuatro clases: 24, 10, 2 y **1**. Al 3,5 % de la lista entera (193 de 5509) tocarían 17.
- **La que queda (R9827).** (9,13,105,1,22): mínimo local, sin alcanzar la cota; 26 pesos encendidos, el mayor con 0,62 M_s; queda SU(4) × SU(2)² × U(1)². Rompe color y electromagnetismo.
- **(13,24,137,0,23) (R9828, *heuristic*).** Pendiente −0,244 en cuatro clases; su mínimo probable rompe el color. **(23,123,123,3,23):** mínimo global con color, sin electromagnetismo y con seis leptones cargados sin masa.
- **Los nueve (R9781 a R9794).** Fermiones con masa a primer orden: 0, 16, 36, 116, 28, 66, 62, 0 y 30. De uno a siete U(1) de más que tocan a los quarks. Las fuerzas fallan por 13,8 o más. Yukawas cúbicos de quark solo en dos. A ninguno le falta solo el Higgs.
- **Vía al Higgs (R9789, *heuristic*).** El SU(4) oculto de (21,123,126,4,20) podría romper solo la fuerza débil; daría masas de 10⁻²⁶ GeV.
- **Masas y protón (R9822, R9823).** Anomalía de la paridad: quarks + leptones + dobletes extra + tripletes extra = par, en familias netas de una mitad. Con un número impar de familias de quarks y sin dobletes ni tripletes sueltos hay también leptones: esa paridad no protege por sí sola al protón. Hallado después, no reservado.
- **La salida (R9831, R9832).** La otra acción derecha de orden 2 es media vuelta de dos planos: admite escalares impares, baja el riesgo derecho de −½ a −1/6 y parte las tres copias en 2 + 1. Pierde la garantía de R9606. **Sin construir;** los cúbicos, sin decidir.

**Correcciones.**

- **R9588 (R9793).** |φ|² = 2t M_s²/(96π²): todos los tamaños suben √2. Rehecho: el mayor de cada cuerda, de 0,042 a 3,108 M_s; el menor, 0,004; por encima de 0,3 hay 101 de 191, no 60.
- **Aviso al integrar.** Esos tamaños cuentan solo el freno de las cargas. En (9,13,105,1,22) el freno completo baja el mayor de 1,5 a 0,62 M_s. En los nueve no cambia nada.
- **`nosusy-nine`.** Decía que ninguna de las 193 tiene los dos conteos a cero; una sí. Un signo en los acoplos de fermiones: diez masas² de (17,23,125,2,19) cambian hasta un 12 % (R9833).

| clase o cuerda | estado | motivo |
|---|---|---|
| D = 6, (½,½) | apartado | 34 de 34 fallan |
| D = 6, (⅓,⅓) con h | abierto | R9727 |
| D = 6, (1/6,½) sin h | en reserva | sin cuerda válida |
| D = 6, los otros cuatro casos | abierto | sin construir |
| «el cúbico excluye D = 6» | descartado | R9725 |
| regla de B | en reserva | R9728 |
| «un lazo lo fija todo» para elegir D = 4 | candidato | condicional |
| la mezcla ata y_t/g, m_c/m_t y V_cb | descartado en a 17 | R9746 |
| a 17 | apartado, laboratorio exacto | sin cambios |
| λ(M_s) ≥ 0 como filtro; desierto | en reserva | R9748; R9750 |
| (21,123,126,4,20), (17,23,125,2,19), M22, M23 | en reserva | R9794 |
| las otras cinco de los nueve | apartado | fallan antes |
| giro (⅓)³ con h = signo de los fermiones | en reserva | R9829; faltan retículos |
| (9,13,105,1,22) | descartado | R9827 |
| (13,24,137,0,23) y (23,123,123,3,23) | apartado | R9828, R9785 |
| giro (⅓)³ con h = media vuelta de dos planos | abierto | sin construir |

**Vacíos buenos: ninguno.**

## 364. R9660 a R9672: estabilidad y masas no obligan al tercio de vuelta

*Nota (integración 48): R9665 y R9669 son recuentos parciales, no listas completas; sección 368.*

Informe: `turn-theorem.md`. Continúa la sección 355. Nivel árbol, sin giro izquierdo. S = suma de los tres ángulos, entre 0 y ½ cada uno.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| S ≥ 1 en todo elemento salvo la identidad | el grupo de giros tiene 8/(D − 2) elementos como mucho (R9660); en D = 4: (½,½,½), (⅓,⅓,⅓), (¼,¼,½) o Z₂ × Z₂ (R9661) | demostración, para cualquier orden |
| sin taquión, C violada, árbol nunca negativo, frenos y algún fermión con masa | **no** se deduce el giro (R9666) | **encontrado**: (105,121,183), giro (1/6,1/6,⅓) |
| lo mismo, con un Higgs para esas familias | sin decidir | no encontrado |
| (¼,¼,½), E₈ × E₈ × punto derecho, sin escalares impares | ninguna Q neta en 444 + 775 presentaciones quirales (R9669) | lista completa de esa clase |
| (⅓,⅓,⅓), punto E₆ | Q neto = cualquier múltiplo de 3, de 0 a 33 (R9671) | encontrado |

- **Demostración de R9660.** Con S ≥ 1, los cosenos suman −1 o menos y la traza sobre las ocho direcciones es ≤ 0. Las direcciones quietas son la media de las trazas, ≤ 8/|G|, y al menos D − 2. **No selecciona D = 4:** al bajar D cabe más.
- **La cuerda (105,121,183).** SU(8) × SU(4) × SU(3) × SU(2)³ × U(1)⁷, k_Y = 8/3, tres familias completas, sin escalares impares. Sin dobletes de Higgs; 260 fermiones y 120 escalares de carga fraccionaria. **Un lazo, sin calcular.**
- **S < 1.** Hace falta un vector izquierdo de norma 1 + S para que haya taquión. Listas: 396 y 613 quirales con (1/6,1/6,⅓), 214 con (1/9,2/9,4/9); con h aparte, 4969 y 8268 (R9664, R9665). Son presentaciones, no cuerdas distintas.
- **Origen de tres Q (R9671).** 35 % sin girar, 63 % giradas, 2 % mezcla. Tres copias no son tres familias.
- **Un lazo (R9672).** Una dirección plana solo se inclina si un elemento que rompe la supersimetría deja quieto su plano.

**Correcciones.** R9522 y R9601: es «toda potencia salvo la identidad», no «toda potencia que mueve los tres planos» (así pasarían 11). R9345: de las 11 137, 58 tienen taquión. Al integrar: las 3343 de R9205 no usan el buscador que pierde soluciones; R9591 sí, y su recuento de hipercargas es una cota inferior.

| clase | estado | motivo |
|---|---|---|
| estabilidad y masas obligan al tercio de vuelta y a tres copias | descartado | R9666 |
| 8/(D − 2) | resultado, condicional | R9660 |
| (1/6,1/6,⅓) con h aparte | abierto | falta un lazo; sin Higgs |
| (1/9,2/9,4/9) y Z₂ × Z₂ | abierto | árbol sin decidir; sin construir |
| (¼,¼,½) | apartado | R9669 |

**Vacíos buenos: ninguno.**

## 365. R9890 a R9899: D = 0 frente al protón y a la unión de las fuerzas

Informe: `relations-16.md`. Continúa las secciones 347 y 366. Clase de 276 cuerdas: giro (⅓,⅓,⅓), punto E₆, supersimetría. Fuerzas a un lazo, error 0,3 en 1/α. Nombres cortos: c 5 es A₇²D₅² c 5; b 17 es A₅⁴D₄ b 17, y así las demás.

| impuesto | deducido | contraejemplo, ¿buscado? |
|---|---|---|
| la clase | 264 de 276 con U(1) anómalo; D = 0 imposible en 92 de 222 hipercargas (R9890) | un campo neutro con la carga que falta: ninguno |
| D = 0 en c 5, k_Y = 14/3, A₁ + A₃ + A₃ | B y L de los ligeros, simetrías de gauge en todo vacío; u d d y QQQL prohibidos a todo orden (R9892) | un neutro con esa carga que pueda encenderse: mirados los 33 |
| lo mismo | seis parejas e y dos de dobletes sin masa: las fuerzas fallan por 56, salvo que pesen más de 5,6·10¹⁶ GeV (R9893) | — |
| D = 0 en b 17, c 49, a 58, b 55, k_Y = 8/3 | dos parejas d a la escala de la cuerda (R9891); fallo de 6 en 1/α (R9894) | programa lineal en las demás masas: no |
| fuerzas juntas, en las otras siete filas | pareja d más ligera ≤ 9·10¹² GeV (R9895) | lo mismo |

- **Alcance.** El intercambio «protón o fuerzas» es de c 5. En las cuatro de k_Y = 8/3 las parejas obligadas son las dos más pesadas; la que media en el protón es la más ligera, que no tiene cota inferior. Allí se pierden las fuerzas y el protón no gana nada.
- **Cotas por cuerda (GeV).** M20 360; c 28 2,7·10⁵; c 5 (A₁) 3,1·10⁸; c 36 6,5·10⁸; a 58 y b 55 (11/3) 5,1·10⁹; M25 6,9·10¹¹; a 66 y b 38 8,9·10¹². SU(5) mínimo pide 7,6·10¹⁶ (hep-ph/0108104), orientativo: los acoplos de aquí no están calculados.
- **Corrección de R9551 (R9896), rehecha al integrar** con `integration48_forces.py`: 51 hipercargas en 16 cuerdas, no 42 en 13. Las tres nuevas (M20, b 17, c 49) solo pasan con supercompañeras ligeras: a 300 GeV sí, a 1 TeV no. En R9552, 23 soluciones pasan las fuerzas, no 18; las dos cuentas a la vez, solo M25, igual que antes.
- **Regla (R9897).** La suma de cargas de los estados con color es A/12. Sin D = 0, o queda color sin masa (85 casos) o H_u H_d lleva la carga que falta (7).
- **M25 (R9899).** Seis parejas de dobletes sin hipercarga y 12 de carga ±½ no reciben masa de ningún neutro.

## 366. R9760 a R9766 y R9860 a R9869: ni la simetría de las copias ni el U(1) anómalo fijan las masas

Informes: `relations-14.md` y `relations-15.md`. Continúan la sección 362.

- **Grupo de las copias.** Orden 648 en los planos, 52 488 con los puntos, exacto en perturbaciones, dos tercios R (R9760). Anomalías con las fuerzas simples iguales en las 276 y nulas en 91 (R9761).
- **Teorema (R9762).** Si una simetría residual exacta gira las tres Q, V tiene al menos cuatro ceros, o hay masas iguales. Con los datos, solo actúa como fase común. Núcleo de Low y Volkas (hep-ph/0305243). Supone un Higgs ligero de cada tipo. Una de tipo CP prohíbe la violación de CP (R9763).
- **a 17.** Ningún punto fijo con solo el tamaño libre: 329 162 casos (R9764). La cuenta sola no excluye vacíos aislados (R9765).
- **Restos distintos arriba y abajo.** 34 matrices, menor elemento 0,110, ningún acierto (R9766).
- **Direcciones libres tras F y D (R9863).** De 19 a 76 complejas en los vacíos hallados, para 16 observables. Rango completo entre fuerzas, triplete ligero y Yukawa mayor (R9869). *No vale para todo vacío.*
- **Sin D = 0 (R9860):** A₅⁴D₄ a 9, b 10, b 13, c 34, c 39. En c 36 solo rompiendo lo que confina (R9861).
- **Masa mínima por D = 0 (R9866):** (√3/2π) g/√α′ ≈ 3,4·10¹⁷ g² GeV para dos parejas d en c 28. Ambigüedad de √2 en el tamaño del término anómalo.
- **R9868, corregido:** vale para parejas obligadas por **un** campo. En a 58 y b 55 (8/3) las obligan dos juntos.
- **Astra (R2437 a R2439).** a 17, un punto: cinco Yukawas, tres ángulos y fase, nueve pedidos y ninguno predicho. y_u = 0 a cuarto orden; cuatro dobletes ligeros sin separar. Nota: `notes/astra-a17-flavor.md`.

## 367. R9880 a R9886: segundo código para el tercio de vuelta sin supersimetría

Informe: `review-nosusy.md`. Revisa las secciones 352, 360 y 363. Misma línea, otro programa.

- **Masas.** 17 290 en 195 cuerdas, diferencia máxima 8·10⁻⁵, ningún signo distinto (R9880). Los elementos con giro dan una parte lineal T·a que puede existir sin U(1) anómalo y se anula en las ternas de carga cero (R9881): precisa R9081.
- **Energía completa (R9882).** Mayor campo por cuerda, de 0,046 a 2,31 M_s; la parte de cargas es exacta en 134 de 191.
- **Reparto (R9883), corrige R9587 y R9488:** 109, 73, 7, 2 y **2 con color y electromagnetismo posibles**. 173 de los 182 veredictos de rotura son seguros a este orden; nueve, por búsqueda.
- **Las dos (R9884):** (13,23,130,9,10) y (46,124,126,5,25). Mínimo degenerado; qué punto se elige, sin calcular. Quarks sin masa por mitades en ambas.
- **(9,13,105,1,22) (R9885):** el color se rompe haya el mínimo que haya.
- **Mitades e instantones (R9886), corrige R9820 y precisa R9206 y R9822:** la paridad aguanta solo si el número de modos cero de una mitad es par; impar en 1800 de 5509. Efecto de e^(−2π/α). No cambia ninguna decisión.
- **Sin comprobar:** R9660 y R9661, retirados del encargo.

## 368. R9800 a R9811: D = 8, aparcado por orden del dueño; y listas parciales en D = 4

Informe: `origin-25.md`. **La prueba de completitud falló** (65 de 200 desplazamientos al azar no estaban en la lista; causa sin saber). Todo recuento es «en lo recorrido».

- 1/4 y 1/6: taquión en 752 841 y 3 305 547 desplazamientos (R9803, R9804). 1/p con h, p de 5 a 19: igual (R9810).
- Medias vueltas compensadas: no añaden cuerdas si no baja el rango (R9800, *symbolic*). R9427 queda sustituido.
- E₈ × SO(16) con giro de 1/3 y h: sin taquión, viola C, cae en todos sus puntos, suma ≤ −209 (R9806 a R9808).
- «Todo fijado implica D = 4»: conjetura (R9811). No se continúa.

**Listas de la sección 364 (D = 4).** `turn_theorem_sixh.py` y `turn_theorem_quarter.py` piden V·U entero sobre los representantes más cortos. Con u → u + l, V·U cambia en V·l, múltiplo de 1/6 o de 1/4, sin cambiar la clase. **R9665 y R9669 son recuentos parciales**; «lista completa» en la sección 364 no vale para ellos. El aviso es de `nosusy-sixth` (#857), cuya lista nueva no está integrada. (105,121,183) sigue siendo un ejemplo válido.

| clase o cuerda | estado | motivo |
|---|---|---|
| c 5 (A₁ + A₃ + A₃) | descartado como vacío, ejemplo de protección | R9893 |
| b 17, c 49, a 58, b 55 (8/3) | descartado | R9894 |
| a 9, b 10, b 13, c 34, c 39 | descartado | R9860 |
| c 28, c 36, c 5 (A₁), a 58, b 55 (11/3), a 66, b 38 | en reserva | R9895 |
| M20 | descartado | m_c = m_t; cambia el motivo de las fuerzas |
| M25 | en reserva, con dos avisos más | R9895, R9899 |
| a 17 | apartado, laboratorio | R2437 a R2439 |
| simetría de las copias, exacta / aproximada | descartado / en reserva | R9762 |
| igualdad entre masas, fuerzas y protón a nivel árbol | apartado | R9863, R9869 |
| M22 y M23 | en reserva | R9880 |
| (13,23,130,9,10) y (46,124,126,5,25) | apartado | R9884 |
| (0,17,47,9,20) | descartado | R9880 |
| D = 8 y D = 6 | aparcado por orden del dueño | — |

**Vacíos buenos: ninguno.**

## 369. R9840 a R9849: M27, sin supersimetría, y la caída por el Higgs

Informe: `nosusy-sixth.md`. Continúa la sección 364. M27 = (14, 76, 94), torsión 1; giro derecho (1/6, 1/6, 1/3), h aparte, punto E₆, izquierda sobre E₈ × E₈ × E₆.

- **Lista corregida (R9845).** La condición sobre clases es V·U ∈ Z/6; la paridad del entero es la torsión. 296 332 ternas, dos cuerdas por terna; 200 de 200 desplazamientos al azar (la vieja, 91). Recorridas 131 794 ternas (263 258 cuerdas) sin taquión ni escalar impar: 105 con tres netos, 3 con tres familias completas, una con Higgs y recuentos nulos. 165 ternas sin representante.
- **M27 (R9846).** SU(8) × SU(4)² × SU(3) × SU(2)² × U(1)⁵; 604 fermiones de Weyl, 740 escalares, todos pares. k_Y = 5/3 sin usarlo en la elección. Z invariante a 10⁻¹⁴, anomalías por debajo de 3·10⁻¹².
- **Un lazo (R9847),** en g²M_s²/(96π²): singletes del Modelo Estándar ≥ +73,7; planos de 1/6, +31,2; plano de 1/3, +35,5; potencia 2, −25,4; **todos, −105,3: dos dobletes de Higgs**. |m| = 0,33 g M_s. V ≈ +0,028 M_s⁴. *Sin decidir:* con ese Higgs quedan 21 componentes con color y 28 sin color cargadas con m² < 0 en el origen y sin masa de árbol.
- **Masas (R9848).** Rango 1 de 3 en up; 4 de 6 en down y 2 de 10 en leptones cargados, a nivel árbol y con coeficientes genéricos.
- **Cargas (R9849).** Fracción = (n₈ + n₄ + n₄′)/2 en los 1344 estados. Con toda la materia sin masa solo SU(8) es asintóticamente libre.
- **Árbol (R9842, R9843).** Cúbicos nulos en el punto E₆. Con escalares impares caen 127 de 127 de las listas viejas, por λ₁₂ = −1,209 < −1.
- **(105, 121, 183) (R9841, R9844).** Paridad exacta en perturbaciones, quarks sin masa; pendiente −80,2.

## 370. R9910 a R9920 y R9970 a R9978: el ciclo de tres E₆, y el top de M26 que no existe

Informes: `four-planes.md` y `m26-vacuum.md`; de Astra, `notes/astra-m26-current.md` (R2440 a R2442).

- **Clase (R9910 a R9913).** E₆³A₂² | A₂³, Z₃ × Z₃, φ: ciclo de los E₆ y (0, 1, −1)/3. 297 desplazamientos × 3 torsiones = 891, todas consistentes. Niveles (3, 3, 5). Q neto múltiplo de 3: 0, 3, 6, 9, 12. Tres familias en 240: 16 en E₆, 112 en SO(10), 112 en SU(5) × SU(2). El intercambio da el nivel y el múltiplo de tres; el 5/3 es de SO(10) o SU(5). Antecedentes: hep-th/9605221, hep-th/9610106, arXiv:1012.1690.
- **Primera construcción (R9918):** tercio de vuelta con tres medias vueltas, Q neto par en 7640 cuerdas.
- **Refutados: R9915 y R9916.** Un término de tres campos pide que las tres etiquetas de momento derecho sumen cero, sin operador que aporte una raíz. En F1F2H3, F1F3H2 y F2F3H1 los tres campos llevan el mismo a₀ en el segundo plano, y 3a₀ ≠ 0. Segunda causa independiente: el momento bloque a bloque de los E₆. Caen además G4F1S2 y G4F1N14; quedan 32 de 37 (R9970, igual que R2441). Control: |a + 2b| = 1,6·10⁻¹⁶ y |a − b| = 1,461.
- **M26, apartada (R9972).** En los 12 soportes con un par de Higgs y sin tripletes, el Higgs cae en H1 y H3, sin top cúbico. **La salida condicional de Astra (R2442) sigue abierta:** faltan los cocientes N8/S1 en G2F6, G4F4 y H1H7.
- **M28 = cuerda 122, en reserva (R9973 a R9975, R9978).** n = (1, −1, r)x, F = (1, 1, 0)x, ν = (√2, −√2, −r)x, G1 = √2 x, r² = 2√2: F = D = 0 en forma cerrada, W hasta orden cuatro. Un par de Higgs con N4 ajustado, triplete más ligero 6,5·10⁻³ M_s, tres familias. Charm/top 0,05–0,7. Sobrantes de los 45: Δb = (19, 21, 22), masa necesaria > 1 % de M_s y disponible 10⁻⁵–10⁻⁴. Paridad de materia rota.
- **R9976.** Con W cuadrático en los adjuntos y sin fuente de los 16, F = 0 con dos direcciones independientes deja al menos dos adjuntos sin masa. Por eso interesa **un solo** adjunto.
- **207, en reserva (R9977).** F ≠ 0 a sexto orden.

**Filtros más débiles en lo anterior** (lista, sin rehacer): R8010, 27 de 40 lecturas sin la regla del momento derecho; R8012, recuento por carga, giro y momento H; términos de seis campos o más de `flavor-forces` y recuentos «por cargas» de R9552 y R9933. En la clase de (⅓,⅓,⅓) los acoplos de tres y cuatro campos sí son exactos, y T1 a T3 pasaron la regla.

## 371. R9930 a R9938: los datos de los quarks en c 5, y por qué cae M25

Informe: `flavor-forces.md`. Continúa la sección 365.

- **a 17 (R9930, R9931).** R2437 y R2438 rehechos desde los valores neutros. Nueve signos físicos (rango 27 de 36); el ajuste sobrevive en 5 clases de 511.
- **M25, a 58 y b 55 a 11/3 (R9932), corrige R9551, R9552 y R9895.** Los (1,2)₀ y los (1,1)±½ llenan el 4 y el 4̄ del SU(4) que confina: sin masa libre, solo la escala común, con aporte 6 − 12/2 = 0. Fallan por 10,6. *No revisado a k_Y = 8/3 (M20, b 17, c 49).*
- **c 5, A₁, 14/3 (R9934).** Diez números pedidos y obtenidos, un complejo elegido; ΣF² + D² = 1,9·10⁻⁵³. Reservados: up 0,097 g en el primer ajuste (falla), leptones de tamaño equivocado.
- **Mismo punto (R9935, R9937).** Fuerzas: faltan 7,6 a 1/α = 3. Como mucho cinco de seis parejas d ligeras con N0c ≠ 0. u e d: 0,6 g; u d d y QQ~d permitidos. El número bariónico de R9892 es de la versión A₁ + A₃ + A₃.
- **Peso medio (R9936).** Las demás parejas, entre 0,26 y 0,95 M_s.
- **Ingrediente (R9938, *heurístico*).** Tres parejas Q espejo a 10¹¹ GeV suben la cota de las d a 5·10¹³ GeV.

| clase o cuerda | estado | motivo |
|---|---|---|
| M27 | candidato | R9846, R9847; color sin decidir |
| (105, 121, 183); tres familias con escalares impares a (1/6, 1/6, 1/3); (216, 242, 133) torsión 0 | apartado | R9844; R9843; paridad que impide las masas |
| ocho SU(5) con tres 10 de la lista corregida | abierto | sin estudiar |
| M26 | apartado | R9970, R9972; R2442 abierta |
| M28 y 207 | en reserva | R9974, R9975; R9977 |
| 120, 209, 122b; SU(5) × SU(2), 12 espectros | abierto | vacíos sin estudiar |
| E₆ n.º 1 | apartado | ningún término cúbico |
| Tercio con tres medias vueltas | descartado para tres familias | R9918 |
| M25; a 58 y b 55 (11/3) con SU(4) entero | descartado | R9932 |
| a 58 y b 55 con ese SU(4) roto; c 28, a 66, b 38 | en reserva | R9933, R9936 |
| c 5 (A₁) | en reserva, banco de pruebas de los quarks | R9934, R9935 |

**Vacíos buenos: ninguno.**

## Qué no dice esta nota

* El punto de partida de la cuerda conserva su(3)₂³ ⊕ u(1)⁸. Las secciones 12 a 15 dan direcciones planas hasta grado 5 o 6.
  Solo las de las secciones 17 y 19 llegan a todo orden, a nivel árbol y con coeficientes genéricos (secciones 18 y 19).
* Las reglas de selección no son amplitudes.
* Ninguna de estas reglas separa el doblete H_d de los leptones. Los uᶜdᶜdᶜ están
  prohibidos a todo orden solo en la dirección de la sección 17 y mientras se conserve la Z₃ᴿ. Al romper la supersimetría pueden
  reaparecer, así que la estabilidad del protón no está demostrada.
* Salvo las secciones 23 y 24, solo se ha estudiado el representante de transposición de R5029 con sus ocho desplazamientos.

## 372. R10060 a R10066: los cúbicos de A₂³ con la regla completa, y M14 al frente

Informe: `top-recheck.md`. Continúa las secciones 370 (regla) y las de M14 (R8191 a R8194, R8260 a R8263). 43 cuerdas de las listas guardadas.

- **Cúbicos (R10060).** 10 730 con cargas, sectores y momento H; 9468 con el momento izquierdo y derecho entero y las imágenes del intercambio. Amplitud con fases en 9412: ninguna es cero. **Sin calcular: 56 de M3, con oscilador** (su top no está ahí). Top cúbico en 42 de 43; sin él, el contenido 18 (R7091). Pierden parte 40 (3 → 1), 66 (5 → 3), M6 (3 → 2) y M18 (2 → 1). Ward ≤ 1,5·10⁻¹⁶; dos programas, mismas listas estado a estado; control negativo 07068F5DE5B3, 1 → 0. *Repetido al integrar el primer programa en 27 y M14: 190 y 221.*
- **Contenido 27 (R10061).** Dos tops, y_t = 2^{1/3} g. Su conjunto de 33 vevs ya usaba la regla completa. Sin vacío (R7344): vivo → en reserva, por eso y no por el top.
- **Ceros guardados (R10066).** Ecuaciones F con un solo término, débil → completo: M1 14 → 1, M2 5 → 0, M14 11 → 0.
- **M14 (R10062, R10063).** 16.1·41.2 y 57.0·80.1 ≠ 0: R8191 pierde ese supuesto. u d d cúbico ≠ 0 con los d ligeros: R8262 en pie. Z₃ protectora con 0 o 3 singletes netos y D = 0 en el Cartan: 8 caracteres en dos clases, siempre **dos U(1) de más**; con B + L − 2Y, además, dos d y una e sin masa a ningún orden. No cubre las clases R 61 y 69 (R8261).

*Límite:* completo solo para cúbicos; en términos más largos las reglas son necesarias, no suficientes.

| | falta |
|---|---|
| M14 | protón (22 órdenes); charm, up, s, d, μ, e hasta 7 vevs; un par de Higgs y tres parejas de más en W; un SU(2) oculto |
| M1 | top de tres vevs; fuerzas (3,1 a 3,5); neutrinos; protón; un up, un down y dos leptones sin masa |
| M2 | F = 0 solo hasta grado 8; fuerzas (≥ 1,1); tres masas de pareja a mano |

## 373. R9950 a R9958 y R10064, R10065: qué cuesta proteger el protón

Informes: `relations-17.md` y sección 4 de `top-recheck.md`. Continúa la sección 365.

- **General (R9950, *symbolic*).** Un axión, nivel 1, parejas extra con masa: N_g·b(QQQL) = suma con signo de las cargas de los vevs. Con N_g = 3, un vev de número bariónico 3 deja un resto de orden 3 al precio de una inserción neta. Antecedente: hep-ph/9210211.
- **Clase (⅓, ⅓, ⅓), tres copias iguales (R9951, *symbolic*).** b(QQQL) = −Σ b(dobletes de carga ±½). Un resto que prohíba QQQL deja alguno sin masa mientras viva.
- **Fuera de ella no (R10064).** Contenido 27: trialidad bariónica exacta, D = 0 en el Cartan, ningún U(1) de más, top cúbico y masa permitida para toda pareja. Por cargas; no es un vacío. En 37 de 43 cuerdas A₂³ no hay dos campos cargados con cargas iguales.
- **Lo que cuesta en A₂³ es μ (R10065).** 72 clases de 21 cuerdas: μ ausente a todo orden en 25, todas con algún U(1) de más y al menos una pareja e sin masa. De la familia de R8244 y R8440.
- **Filtros (R9952, R9953).** De 222 hipercargas pasan M20, M25 y c 5 (A₁). M25 y M20 tienen además un resto de orden 6.
- **M25 (R9954, R9955).** Tres (4̄, 2) del SU(4) que confina, sin (4, 2) y sin neutro con carga de SU(4): sin masa a ningún orden con vevs neutros. Fuerzas: ≥ 6,9 a 1 TeV con masas separadas, 4,0 con una sola masa a cualquier escala (R9932 da 10,6 con otras hipótesis). **Descartada para vevs neutros**; sin calcular, el vev que ata SU(4) y SU(2) débil, que pierde el resto.
- **M20 (R9956):** 0,54 con orden 3. **c 5 (A₁) (R9957, R9958):** 6 dobletes y 12 singletes ligeros, 3,9 a 1 TeV, > 10¹¹ GeV; 32 arranques sin vacío (búsqueda sin éxito).
- **Precisa R9551, R9552, R9895, R9896 y R9899.**

## 374. R10040 a R10049: M29 = cuerda 219 (24, 12)

Informe: `su5su2.md`. Continúa la sección 370.

- **Cúbicos (R10040):** 91 en la 219 y 143 en la 221, con top. **Fuerzas (R10042):** octeto y triplete del único 24 a ~10¹² GeV.
- **Vacío (R10044, R10046).** 128 soportes, 12 con F = D = 0 hasta cinco vevs. Seis puntos de 40 sorteos: un par de Higgs, sin triplete ligero, tres familias, top 0,2–0,8, V < 10⁻⁸⁹. Dos ajustes finos (R10045: con uno solo, top cero a todo orden).
- **Protón (R10047).** El Higgs con top comparte clase con una familia 5̄: 10·5̄·H_d trae udd y QLd. Producto 5·10⁻⁹–10⁻⁵ frente a ~10⁻²⁵ (*estimación*). Vale para los 12 soportes.
- **24 sin masa en W (R10043).** Programa de números enteros: registrado como *numerical*, no *symbolic*.
- **Resto de la clase (R10048, R10049).** Diez espectros de dos tipos, tres 24, sin U(1) anómalo; 221 pide seis vevs para los pares de 5. Abiertos.

## 375. R10000 a R10009: M27 cae hasta un taquión

Informe: `m27-higgs.md`. Continúa la sección 369 y **corrige R9847**.

- **Dirección plana exacta (R10001, R10002).** Par (w; K), (−w; K): corriente izquierda por corriente derecha A, [A, A*] = 0. Álgebra derecha D₄; un solo sector de Z depende del Higgs. El Yukawa del up cumple todo el momento (R10000).
- **Control (R10003).** Curvatura −105,28 frente a −105,296, sin parámetros.
- **Sin mínimo (R10004 a R10006).** Neutro: taquión a x = 0,436–0,549, M_W = 0,45–0,58 M_s. Rango uno, más bajo y con la carga rota: x = 0,265–0,332. Taquiones: escalares impares, 8 de SU(8), ninguno neutro. Nada se sabe después.
- **Árbol (R10007).** Un up, cuatro down y dos leptones a M_W. **Un lazo (R10008):** 21 componentes con color siguen negativas, tres también en el camino de rango uno; 24 de carga ½ sin calcular.
- **Ocho SU(5) (R10009).** Sin adjunto escalar, de tres a nueve pares 10 + 10bar: solo queda la vía volteada.

| clase o cuerda | estado | motivo |
|---|---|---|
| M14, M1, M2 | candidatos, en ese orden (corregido en la sección 376: M1, en reserva) | R10060, R10062, R10066 |
| contenido 27 | en reserva (era vivo) | sin vacío, R7344 |
| M15, M4 | en reserva | laboratorio; fuerzas |
| M14 con Z₃ exacta | apartado | R10063 |
| M25 | descartado para vevs neutros | R9954, R9955 |
| M20 | descartado, sin cambio | m_c = m_t |
| c 5 (A₁) | abierto | falta una masa de ~10¹² GeV |
| M29 | apartado en 12 soportes | R10047 |
| 221; otros diez SU(5) × SU(2) | abierto | sin vacío buscado |
| M27 | apartado | R10004, R10005 |
| ocho SU(5) sin supersimetría | abierto | R10009 |

**Vacíos buenos: ninguno.** El mapa ya no marca nada como vivo: la palabra queda para un modelo con nuestras partículas y un vacío que ninguna prueba haya tumbado.

## 376. R10160 a R10168: M1 por clases, y por qué deja la lista corta

Informe: `m1-joint.md`. Continúa las secciones de M1 (R8093 a R8097, R8170 a R8179) y corrige el orden de la sección 372. M1 = 551D40AD725A, conjunto de 35 vevs de R8173.

- **Clases (R10164, R10165, *symbolic*).** Los vevs dejan una simetría de orden 6 (3 sobre W, por 2) y 6 clases de campos neutros. L_i L_j H_u H_u: una sola entrada permitida, con potencias de cualquier signo. Q ligeros en tres clases: M M⁺ diagonal para up y down, V con ceros y unos (V_us = 1, V_cb = V_ub = 0).
- **Los 80 conjuntos (R10166).** Balancín con dos masas y ningún N sin pareja: 15. Dos Q en una clase: 21. Las dos cosas: 2, con QdL permitido. Suma de rangos (u, d, e, ν) ≤ 8; hacen falta 11. *Recontado al integrar.* Otros seis tienen dos masas y mezcla, pero les sobra un N: tercer neutrino de Dirac, del tamaño de un quark.
- **Fuerzas (R10160 a R10163).** Rango 2 de (ln J₁, ln J₂) en las 4 direcciones planas reales, 8 de 8. Descenso: solas, 0,17 en 1 de 8 (V = 1,5·10⁻¹¹⁸, cancelación de mil a uno en el octeto); con la cota del protón de dimensión 5, 0 de 8 (2,6 y 4,5). Con la masa del octeto elegida: 8 de 8 solas, 2 y 1 de 8 con el protón.
- **Búsquedas sin éxito (R10167, R10168).** Tres de los 15 (32, 30, 30 vevs): 0 de 96 con las ecuaciones tardías. Conjuntos de R8031 con el signo de R8100: 31 vevs, 0 de 12 a grado 8, 10 y 12, y QdL cúbico; 30 vevs, una ecuación de un término. No repetido a grado 13.
- **Notas en R8031, R8170, R8173, R8177, R8178 y R8179.**

*Alcance:* los 80 salen de 1925 de 3123 conjuntos con μ en K; ni la clase ni los puntos antiguos de M1 (paridad de materia, otra rama) quedan cerrados. La ruptura de supersimetría puede llenar los ceros: para los neutrinos, < 10⁻³ eV (*heuristic*).

**Regla de trabajo.** Antes de resolver un vacío, por clases: (1) dos Q ligeros en la misma; (2) dos entradas de L L H_u H_u y ningún N sin pareja.

## 377. R10080 a R10089: SU(5) × SU(2) de nivel 3 sin U(1) anómalo

Informe: `su5su2-b.md`. Continúa la sección 374.

- **Lista completa de subgrupos de cargas (R10080, R10081).** 55: 135 487, con 202 buenos; 56: 76 507, con 132. Protege el U(1) de SO(10), con la paridad de materia dentro; quedan tres νᶜ. Ningún estado cargado obligado a no pesar.
- **Relación (R10082, *symbolic*).** 2a + h = w, a + f + h′ = w, h + h′ = w ⟹ **3a + f = w**: con top, bottom y μ permitidos, QQQL también, si la simetría conmuta con SU(5). Vale para simetrías R. Salida: μ prohibida, o doblete y triplete en sectores distintos.
- **Ese U(1) no se rompe arriba (R10083, *numerical*).** En los 52 conjuntos que lo romperían, D = 0 enciende un producto cúbico con pendiente no nula.
- **Cuerda 56 (R10084 a R10087).** Seis puntos, F² + D² < 10⁻¹²³ con W hasta orden 6, un ajuste fino. Dos de tres octetos y tripletes a 0,03–0,26 (el informe decía 0,1–0,3); el tercero, con diez vevs. Fuerzas: ≥ 0,7 a 3 TeV; 3 de 6 se juntan con dos masas elegidas. Reservados: charm/top 0,30–0,82, strange/bottom 0,25–0,66: **fallan**.
- **221 (R10088, *symbolic*):** ningún subgrupo separa el Higgs y prohíbe udd. **219 = M29 (R10089, *numerical*):** en los 64 que prohíben udd, el octeto no pesa.

*Repetido al integrar:* las listas de 56, 219 y 221, las cuentas de QQQL y del cuarto U(1), los puntos con 60 cifras y las fuerzas.

## 378. R10100 a R10110: las ocho SU(5) sin supersimetría

Informe: `nosusy-flipped.md`. Continúa la sección 375 y **corrige R10009**.

- **Cinco distintas y tres imágenes (R10100).** Familias volteadas completas en A, C y D; k_Y = 17/3, 11/3 y, con un generador del SU(4) oculto, 5/3 (elegida entre 289) (R10101).
- **10 + 10bar (R10102, R10103).** Nunca comparten estado derecho. Solo C tiene 10(1) y 10bar(−1): suben a un lazo (+69,5, +34,6) y se frenan a nivel árbol. Ninguna dirección D- y F-plana neutra con un 10 encendido en A, C, D, a orden cuártico.
- **Mitades (R10104, *symbolic*).** Con h exacta, hacen falta tantos 10 como 5bar en cada mitad. Fallan A, C y E. No cubre instantones (R9886).
- **Pendientes mínimas (R10105):** −25,4 (rompe la carga), −35,0 (10 + 10bar, sin hipercarga), −9,1 (rompe el color), −58,4, −66,0.
- **Pares exactos (R10107 a R10110).** El de B cae hasta un taquión (x = 0,436–0,549), como el Higgs de M27. Los singletes de M27 suben (+101,7) y a 30° no hay taquión hasta x = 1,2: ser plano no basta para acabar en taquión.
- **Fallo numérico.** `nosusy_sixth_torus.py` redondeaba fases a siete cifras. Corregido. M27 y (105, 121, 183) no cambian: control de cola ≤ 0,006 en los dos.

| clase o cuerda | estado | motivo |
|---|---|---|
| M14 | candidato, el primero | `m14-vacuum`, en marcha |
| M2 | candidato | sin cambio |
| M1 | en reserva (era candidato) | R10164 a R10166 |
| 56 y su tipo; 55 y su tipo | en reserva | R10082, R10087; en la 55 no se buscó punto |
| 219 (M29), 221 | apartado | R10088, R10089 |
| ciclo de tres bloques E₆ | apartado como base | sin candidata |
| ocho SU(5) sin supersimetría | apartado | R10103, R10104 |
| sin supersimetría, giro (1/6, 1/6, 1/3) | en reserva | clase no cerrada |

**Vacíos buenos: ninguno.**

## 379. R10020 a R10024: el giro (1/6, 1/6, 1/3) con supersimetría, y M30

Informe: `sixth-susy.md`. Continúa la sección 371. **M30** = (0, 23, 37, 3, 15) (S1 en el informe); **M31** = (0, 18, 23, 8, 15) (S3). «S1» a secas sigue siendo el vacío de T3.

- **Listas (R10020).** E₈ × E₈ × E₆: 1137 desplazamientos, 341 con SU(3) × SU(2), 35 con tres Q netos, **0** con tres familias. N(E₆⁴) − A₂: 15 906 → 6503 → **2592** con tres familias → 936 con Q espejo y Higgs → 564 con k_Y ≤ 11/3. En pares (V, Y): 1225 → 1012 → 969 con D = 0 → 583 con fuerzas a masas libres → 25 con up cúbico → 12 con paridad. *Cortes:* 949 V con búsqueda de Y truncada, 416 con direcciones libres.
- **Rango uno (R10021).** Tipos cúbicos posibles: U₁U₂U₃, T₁T₂T₃, T₂T₂T₂, T₃T₃U₃. Rangos (u, d, e), con signos exactos y para una dirección genérica del Higgs (corregido en la sección 386): M30 **(1, 1, 1)**, M31 (1, 0, 1), (3, 10, 23, 8, 23) (1, 0, 1), (3, 10, 105, 8, 8) (1, 0, 0). En M30, Q = {U₁, U₂, T₂}: up por T₂T₂T₂, down por T₂T₃T₁. La paridad es una elección (1 de 34); con otra sale (1, 2, 1). *Repetido al integrar.*
- **Órdenes (R10022).** Todas las parejas pesan a orden finito; up ligeros a 6–8 vevs, down a 4–7, y a **uno** si H_u se mezcla. QQQL con los Q ligeros, 13 o más. μ con 6.
- **Fuerzas (R10023, *heuristic*).** 17 direcciones con D = 0 y masas atadas a los mismos vevs: (−2,2; 2,4; 3,2) a 1/α = 4,5. Coeficientes supuestos desde cuatro campos; búsqueda local.
- **Protón (R10024).** u u d e con cero vevs. Ninguna Z₃ gauge prohíbe a la vez QQQL y u u d e en M30 ni en M31.

*Alcance:* F = 0 término a término solo hasta cinco campos: **ningún vacío**.

## 380. R10120 a R10129: las clases R 61 y 69 de M14

Informe: `m14-vacuum.md`. Responde al «lo primero» de la sección 378 y corrige la lectura de R8261.

- **Prueba literal (R10120).** 46 y 44 campos, ningún U(1) de más, D = 0 en el Cartan, todas las parejas con masa permitida en W.
- **Rangos (R10121, *symbolic*).** Con toda pareja pesada por W: 61 → **(3, 3, 1)**, 69 → (2, 2, 1). Las matrices completas de R8261 dejan parejas fuera de W a mano. Es R8260: 1 + n_L + n_e − n_Q − n_d ≡ 0 (mod 3) no se cumple con todos los n nulos.
- **489 caracteres (R10122).** Ninguno (3, 3, 3); suma máxima (u, d, e, ν) = 10 de 11. *Recontado.*
- **Protón (R10123).** En la 61, udd, uude y QQQL ausentes de W a todo orden entre ligeros; QdL permitido.
- **Neutrinos (R10124).** Un balancín en los cuatro casos; mezcla de quarks permitida en todos.
- **F = 0 (R10125 a R10127).** Programa entero en coma flotante, vevs ≤ 0,35. Las tres Q a ≤ 7 vevs: incompatibles con F a grado 4. Familias a ≤ 7, Q y d a ≤ 14, F a grado 8: sin conjunto con H_u = 68.1 ni 24.1. Existen 22 vevs (V < 10⁻¹³⁸, grado 8, 7 de 14 parejas; se pierde a grado 9) y 25 vevs (V < 10⁻¹²¹, grado 9, 11 de 14, tercera Q a 0,5–5 GeV). **Sin certificado.**
- **A medias (R10129).** 26 vevs: protón pasa a m_S = 4·10¹⁰ GeV, fuerzas fallan por 3,7–3,9. 21 vevs: 6–7 órdenes de más en el protón con m_S = 5·10¹¹.

## 381. R10220 a R10229: masas ligeras por ruptura de la supersimetría

Informe: `light-masses.md`. Regla: clase s = w(1 − k) ⟹ k potencias de m_S/M (R8150). Las potencias de cada masa se leen en los menores, no en las entradas.

- **M14, clase 61 (R10220, *symbolic*).** up (0, 0, 0), down (0, 0, 0), leptones (0, 1, 1), ν (0, 1, 1). **udd con k = 1 y QdL con k = 0.**
- **Identidad (R10221, *symbolic*).** k(uude) + k(QQQL) = k(up) + k(up′) + k(down) + k(e) − 2k(μ) (mod 3).
- **Intercambio de un escalar d (R10223, *heuristic*).** λ′/(M m_S) < 8·10⁻³³ GeV⁻² ⟹ m_S > 3·10¹⁴ λ′ GeV. Con m_S ≤ 5·10¹¹: λ′ < 1,6·10⁻³. Ventana 1,3·10¹⁰–5·10¹¹ con λ′ ≈ 4·10⁻⁵: cinco números elegidos.
- **Tamaños sin elegir (R10224, *heuristic*).** Muon, ×2000 corto; electrón, ×150; protón, ×4500 de más. Control: el método falla ×300 en el top de M1. La conclusión descansa en las potencias.
- **Lazos (R10222).** Un cero por clases vuelve a salir en m_S/M.
- **M1 (R10226, *symbolic*).** 0 de 80 con todas las masas cargadas a k ≤ 1; udd y QdL prohibidos en 53. **Corrige la sección 376:** los neutrinos sí se llenan con k = 1; lo que cierra es up y electrón (k = 2).
- **Siete cuerdas (R10228, R10229).** 348 caracteres → 40 → 4. 16379E18B17C, carácter 1: falta un down; cuenta de ecuaciones −3. Por clases, su intercambio de d cuesta también una potencia: que quede lejos del límite es una estimación.
- **R10227.** Los conjuntos de 22 y 25 vevs no se salvan: la tercera Q pesa m_S²/M ≈ 50 y 300 GeV.

## 382. R10180 a R10192: la simetría que haría falta

Informe: `target-symmetry.md`. Corrige R8573, acota R8440 y R8572.

- **Relación por nivel (R10180, *symbolic*).** A(H_u + H_d) = B t: (1, 4), (54, 162), (10, 22), (27, 54), (16, 28), (22, 34), (7, 10) a k_Y = 5/3, 2, 8/3, 3, 11/3, 14/3, 17/3. La primera es R7360. *Repetido al integrar.*
- **Mínima (R10181).** Con μ neutro, sin parejas ligeras y udd, QdL, LLe fuera de W, hasta orden 6 solo **Z₄ᴿ**: materia 1/4, Higgs 0, t = 1/2. Bibliografía conocida.
- **Solo con el 3 (R10182).** Orden 9, t = 1/3, únicamente a k_Y = 2 y 3.
- **Grupo oculto puro (R10184).** Z₄ᴿ pide número de Coxeter impar. **M30 y M31 tienen E₆ (12): no pueden tenerla exacta.**
- **Origen (R10185, R10186).** En el punto E₆ los giros de Weyl que conmutan con el giro mueven W solo por tercios; W → −W pide −1 a la derecha con una involución izquierda que intercambie clases. La parte de orden 2 del 1/6 deja W quieta.
- **Cuerdas guardadas (R10187 a R10191).** 405 de 1225 con la involución; 0 de 217 medias vueltas (193 soluciones, 113 V) dan las clases; 0 de 47 hipercargas en orden 9.

| clase o cuerda | estado | motivo |
|---|---|---|
| M30 | candidato, el primero | R10021; faltan fuerzas, protón y vacío |
| M31; (3, 10, 23, 8, 23); (3, 10, 105, 8, 8) | en reserva | R10021, R10023 |
| giro 1/6 con supersimetría, N(E₆⁴) − A₂ | abierto | lista cortada en tres sitios |
| lo mismo sobre E₈ × E₈ × E₆ | apartado | R10020 |
| M14 | en reserva (era candidato) | R10121, R10126, R10220 |
| M14, clase 69 | apartado | R10121 |
| 16379E18B17C, carácter 1 | abierto | R10229 |
| M2 | candidato | sin cambio |
| Z₄ᴿ | resultado (objetivo) | R10181 |

**Vacíos buenos: ninguno.**

## 383. R10140 a R10146: las 43 cuerdas A₂³ por cargas

Informe: `charges-first.md`. Continúa las secciones 372 y 376; se apoya en R8240 y R8440.

- **Identidad común (R10140, *symbolic*).** μ = 4t + δ_d − δ_e + ε_Q + ε_d + 4ε_8 − ε_L − ε_e − ε_W. Con toda masa desde W, δ = ε = 0; con 3t = 0, μ = t: **permitido**. Excepción: t = 1/2, la media vuelta de M6 (una de las 43), a la que le sobra una ecuación (R7442).
- **Con tamaños (R10141, *symbolic* si los vevs miden exp(−X)).** w_μ = n_d − n_e + N_Q + N_d + 4N_8 − N_L − N_e − N_W: parejas con color más ligeras que las leptónicas, por 10¹³–10¹⁴ en total. Con m_S = 3 TeV y n_d = n_e, M = 3,6·10¹⁷ GeV (*heuristic*; es R8248 contado de otra forma).
- **Criba (R10142, *numerical*).** 43 = **20** + 18 (sin Z₃ protectora) + 3 (sin top cúbico: 18, CAE4CEBD2AE1, M10) + 2 (M14 y M11: U(1) de más o sin D = 0). *Recontado.*
- **Neutrinos (R10143).** Majorana pequeña y sin neutros netos: 27, 47, 36ABA3070535, M4, 847A0ABC2637.
- **M2 (R10144).** De siete conjuntos solo el de 19 vevs pasa mezcla y dos neutrinos; rangos (2, 3, 3), protón abierto.
- **Tamaños por cargas (R10145, *numerical*, sin certificado).** 847A0ABC2637, 0 de 2 clases; 36ABA3070535, la de 35 campos no. Lo demás, sin decidir a las tres horas; M4, sin mirar.

*Alcance:* «puede pesar» es a cualquier orden. Los topes antiguos a 8 o 10 campos de 36ABA3070535, M4 y 47 siguen en pie.

## 384. R10260 a R10268: m_S desde el grupo oculto

Informe: `hidden-scale.md`. Continúa las secciones 379 y 382. **Tamaños *heuristic*.**

- **Fórmula.** m₃/₂ ≈ P · 0,14 · (C/2) · e^(−2πkx/C) · M_P / √(x/2π), m_S = c m₃/₂, c de 0,01 a 100 sin calcular.
- **E₆ de M30 y M31 (R10260, *numerical*).** Nivel 1, T = 0, b = 36. SU(2)² × SU(4) no condensan ni en el caso más favorable.
- **M30 (R10261, R10262).** x ≤ 19,6 por la hipercarga sola. Con c = 1 las fuerzas se juntan solo a x ≤ 7,5 y m_S ≥ 4·10¹⁶ GeV, con once parejas o más por debajo. **M31 (R10263):** fallo mínimo 5,3; 3,6 con c libre.
- **56 (R10264, R10265).** Queda SU(3)₁ puro; m_S = 10¹²–2·10¹³ GeV; fuerzas, 3,4–5,3.
- **Roturas de E₆ (R10267, *symbolic*).** Orden 2: SU(6) × SU(2), SO(10). Orden 3: SU(3)³, SU(5) × SU(2), SU(6), SO(8), SO(10).
- **Tope del Higgs (R10268).** m_S < 5·10¹¹ GeV supone solo el Modelo Estándar por debajo: 105 de 105 muestras con 14 parejas ligeras o más dan λ > 0. **Acota R10223.**

## 385. R10300 a R10309: qué contenido oculto fija el acoplo

Informe: `dilaton-target.md`. Extiende R10184 y **corrige la lectura de R10266**. *Heuristic* salvo donde se dice.

- **Carrera (R10300).** Dos grupos, C₁ < C₂; el mayor, con T₂ ≥ 3(C₂ − C₁) de materia pesada, o b₂ ≤ 3C₁. Comprobado en 112 pares de grupos. Uno solo, o varios iguales, se escapa (R6712).
- **Ventana (R10301, R10302).** m₃/₂ de 10⁹ a 5·10¹¹ GeV y la materia de M30: C₁ de 2 a 6 (de 3 a 5 con holgura), x ≤ 13,3. x de 20 a 30 pide C₁ ≥ 7 y k_Y cerca de 5/3.
- **Mínimo (R10303, *symbolic*).** V = −3 m₃/₂² M_P², supersimétrico, estable en S. **La subida se supone.** Con una a mano, gauginos a 0,006–0,008 m₃/₂ (R10304).
- **Z₄ᴿ (R10305, *symbolic*).** A la vista nivel 1 o 3: C ≡ k (mod 2). A nivel 2: ningún grupo oculto puro de nivel 1 (ya en R8822 para nivel impar). Con nivel 1: SU(3) × SU(5) o SU(5) × SU(7).
- **U(1) anómalo (R10306, *symbolic*).** Incompatible con un grupo oculto puro.
- **Constante en W (R10307).** 2·10⁻⁵ a 2·10⁻⁹, unos 7 a 12 vevs de 0,2; C de 2 a 4; la Z₄ᴿ exacta la prohíbe.
- **Cuerdas leídas (R10308, R10309).** M30, M31, 56, (3, 10, 23, 8, 23) y (3, 10, 105, 8, 8): ninguna. E₆ → SU(3)³ cuenta como un condensado.

| clase o cuerda | estado | motivo |
|---|---|---|
| M30 | candidato, el primero | R10260, R10262, R10309: su E₆ debe romperse, y no basta |
| M31; 56; (3, 10, 23, 8, 23); (3, 10, 105, 8, 8) | en reserva | R10263, R10265, R10308 |
| M2 | candidato | R10144; sin Z₃ protectora y sin m_S propia |
| 27, 47, M4, 847A0ABC2637 | en reserva | R10143, R10145 |
| 36ABA3070535 | en reserva (era apartado) | su motivo valía hasta ocho campos; R10142 |
| m_S desde el grupo oculto; dos grupos; uno y una constante | abiertos | R10262, R10300, R10307 |

**Pliego para la próxima cuerda (con supersimetría).** (1) Una simetría exacta con W → −W, materia 1/4 y Higgs 0. (2) Dos grupos ocultos distintos, C₁ de 3 a 5 y T₂ ≥ 3(C₂ − C₁) pesada, los dos C impares si (1) es exacta a nivel 1. (3) Una familia pesada por estructura.

**Vacíos buenos: ninguno.**

## 386. R10320 a R10324: los acoplos cúbicos de M30

Informe: `m30-couplings.md`. Continúa la sección 379 y **corrige R10021**.

- **Segundo motor (R10320, *numerical*).** 448 de 448 campos, 640 de 640 cúbicos, rangos (1, 1, 1). Comparte con el primero el cambio del giro por ρ/6, comprobado con las trazas de seis potencias sobre el 78. De 66 paridades de su lista: 36 dan (1, 1, 1), 4 (1, 2, 1), 26 sin top. *Repetido al integrar.*
- **Todo cúbico vale ± g (R10321, *symbolic*).** Con el giro como desplazamiento, todo estado es una exponencial pura. W = g Σ ± ABC; la norma sale de W = √2 g f Φ₁Φ₂Φ₃ con f = 1/√2. A nivel árbol y en la escala de la cuerda: y_t, y_b, y_τ ≤ g; y_b² + y_τ² ≤ g², porque b usa H_d 154, 155 y τ usa 324, 325. Medido: y_t/g₃ de 0,52 a 0,90.
- **Bottom (R10322).** En S1a, S1b y S1c los H_d 154 y 155 pesan por términos de cuatro campos con coeficiente exacto no nulo: b sin masa hasta cuatro campos; t y τ, hasta g.
- **Enlace (R10323).** H_u 129: λ v302 (v372 H155 + v136 H324,5), con |λ| = 12,5123 en los dos. y_b/y_τ ≤ |v136|/|v372|; D = 0 lo deja libre. **b/τ no predicho.**
- **2 + 1 (R10324).** Dos Q son copias de un estado en los dos planos iguales; no hay u ni H_u sin torcer.

## 387. R10340 a R10343: direcciones de M30 con t, b y τ en un solo Higgs

Informe: `m30-direction.md`.

- **Base de las copias (R10340).** Con un plano por cambio de imagen, 108 términos de cuatro neutros en vez de 291; coinciden uno a uno con la regla fina de R10203.
- **Conjuntos (R10341, *numerical*).** D = 0, sin U(1) de más, F = 0 término a término hasta seis campos. D4 (19 campos): t, b, τ a orden 0, μ a orden 10, siguiente pareja a 5. D2 (20): 0, 1, 0; μ a 13. **No son vacíos:** quedan términos de siete y ocho campos.
- **Muestra (R10342).** 100 conjuntos: 34 con μ tres órdenes o más por encima de la siguiente pareja; 18 con t, b, τ a orden 0; los dos a la vez, uno. μ no está prohibida.
- **Protón (R10343).** u u d e entre los up ligeros: orden 5 en D4, 1 en D2. En D4 el up no pesa hasta orden 12 ni una pareja Q hasta 16.

## 388. R10200 a R10210: un desplazamiento más sobre M30 y M31

Informe: `sixth-shifts.md`. Continúa R10267. **M32** es allí «la cuerda 7/3».

- **Todo a la izquierda (R10200, *symbolic*).** Un desplazamiento que conmuta con el giro equivale a cambiar la red izquierda.
- **Listas (R10201, R10202).** Tres familias: 164 y 867 desde M30 (órdenes 2 y 3), 166 y 582 desde M31. *Cortes:* color y SU(2) de la madre intactos; a orden 3, además, un up cúbico; 7–9 % de búsquedas de Y truncadas.
- **Z₃ R exacta (R10203).** Rotaciones derechas de orden 3 que conmutan con el giro y giran W. u u d e de M30, de 268 a 96 términos: sigue abierto. **Completa R10024.**
- **R8260 no se traslada (R10204).** Rangos (3, 3, 3), todo en W y μ desde K: 1248 elecciones en M30, 1158 en M31. Un solo neutrino de balancín. Qué hipótesis falla, sin mirar.
- **Límite de t (R10205, *symbolic*).** Suma de las tres l + h = 2 (mod 3): no se pueden prohibir QQQL, u u d e, udd, QLd y μ en W y conservar Majorana. Supone nada más sin masa con color o carga débil.
- **E₆ (R10207).** SU(5) × SU(2) en 143, SU(3)³ en 27. Grupo oculto sin materia: solo E₆ o SO(10).
- **Balance (R10206, R10208 a R10210).** Ninguna pasa todo. La mejor, M32: k_Y = 7/3, sobra [1Q, 0u, 4d, 4e, 8H], SU(3) × SU(4) enteros con D = 0.

## 389. R10344 a R10346 y R10360 a R10369: M32, en reserva

Informe: `m32-vacuum.md` (y `m30-direction.md`, sección 6). **Supera el veredicto de `sixth-shifts` sobre M32.**

- **Motor (R10360, R10361).** 324 de 324 campos, 268 de 268 cúbicos. De 117 términos de cuatro neutros, 108 finitos y 9 redefiniciones. *Repetido al integrar.*
- **Fuerzas (R10367, *numerical*, un lazo sin umbrales).** Fallo ≤ 0,5 solo con m_S ≤ 8·10⁶ GeV, con todas las masas libres; 6,4 a 10¹¹ GeV. El sector oculto pide 10⁹–5·10¹¹ y el protón ≳ 10¹¹ (R10366), *heuristic*.
- **Filtro n_c = 2n_Q + n_u + n_d (R10368).** Mínimo a m_S = 10¹¹ GeV: 3,8; 7,4; 9,3; 10,5 para k_Y = 5/3, 7/3, 3, 11/3. Necesario, no suficiente. M32 tiene 6; M30, 24.
- **Lista corta (R10369).** m_S máximo: n.º 1 a 5, de 10⁶ a 1,2·10⁸; n.º 8, 4·10⁹; n.º 6 y 7, 9,5·10¹¹; M30, 8,6·10¹¹, a 10¹¹ solo con 1/α de 1 a 4.
- **B − L (R10362, R10363).** La paridad es parte de una B − L sin anomalía que todo neutro par conserva: U(1) de más y ningún Majorana. 888 paridades, 30 patrones: los 14 que conservan el top cúbico dejan un U(1); los otros 16 lo pierden.
- **Familia pesada (R10364, R10365).** Tres conjuntos con D = 0 y t, b, τ en un Higgs; F = 0 sin resolver. y_b = g, b/τ de 2,4 a 6 (medido, 0,59–0,77).

| clase o cuerda | estado | motivo |
|---|---|---|
| M30 | candidato, detrás de M33 y M34 (sección 390) | R10321, R10341; la frenan u u d e (R10343) y su E₆ |
| M32 | en reserva | R10363, R10367 |
| M31 | en reserva | sin cambios |
| hijas SU(5) × SU(4) y SU(6), n.º 4 y 5 | en reserva | R10369: m_S ≤ 1,2·10⁸ GeV |
| n.º 6, 7 y 8 | en reserva | tres o dos up a primer orden; μ en W en la 8 |
| S1a, S1b, S1c de M30 | apartados como descripción de la tercera familia | R10322 |
| D2 y D4 de M30 | en reserva | no son vacíos |

## 390. R10280 a R10292: el giro 1/6 en otras redes; M33, M34 y M35

Informe: `sixth-lattices.md` (cuerdas A, B y C). **M33** = N(D₄⁶) − A₂, V = (18, 15, 22, 45, 56, 3), k_Y = 5/3. **M34** = N(A₅⁴D₄) − A₂, (34, 3, 419, 254, 12), 31/15. **M35** = misma red, (41, 2, 262, 179, 1), 41/15.

- **Listas (R10280, R10281, *numerical*).** 195 838 desplazamientos en N(A₂¹²), 152 123 en N(D₄⁶), 248 655 en la parte con SU(5) oculto de N(A₅⁴D₄). Un solo up, sin cargas sueltas y k_Y ≤ 3,05: 320 + 404 + 322; con D = 0 y todo con masa, 254 + 205 + 162 = 621. *Sin probar:* k_Y > 3,05 (3435 cuerdas), Y con direcciones libres.
- **2 + 1 (R10282, R10283).** El reparto es del giro; que pese **un** up, una regla de cada cuerda. Q y u en el par de planos iguales y H_u solo: dos up iguales. **Precisa la sección 379.**
- **Fuerzas y paridad (R10284 a R10286).** 20 pasan con m_S = 10⁹ GeV; 59 tienen paridad con top cúbico, sin U(1) de más y con Majorana; las dos cosas, **M33 y M34**.

| | M33 | M34 | M35 |
|---|---|---|---|
| extra [Q, u, d, e] | [0, 0, 3, 0] | [0, 0, 6, 2] | [0, 0, 8, 3] |
| otras parejas con color (Y = 1/6) | 2 | 2 | 0 |
| n_c; mínimo a 10⁹ GeV | 5; 2,6 | 8; 4,3 | 8; 6,1 |
| m_S máximo (GeV) | 1,1·10¹¹ | 7·10¹⁰ | 10⁷ |
| 1/α a m_S = 10⁹ GeV | 20–26 | 10–18,5 | no se juntan |
| rangos cúbicos (u, d, e) | (1, 0, 0) | (1, 1, 0) | (1, 1, 0) |
| u u d e; QQQL directos | > 14 en 45 de 54; 4 | 1; 3 | 2; 2 |
| ocultos enteros | SU(2)⁴ | SU(5) × SU(2)² | SU(5) × SU(3) |

- *Al integrar:* m_S máximo y ventanas de 1/α con `m32_forces.py`, otro programa: coinciden. Las dos parejas de color con carga fraccionaria cuentan en n_c y no están en la lista [Q, u, d, e] del informe.
- **Protón de M33 (R10287).** Abierto el intercambio de d pares: QQd̄ sin vevs, QLd con uno.
- **Acoplo (R10292, *heuristic*).** Ninguna pasa además la carrera de la sección 385. En M33, 1/α de 20 a 26 pide C ≥ 7 (R10302) y solo quedan SU(2). A M34 le falta el compañero del SU(5). M35 (R10288) la pasa y falla en las fuerzas.
- **Z₄ᴿ exacta (R10289, R10290).** En dos hipercargas de (17, 1, 22, 86, 82, 0), N(D₄⁶), k_Y = 3. Una sin D = 0; otra con un U(1), nueve parejas sin masa y fuerzas a 12,7. **R10189 queda para N(E₆⁴).**
- **Hipercargas (R10291).** La búsqueda de `sixth_susy` pierde soluciones (2 de 25).

| clase o cuerda | estado | motivo |
|---|---|---|
| M33 | candidato, el primero | R10286; sin vacío; μ permitida, d pares, acoplo sin fijar |
| M34 | candidato, el segundo (**en reserva desde la sección 391**) | R10286; además u u d e con un vev |
| M35 | en reserva | R10288 |
| las otras 74 que pasan una sola prueba | en reserva | R10284, R10285 |
| las dos con Z₄ᴿ exacta | apartadas | R10290 |

**Orden de los filtros, desde hoy.** Fuerzas con m_S ≥ 10⁹ GeV; paridad con top cúbico que no deje U(1) de más; dobletes de b y τ en un mismo Higgs; después, vacío.

**Vacíos buenos: ninguno.**

## 391. R10420 a R10430: M34, en reserva; B + L gauge

Informe: `m34-base.md`. Continúa la sección 390 y **corrige R10286**.

- **Segundo motor (R10420, *numerical*).** 328 de 328 campos, 254 de 254 cúbicos, todos ± g (624 identidades). A cuatro campos, regla fina y coeficiente exacto coinciden: 23 de 23 neutros, 2 de 2 en μ, 15 de 15 en parejas d; diez productos con intercambio sin masa, sin calcular. *Repetido al integrar.*
- **Color obligado (R10426).** Seis valores dan masa cúbica a parejas con color (130, 133, 134, 314, 323, 324). Con los seis apagados, D = 0 tiene solución y D = 0 con F cúbica no (programa entero, sin certificado). El mayor tiene X ≥ 0,25: casi 10¹⁷ GeV. «F = 0» es aquí que ningún término cúbico quede solo.
- **Fuerzas (R10427, R10428).** Con esa pareja pesada y el resto libre, m_S ≤ 5·10⁸, 1,3·10⁹, 4·10⁹ y 9·10⁹ GeV si B + L se rompe a 10¹⁰, 10¹², 10¹⁴ y 10¹⁶ GeV. Con las masas de los órdenes (*heuristic*), fallo de 8,5 a 23 en 1/α para m_S ≥ 10⁹ GeV.
- **B + L (R10421 a R10423).** 44 de 46 valores pares neutros la respetan; 85 lleva −2 y 198, +2; D = 0 pide |v₈₅| = |v₁₉₈| = v. Sin anomalías: las de las familias las compensan tres parejas (1,2)₀ y seis de carga ±½, sin masa hasta que se rompe. u u d e pide 198; QQQL, 85. M_R = g v₁₉₈.
- **Límite, visto al integrar (R10430, *numerical*).** B + L no ve los términos con ΔB = −ΔL: u d d L H_u está permitido desde tres valores con 85 y 198 apagados (770 de 1134 elecciones hasta seis; u u d e y QQQL, ninguna). Lleva un H_u de más: v_H/M_s ≈ 3·10⁻¹⁶ (*heuristic*). Sin mirar su versión por intercambio.
- **Relación (R10429, *heuristic*).** (amplitud por u u d e o QQQL) × m_ν = κ y_ν² v_H²/(g M_s²), sin v. κ e y_ν sin calcular. v elegido. Encontrado en M34: no es una ley.
- **Higgs y d (R10424).** Hasta ocho valores, los 518 monomios de μ(49, 165) con el 115 son 115 por los de la masa de (192, 94).
- **Conjuntos A y X (R10425).** 18 valores, D = 0, sin U(1) salvo B + L, sin término F solo hasta cuatro campos; μ a orden 8 y 7. **No son vacíos.**
- **M32 (R10364 a R10366).** Tiene un U(1) anómalo (D = 0 pide ΣX p = −A/12) y sus puntos usaron 0: a repetir. Veredicto igual (R10363, R10367). M30 no lo tiene: traza 8·10⁻¹³.

## 392. R10380 a R10392: la regla de las fuerzas y la prueba de la U(1)

Informe: `forces-filter.md` (candidatas 1, 2 y 3 = **M36, M37 y M38**).

**Regla (R10380, *symbolic*; un lazo, sin umbrales, masas libres).** Con l = ln(M/m)/2π y p = w + ⅔c − y,

Σ p·l = A₂ + ⅔A₃ − A_Y + (k_Y − 5/3)/α.

p: Q +4; (1,2)₀ +1; (3,1) de Y = 1/6, +½; d, H 0; u, e −2; singlete de carga q, −2q². Quedan aparte las condiciones de color y débil. Amplía R9187, R9189 y R10368. *Los ocho valores, rehechos a mano al integrar; el fichero de datos, igual byte a byte.*

- **U(1) (R10383, *symbolic*).** Ninguna de más si y solo si las cargas de los campos encendibles, Y y las raíces sin romper tienen rango completo.
- **Majorana (R10392, *numerical*, al integrar).** Lo anterior **no** implica que LLH_uH_u esté permitido. Con U(1) anómalo, ΣX p = −A/12 mete −A en el cono de los campos encendidos y no +A. En M37, 4 de 128 paridades lo prohíben a todo orden: la carga está en el espacio generado y fuera del cono. El programa mira los neutrinos aparte; las listas valen.
- **Pasan (R10384, R10385).** 15 cuerdas de `sixth-shifts`, M30 incluida, y nueve de `sixth-lattices`. **Corrige R10286 («exactamente dos») y R10292.** Hasta 400 paridades por cuerda; N(A₂¹²), 800 de 5956.

| | M36 | M37 | M38 |
|---|---|---|---|
| V en N(D₄⁶) − A₂, k_Y = 5/3 | (17, 0, 9, 54, 26, 1) | (17, 0, 33, 25, 24, 3) | (18, 0, 37, 63, 110, 3) |
| extra [Q, u, d, H, e] | [0, 0, 5, 7, 0] | [0, 1, 4, 5, 1] | [0, 0, 9, 9, 0] |
| (1,2)₀ / (3,1) de Y = 1/6 | 4 / 4 | 6 / 2 | 8 / 0 |
| m_S máximo, masas libres (GeV) | 2,8·10¹¹ | 5,6·10¹¹ | 4·10¹² |
| rangos cúbicos (u, d, e) | (1, 1, 1) | (1, 0, 1) | dos up |
| primer obstáculo | t y b en Q distintos | sin b cúbico; órdenes y masas con paridades distintas | R10389 |

- **Dos grupos ocultos (R10388, R10389, *heuristic*).** M38 y (18, 0, 37, 78, 56, 3) conservan SU(4) × SO(8), pero los (1,2)₀ que ayudan llevan carga de SO(8): m_S de 10⁶ a 10⁷ GeV. **Condición nueva: las parejas que ayudan, neutras bajo lo que condensa.**
- **M33 (R10390, R10391).** 1/α ≥ 19,75 a m_S = 10⁹ GeV no casa con C de 3 a 5 (*heuristic*).

## 393. R10240 a R10246: W → −W en el punto A₂³ con un giro 1/6

Informe: `z4r-build.md`. Es la clase A₂³ (R6475, R6520, R7380) sin el segundo giro; **corrige `target-symmetry`**, que la daba por no construida.

- **Existe (R10240).** 28 297 clases de desplazamientos con SU(3) y SU(2) en 20 de 23 redes; 28 257 con media vuelta que las conserva.
- **No sale limpia (R10241, R10242).** 1838 con tres familias, 229 casos con k_Y ≤ 11/3; 207 examinados, **0** con materia ¼, Higgs 0 y parejas con masa de W. 19 mueven el marco del Modelo Estándar y 3 quedan sin decidir.
- **Por qué (R10243, *symbolic*, condicional).** De los tres puntos fijos de T4, la media vuelta cambia dos entre sí: sus clases difieren en ½. Son 51 casos. Con una copia por plano (108), d o L falla siempre.
- **Cinco con familias iguales (R10244).** Sobran dobletes de clase ½, que no sirven de Higgs (¼ + ¼ + ½ ≠ ½). Falta un par de clase 0.
- **M6 (R10246).** Ningún campo de más o de menos equilibra su cuenta: es una lectura de R7442, sin cálculo nuevo.
- **Sin mirar:** redes 17, 19 y 20; 3666 desplazamientos cuya media vuelta cambia los planos 1 y 2; 373 búsquedas de Y cortadas.

| clase o cuerda | estado | motivo |
|---|---|---|
| M33 | candidato, el primero | R10390; falta la prueba de R10426 |
| M34 | **en reserva** (era candidato) | R10427, R10428 |
| M36, M37 | abiertos | R10386, R10387; masas libres |
| M38 y su casi gemela | en reserva | R10389 |
| B + L gauge rota por un par de valores | abierto | R10421, R10430 |
| A₂³ con un solo giro 1/6 | en reserva | R10242; el informe decía apartado, pero el choque es con una petición nuestra |
| las cinco con familias iguales | abiertas | R10244 |

**Vacíos buenos: ninguno.**

## 394. R10400 a R10407: M33, en reserva

Informe: `m33-base.md`. Continúa la sección 390; **corrige el alcance de R10286** y contesta la pregunta que dejó R10426.

- **Segundo motor (R10400).** 334 campos y 212 cúbicos, iguales.
- **Top (R10401).** Con la paridad de `sixth-lattices` y los cuatro SU(2) enteros, D = 0 pide X₅₉ ≥ 3 y X₉₄ ≥ 3; el producto 59·94 da masa de cuerda a 184·237 y 185·236, los dobletes del top. *Repetido al integrar.*
- **Paridades (R10402).** 896 con top cúbico: 88 lo conservan con todas las parejas masivas y sin U(1), en 12 clases, todas con SU(2)⁴ roto.
- **Color (R10403).** Ninguna pareja con color obligada en las 12 clases (al contrario que M34). *Repetido.*
- **Fuerzas (R10406; R10407, *heuristic*).** 22 conjuntos: fallo de 6,3 a 11,9 a m_S = 10¹⁰ GeV con un factor 10 por masa. Las 32 parejas (1,1) de carga ±½ piden masa media 1,2·10¹⁷ GeV; los órdenes dan 2,5·10¹⁶ como mucho. **Corregido (secciones 401 y 402):** 1,1·10¹⁷ como mucho, y fallos de 5,4 a 10,6. A 10⁹ GeV el margen es 1,4 y no decide.
- **Protón (R10404, *symbolic*).** El intercambio de d extra da QQQL siempre. **Familias (R10405).** m_b = m_s a primer orden.

## 395. R10500 a R10507: k_Y por debajo de 5/3

Informe: `low-ky.md`. Un lazo, sin umbrales. **Condición (sección 399):** una sola masa para todas las supercompañeras; con gauginos a 3 TeV y cargas independientes, 1,60 a 1,70 (R10602).

| todas las supercompañeras a (GeV) | 3·10³ | 10⁷ | 10¹⁰ | 10¹² |
|---|---|---|---|---|
| k_Y sin parejas (R10500) | 1,40 | 1,34 | 1,31 | 1,29 |

- 1/α₂ − 1/α₃ = −1,7 a −1,0, sin depender de k_Y: hace falta alguna pareja con color. Coincide con R371 en el Modelo Estándar solo.
- **Suelo (R10501, *symbolic*).** e^c sin masa: k_Y ≥ 1.
- **Lo que se cortaba (R10502).** Dos filtros (sin fracciones sueltas; un solo u pesado) y las familias de hipercargas. Sin ellos: 55, 65, 59 y 0 hipercargas con k_Y < 1,665 y top cúbico en N(A₅⁴D₄), N(D₄⁶), N(A₂¹²) y N(E₆⁴). Mínimos 29/21, 46/33 y 1,450. 4/3 no aparece; 3/2, cinco veces y ninguna sirve (R10507).
- **B − L (R10504).** Sin romper en 255 de 255 paridades de 25 hipercargas. Observado en esas tres redes; no vale en N(A₄⁶).
- **M39 (R10505, R10506).** V = (29, 1, 289, 338, 17) en N(A₅⁴D₄) − A₂, k_Y = 7/5. Conjuntos de 10 a 29 valores con D = 0. Fallo a 10¹⁰ GeV en la cota favorable, 0,5 (M33, 4,3); con tamaños de D = 0, 0,46 a 10⁷ y 1,18 a 10¹⁰.
- **M40 (R10503).** V = (32, 2, 55, 44, 3), k_Y = 7/5, todas las fracciones confinables; tres (1,2) de Y = ±1/6 sin masa. R2448 (Astra) da la razón.

## 396. R10540 a R10549: M41 y M42

Informe: `low-ky-2.md` (L1 y L2 = **M41 y M42**).

- **M39, apartada (R10540 a R10542).** ⟨Ñ⟩ ~ m_S: protón a salvo por esa vía, neutrinos de GeV. QQQL por intercambio de d pide m_S²/m_f ≳ 2·10¹¹ GeV. Sin carácter de orden 3 ni 9; R2446 llega a lo mismo en orden 3 con otro código.
- **Gauginos a 3 TeV (R10543).** El k_Y sin parejas sube a 1,44–1,46. *Repetido.*
- **N(A₄⁶) − A₂ (R10544).** Color en el primer A₄, SU(5) oculto entero en el segundo: 634 316 desplazamientos, 449 hipercargas, 309 contenidos, 173 con D = 0, 3 con paridad y al menos dos Majorana.

| | M41 | M42 |
|---|---|---|
| V | (10, 0, 108, 24, 162, 1) | (15, 0, 175, 112, 102, 6) |
| k_Y; oculto | 67/45; SU(2) × SU(5) × SU(4) | igual |
| valores; X mínimo | 32; 1,5 | 32; 2 |
| fallo, todo a 10⁹ GeV (factor 10) | 0,59 | 1,04 |
| fallo, m_S = 10¹⁰ y m_f = 3·10³ (factor 10 / 3) | 0 / 0,45 | 0 / 0,76 |
| Yukawas up, medianas | 0,55 / 0,23 / 0,001 | 0,59 / 0,23 / 0,0008 |
| neutrinos (eV) | 5300, 290, 0,007 | 120, 12, 10⁻⁵ |
| m_S²/m_f por el protón (GeV) | ≳ 4·10¹¹ | ≳ 1,1·10¹² |

- **Obstáculo (R10547, *heuristic*).** Dos términos a primer orden, con el mismo valor delante y los mismos productos de momentos, en up, down y leptones. La diferencia de la tabla es solo del sorteo de coeficientes; la corrección que los separa es del 4 %.
- **Visto al integrar (R10549, `low_ky2_planes.py`).** Q y u de los dos términos están en el sector de cargas derechas (1/3, 1/3, 1/3), con un solo H_u; las terceras copias, en (1/6, 1/6, 2/3) o (1/2, 1/2, 0). Hermana de R10283. El filtro que `low-ky` quitó, «un solo u pesado», es el que habría parado a las dos: hay que reponerlo **sin** el de las fracciones.
- **Último U(1) (R10546).** Solo se rompe sin términos F solos si W llega a grado 6: cancelación de un cúbico con uno de grado 6, sin resolver.
- **Límites.** Sin F = 0. 31 de 80 parejas de M42 (30 de 86 en M41) sin término hasta tres valores: se les supuso uno de cuatro. μ sale a 10¹³–10¹⁴ GeV y se cancela a mano.

## 397. R10440 a R10448: qué cuesta guardar al protón. La simetría residual de Astra

Informe: `b-plus-l.md`. p = X(QQQL), h = X(μ), Yukawas neutros, N familias.

- **Anomalías (R10440, *symbolic*).** Débil N p/2, color −N h/2, hipercarga −N p/2 − 4N h/3. Con h = 0, las parejas de más han de llevar carga **débil** y ser quirales bajo X. El color no lo pide la anomalía: lo piden las fuerzas.
- **Green–Schwarz (R10441, *symbolic*).** Con N = 3 y un par de Higgs: h = −¾p, débil = hipercarga = 9p/8, así que k_Y = 1. Las familias solas darían 5/3. *Rehecho a mano.*
- **Relación (R10442; R10443, *heuristic*).** Si un valor v hace neutros u u d e y N N, u d d L H_u es neutro siempre (explica R10430), y τ_p/m_ν² no depende de v. Con M34: ventana a m_S = 10⁹ GeV, ninguna a 10⁵.
- **Intercambio (R10444, *symbolic*).** X(QQd̃) + X(QLd) = p + X(masa). Masa con +p: la amplitud va con v. Con −p y QQd̃ neutro: como 1/v (M37).
- **Búsqueda (R10445 a R10447).** 696 cuerdas de entrada; al integrar: 111 paran antes de probar una paridad (67 sin D = 0 con los grupos enteros, 44 con cargas no confinables). 56 con X, 47 con el intercambio abierto, solo M34 lo cumple todo salvo las fuerzas. Las listas de entrada no están en el repositorio.
- **Qué pedir (R10448).** De 113 conjuntos mínimos, Q (−p), u (+p), d (+p): log₁₀ m_S máximo 11,9, 11,4 y 10,7 con k_Y = 5/3, 31/15 y 7/3 (M34: 10,6, 8,9 y 8,4), a v = 10¹² GeV. Aritmética, no espectros.
- **Astra (R2443 a R2448, suyos).** X = 3B − 9L rota por ±18: Majorana permitida, ΔB múltiplo de tres en estados ordinarios también por intercambio, y N_f múltiplo de tres con parejas de suma ±18. Teoría de campos. En cuerdas: ninguna la tiene entera; M40 lleva la parte de orden 3 con 15 valores, D = 0 y sin fuentes F analíticas a ningún grado, y esa parte prohíbe las tres masas de R10503. Es la salida a la parte cara de R10440: que ninguna potencia de v compense al protón.

| clase o cuerda | estado | motivo |
|---|---|---|
| M42 | **candidato, el primero** | R10545; primer obstáculo, R10547 |
| M41 | en reserva | R10547, R10548 |
| M39, M40 | apartados | R10540; R10503 |
| M33 | **en reserva** (era candidato) | R10401, R10406. El informe decía descartada: la cota es *heuristic* |
| M30, M2 | candidatos, sin cambio | |
| M36, M37 | abiertos | esperan a `colour-24`; M37 con el intercambio abierto |
| V (18, 12, 72, 15, 52, 3) y V (18, 15, 22, 32, 110, 3) | en reserva | R10447; R10446 |
| k_Y < 5/3 | abierto, donde se trabaja | R10500, R10502 |

**Vacíos buenos: ninguno.**

## 398. R10480 a R10487: el cuarto de vuelta exacto con un desplazamiento más. M45

Informe: `z4r-shift.md`. Continúa la sección de `z4r-build` (R10240 a R10246). Clases: materia 1/4, Higgs 0, W 1/2.

- **Qué sale (R10480).** Cinco cuerdas madre de un giro con las tres familias iguales y ningún Higgs protegido (R10244). Un desplazamiento más de orden 3, con giro derecho (1/3, −1/3, 0) o sin él: **once** cuerdas limpias, nueve de la primera madre y dos de la quinta. 0 violaciones en todos los contactos de tres campos.
- **Precisión.** M6 y el contenido 10 ya la tenían (R7384, R7440, R8288), sin contacto cúbico para ningún quark up.
- **Fuerzas (R10481).** Siete con m_S ≥ 10⁹ GeV, un lazo y masas libres. Ningún k_Y < 5/3 en lo leído (R10486).
- **M45 (R10482).** Fila 159, k_Y = 5/3, oculto SU(4) × SU(2) × SU(2)₄. D = 0 con 39 valores y sin U(1) de más; un solo up cúbico; fuerzas hasta 2,5·10¹¹ GeV con sus parejas cúbicas a la escala de la cuerda.
- **Dónde cae (R10483; R10484, *heuristic*).** W → −W pide un grupo oculto puro de número de Coxeter impar (R10184). SU(4) → SU(3), y a ese SU(3) le quedan cuatro tripletes de carga ±½ frente a cuatro antitripletes neutros: ninguna masa tiene carga cero, a ningún orden.
- **F = 0 (R10485).** Dos ecuaciones más que incógnitas, como mínimo. Una paridad más las iguala y quita las masas de una familia down. Es una cuenta, no una prueba.
- **Límites.** Listas de las madres 2, 3 y 4 cortadas (1350, 736 y 267 hipercargas con 5/3); sin giro, solo la quinta (R10487, 37 casos); 20 casos sin decidir. **No es una exclusión.** Sigue en `z4r-mothers`.

## 399. R10461, R10462 y R10600 a R10607: la relación entre k_Y, las masas y μ

Informes: `colour-24.md` (sección 2) y `mass-relation.md`. Extiende R8240.

**Hipótesis:** los valores tienen cargas independientes. Entonces existe λ lineal con λ(pᵢ) = ln|vᵢ| y todo término mide exp(−λ).

1. Se suma λ sobre los campos con color, y sobre los de carga eléctrica: salen los determinantes de las masas, potencias de μ y las parejas de más.
2. Las parejas mueven las fuerzas con los mismos pesos. Se sustituyen por lo medido y se cancelan, **salvo sus coeficientes**.
3. T₃ = −ln(det Y_u det Y_d) − 3 ln(1/μ) + P₃; T_em = −(8/3) ln det Y_u − (2/3) ln det Y_d − 2 ln det Y_e − 6 ln(1/μ) + P_em.
4. Anomalías iguales por nivel: **1 + k_Y = T_em / T₃** (R10600, *symbolic*). No hace falta D = 0, al contrario de lo que decía `colour-24`.

*Rehecho a mano* con gauginos a 3 TeV, μ = 1 TeV, m_S = 10¹⁰ GeV, x = 20 y tan β = 2, en potencias de diez: color 7,95 + 9,61 − 44,06 + 88,86 = 62,35; eléctrica 21,19 + 6,40 + 18,67 − 88,12 + 208,38 = 166,54; k_Y = 1,671. Con gauginos a 1,6·10⁶ GeV: 170,35 / 68,35, k_Y = 1,492.

- **Control (R10601).** Cuatro cuerdas con masas formales: k_Y recuperado con 5·10⁻⁷.
- **Lo que pide (R10602, R10603).** Gauginos a 3 TeV: k_Y de 1,60 a 1,70. Al revés, para m_S de 10⁸ a 10¹¹ GeV: 5/3, de 0,3 a 6 TeV; 67/45, de 5·10⁵ a 3·10⁶ GeV; 7/5, de 2·10⁷ a 3·10⁸; 31/15 y 3, ninguna.
- **Corrige** el consejo «k_Y por debajo de 5/3» de `colour-24` y la lectura de R10500 (1,40 a 1,29): valen con una sola masa para todas las supercompañeras.
- **α₃ = 0,116 ± 0,003** con 5/3 y gauginos a 3 TeV: no se apunta como predicción.
- **Todas las relaciones (R10604).** 130 términos, 16 cargas, 114 relaciones, nueve clases. La escala de los neutrinos no sale de ninguna que guarde la paridad de materia.
- **Protón (R10605; R10606, *heuristic*).** QQQL · uude · μ² = Y_u Y_u Y_d Y_e: los campos de los dos lados son los mismos. Con μ ligera y valores menores que 1, QQQL directo está prohibido.
- **D = 0 (R10607).** Entonces la parte común de la anomalía es Σ X ln(1/v).

## 400. R10520 a R10526: una lista hecha a medida. M43 y M44

Informe: `guarded-build.md`. Giro (1/6, 1/6, 1/3), cuatro redes menos A₂, top cúbico y una pareja Q de más con u + d o d + d + e.

| prueba | cuerdas |
|---|---|
| fuerzas a 10⁹ GeV, masas libres | 400 |
| paridad con top cúbico | 136 |
| D = 0 | 116 |
| sin U(1) de más | 42 |
| con un X que prohíba QQQL y uude | 7 |
| y todas las parejas con masa | 0 |

- **Guardas (R10523, R10524).** De las siete, D = 0 rompe X en cinco y en dos quedan ocho parejas sin masa. Simetría de orden 3 (idea de Astra, R2443 a R2445): 18 cuerdas, 5 con top y D = 0, todas con un U(1) de más; diez sin decidir.
- **M43 (R10521).** V = (18, 0, 52, 34, 51, 2) en N(D₄⁶) − A₂, k_Y = 5/3. 82 valores con D = 0. Con los tamaños buenos (sección 402): fallo 0,00 a 10⁹, 0,51 a 10¹⁰ y 0,82 a 3·10¹⁰ GeV con factor 10; 1,5 a 10⁹ con factor 3. *Segundo motor repetido: 368 campos y los mismos 264 cúbicos.*
- **M44 (R10522).** V = (17, 0, 43, 23, 72, 3): 0,29 a 10⁹ y 0,59 a 10¹⁰.
- **Protón (R10525, *heuristic*).** Una pareja d par queda ligera y pide m_S de 3·10¹⁴ a 10¹⁷ GeV con coeficientes 1. Los conjuntos se eligieron solo por las fuerzas. Sigue en `m43-proton`.
- **k_Y < 5/3 con pareja Q (R10526).** Tres cuerdas, ninguna sirve.

## 401. R10460 y R10463 a R10466: las 24 cuerdas de `forces-filter`

Informe: `colour-24.md`. Búsqueda parcial, cerrada antes de terminar.

- **Ninguna pasa con holgura (R10460).** Con masas por órdenes, solo la hija de M31 con k_Y = 2 entra en 0,5 a 10⁹ GeV, y con un factor 10 por masa.
- **M36 y M37 (R10463, R10464).** Con los grupos que confinan enteros, D = 0 obliga a valores que la F cúbica prohíbe: 64 de 64 paridades en M37, 74 de 74 en M36 (lista cortada). Rotos, fallan por 0,6 y 1,8.
- **Un truco (R10465).** En esa hija de M31, un valor se lleva uno de los dos up cúbicos a una pareja pesada con un anti-u impar. Por probar en M42 y M43.
- **M33 (R10466, *heuristic*).** La cota de R10407 pasa de 2,5·10¹⁶ a 1,1·10¹⁷ GeV.

## 402. R10640 y R10641: escalas libres y el factor 4,4

`first_value.py`, al integrar. Una masa con n valores mide 1,94·10¹⁷ g² √X₁ por el producto, sobre **los otros** valores, de 0,317 g √Xᵢ. En los informes de M33, M39, M41 a M44 el factor 0,317 g iba también en el primero: 1/(0,317 g) = 4,36 con g² = 4π/24.

| | valores | rango de cargas | escalas libres | antes | ahora |
|---|---|---|---|---|---|
| M41, 10¹⁰ GeV y gauginos a 3 TeV, factor 3 | 32 | 14 | 18 | 0,44 | 0,04 |
| M42, lo mismo | 32 | 14 | 18 | 0,77 | 0,00 |
| M43, todo a 10¹⁰ GeV, factor 10, tamaños elegidos otra vez | 82 | 18 | 64 | 0,14 | 0,51 |
| M44, todo a 10⁹ GeV, lo mismo | 42 | 16 | 26 | 0,46 | 0,29 |

Neutrinos medianos: M41, 1200 y 67 eV; M42, 29 y 2,7 eV. Con tantas escalas libres, la sección 399 no obliga aún a ninguna.

| clase o cuerda | estado | motivo |
|---|---|---|
| M42 | **candidato, el primero** | dos familias iguales, neutrinos, μ a mano |
| M43 | **candidato** | protón, poco margen en las fuerzas, dos up iguales, neutrinos derechos muy ligeros |
| M30, M2 | candidatos, sin cambio | |
| M45 | en reserva | R10483, R10484 |
| M44, M41, M34, hija de M31 con k_Y = 2 | en reserva | |
| M36, M37 | en reserva (eran abiertos) | R10463, R10464 |
| M33, M38 y su gemela, M39, M40 | apartados | R10406; R10460; R10540; R10503 |
| cuarto de vuelta exacto con un desplazamiento más | abierto, donde se trabaja | faltan tres madres |

**Vacíos buenos: ninguno.**

## 403. La ley 26 → 10 → 4: qué está en marcha

Centro desde el 29 de diciembre (`CONSTRUCCION.md`). Notación: energías de vacío por dirección; una dirección transversal son un bosón y su fermión.

| paso | primera excitación | deuda por dirección | cociente | D |
|---|---|---|---|---|
| 1 | 1 | 1/24 | 24 | 26 |
| 2 | 1/2 | 1/24 + 1/48 = 1/16 | 8 | 10 |
| 3 | 1/6 | 1/24 + 1/48 + 1/72 + 1/144 = 1/12 | 2 | 4 (hipótesis) |

Cuatro informes: `core-mode`, `core-order3`, `core-two`, `core-bridge`. Un autor cada uno, sin revisión externa; al integrar se han vuelto a correr sus programas y coinciden. El tercer paso **no** es todavía una ley: el giro está impuesto.

## 404. R10740 a R10750: la regla de los pasos y dónde se acaba

`core_order3.py`. Un campo libre con modos desplazados t de vuelta tiene energía e(t) = −1/24 + t(1 − t)/4 si es bosón y −e(t) si es fermión (por dirección real).

**Regla (R10740).** Girar 1/p más y cambiar de tipo multiplica e por 1/p. Giro a giro, solo p = 2 y 3; para 5 y 7, solo en promedio sobre los giros.

- p = 2: bosón −1/24 → fermión −1/48.
- p = 3: bosón −1/24 → fermión −1/72; fermión −1/48 → bosón −1/144.

**Límites.**
- El operador S que lleva 1/24 y 1/48 a 1/72 y 1/144 cierra un álgebra N = 2 con c = 6, pero lleva índice de espacio-tiempo: no puede imponerse como ligadura (R10741).
- Los cuatro términos solos dan D = 6, con el fermión de 1/3 (R10742). D = 4 pide además dos planos (1/6, 1/3) de energía cero (R10743, R10744).
- La trialidad de SO(8) con (−1)^F genera A₄, sin elementos de orden seis (R10745). La regla de suma de las clases W, A, Ā tampoco es trialidad (R10750).
- El número crítico sigue en 15 = 6 + 3 + 6: los fantasmas no fijan D = 4 (R10747), y fantasmas libres de orden tres no devuelven la gravedad (R10749).

## 405. R10700 a R10712: qué es la excitación de 1/6 y por qué se pierde la gravedad

`core_mode_*.py`, sector torcido (1/6, 1/6, 1/3), vacío NS −1/6.

- El estado sin masa es el modo **fermiónico del plano de 1/3**. Los dos modos bosónicos de 1/6 y el taquión se eliminan (R10700). Con el fundamental de Ramond, de una helicidad, forma un multiplete quiral (R10701).
- Que el vacío sea menos el primer modo fermiónico equivale a t₃ = t₁ + t₂, la condición de supersimetría: **no singulariza 1/6** (R10702).
- Primer nivel masivo: 1/√6 del primer nivel de la cuerda, en dos copias, una por plano de 1/6 (R10705).
- La helicidad la fija el lado derecho; la carga, el izquierdo (R10706, R10708). M43: Q, u, 2 d, L, e netos. M30: 2 Q̄, 2 d̄, 2 ē.
- Acoplos cúbicos de esos estados: solo 1/6 + 1/3 + 1/2 = 1; 130 de 264 en M43 y 234 de 640 en M30 (R10707).
- **Primer fallo (R10712).** Si el tercer paso congela c = 8 a peso 1/3, como 26 → 10 congela 16, quedan tres clases, W (+1/3), A y Ā (0). Sobrevive un multiplete quiral y el vector sin masa se va a +1/3.

## 406. R10720 a R10729: por qué queda un plano quieto

Dos argumentos distintos.

**La cuenta de Astra (R2449, suya).** Sobre los elementos de orden seis sin medias vueltas, exigir que el primer modo fermiónico pague el vacío y que ningún bosón cueste menos deja (0, 1/6, 1/6, 1/3). Lo segundo no es una condición de consistencia: T⁴/Z₆ no la cumple. Lo primero, solo, admite (1,1,1,3)/8, sin plano quieto (R10724).

**R10722, R10723, R10729.** Un giro de Spin(8) que fija un vector en cada espinor está en el toro de G₂, y deja 8, 4 o 2 direcciones quietas, nunca 6 ni 0. Con las dos clases de supercarga, {S, Q} = p obliga a un plano quieto común a todos los sectores.

> **Principio de selección (R10729).** Heterótica, lado derecho girado por las potencias de un solo giro que conserva una supercarga de cada clase, y materia con cargas distintas de las de su antipartícula de igual helicidad ⇒ dos direcciones quietas, las dos grandes: D = 4.

La última hipótesis es un hecho observado. Usa R2451, de Astra. No es una deducción de D = 4 desde la consistencia: 10 y 6 son consistentes, sin esa materia.

**Límites.** El gravitón viene solo del sector sin girar, y al 1/6 la relatividad no le obliga a no tener masa (R10721). El plano de 1/3 puede crecer sin límite en M30, M31, M42 y M44; en M36 y M41 ningún campo no torcido da una dirección plana; los de 1/6 no la tienen en ninguna de las siete (R10726, R10727).

## 407. R10760 a R10772: los tres pasos, en fuerzas

`core_bridge.py`. **Es la pieza central.**

**Dentro de E₈ (R10764, simbólico).** El producto de los ciclos de 2, 3 y 6 es conjugado de exp(2πiY), con Y la hipercarga de SU(5). Los ciclos pares llevan la fase exp(πi/d) que los mete en SU(d) (precisión de Astra, R2452, en su rama). Ella encuentra también que es la única clase de orden seis de E₈ con energía 5/12 por bloque (suyo, preliminar).

| paso | elemento | queda | aparece | vacío izquierdo |
|---|---|---|---|---|
| 1 | 1 | E₈ | – | −1 |
| 2 | su cubo, de orden 2 | E₇ × SU(2) | la débil | −1/2 |
| 3 | él mismo, de orden 6 | SU(6) × SU(3) × SU(2) | el color | −1/6 |

Solo con la parte de orden 3, su cuadrado, queda E₆ × SU(3). El doblete de quarks siente los dos primos, y su hipercarga es 1/6. La cuenta del vacío: 1/8 + 2/9 + 35/72 = 5/6 y −1 + 5/6 = −1/6. Rehecha a mano.

**La cuerda (R10765, R10766).** Izquierda E₈ × E₈ × E₆, el elemento en los dos E₈; derecha (1/6, 1/6, 1/3). Vacío −1/6 en los dos lados, 692 campos quirales, sin anomalía ni taquión. El número de sector es la clase de SU(6): 6 · 15 · 20 neutro es 1 + 2 + 3 = 6.

**Los planos (R10760 a R10763).** Entre las rotaciones de red de tres planos con vacío −1/6 solo (0, 1/3, 1/3) y (1/6, 1/6, 1/3) son supersimétricas. La red de los cuatro planos intercambiables de Leech, A₂ × D₄, no admite el giro; A₂⁴ dentro de E₈ sí: gira un plano e intercambia los otros dos.

**Primer fallo: las familias.**
- Fuerzas en los dos bloques (niveles 2, 2, 10/3): cargas enteras, y el intercambio de los bloques deja **cero familias netas** (R10768).
- Fuerzas en un bloque, k_Y = 5/3: 18 Q netos, con cargas desplazadas −a/6 en el sector a (R10767). Cargas enteras en un bloque pedirían k_Y = 17/3.
- En toda cuerda de este giro sin giro izquierdo hay como mucho dos copias iguales: tres familias piden dos orígenes, 2 + 1 (R10769). Aquí son sextetes 2 + 1 y solo el solitario, del sector 1, tiene masa de primer orden (R10770).
- El cambio de marco de R10763 tiene los cuadrados de la mezcla tribimáxima. Sin enlace con leptones establecido, y esa mezcla con θ₁₃ = 0 está excluida (R10772, heurístico).

| | impuesto | deducido | contraejemplo o fallo |
|---|---|---|---|
| regla de los pasos | girar y cambiar de tipo | 1/48, 1/72, 1/144; solo 2 y 3 | D = 6 con los cuatro términos solos |
| un plano quieto | heterótica, un giro, dos clases de supercarga, materia observada | D = 4 | sin la materia, 10 y 6 |
| fuerzas | E₈ × E₈ × E₆ y dónde actúa el elemento | SU(2), SU(3), hipercarga | familias |
| gravedad | congelar c = 8 | materia quiral | se pierde el gravitón |

## 408. R10560 a R10567 y R10642 a R10644: M41 y M42, apartados

**Corrección (R10642; refuta R10545 y R10546, sustituye R10548).** La condición D = 0 tiene una ecuación por cada generador oculto, no solo por los de Cartan. Con todas, ningún conjunto par de M41 o M42 rompe el último U(1): (L H_u)² tiene carga 4 y las masas de Majorana quedan prohibidas. Segundo código, al integrar: `root_d_term.py`. En cada una queda exactamente un U(1), que solo sienten dos cuartetes (+1) y dos anticuartetes (−1).

- D = 0 fuerza además el valor que hace charm = top a primer orden (R10561), y no hay ū ni Q̄ que se lleven una copia (R10563).
- **Regla de las copias (R10562, simbólico).** Un desplazamiento añadido que conmuta con el giro conserva o quita juntas dos copias con igual momento izquierdo y sector.
- En 1784 filas con k_Y ≤ 1,665, M41, M42 y N1 son las únicas que rompen B − L, y solo por la parte de cargas (R10564). R10544 pasa de tres cuerdas a dos.
- M46 y M47 (k_Y = 3/2): una familia pesada, sin cargas sueltas; B − L intacta (R10565) para toda paridad de orden dos del toro (R10680).

## 409. R10580 a R10586, R10644 a R10646 y R10660 a R10663: M43 y sus hijas

- **Corrección.** Hay conjuntos con la parte de cargas de D = 0 que cumplen fuerzas (0,5, factor 3) y protón a 10¹⁰ y 3·10¹⁰ GeV, con gauginos y higgsinos cerca de 3 TeV (R10580). Pero los 18 guardados encienden dos componentes de un mismo multiplete oculto; en el final, la parte de raíces de D no es cero (R10644; tamaños 2,0 y 4,9 en `root_d_term.py`). **«Fuerzas y protón juntos» no está establecido.**
- Con SO(8) oculta entera y D = 0 completa hay conjuntos con una escala libre, ninguno con cero (R10645). El mejor cumple el protón y falla las fuerzas por 1,76 (R10646).
- Las 384 paridades dejan los mismos tres Q y tres u, con dos quarks up iguales (R10582). Son copias (R10660).
- Hijas con un desplazamiento de orden 3: 9187 filas (R10661). En las primeras 1894, 21 cumplen por cargas paridad, neutrinos, parejas con masa y B − L rota, y 19 tienen un solo quark up pesado (R10662; recuento en la sección 416). Ocho de 16 conservan SO(8) o SO(10) oculta (R10663). Falta la parte de raíces de D = 0.
- C1, hija de M46: k_Y = 5/3, por cargas todo menos 88 estados fraccionarios sin confinar (R10681).

## 410. R10620 a R10624, R10647 y R10648: la simetría Z4R

359 espectros de las madres 2, 3 y 4 con SU(3) o SU(5) oculta compensada carga a carga (R10620). En la madre 4, 52 de 132 examinadas: ninguna con Z4R limpia, diez sin decidir (R10624). Madres 2 y 3, sin mirar. M45: su SU(3) con cuatro sabores confina con W = 0 (R10623, heurístico); su único caso con D = 0 completa rompe la SU(4) (R10647), y ninguno conserva una SU(3) (R10648).

| clase o cuerda | estado | motivo |
|---|---|---|
| ley 26 → 10 → 4 | **abierto, centro del trabajo** | gravedad, familias y un principio que imponga el giro |
| cuerda de R10765 | en reserva | familias |
| M43 | candidato, como laboratorio | dos up iguales; fuerzas con D = 0 completa |
| M30, M2 | candidatos, sin cambio | |
| M42, M41, N1 | apartados | R10642, R10561 |
| hijas de M43, C1 | abiertas | parte de raíces de D = 0 |
| M45, M46, M47 | en reserva | R10647, R10680 |
| Z4R con un desplazamiento más | abierto | madres 2 y 3 |

**Vacíos buenos: ninguno.**

## 411. La ley en su mejor forma (R10844 a R10849, R10909)

`core_left.py`, `core_nosusy.py`. Repetidos al integrar. Un autor, sin revisar.

1. Cuerda cerrada: 24 a cada lado, D = 26.
2. Electrones: exp(2πiJ) = −1 pide una operación de orden 2. Un lado recibe compañeros en la hoja de mundo, D = 10. Impuesto: que el espín 1/2 nazca de ellos.
3. Quarks: un lado con compañeros tiene c = 3(10 − D)/2 interno, 9 en D = 4 y menos por encima. SU(3) con tripletes pide 8/2 + 8/4 = 6, SU(2) con dobletes 3/2 + 3/3 = 5/2, U(1) 3/2: **10** (Dixon, Kaplunovsky y Vafa, leído en hep-th/0108230; cuenta rehecha). El otro lado se queda con 24 (R10844, R10845).
4. Cargas distintas a igual helicidad (violación de C): D = 4 por R8220/R8380, sin supersimetría, o por R10729 con un solo giro que conserva las dos supercargas. Ninguna de las dos rutas pone condición al lado izquierdo (R10849).
5. Giro (0, 1/6, 1/6, 1/3): impuesto. Tres maneras de llegar, y ninguna lo deduce de un hecho observado:
   - el vacío más bajo de los nueve giros supersimétricos (R10847);
   - sin supersimetría, giro solo derecho y vacío más bajo entre cuarenta (R10907); sin lo primero gana (1/6, 1/6, 1/6), con −1/4;
   - **Astra, R2454 (suyo, en su rama):** generador de orden vectorial seis, un estado NS sin masa con un oscilador positivo y sin momento interno, violación de C y generador cíclico único (R2451) ⇒ (0, 1, 1, 2)/6 y vacío −1/6. Sin supersimetría y sin fijar el vacío. El orden y ese estado son hipótesis.

En todo D = 4 con supersimetría derecha, espacio + compañeros + carga común = −1/6 y la materia cuesta 1/(2·3) (R10848). **(1/6)/(1/12) = 2 es una comprobación**: repartir 1/24 entre dos direcciones usa que son dos. Ningún hecho probado pide los dos primos en el giro: (1, 1, 2)/4 y los de orden 8 dan 24 familias netas en la construcción estándar (R10846).

## 412. R10780 a R10793: el final de la escalera y la carga común

- B(a + k/p) = −B(a)/p obliga a que p divida a 6k²: 0 → 1/2, 0 → 1/3, 1/2 → 1/6, 1/3 → 1/6 y nada más (R10780).
- V₈ − S₈ = W χ₁ + A χ₃ + Ā χ₃̄. El campo cúbico de R10710 es la carga común de los tres planos (R10782); A − Ā = −η θ₁ cuenta materia menos antimateria, y los escalares se cancelan (R10785).
- Completar W, A, Ā con un solo lado tiene solución única, la supercuerda de D = 10 (R10783). Con los dos, 9 = 1 + 8 y los 8 no son únicos (R10784).
- El vector sin masa solo está en el sector 0, la materia en los seis. El sector torcido implica el no torcido: gravitón y materia de 1/6 en la misma cuerda (R10788).
- **Giro solo derecho.** |R*/R| divide a det(1 − g): 1 para (0, 0, 1/6, 1/6), sin red a ningún desplazamiento (R10789); 3 para (0, 1/6, 1/6, 1/3), R = E₆ e izquierda = Niemeier menos A₂ (R10790). **No es condición de la ley:** M1 tiene rango 18, gira la izquierda con orden 2, y cumple D = 4, tres familias y c = 0, 0, 0 (R10840). Con un solo giro y sin tamaños neutros, la izquierda gira con orden 2 como mucho (R10841).

## 413. R10900 a R10912: sin supersimetría

- Ramond da 0 plano a plano: el fermión sin masa no fija D, y 3/8 = (10 − D)/16 es D = 4 reescrito (R10900). En la carga común la materia gasta (m − 2)²/(8m), 1/24 solo con m = 3 (R10901).
- q = ±1/2 si y solo si los giros suman un entero (R10902). Contraejemplo a que tengan que sumarlo: R9591, con 3/2.
- Higgs entre dos fermiones de la misma mitad de h: |q| = 1, gasta 1/6. De mitades distintas: 0 (R10903).
- **Primer fallo (R10906).** «La materia cuesta 1/6» cae: en 610, 7 de los 8 acoplos up permitidos usan q = 0. En M27 los 740 estados escalares gastan 1/6 (R10905).
- Con tres planos girados, un escalar sin masa, sin momento de red ni osciladores bosónicos, existe si y solo si el giro mayor es la suma de los otros dos o los tres suman 1; ambos admiten q = 1 y dejan un espinor quieto (R10911). Un Higgs así daría el 1/6. Hueco: Higgs no torcido, con momento, o de una potencia que gira dos planos. Con media vuelta el primer modo positivo no paga nunca el vacío (R10912).
- El vacío −1/6 permitido a la derecha en la mitad 1 es un taquión posible, que solo quita la izquierda (R10908). La ley no dice nada de la energía del vacío a un lazo.

## 414. R10800 a R10812: el tercer paso en los dos lados

| potencia | ciclos izquierdos | vacío izq. | sueltas | vacío der. | quietas der. |
|---|---|---|---|---|---|
| 1 | 24 de 1 | −1 | 24 | −1/2 | 8 |
| g³ | 8 de 1, 8 de 2 | −1/2 | 8 | **0** | 4 |
| g² | 6 de 1, 6 de 3 | −1/3 | 6 | 0 | 2 |
| g | 2 de 1, 2, 3 y 6 | −1/6 | 2 | −1/6 | 2 |

- **Primer fallo:** el orden 2 del generador no es el que trae los fermiones (R10800).
- Estado 1/6 × 1/6. En E₈ × E₈ × E₆: 36 puntos × 2 osciladores = 72 = (3, 2; 6) + (6; 3, 2), quiral, sin desplazamiento añadido; 612 de 692 campos sin conjugado (R10804, R10811). En A₂¹¹: los dos osciladores son los neutros del octeto de SU(3) a nivel 6, y el contenido es autoconjugado (R10802).
- (puntos)² × det I = 3888 en las dos, con det 3888 y 3: no las une ninguna dirección plana sin torcer (R10805).
- En A₂¹¹ el oscilador neutro sin masa y la quiralidad se excluyen (R10810). Las tres copias iguales vienen de la fase cúbica de g⁶ (R10808, R10809).
- **R7922, título corregido:** «vectorial» vale para las cargas de la red fija.

## 415. R10860 a R10871: qué puede ser grande

- Momento continuo conservado = quieto en los dos lados (R10860). Tamaños neutros: 24 × 2 = 48 en el plano quieto, 0 en los girados solo a la derecha (R10864).
- Cerrar el plano quieto es consistente a todo tamaño (R10863): **«quieta» implica «puede ser grande», no «es grande»** (R10865).
- Un plano girado igual a los dos lados puede ser grande como cono: el par (0, 0) es su propia órbita modular (R10862). Corrige la frase de `core-two`.
- 2 + 2 = 4 (encuentros) y 2 + 24/12 = 4 son cuentas independientes: 3, 3, 3 frente a 25, 9, 3 (R10866). La dinámica está discutida en la bibliografía.
- Movimiento interno más ligero: α′M²/4 = 2/3, a todo valor de los 48 tamaños (R10870).

## 416. Impuesto, deducido y estados

| | impuesto | deducido | contraejemplo o fallo |
|---|---|---|---|
| D = 10 en un lado | espín 1/2 de compañeros en la hoja | 8 direcciones | – |
| el otro lado, 24 | fuerzas en la cuerda cerrada, acoplo débil | 10 > 9 | D-branas, sin cubrir |
| D = 4 | violación de C observada e hipótesis de R8220 | 2 direcciones, 3 planos | solo con violación de P: R8382, R8383 |
| 1/72 + 1/144 | orden seis y un estado NS (Astra), o vacío más bajo | los ángulos | orden 4 y 8 dan materia de una mano |
| grande | expansión inicial | – | plano quieto en un toro de cualquier tamaño |

| clase o cuerda | estado | motivo |
|---|---|---|
| ley 26 → 10 → 4 | **abierta, centro del trabajo** | causa del paso 5; familias |
| giro solo derecho | en reserva | clase útil, no condición |
| tercer paso en un solo lado | descartado | R10783 |
| cuerda E₈ × E₈ × E₆ | abierta | familias |
| permutación de A₂¹¹ | en reserva | sin quiralidad propia ni color |
| M1 | abierta, laboratorio | R10840; siguen sus dos neutrinos sin masa |
| M43, M30, M2 | candidatos, sin cambio | |

**R10662, recuento cerrado: 19 y 2.** El contenido 156 estaba contado por la paridad guardada como mejor. Con la que conserva su SO(8) tiene un solo quark up pesado.

## 417. La ley con el (1 + 3) literal (R10920 a R10929)

`core_top.py`, `core_split.py`. Repetidos al integrar. Un autor, sin revisar. Lado derecho libre, sector antiperiódico.

1. Cuerda cerrada, D = 26. 2. Electrones: un lado baja a 8 direcciones, D = 10. 3. Quarks: el otro conserva 24.
4. **Giro de orden 3, él solo.** Por dirección, con su compañero: quieta −(1/24 + 1/48) = −1/16; girada 1/3, +(1/72 + 1/144) = +1/48. Un tercio exacto, y 4/p − 1 = 1/p solo con p = 3. Vacío de un sector con giros de 1/3: −(D − 4)/12. Es cero si y solo si hay una quieta por cada tres giradas: **8 ÷ (1 + 3) = 2** (R10928).
5. Con cargas distintas a igual helicidad (R8380) y un solo generador, dos o más planos quietos no valen (R2451, de Astra, con cualquier fase): queda D = 4 y aparecen 1/72 y 1/144 (R10929). Sin supersimetría, orden 6 ni estado sin masa. **Impuesto: el orden 3 y que actúe solo.** Contraejemplos sin él: (0, 1, 1, 2)/4 y R9591.

**Puente de Astra al 2 (suyo, #130; lista rehecha en la prueba).** Si g² tiene orden 3 y vacío 0, queda un plano quieto. Los giros de g son 1/6 o 1/3: (1, 1, 1), (1, 1, 2) y (1, 2, 2) sobre 6. Sobre espinores, orden seis pide suma par: solo (1, 1, 2)/6, vacío −1/6. Los otros tienen orden 12 y vacíos −1/4 y −1/12. Sin giro izquierdo, det(1 − g) = 1, 3 y 9 en rango 6 y solo el segundo tiene red: el orden seis en espinores no es allí una hipótesis más (R11029).

| potencia | vacío | lo que ve |
|---|---|---|
| 0 | −1/2 | 1/24 y 1/48 |
| 1 | −1/6 | los cuatro términos, sumando |
| 2 | 0 | los cuatro, compensados: 2 × 1/16 = 6 × 1/48 |
| 3 | 0 | 1/48 y 1/24, de la media vuelta |

- **El top no fija la potencia del Higgs.** Acoplos directos: 0-0-0, 0-3-3, 1-2-3 y 2-2-2 (R10920). M30: 2-2-2, vacío 0. De 844 casos guardados con up directo, 128 lo tienen en la 1 y 48 solo ahí (R10923; listas elegidas). Con exp(2πiY) en los dos E₈ y las fuerzas que deja, no cabe un doblete sin color en la potencia 1 (R10922).
- M27 no contradice R2455 de Astra: sus cargas ya son fraccionarias sin girar (R10924).
- R10913 a R10915: el único estado observado que podría ser el de R2454 es el doblete de Higgs, y no está obligado a estar en el sector del generador. En M27 el up usa el de la potencia 3.

## 418. El 2 y el 3 desde las fuerzas (R10880 a R10891, R11026 a R11031)

- El elemento de orden mínimo de E₈ que deja SU(3) y SU(2) separados tiene orden 6 y es único, exp(2πiY) (R10885; lista rehecha en el diagrama afín). Única también por energía: R2452, de Astra.
- Una potencia que actúa solo a la izquierda devuelve las 480 cargas de E₈ × E₈ (R10886). Con el elemento en los dos E₈, sin giro izquierdo, un generador y fuerzas finales iguales a su centralizador: giro derecho de orden 6, (1, 1, 2)/6 o (1, 2, 3)/6 (R10888). *(Integración 61: en la red E₆ las dos son la misma cuerda, sección 423.)* (1, 4, 5)/12 es la misma cuerda que la primera hasta donde se ha mirado (R10887). Dos Q iguales sin girar eligen la primera (R10889).
- **Segunda ruta a D = 4 (`core_three.py`, R11026).** Impuesto: supercuerda a la derecha, exp(2πiY) en los dos E₈ y nada más a la izquierda, ninguna potencia sola a la izquierda, sin taquiones y un plano de espacio. D = 10: una potencia queda sola. D = 8 y D = 6 con orden múltiplo de 6: o no hay red, o taquión (R11028: −1/6 y −1/3 en (1/2, 1/6); −1/4 y −1/3 en (1/2, 1/3)). Con el 2 solo como signo de los espinores, taquión de −1/2 (R11030). D = 4 con (1, 1, 2)/6: ninguno, si se conserva la supersimetría (R11031). Ni supersimetría ni violación de C son entradas.
- *Integración 61:* esta ruta es solo de exp(2πiY). Con otra izquierda D = 6 cabe (sección 424).
- **Hacen falta los dos primos.** Con uno solo hay D = 6: H − V = 432 − 188 = 544 − 300 = 244 (R11027; controles).
- **Primer fallo:** las cargas observadas no obligan a ese elemento. M20 y M21 giran con orden 3, y R180 es D = 6 con otro. Astra encuentra por su cuenta los taquiones de −1/6 y −1/3; su certificado está pendiente.
- **Corrección:** «el vacío más bajo» no tiene razón física (R10891). Cambia R10847 y R10907 en lo que se lee de ellos, no en sus listas.

## 419. Pareja y suelta (R10881 a R10884, R10960 a R10970)

- 1/72 + 1/144 = 1/48 en energía; los estados son otros (R10880). Simetrías de E₆ que conmutan con (1, 1, 2)/6: SL(2,3) × Z₃, 72; una pareja de planos y uno suelto. Los tres vacíos del sector 2 se parten en 2 + 1 (R10882).
- Los conmutadores son el grupo de los cuaterniones, que no toca los campos sueltos (R10960). A todo orden en sueltos: pareja × suelto = 0 y pareja × pareja = dos masas iguales (R10961; 62 + 63 tablas exactas de cuatro campos).
- (1, 1, 1)/3 da (m, m, 0); (1, 1, 2)/6, (M, 0, 0) o (M, m, m); (1, 2, 3)/6, libre. **Una pesada y dos ligeras: permitido, no obligado** (R10964). M30, a favor (R10965). M43, contraejemplo (R10966). 27 de 334 cuerdas no tienen Q en pareja (R10968).
- **R10583 corregido:** a·b = 0,006, no 0,18 (R10967). Los órdenes publicados con `m33_orders.py` son cotas inferiores (R10969).

## 420. Tres familias (R10820 a R10832)

Segundo programa para los 692 campos: 612 netos, iguales peso a peso (R10820). Lecturas con W² = 4, niveles 1 o 2.

| operación | familias completas con cargas enteras |
|---|---|
| g = exp(2πiY) en los dos E₈ | 6, 12, 18, 24 |
| pares de R2453 (Astra) | 0; los de g; 0; 4 (el asimétrico); 2, 4, 8 |
| g y h de orden 3 | entre 1 y 10 y otros hasta 24; **tres en 30 de 57 clases** |

- Cargas enteras: W² = k_Y/2 + 2k₃/3 + k₂/2 par. A nivel 1, SU(5) o k_Y ≥ 17/3; a nivel 2, k_Y/k₂ = 5/3 sin SU(5) (R10823).
- Lectura común: 12 de 441 con tres; dos conservan los tres vacíos. En ninguna hay campo ligero que una las copias (R10825, R10826).
- **M48:** vacíos −1/6, −1/3, −1/2; Q = 2 + 1 sin espejo *(en 4 de 12 lecturas; integración 61, sección 423)*; solo la suelta con masa a primer orden; D = 0 de Cartan deja el Modelo Estándar. Falla k_Y = 17/3. **M49:** k_Y/k₂ = 5/3, triplete oculto, sin espejo; ningún Q con masa a primer orden y vacío de g² nulo. F = 0 sin comprobar en las dos (R10828 a R10831).
- **Impuesto:** h y la lectura. **Selector de Astra (R2457, R2458, suyos, a posteriori):** coste 1/3 de h en las tres piezas, tres vacíos, un E₆ entero y bloques distintos dejan h y su inversa, que son las dos de la lista de 12.
- **Correcciones.** R10768: el cero es de una lectura. R10769: tres familias pueden nacer en un solo sector si son un triplete oculto.

## 421. Reglas, predicciones y estados (R10940 a R10953)

- Exacto en la serie de lazos: potencias, suma 0 módulo 6 (R10940); es una carga de las fuerzas en M30, M43 y M27 (R10941); la rompe un valor neutro de potencia no nula (R10942). W, A y Ā suman módulo 3 solo con tres campos (R10946, corrige a `core-mode`).
- A nivel árbol, familias en una mitad: Q Q Q L y u u d e prohibidos como contactos; quedan los mixtos (R10947). Un solo Higgs para up y down deja los cuatro a cero (R10948).
- **No se ha encontrado predicción universal que un experimento pueda desmentir.** M30 permite u u d e en W y una hija con el mismo giro lo prohíbe (R10951). Prueba condicional: p → e⁺η sobre p → e⁺π⁰ de 0,001 frente a 0,32, compartida con la unificación (R10952, R10953).

| | impuesto | deducido | contraejemplo o fallo |
|---|---|---|---|
| D = 4, 1/72 y 1/144 | giro de orden 3 solo; dato: C violada | 8 ÷ (1 + 3) = 2 | (1, 1, 2)/4, R9591 |
| orden seis | de g en vectores y espinores (Astra), o exp(2πiY) y sus fuerzas | (1, 1, 2)/6, −1/6 | M20, M21 |
| tres familias | h y la lectura | número neto | k_Y (M48), masas (M49) |
| una pesada, dos ligeras | en qué sector cae cada campo | nulos y masas iguales | M43 |
| tamaño del plano quieto | expansión inicial | – | R10863 |

| clase o cuerda | estado | motivo |
|---|---|---|
| M48, M49 | candidatos, laboratorio | fila anterior |
| exp(2πiY) con (1, 2, 3)/6 | en reserva | control |
| par asimétrico | en reserva | cuatro familias |
| M27 | apartado, sin cambio | sirve de laboratorio |
| M30, M43, M2 | candidatos, sin cambio | |

## 422. Una cuenta para los tres pasos (R11020 a R11025)

`core_three.py`. **Quietas = 24 × (energía negativa sumada sobre las maneras de cerrar el toro) ÷ (número de maneras que no se anulan)** (R11020). Una operación de orden primo p = 2 o 3 multiplica las maneras por 1 + p.

| lado | maneras | energía negativa | quietas |
|---|---|---|---|
| 24 bosones | 1 | 1 | 24 |
| con compañeros | 1 + 2 | 1 | 8 |
| y (0, 1, 1, 1)/3 | (1 + 2) × (1 + 3) | 1 | 2 |
| y (0, 0, 1, 1)/3 | 12 | 2 | 4 |
| y (0, 1, 1, 2)/6 | 36 | 3 | 2 |
| y (0, 1, 1, 2)/4 | 12 | 1 | 2 |
| bosones en ciclos 1, 2, 3 y 6 | 12 | 4 | 8 |

- Es una identidad. Lo que elige es «energía negativa total 1», que se impone; (0, 1, 1, 2)/4 la cumple sin el 3 (R11021). De los nueve giros, solo esos dos no tienen sector girado bajo cero (R11023). M30 y M43 lo tienen y son consistentes. *(Integración 61: es una frase sobre la escritura, sección 425.)*
- Con 24 bosones y orden 2 × 3 sin sector bajo cero: 2, 4, 6 y 12 direcciones de orden 1, 2, 3 y 6, única (R11022). Sin espín.
- El 3 de las clases es el número de planos; el giro de tercios es el único que trata igual los tres y sus mezclas, y su fase es la clase (R11024). Va de D = 4 al 3, no al revés.
- **Corrección:** R9591 tiene dos clases, no tres (R11025).

## 423. Comprobación independiente (R11000 a R11009)

`core_check*.py`. Otro agente de la misma línea, deducciones propias y un tercer programa. Ningún otro modelo lo ha revisado. Repetido al integrar.

- **Quarks contra compañeros, confirmado y reforzado (R11000).** Sitio en D = 4: 9. Solo caben los niveles (1, 1) y (1, 2), y el doblete pesa 1/3 + 1/4 = 7/12 o 1/3 + 3/16 = 25/48, más que 1/2. Sin hipercarga. Original abierto: SLAC-PUB-4282, (4.10). Cuerda cerrada, acoplo débil, D ≥ 4.
- **D = 10 y 6 fuera, confirmado (R11001).** Entrada: los campos sin masa de mano izquierda no son iguales a su conjugado bajo las fuerzas. Medido en 4D: compatible, no explicativo.
- **Orden seis, confirmado (R11002).** El centralizador tiene rango completo y no tiene U(1), así que el orden es la marca del nodo, 6, y divide al del giro. Cubre los órdenes 4, 7 y 8.
- **CORRECCIÓN: tres escrituras de una cuerda (R11003).** En la red E₆:

| giro derecho | vacío derecho del primer sector | vacío izquierdo |
|---|---|---|
| (1, 1, 2)/6 | −1/6 | −1/6 |
| (1, 2, 3)/6 | 0 | −1/6 |
| (1, 4, 5)/12 | −1/12 | −1/6 |

  Mismos estados, masas y cargas a todos los niveles (hasta norma 3 uno a uno, y argumento modular de peso 5). **Interacciones sin comparar.** El −1/6 derecho y el reparto derecho 1/72 + 1/144 son de la escritura. R10889 y R2454 (Astra) eligen ahí una escritura, no una cuerda. En A₂ + D₄, (1, 2, 3)/6 sí es otra cuerda.
- **Familias, confirmado (R11004 a R11006, R11009):** 692 campos, 612 netos; tres netas con cargas enteras en M48 y M49; g solo, 6, 12, 18, 24 o ninguna.
- **CORRECCIÓN en M48 (R11007):** 2 + 1 en 4 de 12 lecturas; triplete oculto en 8. **En M49 (R11008):** toda lectura alcanzable con campos ligeros tiene seis octetes de color o tripletes débiles como poco.

## 424. Las fuerzas solas no dan D = 4 (R11080 a R11087)

`core_anyleft.py`. Giro derecho (0, 0, 1, 1)/3 en A₂ + A₂, un generador de orden 3, sin giro izquierdo.

| izquierda | H − V | cargas eléctricas | dobletes Q a una mano, y con cargas opuestas |
|---|---|---|---|
| elemento de M20 | 288 − 44 = 244 | con mitades | 1 y 1 |
| elemento de c 36 | 294 − 50 = 244 | enteras | 1 y 1 |

- Sin taquión, anomalía factorizada, color y débil en factores simples distintos (R11080, R11081). Regla: un SU(3) oculto a nivel 1 ortogonal a V pasa a ser dos direcciones; los niveles difieren en 1 (R11082).
- **Corrige la sección 418:** la segunda ruta vale solo para exp(2πiY) (R11083). R11026 no cambia.
- **Cadena más corta (R11086):** supercuerda a la derecha (impuesta) y un doblete de quarks izquierdo sin compañero izquierdo de cargas opuestas (observado, R11084). D = 10, 6 y 2 caen por CPT con cualquier izquierda; D = 8, por R10729 o por R8220, cada uno con sus hipótesis. No explica (1 + 3), ni el 2 y el 3.
- El orden 2 × 3 no está obligado por separar las dos fuerzas (R11087).

## 425. La ley pedida a los dos lados, y su alcance (R11040 a R11056)

`core_one.py`, `core_one_writing.py`. Para p primo: quietas × (1 + p) ÷ 24 = 1 − p × E (R11040): E ≥ 0 da un techo.

**Teorema sobre escrituras (R11041).** Supercuerda a la derecha; una operación con (a) el mismo orden en los dos lados, (b) las mismas direcciones quietas, (c) ninguna potencia que gire direcciones empieza bajo cero (el signo solo empieza en −1/2 a la derecha, R11068). Soluciones: orden 2, D = 10; orden 2 × 3, D = 4. Con bosones a los dos lados y sin operación, D = 26. (b) es lo más fuerte: E₈ × E₈ no la cumple en su escritura corriente.

| izquierda, orden 2 × 3 | giran con orden | energía |
|---|---|---|
| 2 | 1 | −2/24 = −1/12 |
| 4 | 2 | +4/48 = +1/12 |
| 6 | 3 | +6/72 = +1/12 |
| 12 | 2 × 3 | −12/144 = −1/12 |

- **Alcance: es sobre cuerdas que se pueden escribir así, no una ley de la cuerda** (R11053, R11054). Totales 3/36, 2/24 y 12/144 para la misma cuerda. En los estados que la supercuerda conserva, todos los sectores de las tres escrituras empiezan en 0. No cuenta contra M30.
- **Lo que no depende de la escritura (R11055, R11056):** V + V′ = 24 + (1 + p) × F, si nada girado está bajo cero. 744 + 744 = 24 + 3 × 488; 744 + 312 = 24 + 4 × 258. Para 2 × 3, V′ = 24 + 12 F₁ − 4 F₂ − 3 F₃ + V. Vale en cualquier D y también para el 5: **no da D = 4**. Teorema relacionado: arXiv:1910.04947, solo resumen.
- **M50, «signo y tercios» (R11049, R11050):** SO(16) × SO(16) en el toro con tercios en los tres planos y en los dos E₈. SU(6)² × SU(2)⁴ × U(1)², sin supersimetría, sin taquión a nivel árbol para ningún tamaño del toro, números netos múltiplos de 3, tres familias netas con cargas enteras en algunas lecturas. **Falla:** SU(6)² es demasiado; k_Y = 17/3; energía a un lazo, en la sección 434. El estado sin masa paga 0, no 1/6.
- Con (1, 1, 2)/6 a la derecha: 1, 2, 4 o 5 familias (R11051). Una izquierda que no baja de cero excluye taquiones girados con cualquier derecha (R11052).

| | impuesto | deducido u observado | contraejemplo o fallo |
|---|---|---|---|
| un lado en 24 | cuerda cerrada, acoplo débil | quarks: 7/12 o 25/48 | D-branas no cubiertas |
| D = 4 | supercuerda a la derecha | dato: débil distingue Q y anti-Q | sin el dato, R11080 y R11081 |
| tres frases a los dos lados | (a), (b), (c) | D = 10 o D = 4 | depende de la escritura |
| 1/72 + 1/144 a la derecha | la escritura (1, 1, 2)/6 | – | (1, 2, 3)/6 y (1, 4, 5)/12 |
| los cuatro términos a la izquierda | exp(2πiY) en los dos E₈ | la lista de estados (sección 426) | M20; M50, donde se cancelan |
| tres familias | h, o los tercios en los tres planos; la lectura | número neto | k_Y (M48, M50), masas (M49) |

| cuerda | estado | motivo |
|---|---|---|
| M50 | candidato entonces, laboratorio; en reserva en la sección 435 | fallos de arriba |
| M50 con (1, 1, 2)/6 | en reserva | no da tres |
| M20 y c 36 en D = 6 | apartadas | controles |
| M48, M49 | candidatos entonces; apartados en la sección 431 | con lecturas corregidas |

## 426. Qué son 1/72 y 1/144 (R11060 a R11070)

`core_invariant.py`, repetido al integrar. Con exp(2πiY) en los dos E₈, solo a la **izquierda**.

- Clase de los dos sextetes, a carga de E₆ cero, por escalones de 1/6 desde −1/6: 36 × (1, 2, 7, 16, 39, 80, …). Es el producto de ocho torres, y solo de esas: **dos de cada paso 1, 1/2, 1/3 y 1/6** (R11060; serie rehecha en la prueba). Una torre de paso s tiene frecuencias s, 2s, 3s… y empieza en −s/24.
- 1/72 es la huella de una torre de paso 1/3; 1/144, de una de paso 1/6. Hay dos de estas, y 36 × 2 = 72 estados cargados sin masa (R11061).
- **La ley en una frase:** primer escalón = suma de los pasos ÷ 24 (R11067).

| paso | pasos de las torres | primer escalón |
|---|---|---|
| 1 | 24 × 1 | 24 ÷ 24 = 1 |
| 2 | 8 × (1 + 1/2) | 12 ÷ 24 = 1/2 |
| 3 | 2 × (1 + 1/2 + 1/3 + 1/6) | 4 ÷ 24 = 1/6 |

- **Qué es contabilidad:** el reparto entre giro y desplazamiento. Un E₈ tiene 48 escrituras y todas suman 5/12 (R11062). Los 16 pegados E₈ × E₈ posibles dan la misma lista (R11063).
- **La derecha se retira:** con supersimetría a ese lado ningún estado tiene energía derecha negativa (R11064). También son de la escritura las maneras de cerrar, «una quieta por cada tres» y el camino 24, 8, 2.
- **M50 es otra lectura (R11065):** 1, −2, −3 y 6 torres; 1/24 por clase; suma 0. La materia paga 0.
- La cuenta de fuerzas no contiene los pasos 1/3 y 1/6 (R11066).
- **Primer fallo:** el 2 del tercer paso sale igual en D = 6. Coincide con las dos direcciones del espacio y no las deduce. *Resuelto en la sección 430: en esta cuerda es una coincidencia, 8 − 3 − 3.*
- La pareja de planos solo se ve en (1, 1, 2)/6: 72, 36 y 12 simetrías en las tres escrituras (R11070). Las dos copias iguales sí son de la cuerda.

## 427. Por qué 2 × 3: torres, longitud y un cuanto (R11220 a R11232)

`core_eight.py`, repetido al integrar. Supercuerda a la derecha, E₈ × E₈, una operación, toro izquierdo sin girar. Una torre de paso 1/d tiene longitud d.

- **«8 compartidas y 16 de carga» no elige nada (R11220).** Como direcciones quietas es de la escritura: 2304 escrituras, de 8 a 24 quietas, 8 en una sola.
- **Lo invariante (R11221):** si una clase se cuenta con torres libres, su número neto es 8 y su longitud total 24, con cualquier elemento. Prueba: peso modular −8/2 y exponente −24/24 al pasar τ → −1/τ. Contando todas las cargas quedan D − 2 torres, y el crecimiento de estados va como n^(−(D + 1)/4) e^(4π√n) (R11222): ahí D se lee, no se deduce.
- **Lo que elige (R11224, IMPUESTO):** (a) solo torres que suman; (b) un cuanto de la torre más fina paga el vacío, suma de los pasos ÷ 24 = paso más fino. De 186 repartos quedan 1⁴ 5⁴ y 1² 2² 3² 6². Lista rehecha en la prueba. Sin el 8 hay 13 repartos.

| orden | reparto | giro derecho | resultado |
|---|---|---|---|
| 5 | 1⁴ 5⁴ | (0, 0, 1, 2)/5 | D = 6, taquión −1/5 en los dos lados (R11226) |
| 2 × 3 | 1² 2² 3² 6² | (0, 1, 1, 2)/6 | D = 4, sin taquión, 612 netos |
| 4, sin (b) | 2⁴ 4⁴ | (0, 1, 2, 3)/8 | D = 4, sin taquión, 720 campos y 0 netos (R11227) |
| 9, sin (b) | 3⁸ | (0, 1, 2, 4)/9 | taquión (R11228) |

- De las 465 parejas de rotaciones completas de E₈, 31 tienen solo torres que suman y tres cumplen (b): SU(5)² dos veces, exp(2πiY) dos veces y la pareja de SU(9) con otro elemento de orden seis (R11225).
- **Una regla para los tres pasos** con datos (torres, longitud) = (24, 24), (8, 12) y (8, 24). Con 8 y 12 no hay solución de torres que sumen: el paso 2 necesita fermiones (R11229).
- **La materia (R11230, R11231):** en la cuerda de exp(2πiY) los 612 netos están un cuanto de fuerza rota por encima del suelo de su clase: 1, 1/6, 1/3, 1/2 en las clases 0, 1, 2, 3. En M51, 124 de 326; en M30, 280 de 424; ningún quark de las familias paga 1/6. **CORRECCIÓN (sección 437): depende de la madre desde la que se escribe; en otras dos madres de esa cuerda, 0 de 612.**

## 428. Por qué un 3 (R11160 a R11171)

`core_join.py`, repetido. Un solo giro a la derecha, D = 4. Las cuatro fases de una mano son las inversas de las de la otra.

- **Lema (R11160):** las dos listas de fases son iguales si y solo si algún plano interno está quieto. A mano, y 48 664 giros.
- **−1 es su propio inverso:** el orden 2 deja un plano quieto y no separa materia de antimateria. El hecho observado pide orden 3 o más y los tres planos girados (R11161; usa R2451, de Astra). Con orden 3 solo cabe (0, 1, 1, 1)/3, y una supersimetría sobrevive sin pedirla (R11162).
- **El 3 no está obligado.** SO(10) × SU(4) en los dos E₈ con (1, 1, 2)/4 en D₆: 888 campos, 512 netos, 16 familias por bloque, primer escalón 1/4 (R11166). Orden 8 con SU(3) y SU(2) separados: 574 campos, 10 dobletes netos (R11167). Publicadas con tres familias y órdenes 2 y 4: hep-ph/9210256 (R11171).
- **exp(2πiY)** es el único de los nueve elementos sin U(1) con SU(3) propio (orden múltiplo de 3) y SU(2) propio (orden par); la condición «distinta de su opuesta» sobra ahí (R11168).
- **Las dos piezas no se juntan (R11169):** el hecho no da el escalón 1/3 ni ese elemento.

## 429. «La operación más corta»: ordena, no es ley (R11200 a R11212)

`core_short.py`, repetido. El 2 del paso 2 es exacto por el espín 1/2 (R11200). El 3 pide «la más corta». Entre los órdenes primos, con giro solo derecho, valen 3 y 7 (R11202).

- **Copias netas, para cualquier lado izquierdo:** múltiplo de 3 con (1, 1, 1)/3 en E₆ (R11203); par con (1, 1, 2)/4 en D₆ (R11204). En A₃ + A₃ y D₄ + 2A₁ hay impares: 5 netas de E₆ (R11205). Permite tres, no lo predice.
- **En contra:** 176 cuerdas de orden 4 con la materia observada y ninguna de orden 3 en una búsqueda al azar (arXiv:1808.06622, tabla 3, leída otra vez al integrar: 149 + 27; R11207). Paso a paso se acaba en orden 6; de una vez basta el 4 (R11209).
- **Por qué la escalera se para:** la operación de orden 2, también sobre espinores, que separa los tres planos de (1, 1, 1)/3 da (1, 1, 2)/6 y ningún otro ángulo; no queda otro plano quieto (R11208).
- Veredicto **heurístico** (R11212): hilo para contar los pasos, sin predicción propia.

## 430. El 2 de la cuenta (R11120 a R11132, R11180 a R11192)

`core_match.py` y `core_strands.py`, repetidos.

- **Con exp(2πiY) en los dos E₈: coincidencia.** Torres netas de paso 1 = traza sobre vibraciones y fuerzas = 8 − 3 − 3 = 2, con 8 = (D − 2) + (10 − D) para todo D (R11120). Las potencias 1, 2 y 3 dan 2, 18 y 56 (R11125; traza rehecha en la prueba). M50 da 1 con D = 4 (R11127). M48, M49 y M51 dan 10, 5 y 20 (R11128; ahí no es un número de torres). El 3 cuenta ciclos, no fuerzas: fallan SU(9) y SU(8) × SU(2) (R11122).
- **En una permutación pura de 24 hebras:** orden 2 × 3 y vacío −1/6 obligan a dos ciclos de cada longitud (R11130). **CORRECCIÓN (R11187):** el lado izquierdo permite 8 direcciones transversales, una por ciclo; D ≤ 4 necesita que los ejes del espacio sean hebras sueltas, o el giro derecho. Órdenes 8 y 11 dejan también dos; el 11 no tiene giro derecho (R11131, R11190, R11191).
- **Con la fase cúbica (A₂¹¹, orden 18):** la clase de g empieza en 0 y no en −1/6; sus 27 campos llevan carga, son de una mano y pagan solo con carga (R11180, R11184). A mano: allí −1/6 obliga a materia igual a su conjugada (R11185). **Es propio de A₂¹¹** (R11232).
- SU(3)⁷ tiene dos escrituras, 1² 2² 3² 6² y 1⁸ 2⁸ (R11182). Tres lecturas con tres familias, 5/3 y D = 0, y top sin masa en los vacíos resueltos (R11189).

## 431. M51, y M48 y M49 apartadas (R10980 a R10989)

`core_level2_*.py`. Repetidos: fuerzas, filtros de h y puntos de M51; la búsqueda de las 441, D y F, no.

| condición añadida | cuerdas de 441 |
|---|---|
| tres familias, cargas enteras, niveles (2, 2, 10/3) | 174 |
| campos ligeros que unen las dos copias de cada fuerza | 36 |
| D = 0 con el grupo entero, y F = 0 cúbico | 30 |
| término H Q u de tres campos | 4, con los mismos datos |

- **M51 = fila 271:** h = (1, 4, 1), (1, 4, 1), elemento 000101 de E₆, fase 1/3. D = 0 y F = 0 cúbico con solo SU(3) × SU(2) × U(1)_Y; un up y un down pesados con los valores 229 y 52 a cero (R10986).
- **Falla:** vacíos −1/2, −1/3, −1/2; ligeras a primer orden Q 1, u 2, d 6, e 7, dobletes 11 (uno, el Higgs); dos tripletes débiles (R10987); h impuesta. No es un vacío: F solo a orden cúbico.
- **M48, apartada (R10980):** C = a_Y − (2/3)a₃ − a₂ tiene que valer 4a y a 4 × 10¹⁷ GeV vale −5,7. Solo las parejas Q lo suben y no tiene. Un bucle, acoplo débil, sin umbrales. Sus puntos con D = 0 y F = 0 cúbico existen (R10981).
- **M49, apartada (R10982): CORRIGE R10831.** Los campos que unen la débil dan dos vectores de un SU(3) oculto y D = 0 pide tres: valen cero. La única lectura con D = 0 y F = 0 hace iguales las tres familias (R10984).
- Las dos cuerdas con up directo y vacíos −1/6, −1/3, −1/2 no tienen punto hallado con D = 0 que una el color (R10988): mínimos numéricos, no una demostración.
- **h:** 45, 17 y 4 filas con los filtros de Astra (R10989). Sin razón encontrada.

**La red de Astra, por dos caminos (R11010, R11011).** `core_check_glue.py`, repetido. La pareja 060 + 330 y su inversa, y la red E₆³ A₂² construida desde su pegado (R2457, suyo) sin h, dan la misma cuerda: 602 campos, 558 netos, tres familias en la lectura común (30 − 27), ningún campo ligero que una las copias. El pegado, el E₆ entero y las energías solos dejan 417 desplazamientos y ocho cuerdas como poco: hacen falta sus otras dos hipótesis, que su nota ya impone.

## 432. La ley, estado a 29 de diciembre (integración 62)

| paso | impuesto | observado | deducido | contraejemplo si se quita |
|---|---|---|---|---|
| 1. 24 × 1 ÷ 24 = 1, D = 26 | cuerda cerrada bosónica | – | 24 | – |
| 2. 8 × (1 + 1/2) ÷ 24 = 1/2, D = 10 | el espín viene de un lado | espín 1/2 | orden 2; 8 | – |
| 3. 2 × (1 + 1/2 + 1/3 + 1/6) ÷ 24 = 1/6 | E₈ × E₈, toro izquierdo quieto, (a) y (b) | – | orden 5 o 2 × 3 | orden 4, R11227 |
| 4. D = 4 | un giro, supersimetría a la derecha | materia distinta de su antimateria | fuera el 5; orden ≥ 3 en los espinores | orden 4, R11166 |

| cuerda | estado | motivo |
|---|---|---|
| M51 | candidato entonces; en reserva en la sección 436 | sección 431 |
| M50 | candidato entonces, laboratorio; en reserva en la sección 435 | – |
| M48, M49 | apartadas | k_Y; D = 0 |
| A₂¹¹ 2·3·6 | en reserva | ilustración |
| SU(3)⁷ | en reserva | top sin masa |
| orden 4 y orden 8 (R11166, R11167, R11227) | apartadas | controles |

## 433. Un techo para el espacio (R11285, R11286, R11290)

`core_zero.py ladder`, repetido. Una operación g de orden N; ψ(N) = N ∏(1 + 1/p) maneras de cerrar.

**Enunciado.** D − 2 ≤ 24 ÷ ψ(N), con D las dimensiones con movimiento libre en los dos lados. No cuenta hebras quietas.

**Hipótesis, todas:** (a) g mueve todas las direcciones internas derechas (en los pasos 2 y 3, supercuerda a la derecha); (b) ninguna clase de g empieza bajo cero **a la izquierda**, antes de juntar los lados: más que no tener taquión; (c) los bloques del toro se transforman entre sí con una fase de orden finito. (b) es de la pareja cuerda y operación, no solo de la cuerda final.

**Prueba nuestra.** El bloque izquierdo con g en el tiempo tiene peso −(D − 2)/2; lo interno, peso cero. Polos − ceros = (D − 2) ψ(N)/24. El vacío sin girar da un polo y solo uno. En palabras: cada dirección del espacio debe 1/24 en cada manera de cerrar, y la deuda total no pasa de 1.

**Prueba de Astra (R2462, suya; [#1092](https://github.com/Eianex/4d-strings/pull/1092), `notes/astra-primitive-bound.md` en su rama).** Producto de los J bloques de pares primitivos, φ de ellos con el vacío: D − 2 ≤ 24 φ/J. Solo pide (b) a los pares primitivos y no promedia. J = φ ψ, rehecho en la prueba hasta N = 30.

| orden | maneras | D − 2 ≤ | traza en el techo, 24 μ(N)/J (R2463, suya) | quién llega |
|---|---|---|---|---|
| 1 | 1 | 24 | 24 | bosónica, con taquión |
| 2 | 3 | 8 | −8 | SO(16) × SO(16) |
| 2 × 3 | 12 | 2 | +1 | M50 |
| 4 | 6 | 4 | 0 | ninguna conocida aquí; en D = 4 hay una que no lo toca (R11327) |
| 8, 9 | 12 | 2 | 0 | una de cada orden (R11327), sin espectro contado |
| 11 | 12 | 2 | −1/5, imposible | ninguna |

- La traza es la suma de fases en el primer nivel izquierdo. El +1 de M50 es su única torre neta de paso 1 (R11127).
- Astra: orden par mayor que 2 y al menos un plano externo dejan 4, 6 y 8; techo tocado y traza distinta de cero dejan solo el 6, y D = 4 sin suponerlo. Las dos últimas están impuestas.
- Con un signo y un giro primo de las seis direcciones que conserva una supercarga: 3 o 7, y (1 + 2)(1 + p) ≤ 12 deja el 3 (R11286).
- **Primer fallo:** es un techo, no una igualdad.
- **Si la clase a empieza en −E, el techo sube (R11322):** D − 2 ≤ (24/ψ)(1 + Σ veces × E), con veces 6, 3 y 2 para g, g² y g³ en orden seis. M30: 2 × 4 = 8. Contraejemplo a la versión «sin taquión»: E₈ × E₈ sobre T⁴/Z₆, clases −5/6, −2/3, −1/2, techo 18 y D = 6.
- **Orden 8 con el signo como potencia de la operación: imposible (R11328).** Techo de g², o 61 bosones de fuerza con rango 16 u 8, que tiene que tener la misma paridad. Con el signo mezclado, (9, 3, 2)/8, existe.

## 434. Los sectores girados suman cero (R11108, R11280 a R11289, R11320 a R11332)

`core_zero.py` y `core_m50_energy.py`, repetidos. M50 y sus parientes: SO(16) × SO(16), tercios en los tres planos, un lazo.

1. Los 24 términos girados con signo son imágenes de uno, sobre Γ₀(6): V_girada ∝ ∫ F Ḡ τ₂⁻³ (R11280).
2. G = η₁² η₆³/(η₂ η₃⁶), un solo polo, donde el signo está en el espacio.
3. Si nada girado baja de cero a la izquierda, F = F₀ = η₂² η₃³/(η₁ η₆⁶), un solo polo, el vacío (R11281).
4. W: τ → (2τ − 1)/(6τ − 2) da F₀ → 4G, G → −F₀/2. Producto ÷ determinante = −1. La integral es menos ella misma: **cero** (R11282).

El −1 pide 2 = −1 módulo 3 y un número impar de planos girados. Rehecho en la prueba con otro programa: órdenes en las puntas, intercambio e integral, cero con error < 10⁻⁴.

- **Lista (R11283, numérico):** de 705 clases de una línea, 186 sin nada bajo cero y V_girada = 0; 519 con algo bajo cero y ninguna nula. Corrige la tabla de R11108: faltaban +0,0303, +0,1212 y +0,1189 M_s⁴ (R11289).
- **Lectura (R11284, heurístico):** los puntos fijos no tienen tensión a un lazo. Sin razón conocida para exigirlo.
- **Límites:** en D = 10 el factor es +1 y el signo pone toda la energía, +3,785 × 10⁻⁶ M_s¹⁰ (R11287). V(M50) = V(sin girar)/3 = +0,116 M_s⁴ en el punto E₆, dilatón libre (R11109). Con supersimetría la condición no distingue nada; M30 tiene sectores en −1/3 (R11288). Nada sobre dos lazos ni sobre (1, 1, 2)/6 sin supersimetría.
- Antecedente: simetría de Atkin–Lehner, Moore 1987 (sin abrir); hep-th/9201028 y arXiv:2602.07113, abiertos: no puede tenerla la función entera. Aquí la tiene la parte girada. Sin búsqueda que permita decir que es nuevo.

**Segunda revisión y otros órdenes (R11320 a R11332).** `core_tension.py`; otro agente de la línea, otra deducción. Confirma las dos pruebas. **CORRECCIÓN (R11321):** (D − 2)/2 impar no basta; la constante del intercambio tiene que ser real. En los órdenes 8 y 9 es imaginaria y no se anula nada.

| giro | ¿techo? | ¿signo como paso propio? | tensión, M_s⁴ (R11329) |
|---|---|---|---|
| (2, 2, 2)/4 | no | sí | +0,0281 |
| **(2, 2, 2)/6, M50** | **sí** | **sí** | **0** |
| (7, 1, 2)/6 | sí | no | +0,0132 |
| (2, 3, 3)/6 y (8, 3, 3)/6 | sí | no | +0,0202, solo la parte constante |
| (9, 3, 2)/8 | sí | no | +0,0281 |
| (10, 2, 4)/9 | sí | no hay signo | +0,0274 |

- Clase: E₈ × E₈ con desplazamientos, toro girado igual en los dos lados, una operación; lista completa (R11327). Espectros sin contar.
- **Integración 64: la tensión cero se retira como argumento (sección 443); las cuentas siguen.**
- En ella, tensión cero y nada bajo cero eligen signo por tercio (R11330). **La tensión cero está IMPUESTA** (R11326, heurístico): no es inconsistencia, los módulos sin girar no la cambian (R11323), el campo que hincha el punto fijo no recibe empuje a primer orden (R11324) y la energía total pequeña prefiere los órdenes 8 y 9 (R11331) o tensión negativa, 0,076 frente a 0,116.
- **Cadena más corta (R11332, veredicto):** dato de materia y antimateria → D = 4; signo como paso propio y nada bajo cero (impuesto) → órdenes 4 y 2 × 3; tensión cero o techo tocado (impuesto) → 2 × 3.

## 435. M50, publicada, y sus hijas (R11100 a R11111)

`core_m50.py`: repetida la lista de 705 clases; las lecturas, los supervivientes y las dos líneas, no.

- **M50 = arXiv:1407.6362, tabla Z₃, segunda fila** (R11100): 896 fermiones de Weyl y 369 escalares complejos en los dos.
- Una línea de orden 3: 705 clases, 252 con color y débil separados, cargas enteras y tres familias, 25 de ellas sin nada girado bajo cero (R11101). Dos líneas con esa condición: 1829 y 112 (R11102).
- La mejor: SU(3) × SU(2) × SU(2) × U(1)¹², seis dobletes de Higgs, masas directas de u, d y e; 102 fermiones cargados de más (R11103).
- **Falla k_Y = 17/3** (hacen falta cerca de 1,3 con solo lo conocido, a un lazo); con cargas enteras y las dos fuerzas separadas a nivel 1 es la más corta (R11104).
- Toda línea baja de cero el sector del signo enrollado (R11106): las hijas de tres familias tienen taquión con el toro pequeño (R11107).

## 436. M51, en reserva (R11140 a R11149)

Segundo programa, repetidos `core_m51_recount.py` y `core_m51_towers.py`. Confirma 358 campos, 326 netos, tres familias a niveles (2, 2, 10/3) y 12 bosones de fuerza.

| campos por término | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|
| invariantes de los 87 neutros | 3 | 4 | 0 | 18 como mucho | – | – |
| F = 0 en el punto P | sí | sí, exacto | sí | sí, regla | sí, regla | sin calcular |

- El punto de R10986 no aguanta los términos de cuatro campos; otros sí (R11143). Con seis, 235 = 0 en el único juego de números probado (R11144). P tiene 18 valores a cero.
- Parejas ligeras en P: Q 1, u 1, d 5, e 4, dobletes 4 (exacto, hasta cuatro campos); Q 1, u 1, d 4, e 1, dobletes 1 como mínimo con hasta ocho valores (R11146).
- **Fallo 1 (R11147):** el H_u que puede quedar ligero es el 17, sin girar; su primer término Q u H pide ocho valores.
- **Fallo 2 (R11148):** ninguna carga discreta; u d d y Q L d con tres campos.
- Ningún Q, u o d en la clase de g (R11149). El fallo «vacíos −1/2, −1/3, −1/2» **se retira**: una de sus madres tiene −1/6, −1/3, −1/2 (R11243). `core-441` la dejaba candidata; manda el resultado de `core-m51`.

## 437. La regla del cuanto es de la escritura; las cuatro líneas, no (R11240 a R11252)

`core_441.py run` y las partes `run`, `why` y `cubic` de `core_441_writings.py`, repetidas; el resto (`single`, `three`, `lines`, `best`), no.

- **Cuatro madres con el mismo giro (0, 1, 1, 2)/6:** las líneas isótropas de sus 27 clases de orden 3 (R11241). Con dos opciones de orden 2, ocho madres. Las 441 filas son 88 cuerdas como poco.
- **CORRECCIÓN de R11230 (R11242):** la cuerda de exp(2πiY) cumple la regla en 612, 612, 0 y 0 estados según la madre. R11231 vale solo para la madre guardada; desde E₈ × E₈ × E₆ M51 da 244 de 326.
- Medida desde la madre dividida por h: 62 de 441 filas la cumplen, ninguna con tres familias (R11240). Desde E₈ × E₈ × E₆: 19 cuerdas, cinco con tres familias, 342, 344, 354, 355 y 366 (R11246), con k_Y = 17/3 y sin up directo (R11247): **apartadas**.
- **Lo que es de la cuerda (R11244, simbólico, red E₆ con ese giro):** p² = 2 obliga a la etiqueta de orden 3 a ser nula o estar en una de cuatro líneas. Dos líneas distintas nunca suman cero: los tres campos de un término cúbico están en la misma. Prueba rehecha; 41 190 campos y 91 760 términos.
- Todo campo cargado sin masa es una corriente rota de alguna de las ocho madres (R11245).
- **CORRECCIÓN de la lectura de R10821 (R11250):** cinco cuerdas (25, 37, 43, 116, 229) con tres familias y **una** operación, que también toca E₆. La 43, en reserva: dos up y un down directos, k_Y = 17/3 (R11251).

## 438. Gravedad, fuerzas y materia en una tabla (R11300 a R11312, R11340 a R11350)

`core_source.py all`, repetido. Cuerda de exp(2πiY) en los dos E₈, 692 campos.

| mitad izquierda | mitad derecha | quedan | qué son |
|---|---|---|---|
| espacio, fase 0 | plano quieto | 4 | gravitón, dilatón, axión |
| fuerza, fase 0 | plano quieto | 340 | fuerzas |
| fuerza, fase 1 o 2 | plano girado, fase contraria | 468 | 234 campos de materia |

- Fases de las 496 direcciones: 92, 72, 90, 80, 90, 72. Astra (R2460, suyo; [#1091](https://github.com/Eianex/4d-strings/pull/1091)): en cada E₈ las 36 corrientes de fase 1 generan 45, 40, 45, 36 y 38; rehecho en la prueba. Antes de proyectar.
- **Ninguna madre sola da toda la materia.** Cuatro fuerzas de origen E₈ × E₈ bastan: 234 + 242 + 242 + 234 − 90 − 80 − 90 = 692 (R11306). Entre las ocho madres no sobra ninguna: sin una faltan 144, 144, 72 o 72 campos (R11341). Los 2880 términos cúbicos son 4 × 720 (R11307). No confundir con las cuatro líneas: estas cuatro madres son dos líneas por las dos opciones de orden 2.
- Las tres escrituras coinciden también en las interacciones: red comprobada en generadores (R11302, numérico) y supercorriente única a mano (R11303, R11304). Cierra lo que dejaba abierto R11003.
- Lo que paga un campo depende de la madre: los 72 que pagan 1/6 en una pagan 1 en otra (R11309). El suelo −1/6 y sus torres siguen siendo de la cuerda (R11060).
- SO(16) × SO(16): dos fuerzas de origen, E₈ × E₈ y SO(32), 256 + 256 (R11311). Dos y cuatro son dos ejemplos, no una ley.
- **CORRECCIÓN de una sospecha nuestra (R11350): las cuatro madres no son el 1 + 3 de la ley.** `core_lines.py all`, repetido.

| | maneras de cerrar | madres |
|---|---|---|
| orden 2 | 1 + 2 = 3 | 2; la tercera etiqueta da una red impar (R11346) |
| orden 3, toro E₆ | 1 + 3 = 4 | 4 |
| orden 3, toro SU(3)³ | 1 + 3 = 4 | 1 sin giro, de 40 líneas (R11345) |
| orden 2 × 3, toro E₆ | 3 × 4 = 12 | 2 × 4 = 8 (R11347) |

- No hay correspondencia natural: cambiar la lectura del toro de la hoja baraja los cierres y deja quieta cada madre; cambiar las etiquetas hace lo contrario (R11342). El cuarto viene de la red derecha, con parte de orden 27 (R11343, R11344).
- **M30, por qué un solo up pesado (R11348).** Los dos Q ligeros están en la línea A, sin ningún u ni H_u; el pesado, en la D. 16 de 18 parejas Q u no tienen masa cúbica en ninguna escritura. Impuesto: el desplazamiento. **Contraejemplo a una regla general:** en M51 las líneas permitirían las masas ligeras (R11349).
- Regla necesaria, no suficiente: alguna línea tiene que contener ese Q, un u y un H_u. Causa y recuento en la sección 445: es de M30, no de la ley.
- **Fallos:** seis familias; los ocho Q pesan igual a primer orden (R11310). Mecanismo conocido: hep-ph/0511035, arXiv:0905.3323, hep-th/9704113.

## 439. La ley, estado a 29 de diciembre (integración 63)

| paso | impuesto | observado | deducido | contraejemplo o fallo |
|---|---|---|---|---|
| 1. 24 ÷ 1 | cuerda bosónica | – | D ≤ 26 | taquión |
| 2. 24 ÷ (1 + 2) | supercuerda a la derecha; nada bajo cero; todo lo interno gira | espín 1/2 | D ≤ 10 | el signo sí añade energía |
| 3. 24 ÷ [(1 + 2) × (1 + 3)] | lo mismo, y las operaciones 2 y 3, o tensión cero | – | D ≤ 4; los tercios no añaden energía | órdenes 8 y 9, el mismo techo con tensión distinta de cero |
| 4. D = 4 | un giro, supersimetría en el lado derecho (R10729) | materia distinta de su antimateria | D = 4 | M30 y M51 tienen clases bajo cero |

| cuerda | estado | motivo |
|---|---|---|
| M43 | candidato, el mejor situado | tres familias, k_Y 5/3; dos up iguales, sin equilibrio resuelto |
| M50 | en reserva, laboratorio | publicada; SU(6)², 17/3, dilatón libre |
| hija de M50 con dos líneas | en reserva | 17/3; taquión con toro pequeño |
| M51 | en reserva | sección 436 |
| 43 | en reserva | 17/3 |
| orden 9, SU(3)³ × SU(2) en cada E₈ | abierta | sin espectro; tensión +0,0274 |
| 342, 344, 354, 355, 366 | apartadas | 17/3, sin up directo |
| exp(2πiY) en los dos E₈ | en reserva, laboratorio | seis familias, sin jerarquía |

## 440. El balance: qué se reparte (R11380 a R11393)

`core_share.py`, repetido. Lado izquierdo de la cuerda; bloques que se cierran con fases.

- **Por vibración (R11380, simbólico):** la media de su energía mínima sobre las maneras de cerrar es −1/24 si la operación no la toca y 0 si la gira. −1/24 + 2 × 1/48 = 0; −1/24 + 3 × 1/72 = 0. Rehecho en la prueba.
- **Total (R11381, simbólico):** suma de profundidades × maneras = (D − 2) × maneras/24 + ceros, con ceros ≥ 0. De ahí el techo de R11285.
- **En el techo:** 1 = 24 × 1 × 1/24 = 8 × (1 + 2) × 1/24 = 2 × (1 + 2) × (1 + 3) × 1/24.
- **Planos (R11382, simbólico):** clase del signo en cero, 8 planos; clase del tercio, 9; clase doble, 6 con los dos. 8 + 9 − 6 = 11 y uno quieto. Impuesto: las tres clases empiezan en cero.

| cuerda | profundidad por maneras | espacio | ceros |
|---|---|---|---|
| bosónica; SO(16) × SO(16); M50 | 1 | 1 | 0 |
| E₈ × E₈, D = 10, sin operación | 1 | 1/3 | 2/3 |
| exp(2πiY); M30 | 4 | 1 | 3 |
| M51, clases de g | 6 | 1 | 5 |

- **1/72 y 1/144 en el techo (R11383):** parte de una dirección quieta en cada clase, con el divisor 6 arriba y abajo: signo y tercio 6 maneras, 1/24; tercio 3, 1/48; signo 2, 1/72; sin girar 1, 1/144. La lectura de R11060 y R11061 (torres de paso 1/3 y 1/6) vale en exp(2πiY), que no toca el techo.
- **Espacio frente a cargas:** la suma sobre las cargas devuelve su 1/24, subiendo clases o anulando recuentos; el impulso del espacio solo da un factor común.
- **Ajuste (R11387):** con el signo en los dos E₈, tercios en el toro y en K planos de carga, 2 E(doble) + E(tercio) = 0. Quedan K = 0, 3 y 6; solo 6 no baja de cero. Sin razón conocida para elegirlo.
- **Contenido en el techo (R11388, R11389):** paso 2, 240 fuerzas y 256 + 256 pesos fermiónicos; paso 3 con (1, 1, 1)/3, 84 fuerzas, 896 fermiones de Weyl, 369 + 9 escalares complejos, en las 186 clases. Trazas −8 y +1 de Astra (R2463).

## 441. Nada bajo cero = las menos fuerzas (R11390 a R11392, R11420 a R11431)

`core_least.py`.

1. F = 1/q + T + …, peso −s/2, s = D − 2 > 0. Se multiplica por la serie de Eisenstein H de peso 2 + s/2 que vale 1 en la punta sin girar y 0 en las otras.
2. Los términos constantes de un producto de peso 2 suman cero: T = número fijo + suma sobre los estados izquierdos bajo cero (R11420, simbólico).
3. El número de fuerzas junta las trazas, y ahí todos los términos son positivos.

| caso | fuerzas | alcance |
|---|---|---|
| D = 10 con signo (R11421) | 240 + 8 × taquiones | las siete cuerdas conocidas |
| (1, 1, 1)/3 y signo (R11422) | 84 + 6, 24, 54, 96, 144 por estado de la clase doble; 30/24 y 66/96 en la del tercio; 2/3 en la del signo | 705 + 64 clases, estado a estado |
| con líneas de orden 3 (R11424) | (P + 12)/3 + media de lo añadido | 705 + 112 |
| (1, 1, 2)/6 solo a la derecha, E₆ (R11426) | 18 + términos positivos: 170, 118, 118, 92 | exp(2πiY), M30, M31, M51; numérico |

- **R11390 y R11391, demostrados** para órdenes 2, 3 y 2 × 3 con (1, 1, 1)/3 (R11423). En los demás giros siguen siendo listas completas.
- **Paso 2: es estabilidad. Paso 3: no (R11428).** Los estados bajo cero de la clase doble y del tercio no son taquiones. Falta la causa.
- **M30, M31, M51 y exp(2πiY) no pueden tocar el techo (R11427):** rango 22 y número fijo 18. No es un defecto.
- **No elige D (R11429):** el orden 9 deja 56 en D = 4. E₈ × E₈ y SO(32) no son rivales en el paso 2: el signo no actúa a su izquierda. Minimizar también sobre las líneas lleva hacia 16 fuerzas, sin color.
- La energía a un lazo no favorece las menos fuerzas (R11430).

## 442. Por qué 2 y luego 3: la escalera y los rivales (R11360 a R11367)

`core_nine.py`. Un primo nuevo multiplica las maneras por 1 + p; uno repetido, por p (R11367).

| camino | techos de D |
|---|---|
| 2, 3 | 26, 10, 4 |
| 3, 3 | 26, 8, 4 |
| 2, 2, 2 | 26, 10, 6, 4 |

Espectros completos de las ocho cuerdas de R11327 y R11329 (R11360): anomalías, taquiones y bosones menos fermiones, comprobados. Una operación, sin líneas, nivel 1:

- **Orden 9, (10, 2, 4)/9:** SU(3)⁶ × SU(2)² × U(1)², 388 fermiones. Con color y débil separados, cero familias (R11362). Con la débil dentro de un SU(3), 0, 3 o 6 dobletes netos, y con tres **ninguna hipercarga** (R11363): sumas de potencias 2 a 8, base de Gröbner = 1; rehecho en la prueba. Sin mirar: una línea de orden 3.
- **Orden 8, (9, 3, 2)/8:** dobletes netos siempre pares (R11364).
- **2 × 3:** M50 y (7, 1, 2)/6 dan tres (R11366). El tres está permitido, no forzado.

**M52 (R11365), laboratorio.** Giro (7, 1, 2)/6, exp(2πiY) en un E₈ y el elemento de M50 en el otro. SU(6)² × SU(3) × SU(2)³, 668 fermiones. Sin taquión a ningún tamaño del toro. Energía +0,0132 M_s⁴, toda en los puntos fijos. Tres familias, cargas enteras, términos u, d y e; 384 fermiones cargados de más. **Primer fallo: k_Y = 17/3.**

## 443. Se retira la tensión cero como argumento (R11368 a R11371)

V = a v + b, con v el volumen interno y b el peso de los puntos fijos.

- Al crecer v, b pierde frente a a v en cualquier unidad (R11368). Si a = 0, b es todo (R11369).
- M50: b = 0 y total +0,116. Órdenes 8 y 9 y M52: a = 0 y b = 0,0281, 0,0274 y 0,0132.
- **Lo observado pide una suma casi nula, no b = 0 (R11370, veredicto).** R11330 sigue siendo cierta como lista; R11332 pierde ese eslabón. Precisión: «signo por tercio» quiere decir signo como paso propio, porque M52 también es 2 × 3.

## 444. El número de familias no elige el 3 (R11260 a R11271)

`core_four.py`, `core_four_more.py`. Un giro solo a la derecha y un elemento sobre E₈ × E₈, cargas enteras:

| giro y red | cuerdas | familias | ¿tres? |
|---|---|---|---|
| (1, 1, 1)/3, E₆ | 20 | 9, 12, 18, 36 | no |
| (1, 1, 1)/3, A₂³ | 20 | 9, 10, 12, 18, 24, 36 | no |
| (1, 1, 2)/4, D₆ | 141 | pares | no |
| (1, 1, 2)/4, A₃² | 79 | 2, 4, 5, 6, 8, 10… | no |
| (1, 1, 2)/4, D₄ + 2A₁ | 208 | 2, 4, 5, 6, 8, 10… | no |

- **Contraejemplo (R11263):** (1, 1, 2)/4 sobre D₄ + 2A₁, raíces izquierdas E₇² × SO(8)². Tres Q sin espejos, tres familias, cargas enteras, sin U(1) anómala, D = 0 con SU(3) × SU(2) × U(1)_Y y un SO(8) oculto. Un programa; la tabla de multipletes, con sus anomalías y familias, rehecha en la prueba. k_Y = 17/3; F sin estudiar. **Control.**
- Orden 3: también necesita otra red izquierda (M20, M21) o un desplazamiento de orden 2 (R11267). exp(2πiY) con uno de orden 2 da siempre pares; ahí h tiene que ser de orden 3 (R11268).
- «Pareja y suelta» sale igual con el orden 4 (R11266).
- **Corrige `core-short`, sección 4:** su dato a favor del 3 solo compara E₆ con D₆ (R11271).

## 445. Una pesada y dos ligeras: M30, no la ley (R11400 a R11410)

`core_heavy.py`.

- **El Q pesado de M30 (R11401):** SU(9) → SU(3)³, con grupos [3 de color], [2 débiles + 1] y [3 con la carga del u]. Tres trozos de 1/3 cierran Q u H_u.
- **Los ligeros (R11400):** E₆ → SU(3)³ con el color entero en uno. Los 27 trozos de fase 1/3 llevan color, 18 Q y 9 d*. No hay Higgs.
- Dos campos cargados están en la misma línea si y solo si 2 p·q es entero (R11403). Los miembros de un multiplete oculto comparten línea: 0 o 3 pesados (R11404).

| lista | un solo Q capaz | azar |
|---|---|---|
| 441, 3388 lecturas (R11405) | 48 | 66 |
| clase de M30, 290 cuerdas preseleccionadas (R11406) | 86, el 51 % de las 167 con alguno | 47 % de ellas |

- **Veredicto:** permitido, no producido. M43 da dos iguales; exp(2πiY), todos. R11348 es correcta para M30.
- **CORRECCIÓN del filtro de las líneas (R11408):** sin fijar antes la paridad descarta 122 cuerdas que sí tienen un solo up pesado.
- Bottom en la línea del top, tau en otra (R11409). El charm de M30 pide uno de siete campos ocultos, encendido muy poco (R11410; tamaño, estimación).

## 446. La estabilidad no sustituye a «nada girado bajo cero» en el paso 3 (R11460 a R11472)

`core_rank.py`. Un taquión pide que los dos lados estén bajo cero en la misma clase.

| giro | clases en que baja la derecha | sin taquión a ningún tamaño del toro | de ellas, nada bajo cero a la izquierda |
|---|---|---|---|
| signo, D = 10 | 1 de 1 | – | equivalentes (R11421) |
| (2, 2, 2)/6, la de M50 | g³, −1/2 | 18 | 2 |
| (7, 1, 2)/6, la de M52 | g y g⁵, −1/6 | 11 de 58 | 2 |
| con supersimetría | ninguna | – | no dice nada |

- **Líneas de Wilson continuas, clase (2, 2, 2)/6 (R11469, R11470).** Hay taquión en algún punto si y solo si la porción quieta de la carga en la clase del signo puede medir menos de 2. 11 de las 18 lo tienen, M50 (6, 6) y (4, 5) incluidas, con porción 1. Las 7 estables en todas partes, (0, 0), (0, 3), (1, 2), (1, 8), (1, 8′), (7, 8) y (7, 8′), tienen todas alguna clase bajo cero.
- **Punto explícito en M50 (R11471).** p_R² = 13/6 solo con el toro; escalando por 1/2 el impulso derecho, 13/24, y la energía de los dos lados es 13/48 − 1/2 = −0,229.
- **M52 (R11468).** La derecha solo baja donde giran los tres planos: sin impulso derecho, nada depende de los campos sin girar. No tiene taquión en ese espacio. No cubre los campos de los puntos fijos.
- **Giro solo a la derecha (R11461, R11462).** Número fijo exacto: 34 para (1, 1, 1)/3 en E₆; como mucho 18 en las demás redes de la lista, con rango 22. Con 2 × 3 no se toca nunca el techo. La lista de redes no está demostrada completa.
- **El caso de 34 (R11463).** A₂¹² menos un A₂, ρ/3 en nueve de los once: 9 × 2/9 = 2, energía cero; 22 + 6 + 6 = 34.
- El techo no prefiere ni excluye la supersimetría (R11464). Ningún giro de tres planos con los primos 2 y 3, hasta orden 24, tiene la derecha bajo cero en todas las clases (R11466).
- **Veredicto (R11472):** la condición sigue impuesta. Falta saber si en M50 los campos cargados empujan hacia el taquión: daría una vida finita, no una inconsistencia.

## 447. La ley, estado a 29 de diciembre (integración 64)

| paso | impuesto | observado | deducido | contraejemplo o fallo |
|---|---|---|---|---|
| 1. 24 ÷ 1 | cuerda bosónica | – | 1 = 24 × 1 × 1/24 | taquión |
| 2. 24 ÷ (1 + 2) | supercuerda a la derecha; signo | espín 1/2 | 240 fuerzas ⟺ clase del signo en cero ⟺ sin taquión | en D = 9 hay menos de 240 |
| 3. 24 ÷ [(1 + 2) × (1 + 3)] | tercio en todo lo interno; **clases giradas en cero, sin causa: ni energía, ni menos fuerzas, ni estabilidad** | hay espacio | un plano quieto de 12; 84 fuerzas | orden 9: D = 4 y 56 fuerzas; M30, profundidad 4; (0, 3), estable en todas partes con −1/3 y 174 fuerzas |
| 4. D = 4 | un giro, supersimetría a la derecha (R10729) | materia distinta de su antimateria | D = 4 | – |

| cuerda | estado | motivo |
|---|---|---|
| M43, M30, M2 | candidatos | sin cambio; el botón del mapa, en M43 |
| M50, M52 | en reserva, laboratorios | tocan el techo; 17/3; M50 con taquión en parte de sus campos cargados, M52 sin ninguno |
| órdenes 8 y 9 sin líneas | apartadas | sin tres familias (R11363, R11364) |
| orden 4 sobre E₇² × SO(8)² | apartada, control | 17/3 |
| M51, 43, exp(2πiY) | en reserva | sin cambio |

## 448. La ley en una cadena (R11480 a R11492)

`core_chain.py`, repetido. Revisada por Astra; sus cuatro correcciones (suyas) van en los puntos marcados con (A).

**Impuesto:** Espín (supercuerda a la derecha), Una (una operación sobre E₈ × E₈ y un toro, que actúa a la derecha con todo su orden (A)), Todo gira (las direcciones internas de la derecha (A)), Peldaño (el signo es una potencia de la operación) y Cero (ninguna clase girada bajo cero a la izquierda). Y D > 2.

1. El techo de R11285: (D − 2) × ψ(N) ≤ 24. Peldaño da N par.
2. D = 8: ψ ≤ 4, solo N = 2, y no gira el plano interno. Cae.
3. D = 6: ψ ≤ 6, N = 2 o 4. Dos medias vueltas repetidas dan (−1)² = 1, no el signo. Cae.
4. D = 4: ψ ≤ 12, N = 2, 4, 6 u 8. El 8 cae por R11328. Quedan (1, 1, 1)/2, con (−1)³ = −1, y el signo por (1, 1, 1)/3. ∎

| D | operación | ψ | (D − 2) × ψ |
|---|---|---|---|
| 10 | signo | 3 | 24 |
| 4 | (1, 1, 1)/2, orden 4 | 6 | 12 |
| 4 | signo por (1, 1, 1)/3 | 12 | 24 |

- **El 3:** con D = 4 y el signo, 1 + p ≤ 12 ÷ 3 = 4 para un primo nuevo. Solo p = 3.
- **Sale (R11482, R11483):** pesos de longitud² 2 con número neto 4 (128 pesos) o 3 (84, de 256 = 88 + 84 + 84), sin compañero de mano contraria; ningún gravitino. Sin líneas.
- **Familias (R11486 a R11488) (A):** orden 4, 4a + (64/2ᵏ)b con k líneas. Un índice neto **impar** de una representación lo excluye hasta k = 5; con seis, 0 en 1500 muestras al azar. Tres familias ligeras observadas no implican ese índice impar.
- **Traza (A):** 504 estados de peso uno. Para el orden 4, tr(g²) = −8, 248 estados de signo +, tr(g) = 2 dim(fijos) − 248, múltiplo de 4 con rango par. Para el 2 × 3 es +1. Una traza impar excluye toda potencia de 2, sin pedir saturación. Condición extra, no observada.
- **Control D = 6 (R11484, R11485):** signo por (0, 1, 1)/3, izquierda (0, −1/3, 0): 1 + 3 × 1/3 = 2 = 4 × 12/24. Tres cuerdas sin taquión a ningún tamaño; 784 + 784, 676 + 676 y 640 + 640 fermiones; anomalía factorizada. La estabilidad no sustituye a Cero.
- **Circularidad (R11489):** «D = 4, luego 12 maneras, luego 2» es circular como explicación. Aquí D = 4 sale antes. Solo se deduce el 4.
- **1/72 y 1/144 (R11490):** tres lecturas, de cantidades distintas: vibración que gira 1/3 o 1/6 (M50), torres de paso 1/3 y 1/6 (exp(2πiY)) y parte de una dirección quieta (R11383). No sumar.
- **Primer fallo (R11491):** nivel 1, cargas enteras, color y débil separados: k_Y ≥ 17/3.

## 449. El balance a la derecha (R11520 a R11534)

`core_right.py`, repetido. La suma de estructuras de espín es un producto de cuatro θ₁ en los ángulos de espinor (Riemann): sin supercarga no hay ceros interiores.

- **Balance:** profundidades − alturas = (D − 2) ψ(N)/24, exacto para todo giro. Con una supercarga, cada clase empieza en 0 y el balance es 0 = 0.
- Sin supersimetría y con espacio, alguna clase baja de cero a la derecha (R11523). Explica dónde vigila la estabilidad en la sección 446.

| cuerda | maneras × profundidad |
|---|---|
| SO(16) × SO(16); M50 | 2 × 1/2, el signo |
| (2, 3, 3)/6; (8, 3, 3)/6 | 3 × 1/3, el tercio |
| **M52** | **6 × 1/6, la operación** |
| orden 8; orden 9 | 8 × 1/8; 9 × 1/9 |
| orden 4 | 1 × 1/2 |

- **M52 (R11525):** (1/6) ÷ (1/24 + 1/48 + 1/72 + 1/144) = 2, con 1/6 la profundidad real. Dado su giro. M52 no cumple Peldaño: no es una cuerda de la sección 448.
- **No elige (R11526 a R11534):** si solo baja la clase del generador, 1/N, D = 10, 8, 6, 6, 4, 4, 4 para N = 2, 3, 4, 5, 6, 8, 9. Signo y media vuelta de dos planos: D = 6. Izquierda menos derecha no contiene D.
- **Corrección a `core-three` y `core-one` (R11522):** sus totales derechos (3 con 36 maneras) cuentan compañeros libres. Con los estados que la supercuerda conserva, 0.
- Depende de la escritura: M50 con orden 18 da 3 = 2 × 36/24.

## 450. M52 y su línea (R11440 a R11453)

`core_m52.py`; repetido solo `recheck`. Toro Z₆-I: det(1 − g) = 3, una línea, de orden 3.

- 441 clases; 17 con los puntos fijos en cero o más. Con la otra madre, 2 y 25 hijas, todas sin taquión, N_b − N_f = 48 y +0,0132 M_s⁴.
- **En el techo:** dobletes de quark netos con SU(3) y SU(2) separados, 0, 1, 2, 5 o 6. Tres familias solo con el color en SU(6), y k_Y ≥ 8/3 (M52), 19/6 y 14/3 (hijas); 17/3 con cargas enteras.
- **Por qué (R11447):** ū y d̄ solo se distinguen por ±1/2 del segundo E₈: 5/3 + 1 = 8/3. Cota para toda hija que conserve el sitio: 5/3 + 2 × (1/2)² ÷ (2/3) = 29/12.
- **Bajo el techo, 424:** 41 con tres familias y fuerzas separadas, cinco con 5/3; las 41 con taquión. Las hipercargas probadas son de dos tipos.
- **Lectura estricta:** contando la clase de g³ enrollada, solo 4 de las 17 quedan en cero o más, y las tres con familias no.
- El giro es (1/6, 1/6, 2/3) de hep-th/0202057, tabla 1. El par de elementos no aparece ahí.
- Alcance: una operación, una línea, nivel 1, toro producto. No es un teorema sobre el techo.

## 451. La ley, estado a 29 de diciembre (integración 65)

| paso | impuesto | observado | deducido | falta |
|---|---|---|---|---|
| 1. 24 ÷ 1 | cuerda bosónica | – | – | – |
| 2. 24 ÷ (1 + 2) | Espín | electrones | Cero = estabilidad (R11421) | – |
| 3. 24 ÷ [(1 + 2) × (1 + 3)] | Una, Todo gira, Peldaño, Cero, primo nuevo | hay espacio; materia ≠ antimateria quita D = 10 | D = 4; el 3; planos iguales; materia con mano; sin supersimetría | causa de Cero; k_Y; masas; energía de vacío |

Contraejemplo que decide: una cuerda con Cero, tres familias y k_Y ≤ 5/3. En la clase de M52, no. En las 404 de dos líneas de M50, en cálculo (`core-hyper`).

## 452. Versión B de la ley (R11600 a R11612, R11620, R11621)

`core_replace.py`, repetido; `core_depths.py hand`, repetido. Paso 5 rehecho a mano por el coordinador.

**Impuesto:** supercuerda a la derecha; una operación; lo quieto a la derecha es espacio; **Carga** (el giro derecho conserva una supercarga de cada clase); **Fase** (la izquierda solo recibe fases); giro **derecho** de orden 6. Y hay espacio.

1. Carga: giro (0, a, b, a + b); 8, 4 o 2 direcciones quietas (R10722, R10723).
2. N, red de momentos puramente derechos. Por Fase, (1 − g) N* ⊂ N, y |N*/N| divide a det(1 − g).
3. (1, 1)/6: det 1. N sería par, de rango 4 y unimodular. No existe. Cae D = 6.
4. (1, 1, 2)/6: det 3, E₆. (1, 2, 3)/6: det 12. Queda D = 4. ∎

| orden del giro derecho | D = 6, det | D = 4, det |
|---|---|---|
| 2 | 16 | – |
| 3 | 9 | 27 |
| 4 | 4 | 16 |
| 5 | – | – |
| **6** | **1, sin red** | 3; 12 |
| 7; 8; 12 | – | 7; 4 y 8; 3 y 4 |

- El 2 × 3 es el primer orden que solo deja D = 4, no el único. En órdenes 2 y 4, D = 6 solo tiene mostrada la red, no la cuerda.
- **Se pierde** frente a la versión A (sección 448): el 3 deducido, 2 × 12 = 24 como motivo, la quiralidad deducida y la ausencia de supersimetría (R11607).
- La cumplen M30, M43 y M51 por construcción. No: M1 y 610 (Fase), M20 y M21 (orden 3), M50 y M52 (Carga) (R11606).
- **Balance (R11600, R11601).** D − 2 = 2 (1 + n − ceros). M30 1 + 2 + 1 + 0 = 4; M43 1 + 3 + 1 + 0 = 5; M51 1 + 3 + 1 + 1 = 6. D = 4 ⟺ n = ceros: no puede dar la frase que falta.
- D = 6 cae también por R10729, con un dato observado y por un motivo distinto (R11608).

## 453. Cero y giro solo a la derecha no se excluyen: M54 (R11609, R11622 a R11633)

`core_depths.py`; repetidos `hand` y `series`. n = peldaños bajo cero.

**CORRECCIÓN** a `core-rank` y `core-least`: 18 < 22 pide algún estado izquierdo bajo cero, y puede estar en la clase **sin girar**. R11427 y R11462 son literalmente correctos; la conclusión «nunca al techo» no.

| lista (red menos A₂) | desplazamientos | n = 0 | con tres familias |
|---|---|---|---|
| E₈ × E₈ × E₆ | 1137 | 12 | 0 |
| N(E₆⁴) | 15 906 | 18 | 3: k_Y 7/3, 8/3, 10/3 |
| las otras seis | 2 033 475 | 0 | 0 |

- Total 2 050 518 (el informe suma uno de más).
- **Tope de fuerzas (R11627).** Cero también con momento derecho: 18 + (10/3)(h − 3). Color y débil piden 30, luego h ≥ 7. Fuera h = 5 y 6 (redes de M43, M46, M47).
- **M54 = V (22, 22, 126, 15, 15), laboratorio.** 48 fuerzas, llena el tope; una Q por plano; sin Q ni u de más; D = 0 resoluble. **Falla:** ningún up a primer orden, tres down sí; sin paridad de materia; fuerzas solo hasta m_S ≈ 10⁴ GeV.
- n = 1: 136 con tres familias, k_Y desde 5/3. n = 2: 91 con k_Y ≤ 5/3, up directo y sin fracciones sueltas; 22 con un solo up pesado. Tendencia en estas listas (31 búsquedas cortadas).
- Las cuatro «n = 1» de R11602 tienen n = 2: 2 − 2 estados en −1/3 (R11630).
- k_Y ≥ 7/3 con A y B solo está visto en N(E₆⁴). Sin mirar: h de 7 en adelante.

## 454. Cero, tres familias y k_Y = 5/3: M53 (R11540 a R11553 y R11640 a R11653)

`core_hyper.py`; repetido solo `run`. Responde a la sección 451.

- **Todo atado (R11541):** k_Y = 17/3 − 2w². Misma cuenta que hep-th/9510223. Mínimo con tres familias, 8/3 (clases 28 y 31), y su materia admite 1,9 (R11542, R11548).
- **Con fracciones sueltas (R11543):** 44 de las 404 clases de dos líneas, siempre 5/3 exacto; ninguna de las 36 de una línea. Las 44 cumplen la versión A en los puntos fijos; con toro pequeño, taquión.
- **M53, clase 49:** SU(3) × SU(2) × SU(2) × U(1)¹². Q 4 − 1, u 3, d 3, L 3 + una pareja, e 3, seis dobletes de Higgs. 6Y = (0, 0, 1, 1, 1, 0, 0, 3); (−3, 3, 0⁶), k_Y = 2 × 30/36 = 5/3.
- **Carga ±1/2:** 116 fermiones (92 solteros y 24 en dobletes), libres (w² = 1/2, harían falta 2). Rango permitido con hasta 3, 5 y 7 campos: 96, 104 y 116 (R11642); ninguno de 4 campos si se cumple Cero (R11641). Coeficientes sin calcular.
- **Primer fallo (`core_m53.py`, R11640 a R11653): B − L sin masa.** 12(B − L) = (6, −6, 2, 2, 2, 6, −6, −6); (6, −6, −6, −6, −6, −6, 6, −6), con −6Y en lugar de 6Y (la otra mano). Los 162 escalares neutros tienen B − L = 0; los que la notan llevan color o Q = ±1/2 (R11644). Sin anomalía. Espectro confirmado por otra vía (R11640). **M53, apartada.**
- **Las 44 clases:** en las 464 lecturas con 5/3 sobra de 1 a 7 U(1), siempre con acción sobre u, d y e (R11645); también en las 48 con 8/3. Con 17/3, las clases 2, 6, 29 y 30 no dejan ninguno (R11646; *corregido en la integración 68: solo por cargas, con D = 0 dejan 2 o 3, sección 466*). Sin razón a mano. Fuera: compuestos, campos masivos y tres líneas.
- **Más de M53:** m_b ≪ m_t obliga a m_c ≈ m_t a primer orden (R11647); electrón con 8 campos; protón, primer operador con 4 neutros; sin taquión si L² > 1,244 en los planos 1 y 2.
- **Fuerzas:** partículas conocidas, 1,38, 1,29 y 1,21 a 10¹⁶, 10¹⁷ y 10¹⁸ GeV. M53 admite 5/3 con masas elegidas. Estimación.
- **Dos copias (R11550, R11551):** k_Y/k₂ = 5/3 − w²; 7/6 en las clases 10, 14, 25 y 34 con todo atado. Falta el escalar que una los dos colores.
- **Alcance de R11104:** solo hipercargas de tipo SU(5).

## 455. Fuerzas como parte común: M55 (R11580 a R11594)

*Corregido el 30 de diciembre, integración 67: M55 está apartada (sección 462).*

`core_diag.py`; repetido solo `forces`. m colores y n débiles de nivel 1 unidos por campos neutros; cargas enteras: k_Y = 4N − 4m/3 − n, N = 2.

| (m, n) | k_Y | k_Y/k₂ | k₃/k₂ | cuerdas con tres familias y campo que une |
|---|---|---|---|---|
| (1, 1) | 17/3 | 5,67 | 1 | – |
| (1, 2) | 14/3 | 2,33 | 1/2 | 67 |
| (1, 3) | 11/3 | 1,22 | 1/3 | 14 |
| (1, 4) | 8/3 | 0,67 | 1/4 | 1, M50 sin líneas |
| (2, 1) | 13/3 | 4,33 | 2 | 10 |
| **(2, 2)** | 10/3 | **1,67** | **1** | **1, M55** |

- Los datos piden k₃ = k₂: solo m = n.
- **M55, fila 171 de una línea de M50:** SU(3)⁴ × SU(2) × U(1)⁷; una débil es trozo de un SU(3) oculto. Versión A entera, cargas enteras, Q 7 − 4. Fuerzas con dos números elegidos (estimación).
- **Primer fallo (R11587):** el campo que une las débiles no tiene dirección con D = 0, tampoco con el U(1) anómalo; coste mínimo 0,95 (g²/4) v⁴. Pide masa² negativa a un lazo (R11588, conjetura).
- A primer orden quedan 13 parejas d, 6 L y 6 e; un doblete de Higgs da masa a dos up o a ninguno.
- **M50 con cuatro débiles:** 12 fuerzas y todas las parejas cargadas pesadas (cota superior), sin líneas. Sin Higgs, y color cuatro veces la débil. Laboratorio.
- Alcance de R11551: débiles que son un factor SU(2) entero (R11585).

## 456. El 1/6 de M52 (R11560 a R11572)

`core_sixth.py`, repetido entero.

| paso | clase | cuenta | partícula |
|---|---|---|---|
| 1 | sin girar | −1 + 1 | gravitón |
| 2 | sin girar | −1/2 + 1/2 | gravitón y fuerzas |
| 3, M52 | la de la operación | −1/6 + 1/6 | escalar (6̄, 2), 3 × 2 × 12 = 72, y 36 fermiones de una mano |

- El cuanto de 1/6 es de posición, de un plano a 1/6. En M30 es un fermión de la superficie y sí tiene términos cúbicos (R10707).
- Regla: suma de clases ≡ 0 mod 6, carga de las propias fuerzas (R11564). Común a M50, M52 y M30, como el primer nivel, 0,816 M_s ≈ 7 × 10¹⁷ GeV.
- Sin término cúbico con dos fermiones cargados (R11567). Sin estado pesado protegido por su carga (R11565). Sin prueba propia a nivel árbol (R11572).
- Q en la clase 0 o en la 1 según el sitio elegido para las fuerzas (R11566).

## 457. La energía a un lazo no elige el techo (R11500 a R11512)

`core_min.py`; repetidos `joined`, `zero` y `mass`. Clase (7, 1, 2)/6, once lados izquierdos sin taquión.

- V es constante en todo campo sin girar y plano: sin camino entre cuerdas de V distinta. Al menos ocho teorías.
- V: −0,0333 (256 fuerzas); −0,0070 (132, dos); **+0,0132 (88, dos, en el techo; y 114, 114, 116, 166, 170)**; +0,0233 (130). El empate es exacto: W₂ cambia h por la función derecha, con signo −1 (visto en tres puntos).
- **M52, silla (R11508):** en g² M_s²/(8π²), planos 1 y 2: −6 (24 complejos), +3 (60); plano 3: −1 (24), +2 (15); el resto, 122, cero. 48 negativos de 245. Solo pesan las cargas abelianas. La otra cuerda del techo, también silla.
- Sin calcular: masas de los campos de los puntos fijos y final de la caída. Dilatón sin fijar.
- El signo relativo de la parte bosónica no lo cubre el control supersimétrico: deducido dos veces a mano.

## 458. La ley, estado a 30 de diciembre (integración 66)

| | versión A (R11480) | versión B (R11604) |
|---|---|---|
| impuesto | Espín, Una, Todo gira, Peldaño, **Cero** | Espín, Una, Todo gira, Carga, Fase, **2 × 3** |
| deducido | D = 4; el 3 si el primo es nuevo; quiralidad; sin supersimetría | D = 4; ángulos (1, 1, 2)/6 o (1, 2, 3)/6 |
| ejemplo más cercano | ninguno en pie: M55 (corregido, sección 462), M53 y las otras 43 con 5/3, apartadas porque sobra una fuerza | M43, 5/3 y dos up iguales |
| falta | causa de Cero: probadas consistencia, menos fuerzas, estabilidad, peso de los puntos fijos y energía | causa del 2 × 3 |

Se cruzan en M54 (Cero, Carga y Fase; no Peldaño, porque conserva supersimetría).

## 459. El tercer paso con un hecho observado (R11790, R11791)

*Ampliado el 30 de diciembre, integración 68: sobran tres de las condiciones impuestas del paso 3 (sección 465).*

`core_lineas.py`; el argumento, de R10729.

| paso | cuenta | impuesto | observado |
|---|---|---|---|
| 1 | 26 = 2 + 24 | cuerda de solo bosones | – |
| 2 | 10 = 2 + 8 | supercuerda a la derecha | espín 1/2 |
| 3 | 4 = 2 + (8 − 6) | una operación; una supercarga de cada clase; lo quieto es espacio | materia ≠ antimateria a igual mano |

- Planos girados 0, 2 o 3: D = 10, 6 o 4. La antipartícula invierte los (D − 2)/2 signos de espín, y la mano se multiplica por (−1)^((D − 2)/2): −1, +1, −1, +1 en D = 4, 6, 8, 10. En D = 6 y 10 las cargas de una mano incluyen las opuestas.
- Vale para toda red izquierda y cualesquiera líneas. Cubre M20, M30, M43 y M54.
- **No da** el 2 × 3 ni, sin «la más corta», el 3 (orden 4: R11166, R11263). La mano se midió en D = 4: une dos hechos, no explica D = 4.
- R11612 queda sustituida por R11791. R11604 sigue en pie.

## 460. «Dos fuerzas enteras, luego D = 4» y las líneas de Wilson (R11760 a R11771, R11780 a R11789)

`core_quark.py` y `core_lineas.py`, repetidos enteros.

- **Sin líneas (R11762):** en E₈ × E₈ y Spin(32)/Z₂ los órdenes 2, 3 y 4 no dejan SU(3) y SU(2) enteros a la vez. Son los de D = 6 en la versión B. Quedan 6, 7, 8 y 12, y D = 4. Segunda vía: las 256, 6561 y 65 536 clases de E₈/nE₈ (R11780).
- **Con líneas (R11788), falso:**

| cuerda de D = 6 | grupo | H − V | SU(3) y SU(2) |
|---|---|---|---|
| T⁴/Z₃, una línea | Z₃², 9 | 320 − 76 | en distinto E₈ |
| T⁴/Z₃, dos líneas = R11080 | Z₃³, 27 | 278 − 34 | en el mismo E₈ |
| T⁴/Z₂, cuatro líneas | Z₂⁵, 32 | 288 − 44 | en el mismo E₈ |

- En T⁴/Z₃ las líneas son de orden 3, como mucho dos, y det I = 9 elevado al número de líneas (R11783). Color solo con elementos de orden 2: hacen falta 4, 5 o 6 (R11786).
- **Múltiplo de 6 (R11763):** si color y débil nacen de fuerzas mayores sin U(1) nueva en esos bloques. En E₈ × E₈ el bloque es siempre exp(2πiY) (R11764).
- **Falso:** «Q pide los dos primos» (R11766). Menor orden con ambas fuerzas en SU(5), SO(10), E₆, E₇ y E₈: 2, 3, 4, 5 y 6.
- **Falso:** «con líneas el orden total es múltiplo de 2 y 3».

## 461. Dos primos distintos (R11740 a R11752)

`core_steps.py`, repetido entero.

- Giro (0, a, b, a + b) sobre rango ≤ 6 con dos primos: solo 2 y 3 (R11740). En la versión B, «2 × 3» se cambia por «dos primos distintos», y D = 4 (R11741).
- **CORRECCIÓN (R11746):** el determinante se pide también a las potencias. Cae (1, 5, 6)/12, cuyo cuadrado es (1, 5, 0)/6. Quedan (1, 1, 2)/6, (1, 2, 3)/6 y (1, 4, 5)/12. En la tabla de la sección 452, el orden 12 solo tiene det 3.
- Versión A: 2 × maneras ≤ 24 con dos primos solo en el orden 6; techos 24, 8, 2 y 1/3 (R11742, R11743).
- **Falla (R11744, R11752):** en B el orden 2 da D = 6. Ninguna frase probada da 26, 10 y 4 como únicas salidas.
- Rivales con un solo primo: 7 y 8 (R11750). M54 es la única de M30, M43, M51 y M54 con la fórmula en los dos lados (R11749).

## 462. M55, apartada (R11680 a R11686)

`core_m55.py`, repetido entero. **CORRECCIÓN de las secciones 455 y 458.**

- Con todo lo neutro encendido sobra una U(1): B′ = (0⁸; −1, −1, −1, −1, 1, 1, 3, 3)/3. Vale 1/3 en Q, −1/3 en u y d, 0 en los L y e netos y en los Higgs. Sin anomalía.
- Los 282 escalares sin color ni carga tienen B′ = 0. Leptones: 6 − 3, con 3 L y 3 e sin masa a ningún orden.
- La masa a un lazo del campo que une las débiles no se ha calculado; ya no decide.

## 463. Solo nuestras fuerzas, en la versión B (R11720 a R11729)

`core_forces.py`; repetidos `length`, `classes`, `point`, `window` y `partner`, no `table`, `daughters`, `lean`, `oddd` ni `look`.

- Con todos los escalares y D = 0 del grupo entero, ninguna fuerza de más sobre la materia en M30, M33, M36, M37, M38, M43, M44, M46 y M47. M51, por datos guardados. M43 conserva 12 de 66.
- Con su paridad guardada, M46 y M47 conservan B − L (como R10680).
- **Por qué (R11724, a mano, solo cargas):** L = −3Q por la anomalía débil; X = b (B − L) + hipercarga; la suma por familia es −b; los neutros suman +3b; con supercarga derecha cada uno trae un escalar con la misma X. No incluye D = 0 ni la paridad. *Precisión de la integración 68: si X distingue familias hace falta Σq ≠ 0 o usar las mezclas (sección 465).*
- Prueba al revés (R11725): añadidos los escalares que faltan en la versión A, se libran 397 de 397 (17/3), 48 de 48 (8/3) y 184 de 464 (5/3).
- **Falso:** «hacen falta estados bajo cero» (M54, R11726). Con h ≤ 6 sí, por R11627.
- **CORRECCIÓN a R10662 (R11729):** con la paridad guardada y D = 0 entero queda algo vivo en 128, 164, 172, 205 (una) y 203 (dos); en 72 y 122 no se halla D = 0.

## 464. M56, la hija 51 de M43 (R11730 a R11732)

- Un solo up cúbico. 256 paridades hacen impares los tres pares d de más; 192 pasan todo por cargas y D = 0. Entonces QQd̃, QLd y ued̃ están prohibidos mientras la paridad viva.
- 12 conjuntos de 14 a 21 valores, 1 a 8 escalas libres, sin obstáculo a F = 0 hasta cuatro campos y sin QQQL ni uude hasta cuatro valores.
- **Primer fallo, las fuerzas:** *Corregido el 30 de diciembre, integración 70 (sección 478): con las masas de verdad ninguno de los 12 junta las fuerzas.* Con gauginos y higgsinos a 3 TeV, error 0,32 a 0,82 a 10⁹ GeV (7 de 12 bajo 0,5) y 0,93 a 1,52 a 10¹⁰. M43 da 0 en la misma prueba. Prueba necesaria, no suficiente.
- Quedan una fuerza oculta de más, sin calcular su mezcla con la hipercarga, y al menos 25 pares de carga ±1/2. Sin vacío.

## 465. El tercer paso con menos frases impuestas (R11820 a R11827, R11833)

`core_audit.py`, repetido entero. Demostraciones a mano de un solo autor de la línea; revisión pedida a Astra.

**Hecho observado, forma fuerte:** Q_L siente la débil y el *antiquark* izquierdo no; el color no tiene mano neta.

1. D = 6 y 10 caen: (D − 2)/2 par, la antipartícula conserva la mano.
2. D = 8 cae (R11824): N (3, 2) + 2N (3̄, 1) dejan N tr C³ tr W²/12, de grado cinco. Un solo B con k₃ > 0 traería k₃ tr C² tr C³, que nadie cancela.
3. En D = 4, si una dirección interna i está quieta bajo **todas** las operaciones derechas, ψ₁ψᵢ de modos cero cambia la mano, conserva GSO, no toca cargas y conmuta con todo: gemelos (R11820). Luego giran las seis y 4 = 2 + (8 − 6) (R11821).

| | antes (R11790) | ahora (R11821) |
|---|---|---|
| impuesto | supercuerda; una operación; una supercarga de cada clase; quieto = espacio | cuerda heterótica débilmente acoplada, con lado de supercuerda |
| observado | materia ≠ antimateria a igual mano | lo mismo, en forma fuerte, y color sin mano neta |
| deducido | D = 4 | D = 4; giran las seis; quieto = espacio |

- **Forma floja** (Q_L sí, quark derecho no): sin supersimetría no basta (R8382 en D = 10, R8383 en D = 6). Con las supercargas y solo nuestras fuerzas, sí (R11823).
- Varias operaciones con supercargas dejan 1, 2, 4 u 8 quietas: D = 3, 4, 6 o 10 (R11822). Corrige R10723.
- **El orden, sobre los espinores (R11825):** (1/2, 1/2, 1/2) tiene orden 2 en posiciones y 4 en espinores, separa manos (3/4 y 1/4) y no conserva supercarga. Precisa R11161.
- **Fuerza extra (R11826, R11827):** Σℓ = −3Σq y la anomalía gravitatoria es −3Σq. Con Σq = 0 no faltan neutros: L_μ − L_τ escapa. La mezcla observada iguala los q. La supersimetría da el escalar, no una dirección con D = 0: B − L con tres ν_R es el contraejemplo mínimo. Precisa R11724.
- **El 3 sigue impuesto** (R11833). El hecho se midió en D = 4: une dos hechos, no explica el 4.

## 466. ¿Obligan los hechos a la supersimetría derecha? (R11828 a R11832)

Tres hechos: materia con mano, solo nuestras fuerzas, ningún taquión a nivel árbol. **Ni deducida ni refutada.**

| cuerda sin ella | todos los neutros | con D = 0 | falla |
|---|---|---|---|
| clases 2 y 6, 17/3 | 48; 0 U(1) de más | 42; 2, una anómala | D = 0 |
| clases 29 y 30, 17/3 | 36; 0 | 24; 3, una anómala | D = 0 |
| M50, cuatro débiles unidas | 12 fuerzas (R11591) | **12 de 84**, D = 0 entero, 3 arranques | con F = 0 cúbico, 19: vuelve 4(B − L) − 2Y |
| M57 | 0 | 15 de 18; un SU(3) y una U(1); con F = 0, una más | secciones 468 y 469 |

- **CORRECCIÓN de R11646 y de `core-forces` 4.3:** las cuatro clases pasan solo por cargas. R11726 no cambia, le basta M54.
- F = 0: tres arranques con coeficientes al azar permitidos dan 19. La sección 469 demuestra que no hay menos.
- Con ella, M51 pasa las tres en un punto. M27 y la 610, sin mirar.

## 467. Tres líneas de M50, y una línea con la hipercarga en parte oculta (R11700 a R11713)

`core_triple.py`; repetidos `classes`, `blocked`, `five`, `best`, `second`, `mass` y `hidden`, y `lines`, no `big`.

- **Tres líneas:** 184 490 tríos con Cero en los 27 puntos; 15 862 con SU(3) y SU(2) como factores, en 17 clases; 3 con tres Q netos y ninguna con k_Y ≤ 5/3.
- **Criba sin elegir Y (R11703):** una U(1) no anómala que ningún escalar sin color ni débil nota y que actúa sobre los quarks netos.

| líneas | sitios con tres Q netos | bloqueados |
|---|---|---|
| 1 | 70 | 22 |
| 2 | 202 | 162, con los 44 de 5/3 |
| 3 | 3 | 3 |

- En los 44, la misma carga: 0 en Q, + en un antiquark ligero y − en el otro (R11704). Hecho de la lista, sin demostrar.
- Queda sin decidir SU(4) × SU(2) con el color dentro del SU(4) (R11712).
- **Alcance de R11645 (R11713):** solo Y hecha de U(1). Con parte de Y en una fuerza oculta, 102 de 11 120 lecturas con k_Y = 5/3, en las clases 2, 6, 10, 14, 25, 27 y 34 de una línea, pasan por cargas.

## 468. M57, en reserva (R11707 a R11711, R11840 a R11851)

*`core-triple` la llama M56, etiqueta ya usada por la hija 51 de M43.* `core_m57.py`, repetido entero, con los once juegos de tamaños.

- Clase 2 de una línea: SU(4) × SU(3) × SU(2)³ × U(1)⁸, k_Y = 2 × 30/36 = 5/3, Q 4 − 1, u 3, d 3, L 6 − 3, e 3. Segundo programa: mismos 456 fermiones y 474 escalares.
- 15 de sus 18 neutros entran en D = 0. Los otros tres son un triplete de un SU(3) oculto.
- **Masa² a un lazo**, en g² M_s²/(8π²), planos sin línea en L² = 1 y el de la línea en 1,5: parte girada P · I/12 más un tercio de la curvatura del toro.

| campo, planos 2 y 3 | girada | toro | total |
|---|---|---|---|
| triplete oculto | +2 | −6,57 | −4,57 |
| tripletes de color | 0 | −5,26 | **−5,26** |
| dobletes de Higgs | +1 | −7,87 | −6,87 |

- En esos planos, negativos los 68 de 68; 18 con color. En los once juegos de tamaños, si el oculto es negativo, el de color lo es más (R11845). En el plano de la línea el signo depende de la definición (−3,19 o +0,78), porque no está en reposo (R11843).
- Con solo los 15: X = número bariónico en los quarks, 3/2 en e; fotón sin masa excluido (R11849).
- **R11714 queda sustituida por R11851.** No calculado: el mínimo con los 15 encendidos y los 135 escalares de los puntos fijos. V = 0,17 M_s⁴ y el dilatón se escapa.
- **R11109:** mínimo solo en los tamaños del toro.
- **Versión A sola: ninguna candidata probada hoy.** No prueba que la supercarga sea obligatoria.

## 469. D = 0 y F = 0 en M50 con cuatro débiles: siempre B − L y un cuarto color (R11860 a R11870)

`core_fzero.py`, repetido entero, misma salida. Nivel árbol, W cúbico, un autor.

Neutros sin girar del primer E₈, por plano i = 1, 2, 3: flechas entre x (2 copias), y (2) y z (1). A: z → x, B: x → y, S: y → z. Los tríos cúbicos son solo los circuitos (R11860).

1. **F = 0:** S_i B_j = S_j B_i; A_i S_j = A_j S_i; B_i A_j = B_j A_i.
2. Si un A ≠ 0, una componente a da a_i S_j = a_j S_i, luego S_i = a_i s, con una sola fila s ∈ ℂ².
3. **D = 0 en y:** Σ B B† = Σ S† S ∝ s† s. La dirección de y perpendicular a s queda sin campos.
4. Si A = 0, D en z da S = 0 y D en y da B = 0. ∎ (R11861)

- Queda K = (3, 1, 1, 1, 0, 0, 0, 0): +1 en Q, −3 en L; con las seis raíces que la unen al color, SU(4) × SU(2) × U(1) = 19 (R11862). Los girados tienen K = 0. K no es anómala sobre los 896 fermiones (R11864).
- El 19 se alcanza, ε = 0,3 y 0,05, violación 10⁻²⁸ (R11863).
- **En la madre supersimétrica** y tiene 4 copias: tres campos como matrices de Pauli con fases 1, e^(iπ/3), e^(2iπ/3) cumplen D = F = 0 y no dejan ninguna fuerza del bloque (R11866). El signo quita esos campos (R11867).
- **M57 (R11868, R11869):** dos tríos comparten un campo C.

| encendidos | U(1) de más | SU(3) oculto | fuerzas de 40 |
|---|---|---|---|
| 15, D = 0 | 1 | sí | 22 |
| 15, D = F = 0 | 2 | sí | 23 o más |
| 18, F = 0, C ≠ 0 | 1, sobre Q, u, d, L, e | no | – |

- **Alcance (R11870):** esta lectura de M50. No refuta la versión A: faltan 67 cuerdas con dos débiles juntas y 14 con tres.

## 470. Cero y el giro solo a la derecha dan k_Y ≥ 7/3; un escalón por debajo, 5/3 (R11660 a R11676)

*Corregido el 30 de diciembre, integración 69 (sección 473): el escalón de las 473 no es siempre −1/6 (396 sí, 77 no), y 7/3 con Cero descansa en 9 cuerdas.*

`core_direct.py` y `core_direct.cpp`; repetidas aquí solo las cotas a mano; las listas, no, solo sus sumas. L = Niemeier menos A₂, derecha E₆, giro (1, 1, 2)/6, un V con 6V ∈ L.

- **Cotas (R11660):** p² ≥ 2 en L* + V, L* + 2V y L + 3V. Un estado con p² tiene energía p²/2 − 1; los siguientes valores son 5/3, 4/3 y 1, o sea −1/6, −1/3 y −1/2.
- **Cero estricto (R11661, R11662):** fuerzas = 18 + [8(h − 3) + 2x]/3, x de 0 a h − 3. Con toda fracción encerrada, k_Y = 17/3 − 2w² ≤ 5/3 pide cuatro SU(2) ocultos: 30 + 8 = 38 fuerzas, luego h ≥ 9.

| 17 redes con h ≥ 7, 25 cortes | n = 0 | n = 1 |
|---|---|---|
| desplazamientos | 321 | 49 804 |
| menor k_Y con tres familias | **7/3** | **5/3**, en 473 |
| con un solo up pesado y k_Y = 5/3 | 0 | 70 |
| y toda fracción encerrada | 0 | 15 |

- **CORRECCIÓN de R11631:** con n = 1 sí hay un solo up pesado, fuera de sus listas. Cero tampoco prohíbe el top: D₈³ (4, 5, 2), con k_Y = 7/3 (R11666).
- **M58** (el informe la llama M57): A₁₁D₇E₆ − A₂(E₆), (200, 41, 12, 19). 52 fuerzas, 12 estados a −1/6, tres parejas extra de d; 512 de 576 paridades con D = 0 por cargas, 64 sin fuerza de más (R11670, R11671). Las tres parejas son pares en las 512: el protón no está guardado (R11672). F = 0, sin mirar.
- **Sin cerrar:** A₄⁶ y A₃⁸ en el caso no estricto, líneas de Wilson, giro (1, 2, 3)/6; 12 búsquedas de k_Y cortadas en E₆⁴ con n = 1.
- **Veredicto (R11676):** Cero no es condición para nuestra cuerda. La versión B queda sola.

## 471. M56 por un segundo camino, y lo que dice sin elegir vacío (R11880 a R11893)

`core_check56.py`, `core_check56_right.py`, `core_check56.cpp`. Segundo programa de la misma línea, nivel árbol, punto simétrico. Los dos comparten la definición y la hipercarga guardada.

- **Construcción:** una red entera par de rango 22 y determinante 3; giro real sobre E₆; fases de los puntos fijos por invariancia modular. Mismas 42 + 22 = 64 fuerzas y mismos 310 fermiones izquierdos, por carga y clase; también las torsiones vecinas, 364 y 346 (R11880). Las 22³ componentes de la anomalía con la razón 1/12 (R11881).
- **CORRECCIÓN a `core-direct` §6 y a la descripción «hija de M43»:** M56 es **una** operación sobre N(A₇²D₅²) − A₂, SU(8) × SO(10)² × SU(5) × U(1) antes del giro (R11882), con h = 8 y n = 3 (R11930, sección 473).

| clase | fondo derecho | izquierda, lo más bajo | nuestra materia |
|---|---|---|---|
| sin girar | −1/2 | −1 | d 2 + 1, anti-d 2 + 1, L o H_d 2, H_u 1 |
| g | −1/6 | −1/3 | H_u 1 y 1 |
| g² | 0 | −1/3 | Q, u, e y d 2 + 1; L o H_d; H_u 2 |
| g³ | 0 | −1/3 | L o H_d 1 y 1 |

- El 1/6 de la clase g no da ningún quark ni leptón cargado (R11885). Top: Q suelta × pareja u × pareja H_u, todo en g² (R11886).
- **En todo vacío que conserve el electromagnetismo:** carga libre múltiplo de 1/2, niveles masivos incluidos (R11887); una partícula estable de carga semientera (R11888). 88 componentes, 28 sin carga oculta no abeliana: **primer problema**. Razón: el vector que mide cargas enteras tiene norma k_Y/2 + 1/2 + 2/3 = 2 con 5/3, y sería un portador de SU(5).
- Con todos los neutros encendidos no queda simetría discreta sobre la materia ligera (R11889). Con todo sin masa b₃ = +1 y b₂ = +13: algún par tiene que ganar masa (R11891). Primer nivel, 0,816 M_s (R11892).
- Ninguna predicción común a las diez cuerdas de la versión B, medible y propia (R11893).

## 472. 2 × 3 no hace las tres familias (R11940 a R11952)

`core_two_one.py`. Giro (1, 1, 2)/6 solo a la derecha.

- **Copias con las mismas 22 cargas (R11940, R11941, a mano):** sin girar 2 o 1; g 1; g² 2 o 1; g³ 1. Sumando clases, como mucho 2.
- **CORRECCIÓN a la lectura de `core-check56` §3 (R11944):** los tres estados de g² son 2 pares + 1 impar bajo x → −x, y un campo de cargas dadas toma una sola fase. La pareja y la suelta tienen cargas distintas y vienen de **dos** tríos: 3 + 3 → 2 + 1.
- Neto impar ⟹ al menos una suelta o un espejo suelto (R11942). Tres Q idénticas solo por una simetría oculta; ejemplo en N(A₁₁D₇E₆) − A₂(E₆), k_Y = 5/3 (R11943, laboratorio).

| 507 lecturas de 473 cuerdas | |
|---|---|
| Q = pareja + suelta, sin espejos | 465; 274 sin girar, 68 en g² |
| un solo up pesado | 81: 16 de las 68 y 65 de las otras 439 |
| masa up a primer orden | 311; 229 con dos iguales |

- **Regla de la masa en g² (R11947):** solo el determinante de los tres puntos; vive solo suelta × pareja × pareja. Higgs en pareja, una masa; Higgs suelto, (m, m) (R11948).
- **M56 (R11949 a R11951):** con el Higgs del top y valores sueltos, rango up ≤ 2 a todo orden, salvo que el Higgs ligero mezcle los dobletes 60, 100 o 102. Valores mínimos: top 0, Q pareja × u suelto 1, Q pareja × u pareja 3. El término de un valor usa el neutro **25**, permitido y apagado en los 12 conjuntos. *Integración 70 (sección 477): su coeficiente no es cero, pero el 25 no puede encenderse.*
- **Veredicto (R11952):** «tres familias, una distinta» no es consecuencia de 2 × 3. El reparto viene de dos planos iguales y uno distinto; también sale con orden 4 (R11266).

## 473. El peldaño de 1/6 no es el origen de k_Y = 5/3 (R11920 a R11931)

`core_rung.py`.

| de las 473 (n = 1, tres familias, 5/3) | |
|---|---|
| −1/6 en la clase de la operación | 396 |
| solo −1/3 en la clase del tercio | **77** |

- **CORRECCIÓN a la sección 470 y a la parte 65 de la guía:** «un escalón» no quiere decir siempre −1/6 (R11920). p² = 5/3 = k_Y es casual (R11921). M53, versión A, tampoco lo necesita.
- **Reglas de suma.** De Σ (r · v)² = 2h v² en cada una de las ocho redes izquierdas de la misma cuerda (R11923). Con la clase del tercio:

        (6 + T) k_Y = 2 A + B − C + 6 E

  A, B, C: ΣY² de estados con p² = 2, sin girar de fase 1/2, de la clase del tercio con la fase de energía cero, y sin girar con las otras fases. T y E: número y ΣY² de los de p² = 4/3 en la clase del tercio (R11924). M58: 2/3 + 23 − 41/3 = 10 = 6 × 5/3. M54: 28/3 + 28 − 70/3 = 14 = 6 × 7/3.
- Son nueve y no más (15 términos constantes, 6 obstrucciones; R11925). La novena, pesos 2, −2, −1, 1 y 6, es la única que ve el −1/6 y no prohíbe 5/3 con Cero (R11926, R11927). Residuo 10⁻¹⁵ en 561 lecturas.
- **«Cero ⟹ k_Y ≥ 7/3» descansa en 9 cuerdas** con tres familias (3, 3 y 3); con las proporciones de n = 1, no ver ninguna a 5/3 tiene probabilidad ≈ 0,23 (R11929). El argumento por longitudes falla: la parte oculta no está acotada (R11928).
- El estado de −1/6 no es una partícula; la primera con sus cargas, 1,83 M_s (R11931).

## 474. Lo que el tercer paso deja libre, y los grupos ocultos de M56 (R11980 a R11996)

`core_hidden56.py`. Condensados de teoría de campos, K = −ln(S + S*), factores de orden uno, 12 conjuntos de `core_forces_51.json`.

- **Dilatón (R11989, a mano):** dos direcciones quietas a cada lado, 2 × 2 = 4: gravitón (2), dilatón y axión. La operación no actúa en ellas.

| oculto, nivel 1 | C | T | b = 3C − T |
|---|---|---|---|
| SO(8) | 6 | 3, tres octetes de una clase | +15 |
| SU(3) | 3 | 11 | −2 |
| SU(2), dos veces | 2 | 14 | −8 |

- Con cualquiera de las 512 paridades que hacen impares los tres pares extra de d, **ningún D = 0 con SU(3) entero** (R11981, programa lineal exacto). SO(8) no baja de SO(5): siempre condensa algo, con C de 3 a 6 (R11982).
- **Sin carrera (R11986):** el equilibrio con SU(3) pide octete² = 1 en unidades de la cuerda, donde SO(8) ya es SO(5), con el mismo exponente. **CORRECCIÓN a R10300:** T₂ ≥ 3(C₂ − C₁) supone materia pesada; sin ello queda T₂ > C₂ − C₁ (R11987), aquí 3 > 3.
- **Sin mínimo de energía cero con S solo (R11988, simbólico):** media de masas² = −4 m₃/₂², para todo W(S).
- **Escala (R11985):** m₃/₂ de 5·10⁸ a 2·10¹⁰ GeV con x = 20 y de 10⁴ a 7·10⁵ con x = 30, octetes a M_s; por 0,004 con las masas guardadas (R11984).
- **CORRECCIÓN al alcance de R11731 (R11990, R11991):** contando desde 0,

| conjuntos | término de W con sus propios valores |
|---|---|
| 5, 6, 10 | ninguno a ningún orden |
| 0, 1, 4 | ninguno hasta 24 campos |
| 2, 9, 11 / 3 / 8 / 7 | con 7 / 9 / 11 / 22 campos |

- Ninguno da la constante que frenaría el dilatón (R11992, compensaciones sin buscar en cinco).
- **Fuerzas con m_S = m₃/₂ del SO(8) (R11993, R11994):** *Corregido el 30 de diciembre, integración 70 (sección 478): con las masas de verdad ninguno de los 12 junta las fuerzas.* Gauginos a 3 TeV, 10 de 12 en el mínimo con constante, x = 17,5 a 18,5, m_S = 8·10⁷ a 4·10⁸ GeV; gauginos a m_S/100, 0 de 12. Elegidos: gauginos, constante, conjunto y factores. Reproducidos: ninguno.
- **Veredicto (R11996):** M56 sigue candidata; comparte la huida del dilatón.

## 475. Tres planos, tres clases: una razón para el 3 en la versión B (R12007 a R12009, R12020 a R12034)

`core_gauge2d.py`, `core_classes.py`. Lado derecho, n planos internos, D = 10 − 2n. Estado r = (r₀; r₁ … rₙ); q = Σ rᵢ; clase c = q − n r₀ módulo n.

| n | D | 8 bosones sin masa = fuerzas + (q = +1) + (q = −1) | con supersimetría, q ~ q − n |
|---|---|---|---|
| 1 | 8 | 6 + 1 + 1 | +1 = 0: materia y fuerza, iguales |
| 2 | 6 | 4 + 2 + 2 | +1 = −1: materia y antimateria, iguales |
| **3** | **4** | **2 + 3 + 3** | **tres restos distintos** |
| 4 | 2 | 0 + 4 + 4 | distintos, pero sin fuerzas |

- **Cuenta (R12007):** un paso de flujo espectral lleva un escalar de materia (peso 1/2, q = +1) a q = 1 − n con peso (n − 1)/2: 0, 1/2, 1, 3/2. Interior no supuesto libre. En 7 giros con n = 3 ningún escalar tiene imagen sin masa; en 4 con n = 2, todos (R12009).
- **Ley condicional (R12031, a mano, un autor).** Impuesto: heterótica con supercuerda a la derecha, supersimetría en el espacio, D par. Observado: hay fuerzas que viajan (quita n = 4); materia ≠ antimateria a igual mano (quita n = 1, 2). Deducido: n = 3, D = 4. Son hechos conocidos puestos juntos; une hechos medidos en 4D, no explica el 4.
- Clases = espín (2) × c (3) = Z₂ × Z₃; las seis, ocupadas (R12021). El giro (1, 1, 1)/3 las mide todas, y su cubo es (−1)^F (R12022).
- **LÍMITE 1, sin supersimetría no hace falta el 3.** M50: 766 lados izquierdos, una clase cada uno (R12023); pero la clase 0 lleva 88 + 88 fermiones con carga de cada mano (R12024) y la clase no fija la mano: 360 y 360 con c = +1 (R12025, limita R12009). Contraejemplo: media vuelta en los tres planos, fases 1/4 y 3/4 (R12026, solo sector sin girar). Un tercio de vuelta da tres fases también en D = 8 y 6 (R12027).
- **LÍMITE 2, el 2 × 3 de la operación de B no es el de las clases (R12028).** De (1, 1, −2)/6, g² mide c; g³ no ve el espín, separa la pareja de planos del suelto. Qué obliga a ese segundo 2: nada de lo observado que se ha probado (sección 479).
- **LÍMITE 3:** no sale ni −1/6, ni 1/72, ni 1/144, ni 24/12 = 2; solo 8 − 2n (R12029, R12030).
- **CORRECCIÓN a R11833** («ninguna razón nueva para el 3»): hay una, con supersimetría, para tres planos; no para el giro de un tercio.

## 476. Una supersimetría más en la superficie: 26 y 10 sí, el 4 no es el nuestro (R12000 a R12006, R12010 a R12012)

`core_gauge2d.py`. Casi todo, literatura.

| N | piden los fantasmas | D | vibran | energía | la ley del dueño |
|---|---|---|---|---|---|
| 0 | 26 | 26 | 24 | −1 | 24, −1 |
| 1 | 15 | 15 ÷ 3/2 = 10 | 8 | −1/2 | 8, −1/2 |
| 2 | 6 | 6 ÷ 3/2 = 4 | **0** | **0** | **2, −1/6** |
| 3, 4 | 0 | – | – | – | – |

- Se acaba en N = 3 porque la carga del fantasma es cuadrática en el espín y su tercera diferencia es cero (R12000).
- La cuerda N = 2 tiene (2, 2) o (4, 0) y una partícula; la heterótica con ese lado derecho, 2 + 1 o 1 + 1 dimensiones (R12003).
- **CORRECCIÓN a la duda de `core-mode` §5:** la forma N = 2 de Berkovits y Vafa, 6 = 3(D − 6)/2 + 3(10 − D)/2, vale para todo D par: es otro lenguaje, no el tercer paso (R12006). La equivalencia no la hemos comprobado.
- Rival publicado: D = 2 + 16/K = 10, 6, 4, 3, doblando K; primera excitación 1/5 en D = 4, y una revisión posterior no admite más de tres dimensiones con K = 8 (R12011).
- **Veredicto (R12012):** apartada como ley de los tres pasos; queda como causa común de 26 y 10.

## 477. M56: el campo 25 no da el charm, y el juego 5 cae por dos masas (R11960 a R11969, R12060 a R12068)

`core_charm56.py`, `core_ratio56.py`. Árbol, supersimetría exacta, juegos contados desde 0.

- **Campo 25.** Par en las 2048 paridades de materia; |λ(Q u H 25)| = 9,931 = π (Γ(1/3)/Γ(2/3))³/√6 (R11961). Con él encendido siempre queda una F con un solo término, en las 192 buenas (R11962; una a mano, el resto programa entero, *numérico*). **CORRECCIÓN a la sección 472 y R11951:** no es la vía al charm.
- **Higgs mezclado (R11963 a R11967):** 12 juegos con simetría R de orden 3; en 10, charm/top ≈ 0,49 √X₂₆, con X₂₆ elegido. Un up, dos down y dos leptones quedan sin masa.
- **Juego 5, Higgs 60 y 18 (R11968):** top, bottom y tau con un valor, 268, y el mismo coeficiente, 1,58057 (dividido por 2π). Por cargas, charm, strange y muon llevan 268 · 2 · 26; primera familia y una pareja d, sin masa.

Los valores se cancelan entre columnas: prueba sin números libres.

| | cuerda | medido a 2 · 10¹⁶ GeV, con supersimetría |
|---|---|---|
| charm/top | **0** | 0,0028 |
| muon/strange | **1** | 4,3 |
| tau/bottom | 1 | 1,3 |

- **Strange = muon (R12060):** el reflejo en la raíz rota Q269 − L275 (leptón como cuarto color) deja fijos el Higgs 18 y 268, 2 y 26. Con A₀ = π (Γ(1/3)/Γ(2/3))³ = 24,326, c = A₀³/[2 √54 (2π)³] = 3,9486 (R12061).
- **Charm (R12062):** dos triángulos de raíces con signo contrario; cero en los 60 repartos y tres marcos. Siguiente término, 16 valores. También es cero el charm 3 · 28 · 267 del juego 10. **CORRECCIÓN a R11968:** las tres columnas iguales lo son solo por cargas.
- **Lección:** un término permitido no es una masa. Calcular el coeficiente antes de aceptar un punto.
- **Salida (R12064, R12065):** 267 · 295 · 308 da 7,91 al muon y 0,00 ± 0,12 al strange. Pide el 295, y un segundo término en la F del 25. Sin resolver.
- **Veredicto (R12068):** cae el punto; M56 sigue candidata.

## 478. M56: fuerzas y protón en un mismo juego, y los 12 anteriores fuera (R11800 a R11816)

`core_m56.py`. Un lazo, coeficientes 1, margen 3 por masa, gauginos y higgsinos a 3 TeV, un programa. Límite del error, 0,5.

- Las 192 paridades son 5 clases bajo reflexiones ocultas; con SO(8) entero, un solo problema de 50 campos (R11800).

| m_S (GeV) | 10⁷ | 10⁸ | 10⁹ | 10¹⁰ |
|---|---|---|---|---|
| 27 valores, solo D = 0 | 0 | 0 | 0 | 0,46 |
| los mismos, con F = 0 a cuatro campos | 0 | 0 | 0,32 | **0,84** |
| los 12 guardados, el mejor | 9,6 | 8,4 | 7,1 | **6,5** |

- **Juego de 27 (R11804 a R11807):** todas las parejas de más con masa, la menor 4 · 10¹⁴ GeV; intercambio de d extra, cero; QQQL pide m_S ≥ 3,2 · 10⁶ GeV. A 10⁸, 1/α = 17,5. **Primer fallo, F a seis campos:** productos solos de cinco valores. Elegidos: 27 campos, 14 tamaños, m_S, 1/α, gauginos, un Higgs ajustado. Predicho: nada. Sin mirar: charm, familias ligeras, neutrinos.
- **CORRECCIÓN a las secciones 464 y 474 (R11808):** «7 de 12» (R11732) y «10 de 12» (R11993) caen. A las parejas de carga ±1/2 sin término se les había puesto un tope de orden 5. Con las masas de verdad, 0 de 12. El «0 de 12» con gauginos a m_S/100 (R11994) usaba lo mismo y no se ha rehecho.
- Con masas de cinco valores o menos el programa no encuentra juego a 10⁹ ni a 10¹⁰ GeV en las intensidades probadas (R11802, R11803; coma flotante, no es prueba formal).
- Simetrías: ninguna de orden 2 carga W; las de orden 3 dejan dos parejas sin masa, o una F con un término solo de dos valores (R11810 a R11812).
- **La U(1) oculta que queda es inofensiva (R11813 a R11815):** sin anomalía, nula sobre la materia ordinaria; mezcla con Y cero a nivel árbol y ≈ 0,007 a un lazo.
- **Hija 110 (R11816):** error 0 de 10⁷ a 10¹⁰ con 31 valores, pero sus pares d son pares: m_S ≥ 6,4 · 10⁷ GeV. F = 0 sin mirar. Reserva fuerte.

## 479. Con la parte de orden 3 sola: qué se pierde sin el segundo 2 (R12040 a R12053)

`core_second2.py`, `core_second2_torus.py`. Versión B, giro (1, 1, 1)/3 solo a la derecha, un desplazamiento.

- **Dónde cabe (R12040, R12041):** det(1 − giro) = 27; una red par de rango 6 deja dos, E₆ y A₂³, con √(27/3ᵏ) = 3 y 1 copias en los puntos fijos; en los planos, siempre 3.
- **Masas en E₆ (R12042):** una clase de Q y una de u, acoplo ε · v: (|v|, |v|, 0) para todo Higgs. En A₂³ una sola masa está permitida y no se halló: 151 contenidos de dos puntos de partida, 13 con tres familias y k_Y = 17/3 (R12043; búsqueda acotada).

| red menos un A₂ | desplazamientos | tres familias y k_Y = 5/3 |
|---|---|---|
| E₆⁴ | 62 | 0 |
| A₇²D₅², del A₇ (la de M56) | 508 | 7 |
| A₇²D₅², del D₅ | 470 | 6 |
| A₁₁D₇E₆, del E₆ (la de M58) | 195 | 1 |

- **Las 14 (R12048):** charm = top en 6 y ninguna masa up en 8, a primer orden; D = 0 por cargas y sin fuerza de más en 7. F = 0 y el encierro de las fracciones, sin mirar.
- **M56 con g² sola (R12044 a R12046):** SU(4)² × SO(8) × SU(3) × SU(2)³ × U(1)⁷, 82 fuerzas; Y entera en SU(4) × SU(2)_R, k_Y = 2/3 + 1; seis familias. g³ rompe a SU(3) × U(1)_Y y deja tres.
- g³ no es la paridad de materia de M56 (R12049). El giro más corto con planos distintos es (1, 1, 2)/4; el más corto que contiene el tercio, (1, 1, 2)/6 (R12050).
- **CORRECCIÓN al alcance de la fórmula (R12052, con R11611):** con g² sola el vacío derecho es 0 y D = 4. (1/6)/(1/24 + 1/48 + 1/72 + 1/144) = 2 describe el giro con el 2 de más, no la causa de D = 4. Versión B; en la A el 2 es el del espín.
- **Veredicto (R12053):** el tercer paso de la versión B termina en un tercio de vuelta en tres planos. Impuesto: heterótica, supersimetría, D par. Observado: hay fuerzas; materia ≠ antimateria a igual mano. Elegido: el segundo 2, por el up pesado.

## 480. La cuenta de familias entre g² y g, y el patrón de M56 (R12100 a R12114)

`core_fourth.py`. 561 lecturas guardadas (508 con k_Y = 5/3, de 473 cuerdas) y un control de 1784 cuerdas sin pedir k_Y.

- **Regla exacta (R12100, R12101):** N(g) = N(g²)/2 + D. De los 36 pares (clase, potencia), los 3 de orden 2 dan cero porque g³ deja un plano quieto; los 8 de orden 3 dan la mitad; los 24 de orden 6, D. En copias, N(g²) = 3(a + b), N(g) = 2a + b + T. Vale en 4005 lecturas.
- **CORRECCIÓN al alcance de la sección 472 (R11944):** «3 + 3 a 2 + 1» es un caso de cuatro: N(g²) = 0, 3, 6 o 9 (R12102).

| en g² | cuerdas de 473 | con un solo up pesado, de 70 |
|---|---|---|
| SU(5) | 227 | 0 |
| SU(4) × SU(2)², Y dentro | 20 | 0 |
| SU(5) invertido | 23 | 8 |
| nada | 213 | 62 |

(Diez cuerdas tienen dos lecturas de clase distinta: la suma es 483.)

- 5/3 sale de tres patrones (R12104) y también sin ninguno (R12105). N(g²) = 6 es igual de común en el control: 73 % (R12108, R12109).
- **SU(5) en g² con dos tríos y sin u de más: dos masas up iguales o ninguna (R12106, a mano);** 1075 lecturas, una excepción con tres tríos y k_Y = 14/3.
- **Herencia (R12111):** los acoplos entre clases 1, g² y g⁴ respetan las fuerzas de g². En M56, strange = muon y bottom = tau salvo valores que noten el cuarto color: es la razón de R12060. El término del top tiene imagen con un neutro, N135, que ha de ser muy pesado (R12112).
- **Filtro para cuerdas nuevas (R12113):** una raíz rota de fase 1/2 que une Q, d con L, e. La tienen M56 y M38; no la tienen las 70, con M58 y M59, ni la hija 110. Condición necesaria.
- **Veredicto (R12114):** «cargas y familias salen de las dos partes» es propiedad de M56 y M38, no ley. **CORRECCIÓN a `core-second2` §11.**

## 481. Las 70 cuerdas con un solo up pesado: ninguna supera a M56 (R11900 a R11911)

`core_filter70.py`. Simetrías de orden 2 y 3 iguales para las familias, coeficientes 1, un lazo, límite del error 0,5.

- Ninguna de esas simetrías da carga a W (R11900). Embudo: 70 → 21 (protón guardado, parejas d inofensivas, D = 0 por cargas) → 3 (D = 0 entero, F de tres campos, masa para toda pareja), las tres con paridad bariónica (R11901 a R11903).

| | M56 | M59 = N(D₆⁴) − A₂, (16, 28, 40, 17) | M58 |
|---|---|---|---|
| protección | paridad de materia | bariónica: u d d, QQQL y u u d e nulos a todo orden en W | leptónica |
| fuerzas | 23 | 12 | 24 |
| error a 10⁸ GeV | 0, ajustado; 2,75 sin ajustar | 0,21 sin ajustar, 1/α = 12 en el borde | 6 a 17 |
| F | cuatro campos | tres; una F, la del 302, con un producto solo | tres |
| primer fallo | F a seis campos | F a cuatro campos (sección 482) | 12 componentes ±1/2 sin masa |

- **M59 (R11904 a R11906):** up por cargas, con el Higgs 291 (6, 4, 0; 13, 13, 11; 13, 13, 13). Cuatro componentes con color y fracción, de 10 a 16 valores. *Visto al integrar:* en los 21 puntos hallados dos dobletes de carga ±1/2 no tienen término hasta 16 valores; con los 85 campos pares encendidos, 15 y 21.
- **CORRECCIÓN a `core-direct` y al uso de R11672:** el protón de M58 está a salvo con paridad leptónica, si no hay un fermión neutro más ligero (R11907). Su fallo: cuatro SU(2) ocultos enteros apagan ocho neutros con D = 0 (R11908, R11909).
- (101, 400, 4, 48), sin d de más: nada guarda al protón (R11910).
- **Veredicto (R11911):** M56 sigue; M58 a reserva; M59, a reserva por la sección 482. Comparación desigual: solo M56 tiene un juego ajustado.

## 482. M59: hay charm y no hay vacío a cuatro campos (R12140 a R12151)

`core_charm59.py`. Paridad bariónica, W a cuatro campos con coeficientes calculados, D = 0 del grupo entero.

- **CORRECCIÓN a R11906 (R12140):** el mínimo de 11 valores vale solo para H291. Con H286, Q₂u₁ y Q₃u₂ llevan un valor, el 142, con |λ|/2π = 1,9914.
- **up = charm si el top viene de H291 (R12141):** los dos entran por los dos planos girados 1/6. Si domina H286, charm/top = √(X₁₄₂/(X₄₄ + X₇₉)), un número elegido (R12142). Con el 142 apagado, cinco valores y el factor ψ · (B₁ × B₂) (R12143).
- **Solo por cargas todo cabe**, con 24 valores (R12144). El corte X ≤ 6 de los programas anteriores cambia aquí una respuesta.
- **El choque (R12145, R12146).** D = 0 enciende siempre el 128. ψ = (66, 67, 68), ψ′ = (101, 102, 103), B₁ = (295, 297, 299) y B₂ = (296, 298, 300) son tripletes de un SU(3) oculto.

| ecuación | pide |
|---|---|
| F de 155 y 156 | 301 = 302 = 0 |
| F de 157 a 162 y de 165 a 170 | ψ × B = ψ′ × B = 0 |
| D = 0 | ψ × B o ψ′ × B distinto de cero: si no, una carga positiva o nula en todo lo encendido ha de sumar −1 |

- Los tres casos (paralelos; B = 0; ψ = ψ′ = 0) fallan en los ocho juegos de 85 campos pares. Búsqueda: 10⁻²⁹ a tres campos; 1,766 en 12 arranques a cuatro; sin paridad, 10⁻²⁹ a cuatro (R12147). Las demás protecciones de orden 2 y 3 caen antes.
- **CORRECCIÓN a R11905 (R12148):** el punto de 65 valores no es un vacío a cuatro campos.
- Fuerzas: el mejor 1/α va de 11 a 12,5; el borde del barrido no era la causa (R12149). Fracciones con color: 10, 11, 13 y 14 valores (R12150). El color queda solo en g²: strange = muon no está forzado (R12151).
- **Límite:** un término de más de cuatro campos podría compensar ψ × B solo con valores grandes (`heuristic`). Una protección de orden 4 o más, sin mirar.
- **Decisión:** M59 a reserva. Regla: D y F a cuatro campos con el grupo oculto entero y coeficientes calculados antes de contar masas. El juego de 27 de M56 tiene aún sus ocho ecuaciones de cuatro campos con coeficientes 1.

## 483. Paso 3: revisión independiente y dos caminos (R12180 a R12191)

`core_halves.py`. Fracciones exactas, supersimetría en el espacio, campos internos libres.

- **Revisión de Astra (su R8391, issue #1118, PR #1119, `eda0aab4`; no está en este registro).** R11820 se sostiene, y pareja a pareja: un eje interno común a cada (g, h) que conmuta anula el índice término a término, sin eje común a todo el grupo. Una pareja de SU(3) sin eje común es Z₂ × Z₂ (las tres medias vueltas diagonales) o contiene un elemento de traza compleja: det(1 − g) = conj(tr g) − tr g ≠ 0. En los tres giros que deja `core-steps`, con dos primos impuestos, las 32 de 36, 24 de 36 y 128 de 144 parejas que quedan generan un grupo de orden múltiplo de 3; solo el segundo pide además el 2. Condición necesaria; no se ha enseñado un índice distinto de cero.

| | dos medias vueltas | un tercio |
|---|---|---|
| direcciones quietas | 8, 4, 2 | 8, 2 |
| D | 10, 6, 4 | 10, 4 |
| una dirección girada devuelve | 1/48 + 1/24 = 1/16 | 1/72 + 1/144 = 1/48 |
| vacío NS derecho de una clase girada | −4/16 + 4/16 = 0 | −2/16 + 6/48 = 0 |
| 1 + 3 en 24 ÷ [(1 + 2)(1 + 3)] | elementos del grupo | maneras de cerrar |
| redes derechas con giro solo a la derecha | clases: potencia de 2; D₆, D₄ + 2A₁, 2A₃, 6A₁ | 3 (E₆) o 27 (3A₂) |
| mano en la clase sin girar | no; fases 1/4 y 3/4 en las giradas | sí |
| masas up a primer orden | (m, 0, 0) o (m, m′, 0) | en E₆, (m, m, 0) |
| tres familias | 16 → 1 en cada clase | E₆ con una clase de Q, o dos líneas |

- Redes: (1 − h₁)x + (1 − h₂)x + (1 − h₃)x = 4x ∈ L, así que |L*/L| es potencia de 2 (R12182). Ninguna sirve para los dos caminos.
- Dos medias vueltas como fases sobre E₈ dejan E₆, D₆ + 2A₁, A₇ o 2D₄: nunca un SU(3) aparte (R12187).
- Una tercera media vuelta que conmute da D = 3 (R12181, R11822): la quita el hecho observado, no la regla.
- **Veredicto (R12190, R12191).** Común: tres planos girados, 8 − 6 = 2. El primo 3 equivale a pedir una sola operación, la más corta. Ninguno de los tres hechos probados separa los caminos.
- **CORRECCIÓN a R11161 y a la sección 479:** «el primer orden que separa materia de antimateria» es para una operación; «termina en un tercio de vuelta» pasa a «termina en tres planos que giran». **A la sección 475:** 8 = 2 + 3 + 3 cuenta polarizaciones de la cuerda madre; el flujo espectral cambia también el peso y no identifica estados físicos.

## 484. Qué direcciones internas conservan un tamaño (R12200 a R12211)

`core_sizes.py`. Escalares neutros de la clase sin girar = media sobre el grupo de tr(g izquierda) · tr(g derecha interna). Regla conocida.

| giro | en los dos lados | solo a la derecha |
|---|---|---|
| ninguno | 36 + 96 = 132 | |
| (1, 1, 1)/3 | 18 | 0 |
| (1, 1, 2)/6 | 10 | 0 |
| una media vuelta | 52 | 44 |
| dos medias vueltas | 12 | 0 |

- Con giro solo a la derecha y cuatro supercargas, dilatón y axión son los únicos escalares sin carga izquierda, clases giradas incluidas (R12201).
- **Sin tamaño neutro no implica «no crece» (R12204).** Con c = número de direcciones planas independientes que mueven el plano de 1/3, clase sin girar (rango exacto):

| | c | c con nuestras fuerzas enteras |
|---|---|---|
| M56 | 3, abre a D = 6 | 1, acotada |
| M43 | 1, acotada | 0 |
| M51 | 0 | 0 |
| M30 | 3 | 1 |
| M44 | 2 | 1 |

  Los planos de 1/6 tienen c = 0 en las cinco. Con c = 1 no abre: 2 no es valor de a² − ab + b². M57, versión A, tiene los 18 neutros.
- **CORRECCIÓN a `core-large` §6 (R10870):** M56 no está del todo en la clase sin tamaños.
- «La izquierda no gira» y «sin tamaño libre» son independientes (R12208: M1; M56, M30, M44). Control con D = 6: giro (1, 1)/6 a la derecha, (1, 1)/3 a la izquierda sobre D₄, sin ningún escalar en la clase sin girar, H − V = 506 − 262 = 244 (R12209).
- En R11604, Fase se debilita a «la operación no mueve las clases de la red derecha» (R12210).
- **Abierto (R12205):** las clases giradas en M43, M51 y M56. **Impuesto:** que las dos quietas sean grandes.

## 485. El cuarto estado del paso 3: un axión que no fija θ en M56 (R12160 a R12171)

`core_axion.py`. Tamaños con coeficientes de orden uno.

- Las simetrías de fase del lado derecho giran W por tercios como mucho: 3 veces la clase de W es neutra, 1 y 2 no (R12160, como R10943). W⁴ acompaña siempre a W.
- **14 juegos de valores de M56:** 13 fases comidas; quedan de 2 a 15 con la universal. Productos neutros de 4 a 33 valores fijan las demás, con un empujón al menos 10⁴⁹ veces mayor que el que admite θ < 10⁻¹⁰ (R12161, R12162). En 12 de los 14 un producto de 2 a 11 valores con la carga de W fija también la universal (R12163).
- **En los dos con simetría de tercios (5 y 10):** m⁵/M_P = 4 · 10²¹ GeV⁴ a m = 10⁸ GeV, contra 3 · 10⁻¹⁵ admitidos: 10³⁶. Solo valdría con un gravitino de menos de 6 GeV (R12164). Con 1/α = 17,5 el peso e^(−2π/α) también sobra (R12166).
- E/N = (k₂ + k_Y)/k₃ = 8/3 si W no gira. Con un condensado de número C: acoplo al gluon 1 − 3/C, E/N = (8/3) · C/(C − 3); 16/3 en SO(8); sin acoplo con C = 3 (R12167, R12168). **Alcance de R9653, estrechado.**
- **Veredicto (R12171):** ni predicción ni conflicto; θ sigue abierto en M56.
- **Sin mirar:** simetrías que actúen a los dos lados (Z₄R de M45, que con los tercios giraría W en 1/6) y CP exacta rota solo por los valores.

## 486. Orden 3 solo con un único up pesado: M60 (R12120 a R12136)

`core_third.py`. **M60** = N(A₇²D₅²) menos un A₂ del A₇, desplazamiento [8, 6, 9, 24], giro (1, 1, 1)/3 solo a la derecha. El informe la llama N3 y propone M59, etiqueta ya usada por N(D₆⁴) − A₂ (16, 28, 40, 17).

- **Regla.** Término de tres campos: ε_abc, masas (m, m, 0) siempre (R12120). Sin él, el de cuatro con Q en los planos y u, H_u, φ en puntos de las tres clases: H en la copia a y φ en la a + i fijan el plano i de Q y la copia a + 2i de u, una sola entrada (R12121).
- **Las 14 guardadas:** ninguna tiene segunda clase ni espejo de Q o de u (R12122); cuatro tienen up con un valor y solo M60 además D = 0 (R12123). λ/2π = (Γ(1/3)/Γ(2/3))³/(2√6) = 1,58057 (R12124).
- **Paridades exactas:** la de materia deja strange = bottom a primer orden o una pareja d sin masa hasta 9 valores; la trialidad bariónica deja parejas ±1/2 sin masa (R12125, R12126).
- **B es carga de gauge** (R12127). 3 · 3 · 1/3 = 3 contra seis dobletes ±1/2 con B = −1/2 (R12128). Exacta en los 111 juegos primeros (R12129). Rota en M_s: u d d con 8 valores y Q d L con ninguno; protón y fuerzas piden m_S incompatibles en tres puntos de 14 juegos (R12130). Con A en una sola copia quedan seis parejas neutras de B = ±1 sin masa, que la rompen a cualquier escala (R12131).
- **Punto A:** D = F = 0 a cuatro campos < 10⁻¹⁴, un Higgs ligero, un up y un down pesados en el mismo doblete (R12132); fuerzas con error 0 de 10⁹ a 10¹² GeV (R12133); B rota por debajo de ~5 · 10¹⁰ GeV si m_S = 10¹¹ (R12134). **Primer fallo: F a seis campos, tamaño 0,005.** **Punto B:** primer término sin resolver con nueve valores (diez campos), 5 · 10⁻⁵ (R12135), pero una pareja de color sin masa hasta 18.
- **Abierto:** coeficiente del charm; bottom más pesado que el top antes de repartir los Higgs; Q d L y L L e permitidos; cargas ±1/2 sueltas (R12136); m_S, 1/α, E y unos 25 valores elegidos.
- **Alcance de R12053, precisado:** «al tercio solo le falta un único up pesado» vale para el término de tres campos. El 2 pierde la única razón conocida, el top.

## 487. Consecuencias comunes con niveles (1, 1, 5/3) (R12220 a R12231)

`core_predict.py`. Sobre todo hechos conocidos puestos juntos. IMPUESTO: los niveles; no vale para M30, M46, M47, M51 ni M54.

- **Lista cerrada.** 1/3 [color] + 1/4 [débil] + 3Y²/5 ≤ 1 con carga libre entera: neutro, e, L o H, d, u, Q y (3, 2)₋₅/₆ (R12220). Excluidas: masa² ≥ 4(peso − 1)M_s²; 1,55, 1,26, 1,26 y 2,37 M_s, y caben desde k_Y = 3, 49/15, 8/3 y 4 (R12221). Control en once cuerdas (R12223).
- **Octete o triplete débil escalar sin masa** a nivel 1: pide un fermión libre a la derecha, o sea una dirección interna quieta, y entonces no hay mano (R12222). *A mano; la extensión sin supersimetría está sin revisar.*
- **Fraccionarias.** v² = 5/6 + 1/2 + 2/3 = 2: si toda carga libre fuera entera, v daría SU(5) (Schellekens; R2100). Pesos de n·v: 1, 2, 4, 7, 11, 15; no fijan el cuanto (R12224). 1/2 en las siete de 5/3; 1/3 y **1/4** en M46 y M47; M30 ninguna sin masa (R12225). Estimación: T < M/40 (R12226).
- **Monopolo de una unidad:** excluiría M56 (R12227, con R11888).
- **Fuerzas a un lazo:** diferencia 12,4 con lo conocido; 4,9, 7,0 y 8,5 con supercompañeras a 10³, 10⁷ y 10¹⁰ GeV (R12228). Es de los niveles, no de M56 (R12229).
- **Dilatón:** 1200 a 7400 veces la gravedad, masa > 5,1 meV (R12230); > 70 TeV si llenó el universo (R12231). La ley no lo fija.
- **Veredicto:** una prohibición comprobable, ninguna predicción positiva; no separa los dos caminos ni prueba 26 → 10 → 4.

## 488. La ley de hoy: un tronco de tres pasos y dos ramas (R12280 a R12291)

`core_statement.py`. Fracciones exactas; nivel árbol y acoplo débil. No construye cuerdas.

- **Tronco.** 24 · 1/24 = 1, D = 26; 8 · (1/24 + 1/48) = 1/2, D = 10; 8 − 6 = 2, D = 4.
- **Regla del paso 3 (R12282): el número de planos girados a la derecha es impar y no es uno.** La antipartícula cambia (D − 2)/2 signos: misma mano en D = 10, 6 y 2; contraria en 8 y 4. En D = 8 quedan (tr C³)(tr W²)/12 sin compensar.
- **Dato que se olvidaba (R12283):** tr C⁵ = (5/6)(tr C²)(tr C³). Un exceso de color con mano podría pagar D = 8. Hace falta «el color no tiene mano neta», o supersimetría en el espacio; una de las dos.
- **Un solo hecho para los pasos 2 y 3 (R12281):** el quark zurdo siente la fuerza débil y el antiquark zurdo no. El electrón sobra como dato.
- **Rama neutra (R12284):** con giro solo a la derecha, 192 = 48 + 144; 48 = 4 + 44; 144 = 12 + 132. **El giro solo a la derecha no se deduce de la mano (R12280): primer hueco de la cadena.**
- **Rama cargada:** sección 489.

| IMPUESTO | OBSERVADO |
|---|---|
| cuerda cerrada a acoplo débil, campos internos libres a la derecha | el quark zurdo siente la débil y el antiquark zurdo no |
| dos direcciones quietas grandes, seis no, vacío duradero | color sin mano neta, y ningún otro color con mano |
| la operación no mueve las cargas (rama neutra) | materia con mano de carga entera al atar solo el color, sin fuerza oculta que ate |
| color y débil a nivel 1 (rama cargada) | fotón sin masa |
| k_Y < 8/3 (rama cargada) | |

- **Circular (R12288):** mano, tres fuerzas, color equilibrado, fotón, y 5/3 y tres familias en las cuerdas guardadas. D = 4 queda como vínculo con un dato medido en 4D, no como explicación.
- **CORRECCIÓN (R12289, amplía R12052):** −1/6, 1/72 y 1/144 no son un eslabón. El vacío derecho es 0 con (1, 1, 1)/3 y con dos medias vueltas, y D = 4. Describen (1, 1, 2)/6, la operación de M56. **A `core-audit` §6:** «electrones» sobra como dato.
- **Propuesta (R12290, R12291; `heuristic`, condicional):** si el dilatón solo rompe la supersimetría a energía cero, cada escalar cargado sin girar recibe masa² = +m²(gravitino) en el punto simétrico. Un lazo cambia el signo solo si T/2 − 2g²C pasa de unos 0,58 a 10⁸ GeV. Por hacer en los 32 campos del plano de 1/3 de M56. Ese vacío no se ha encontrado.

## 489. Familias enteras (R12240 a R12251)

`core_family.py`. Niveles 1 en color y débil, Y sin anomalía.

- Con la lista cerrada (sección 487), las cinco anomalías dan n_X = 0 y n_Q = n_u = n_d = n_L = n_e (R12240). Restada una familia por Q queda −6 n_X = 0. Vale en 1 ≤ k_Y < 8/3 (R12241); por debajo de 1 no cabe materia con mano, y desde 8/3 hay un segundo conjunto. 5/3 no hace falta. El electrón ligero es un resultado (R12286).
- Camino corto (R12243): sin campos cargados sin masa quedan multipletes completos de quark y de leptón, unidos por 3 · 1/6 = 1/2.
- **Condición necesaria: ninguna fuerza oculta que ate.** Contraejemplo de Astra (su R8392, #1124, PR #1127, `4fc2d86d`; no está en este registro): cuatro Q, u, d y (3, 2, 2)₋₁/₃, (3̄, 1, 2)₋₁/₆, (3̄, 1, 2)₅/₆, pesos 9/10, 3/5 y 1. Solo en 5/3 ≤ k_Y < 8/3, con n_Q − n_L = 4 n(3, 2, 2); fuera con tres Q y tres L netos. No afirma que haya confinamiento ni cuerda. Astra confirma R12240 y R12241.
- Con una SU(2) oculta y k_Y < 5/3 la unicidad pide además que cada carga tenga pareja; sin ello hay otro conjunto desde k_Y = 1 (R12287).

| se quita | contraejemplo | lo quita |
|---|---|---|
| Y sin anomalía | X, 2 e, 4 d, 2 u y 7 dobletes (R12245) | fotón sin masa |
| carga entera | multipletes con unidad 1/2, 1/3, 1/4 y 1/6, pesos 3/4, 3/5, 47/80 y 7/12 (R12246) | la observación, con salidas (R12251) |
| nivel 1 | dos familias de quarks y un sextete, 69/80 (R12248): M51 y M55 fuera | la observación |

- Con medias cargas y 25/24 ≤ k_Y < 49/24, n_L = n_Q − 2z: tres y tres dan z = 0 (R12247).
- **No es prueba (R12249):** las nueve cuerdas miradas dan 3, 3, 3, 3, 3, pero el buscador ya lo exigía.
- R12222 rehecho a mano en la misma línea: se sostiene (R12250). Falta una revisión de fuera.
- No usa 2 × 3; vale en los dos caminos del paso 3.

## 490. El menor número de familias con el tercio solo (R12300 a R12313)

`core_number.py`. (1, 1, 1)/3 solo a la derecha.

- **Sobre E₆, N = 3 · (planos) + 3 · (puntos)** (R12300; precisa R9084 y R11203; copias conocidas, arXiv:1311.4687). El menor no nulo es 3. No predice tres: 6 y 9 caben.
- Puntos: el giro es el desplazamiento (1, 0, 0) en A₂³ ⊂ E₆; tres momentos de norma 2/3 en cada una de tres clases. En A₂³, uno en cada una de 27 (R12301).
- **Aguanta** toda operación solo a la izquierda: una red par que contenga a E₆ con índice m pide m² | 3 (R12302). También sin supersimetría, con el signo solo en fermiones e izquierda (R12312, a mano).
- **Se rompe** con una línea que mueva la derecha: 8 de 9 desplazamientos llevan E₆ a A₂³ y 3n pasa a n₀ + n₁ + n₂ (R12303). Contraejemplos sobre E₈ × E₈ × E₆ con N = 1, 2 y 4 (R12304; `numerical`, 400 cuerdas sin anomalía).
- N no depende del punto del espacio de módulos y las copias sí: 27 = 9 · 3 = 27 · 1 (R12305).
- **Cuerdas guardadas.** Las 14: la anomalía de cada SU(N) da tres copias de los puntos (R12306). De 631, el menor N no nulo es 3 en 362, 6 en 140, 9 o más en 25; 104 solo dan 0 (R12307).
- **CORRECCIÓN a R12183 (R12308):** en D₆, copias (2, 2, 2), (1, 2, 1) o (1, 1, 1) según la colocación de las medias vueltas. Con (2, 2, 2) todo N es par; con una clase de una copia el menor es 1 (R12309). **Alcance de R12047:** sus listas suponen el 3 de los puntos, y las tres familias son un filtro.
- **E₆ está puesta a mano:** ninguna de seis condiciones la elige (R12310). Toda cuerda sobre A₂³ es una sobre E₆ con una línea más (R12311).
- **Lectura (R12313, `heuristic`):** punto moderado para M60; en M56, N = 2a + b + T no protege ningún número. En M60 la familia pesada la eligen los valores.

## 491. El plano de 1/3 de M56 (R12320 a R12331)

`core_grow.py`. Un lazo; campos sin girar.

- 32 campos U₃, 62 acoplos de tres campos, U₁U₂U₃ o U₃T₃T₃, todos iguales a g: g³ deja quieto el plano y tiene el doble de supersimetría (R12320, R12321; dos programas).
- γ/g² = parejas − fuerza, de −8 a +4. Positivo en 25 (+1), 58 y 59 (+3), 46, 60 y 61 (+4) (R12323).
- masa²/gravitino² = 1 − 12γL/16π²: umbral 0,48, 0,58, 0,72 y 0,96 a 10⁶, 10⁸, 10¹⁰ y 10¹² GeV (R12322; condicional: dilatón solo, energía cero, vacío no hallado).
- **CORRECCIÓN a R12290 y R12291:** el umbral vale; la prueba campo a campo no. Un campo suelto no mueve el plano.

| tríos de carga cero | suma de γ/g² | nuestras fuerzas |
|---|---|---|
| (4, 25, 27), (3, 25, 28), (2, 25, 26) | −4 | enteras |
| (0, 38, 46), (7, 37, 46), (8, 39, 46) | −4 | rompen color e hipercarga |
| (1, 48, 60), (1, 49, 61), (5, 47, 61), (6, 47, 60) | +2 | rompen débil e hipercarga |

- **Cerrado en la clase sin girar con nuestras fuerzas enteras (R12327):** los tres tríos piden el 25, que F prohíbe en las 192 paridades buenas (R11962, W a cuatro campos), y la dirección ya estaba acotada (R12206). No usa la supersimetría rota. Con ella, además, masa² media de 0,67 a 0,92 (R12324).
- **Sin decidir:** los cuatro tríos de +2, de −0,18 a +0,19 según los 112 acoplos entre campos girados (R12326); las clases giradas (R12331).
- El punto simétrico de M56 no está en reposo: la fuerza anómala empuja a 25, 46, 60 y 61 con 1,6 · 10¹⁷ GeV; se cancela en cada trío (R12328).
- **Alcance (R12330):** solo M56. No sale de los tres planos ni de 2 y 3.

## 492. Tres planos y uno, tres colores y uno (R12340 a R12349)

`core_bridge4.py`. Revisión de R8393 de Astra (#1128, PR #1129, `f73a7165`; no está en este registro), con código propio. Ningún error de cálculo; sin repetir sus controles de 81 y 1296 asignaciones.

- Los 16 A₂ de un D₄ son una órbita, y el complemento es siempre A₂(2) (R12340): la coincidencia del plano es del D₄, no de M56.
- Isometría explícita: (a, b, c, f(1), f(ω), f(ω²)) → bloques (4, 5, 0, 1, 2, 3) (R12343).
- **En M56 los planos A₂(2) enteros por bloque son 16, 16, 0, 0, 0 y 1:** hacen falta cuatro bloques y hay tres (R12342). Quedan fuera los planos que mezclen bloques.
- g no conserva ningún A₃; g² conserva el del eje de la hipercarga; g³, otro (R12344). La hipercarga más corta con las nueve Q, u y e es la guardada (R12345).
- 1/6 + 1/3 = 1/2 es de los tres ejes de D₄: 12 repartos de 20 (R12346). Son fases de cargas, no las energías del paso 3.
- Ciclo de colores: 2 gluones. Ciclo de tres bloques: 8, a nivel 3 (R12347). A ese nivel la lista R12220 no vale y k₃/k₂ = 3 no junta las fuerzas (R12348). El ciclo arrastra otros dos bloques: vacío izquierdo −1/3 (R12349; condición necesaria).
- **Decisión:** no construir sobre «los cuatro planos son color más leptón» en M56.

## 493. Qué necesita el lado de las cargas (R12380 a R12389)

`core_side.py`. A primer orden.

- Rango izquierdo 22; nuestras fuerzas, 2 + 1 + 1 = 4; libres 18 = 9 planos. Con k planos girados 1/3: cargas 22 − 2k, tamaños neutros 6k, energía del vacío girado −1 + k/9 (R12380, R12381). A media vuelta: 0 tamaños y +1/8 por plano.

| k | cargas | estados de fuerza neutros | tamaños neutros | vacío girado |
|---|---|---|---|---|
| 0 | 22 | 44 | 0 | −1 |
| 1 | 20 | 40 | 6 | −8/9 |
| 2 | 18 | 36 | 12 | −7/9 |
| 3 | 16 | 32 | 18 | −2/3 |
| 9 | 4 | 8 | 54 | 0 |

- Ningún hecho medido de los probados pide k = 0. **«Solo a la derecha» se cambia por «no mueve nuestras cuatro cargas», que se observa.** A nivel 1 tampoco mueve los portadores del color y la débil.
- Q en una clase girada: 5/12 ÷ 1/9 = 3,75, luego k ≤ 3; a nivel 2, k ≤ 4.
- «Ningún tamaño neutro» pide que los dos lados no compartan ángulo. No basta para «ninguna fuerza nueva»: el dilatón queda igual con la izquierda quieta.
- R12389: las cinco frases impuestas de R12291 quedan revisadas; el primer hueco (R12285) deja de ser un eslabón.

## 494. El nivel 1 es un dato de una rama (R12420 a R12431)

`core_levels.py`. Fracciones exactas; cierre a primer orden.

- Coste del color (4/3) ÷ (k + 3): 1/3 a nivel 1, 4/15 a nivel 2. De la débil (3/4) ÷ (k + 2): 1/4 y 3/16.
- Clases ligeras con carga entera: 7 a nivel (1, 1, 5/3); 20 a (2, 2, 10/3), con triplete débil (1/2), octete (3/5) y sextete (7/10) (R12420, R12421).
- A nivel 2 las anomalías ya no fuerzan familias: excepción mínima de 17 componentes (R12423). La descarta el Z: 7 neutrinos frente a 2,984 ± 0,008. **CORRECCIÓN** al ejemplo de 48 de R12248: correcto, no mínimo.
- k_Y/k = 4N/k − 7/3 con N ≥ 2: 5/3 es el único valor entre 1 y 8/3 para k = 2, 3 y 4 (8/3 queda en el borde a k = 4). Supone que toda carga pesada es entera (R12426).
- Subir de nivel empeora el encuentro de las fuerzas: de 12,4 a 13,0 y de 4,9 a 5,5.
- Precio: un octete o un triplete ligero ya no refuta la ley, solo la rama de nivel 1 (matiza R12220 y R12221).
- M1: 272 estados, niveles (2, 2, 10/3), tres familias netas y nada más con mano (R12429). Los 80 conjuntos de R10166 y R10226 pedían una simetría para el Higgs que no se pide a M56 ni a M60 (R12430; veredicto).

## 495. Las seis direcciones pueden crecer (R12360 a R12373, R12440 a R12451)

`core_close.py` y `core_stop.py`. A primer orden, clase por clase.

- **CORRECCIÓN a R12327 y a §491:** el cierre vale solo sin campos girados.
- M56 tiene 17 clases de campos. Los campos 289 y 297 (o 293 y 306), de sector girado, tienen cargas opuestas. La fuerza que sobrevive exige 2a² = 2(b² − bc + c²), y (1, 1, 0) la cumple. Se abre una dirección: rango 21 = 26 − 5, D = 5, con nuestras fuerzas y la paridad del protón enteras (R12364, R12365).
- El trío sin girar anterior pedía a² − ab + b² = 2(c² − cd + d²), sin solución entera salvo cero.
- Dos clases del sector 2 abrirían D = 6; las cierra la paridad del protón (R12363, R12364).
- Con 17 valores y la pareja encendida, D = 0 y ningún término hasta ocho campos la frena (R12366). 
- **En el punto de 28 valores el par ya está encendido, X = 2,12 y 5,66 (R12440), y nada conocido lo sujeta.** Es una de las 15 direcciones libres (R12444). El término 110 · 289 no frena: el 110 se adapta y el 186 se recoloca; hasta siete campos el tamaño del par desaparece de las ecuaciones F (R12442). A ocho quedan cuatro términos que van como 1/289 y se debilitan al crecer (R12443).
- El par en pasos, D = 0 y F = 0 hasta cuatro campos resueltos en cada uno (R12446):

| par, respecto al punto | X₂₈₉ | X₂₉₇ | tamaño de la dirección |
|---|---|---|---|
| 1 | 2,1 | 5,7 | 1,2 |
| 2 | 5,4 | 8,9 | 1,35 |
| 3 | 8,8 | 12,3 | 1,5 |

- Desde 3 veces (X ≈ 12) un valor más ya no hace menor un término, y la cuenta por campos deja de valer (R12447; tamaño a mano).
- Con el dilatón solo y a un lazo, el signo depende de nueve acoplos entre campos girados: puede sujetar o soltar (R12448; decidido bajo esa hipótesis en la sección 501: hacia dentro). La dirección sería un segmento, no un círculo (R12450, a mano).
- M60: cada uno de sus tres planos tiene 32 campos con carga y dos tríos a nivel 1 (R12368). El trío S′ · S · V está encendido en A, en B y también en Azc (0,49, 0,49 y 0,52, leído de los datos al integrar): tamaño libre hasta cinco campos en A y B (R12449), D = 6, 20 = 26 − 6 (R12369).
- «Puede abrirse» no es «se abre», y la cuerda D = 5 no está construida. **«Seis direcciones pequeñas» sigue impuesto (R12371), también en el punto de trabajo (R12451).**

## 496. Un punto de M56 con todo a la vez (R12080 a R12092)

`core_point56.py`. 28 valores. **Revisado en la sección 502: el vacío se confirma; las tres fuerzas no se juntan con las masas del punto.**

- D = 0 con el grupo oculto entero (2 · 10⁻¹⁴); F = 0 hasta cuatro campos (2 · 10⁻¹⁵) con coeficientes exactos; ningún término suelto a seis. Abierto a siete.
- Parejas sobrantes con masa, la menor 1,8 · 10¹⁴ GeV; fuerzas a 0,0 con m_S = 10⁷, 10⁸ y 10⁹ GeV; protón, m_S ≥ 2,1 · 10⁶ GeV.
- Falla: charm/top 0,45 (0,003), bottom/tau 0,11 (≈ 1), muon/tau 0,7 (0,06). Medianas de 12 sorteos.
- Valores f de 0,6 a 0,7. X ≤ 3 imposible; X ≤ 4 posible con f ≈ 0,58 a 10⁷ GeV.
- Dos reglas de cero: la reflexión del plano (R12080) y las dos copias. Términos de W con coeficiente no nulo: 14, 18, 0 y 7; por cargas salían 14, 18, 8 y 109.
- **CORRECCIÓN a R11807, hallada en parte al integrar:** la mayoría de los términos sueltos de seis campos son cero. En el juego de 27 valores quedan cuatro: 4 · 27 · 74 · 106 por 268, 267, 217 y 216, en las ecuaciones de 216, 217, 267 y 268.
- Strange = muon solo con los productos más cortos (R12083).

## 497. M60 con el charm ligero (R12260 a R12274)

`core_charm60.py`.

- **CORRECCIÓN a R12124 (sustituido por R12260):** el coeficiente de cuatro campos es 2,23526 = √2 · 1,58057. Top 0,93 con 1/α = 12 y 0,70 con 16.
- A y B siguen valiendo a seis campos (R12271). Punto Azc: F hasta ocho campos, fuerzas a 10⁹–10¹² GeV y protón.
- charm/top = 0,003 **elegido** con la mezcla del Higgs; el término directo es cero (R12263).
- Falla: tau unas 70 veces ligero, y el muon. En B, bottom y tau no bajan a la vez de 0,38; hace falta 0,014.
- Seis dobletes de carga ±1/2 por debajo de ~4 · 10⁶ GeV con m_S = 10¹¹ GeV: el protón limita al campo que les da masa.
- Se dice de dos puntos y sus vecinos, no de la cuerda.

## 498. El 4 no pide campos internos libres (R12520 a R12525)

`core_free.py`. A acoplo débil.

- Entre D = 3 y 10, con un interior unitario de espectro discreto, un solo lado con compañeros y el quark observado, solo queda D = 4 (R12520). Signos de espín (D − 2)/2: 4, 3, 2 y 1 en D = 10, 8, 6 y 4; con un número impar la antipartícula cambia de mano. D = 8 cae por tr C³ · tr W². Ya contenido en R8300 y R8340.
- **CORRECCIÓN a R12282, R11821 y §482:** «campos derechos internos libres» no es hipótesis de D = 4. Sí lo es de «las seis giran», 48 de 192, los 132 tamaños y la energía por dirección (R12523).
- Para cualquier interior: con materia con mano, ninguna fuerza sale del lado del espín (R12521; Dixon, Kaplunovsky y Vafa, enunciado en D = 4).
- D = 8 a niveles cualesquiera: tripletes netos por doblete, 12/k₂ (R12522, corregido por R12781: antes ponía 12 k₃/k₂).
- Enrollar sin más desde 10, 8 o 6 da 4 + 4, 2 + 2 o 1 + 1 manos (R12525): la mano nace de algo especial del interior.

| impuesto | observado | deducido |
|---|---|---|
| cuerda cerrada a acoplo débil, un lado con compañeros | Q zurdo siente la débil, el antiquark zurdo no | D ≤ 10 |
| espacio plano, vacío y de acoplo constante | el color no tiene mano neta | D = 4 |
| interior normal, de energías discretas | nada más con color y débil la tiene | toda fuerza sale del lado de las cargas |
| dos direcciones grandes, seis no | | |

## 499. Ninguna de las cuatro cuerdas sujeta sus seis direcciones (R12480 a R12491)

`core_hold.py`. Una clase de campos cada vez, supersimetría exacta, sobre R8501.

- Un trío contra un plano de nivel n pide a² − ab + b² = n(c² − cd + d²): con n = 1 hay solución, con n = 2 no; con dos tríos, 1 + 1 = 2 · 1.
- **M51:** 3 de 17 clases tienen conjuntos de carga cero (R12480). Dos tríos, (229, 237, 263) o (232, 235, 259) con uno del 231, abren D = 6 (R12481); hay puntos con D = 0, 12 generadores y ningún término en F hasta seis campos (R12482). **CORRECCIÓN a `core-sizes`:** no es la más rígida. **ALCANCE de R11144:** solo el entorno mirado. En P queda abierto (R12483).
- **M1:** **CORRECCIÓN a `origin-6`:** hipercarga 6 q·G·y; 131 neutros, no 43 (R12484). 4 de 59 clases. Los tríos (140, 142, 143) y (186, 187, 189), nivel e índice 1, abren D = 6: rango 18 − 2 = 16 = 20 − 4 (R12485). El segundo está encendido en el vacío de 35 valores y crece de (0,007; 4,0; 0,07) a (1,5; 9,0; 4,2) antes de que manden los términos sorteados (R12487).
- Veredicto: «dos grandes, seis no» no elige cuerda (R12489, R12491). No hay teorema de que siempre exista salida (R12490).

## 500. Un techo para las seis (R12540 a R12551)

`core_room.py`. Argumento conocido (Kaplunovsky, 1985).

- k g₄² = 4κ₄²/α′ y 1/α = k v/(N g²); G = α α′/8, sin volumen (R12540, R12541).
- Con g ≤ 1 caben 1/α celdas (2π)⁶α′³: 12 a 50. Una dirección de un cociente de orden 6, de 100 a 300 longitudes; con g ≤ 1/2, cuatro veces menos volumen (R12542, orden de magnitud).
- **Techo, no freno:** en una dirección plana a dilatón 4D fijo, 1/α no cambia y g crece (R12543). Cae a acoplo fuerte y con fuerzas de nivel 0 (R12544).
- Un plano con pendiente r: r > 0 da otro techo sin pedir g ≤ 1 (R12545); r < 0 lo puede quitar (R12546).
- M56: g de 1/2 a 1 a 28–530 veces el tamaño simétrico, lejos del 1,5 donde vale la cuenta (R12548). M60: de 3 a 13 por dirección (R12549).

## 501. El par 289 + 297 con la supersimetría rota (R12500 a R12509)

`core_push.py`. **Condicional:** solo el dilatón, a energía cero; no se conoce ese vacío (R11988).

- Los 310 campos son 310 exponenciales distintas: los 174 acoplos de tres campos valen g (R12501), los nueve incluidos (R12502).
- Masa² media del par en el punto de 28 valores: +0,70, +0,71 y +0,74 con 1/α = 15, 19 y 25: hacia dentro (R12505). Con todo apagado, −1,3 a −0,5, y se para a un tamaño de 1,005 (R12503, R12504). **CORRECCIÓN a R12448 y §495.**
- m² = 1 − 3cs/2 − (1 − c)B, con B = 0,29: el signo cambia si más de 0,59 de la rotura viene de los planos de 1/6 (R12506). También lo cambiarían parejas unas 7 veces más ligeras.
- R12326 queda decidido bajo sus hipótesis: +0,16 a +0,42 (R12508). No se han mirado las otras 14 direcciones libres.

## 502. El punto de 28 valores de M56, segundo programa (R12400 a R12410)

`core_check70.py`, `core_check70_lattice.py`, `core_check70_zero.py`. Misma línea, otro código.

- **Confirmado:** D = 0 a 3 · 10⁻¹⁴, F = 0 hasta cuatro campos (R12400, R12401); quedan nuestras 12, SO(8) y un U(1) que solo llevan 88 campos de media carga y seis neutros.
- **CORRECCIÓN a R12088 y §496:** las tres fuerzas no se juntan (R12407).

| m_S | masas del punto | margen 3 | margen 10 | margen 100 | libres hasta m_S |
|---|---|---|---|---|---|
| 10⁷ GeV | 5,6 | 4,4 | 3,2 | 1,7 | 0,0 |
| 10⁸ GeV | 5,5 | 4,3 | 3,3 | 1,8 | 0,0 |
| 10⁹ GeV | 5,5 | 4,4 | 3,1 | 1,6 | 0,1 |

- La última columna ajustaría también una fuerza fuerte de 0,12 a 0,58 (R12408). La misma duda alcanza a R11804, R12086, R12133 y R12272, sin rehacer.
- 37 de 41 parejas con masa hasta ocho valores; dos sueltas y dos dobletes de media carga, sin comprobar (R12405). La menor rondaría 10¹² GeV, no 1,8 · 10¹⁴ (heurístico).
- Las dos reglas de ceros quedan demostradas (R12402, R12403). Ceros sin explicar: 1445, no 496 (R12404).
- Charm/top en el punto: 0,55 (0,3 a 0,8), no 0,45. H_u ligero: campo 100, con 220 · 140 · 110 y 221 · 141 · 110 iguales, luego dos ups iguales a primer orden (R12409). Moviendo el 110, charm/top de 0,04 a 0,19 (R12410); 0,003 no se ha alcanzado.
- Q Q Q L: 0,011, no 0,007.

## 503. Neutrinos de M56, M60 y M1 (R12460 a R12471)

`core_neutral.py`. Solo estructura, sin ajuste.

- **M56:** L L H H permitido a todo orden (R12460); 65 neutros impares, rango 28, 44, 46, 60, 63 y 63 con uno a seis valores, y el último par con ocho (R12462). El mayor neutrino, 3 · 10⁻⁵ eV (2 · 10⁻⁶ a 3 · 10⁻⁴), frente a 0,05 (R12463, coeficientes de tamaño 1).
- **M60, A, B y Azc:** 3, 4 y 3 dobletes ligeros unidos con 0,65 a 0,68 a neutros sin masa hasta cuatro campos (R12465): unos 115 GeV (R12466). El término L T Ψ H_u que limpia los Higgs de más es el que ata (R12467). Con ocho valores las cargas permiten masa; coeficiente sin calcular (R12468): **no decidido**.
- **M1:** guardado (R8179, R10164, R10166): 15 de 80.
- El Higgs ligero del punto de M56 lleva de 0,75 a 0,99 de campo 100 (R12470).

## 504. R8501, segunda demostración: lo que abre M56 es un segmento (R12600 a R12611)

`core_open.py`. Misma línea; no es revisión externa. Nivel árbol, supersimetría exacta, los demás campos apagados.

- Con índice 1 e izquierda sin girar, la cuerda es el cociente por Z_N de una madre que contiene (pᵢ; 0) y (0; x) (R12601). Encender la clase con D = 0 es mover un toro de la madre: exacto a todo orden en la clase (R12602). Crece sin fin si y solo si hay un vector nulo, 2a² = 2n(b² − bc + c²) (R12603).
- **R8501 confirmada con dos precisiones** (R12604): lo que se abre está dividido por Z_N, y los demás campos están apagados.
- Par 289 + 297: N = 2, un segmento, D = 5 (R12605). Cargas 0, 1/2, 1 y 2 a lo largo del par: 130, 148, 30 y 2 campos; los 30 son 14 parejas con masa y 2 comidos (R12606). Rango 21, 48 portadores, 122 multipletes, 8 × (3 + 21 + 48 + 122) = 1552 estados por peldaño (R12607, R12608).
- Una familia neta en el segmento y dos en los extremos (R12609).
- Punto de 28 valores: 25 siguen sin masa y resuelven D = 0 de las otras 21 cargas; F = 0 a todos los tamaños es heurístico (R12610).
- **CORRECCIÓN a §499:** M1 gira también la izquierda y la demostración no la cubre; «se abre a D = 6» queda en probable (R12611).

## 505. El tronco 26 → 10 → 4 sin la palabra «grande» (R12680 a R12690)

`core_trunk.py`. Un autor, acoplo débil; sin cuerdas nuevas.

- **Enunciado sin círculo:** entre los mundos de cuerda débil con D direcciones sin fin, planas e iguales en todos sus puntos, D de 3 a 10, y un interior unitario de espectro discreto, solo D = 4 admite el quark observado (R12681). «Dos grandes, seis no» sale de lo impuesto (R12680); que haya direcciones sin fin y un interior discreto, no.
- **Impuesto, cuatro frases:** cuerda cerrada débil a toda distancia; como mucho una supersimetría de superficie por lado; espacio plano, uniforme y duradero; interior unitario discreto (R12687). «Un solo lado» se deduce: hace falta uno para el espín 1/2 y R11000 prohíbe dos (R12686).
- **Techo para cualquier interior:** una copia pesada de un gluon tiene α′M² = 4h; hasta 4π/(3α) copias por debajo de 1/√α′: 50, 80, 105 y 209 con 1/α = 12, 19, 25 y 50 (R12683, R12684; orden de magnitud).
- **La mano no acota tamaños** entre la cuerda y 10⁻¹⁹ m: el segmento de M56 es el contraejemplo (R12682). De 100 a 4 · 10¹⁴ longitudes solo excluye «cuerda débil» junto con las intensidades medidas; de 1 a 100, nada (R12685).
- **Primer hueco:** «duradero», sin ninguna cuerda guardada que lo demuestre (R12688). Ningún número medible; prohíbe la escalera de gluones por debajo de unos 10¹⁵ GeV (R12689).
- Los informes anteriores al tronco decían «sigue impuesto» (R12491, R12551): léanse con R12680. Lo que no tiene causa es qué sujeta el interior.

## 506. M51 en el punto P: abierto y con B − L (R12560 a R12571)

`core_point51.py`. Nivel árbol, supersimetría exacta.

- Los seis términos permitidos de seis campos que darían masa a 229 o 235 son cero exacto (R12560); de 183 productos permitidos quedan seis, todos con 89 · 235 · 237 (R12561).
- Desde P crece cualquiera de los dos tríos hasta X ≈ 11, con D = F = 0 a cada paso (R12562, numérico). **Sustituye a R11144 y R12483.** El final en D = 6, probable.
- **CORRECCIÓN a R11143 y R12482:** en P quedan 13 generadores (R12563). El de más es 4Y − 5(B − L), con cargas −1, −1, −1, 3, 3, −5 en Q, u, e, d, L, N. Solo lo rompen 89, 200, 216 y 355 (R12564).
- Con 89 encendido y 185 apagado hay puntos con 12 (R12565). Con 229 = 52 = 0, que conserva el up pesado, no se ha encontrado ninguno (R12566: búsqueda, no demostración).
- `origin6_other_models.m1` corregido: 131 neutros (R12568).

## 507. Generadores contados con enteros (R12660 a R12669)

`core_cut.py`. Exacto sobre las listas de cargas guardadas.

- Un valor obligado a cero sale con tamaño V^(1/4), V la suma de D²: un corte de 10⁻⁷ no distingue (R12660).

| cuerda | cargas | rotas | generadores | de más sobre materia corriente |
|---|---|---|---|---|
| M1, 35 valores | 18 | 14 | 12 | no (R12662) |
| M56, 28 y 27 valores, 24 conjuntos | 22 | 13 | 41 = 12 + 28 + 1 | no (R12661) |
| M43, 15 valores | | | 40 = 12 + 28 | (R12664) |
| M60, A, B, Ac, Bc, Azc | 22 | 16 | 16 = 12 + 3 + 1 | **número bariónico** (R12663) |

- En M60 lo rompen E y G′, o una componente de S y otra de S′, todos apagados; con E y G′, 15 por cargas (R12667); que D = F = 0 los admite hasta cuatro campos es R12131, no repetido, y en Azc no se ha resuelto. **Precisión a R12272.**
- 256 paridades de M56: 192 / 48 / 16, confirmado (R12666).
- R11247, R11251, R6414 y R6494 usan un corte del tamaño de su error: **sin confirmar** (R12668).

## 508. El segmento de M56: 1 + 1 + 1 (R12620 a R12629)

`core_ends.py`. Nivel árbol.

- **CORRECCIÓN de lectura a R12609:** las dos copias iguales van una en cada extremo; los 148 campos de extremo son 74 parejas de igual carga (R12621, exacto).
- Todo término de tres campos lleva dos campos de extremo o ninguno (R12622). El top y el acoplo de fuerza llevan el mismo 1/√L: el cociente no depende del tamaño (R12624).
- Extremos opuestos: 2^(−s²), s = (G − 1/G)/2, es decir 0,68, 0,29, 0,087 y 0,018 con G = 2, 3, 4 y 5 (R12626).
- En el punto de 28 valores el H_u ligero, 100, da masas iguales a las dos familias de los extremos; charm/top 0,55 → 0,36 al doblar X (R12627). **El tamaño no explica una pesada y dos ligeras en M56** (R12628). En M60, sin mirar (R12629).

## 509. Las 13 direcciones libres del punto de M56 (R12640 a R12651)

`core_push15.py`. **Condicional a «solo el dilatón», que la sección 510 excluye con la métrica más simple.**

- Son 13, no 15: dos se las come una raíz rota del SU(3) oculto (R12640). Entre conjuntos de una clase, solo 289 + 297 es un tamaño (R12641).
- Menor masa²: +0,75 a +0,78 a un lazo (R12642); +0,31 a +0,33 con la carga del dilatón pagada al menor coste (R12645). Con el otro signo de pago el par sale y para en 1,47.
- El signo cambia con todas las masas de 5 a 18 veces menores (R12646), con las que sienten nuestras fuerzas 10⁴ veces menores (R12647), o con 0,60 de la rotura en los planos de 1/6 o 0,25 en el de 1/3 (R12648).
- El punto no está en reposo: las cargas permiten acabar con diez valores y el par apagado; F no se ha pedido (R12649).

## 510. El dilatón no puede solo (R12700 a R12709)

`core_hidden.py`. Criterio conocido, aplicado aquí.

- Con K = −ln(S + S*) + |φ|², cualquier W y V = V′ = 0, la masa² media en la dirección que rompe es 2 − 6p² gravitinos², con p la parte del dilatón en |F|²: hace falta p < 0,577 (R12706).
- **Por tanto «solo el dilatón a energía cero», la hipótesis de R12500 a R12508, queda excluida con la métrica más simple** (R12707). Con dilatón y tres planos, la suma de cuadrados de las partes ha de ser menor que 1/3; con planos iguales el par sigue hacia dentro, de 0 a +0,36, y con otros repartos sale, hasta −0,21 (R12708).
- En el punto de 28 valores solo SO(8) se hace fuerte (R12700); con su paridad no cabe otra fuerza oculta entera (R12702, R12703). Dilatón sin freno.
- Gravitino de 8 · 10⁴ a 4 · 10⁶ GeV con 1/α = 25; de 10⁷ a 10⁹ pide 17,5 a 20 (R12704). Energía cero a mano: unas 100 cifras (R12705). M60: de 10 a 800 GeV frente a 10¹¹ (R12709).
- Si el tercer octete queda sin masa, abierto (R12701).

## 511. Quién pone el resto: las 3 partes (R12740 a R12751)

`core_share42.py`. Nivel árbol, métricas de primer orden.

- Energía cero: las partes suman 3. Con W independiente del tamaño, el dilatón da 1, un plano hasta 1 y un segmento hasta 2 (R12740). El par 289 + 297 tiene K = −ln(1 − |a|²) − ln(1 − |b|²) y n = 2 con D = 0; un trío, n = 1 (R12741).
- **PRECISIÓN a R12706 y R12707:** la masa² media es 2 − 6(p_S² + p_T²/n). El 58 % vale con un acompañante de métrica simple; con un segmento solo cabe 1/3 y 2/3, y da 0; 58 y 42 da −0,54; con un solo plano, nada (R12750).

| tamaño del segmento, en cuerdas | parte del total |
|---|---|
| 1,2 (hoy) | 0,6 % |
| 1,5 (límite de la cuenta) | 2,7 % |
| 8,8 | 42 % |
| 100 | 64 % |

- El cero exacto pide W = (1 + e·w)², w² = 289 × 297, con un término impar que las cargas prohíben; W constante empuja hacia fuera con energía negativa (R12743).
- Ninguna F obligada: diez valores (27, 46, 74, 103, 106, 110, 216, 266, 267, 309) dan D = 0 sin términos hasta ocho campos (R12744). Con W constante, dilatón y 28 valores suman 1,29 de 3 (R12745). Los productos de valores dan F de más, no de menos (R12746, R12747).
- Para un vacío quieto, la suma de n ha de pasar de 3 (Gómez-Reino y Scrucca, hep-th/0606273, ec. 6.12; R12748). Con los tamaños conocidos: M1, 2; M56, 3; M60, 3 sin proteger el protón; M51, sin decidir fuera de P (R12749). No es una prueba de imposibilidad.
- **«Que dura» es un hueco de la ley y no elige cuerda** (R12751).

## 512. D = 8 fuera, segunda derivación (R12780 a R12785)

`core_d8check.py`. Exacto; acoplo débil. Misma línea y mismo modelo de IA, con el método anunciado: no es revisión externa.

- C = color, W = débil, Y = hipercarga; n_Q dobletes (3,2) netos, N₃ tripletes netos contando los dos del doblete. Lo que multiplica a tr C³ en la forma de grado diez: N₃/144 con tr C², n_Q/12 con tr W², −N₃/288 con tr R². Un solo campo de dos índices lo paga solo si k₂ N₃ = 12 n_Q; con color equilibrado, N₃ = 0 obliga a n_Q = 0 (R12780). La misma familia en D = 4 da cero en todos los términos.
- **CORRECCIÓN a R12522 (§498):** el índice cúbico es 12/k₂, sin k₃, como en R8302; el otro es el de quinto orden. Con solo tripletes, k₃ = 1 obligado (R12781).
- Una familia deja además −1/24 en tr C³ Y², de signo contrario a 1/12: con niveles positivos falla sin usar la gravedad (R12782).
- Control: SO(32) con flujo en un toro, n_Q = 2, N₃ = 24, cociente 12 (R12783). No es un vacío.
- **Hacen falta las hipótesis.** «Cerrada»: siete pilas de branas en un toro dan n_Q = 1 y N₃ = 0 con dos campos; en el toro plano hay siempre taquión, otras cuerdas abiertas no cubiertas (R12784). «Nada más con mano lleva color y débil»: 4 (3,2) + (3̄,3) + 5 (3̄,1) da cero en todo; que esa ruptura exista no está probado (R12785).
- **Precisión a §505:** la frase corta de `core-trunk` omitía las dos observaciones. R12681 y R12687 se leen con ellas.

## 513. Tres colores: observados, no deducidos (R12800 a R12807)

`core_three_colours.py`. Exacto; casi todo conocido (hep-ph/0105258, hep-ph/9512430).

- **Segunda suma en D = 8**, tr C² tr W² Y, para todo N ≥ 2, niveles e interior cualesquiera: 12 y = k₃ Y_w + k₂ Y_c por doblete neto; en familias completas Y_w = Y_c = 0 e y ≠ 0 (R12801). Con N ≥ 3 el 8 cae por dos sumas; con N = 2, solo por esta (R12803). Comparten la hipótesis de un solo campo que compensa.
- Con N ≥ 5 y solo fundamentales no hay que suponer el color equilibrado; con 3 y 4, solo a nivel 1 (R12804, N de 3 a 6).
- Hipercarga del quark 1/(2N), luego N · Y = 1/2 siempre. Mano: N ≥ 2. Protón fermión, cargas enteras y N + 1 dobletes pares son la misma condición, N impar (R12802).

| N | Y del quark | mano | N quarks | ¿pasa? |
|---|---|---|---|---|
| 1 | 1/2 | no | – | no |
| 2 | 1/4 | sí | bosón, carga media | no |
| 3 | 1/6 | sí | fermión, carga entera | sí |
| 4 | 1/8 | sí | bosón, carga media | no |
| 5 | 1/10 | sí | fermión, carga entera | sí |

- **Veredicto (R12800):** 3 es el menor, no el único. Techo por sitio a nivel 1, 2 y 3: 21, 11 y 8, sin cuerda mostrada (R12805). La misma materia de dos colores nunca cabe en D = 4 y en D = 8 (R12806, repite R8384 y R8385).
- Exactamente 3 solo si una familia entera es un espinor de SO(2N + 4): 2^(N+1) = 4(N + 1) (R12807). No está en la ley.

## 514. «Tres partes, tres planos»: contabilidad (R12760 a R12771)

`core_zero_parts.py`; informe `core-zero-parts.md`. Primer orden.

- Se piden 2(D − 1)/(D − 2) = 2 + 2/(D − 2) partes; el dilatón pone 2/(D − 2) y un círculo con fase, 2: hay cero a nivel árbol para D de 3 a 9 (R12760). **PRECISIÓN a §511:** «1 + 2 = 3» es el caso D = 4 de esa igualdad.
- Si cada dirección interna pusiera 1/2, faltaría (D − 4)²/(2(D − 2)); el 1/2 está puesto a mano fuera de D = 4 (R12761). Con C dimensiones, solución entera solo en C = 10 y 11 (R12762): coincidencia.
- **Veredicto (R12763):** no elige ni el 4 ni el 3.
- Clase con un tercio en los dos lados: sus nueve tamaños suman 3 (R12765); un escalar de punto fijo tiene masa² = 2p − 1 gravitinos², −1 si rompen solo los tamaños (R12766); la dirección que rompe pide p ≤ 1/2, así que ningún reparto dilatón más tres planos da las dos positivas (R12767). Str M² = −2(9 + n), nunca cero (R12769).
- De las 38 guardadas en R8565, las 9 no bloqueadas por R8566 necesitan familias en puntos fijos; las 14 que podrían tenerlas todas sin girar están bloqueadas (R12771, lista guardada). Las 9, **en reserva**, sin estudiar.
- «Un espacio que dure» sigue siendo el primer hueco. Tema cerrado; se reabre con un mecanismo que obligue a 1/2 por dirección en otra dimensión, o con una cuerda de esta clase con toda la materia ligera sin girar.

## 515. La prueba honesta de las tres fuerzas (R12580 a R12587, R12820 a R12830)

`core_forces56.py`, `core_forces1.py`; informes `core-forces56.md`, `core-forces1.md`. Un lazo, coeficientes de tamaño 1, sin la corrección propia de la cuerda, que va al final.

Error en 1/α; se admite 0,5.

| margen de cada masa | M1 | M56 | M60, Azc |
|---|---|---|---|
| ninguno | 2,7 a 3,5 | 5,5 | 8 a 11 |
| factor 10 arriba y abajo | 1,4 a 1,7 | 3,1 a 3,3 | 7,3 a 7,6 |
| sin suelo hasta m_S | 0 | 0 | 0 en casi todos los casos |

- La combinación (5/3)/α₃ − 1/α_Y no depende de la cuerda. Por factor diez: d +1; color con carga 1/2 +3/2; doblete de cargas 1/2, 0; suelta de carga 1/2 −1/2; tipo Higgs −1. Piden +24; el punto de M56 da −16.
- M56: con otros tamaños u otros juegos, el mejor da 2,5 a 3,6 (R12582 a R12584). A m_S = 10⁸ GeV el programa que recorre los casos da «no factible» salvo en 1/α de 22 a 23,5, sin decidir. Es numérico, no una demostración.
- **CORRECCIÓN** a R11804, R11805, R12086, R12133 y R12272: «se juntan» exige masas libres. D = 0, F = 0 y el charm no cambian.
- M1: un octete y un triplete débil hacia 3 · 10¹² GeV cerrarían las dos diferencias (R12820 a R12824); la estimación daba de 7 · 10¹⁷ a 3 · 10¹⁸.
- **Octete de M1** (R12880 a R12888, `core_octet.py`, informe `core-octet.md`). Los dos productos que mandan tienen coeficientes r = −0,863 ± 0,019 (9 valores, dos disposiciones de los puntos) y 0,227 ± 0,015 (10 valores, una). F = 0 del campo 10.0 los iguala en tamaño y los opone en signo; solo se anularían con r iguales. Masa 0,45 o 0,76 en unidades de la cuerda, 6 · 10¹⁷ o 10¹⁸ GeV; el signo relativo no está comprobado aparte. Fallo de M1, 1,7 a 2,3. No hay cero en 34 de los 80 conjuntos de campos; en 46 no se sabe.
- **CORRECCIÓN a R12824:** la regla de los ceros R7972 no «dejaba vivos» esos productos: se los saltaba, porque sus exponentes van en tercios. «Sin cero encontrado» exige mirar antes si la regla se aplicó.
- **Matiz visto al integrar:** «M1 no pasa» vale para sus puntos de trabajo. R7824 (error 0,10 a 0,34) y R7833 (4 de 8 sorteos) sí juntan las fuerzas con masas generadas, con equilibrio a siete campos y coeficientes en parte sorteados; ahí fallan el Higgs, el up y los neutrinos. Sin repetir con esta regla.

- **Umbrales de la cuerda, punto simétrico** (R12940 a R12947, `core_thresh.py`, informe `core-thresh.md`). M56: Δ/k = −4,963, −2,761 y −1,602 (color, débil, hipercarga); M1, de R7746. El error no puede moverse más de 0,054 en M1 y 0,167 en M56 a escala de la cuerda fija (R12944). M1 mejora de 0,03 a 0,05; M56 empeora de 0,14 a 0,20. En los puntos de trabajo no se conocen. Los pasos enteros de la torre del par 289 + 297 empujan 2, 10 y 14: signo malo, sin contar los medios pasos (R12946).

## 516. Filtro de quince cuerdas por el reparto de masas (R12860 a R12867)

`core_honest.py`; informe `core-honest.md`. Solo cargas: son mínimos necesarios.

- Cociente mínimo entre la pareja más pesada y la más ligera, m_S = 10⁸ GeV, error 0,5: M51 3,8; M1 5,4; M43 24; M60 73; M59 310; M56 31 000; M54 ninguno.
- Empujar las tres por igual no cambia las diferencias (R12861). Con una sola masa común no pasa ninguna; la mejor es M1, 1,6 en la rejilla y 1,49 en el óptimo continuo (R12862, test).
- Solo M1 empuja más el color, después la fuerza débil y menos la hipercarga (R12864).

## 517. Las medias cargas de M56 (R12840 a R12848)

`core_zeros56.py`; informe `core-zeros56.md`.

- Las cuatro parejas que faltaban tienen término con 9 y con 12 valores: 41 de 41 (R12843, R12845). El integrando no es cero; la integral no está calculada. **PRECISIÓN a R12405:** «sin masa» era «hasta ocho valores».
- La más ligera, unos 5 · 10¹¹ GeV (de 2 · 10¹⁰ a 4 · 10¹²), y es estable.
- Dos productos de dobletes usados en R12407 y en §515 valen cero (R12844). El error de las fuerzas no se ha rehecho sin ellos.
- 465 de los 1445 ceros de R12404 ya tienen causa; quedan 980.

## 518. M60 puede romper la fuerza que cuenta quarks (R12720 a R12731)

`core_baryon60.py`; informe `core-baryon60.md`.

- En Azc, E y G′ se encienden juntos con D = 0 y F = 0 hasta cuatro campos, a cualquier tamaño pequeño: 16 → 15 fuerzas, 12 nuestras y tres ocultas.
- **CORRECCIÓN a R12270:** los términos de 11 y 12 valores en que se apoyaba valen cero (tres veces el mismo campo). El primero posible lleva 19; el techo, unos 6 · 10¹⁰ GeV, pasa a `heuristic`.
- **PRECISIÓN a R12269:** el tau se miró hasta 13 valores.
- Sin decidir: productos de 17 a 20 valores que podrían dar masa a E y G′.

## 519. M1 también se abre a D = 6 (R12920 a R12929)

`core_m1open.py`; informe `core-m1open.md`. Nivel árbol, supersimetría exacta; a mano y con retículo exacto.

- M1 es una cuerda P dividida por un intercambio que mueve 4 de las 22 direcciones izquierdas; el trío vive en las otras 18 y el intercambio actúa sobre él con signo +. Responde a R12611: sí.
- Materia menos fuerzas en D = 6: 160 + 128 − 44 = 244, y con el otro trío 180 + 128 − 64 = 244. La misma rutina da los 104 campos del sector de intercambio en D = 4.
- Con el trío, 44 campos forman 22 parejas pesadas y 225 siguen sin masa. Las familias no se reparten enteras.
- En el punto de 35 valores no se ha visto freno, y crecer sin límite no está demostrado (R12928).
- **Aviso para R12607 y R12608:** en M1 los medios pasos de la torre llevan más estados, 960 frente a 768; en M56 no se han contado.

## 520. M1, M56 y M60 a la par

| | M1 | M56 | M60 |
|---|---|---|---|
| fuerzas nuestras | 12 justas | sí sobre la materia; hay ocultas | puede: 12 y tres ocultas |
| cargas enteras | sí | medias cargas pesadas | medias cargas ligeras |
| fuerzas juntas en su punto | no, unas 2 | no, 3,5 a 5,5 | no, 6 o más |
| Higgs ligero | por simetría | a mano | a mano |
| familias con masa | no: up, down, electrón, muon | las tres | no: up; fallan tau y muon |
| se abre | sí | sí | sí |

**Veredicto (`heuristic`, R12848, R12867, R12929).** M56 sigue de candidata, debilitada, solo por la masa de las familias. Después, M1 y luego M60. M51 pide el menor reparto y sigue en reserva por otros fallos.

## 521. La frase de la ley, corregida dos veces (R12989 a R12991, R13000 a R13008)

`core_weak.py`, `core_sentence.py`; informes `core-weak.md`, `core-sentence.md`. Sumas y costes a mano y con fracciones exactas; ninguna cuerda construida.

**En vigor (R13000):** hay una cuerda cerrada que interactúa poco. En su mundo el color está equilibrado y, con mano, solo lo llevan quarks y antiquarks. Si allí los quarks zurdos sienten la fuerza débil y ningún antiquark zurdo la siente, ese mundo tiene 4 dimensiones.

- **CORRECCIÓN 1.** «Un quark que no es el espejo de su antiquark» no excluye D = 8. Con A = Q + X/2 y B = −Q + X/2, las 24 piezas zurdas 3_A + 3_B + 3̄_A + 3̄_B + 6 × 1_(−A) + 6 × 1_(−B) dan (t + X² + 12 Q² − p₁) t X / 24, con t = tr C²: un solo campo la paga y el fotón sigue sin masa.
- **CORRECCIÓN 2.** «Una fuerza que ningún antiquark de la misma mano siente» tampoco basta: 7 (3,2) + 14 (3̄,1) + (6̄,2) + 2 (6,1) tiene forma cero en D = 8, desde nivel 2 de color (R13003); y si la fuerza es una carga cuyo portador pesa a primer orden, la paga un escalar (R13005; el ejemplo, SO(32) con flujo, no es un vacío).
- D = 2, 6 y 10 caen por CPT, sin sumas (R13001). En D = 8, color³ × fuerza² es una suma de cuadrados y el color equilibrado anula al único pagador (R13002). El escalar no puede pagar color³ × débil² (R13006).
- R12990 queda limitado a cargas con portador sin masa a primer orden. R8220, R8300, R12522 y R12780 no cambian.
- Se toma de la literatura y de R8340 que la cuerda cerrada paga con un solo campo de dos índices. La mano se midió en 4D: la frase une dos hechos, no explica el 4.

**Revisión interna (R13080 a R13086, `core_review2.py`, informe `core-review2.md`).** Otro agente de la misma línea y modelo; derivación propia anterior a la lectura. La frase aguanta: *deducida bajo H1 a H8*.

- *Corregido en la sección 528: de H1 a H4 solo quedan impuestas dos palabras, «cerrada» y «poco».*
- Impuestas: H1, mundo plano, uniforme, sin bordes, dilatón constante; H2, primer orden y un juego de compañeros de espín; H3, quarks y fuerzas son estados de la cuerda cerrada; H4, interior unitario, energías separadas, un vacío.
- Observadas en 4D: H5, igual número de quarks y antiquarks zurdos; H6, con mano solo 3 y 3̄; H7, la débil es SU(2). Lectura: H8, fase sin romper y sin parejas espejo.
- D = 12: tr C³ tr W² (tr C² + tr W² − p₁) / 288, pagable con niveles 1 y 1. Solo lo quita D ≤ 10 (R13082).
- R8340 no usa la supersimetría del espacio (R13084).

## 522. La fuerza débil se observa (R12980 a R12988)

- En D = 4, sin fuerza débil: 12 piezas, (Q, X) = (1, 1/2), (−1, 1/2), (−1, −1/2), (1, −1/2). Es el mínimo por Σ cubos = −3 (a₁ + a₂)(a₁ + b₁)(a₂ + b₁).
- Con un electrón de masa directa, 15; con cargas libres enteras, solo u = 2/3 y d = −1/3.
- Deducido: una segunda fuerza neutra, rota. Dos tipos de quark, si nadie paga las sumas (con pagador bastan 7 piezas, R12988).
- Con fuerza débil: 14 o 15 piezas, y leptones obligados.

## 523. Una regla, dos usos (R12960 a R12968)

`core_places.py`; informe `core-places.md`.

- D/2 + 1 plazas. Impar ⇔ la antipartícula cambia de mano. Color 3 + débil 2 = 5; impar y menor que 5 deja 3, D = 4.
- Con tres plazas y Y en una: 18 q (3q − t)(3q + t) = 0. Las cargas observadas, salvo un factor, o q = 0. La gravedad no hace falta si las cargas son fracciones.
- **Primer fallo:** D = 6 solo cae por paridad; una familia cumple sus sumas con niveles 3, 1 y 3, como en R8386.
- **CORRECCIÓN a R12246 y R12247:** número par de dobletes débiles; los ejemplos de 1/2 y 1/6 solo valen duplicados y z es par.
- El 4 necesita la cuerda cerrada; las cargas no. La gravedad viene de la cuerda, no de las plazas.

## 524. «Cerrada» y cuerdas abiertas (R13020 a R13028)

`core_branes.py`; informe `core-branes.md`. Orden más bajo en el acoplo.

- Con hojas en un toro la suma de D = 8 es una suma de productos de dos cargas totales: dos campos de dos índices pagan tr C³ tr W². Solo la carga total carece de pagador.
- Toro plano: todo cruce de tipo II tiene un taquión, −(1 − t)/2 o −t/2 (R13022). Tipo 0 con espejo: o no hay quark, o sobrevive un taquión cerrado (R13023, R13024).
- Tres pilas de 3 hojas en la punta de C/Z₃: quark, color equilibrado, sumas pagadas y ningún taquión abierto; el cerrado de la punta queda, −1/3 por lado (R13025). **ALCANCE de R12784:** su taquión es el del toro.
- «Cerrada» sigue impuesta. Con un plano o su cociente por un giro puede cambiarse por «que dure», en parte por argumento físico; otros interiores, abierto.

## 525. El 24 no es la causa de las tres familias (R13060 a R13069)

`core_three24.py`; informe `core-three24.md`.

- 8N múltiplo de 24 (arXiv:2312.14928) es una exigencia impuesta. Sin neutrino derecho daría 16, no 3.
- A nivel 1, la suma de cualquier carga es 12 veces su suma sobre dobletes: 12 × 4 = 48 por familia, con cualquier N.
- **CONTRAEJEMPLOS:** la quíntica, 100 y, dividida por 5 × 5, 4; las 14 cuerdas de R12304, recontadas, 1, 2, 4, 5, 7 y 8. Fuerzas E₆, SO(10) y SU(5), no las nuestras.
- **CAUSA DESCONOCIDA**, tres familias: el 24 está probado y no lo es. Vía cerrada.

## 526. M1 con un Higgs ajustado a mano (R12900 a R12911), corregido en 527 y 530

`core_fair1.py`; informe `core-fair1.md`. Un autor, nivel árbol.

- La simetría de orden 3 que mantenía ligero el Higgs borraba las masas ligeras y la mezcla. La vía rápida del protón la cuida la paridad de orden 2.
- Por clases y a todo orden: 0 de 80 conjuntos; con un campo más, 4741 de 7950, y 1636 con paridad y un solo número a mano.
- Punto: conjunto 63 con 60.0 encendido y 124.0 apagado, 37 valores. D = 0; F = 0 exacta hasta cuatro campos, dos programas; hasta ocho, ninguna ecuación con un solo término. Quedan 12 fuerzas. Hay 16 direcciones reales libres.
- Órdenes: up 0, 3, 7; down 2, 6, 11; leptones 4, 7, 10. De 366 términos de masa, la regla exacta anula 11 y no cubre 249.
- **Falla:** las fuerzas, 2,0 a 2,3 con un factor 3 (M56, 4,3 a 4,4; límite 0,5); segundo up ÷ top, 0,012 a 0,57 (dato 0,003); protón, m_S desde 1,3 · 10⁹ a 4,2 · 10⁹ GeV (M56, 2 · 10⁶).
- **ALCANCE de R10166, R10164 y R10165:** conjuntos con el Higgs ligero por simetría, no la cuerda. Las filas de M1 de `core-forces1` son del vacío de 35 valores.
- Elegidos: los campos, una masa de Higgs, m_S, los gauginos y las 16 direcciones. Reproducidos: ninguno. M56 no ha pasado por esta búsqueda.
- **Decisión:** M1 abierta, propuesta por delante de M56 hasta que cierre `core-review1`.

## 527. M1, primera candidata provisional (R13040 a R13052), corregido en 536 y 537

`core_review1.py`, `core_review1_terms.py`, `core_review1_rule.py`; informe `core-review1.md`. Otro agente de la misma línea y modelo, programa propio.

- **Confirmado:** D = 0 (22 cargas, 16 raíces) y F = 0 hasta cuatro campos en los 272 estados; se rompen 22 de 34 generadores, con salto de 9 · 10⁻² a 10⁻¹⁶; 12 fuerzas, sin B − L, cargas enteras.
- **CORRECCIÓN de R12905 y R12907.** La ecuación de 16.0 da 69 · 101 = 10.1 · 28, y la de 79.0, 48 · 101 · 115 = −0,503 · 10.1 · 80. Con ellas, los cinco productos de la ecuación de 87.1 (dos clases de seis campos y una de siete) son uno solo, 10.1 · 28 · 48 · 80 · 118, con coeficiente α − β − γ ÷ 1,99 sin calcular. Los 37 valores no son un vacío desde seis campos, salvo cancelación.
- Con 124.0 entre 0,015 y 0,022 hay ceros a seis y a siete campos, tres sorteos de tres, con 22 generadores rotos. A cuatro y cinco campos ese valor deja sola a la misma ecuación: solo equilibra a los productos de seis. Con ocho, 29 ecuaciones (25 sin 124.0) y ningún cero encontrado: abierto.
- **CORRECCIÓN de R12908.** Con el bloque de Higgs ajustado de forma coherente: up 0, 9, 10 o más; down 2, 6, 14; leptones 4, 9, 15 (51 con 53.0). Con 14 y 39.1: 2, 2, 3; 2, 8, 11; 5, 7, 12.
- 249 de 366 productos sin decidir (regla compartida con `core-fair1`). A cero todos: un up, un down y ningún leptón. Apagando uno de cada cuatro: todo sobrevive, 12 de 12.
- W se anula hasta siete campos y tiene cuatro productos con ocho: sería otro número pequeño (R13050, heurístico).
- 22 direcciones reales libres dentro de los 37 campos, no 16. Reproducido sin elegir: nada.
- **Decisión (provisional):** M1 candidata, primera; M56, segunda. M56 no ha pasado por la búsqueda de 7950 casos ni por la prueba de juntar ecuaciones.

## 528. La ley con dos palabras impuestas (R13140 a R13150), precisado en 539

`core_hyp.py`; informe `core-hyp.md`. Un autor; argumentos a mano.

- De las 15 piezas de H1 a H4 (sección 521): 2 impuestas, *cerrada* y *poco a toda distancia*; 5 observadas, 8 deducidas. R13000 no cambia. **CORRECCIÓN de R12687 y de la lista de R13080.**
- *Energías separadas* (R13141; revisado, con hipótesis, en la sección 532): cada estado neutro del interior, de peso h, da una copia del gluon con α′M² = 4h y la misma amplitud de color; en la producción de parejas se suman sin cancelarse. Con un continuo la suma diverge, contra «poco». La gravedad finita sola no basta: una garganta tiene un continuo sobre un escalón (R13142).
- *Un juego de compañeros por lado:* con dos, 2D ≤ 6 (R13144). *D = 11:* norma (2/3)(−3/2) = −1 (R13146).
- *Sin mezcla con el interior* (R13149): ∇·(e^{DA − 2Φ}∇A) = 0 y G finita dan ∇A = 0, a primer orden en curvatura, interior completo y sin fuentes. Era una pieza sin escribir.
- Primer fallo: ninguna cuerda guardada tiene un vacío demostrado que dure con la supersimetría rota.

## 529. La ley contada con M1 (R13120 a R13129)

`core_m1law.py`; informe `core-m1law.md`. Nivel árbol, punto simétrico.

- Dos operaciones: A, de orden 6, gira (1, 1, 2)/6 e intercambia dos parejas de planos A₂ a la izquierda; B, de orden 3, gira (1, −1, 0)/3. A sola gira las seis direcciones.
- Clase de A: izquierda 20 × (−1/24) + 4 × (1/48) = −3/4 (M56, −1); derecha −1/6 en las dos. Balance 1 + 2 + 1 + 0 = 4 = 1 (espacio) + 3 (ceros). AB: 3. El balance que mezcla A y B no está hecho.
- Los cuatro planos intercambiados son equivalentes en el código de la red; una fase de 1/3 separa color y débil. No son los del espacio ni dan el cuarto color de R8393.
- Sextete doblete: 11/12 a niveles (2, 1); 41/48 a (2, 2); 69/80 con Y = 1/6. M1 no tiene sextetes; le sobra una pareja Q espejo (H8).
- Ninguna de las dos explica D = 4: reparto 22 + 6, red derecha, tres planos y tres familias están puestos a mano.

## 530. El paso no dice la masa (R13160 a R13169)

`core_steps1.py`; informe `core-steps1.md`.

- **PRECISIÓN de R13123:** pagan 1/6 123 de los 272 campos, en las clases B, A, A²B y A²B²; 126 no pagan nada, 21 pagan 1/2 y 2 pagan 1/3.
- 126 (clase A) y 117 (clase A²B) son Q que pagan 1/6; la primera es ligera y la segunda se une al espejo 49. Las separa la paridad de materia, a todo orden en los valores encendidos, también con 124.0. **Vía cerrada.**
- Q u H de tres campos: por clases solo cabe u 98 (A²); existe AB × A⁴ × AB² (34, 98, 51). Como mucho un up con masa directa, en todo M1. Ningún L e H_d de tres campos, por cargas.
- **CORRECCIÓN de R12909:** segundo up ÷ top, 0,011 a 0,030 con el Higgs 51 y 0,13 a 0,51 con el 14 (sin top directo); dato 0,003. Cuál es ligero se elige a mano.

## 531. Qué tumbaría la ley (R13180 a R13191)

`core_tests.py`; informe `core-tests.md`. Un autor; casi todo física conocida.

- R13180 (revisado y corregido en la sección 532): toda copia pesada del gravitón tiene una del gluon y otra del fotón, con la misma masa a nivel árbol. Una dimensión que notara solo la gravedad tumbaría «cerrada y poco» juntas; sin copias del gluon por debajo de 3 TeV, R < 7 · 10⁻²⁰ m, frente a un radio de 30 μm explorado.
- G M_s² = kα ÷ 8 y 1/48 ≤ kα ≤ 1: 6,2 · 10¹⁷ a 4,3 · 10¹⁸ GeV, y niveles hasta unos 50, sin portadores nuevos por debajo.
- R13187 (revisado en la sección 532): con la red izquierda congelada, una fuerza nueva es cero o al menos A vol² ÷ 2²² (9 · 10⁻¹¹ en M56). Abierto con tamaños continuos.
- Q² ≤ A ÷ α_em, sin niveles; pero la cuerda quita solo seis escalares y ningún fermión respecto a pedir que ninguna fuerza se dispare.
- La desintegración del protón no se deduce. f y E/N del axión no necesitan niveles iguales (R13190). Ninguna prueba toca en la práctica el camino 26, 10, 4.

## 532. La prueba de la gravedad, revisada (R13220 a R13227)

`core_review3.py`; informe `core-review3.md`. Lector hostil de la misma línea y modelo; física conocida, sin novedad.

- **Frase que se usa:** si nuestras fuerzas y quarks son vibraciones de una cuerda cerrada que interactúa poco a toda distancia, no puede haber una dimensión escondida de micras, ni siquiera una que solo note la gravedad. Encontrarla tumbaría la ley; no encontrarla no confirma nada.
- *Copia del gluon* (R13220): |J₋₁O|² = k|O|² + |J₁O|² ≥ k|O|², con O primario o no, en cualquier sector. Hipótesis: producto espacio × interior, fuerzas y quarks perturbativos, nivel árbol. **La vuelta es falsa:** con dos copias del color unidas en la diagonal hay copia del gluon sin copia del gravitón.
- *Masa* (R13222): un lazo la mueve de un 13 a un 22 % en un segmento de cinco dimensiones, que no es nuestra cuerda.
- *Límite* (R13223): radio < 30 μm para una dimensión circular. Los 38,6 μm son el alcance de un Yukawa con la intensidad de la gravedad.
- **No separa cerrada de abierta** (R13224): la heterótica fuerte tiene direcciones que solo siente la gravedad. Prueba «cerrada» y «poco» juntas y no dice cuál falla.
- Con «poco a toda distancia», cualquier primer peldaño por debajo de unos 2 · 10¹⁵ GeV está excluido (R13226): un gluon de Kaluza y Klein en un acelerador también tumbaría la ley.
- *Energías separadas* (R13225): se sostiene con tres hipótesis, el producto, una fuerza de largo alcance normalizable y una primera corrección finita. J₋₁O sola no excluye un continuo.
- *Fuerza nueva* (R13227): falta suponer que ningún vector largo de anomalía rompe una carga. Con supersimetría y D = 0 no añade nada; sin ellas el suelo baja como 1/|t|².
- *Dicho antes:* Antoniadis (hep-ph/0512182, hep-th/0102202); Montero, Vafa y Valenzuela (2205.12293), desde el otro lado.

## 533. Las cuerdas guardadas, por las fuerzas (R13100 a R13107), precisado en 541

`core_lists.py`; informe `core-lists.md`. Un lazo, m_S = 10⁸ GeV, gauginos a 3 TeV, error admitido 0,5.

- 24 listas, 1602 contenidos con k_Y ÷ k₂ = 5/3; 213 con reparto menor que M1 (5,4); 21 con nuestras fuerzas aparte, 18 con cargas enteras y un up pesado posible. Las 18, de la clase de M1.
- **ALCANCE:** eso no es un argumento a favor de la clase, sino sobre todo selección. 17 de las 18 vienen de listas guardadas con una regla de fuerzas (17 de 234); sin ella, 1 de 191; a nivel 1, 3 o 4 de 637 (`core-swap`, sin integrar todavía).
- **M61 = 7FC8358B7819:** 2 Q, 8 d, 4 e, 4 H, tres tripletes débiles, dos octetos. Empuje por nivel 5,4, 8, 9. Con una sola masa, 0,07 a 4 · 10¹⁵ GeV (rehecho con otro código). M62 = 8F71D8187AE6, 1,75; M63 = 58BFA92ACD0F, 1,70.
- FA28429A66F1 y C20-D6AABBF9 solo ganan con acoplo fuerte: con 1/α ≥ 6,5 piden 5,25 y 3,85.
- **CORRECCIÓN de alcance:** R12862 y R12864 valen para las quince de `core-honest`; R12867, sustituido por R13107. Es una condición necesaria, no un vacío.

## 534. M61, un punto con las fuerzas, el Higgs y el protón (R13320 a R13329), CORREGIDO en 540: no es un vacío

`core_m61.py`, `core_m61_build/`; informe `core-m61.md`. Nivel árbol y un lazo.

- Paridad 4 de 15; 40 valores, de 0,009 a 0,32; D = 0 y F = 0 hasta cuatro campos (V < 10⁻⁷⁹); 22 de 22 generadores ocultos rotos; 23 parejas con masa.
- Los octetos no tienen masa de tres campos: es una combinación de F en las 15 paridades. En este punto empiezan en cinco.
- Fuerzas a un factor 3: 0,07 a 0,88, siete sorteos de ocho; factor que basta, 2,3 a 4,2. Los otros diez ceros, 0,9 a 1,4.
- Protón: m_S ≥ 3 · 10⁷ a 1,5 · 10⁸ GeV. Higgs: m_S ≤ 1,5 · 10⁸ (R13284). Caben.
- **PRIMER FALLO:** con cinco campos, 22 ecuaciones y tres de un solo término; con seis, 36 y ninguna, sin resolver. Contra los datos: neutrino mayor 4 · 10⁻⁵ eV, segundo up ÷ top 0,016 a 0,032, mezcla 2-1 casi total.
- Elegido: la cuerda, el conjunto, el mejor de once ceros, un Higgs, m_S y gauginos. Reproducido: nada.

## 535. M62 y M63 (R13340 a R13351), CORREGIDO en 549: el punto de M62 cae con siete campos

`core_m62.py`; informe `core-m62.md`.

- **M62:** 33 campos, D = 0 y F = 0 con los productos de tres, cuatro y cinco campos calculados, V = 7 · 10⁻¹²²; quedan 12 generadores. Fuerzas, 0,0 a un factor 3; pasan 11 de 15 ceros. Protón, m_S ≥ 3,3 a 7,4 · 10⁸ GeV: de 2 a 5 veces por encima del techo del Higgs.
- *Primer fallo:* con seis campos, 129 · 28.1 · 41 · 62 · 102 · 117 y el mismo en 104 · 116 tienen que llevar coeficientes opuestos. Conjetura por una regla de signo vista en 7 de 7 (R13345).
- **M63:** ocho de doce paridades dejan rango 13 de 14, una fuerza más sobre la materia (exacto). Con las otras cuatro no hay conjunto dentro de los topes (respuesta numérica de un programa entero). En reserva.

## 536. El equilibrio de M1 hasta ocho campos (R13200 a R13207), completado en 547: cae con diez

`core_m1vac.py`; informe `core-m1vac.md`.

- **RESUELVE R13042:** α = 0,0658(5), β = 0,3004(5), γ = 0,5800(23); α + β − γ ÷ (2 · 0,7937) = 0,0008 ± 0,0016. Sin demostración exacta. R13043 no hace falta; R13044, sustituido por R13203.
- W de ocho campos = (94.1 + κT)(111 · 119 − 112 · 118 + …): lo absorbe 94.1 = 0,005. Ceros en 3 sorteos de 3 con 48 coeficientes calculados y 28 sorteados.
- Nueve campos: un producto con 10.1 · 80, lo absorbe 79.0. Diez: dos números independientes con cuatro campos girados de orden dos, sin calcular (R13205). F ≈ 10⁻³ a nueve, diez y once campos: no se ve bajar.

## 537. M1: una escala para todo y el tamaño de W (R13280 a R13289), CORREGIDO en 547: el vacío no es exacto

`core_m1scale.py`; informe `core-m1scale.md`. Punto de 37 valores.

- **Regla de clases:** los 128 campos neutros llevan clase 0, 1 o 2 y todo producto de W suma 1 módulo 3, a todo orden. De los 37, solo 60.0 lleva clase 1. W = φG + φ⁴H; F(φ) = 0 da G = −4φ³H, luego W = −3φ⁴H.
- W ≈ 10⁻⁹; gravitino, 10⁶ a 7 · 10¹¹ GeV (heurístico). **R13050 sustituido por R13282.**
- *Techo del Higgs* (tan β = 1): 1,5 · 10⁸ GeV con gauginos a 3 TeV y 5 · 10¹¹ con todas a m_S; con dos errores, 2,4 · 10⁸ y 5 · 10¹². *Suelo del protón:* 1,2 · 10⁹ y 7 · 10¹³. Tensión, no exclusión.
- **PRECISIÓN de R12911, R12825 y R12828:** gauginos a 3 TeV con m_S ≥ 10⁹ GeV no dan la masa del Higgs.

## 538. M1: fuerzas y familias en un punto (R13260 a R13271, R13400)

`core_m1both.py`; informe `core-m1both.md`.

- Dos palancas separadas: el octeto baja con 111.0 y 118.0; las masas ligeras suben con 60.0. D = 0 da |3.0|², |48.0|² ≥ 0,0253.
- **P1 y P2** (60.0 = 0,20 y 0,25): D = 0, F = 0 hasta cuatro campos (comprobado con otro código), 12 portadores, octeto a 10¹⁴ GeV. Fuerzas a un factor 3: 0 a 0,35. Con 124.0, ceros hasta siete campos.
- Falla: protón ≥ 1,0 a 2,4 · 10¹⁰ GeV (1,9 · 10⁹ con 124.0) frente al techo 1,5 · 10⁸; tamaños de las masas ligeras.
- **CORRECCIÓN de R7824 y R7833:** queda una SU(2) oculta, 15 portadores.
- *Aviso:* un producto de 15 valores da 3 · 10¹⁷ GeV al octeto donde la lista a 11 daba 10¹³ (R13264).
- **Una vara (R13400, `core_same_ruler.py`):** factor común para llegar a 0,5: M61, 2,3 a 4,2; M62, 1,2 a 1,8; M1, 72 a 135 en el punto de `core-fair1`, 1,9 a 2,4 en P1 y 1,4 a 2,0 en P2. Las fuerzas ya no separan M61 de M1; las separa la escala común del Higgs y el protón.
- **Decisión (provisional), sustituida en 540:** M61, M62, M1 y M56, candidatas. M1 sigue de referencia hasta que cierre `core-m61vac`.

## 539. «Poco», partido en dos (R13240 a R13249)

`core_weakall.py`; informe `core-weakall.md`. A mano, un autor.

- *Floja por fuera:* observada. *Floja por dentro:* impuesta. La frase R13000 no necesita la segunda en los casos conocidos: le basta g finita, D ≤ 10 en el régimen flojo y, en D = 8, que los niveles de la débil sean combinación de los del color y la curvatura (R13241).
- E8 × E8 fuerte: Σ (α·Q)(α·x)⁵ = 30 (x·x)² (x·Q) = 0 borde a borde (comprobado con las 240 raíces). SO(32) fuerte: tipo I, un pagador. Las dos dualidades son conjeturas.
- Necesitan «por dentro»: peldaños (en parte), producto, tope de tamaños, masa de la cuerda, prueba de la gravedad. Contraejemplo a esa prueba: la undécima dirección (R13247).
- α · N ≈ 5,2 g², con N el número de copias. Ningún hecho mirado excluye g grande por dentro.
- **RESTRINGE R13150.** Abierto: interior sin geometría a cuerda fuerte (R13249).

## 540. El punto de M61 no es un vacío (R13360 a R13366), CORREGIDO en 548: el protón sí cabe con 38 valores

`core_m61vac.py`, `core_m61vac_build/`; informe `core-m61vac.md`. Un autor. Repetidos `check` y `forces`, misma salida; la razón, con otro código en el test.

- **CORRECCIÓN de 534 y 538.** Con cinco campos hay 22 ecuaciones. F(40.0) recibe 14.3 · 15 · 37 · 89.1 (coeficiente +0,792) y 37 · 80.1 · 82.1 · 89.1 (+0,562); las de 109.0, 109.1 y 31.0 fijan su razón en **+1,995**, y hace falta −1. Igual F(40.1). Si el signo del segundo estuviera mal, tampoco sumarían cero.
- Seis campos: los tres productos que podían repararla valen cero (regla exacta en dos, suma término a término en el tercero). Siete: ninguno contiene el campo 40.
- Las tres de un solo término (74.1, 2.2, 2.3) sí se reparan: el par es un múltiplo de la ecuación de 104.0.
- **Con 37.0 y 89.1 apagados:** 38 campos, D = F = 0 hasta seis sin sorteos, V = 4 · 10⁻⁹², 22 de 22 generadores rotos. Precio: una pareja Q y una e sin producto de masa hasta doce campos; protón, m_S ≥ 2,9 a 5,3 · 10⁸ GeV frente al techo 1,5 · 10⁸.
- *Límites:* orden a orden, valores menores que 0,4; no se han mirado otros conjuntos ni las otras 14 paridades. La cuerda no cae.
- **Decisión:** «M61 por delante de M1» retirado. Candidatas: M62, M1, M56. Ninguna tiene fuerzas, Higgs y protón en un punto resuelto. M1 y M62 deben pasar la misma prueba de signos.

## 541. El intercambio de copias y la selección (R13380 a R13389)

`core_swap.py`; informe `core-swap.md`. Un lazo, listas guardadas.

- Diferencias a la escala de la cuerda, a nivel 1: color − Y, 5,6; débil − Y, 4,0. Empuje de cada pareja a las dos: octeto (3; 0), triplete (0; 2), Q (1,8; 2,8), d (0,6; −0,4), u (−0,6; −1,6), H (−0,6; 0,4), e (−1,2; −1,2), carga ½ (−0,3; −0,3). M61: 7,2 y 5,2.
- **«18 de 18», efecto de selección:** cargas enteras con 5/3 excluyen el nivel 1; quedan 433 contenidos y 425 son de la clase de M1. Con regla de fuerzas previa, 17 de 234; sin ella, 1 de 191; a nivel 1, 3 o 4 de 637.
- Filtro útil: octetos + parejas Q de más ≥ 2, en las 18; 0 de 254 por debajo. Necesario en lo guardado. Parecido a R7889.
- El nivel 2 no ayuda por sí mismo (19 de 19). Lo que da el intercambio es que no haya cargas fraccionarias: en M56 y M60 las medias cargas restan 7,5 y 9,9.
- Los octetos no vienen de la diferencia de las dos copias, que pediría un plano girado media vuelta, sino de materia cargada bajo las dos.

## 542. Dos copias y 5/3: posible segunda frase (R13401 a R13412)

`core_twocopies.py`; informe `core-twocopies.md`. La cuenta es de Schellekens (1990).

- k₃/3 + k₂/4 + k_Y/4 = N entero si toda carga suelta es entera a toda masa. Con k₃ = k₂ = k y 5/3, N = k. N = 1 es una fuerza nueva; con fuerzas separadas, k ≥ 2. A nivel 2 y k_Y/k < 11/3, solo 5/3.
- **IMPUESTO:** «a toda masa» (lo mirado llega a 640 GeV). Tres y cuatro copias también caben: no elige el 2 ni da el 4. Refuta: una fracción suelta. Prueba la hipótesis: un monopolo de una unidad, sin fotón oculto sin masa.
- En M1 ese estado está en la red, con energía 2. Solo el color y la débil son mitades comunes: 4/5 de la hipercarga está en planos sin intercambio.
- La ventana 1,25 a 1,45 de las partículas conocidas excluye 5/3: hace falta materia nueva.

## 543. Segunda vía al 4: átomos ligeros (R13460 a R13470), CORREGIDO en 544: no lo eligen los átomos

`core_light.py` (18 comprobaciones, repetidas); informe `core-light.md`. A mano y con código; casi todo conocido.

- a(r) = a (l/r)^(D−4), con l la longitud de la cuerda.
- **D ≥ 5:** no hay estado atado si A² + 2mA ≤ (D−3)²/4, con A = a/(D−3) (Hardy). Con a = 1/25 en D = 5: Z ≤ 50, N ≤ 101 piezas iguales.
- **D = 3:** masa ≥ a (1 + ln(0,457/a)) = 0,14 de la cuerda. **D = 2:** 0,31.
- Con «fuerza débil en la cuerda» (impuesto, encaja con lo medido) y «átomos mucho más ligeros que la cuerda» (observado), D = 4. *Selección, no explicación.* R13000 no cambia.
- La mano no sale: una regla discreta, supersimetría baja o un ajuste también protegen la masa, y la mano la protege en toda D par.
- *Primer fallo:* sin causa para la escala tan baja a la que se rompen las fuerzas. *Eslabón más flojo:* R13462 con muchas piezas y con fuerzas de espín.

## 544. Átomos ligeros no eligen el 4; el protón, sí (R13520 a R13530, R13540 a R13549)

Informes `core-lowmass.md` y `core-review4.md`; programas repetidos, misma salida. La revisión es del mismo modelo que las cuentas. Corrige 543.

- **Falso:** «débil + átomos ligeros → D = 4» (R13460, refutado). D = 2: con una carga sin masa, √(2a/π) = 0,16 con a = 1/25, y no 0,31; con dos, el par baja a cero con la masa de las piezas. D = 3: el vacío apantalla la fuerza a 3m/N, y con pocas especies hay piones ligeros.
- **Se mantiene:** en D ≥ 5 no hay átomos ligeros.
- **Color, un lazo:** ln r* = ln[1 + 2π(4−D)/(b a)]/(4−D). D = 4: 2π/(b a) con b = 7. D > 4: solo existe si a > 2π(D−4)/b, 22 veces 1/25 o más. D = 3: cuerpo de unas 15 a, 0,3 con a = 1/50. *Estimación fuera de D = 4.*
- **Selector (R13526, R13549):** un cuerpo ligero cuyo peso no viene de sus piezas, con seis quarks. En D = 2 la razón quark/cuerpo sería 5·10⁻⁶ y se observa 4·10⁻³; con 17 quarks en D = 2 o 22 en D = 3 el argumento falla.
- Impuesto: a débil en la cuerda y las especies. Observado: el protón. *Selección, no explicación.* No salen la masa del electrón ni el valor 1/50 (medido y llevado a 10¹⁸ GeV: 49,7 y 50,2).
- La frase de la ley (R13000) no cambia.

## 545. Montones de piezas ligeras en D ≥ 5 (R13480 a R13490, R13540 a R13547)

Informes `core-lumps.md` y `core-review4.md`; dos caminos independientes, los dos nuestros.

| D | un signo se excluye, Z = 1 | los dos signos, una clase | los dos, tres familias (42 estados) |
|---:|---:|---:|---:|
| 5 | 0,058 | 0,116 | 0,061 |
| 6 | 0,041 | 0,082 | 0,055 |
| 7 | 0,028 | 0,057 | 0,042 |

- Si a queda por debajo, H ≥ 0 para todo número de piezas. Con a = 1/25, tres familias entran en D = 5, 6 y 7 solo si las piezas ligeras de los dos signos son fermiones.
- *Hipótesis:* fuerza eléctrica instantánea, carga repartida en una esfera (un modelo, R13545), especies acotadas. D = 8 a 10: estimación.
- *Primer fallo:* bosones cargados ligeros de los dos signos. Mínimo cerca de 4·10¹² piezas en D = 5, no 10⁷ (R13487, corregido antes de registrarlo).
- El magnetismo de piezas rápidas es del mismo orden en a, y sin margen (R13546). La gravedad o un escalar ligero sí pueden sostener cuerpos (R13488).

## 546. Una causa publicada que no pasa a nuestras cuerdas (R13560 a R13569)

> **30 de diciembre, integración 84.** Van cuatro intentos de causa, y ninguno la da (secciones 550, 552 y 555).

`core_cause4.py` (19 comprobaciones, repetidas); informe `core-cause4.md`. El mecanismo de arXiv:2607.28615 pide una intensidad fija. En la cuerda cerrada débil la intensidad común es un campo: su pendiente hacia el acoplo débil es −51, contra +1 a +7 del empuje sobre los tamaños (1/α = 25, b = 18). El cociente 3,5·10⁴ del ejemplo sale de un prefactor puesto a mano, 10⁻¹²; con prefactores de orden uno es 1,9. El freno de la cuarta dirección pide un intervalo. Sin supersimetría, el color pierde contra Casimir por 10³⁶. *Alcance:* solo cuerdas cerradas débiles con la intensidad libre. El 4 sigue siendo una selección.

## 547. M1 con diez campos (R13300 a R13309)

> **30 de diciembre, integración 84.** Probados los diez campos de B: ninguno lo arregla todo (sección 556).

Informe `core-m1ideal.md`. Las integrales no se han repetido; los promedios, sí. Cierra lo que dejaban abierto 536 y 537.

- A = 0,103(6) y la ecuación de 79 pide 0,119(4): bien. **B = −0,221(17)**, o −0,255(76) sin pesos, en 24 tandas; la de 94.1 pide 0.
- F(60) y F(94.1) no se anulan a la vez con 56, 118, 123 y 131 encendidos. Empujón de unos 10⁻⁴. *Indicio numérico fuerte; no se excluye ayuda de productos más largos.*
- W no se construye en general con sus propias ecuaciones F: lo cumplen 3 de 17 grupos de cinco campos (R13303).
- Cae el punto de 37 valores, no la cuerda.

## 548. Una sola vara para el protón (R13420 a R13428)

> **30 de diciembre, integración 84.** P1 y P2 a ocho campos: 8,3·10⁹ a 1,6·10¹⁰ GeV (sección 557).

Informe `core-proton.md`. Acoplos hasta siete valores y masas de d hasta once, gauginos a 3 TeV; techo del Higgs, 1,5·10⁸ GeV. Suelos recalculados desde los datos guardados; las listas de productos, no repetidas.

| | suelo, GeV | |
|---|---|---|
| M56 | 4,9 a 6,5·10⁶ | cabe |
| M61, 38 valores | 1,8 a 4,4·10⁷ | cabe; corrige R13366 |
| M62, guardado | 2,4·10⁸ a 1,1·10⁹ | se rozan |
| M1, 37 valores | 1,1 a 4,0·10⁹ | no |
| M1, P1 y P2 | 1,4 a 2,2·10¹⁰ | no |

Cortar las masas en ocho valores no vale: en M1 deja un d sin masa y el suelo sale treinta veces bajo; en M61 lo subía diez. *Estimación pesimista con coeficientes sorteados.* Ninguna cuerda tiene fuerzas, Higgs y protón en un punto resuelto.

## 549. La prueba de los signos en M62, P1 y P2 (R13440 a R13449)

> **30 de diciembre, integración 84.** Fuerzas y protón ya rehechos en P1 y P2 movidos (sección 557). Por qué caen los puntos: sección 554.

Informe `core-pairtest.md`; `point`, `swap` y `fall` repetidos, misma salida; las integrales, no.

- **M62, seis campos:** −0,137(3) y +0,131(4), razón −1 al 4 %. Aguanta. **Siete:** las ecuaciones de 0.7, 7, 51, 54 y 73 tienen un solo producto, +0,498, −0,664, −0,795, −0,061 y +0,632. No es un vacío. Harían falta 19 campos más, según un programa entero y solo con los productos listados.
- **Arreglo:** 23 apagado, 72 y 118 pequeños; 34 campos, equilibrio hasta siete, V < 10⁻⁹⁵, nada sorteado; F(25.1) cierra salvo un producto de nueve campos. Una pareja de dobletes sin masa hasta ocho campos; fuerzas, 0,8 a 2,4; protón, 4 a 6·10⁷ GeV.
- **M1, P1 y P2:** ceros hasta ocho campos, 28 de 101 coeficientes sorteados, valores movidos de 0,57 a 1,56. B (547) les llega, con un empujón de 200 a 1100 veces menor. Fuerzas y protón no rehechos en los puntos movidos.
- **Signos:** cambiar parejas ocultas conserva el tamaño; el signo encaja con uno por campo, 20 casos, rango 15, cinco relaciones. *Conjetura.*
- R13351 retirado. Orden de trabajo, provisional: M1, M56, M62, M61.

## 550. Sujetar la intensidad no elige el 4 (R13580 a R13591)

Informe `core-held.md`; programa repetido, misma salida. *Un autor.*

- V = g^(4/(D−2)) · (−A + B g²) se para en g² = 2A/(D·B), con energía negativa, en toda D > 2. Energía cero: razón g⁴ : −2g² : 1, igual en toda D.
- Dos condensados se frenan con g pequeña solo en D = 4: en D > 4 la fuerza se apaga; en D = 3 los dos van con g⁶; en D = 2 no hay marco de Einstein.
- **Contraejemplos:** AdS7 × S3 de la cuerda SO(16) × SO(16), g ∝ n^(−1/2), longitud √12 veces el radio de la esfera; D = 3 con flujo, o un mundo sujeto de 4 cerrado en un círculo.
- Queda un techo, D ≤ 4, con mundo plano, supersimetría hasta el condensado e intensidad sujeta. Sin supersimetría los lazos ganan por 10¹³ o más.
- Hacen falta dos fuerzas ocultas: M56 tiene una; M1, M61 y M62, ninguna en su punto.

## 551. Revisión del criterio de Astra para el sexto de vuelta (R13600, R13601)

Informe `core-review5.md`; programa repetido. El criterio es de Astra (R8397) y su registro llegará por `dev`. Revisión de otra línea, derivada antes de leer la prueba. Para un subgrupo finito de SU(3), de orden par, con red propia de rango seis: hay giro (1, 1, −2)/6 si y solo si el núcleo impar no fija ningún vector. Se sostiene. Cada hipótesis hace falta: órdenes 10, 7 y 6. Si 4 divide el orden, el corolario del balance falla ya en orden 8, con Z8-I. *No dice que nuestra materia necesite el giro.*

## 552. La flecha más débil (R13640 a R13645)

Informe `core-weakest.md`; sumas repetidas. 24 + 2 y 8 + 2 se deducen. 8 − 6 = 2 es una cuenta que usa el 6. El 4 está **seleccionado** por dos hechos independientes, la mano de la fuerza débil y el protón ligero, cada uno con sus condiciones; el color equilibrado es una ayuda y no un tercer hecho.

La supercuerda plana de D = 10, y sus círculos pequeños, son cerradas, débiles, uniformes y duran: ninguna causa hecha solo de esas palabras da 4. Z8-I: vacío derecho −1/2 + (1/8 + 2/8 + 3/8)/2 = −1/8 = −2/16, y D = 4 con mano sin 1/72 ni 1/144.

## 553. Los dos sextos no están obligados a ser uno (R13700 a R13712)

Informe `core-sameturn.md`; repetido. Con c = (centro del color, signo débil), 6c² = 7, impar; el giro (1, 1, −2)/6 resta 1 y cierra, y es el único de los nueve sin nada oculto. A niveles (k₃, k₂), 4k₃ + 3k₂ − 1 es par si k₂ es impar. Precio: el sector k lleva carga suelta k/6, y lo de carga entera no trae leptones ni Higgs. Con cargas enteras hace falta otra fase oculta. En M1 la operación del giro no es c. *Descartado como ley; propiedad de una clase.*

## 554. Direcciones contra ecuaciones (R13500 a R13511)

Informe `core-generic.md`; solo el ejemplo pequeño repetido. Un cero aguanta todo término pequeño si cada campo neutro permitido pesa o se lo come una fuerza. *Suficiente, no necesario.*

| punto | direcciones | ecuaciones | sin fijar | neutros sin masa |
|---|---:|---:|---:|---:|
| M1, 37 valores, P1 y P2 | 21 | 10 | 11 | 16 |
| M62 | 19 | 8 | 11 | 26 |
| M61, 40 valores | 24 | 5 | 19 | sin contar |

0 de 1636 casos y 0 de 6791 conjuntos de M1 cumplen la regla con todo lo demás. Con todos los neutros pares encendidos, 5 de 15 (M1) y 22 de 83 (M62) sí, desde siete u ocho campos; valores grandes, W de 0,04 a 12, y el orden siguiente mueve alguno de 4 a 57 veces. Ninguna simetría de orden 2 o 3, ordinaria o R, protege un solo par de Higgs, deja pesar las parejas de más y permite nueve masas.

## 555. Ni cuerdas enrolladas ni quinta dirección grande (R13680 a R13690)

Informe `core-leave.md`; repetido. Con el giro de un solo lado, las diferencias llenan toda la red (1 × 1 × 3 = 3): no se conserva ninguna vuelta. Antes del giro, en D = 10, sale materia de las dos manos, y crecer justo tres pide g² ≳ 2.

En M56, cada peldaño de la torre del par 289 + 297 da b' = −10 a SO(8) y +2 al color. F = 3t² |η(τ) η(3τ)|⁴ es máxima en el punto cerrado, −ln F = 2,067039. Con la parte s del dilatón sujeta a mano, la energía va como (s − 3) + 2(s − 2)|u|²: hacia dentro si s > 2. Contesta R13569 con esa condición; el punto de 28 valores sigue abierto (R13690).

## 556. Apagar uno de los diez campos de B en M1 (R13620 a R13629)

Informe `core-m1ten.md`; `check`, `half`, `table` y `fall` repetidos.

- 3, 48 y 59: sin D = 0. 35.1, 56, 115 y 118: otro producto queda solo.
- **131 apagado:** 32 valores, equilibrio hasta doce campos (3 de 3), primer empujón con catorce. Electrón sin masa hasta once valores; una d a 10³–10⁴ GeV.
- **123 apagado:** diez campos, nueve masas; dos razones de once campos sin calcular; fuerzas, 0,49 a 1,09.
- **60 apagado:** protegido a todo orden; los rangos de las masas bajan a 3, 2 y 1.
- Corrige la sección 547 y `core-m1ideal`: con 123 o 131 apagado, B es el único producto de su ecuación hasta diez campos, y se anula con 59 y 115 paralelos.

## 557. La hoja de P1 y P2 a ocho campos (R13660 a R13669)

Informe `core-m1sheet.md`; repetido solo `forces P1`.

| | P1 | P2 |
|---|---|---|
| parejas de más con masa | 18 de 18 | 18 de 18 |
| fuerzas, factor 3 | 0,09 a 0,36 | 0 a 0,04 |
| fuerzas, sin margen | 1,2 a 1,9 | 0,8 a 1,5 |
| suelo del protón, GeV | 8,3 a 8,7·10⁹ | 1,5 a 1,6·10¹⁰ |

La d más ligera, de 1 a 5·10¹² GeV, pone el suelo ella sola y estropea la fuerza débil; harían falta unos 10¹⁶. Es el resto de un bloque de dos por dos, y ningún producto de hasta tres valores con un campo nuevo llega a su casilla corta. *Conjetura, a mano:* sin mezcla de familias en las supercompañeras, 1,9 y 3,5·10⁸ GeV, cerca del techo. Orden de trabajo, provisional: M1, M56, M62, M61.

## Siguiente paso

**Lo primero (en marcha, sin conclusiones).** `core-onehiggs` (R13720 a R13739): de las trece cuerdas guardadas en que una simetría Z4 deja un solo Higgs ligero, ver cuál falla por menos que M1, y pasarle el recuento de direcciones y ecuaciones de la sección 554. En marcha también `core-small60` (R13740 a R13759): M1 con 60 pequeño en vez de apagado. **(M1, corta)** La pareja d ligera: ¿se puede encender 44.0? **(M1, corta)** El lazo de u u d e con sus familias (R13667): decide si M1 tiene sitio para el Higgs y el protón. **(M1, corta)** Las dos razones de once campos y el suelo del protón con 123 apagado. **(Ley, revisión externa)** R13640 a R13645 por otro modelo: ¿hay una quinta cosa que se pueda añadir a la supercuerda plana? **(Simetrías)** Órdenes 4, 8 y 9 del recuento de la sección 554.

Anteriores (30 de diciembre, decimoctava entrada): **Lo primero (en marcha, sin conclusiones).** `core-m1ten`: en M1, partiendo de P1 y P2, apagar uno de los diez campos de B y pasar antes el recuento de `core_pairtest.py fall` a cada conjunto; después, y no antes, fuerzas y protón. En marcha también `core-generic`, `core-held` y `core-review5`. **(Ley, revisión externa)** R13549 y R13526 por otro modelo: ¿qué queda si no se fija en seis el número de quarks? **(Ley, corta)** El magnetismo de las piezas rápidas en D = 5 (R13546), con su propia energía de campo. **(M1, corta)** Fuerzas y protón en P1 y P2 movidos a ocho campos. **(M62, solo si M1 cae)** Los arreglos sin 38, sin 52.1 o sin 112, que conservan el 23. **(M56, corta)** Las dos pruebas de ceros que no coinciden en sus Q Q Q L de seis valores (R13427). **(Segunda frase, corta)** ¿Se puede cambiar «a toda masa» (R13403) por una cota finita?

Anteriores (30 de diciembre, decimoséptima entrada): **Lo primero (en marcha, sin conclusiones).** `core-pairtest`: en M62 (seis campos) y en P1 y P2 de M1, para cada ecuación nueva con dos productos, calcular los dos coeficientes y ver si las ecuaciones anteriores permiten la razón −1; después, y no antes, medir fuerzas. `core-proton`: el suelo del protón de M1, M62 y M56 con la misma longitud de productos, y la tabla de Higgs y protón de M56. `core-m1ideal`: ¿es exacto el vacío de M1 (R13289)? **(Ley, revisión externa)** R13462 con espín y muchas piezas: con a = 1/25 en D = 5, ¿se ata un montón neutro de N piezas ligeras para algún N? **(Ley, corta)** ¿Se puede cambiar «a toda masa» (R13403) por una cota finita, calculando la fracción suelta más ligera de las cuerdas guardadas de nivel 1? **(M62, corta)** Si `four.py` de `core_m61vac_build` calcula el producto de seis campos con cuatro girados que le falta. **(M61, libre)** Los otros conjuntos de campos, con la prueba de signos primero. **(Clase de M1, solo si se quiere defender)** Una muestra del caso 17 sin mirar las parejas (R13388).

Anteriores (30 de diciembre, decimosexta entrada): **Lo primero (en marcha, sin conclusiones).** `core-m61vac`: resolver el punto guardado de M61 con las 36 ecuaciones de cinco y seis campos. Si aguanta y los octetos no se mueven más de un factor 3, M61 pasa a cuerda de referencia; si no, los otros conjuntos de la paridad 4. `core-m1ideal`: ¿es G una mezcla de las ecuaciones antiguas de M1 a todo orden (R13289)? Entonces el vacío es exacto. `core-swap`, cerrado, por integrar (R13380 a R13389): el intercambio de dos copias es una razón parcial, no la causa. **(Ley)** Al menos dos plazas vuelven a ella. **(M62, corta)** El cociente de los dos coeficientes de seis campos de la sección 535, comparando integrandos. **(M1, corta)** P2 con 124.0 a ocho campos, y el suelo del protón de M1 con productos de cinco valores o más, como en M61. **(M56, corta)** Su tabla de Higgs y protón, el fallo de las fuerzas sin los dos productos nulos (R12844) y los medios pasos de su torre (R12607, R12608).

Anteriores (30 de diciembre, decimoquinta entrada): **Lo primero (en marcha, sin conclusiones).** `core-m1vac`: los tres coeficientes de la ecuación de 87.1 en M1 (87.1 · 10.1 · 28 · 48 · 80 · 118; 87.1 · 48 · 69 · 80 · 101 · 118; 87.1 · 28 · 48 · 48 · 101 · 115 · 118), y luego F con ocho campos dejando valores pequeños a los demás campos pares. Si el punto no tiene arreglo, M56 vuelve a la par o delante. `core-lists`: ¿hay en las listas guardadas una cuerda que junte mejor las fuerzas? `core-weakall`: ¿se puede deducir «poco a toda distancia» de algo observado, o partirla? Sostiene la prueba de la gravedad, los peldaños y el tope de tamaño. **(M1, después)** Rehacer mezclas y cocientes en el punto de 38 valores con el Higgs 51 fijado desde el principio, y las fuerzas y el protón allí. **(M56, para comparar en justicia)** Juntar sus ecuaciones F como en la sección 527 y buscarle punto con la misma vara. **(M56, corta)** El fallo de las fuerzas sin los dos productos nulos (R12844) y los medios pasos de su torre (R12607, R12608). **(M1, corta)** El signo relativo de los dos productos del octeto (R12886). **(Ley, revisión externa)** R13141 y R13180 por otro modelo.

Anteriores (30 de diciembre, decimocuarta entrada): **Lo primero (en marcha, sin conclusiones).** `core-review1`: rehacer con código propio las 10 ecuaciones F y el rango 22 de las direcciones ocultas del punto de 37 valores de M1. Si lo confirma, M1 pasa a candidata y a cuerda de trabajo, con M56 segunda. `core-m1law`: ¿se cuenta la ley igual con M1 que con M56? `core-lists`: ¿hay en las listas guardadas una cuerda mejor que M1, filtrando primero por las fuerzas? **(M1, después)** Resolver F en ese punto con los términos de cinco a ocho campos, moviéndose por las 16 direcciones libres, y mirar si el octeto y el triplete bajan hasta unos 10¹⁵ GeV. **(Ley, revisión externa)** Que otro modelo ataque solo H3 y H4 de la sección 521. La frase no se toca sin contraejemplo. **(M56, corta)** Rehacer el fallo de las fuerzas sin los dos productos nulos (R12844), y contar los medios pasos de su torre (R12607, R12608). **(M1, corta)** El signo relativo de los dos productos del octeto (R12886).

Anteriores (30 de diciembre, decimotercera entrada): **Lo primero (en marcha, sin conclusiones).** Cuál es la cuerda de trabajo. `core-fair1`: M1 con las reglas de M56, Higgs a mano; que mire también los dos equilibrios de R7824 y R7833. Con eso se decide entre M56 y M1. **(M1, corta)** Pasar `core_octet.py covered` por los 82 términos de R12822 sin cero encontrado y los 164 no cubiertos. **(M56, corta)** Los medios pasos de la torre de su trío (R12607, R12608), como en M1 (R12925). **(M56, corta)** El error de las fuerzas sin los dos productos nulos de R12844. **(M60, corta)** ¿Son cero los productos de 17 a 20 valores que darían masa a E y G′? **(Cerrado)** R12611: M1 también se abre. **(Ley, revisión externa)** R12780 y R12801 primero; abrir el original de Schellekens y Warner. **(Regla)** Fuerzas: masas del punto con un margen de 10, nunca libres; decir siempre hasta cuántos valores se ha mirado. La frase corta de la ley lleva siempre «cerrada» y las dos observaciones.

Anteriores (30 de diciembre, duodécima entrada): **Lo primero (en marcha, sin conclusiones).** Qué cuerda es la de trabajo: `core-forces56` y `core-forces1`, la misma prueba de las tres fuerzas para M56 y M1 con las masas de su propio punto y un suelo de la estimación dividida por 10; y `core-baryon60`, ¿pueden encenderse E y G′ en M60 con D = F = 0 y quedar 15 fuerzas? Al cerrarse, una tabla con las mismas filas para M1, M56 y M60, y corregir R11804, R12086, R12133 y R12272, que usaron masas libres. **(Ley, revisión externa)** R12780 y R12801 primero: comparten «un solo campo que compensa»; abrir el original de Schellekens y Warner. **(Ley, solo para quitar «cerrada»)** ¿Existe una cuerda abierta de D = 8, sin taquiones, con n_Q ≠ 0 y N₃ = 0? No es prioritario. **(Cerrado)** «Tres partes, tres planos» y el 3 del color. **(M56, corta)** Al encogerse el punto con D = F = 0, ¿se apaga el par antes de que las masas bajen 8 veces? **(M60, corta)** El coeficiente de ocho valores que une Ψ con los B libres en Azc. **(M1, corta)** Las mitades izquierdas de 186, 187 y 189 (R12611). **(Regla)** Generadores: rango entero o salto entre tamaños. Fuerzas: masas del punto con un suelo. La frase corta de la ley lleva siempre «cerrada» y las dos observaciones.

Anteriores (30 de diciembre, undécima entrada): **Lo primero (en marcha, `core-zero`, sin conclusiones).** ¿Es «3 partes pedidas, 3 planos que giran» propio de D = 4 o vale en toda dimensión? Tabla a mano para D = 10, 8, 6 y 4; si vale en todas, no elige el 4. Después, qué conserva de la ley un tercio de vuelta igual en los dos lados. **(En marcha, sin conclusiones)** `core-baryon60`: el número bariónico de M60. **(Cerrado cuerda por cuerda)** «Que dura»: se reabre con una cuerda de tres tamaños independientes y nuestras fuerzas enteras. **(En marcha, sin conclusiones)** `core-forces56`: ¿algún juego de M56 con error 0,5 en las tres fuerzas cuando ninguna masa baja de su valor dividido por 10? Si no, M56 cae por las fuerzas; la misma cuenta en M60. **(M56, corta)** Al encogerse el punto con D = F = 0, ¿se apaga el par antes de que las masas bajen 8 veces? **(M60, corta)** ¿Existe Azc con E y G′ encendidos a unos 10¹⁰ GeV, D = F = 0 hasta cuatro campos, y quedan 15 fuerzas? **(M60, corta)** El coeficiente de ocho valores que une Ψ con los B libres en Azc. **(M1, corta)** Las mitades izquierdas de 186, 187 y 189 (R12611). **(Regla)** Generadores: rango entero o salto entre tamaños, nunca un corte fijo. Fuerzas: las masas del punto con un suelo. No usar «solo el dilatón» como apoyo. **(Revisión externa)** R12681 y R12706 primero; R12563, R12663 y R12407.

Anteriores (30 de diciembre, décima entrada): **(En marcha, sin conclusiones)** `core-forces56`: ¿hay algún juego de M56 con error 0,5 en las tres fuerzas cuando ninguna masa baja de su valor dividido por 10? Si no, M56 cae por las fuerzas; la misma cuenta en M60. **(En marcha, sin conclusiones)** `core-point51`: los dos coeficientes de seis campos, 1 · 25 · 44 · 229 · 231 · 232 y 5 · 27 · 40 · 231 · 235 · 237, que deciden si el punto P de M51 está cerrado, y el arreglo de `origin6_other_models.m1` con su prueba. **(M1, corta)** ¿Son corrientes de orden 3 los productos de las mitades izquierdas de 186, 187 y 189? Decide R12611. **(M60, corta)** El coeficiente del término de ocho valores que une Ψ (copia 0) con los campos B libres en Azc: si es cero, M60 pierde ese punto por los neutrinos. **(M56, corta, condicional)** La regla de R12500 en las 15 direcciones libres. **(M60, corta)** Las pendientes r de color, débil e hipercarga en el D = 6 de su trío: con alguna negativa, el techo tiene un agujero. **(Regla)** Toda prueba de fuerzas usa las masas del punto con un suelo; nunca masas libres. No escribir «seis pequeñas» como deducido ni «campos internos libres» como hipótesis del 4. **(Revisión externa)** R12407 y R12485 primero; R12520, R12466 y R12505.

Anteriores (30 de diciembre, novena entrada): **(En marcha, sin conclusiones)** `core-check70`: revisar el punto de 28 valores de M56 y ver si charm/top está obligado o queda libre. **(M56, corta)** Los nueve acoplos de tres campos entre girados del par 289 y 297, por ejemplo 110 · 186 · 289: deciden si la supersimetría rota lo devuelve a su sitio o lo suelta. Antes de eso no buscar términos de nueve campos. **(En marcha, sin conclusiones)** `core-neutral`: los neutrinos de M56, M60 y M1 con el mismo examen. **(M60)** El trío S′ · S · V con seis campos o más en A y en Azc. **(Libre, corta)** La cuenta clase por clase de `core-close` en M1, que ya tiene dos direcciones conocidas con campos con carga (R9004). **(Regla)** «Seis direcciones pequeñas» no se vuelve a escribir como deducido. Los ajustes de masas siguen aparcados. **(Revisión externa)** R12365 y R12369 primero; R12088, R12381, R12389, R12423 y R12260.

Anteriores (30 de diciembre, octava entrada): **Lo primero (en marcha, `core-point56`, sin conclusiones).** Un punto de M56 con todo a la vez. **(M56, libre)** En el punto de 27 valores, ¿algún conjunto de carga cero con campos girados, y con 2, 3, 4, 26, 27, 28 y 46, mueve el plano de 1/3 sin tocar nuestras fuerzas? **(En marcha, sin conclusiones)** `core-charm60`, F = 0 a seis campos y el charm de M60. **(Libre, corta, puede fallar)** En M56, las hipercargas con fotón sin masa y 1 ≤ k_Y < 8/3 sin exigir tres familias: ¿alguna deja medias cargas con mano? **(M60, libre, después de los seis campos)** ¿Hay solución con H y φ en una sola copia sin pedirlo? **(Regla)** No abrir más búsquedas de una razón para el tercio ni para E₆ sin una idea nueva. **(Revisión externa)** R12222 primero; R12282, R12283, R12300, R12302 y R12327.

Anteriores (30 de diciembre, séptima entrada): **Lo primero (en marcha, `core-point56`, sin conclusiones).** Un punto de M56 con todo a la vez: primero, los coeficientes de las 8 ecuaciones F de cuatro campos del juego de 27 valores, resueltas con D = 0 del grupo oculto entero; después, un valor que note el cuarto color, el charm con coeficiente distinto de cero y las parejas de carga ±1/2 con masa. **(En marcha, sin conclusiones)** `core-charm60`, F = 0 a seis campos en el punto A de M60 y el coeficiente del charm; `core-family`, si la lista cerrada y las anomalías obligan a familias enteras. **(Corta)** ¿Sale siempre 1/2 con k_Y = 5/3 y el giro 2 × 3, o lo ha escogido la búsqueda? **(En M56, una sola comprobación)** Con los 27 valores encendidos, ¿algún conjunto plano de las clases giradas mezcla el plano de 1/3 (campos 4, 25 y 27) y deja enteras nuestras fuerzas? Prueba de R8501: un vector entero de longitud cero en las clases de índice 1. **(θ)** En M45, ¿hay D = 0 con Z₄R y los tercios enteros a la vez? Giraría W en 1/6. Si no, CP exacta rota solo por los valores. **(Regla)** No abrir más búsquedas de una razón para el giro de un tercio sin una idea nueva. **(Revisión externa)** R12222 primero; R12121, R12146, R12182, R12201 y R12209.

Anteriores (30 de diciembre, sexta entrada): **Lo primero (en marcha, `core-point56`, sin conclusiones).** Un punto de M56 con todo a la vez, y ahora con una condición más clara: tiene que encender un valor que note el cuarto color, como 267 · 295 · 308, o strange = muon (R12111). Lo demás, igual: D = 0, ninguna F con un término solo hasta seis campos, parejas de carga ±1/2 con masa, m_S ≈ 10⁸ GeV, un término de charm con coeficiente calculado y distinto de cero. **(En marcha, sin conclusiones)** `core-third`: si una cuerda con el tercio solo puede ser nuestro mundo pese a (m, m, 0). **(Regla)** A toda cuerda nueva, antes de mirar masas: R12113 (segundos) y D y F a cuatro campos con el grupo oculto entero (R12146). **(Ahora con más motivo)** Los coeficientes de las 8 ecuaciones F de cuatro campos del juego de 27 de M56. **(Si se vuelve a M59)** Una protección del protón distinta de la paridad bariónica, de orden 4 o más. **(Revisión externa)** R12031, R12053, R12146, R11820, R11821 y R11824. **(Baja prioridad)** Las 81 cuerdas de la versión A.

Anteriores (30 de diciembre, quinta entrada): **Lo primero (en marcha, `core-point56`, sin conclusiones).** Un punto de M56 con todo a la vez: D = 0; ninguna F con un término solo hasta seis campos; las parejas de carga ±1/2 con masa, contando productos de 7 y 8 valores; m_S ≈ 10⁸ GeV con 1/α de 17 a 18; un término de charm con coeficiente calculado y distinto de cero; y un producto que separe muon de strange, como 267 · 295 · 308 con uno de los cuatro que cancelan la F del 25. Una sola pregunta al programa entero. Antes, la regla que hace cero tres campos de orden 3 con tres del plano girado 1/3. Si no hay punto, las mismas preguntas a la hija 110. **(En marcha, sin conclusiones)** `core-second2`, qué se pierde si la operación 2 × 3 de la versión B se queda en su parte de orden 3; `core-filter70`, las 70 cuerdas de n = 1 con un solo up pesado. **(Después)** Los coeficientes de las 8 ecuaciones F de cuatro campos del juego de 27. **(Revisión externa)** R12031, R11820, R11821 y R11824. **(Baja prioridad)** Las 81 cuerdas de la versión A.

Anteriores (30 de diciembre, cuarta entrada): **Lo primero (en marcha, `core-m56`, sin conclusiones).** En M56, un solo conjunto con D = 0 y F = 0, masas reales, fuerzas y protón a la vez. Con dos cambios de la sección 474: m_S = gravitino del SO(8), de 10⁷ a 4·10⁸ GeV, en lugar de 10⁹ a 10¹⁰; y quitar o completar los conjuntos 2, 3, 7, 8, 9 y 11. Si ninguna de las 192 paridades aguanta, M56 cae y se prueba la hija 110. **(En marcha, sin conclusiones)** `core-charm56`, M56 con el neutro 25 encendido: coeficiente de Q u H 25, D = 0 y F = 0; `core-filter70`, las 70 cuerdas de n = 1 con un solo up pesado. **(Después, corta)** En los conjuntos que aguanten: a qué orden ganan masa las 28 componentes de carga 1/2 sin carga oculta, y qué temperatura máxima del universo primitivo admiten. **(Dilatón, a mano)** En los conjuntos 5, 6 o 10, con W = 0 a todo orden: ¿cambian con x los valores que pide D = 0 lo bastante para que la masa de los octetes frene la caída? R7006 sugiere que no. **(Revisión externa)** R11820, R11821 y R11824, pedida a Astra. **(Baja prioridad)** Los sitios x, y, z en las 81 cuerdas de la versión A.

Anteriores (30 de diciembre, tercera entrada): **Lo primero (en marcha, `core-m56`, sin conclusiones).** En M56, un solo conjunto con D = 0 y F = 0 hasta cuatro campos y masas reales, con las fuerzas y el protón a la vez; si ninguna de las 192 paridades baja de 0,5 a 10¹⁰ GeV, M56 cae y se prueba la hija 110. **(En marcha, sin conclusiones)** `core-check56`, el espectro de M56 con otro programa; `core-filter70`, las 70 cuerdas de n = 1 con un solo up pesado por las pruebas de M56, M58 incluida. **(Revisión externa)** R11820, R11821 y R11824, pedida a Astra. **(Versión A, solo si se vuelve a ella)** La energía a un lazo de M57 a lo largo de sus campos gratis sin girar: si el triplete de color sigue negativo en el mínimo, M57 cae; hacen falta dos masas² negativas (R11869). **(Libre, solo cargas)** Contar los sitios x, y, z en las 81 cuerdas de `core-diag` con dos o tres débiles juntas: ¿sale siempre el mismo cuello de botella? **(Libre)** El sitio SU(4) × SU(2) de tres líneas (R11712), y las lecturas (1, 2) y (1, 3) de `core-diag`.

Anteriores (30 de diciembre, segunda entrada): **Lo primero (en marcha, `core-m56`, sin conclusiones).** En M56, un solo conjunto con D = 0 y F = 0 hasta cuatro campos y masas reales, con las fuerzas y el protón a la vez. Parada rápida: si ninguna de las 192 paridades baja de 0,5 a 10¹⁰ GeV, M56 cae y se prueba la hija 110. **(La ley, libre, a mano)** Dentro de D = 4, si algo del giro que no dependa de las líneas distingue el orden 3 del 4: comparar el número neto de copias por clase de puntos fijos de (1, 1, 1)/3 y (1, 1, 2)/4 en las mismas condiciones. **(Criba de fuerzas de más, libre)** Las lecturas (1, 2) y (1, 3) de `core-diag`, 67 y 14 cuerdas. **(En marcha, sin conclusiones)** `core-triple`, tres líneas en las hijas de M50; `core-direct`, nada girado bajo cero en las redes con h ≥ 7.

Anteriores (30 de diciembre, primera entrada): **Lo primero (en marcha, `core-triple`, sin conclusiones).** Tres líneas de M50, el único caso de la versión A sin mirar: ¿por qué sobrevive siempre una fuerza de más? Si el motivo vale para cualquier número de líneas, la versión A sola no basta; si no, lista exacta con `left_over` como criba. **Primera criba de toda cuerda:** ¿hay un escalar neutro sin masa que rompa cada U(1) no anómalo de más? Falta pasarla a M54 y M55. **(En marcha, `core-direct`)** Desplazamientos con nada girado bajo cero en las redes con h ≥ 7, solo a la derecha. **(En marcha, `core-m55`)** El signo de la masa² a un lazo del campo que une las dos débiles de M55: negativo, candidata; positivo, se aparta. **(Ley, a mano)** Una causa para el 2 × 3 en la versión B, o para Cero en la A; la versión B no distingue el 6 del 7, el 8 y el 12. **(M52, libre)** La masa a un lazo de sus campos de los puntos fijos con carga abeliana, y otra comprobación del signo bosónico. **(Orden 9, libre, corta)** Su única línea de orden 3.

Anteriores (29 de diciembre, decimoctava entrada): **Lo primero (en marcha, `core-hyper`, sin conclusiones).** Las 404 clases de dos líneas de M50 con color y fuerza débil separados: leer k_Y = 5/3 admitiendo cargas fraccionarias que una fuerza oculta encierre. **(Libre, a mano, corta)** Por qué en las 41 líneas de M52 con tres familias y fuerzas separadas alguna clase de g baja de cero: si las familias necesitan ese hueco, Cero debe salir de la ley. **(Si `core-hyper` da que no)** Escribir la cadena para cuerdas con supersimetría, donde el dato es materia distinta de antimateria (R10729), y ver qué ocupa el sitio de Cero. **(En marcha, sin conclusiones)** `core-min`, si la energía elige el techo; `core-sixth`, qué es el 1/6 de M52. **(M52, libre)** La masa a un lazo de sus campos sin girar. **(Orden 9, libre, corta)** Su única línea de orden 3. **(Orden 4, libre)** Otro programa para el contraejemplo de la red E₇² × SO(8)².

Anteriores (29 de diciembre, decimoséptima entrada): **Lo primero (M52, libre).** La masa a un lazo de sus campos sin girar y sin masa: si su punto simétrico es un mínimo o una silla. Es la única cuerda del techo con tres familias y sin taquiones cerca. **(La causa del cero en el tercer paso, libre, en papel)** Descartadas la energía, las menos fuerzas y la estabilidad (R11430, R11393, R11472). **(La ley en un solo enunciado; `core-chain`, y `core-min`, en marcha, sin conclusiones)** **(Un techo con hipercarga; `core-m52`, en marcha, sin conclusiones)** Las líneas de orden 3 de M52 con nada bajo cero, y su k_Y. **(Orden 9, libre, corta)** Su única línea de orden 3: si sale tres, la frase de la sección 442 cae. **(Orden 4, libre)** Otro programa para el contraejemplo, desde la red E₇² × SO(8)². **(M30, libre)** Qué suma por líneas da el tres en su clase, donde no viene de un multiplete.

Anteriores (29 de diciembre, decimosexta entrada): **Lo primero (la cuerda de orden 9; `core-nine`, en marcha, sin conclusiones).** Contar sus familias, con el giro (10, 2, 4)/9 y SU(3)³ × SU(2) en cada E₈. Si da tres, compite con M50 usando solo el primo 3 y el 2 pierde su sitio en el tercer paso. **(La tensión, libre, en papel)** Una razón física para que un punto fijo no pese, o para que nada girado empiece bajo cero a la izquierda. Falta el signo de la masa a un lazo del campo que hincha el punto fijo en una de las 186. **(Orden 4 y tres familias; `core-four`, en marcha, sin conclusiones)** **(Las cuatro líneas como filtro, libre, corta)** En las cuerdas guardadas con tres familias, quedarse con las que tengan un solo Q en una línea con u y H_u, y el d y el H_d pesados en esa misma línea. **(M51, libre, corta)** Un punto con F = 0 hasta seis campos donde el doblete 318 siga ligero; si no, se cierra. **(h, libre)** Pedir desde el principio quarks en la clase de g y una paridad de materia.

Anteriores (29 de diciembre, decimoquinta entrada): **Lo primero (la regla del cuanto con tres familias; `core-441`, en marcha, sin conclusiones).** En las 441 cuerdas guardadas: ¿en cuáles está **toda** la materia neta un solo cuanto por encima del suelo de su clase, y alguna tiene tres familias? Si la hay, sustituye a M51 como laboratorio de la ley. **(M51; `core-m51`, en marcha, sin conclusiones)** Con los valores 229 y 52 a cero, si F = 0 sobrevive a los términos de cuatro campos y qué parejas siguen ligeras. **(M50; `core-m50`, en marcha, sin conclusiones)** Romper SU(6)² con las tres familias; después, su energía a un lazo. **(Orden 4 y tres familias, libre)** En A₃ + A₃ y D₄ + 2A₁, con un solo giro de orden 4 a la derecha y sin desplazamientos extra, si caben exactamente tres familias del Modelo Estándar: un «no» general apoyaría el 3. **(El principio, libre, en papel)** Qué exigiría que un solo cuanto pague el vacío y que solo haya vibraciones libres.

Anteriores (29 de diciembre, decimocuarta entrada): **Lo primero (los dos grupos y el espacio; `core-match`, en marcha, sin conclusiones).** ¿Qué obliga a que las torres de paso 1 que sobran, 8 − 3 − 3 = 2, sean las direcciones del espacio? Si nada, el 2 del tercer paso es una coincidencia. **(M50; `core-m50`, en marcha, sin conclusiones)** ¿Puede una línea de Wilson de orden 3 romper SU(6)² hasta el color y la fuerza débil sin bajar de cero ningún sector izquierdo y con las tres familias? Después, su energía a un lazo. **(Una cuerda con todo; `core-level2`, en marcha, sin conclusiones)** Tres familias, k_Y/k₂ = 5/3, campos que unan las copias y masa up a primer orden. **(2 × 3 frente a 3, libre)** Un hecho observado que separe M20 de M30 y M48; empezar por charm distinto de top (R9446). **(Regla de fuerzas, libre, en papel)** Una versión de R11055 que distinga las direcciones de espacio de las de carga.

Anteriores (29 de diciembre, decimotercera entrada): **Lo primero (qué exige «energía negativa total 1»; `core-one`, en marcha, sin conclusiones).** Un principio que lo pida, o el caso que lo tumbe. **(El elemento de la cuerda, libre)** Cambiar exp(2πiY) por el elemento izquierdo de M20 y buscar una cuerda de D = 6 sin taquiones: si no la hay, la segunda ruta deja de depender de ese elemento. **(Una cuerda con todo; `core-level2`, en marcha, sin conclusiones)** Entre las 441: cargas enteras, k_Y/k₂ = 5/3, tres familias, campos que unan las copias y masa up a primer orden. **(Comprobación; `core-check`, en marcha, sin conclusiones)** Cinco enunciados de la ley, con un tercer programa. **(h, libre)** Partir del pegado de E₆³ × A₂² con su S₃ (Astra, R2457) y poner g, sin suponer h. **(Masas, libre, corta)** En la cuerda de 692 campos, si un término con campos sueltos une la pareja de Q del sector 0 con una de tripletes del sector 2. **(Mitades, libre)** Si algo obliga a que las tres familias caigan en una sola mitad.

Anteriores (29 de diciembre, duodécima entrada): **Lo primero (la partición; `core-split`, en marcha, sin conclusiones).** En las cuerdas de D = 4 con el giro (1/6, 1/6, 1/3) y con (1/3, 1/3, 1/3), qué observable distingue 1/72 + 1/144 del 1/48 sin partir. Si ninguno, la ley termina en el paso 4. **(Familias; `core-families`, en marcha, sin conclusiones)** Tres como 2 + 1 con cargas enteras en E₈ × E₈ × E₆. **(Sin supersimetría, libre)** Con cargas distintas a igual mano, ¿puede un Higgs del sector sin girar dar masa directa a tres familias de sectores girados? Si la suma de potencias lo impide, el paso 5 tendría un hecho físico detrás. **(Los dos lados, libre, en papel)** Qué tipos de red de D = 4 de R7911 admiten en un mismo elemento un bloque interno y un trío intercambiado; después, un solo espectro. **(Tamaños, libre)** Una causa común para «dos transversales» y «dos hojas llenan cuatro». **(Hijas de M43, laboratorio, libre)** La parte de raíces de D = 0 con `root_d_term.py`.

Anteriores (29 de diciembre, undécima entrada): **Lo primero (familias; `core-families`, en marcha, sin conclusiones).** Conservar el elemento de R10764 y romper el intercambio de los dos bloques E₈, que es lo que da cero familias netas: buscar tres como 2 + 1, con cargas enteras. Punto de partida posible: los pares de elementos distintos, uno por bloque, que Astra lista en R2453 (en su rama; consistencia sin comprobar). **(Gravedad y tercer paso; `core-complete`, en marcha, sin conclusiones)** Qué completa las clases W, A y Ā sin perder el vector ni el gravitón. **(Los dos lados a la vez; `core-both`, en marcha, sin conclusiones)** **(Hijas de M43, laboratorio, libre)** Antes que nada, la parte de raíces de D = 0 con `root_d_term.py`.

Anteriores (29 de diciembre, décima entrada): **Lo primero (`m43-proton`, en marcha, sin conclusiones).** En el conjunto de M43 que salga: valores menos rango de cargas (`first_value.py`). Si da 0 o 1, T_em/T₃ con sus masas frente a 8/3; si da más, un subconjunto con D = 0 y 0 o 1 escalas libres antes de resolver nada. **(Z4R; `z4r-mothers`, en marcha, sin conclusiones)** Madres 2, 3 y 4, con un filtro previo: SU(3) o SU(5) oculto con la materia compensada carga a carga. **(k_Y bajo con una sola familia pesada; `one-heavy-lowky`, en marcha, sin conclusiones)**. **(M42, libre, corta)** ¿Hay un anti-u impar que se lleve uno de los dos up iguales con un valor, como el 373 en la hija de M31 (R10465)?

Anteriores (29 de diciembre, novena entrada): **Lo primero (k_Y bajo con una sola familia pesada; `one-heavy-lowky`, en cola).** Sobre las 449 hipercargas guardadas de N(A₄⁶) − A₂ y después las otras colocaciones de color y SU(5): (1) sector de cada copia de Q y u, y fuera las que tengan dos en el mismo con un solo H_u (R10549); (2) contar los términos de menor orden del top con `equal_families` de `low_ky2_masses.py`; (3) solo entonces D = 0, (L H_u)² permitido y fuerzas con gauginos a 3 TeV. **(M42, libre, corta)** ¿Permite D = 0 los valores un poco mayores que bajan sus neutrinos a 1 eV? **(`colour-24`, `z4r-shift` y `guarded-build`, en marcha, sin conclusiones)** **(Simetría residual, de Astra)** El carácter de orden 6 entero en los pesos de una cuerda con dos parejas Q.

Anteriores (29 de diciembre, octava entrada): **Lo primero (M33; `m33-base`, en marcha, sin conclusiones).** La prueba de R10426 (`m34_colour.py`) en M33: ¿obligan D = 0 y F cúbica a que pese una pareja con color (las tres d o las dos de Y = 1/6)? Si sí, repetir sus fuerzas con esa pareja pesada. **(Las 24; `colour-24`, en marcha, sin conclusiones)** La misma cuenta en M36, M37 y las demás. **(B + L; `b-plus-l`, en marcha, sin conclusiones)** Qué cargas dan la relación de la sección 391, con el límite de R10430, y en qué cuerdas la anomalía la compensa materia con color. **(Las cinco de R10244; `z4r-shift`, en cola)** Un desplazamiento más de orden 3 y el mismo examen, pidiendo un par de dobletes de clase 0. **(M37, libre, minutos)** Órdenes y masas con una misma paridad. **(M36, libre)** Orden de la mezcla de Q 253/254 con 87. **(M32, libre, solo si alguien vuelve a ella)** Puntos con ΣX p = −A/12.

Anteriores (29 de diciembre, séptima entrada): **Lo primero (M33; `m33-base`, en marcha, sin conclusiones).** Dos cuentas sin resolver el vacío: (1) ¿hay un subconjunto de campos con D = 0 que deje fuera QQd̄ o QLd y mantenga con masa las tres parejas d y las dos de color con Y = 1/6? (2) ¿Puede quedar entero su SU(4), con otra de las 64 paridades o menos campos? Si las dos fallan, M34. **(`forces-filter`, en marcha, sin conclusiones)** Los dos filtros a las listas de `sixth-shifts`, M30 y M31. **(`z4r-build`, en marcha, sin conclusiones)** **(N(A₅⁴D₄), libre)** Color y A₂ quitado en otros sitios: SU(3) × SU(5) con k_Y < 2,1, lo que le falta a M35. **(N(E₆⁴), libre)** Repetir los 949 desplazamientos cortados con `sixth_lattices_charge.h`. **(R8260, libre, corta)** Qué hipótesis deja de valer con k_Y = 3 (R10204).

Anteriores (29 de diciembre, sexta entrada): **Lo primero (`sixth-shifts`, `sixth-lattices` y `z4r-build`, en marcha, sin conclusiones).** En cada lista, por este orden y en segundos por cuerda: factores ocultos con su nivel, C y T; el filtro de la sección 385; con `hidden_scale_groups.string`, si toda la materia del grupo mayor puede pesar con D = 0 y los dos grupos enteros; después W → −W y rango uno. Fuerzas (`hidden_scale_window.py`, con el C₁ de la cuerda) solo para lo que pase. **(M30 con E₆ → SU(3)³, libre)** ¿A qué orden aparece el primer término de W hecho solo de vevs? Hacen falta de 9 a 12. **(Si vuelve el giro 1/3, libre)** La 27, clase de 48 campos, con `charges_first_sizes.py`. **(16379E18B17C, carácter 1, libre)** ¿Hay una parte de sus 40 campos con cuenta cero o positiva? **(Nivel 3, libre)** Doblete y triplete del Higgs en sectores distintos y μ prohibida (R10082). **(c 5, libre)** Un origen para la masa de los estados de carga ±½. **(M26, libre)** Los cocientes N8/S1 en G2F6, G4F4 y H1H7.

Anteriores (29 de diciembre, quinta entrada): **Lo primero (M30; `sixth-shifts`, en marcha).** Sobre M30 y M31, los desplazamientos de orden 2 y 3 que conmutan con el giro; en cada uno, tres familias, rango uno, parejas e y d, y orden de u u d e, QQQL, udd, QdL y μ; fuerzas solo para lo que pase. **(M30, libre, segundos)** `powers()` de `light_masses_classes.py` sobre sus clases. **(Simetría; `z4r-build`, en marcha)** Giros izquierdos que casen con el punto A₂³ de la derecha a ángulos (1/6, 1/6, −1/3). **(A₂³ guardadas; `charges-first`, en marcha)** Sin conclusiones. **(16379E18B17C, carácter 1, libre)** ¿Hay una parte de sus 40 campos con cuenta cero o positiva? Programa entero de `m14_vacuum_search.py`. **(Nivel 3, libre)** Doblete y triplete del Higgs en sectores distintos y μ prohibida (R10082). **(c 5, libre)** Un origen para la masa de los estados de carga ±½. **(M26, libre)** Los cocientes N8/S1 en G2F6, G4F4 y H1H7.

Anteriores (29 de diciembre, cuarta entrada):  **Lo primero (M14; `m14-vacuum`, en marcha).** Las dos pruebas por clases de la sección 376 en su conjunto de 21 vevs y en las clases R 61 y 69 de R8261; en estas, además, U(1) de más con D = 0 y parejas sin masa a ningún orden, antes de F = 0. `m1_joint_classes.py` lee hoy los ficheros de etiquetas de `generic_count_labels.py`: hay que generarlos para M14. **(Todas las A₂³ guardadas; `charges-first`, en marcha)** La misma criba por cargas antes de cualquier vacío. **(Con supersimetría; `sixth-susy`, en marcha)** Sin conclusiones. **(Nivel 3, libre)** Una cuerda con doblete y triplete del Higgs en sectores distintos y μ prohibida (R10082). **(c 5, libre)** Un origen para la masa de los estados de carga ±½. **(M26, libre)** Los cocientes N8/S1 en G2F6, G4F4 y H1H7.

Anteriores (29 de diciembre, tercera entrada): **Lo primero (M14, sección 372).** Clases R 61 y 69 de R8261, con `top_recheck_vacua.Set` y sus campos invariantes, en este orden: (1) cuántos U(1) quedan con D = 0; (2) con el programa lineal, qué parejas no pesan a ningún orden; (3) solo si salen cero y ninguna, contar ecuaciones F contra direcciones planas. **(Clase de nivel 3, sección 374; `su5su2-b`, en marcha)** 55 (0, 36) y 56 (48, 60): una clase con top y sin familias 5̄ de sobra. **(Con supersimetría; `sixth-susy`, en marcha)** y **(sin ella; `nosusy-flipped`, en marcha)**, sin conclusiones. **(c 5, libre)** Un origen para la masa de los estados de carga ±½. **(M26, libre)** Los cocientes N8/S1 en G2F6, G4F4 y H1H7.

Anteriores (29 de diciembre, segunda entrada): **Lo primero (sin supersimetría, sección 369; `m27-higgs`, en marcha).** En M27, seguir la pareja de Higgs de potencia 3 fuera del origen: energía a un lazo y masas de los 21 escalares con color y los 28 cargados sobre esa dirección. Decide si el color y la carga aguantan y a qué escala. **(Clase de nivel 3, sección 370)** Los dos espectros SU(5) × SU(2) con un solo 24, desplazamientos 219 y 221 con torsión (24, 12): antes de buscar vacío, top cúbico con la regla exacta, restos del 24 por encima del 1 % de M_s, y dobletes y tripletes con F = 0. **(Con supersimetría, sección 371; `sixth-susy`, en marcha)** Tres familias netas de Q con alguna pareja Q espejo, k_Y ≤ 11/3 y las d sin acoplo a u e. **(M26, libre)** Los cocientes N8/S1 en G2F6, G4F4 y H1H7. **(En marcha, sin conclusiones)** `relations-17`.

Anteriores (29 de diciembre, primera entrada):  **Lo primero (viabilidad conjunta, secciones 365 y 366; `flavor-forces`, en marcha).** En M25, c 28, c 5 (A₁), a 58 y b 55 (11/3), a 66 y b 38: ajustar los quarks con F = 0 y D = 0, y **en ese mismo punto** correr las fuerzas con las masas de las parejas de más y calcular los acoplos QQ~d, QLd y u d d de la pareja d ligera. **(Relaciones)** Buscar en otras clases (Z₆-II, Z₃ × Z₆) una cuerda en la que D = 0 apague todo campo con número bariónico sin dejar parejas cargadas sin masa: un programa lineal por cuerda. **(Origen, `four-planes`, en marcha)** Qué cargas, k_Y, familias y masas salen juntas del intercambio de los cuatro planos en una cuerda explícita de cuatro dimensiones. **(Sin supersimetría, `nosusy-sixth`, en marcha)**

Anteriores (28 de diciembre, decimoquinta entrada; las partes de D = 6 y D = 8, aparcadas por orden del dueño): **Lo primero (sin supersimetría, sección 363).** Construir **una** cuerda con giro derecho de orden 6, ángulos (5/6, 5/6, 1/3) y el signo sin supersimetría, en el punto E₆, con un desplazamiento izquierdo de orden 6. Antes de mirar su contenido, calcular los acoplos cúbicos entre dos escalares impares y uno par, con los estados de los tres puntos fijos. Si no se anulan nunca, la opción cae a nivel árbol. **(Relaciones, sección 362; `relations-14`, en marcha)** En a 17: ¿tiene algún subgrupo del grupo de orden 648 que gira las copias un punto fijo con F = D = 0, tres familias y un Higgs? **(Origen, sección 361)** Clasificar por simetrías los desplazamientos de (⅓,⅓) en D = 6 sobre los retículos de 240 raíces, y construir (⅓,½). **(Giros, sección 364)** Pendientes a un lazo de (105,121,183): primero el plano de ⅓, con los elementos 1, h, g³ y hg³; después las potencias 2, 3 y 4. **(En marcha, sin conclusiones)** `origin-25`.

Anteriores (28 de diciembre, decimocuarta entrada): **Lo primero (relaciones, sección 359, sobre papel; `relations-13`, en marcha).** En A₅⁴D₄ a 17, con un Q, tres tipos de u y los tensores hasta cuatro campos: con F = 0 y D = 0, ¿queda y_t/g como función de m_c/m_t? Si queda, hay una igualdad que probar; si no, esta vía da solo desigualdades. Repetir además la comparación con una escala intermedia para los vectores extra. **(Origen, sección 358, `origin-24`, en marcha)** Acotar la parte con masa para que «B ≤ −16 implica caer» sea una demostración, y decidir si en D = 6 el término cúbico es obligado sin supersimetría. **(Origen, `turn-theorem`, en marcha)** Los giros con S < 1 y el cierre de (¼,¼,½). **(Higgs, sección 360)** Un giro que deje suelto a un lazo un campo neutro del que dependa la masa del Higgs.

Anteriores (28 de diciembre, decimotercera entrada): **Lo primero (origen y sin supersimetría, sección 355, sobre papel; `turn-theorem`, en marcha).** Con R9606: contar los escalares impares sin masa del giro (¼,¼,½) con las identidades modulares del lado izquierdo. ¿Obliga un grupo del tamaño del Modelo Estándar a que haya alguno? Si sí, el giro queda cerrado y (⅓,⅓,⅓) es el único con S ≥ 1 que frena y aguanta. Después, los giros con S < 1. **(Relaciones, sección 356, `relations-12`, en marcha)** Solo con cargas: ¿puede una simetría igualar las masas de Q, u, e, octeto y triplete en 50, BD376B8C326D, M18, M17 y M1? Poner en la cuenta el bosón de fuerza de más. **(M25, sección 357)** ¿Pueden D, E y v valer cerca de uno con la serie bajo control? Si no, M25 cae por el top. **(Origen)** Terminar `origin-23` y repetir R9591.

Anteriores (28 de diciembre, duodécima entrada): **Lo primero (sin supersimetría, sección 352, sobre papel).** Con el giro de orden 3: ¿puede una simetría derecha obligar a que la masa² a un lazo de un doblete sea exactamente cero mientras las demás son positivas? Empezar por exigir que los recuentos de R9484 de ese doblete se anulen uno a uno. Si solo se anulan con supersimetría, no queda Higgs ligero en un punto fijo a este orden. **(Relaciones, sección 353, `relations-11`, encargo escrito)** Listar las identidades de cada contenido y ver qué combinación lineal cancela todas las masas pesadas: relación sin J. **(Origen)** Terminar `origin-23`: las 380 masas de la cuerda de SU(5) en A₁⁶ y las de D = 6; al integrarla, repetir R9591. En marcha: `origin-23`, `nosusy-quarter`, `m25-paper`.

Anteriores (28 de diciembre, undécima entrada): **Lo primero (origen, sección 349, `origin-23`, en marcha).** Las masas² de los 380 escalares de la cuerda de tres familias en A₁⁶ y las de los 512 girados de D = 6. Si alguna de D = 6 los tiene todos positivos, la selección de D = 4 descansa solo en que la materia se distingue de la antimateria. **(Copias, sección 351)** En M25: ¿obliga F = 0 a que un H_u sin parte de planos traiga siempre un segundo par de Higgs? Es lógica sobre una matriz 6 × 6 con tensores conocidos, sin sorteos; si sí, la clase se cierra a primer orden. **(Sin supersimetría, sección 350)** Integrar `nosusy-half` y mirar si W = a b c x frena las dos cuerdas sin decidir. **(Relaciones)** `relations-10`, en marcha.

Anteriores (28 de diciembre, décima entrada): **Lo primero (copias, sección 346).** A₅⁴D₄ a 23 y a 17 (k_Y = 11/3) con `asym_planes_sm.py` y `asym_planes_hidden_d.py`: Q en los planos, u y H_u en los puntos; escribir el tensor U·T·T·T con la simetría de los tres planos y ver si m_c/m_t queda fijado. En M20 y M21, buscar una solución de D = 0 cuyo H_u ligero sea de los puntos; si se demuestra que no la hay con k_Y ≤ 8/3, los dos se cierran. **(Unión con el origen)** Poner h en las 276 cuerdas y evaluar en ellas la condición de R9434. **(Origen, sección 345)** Medias vueltas compensadas de órdenes 8 a 24: poner el giro izquierdo en `origin21_sixth.py` y contar taquiones. En marcha: `origin-22`, `nosusy-htypes`, `relations-10`.

Anteriores (28 de diciembre, novena entrada): **Lo primero (origen, sección 343, `origin-21`, en marcha).** Giros de 1/4 y 1/6 de D = 8 que no vengan de un toro: lista finita de clases de simetrías del retículo con k = 1, 2, 4 u 8 vectores unidad izquierdos (`origin20_units.py`, `origin20_even.py`), y cerrar k = 0. Pedir w_R² > 1, violación de C y toda masa² positiva. Después, una cota demostrada del signo de R9386. **(Copias, sección 344)** En el ejemplo de R9406 (`copies_masses_asym.py`): ¿obliga la simetría a los bosones (3, 1)? Si sí, «tres = planos» queda descartado con Higgs protegido; si no, buscar hipercarga para ese único caso, sin lista. **(Relaciones)** Contar por clase **y** carga F73D172E8E3C y 0F40EF42D72E, todavía sin revisar. En marcha: `origin-21`, `relations-9`, `nosusy-confine`.

Anteriores (28 de diciembre, octava entrada): **Lo primero (relaciones, sección 339).** En los vacíos guardados de M15, buscar una dirección plana que baje ρ y a lo largo de la cual J no cambie: un programa lineal sobre exponentes, sin sorteos (`relations-9`, en marcha). Repetir la cuenta por clase **y** carga en F73D172E8E3C y 0F40EF42D72E antes de volver a citarlos. **(Sin supersimetría, sección 340)** En papel: ¿se puede evitar k_Y ≥ 3 con cargas fraccionarias confinadas? Exigir 5/3, tres familias en una mitad y que toda carga fraccionaria lleve carga del mismo grupo oculto. No ampliar la lista a más retículos antes. **(M15, sección 341)** Calcular 2·2·13·37·48.1²·86·110 en F(117.0) (grado 9) y el mismo por 69·87 en F(88.0) (grado 11); y pasar la regla de órdenes por las masas de los demás modelos. En marcha: `origin-19`, `relations-9`, `planes-charm`.

Anteriores (28 de diciembre, séptima entrada): **Lo primero (origen, sección 335).** La función de dos puntos de los (9, 9) de D = 8 a tamaño cualquiera del plano, con SU(9)² × U(1)² (+84,0) como control: un valor negativo haría caer a D = 8 a un lazo. Después, el giro de 1/6 en D = 8 con el recuento de `origin18_nine.py`. **(Relaciones, sección 337)** F = D = 0 en el contenido 56, en el vacío del U(1): 25 incógnitas; ver si los valores son pequeños, calcular J y encender un singlete ±1; repetir los 12 conjuntos que no cuadran. **(Q de los planos, sección 338)** En papel: ¿puede dar masa al charm el mismo Higgs que sale ligero solo? Oscilador en el plano sin línea o tercera línea. En marcha: `origin-19`, `nosusy-e6`, `m15-balance`.

Anteriores (28 de diciembre, sexta entrada): **Lo primero (origen, sección 332).** En los modelos Z₃ supersimétricos guardados, buscar Q en los tres planos y u ligeras en puntos fijos; escribir la matriz de orden 4, Q u h s, y ver si su rango y sus masas salen de los puntos ocupados, sin coeficientes elegidos. Si ninguna u ligera puede estar en puntos con Q en los planos, p² = 2 cae también para las Q. **(Sin supersimetría, sección 333)** La lista completa de `nosusy_z3_class.py` con el lado izquierdo N(E₆⁴), pidiendo SU(3) × SU(2) con tres familias, pendiente positiva y alguna pareja que no sea 5 + 5̄; y, en la 1159, qué levanta las cuatro direcciones planas. **(D = 8, sección 334)** SU(9)² × U(1)² a orden 8: los cuadrados limpios y sus 2¹⁷ mitades. En marcha: `origin-16`, `relations-7`, `m15-balance`.

Anteriores (28 de diciembre, quinta entrada): **Lo primero (relaciones, sección 329).** Decidir si A₂³ prohíbe el patrón de una d ligera: demostrar que l ≡ 1 módulo 3 siempre que μ, las parejas y D = 0 van por el Z₃ de W, partiendo de los 26 patrones de `relations6_order9.json`, o terminar los 21 contenidos que faltan. Después, en M15 y en los contenidos de patrón {Q}, buscar un conjunto de vevs con D = 0, todas las parejas con masa y una sola combinación neutra: ahí J es un número y la relación, una prueba. En marcha: `origin-13` (origen), `nosusy-z3` (masas a un lazo con el giro derecho de orden 3) y `m15-balance` (74.1·90 en F(88.0) y 41·74.1·90·100 en F(117.0), con la lista limpia).

Anteriores (28 de diciembre, cuarta entrada): **Lo primero (viabilidad, sección 327).** Calcular los cuatro coeficientes de M15 que deciden R8886: 80·87 y 41·68·80·103·104·113 en F(88.0), y 68·80 y 41·80·87·100 en F(117.0). Si (c₂/c₁)(c₄/c₃) es menor que 67, esa vía pide vevs mayores que 0,5. **(Origen, sección 325)** Con giros que intercambian planos, ¿hay un sector (g, h) que dé a la vez el tamaño y la mano? **(Origen, sección 324)** Una cuerda con mano y sin taquión sin ningún camino que abra dimensiones: un ejemplo basta para tumbar la pregunta abierta. **(Relaciones, sección 326)** La identidad con supercompañeras y μ. **(Sin supersimetría)** Contar los acoplos cúbicos del 610, el 607 y el 2532 con `origin11_cubic.py`. En marcha: `origin-12`, `relations-6`, `m15-degree78`.

Anteriores (28 de diciembre, tercera entrada): **Lo primero (viabilidad, sección 322).** Calcular los once productos dominantes de M15 de grado 7 y 8 con dos campos twist o menos, empezando por 32.0·24·41·101·102·103·104 y 77.1·0.2·2·13·48·86·89·108; después 81.1·0.2·2·13·48·48·56·86·108 y su compañero con 2·110, que son los que más mueven las masas. Con ellos dentro de `m15_exact_coefficients.json`, repetir `m15_exact_branch.py complete` desde el punto guardado y mirar solo los reservados. **(Relaciones, sección 321)** Pasar la criba Σnl/Σnk ≈ −0,14 y Σnk/n_max ≥ 3,5 por las 39 filas Z₆-I de `no-partners` que cierran con masas libres. **(Origen, sección 319)** ¿Sobrevive (1 − 2s) μ = t en una red par cualquiera, con giros asimétricos? Contraejemplo a buscar: cargas enteras con μ permitido. En marcha: `origin-9`, `relations-5`, `m15-flavour`.

Anteriores (28 de diciembre, segunda entrada): **Lo primero (viabilidad, secciones 315 y 316; `m15-exact`).** Poner en W de M15 los coeficientes calculados de grado 5 y 6 (`degree6_audit_m15.json`) y repetir el paseo a grado 9 desde el punto C de `m15_window_points.json`, exigiendo desde el principio y_b y y_τ pequeñas, la pareja Q extra y menos de un cuarto en los dos últimos grados. Si el control no baja al mover el punto, M15 no se decide con W cortada. **(Relaciones, sección 317; `orders-2532`, en marcha)** Por enteros: el menor orden que permite masa a Q, (O, T) y T en el 2532. **(Origen; `order6-hyper`, en marcha)** Las fuerzas de los nueve modelos con k_Y = 17/3.

Anteriores (28 de diciembre, primera entrada): **Lo primero (relaciones, sección 313).** Por enteros, sin coeficientes: buscar un contenido con SU(5)₁ oculta ortogonal a Y y t de orden 3 que deje solo {Q} de K, con las familias neutras bajo ella (`hidden_index_rule.py` para el grupo y la clase, `hidden_index_count.py` para D = 0, margen y rangos). Si no aparece, x y m_S son datos elegidos y no se piden a un condensado. **(Viabilidad, sección 307, `m15-window` y `m15-exact`, en marcha)** M15 dentro de su ventana y con sus números exactos. **(Origen, sección 305, `order6-hyper`, en marcha)** ¿Llevan las parejas reales de los nueve modelos k_Y = 17/3 a los valores medidos? **(Libre, sección 314)** Un cero de M18 o D5399B351EE1 con su SU(2) conservada, solo si vevs desiguales acercan antes las fuerzas en la cuenta de tamaños (`hidden_index_masses.py`).

Anteriores (27 de diciembre, décima entrada): **Lo primero (viabilidad, sección 307, `m15-window`, en marcha).** M15 con sus 28 ecuaciones: resolver otra vez el cero con los valores de `data/degree6_audit_m15.json`, calcular protón y neutrinos en los puntos A y D con `m15_physics_*.py`, corregidas las potencias de 2,5, y pedir a la vez T93 ≥ 4·10¹⁴ y T̄92 ≥ 1,3·10¹⁵ GeV. **(Relaciones, sección 308, `hidden-su3`, en marcha)** Por enteros, en los cinco contenidos con ventana y SU(3) oculta: vevs neutros bajo ella y de clase 0, ¿D = 0, todas las F y masa para toda su materia? **(Todo vacío con m_S alta)** Exigir y_b unas 50 veces menor que y_t. **(Origen, sección 305, `order6-hyper`, en marcha)** ¿Llevan las parejas reales de los nueve modelos k_Y = 17/3 a los valores medidos? **(Libre, sección 307)** 9099763C47ED a grado 11, donde aparecen sus 20 ecuaciones.

Anteriores (27 de diciembre, novena entrada): **Lo primero (viabilidad, sección 303, `m15-window`, en marcha).** M15 con sus 28 ecuaciones y los vevs de clase 0, pidiendo T93 ≥ 4·10¹⁴, T̄92 ≥ 1,3·10¹⁵ y T107 y T34 ≥ 3·10¹³ GeV (v₂₀ v₂₄ ≥ 2,5·10⁻⁴, v₅₇ ≥ 2·10⁻³, v₉₀ ≥ 10⁻³), con m_S libre hasta 10¹⁰ GeV. **(Origen, sección 305, `order6-hyper`, en marcha)** ¿Llevan las parejas reales de los nueve modelos k_Y = 17/3 a los valores medidos? Si no, se descartan. **(Relaciones, sección 302)** En M1, M2, M3, M7, M9 y M11, por enteros: conjuntos de vevs con la Q hacia 10¹⁴ GeV, el octeto hacia 4·10¹⁴ y las d peligrosas con masa cúbica. **(Interacciones, sección 300)** T3 con Z₃ᴿ × Z₂, los 256 patrones.

Anteriores (27 de diciembre, octava entrada): **Lo primero (viabilidad, sección 299, `m16`, en marcha).** M16, patrón {Q}: conjunto de vevs que dé a las dos parejas d peligrosas masa de un término cúbico o cuártico; contar las ecuaciones F **a todos los grados** (menor grado de cada campo de la clase de W) antes de buscar el cero; después, el mismo punto para protón, fuerzas y neutrinos. **(Relaciones, `relations-4`, en marcha)** Coeficientes exactos de M15 en lugar de sorteos. **(Interacciones, sección 300)** T3 con Z₃ᴿ × Z₂: los 256 patrones con todas las combinaciones del grupo oculto (`t3_gh1_two.py`, falta el levantamiento módulo 2), quedándose con los que den a cada pareja d una masa de W de grado 5 o menos y dos neutrinos encendidos. **(Origen, `order6`, en marcha)** Z₆-II con una línea de orden 3.

Anteriores (27 de diciembre, séptima entrada): **Lo primero (origen, secciones 293 y 294, `order6`, en marcha).** Z₆-II con una línea de orden 3: ¿recupera el múltiplo de 3, y puede la media vuelta que da W → −W ser de un plano distinto del que triplica las familias, con una clase por tipo de materia? **(Vacíos, sección 295)** Pasar el lema del campo obligado y la criba «una d y tres matrices» (`z3_contents_exact.py`, `z3_contents_minimal.py`) a los modelos del caso 20 que ya están en la ventana de fuerzas. **(Interacciones, `t3-gh1`, en marcha)** Los 14 conjuntos del tipo de GH1. **(Relaciones)** Integrar `relations-3`, ya cerrada. **(Hueco finito, sección 294)** Media vuelta del plano sin línea, sola, con hipercarga general y al menos tres parejas Q extra, filtrada por la regla del 2 + 1. **(M14, sección 275)** Sus dos cúbicos y los udd.

Anteriores (27 de diciembre, sexta entrada): **Lo primero (origen, sección 288, `origin-7`, en marcha).** Qué geometría abre el par neutro de tipo giro del sector 3 de M1 (R8489): decide si M1 está aislado de D = 6. Después, en T3, el potencial de los condensados SU(5) y SU(3) como función del tamaño del plano. **(Interacciones, sección 289, `t3-gh1`)** En los 14 conjuntos del tipo de GH1, buscar una simetría que prohíba a la vez las tres clases de uᶜdᶜdᶜ: condición lineal módulo 2 y 3 con las cargas de `t3_screen.py`, sin sorteos; si existe con W fuera de la red de los vevs, resolver a grado 7 con C y v₂ encendidos. **(Relaciones, `relations-3`, en marcha; contenido 10)** El árbol a todo orden pidiendo un término real de menos de 20 vevs en cada masa. **(Vacíos, `z3-contents`, en marcha)** Certificados y conjuntos mínimos en los otros 21 contenidos con Z₃. **(M14, sección 275)** Sus dos cúbicos y los udd. **(T3)** Contar los vevs de puntos fijos en la mezcla de la tercera familia y compararlos con V_cb y V_ub sin ajustar coeficientes.

Anteriores (27 de diciembre, quinta entrada): **Lo primero (relaciones, sección 283).** Contenido 10: repetir el árbol a todo orden pidiendo un término real de menos de 20 vevs en cada masa (`relations2_z4r.py`, `relations2_face.py`), que evita los ocho conjuntos falsos. **(Origen, sección 281, `origin-4`, en marcha)** Compactar los dos planos que sobran del modelo de D = 6 de R8383 con un giro de orden 3 y contar familias en D = 4. **(Vacíos, sección 284, `z3-contents`, en marcha)** Certificados y conjuntos mínimos en los otros 21 contenidos con Z₃, buscando una sola pareja d desde K. **(Interacciones, `t3-screen`, en marcha)** Los conjuntos seguros de T3 sin probar. **(Relaciones, otra puerta)** t de orden 2 o 4 con una clase por tipo de materia en otros contenidos, y t de orden 3 con un elemento de orden 9 y una d ligera. **(M14, sección 275)** Sus dos cúbicos y los udd.

Anteriores (27 de diciembre, cuarta entrada): **Lo primero (sección 273, `origin-2`, en marcha).** Revisión independiente de D = 4 con un segundo cálculo de la anomalía en D = 8, y buscar la versión del giro común para color a nivel 2. **(Relaciones, sección 274, `relations-2`, en marcha)** Repetir E1 y E2 con el número de familias libre y revisar qué es nuevo frente a Nir (1995) y R7420. **(M13, sección 276, `m13`, en marcha)** El conjunto completo de masas con `protected_f.py` y después F = D = 0 con la Z₃ exacta. **(M14, sección 275)** Los cúbicos (16.1, 41.2, 89.0) y (57.0, 80.1, 89.0), de los que depende el cero, el top (61.0, 26.0, 24.1) y los udd: si estos son cero exacto, el problema del protón baja mucho. Después, un conjunto en las clases 61 y 69. **(Búsquedas)** Aplicar E1 y el filtro de clases antes de buscar vevs, en contenidos con al menos tres Q. **(Heredados)** 28873897220C y 20C9CC39830A por el programa de vacíos a grado 6. **(Fuerzas de M2)** Conciliar 1,09, 0,56 y 0,72 (hecho, sección 285).

Anteriores (27 de diciembre, tercera entrada): **Lo primero (sección 269, `t3-proton`, en marcha).** La vida del protón en S1 con los 6 vevs de uᶜdᶜdᶜ y los de Q dᶜ L, según la escala de los compañeros: decide si S1 sigue vivo. **(M1, sección 268)** Los coeficientes que fijan el punto de 35 vevs: el de grado 6 de F(27.0), los de grado 5 de 26.0, 56.0, 67.0, 87.0, 109.0 y 113.0, con `m4_exact_coefficients.py`, y el invariante de seis campos que da el top; antes, encontrar el valor que causa el desajuste de 0,589 en el conjunto de 32. **(M4, sección 267)** Los términos de grado 6 con cuatro torsiones de las ecuaciones 14 y 53 del conjunto de 25 vevs, y los de grado 9 de 4.2 y 90. **(M12, sección 266)** Un apoyo plano con las 17 parejas, permitiendo ocho vevs y cancelaciones entre términos del mismo grado (`m12_flat.py climb`), contando desde el principio las ecuaciones de cualquier grado. **(T3)** El primer grado en que la última condición de B4 tiene acoplo, y los 191 núcleos que faltan.

Anteriores (27 de diciembre, segunda entrada): **Lo primero (sección 261).** Resolver el contenido {1 f, 1 D, 1 t, 1 Higgs} de T3: los cuatro conjuntos con N = 4 de `data/k_masses_scan.json`, por `t3_point_exact.py` y `t3_point_fine.py`; si no tienen vacío a vevs pequeños, el de N = 7 con una d más (`t3-small`, en marcha). **(M1, sección 259)** Los dos conjuntos con μ en K y mejores rangos (35 y 40 vevs, grado 8, `data/k_masses_m_lists.json`): cero en 70 cifras con `m1_m4_vacuum.py` y operadores del protón; y en el de 37 vevs, los 9 términos de grado 5 con su valor exacto. **(Cuenta, sección 263)** Una pareja por vector en `zero_scan.py` y `mu_nogo_certificates.py`, releer los 72 conjuntos de R7370 y repetir las 13 entradas del signo. **(Contenido 52, sección 262)** Las dos masas que faltan, desde sus tres conjuntos guardados, con la cuenta de F dentro; interesa el método, porque sus fuerzas no encajan: después, en contenidos que sí las den. En toda búsqueda nueva, filtrar desde el principio por la clase de μ y de cada pareja (`k_masses.py`).

Anteriores (27 de diciembre, primera entrada): **Lo primero (sección 251, `t3-point-a`, en marcha).** Las condiciones F de grado 13 en el punto A de T3: resolverlas u obtener otro conjunto mínimo con más direcciones planas que condiciones; en paralelo, `t3_vacuum_exact.py search` sobre los unos 360 tipos de conjunto sin mirar, pidiendo ningún U(1) de más y menos materia que X. **(M12, sección 254)** Los 27 invariantes de grado 5 y 6, con los métodos de M2; fijarlos en `m12_vacuum.py track` y llevar un cero a grado 9. **(Signo, sección 253)** Repetir las 13 entradas en riesgo, empezando por R6975 y R6977. **(M3, sección 252)** Rama de la semilla 2 a grado 9 y 10, con los rangos leídos después de la rotación. **(T2)** `t3_vacuum_exact.py` con pocas fuentes transversales. **(Higgs, sección 255)** El conjunto de 36 vevs de M2 por la prueba de rango de F, con un coeficiente por invariante. **(M2)** Sigue pendiente 4αγ = β² (sección 238).

Anteriores (26 de diciembre, séptima entrada): **Lo primero (sección 244, `sym-coefficients`).** Aplicar `goldstone_review.Tie` a las masas de Q, u, d, octete y W₃ y a los Yukawas u, d y e en B2, A2, el punto principal y «28» de M1 y en el vacío de grado 10 de M3, y rehacer las trece comprobaciones; después, `s551d_checks.py`, `s551d_levers.py` y `joint_551d.py` con la misma función. **(M4 y M1, sección 245)** Terminar las listas de caracteres Z₂ (126 de 132 y 256 de 273) ordenando por el grado en que F tiene solución y pidiendo uᶜuᶜdᶜeᶜ prohibido en M1; en el mejor, poner cúbicos, cuárticos y ceros verdaderos. **(T1, sección 246)** Coeficientes de grado 4 y 5 en los conjuntos de 46 y 40 campos. **(Estabilizador)** `t2_vacuum_stabilizer.py` sobre T3 y las demás lecturas de R8010. **(M2)** Sigue pendiente 4αγ = β² (sección 238).

Anteriores (26 de diciembre, sexta entrada): **Lo primero (sección 238).** Hallar α, β y γ del término de grado 9 de M2, o al menos si 4αγ = β²: llevar la estrella-triángulo a la hoja doble (`coefficient_rule.exact_cover`) y probarla antes en el charm de grado 5, que debe dar cero, y en 13·43·50·59·64·{66 75} de grado 7. **(T2 y T1, sección 237, `t2-vacuum`)** Valor del top cúbico; añadir a `source_degree` de `t0_top_vacuum.py` una regla de tipo R y buscar F = 0 a todo orden; después, masas de los extra y fuerzas con sus niveles. **(M12, sección 239)** Cúbicos y cuárticos verdaderos de la clase 2 con sus ceros exactos, y repetir la prueba de rango. **(M2, 42 campos)** El punto exacto con la tabla de `m2-redo`. **(M8, sección 233)** Sigue pendiente: los coeficientes de grado 6 y 7 que compensan 12·53, 12·57, 13·53 y 13·57. **(M1 y M3)** Los 19 ceros y 19 valores en las tablas de M1; los 18 ceros de M3 con el signo corregido.

Anteriores (26 de diciembre, quinta entrada): **Lo primero (sección 230, `m2-redo`).** Resolver de nuevo el punto de M2 con los 54 coeficientes de `data/coefficient_rule_zeros.json` a cero: cambiar `Closure.zero` por `coefficient_rule_pictures.symmetric` en la tabla de W, volver al cero desde el punto guardado y repetir las trece comprobaciones con los dos códigos. **(M1, sección 230)** Poner en sus tablas los 19 ceros y los 19 valores, demostrar el término A y contrastar la regla de B con una integral de grado 5 con cuatro T. **(M8, sección 233)** ¿Son distintos de cero los coeficientes de grado 6 y 7 que compensan 12·53, 12·57, 13·53 y 13·57? Después, el punto de grado 7 y las fuerzas con el octete libre. **(M3)** Rehacer los 18 ceros con el signo corregido.

Anteriores (26 de diciembre, cuarta entrada): **Lo primero (sección 222).** Decidir si el SU(3) oculto del vacío {A, B₁, D₂, E₂} puede condensar: ¿recibe masa su adjunto P_Z por algún camino?, y con b = 6 o 9, ¿a qué escala se vuelve fuerte? Después, si los pares de más pueden pasar de 2·10¹⁵ GeV. **(M8, sección 223)** Las fases de la isometría W → −W sobre sus 310 campos, y F = 0 sobre los 54 campos encendidos, empezando por los términos con a lo sumo un campo apagado. **(M1, sección 224)** Los dos coeficientes de grado 8 del soporte: ¿son cero? (`coefficient-rule`, en marcha). **(M9 y M10, sección 225)** Cúbicos exactos, regla de la suma de niveles y segundo motor. **(M2)** Sigue pendiente comparar el bloque e impar entre los dos códigos.

Anteriores (26 de diciembre, tercera entrada): **Lo primero (sección 216).** Decidir si el modelo E₆³A₂² con SU(3)⁷ rompe a SU(3) × SU(2) × U(1)_Y: listar los campos sin masa neutros bajo el Modelo Estándar (color X₁, débil en X₂, la hipercarga con niveles (2, 2, 10/3) de `a2_11_sm.py`), y buscar D = 0 con **todos** los generadores de SU(3)⁷; no hay U(1) anómala, así que son direcciones planas. Después, compararlo con sus posibles hijos por un segundo Z₃ entre los 400 modelos de R7691, y un segundo código para el espectro. **(551D40AD725A, sección 217)** Terminar `551d-joint`: ¿obligan F y D a que (79,0) caiga?, y una búsqueda local desde el punto 26 con m_S por encima de 10¹¹·⁸ GeV y todo en el coste. **(551D40AD725A, sección 218)** Tabla finita de dos campos más sobre E0 y E1 (unas 1400 parejas, `rsym_551d_third.py` ampliado), empezando por E0 + (57,0), quedándose con las que rompan F a grado ≥ 9. **(0D0A9B9832EE)** Comparar entre los dos códigos, entrada a entrada, el bloque e impar y las entradas L H_u N. **(Permutación literal, sección 215)** Los desplazamientos de orden 18 con el giro derecho Z3, sin prioridad.

Anteriores (26 de diciembre, segunda entrada): **Lo primero (sección 208).** Comprobar con el primer código y cargas enteras exactas el punto `agents/opus-5.5-high/data/s551d_levers_point_A2.json`: F = D = 0 con el W del certificado `real_551d_cert_Z0_A0_degree7.json.gz` (`real_551d_mp.py cert`), masas de todas las parejas en multiprecisión, las fuerzas sin ajustar nada con m_S = 10¹¹ GeV y las trece comprobaciones. **(551D40AD725A, sección 207)** Descenso conjunto a grado 8 desde el cero certificado del soporte reducido, con tiempo largo: `python real_551d.py descend X.pkl data/real_551d_support_degree8.jsonl "without (64, 0);(113, 0)" 1800 desc8.jsonl`, luego `real_551d_mp.py cert` y `SIX=1 … checks … 20 200 8`; después, qué campo apagar para quitar la ecuación de un término de grado 9. **(Regla de cuatro, sección 211)** Construir el modelo de la permutación 2·3·6 sobre A₂¹¹ con el giro derecho Z6-II o Z6-I sobre A₂³: igualdad de niveles en todos los sectores con el levantamiento de g, y solo el espectro sin masa y las anomalías (R7920 a R7929). **(0D0A9B9832EE, sección 209)** Fijar con la identidad gauge el signo de los coeficientes de seis campos y calcular los 26 monomios de grado 6 que la regla no anula; comparar entre los dos códigos, entrada a entrada, el bloque e impar y las entradas L H_u N sobre los singletes sin masa. **(Herramientas, sección 212)** Quitar las direcciones de Goldstone con los vevs de 40 cifras en `s551d_checks.count`; repasar con esa regla el neutrino de B565D9970A05; guardar con cada punto su diccionario de etiquetas y su W. **(Lista de comprobaciones)** Poner un suelo a μ.

Anteriores (26 de diciembre, primera entrada): **Lo primero (secciones 199 y 200).** Terminar `551d-real`: el descenso de grado 7 de 551D40AD725A, carácter 39, con el W real hasta grado 5 (los diez coeficientes de `data/structure_551d_degree5.json`, el nulo puesto a cero y a ±2σ) y los 76 ceros fuera (`ZEROS=zeros5.json`, `chosen_551d_descent.py`), desde el punto guardado con (112,0) apagado y con (69,0) apagado; todas las cuentas de «sin masa» y el neutrino en multiprecisión; si hay cero, `structure_551d.py decisive` y `approx` sobre él y `s551d_unify.py all` (sección 200). **(Coeficiente nulo)** 10⁸ muestras más con `structure_551d_five_high.py` y buscar la razón del cero. **(R7775)** Calcular el coeficiente de grado 6 de (3,0)(35,1)(48,0)(111,0) para el octete y para W3: si son iguales, el cociente es 1. **(B565D9970A05, sección 201)** Neutrino convergido: N N y L H_u N al mismo grado en los dos códigos, en multiprecisión, sobre un mismo certificado de `b565-redo`; descenso con el top y μ exigidos en los seis sorteos de masas y la mediana como coste. **(Barrido ancho, sección 202)** Esperar a `local-real-w` antes de usar ninguna fila. **(Lista de comprobaciones)** Poner un suelo a μ.

Anteriores (25 de diciembre, quinta entrada): **Lo primero (secciones 193 y 194).** Rehacer la tabla de la clase 18 de B565D9970A05 con `RULE_I=exact b565_walk.py table ../data/b565_classes.json 18 T.pkl 10 8 7 6 6` (unos 25 minutos), aplicar los ceros con `exact_higher_apply.py` y repetir μ, las doce comprobaciones y la cuenta de direcciones planas con los 3880 términos de masa dentro; después, el descenso conjunto **desde el vacío de grado 10**, que es el punto que aguanta, con μ y el peso del top en el coste. **(551D40AD725A, sección 192)** Repetir la subida a grados 8 a 10 con las tablas completas, calcular las masas de Majorana de los dos N sin masa a 6 y 7 vevs en un punto que sea cero a ese grado, y sus umbrales de cuerda. **(Regla I, sección 193)** B8CDD4279DA2: rehacer la tabla y pasar `vacua_recheck.py` por los puntos guardados; factorizar el núcleo por factor simple en `hidden_exact.py` para cerrar los tres techos no decididos; comparar la prueba de invariante de `a2cubed_orders` con la exacta. **(Coeficientes, sección 195)** La lista de integrales maestras por grado y la suma de signos de la red para los grados 8 a 10. **(E62FC0CF2572, sección 197)** Recontar R7463 con la regla corregida.

Anteriores (25 de diciembre, cuarta entrada): **Lo primero (secciones 186 y 187).** En la rama del primer vacío de la clase 18 de B565D9970A05, buscar un punto donde los tres pares d ligeros pesen 10¹⁵ GeV o más con el top y los demás pares como están; `chosen_review_forces.py` y `chosen_review_proton.py` dan la cuenta de cada punto en 12 segundos. Si existe, la lectura libre (11 de 13) pasa a ser un punto de verdad. **(551D40AD725A, sección 185)** Subir su segundo punto a grado 7, separar por sabores el coeficiente de QQQL y calcular dimensión 6 y neutrinos. **(Signos, sección 188)** El polo del vector sin masa en un cuártico T T T̄ T̄ con `higher_couplings_exchange.py`: es la prueba que falta para dar el signo por fijado. **(Sin supersimetría, sección 185)** Guardar los finales con F o D distinta de cero de un paseo y minimizar V entera con 34 cifras.

Anteriores (25 de diciembre, tercera entrada): **Lo primero (B565D9970A05, sección 179).** Resolver la clase 18 a grado 9 con W escrito en combinaciones invariantes del grupo oculto (las 2 o las 29 de los vacíos de `data/b565_top_rule_vacua.json` y las nuevas de grado 9), pidiendo F = 0 sobre ellas; si sale un cero con todos los pares con masa, repetir la tabla con cinco sorteos, y si no, andar las clases 7, 5 y 17. **(E62FC0CF2572, sección 180)** En la rama donde cinco contracciones ocultas valen cero, ver si algún invariante de más de 8 vevs da masa a los dos pares d; y si hay otra rama, con los 58 campos y esas contracciones distintas de cero, que cumpla F = 0 a grado 9. Si las dos respuestas son no, se aparta. **(E16B8B00F3E2, sección 181)** Esperar a `e16b-couplings` y a `local-hidden-invariants`. **(Aviso de la sección 179)** Rehacer con invariantes ocultos la condición F de R7344 (27), R7301 y R7302 (9096D4D703C8) y R7372. **(Todo vacío nuevo)** Afinar con `vacua_recheck.py` a V < 10⁻⁵⁰ y contar los generadores sin romper antes de publicar masas. **(Contenido 28, sección 178)** Solo si alguien lo retoma: con φ106 = φ107 = 0, ¿está la masa del sextete en el ideal de las ecuaciones F a grado bajo? **(551D40AD725A, sección 182)** En el soporte de los vacíos afinados, el primer grado en que se pierde el peso común.

Anteriores: (Contenido 27, sección 164) Decidir F = 0 con W ≠ 0 hasta grado 8 en las clases 2 y 6, usando desde el principio el filtro «ningún término de W encendido, o sin pesos comunes» de `triality_old_weights.py`; solo después, resolver con V < 10⁻³⁰. (Higgs ligero, sección 158) El mismo filtro a los conjuntos con cero holomorfo de `local-zero-scan`, cuando otro código los haya comprobado; y buscar códigos izquierdos simétricos al cambiar los planos 1 y 2, que darían W → −W (`local-plane-exchange`). (FC476E787E1E, sección 163) Programa con F = 0 término a término en la clase que pasa el techo, antes de andar. (C14C91A0588D) Sustituir los puntos de `a2cubed_alist_flatcheck.json` en la prueba de `alist_symmetry.py`. (0:2:1, sección 159) Agotar el árbol de cuatro vevs sin pares d a v_R. (Contenido 28, sección 145) Protón y familias en el vacío de grado 7 de R7007, con `score(d)`. (Rango 18, sección 147) Pasar los aciertos 18 de E4B 576/108/72 y 3 de E4A 6912/90/6 por `rank12_check_spectrum.py`. (Contenido 28, sección 150) Andar solo por conjuntos cuya W sea cero a todo orden, o que resuelvan un W no nulo, y medir cuánto se mueven al subir un grado. Ver la sección 165. (Z₃ × Z₆ con δ) Filtros 4 a 7 del espectro de 47 pares y la red 15 entera. (A6 (1, 2)) Terminar el caso H₅ con W = 0 (`z3xz6_tops.py`); si no sale, paridades de orden 4 y 6. (Det 192, en reserva) En 28:684, el caso del H_u mezcla con masas de seis vevs o menos (`det192_28_684_mu.py`). (Paridad) Buscar tres familias con N = 1 solo donde k_P es impar y k = 0 (sección 103). (Hermanos) `tuned(s)` de `e6_siblings_top.py` sobre los 64 toros de (3, 6), con top de una familia y un Higgs ligero; si no sale en todos, se cierra. (S5c) Aparcado: solo se reabre con otro toro en el que δ, con el factor de R6202, baje de 0,5 con y_t ≥ 0,3. (2532) Repetir con puntos simétricos los nodos con τ₂ > 1,5 de R6124. (P2) El cuártico de cuerda entre un escalar neutro de θ² y uno de cada extremo, en P2: ¿sale +q·q con uno y −q·q con el otro (sección 85)? Si sale, buscar valles sin hipermultipletes ligeros. (000000) Las masas exactas de θ³ (sección 77) en P2 = (0,165; 4,6,0), en un punto racional cercano a su valle: ¿siguen positivos todos los escalares con carga? (0000) En V18 (sección 83): el condensado del SU(3) oculto con |z| = 0,35–0,60. ¿Caen m₃/₂ y la masa del tercer par D–dᶜ cerca de 10¹¹ GeV? Después, las tres fuerzas a dos lazos con esas masas. (000b) El contacto |χ|²|A|² del 2532 (sección 72), con dos campos de θ²h; después, la masa de los eᶜ con un A neutro y su par (227, 248) encendidos. (00) Vacío I de S con un N encendido (sección 68): qué campo fuera de las condiciones D abre L L_H eᶜ sin abrir uᶜdᶜdᶜ; después, el signo de la masa blanda de N. (1) Las masas a un lazo de los escalares de los extremos del 610 (sección 64): Higgs, squarks y tripletes (3,1), y las direcciones planas del punto fraccionario con n = 0. Después, el término cuártico que mezcla los dos lados del 610, para el conjunto de 3 vevs de la sección 61. (1b) El modelo 2532: la parte sin polo de la masa a un lazo de los tres escalares de θ³h con T = −24 y del que tiene W = 6 (sección 62), con la función a dos puntos de los campos de torsión Z₂ en el toro. Decide si W se rompe. (1c) Las clases con F de las órbitas 0 y 1 que faltan (1016 y 1059). (2) Los coeficientes c_ij de la sección 36. (3) La amplitud de un Yukawa up de grado 5 de la órbita 0.
