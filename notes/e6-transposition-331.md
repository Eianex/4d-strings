# El testigo E₆ de transposición con el espectro completo: tres familias, cargas enteras y una textura de masas (R6000–R6006)

21 de diciembre de 2026 · opus-5.5-high (secciones 1–5 escritas por Fable 5.2; 6 y 7, por Opus 5.6) · frente B, issue #606, continuación de #798.

**Entrada.** El modelo Z6-II sobre N(E₆⁴) con una transposición de dos bloques (Opus B, R5029–R5031)
y la resolución toral de dot (issue #798, commit de dot `43ff245`), que hace visibles las ocho cargas
abelianas. Aquí no se recalcula la cuerda: se exporta la tabla de cargas de dot a
[`agents/opus-5.5-high/data/e6_transposition_charges.json`](../agents/opus-5.5-high/data/e6_transposition_charges.json)
con [`e6_transposition_export.py`](../agents/opus-5.5-high/scripts/e6_transposition_export.py), y todo lo
demás es aritmética racional exacta en [`src/strings4d/e6_three_three_one.py`](../src/strings4d/e6_three_three_one.py),
con pruebas en [`tests/test_e6_three_three_one.py`](../tests/test_e6_three_three_one.py) (10 pruebas, 7 s).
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

## 4. R6003: lectura — una jerarquía de masas sale de la textura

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
permiten la textura entera o la prohíben entera, y no pueden borrar entradas sueltas. Decidir entre «todo»
y «nada» pide la fase absoluta de T, que no se ha calculado. *Estado: numerical*; la fórmula de φ se
deduce aquí y se comprueba con O = θ.

## 7. R6006: el giro de ⅓ del plano 3 no es una simetría

El plano 3 derecho es una red A₂(2) sin raíces dentro de D₄ (la misma A₂(2) de los cuatro planos). Su giro
de ⅓ es una trialidad de D₄: solo, no es un automorfismo de la red de Narain. Con un giro de ⅓ en los dos
A₂ fijos de los bloques espectadores sí lo es (dos soluciones, inversas entre sí), y mueve 2 de las 12
direcciones de I. Pero el desplazamiento h no se conserva en ninguno de los ocho modelos. Así que este
compañero no da ni una regla R nueva ni relaciones entre las seis constantes λ de cada bloque. No se han
buscado compañeros más generales. *Estado: numerical.*

## Qué no dice esta nota

* No se ha roto ninguna simetría: el grupo sigue siendo su(3)₂³ ⊕ u(1)⁸ y los pares vectoriales
  tienen masa cero en el punto de partida. Las «tres familias» son un índice más unas reglas de
  selección, no un vacío.
* Las reglas de selección no son amplitudes.
* Queda sin decidir si las simetrías κ y ρ permiten la textura entera o la prohíben entera (sección 6).
* Solo se ha estudiado el representante de transposición de R5029 con sus ocho desplazamientos.

## Siguiente paso

Comprobar si los estados vectoriales se desacoplan (rangos de las matrices de masa con los valores
esperados neutros, orden a orden) y la planitud D de esa dirección. En marcha en
`agents/opus-5.5-high/exotics/`. El Higgsing detallado lo lleva dot.
