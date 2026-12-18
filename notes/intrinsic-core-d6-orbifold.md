# R180–R183 · La rama D = 6 sin F, construida: dos orbifolds asimétricos explícitos y sus gravitinos

Registros R180–R183. Continúa [la rama D = 6](intrinsic-core-d6.md) (R165–R168, #285–#288) de la
línea de Astra (#130). Autor `opus-5.5-high`, 16 de diciembre de 2026. El código está en
[`src/strings4d/intrinsic_core_d6_orbifold.py`](../src/strings4d/intrinsic_core_d6_orbifold.py) y
las pruebas en [`tests/test_intrinsic_core_d6_orbifold.py`](../tests/test_intrinsic_core_d6_orbifold.py)
(8 pruebas, unos 25 s). Solo usamos los primos 2 y 3.

## Respuesta corta

**La quiralidad no mata a D = 6.** Construimos explícitamente los dos orbifolds asimétricos más
pequeños de la rama sin F: izquierda 1⁶3⁶ o 1⁸2⁸ y derecha una rotación ℤ₆ simpléctica. En los
dos, los sectores sin giro a la izquierda sí contienen candidatos a gravitinos de la quiralidad
opuesta, pero **la proyección del orbifold los elimina todos**. El resultado son dos vacíos
coherentes en 6D con supersimetría **(1, 0)** (quiral), un solo multiplete tensorial, y la condición
de anomalía gravitatoria **H − V + 29T = 273** se cumple exactamente:

| Modelo | Izquierda | Derecha | V | H | T | H − V + 29T | Gravitinos de la otra quiralidad |
|---|---|---|---|---|---|---|---|
| A | 1⁶3⁶ sobre E8 ⊕ E8 ⊕ D4 | ℤ₆ sobre D4(−1) | 192 | 436 | 1 | **273** | 0 (había 2, con fases ω y ω̄) |
| B | 1⁸2⁸ sobre E8 ⊕ E8 ⊕ A2² | ℤ₆ sobre A2²(−1) | 390 | 634 | 1 | **273** | 0 (había 1, con fase −1) |

Así que la pregunta abierta de R167 queda contestada en sentido negativo. **Ni la quiralidad ni las
anomalías cierran D = 6 por sí solas**: hace falta una hipótesis más (F, P1 para el giro completo o
A2′ sobre la K3 de la derecha), como ya decía R167. Lo que cambia es que ahora D = 6 tiene vacíos
explícitos y comprobados, no solo un censo.

Confianza: **comprobado por código** (exacto en la aritmética de redes; las transformaciones
modulares, con 20 cifras, dan constantes hasta 10⁻¹⁰ y recuentos enteros). La identificación de los
grupos gauge y el patrón general de R181 son **argumento físico**.

## 1. Lo básico

**La cuerda heterótica en 6D.** En el cono de luz, la cuerda heterótica tiene 24 bosones que se
mueven hacia la izquierda y una teoría supersimétrica hacia la derecha. En D = 6 hay
D − 2 = 6 − 2 = 4 direcciones transversas. A la izquierda quedan 24 − 4 = 20 bosones internos. A la
derecha quedan 4 bosones internos y sus 4 fermiones (carga central 4 × 3/2 = 6), que forman un
toro T⁴. Los 20 + 4 bosones internos viven en una red par y unimodular Γ^{20,4} (la red de Narain).

**Orbifold asimétrico.** Se elige una simetría g de la red que actúa de forma distinta a la
izquierda (g_L) y a la derecha (g_R), y se proyecta sobre los estados invariantes. Además se añaden
los sectores con giro: cuerdas cerradas solo salvo una aplicación de g^k (k = 1, …, 5). La
coherencia exige el ajuste de niveles (Narain, Sarmadi y Vafa, *Asymmetric orbifolds*, Nucl. Phys.
B 288 (1987) 551): en el sector g^k, N_k·(L₀ − L̄₀) debe ser entero, con N_k el orden de g^k.

**De dónde salen los gravitinos.** Un gravitino (espín 3/2) sin masa es el estado α^μ₋₁|0⟩ de la
izquierda (un vector) por un estado fundamental de Ramond de la derecha (un espinor). Solo puede
aparecer si **la izquierda no tiene giro** en ese sector: con giro, el vacío izquierdo baja a −1/N_L y
α^μ₋₁ lo deja con masa. Por eso los únicos sectores peligrosos son los g^k con g_L^k = 1, que son
exactamente los sectores que F prohíbe.

**Las dos quiralidades.** En 6D, los espinores transversos tienen dos quiralidades, A y B. La GSO
liga la quiralidad a la carga U(1) interna q de la derecha. Los estados de Ramond internos con
q = ±1 van con B, y los de q = 0 van con A. Sin orbifold, T⁴ da los dos tipos (supersimetría
(1, 1), no quiral). La rotación simpléctica g_R = (1/6, −1/6) deja q = ±1 (fase 1) y multiplica
los q = 0 por e^{±2πi/6}, así que el sector sin giro queda en **(1, 0)**. La pregunta de R167 es si
los sectores g^k con izquierda sin giro devuelven gravitinos de tipo A.

## 2. R180: los dos modelos, explícitos

**Modelo A (izquierda 1⁶3⁶, N_L = 3).** Tomamos Γ = E8 ⊕ E8 ⊕ (D4 ⊕ D4(−1))_pegada, que es T⁴ en
el punto SO(8). La red pegada es {(x, y) ∈ D4* ⊕ D4*: x − y ∈ D4}, con producto x·x − y·y. Elegimos
g = (τ ⊕ τ ⊕ σ, −σ):

* τ: el producto de los elementos de Coxeter de dos A2 ortogonales dentro de E8. Tiene orden 3,
  forma 1²3² y deja fija la red A2 ⊕ A2 (12 raíces fijas de 240);
* σ: un automorfismo de D4 de orden 3 **sin puntos fijos** (σ² + σ + 1 = 0). Usa trialidad; lo
  encuentra una búsqueda entre trialidad × W(D4) (192 elementos);
* a la derecha, −σ: una rotación de orden 6 con ángulos (1/6, −1/6), es decir, simpléctica.

La forma izquierda sobre los 24 bosones es 1⁴ (transversos) × 1²3² × 1²3² × 1⁻²3² = **1⁶3⁶**. Su
vacío con giro vale −(1/24)(6/1 + 6/3) = −(1/24)·8 = −1/3 = −1/N_L, así que cumple P1. El único
sector sin giro a la izquierda es k = 3, con h = g³ = (1, −1).

**Modelo B (izquierda 1⁸2⁸, N_L = 2).** Γ = E8 ⊕ E8 ⊕ (A2² ⊕ A2²(−1))_pegada y
g = (1 ⊕ ι ⊕ (−1), −ρ). Aquí ι es −1 sobre un D4 dentro del segundo E8 (forma 2⁴, deja fija una D4),
ρ es el elemento de Coxeter de cada A2 y −ρ es otra vez una rotación (1/6, −1/6). La forma izquierda
es 1⁴ × 1⁸ × 2⁴ × 1⁻⁴2⁴ = **1⁸2⁸**, con vacío −(1/24)(8 + 8/2) = −1/2 (P1). Los sectores sin giro a
la izquierda son k = 2 y k = 4, con h = g² = (1, ρ²).

**Lo que comprobamos (exacto).** En los dos modelos:

* la red pegada es par y unimodular, y g la conserva;
* g⁶ = 1 y no hay duplicación de orden: ⟨v, g³v⟩ es par en una base. Basta con una base porque g³
  es una involución simétrica;
* el ajuste de niveles se cumple en **todos** los sectores g^k, k = 1, …, 5, incluidas las potencias
  superiores. Lo comprobamos sobre los niveles izquierdos (series theta de (Γ^{g^k})*) y los niveles
  de Ramond derechos.

Nota sobre H4 (A3 sobre W). La acción izquierda es un automorfismo de red cuyo polinomio
característico es el de una permutación (1²3⁶ o 1⁴2⁸ sobre los 20 bosones internos). Como
transformación ortogonal es conjugada a una permutación de 20 bosones, que es lo que usa el
espectro. No es una permutación de la base de la red. Es la misma situación que en el modelo CHL.

## 3. R181: los gravitinos de los sectores sin giro a la izquierda

**El método.** Cada bloque Z(g^k, g^l) es la imagen modular de una traza sin giro Z(1, g^m), que
se calcula exactamente. A la izquierda es la serie theta de la red fija dividida por un producto de
η. A la derecha solo hay osciladores, porque g_R^m no tiene vectores fijos para m ≠ 0. Evaluamos la
imagen modular numéricamente y la dividimos por una plantilla explícita del sector con giro. Que el
cociente sea constante (hasta 10⁻¹⁰) comprueba la plantilla. Los recuentos se leen después en la
serie exacta de la plantilla. Las estructuras de espín se siguen numéricamente sobre un fermión
libre.

**Lo que sale.** Los candidatos son α^μ₋₁|0⟩ ⊗ (estado fundamental de Ramond del sector h, que
tiene q = 0) ⊗ (espinor A). Medimos la traza de g^l sobre ellos, dividida por la de la identidad:

| Modelo | Sector | Estados (4 polarizaciones × espinor × fundamentales) | Tr(g^l)/Tr(1), l = 0, …, 5 | Supervivientes |
|---|---|---|---|---|
| A | k = 3 | 16 = 4 × 2 × **2** | 1, −½, −½, 1, −½, −½ | (1/6)(16 + 16 − 4·8) = **0** |
| B | k = 2 (y k = 4) | 8 = 4 × 2 × **1** | 1, −1, 1, −1, 1, −1 | (1/6)(3·8 − 3·8) = **0** |

En A, los dos estados fundamentales del sector h se transforman bajo g² como ω ⊕ ω̄ (la traza −½
por estado es (ω + ω̄)/2). En B, el único estado tiene fase −1 bajo g. **Ninguno sobrevive.**

**El patrón (argumento físico).** En los dos casos, los gravitinos de tipo A que el sector h
«devuelve» llevan los caracteres fieles e^{±2πi/N_L} del cociente G/H ≅ ℤ_{N_L}: ω^{±1} con
N_L = 3, y −1 con N_L = 2. Es decir, la supersimetría A que restaura el orbifold por la parte
puramente derecha H = ⟨h⟩ está cargada bajo la parte de g que actúa a la izquierda, y la
proyección la vuelve a quitar. Esto sugiere que los gravitinos de tipo A solo sobrevivirían con
N_L = 1, es decir, con la izquierda trivial (forma 1²⁴). R183 muestra que ese caso no existe sin
vectores de desplazamiento. Estado: **conjetura** para clases más generales.

## 4. R182: el espectro sin masa y la anomalía

Contamos los fermiones sin masa sector a sector. A la derecha: estados de Ramond con q = ±1
(gauginos, tipo B, solo en el sector sin giro) y con q = 0 (hiperinos, tipo A). A la izquierda:
estados con L₀ = 0 que no son α^μ. Cada estado izquierdo por un doblete q = ±1 es un multiplete
vectorial. Cada estado izquierdo por un singlete q = 0 es medio hipermultiplete. Hay un solo
multiplete tensorial (B_μν y el dilatón del sector sin giro).

| Modelo | Fermiones tipo A por sector k = 1, 2, 3, 4, 5 | H = suma / 4 | V |
|---|---|---|---|
| A | 180, 360, 664, 360, 180 | 45 + 90 + 166 + 90 + 45 = **436** | **192** |
| B | 512, 244, 1024, 244, 512 | 128 + 61 + 256 + 61 + 128 = **634** | **390** |

El sector sin giro no da hipermultipletes en ninguno de los dos modelos: la fase e^{±2πi/6} de los
estados q = 0 no la puede compensar una izquierda de orden 3 o 2.

**La comprobación.** La anomalía gravitatoria de 6D con supersimetría (1, 0) pide
H − V + 29T = 273 (Green, Schwarz y West, Nucl. Phys. B 254 (1985) 327). Modelo A:
436 − 192 + 29 = 273. Modelo B: 634 − 390 + 29 = 273. **Se cumple exactamente en los dos**, y es
una comprobación fuerte de todo el cálculo: H suma cinco sectores con giro calculados por separado.

**Grupos gauge (argumento físico, clasificación de Kac de los automorfismos de orden finito).**

* A: dimensión 192 = 92 + 92 + 8. Cada E8 con τ (orden 3, interno) conserva **SO(14) × U(1)**
  (dimensión 91 + 1 = 92), y SO(8) con σ (trialidad) conserva **SU(3)** (8). Rango 7 + 1 + 7 + 1 + 2 = 18.
* B: 390 = 248 + 136 + 6. El E8 intacto, **E7 × SU(2)** (133 + 3) para el E8 con ι, y **SO(3) × SO(3)**
  para SU(3)² con −1. Rango 18.

¿Son modelos conocidos? Son orbifolds asimétricos de tipo CHL en 6D. **No los hemos identificado**
con ningún modelo concreto de la literatura, y no citamos ninguno.

## 5. R183: la forma 1²⁴ no se realiza sin desplazamientos

La cuarta forma de R165, 1²⁴ (izquierda trivial), pediría g = (1, g_R). Como g_R tiene autovalores
e^{±2πi/6} y |1 − e^{2πi/6}| = 1, el determinante det(1 − g_R) vale 1: 1 − g_R es invertible sobre
los enteros. Lo comprobamos en las dos redes (D4 con −σ y A2² con −ρ). Si g conserva Γ y es trivial
a la izquierda, (1 − g)Γ cae dentro de Γ ∩ ℝ^{0,4} = Γ_R. Entonces Γ_R* ⊂ Γ_R, es decir, Γ_R sería
una red par, unimodular y definida de rango 4. No existe ninguna, porque el rango tiene que ser
múltiplo de 8 (Serre, *A Course in Arithmetic*, cap. V). **Sin vectores de desplazamiento, 1²⁴ no
da ningún orbifold de Narain ℤ₆.**

Estado: demostración elemental con un hecho de **literatura** y una comprobación por código del
determinante.

## 6. Las hipótesis H1–H8, actualizadas

Las de R134, con lo que añade esta nota:

| | Hipótesis | Estado tras R180–R183 |
|---|---|---|
| H1 | Anomalía de la hoja de mundo (24 / 12) | sin cambios (literatura) |
| H2 | Poincaré, D ≥ 3 | sin cambios |
| H3 | GSO por flujo espectral derecho | sin cambios. En D = 6 los modelos A y B la realizan con T⁴ y rotación simpléctica |
| H4 | A3 sobre W | sin cambios. Los modelos A y B la cumplen en el sentido espectral (polinomio característico de una permutación) |
| H5 | P1 | sin cambios. A y B la cumplen con el orden izquierdo |
| H6 | C (6 divide a N_der) | sin cambios. A y B tienen derecha de orden 6, pero **no** hemos comprobado el canal a, b de pesos 1/6 y 1/3 en estos puntos de T⁴ |
| H7 | **F** | **sigue siendo necesaria**: sin F, D = 6 tiene vacíos coherentes y quirales (R180–R182). Las alternativas que la sustituyen siguen siendo las de R167: P1 para el giro completo (= F) o A2′ sobre la K3 derecha |
| H8 | primos 2 y 3 | sin cambios |

Lo que cambia en la tabla «¿qué mata la rama D = 6 sin F?» de R167:

| Candidato | Antes (R167) | Ahora |
|---|---|---|
| Quiralidad del espacio-tiempo | abierto | **No la mata** (R181: los gravitinos de la otra quiralidad se proyectan fuera en A y B) |
| Anomalías / invariancia modular | argumento físico | **No la mata** (R182: H − V + 29T = 273 en los dos modelos, ajuste de niveles en todos los sectores) |
| Forma 1²⁴ | viva | **no realizable** como orbifold de Narain ℤ₆ sin desplazamientos (R183) |

## Lo que no está hecho

* **La derecha es T⁴, no un Gepner.** Hemos usado el representante libre de la acción ℤ₆
  simpléctica (T⁴ en los puntos D4 y A2²), no los portadores Gepner (4, 4, 4) o (1, 10, 10) de
  R166. Los Gepner no son modelos de red, así que haría falta otra técnica. El mecanismo de R181
  solo usa N = 4 a la derecha y la rotación simpléctica, así que esperamos lo mismo (**idea por
  comprobar**). *Hecho después:* ver R190–R193 en
  [intrinsic-core-d6-gepner.md](intrinsic-core-d6-gepner.md) (D = 6 sobrevive; sobre Gepner ni
  siquiera hay candidatos a gravitino de la otra quiralidad).
* No hemos probado vectores de desplazamiento ni torsión discreta. Con desplazamientos, 1²⁴ podría
  existir.
* No hemos comprobado si estos puntos de T⁴ llevan el canal C (a, b con pesos 1/6 y 1/3).
* El censo de Gepner con permutaciones de campos (tarea 4 de R168) sigue pendiente.

## Siguiente paso

1. Construir la versión Gepner, con derecha (4, 4, 4) y 6A, como orbifold heterótico de Gepner, y
   repetir la cuenta de gravitinos.
2. Probar el patrón de R181 en general: los gravitinos de tipo A del sector h llevan los caracteres
   fieles de G/H ≅ ℤ_{N_L}.
3. Como ni la quiralidad ni las anomalías cierran D = 6, la hipótesis mínima que no es F con otro
   nombre sigue siendo **A2′ sobre la K3 derecha** (R167). Lo siguiente es escribirla como enunciado
   de dualidad heterótica/IIA en 6D.
