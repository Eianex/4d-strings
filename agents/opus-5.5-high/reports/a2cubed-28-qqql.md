# Contenido 28: ¿qué masa de supercompañeras pide de verdad el protón?

Tarea `a2cubed-28-qqql`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de `a2cubed-28` @ 21927a2b; `S20` viene de `a2cubed-28-rsym` @ cc0ebfb7.
Los criterios, escritos antes de calcular, están al final.

## Veredicto

**La tensión con las fuerzas se ablanda, pero nuestro mejor vacío cae por otra razón.** *Numerical, con coeficientes de orden alto al azar.*

1. **Dimensión 5 (la cuenta que decidía): sobrevive.** En `vacuum_degree6_24of25` la m_S mínima es **2·10¹⁰ GeV** de mediana, y 3·10⁹ en el mejor 10 % de los sorteos. Antes se decía 2·10¹¹–2·10¹².
2. **Dimensión 6: cae ese vacío.** Un par de tripletes de color de unos 10¹² GeV desintegra el protón él solo, en e⁺π⁰ o μ⁺π⁰, en el **98 %** de los sorteos y para toda m_S hasta 2·10¹¹ GeV.
   Tendría que pesar unas 75 veces más. Las supercompañeras no lo arreglan: harían falta 7·10¹³ GeV.
3. **El culpable es un solo par**, el más ligero. Sin él, la dimensión 5 bajaría a 10⁹ GeV y la dimensión 6 pasaría en la mayoría de los sorteos.
4. **`S20` pasa las dos pruebas con mucho margen:** m_S ≥ 3·10⁶ GeV. Su uude, de 5 a 20, solo pide 2·10⁶. Pero S20 no es un vacío terminado.
5. **El contenido 28 no cae.** Lo que falla es un vacío, y ya hay una prueba rápida para buscar otro.

| conjunto | m_S mínima por dimensión 5, GeV: mejor 10 %, mediana, peor 10 % | sorteos que pasan dimensión 6 | veredicto según los criterios |
|---|---|---:|---|
| `vacuum_degree6_24of25` | 3·10⁹, **2·10¹⁰**, 1,2·10¹¹ | **1,5 %** | dimensión 5 sobrevive; **cae por dimensión 6** |
| `parity_light_higgs_31` | 3·10¹⁰, 7·10¹⁰, 1,4·10¹¹ | 0 % | solo en la esquina; **cae por dimensión 6** |
| `S20` | 2·10⁶, **3·10⁶**, 10⁷ | 100 % | resuelta |

200 sorteos por conjunto, quarks con masas y mezcla medidas, supercompañeras y μ en m_S.

## 1. Dimensión 5

**Qué proceso es.** Un triplete pesado une dos quarks a un quark y un leptón. Quedan dos supercompañeras, que intercambian un wino o un higgsino y se vuelven quarks y leptones.

**Con qué se compara.** Las fuerzas a dos lazos quieren m_S ≤ 10¹⁰ GeV; m_t y m_h dan de 3·10⁸ a 4·10¹⁰, y hasta 2·10¹¹ con todos los errores.

| `vacuum_degree6_24of25`: parte de los sorteos con m_S mínima por debajo de | 10¹⁰ | 4·10¹⁰ | 2·10¹¹ |
|---|---:|---:|---:|
| mezcla medida | 26 % | 65 % | 98 % |
| masas y mezcla del propio modelo | 34 % | 69 % | 98 % |

**Por qué baja casi un factor 50.**

* Contaba el mayor coeficiente entre todas las familias. El que importa lleva u, d y s, y en unidades de √α′ vale unos 0,17 de mediana, no 7.
* La unidad de masa de los vevs es 1/√α′ = 1,4·10¹⁸ GeV, no 5·10¹⁷. Es la unidad con la que está escrita la condición D = 0 (g_st² = 4κ²/α′). **Las masas en GeV de `a2cubed-28` suben por eso un factor 2,7.** Con 5·10¹⁷ la mediana sería 5·10¹⁰.
* En contra juegan los factores de renormalización: juntos valen 8, no 2,5.

**Regla sencilla:** m_S mínima ≈ 1,2·10¹¹ GeV × (coeficiente de QQQL con contenido u d s, en unidades de √α′). Vale con una dispersión del 20 % cuando no domina la tercera familia.
Para 10¹⁰ GeV el coeficiente debe ser ≤ 0,08; para 4·10¹⁰, ≤ 0,3.

| qué se cambia en `vacuum_degree6_24of25` | mediana de m_S, GeV |
|---|---:|
| base | 2,1·10¹⁰ |
| solo higgsino (QQQL y uude) | 5·10⁸ |
| solo términos directos, sin tripletes | 10⁵ |
| wino en 0,1 m_S | 6·10⁹ |
| wino y μ en 0,01 m_S | 5·10⁸ |
| elementos hadrónicos −25 % / +25 % | 1,6·10¹⁰ / 2,6·10¹⁰ |
| tan β de 0,4 a 1,1 | 2,1–2,2·10¹⁰ |
| alcance de Hyper-Kamiokande en vez del límite actual | 5·10¹⁰ |

Decide siempre p → ν K⁺. **Gauginos ligeros ayudan:** el lazo es proporcional a su masa. Con winos diez veces más ligeros que m_S, el 64 % de los sorteos pasa a 10¹⁰ GeV.

**uude.** Es enorme en `vacuum_degree6_24of25`: mediana 3000 y hasta 2·10⁴. Pesa poco porque los gluinos y binos se cancelan con squarks de igual masa, y solo quedan los higgsinos con Yukawas pequeños.

## 2. Dimensión 6

**Qué proceso es.** El escalar de un triplete de color se acopla a la vez a Q Q y a u e. Intercambiarlo desintegra el protón a nivel árbol. No necesita supercompañeras, y por eso m_S no lo frena mientras sea menor que la masa del triplete.

**Regla:** M ≥ 7·10¹⁵ GeV × √(y₁ y₂), con y₁ el acoplo a Q Q e y₂ el acoplo a u e, los dos para la primera familia. Con M = 10¹² GeV hace falta y₁y₂ ≤ 2·10⁻⁸.
Un par de 10¹¹ GeV con acoplos como los Yukawas de la primera familia, 10⁻⁵ o 10⁻⁶ cada uno, sí es compatible; aquí los acoplos son de 10⁻² y 10⁻³.

| | `vacuum_degree6_24of25` | `parity_light_higgs_31` |
|---|---:|---:|
| triplete par más ligero, GeV | 10¹² (10¹¹–6·10¹²) | 2·10¹¹ |
| factor que le falta de masa | **75** (11–460) | 10 (6–28) |
| dimensión 6 sin ese triplete, factor | 0,5 (0,1–3) | 0,02 |
| dimensión 5 sin ese triplete, m_S en GeV | 9·10⁸ | 5·10¹⁰ |

* **Quién es.** En `vacuum_degree6_24of25`, la mezcla de los dos tripletes gemelos 11 y 15 con el antitriplete 202 (números de componente del motor). Los gemelos se acoplan a u e sin ningún vev y a Q Q con 3 vevs, y el 202 solo recibe masa con 6 vevs o más.
* **Manda Q Q con u e.** El otro par, Q L con u d, queda 10⁴ veces por debajo en masa equivalente.
* **Los pares impares no cuentan.** La paridad de materia les prohíbe estos acoplos: un par d impar de 10¹¹ GeV no toca el protón.
* **Bosones gauge.** En los vacíos solo quedan los del Modelo Estándar. Los estados de cuerda con carga de color y débil pesan M_s y quedan muy por debajo del límite. *Physical argument.*

**La salida que queda abierta.** Las masas de las familias de este vacío están mal, así que no es seguro cuál es «la primera». Si se elige el reparto de nombres más favorable, dejando fijo el top, el 46 % de los sorteos pasa dimensión 6 y el 44 % pasa las dos a la vez con m_S = 4·10¹⁰.
En `parity_light_higgs_31`, solo el 1 %.

## 3. S20

* **Dimensión 5:** m_S ≥ 3·10⁶ GeV. QQQL y uude aportan lo mismo, unos 2·10⁶ cada uno. Contesta la pregunta: **uude no sube m_S de forma peligrosa.** Aun subiendo 1000 veces, daría 2·10⁹.
* **Dimensión 6:** pasa con un factor 200 de margen en masa. El par sin masa casi no se acopla a Q Q; aquí su escalar pesa m_S, que es un supuesto.
* **QQQL sale menor que en su informe:** 10⁻⁵ a 6·10⁻⁵, no de 3·10⁻⁴ a 3·10⁻³. Su propio programa, con masas hasta 7 vevs y acoplos hasta 8, me da de 3·10⁻⁶ a 4·10⁻⁵. No he averiguado con qué opciones salió la tabla.
* **Aviso.** Le quedan un par d y cinco dobletes sin masa, el quark up también sin masa y cinco ecuaciones F sin resolver. Al arreglarlo pueden aparecer acoplos nuevos.

## 4. Condición para buscar vacíos

`score(d)` en [`a2cubed_28_qqql_checks.py`](../scripts/a2cubed_28_qqql_checks.py) da dos números en 0,3 s, más unos 10 s para preparar los términos con [`a2cubed_28_qqql_terms.py`](../scripts/a2cubed_28_qqql_terms.py):

* log₁₀ de la m_S mínima por dimensión 5: **se pide ≤ 10**;
* log₁₀ del factor de masa que falta por dimensión 6: **se pide ≤ 0**.

| | `vacuum_degree6_24of25` | `parity_light_higgs_31` | `S20` |
|---|---|---|---|
| puntuación | 10,2; 1,8 | 10,9; 0,9 | 6,5; −2,3 |

**Versión con órdenes**, aún más rápida, para usar dentro de un recocido. Para cada triplete, a, a′ y b son los vevs de sus acoplos a Q Q, a u e y a Q L con familias ligeras, y k los de su masa. Con vevs de 0,2:

* dimensión 6: a + a′ − 2k ≥ 2, y lo mismo con Q L y u d;
* dimensión 5: a + b − k ≥ 2 para llegar a 10¹⁰ GeV.

*Heuristic:* con vevs desiguales falla, y entonces hay que usar `score`.

**Qué hay que buscar:** que ningún triplete par pese a más de 3 o 4 vevs, salvo los que no se acoplen a Q Q. En `vacuum_degree6_24of25`, basta con dar al antitriplete 202 una masa de orden más bajo.
Con los 53 campos pares encendidos a la vez (que no es un vacío) solo pasa el 15 %, así que encender más campos no es la solución: importa cuáles.

## Qué es exacto y qué es supuesto

**Exacto (módulo):** los acoplos cúbicos. En `vacuum_degree6_24of25`, el Q Q del triplete 46 (con el doblete del top), cinco u e y cuatro u d. **Todas las masas de los tripletes y todos los Q L llevan al menos un vev.** Las masas con un solo vev son también cúbicas y exactas.

**Al azar:** el resto, con módulo de 0,5 a 1,5 y fase libre. Masas hasta 7 vevs (8 en los otros dos conjuntos) y acoplos hasta 6 (8 en S20). Un coeficiente nulo o una relación entre ellos lo cambiaría.

**Cómo se hace la cuenta:**

* Q, u, d, L y e ligeros son vectores sin masa de las matrices, rotados con las matrices de Yukawa de cada sorteo. Q y u no tienen pares pesados.
* «Mezcla medida»: los quarks up son los del modelo y los down de la izquierda se obtienen con la CKM. Los Yukawas de los higgsinos son los medidos, llevados a 10¹⁰ GeV.
* SU(2) y color completos: tres Q de la misma familia dan cero sin imponerlo.
* Fórmula de lazo y renormalización, a un lazo: [arXiv:1304.3651](https://arxiv.org/abs/1304.3651).
* Elementos hadrónicos: [arXiv:2111.01608](https://arxiv.org/abs/2111.01608), entre 0,028 y 0,16 GeV² para los canales usados.
* Límites de Super-Kamiokande, en años: ν K⁺ 5,9·10³³ ([1408.1195](https://arxiv.org/abs/1408.1195)); e⁺π⁰ 2,4·10³⁴ y μ⁺π⁰ 1,6·10³⁴ ([2010.16098](https://arxiv.org/abs/2010.16098)); μ⁺K⁰ 3,6·10³³ ([2208.13188](https://arxiv.org/abs/2208.13188)).
  En una búsqueda no encontré un límite más nuevo para ν K⁺.
* Alcance de Hyper-Kamiokande: ν K⁺ 3,2·10³⁴ y e⁺π⁰ 7,8·10³⁴ ([1805.04163](https://arxiv.org/abs/1805.04163)).

**Comprobaciones.** La estructura y el factor del término de wino salen iguales que en la ecuación de 1304.3651. La cancelación de gluinos se cumple a 4·10⁻¹⁶. La dimensión 6, a mano y sin renormalizar, da lo mismo salvo el factor 3,2 de renormalización.
El programa de `a2cubed-28-rsym` da los mismos tamaños de QQQL y uude en S20.

## Límites

* Todas las supercompañeras en m_S y squarks iguales. Con squarks de masas distintas entran los gluinos, y la m_S de la dimensión 5 subiría. No está calculado.
* Si un triplete pesa menos que m_S, su efecto se corta con M/(M² + m_S²). Es exacto para el intercambio del escalar y aproximado para el del fermión.
* Las masas de las familias del modelo no se parecen a las reales. Por eso hay dos columnas de sabor, y por eso el «cae» depende de quién sea la primera familia.
* Renormalización con las tres fuerzas interpoladas hasta 1/α = 20. No incluye los Yukawas nuevos.
* Una fracción de sorteos no es una probabilidad física.

## Registro propuesto

* **R7030** (numerical, random higher coefficients): *In vacuum_degree6_24of25 of content 28, dimension-5 proton decay in light mass eigenstates asks for superpartners above 2e10 GeV (median; 3e9 in the best tenth of draws), not 1e12.*
* **R7031** (numerical, random higher coefficients): *In the same vacuum, scalar exchange of one parity-even colour-triplet pair near 1e12 GeV exceeds the proton limit in 98 % of the draws for any superpartner mass up to 2e11 GeV; the pair must be about 75 times heavier.*
* **R7032** (numerical): *A colour triplet with couplings y1 to Q Q and y2 to u e of the first family must weigh at least 7e15 GeV times sqrt(y1 y2).*
* **R7033** (numerical, random higher coefficients): *The 20-vev set S20 of content 28 passes dimension 5 with superpartners above 3e6 GeV and dimension 6 at any mass above 2e5 GeV; its u u d e of 5 to 20 only asks for 2e6 GeV.*
* **R7034** (numerical): *Fast proton score for a vacuum of content 28: least superpartner mass from dimension 5 and missing triplet mass factor from dimension 6.*
* **R7035** (symbolic): *With D = 0 written in units of 1/sqrt(alpha'), masses of content 28 convert with g_st times 1.2e18 GeV; the 5e17 GeV used before is 2.7 times too small.*

R7030 corrige R6726 y R6744: el 10¹² GeV sale de tomar el mayor coeficiente sobre familias. R7036 a R7049 quedan sin usar.

## Siguiente paso

1. `a2cubed-28-joint`: meter `score` en la búsqueda. Primer intento: `vacuum_degree6_24of25` con un vev que dé masa al antitriplete 202 a 4 vevs o menos.
2. Alternativa: completar S20 (F = 0 desde 7 vevs, y masas para el par d y los cinco dobletes) y volver a puntuar.
3. Rehacer con 1/√α′ las masas en GeV de los otros informes del contenido 28, sobre todo el sextete y el triplete débil en el ajuste de fuerzas.

## Reproducir

`a2cubed_28_qqql_terms.py CONJUNTO SALIDA.pkl 200` (25 s; para `parity_light_higgs_31` añadir `8`; para S20, `8 8 a2cubed_28_rsym_vacua.json`; para `even`, `60 5`), después `a2cubed_28_qqql.py` (10 minutos por conjunto) y `a2cubed_28_qqql_checks.py` (1 minuto).
Datos: [`a2cubed_28_qqql.json`](../data/a2cubed_28_qqql.json) y [`a2cubed_28_qqql_checks.json`](../data/a2cubed_28_qqql_checks.json). Un proceso, menos de 1 GB. Se pasó ruff; no pytest, Lean ni GitHub Actions.

---

# Criterios, escritos antes de calcular

**Pregunta.** El intercambio de los siete tripletes de color pares da QQQL y uude. La estimación anterior (2·10¹¹–2·10¹² GeV) usa el mayor
coeficiente sobre familias. Aquí se rehace con los quarks y leptones ligeros de cada sorteo.

**Vacíos.** `vacuum_degree6_24of25` (F = D = 0 resuelto en cada sorteo) y `parity_light_higgs_31` (solo D = 0; no es un vacío supersimétrico, se usa como comparación).

**Qué se calcula en cada sorteo.** A (QQD̄), A' (u e D̄), B (QLd), B' (u d d), la matriz M de los siete pares y los términos directos. Módulo exacto en los
cúbicos; al azar entre 0,5 y 1,5 y con fase al azar en los demás. Q, u, d, L, e ligeros: vectores nulos de las matrices de masa y después
rotación con las matrices de Yukawa del mismo sorteo. Aparte, la misma cuenta con la mezcla CKM medida, porque la del modelo no tiene por qué parecerse.

**m_S mínima de un sorteo**: la menor m_S con la que todos los canales mirados (ν K⁺, e⁺π⁰, μ⁺K⁰, y los que salgan gratis) viven más que el límite
publicado, con todas las supercompañeras en m_S. Al menos 100 sorteos por vacío. Se dan la mediana, el 68 % y el mejor 10 %.
Se repite con gauginos y higgsinos más ligeros y con los errores de hadrones, para dar una banda.

**Veredicto por dimensión 5**, con supercompañeras juntas y valores centrales:

| resultado | condición |
|---|---|
| tensión resuelta | mediana ≤ 10¹⁰ GeV |
| sobrevive | mediana ≤ 4·10¹⁰, o mejor 10 % ≤ 10¹⁰ |
| solo en la esquina | mejor 10 % entre 10¹⁰ y 2·10¹¹ |
| cae ese vacío | mejor 10 % > 2·10¹¹ |

**Dimensión 6.** Escalares de los tripletes con masa² = M² + m_S². Si más del 90 % de los sorteos supera el límite para toda m_S ≤ 2·10¹¹ GeV, el vacío cae por
esto solo. Si es entre el 10 % y el 90 %, es una condición que hay que poner a la búsqueda. Bosones gauge: solo si los hay ligeros con carga de color y débil.

**Qué no puede decir esta tarea.** Los coeficientes de orden alto no se conocen; una probabilidad sobre sorteos no es una probabilidad física. Un «cae» se refiere
al vacío, no al contenido 28.
