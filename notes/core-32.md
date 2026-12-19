# R620–R625 · Barrido de los puntos con color de nivel 1: tres familias con k_Y = 5/3 dentro de un su(6)₁, pero en una fase SU(5) que no se puede romper

Registros R620–R625 (issues #589–#594; corrección de R555 comentada en #548). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-30.md](core-30.md) (R600–R605), [core-26.md](core-26.md) (R520), [core-27.md](core-27.md)
(R541) y [core-29.md](core-29.md) (R590). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_thirtytwo.py`](../src/strings4d/core_thirtytwo.py); ejecución:
[`scripts/core32_sweep.py`](../scripts/core32_sweep.py) (por etapas, con puntos de control); tabla
completa: [`tests/data/core32_sweep.json`](../tests/data/core32_sweep.json); pruebas rápidas:
[`tests/test_core_thirtytwo.py`](../tests/test_core_thirtytwo.py) (unos 2 min).

## Respuesta corta

1. **El filtro de u^c funciona como filtro, no como veredicto** (R620, R623). Barrimos todas las
   elecciones de color de nivel 1 y su(2)_L de nivel 1 en 606 lecturas (directa y
   CP-conjugada) de 41 puntos: cinco de los seis puntos de la forma equilibrada con color de nivel 1
   (R520; en el sexto el método falla) y 36 clases del censo Z6-II de R541. En 111 lecturas tres u^c ya cuestan más
   de 1,7 (descartadas en segundos). Las 486 que pasan el filtro las llevamos a la búsqueda
   completa de tres familias: 456 no tienen **ninguna** hipercarga con tres familias, 6 las tienen pero por encima de
   1,7, 20 búsquedas quedaron sin terminar a los 5 minutos (9 lecturas más no tienen tres u^c), y solo
   **cuatro lecturas, en cuatro puntos con su(6)₁ y todas con el mismo mecanismo**, dan tres
   familias dentro del presupuesto, todas con **k_Y = 5/3 exacto**.
2. **Tres familias exactas con k_Y = 5/3** (R621). En el punto D4 + E7 + E8 (y en A2 + D4 + E6 + E8,
   A2² + D4 + E6 + E8 y D4 + E8²), poniendo el color y su(2)_L **dentro del
   su(6)₁** como el Modelo Estándar dentro de SU(5): el suelo de tres familias es 5/3 y se alcanza.
   Con esa Y, el contenido neto bajo SU(3) × SU(2) × U(1)_Y es **exactamente tres familias y nada
   más**, y todos los singletes libres tienen carga eléctrica entera. Es el primer punto de todo el
   proyecto con tres familias netas exactas, sin exóticos y con k_Y dentro del presupuesto.
3. **Pero es un GUT SU(5) que no se puede romper** (R622). Y vive dentro del su(6), y todos los
   singletes del Modelo Estándar con Y = 0 son singletes de SU(5): **ningún vacío que conserve el
   Modelo Estándar rompe SU(5)** (sin Higgs en la adjunta a nivel 1, el obstáculo clásico). Para
   romperlo hay que cambiar de Y, y entonces tres familias cuestan k_Y ≥ 2197/987 ≈ 2,23 (D4 + E7 +
   E8), 2911/1329 ≈ 2,19 (D4 + E8²) u 8/3 (los otros dos). Por R580 ningún vacío lo arregla.
4. **La anomalía de R555 era un error de etiquetas** (R625). Los nodos del su(6) están guardados
   fuera del orden de la cadena de Dynkin; con la conjugación correcta, el su(6) tiene neto
   3 × (15 + 2 · 6̄): **tres familias de SU(6)**, sin anomalía. Todo el espectro pasa la prueba
   Tr q₁q₂q₃ = 0 para los U(1) no anómalos.
5. **Por qué tres u^c son caros** (R624). Demostramos k_Y ≥ 8/|P|², con
   |P|² = 3 Σ|p_i|² − Σ|p_i − p_j|² − 6 − A² (normas de los pesos, separación entre ellos, color y
   carga anómala). **Tres u^c del sector sin torcer cuestan siempre k_Y ≥ 4/3**. La cota coincide con
   el precio exacto en 269 de 597 lecturas y queda a menos del 5 % en 472.
6. **Conjetura** (R623). En todos los puntos calculados, tres familias con color y su(2)_L de nivel 1
   piden **k_Y ≥ 5/3**, y la igualdad solo se da cuando el Modelo Estándar está dentro de un SU(5)
   de un factor de nivel 1. Si es cierta, «tres familias dentro del presupuesto» quiere decir
   «GUT SU(5) de nivel 1», que no se puede romper: el presupuesto y la ruptura chocan.

| Registro | Contenido | Confianza |
|---|---|---|
| R620 | Barrido de la forma equilibrada (E6² + E7, D4 + E7 + E8, A2² + D4 + E6 + E8, A2 + D4 + E6 + E8, D4 + E8², A1 + D4 + E6 + E8) con todas las inmersiones de nivel 1: filtro de u^c y suelo de tres familias por lectura | comprobado por código (búsquedas completas; las que pasan de 5 minutos, marcadas) |
| R621 | D4 + E7 + E8 con color y su(2)_L dentro del su(6)₁ (lectura conjugada): 3 familias con k_Y = 5/3 exacto; contenido neto = exactamente 3 familias; cargas libres enteras; espectro sin anomalías; igual en A2 + D4 + E6 + E8 y A2² + D4 + E6 + E8 (lectura directa) y en D4 + E8² (lectura conjugada) | comprobado por código |
| R622 | En esos puntos SU(5) no se rompe en ningún vacío que conserve el Modelo Estándar; romperlo con tres familias cuesta k_Y ≥ 2197/987 (D4 + E7 + E8), ≥ 2911/1329 (D4 + E8²) y ≥ 8/3 (los otros dos) | comprobado por código (teorema sobre todos los pesos + búsquedas completas) |
| R623 | Barrido del censo Z6-II (36 de 83 clases con color de nivel 1): ninguna lectura con tres familias por debajo de 1,7; conjetura: tres familias con nivel 1 piden k_Y ≥ 5/3, con igualdad solo dentro de un SU(5) | comprobado por código (lo calculado) + idea por comprobar (la conjetura) |
| R624 | Cota de Cauchy–Schwarz para tres u^c: k_Y ≥ 8/|P|² con |P|² = 3Σ|p_i|² − D − 6 − A²; tres u^c sin torcer cuestan ≥ 4/3 | demostrado (álgebra lineal) + comprobado por código en todas las lecturas |
| R625 | Corrección de R555: el su(6)₁ de D4 + E7 + E8 tiene neto 3 × (15 + 2 · 6̄), sin anomalía; la anomalía de R555 venía de conjugar invirtiendo etiquetas fuera del orden de la cadena | comprobado por código |

## 1. Lo básico

**Qué buscamos.** Una hipercarga Y es una dirección del espacio de cargas (la subálgebra de Cartan)
que conmuta con el color su(3)_c y con el su(2)_L débil y es ortogonal al U(1) anómalo
(Tr Y = 0). Cada estado quiral de peso p tiene carga Y = p · Y. Su normalización es
k_Y = 2|Y|²: con las raíces de longitud² 2, la hipercarga de SU(5) da k_Y = 5/3. Los datos de los
tres acoplamientos piden k_Y entre ≈ 1,26 y ≈ 1,7 (el **presupuesto**, price-budget.md). «f
familias» quiere decir que los cinco índices con signo n_Q, n_u, n_d, n_L, n_e son ≥ f (R501: cada
pareja conjugada puede ganar masa y se resta).

**El suelo exacto (core-30).** Para cada punto, el mínimo de k_Y con f familias es un mínimo
sobre una familia finita de «planos» (conjuntos de igualdades «el multiplete s tiene la carga del
Modelo Estándar»), y una ramificación y poda completa lo encuentra sin tolerancias en el valor
final. Lo usamos tal cual (`core_thirty.floor`).

**El filtro rápido de u^c (R601).** En el punto E7, tres antiquarks u^c = (3̄, 1) con Y = −2/3
cuestan ellos solos 430/249 ≈ 1,73 > 1,7. Exigir solo n_u ≥ 3 es mucho más barato que la búsqueda
completa (segundos) y da una cota inferior: si tres u^c ya cuestan más de 1,7, el punto no puede
dar tres familias dentro del presupuesto, sea cual sea el resto.

**Color de nivel 1.** Un factor gauge de nivel 1 que contenga un A2 de raíces largas da un color
su(3) de nivel 1: su(n ≥ 3), so(n ≥ 7) y e6,7,8. Los sp(2n) no sirven: su su(3) de raíces cortas
tiene nivel 2. Como el espectro quiral es invariante bajo el grupo de Weyl de g0 y todos los A2 de
raíces de un factor simplemente enlazado son conjugados, basta un A2 por factor. Para su(2)_L
probamos una raíz larga (nivel 1) de cada factor que conmute con el color, también **dentro del
mismo factor** del color (el caso «SU(5)»: su(3) × su(2) ⊂ su(5) ⊂ su(6)).

## 2. R620: el barrido

**Qué puntos.** Dos familias de puntos con espectro calculable:

* **Forma equilibrada 1⁷2⁻⁵3⁻⁵6⁷** (R520): el punto E7 (E6² + E7, plano B3 de Gepner) y los cinco
  puntos con B3 = A2(−2), que se distinguen por el plano de B2 (D4 + E7 + E8, A2² + D4 + E6 + E8,
  A2 + D4 + E6 + E8, D4 + E8², A1 + D4 + E6 + E8). Encontramos un plano de B2 por clase barriendo los
  151 planos de B2 con B3 fijo (unos 80 s). Espectro sin χ (core-21) con la forma invariante, como
  core-30; cada uno tarda de 10 a 30 minutos.
* **Censo Z6-II** (R541): las 110 clases de sistemas de raíces, reconstruidas como en R590. Para
  cada clase calculamos g0 con niveles en un representante. **83 clases** (1,64 millones de los 6,8
  millones de puntos) tienen un factor de nivel 1 con un A2 de raíces largas: su(4)₁, su(6)₁,
  so(7)₁, so(8)₁ o so(10)₁. Para cada una buscamos el primer marco de core-17 que sea consistente:
  cuentas enteras en todos los sectores torcidos, t_A central (Green–Schwarz) y sin anomalía cúbica
  en ningún factor no abeliano (en c14, por ejemplo, el primer marco falla y vale el (0, 1)). El
  espectro tarda de 3 a 15 minutos por clase con la máquina compartida. **Calculamos 36 de las
  83**; las demás quedan para la siguiente sesión (lista en la sección 7).
* El punto su(4)₁ de Z6-I ya estaba en core-30 (R603); Z6-I no tiene más puntos con color de nivel
  1 dentro de las cotas de core-22.

**Inmersiones.** En cada punto, color = un A2 de raíces largas de cada factor de nivel 1; su(2)_L =
una raíz larga de cada factor de nivel 1 que conmute con el color (una por factor si es otro factor,
porque su grupo de Weyl las relaciona; todas si es el mismo factor). Cada inmersión se lee de dos
maneras (directa y CP-conjugada).

**Resultados por punto** (lecturas = inmersiones × 2; «pasan» = tres u^c cuestan ≤ 1,7):

| punto | g0 (factores de nivel 1 con color) | lecturas | u^c más barato | pasan el filtro | tres familias ≤ 1,7 |
|---|---|---|---|---|---|
| A2+D4+E6+E8 | su(6)₁, su(3)₁ | 10 | 4/3 ≈ 1,33 | 8 | **(0, 0)/(0, 4) directa: 5/3** (1 sin terminar) |
| A2²+D4+E6+E8 | su(6)₁, su(3)₁ | 10 | 4/3 ≈ 1,33 | 8 | **(0, 0)/(0, 4) directa: 5/3** |
| D4+E7+E8 | su(6)₁, su(3)₁³ | 34 | 520/399 ≈ 1,30 | 24 | **(0, 0)/(0, 3) conjugada: 5/3** (2 sin terminar) |
| D4+E8² | su(6)₁², su(3)₁ | 28 | 320/249 ≈ 1,29 | 24 | **(1, 0)/(1, 2) conjugada: 5/3** (4 sin terminar) |
| E6²+E7 | su(3)₁² | 32 | 176/129 ≈ 1,36 | 14 | ninguna |
| c14 | su(4) | 6 | 3464/1731 ≈ 2,00 | 0 | ninguna |
| c15 | su(4) | 4 | 2440/1419 ≈ 1,72 | 0 | ninguna |
| c16 | su(4) | 6 | 644/255 ≈ 2,53 | 0 | ninguna |
| c17 | su(4) | 6 | 644/255 ≈ 2,53 | 0 | ninguna |
| c19 | su(4), su(4) | 16 | 488/357 ≈ 1,37 | 16 | ninguna |
| c26 | su(4), su(4) | 28 | 11/8 ≈ 1,38 | 27 | ninguna |
| c27 | su(4), su(4) | 20 | 296/213 ≈ 1,39 | 17 | ninguna |
| c32 | su(4), su(4) | 4 | 232/165 ≈ 1,41 | 4 | ninguna |
| c33 | su(4) | 12 | 2096/1263 ≈ 1,66 | 8 | ninguna |
| c34 | so(7), su(6) | 14 | 202/147 ≈ 1,37 | 10 | ninguna |
| c35 | su(4) | 4 | 1160/579 ≈ 2,00 | 0 | ninguna |
| c36 | su(4) | 4 | 1160/579 ≈ 2,00 | 0 | ninguna |
| c37 | so(7), su(6) | 14 | 56/41 ≈ 1,37 | 10 | ninguna |
| c38 | su(4) | 2 | 116/39 ≈ 2,97 | 0 | ninguna |
| c39 | su(4) | 2 | 116/39 ≈ 2,97 | 0 | ninguna |
| c40 | so(7), su(6) | 14 | 304/219 ≈ 1,39 | 10 | ninguna |
| c41 | su(4) | 4 | 20/3 ≈ 6,67 | 0 | ninguna |
| c42 | so(7), su(6) | 14 | 304/219 ≈ 1,39 | 10 | ninguna |
| c43 | su(4) | 4 | 20/3 ≈ 6,67 | 0 | ninguna |
| c46 | su(4), su(4) | 4 | 232/165 ≈ 1,41 | 4 | ninguna |
| c50 | so(8), su(6) | 22 | 202/147 ≈ 1,37 | 19 | ninguna |
| c51 | su(4), su(4) | 16 | 80/57 ≈ 1,40 | 15 | ninguna |
| c53 | so(8), su(6) | 22 | 26/21 ≈ 1,24 | 22 | ninguna |
| c54 | so(8), su(6) | 22 | 304/219 ≈ 1,39 | 19 | ninguna |
| c55 | so(8), su(6) | 22 | 304/219 ≈ 1,39 | 18 | ninguna |
| c57 | su(4) | 8 | 140/111 ≈ 1,26 | 8 | ninguna (1 sin terminar) |
| c59 | su(4) | 16 | 31/27 ≈ 1,15 | 16 | ninguna (1 sin terminar) |
| c61 | su(4) | 16 | 140/111 ≈ 1,26 | 16 | ninguna (2 sin terminar) |
| c63 | su(4) | 8 | 140/111 ≈ 1,26 | 8 | ninguna (1 sin terminar) |
| c71 | su(4) | 14 | 6832/4497 ≈ 1,52 | 10 | ninguna |
| c75 | so(7), su(6) | 14 | 172/141 ≈ 1,22 | 14 | ninguna (3 sin terminar) |
| c77 | su(4), su(4) | 16 | 40/33 ≈ 1,21 | 15 | ninguna (1 sin terminar) |
| c79 | so(8), su(4) | 24 | 32/29 ≈ 1,10 | 22 | ninguna |
| c83 | so(8), su(6) | 22 | 172/141 ≈ 1,22 | 22 | ninguna (3 sin terminar) |
| c90 | so(10), su(6) | 34 | 79/60 ≈ 1,32 | 34 | ninguna |
| c93 | so(10), su(6) | 34 | 76/69 ≈ 1,10 | 34 | ninguna (1 sin terminar) |

Lectura de la tabla:

* El filtro descarta en segundos 111 de 606 lecturas. En el punto E7, en todas las
  lecturas directas tres u^c cuestan 430/249 (R601) o no existen.
* Pasar el filtro no basta: casi todas las lecturas que lo pasan **no tienen ninguna hipercarga con
  tres familias** (la búsqueda completa termina sin planos válidos, normalmente en menos de un
  segundo). Falla otro tipo: típicamente no hay tres (3, 2) con Y = 1/6 compatibles con los demás.
* Las únicas lecturas con tres familias por debajo de 1,7 son las del su(6)₁ (secciones 3 y 4),
  todas con 5/3 exacto. Algunas lecturas Z6-II tienen tres familias, pero más caras (c79 y c90:
  13/6 ≈ 2,17; c59: 53/24 ≈ 2,21; c57 y c63: 73/18 ≈ 4,06; c77: 95/12 ≈ 7,9).

Confianza: **comprobado por código** (cada suelo, búsqueda completa en coma flotante con el óptimo
reverificado en racionales). Las búsquedas que pasan de 5 minutos se cortan y se marcan como «sin
terminar». Hipótesis: espectros sin χ (forma equilibrada) y marcos de core-17 (Z6-II), un marco por
clase y un representante por clase.

## 3. R621: tres familias exactas con k_Y = 5/3 en el punto D4 + E7 + E8

**El punto.** D4 + E7 + E8 es el punto de la forma equilibrada 1⁷2⁻⁵3⁻⁵6⁷ con el plano de B3 igual
al átomo A2(−2) y el de B2 igual a A1(−1)² (R520, core-trinification). Su grupo es
su(6)₁ + su(3)₁³ + su(2)₁ + su(2)₃ + u(1)'s. core-30 (R605) estudió el color en los su(3)₁ y
encontró que tres familias son imposibles. Aquí ponemos **el color y su(2)_L dentro del su(6)₁**:
en la cadena de Dynkin de su(6), color = dos nodos vecinos y su(2)_L = un nodo extremo, separados
por un nodo. Es exactamente como el Modelo Estándar se sienta dentro de SU(5) ⊂ SU(6).

**El resultado.** En la lectura CP-conjugada, la búsqueda completa da

  suelo de 3 familias = **5/3 exacto**, índice (3, 3, 3, 3, 3), y se alcanza.

Con esa Y:

* el contenido neto bajo SU(3) × SU(2) × U(1)_Y es **exactamente tres familias del Modelo Estándar
  y nada más** (ningún exótico neto con carga del Modelo Estándar);
* todos los singletes de color libres (sin grupos ocultos) tienen **carga eléctrica entera**
  (0, ±1; los dobletes tienen Y = −1/2, es decir Q = 0 o −1). No hay cargas fraccionarias libres,
  así que el suelo con carga cuantizada también es 5/3;
* Y vive **entera dentro del Cartan de su(6)**: es la hipercarga de un SU(5) ⊂ SU(6), y por eso
  k_Y = 5/3 sale sin ajustar nada (como en SU(5), donde 3 · 1/9 + 2 · 1/4 = 5/6 y 2 · 5/6 = 5/3).
  Con el lenguaje de SU(6) las familias son las de 15 + 6̄ + 6̄ (bajo SU(5): 15 = 10 + 5 y
  6̄ = 5̄ + 1, así que 15 + 2 · 6̄ = 10 + 5̄ + (5 + 5̄) + 2 · 1: una familia más un par vectorial).

Las demás lecturas del mismo punto: una familia con k_Y = 7/6 (directa), dos con k_Y = 5/3
(conjugada, con índice 3, 3, 7, 7, 3), y con su(2)_L en un su(3)₁ (fuera del su(6)): dos familias
con 4811/3441 ≈ 1,40 y ninguna con tres.

**¿Es consistente el espectro?** Usamos el espectro sin χ (método de core-21) que core-30
recalculó con su forma invariante (`core30_trinification.json`). core-28 (R555) había dicho que en
este punto el su(6) salía anómalo (6 · 6̄ + 10 · 15̄ netos) y había dejado el espectro como «no
establecido». Lo comprobamos de forma directa: para direcciones aleatorias x, z, u del Cartan con
Tr q = 0, **Tr (q·x)(q·z)(q·u) = 0 exactamente** (aritmética racional). Esto incluye las anomalías
cúbicas de todos los factores no abelianos (su(6) incluido) y las de todos los U(1) no anómalos. El
espectro de core-30 está libre de anomalías. Control: el punto E7 da lo mismo. La anomalía de R555 no
aparece en esta copia del espectro; abrimos un issue para aclararlo (no cambiamos R555).

Confianza: **comprobado por código** (búsqueda completa y reverificación exacta; prueba
`test_r621_*`). Hipótesis: el espectro sin χ con las clases de helicidad de Gepner (R431), que en
este punto ya no tiene la anomalía de R555.

## 4. R622: la fase SU(5) no se puede romper con k_Y ≤ 1,7

**El problema.** Con la Y de 5/3, el grupo que sobrevive a cualquier vacío que conserve
SU(3) × SU(2) × U(1)_Y contiene más que el Modelo Estándar. Para romper un generador gauge E_β hace
falta un vev en un estado de peso w con w · β ≠ 0. Los vevs que conservan el Modelo Estándar y las
familias tienen que ser singletes de SU(3) × SU(2) con Y = 0.

**El teorema (comprobado).** En el punto D4 + E7 + E8 con la Y de 5/3, **los 238 pesos singletes del
Modelo Estándar con Y = 0 son ortogonales a las 10 raíces positivas del su(5)** (las 4 del Modelo
Estándar y las 6 «leptoquark» X, Y). La materia de nivel 1 de su(6) es minúscula (6, 15, 20 y sus
conjugadas), así que producto cero quiere decir singlete de ese su(2). Conclusión: **ningún vacío
que conserve SU(3) × SU(2) × U(1)_Y rompe SU(5)**. Es el análogo exacto de la obstrucción de
Pati–Salam de R593, y es lo que se espera en general: con nivel 1 no hay Higgs en la adjunta, y en
las representaciones 5, 10, 15, … de SU(5) ningún componente singlete del Modelo Estándar con Y = 0
deja de ser singlete de SU(5) (literatura: Font, Ibáñez y Quevedo, Nucl. Phys. B345 (1990) 389;
Lewellen, Nucl. Phys. B337 (1990) 61; no releídos).

**Con otra Y.** Romper SU(5) exige poner Y = 0 en algún singlete del Modelo Estándar cargado bajo
las raíces leptoquark. Hay cinco multipletes así. Para cada uno, la búsqueda completa con esa
igualdad añadida da como mínimo

  k_Y ≥ **2197/987 ≈ 2,23** con tres familias (cuatro casos; el quinto, 217/36 ≈ 6,0).

Así que **ninguna hipercarga con tres familias y k_Y ≤ 1,7 deja romper SU(5)** en este punto. Por
R580, ningún vacío lo arregla. Las dos salidas son: aceptar k_Y ≈ 2,23 (fuera del presupuesto) o
romper SU(5) a la escala de la cuerda por otro mecanismo (líneas de Wilson discretas, que este
punto racional no tiene).

**Vacíos que conservan la fase SU(5).** Sí existen. El programa lineal de Fayet–Iliopoulos (FI)
con vevs en singletes del Modelo Estándar con Y = 0 y sin dos vevs en el mismo multiplete da 794
vértices D-planos distintos (búsqueda aleatoria, no exhaustiva). En 623, su(6) queda entero; en
171, su(6) → su(5) × u(1). Ninguno rompe SU(5), como dice el teorema. La planitud F con la regla
gauge no la cumplen los tres vértices que miramos. Con supersimetría habría que buscar más; sin
supersimetría espacio-temporal (que no exigimos) la planitud F no es una condición.

**Acoplamientos.** Con SU(5) sin romper no hay evolución del Modelo Estándar que comparar: los tres
acoplamientos son uno solo hasta la escala donde SU(5) se rompa. Si se rompiera a la escala de la
cuerda con k_Y = 5/3 y k₃ = k₂ = 1, la evolución sería la de R545 (sin²θ_W ≈ 0,216 con el MSSM,
α_s ≈ 0,21–0,24): el desfase conocido entre la escala de la cuerda y la de unificación.

Confianza: **comprobado por código** (el teorema de las raíces es exacto sobre todos los pesos; las
cinco búsquedas son completas; prueba `test_r622_su5_cannot_break`). Hipótesis: como R621.

**Los otros dos puntos con su(6)₁.** En A2 + D4 + E6 + E8 y A2² + D4 + E6 + E8 pasa lo mismo, en la
lectura directa: tres familias con k_Y = 5/3 exacto, contenido neto exactamente tres familias,
cargas libres enteras, Y dentro del su(6) y las 6 raíces leptoquark intactas en todo vacío que
conserve el Modelo Estándar. Romper SU(5) con tres familias cuesta allí k_Y ≥ **8/3**. Sus espectros
también pasan la prueba Tr q₁q₂q₃ = 0. 

**D4 + E8² (barrido nuevo).** El cuarto punto con su(6)₁ (aquí hay dos) repite el mecanismo, en la
lectura conjugada con color y su(2)_L dentro del segundo su(6)₁: tres familias con k_Y = 5/3
exacto (índice 3, 3, 3, 3, 3), contenido neto exactamente tres familias, cargas libres enteras
(0, ±1 y dobletes con Y = −1/2), las 6 raíces leptoquark intactas en todo vacío que conserve el
Modelo Estándar, y el espectro pasa Tr q₁q₂q₃ = 0. Romper SU(5) con tres familias cuesta
k_Y ≥ **2911/1329 ≈ 2,19** (cinco multipletes candidatos; el más barato, búsqueda completa).

## 5. R624: por qué tres u^c son caros

**La cota de Cauchy–Schwarz (demostrada).** Sean p₁, p₂, p₃ los pesos (en la red) de tres
multipletes u^c = (3̄, 1) distintos con carga −2/3. Sumando las tres condiciones,
Y · (p₁ + p₂ + p₃) = −2. Por la desigualdad de Cauchy–Schwarz,
2 = |Y · P| ≤ |Y| |P|, donde P es la parte de p₁ + p₂ + p₃ en el espacio donde vive Y. Como
k_Y = 2|Y|²:

  **k_Y ≥ 8 / |P|².**

Y |P|² se calcula con tres números (identidad exacta):

  |P|² = 3 (|p₁|² + |p₂|² + |p₃|²) − D − 6 − A²,

* **|p_i|²**: la longitud de cada peso. Un estado sin masa cumple |p|² ≤ 2; los estados sin torcer
  (raíces de la red) tienen |p|² = 2 y los torcidos menos (por la energía del vacío torcido).
* **D = Σ_{i<j} |p_i − p_j|²**: lo separados que están los tres pesos entre sí.
* **6** es la parte de color: los tres tienen la misma componente de color c (el peso más alto del
  3̄), con |c|² = 2/3, y |3c|² = 9 · 2/3 = 6.
* **A²**: la carga anómala de los tres juntos (la condición Tr Y = 0 la quita del espacio de Y).

**Consecuencia: tres u^c del sector sin torcer cuestan k_Y ≥ 4/3.** Dos raíces distintas de una red
par cumplen |p_i − p_j|² ≥ 2, así que D ≥ 6 y |P|² ≤ 3 · 6 − 6 − 6 = 6, de donde k_Y ≥ 8/6 = 4/3.
Se alcanza en D4 + E7 + E8 (tres raíces con productos 1 entre sí y A = 0). Para bajar de 4/3 hacen
falta estados torcidos, más cortos pero **más juntos** (D pequeño).

**Para el presupuesto.** k_Y ≤ 1,7 exige |P|² ≥ 8/1,7 ≈ 4,71. Con normas casi máximas
(Σ|p|² ≈ 6) eso deja D + A² ≤ 12 − 4,71 ≈ 7,29: los tres u^c tienen que estar **apiñados** y con
poca carga anómala neta. En el punto E7 (lectura directa, la de core-30) los tres u^c más baratos
tienen Σ|p|² = 23/4, D = 23/4, A² = 32/45: |P|² = 69/4 − 23/4 − 6 − 32/45 = 431/90, y la cota
8 · 90/431 = 720/431 ≈ 1,67; el precio exacto es 430/249 ≈ 1,73. **Lo que lo empuja fuera es la
carga anómala**: sin Tr Y = 0 la cota bajaría a 16/11 ≈ 1,45.

**Multiplicidades.** Si un multiplete u^c aparece con multiplicidad m ≥ 2 (por ejemplo, en varios
puntos fijos), cuenta m veces en n_u. Entonces el plano óptimo puede usar solo k = 1 o 2 filas
distintas, y la cota general es

  k_Y ≥ (8k²/9) / |P|²,  |P|² = k Σ|p_i|² − Σ_{i<j}|p_i − p_j|² − (2/3)k² − A².

Con k = 1 (un u^c con multiplicidad 3) el mínimo posible es 2/3, el suelo de un solo estado de R581.

**En los datos** (597 lecturas con tres u^c posibles):

* la cota es **exacta** (igual al precio) en 269 lecturas, a menos del 5 % en 472 y a menos
  del 20 % en 547. El precio de tres u^c lo fijan casi siempre tres números de la red: las normas,
  la separación y la carga anómala;
* 298 de las lecturas usan tres u^c distintos del sector sin torcer, y su precio mínimo es
  **exactamente 4/3**, como dice el teorema;
* el precio más bajo de todo el barrido es 76/69 ≈ 1,10 (en c93), con dos u^c sin torcer y uno torcido: por
  debajo de 4/3 siempre hay al menos un estado torcido;
* de las lecturas que pasan el filtro (u^c ≤ 1,7), 291 de 486 usan tres u^c sin torcer.

**Conjetura (R623).** En los 41 puntos calculados, el suelo de tres familias con color y
su(2)_L de nivel 1 nunca baja de **5/3**, y vale 5/3 solo cuando el color y su(2)_L están dentro de
un su(5) de un mismo factor de nivel 1 (los cuatro puntos con su(6)₁ de las secciones 3 y 4). Con dos
familias sí hay valores por debajo (18/11 en R605, 4811/3441 ≈ 1,40 aquí), así que el 5/3 es propio de
tres familias. Para Z6-II la conjetura se apoya en 36 de 83 clases. Una forma de atacarla: el
precio de las familias completas combina la cota de los u^c (≥ 4/3 sin torcer) con la de los e^c y
los Q en el mismo Y; la igualdad 5/3 es la de SU(5), donde las tres cotas se saturan a la vez.

Confianza: la cota y la identidad, **demostradas** (álgebra lineal elemental) y comprobadas por
código en cada punto (prueba `test_r624_cauchy_schwarz_anatomy`); la conjetura de R623, **idea por comprobar** (vale en todos los puntos calculados).

## 6. Qué es conocido y qué es nuestro

**Conocido:** k_Y y su papel (Ibáñez, Phys. Lett. B318 (1993) 73; Dienes, Phys. Rep. 287 (1997)
447, hep-th/9602045); que los GUT de nivel 1 no tienen Higgs en la adjunta (Font, Ibáñez y Quevedo,
Nucl. Phys. B345 (1990) 389; Lewellen, Nucl. Phys. B337 (1990) 61); SU(6) como grupo de
unificación con familias 15 + 6̄ + 6̄ (textos de GUT; no releídos).

**Nuestro:** el barrido con el filtro de u^c, las tres familias exactas en el su(6)₁ de los puntos
con B3 = A2(−2), la comprobación de anomalías del espectro, la obstrucción a romper SU(5) con
k_Y ≤ 1,7 y la cota de Cauchy–Schwarz para tres u^c.

## 7. Lo que no está hecho

* **Censo Z6-II incompleto**: 36 de las 83 clases con color de nivel 1. Faltan (c48 ya está en core-30: tres familias con 239/30): c44, c48, c49, c52, c56, c58, c60, c62, c64, c65, c66, c67, c68, c69, c70, c72, c73, c74, c76, c78, c80, c81, c82, c84, c85, c86, c87, c88, c89, c91, c92, c94, c95, c96, c97, c98, c99, c100, c101, c102, c103, c104, c105, c106, c107, c108, c109.
  El cálculo es mecánico (`python scripts/core32_sweep.py build <clases>`, luego `filter` y
  `floors`), unos 5–15 minutos por clase.
* **A1 + D4 + E6 + E8**: el método sin χ falla una comprobación interna en este punto (dos intentos,
  unos 30 minutos cada uno); no tenemos su espectro.
* **Búsquedas cortadas**: las búsquedas de tres familias que pasan de 5 minutos se marcan «sin
  terminar» (20 lecturas). En los puntos equilibrados, todas tienen el color y su(2)_L en
  factores distintos (no en el mismo su(5)); por la conjetura no deberían bajar de 5/3, pero no está
  comprobado.
* **Suelos de una y dos familias** en las lecturas del barrido: solo los calculamos en algunos
  puntos (la tabla de datos los lleva donde existen).
* **Romper SU(5) fuera del punto racional**: líneas de Wilson discretas o un modelo vecino del espacio
  de móduli en el que el su(6)₁ ya no esté. Cualquier vev de un estado del espectro está cubierto por
  R622; una línea de Wilson no.
* **Higgs y Yukawas** en la fase SU(5): no los miramos (sin romper SU(5) no hay Modelo Estándar
  ligero que estudiar).

## Siguiente paso

1. Terminar el censo Z6-II con el mismo guion (las clases que faltan, sobre todo las de su(6)₁ y
   so(10)₁) y comprobar la conjetura de R623 en todas.
2. Buscar en el espacio de móduli de la forma equilibrada un punto **vecino** de D4 + E7 + E8 donde
   el su(6)₁ se rompa geométricamente a SU(3) × SU(2) × U(1) (deformando el plano de B3 o B2 fuera
   del átomo): es la versión «sin Higgs» de romper SU(5), y el índice de tres familias, al ser
   topológico, podría sobrevivir. Hay que comprobar que la Y que queda sigue en 5/3.
3. Intentar demostrar la conjetura «tres familias ⇒ k_Y ≥ 5/3» con la cota de Cauchy–Schwarz de
   R624 aplicada a la vez a Q, u^c y e^c.
