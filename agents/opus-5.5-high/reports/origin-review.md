# Revisión adversarial del origen: ¿los quarks observados caben solo en D = 4?

`opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs R8380 a R8390, solo propuestas. Revisa [origin.md](origin.md), [origin-2.md](origin-2.md) y [origin-3.md](origin-3.md), que no escribí yo. Código propio, sin usar el suyo.

## Veredicto

**El teorema se mantiene, pero solo con una frase concreta como dato: «a igual mano, la fuerza débil distingue el quark del antiquark».** Con esa frase, D = 4 sale por dos caminos míos independientes. Sin ella, cae.

1. **Lo que se rompe.** Lo observado se puede decir de otra forma: «una mano del quark siente la fuerza débil y la otra no, y el color no distingue manos». En D = 4 las dos frases son la misma. En D = 6 y D = 10 no lo son, y esta segunda **se cumple en cuerdas heteróticas sin taquiones**. Lo más llamativo es que una es la conocida SO(16) × SO(16) de diez dimensiones: tiene 4 dobletes de quarks netos de una mano, 8 singletes con color de la otra y ningún exceso de color. *Recuento exacto.*
2. **Una corrección.** R8301 decía que con esa segunda frase solo sobrevive D = 6. También sobrevive D = 10.
3. **Los tres colores no pintan nada especial.** El argumento da lo mismo para 3, 4, 5… colores. Solo separa «dos colores» de «tres o más». Con dos colores y sin leptones, D = 8 encaja y D = 4 no.
4. **Cuánto es recuento.** De las cinco dimensiones pares, la elección de la frase elimina tres (2, 6 y 10). La cuerda solo elimina una, D = 8, y lo hace por la cancelación de anomalías.

Sigue siendo compatibilidad. No selecciona D = 4 dinámicamente, y las cargas se midieron en cuatro dimensiones.

## La tabla: dimensión frente a colores y fuerza débil

Notación: (3,2)₊ es un triplete de color y doblete débil de mano +. Una «familia» es Q y L de una mano, y u, d, e, ν de la otra, con N_c colores. Cada casilla dice si la ley de sumas de carga lo permite, y con qué niveles (color, débil, hipercarga).

| materia, sin nada más | D = 2 | D = 4 | D = 6 | D = 8 | D = 10 |
|---|---|---|---|---|---|
| familia, N_c = 2 | no | **sí** | sí, (4, 1, 4) | no | no |
| **familia, N_c = 3** | no | **sí** | sí, (3, 1, 3) | no | no |
| familia, N_c = 4 | no | **sí** | no: pide nivel 12/5 | no | no |
| familia, N_c = 5 | no | **sí** | color 2, débil 1 | no | no |
| familia, N_c = 11 | no | **sí** | color 1, débil 1 | no | no |
| quarks sin leptones + U(1) bariónico, N_c = 2 | no | no | color 6, débil 1 | **sí, color 6, débil 1** | no |
| lo mismo, N_c ≥ 3 | no | no | color 12/N_c, débil 1 | no | no |
| débil SU(M) con M ≥ 3 y leptones, N_c ≥ 2 | – | **sí** | – | no | – |
| color SU(2), débil SU(3) o SU(4), sin leptones | – | no | – | **sí, niveles 6 y 1** | – |
| *¿distingue quark de antiquark a igual mano?* | *nunca* | *sí* | *nunca* | *sí* | *nunca* |

*Simbólico*, con fracciones exactas en puntos al azar. «–» quiere decir no calculado. Comprobé N_c de 1 a 12 en las filas con fuerza débil SU(2), y N_c y M de 2 a 5 en las de SU(M).

**Cómo se lee.**

- **Columna D = 4:** toda familia completa cabe, con cualquier N_c ≥ 2. El 3 no destaca.
- **Columna D = 8:** falla siempre que color o fuerza débil tengan antipartícula distinta (SU(3) o más) y las anomalías de D = 4 estén canceladas. Es una coincidencia de recuento: la primera suma no nula de una familia es la quinta, y en D = 8 la anomalía es justo la suma de grado D/2 + 1 = 5.
- **Columna D = 6:** los niveles son color = 12/(N_c + 1) e hipercarga = 1 + 6/N_c. El de color solo es entero para **N_c = 2, 3, 5 y 11**. Es el único sitio donde el número de colores importa, y tampoco elige el 3.

**Si se admiten leptones extra**, la segunda frase cabe también en D = 10, y la ley no la prohíbe en D = 2. No he construido un ejemplo en D = 2.

### La regla corta

Llamo d al grado de la primera suma de cargas no nula de la materia. Sin gravitinos netos, existe solo si

    d = D/2 − 1   o   d ≥ D/2 + 3

| d | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 9 o más, impar |
|---|---|---|---|---|---|---|---|---|
| dimensiones | 4 | 6 | 8 | 2, 10 | **4** | 2, 6 | 4 y 8 | 4 y 8 |

Una familia tiene d = 5 contada con la primera frase y d = 2 contada con la segunda. De ahí salen D = 4 y D = 6. Materia con d = 7, por ejemplo espinores netos de SO(14), cabría igual de bien en D = 4 y en D = 8.

## Los contraejemplos

**1. D = 10, SO(16) × SO(16), sin taquiones ni supersimetría.** Sus fermiones son (128,1) y (1,128) de una mano y (16,16) de la otra (contenido leído en arXiv:hep-th/9707160, ec. 2.10). Tomo el color en tres planos del primer SO(16) y la fuerza débil en otros dos. El recuento con color da:

    4 (3,2)₊  +  8 (3,1)₋,   y ningún triplete neto si no se mira la fuerza débil

Eso son cuatro familias de quarks, mitad doblete y mitad singletes. Los leptones no son los nuestros: sobran dobletes de la mano contraria, y en total el exceso de dobletes es cero. No he buscado una hipercarga.

**2. D = 6, sin taquiones ni supersimetría, todo a nivel 1.** Giro de orden 3 de un toro T⁴, una línea de Wilson, y el desplazamiento de orden 2 de SO(16) × SO(16). Grupo SO(8) × SU(4) × SU(4) × SU(3) × U(1)⁴. Con el color en SO(8) y la fuerza débil en un SU(4):

    4 (3,2)₊  +  8 (3,1)₋,   sin ningún otro exceso con color

El exceso total de dobletes es 48 = 12 · 4, como pide la ley; los quarks ponen 12 y los otros 36 no llevan color. En un sorteo acotado (100 s) salieron 49 modelos sin taquiones, de 17 clases, y el patrón aparece en varias, con 2, 4 u 8 dobletes de quarks (8 con el color a nivel 2). *Numérico, multiplicidades exactas.* Es a nivel árbol. No he encontrado las familias exactas a niveles (3, 1, 3).

**3. D = 8 con dos colores.** En SU(9) × SU(9) × U(1)², que ya estaba en R8224, tomo un SU(2) de color en un SU(9) y otro débil en el segundo. Quedan tres (2,2) netos con carga U(1) no nula. Quark y antiquark se distinguen por esa carga, y el color SU(2) no puede distinguir manos. Así que el teorema 1 de origin-2 necesita un color con representación compleja, es decir **N_c ≥ 3**.

**Lo que no pude romper.** Con la primera frase, color SU(3) sin exceso y ningún exótico neto, no hay salida en D = 8. Rehíce la ley A₃ · k₂ = 12 N y sale igual.

## Comparación con sus demostraciones

La derivación de abajo (A0) se escribió y se subió **antes** de abrir los informes. Lo que coincide: el peso 13 − D/2 + n, el papel de E₂ como campo B, que los taquiones no entran, que basta la supersimetría de la superficie, la restricción de nivel para SO(10), el contraejemplo 4 (3,2) + (3̄,3) + 5 (3̄,1) y los niveles (3, 1, 3) en D = 6.

Diferencias:

| tema | ellos | yo |
|---|---|---|
| D = 2, 6, 10 | «el peso sería 17, 15 o 13, y no hay formas» | esas sumas son cero por CPT, antes de hablar de formas. La conclusión de R8343 mezcla dos razones distintas |
| la frase elegida | origin-2 avisa; **origin-3 no la escribe en R8343** | hay que escribirla: es la hipótesis que más trabaja |
| exóticos a nivel 1 | origin-3: «a nivel 1 no hace falta» excluirlos | **no es correcto así**. Su propia ley da 12 N tripletes netos sobrantes a nivel 1 en D = 8. Lo que hace falta siempre es que el color no tenga exceso |
| familias por nivel | origin-3: «el número neto de 16 por nivel es 1, 231, 27, −6252» | esos son los coeficientes *después de multiplicar por Δ*. El recuento de cargas empieza 1, 255… y es siempre positivo. La conclusión, entero para todo N, no cambia |
| gravitinos netos | no entran en su tabla | cambian la regla en D = 2, 6 y 10; en D = 4 y 8 son cero por CPT |

**Hipótesis completas del enunciado.** Cuerda heterótica perturbativa; espacio plano sin bordes; fuerzas en el lado izquierdo; color con representación compleja y sin exceso neto; solo tripletes y dobletes netos si el nivel es 2 o más; y la primera frase. No hacen falta: el valor de la hipercarga, el neutrino derecho (su carga es cero), la ausencia de taquiones, ni los niveles.

**Fuera de alcance.** Con dos campos B, en D = 8 la anomalía de los quarks ya está en dos factores, tr F₃³ · tr F₂², y la teoría de campos sola la puede cancelar. Es la cuerda la que lo impide. Otras cuerdas no están cubiertas.

## Comprobación con código propio

`origin_review_strings.py` calcula los fermiones netos desde los retículos, con sectores girados, (−1)^F y líneas de Wilson. La prueba nueva es que **también giro los planos de espacio**: comprueba a la vez la anomalía de las fuerzas y la de la gravedad.

| D | modelos | ¿se cumple la ley? |
|---|---|---|
| 8 | SU(9)² y otros tres | sí |
| 6, con supersimetría y gravitino | tres | sí |
| 6, sin supersimetría | unos ochenta, con y sin línea de Wilson | sí |
| 4 | unos doscientos; con U(1) anómalo, SO(14) × SU(9) × U(1) | sí |
| 10 | SO(16) × SO(16) | sí |

Residuo menor que 10⁻⁸ veces el tamaño de los términos. Si quito la gravedad del factor del campo B, falla en todos los que prueba el test. Con esto queda hecha la comparación a giro espacial no nulo que origin-3 dejó pendiente (su sección 4), en su parte sin masa. *Numérico.*

**Recuento de familias, de paso.** Metí en mi programa los modelos de D = 4 que genera `origin3_quarks.py`, uno por cada valor. Sale el mismo número de dobletes de quarks en todos: 1, 2, 3, 4, 6, 9, 10, 12 y 18, salvo el signo global. Es una comprobación de verdad: su programa fija el signo relativo de los sectores girados *exigiendo* la ley cúbica, y el mío lo deduce de la cuerda y la ley sale sola. Apareció además un modelo con **27**, que no está en la lista de R8348. *Numérico.*

## Una idea hacia delante: ¿una condición donde entren juntos D y el número de familias?

**Existe, pero actúa en D = 6 y no en D = 4.** *Heurístico.*

- En D = 6 hay una anomalía global de la fuerza débil: el exceso de dobletes tiene que ser múltiplo de 6 (Dobrescu y Poppitz, arXiv:hep-ph/0102010, ec. 3). Una familia aporta N_c + 1 = 4. Entonces **4 N múltiplo de 6 obliga a N múltiplo de 3**. Es resultado suyo, no nuestro.
- En nuestros modelos de D = 6 todos los excesos a nivel 1 que miré son múltiplos de 6 (−60, −42, −6, 12, 30, 84, 102…). La forma modular sola no lo exige: T · (θ₁/η³)² tiene coeficientes enteros para cualquier T.
- En D = 4 la condición análoga pide un número par de dobletes. Son 4 N, siempre par. **No dice nada de N.**

**Por qué no veo otra en D = 4.** La consistencia fina de estas cuerdas añade divisibilidad por 24 solo a la forma más simple, la constante por una potencia de Δ. Lo leí en arXiv:2103.12211, ecs. 3.4 y 3.5, y depende allí de una conjetura. Las familias entran por la quinta suma, cuya forma es E₄ · Δ, y esa no lleva divisibilidad. Lo que sí tiene la forma simple en D = 4 es la suma lineal, la de un U(1) anómalo, que no cuenta familias. Mi extensión a sumas con cargas es una analogía, no una prueba.

Así que las tres familias salen de una anomalía si la materia vive en seis dimensiones, y D = 4 sale si se usa la primera frase. **Las dos cosas a la vez, en la misma cuerda, no las tengo.**

## Veredicto por resultado

| ID | veredicto | corrección |
|---|---|---|
| R8220, R8300 | se mantiene con hipótesis | añadir «colour with complex representations (N_c ≥ 3)» |
| R8221, R8302 | se mantienen | rehecho a mano |
| R8222 | se mantiene | los cinco casos salen iguales |
| R8223 | se mantiene | caso de la regla de d |
| R8224 | se mantiene | SU(9)² sin taquiones y 414 estados por mano, rehecho |
| R8225 | se mantiene | añadir que sin supersimetría sí hay D = 6 con manos distintas para la fuerza débil |
| R8226, R8352 | se mantienen | sin recalcular |
| **R8301** | **incompleto, corregir** | título nuevo: *R8220 rests on C violation: with P violation alone, vector-like colour and net quark doublets also exist in D = 6 and D = 10* |
| R8304 | se mantiene | lo encontré por mi cuenta |
| R8305, R8340 | se mantienen | decir que las dimensiones 2, 6 y 10 caen por CPT |
| R8307 | se mantiene | decir que en D = 2, 6 y 10 «16 neto» no está definido |
| R8308, R8349 | se mantienen | la parte sin masa, comprobada con giro espacial |
| R8341 | se mantiene | con otro código en D = 4, 6 y 8 |
| R8342 | se mantiene | contando todo a una mano; por manos separadas la primera es la segunda |
| **R8343** | **se mantiene con hipótesis** | añadir: *when quark and antiquark differ at equal handedness; if only the two hands differ, D = 6 with levels (3, 1, 3) also passes the charge-sum law* |
| **R8344** | se mantiene; corregir el texto | la serie 1, 231, 27… es del índice por Δ |
| R8348 | se mantiene | añadir 27 a los valores vistos (E₆ × E₆ × SU(3)²) |
| Teorema 1 de origin-2 (R8300, R8302) | se mantiene con hipótesis | un color SU(2) queda fuera |

No revisados: R8303, R8306, R8309 a R8313, R8227 a R8230, R8345 a R8347, R8350 y R8351 más allá de lo dicho aquí.

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R8380 | symbolic | *Independent derivation of the charge-sum law and of D = 4 from quarks that differ from antiquarks at equal handedness, with the complete list of hypotheses; D = 2, 6 and 10 fall by CPT and only D = 8 falls by the string* |
| R8381 | symbolic | *Matter whose first non-zero charge sum has degree d exists without net gravitini only for d = D/2 - 1 or d >= D/2 + 3: d = 5 gives D = 4 alone up to ten dimensions, d = 7 gives D = 4 and 8* |
| R8382 | symbolic | *The tachyon-free SO(16) x SO(16) string in D = 10 contains 4 (3,2) of one hand and 8 (3,1) of the other with vector-like colour: P violation by the weak force does not select D = 4* |
| R8383 | numerical | *A tachyon-free heterotic Z6 orbifold in D = 6 without supersymmetry has at level 1 net matter 4 (3,2)+ and 8 (3,1)- with vector-like colour and 48 net weak doublets* |
| R8384 | symbolic | *For complete families with N_c colours the law gives D = 4 for every N_c >= 2 at equal handedness: N_c = 3 is not special* |
| R8385 | symbolic | *With two colours, quarks without leptons fit D = 8 at levels 6 and 1 and not D = 4; the SU(9)^2 string in D = 8 holds three net (2,2) with U(1) charge* |
| R8386 | symbolic | *Complete families alone in D = 6 need colour level 12/(N_c + 1), weak level 1 and hypercharge level 1 + 6/N_c, integral colour only for N_c = 2, 3, 5 and 11* |
| R8387 | numerical | *The weight 14 condition holds with the space planes turned, gravity included, in own spectra in D = 4, 6, 8 and 10; the net quark doublets 1, 2, 3, 4, 6, 9, 10, 12, 18 and 27 of Z3 models in D = 4 are reproduced with signs derived from the string* |
| R8388 | heuristic | *Number of families and D enter together in the global SU(2) anomaly of D = 6, 4 N = 0 mod 6, and the same condition is empty in D = 4* |
| R8389 | symbolic | *Correction to R8344: 1, 231, 27, -6252 are coefficients of Delta times the index; the charge count itself is E4 eta^-15 = 1, 255, ...* |
| R8390 | symbolic | *Correction to origin-3: at level 1 in D = 8 net colour triplets still have to be excluded as a hypothesis* |

## Límites

- La búsqueda en D = 6 es un sorteo pequeño dentro de una sola familia de construcciones. Prueba que existen, no cuántos hay.
- Los contraejemplos no tienen supersimetría: hay energía de vacío a un lazo y no la he calculado.
- «Sin taquiones» en D = 6 es a nivel árbol, con el desplazamiento de orden 2 que ya no los tiene en D = 10.
- Los originales de Schellekens y Warner no los he podido abrir. **No afirmo novedad** en nada de esto.

## Siguiente paso exacto

Decidir qué frase es la observada de verdad si las dimensiones extra fueran grandes. Lo concreto: en el modelo de D = 6 de arriba, compactar los dos planos sobrantes con un giro de orden 3 y contar cuántas familias quedan en D = 4. Si el número sale atado a los 4 dobletes de D = 6 y a la condición «múltiplo de 6», habría una relación entre dimensión y familias que se puede calcular.

## Cómo repetirlo

`scripts/origin_review_strings.py 4` (unos 10 s), `scripts/origin_review_table.py` (segundos), `scripts/origin_review_six.py` (las clases sin líneas de Wilson, 1 minuto) y la prueba `scripts/origin_review_test.py`: siete pruebas, pasan en unos segundos con `-o addopts=`. No corrí nada más, salvo `ruff`.

---

## A0. Derivación hecha antes de leer las demostraciones (solo con los enunciados)

Notación. D dimensiones planas, gauge en corrientes zurdas, x un vector de fugacidades,
K(x) su forma de niveles (K = |x|² en la red). Suma quiral sobre TODO el sector de Ramond derecho:

    Φ(τ,x) = Σ_estados (quiralidad) exp(Q·x) q^(L0-1)  = a/q + S(x) + O(q),   S(x) = Σ_n S_n(x)

(S_n lleva ya el 1/n!). a = número neto de gravitinos (vacío zurdo). Φ es invariante modular de peso
1 - D/2 (los D-2 osciladores transversos) salvo el factor de índice K. Entonces
exp(-K E2/24) Φ tiene coeficientes de Taylor M_n modulares de peso 1 - D/2 + n, y Δ·M_n es
holomorfa de peso w = 13 - D/2 + n; es cuspidal si a = 0.

Consecuencias (a = 0):
* w = 14, es decir n = D/2 + 1: M_n = 0, o sea S_n = (K/24) S_(n-2) - (K/24)²/2 S_(n-4) + ...
  Es exactamente la anomalía pura con el mecanismo de Green-Schwarz de un solo B.
* w < 12, n < D/2 - 1: M_n = 0. w = 12, n = D/2 - 1: libre. w >= 16, n >= D/2 + 3: libre.
* Regla: una pauta de materia cuyo primer grado no nulo es d existe solo si
  **d = D/2 - 1 o d >= D/2 + 3**. Paridad: n = D/2 + 1 mod 2 (CPT), así que d impar en D = 4, 8 y par en D = 2, 6, 10.
* 16 de SO(10): d = 5 (invariante de Pfaff). D = 4: 5 >= 5, sí. D = 8: 5 = D/2 + 1, no.
  En D = 2, 6, 10 el 16 y su conjugado son el mismo campo con la misma quiralidad: "número neto de 16" no está definido.
* Familia sin grupo unificado: S = (color+leptón)(2cosh w - 2cosh z), z = T3 derecho. Parte impar: S1 = S3 = 0,
  S5 = (tr c³ + 3b tr c² - 24 b³)(w² - z²)/6. Mismo d = 5, misma conclusión en D = 8.

Hipótesis que necesito:
1. heterótica perturbativa, D plano, gauge en corrientes zurdas (los U(1) derechos quedan fuera), niveles positivos;
2. supersimetría de hoja derecha: basta el índice de Ramond. NO hace falta supersimetría en el espacio ni ausencia
   de taquiones (el taquión está en NS; en R L0 - c/24 >= 0), así que no hay polos nuevos;
3. sectores torcidos: la suma sobre todos ellos recupera SL(2,Z) entero; no hay nivel N ni caracteres en la suma TOTAL;
4. sin exóticos netos. SO(10) nivel <= 2: solo el 16 es complejo y sin masa. A nivel >= 3 entra el 144, con índice quíntico 11
   veces el del 16, y S5 = 0 ya no implica cero 16;
5. color tipo vector y solo dobletes y singletes débiles netos. Con tripletes débiles, 4 (3,2) + (3*,3) + 5 (3*,1) cumple
   S3 = S5 = 0 en color³ y color³·débil²;
6. con teoría de campos sola NO sale: en D = 8 la anomalía tr c³ tr w² está factorizada y la cancelaría otro campo B con
   dH = tr w² sin color. Es la cuerda (un B, niveles positivos para todos) la que lo impide;
7. **la definición de familia.** "Quark y antiquark distintos a igual quiralidad" solo tiene sentido en D = 4k: usarla
   descarta D = 2, 6, 10 por definición, no por dinámica.

**Punto de ataque.** La otra forma, válida en cualquier D, de decir lo observado: las componentes de una quiralidad del quark
son dobletes débiles, las de la otra singletes (así el Higgs les da masa), y el color no distingue. En D = 4k equivale
a lo anterior. En D = 4k + 2 la pauta es S = (color+leptón)(2cosh w - 2cosh z), parte PAR, d = 2:
* D = 10: 2 no es 4 ni >= 8: prohibido. D = 2: S2 = (K/24) S0, igual para todos los grupos: color sin red y débil con red es
  imposible. D = 6: d = 2 = D/2 - 1: **permitido**.
* En D = 6 la única condición es S4 = (K/24) S2. Con n dobletes de quarks netos y T dobletes netos en total, niveles
  (k3, k2): T k3 = 12 n y k2 = 1. Con familias exactas (T = 4n): (k3, k2, kY) = (3, 1, 3). A nivel 1: 8n dobletes leptónicos más.
Por tanto espero que el enunciado resista en D = 8 y necesite una hipótesis en D = 6. Hay que construir el ejemplo.
