# Comprobación independiente de «ninguna simetría exacta prohíbe mu»

Tema `mu-nogo-check`, IDs propuestos R7360-R7369. Las secciones 1 y 2 se escribieron y subieron
antes de leer la demostración de `mu-nogo`.

## 1. Criterio de aceptación (fijado antes de calcular)

- **La afirmación vale** para una clase de simetrías si se deduce de hipótesis enunciadas y una
  búsqueda entera con esas hipótesis no da contraejemplos en el rango declarado.
- **La afirmación cae** para una clase si hay una asignación de cargas que cumple las hipótesis
  enunciadas por `mu-nogo`, todas las anomalías con Green-Schwarz y rango 3, y prohíbe mu.
- **La suma** se da por reproducida si sale con igualdad entera, sin tolerancia, en al menos diez
  contenidos, con código propio que solo lea espectros publicados.
- Una hipótesis cuenta como necesaria solo si al quitarla aparece un contraejemplo explícito.

## 2. Deducción propia (escrita antes de leer la de `mu-nogo`)

### Hipótesis
- H1. Tras los vevs queda SU(3) x SU(2) x U(1)_Y con niveles (2, 2, 10/3), y el elemento de
  simetría g conmuta con ese grupo. g puede ser continuo, discreto o depender de la familia.
- H2. Todas las anomalías mixtas de g las cancela **un solo** axión, acoplado con los niveles.
- H3. Todos los estados cumplen la regla de cargas enteras del Modelo Estándar (cociente Z6).
- H4. Las matrices de Yukawa holomorfas de d y de e, a algún orden en los vevs, tienen rango 3 con
  **un** solo H_d ligero.
- H5. Todos los pares añadidos (y octetes, tripletes débiles y demás) tienen masa supersimétrica
  permitida por g, o se los come un vector masivo. Queda ligero un solo par H_u, H_d.
- No se usa la matriz de los quarks u ni ningún dato de los singletes.

### Condiciones de anomalía sin dividir por 6
Sean x las fases (en vueltas, módulo 1) de los supercampos, w la fase del superpotencial W y t = w/2 la
del gaugino. Un fermión quiral tiene fase x - t. Las cargas magnéticas permitidas por H3 son los
vectores enteros (a1..a5) de suma cero: tres entradas de color y dos débiles. Con flujos m1, m2
en S2 x S2, el índice de cada peso r es (r.m1)(r.m2). Por tanto g es simetría si, para todo m1, m2,

    suma_r fase_r (r.m1)(r.m2) = 2 c (m1.m2)   mod 1,

donde c es el giro del axión y 2 el nivel. Por la simetría de permutaciones bastan tres pares:

    A3 = 2c,   A2 = 2c,   X = 0   (mod 1),

con A3 y A2 las sumas pesadas con 2T(r), y X la suma para m1 = e1 - e4, m2 = e2 - e5. Se cumple
2 suma Y^2 q = (2/3) A3 + A2 + 2 X, así que X es la condición de hipercarga ya dividida de forma
legítima. **Sin H3 solo se obtendría 6 veces la igualdad siguiente**, y quedarían huecos de orden 2,
3 y 6.

Aporte de cada multiplete completo de fase q a D = A2 - A3 + X:

| Q | u^c | d^c | L, H | e^c | octete | triplete débil | (3,2,±5/6) |
|---|---|---|---|---|---|---|---|
| -1 | 0 | -1 | +1 | +1 | -8 | +2 | +3 |

El u^c no aparece: por eso no hace falta su matriz. D = 0 mod 1 siempre, con cualquier c.

### Paso de determinantes
Si la matriz de d es invariante y tiene rango 3, det(g_Q) det(g_d) h_d^3 = w^3; igual para L, e.
Vale con familias distintas y con grupos no abelianos, elemento a elemento. Luego
suma(L + e) - suma(Q + d) = 0 mod 1. Un par con masa tiene fases que suman w, así que sus fermiones
suman 0. Un par comido suma 0 como supercampo, -2t en fermiones, y lo compensan sus dos gauginos.

### Resultado
Los gauginos aportan -8t + 2t = -6t y los higgsinos H_u + H_d - 2t:

    H_u + H_d = 8 t = 4 w   (mod 1).

El término mu está permitido si H_u + H_d = w. Por tanto:

1. **Simetría ordinaria (w = 0): H_u + H_d = 0. Nunca prohíbe mu.** Vale para U(1), Z_N y N cualquiera.
2. **Simetría R: prohíbe mu exactamente cuando 3 w no es 0 mod 1.** Si W gira con una raíz cúbica de
   la unidad, mu está permitido. Si W cambia de signo, mu está prohibido.
3. Prueba de que el caso 2 no está vacío: Z4^R, con carga 1 para toda la materia, 0 para H_u y H_d y 2
   para W. Fermiones de materia 0, higgsinos -1, gauginos 1: A3 = 6, A2 = -2 + 4 = 2, X = -4. Iguales
   módulo 4, con todos los Yukawas permitidos y mu prohibido.

### Ceros holomorfos
Un covector entero y con y.v >= 0 para todo vev, no todos cero, es una U(1) rota. Su D es cero como
número entero. Un término permitido con vevs insertados tiene y = -(profundidad), y entonces

    y.(H_u + H_d) = prof(Yukawas de e) + prof(pares L, e) + prof(triplete) + 3 prof((3,2,5/6))
                    - prof(Yukawas de d) - prof(pares d, Q) - 4 prof(octete).

mu queda prohibido por y si el lado derecho es positivo. Dos avisos previos:

- si el H_d ligero mezcla componentes con distinta y, las dos matrices pueden usar componentes
  distintas y la fórmula necesita un término 3 (H_d de los e - H_d de los d);
- «simetría exacta o covector» agota los casos solo si las cargas de los vevs generan un semigrupo
  sin huecos. Por ejemplo, con vevs de carga 2 y 3 no se llega a 1, y ningún covector lo dice.

# Parte escrita después de leer la demostración de `mu-nogo` (@ 3b198d24)

## 3. Veredicto

**El teorema es correcto con sus hipótesis. Dos frases con las que circula son demasiado anchas.**

- **Vale:** ninguna U(1), ni Z_N con cargas distintas por familia, prohíbe mu. Mi prueba no necesita que Z_N
  esté dentro de una U(1): basta con un axión universal y cargas enteras. *Symbolic*, más búsqueda exhaustiva.
- **No vale como frase general: «tampoco una simetría R».** Una R permite proteger mu cuando 3w ≠ 0,
  con w la fase de W. Z4^R es el ejemplo. `mu-nogo` lo dice bien en su informe (R7111 habla solo de sus
  169 contenidos); la frase general de su archivo de estado y del encargo es la que falla.
- **No vale: «la única puerta es un covector».** Hay contraejemplo con una U(1) y vevs de carga 10 y 15
  (sección 5). Es una tercera puerta: un hueco entre los productos posibles.
- **En la clase a2cubed la R sí está cerrada, y ahora con motivo.** Las tres raíces de cada plano derecho
  suman cero, así que tres cambios de imagen por plano dan 3w = 0. Vale para toda la clase, no solo
  para los 169, si las anomalías son universales. Quedan fuera los giros geométricos (sección 7).

## 4. Comparación con su demostración

| Paso de `mu-nogo` | Mi resultado |
|---|---|
| Coeficientes c_F (Q -1, u 0, d -1, L y e +1, octete -8, triplete +2, (3,2,5/6) +3) | iguales, sacados de los pesos |
| Teorema A para U(1) | igual |
| Teorema A para Z_N dentro de las U(1) | correcto: usa la identidad entera de la U(1), sin dividir por 6 |
| Torsión y R: Phi = (c + 1) w en 169 | yo obtengo Phi = (c + 4) w siempre; coincide porque 3w = 0 |
| Regla de profundidades | correcta, con las tres precisiones de abajo |
| Teorema B: hace falta un covector | incompleto: faltan los huecos |

**Precisiones de la regla de profundidades** (*symbolic*; importan a quien la use para ordenar modelos):

1. **Un par (3,2,±5/6) con masa suma +3 veces su profundidad.** La fórmula del encargo no lo lleva;
   su tabla de c_F sí.
2. **Un par comido por un vector roto entra con el signo contrario.** El término de masa del gaugino lleva el
   vev conjugado, y la suma de cargas del par es +(suma de vevs), no menos. Comerse e, L o (3,2,5/6) baja
   y.(H_u + H_d). Comerse Q o d lo sube. Comerse u no hace nada. Corrige mi sección 2, donde
   puse suma 0: eso es cierto solo para simetrías exactas.
3. **H_d mezclado.** Si las profundidades se miden con el acoplo real, y los leptones usan la componente h_e y
   los d la componente h_d, se suma 3 y.(h_e - h_d) al lado derecho. H_d es entonces la componente que el
   determinante de masas deja sin pareja.
   Con acoplos efectivos del estado ligero (vevs de la mezcla incluidos) la regla queda sin ese término.
   «Los leptones deben ser más profundos» se refiere a esa profundidad efectiva, no a la del término suelto.

## 5. Búsqueda de contraejemplos

`mu_nogo_check_search.py` construye las diez condiciones de flujo desde los pesos, sin usar la combinación
de la prueba. Recorre todos los restos de SQ, Su, SL, H_u, H_d y w. Las cargas por familia quedan
cubiertas, porque las condiciones solo ven sumas.

| Caso | N | Resultado |
|---|---|---|
| Hipótesis completas, ordinaria | 2 a 24, exhaustivo | mu prohibido en 0 casos |
| Hipótesis completas, R | 2 a 24, exhaustivo | mu prohibido si y solo si 3w ≠ 0; 0 excepciones |
| Sin cargas enteras (H3) | 2 a 6 | contraejemplos en 2, 3, 4 y 6; ninguno en 5 |
| Más de un axión | 2 a 6 | contraejemplos en todos |
| Down de rango 2 | 2 a 6 | contraejemplos en todos |
| Leptones de rango 2 | 2 a 6 | contraejemplos en todos |
| Un par L extra ligero, o dos parejas de Higgs | 2 a 6 | contraejemplos en todos |

- El ejemplo sencillo con dos parejas de Higgs: Z2 con H_u impar y H_d par en las dos. Los cuatro
  términos mu quedan prohibidos.
- El rango de la matriz up no hace falta para el teorema.
- **H3 merece atención.** Un modelo cuyos estados masivos tengan carga eléctrica fraccionaria no está
  cubierto para Z2 y Z3 con torsión. Los a2cubed listados tienen cargas enteras.

**El hueco, explícito.** Vevs de carga 10 y 15. Q = -32 (tres), u = 38 (tres), d = (31, 21, 21),
L = 96 (tres), e = (-97, -97, -112), H_u = -6, H_d = 1.

- Las tres matrices de Yukawa tienen rango 3 en la diagonal: up sin vevs; down con 0, 10 y 10; leptones con 0, 0 y 15.
- A3 = A2 = -5 y X = 0; la anomalía Y q^2 es 0; el signo de Fayet-Iliopoulos permite D = 0.
  Las anomalías cúbica y gravitatoria se ajustan con singletes neutros y no se han construido.
- mu necesitaría vevs de carga total 5: con 10 y 15 no se puede, a ningún orden.
- No hay simetría exacta que lo prohíba (queda Z5, y mu tiene carga -5) ni covector con y.v >= 0.
- Aquí los leptones son **menos** profundos que los down: al revés que la regla de búsqueda.

Es un ejemplo abstracto. No he encontrado ni buscado uno en un modelo de cuerdas.

## 6. Hechos conocidos

**La suma, con código propio.** `mu_nogo_check_sum.py` lee solo listas de campos. Comprueba más que la suma: las
diez condiciones de flujo por separado, con sectores, momento H y momento derecho.

- Se cumplen en **27 de 27** contenidos, con igualdad entera: 26 listas publicadas y el 27, cuya lista
  exporté con el generador existente (ese no es independiente en el espectro).
- Son 16, 18, 27, 37, 40, 47, 51, 55, 65, 66, 0D0A9B9832EE, 1D979620E344, 1DA63C5D8ADB, 2AD64AE1B09D,
  36ABA3070535, 551D40AD725A, 7F5B675CA9CA, 9096D4D703C8, ADE85C047396, B565D9970A05, B8CDD4279DA2,
  BA989B046878, C14C91A0588D, C4FEBEC13A70, CAE4CEBD2AE1, EE9FA312E5A0 y FC476E787E1E.
- Control: con el signo equivocado del momento derecho fallan los 27.
- 3w = 0 y w ≠ 0 en los 27. Los 142 restantes no los he repetido.

**Simetrías publicadas.** En los 68 puntos con cargas ligeras de ADE85C047396 y B8CDD4279DA2 (48 con W neutro,
20 con R) se cumple H_u + H_d = 4w, y mu está permitido.

**Conjuntos de vevs.** Para cada término H_u L miré si lo prohíbe la simetría exacta, un covector o nada:

- 27, 37, 51 y B8CDD4279DA2 con su Z3: todo H_u conserva al menos un L cuyo término es neutro bajo lo que
  queda exacto. Ninguna simetría exacta protege un H_u frente a todos los L.
- **2AD64AE1B09D, conjunto con H_u protegido a todo orden: es compatible.** De siete términos H_u L, tres los
  prohíbe la Z3 de tipo R y **cuatro solo un covector**. W tiene orden 3, así que la R no protege mu. La protección es un cero
  holomorfo, permitido por el teorema con cualquier rango. Los rangos (1, 2, 2) no son lo que lo salva:
  solo indican que ese conjunto tampoco cumple las hipótesis.
- Los conjuntos de `mu-nogo` en 51 (63 y 58 vevs) y 551D40AD725A (53): todos los términos los prohíbe un
  covector y D = 0 de Cartan es exacto. Confirmado con mi código.

## 7. Lo que ni su cálculo ni el mío cierran del todo

El grupo de etiquetas contiene cargas, sectores y momentos. **No contiene los giros geométricos** del
toro derecho combinados con un automorfismo izquierdo. Si uno tiene determinante -1 en los tres planos, W cambia
de signo y mu puede quedar protegido. En A2^3 los únicos candidatos son medias vueltas de un
plano y el cambio del plano 1 por el 2.

Prueba necesaria y débil: el espectro sin masa debe ser invariante. En los 27 contenidos quedan entre 52 y 141
componentes sin imagen en el mejor caso, así que ninguno tiene esa simetría. *Numerical*, sin control
positivo: no tenía a mano un modelo que sí la tuviera.

Tampoco cubre nada de esto:
- masas de d o e que vengan de H_u conjugado tras romper la supersimetría;
- vectores ligeros adicionales, ni mu generado por Kähler o por un condensado;
- F = 0, tamaños de masas y fuerzas.

## 8. La frase para elegir búsquedas

> Para tener un Higgs ligero de forma natural, con cargas enteras, un solo axión, todos los pares
> pesados y down y leptones de rango 3, un modelo necesita una simetría R exacta cuya fase de W no sea
> raíz cúbica de la unidad (por ejemplo W -> -W), o bien vevs cuyos productos no alcancen
> la carga de mu: un covector con y.v >= 0, o un hueco.

**No prohíbe:** una R con W -> -W; los ceros holomorfos, con up de rango 3 incluido; dos parejas de Higgs; un par
ligero; Yukawas down o leptón incompletos; más de un axión universal; mu tras romper la supersimetría.
Dentro de a2cubed la primera opción exige un giro geométrico; las etiquetas solas nunca la dan.

## 9. Títulos propuestos (solo propuestas)

- **R7360** (symbolic): *With one universal axion at levels (2, 2, 10/3), integral charges, one light Higgs pair, all other pairs massive and rank-3 down and lepton matrices, every exact symmetry obeys H_u + H_d = 4 W*
- **R7361** (symbolic, exhaustive for N = 2 to 24): *Under these hypotheses an ordinary symmetry never forbids mu and an R symmetry forbids it if and only if the cube of the phase of W is not 1*
- **R7362** (symbolic): *Dropping integral charges, the single axion, either Yukawa rank or the single light pair gives explicit counterexamples*
- **R7363** (symbolic): *An anomalous U(1) with vevs of charges 10 and 15 forbids mu at every order with no exact symmetry and no non-negative covector*
- **R7364** (numerical, exact integers): *The ten flux conditions hold modulo the selection-rule relations in 27 a2cubed contents, W has order 3 in each*
- **R7365** (numerical): *In the protected set of 2AD64AE1B09D the order-3 R symmetry forbids three of the seven H_u L terms and a covector the other four*
- **R7366** (symbolic): *In the depth rule a massive (3,2,5/6) pair counts +3, pairs eaten by broken vectors count with the opposite sign, and a mixed H_d adds 3 y.(h_e - h_d) unless effective depths are used*
- **R7367** (numerical, necessary condition only): *None of the 27 massless spectra is invariant under a rotation of the right-moving A2^3 that sends W to -W*

R7368 y R7369 quedan libres.

## 10. Reproducir y siguiente paso

`PYTHONUTF8=1 python agents/opus-5.5-high/scripts/mu_nogo_check_search.py 24` (unos minutos);
`mu_nogo_check_sum.py OUT.json LISTAS` (segundos); `mu_nogo_check_sets.py sets|points|mirror ...`.
Las listas `a2cubed_*_fields.json` están en las ramas `a2cubed-alist-walk`, `a2cubed-filters-91` y `a2cubed-16-18`;
los conjuntos, en `local-wide-proton`, `local-mu-nogo`, `local-a2cubed-37`, `local-a2cubed-51` y `local-protected-two`.
Salidas: `data/mu_nogo_check.json`. No se han corrido tests del repositorio, solo `ruff` en estos tres archivos.

**Siguiente paso:** buscar en a2cubed, antes que más vevs, códigos izquierdos simétricos bajo el cambio
de los planos 1 y 2, que es la forma de tener W -> -W. Es un filtro barato sobre el espectro.
