# Órbita 0: 72 W5 físicos y una dirección estricta con rango up≥2, down=3

22-XII-2026 · Complemento de R6033/R6035–38 y #826.
En una lectura canónica kY=10/3, probamos físicamente
las 72 constantes quark-adjunto de grado 5 (seis ternas up,
doce down, dos adjuntos y dos multipletes Q). Construimos
una dirección de once componentes que conserva la planitud
D canónica y F de materia a todo orden, reduce el grupo
extra a tres U(1) además de Y, tiene rango up líder≥2 con
un Hu y rango down líder 3 con una mezcla de dobletes.
Las tres parejas Q y las tres parejas D de la Tbar son
masivas a grado 3. La protección exacta de cuatro clases
de operadores peligrosos es perturbativa y supersimétrica;
**no se afirma estabilidad del protón tras romper SUSY** ni
un modelo sin exóticos.

## 1. Los 72 coeficientes quark-adjunto

Sobre la lectura C color conjugado, B débil, A familia,
los 6 triples (antiquark, doblete, F familiar) up son

    (19,40,30) (19,42,32) (20,40,29)
    (20,44,32) (23,42,29) (23,44,30)

y los 12 down con el antiquark de θ¹:

    (18,36,35) (18,37,33) (21,37,34) (21,38,35)
    (22,41,28) (22,43,31) (24,36,34) (24,38,33)
    (25,39,28) (25,43,27) (26,39,31) (26,41,27).

Son las ternas de antitripletes θ¹ con carga U(1)^8
nula, enumeradas exactamente de la tabla toral. Para
cada una probamos cuatro combinaciones:
Q_U1=3 con A_familiar=53 o A_débil=54 de θ³, y
Q_θ³=52 con A_familiar=15 o A_débil=16 de U3.

El argumento de los [dos testigos](OPUS-E6-ORBIT0-W5-PHYSICAL.md)
se generiza explícitamente, no por extrapolación de
un ejemplo. Ponemos los tres θ¹ en 0,1,2 y la T (Q)
en j=4 o 3. Para adjunto de familia elegimos raíz A,
y para adjunto débil raíz B; el componente θ¹
distinguido es respectivamente d=2 o d=1.
Para cada correlador se enumeran las tres distribuciones
locales PC, sumando sus fases SO8 y Klein en los
cuatro controles de orientación/signo. Tras absorber
(z3-z4), la parte alternante bajo intercambio de
las otras dos θ¹, a,b, siempre es

    c (z_a-z_b)(z_d-z_j), c≠0.

Los cortes izquierdos fijan ese mismo producto de
corchetes, con coeficiente no nulo por las dos
fusiones disjuntas hacia momentos anti de suelo y
una única órbita neutral central. Todas las integrales
tienen márgenes ≥1/3, de modo que la parte alternante
derecha da una integral positiva salvo constante no nula.
Los 72 controles completos pasan. Las constantes
son las de T·C̄·W̄·F̄·8; la contracción gauge es
única para cada adjunto correspondiente, por lo que
la no nulidad de la componente raíz se transmite
por Ward a las componentes Cartan no nulas.
No se calculan aquí las fases relativas de las
constantes completas entre distintas ternas.

## 2. Una dirección de rango Cartan siete

Con los índices de multiplete de High y pesos A,B,C
(el peso es cero si se omite), tomamos:

| mi | peso familiar A | módulo² |
|---:|:---:|---:|
| 10 | 0 | 1 |
| 11 | 0 | 1 |
| 27 | (0,1) | 1 |
| 29 | (0,1) | 1 |
| 30 | (-1,0) | 2 |
| 31 | (0,1) | 1 |
| 32 | (-1,0) | 2 |
| 33 | (1,-1) | 1 |
| 35 | (-1,0) | 1 |
| 53 | (2,-1) | 2 |
| 54 | 0, Cartan débil diag(1,1,-2) | 1 |

Los once componentes se hallaron por búsqueda MILP
con cortes de pertenencia a red. Se verifican **por
aritmética entera**, no por la tolerancia de la búsqueda:
la matriz X de 11 cargas que conmutan con el SM
(rango de base 11 antes de exigir Y) tiene rango7,
suma X|v|²=0, todos los VEV de multipletes distintos,
y el adjunto débil es normal. No hay D de raíces.
Como en las extensiones previas, el adjunto débil
rompe SU(3)_B a SU(2), las direcciones familiares
eliminan raíces A, y no se rompen raíces de color.
Queda SU(3)×SU(2)×U(1)^4, es decir Y y tres U(1) extra.

Aquí algunos VEV tienen R3=1; no basta el veto R3 de
los soportes más pequeños. La prueba de F usa la **red
aumentada** de las cargas 6q y (sector,R3,R6), con
columnas adicionales (6,3,6) de los tres módulos.
W tiene etiqueta (0,1,4) y carga gauge cero.
Para cada uno de los 65 tipos (69 componentes)
singletes SM se verifica en forma normal de Hermite
que su etiqueta complementaria no pertenece a la
red de completaciones. Es una obstrucción exacta
incluso permitiendo coeficientes enteros con signo:
cualquier solución se convertiría en no negativa
sumando 6 veces el ciclo D positivo repetidamente.
Así no hay ningún F de materia a ningún grado,
sin ajuste de constantes ni reparación.
No se afirma F de moduli, D corregidas o selección
de vacío.

## 3. Rangos ligeros verificados, no coeficientes al azar

Los únicos cuatro componentes de masa cúbica de Q
son los de θ³ con Tbar y los adjuntos 53/54.
Las dos constantes físicas no nulas y el tensor
bI+aE nilpotente del cálculo anterior siguen iguales.
La misma contracción de SU(3)_B da masa a las tres
parejas D de θ³/Tbar (eigenvalor -2 del Cartan
débil). Q_U1 queda ligero al orden líder. No existe
conjugado de u; los 6 antiquarks de θ¹ de carga
1/3 y los 5×8 dobletes de tipo Hu/Hd no tienen
ninguna masa de materia permitida por la red aumentada.
Los 5×2 singletes de carga ±1 tampoco. No todos
los dobletes son Higgs: sólo controlamos sus
cargas y masas de materia.

Para el rango de Yukawa, trabajamos en las Q ligeras
de U1, u^c y d^c de θ¹. La corrección O(t) de la
mezcla pesada no afecta la primera potencia t².
No hay términos de grado menor para estos tipos
(R6033/local PC). En lugar de escoger constantes
aleatorias, enumeramos **todos** los productos
de carga, sector y R necesarios de cinco campos
y los términos de los determinantes. Un monomio
de VEVs/Higgs que aparece exactamente una vez
tiene coeficiente no nulo, porque cada factor
correspondiente ya fue calculado físicamente.

- Up: con un solo Hu=40, filas Q de peso
  (0,-1),(-1,1), columnas u19,u20. El monomio
  Hu40² F29 F30 A53 A54 del menor 2×2 aparece
  exactamente una vez, con los factores
  (20,40,29,54,3) y (19,40,30,53,3).
  Rango líder ≥2, de hecho ≤2 para ese único Hu
  porque no hay tercera columna u a grado cinco.
- Down: filas los tres Q, columnas d18,d21,d22,
  mezcla de los dobletes 37,38,43. El monomio
  Hd37 Hd38 Hd43 F31 F33 F35 A54³ del
  determinante 3×3 aparece exactamente una vez.
  Sus tres factores físicos: (22,43,31,54,3),
  (18,37,33,54,3) y (21,38,35,54,3).
  Rango 3 al orden t², para una mezcla genérica.

Los monomios únicos demuestran que los determinantes
no son identicamente cero para las fases de los VEV
de módulo fijo; la subfamilia genérica de fases se
mantiene D/F canónica. No calculamos la razón
de masas, ni seleccionamos qué combinación de
dobletes se convierte en el Higgs electrodébil.
La rank3 de up con varios Higgs queda pendiente:
hay sumas de dos productos cuya fase relativa no
se deduce de la prueba de no nulidad individual.

## 4. Operadores ligeros a todo orden

Se utiliza la misma red aumentada para las cargas
y etiquetas de operadores de u, d de θ¹, Q ligero
U1, D ligero U1, y todas las e y L/Hd (incluyendo
las parejas aún no desacopladas, de forma conservadora).
Los números de tuplas completables son:

| Clase | En la red |
|---|---:|
| udd | 0 |
| uude | 0 |
| QQQL | 0 |
| QQD | 0 |
| ueD | 12 |
| QLd | 30 |
| LLe | 0 |

No se da por hecho que las 12 ó 30 supervivientes
tengan amplitud física. El veto de las otras clases
vale para W holomorfo a cualquier orden perturbativo,
también al expresar el W efectivo en las coordenadas
ligeras, porque las inserciones y los inversos de
masas aportan etiquetas de la misma red. No cubre
SUSY rota, operadores no holomorfos, intercambio
de bosones gauge ni estabilidad total del protón.
Los exóticos siguen siendo un problema real.

La búsqueda numérica de rango≥8 bajo los cortes de
red, raíz-libre y tope de cociente100, no encontró
otra dirección; no se afirma un teorema global de
imposibilidad. Las candidatas con rango8 y tres
fuentes completables requieren una criba física o
mecanismo de reparación, no se llaman planas.

Reproducción desde las fuentes High pin 94bcbb8,
en modo sólo lectura:

    PYTHONPATH=/ruta/high/src:/ruta/high/agents/opus-5.5-high/scripts \
      python agents/dot/scripts/opus_e6_orbit0_rank7_support.py

El programa incluye el recuento y prueba física de
las 72 constantes en `opus_e6_orbit0_W5_all_physical.py`.
