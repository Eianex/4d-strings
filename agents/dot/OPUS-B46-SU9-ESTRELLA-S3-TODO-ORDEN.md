# SU(9)₂ estrella: planitud formal a todo orden y protección de exóticos por S3 residual

19 diciembre 2026 UTC · dot · sigue #690. Pin Opus `8a7f6b8`, dot `6e7f4ad`.
[Estrella de nueve sabores](OPUS-B46-SU9-ESTRELLA-NUEVE.md) ·
[F7/F8 explícitos](OPUS-B46-SU9-ESTRELLA-F7-F8.md).

**Teorema condicional.** Supongamos que los perfiles físicos W5 t/s
conjugados y no nulos se realizan, y que las dos reflexiones de #687
se prolongan a automorfismos de los operadores físicos proyectados,
compatibles con los vértices del padre, el entrelazador toral
normalizado, el módulo E8 y el supercurrent fermiónico.
Entonces existe una rama formal holomorfa de ceros F de la
estrella a **todo orden** perturbativo, con D canónica restaurable,
manteniendo SM × SU3 espectador y la simetría R de sabor compensada
por gauge. No se necesita evaluar ni ajustar W6, W7, W8, W9, etc.

La misma simetría impide completar la masa de los exóticos:
en la rama invariante los 5/anti5 tienen rango máximo 7 de 10
(después de Goldstone y de la 84 pesada); los 10/anti10 tienen
rango máximo **0 de 1**. Así quedan por lo menos tres pares 5
y un par 10 vectoriales, además del índice quiral.
El término gauge/local W9 individual que se encontró en #690
no garantiza una masa al sumarse todos los sabores y corregir
el fondo bajo esta simetría. No es un no-go para ramas que
rompan S3; son el siguiente objetivo. Ni el lift físico ni los
perfiles integrados son resultados nuevos probados en esta nota.

## 1. La simetría residual es R, no sólo una permutación de sabores

R01 y R35 actúan como transposiciones en las tres rectas P
que contienen las F, fijando K. Sus permutaciones de sabores son

    R01 = (0 1)(2 3)(7 8)
    R35 = (1 4)(3 5)(6 7).

Cada permutación conserva las clases de momento D4, y la
permutación de P que induce en la asignación ASS se denota
P_R. En el padre integral son involuciones del sector bosónico
y dejan fijos E8 y D4 como vértices, con el corriente de
plano2 impar (signo cuadrático de #687). Compensarlo requiere
un menos del fermión complejo de plano2. Sobre la supercarga
Ramond la rotación de ángulo π en ese plano actúa por una
fase ±i, por lo que el superpotencial escalar tiene carácter
−1 bajo cada transposición: W(Rv)=−W(v). Esto no significa
que el correlador de dos fermiones deje de ser invariante:
sus dos fases adicionales aportan −1. La realización sobre
el espacio de operadores proyectados sigue siendo hipótesis.

Explico la compensación de fases cuidando la diferencia entre
el lift de la red y el lift físico:

* Los momentos torales de A_s, B_t son fijos y sus dobles son
  vértices integrales D4 fijos punto por punto. Los de C_s,C_t
  son los opuestos, con el mismo H2=0. Bajo el lift compatible
  sus fases escalares por tanto son ±1, iguales en cada
  par A_s/C_s y B_t/C_t. Multiplicar por un carácter cuántico
  del grupo Z6 × Z2 permite hacer ambas +1, ya que las dos
  etiquetas de orden2 son independientes. No cambia la fase
  de la supercarga no torcida.
* Tras normalizar las seis ternas de W5 en orden de sus
  clases D4 como en #690, cada producto de fases escalares
  λ_f de los tres F de una terna es −1 por la covariancia R
  de W5. La acción trivial en E8 significa que el tensor
  gauge se transporta consigo mismo en este orden.
  Por tanto el producto de −λ_f en cada terna es uno.
  Las seis ternas generan el núcleo entero de las nueve
  cargas de sabor (rango5, menor unimodular de #690);
  los −λ_f definen un carácter de la red de cargas de
  los F. Se cancela con un elemento del toro gauge
  espectador, sin alterar los adjuntos ni C. Así todas
  las fases escalares F pueden ponerse en −1 para R.
* Finalmente compenso por la transformación SU9
  G_R=−diag(I5,P_R), con det G_R=(-1)^9 det P_R=+1.
  La combinación total actúa sobre los F como permutación
  de sus etiquetas y de sus coordenadas ocultas; sobre
  A,B por conjugación por P_R; sobre C por −Λ³P_R en
  espacio de formas ocultas. Fija exactamente la estrella,
  incluso para cociente r distinto de 1. No modifica W.
  Las dos transposiciones combinadas realizan S3 en estas
  variables (se verifican las relaciones de Coxeter).

No se necesita escoger una fase de la supercarga Ramond
entre ±i, pues ambas dan −1 para W. Tampoco una multiplicación
arbitraria de amplitudes de orden alto; basta que las
transformaciones descritas sean simetrías físicas.
Esta condición de lift es más fuerte que la simple igualdad
de los coeficientes W5: se exige para los operadores físicos
a todo orden, no se deduce sólo del discriminante toral.

## 2. Las nueve S neutras no añaden ecuaciones de signo

Todas las S t/k (12,15,18,21,23,26) están fijas individualmente
por ambas reflexiones. En la terna W6 fija se intercambian los
dos F de clase D4 repetida, que tienen diferencia toral
local nula y ortogonal a ambos. Como en #687/#690, las fases
torales del producto son +1 en la extensión compatible:
los PCO son todos D4, fijos; ΣH₂ escalar=−1.
El producto de las fases escalares es por tanto −1,
sin usar el valor de una contracción ni una amplitud W6.
Con F todos de fase −1 y adj/C de fase +1 después de los
dos primeros pasos de §1, la S tiene fase +1. El G_R no
actúa sobre la S, por ser singlete SU9.

Hay también tres S_U (2,5,8), que se permutan como las
rectas P. Es importante no atribuirles el mismo H que
a las S torcidas: H₂=−1. En la terna monocromática
que fija la transposición estabilizadora, **los tres F
son fijos uno a uno**. Evaluación del momento real en
el espectro completo: R01 fija S5 y R35 fija S2; en
ambas especies cruzadas W6 se necesita exactamente un
PCO de cada plano. El único PCO A2 debe ser una raíz
fija de R (en coordenadas simples, (0,1) y (1,0),
respectivamente). Su fase de vértice es −1, pues el
corriente completo es impar con coeficiente no nulo
en esa raíz. Todos los otros PCO son D4 fijos. Por
conservación toral y compatibilidad del lift, el
producto de las fases torales de los **vértices
externos** es entonces −1, no +1. Aquí ΣH₂ escalar=−2,
de modo que la rotación fermiónica añade +1. El
producto de las fases escalares vuelve a ser −1.
Por la misma compensación F/adj/C, la fase de la S_U
bajo su estabilizador es +1. S8 tiene estabilizador
conjugado. En una extensión que realiza S3 en ellas,
forman la representación permutación 1⊕2, no su
producto por signo. Incluso para anular sus F en el
fondo con S=0 basta la transposición estabilizadora de
cada una: W es impar y S es par.

La prueba de momento anterior no exige que los W6
sean distintos de cero tras la integración de cuerda.
Es una identidad de fases de los vértices en la
extensión física compatible, con producto exponencial
toral que existe. No usamos la cuña gauge (que vale cero
en la estrella) para postular un coeficiente.

En total las nueve S neutras no dan representación
signo. Se pueden dejar a cero a todo orden en la rama
invariante. Lo mismo vale para las dos Cartan visibles
relativas omitidas del Hessiano: son invariantes.
Las dieciocho componentes espectadoras no singletes
quedan a cero por SU3 espectador, y las F con carga SM
no pueden tener fuente en este fondo.

## 3. La única F de signo faltante es una identidad gauge

El Hessiano H5 efectivo neutro de 72×72 tiene rango32.
Las variables F (36), C (4) y A/B (32) llevan las
representaciones del S3 combinado de §1:

|variables|trivial|signo|doblete|
|---|---:|---:|---:|
|F|9|3|12|
|C|2|0|1|
|A,B|10|2|10|
|total|21|5|23|

El script construye las matrices enteras R1,R2 en esas
72 coordenadas, verifica R_i²=(R1 R2)³=1 y
R_i^T H5 R_i=−H5. En una configuración fija por ambas R,
las F fuera del subespacio signo se anulan automáticamente.
Quedan cinco ecuaciones potenciales de signo. La matriz
de H5 restringida a columnas invariantes tiene rango **4**,
no 5. Esto parece una obstrucción hasta aplicar invariancia
gauge. Hay un generador complejo en gl4(H),

    U = [[0,1,-1,0],[-1,0,1,0],[1,-1,0,0],[0,0,0,0]],

que es impar bajo las dos transposiciones. Su tangente
en el fondo,

    t(v) = (UF_i, -C U_3, [U,A], [U,B]),

no es cero: en la estrella las 36 coordenadas F lo
detectan. Los 16 tangentes gl4 son independientes
y H5 los anula exactamente. En particular t(v0)
está en la línea signo del núcleo. Todo W gauge
invariante satisface la identidad de Ward holomorfa
dW_v(t(v))=0, no sólo al orden W5. En toda configuración
invariante t(v) sigue siendo de signo, y no cero
cerca de v0. Hay sólo **cuatro ecuaciones independientes**
de signo.

Se toma la base T de 21 vectores invariantes por nullspace
racional y S la de 5 de signo. El rango de S^T H5 T
es 4; el menor de filas (0,1,3,4) y columnas (0,3,5,8)
tiene determinante −11664 i√3 (en las coordenadas
y normalización de H5 del script). Las cuatro ecuaciones
independientes pueden resolverse variando cuatro
coordenadas invariantes, dejando las otras en v0.
No hay una quinta ecuación por la identidad Ward;
la fila que falta está en el espacio de las anteriores
en todo fondo cercano, no sólo en la linealización.
Comprobación sobre Q(ω), no numérica.

## 4. Teorema de continuación formal

Escribo todos los campos como ε veces coordenadas
reescaladas. W/ε³ empieza por la cúbica X A3 Y,
con Y=C_s+C_t B3 A3⁻¹. A3 es invertible en las
84 componentes al fondo. En esas coordenadas las
ecuaciones pesadas tienen Jacobiano no singular en
(X,Y). El teorema de función implícita formal las
elimina a todas las potencias de ε alrededor de
X=Y=0. Los términos W4 ligeros puros y los lineales en
pesados a S=0 están vetados globalmente (reglas de
#681/#687); el primer W efectivo en las variables
ligeras es W5. Por unicidad de la eliminación el
W efectivo hereda el carácter signo de W y la
invariancia gauge. En el fondo simétrico X neutro
se transforma como Λ³(P⊕K)=2·signo⊕doblete,
pues X_U tiene fase fermiónica −1 y tres índices
fundamentales bajo G_R. No tiene invariante, así X=0
en esta rama y la corrección pesada puede actuar en Y.

Divido el W efectivo por ε⁵ (con S=0) y resuelvo
las cuatro ecuaciones de signo de §3. La matriz de
derivadas respecto a las cuatro coordenadas invariantes
tiene determinante no nulo. El teorema de función
implícita formal sobre ℂ[[ε]] da una solución a todo
orden para cualquier W físico que cumpla las hipótesis.
La otra ecuación de signo se deduce de Ward, y las
no de signo, incluidas todas las S, se anulan por
simetría. Las dos Cartan extras invariantes pueden
mantenerse fijas. Esta prueba subsume la reparación
explícita de W7/W8, pero no depende de conocer sus
coeficientes. Si la serie de W convergiera, el teorema
analítico daría también una rama local; aquí no se
afirma convergencia del desarrollo de cuerda.

Para D canónica, se considera la función momento en
coordenadas reescaladas. En v0 es cero, y en los
generadores rotos su derivada por gauge compleja
es la Gram positiva de los vectores tangentes.
La Gram es invertible en ese cociente. Como el
grupo combinado actúa unitariamente, la función
momento es equivarante y se puede restringir a sus
generadores invariantes: el teorema implícito real
formal restaura D mediante gauge compleja pequeña
que conserva S3 y el grupo no roto. Las F no cambian
por gauge holomorfa. La prueba no calcula el Kähler
físico, ningún potencial no perturbativo, ni
selecciona ε o un vacío.

## 5. La misma simetría protege masas a todo orden

Se debe contar después de eliminar la pareja de 84
pesada y los modos Goldstone. En cada componente
visible del 5 (color o débil) la transformación
G_R actúa sobre el índice visible por −1.
Las nueve F llevan la permutación de sabores
(3·triv+3·doblete), los dos adjuntos con un índice
oculto llevan cada uno H=2·triv+doblete; C con
un índice visible lleva signo⊗Λ²H. Las cuatro
direcciones Goldstone por orientación llevan H;
el script verifica los entrelazadores exactamente
en el Hessiano W5 y los rangos de sus tangentes.

|espacio|triv|signo|doblete|dim|
|---|---:|---:|---:|---:|
|5 bruto|7|0|5|17|
|anti5 bruto|5|1|4|14|
|Goldstone por orientación|2|0|1|4|
|5 físico|5|0|4|13|
|anti5 físico|3|1|3|10|

Una bilineal impar acopla trivial con signo y
doblete con doblete. Su rango máximo es
min(5,1)+min(0,3)+2 min(4,3)=7.
El rango líder W5 calculado es 5 para color y débil:
una masa trivial-signo y dos dobletes (4);
el criterio a todo orden permite levantar a lo
sumo otro doblete, **no los tres pares restantes**.

Para 10/anti10 el espacio ligero proviene de C
con tres índices visibles (1 estado por componente)
o dos visibles y un oculto (4 estados).
Sus representaciones son signo y signo⊗H,
respectivamente, porque G_R tiene −1 global
en cada índice antifundamental. El segundo no
contiene trivial; no hay una bilineal signo-covariante
entre ellos. Rango cero a todo orden (no hay Goldstone
en estas representaciones). Esto no niega el
polinomio W9 no nulo de #690: una contracción
individual puede ser evaluada no nula pero el
superpotencial completo en la rama simétrica
debe obedecer este veto. Incluso al resolver los
pesados y corregir los VEVs, el Hessiano efectivo
en un punto F plano invariante conserva dicho carácter.

Éste es un límite físico **condicional al lift y a
conservar S3**, no una exclusión de SU9 general.
Romper esta simetría de sabor en una dirección
que siga D/F plana es la siguiente pregunta.
También falta probar que el lift de los
intertwiners proyectados existe y que los perfiles
W5 que se requieren son efectivamente los físicos.

## Reproducción

`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`. Ejecutar
`opus_b46_su9_star_s3.py`: Hessiano neutro, menor
exacto, tangentes gauge, representaciones visibles,
covariancia de masas líder y reconstrucción del
espectro de 612 Weyl (54 trazas no cíclicas) para
las fases estabilizadoras S_U/t/k. `--algebra-only`
omite la reconstrucción de espectro. Los controles
de fase del padre de #687 y la relación de perfiles
de #690 siguen siendo los antecedentes. Las
conclusiones de todo orden son de simetría e
identidad Ward condicionadas, no se ha integrado
una amplitud W9 ni se ha probado convergencia.

### Tangentes que permiten salir de la rama invariante

En las 72 variables el núcleo de H5 se descompone
como 17 triviales, 1 signo, 11 dobletes. Los
tangentes gl4 tienen 5 triviales, 1 signo, 5 dobletes;
los cuatro U(1) espectadores rotos, reconstruidos
de la matriz de cargas de los F, tienen 2 triviales
y 1 doblete. Su suma es directa (la ruptura gauge
no tiene Cartan residual oculta fuera del SU3).
Al añadir las dos Cartan visibles triviales y las
nueve S (7 triviales, 1 doblete), el núcleo W5
módulo órbita gauge en el espacio neutro tiene
19 triviales y **6 dobletes**: 31 tangentes
holomorfas, de las cuales 12 rompen S3.
Esto no es una dimensión demostrada de un espacio
de vacíos: los dobletes pueden ser obstruidos por
derivadas superiores de W5 y términos posteriores.
Es un espacio de búsqueda preciso para escapar a
la protección de exóticos de §5.
