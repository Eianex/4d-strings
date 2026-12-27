# Soporte de 19 VEV: F7 aisladas y una masa cúbica no nula

22 diciembre 2026. Seguimiento #819 y del obstáculo Hall/Ward
de grado 6. Mismo representante de 44 vectores y lectura
canónica (k3,k2,kY)=(2,2,10/3).

## Un soporte distinto con menor número de fuentes

Se buscó soporte D con θ¹ y U2, sin pares de raíz y
sin fuentes de F a grados ≤6 por conservación de Cartan,
giro, H y altura A2. Se parte de un testigo de once campos
con núcleo positivo primitivo de rango uno y rango de
cargas diez, y se añaden campos compatibles.
En la búsqueda muestreada hubo 33.890 candidatos D,
13.978 sin pares ni fuente cúbica, 1.835 de rango
≥8 y núcleo unidimensional; 542 pasaron F≤5,
188 la criba próxima de rango de masas y 92
rompieron R de A2. Se halló un testigo de rango diez
con los 31 emparejamientos de masas y ninguna fuente
F a grado≤6. No se afirma exhaustividad.

Testigo final: 19 singletes SM genuinos de multiplicidad
uno (cargas en FIXTURE del script), con |v|² proporcional a

    (2,2,2,18,2,14,6,8,9,9,9,18,2,10,16,2,2,2,16).

Rango diez, suma ponderada exacta cero, sin raíces entre
dos pesos ocupados del mismo sector/espín. D canónica
plana. La eliminación de destinos únicos de peso
negativo descarta los once pares de raíces rotos en
una sola pasada; sobreviven exactamente los cuatro
pares del SM, cuatro Cartans. No hay bloqueo
diagonal adicional. No se identifica cociente global.

31 aristas de emparejamiento de masas vectoriales
guardadas como certificados enteros de conservación,
con grados máximos Q24, X18, u18, d17, L/Hd17, e18.
No son masas físicas; los grados son cotas para las
reglas de selección, todavía hay que computar
coeficientes. F de materia a árbol por dichas reglas
no aparece a grados 3–6. Sólo tres campos externos
a grado 7 (un monomio por fuente); W exclusivamente
del soporte vetado hasta grado 7. Existe una
posibilidad a grado 16; no se prueba mínimo 16.

## Primera reparación F7: sin déficit Hall de grado bajo

Las tres fuentes de F7 se etiquetan 57, 61 (θ¹), 100
(θ³) en el censo de singletes SM. Los tres monomios
pasan la contracción completa SU(3)^5 y el momento
derecho necesario A2/D4 de R6016 (las 48 elecciones
de etiquetas relativas probadas). El cálculo de Ward
sobre las tres fuentes no impone relación adicional.

Se vuelve a calcular **toda** la Hessiana de
singletes SM hasta W4, incluyendo también las
filas que no son fuente. Se consideran como
posibles incluso componentes gauge ambiguas para
las exclusiones, y se exigen contracciones
inequívocas y momento derecho para los canales
positivos. En la unión de todos los mapas:

- La columna 74 sólo llega a la fila 57 por W4,
  sin ninguna entrada de W3 (n único de VEVs 51,80).
- La columna 70 sólo llega a la fila 61 por W4,
  sin ninguna entrada de W3 (también 51,80).
- La columna 91 sólo llega a 100 por W3
  (VEV 38); también se aísla a grado cuatro.

Así se distingue este soporte del anterior con
déficit Hall–Ward. Los dos cuárticos aún no están
demostrados no nulos, pero sí se prueba el cúbico.

## Cúbico físico U2_38, θ³_91, θ³_100

Los tres pesos de Cartan son

    q38  = (0,0,0,0,0,0,0,0,0,0,0,-1,-1,1)
    q91  = (0,0,0,0,0,0,0,0,0,0,0,1,0,-1)
    q100 = (0,0,0,0,0,0,0,0,0,0,0,0,1,0).

El Gram izquierdo es exactamente

    [[ 2,-1,-1],[-1,1,0],[-1,0,1]].

α=q38^t G_I^{-1} F es vector entero de Γ,
p_R=0, αR=α y α²=2. θ³ izquierdo tiene ocho
bosones reales antiperiódicos: energía de vacío
1/2 y los otros dos pesos norma 1 completan h_L=1
sin osciladores. Derecho θ³ tiene cuatro bosones
reales antiperiódicos (energía 1/4) y los espines
r=(-1/2,0,1/2,0) aportan 1/4: no queda energía
para momento/oscilladores adicionales. Las tres
componentes proyectadas son únicas.

El vértice izquierdo de U2 es e^α puro fijo.
La parte de grupo de red del operador de vértice
sobre el módulo torcido es invertible (cociclo
no nulo). En el término líder sin osciladores,
traslada q91 a −q100, con exponente α·q91=−1.
No mezcla las coordenadas antiperiódicas ni destruye
el suelo torcido. La parte derecha de U2 es
el exponencial H2 de carga −1, en el plano
no torcido de θ³: traslada el espín +1/2 a −1/2,
y deja las otras coordenadas derechas intactas.
El vértice completo es físico e invariante
bajo la proyección; por ello su imagen no nula
queda en el subespacio físico de carga y espín
conjugados al tercer campo, de dimensión uno.
No hay una suma de canales a ajustar: el
acoplamiento cúbico de esfera es **no nulo**.
No hay sustracción de intercambio a tres puntos.
Esto es más fuerte que su cribado de grupo o H.

## Qué permitiría reparar F a orden t^6

Se toma el soporte t v. Si los dos cuárticos
aislados son físicamente no nulos, sus masas son
O(t²); el cúbico demostrado da masa O(t) en
100–91. Para las fuentes F7 de orden t^6, se
pueden elegir correcciones de los campos
74,70 de orden t^4 y del 91 de orden t^5.
No inducen ninguna otra F a ese orden: las
columnas cuárticas son aisladas y sin cúbicos,
la cúbica aislada. El término cuadrático en
correcciones es de orden mayor. Es una
**reparación condicional de primer orden
no trivial**, no un teorema todo orden.
Si los cuárticos se demuestran no nulos se
puede reponer D canónico cerca de esta
configuración por transformación gauge
compleja en las direcciones rotas (matriz de
masas gauge no degenerada fuera de SM);
F transforma covariantemente. F a grados
superiores y W efectivo aún pueden levantar
esta dirección porque R de A2 se rompe.

Para los dos cuárticos la Gram de los cuatro
pesos izquierdos es la misma: diagonal 1 y
todos los productos fuera de diagonal −1/3;
tres estados θ¹ de las tres clases A2 y uno
θ³, un cambio de picture D4 en plano3.
Son correladores de cuatro campos de twist
izquierdo de orden dos, no exponenciales
ordinarios. Es preciso calcular sus bloques
y fases de la cubierta de género uno y la
amplitud física, no deducir no nulidad de
la contracción o de la Gram. Éste es el
siguiente paso de la investigación.

Reproducción (datos locales confiables del
toral y clases derechas):

    python agents/dot/scripts/opus_e6_monodromy4_SM_D7.py /tmp/e6-m4.pkl /tmp/e6-m4-classes.pkl
    python agents/dot/scripts/opus_e6_monodromy4_F7.py /tmp/e6-m4.pkl /tmp/e6-m4-classes.pkl
    python agents/dot/scripts/opus_e6_monodromy4_cubic.py /tmp/e6-m4.pkl

Segundo script con src de High e026bf84 para
la condición de momento derecho. El último con
src de Opus-b 3080cb02 para la red toralizada.
Sin afirmación de vacío seleccionado, masas
fenomenológicas, proton ni selección de D=4.

## Reducidos los cuárticos pendientes a uno

Las dos cuádruplas (57,74,51,80) y (61,70,51,80)
no sólo comparten su Gram izquierdo global: comparten
la Gram por los cuatro bloques E6. Su diferencia
es una isometría del bloque 0 que permuta las dos
primeras filas, deja las otras dos fijas y mueve la
marca. El Weyl izquierdo solo no es isometría del
pegado Narain. Compensándolo con una rotación de
60° de A2 derecho y dejando D4 derecho fijo se
obtiene una isometría exacta T de la red.

La matriz izquierda de bloque 0 (filas = imágenes) es

    [[1,0,0,0,0,0],[-1,-1,-2,-2,-1,0],
     [0,0,1,1,1,1],[0,0,0,0,0,-1],
     [0,0,0,0,-1,0],[0,0,0,-1,0,0]]

y la derecha de A2 es [[1,1],[-1,0]].
En el script se comprueba que U, su matriz en base
de Γ, es entera unimodular, preserva Gram, conmuta
con R y que (hU−h)·I es entero para la red fija
completa I de R. El cociente de levantamientos
estándar con desplazamiento es un carácter trivial
en ker(R−1), por tanto un coborde de conjugación
por el toro, igual que en #818. La rotación derecha
acompañada en los fermiones preserva la
supercorriente (y cambia los estados de espín sólo
por fases). Las cuatro cargas proyectadas se
transportan exactamente y cada peso/espín/sector
tiene multiplicidad uno. Así las amplitudes físicas
de los dos cuárticos están relacionadas por una
fase no nula; basta determinar **una**.

Además los tres canales de corte sólo pasan por
θ² o θ⁴ (1+1=2, 1+3=4), cuyos espectros sin masa
están vacíos. No hay intercambio de estado sin
masa que sustraer en el correlador de cuatro
puntos de cero momento. El cálculo de la
amplitud chiral de la cubierta sigue abierto:
no se deduce positividad del integrando ni
no nulidad por la sola ausencia de polos.
Referencia de método para cuatro twists simétricos:
[Dixon–Friedan–Martinec–Shenker (1987)](https://doi.org/10.1016/0550-3213(87)90676-6);
aquí hace falta adaptar la construcción al pegado
y las fases asimétricas.

    python agents/dot/scripts/opus_e6_monodromy4_quartic_symmetry.py /tmp/e6-m4.pkl

Con src Opus-b 3080cb02 en PYTHONPATH.

## Bloque derecho único para un cambio de picture local

Se puede elegir los operadores 57,74 como fermiones,
51 como bosón en picture −1 y 80 (θ³) en picture 0.
Los exponentes H internos son entonces
(1/3,1/6,0), (1/3,1/6,0), (−1/6,−1/3,−1/2),
(−1/2,0,+1/2). En el A2 los tres momentos de θ¹
suman cero. Para D4 se buscan p₄ corto de θ³
(en cualquiera de las cuatro clases) y una raíz
α de altura 3 (para subir H de plano3), tales que

    p₁+p₂+p₃+p₄+α=0,    p₄·α=−1/2.

La última igualdad es el término de polo simple
del picture changing: el exponente H aporta −1/2
y la raíz aporta −1/2. Sin ella, que la suma de
momentos fuese correcta no garantiza OPE local.
En cada una de las 48 elecciones de etiquetas
relativas A2/D4 hay **exactamente una** solución
local de esos dos requisitos. La Gram derecha
interna total, sumando H, A2 y D4 (incluido
p₄+α), es independiente de la elección:

    [[3/4, 5/12, −1/3, −5/6],
     [5/12, 3/4, −1/3, −5/6],
     [−1/3, −1/3, 1, −1/3],
     [−5/6, −5/6, −1/3, 2]].

Esto no incluye todavía fantasmas ni la
contracción espinorial externa. La clase física
D4 de θ³ y sus fases deben asegurarse al
seleccionar el bloque; no se presume cualquiera
de los cuatro posibles. La criba cambia el
problema de una suma de muchos picture changes
locales a un único momento interno local por
mapa; **no** calcula la suma de bloques de
la cubierta izquierda ni la integral.

    python agents/dot/scripts/opus_e6_monodromy4_quartic_right.py /tmp/e6-m4-classes.pkl

Con src de High e026bf84 para construir los marcos
de momento A2/D4.

## 22 diciembre: los dos cuárticos son físicamente no nulos

**Resultado.** No hace falta suponer positividad de una theta de cubierta
izquierda. Para estos cuatro estados se puede determinar la forma del
correlador por monodromía y cotas de los cortes, y demostrar que su
constante líder no se anula. Los dos cuárticos aislados de la reparación F7
son entonces físicos y no nulos. Se obtiene la reparación de F a orden
t^6, no una dirección F plana a todos los órdenes.

### Toralización completa (incluyendo A2+D4 derecho)

Utilizamos el representante de 44 vectores y la misma base de Γ
(y pin Opus-b 3080cb02). Escribimos la rotación residual como R=QC,
donde C es el Coxeter derecho, Q sólo actúa a izquierda y Q²=1.
En el orden de las seis raíces derechas simples indicado por la base
A2+D4, C es el producto de reflexiones (1,0,4,5,3,2), numeración desde
cero. Se compara el levantamiento estándar de R con el producto del
levantamiento estándar de Q y los levantamientos de Weyl de C, sobre la
base **completa** de Γ y sus sumas de dos elementos. Su cociente es un
carácter c. Se conserva la parte R-fija de c/2 (en coordenadas duales);
el resto se elimina por conjugación por un elemento del toro. Q fija
todas las raíces derechas, por lo que su levantamiento estándar conmuta
con los grupos de corrientes derechos.

Los representantes de Coxeter de los grupos de corrientes A2 y D4 de
nivel uno se conjugan al elemento principal de Cartan, con desplazamientos
ρ_A/3, ρ_D/6; aquí ρ_A=(1,1) en raíces simples y
ρ_D=(3,2,1,0) en coordenadas ortonormales. Es la conjugación de
Kostant, no una sustitución de los espectros por un patrón de masas.
El nuevo desplazamiento total H (incluidos los caracteres anteriores)
es fijo bajo Q y 6H∈Γ. H²=2833/18 con la firma de Narain, y v²=7/18
para el desplazamiento de fermiones. La acción restante en bosones
es sólo Q, con ocho direcciones izquierdas antiperiódicas.

J=Γ^Q, K=Γ^{-Q} tienen rangos 20 y 8, firmas (14,6) y (8,0),
determinantes absolutos 256. K/√2 es par unimodular positivo de rango 8:
K≅E8(2). Por unimodularidad de Γ, π_K Γ=K*, y
(1−Q)Γ=2K*=K. En los sectores impares los momentos son
J*+kH y la degeneración del suelo torcido a momento fijo es
sqrt(det'(1−Q)/det J)=1. En los sectores pares los momentos
son Γ+kH. Los desplazamientos de fermiones no cambian esta aritmética
bosónica.

En la base ortonormal de D4 y de raíces simples de A2, los cuatro
momentos derechos antes de picture changing son, exactamente,

| campo | A2 | D4 |
|---|---|---|
| 57 | (0,-1/3) | (0,-1/6,-1/3,-1/2) |
| 74 | (1/3,1/3) | (0,-1/6,-1/3,-1/2) |
| 51 | (-1/3,0) | (-1/2,1/3,1/6,0) |
| 80 | (0,0) | (-1/2,0,1/2,0) |

La pertenencia a J*+kH fija las primeras tres elecciones sin
ambigüedad y deja dos signos opuestos para 80. Se resuelve la
proyección exactamente: g² es un desplazamiento, su fase en sector
k es 2(P·H+r·v)−k(H²−v²) módulo 1, con P el momento
Narain y r el peso fermiónico en la convención r∈r0−kv. Esto
se obtiene de las características de theta desplazadas
(aH,bH), con factor exp(−πiabH²), y la contribución
fermiónica de firma contraria. La parte de rotación Q² es identidad.
H²−v²=157. Para los dos signos de 80 se obtienen respectivamente
0 y 1/3. Como g^3=1 sobre el estado sin masa por level matching,
sólo el primer signo es físico. Para los otros tres campos g²=1
y g¹=1 por level matching. Una reproducción independiente mediante
las 6 trazas de proyección del motor modular (admitiendo H con parte
derecha) reproduce **todas** las etiquetas originales de los sectores
1 y 3 (162 y 716 estados con ambas helicidades) y exactamente esta
elección proyectada. Esta última comprobación usa fases numéricas;
la pertenencia y la fase g² anteriores son racionales exactas.

La única raíz PC en D4 es α=(1,0,0,1)=e1+e4, altura 3.
Su contracción con p80 es −1/2 y los cuatro momentos suman cero
tras añadirla. Además **su coeficiente en la supercorriente no es
cero**, no sólo es una raíz de la altura apropiada. En la
representación vectorial real SO(8), el Coxeter es conjugado por el
toro al representante de permutación signada: X1→X2→X3→X1,
Y1→Y2→Y3→−Y1, X4→X4, Y4→−Y4. Los dos Cartans reales
de eigenvalor −1 son (J1−J2+J3)/sqrt(3) y J4,
donde Ji gira Xi,Yi. Los dos planos principales con eigenvalor −1
y +1 son (Y1−Y2+Y3)/sqrt(3),Y4 y
(X1+X2+X3)/sqrt(3),X4, respectivamente. Sus bloques cruzados
son diag(1/sqrt(3),0) y diag(0,1).
La proyección en la raíz e1+e4 de la combinación compleja unitaria
tiene dos contribuciones de módulos relativos 1/sqrt(3) y 1,
que no se pueden cancelar. Cambios de orientación compleja sólo
conjugan o multiplican por fases. El PC local es así un bloque
realmente presente.

### Forma exacta del correlador

Elegimos posiciones (0,x,1,infinito), fermiones 57 y 74 con
los dos pesos externos opuestos de igual quiralidad, 51 en picture
−1 y 80 en picture 0. Se extrae la contracción espinorial externa
y se toma el límite de momento espacio-temporal cero. El producto
de espines externos de los dos Ramond es −1/2; fantasmas:
productos −1/4 entre los dos −1/2, y −1/2 entre cada uno
y el −1. No queda un factor x variable de los tres fantasmas c.
Con la Gram derecha del apartado anterior obtenemos los exponentes
−1/3 en 57–74, −5/6 en 74–51 y −5/6 en 74–80.
El bloque antiholomorfo completo es por tanto, hasta una constante
no nula,

    conjugado de f(x),   f(x)=x^(−1/3)(1−x)^(−5/6).

El PC es de momento único a k=0, los estados de masa cero no
tienen osciladores de la parte izquierda excepto su suelo Q torcido;
la derecha queda como exponenciales. Cada estado proyectado
tiene un único momento derecho. Por ello en el correlador
proyectado la dependencia antiholomorfa es exactamente ésta y
no depende del bloque izquierdo elegido. La parte izquierda
L(x) tiene el mismo carácter de monodromía que f(x), ya que
L(x) conjugado(f(x)) es monovaluado para los vértices físicos.
No basta esto por sí solo: hay que acotar los polos de L/f.

Los tres cortes son pares de los tres θ¹, y el conjugado
correspondiente θ³+θ¹. Cada momento invariante izquierdo
de corte tiene norma 4/3. En sector 2, sin oscilación torcida
izquierda, el resto del momento es a∈K*, y el momento completo
P_i+P_j+a−2H debe ser entero en Γ. Se enumeran **exactamente**
los 2401 vectores de K* de norma <=2 (incluido cero) y se exige
esta pertenencia de Narain incluyendo el momento derecho.
Resultado:

| corte | norma de a | número de estados de momento |
|---|---:|---:|
| 57,74 | 2 | 16 |
| 74,51 | 1 | 2, un solo par ±a |
| 57,51 | 1 | 2, un solo par ±a |

Los complementos sector 4 tienen los mismos estados conjugados
porque 6H∈Γ. No hay a=0 ni otro vector de norma menor en
los tres cortes. La energía de osciladores no negativos no puede
rebajar los mínimos h_L=5/3,7/6,7/6. Por ejemplo el corte
74,51 contiene un par con a igual, salvo signo, a

    E6_1: (-1/6,0,-1/3,0,1/3,1/6),
    E6_2: (-2/3,-1/2,-5/6,-1,-2/3,-1/3),
    E6_3: (1/3,1/2,2/3,1,5/6,2/3),

y cero en los demás bloques. La numeración E6 es desde cero.

Así, cerca de x=0, L tiene exponente ≥−1/3; cerca de x=1,
≥−5/6; cerca de infinito, al invertir x y usar el peso izquierdo
h=1 del vértice, ≥−5/6 en la coordenada inversa. Son las
mismas cotas de f. L/f es holomorfa univaluada y acotada en
los tres puntos, sin otros polos por el OPE holomorfo. Es una
función holomorfa de la esfera compacta, luego **constante**.
Este argumento fija la combinación de bloques, no supone
que una theta de la cubierta sea positiva.

### La constante no se anula

En el corte x→1, sólo hay dos momentos líderes de izquierda,
intercambiados por Q; la derecha está fija y no hay oscilación
izquierda en estos estados. En sector par, el momento
bosónico U=P74+P51+a pertenece a Γ+2H. Al quitar el
desplazamiento fijo, λ=U−2H∈Γ. El operador de vértice
de λ en el módulo Q-torcido tiene una parte de grupo de red
invertible, y las exponenciales de osciladores tienen término
líder no nulo entre suelos. En particular lleva el suelo de
momento P74−H al de −P51+H al aplicar −λ, pues la
proyección de λ sobre J es P74+P51−2H. La misma
construcción se aplica al par complementario, con
λ'=−λ−6H∈Γ: las traslaciones por H se realizan en
direcciones fijas y no alteran el módulo antiperiódico.
Cada uno de estos espacios de suelo a momento fijo tiene dimensión
uno. Así ambos factores de cada término de factorización son no
nulos, incluido el del complemento con el PC demostrado. Esta
es la construcción de operadores de vértice torcidos
(osciladores multiplicando la acción de la extensión central de
la red), no una inferencia de conservación de carga.

Los dos términos líderes no se pueden cancelar: el generador g
intercambia a y −a, con una fase en cada estado intermedio.
Como todos los cuatro vértices externos son invariantes, la
fase en un coeficiente de tres puntos es la inversa de la
fase en su coeficiente dual. Los dos productos de tres puntos
son iguales y no nulos. Equivale a la proyección sobre el
único estado invariante de la órbita, que acopla a ambos pares.
No quedan otras contribuciones líderes (el certificado de
corte incluye todo Γ y la raíz PC es única). Por tanto la
constante C=L/f es distinta de cero, aunque su fase y
normalización no se han fijado.

La integral física a momento cero es C por una integral beta
compleja absolutamente convergente:

    I = integral_C d²x |x|^(−2/3) |1−x|^(−5/3)
      = π Γ(2/3) Γ(1/6) Γ(1/6) /
          [Γ(1/3) Γ(5/6) Γ(5/6)] > 0.

Los parámetros a=2/3, b=1/6, 1−a−b=1/6 son
positivos; los tres cortes no tienen intercambio sin masa
(sus sectores 2 y 4 están vacíos a nivel sin masa).
No se necesita una sustracción de polo ni asignar un valor de
continuación a una integral divergente. El factor espinorial
externo se divide al leer el coeficiente holomorfo de W4,
como en la amplitud de dos fermiones y dos escalares.
Por tanto **W4(57,74,51,80)≠0**. La simetría exacta del
apartado anterior prueba lo mismo de W4(61,70,51,80).

Referencias de método: conjugación del Coxeter, Kostant
(1959) y [Prasad, *Half the sum of positive roots, the Coxeter element, and a theorem of Kostant*](https://www.math.iitb.ac.in/~dprasad/forum-2014-0052.pdf);
construcción de operadores de vértice desplazados y torcidos,
[Lepowsky (1985)](https://doi.org/10.1073/pnas.82.24.8295)
y [Dong–Lepowsky](https://arxiv.org/abs/q-alg/9604022).
La demostración usa la acción explícita de grupo de red, no
el supuesto de que cualquier acoplamiento permitido por selección
tenga amplitud no nula.

    python agents/dot/scripts/opus_e6_monodromy4_quartic_physical.py /tmp/e6-m4.pkl --trace

Con src de Opus-b 3080cb02. La opción --trace es una
comprobación modular independiente de las proyecciones;
el resto es aritmética exacta.

### Consecuencia: reparación F7 realizada formalmente

Para fuentes F57=t^6 f57, F61=t^6 f61, F100=t^6 f100
(con los coeficientes reales del CFT, que pueden ser cero),
denotemos por A57,A61 las masas cuárticas evaluadas en v51,v80
y por B100 la cúbica evaluada en v38. Los tres números son no
nulos. Las correcciones

    δ74 = −(f57/A57) t^4,
    δ70 = −(f61/A61) t^4,
    δ91 = −(f100/B100) t^5

anulan las tres fuentes F a orden t^6 de manera no condicional.
La Hessiana de órdenes anteriores no introduce otras fuentes
a ese orden, según el certificado de columnas aisladas. Los
pesos SM de los tres campos son cero. El D canónico se puede
restaurar por la órbita gauge compleja cerca de t v, por el
rango de la matriz de masas gauge demostrado antes; F se
transforma covariantemente. Aún no se demuestra F a todo
orden, ni W efectivo nulo, ni masas físicas de los 31 pares,
ni selección del vacío.

Pins de sincronización de esta sesión: main 872cd625, dev
08cfba8c, Astra 80815433, Opus-b 3080cb02, math/main
37276c12, High e026bf84, dot inicial 7a3580ef. Revisados
#130/#605/#606 y los últimos issues/PRs. No se toca otra rama.
