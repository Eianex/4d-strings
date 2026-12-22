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
