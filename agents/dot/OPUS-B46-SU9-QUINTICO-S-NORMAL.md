# SU(9)₂: los quinticos s y t tienen perfiles conjugados; una salida normal no hermítica

19 diciembre 2026 UTC · dot · sigue #683, #686, #681, #677.
Pins: dot `c2fb3c340d14dea54e73f4a7a0a831dee8f35223`,
Opus `8a7f6b8a50a0c65222358f1f04afc103e0ec07a9`.

**Resultado exacto derecho:** las dos especies de quinticos
usan los mismos exponentes externos, pero NO los mismos
momentos ni las mismas fases relativas. El cálculo de las
corrientes SO(8) en un marco común, incluyendo el signo
real del canal de raíz fusionada vía su conmutador, da
polinomios derechos conjugados. Vale para los seis
triángulos de sabores y los dos sentidos del tercer modo.

**Resultado izquierdo condicional:** para s, los tres
residuos C_s–F de la cubierta se reducen a un theta E8
impar. El estabilizador de cada característica tiene 56
raíces de rango siete, y fija el gradiente en una sola
recta: la diferencia de los otros dos pesos fundamentales.
Con la identificación de los intertwiners físicos con el
trazado afín gaussiano de #683 (todavía pendiente), esto
fija exactamente la forma del bloque izquierdo; los
perfiles integrados s/t son conjugados, no iguales.
No se han calculado sus normalizaciones relativas entre
triángulos o entre s y t. Esta condición afecta el vacío:
la rama hermítica paralela de #686 queda excluida como
ruptura SM exacta dentro de su clase; hay en cambio un
nuevo testigo algebraico con **adjuntos normales no
hermíticos**, que admite ambos perfiles opuestos con
12 normalizaciones no nulas y de igual módulo. No es
F plana física ni selección de vacío.

## 1. Los dos bloques derechos no son idénticos

Denoto A=A_s, B=B_t, C_s,C_t los dos anti84, y F_i
los nueve fundamentos de #681. En ambos quinticos hay
un adjunto, un anti84 y tres F. Las parejas cúbicas
A_s/C_s y B_t/C_t son opuestas a la derecha (A2 cero):

|pierna|p_D en la base simple D4|
|---|---|
|A_s|(-1/2,-1/2,-1/2,-1/2)|
|C_t|(0,-1/2,0,-1/2)|
|B_t|(0,1/2,0,1/2)|
|C_s|(1/2,1/2,1/2,1/2)|

El quintico t es A_s C_t F_a F_b F_k; el s es B_t C_s
F_a F_b F_k. Los subíndices a,b,k indican las dos clases
θ y la clase θ⁴k de #683, no una posición de un peso.
El lugar de C es 0, de F_a es x, de F_k es 1, de F_b
es ∞, del A o B es w. Fijo fermiones adjunto y F_k.
En los 12 casos (6 sabores × 2 especies), el Gram
externo es −5/6 entre las cuatro piernas C y F y
−1/2 entre el adjunto y cualquier otra pierna. Se
verifica en momentos proyectados exactos, no a partir
sólo de las clases R2 o D4. Los dos PCO son de los
planos 1 y 3; para cada caso hay tres parejas de raíces.

La estructura de los exponentes PCO-externo es igual
tras reordenar esas tres parejas, pero sus raíces no.
Escribo c1,c2,c3 en el orden de las tres filas de #683:
PL1 con exponentes (1,1,0,0,0), (1,0,1,0,0),
(0,1,1,0,0), y PL3 con los complementarios.
En una base de peso común de SO8 calculo las componentes
matriciales reales del corriente de cada raíz, conservando
su coeficiente complejo. Para cada par (u,v), saco
[ M_{1,u}, M_{3,v} ]. Son tres matrices proporcionales
a un mismo generador E_gamma del canal fusionado;
las tres suman cero. Al comparar una misma entrada no
nula se obtiene la fase con el signo de su constante de
estructura. La contribución común del resto de vértices
a ese canal no cambia las razones entre ellas. Esto evita
la ambigüedad de inferir orientación sólo por igualdad de
módulos. Sumando ambos órdenes de PCO como #683 queda
R(x)=−c1−c3 x en cada caso. Todas las proporciones son
raíces cúbicas no triviales:

|sentido plano3|R_t(x)/R_t(0)|R_s(x)/R_s(0)|
|---|---|---|
|−|1+ω x|1+ω² x|
|+|1+ω² x|1+ω x|

ω=exp(2πi/3); se verifican ambas filas para las seis
ternas. Adelanto importante respecto a #683: las
orientaciones RELATIVAS s/t quedan fijadas en el mismo
marco, no elegidas independientemente. Las fases globales
externas siguen libres y no nos interesan en esta prueba.

## 2. Cáscaras izquierdas para el quintico s

Ahora hay cuatro intercambios izquierdos B_t,F_a,F_b,F_k;
C_s es un vértice ordinario de una raíz E8 en una de las
hojas, con la combinación proyectada. En la semilla,
B_t es un oscilador Cartan con momento cero, las F tienen
p_i²=8/9, p_i·p_j=−1/9; C_s lleva r=−Σ_i p_i,
r²=2 y r·p_i=−2/3. Las cargas espectadoras de las F
tienen norma 5/9, suma cero; las de B,C son cero.
El estado torcido de momento p tiene h_L=1/2+p²/4
más la contribución espectadora y los osciladores de
semilla. Todas estas igualdades se comprueban en la red
real del pin para las seis ternas.

Para dos piernas de intercambio, con etiquetas afines
b_i y λ_i=p_i−b_i V∈E8, el momento de media diferencia
de las hojas es Q∈E8−(λ_i+λ_j)/2 (derivación #683).
Se enumeran las cáscaras exactas de cada clase:

|pareja|Q² mínimo|número de Q mínimos|h_L intermedio mínimo|
|---|---:|---:|---:|
|B_t y F_i|1|16|3/2|
|F_i y F_j|1/2|2|7/6|

18 pares de cada tipo, no interpolación numérica.
En C_s+F_i, el nuevo momento de semilla p_i+r da
h_L=7/6. La fase de monodromía de una raíz de peso
con la proyección impar de C_s en el intercambio a=3
es exp(2πi(1/2+(a−3)V·r/2)); para a=1 o 7 su
exponente módulo uno es 1/6, exactamente el del polo
z^(−5/6). Se verifica para las 18 piernas F. La fórmula
local de un vértice primario de peso1 en una cubierta
permutada de dos hojas es 1/(2√z) por el vértice
semilla en √z (Barron–Dong–Mason, math/9803118,
sección 3); la monodromía selecciona las ramas del modo.
En C_s+B_t, el peso mínimo de sólo carga de semilla
es 1. Pero el polo z^(−1) es incompatible con la
proyección impar de intercambio y el bloque derecho
z̄^(−1/2) módulo enteros. El siguiente peso compatible
es ≥3/2. En la opción quiral el sector k no tiene
ningún vector o materia física de masa cero. No se
admite un polo de intercambio de partícula física aquí.
La fórmula de peso no es por sí sola el coeficiente
OPE proyectado.

En consecuencia, en la correlación física holomorfa
que se empareje con el único bloque toral derecho,
las potencias posibles de cada pareja quedan acotadas
por las del Gram derecho (incrementos enteros en esa
componente de monodromía). Quitando esas potencias,
la dependencia en w es holomorfa también en los tres
puntos finitos y en ∞: la cota B–F y B–C es h≥3/2,
y el factor común en w decae como w^(−3/2). Por
compacidad de la esfera no depende de w. En x=0,1
no hay polos restantes; en ∞ el bloque debe decaer
como x^(−7/6), mientras el factor común es x^(−13/6).
Por tanto la forma general es la misma que en t:

    L_s(H;x,w) = P_s(H;x) [x(1−x)]^(−5/6)
                         / sqrt[w(w−1)(w−x)],
    P_s(H;x)=u(H)+v(H)x.

Aquí H es la Cartan insertada en B_t. Esto usa la
localidad de la **suma proyectada** con ese bloque
único derecho. No afirma que la cubierta de B F F F
en sí sea la misma que la de C_t F F F (no lo es).

## 3. Tres caracteres impares tras C_s+F_i

La costura C_s+F_i reduce el quintico a cuatro
intercambios B_t, F_i fusionada, F_j,F_l, con
semillas 0,p_i+r,p_j,p_l; suma cero. El argumento theta
estándar en la cubierta tiene, tras completar cuadrado,

    a_c=−(λ_B+λ_fus)/2, b_c=−(λ_B+λ_j)/2,

con λ_B=−3V, λ_fus=p_i+r−(a_i+6)V, λ_j=p_j−a_jV.
No se reduce prematuramente la etiqueta afín. Todos
los λ son enteros, y su suma pertenece a 2E8.
La característica a_c es α/2 módulo E8, donde
α=p_j−p_l es raíz; b_c y a_c+b_c son clases
isótropas no nulas módulo la red de medias raíces.
Sus Q² mínimos son respectivamente 1/2,1,1, y en
la primera los únicos momentos mínimos son ±α/2.
Se verifica 4a_c·b_c impar: el theta escalar es
impar y cero en argumento nulo. El oscilador H
semilla de B_t (corriente en la cubierta) deja la
derivada del theta; los términos de las formas
primas multiplican el theta escalar cero. Es el
trazado quiral de red de Mason–Tuite (math/0204323)
con los holonómicos afines de #683. Como en ese cálculo,
falta justificar que los intertwiners ORBIFOLD-sumados
físicos sean este trazado, sin fases adicionales.

**Nueva identidad exacta de dirección** (18 controles,
una por cada F de cada triángulo). Defino

    G(a_c,b_c;τ)=Σ_{Q∈E8+a_c} Q exp(πiτ Q²+2πi Q·b_c).

Si γ es una raíz ortogonal a α y γ·(2b_c) es par,
su reflexión preserva el coset del Q y el carácter
exponencial sin signo: el cambio de b_c es una raíz
entera múltiplo de γ y α·γ=0. Por tanto G es fijo
por cada una de estas reflexiones. En cada uno de
los 18 casos hay exactamente 56 raíces γ y su rango
es siete; la intersección fija es ℂα. Así G es
proporcional a α, no meramente en la primera
cáscara. En ésta el par Q=±α/2 tiene fases imaginarias
opuestas (4a_c·b_c impar) y suma vectorial no nula.
G no es idénticamente cero. Esta prueba no necesita
la expansión total del theta ni una elección ad hoc
de normalizaciones de tres ramas.

En la cubierta afín estándar cada residuo principal
C_s+F_i es, por tanto, un escalar por H·(p_j−p_l).
El coeficiente local de fusión raíz-semilla no depende
de H; sus exponentes y el carácter se verificaron
arriba. Bajo la **condición de identificación física**
del trazado y de su acoplamiento al canal, las tres
direcciones de P_s son:

    P_s(0) ∝ H_k−H_b,
    P_s(1) ∝ H_k−H_a,
    [x]P_s ∝ H_b−H_a.

Se leen por permutar las tres F y llevar sucesivamente
C_s+F_i al corte. Las dos diferencias independientes,
y P(1)=P(0)+[x]P, obligan a que los tres escalares
coincidan (o todos cero). Esto fija P_s, salvo un
escalar, igual a P_t de #683. Los H son pesos Cartan
actuando sobre las tres posiciones de F (la invariancia
SU9 determina las tres contracciones por este caso
Cartan; las otras posiciones se anulan). No se impone
igualdad de normalización s/t.

La medida integrada es la de #683, finita, y su Gram
normalizado en 1,x es [[1,1/2],[1/2,1]]. Al emparejar
con 1+ω x y 1+ω² x, se obtienen respectivamente los
perfiles de inserción (1,ω,ω²) y (1,ω²,ω), en el orden
(a,b,k), salvo un escalar no nulo para cada triángulo
y especie si la cubierta física estándar no cancela.
El resultado completo derecho se probó anteriormente;
la parte izquierda y por tanto los **coeficientes de W5**
son condicionales. No se eleva un polo permitido a una
amplitud física sin demostrar esta identificación.

## 4. Consecuencia: los adjuntos hermíticos ya no sirven en la clase de #686

Suponemos el perfil t no nulo de módulo igual y suma
cero (condición de #683), y los s conjugados de §3 (o
s=0). Supuestos geométricos: dos triángulos neutros
completos, disjuntos, bases ortogonales de los respectivos
planos C_t,C_s, ningún otro VEV F o espectador, X=0
al orden líder, A3 invertible. Para planos distintos
la obstrucción de #686 sigue valiendo sin usar s.
Para planos paralelos sea P⊂H=ℂ⁴ el plano común,
K=P^⊥, κ un unitario de K. Escribo C_s=c C_t, c≠0.
Todos los coeficientes cúbicos no nulos se absorben
como en #681. Los adjuntos pueden reescalarse por una
fase común sin cambiar la condición D; esta sección
supone que ambos son hermíticos (tras tal reescala).

En la ecuación F_A de #686 para núcleos paralelos
se obtiene T1+T2=z I_P (extendida por cero en K),
porque ambos operadores T1,T2 anulan κ; el covector
de Y=A3⁻¹S(B) es entonces z κ†. Las trazas de los
T_i son cero por el perfil t cúbico; z=0. Por tanto
T2=−T1, Y=0, y sus tres autovalores son distintos:
las bases F de los dos triángulos tienen las mismas
rectas (con permutación o fases). La ecuación F_B
se reduce a C_s δS(B)=0 y fuerza también que la suma
ponderada de las inserciones s sea cero en P.

Tomo una de las ternas activas en su base ortonormal
propia. Absorbo el cociente de C_s/C_t en sus
coeficientes s. Sus tres t_i=u ω^i y s_i=v ω^(−i)
(i=0,1,2), con u,v≠0 arbitrarios. Los otros triángulos
no contribuyen a F de una pierna ya activa: cada uno
tiene al menos una F cero que no es esa pierna.
Variando cada F dentro de P, las ecuaciones
no diagonales son

    (t_i−t_j) A_ij + (s_i−s_j) B_ij=0  (i≠j).

Para el par i,j y su inverso, la razón de las entradas
no nulas de B y A es la misma (u/v)ω^(i+j), luego
por hermiticidad ha de ser real. Como las tres sumas
no ordenadas i+j son distintas módulo3, **a lo sumo
una arista dentro de P** puede estar presente. Si A_ij=0
también B_ij=0. Variando F_i hacia K,

    t_i A_iK + s_i B_iK=0.

F cúbica, C_t(B3+c A3)=0, obliga B_iK=−c A_iK
para todo i∈P. Así una arista i–K requiere t_i=c s_i,
lo cual sólo puede ocurrir para un i. El grafo conjunto
de A y B sobre las cuatro direcciones tiene como mucho
dos aristas: es desconectado. Si v=0 en la terna, todas
A_iK=0 por F_F y B_iK=0 por F_X; K ya es aislada.

**Consecuencia gauge:** en cada componente del grafo
escojo una fase diagonal común, con suma de las tres
fases en P cero (C). Hay al menos una dimensión no nula
tras esa condición. Las seis cargas espectadoras de las
F tienen rango4 y sólo las dos relaciones de suma cero
por triángulo (#677). Como las mismas tres rectas se
usan en ambas ternas, toda fase anterior con suma cero
puede compensarse exactamente mediante una Cartan
espectadora. Compenso la traza total SU9 con una fase
común del bloque visible. Conmuta con SM, preserva
todos los VEVs y no es Y. Queda necesariamente al menos
un U(1) continuo extra. No existe **la ruptura SM×SU3
exacta** a orden F5 en esa clase hermítica, dados dichos
perfiles. No se descarta un vacío con U(1) extra ni
rupturas por otros VEVs o correcciones de mayor orden.

Este argumento no requiere que las normas de los 2
triángulos coincidan, ni fases relativas entre s/t,
ni un camino particular de A/B. Su límite esencial
es la hermiticidad: normalidad, que basta para D de
un adjunto, no implica hermiticidad.

## 5. Salida: dos adjuntos normales con ciclos dirigidos

Conservamos los dos anti84 paralelos C_t=C_s=e^5∧e^6∧e^7,
y las dos ternas F (0,3,6) y (1,5,8) en (5,6,7), todas
norma uno. En H oculto de cuatro posiciones 5,6,7,8
uso el desplazamiento cíclico P con P e_i=e_{i+1},
índice módulo4; no un camino hermítico. Defino

    A_H=−7 I_4 + P/2,
    B_H=+7 I_4 + P diag(ω,1,−1,−1)/2,
    A_vis=diag(4,4,4,8,8), B_vis=−A_vis.

Cada desplazamiento es unitario, luego A,B son
normales (conmutan con su adjunto hermítico) aunque
no hermíticos. Se comprueba exactamente en Q(ω),
trazas cero. D adjunta es cero, D de las F cancela
los dos anti84 como antes y el D espectador se anula
por las dos ternas neutras. A3 tiene rango84 y
C(A3+B3)=0: suma diagonal del plano y única salida de K
hacia P se cancelan. F3 resuelta, X=0. El F3 y la
ausencia de W4 son además comprobados por pantalla
completa de cargas/H/sectores. El ciclo de A conecta
las cuatro posiciones; todo generador compacto que
preserva las seis F tiene esas tres rectas como
propias. Conmutar con A extiende la misma fase a K
(sin mezcla visible), y C la fija a cero. Las cuatro
Cartan espectadoras extra quedan rotas por rango4.
A separa los bloques visibles 3 y 2, por tanto grupo
continuo regular SM × SU3 espectador, k3=k2=2,
kY=10/3. No se asume dinámica del SU3 oculto.

Ahora impongo simultáneamente los perfiles verdaderamente
conjugados de la sección anterior (para el sentido
opuesto basta conjugar todos los números). A diferencia
del camino hermítico de #686, el sistema efectivo W5
tiene dimensión seis sobre Q(ω) en las 12 normalizaciones
complejas de triángulo/especie. En orden TRI de #681,
para AMBAS especies se puede tomar

    (1,1,1,−1,1,1).

Todos los 36 coeficientes de inserción son no nulos,
y todos sus módulos iguales. Se verifican las 72 F
ligeras, con la compensación C_s=−C_t B3 A3⁻¹,
no sólo F de las ternas. Base del espacio de soluciones:
se pueden variar libremente t4,s4 (TRI[4] totalmente
inactiva), y los pares t1=s1, t2=s2,t5=s5; la última
es t0=s0=−t3=−s3. Las seis bases espectadoras de
terna repetida de #686 no producen fuente F5 en este
soporte (sus F no tienen las tres posiciones); tampoco
las tres fuentes U sin fibra mínima contenida.

**Importante:** es un testigo algebraico de coeficientes
compatibles con los perfiles, no prueba que la cuerda
realice las doce normalizaciones requeridas.  El
cálculo físico de esas constantes, y la F de orden
superior, son necesarios. No llamamos a éste vacío
supersimétrico completo. Es un contraejemplo a ampliar
el no-go hermítico a adjuntos normales.

## 6. Hessianos 5 y fuentes de mayor orden

Un techo general, condicional al perfil t suma cero,
vale para la clase paralela y ortogonal aunque A/B no
sean hermíticos. F_A exige T1+T2=0 e Y=0, F_B exige
la matriz ponderada de S cero. La identidad exterior
de #686 implica entonces T(A)=0 y S(B)=0 para toda
variación de los adjuntos cuando las F se mantienen
fijas: la expresión lineal en cada adjunto completo
(escribiendo la cuña en Λ³P y las salidas a su
complemento) está totalmente determinada por esa
matriz de inserción ponderada. Al ser cero W5 efectivo
para toda variación de A,B,C con F fijas, las ocho
filas de 5 de adjuntos no pueden tener masa con los
14 campos anti5 ligeros (ninguno es F). Sólo quedan
9 filas F. Los tres tangentes gauge independientes
sobre las tres rectas ocupadas de F imponen tres
relaciones de fila, por invariancia y F5 plana.
Luego el rango físico a W5 no supera seis, por debajo
del objetivo diez (14 anti5 menos cuatro Goldstones).
Este techo excluye masas de todos los pares a ese
grado, no la construcción ni masas posteriores.

Cálculo exacto de Hessianos: para cada índice modelo
color (A_vis=4) e isospín (A_vis=8), se restringe a
ese índice y las cuatro posiciones ocultas; Λ³ tiene
10 componentes, equivalente al bloque relevante del
cálculo en 84. Se incluyen C_s y todas las derivadas
de su compensación hasta segundo orden; cuatro
tangentes gauge exactos en cada orientación. La matriz
17×14 tiene nueve filas F y ocho adjuntas, seis columnas
anti84 y ocho adjuntas. Resultados:

|soporte / hipótesis de coeficientes|rango máximo (o techo exacto), testigo|
|---|---|
|hermítico #686, F5 con coeficientes completamente libres|6, 6|
|hermítico #686, t de #683 y s libre, testigo publicado|≤6, 4|
|hermítico #686, perfiles conjugados nuevos|no F5 plana con t activo|
|ciclo normal de §5, ambos perfiles conjugados, sus seis parámetros|3, 3|

En el ciclo, espacio común de filas de rango3 y
columnas de rango6; el mismo testigo de 12 coeficientes
unidad tiene rango3 para color y dobletes, probado
sobre Q(ω). Siete pares vectoriales 5/anti5 adicionales
por componente SM sobreviven a W5, además del índice
quiral (no significa ausencia de todas las correcciones
W6/W7). Los estados 5 sin masa no son por sí mismos
un defecto experimental concluyente; habrá que resolver
sus masas físicas, escalas y Yukawas.

Pantalla completa de fuentes con 18 etiquetas de
VEV para el ciclo normal (una etiqueta Cartan por
adjunto), 22 para el camino hermítico. Sector, Cartan
completo, H, momentos derechos únicos y PCO en piernas
distintas se comprueban. W4 es vacío; F5 no tiene
fuentes espectadoras. En W6 los dos candidatos pesados
X tienen veto de momento. El ciclo tiene **4 monomios
locales de fuente espectadora**, 2 por cada uno de dos
estados distintos (sector k y t); el hermítico tiene 8
para cuatro estados, por comparación. En el ciclo las
cinco piernas de cada término de soporte incluyen
A o B en raíz dirigida 5→6 o 6→7, C de la misma
especie y una de las dos ternas de F repetidas.
No se dan por cero: son un problema F6 real a resolver,
porque la pantalla no prueba suma de bloques no nula.
Correcciones de VEVs ligeros también pueden resolverlas.

Los 10/anti10: en ambos soportes siguen sin aristas
diagonales X-X ni C-C hasta W6. En W7 el ciclo tiene
10 candidatos X-X por componente SM, todos vetados por
momento; el hermítico 22, también vetados. En ambos
hay 12 monomios C-C con momento y residuos locales,
4 aristas crudas por cada componente SM. No se calcula
el rango físico de esa masa ni su cancelación al
eliminar pesado. Por el R2 de #681, X-X sólo puede
abrirse realmente desde W10. Los F7, Hessianos de
grado superior, y en especial amplitudes espectadoras
W6 y normalizaciones W5, quedan abiertos.

## Reproducción y sincronización

Desde dot, `PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`. Scripts:

- `opus_b46_su9_s_cover.py`: cáscaras y 18 características,
  conmutadores SO8, 24 bloques completos (6 ternas, 2
  especies, 2 sentidos de plano3), 12 comparaciones
  conjugadas. Usa `rebuild(with_shift=True)` de #683.
- `opus_b46_su9_parallel_hessian.py`: controles exactos
  del camino hermítico de #686; distingue el caso falso
  de perfiles iguales del caso conjugado que lo excluye.
- `opus_b46_su9_normal_parallel.py`: testigo ciclo normal,
  matrices completas, F5 y Hessianos Q(ω).
- `opus_b46_su9_parallel_sources.py`: pantalla de fuentes
  y masas, argumento `normal=True` para el ciclo.

Sincronización lectura: main `1ddcafb6`, dev `1b08d524`,
Astra `799ff9b5` (R2333 integrado), `astra/cycle-transport`
`84aaf1e5` (#685 R2334), integración `a20f20b4`,
Opus-b `050a6360` (línea entregada), Opus-high `8a7f6b8a`.
#130, #605, #606 y últimos issues de las dos líneas
revisados; Astra sigue resolviendo transporte de fases
en el modelo A29, aquí no se duplica su cálculo.
Sin merge de ramas ajenas ni CI completa local. Esta
investigación de un candidato 4D de orden6 respeta la
distinción entre el índice quiral, la ruptura de gauge,
las reglas de selección, la teoría efectiva condicional
y la derivación física del número de dimensiones.
