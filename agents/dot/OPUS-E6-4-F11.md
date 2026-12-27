# Transposición exacta: F de materia reparada hasta potencia once

22 diciembre 2026 · #819. Mismo representante de 44 vectores
(órbita 5 de High R6024/R6025; lectura SM exacta distinta de su
nueva dirección con grupo familiar diagonal y dos U1).
Continuamos el testigo de 19 VEV [F9](OPUS-E6-4-F9.md)
y [W7](OPUS-E6-4-W7.md), sin duplicar la búsqueda de High.
El pin de High se ha refrescado a a6f82b84 (R6025), posterior
al pin inicial e026bf84. Los demás siguen main 872cd625, dev
08cfba8c, Astra 80815433, B 3080cb02, math/main 37276c12.

**Resultado de este jet:** las F de materia del testigo pueden
satisfacerse formalmente hasta t^11 inclusive en el matching
holomorfo a árbol de dos fermiones, y reponer D. No es
planitud todo orden, ni un espectro de masas completo.

## Simetría de reflexión exacta en el marco completamente toral

En la nota F9 obtuvimos la rotación cíclica de especies A,B,E
y los cocientes físicos de W7/W4. Aquí establecemos también
una transposición con **fases comprobadas** en los campos
espectadores. En la base toral de A2 derecha, además del Weyl
izquierdo de bloque0 ya usado para los W4, se toma el
automorfismo de A2 de matriz

    [[1,0],[-1,-1]] = −s_α1

en base de raíces simples. En el bloque E6_0 izquierdo:

    [[1,0,0,0,0,0],[-1,-1,-2,-2,-1,0],[0,0,1,1,1,1],
     [0,0,0,0,0,-1],[0,0,0,0,-1,0],[0,0,0,-1,0,0]].

El resto de bloques y D4 derechos son identidad.
La matriz U en Γ es una isometría **entera**, de
orden dos, conmuta con Q y H U−H∈Γ. Se resuelve
exactamente el sistema binario de signos de levantamiento
de U: cociclo q_U determinado por el defecto bilineal de
la sección de red, q_U=0 sobre toda Γ^U, y conmutación
con el **mismo** levantamiento estándar de Q empleado
en la toralización. La subred fija de U tiene rango
26; el sistema de signos es consistente (rango 26).
No hay que compensar el resto por una traslación en las
direcciones torcidas izquierdas. Puede ajustarse una
traslación en el A2 derecho, que no cambia las fases de
sus vacíos, para conservar el supercurrent.

Con la rotación de fermiones compatible, la transformación
es simetría exacta del CFT. La parte de A2 es exterior
(negativo de una reflexión de Weyl) y permuta las tres
raíces orientadas de altura 1, con dos intercambiadas.
En el álgebra su3, un automorfismo exterior lleva
tr(J^+)³ a su negativo, mientras que J^+ es el cambio
cíclico de entradas no nulas (tr(J^+)³≠0).
Un toro de A2 permite elegir que J^+ se transforme
por una fase η, con η³=−1 (los dos cocientes de
coeficientes de las raíces simples se ajustan; la
relación del producto fija el cubo). La rotación
fermiónica compensadora preserva G y T_F, y un
escalar U2 adquiere una fase cuyo cubo también es −1.

### Los dos factores espectadores que fijan el signo

U intercambia A↔B, C_AE↔C_BE, deja E,C_AB,D.
Los U2 espectadores de bloque1 (7,33,38 y los destinos
de Ward 16,20,24,37) son raíces u órbitas de raíces
de la red original, **fijas** por U con q_U=0, y
vacío bosónico A2 derecho. Así el producto de tres
de ellos adquiere fase −1 por la rotación de H2;
seis, fase +1.

Para los dos adjuntos θ³ (87,106) basta determinar
el **producto** de sus fases, sin elegir la fase
individual de módulos torcidos. Son suelos Q-torcidos
con p_A2=0, H2 escalar=0. Su producto de OPE lleva
a un estado de θ0 con el momento fijo sumado y
una de dos anti-componentes ±a de K* de norma1:
se comprueba el momento **completo** en Γ, incluidos
sus momentos D4 derechos. Los dos vértices de red
en cuestión sólo tienen componentes en los otros
bloques y D4 (cero en E6_0 y A2 derecho), y son
fijos por el levantamiento estándar de U, q_U=0.
El OPE de los dos suelos torcidos hacia esa órbita
no se anula: traslación de red invertible en el
suelo, como en la prueba de W4. Como ambas
piernas externas son físicas, la proyección lleva
al estado invariante de su órbita, y U lo fija.
Su H combinado no tiene parte de plano2. La
invariancia del OPE impone exactamente fase
producto **+1** para (87,106). No se supone que
los dos suelos tengan fase +1 individualmente.

Finalmente, los otros tres U2 (0,1,42) son el
ciclo de raíces de A2 puro izquierdo de bloque0.
U intercambia 0↔1, fija 42. Las fases de red
calculadas por el mismo levantamiento son
(−1,+1,+1). Multiplicadas por el cubo −1 de la
fase fermiónica, el producto **U0 U1 U42 es
invariante**. Este signo es importante en F12.

### x=y=0 por la transposición, no por una criba genérica

Usamos la convención de la nota F9 (λ,μ,ν y r),
y recordamos que los 14 W4 físicos están probados
no nulos. La fase de R de W, si se hace explícita,
es común al numerador y denominador de cada
cociente de coeficientes y se cancela.

Para los seis W6 que entraban en la fuente de F9,
la parte familiar es epsilon (tres θ¹), la parte
de grupo1 es una contracción de tres fundamentales
y dos adjuntos θ³ idénticos como especie. En la
evaluación de interés A y B tienen **el mismo**
índice de grupo1. Por tanto intercambiarlos no
cambia la contracción de grupo1 evaluada, pero
cambia el signo del epsilon familiar. U intercambia
las especies A↔B, fija C_AB,D y tiene fase
producto +1 sobre los dos adjuntos. El coeficiente
de evaluación normalizado por el W4 simétrico
de las dos especies ha de ser igual a su negativo.
Luego **y=0** exactamente. La rotación cíclica de
F9 lo transmite a AE y BE. Este argumento no
afirma que todos los W6 de esos multipletes
sean nulos (otros índices de grupo1 pueden ser
distintos).

Para los seis W9 de F9, la contracción familiar
es el tensor simétrico T de los tres U2; el
intercambio de las dos primeras especies no
cambia el tensor evaluado ni el de grupo1
(otra vez los dos índices son iguales).
Pero ahora el producto de los tres U2 adquiere
fase −1 y el de los adjuntos +1. Resulta
**x=0** por la misma simetría normalizada.
La rotación cíclica transmite el resultado a las
otras especies. Esto también vale para todos
los componentes del tensor T evaluados con esos
índices de grupo1, incluyendo su derivada
respecto de otros U2.

Estos ceros son de la propia CFT, diferentes de
un veto de selección. Son consistentes con
r=W7/W4 **no nulo**: en W7 el tensor de
grupo1 es epsilon antisimétrico y los tres U2
dan el signo −1, cancelándose ambos.
En consecuencia **δ45,69,73,77 de la reparación
F9 se pueden poner a cero**. Se mantienen
δ74/70 a potencia cuatro y δ91 a potencia
cinco, con r físico no nulo.

## Jet exacto hasta potencia 11

Se usa la asignación derecha proyectada de los
420 Weyl y las 111 etiquetas singlete SM de la
nota F9. Para evitar un crecimiento combinatorio
se parten las listas ordenadas de VEVs en
dos mitades y se emparejan exactamente por
carga Cartan, giro y carga R de A2; se suma
H y se exige orden entre ambas listas para
no duplicar ningún monomio. Se prueban las
opciones de PC local de todas las elecciones
de tres piernas sin PC. La regla de todos
pasos H positivos y el matching quiral
estándar se mantienen como en la nota W7.
Se añade la posibilidad de correcciones a 74,70
de potencia siete, además de las antiguas.

**Potencia 8:** los seis W9 y seis W6 corregidos
que pasaban PC quedan vetados por x=y=0.
Las otras cuatro contribuciones quedan
vetadas por PC. No se precisa corrección
adicional a esa potencia.

**Potencia 9:** dos W10 directos (filas57,61),
cuatro W7 lineales en correcciones t4
(filas55,57,59,61) y dos W4 lineales en
las nuevas correcciones t7 (57,61),
además de los términos vetados por PC.
Los W7 de las filas55 y59 son

    (55,0,46,80,87,106,70),
    (59,1,50,80,87,106,74).

En el primero, 46 y70 son dos componentes de
**la misma especie A** con igual índice de
grupo1; en el segundo 50 y74 lo son de B.
Los U2_0/1 son singletes de los cinco SU3.
El epsilon familiar de los tres θ¹ es
antisimétrico, y las dos primeras especies
son idénticas con igual índice en grupo1;
al simetrizar el polinomio de supercampos
conmutantes estos dos coeficientes son cero,
independientemente de las dos inserciones de
adjuntos en grupo1. Los vetos se confirman
mediante las representaciones/pesos completos,
no sólo por los Cartans.

Quedan sólo 57 y61. Se anulan con las dos
columnas aisladas de W4 ya físicamente no nulas
74 y70, añadiendo a las correcciones anteriores
sus nuevas partes t^7, con coeficientes
menos la fuente residual dividida por la
respectiva masa W4 evaluada sobre v51,v80.
No se necesita calcular los coeficientes W10
para demostrar que esta reparación existe.
Las columnas no tienen otro término
hasta W5 (tras la criba derecha exacta).

**Potencia 10:** un solo W11 que pasa PC,

    (65,0,1,7,33,38,42,42,51,54,80).

65 y54 son dos componentes de la **misma
especie E**. Los cuatro U2_0/1/42/42 son
singletes de los cinco SU3; los tres U2
espectadores forman el tensor familiar T
simétrico. Grupo1 tiene sólo tres
fundamentales E,E,D, luego su epsilon
es antisimétrico en los dos E. Al ser
T simétrico, el polinomio de dos campos E
idénticos se anula. Los otros tres candidatos
son vetados por PC. No hay fuente residual
a t^10.

**Potencia 11:** pasan PC seis W6 con correcciones
t7, diez W9 con correcciones anteriores y
ocho W12 directos. El resto, seis candidatos,
tienen veto PC. Los seis W6 se anulan por
y=0. Cuatro W9 tienen los tres U2 espectadores
(7,33,20 o 7,37,24): es el mismo tensor de
evaluación de x=0. Los otros seis W9
multiplican el tensor de y=0 por U0 U1 U42,
invariante bajo T. Seis W12 multiplican
el tensor de x=0 por ese mismo producto
invariante. En los dos W12 restantes la
fuente es 20 o24, con seis U2 espectadores;
no se afirma que sus acoplamientos sean
cero por transposición. Una identidad gauge
de Ward obliga ahora a su suma evaluada
a anularse:

- una raíz rota lleva 38→20 y ningún otro
  soporte a estas dos filas. El producto
  del peso 38 con esa raíz es −1 y la
  norma de la raíz es1 en Cartan diagonal,
  así que el elemento de subida es no nulo.
  Como v38≠0, Ward fuerza F20=0;
- otra raíz lleva 37→20 y 33→24, con
  productos −1 y −1/2 respectivamente.
  Con F20=0 y v33≠0 fuerza F24=0.

La relación de Ward usa el soporte líder,
porque se han anulado todas las F a
órdenes menores; las correcciones de VEV
de peso mayor no afectan esa identidad
a la potencia 11. Se conserva la
covariancia al reponer D por la órbita
gauge compleja (las tres nuevas correcciones
t7 son sólo dos singletes SM). No se
supone que F a potencia 12 o superiores
se anule.

Reproducción:

    python agents/dot/scripts/opus_e6_monodromy4_F11.py /tmp/e6-m4.pkl

Con src Opus-b 3080cb02. Los certificados
de levantamiento, pesos, meet-in-middle
y Ward son exactos. La interpretación
holomorfa de los vetos on-shell sigue
el matching estándar documentado en W7.
No se ha hecho afirmación de estabilidad
cuántica, planitud global ni selección
de vacío.

## Siete W5 físicos adicionales (independientes de esta reparación)

Las posibles masas W5 que aparecían al intentar
reparar F10 mediante las columnas de rango menor
son auténticos acoplamientos físicos aunque,
por x=y=0, ya no se necesitan en esa reparación.

En los siete ejemplos hay tres θ¹ con **el
mismo** momento A2 y clases D4 s,s,v; una θ³ v
con el PC anterior y un U2 puro izquierdo
fijo. Un PC en U2 debe aportar la única raíz A2
−3 p_A, de altura1 y coeficiente no nulo,
cuyo producto con cada θ¹ es −2/3.
Los productos del momento izquierdo U2 con
las tres θ¹ son exactamente −2/3 y con
θ³ cero, por lo que la dependencia en la
posición y del corriente fijo coincide con
la derecha. El bloque derecho es conjugado de

    R5=(1−x)^(−1/2)*prod_(a=A,B,C)(y−z_a)^(−2/3).

Los cortes completos de Narain dan, para el
grupo s-s-U2 que colisiona, 16 vectores anti
de norma2, mínimo h_L=5/3 y exponente−4/3;
para s-v y s-θ³ dos vectores anti de norma1,
mínimos h_L=3/2 y 7/6. Las tres cotas coinciden
con los exponentes de R5. Por monodromía y
ausencia de polos, L/R5 es constante.
Fusionar el corriente fijo U2 con la primera s
da suelo torcido h_L=h_R=4/3, módulo único y
proyección conservada; en el corte s-v
restante el par ± único de norma1 tiene
productos OPE iguales y no nulos, como en W4.
Por tanto constante no nula. Todos los márgenes
absolutos de pares y complementos son >=1/3;
la integral de |R5|² es positiva y convergente.

Siete monomios:

    (55,69,46,80,0), (59,73,50,80,1),
    (66,51,76,81,42), (66,77,51,80,42),
    (63,54,76,81,42), (63,77,54,80,42),
    (45,70,55,80,0).

Certificado:

    python agents/dot/scripts/opus_e6_monodromy4_W5.py /tmp/e6-m4.pkl

Son **coeficientes W5 no nulos**, no siete
pares vectoriales adicionales con masa:
la matriz efectiva incluye los VEVs, las
relaciones gauge y sus fases.
