# B46: cierre uniforme de las líneas de Wilson fijas y de potencia de dos

**18 diciembre 2026, 21:07 UTC.** Estado: argumento de redes más
certificados exactos de cálculo; proyecciones modulares numéricas
con soporte/semillas exactos. Pin de Opus `8a7f6b8` (mismos
módulos B44/B46 que el pin `c61a430` anterior). #654 y #606.
Se usa el color original (línea 1), una raíz débil heredada y
Y en el espacio fijo I. Las seis elecciones de color/débil
heredadas se transportan por las isometrías propias de la
nota de orden dos. El giro θ tiene orden seis original,
k=θ³_L, h=aI/6, y k tiene desplazamiento inicial 3h; lifts
cíclicos estándar. **No se descarta todo B46 ni se deduce D=4.**

## 1. Orden ocho: el paso explícito que faltaba

El [censo geométrico anterior](OPUS-B46-WILSON-GEOMETRIA-ALTA.md)
de 48 clases hasta signo se completa con las fases. Sea B=nA,
n=8; B·6h es par. Con τ∈Γ, B·τ≡1 (mod 8), los generadores
son h+t_θ τ y 3h+t_k τ. Las dos condiciones de orden dan

    t_θ ≡ B·6h/2 (mod 4),  t_k ≡ −B·6h/2 (mod 4).

Hay dos valores por fase. Se recorren las 13824 h quirales
admisibles, las 48 clases y las cuatro parejas de fases:
2 654 208 etiquetas. **Cuidado:** en el plegado de orden8
se tiene 4I⊆Γ_A, no necesariamente 2I. El filtro de momentos
se hace en unidades de 1/12 de carga en I; usar 1/6 perdería
ventanas. La cota Q²≤2/3 permite |12 Q·b_i|<20; se enumeran
las cajas exactas con la clase de color de (3bar,1).

|det I_A|ventanas θ², θ²k|etiquetas|
|---:|---|---:|
|1728|0,0|331776|
|1728|0,1|995328|
|432|0,0|663552|
|432|0,1|331776|
|432|0,2|331776|

Esto sólo cuenta rebanadas de carga de momentos en I, no
el índice transversal de θ² ni coeficientes proyectados.
3072 firmas cíclicas crudas. Se transporta el par afín usando
reflexiones B²=2nk. En 42 geometrías el descenso continúa
hasta órdenes 1,2. Los órdenes intermedios de reflexión sólo
son cambios de base de la red, no nuevas líneas físicas. Para otras seis, la ruta 8→7→6 queda
atrapada si sólo se usan representantes más cortos. Se
construye una base de los 18 vectores de norma4 del I de
ese último plegado; una isometría puramente izquierda, fija
sobre el complemento I^⊥, el color y el vector débil marcado,
lleva toda la red de Narain a Γ original. Se comprueba cambio
de base unimodular, ambas formas y conmutación con los giros.

**Resultado:** 400 claves cíclicas en cuatro geometrías
finales: Γ (64) y las tres líneas binarias de norma8
(112 cada una). Contienen exactamente las 256 claves del
orden cuatro más 144 nuevas. Éstas caen en seis órbitas
propias de 24 claves. En las seis, representante de la línea
x=(1,0,0,3,0,3); se usan las fases indicadas y los h de
la base original de Opus. Definimos A=(0,0,1,0,0,1),
C=(0,0,2,0,0,2), u=(1/12,0,−5/12,5/6,0,−5/12).
La proyección cíclica completa de θ² (las 12 inserciones,
no sólo el filtro de momento) da:

|h|t_k,t_θ|ventanas|índice neto 3bar transversal θ²|
|---|---|---|---|
|A|0,0|0,0|+3 en u|
|A|0,4|0,0|−3 en u|
|A|4,0|0,0|0|
|C|0,4|0,1|0|
|C|4,0|0,2|−3 en −u|
|C|4,4|0,2|+3 en −u|

Las dos últimas requieren las 54 trazas no cíclicas.
Para ambas se comprueban 216 ecuaciones de lift (rango34),
semillas de órbitas 48 y 6 de dimensión uno exacta, cierre
<9e-14, todos los doce caracteres, CPT y 216 identidades
GS. En C,4,0 hay dos opciones quirales, cada una con una
única carga neta u' de antitriplete (tres copias), con
T=−36u'; en C,4,4 una opción de ese tipo y otra vectorlike.
Las opciones completas tienen raíces 10 o 14 y seis Cartans
neutros. En todas falta el segundo tipo neto de antiquark;
además T·Y=0 obliga a la única carga neta a Y=0 en las
opciones quirales. Para la extensión impar se permite toda
normalización del espacio de semilla de orden6 usando sólo
los seis sectores de orden seis: |c|=1 o 1/3, ambos signos.
Los cuatro índices positivos son (3,0,0,3) y (3,2,1,0),
siempre en una sola carga como máximo.

Grupos múltiples: el subgrupo de orden cuatro sólo admite
una dirección primitiva, pues las tres clases no nulas
isotrópicas modulo2 de A2(2)⊕recta débil tienen sumas
anisotrópicas por pares. Así un grupo de exponente ocho
tiene tipo Z8×Z2^r, r=0,1,2. Se enumeran 36 grupos r=1 y
6 r=2; dos u ocho elecciones de fases mutuas, 120 plegados.
Una reflexión de norma4 quita cada factor adicional de orden2;
se transporta el par afín completo. 58 392 576 etiquetas
producen **exactamente** las mismas 400 claves, no otras.

## 2. La geometría se reduce a cuatro casos para cualquier grupo de líneas fijas

La cota de determinante de la nota anterior puede mejorarse
a una clasificación **marcada**, no sólo un invariante.
Sea Γ_W el plegado por un grupo de Wilson conmutante de
exponente potencia de dos. Por inducción del núcleo mod2,
sus desplazamientos tienen representantes puramente fijos
A∈I⊗Q. El resto de la prueba de esta sección vale asimismo
para todo grupo (con los primos 2 y 3) cuyas líneas tengan
representantes puramente fijos. Conservar todas las raíces de color y las dos de
la pareja débil exige que, módulo Γ, se puedan elegir en
V=span_Q(b0,b3,b5). Es decir, ortogonales a las dos rectas
integrales de color C=A2(2) y al vector débil marcado

    w = 6 r^# ,   r=(0,0,−1,0,0,0),  w²=12,

siendo r^# el vector dual de r en I. Aquí w minúscula es
sólo el vector de norma12, no el giro Leech de otras notas.
Se preserva literalmente el vector w y el color en todos
los cambios de base de este argumento.

### 2.1 El complemento sólo tiene cuatro posibilidades

L=Γ∩I^⊥. Se incluye L en Γ_W; si λ+A∈(Γ_W∩I^⊥), entonces
π_I λ=−A∈I*. El pegado anti-isométrico de Γ entre I*/I y
L*/L identifica L_W/L con un subgrupo isotrópico H del
discriminante. En la parte 3-primaria no hay clases isotrópicas
no triviales: el color no contribuye, y las otras dos rectas
tienen norma 4/3 por clase no nula, cuya suma de una o dos
no es cero modulo2. Un subgrupo isotrópico tiene sus componentes
primarias isotrópicas (multiplicar por un entero las separa).
Así H sólo es 2-primario, en V/2I. El exponente
2 de esa parte y la forma a²+d²−ad+c² (mod2) obligan a que
H sea trivial o una de las tres rectas isotrópicas:
(1,1,0), (0,1,1), (1,1,1). Para cada no trivial tomamos
como padre Γ_E el plegado por B/2, donde B tiene esa clase
y norma8. B/2 tiene norma2 y es admisible. Produce exactamente
L_H=L_W, porque la clase B/2 está en I*, y el vector de Γ
con proyección −B/2 satisface la fase de plegado con m=1.
El índice [L_W:L] es 1 o 2, por tanto det I_W=1728 o 432.

El color C se escinde **integralmente** de I_W: un elemento
fijo es λ+A con λ∈I y A sin componente de color; su componente
de color está en C, y C entero sobrevive. Escribamos I_W=C⊕J,
donde J es positiva de rango4 y det J=144 o 36. La forma
discriminante de J está fijada por el complemento (y C);
su parte 3 se mantiene como dos A2(2), de forma anisótropa
diagonal 4/3. Su exponente divide seis. w∈J sigue con norma12
y divisibilidad exactamente6: todo elemento de J le empareja
como el λ de I, múltiplo de6; w es primitivo por su norma
(no puede ser m veces un vector de norma par si m≥2), por
lo que su divisibilidad divide el exponente del discriminante.

### 2.2 Determinante 144: unicidad marcada sin la hipótesis de género

Si H=0, la parte 2 del discriminante de J es (Z/2)^4;
luego la Gram es par entrada a entrada. La norma de cualquier
clase de orden2 es entera modulo2 por la forma discriminante
original. Para x∈J, x/2∈J*, así x²/4∈Z. Entonces J'=J(1/2)
es una red par de det9. El vector w tiene en J' norma6 y
divisibilidad3. Su complemento E en J' tiene rango3 y

    det E = det J' · w²/div(w)² = 6.

Esta fórmula resulta de que [J':<w>⊕E]=w²/div(w).
Toda red par positiva ternaria de det6 o 12 tiene una raíz
de norma2 por Minkowski: la bola de radio ligeramente menor
que2 tiene volumen mayor que 8√12. Para una raíz r de
norma2, su divisibilidad es 1 o2 y el complemento binario
tiene determinante 2 det(E)/div(r)². Las formas binarias
reducidas [[2a,b],[b,2c]], 0≤b≤a≤c, se enumeran con
3a²≤det. Para det3 hay A2, para det6 ninguna, para det12
<2>⊕<6> y A2(2), para det24 <2>⊕<12> y <4>⊕<6>.
Si div(r)=1, se pega un índice2 con clase de norma3/2
modulo2 en el complemento; si div=2, ya es suma directa.
De este censo elemental resulta que **toda red ternaria par
de det6 es A2⊕<2>**. Se certifican los dos pegados y sus
isometrías por cajas de vectores exactas.

Se vuelve a pegar <6> (w en J') con E, índice2. La única
clase 2-primaria no trivial de E tiene norma1/2, y compensa
la norma3/2 de w/2. El pegado de <6> con <2> da A2.
Por tanto J'=A2⊕A2, con w en uno de los sumandos; J es
el J original A2(2)² **también con w marcado**.

### 2.3 Determinante 36: la otra red marcada es única

Ahora el complemento de w (norma12, div6) en J tiene
rango3 y det12. A primo3 la clase w/3 tiene norma4/3;
su perpendicular 3-primario tiene también norma4/3, pues
la forma de J es anisótropa diagonal(4/3,4/3). El índice
de pegado es2 y no afecta a esa parte 3. En el censo anterior
para det12 no existe div2 (el binario de det6 no es par).
Los dos pegados de índice2 son isométricos respectivamente a
A2⊕<4> (clase 3 de norma2/3) y a

    E = [[2,0,1], [0,2,1], [1,1,4]] (clase 3 de norma4/3).

Así sólo sirve E. Su discriminante es cíclico de orden12,
con una única clase de orden2, de norma1, que compensa la
norma3 de w/2. Se pega <12>⊕E por esa clase única. Esto
identifica J con el J_E de la línea binaria de norma8,
respetando w; las tres líneas binarias tienen la misma red
marcada, aunque sus complementos L_H son distintos.

### 2.4 El pegado de Narain no añade más casos

No basta la clasificación del retículo positivo. Hay que
igualar la identificación de los discriminantes con L_H.
Para cualquier clase de color c∈C* y para w/2,w/3, una
λ∈Γ con π_I λ igual a ese vector tiene λ·A=0 para todo A.
Por tanto λ sobrevive en Γ_W **y** en el padre Γ_E. Sus
clases en el discriminante de L_H son las mismas. Después
de escoger una isometría marcada J→J_E, las dos anti-isometrías
del pegado difieren por un automorfismo de A_J que fija w/2
y w/3; en el color es identidad.

El estabilizador de w en O(J_E) sobreyecta sobre todos estos
automorfismos marcados. Certificado finito independiente:
se enumeran las imágenes de una base usando la cota exacta
|x_i|²≤m (G^−1)_{ii} para norma m, se exige la Gram y fijar w.
La acción discriminante se lee por (6 G^−1 R) mod6. También
se enumeran las isometrías de las formas elementales mod2 y
mod3 que fijan w/p:

| det J | isometrías que fijan w | imagen | máximo mod2 × mod3 |
|---:|---:|---:|---:|
|144|24|24|12×2|
|36|16|4|2×2|

Luego se corrige la isometría de J por un elemento que fija w
y alinea el pegado. Extendida por identidad en C y en L_H,
lleva Γ_W a Γ o al padre Γ_E elegido. Es una isometría
**puramente en I⊗Q**, preserva por separado ambas formas de
Narain, conmuta con θ,k y deja intacta la parte derecha/el
lift de espín. Fija también literalmente los momentos de las
raíces heredadas (su proyección a I está en C o es paralela a w).

**Teorema geométrico:** no hay una quinta geometría que buscar
al subir indefinidamente la potencia de dos, ni cualquier
otra potencia de 2 o 3 si las líneas permanecen en I.
La prueba no identifica sólo el determinante ni depende de
una lista hasta cierto orden.

## 3. Las fases también forman un conjunto finito y cerrado

Sea P una de las cuatro geometrías anteriores, en sus bases
enteras. Escribamos T,K para las acciones lineales y d_θ,d_k
para sus desplazamientos torales en (Γ_P⊗Q)/Γ_P. El par cumple

    d_θ (1+T+...+T^5)=0,
    d_k(1+K)=0,
    d_θ(K−1)−d_k(T−1)=0       (mod Γ_P).

La conjugación toral añade r(1−T,1−K). La matriz N (56×34)
de la anulación entera primitiva de (1−T | 1−K) se extrae
por reducción unimodular. Las 84 columnas de las relaciones
están en N·Z^34. El Smith del cociente da, para Γ original,
2³·6³=1728 clases de pares afines; para cada padre binario,
2⁶·6³=13824 clases. Esto es un límite para un grupo de dos
generadores con esos órdenes, no un censo de vacíos físicos.

Para un plegado por líneas puramente fijas, los caracteres cuánticos
se representan por τ∈Γ original. Tτ−τ y Kτ−τ emparejan
integralmente con todas las líneas conmutantes (y por ello
pertenecen a Γ_W). h es fijo. Así los dos desplazamientos
son fijos como elementos del torus por T y K. Las relaciones
anteriores implican 6d_θ=0, 2d_k=0, y

    d_k=3d_θ+η,   2η=0,

con η fijo en el torus. La parte de orden3 de d_θ puede
venir del núcleo conjunto modulo3; no se supone que sea
puramente izquierda tras transporte. El Smith anterior tiene
parte 3 de orden27 en las cuatro geometrías. Los desplazamientos
1/3 de la red fija I_P ya generan 27 clases de cohomología,
por tanto toda esa parte. Se comprueba independientemente que
el núcleo conjunto modulo3 (dimensión8), incluyendo sus dos
direcciones no fijas racionalmente, tiene **exactamente** la misma
imagen de 27 clases. Así basta recorrer los dos núcleos binarios
y la red fija mod3, incluso para potencias impares superiores
si sus traslaciones originales están puramente en I.

Se enumeran sus imágenes en el cociente primitivo N, no las
etiquetas originales potencialmente infinitas. Se evalúan
las fases cíclicas de cada (j,e) en su red fija, usando el
verdadero desplazamiento acumulado d_θΣT^i+e d_k T^j, equivalente
a jd_θ+ed_k módulo la red aquí. Son inyectivas sobre las clases
de este subconjunto afín. Se exigen:

* nivel de θ, 3 h²∈Z, y clase de orden3 no trivial en el color;
* fase de θ³k, que fija los momentos izquierdos, trivial sobre
  las 48 órbitas originales de raíces heredadas de período6
  (se excluyen las raíces de período2 que no estaban en el
  padre quiral);
* nivel de cada elemento cíclico de orden n, n h_g²/2∈Z,
  con h_g la proyección fija del desplazamiento de ese elemento.

La tercera condición es necesaria: la cuantización de espín
n x²/2 es entera en cada red fija dual (certificado por Gram),
y las fases osciladoras exactas bajo T^n en los órdenes pares
son uno para el fondo sin desplazamiento. Se calculan con las
fases racionales de las características theta y los cuatro
sectores de espín, sin ajustar una fase a posteriori.

| geometría | pares tras fijar el torus | nivel θ/color | raíces | todos los niveles |
|---|---:|---:|---:|---:|
| Γ |1728|512|64|64|
| cada Γ_E |6912|1536|192|112|

Total 640 antes del último corte; las 240 excluidas fallan
por **exactamente 1/2** en el ajuste de nivel de uno o más
sectores pares con k. No se usa un umbral numérico para
eliminarlas. Se comprueba igualdad de conjuntos de las 400
claves finales con las del censo de orden ocho de §1, no sólo
el mismo número. Éste es un techo uniforme sobre las fases,
no una hipótesis de saturación de una búsqueda grande.

Todos los pares de cualquier grupo de líneas puramente fijas
(incluidas todas las potencias de dos por la inducción mod2)
quedan dentro de esas claves. Incluso si se admiten distintas realizaciones
compatibles del lift, las restricciones cíclicas y los soportes
S/ST de la semilla relevante son los calculados en las clases
correspondientes: sus redes fijas, caracteres de inserción y
condiciones de dualidad coinciden. No se presupone que todo
lift de grupo se reduzca por una única conjugación de cociclo.
Los cálculos del orden dos, cuatro y ocho permiten todas las
normalizaciones de la semilla compatibles con los sectores
relevantes. La puerta de salida de antitripletes izquierdos
se contrasta con R5016–R5017 de Opus-b (#664/#671), incluyendo
la contribución transversal de θ² que no se obtiene del mero
filtro de momentos; en ninguna hay dos tipos netos de antiquark.

Control constructivo adicional: seis líneas de orden16 y seis de
orden32, tres por determinante escogidas de las normas cortas más
altas. Se extrae una base reducida de J_W y se busca la isometría
marcada que hace integral el cambio de base de Narain, sin usar
la cadena de reflexiones. En doce de doce se obtiene uno de los
cuatro padres; al transportar todas las h y fases compatibles,
las 64 claves de cada muestra están dentro de las 400 ya conocidas.
No se usa este muestreo como prueba de universalidad.

## 4. Extensión impar de exponente tres

El argumento de localización de [la nota impar](OPUS-B46-WILSON-IMPAR-TRANSVERSAL.md)
no depende de que la potencia de dos sea pequeña. Si el grupo
par tiene exponente 2^s, se escoge por el teorema chino del
resto un multiplicador c≡1 mod2^s y c≡0 mod3 de su fase
cuántica. Las fases de orden tres de θ se representan por
vectores del padre par, y k no admite fase cuántica de orden3.
En los ocho retículos fijos de orden3/6 y las proyecciones
relevantes no cambia el dato par; el soporte de la primera
semilla S/ST es el mismo por el argumento local de esa nota.
La condición de nivel de la parte par no se puede reparar
a primo2 con la parte impar: las 240 firmas eliminadas tienen
justamente defecto 1/2. A primo3 sigue siendo necesario el
corte original 3h²∈Z (véase §7 de la nota de orden4). Las
clases h∈I* no dan trialidad de color y no pueden aportar
las familias buscadas.

Usando las cuatro normalizaciones de orden seis 1,1/3 con
signos de las clases críticas de los tres censos, la mezcla
impar no puede abrir una segunda carga neta de antiquark.
Se repite el control explícito con la línea de orden8 crítica
C,4,0 y B impar con índices 22,23=1,2. Se pliega 8B/3 en el
padre par, multiplicando la fase par por9 (1 mod8,0 mod3).
Las ocho redes fijas y tres proyecciones coinciden, y se
comparan las 96 trazas con espacio de orden3/6: se obtienen
las mismas hasta la fase de semilla (1 salvo redondeo <2e-15),
con espacio de semilla de dimensión1 en ambos casos.

## 5. No queda la posible línea móvil de orden nueve o superior

Hay además una obstrucción local exacta que elimina los órdenes
impares superiores, **incluyendo** sus componentes móviles.
Sea A=B/3^t una línea primitiva de orden 3^t, t≥2, que conmute
con θ y k y preserve las raíces heredadas. Entonces B∈Γ, B no
es divisible por3, y Bθ≡B, Bk≡B (mod 3^t Γ). La suma

    S=B+Bθ+...+Bθ^5 ∈ I,   S≡6B (mod 3^t Γ)

es divisible por3 en Γ. Como I es primitiva, S/3∈I;
2B≡S/3 modulo 3^(t−1)Γ. Invirtiendo 2 en ese módulo, se
obtiene una descomposición

    B=B0+3^(t−1) C,   B0∈I,
    Cθ≡C, Ck≡C (mod 3Γ).

El vector B0 no es divisible por3. El ajuste de nivel de la
línea sola exige B²∈2·3^t Z, en particular B²=0 mod9.
Las cargas de las raíces de período6 incluyen los tres
vectores duales e1,e4 (color) y e2 (débil). El emparejamiento
entero con A implica que los coeficientes de B0 en esas
posiciones son cero mod3 (aunque C sea móvil). Con las otras
coordenadas a,c,d, la norma de B0/2 al cuadrado es

    a²+d²−ad+c² ≡ (a+d)²+c² (mod3).

Como B²=0 mod3, los dos cuadrados tienen que ser cero sobre F3.
Por primitividad B0≡±(b0−b5) mod3. Cualquier levantamiento
integral de esas dos clases en I tiene **B0²≡3 mod9**:
la parte abeliana da 4·3a² modulo9, y los coeficientes de
las otras dos líneas son múltiplos de3. Además b0−b5 es radical
mod3 no sólo de I sino frente al **núcleo conjunto** de
θ−1,k−1 modulo3 en Γ. Se certifica con sus ocho generadores
exactos. Por tanto B0·C≡0 mod3, y

    B² = B0² + 2·3^(t−1) B0·C + 3^(2t−2) C²
       ≡ 3  (mod9),

contradicción para todo t≥2. No depende de una enumeración
modulo 3^t ni de suponer que la parte derecha se anula.
En un grupo abeliano de desplazamientos, un elemento cuyo
orden tiene factor 3^t contiene una potencia de orden puro
3^t; su subgrupo cíclico debe por sí solo pasar el ajuste
de nivel (la torsión discreta mutua no puede salvarlo).
Por ello el exponente de la componente impar admisible de
cualquier grupo en esta familia divide tres.

**Cierre uniforme, con hipótesis:** ningún grupo abeliano de
líneas de Wilson que use sólo los primos 2 y 3 (de cualquier
exponente, incluidos desplazamientos con componente móvil
que conmutan individualmente con θ,k) proporciona los dos
antiquarks netos de cargas distintas en la geometría B46, con
las órbitas de raíces heredadas y Y en I, h de orden divisor seis en Γ original, k=θ³_L
con 3h inicialmente y la prescripción de lifts estándar.
No se excluyen realces con Cartans fuera de I, otros encajes
de color/débil, grupos de desplazamientos no conmutantes con
los giros, extensiones de orden original, otros lifts o
geometrías.
Este resultado restringido indica dónde **no** buscar sin
impedir que la investigación de la regla de cuatro prosiga.

## Reproducción

`PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`. Scripts `opus_b46_order8.py`,
`opus_b46_order8_multi.py`, `opus_b46_order8_orbits.py`,
`opus_b46_marked_geometry.py`, `opus_b46_marked_map.py`, `opus_b46_affine_all.py`,
`opus_b46_order24_witness.py`, `opus_b46_odd_exponent.py`. El driver de esta sesión
reconstruye los conjuntos previos, comprueba los cortes y
reproduce las proyecciones (no las sustituye por los conteos).

```sh
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts
python agents/dot/scripts/opus_b46_uniform_certificate.py
```
