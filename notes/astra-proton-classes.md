# Qué protege el carácter de orden tres

Revisión algebraica independiente de R8284 y de la propuesta R8443
(relations-3, 19c56186). [Certificado](../tests/test_astra_proton_classes.py).
El cálculo no usa los programas ni los puntos elegidos del barrido. Tampoco
certifica su realización en un vacío concreto.

## R2403 · Las cinco prohibiciones en el superpotencial

Uso clases aditivas módulo las cargas del vacío. θ es la carga de la
coordenada fermiónica y t = 2θ la del superpotencial W. No divido por dos
en el grupo de cargas. Las letras Q,u,d,L,e son los supercampos quirales
de una familia, con los singletes escritos como conjugados. Supongo una
clase por especie, tres familias, un solo par de Higgs de clases h y h′,
las tres Yukawas y el operador de Majorana permitidos. Así

    μ = h + h′,  P = 3Q + L,  X = L + h,  2X = t,
    u = t − Q − h,  d = t − Q − h′,  e = t − L − h′.

Una mezcla entre campos de la misma clase conserva esas sumas. En efecto,
una entrada de Yukawa a Higgs fijo solo conecta una clase izquierda con su
complementaria. Al multiplicar la matriz por su adjunta se separan los
bloques izquierdos. En neutrinos el mapa de clases es L → t − 2h − L,
una involución. Un par de clases distintas conectadas da un bloque fuera
de la diagonal y valores singulares no nulos por duplicado. Con las
mezclas observadas, masas no degeneradas y sin otros ligeros mezclados,
la hipótesis de clase común es natural. Con ligeros adicionales hay que
comprobar la proyección, sobre todo después de romper la simetría.

**Normalización.** Supongo cancelación universal por un único axión con
niveles proporcionales a (1,1,5/3) para color, débil e hipercarga. Uso las
diferencias A₂ + A_Y − (8/3)A₃ y 2(A₂ − A₃) de anomalías mixtas. Para la
primera congruencia discreta se requiere admitir el flujo combinado de
carga eléctrica más diag(1,1,−2)/3 en color. Es entero en las representaciones
usadas. Su traza cuadrática suma A₂ + A_Y + (4/3)A₃, pues los términos
cruzados se anulan. Restar la traza cuadrática de diag(1,−1,0) de
color quita 4A₃ con igual contribución axiónica. Para la segunda se usa
el flujo combinado en una esfera y en la otra se compara diag(1,−1)
débil con diag(1,0,−1) de color. La traza del producto en la fundamental
respectiva es uno en ambos casos, dando 2A₂ y 2A₃. Si el grupo global o el espectro
impiden esos flujos, se deben justificar las dos congruencias por otra vía.
La universalidad local por sí sola no certifica el grupo global.

Los pesos de las dos diferencias para Q,u,d,L,e,octeto,triplete son
(−1,1), (0,−1), (−1,−1), (1,1), (1,0), (−8,−6), (2,4).
El fermión de clase x contribuye con x−θ, el gaugino con θ.
Una pareja masiva desde W suma cero en cargas fermiónicas. Al sumar
familias, Higgs y gauginos quedan A = μ−4t y B = 3P+4μ−8t, ambos nulos.
Escribiendo C = 2X−t, también nulo, el test verifica por expansión entera

    3(QQQL − t) + 11t = B − 4A
    3(uude − t) + 7t = −B − 2A
    6(udd − t) + 17t = −2B − 4A + 3C
    2(QdL − t) + 7t = C − 2A
    2(LHu − t) + t = C.

Cada nombre de operador representa la suma de sus cargas. Si alguno
entrase en W, el orden de t dividiría 11, 7, 17 o 1. Es imposible para
orden mayor que uno con factores primos solo 2 y 3. Esto confirma R8284
para las hipótesis indicadas, incluso si hay torsión. No excluye otros
operadores, intercambio de bosones pesados ni ruptura de la simetría.

## R2404 · Dos extensiones y dos contactos permitidos

Una pareja con bilineal neutro en el potencial de Kähler K suma −t en
cargas fermiónicas. Para un adjunto real con masa propia, el índice par
multiplica x−θ con 2x = 0, por lo que corresponde medio peso de pareja
por campo. Las correcciones a (A,B) son (k t,−l t). Por Q,u,d,L,e,
octeto y triplete se obtiene respectivamente (k,l) igual a (1,1),
(0,−1), (1,−1), (−1,1), (−1,0), (4,−3), (−1,2). Con dos unidades como
máximo, k y l congruentes con uno módulo tres permiten Q, u+d, L+e
o dos tripletes. Es un recuento de cargas, no una prueba de masa.

Supongo ahora μ = 0, t de orden tres, k y l congruentes con uno y un
grupo de clases **cíclico**. Queda 3P = 0. Solo hay tres posibilidades
para P. El veto de QQQL quita t, el de uude quita 0 porque uude = 4t−P.
Por tanto P = 2t. Además X = 2t+s con 2s = 0. Las cinco clases son

    QQQL = 2t,   uude = 2t,   udd = s,   QdL = s,   LHu = 2t+s.

Ninguna vale t. Fijar Q = 0 por hipercarga entera 6Y determina entonces L,
h y las demás cargas. Hay una solución por s. En orden tres solo cabe
s = 0. En orden seis hay dos posibilidades. Con θ = 1 y t = 2, la elección
(Q,u,d,L,e,h,h′) = (0,2,2,4,4,0,0) da X = 4, mientras la asignación
materia = θ e Higgs neutros da X = 1. La hipercarga no cambia X. Esto
refuta la unicidad si se fija únicamente el orden de t. No refuta el
resultado para un carácter de grupo de orden tres. El test también enumera
los órdenes múltiplos de tres hasta 72 como control de la prueba general.

**Consecuencia que comparten las dos extensiones.** En K los contactos
QQ u† e† y QL u† d† tienen ambos clase P+μ−2t = 0. Sus contracciones de
color usan el tensor antisimétrico y los dobletes débiles se contraen
también antisimétricamente. Sus hipercargas suman cero. Pueden generar
operadores de cuatro fermiones de dimensión seis. No se ha calculado
su coeficiente ni su proyección sobre las partículas ligeras.

**Diferencia después de la ruptura.** Si la única fuente de ruptura es
una constante de W tratada como inserción de carga t, los términos udd y
QdL para s = 0 son neutros en K. Un término holomorfo F en K puede pasar
a W mediante la transformación de Kähler W → exp(F/M²) W al retirar
F y su conjugado de K, con M la escala gravitatoria reducida. Una constante
no nula permite así una contribución lineal en ella. Para s distinto de
cero, ninguna potencia de esa constante o su conjugada cancela s, porque
el subgrupo generado por t tiene orden impar. Esta diferencia se pierde
si interviene otra fuente de ruptura apropiada. La conclusión sobre los
dos contactos no holomorfos se mantiene en ambos casos.

Pendiente contrastar las clases en la base ligera de un vacío realizado,
incluyendo las partículas adicionales. No se obtiene una vida media.
