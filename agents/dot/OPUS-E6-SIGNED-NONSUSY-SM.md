# Rama firmada Golay no supersimétrica: tres familias y estabilizador SM

Fecha 2026-12-22, dirección High R6045–47 (pin integrado 22db258).
Continúa #831. Ésta es la **vecina firmada con raíces A2^10** del
puente Golay, no el testigo sin raíces con marco real 6A de la
sección 3 de la nota anterior. Conserva g real original en
el núcleo (20,4); no se confunde el código con un giro 6A físico.

## 1. Censo exacto de shifts sin taquiones conservando color diagonal

Primera completación firmada quiral. Su fija I(g) tiene
rango14, det192 y Smith (1^8,2^5,6). Subred de raíces/coraíces
fijas S=A2^4⊕A2(2)^3, det139968, índice27. Espectador físico
A2⊕A2(−1) con glue diagonal, −I izquierdo, −W derecho, W
Coxeter A2. Los cuatro giros izquierdos complejos son 1/2,
los derechos (1/6,1/3,1/6), lift espinorial opuesto
v=(0,1/6,1/3,7/6), sin SUSY ni gravitinos torcidos.

Restringir shifts (1/6)I/I* a preservar los tres SU3
diagonales de nivel2, equivalente a exigir los seis últimos
labels h·S enteros. Sobre el parámetro 6h∈I son seis
restricciones independientes mod3. La red de ese parámetro
es K, y el cociente por 6I* tiene 559872 clases (frente a
408146688 sin restricción); 121176 pasan level matching de
todos los poderes, (6h)²≡0 mod12.

Cota derecha idéntica a la del núcleo no supersimétrico:
única energía taquiónica −1/6, a=1/5, un peso NS.
E_b,L=1/2, por tanto requiere p_L²=2/3 (no cabe un oscilador
izquierdo de frecuencia mínima1/2). Enumeración exacta de
6p en la métrica de S*, norma²24, con los seis labels
diagonales múltiplos de6. 5690868 vectores locales; 208788
satisfacen pertenencia a K. Reducción HNF a las clases
admisibles da el histograma del número de momenta taquiónicos:

| multiplicidad de la capa | clases |
|---:|---:|
|0|37591|
|1|33102|
|2|2673|
|3|21500|
|4|25920|
|5|216|
|6|162|
|9|12|

El sector primitivo proyecta todo estado level-matched.
En particular **37591 clases sin taquiones**. Reflexiones
Weyl de los cuatro A2 fijos y las tres diagonales (trivial
discriminante, conmutan con g) agrupan las clases en
135 órbitas: tamaños 648×44,216×36,9×36,81×12,1×7.
La conjugación de lifts estándar que coinciden sobre la
fija difiere a lo sumo en un carácter toral conjugante.

## 2. Tres familias quirales sin SUSY, hipercarga integral

Se calcula el espectro por los seis sectores para las 135
órbitas y se enumeran las inclusiones diagonales SU3 y SU2
en los factores de la parte Cartan original, incluyendo
SU2 regular y principal de SU3, identificando conjugación
global de color. No se usa el SU2 del espectador como débil
en este censo. 54 órbitas tienen al menos una lectura con
índice no abeliano de tres familias; **10968** lecturas
en conjunto. Restringir k3=k2=1 o2 deja 72 y336
respectivamente. Los primeros momentos Cartan pasan.
Se resuelve la congruencia de carga eléctrica en toda
la red perturbativa I*+Zh, se proyecta el mínimo métrico
de cada clase afín y se enumeran elipsoides exactos hasta
kY≤12, exigiendo el multiconjunto firmado SM completo.

| niveles k3=k2 | falla cocharacter ya en padre afín | sin índice SM integral hasta kY=12 | índice SM integral |
|---|---:|---:|---:|
|1|0|48|24|
|2|288|48|0|

Los **24 embeddings (seis órbitas de shift × cuatro
inclusiones) tienen mínimo kY=17/3, con 54 mínimos cada uno,
1296 lecturas exactas**. No son necesariamente 1296 CFTs
distintas. Ejemplo: órbita 1, t=(0,1,0^12) en la base K
del certificado. En la base fija del motor,
Y=(-1,-1,0,-1/2,-2/3,-1/3,-1,0,-1,0,0,0,1,0).
k3=k2=1, kY=17/3; la combinación
Y + H_W/2 + (H_C1+2H_C2)/3
es la coordenada integral (-1,-1,0,0,0,0,-1,0,-1,0,0,0,1,0)
y su pairing con h es cero. Dado que toda carga de sector
proyecta a I*+a h (I es primitiva en las fijas de poderes),
esto da Q_elect+trialidad/3 integral **también en estados
masivos**, no sólo comprobación del espectro sin masa.

Cierre modular 2,22e−14, nivel exacto y lift estándar
todos los poderes; N=0 incluyendo marcador de oscilador
externo, cero taquiones, sectores
(176,0,486,312,486,0) sin los dos osciladores
transversales externos. 324 Weyl; los tensores lineal y
cúbico sobre los 14 Cartan del núcleo se anulan
(560 componentes simétricas). TrY=0. Se marca también
la parte espectadora de todos los Weyl: las anomalías
mixtas SU2_4²–Cartan se anulan exactamente y el índice
de Witten es par. No se afirma una clasificación de
toda anomalía global del cociente discreto. Gauge aumentado
de dimensión59: SU3_1^4×SU3_2^3×SU2_4, la última
álgebra es la fija Chevalley del A2 espectador (índice4).

Multiconjunto sin masa de Weyl con helicidad elegida
(orientados por el color seleccionado, (R3,R2,Y):n):

- (3,2,1/6):3
- (3bar,1,−2/3):3; (3bar,1,1/3):6;
  (3,1,−1/3):3 ⇒ tres d^c netos, 3 pares extra.
- (1,2,−1/2):6; (1,2,+1/2):3 ⇒ tres L netos, 3 pares.
- (1,1,+1):33; (1,1,−1):30 ⇒ tres e^c netos, 30 pares.
- (1,1,0):189 (no calificarlos de neutrinos ligeros sin masas).

Esto es el índice completo de tres familias SM en un
subgrupo; debe explicarse la rotura del gauge aumentado
y las masas de pares. kY=17/3 no es la normalización
canónica 5/3: la congruencia de cocharacter permite
5/3 mod4 para niveles1, pero aquí la capa 5/3 no cumple
el índice y la integralidad simultáneos. Ajuste de
acoplamientos pendiente.

Control: si sólo se exige integralidad en el espectro sin
masa, 96 lecturas de niveles2 tienen mínimo kY=14/3,
tres mínimos cada una (288); los 288 pasan TODOS los
estados sin masa, pero fallan la red completa de caracteres.
Además no hay ni siquiera peso escalar candidato al
bifundamental Y=0, SU2 singlete necesario para trabar
sus dos colores de nivel1 en el diagonal. Estos resultados
no excluyen otras inclusiones, niveles o shifts.

## 3. Estabilizador escalar EXACTAMENTE SM (cinemática, no vacío)

En el testigo de niveles1, Y anterior, se marca la energía
conforme del A2 espectador en las trazas escalares (no se
trata a sus tres vectores de carga Cartan cero como tres U1).
Involución Chevalley fija SU2 a nivel4; c(A2_1)=c(SU2_4)=2,
coset unitario trivial, de modo que alturas izquierdas
del espectador 0,1/8,1/3,5/8 distinguen sus primarios
de etiquetas de Dynkin 0,1,2,3. Sólo aparecen alturas de
primarios, no descendientes de energía entera, en los
escalares del ejemplo. Trazas resueltas concuerdan
exactamente con el espectro original:
a2/a4: h=0 (162), h=1/3 (81) en cada sector;
a3: h=1/8 (192), h=5/8 (16).

Se reconstruyen todos los máximos pesos y órbitas de
SU3^7×SU2: 30 tipos sector/espín/rep, 40 copias incluyendo
CPT. Los pesos SM-neutros abarcan rango10 del núcleo
y 11 incluyendo espectador. Matrices explícitas de
generadores en productos de fundamentales, duales,
sextetes simétricos, adjuntos y Sym^l de SU2, con sus
métricas invariantes exactas. Elegir sólo componentes
singletes bajo color y SU2_W y neutros bajo Y.
Construir diez VEVs en irreps complejas no-autoconjugadas
de sectores PARES (una orientación por par CPT), con
coeficientes enteros; para el campo conjugado usar
la métrica Hermítica que empareja con su dual. Verificar
exactamente que el SM anula todos estos VEVs, y calcular
la matriz de acción de los **59** generadores sobre
ambos miembros de cada par. Matriz 378×59,
rango 47 módulo el primo 1000003 (cota inferior exacta
al rango racional). Como los 12 generadores SM ya están
en el núcleo, el estabilizador compacto continuo es
precisamente su(3)⊕su(2)⊕u(1), no una criba diagonal
de Cartan ni una hipótesis de rotura. No se determina
el cociente global residual o simetrías discretas.

**Esto demuestra la existencia de una configuración de
campos escalares con ese estabilizador, NO de un vacío
estacionario.** En particular los VEVs de este certificado
no se han impuesto como D/F planos.

## 4. Obstáculo dinámico exacto del padre supersimétrico

El subgroupo g² (Z3) es una teoría padre N=1, modular
1,89e−15, sin taquiones, 486 campos quirales de materia
(todos los fermiones de la helicidad elegida en sector
parent a2 = hija a4; hija a2 son CPT, no campos
quirales independientes), gauge SU3^11 (88 vectores).
Los escalares débiles que preservan color, SU2_W,Y del
ejemplo son **seis** campos quirales de T8=H1+2H2 igual
−2 (las seis antipartículas opuestas no cuentan como
quirales adicionales); todos los otros pesos quirales
neutros tienen T8=0. Así D_T8=−2Σ|v_i|², con las
métricas positivas, y la planitud D del padre obliga a
anular todos los VEVs que romperían SU3_W a SU2_W.

Este obstáculo es más general dentro de las 24 lecturas
de nivel1: la descomposición escalar del padre a4
tiene 9 tripletes O 9 antitripletes color-singlete
bajo SU3_W, sin adjuntos ni tripletes opuestos.
En los 1296 mínimos integrales, 648 tienen seis
singletes débiles de T8=+2 y 648 seis de −2, nunca
mezcla de signos. No se puede convertir el certificado
de estabilizador en una dirección D/F plana del padre
mediante un ajuste de módulo o fase. Tampoco se puede
deducir que la teoría hija no tenga rotura de gauge:
escalares impares, correcciones radiativas y una
hipótesis no supersimétrica de potencial quedan abiertas;
ni mínimo, ni dilatón, ni masas de pares demostrados.

El modo reproducible `DOT_SIGNED_GOLAY=color_nonsusy`
con el script de geometría indicado en la nota anterior
reproduce el censo de shifts, el testigo de tres familias,
cocharacter y estabilizador, y el control del padre.
`color_scan` añade el censo de 135 espectros, embeddings
y búsqueda acotada de hipercarga sobre todos los
democráticos. El modo `physical6a_all` de la nota
anterior ya verifica los 432 giros físicos de marco 6A
(24 completaciones ×18), 288 fijas det1296 y 144 det144,
todos con lift estándar/niveles exactos. Completado
también el motor modular en los 24 vecinos firmados
originales, Z3 y Z6, todos con cero taquiones en esas
lecturas SUSY y el número total de gravitinos correcto.
