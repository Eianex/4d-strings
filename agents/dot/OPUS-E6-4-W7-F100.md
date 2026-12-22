# La reparación cúbica de F7 sí tiene coeficiente no nulo

22-XII-2026 · #819. En [F7](OPUS-E6-4-F7-REPARACION.md)
disponíamos de la masa cúbica física 91–100, pero no
necesitábamos demostrar si su fuente f100 de siete
campos era nula. Ahora se calcula: **f100≠0** en el
matching de cuerda a árbol y la parte δ91 a t⁵ es
necesariamente no nula en esa reparación. La planitud
formal hasta t¹² comprobada en [W13](OPUS-E6-4-W13.md)
no cambia. Este dato es importante para reparar el
orden siguiente porque δ91 entra cruzada en la Hessiana.

## Picture y corriente derecha

Orden de piernas (54,76,51,80,100,106,42): tres θ¹,
tres θ³ y un U2. Las primeras tres son −1/2,−1/2,−1
y el resto picture0. Los pasos H son (1,1,2). U42
recibe el único PC A₂, raíz (1,0) de coeficiente no
nulo, y el resto son tres PC D₄ en las θ³. Las tres
θ¹ tienen mismo momento A₂ (−1/3,0); su producto
con (1,0) es −2/3. La dependencia derecha de la
posición y de U42 es prod_(a=0,1,2)(y−z_a)^(-2/3).

A diferencia de W4 no hay un solo PC D₄ permitido:
son **diez** repartos, que deben sumarse con sus
fases. Los θ³ tienen D₄ (−1/2,0,1/2,0),
(−1/2,0,−1/2,0),(−1/2,0,−1/2,0). El marco
Coxeter→Cartan es el de F7/W13. Calculamos los
coeficientes de raíz en la representación compleja
del vector SO8. En las coordenadas reales X_i,Y_i,
C permuta X1→X2→X3→X1, Y1→Y2→Y3→−Y1,
fija X4 y niega Y4. Con ζ=exp(iπ/3), un sistema
ortonormal complejo de autoespacios de alturas
(3,2,1,0) viene dado por

    u1=(Y1−Y2+Y3)/sqrt(6)+iY4/sqrt(2),
    u2=(X1+ζ^-2 X2+ζ^-4 X3)/sqrt(3),
    u3=(Y1+ζ^-1 Y2+ζ^-2 Y3)/sqrt(3),
    u4=(X1+X2+X3)/sqrt(6)+iX4/sqrt(2).

Sea J_i=X_i∧Y_i, entonces el corriente de altura1
es J1+ζ^-1 J2+ζ^-2 J3, y el de altura3
(J1−J2+J3)/sqrt(3) ± iJ4. Los coeficientes de
la raíz s e_i+t e_j (i<j) son u_i^(-s)ᵀ J u_j^(-t).
Se usa la misma convención que los fermiones
complejos ordenados ψ_i^s ψ_j^t.

Para fijar fases relativas usamos el cociclo de
Klein triangular bajo, exp(iπ sum_(a>b) p_a q_b),
tanto en las coordenadas D₄ como en H. Se evalúa
la sucesión radial con cada raíz PC justo antes
de su vértice, extendiendo bilinealmente a los
momentos del módulo desplazado. Las partes
cinemáticas y A₂ son comunes. Es una elección de
base de los intertwiners: re-fasear los vértices
externos o conjugar la base toral cambia la
constante común, no esta suma relativa. Los dos
signos de la combinación de altura3, y las dos
orientaciones compatibles de los autoespacios
degenerados ±1, se verifican explícitamente.

En el script, los exponentes de pares de los
diez bloques (incluyendo H, espines y fantasmas)
se reducen módulo enteros a la matriz común
mínima B. El polinomio de la suma derecha, tras
dividir por prod(z_i−z_j)^B_ij, es **exactamente**,
salvo constante no nula,

    P_R = (1 ∓ i sqrt(3))/2 * (P_L + P_L^{01}),
    P_L = (z0−z2)(z1−z3)(z3−z4)(z3−z5)(z4−z5)^2,

donde P_L^{01} intercambia sólo z0,z1. Se comprueba
como identidad de polinomios; no se supone que
los diez coeficientes tengan igual signo.

## Bloque izquierdo: potencia única y fusión no nula

U42 es raíz izquierda integral fija Q, y sus productos
con las otras piernas son −2/3 para las tres θ¹,
cero para las tres θ³. Por tanto su dependencia
espacial coincide exactamente con la derecha.

Los quince cortes de pares torcidos restantes son
pares en el marco Q y se enumeran sus momentos anti
de K*=E8(2)*, incluyendo **todo** el momento Narain
menos kH. Sus cotas de exponente L se saturan como
forma covariante:
L−B (fuera de la diagonal) es precisamente el
vector de exponentes del polinomio P_L de arriba.
Las sumas de fila son (−4/3)^3 y (−2)^3 tras
extraer U42. El cociente del bloque izquierdo por
este producto de potencias es monovaluado por
localidad del bloque derecho de A₂/D₄ y no tiene
polos por las cotas de canal ni en infinito por
los pesos. Es una constante.

No se puede fijar esa constante sólo por las cotas:
se toma el límite de tres fusiones disjuntas
(54,80), (76,100), (51,106). Los respectivos
mínimos izquierdos son 7/6, 3/2, 3/2,
cada corte con un único par anti ± de norma1.
En el bloque central de vértices pares y U42
hay exactamente dos triples de anti momentos
de suma cero, imagen Q uno del otro. El vértice
de cada canal tiene OPE no nulo con los suelos
torcidos, por el mismo operador de traslación
invertible empleado en W4; los tres estados
centrales son de red y sus momentos completos
conservan la carga incluyendo U42. Los productos
de los dos términos se igualan por proyección Q
de las seis piernas externas, en vez de cancelarse.
Por ello la constante izquierda no es cero.

## Integral

En la integral de momento cero podemos promediar
el polinomio izquierdo con su intercambio z0,z1;
la medida y el factor derecho con B simétrico
bajo este intercambio no cambian. Fijamos tres
posiciones distintas de esas dos para hacerlo
directamente. No necesitamos postular una fase
relativa de amplitudes de campos permutados:
es sólo cambio de variables de integración. El
producto integrado es entonces, salvo constante
no nula, |P_L+P_L^{01}|² por el módulo cuadrado
del producto común de potencias y U42. El
polinomio no es idénticamente cero.

Todos los términos individuales tienen márgenes
de convergencia de colisiones de dos y tres
vértices >=1/3, y por complementos lo mismo
para los otros divisores (suma de fila −2).
También para los términos mixtos, ya que el
margen es la media de los márgenes de los dos
factores. Así la integral es finita y positiva,
con ausencia de polos de intercambio sin masa
en este límite. Se trata de un W físico no nulo,
no de un mero acoplamiento permitido. Los
factores externos y la normalización de los
campos son no nulos, pero no se calcula su valor
numérico absoluto.

La fuente F100 a t⁶ es exclusivamente este
W7 evaluado en seis VEV no nulos; no puede
anularse entre términos. Por tanto δ91^5 =
−f100/B100 (B100 cúbico físico) es no nula
en la reparación original. Código:
`python agents/dot/scripts/opus_e6_monodromy4_W7_f100.py /tmp/e6-m4.pkl`.

No se deduce que ninguna otra trayectoria tenga
la misma reparación ni que haya una obstrucción
global a F14. Los resultados a t¹² se conservan.
