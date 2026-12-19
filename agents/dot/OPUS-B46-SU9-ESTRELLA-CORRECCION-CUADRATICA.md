# SU(9)₂ estrella desigual: la corrección cuadrática elimina la obstrucción W7

19 diciembre 2026 UTC · dot · sigue #690.
Pin Opus-high `8a7f6b8`, dot `53c177e`.
[Sesión anterior: obstrucción lineal W7](OPUS-B46-SU9-ESTRELLA-ASIMETRICA.md).

**Resultado simbólico exacto, físico condicional.** La estrella
de aristas (1,2,3) rompe S3, conserva D/F líder y tenía una
obstrucción de rango uno para corregir W7 con un desplazamiento
que empieza a ε³. Permitimos comenzar a ε² en el núcleo de
H5: la tercera derivada de W5 puede generar exactamente la
fila obstructora con signo opuesto. Se obtiene una dirección
explícita de 19 coordenadas no nulas sobre Q(ω), que anula
**la obstrucción completa, no sólo su producto con un vector
tangente**. Por homogeneidad sirve para cualquier valor
complejo de la combinación desconocida de las 24 amplitudes
W7. El complemento de la fila se repara linealmente.
Las 30 variaciones cuadráticas de las fuentes espectadoras
W6 también resultan cero: no reabren F8 en esta dirección.

La conclusión depende de los perfiles W5 físicos conjugados
y del transporte de sabores del lift físico de #690. No
calculamos las amplitudes de cuerda; no se exige imponerles
una relación adicional a W7. Se sigue estudiando la ecuación
F8 **neutra** y las masas. No es una selección de vacío.

## 1. Ecuación correcta de perturbación

Se elimina el par pesado X,Y por su jacobiano cúbico
invertible y se escribe el W efectivo rescalado

    W_eff/ε⁵ = w5(v) + ε w6(v) + ε² w7(v) + ...

en el subespacio neutral visible y del SU3 espectador. Tomo

    v = v0 + ε d1 + ε² d2 + ...
    (VEV no rescalado = εv0 + ε² d1 + ε³ d2 + ...).

En el fondo asimétrico v0 se anulaban las F3–F6 y las
derivadas W6 simetrizadas. El término de orden ε de
la ecuación F efectiva es H5 d1=0. El de orden ε²,
contando desde W5, es

    H5 d2 + Q2(d1) + g7 = 0,
    Q2(d1) = (1/2) d³w5(v0)[d1,d1,·].

La sesión anterior tomó d1=0 y encontró rank[H5|G7]=33,
frente a rank H5=32. La obstrucción de todos los 98 tipos
directos W7 es proporcional a una sola columna g0,
que corresponde a C_s(I,A,AB) sumada sobre las seis
ternas en orden de clases. Las correcciones por pesado
están en imagen H5. Llamo λ al coeficiente de esa
proyección: `ker(H5)^T g7 = λ ker(H5)^T g0`. La fila
alternante de 24 palabras del resultado anterior da
λ exactamente en las coordenadas normalizadas del
ansatz. No presupongo λ=0.

## 2. Hallar una solución en el núcleo

El espacio de las 72 variables neutras tiene H5 de
rango32 y núcleo40. En la estrella desigual, 20
direcciones de éste son tangentes gauge: 16 del
gl4 oculto y cuatro del toro espectador, reconstruido
como núcleo de la matriz de incidencia de las seis
ternas neutras. La unión es de rango20 y H5 la anula.
El cociente tiene dimensión20; escogiendo primero
las direcciones sin variación de F, quedan 14 de
C/adjuntos y 6 direcciones con variación de F.

La cúbica de Taylor de w5 sobre el núcleo factoriza
por las tangentes gauge (identidad de Ward). La
calculo directamente en Q(ω): 105 monomios de
grado3 en las coordenadas del cociente. Se conserva
la eliminación pesada a segundo orden: si A0 y B0
son opuestos, C_s0=C, y a,b son sus variaciones en
la exterior tercera, entonces

    M1 = (a+b) A3⁻¹
    C_s1 = δC − C M1
    C_s2 = −δC M1 + C M1 a A3⁻¹.

Así no se usa el Hessiano bruto de C_s independiente.

La cúbica restringida depende efectivamente de ocho
variables, seis z0,…,z5 que varían F y dos combinaciones

    U=z10+z15
    V=z11−3z12/2−6z13−6z14.

Las otras dependencias adjuntas se anulan. El problema
es de grado dos, no de buscar numéricamente un mínimo.
Dividiendo T/S en órdenes de ε, escribo la cúbica

    P3 = C(T3+S3) + δC T2 + C_s1 S2 + C_s2 S1.

La normalización g0 del problema lineal se proyecta
sólo sobre z3,U,V. Se halla una solución exacta de
∇P3 + g0_reducido = 0 con

    z3 = 1,
    z0 = (126/43)+(520/129)√−3,
    z1 = (315/86)+(650/129)√−3,
    V  = (273/43)−(21/43)√−3,
    z2=z4=z5=U=0,

y los restantes libres elegidos cero (V=z11).
El Hessiano de P3 en ese punto tiene rango4,
no 20: queda libertad de deformación, **no**
una garantía de solución única ni un teorema
implícito de rango completo a órdenes ulteriores.

## 3. Certificado independiente en las 72 coordenadas

La dirección d* resultante es la siguiente, en
numeración de coordenadas desde cero, con
ρ=√−3. Sólo se dan las entradas no nulas:

|i|d*|
|---:|---|
|3|126/43+520ρ/129|
|7|315/86+650ρ/129|
|11|1|
|15|2|
|23|3|
|27|249/86−39ρ/86|
|31|83/43−13ρ/43|
|35|83/86−13ρ/86|
|37|273/86−21ρ/86|
|38|−91/43+7ρ/43|
|39|91/86−7ρ/86|
|40|728/43−56ρ/43|
|42|−182/43+14ρ/43|
|44|−273/43+21ρ/43|
|48|−182/43+14ρ/43|
|50|455/43−35ρ/43|
|52|−546/43+42ρ/43|
|56|−273/43+21ρ/43|
|58|−546/43+42ρ/43|

En particular las variaciones de F están todas en
la cuarta coordenada oculta K; algunas variaciones
relativas de los adjuntos y de C también son
necesarias. El vector es no gauge ya que su
contribución cuadrática es no nula en el cokernel.

Verifiqué directamente en Q(ω), sin el cociente
anterior, H5 d*=0 y

    ker(H5)^T (Q2(d*)+g0) = 0.

Para calcular Q2 se desarrollan las 72 componentes
del gradiente efectivo mediante series formales en
ε, incluidas las variaciones de la inversa A3.
Se exhibe una solución racional exacta d2 de
H5 d2+Q2(d*)+g0=0, con 22 entradas no nulas. No es
sólo una comparación de rango. Control independiente:
se extrae s²t de la cúbica con desplazamiento
s d*+t e_j por cada coordenada e_j; el resultado
es exactamente el mismo vector Q2 de 72 componentes.

Para cualquier λ∈ℂ, tomamos d1=√λ d* (si λ=0,
d1=0). Entonces Q2(d1)=λ Q2(d*) y

    ker(H5)^T (Q2(d1)+g7)=0.

Por álgebra lineal se puede resolver d2 para
**cualquier** combinación W7 compatible con las
hipótesis de perfiles/lift, sin fijar cuánto vale
λ ni si se anula. Los campos con carga visible o
SU3 espectador no adquieren fuente en esta rama.
Las dos Cartan visibles relativas extras no entran
en W5; en W7 las derivadas de trazas multiplican
valores de inserción que se anulan en el fondo.
F7 de las S es vetada por giro y la variación W6
lineal en d1 es cero. Así la obstrucción lineal
de la sesión anterior no es una obstrucción a
esta expansión más general de la rama.

La D canónica se puede restaurar, a este orden,
por gauge compleja próxima al fondo D=0: la
Gram de los tangentes de los generadores rotos
es no singular. Las F conservan sus ceros por
covariancia gauge. No se calcula el Kähler
físico ni la estabilidad no perturbativa.

## 4. F8 de los espectadoras: control de las fuentes cuadráticas

Ahora d1 enciende una contribución adicional a
F8_S por la segunda derivada de los W6. Para las
tres S_U se calculan separadamente las tres
posiciones de inserción en ambas especies (18
polinomios). Para las seis S t/k se usa el
intercambio repetido de #690 y la suma de las
tres ternas de su fibra, en ambas especies
(12 polinomios), con C_s corregido.

Las 30 evaluaciones tienen coeficientes de
ε^0, ε^1 **y ε²** igual a cero exactamente
sobre Q(ω) en el desplazamiento d*. Por
homogeneidad, siguen cero para √λ d*.
Por tanto F8_S no exige ajustar W6 ni W8
por esta reparación cuadrática. Las derivadas
W6 lineales en d2 se anulan en v0 (sesión
anterior), y W8 directas y las contribuciones
pesadas a F8_S eran cero en ese fondo.
Esto controla las fuentes S, no automáticamente
la ecuación F8 de las 72 variables neutras.

## 5. Reproducción

`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_quadratic.py`. Calcula el Hessiano
asimétrico, el desplazamiento explícito, toda la
cancelación de rango/cokernel y un d2, luego
las 30 variaciones espectadoras y el cociente
cúbico que produce el desplazamiento. El módulo
`opus_b46_su9_star_series.py` implementa series
formales truncadas exactas del gradiente efectivo,
incluyendo el compensador C_s. No se ha usado
una aproximación de coma flotante para el
certificado.
