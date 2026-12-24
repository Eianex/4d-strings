# SU(9)₂ estrella desigual: cierre F8 para cualquier W7 compatible con el lift

19 diciembre 2026 UTC · dot · sigue #690.
Pin Opus-high `8a7f6b8`, dot `e1ff722`.
[Corrección cuadrática de la obstrucción F7](OPUS-B46-SU9-ESTRELLA-CORRECCION-CUADRATICA.md).

**Resultado simbólico exacto, físico condicional.** En la estrella
de aristas (1,2,3) que rompe S3 genuinamente, la corrección d1
cuadrática cancela la única obstrucción W7 sin fijar amplitudes.
Ahora compruebo las 72 F neutras en el siguiente orden:
hay una solución formal hasta F8 **para cualquier conjunto de
coeficientes W7 compatible con el transporte de sabores del lift**.
No sólo para el coeficiente representativo no nulo.

La demostración usa la matriz de rango4 de la cúbica restringida
al núcleo H5. Las 104 variaciones de fuentes W7 (80 palabras,
18 con traza2, 2 con traza3, 4 del pesado) generan un espacio
proyectado de rango3 contenido en la imagen de esa matriz
de rango4. Se añade una corrección en el núcleo para d2 y una
corrección lineal d3. Las fuentes F8 de las S ya se anularon
en la sesión de corrección cuadrática. Por tanto no queda
otra relación de amplitudes a W7 ni a W8 para esta expansión.
No es aún planitud a todo orden de la estrella desigual, ni
cálculo de masas, ni un vacío de cuerda seleccionado.

## 1. Ecuación F8 efectiva y escala de los desplazamientos

Tras eliminación pesada, en coordenadas rescaladas

    v = v0 + ε d1 + ε² d2 + ε³ d3 + ...

y W_eff/ε⁵ = w5 + ε w6 + ε² w7 + ε³ w8 + ...
La ecuación neutra no espectadora al orden ε³ es

    H5 d3 + d³w5[d1,d2,·] + (1/6)d⁴w5[d1,d1,d1,·]
          + d²w7 d1 = 0.

Los términos de w6 en estas ecuaciones desaparecen con las
S=0. Las F_S se controlan por separado: las 18 derivadas
W6 simetrizadas y las 30 variaciones cuadráticas en d1
son cero, y las F8_S directas/pesadas en v0 son cero en
la estrella desigual (certificados previos). No hay
w8 puro no espectador por la regla de giro en las especies
ligeras, ni gradiente neutral epsilon C⁴F³ (los índices
neutros viven en dimensión4). Las dos Cartan visibles
omisas del Hessiano no reciben fuente, como se comprueba
en §3 para las trazas.

Sea g0 el gradiente de la palabra representativa
C_s(I,A,AB) sumada sobre las seis ternas en orden de clases.
Sea λ la proyección relativa de la fuente W7 completa
en el cokernel H5 (fila de 24 coeficientes). Para λ≠0
tomamos d1=√λ d* de la nota anterior, y para λ=0,
d1=0, caso ya reparable directamente. Se trabaja primero
con λ=1. Para λ general, todos los términos de la
ecuación ε³ llevan un factor √λ; la parte cúbica en d1
lleva además λ. Esto permitirá tratar λ y el resto
de coeficientes de manera lineal después de normalizar.

## 2. Fuente representativa

Sea D el d2 de la nota anterior para g7=g0. Calculamos
con las series exactas en Q(ω) la fuente r de F8,
sin d3. En el cociente Q de ker H5 por tangentes gauge,
el vector Q^T r ocupa únicamente las siete coordenadas
que corresponden a z3,U,V (incluidas las varias
entradas adjuntas que definen U,V).

Sea J la matriz Hessiana de la cúbica restringida P3
en el punto d*. Su rango exacto es 4. Se verifica

    rank [J | Q^T r] = 4.

Se resuelve J n = −Q^T r, modificando d2 a D+Qn.
En esta base del cociente es suficiente mover dos
coordenadas (z0,z1). Se vuelve a calcular **todo**
el gradiente F8, con el nuevo d2: la proyección sobre
las 40 direcciones de ker H5 vale cero. Finalmente
se resuelve H5 d3 = −r', obteniendo un vector con
22 entradas no nulas y verificando las 72 ecuaciones.
No es sólo un conteo de parámetros.

## 3. Todas las variaciones de W7

Se mantiene d1=d* y se varían los coeficientes de W7
preservando λ=1. El espacio de fuentes W7 está
formado por las siguientes contracciones neutrales:
- 80 distribuciones de tres adjuntos en cadenas
  ordenadas sobre las tres F, con especie de C
  fijada por el giro; sumas sobre TRI en clases.
- 18 con una inserción y traza2 de AA,AB o BB;
  se dividen por la traza líder no nula para
  utilizar la normalización de fuentes de #690.
- Dos tipos de C para traza3 por CF³ sin inserción.
  Los gradientes de CF³ a v0 son cero. El posible
  Hessiano se incluye para ambas especies sin
  asumir veto adicional.
- Cuatro componentes de la forma no contraída
  Q5 del pesado: W7 pesado es de la forma
  R(v) Q5(B,F) con R fila (incorpora P5
  e inversa A3). Q5(v0)=0 y se verifica
  dQ5(d*)=0 en sus cuatro componentes.
  Por ello la variación de R(v) en la
  dirección d* sólo multiplica dQ5, cuyo
  gradiente está en imagen H5; su proyección
  no añade obstrucción. Basta incluir una
  fila constante arbitraria R0, con sus
  cuatro componentes; no fijamos P5 ni
  su derivada.

Para las trazas2 se calcula la derivada de la
traza y del polinomio de inserción. En este
desplazamiento, todas las derivadas del valor
de las sumas de inserción en la dirección
d* son cero. Así la contribución con derivada
de la traza desaparece, incluida la de las
dos Cartan visibles relativas. Los valores
líder de los polinomios de inserción son
también cero. Para traza3 el mismo argumento
vale con el CF³ sin inserción (gradiente líder
cero). Las contribuciones pesadas sólo pueden
incluir las Cartan visibles extra multiplicando
Q5 o su derivada, ambas cero. No es lícito
simplemente borrar todas las trazas: se
incluyen sus contribuciones proporcionales
al gradiente y Hessiano de inserción.

Denoto g_j el gradiente W7 de cada tipo y h_j
su variación lineal a lo largo de d*, en 72
coordenadas, incluyendo todas las variaciones
del compensador C_s. Sean w_j sus proyecciones
relativas en el cokernel, de modo que

    ker H5ᵀ (g_j - w_j g0) = 0.

El rango de todos los 104 gradientes es 7,
y el de los gradientes compatibles g_j-w_jg0
es 6. Se escoge una base de estas seis
fuentes, se resuelve H5 D_b = −g_b y se
reconstruyen los d2 de cada variación mediante
las coordenadas de la base. Se calculan
las seis variaciones de la fuente F8 de w5:

    B_b = d³w5[d*,D_b,·].

La fuente F8 inducida por la variación j es

    r_j = B·coordenadas_j + h_j - w_j h0.

Se verifica que las 20 tangentes gauge G
anulan todos los r_j (G^T r_j=0). Se proyectan
a las 20 coordenadas Q del cociente físico
neutro. Resultado exacto:

    rank [Q^T r_j] = 3,
    rank J = rank [J | Q^T r_j] = 4,
    rank (ker J)^T [Q^T r_j] = 0.

Se construyen las correcciones n_j por Gauss
tal que J n_j+Q^T r_j=0 para los 104 tipos.
Las filas pesadas cuya derivada R1 no se
calculó multiplican dQ5 en imagen H5 y se
absorben directamente en d3, sin afectar a
estas comprobaciones de rango.

Por linealidad la reparación funciona para
todo conjunto de coeficientes y cualquier
valor de λ. Elegimos d2 como λ veces el
d2 representativo corregido más las
variaciones D_j+Qn_j, con los coeficientes
correspondientes. Las fuentes F8 de la
ecuación se escalan por √λ; quedan en imagen
H5 y d3 las contrarresta. Para λ=0 no hace
falta corrección cuadrática y el argumento
F8 de la rama con d1=0 ya vale.
El balance D canónico se puede mantener
por gauge compleja próxima al fondo.
No se calcula Kähler ni convergencia.

## 4. Alcance y reproducción

El hecho de que no haya obstrucción F8
**no** demuestra amplitudes no nulas ni
elimina por sí mismo los exóticos. Es
una rama de ruptura que conserva F/D
canónicas hasta el orden comprobado,
bajo las hipótesis físicas anteriores.

Al resolver la cúbica restringida de la
nota anterior quedó un núcleo adicional
de dimensión16 en el cociente20; el
rango4 de J no garantiza continuidad
a todo orden por teorema implícito.
La próxima cuestión es W9, y en especial
las masas efectivas en el fondo corregido:
la simetría S3 ya no está disponible
para protegerlas, pero hasta ahora no
hemos calculado un acoplamiento físico
que las levante.

`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_f8_general.py` (incluye la
reproducción del desplazamiento cuadrático,
reparación representativa y las 104
variaciones de coeficientes). No se
usa coma flotante para ninguna de las
identidades de rango.
