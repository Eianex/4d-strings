# El cúbico no obliga a que el giro de orden tres conserve ocho supercargas

**Estado.** Contraejemplo físico dentro de cuerdas heteróticas
toroidales de orden seis. Se verifica exactamente una red par
autodual, el desplazamiento cíclico y las cargas de los vértices;
el correlador libre no se anula. Los excesos izquierdos son
\(1/6,1/3,1/2\), aunque el giro de orden tres no deje fijo
**ningún** plano interno derecho. La naturaleza oscilatoria de
todo exceso en un plano fijo no se deduce sólo del peso.
No es una derivación de la dimensión espacial.

## 1. Qué hipótesis estamos probando

La [clasificación anterior](MIXED-SIX-PRIME-PLANE.md) partía de
dos giros primos que conservan por separado ocho supercargas.
Con giros derechos conmutantes y rectas fijas distintas, de ahí
sale un único par de modos de \(1/6\). La pregunta era si
**existir** un cúbico físico podía exigir por sí mismo esa
supersimetría adicional en cada subgrupo.

Elijo ahora el giro derecho \(R\) como el cuadrado de un
Coxeter de \(E_6\), con los ángulos complejos
\[
 v=(1/6,1/6,-1/3).
\]
El espectro real tiene dos pares de orden seis y uno
de orden tres. El giro \(R^3\) es \((-1,-1,1)\);
preserva ocho supercargas. Pero \(R^2=\omega\,{\bf1}_3\),
\(\omega=e^{2\pi i/3}\), no deja recta fija y sólo
preserva las cuatro supercargas del espinor universal.
Ambos giros **conmutan**. El doble par de sexto no
necesita que los giros primos no conmuten si se abandona
la hipótesis del segundo espinor de orden tres.

## 2. Un pegado distinto permite ese giro derecho

Mantengo la acción izquierda de cuatro copias de \(E_6\):
Coxeter en \(D_4\), identidad, Coxeter de \(A_5A_1\) y
Coxeter de \(3A_2\). Esta vez quito un plano \(A_2\) de
raíces de la copia que tiene la identidad. El \(E_6\)
de esa copia contiene \(A_2^3\) de índice tres; el plano
es uno de esos factores y su complemento integral dentro
de esa copia es \(A_2^2\). No es el plano \(A_2(2)\)
usado en el [primer IV](MIXED-SIX-E6-IV-FULL-CUBIC.md).
A la derecha empleo \(E_6\) con signo negativo.

La subred de raíces resultante es
\(E_6\oplus A_2^2\oplus E_6\oplus E_6\) a la izquierda y
\(E_6(-1)\) a la derecha, de determinante absoluto \(3^6\).
El pegado se genera por la inclusión \(A_2^3\subset E_6\)
y las dos palabras del tetracódigo. Para el plano quitado,
la clase \(A_2\) de norma \(2/3\bmod 2\) se empareja con
la clase derecha de norma \(4/3\bmod 2\); el resto se
proyecta ortogonalmente al plano. Así se obtienen 27
clases isotrópicas, exactamente el índice necesario para
una red par unimodular de firma \((22,6)\).
Las fórmulas de las tres palabras y su norma se comprueban
por separado en el código.

La conjugación de Coxeter a desplazamiento por modos cero
se aplica a ambos lados bosónicos, como en la
[construcción anterior](MIXED-SIX-E6-IV-FULL-CUBIC.md).
A la derecha el cuadrado de Coxeter corresponde a
\(\rho_{E_6}/6\) (con signo ajustado al convenio de
Narain). Los desplazamientos izquierdos vienen de
\(\rho/h_{\rm Cox}\) en cada subsistema. Se transporta
el supercorriente al conjugar los bosones; se mantiene
el giro fermiónico \(v\). Véase [Kostant](https://doi.org/10.2307/2372999)
y la [construcción covariante](https://doi.org/10.1016/0550-3213(88)90212-X).
En esa descripción,
\[
  t_L^2=5/3,\quad t_R^2=13/6,\quad v^2=1/6,
  \qquad \Delta=t_L^2-t_R^2-v^2=-2/3 .
\]
Los vectores \(6t_L,6t_R\) pertenecen a la subred de
raíces y \(6v\) está en la red de raíces fermiónica.
Por tanto se satisface el balance cíclico
\(6\Delta/2=-2\). Para cada vértice, uso el
[proyector de desplazamiento](https://arxiv.org/html/2502.18453v3#S3.SS1)
con fase \(p_L\cdot t_L-p_R\cdot t_R-q_H\cdot v-k\Delta/2\).

## 3. Un cúbico completo, no sólo una suma de frecuencias

En las patas \(k=1,2,3\) uso dos Ramond y un NS con
cargas fermiónicas derechas
\[
 (-1/3,-1/3,1/6),\qquad(-1/6,-1/6,-1/6),
 \qquad(1/2,1/2,0).
\]
Su suma es cero; los dos Ramond provienen de la misma
clase GSO y el NS de la clase vectorial impar. Los pesos
bosónicos derechos son \(1/4,1/3,1/4\), y al sumar la
parte fermiónica dan los pesos internos \(3/8,3/8,1/2\).
A la izquierda, los tres pesan uno.

El [código](../../tests/test_mixed_six_e6_central_three.py)
comprueba **72** ternas neutras con esas polarizaciones
y fase de proyección uno en las tres patas. Como testigo,
las tres cargas derechas \(z_i=6(p,\alpha_i)\) son
\((1,-5,1,1,1,1)\), \((2,2,-4,2,-4,2)\) y
\((-3,3,3,-3,3,-3)\), con sus cargas izquierdas
especificadas en la prueba. Para ese testigo, los tres
excesos izquierdos se concentran en la misma copia
\(E_6(A_5A_1)\): sus pesos son
\(34/72,40/72,54/72\), en vez de los pisos
\(22/72,16/72,18/72\). En la base rotatoria el sexto es
un oscilador porque la copia no tiene direcciones fijas
en la primera pata. Para los otros dos excesos, los duales **sí** contienen momentos
con los pesos necesarios; se retira la inferencia de que el peso
aislaba los osciladores. Un [testigo alternativo](MIXED-SIX-E6-CENTRAL-THREE-CUSP-YUKAWA.md)
usa el peso mínimo en A₅A₁ para la media vuelta y se puede seguir
al iniciar una deformación de volumen.

En la red totalmente desplazada, la neutralidad completa
da un correlador libre de exponenciales con cociclo no
nulo, sin suma residual de etiquetas de punto fijo.
Los Ramond saturan \(c_{\rm int}/24\); el NS no puede
descender por un modo positivo del supercorriente a
peso interno cero, ausente por la torsión. Las imágenes
\((-1/2,-1/2,-1)\) saturan la carga de la esfera.
Se toman dos componentes opuestas del mismo Weyl,
cuyo producto espinorial puede ser no nulo para momentos
complejos. Se obtiene un Yukawa físico no nulo.

**Consecuencia.** La interacción no selecciona por sí
sola un plano fijo para el giro de orden tres, ni la
opción de un solo par de sexto. Hace falta un principio
adicional para preferir el caso con ocho supercargas
locales en ambos órdenes primos. El resultado no
contradice el filtro condicional de
[cuatro dimensiones](MIXED-SIX-WARD-DIMENSION.md):
sigue habiendo sólo cuatro supercargas conjuntas y
el ejemplo ya parte de un toro heterótico en 4D.
