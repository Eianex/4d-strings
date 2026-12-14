# Orden 6: espectro protegido completo y dirección de tipo Kähler en Gepner

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** cálculo exacto de todo el anillo B como espacio bigraduado,
sin torsión discreta. La etiqueta de Hodge se usa para comparar con
un modelo geométrico, no para afirmar que exista una fase de gran volumen.

En el [orbifold del modelo de Gepner \(1^9\)](MIXED-SIX-GEPNER-NINE.md)
usamos \(W=\sum_iX_i^3\) y el grupo
\(G\times\langle J\rangle\), \(G=S_3\times C_3=\langle t,A,z\rangle\),
\(J=\omega\,{\bf1}\). La cuenta anterior se limitó a tres clases
de permutaciones sin \(J\). Al permitir todos los sectores,
aparece una dirección que no estaba en el \(1^9\) original:
exactamente una clase de tipo Kähler, procedente de \(AJ\).
Esto quita una razón para descartar una descripción geométrica,
pero tampoco demuestra tal descripción.

## 1. Proyección con todas las fases

Las 54 matrices se organizan en 27 clases. Para el sector \(gJ^a\)
y un ciclo de longitud \(\ell\) de \(g\), los argumentos de los
autovalores son las partes fraccionarias de \(a/3+j/\ell\),
\(j=0,\ldots,\ell-1\). Hay una línea fija en ese ciclo si
\(a\ell=0\bmod3\). En esa línea podemos usar la forma
\[
 L_c=\sum_{s=0}^{\ell-1}\omega^{as}X_{g^s i},
\]
eligiendo un representante \(i\) del ciclo; al usar una
coordenada normalizada en la línea el potencial restringido
sigue siendo un múltiplo no nulo de su cubo.
Cada variable fija tiene cuadrado cero en su anillo de Jacobi.
Si un elemento \(h\) del centralizador lleva \(i\) a
\(g^s i'\) en otro ciclo, \(hJ^b\) lleva \(L_c\) a
\(\omega^{b-as}L_{c'}\). Esta fase importa para \(a\ne0\).

Según el álgebra B orbifold de
[Basalaev–Ionov, §4 y §6.1](https://arxiv.org/abs/2011.05937),
al producto de fases del monomio se le añade el determinante
inverso sobre las normales. Como el determinante ambiente
vale uno, esto es el determinante sobre las líneas fijas,
incluido el signo de su permutación. En particular \(J\)
sigue dando el factor \(\omega^{m-d_g}\) para un monomio de
grado \(m\), siendo \(d_g\) ahora la codimensión de
\(\mathrm{Fix}(gJ^a)\). Las cargas son
\[
 (q_L,q_R)=
 \bigl(\mathrm{age}(gJ^a),\mathrm{age}((gJ^a)^{-1})\bigr)
                 +\bigl((m-d_g)/3,(m-d_g)/3\bigr).
\]
Comprobamos la proyección de dos maneras: promedio de
caracteres en \(\mathbb Z[\omega]\) y órbitas de monomios
libres de cuadrados cuyo estabilizador tiene fase trivial.
Coinciden en cada grado de cada clase, no sólo en el total.

## 2. Cuenta analítica y resultado

En la siguiente tabla, la columna central cuenta \((1,1)\)
en \(a=0\). Las mismas multiplicidades dan \((2,2)\) por
complementar los monomios. El sector identidad en \(a=0\)
añade además \((0,0)\) y \((3,3)\), una clase de cada.

| Representante \(g\) | Multiplicidad de \((1,1)\) | Supervivientes al tomar \(a=1,2\) |
|---|---:|---|
| \(1\) | 11 | \((0,3)\), \((3,0)\) |
| \(z,z^2\) | 3 por clase | Ninguno |
| \(A\) | 3 | \((2,1)\), \((1,2)\) |
| \(Az,Az^2\) | 1 por clase | Ninguno |
| \(t\) | 5 | Ninguno |
| \(tz,tz^2\) | 11 por clase | Ninguno |

En la identidad, el promedio para el grado tres es
\((84+4\cdot3+4\cdot21+3\cdot4+6\cdot1)/18=11\);
cada sumando cuenta conjuntos de tres índices fijos por
un tipo de permutación (un ciclo se toma entero o se omite).
En \(z,z^2\), las cinco coordenadas fijas se reparten
en tres órbitas; en \(t\), el centralizador fija cada
una de las cinco. Los otros conteos replican la
[proyección del cúbico](MIXED-SIX-GEPNER-NINE.md).

Para \(a\ne0\), las clases de \(Az^{\pm1}\) y \(tz^{\pm1}\)
sólo tienen una línea fija, luego \(d_g=8\) y la condición
\(m=d_g\bmod3\) no permite \(m=0,1\).
En \(z,z^2,t\) hay dos líneas fijas. El grado uno permitido
por \(J\) desaparece: un generador complementario del
centralizador (respectivamente \(t,t,z\)) actúa sobre
las dos líneas con autovalores \(\omega,\omega^2\).
Su determinante es uno, pero no deja fijo ningún lineal.
Finalmente \(AJ\) y \(AJ^2\) son sectores sin variables
fijas. Sus edades son \((5,4)\) y \((4,5)\); restar \(9/3\)
a ambos grados da las dos clases no diagonales de la tabla.
El centralizador actúa con determinante uno sobre las nueve
normales, así que los dos estados constantes sobreviven.

La dimensión total es **104**:
\[
 b_{11}=b_{22}=49,\quad b_{12}=b_{21}=1,\quad
 b_{00}=b_{03}=b_{30}=b_{33}=1,
\]
sin otras entradas, donde los índices son las cargas B.
En notación geométrica \(b_{pq}=h^{3-p,q}\), esto corresponde
a \((h^{1,1},h^{2,1})=(1,49)\) y \(\chi=-96\).
La misma prueba con sólo \(J\) recupera \((0,84)\), el
[control de Gepner sin el cociente adicional](https://arxiv.org/abs/hep-th/0611001).

## 3. Efecto sobre la búsqueda de una fase geométrica

**Precisión posterior.** Las fases indicadas abajo son las
de los representantes del anillo B. El flujo que produce
la dirección Kähler física cambia la fase de `AJ` a la de
`AJ²` y conjuga la de su compañera. Para la fila I pura
sigue sin haber una dirección física neutra. El
[recuento con el flujo explícito](MIXED-SIX-QUANTUM-VOLUME.md)
distingue otros levantamientos en los que sí la hay.

La única dirección de tipo Kähler no procede de proyectar
un módulo preexistente: la genera el sector nuevo \(AJ\).
En el orbifold, la simetría cuántica asociada al carácter
\(gJ^a\mapsto\omega^a\) multiplica los campos de esa clase
por \(\omega\) y su conjugado por \(\omega^2\)
([Brunner y Hori, apéndice C.4](https://arxiv.org/abs/hep-th/0208141)).
No queda una dirección infinitesimal de ese tipo que
preserve ese carácter. Las 49 clases \((1,1)\) del anillo B,
incluidas las tres patas del cúbico protegido, vienen de
permutaciones puras y son neutras bajo ese carácter.
Esto separa dos preguntas: si puede existir un límite
geométrico y si se puede llegar a él **conservando**
la graduación por \(J\) que usamos para identificar este canal.

Como comparación, el [modelo toroidal lineal](MIXED-SIX-MIRROR-AFFINE.md)
del mismo grupo tiene el par invertido, \((49,1)\). Es una
pista para estudiar una posible relación espejo, no una
identificación: las dimensiones de los bloques marcados de
orden \(6,3,2\) tampoco coinciden bajo la asignación ingenua.
Queda por construir un mapa de defectos y productos o una
familia de deformaciones. El recuento no establece un
espectro físico BRST de tres osciladores ni un origen
intrínseco de cuatro dimensiones.

**Reproducción:** [proyectores y tabla de las 27 clases](../../tests/test_mixed_six_gepner_hodge.py).
