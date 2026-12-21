# B46 SU9: censo de las seis burbujas C+C de W18

#690 · pin físico `8a7f6b8`. Se consideran las burbujas
\(T+\{a,b\}\), con \(T=(0,2,5)\) y los ordinarios C en
\(\{3,7,11,15\}\). Los Ramond 11 y 15 se mantienen
fijos en su asignación de cuadro. Toda la forma integrada
se reduce a los mismos dos momentos reales del
[primer par](OPUS-B46-SU9-ESTRELLA-F19-DOBLE-C-MOMENTOS.md).

## Espacios exactos

El piso del soporte completo es \((3/2,3/2)\) y el
mínimo combinado de los subcortes propios es \(7/3\).
El par ordinario tiene \((2,2)\); entre los restantes
nueve pares se quitan las potencias \(-5/6\) de
cada bloque quiral. Quedan numeradores homogéneos de
grado cuatro. Los cortes de cuatro puntos de tipo
\(T+\{i\}\) tienen \((1,2)\), de modo que cada
ordinario tiene grado a lo sumo dos a izquierda y
uno a derecha. Para ambos ordinarios juntos las
cotas de grado son tres y dos respectivamente.

Las bases salen del núcleo lineal racional que impone
cada piso de subcolisión, no de extrapolar un número
de muestras. El lado derecho tiene en los seis
casos la base del primer par:
\[
(ab(x-y)^2,\ by(x-a)(x-y),\ ay(x-b)(x-y),\
 y^2(x-a)(x-b)).
\]
Las dimensiones izquierdas son dos para (3,7),
tres para cada combinación escalar–Ramond, y
cinco para (11,15). Aquí \(x,y\) son las dos ramas
distintas del origen; \(a,b\) denotan coordenadas,
en el orden de índices de cada par.

## Plegado e integración

No hay un factor entre ambos ordinarios. Integrarlos
separa por monomio dos momentos C, con la identidad
\(H_{2n}=[2(1+t)H_{1n}-tH_{0n}]/3\) y
\(n=0,1\). El único momento marginal \(H_{21}\)
se entiende por media circular. El
[control de diámetro conjunto](OPUS-B46-SU9-ESTRELLA-F19-DIAMETRO-ORDINARIOS.md)
permite además limitar la separación máxima de los
cinco puntos, sin cambiar este límite interno.

El plegado en seis cartas sobre
\(D=\{|t|\le |1-t|\le1\}\) transporta cada
producto de momentos por transformación afín de
las ramas. Las ganancias de escala \(+2,+6,-8\)
de medida de forma, dos medidas C y dos
numeradores se anulan. Como en el primer par, el
espacio formal real se reduce a \(K,J\), con
\[
  I_K=\int_D K(t)|t(1-t)|^{-5/3}d^2t<0,\qquad
  I_J=\int_D J(t)|t(1-t)|^{-5/3}d^2t>0.
\]
El signo de \(K\) se prueba por suma de cuadrados
con signo menos y una forma estricta, y el de \(J\)
por determinante de Gram. Se verifica la proyección
de cada \(L_i\overline{R_j}\) por identidad polinómica
formal en \(t,\bar t\) y las cuatro entradas de \(H\).
En todas las bases izquierdas, la fila de \(J\)
contra las coordenadas derechas \(r_0,r_1,r_2,r_3\)
es un múltiplo de \(r_1-r_2\).

## Perfil derecho común a exteriores generales

Agrupar por la suma de carga/PCO y por los exponentes y
signos cruzados hacia cada opción exterior deja una sola
firma para cada uno de los seis pares. En cada firma
hay tres asignaciones locales y 61479 complementos por
asignación. La suma exacta de las tres hojas, expresada
en la base derecha común, da, hasta un escalar,
\[
   \left(\frac{-1+\sqrt{-3}}2,\,
         \frac{-1-\sqrt{-3}}2,\,
         \frac{-1-\sqrt{-3}}2,\,1\right).
\]
No hay que inferir \(r_1=r_2\) a partir de los
testigos: es una identidad de perfil para cualquier
exterior regular. La amplitud exterior escalar todavía
puede anularse. El programa
[double_c_profiles.py](scripts/opus_b46_su9_neutral_g5_double_c_profiles.py)
reconstruye el perfil, comprueba los conteos y coteja
los cuatro coeficientes sin seleccionar un exterior.

## Cinco pares adicionales: no anulación en dos exteriores

Para cada par nuevo se enumeran 184437 trayectorias
en el primer shell derecho, de peso \(3/2\).
Se reconstruyen ambos numeradores en
\(\mathbb Q\) y \(\mathbb Q(\sqrt{-3})\) por
interpolación sobredeterminada de las series
locales. En las dos configuraciones exteriores
racionales, tanto la parte real como el coeficiente
de \(\sqrt{-3}\) de \(r_1-r_2\) son cero.
Por tanto en la integral queda \(\bar\alpha I_K\)
sin contribución de \(I_J\).
La tabla da \(\alpha\) módulo 1009 después de
normalizar separadamente la parte real y el coeficiente
de \(\sqrt{-3}\) por el primer coeficiente de
cada bloque quiral correspondiente. Las divisiones
son por racionales no nulos, y en ningún testigo el
coeficiente normalizado se anula.

| Par | Exterior 0, real / imaginario | Exterior 1, real / imaginario |
| --- | ---: | ---: |
| 3, 11 | 281 / 193 | 105 / 606 |
| 3, 15 | 482 / 16 | 838 / 284 |
| 7, 11 | 784 / 806 | 105 / 904 |
| 7, 15 | 506 / 936 | 670 / 18 |
| 11, 15 | 24 / 630 | 667 / 496 |

Junto con el primer C+C, el A+A y los seis C+A no
cruzados, se tienen **trece pares no cruzados
localmente no nulos** tras integrar ordinarios y forma.
El enunciado es por separado, con exterior fijo:
no incluye los dos pares cruzados, la suma entre
regiones, ni la integración exterior de W18.

~~~sh
PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_double_c_census.py
~~~
