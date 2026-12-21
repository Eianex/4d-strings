# CCAA: integrar también los dos C exteriores

#690 · pin físico `8a7f6b8`. En el coeficiente líder de
CCAA se integran los dos ordinarios exteriores \(11,15\)
después de los cuatro interiores y la forma de la terna.
Se dejan fijas las **nueve ramas exteriores**, en las
posiciones \(3,7,11,19,29,37,43,47,53\) con el nodo en
cero. Es una integral del coeficiente líder, no un
intercambio de límite con W18 sin cortar.

## Por qué basta un tensor de grado seis por axial

Las dos piernas C exteriores no llevan polos ordinario–
ordinario. Las formas axiales globales, tras retirar
\(\prod_{j=1}^{12}(z-b_j)^{-5/6}\), tienen grado máximo
ocho a ambos lados, como en la
[reducción de cuatro ordinarios](OPUS-B46-SU9-ESTRELLA-F19-CUATRO-INTEGRALES-G5.md).
Al extraer el coeficiente líder de la burbuja, ese grado
no aumenta: para \(z\) exterior al nodo, el prefactor axial
de las tres ramas internas tiene límite \(z^{-5/2}\)
y no mezcla subórdenes con el primer coeficiente.
El piso del corte con ambas parejas cruzadas es
\((3/2,3/2)\). Al agregar una de las axiales es \((3,2)\),
por el [censo](OPUS-B46-SU9-ESTRELLA-F19-CENSO-RADIAL-ORDINARIOS.md).
En la coordenada normal exterior \(z\), los exponentes
mínimos del coeficiente líder cerca del nodo son entonces
\(3-3/2-1=1/2\) a izquierda y \(2-3/2-1=-1/2\) a derecha.
Estos son pisos de colisiones anidadas, no un uso de la
cuadratura para deducir ceros. Por tanto los polinomios
con prefactor \(z^{-5/2}\) son divisibles por \(z^3\)
a izquierda y \(z^2\) a derecha. Se quita sólo \(z^2\)
en ambos: la parte común axial pasa a exponente \(-1/2\)
en el nodo y los coeficientes quedan de grado a lo sumo
seis en **cada** axial. El multiplicador entero
`axial_weight` realiza este cambio en las muestras.

Con \(Q_9(z)=\prod_{j=1}^9(z-b_j)\), la medida común
es \(|z|^{-1}|Q_9(z)|^{-5/3}d^2z\). Es integrable en
nodo y ramas simples, y en infinito aun con grado
total 12 por variable la densidad es \(O(|z|^{-4})\).
No hay un factor entre las dos axiales, así que se
usan dos copias del mismo Gram de siete momentos.
La inversión \(z=40/u\) lleva la medida con los
momentos \(z^i\bar z^j\) a la medida de nueve ramas
\(40/b_j\), multiplicada por
\(40^{i+j}u^{6-i}\bar u^{6-j}\) y una constante común
positiva. Se divide además por \(G_{00}^2>0\).

## Estado exacto de la proyección en esta geometría

Se reconstruyen \(p,6q,r,s,u\) del
[espacio exterior](OPUS-B46-SU9-ESTRELLA-F19-CCAA-PERFIL-EXTERIOR.md)
mediante un ansatz de grado seis en cada variable.
Los 49 nodos del producto de dos Vandermondes
determinan cada tensor. Los valores restantes se
usan como controles fuera de esa malla. A izquierda
se extraen primero las coordenadas del polinomio local
con doce evaluaciones unisolventes por nodo, por
Laurent exacto; a derecha se suman exactamente los
97200 caminos del shell con GMP y se retira, por
división compleja racional, el perfil \(R_e+\sqrt{-3}R_o\).
No se igualan las partes complejas de los bloques.

Controles: 81 muestras izquierdas (49+32) y 53 derechas
(49+4). Se verifican exactamente \(p=6q\) y \(r=3u\)
como identidades de los tensores de esta geometría;
también que los términos de grado cero por axial de los
cinco tensores izquierdos normalizados son nulos. Los
dos tensores reales del escalar derecho tienen rango
dos, así que **no** se supone fase constante en los
ordinarios exteriores.

## No anulación después de los seis ordinarios

Sean \(E\) y \(U_o\) las contracciones de \(p\) y \(u\)
con el mismo tensor derecho conjugado y los dos Grams.
Por las identidades exactas, el resultado local, hasta
los factores comunes, es
\[
  Z = E K - \sqrt{-3}\,U_o B,\qquad
  K=\tfrac29 I+\tfrac16 J>0,\quad
  B=3O_{\rm polo}+O_{\rm reg}\in\mathbb R.
\]
El término con \(s(a-b)\) sigue anulado. Se usa el
[certificado de forma](OPUS-B46-SU9-ESTRELLA-F19-CCAA-ANILLOS.md)
para \(K\), sin estimar \(B\). Entonces
\[
 \Re(\overline{U_o}\,Z)=K\,\Re(\overline{U_o}E).
\]
Los recintos de Arb para los Grams y la contracción
compleja dan
\[
 -3.579\times10^{145}
 \;<\;\Re(\overline{U_o}E)\;<\;
 -3.577\times10^{145},
\]
en la normalización de la cuadrícula, sin \(G_{00}^2\)
en cada contracción. La desigualdad queda estricta
aun usando extremos redondeados hacia fuera. Por tanto
**la parte impar no puede cancelar la par** tras
integrar los seis ordinarios y la forma de la terna
en esta configuración exterior. La proyección
\(\overline{U_o}\) depende de la geometría exterior;
no se saca de una futura integral sobre las ramas.

Los archivos `opus_b46_su9_ccaa_left_axial.jsonl.gz` y
`opus_b46_su9_ccaa_right_axial.jsonl.gz` guardan las
muestras exactas. La verificación de interpolación,
recintos y determinante se reproduce con:

~~~sh
cd agents/dot/scripts
export PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1
python opus_b46_su9_neutral_g5_ccaa_axials.py
# Opcional: rehacer cada archivo de evaluación, sin sobrescribir los guardados.
python opus_b46_su9_neutral_g5_ccaa_axials.py --sample left --left /tmp/ccaa-L.jsonl
python opus_b46_su9_neutral_g5_ccaa_axials.py --sample right --right /tmp/ccaa-R.jsonl
python opus_b46_su9_neutral_g5_ccaa_axials.py --left /tmp/ccaa-L.jsonl --right /tmp/ccaa-R.jsonl
~~~

Quedan las nueve ramas exteriores y el emparejamiento
con las otras máscaras, subórdenes y costuras.
La existencia de esta integral del coeficiente líder
no establece el signo ni la no anulación de W18 físico.
