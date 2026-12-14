# El sexto de energía no siempre es una vibración

**Estado.** Aritmética exacta de los caracteres de
desplazamiento, del piso de orden seis y de las cargas
conservadas en el \(E_6\) fijo del [candidato IV de Opus](https://github.com/Eianex/4d-strings/blob/0f081bb94125dde43ad707cab655550ab592ab09/notes/niemeier-e6-z6ii.md).
Se usan los momentos torcidos de la elevación estándar
adoptada en ese candidato. Las ternas obtenidas son
candidatas **antes** de la proyección y del cosido.
No se afirma un nuevo Yukawa ni se recalculan anomalías.

## 1. Un desplazamiento que rompe las corrientes fijas excluye el oscilador literal

En el sector primitivo de orden seis de este perfil,
el vacío izquierdo tiene peso \(5/6\). La ecuación de
masa en el lado izquierdo es
$$
 \frac12\lVert p_L\rVert^2+N_L=\frac16 .
$$
Por tanto un creador de frecuencia \(1/6\) sólo
cabe si \(p_L=0\). Esto es distinto de subir un sexto
recurriendo a un momento no nulo.

La red fija \(F=\Gamma^g\) del elemento IV es exactamente
el \(E_6\) de la copia sobre la que \(g\) actúa como la
identidad. No queda ninguna dirección fija a la derecha;
las otras dos direcciones izquierdas fijas eran el plano
que se quitó de la primera copia. Tampoco se pueden
agregar pesos fraccionarios a la copia fija usando ese
plano quitado: el tetracódigo tiene peso mínimo tres y
un vector fijo así sólo tendría soporte en dos copias
antes de quitar el plano.

Si la elevación actúa sobre los vértices de \(F\) por el
carácter \(\alpha\mapsto e^{2\pi i(h,\alpha)}\), el
momento permitido en el sector primitivo vive en
\(F^*+h\), con la orientación correspondiente. Es el
corrimiento que se obtiene al hacer Poisson de la
inserción de ese carácter, no una energía de oscilador.
Véanse [Narain, Sarmadi y Vafa](https://doi.org/10.1016/0550-3213(87)90228-8)
y el [cálculo de referencia](https://github.com/Eianex/4d-strings/blob/0f081bb94125dde43ad707cab655550ab592ab09/src/strings4d/z6ii_chirality.py).
El cero pertenece a esa clase sólo si el carácter es
trivial en \(F\). Romper cualquiera de sus corrientes de
raíz por el desplazamiento implica que no es trivial.
La exclusión del modo literal es por positividad de nivel,
antes de discutir el signo de la proyección.

En esta parametrización no se pierde otra clase física de
desplazamiento al identificar \(h\) módulo \(F^*\). Por
unimodularidad y primitividad, la proyección de \(\Gamma\)
sobre el espacio fijo es \(F^*\). Si la diferencia de dos
\(h\) cae allí, se puede restar un vector de \(\Gamma\)
sin cambiar el carácter de ningún vértice. Lo que queda
está en el espacio móvil. Se elimina por conjugación con
un carácter continuo porque \(1-g\) es invertible en ese
espacio. Esta explicación presupone la misma isometría
y elevaciones que difieren por esos caracteres del toro
padre; no identifica arbitrariamente otros orbifolds.

## 2. Censo completo del primer nivel de los 2268 caracteres

Escribo \(h=a/6\) en coordenadas de raíces y \(G\) para
la matriz de Cartan. El carácter lo identifica
\(c=aG\bmod6\); el nivel requiere
\(aGa^T/2=0\bmod6\). Lo separo módulo dos y tres:
la aritmética da 28 y 81 caracteres, incluyendo el
trivial en cada caso. Combinados por el teorema chino
de los restos dan 2268.

Para examinar el piso primitivo etiqueto un momento por
\(z_i=6(p,\alpha_i)\), con \(z=c\bmod6\). Se tiene
\(\lVert p\rVert^2=z(3G^{-1})z^T/108\).
Si esa norma no supera \(1/3\), Cauchy da
\(|z_i|\le4\) para cada raíz simple. Todo momento se
puede traer a la cámara dominante por Weyl. El
cálculo entero del piso no nulo es entonces la
ecuación \(z(3G^{-1})z^T=36\) en \(0\le z_i\le4\).
Sólo aparecen tres puntos dominantes:
$$
 (3,0,0,0,0,0),\qquad (0,0,0,0,0,3),\qquad
 (0,0,1,0,1,0).
$$
Sus órbitas tienen 27, 27 y 2160 puntos.
Los dos primeros conjuntos se emparejan por inversión
en 27 clases de orden dos; el tercero da un solo momento
en cada clase de orden seis. La ausencia de una segunda
posibilidad para éstas también sale por desigualdad
triangular: dos momentos distintos de norma \(1/3\)
en la misma clase difieren por un vector de \(F^*\)
de norma al menos \(4/3\). Igualar esa cota requiere
que sean opuestos, lo que sólo cabe en orden dos.
En orden tres ni siquiera hay un punto de norma
\(1/3\): \(3p\) tendría norma tres en \(E_6^*\),
cuyas clases tienen norma \(0\) o \(4/3\bmod 2\).

| Orden del carácter \(h\) | Clases | Raíces de \(E_6\) conservadas | Momentos compatibles por clase en la pata primitiva |
|---|---:|---:|---|
| 1 | 1 | 72 | Sólo \(p=0\); queda sitio para el modo \(1/6\) |
| 2 | 27 | 40 | Dos, de norma \(1/3\); ningún oscilador |
| 3 | 80 | 18 | Ninguno a este peso |
| 6 | 2160 | 10 | Uno, de norma \(1/3\); ningún oscilador |

Así, en este candidato las 2160 clases que rompen
\(E_6\) al grupo con color no son alternativas al
**mismo** mecanismo de vibración. Pueden tener una
pata de orden seis, pero su sexto es **momento**. La
fila trivial permitiría la vibración a nivel
emparejado; no se le atribuye un cúbico en esta nota.

## 3. Tres controles de momento completos para un posible cúbico alternativo

Las clases de orden seis son una órbita de Weyl, que
actúa en la copia fija y conmuta con la isometría.
Tomo \(6(h,\alpha_i)=(0,0,1,0,1,0)\), el representante
dominante anterior. Para las tres patas, eligiendo
siempre la orientación \(g,g^2,g^3\), busco la parte
de momento de cada una en la copia \(E_6\),
congruente con \(kh\) módulo \(F^*\). El presupuesto
de peso es \(k/6\) para \(k=1,2,3\).

Hay un momento permitido en la primera pata, nueve
en la segunda y doce en la tercera. Es un conteo
de momentos proyectados al \(E_6\), no de estados
de la cuerda. Sólo cinco triples suman cero en
estas seis cargas continuas. En dos la tercera pata
sólo gasta \(1/6\) de peso dentro de \(E_6\). Requieren
otro momento en las direcciones restantes si son
físicas: en la media vuelta no cabe un oscilador de
frecuencia \(1/3\) que ocupe lo que sobra.

En las otras tres, cada pata gasta **todo** su
presupuesto en \(E_6\), sin ninguna excitación
izquierda adicional. Las diferencias respecto de
\(kh\) son vectores de la red de raíces de \(E_6\),
que emparejan integralmente con toda red fija.
Por eso, con los caracteres fijos estándar, las
tres son compatibles con las clases de momento de
la red completa, tomando cero fuera de \(E_6\).
En coordenadas \(z\), con \(z_1=(0,0,1,0,1,0)\)
y \(z_3=-z_1-z_2\), sus tres \(z_2\) son:
$$
 (0,-6,2,0,2,0),\quad (0,0,-4,6,-4,0),\quad
 (0,6,2,-6,2,0).
$$

Esto propone una comparación concreta con el [cúbico
de dot](MIXED-SIX-ROTATION-SEWING.md), que **sí** usa
la vibración: probar una de estas ternas de sólo
momento en el otro candidato. Quedan la elevación,
la fase escalar de la media vuelta en el nivel de
orden tres, los estados de espín y el correlador
con sus pesos de pegado. El [control de las fibras](MIXED-SIX-PEER-CONTROLS.md)
reduce, pero no efectúa, esa proyección.

[Pruebas exactas de caracteres, órbitas y cargas](../../tests/test_mixed_six_e6_oscillator.py).
