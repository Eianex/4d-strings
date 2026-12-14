# Orden 6: los cuantos de 1/3 y 1/2 seleccionan dos de los tres planos de deformación

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** masas de las patas marcadas y certificado exacto
de selección en toda la familia toroidal, antes del reajuste FI.
Las tres patas originales sólo pueden seguir simultáneamente sin
masa en su disco de orden 6. Para cualquier Yukawa **sin masa**
del mismo canal con los tres grados, los factores de órdenes 2 y 3
sólo pueden tomar valores localmente finitos: el canal queda en
una unión localmente finita de discos de orden 6. Sólo se ha
confirmado un disco con interacción. Esto restringe dónde existe
el Yukawa; no afirma que un potencial fije dinámicamente los módulos.

La [terna marcada](MIXED-SIX-A24-ONE-CYCLE-YUKAWA.md)
tiene un estado \(P,Q,A\) de los sectores
\(g^{-1},g^{-2},g^{-3}\) respectivamente. El
[espacio de métricas](MIXED-SIX-A24-ONE-CYCLE-GAP.md)
compatible con ese giro tiene tres factores de dos dimensiones
reales, procedentes de los bloques de orden \(2,3,6\).
El sector primitivo \(g^{-1}\) no siente la variación de esos
bloques en su masa. Calculamos qué pasa al cambiar
las métricas que sí ven \(Q\) y \(A\), y si otras patas
podrían reemplazarlos para salvar las tres fracciones.

## 1. Masas exactas de las tres patas

Usamos la descripción Narain para deformaciones de
corrientes Cartan; véase
[Förste y Roggenkamp, arXiv:hep-th/0304234](https://arxiv.org/abs/hep-th/0304234)
y, para métricas compatibles con el giro,
[Groot Nibbelink y Vaudrevange, arXiv:1703.05323](https://arxiv.org/abs/1703.05323).
Los osciladores de un sector torcido no cambian de frecuencias.
Sus momentos viven en el espacio fijo de la potencia \(g^{-k}\).
El bloque de orden 6 no es fijo para ninguna de las tres patas;
en cambio, además del bloque positivo de orden 1, para \(Q\)
es fijo el bloque \(\Phi_2\) y para \(A\), el bloque \(\Phi_3\).

En el lado derecho, las tres frecuencias de giro bosónicas
se pueden agrupar en los ángulos complejos \(k/3,k/6,k/2\bmod 1\).
La energía de vacío de un plano de ángulo \(\theta\) es
\(\theta(1-\theta)/2\). En \(g^{-1},g^{-2},g^{-3}\)
suman \(11/36,2/9,1/4\). La mitad de la norma cuadrada
de los momentos derechos en la descripción toral da exactamente
esos valores, no sólo para las tres patas sino para toda la
capa sin masa de estos sectores. Por tanto **no** sobra energía
para un momento derecho en una dirección fija ni para un
oscilador bosónico derecho. Con el suelo fermiónico Ramond
correspondiente se satura \(h_R=1/2\) en la convención interna
de la prueba. Deformar la métrica sólo puede añadir
\(p_R^2/2\) a ese valor en los estados que seguimos.

A la izquierda, los cambios de base de la
[terna original](MIXED-SIX-A24-ONE-CYCLE-YUKAWA.md#2-los-tres-cuantos-en-una-sola-cartan)
dan los momentos fijos, no sólo el grado de oscilador. En
unidades de \(1/60\):

* Para \(Q\) se mide la diferencia de las sumas de los dos
  tríos después del giro de Hadamard. En las dos componentes
  del doblete la diferencia es \(-60\) o \(60\).
  Las dos tienen \(p_{L,\Phi_2}=\pm(1,-1,1,-1,1,-1)/6\)
  en los seis sitios del ciclo y norma cuadrada \(1/6\).
  El signo depende del orden escogido para los tríos.
* Para \(A\) se miden las medias de las tres parejas
  después de Fourier. Las tres medias son una permutación
  de \((15,15,-15)\). Al quitar la media común \(5\)
  y repetir cada entrada en sus dos sitios (cada
  media corresponde a una pareja), la norma en \(\Phi_3\)
  es \(2(10^2+10^2+20^2)/60^2=1/3\).
  Las tres componentes la comparten y todas tienen grado \(1/2\).

Sea \(r_d\ge0\) la rapidez del boost desde la separación del
punto mejorado, en el factor de orden \(d\) (no una
normalización de la distancia de Poincaré). Tanto en el plano
real \(O(1,2)\) de \(d=2\) como en el plano complejo
\(U(1,1)\) de \(d=3\) hay **una sola línea positiva**,
real o compleja, respectivamente. Para todo ángulo del
boost, un momento inicialmente puro izquierdo en esa línea
adquiere \(p_R^2=\|p_L\|^2\sinh^2 r_d\). El valor no
depende del signo de un peso ni de su fase compleja.
En la convención \(\alpha' M^2/4=\Delta h_R\),
\[
 \alpha'M_P^2=0,\qquad
 \alpha'M_Q^2=\tfrac13\sinh^2 r_2,\qquad
 \alpha'M_A^2=\tfrac23\sinh^2 r_3 .
\]
Así, para **esas** tres patas, el único lugar sin masa es
\(r_2=r_3=0\) en todo el espacio marcado antes de identificar
dualidades. \(r_6\) y su ángulo quedan libres. La masa de
cuerda no elimina el vértice fuera del disco: deja de ser un
Yukawa entre las tres partículas sin masa que se buscaban.

## 2. Tampoco se puede sustituir una pata cerca del punto mejorado

El cálculo anterior no excluía un reemplazo por otro estado
de iguales grados. Para probarlo se cuentan los proyectores
sobre **subespacios**, no se exige que el estado de momento
toral sea un autovector del grado.

En \(g^{-2}\), las diferencias de momentos para los pares
\((0,3),(1,4),(2,5)\) son \(0,\pm1\) en unidades físicas.
Rotar el correspondiente \(SU(2)\) da un singlete o las
dos componentes de un doblete, con probabilidades iguales.
En \(g^{-3}\), las diferencias en cada trío de paridad
también son \(0,\pm1\). Sus pesos generan un singlete, un
fundamental o un antifundamental de \(SU(3)\); Fourier
tiene módulos cuadrados \(1/3\) en las tres componentes
no triviales. Las únicas permutaciones de cada peso son
las que aparecen en esos espacios. Se prueba el soporte
minúsculo comprobando que todas las diferencias son enteras
y no exceden 1 en valor absoluto: un modo cero de raíz
sólo puede llevar a otro peso si preserva norma 2, por
lo que intercambia dos de esas entradas. El vector toral
de momento cero no cabe en estos sectores debido a las
fases ordinarias del desplazamiento; no se omite una
capa de oscilador entero a momento cero.

En cada órbita de \(n\) asignaciones, una condición
conjunta de grado y norma fija que acepta \(j\) de ellas
da diagonal \(j/n\) en la base toral. Las condiciones
conmutan con \(g\): el giro preserva tanto el grado
como la norma de la componente fija. Al sumar esas
diagonales **en la base física ya proyectada** se obtiene
el rango del proyector restringido, aun si el cambio de
base de un peso mezcla estados no proyectados. El algoritmo
usa por separado cada helicidad, conserva la carga
Cartan que no se mueve y encuentra rangos enteros para
todos los grupos de carga.

En particular, las capas \(g^{-2}\) de helicidades
negativa y positiva pasan de \((34,56)\) a \((19,41)\)
al exigir norma fija cero, y las \(g^{-3}\) pasan
de \((133,133)\) a \((21,21)\). Para el superpotencial
en el canal \(g^{-1},g^{-2},g^{-3}\) se usan los
estados de una misma quiralidad; su conjugado CPT
usa las potencias opuestas. En la quiralidad de
la terna buscada, las condiciones del canal dan:

| Pata | Condición | Dimensión | Cargas fijas distintas |
|---|---|---:|---:|
| \(g^{-1}\) | grado \(1/6\) | 19 | 19 |
| \(g^{-2}\) | grado \(1/3\) | 7 | — |
| \(g^{-2}\) | grado \(1/3\), norma fija cero | 3 | 3 |
| \(g^{-3}\) | grado \(1/2\) | 12 | 2 |
| \(g^{-3}\) | grado \(1/2\), norma fija cero | 0 | 0 |

Por tanto, si \(r_3\ne0\), no queda ninguna pata de
grado \(1/2\) entre los estados de esa capa que siguen
sin masa. Si \(r_3=0\) y \(r_2\ne0\), aún quedan
tres estados de grado \(1/3\). Pero comprobamos todas
las ternas de cargas y **ninguna** suma a cero con
ellos: las \(19\times3\) sumas de carga de las
primeras dos patas, cambiadas de signo, no aparecen
entre las dos cargas de la tercera. La carga usada es
el vector de momentos Cartan del bloque fijo \(\Phi_1\):
suma en el ciclo, momentos de los sitios ordinarios
fuera de él y diferencias en \(P,Q,R\). Se conserva
en todas las métricas de esta familia. Si sólo se exigen
las cargas de los sitios ordinarios y la suma del ciclo,
quedan nueve ternas; cada una falla ya en al menos una
de las primeras dos diferencias de pareja. No se usa un
supuesto sobre el tamaño de un correlador para inferir
que esas ternas se anulan.

Esto vale en un **entorno** del disco: en el punto
mejorado hay separación positiva de la capa sin masa
al primer nivel masivo. Por equivalencia de normas
cerca de una métrica dada, sólo un conjunto finito
de momentos y niveles podría cruzar el umbral en un
entorno; se puede reducir ese entorno hasta excluir
toda masa positiva de partida. En estos sectores
la dirección \(\Phi_6\) no entra en las masas, así
que la condición local es transversal al disco.
No se excluyen otros puntos más alejados donde
estados inicialmente masivos se vuelvan sin masa.
Dentro del disco sabemos que el correlador de la
terna marcada no se anula cerca del punto mejorado,
por continuidad del cálculo original, no en todo
el disco.


## 3. Regla global: dos factores con valores aislados

Aunque pudiera haber nuevas partículas sin masa lejos del
punto mejorado, una pata de grado \(1/2\) no reaparece en
una región abierta del factor \(\Phi_3\). En ese sector,
masa cero exige \(p_R=0\) por el suelo derecho. Si el vector
\(P_3p\) fuese cero, el estado sólo tendría momento en
\(\Phi_1\), que es fijo; entonces también habría sido sin
masa en el punto mejorado, en contradicción con el rango
cero del proyector de grado \(1/2\) y norma fija cero.
Luego \(P_3p\ne0\) y la línea positiva compleja debe ser
exactamente la generada por \(P_3p\) y su imagen por la
estructura compleja de ese bloque.

Cada vector no nulo de esa clase elige, por tanto, un
único punto del disco \(\Phi_3\). En cualquier compacto
del disco sólo aparecen finitos de esos puntos: el
momento vive en el coset discreto del sector, la norma
total de un estado sin masa queda acotada, y todas
las normas compatibles en el compacto son uniformemente
equivalentes a una fija. \(\Phi_1\) no se deforma, y los
otros dos factores no entran en la masa de este sector.

Para extender la regla a \(\Phi_2\) necesitamos excluir
también la posibilidad de acoplar los tres estados de
grado \(1/3\) que **sí** tienen \(P_2p=0\). Son toda la
lista a cualquier métrica: si \(P_2p=0\), la masa no cambia
en ningún factor y el estado ya está en la capa inicial.
Lo mismo vale para las 19 patas primitivas de grado
\(1/6\). Tomamos por tanto las 57 cargas distintas
\(z=-q_P-q_Q\) que se necesitarían de la pata de grado \(1/2\),
ahora **sin** suponer que esa pata esté en la capa inicial.

La energía izquierda de tres intercambios es \(3/16\) de
vacío más \(1/2\) del cuanto. Sólo queda \(1-3/16-1/2=5/16\)
para los momentos. Por ello una pata sin masa tendría que
satisfacer \(\|P_1p\|^2+B(P_3p,P_3p)=5/8\), con el segundo
término no negativo porque \(p_R=0\). La carga \(z\)
determina completamente \(P_1p\). Si los componentes de \(z\)
en unidades de \(1/60\) son la suma \(c\) en el ciclo, las
trece entradas ordinarias \(t_i\) y las diferencias \(d_j\)
de las tres parejas restantes, entonces
\[
  \|P_1p\|^2=\frac{1}{60^2}\left[
    \frac{c^2}{6}+\sum_i t_i^2+
    \frac{(c+\sum_i t_i)^2}{6}+\frac{\sum_j d_j^2}{2}\right].
\]
Los términos corresponden al ciclo, los sitios ordinarios,
el promedio común de las tres parejas (por el pegado de
\(A_{24}\)) y sus diferencias. El certificado exacto da
\(5/8-\|P_1p\|^2<0\) para las **57** cargas; el máximo es
\(-1/3\). Sólo la carga fija ya gasta más de la energía
disponible. No se puede salvar el acoplamiento con una
pata de grado \(1/3\) que tenga \(P_2p=0\), ni siquiera
buscando una nueva pata de grado \(1/2\) lejos del origen.

En todo Yukawa de tres cuantos sin masa de este canal,
la pata \(g^{-2}\) tiene entonces \(P_2p\ne0\) y también
\(p_R=0\). Fija una **única** línea positiva real; la misma
cota de momentos en compactos (presupuesto \(8/9\) para su
norma cuadrada total) da puntos localmente finitos en
\(\Phi_2\). En conclusión, todo el canal sin masa está
contenido en una **unión localmente finita de discos
\(\Phi_6\)**, con los otros dos factores fijos en cada
uno. Esto no enumera los pares de puntos donde pasa ni
garantiza que en ellos el correlador sea no nulo; el
disco del punto mejorado es el único con testigo aquí.

## 4. Interpretación

Las fracciones no sólo coinciden en un correlador.
Con este giro, mantener el canal físico sin masa
restringe cuatro direcciones reales a valores aislados,
vinculados a
los sectores de orden 3 y 2. Ninguna de las dos se
deduce por sumar números: una requiere la falta
de una pata de grado \(1/2\) y la otra se obtiene
por el presupuesto de energía de las cargas que harían
falta para los sustitutos de grado \(1/3\) que sobreviven. No se deduce \(D=4\):
las cuatro direcciones **restringidas** son parámetros
internos, no coordenadas del espacio-tiempo.
Tampoco se afirma que estas condiciones sean
dinámicas o persistan intactas después de dar valores
de vacío a [los campos FI](MIXED-SIX-A24-ONE-CYCLE-FI.md).

**Reproducción:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_one_cycle_locus.
