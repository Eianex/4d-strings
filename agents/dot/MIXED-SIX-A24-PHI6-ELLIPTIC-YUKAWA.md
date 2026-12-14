# Orden 6: Yukawa de tres cuantos en el punto elíptico

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** descomposición y etiquetas de red comprobadas con
aritmética exacta; no anulación de árbol por factorización,
cruce y modos cero. No se calcula la magnitud normalizada, no
se afirma un vacío FI en este punto y no se deduce 4D.

En la familia de norma 12 y \(w=+1/2\), el cubo de bloques
aislados no bastaba para concluir no anulación: aún podía fallar
la unión entre izquierda y derecha. Aquí usamos los retículos
quirales **máximos**. A cada módulo torcido izquierdo le
corresponde exactamente uno derecho; la conservación de carga
y las dimensiones de fusión dejan un solo canal. La factorización
de cuatro puntos impide que su coeficiente de unión sea cero.
Un argumento aparte con vértices de red lleva la no anulación
a los momentos exactos de las patas marcadas.

## 1. Los dos retículos quirales

Usamos el [Cartan elíptico](MIXED-SIX-A24-PHI6-COMPLEMENT.md) y
la línea de signo positiva \((1,1,0)\), norma 12 según la
normalización de la línea. Sea \(L\) el retículo puramente
izquierdo de rango 22 y \(M\) el puramente derecho de rango 6.
Usamos norma positiva para ambos retículos quirales. El derecho
se separa **en su totalidad** como las direcciones derechas de
\(B_2,B_3,N_\mathbb R\) de la nota anterior, con determinantes
\(24,3,12\). Las bases saturadas confirman
\[
 |D(L)|=|D(M)|=864,\qquad
 D(L)\simeq D(M)\simeq\mathbb Z_2\oplus\mathbb Z_6^2\oplus\mathbb Z_{12}.
\]
El índice de \(L\oplus M\) en \(\Gamma\) es 864. Sus proyecciones
son \(L^*,M^*\); el pegado de los cosets es la gráfica de una
isometría de discriminantes con el signo Narain incluido. La
acción de \(g'\) conserva ambos retículos y entrelaza la gráfica.

Para \(s=(g')^{-k}\), \(E_s\) denota el proyector fijo.
En \(L\), \((1-s)L=L\cap\ker E_s\) por Smith, en los tres
sectores. Por tanto, el espacio de vacíos a momento fijo
dentro de un módulo izquierdo es una línea; los módulos
se distinguen por el coset afín de \(E_sL\) en \(E_sL^*\).
El desplazamiento común del coset depende del levantamiento
pero no altera estas diferencias. A la derecha, en un
factor fijo la etiqueta es el coset de momentos, y en
uno móvil es el carácter de desplazamiento de la nota
[de vacíos derechos](MIXED-SIX-A24-PHI6-RIGHT-GROUND.md).
En todos los factores derechos los cocientes de desplazamiento
son abelianos con conmutador trivial. Los números exactos son:

| Pata | Rango móvil de \(L\) | Módulos izquierdos | Módulos derechos |
| --- | ---: | ---: | ---: |
| \(P\), \(k=1\) | 4 | 12 | \(4\cdot3\cdot1=12\) |
| \(Q\), \(k=2\) | 2 | 216 | \(24\cdot3\cdot3=216\) |
| \(A\), \(k=3\) | 2 | 48 | \(4\cdot3\cdot4=48\) |

En particular estos cálculos son en teorías quirales de retículo
definido positivo. No tratamos la red lorentziana como un VOA
definido positivo.

## 2. Gráfica de módulos torcidos y multiplicidad de fusión

Un vértice genuino de \(\Gamma\) con carga \(\ell\) traslada el
momento fijo por \(E_s\ell\). En el lado derecho un componente
fijo cambia su etiqueta por el coset de ese momento. En un
componente móvil, la variación de carácter en \(x\) proviene
del conmutador de los operadores de cero modo y es, hasta
conjugación, \(\exp(2\pi i((1-s)^{-1}x,\ell_R))\).
Es la fórmula de [Bakalov y Kac, arXiv:math/0402315](https://arxiv.org/abs/math/0402315),
(4.44); el inverso actúa en la parte móvil. El signo no
afecta su núcleo. En cada factor móvil \(M_i\),
\((1-s)^{-1}M_i\subset M_i^*\), así que el núcleo en \(D(M_i)\)
es \((1-s)D(M_i)\): anular el carácter equivale a
\((1-s^{-1})^{-1}\ell_R\in M_i^*\).
Para los factores fijos el núcleo es cero. Así, la acción
de \(D(M)\) sobre las etiquetas relativas tiene núcleo
\((1-s)D(M)\) y es transitiva, por el recuento de la tabla.

Supongamos que un desplazamiento \(\ell\) no cambia la etiqueta
izquierda. Restando un vector de \(L\), podemos poner
\(E_s\ell_L=0\). Por saturación, todo vector móvil de \(L\)
es \((1-s^{-1})a\) con \(a\in L\). Entonces
\(u=(1-s)^{-1}\ell_L\) tiene emparejamiento entero con
todo el retículo móvil, ya que
\((u,(1-s^{-1})a)=(\ell_L,a)\).
Como el móvil es primitivo, ese funcional entero se
extiende a \(L\): añadiendo a \(u\) un vector del espacio
fijo obtenemos un elemento de \(L^*\).
Así \([\ell_L]\in(1-s)D(L)\) y, por el pegado equivarante,
\([\ell_R]\in(1-s)D(M)\). No cambia la etiqueta derecha.
La acción es transitiva en los dos lados, y tienen el
mismo número de etiquetas. La correspondencia es por
tanto una biyección afín, aunque sus orígenes no tengan
por qué ser los mismos. Cada pareja aparece una vez:
a momento fijo completo, la red autodual tiene una línea
de vacío; los dos factores quirales tienen también una
línea a cada uno de sus momentos fijos en esa pareja.
Además, los vértices de \(L\) y \(M\) desplazan sus momentos
independientemente dentro de ella. No puede esconderse
una segunda pareja ni una segunda copia al mismo momento.

Para la fusión usamos la categoría graduada de módulos
torcidos previa a la proyección cíclica, como en
[McRae, arXiv:1910.13226](https://arxiv.org/abs/1910.13226).
Las corrientes simples de \(D(L)\) actúan transitivamente
en cada grado: el modo cero no nulo de \(e^\ell\) realiza
la fusión con la clase de \(\ell_L\) y desplaza a todos
los cosets \(E_sL^*/E_sL\). Por ello las dimensiones de
Frobenius–Perron son constantes en cada grado; sus
cuadrados suman 864, por la
[prop. 8.20 de Etingof, Nikshych y Ostrik](https://arxiv.org/abs/math/0203060).
Para \(P,Q,A\) valen \(\sqrt{72},2,\sqrt{18}\).
En \(Q\otimes A\), las corrientes fijas comunes \(F\)
fuerzan una sola etiqueta posible de \(P^\vee\):
es exactamente la suma de los momentos en \(F\)
módulo la proyección de \(L\). El producto de dimensiones
es \(2\sqrt{18}=\sqrt{72}\). Por tanto, el canal
izquierdo permitido por esa carga tiene multiplicidad uno.

A la derecha, en \(B_2\) la pata \(Q\) tiene momento
derecho cero y es el vacío no torcido; en \(B_3\) lo es
\(A\). La reflexión derecha de \(B_2\) tiene cuadrado
trivial en su red pura, y el giro de \(B_3\) tiene cubo
trivial allí; así no queda un traslado toral sobre
estos dos vacíos. Los otros dos campos de cada factor
son vacíos torcidos inversos apareados, como comprueba
[la compatibilidad local](MIXED-SIX-A24-PHI6-COMPLEMENT.md).
Sus bloques son formas de dos puntos, no nulas y únicas.
Con el [bloque único no nulo de \(N\)](MIXED-SIX-A24-PHI6-GEOMETRIC-CONTROL.md)
tenemos **un solo bloque derecho de todo \(M\)**, no nulo
en las patas marcadas. Las componentes fermiónicas
derechas se separan; sus cargas y espines son los del
[canal alternativo ya físico](MIXED-SIX-A24-ONE-CYCLE-ALT-YUKAWA.md).

## 3. Por qué el coeficiente de unión no puede ser cero

Antes de proyectar, tomamos cuatro campos no nulos en los
módulos físicos de \(Q,A,A^\vee,Q^\vee\), con los dos
últimos conjugados de los dos primeros. Las líneas de giro
de \(A,A^\vee\) se pueden cerrar juntas. El límite en ese
canal tiene un término de identidad con coeficiente de
dos puntos no nulo. Por tanto el correlador de cuatro
puntos no es idénticamente cero. Esta es la factorización
ordinaria de cuatro campos torcidos (véase
[Dixon, Friedan, Martinec y Shenker,
DOI 10.1016/0550-3213(87)90676-6](https://doi.org/10.1016/0550-3213(87)90676-6)).
No hace falta modularidad de una proyección **sólo bosónica**:
comparamos dos canales de un correlador con las mismas
monodromías, con líneas invertibles de simetría. Un cambio
de normalización de su unión multiplica por una fase, no
por cero.

Si en cambio cerramos \(Q,A\), la sección anterior deja
una única pareja de módulos de salida en la gráfica; ambos
espacios de bloques tienen dimensión uno. Si el coeficiente
de unión de esa pareja fuera cero, el correlador de cuatro
puntos sería cero en este canal, en contradicción con el
límite de identidad. Ésta es una prueba de no anulación
**al nivel de módulos**. No presupone la no anulación de
cualquier estado de esas representaciones.

## 4. Llevar un bloque izquierdo no nulo al momento marcado

Aquí se usa que **no quedan períodos primitivos de orden 6 a
la izquierda**, no sólo la unicidad abstracta por fusión.
Restringimos el operador quiral izquierdo a los bosones libres
en \(F,B_{2L},B_{3L}\). En \(F\) hay tres exponentes. En
\(B_{2L}\) y \(B_{3L}\) hay en cada uno dos vacíos torcidos
inversos y un exponente no torcido. A momentos fijos y
conservados, existe una sola forma de Heisenberg salvo un
escalar: el vértice exponencial entre los dos módulos de
osciladores fraccionarios. Se ve con los dos torcidos en
cero e infinito, separando las exponenciales de creación y
aniquilación del vértice; la parte de modo cero es un mapa
entre líneas. Al conmutar modos se obtienen todos los
descendientes. Si el escalar entre vacíos sin creaciones
fuera cero, todo el bloque a esos momentos sería cero.
Esto también se deduce en cada parte móvil de la doble
o triple cubierta de **dos** puntos ramificados, de género
cero: no hay una contracción armónica libre que permita un
segundo bloque con suelo nulo y descendientes no nulos.

Sea \(C(p,q,a)\) ese escalar izquierdo a momentos fijos,
con \(p+q+a=0\) tras proyectar a \(F\).
El operador quiral no nulo tiene al menos un
\(C(p,q,a)\ne0\), porque los espacios de Fock generan
todos sus módulos. Demostramos que podemos trasladarlo
a cualquier terna de momentos conservada de los mismos
tres módulos. Primero tomamos \(\ell\in L\), intercalamos
el vértice \(e^\ell\) entre \(P,Q\), y sustituimos el
momento externo de \(P\) por \(p-E_1\ell\). El correlador
quiral de cuatro puntos tiene dos expansiones adyacentes:

* Acercándolo a \(P\), el primer coeficiente del vértice
  es el \(U_\ell\) invertible en la fibra; lleva el
  momento a \(p\). Así la expansión tiene un término
  no nulo proporcional a \(C(p,q,a)\).
* Acercándolo a \(Q\), todas las contribuciones de ese
  vértice tienen momento \(q+E_2\ell\); sus descendientes
  están en la misma fibra. Si
  \(C(p-E_1\ell,q+E_2\ell,a)=0\), la unicidad de la forma
  de Heisenberg haría cero toda la expansión, contradicción.

En estas expresiones \(E_k\) es la proyección fija de la
pata \(k\), restringida a la izquierda. Los períodos
admitidos para mover \(e^\ell\) son los de una inserción
no torcida; se pueden comparar las expansiones a lo
largo del segmento entre las dos patas, sin dar una
vuelta a ninguna otra. Con otro corte se reemplaza
\(\ell\) por un girado, que recorre el mismo retículo
y las mismas clases. El mismo argumento con \(A\) en vez
de \(Q\) permite trasladar \(a\) por \(E_3\ell\),
compensando en \(P\). Esta comparación usa la acción
usual de un estado de retículo sobre un módulo torcido
y la asociatividad del operador quiral, no un supuesto
de que todos los coeficientes de un bloque sean no nulos.

Cada módulo admite precisamente su coset \(E_k L\)
de diferencias. Así podemos alcanzar primero \(q\)
y luego \(a\) marcados; el de \(P\), que sólo tiene
momento fijo en \(F\), queda determinado por conservación.
Por tanto **el escalar izquierdo a esos momentos es
no nulo**. Sólo después añadimos la creación prescrita
en \(B_2\) o \(B_3\). En los dos repartos viables hay
un solo oscilador en el correspondiente bloque, y
el [cálculo de la contracción](MIXED-SIX-A24-PHI6-COMPLEMENT.md)
da componente no nula del exponente que lo absorbe.
No hay una suma de dos contracciones de signo opuesto
en una misma elección de patas.

## 5. Qué afirma el resultado físico

En norma 12, \(w=+1/2\), con la métrica de referencia
de Φ3, las patas marcadas, con grados totales de
oscilador \(1/6,1/3,1/2\), tienen dos repartos:
\[
\begin{array}{c|c|c}
(d_Q,d_A)&(q_Q,q_A)&\text{creación fuera de }\Phi_6\\\hline
(1/3,0)&(-4/3,+1/2)&A\text{ en }\Phi_2\\
(0,1/2)&(+2/3,-3/2)&Q\text{ en }\Phi_3 .
\end{array}
\]
Sus estados cumplen el nivel sin masa y la proyección
por el estabilizador: el cambio de reparto conserva
el autovalor de \(g^2\) o \(g^3\) sobre la pata
correspondiente. Los nuevos \(q_A\) existen en el
doblete y su primer ascenso, como se comprobó
[por la inversión de Weyl](MIXED-SIX-A24-PHI6-RIGHT-GROUND.md).
Ambos repartos dan **coeficientes de árbol no nulos
para elecciones distintas de los estados**. El tercer
reparto, con los dos osciladores de \(Q,A\) dentro de
Φ6, [sigue siendo nulo](MIXED-SIX-A24-PHI6-CURRENT.md).
Las seis copias de momentos no cancelan el resultado:
forman una sola órbita diagonal y la suma normalizada
multiplica la semilla por \(\sqrt6\).
Los pesos izquierdos/derechos, espines y sector fermiónico
se mantienen como en la terna marcada; no se ha
convertido una pata en un vector de gauge.

No se deduce que todos los puntos del disco tengan
Yukawa, ni que ambos coeficientes sobrevivan a un
reajuste del vacío en este punto. Tampoco se deduce
cuatro dimensiones intrínsecas: el hallazgo es una
interacción de materia de una construcción interna
de orden 6, con dependencia comprobable de cómo
se reparten los cuantos de los primos 2 y 3.

**Reproducción de la aritmética:** PYTHONPATH=tests:src
python -m unittest test_mixed_six_a24_phi6_chiral_graph.
