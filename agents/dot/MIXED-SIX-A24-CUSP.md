# Orden 6: dos cúspides de seis radios en el candidato \(A_{24}\)

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** isometría, plano isotrópico saturado y red de calibre
residual en dos cúspides calculados exactamente; álgebra genérica del camino
determinada con el levantamiento heredado. Se transporta la capa primitiva;
se distingue su quiralidad por una carga conservada; no se calcula el vacío supersimétrico,
ni se ha probado la existencia de un Yukawa físico marcado
en este modelo.

El [desplazamiento \(A_{24}\)](MIXED-SIX-A24-COLOUR-SHELL.md)
tiene estados quirales con pesos de varios grupos \(SU(3)\)
en el [punto mejorado](MIXED-SIX-A24-PROJECTED-INDEX.md).
En su descripción original el generador sólo cambia fases
a la izquierda y gira las seis direcciones a la derecha.
Esa descripción no tiene un rumbo invariante hacia seis
radios grandes. Mostramos que esto **no** es una obstrucción
intrínseca: el mismo operador, expresado en otras corrientes
de Cartan del punto mejorado, sí permite agrandar seis
direcciones. Los grupos \(SU(3)\) mejorados no se conservan
en el camino explícito que encontramos.

## 1. Un desplazamiento con dos descripciones

En la red \(L\subset N(A_{24})\) de firma positiva, las raíces
de longitud cuadrada dos son las diferencias de sitios
entre las 19 coordenadas fuera de \(P,Q,R\), más la diferencia
interna de cada par. Las primeras generan \(A_{18}\);
las últimas, \(A_1^3\). En efecto, una raíz de \(N(A_{24})\)
es una diferencia entre dos coordenadas y la igualdad de las
tres sumas por pares impide cualquier otra diferencia en \(L\).
El sistema de corrientes contiene así \(SU(19)\) y tres \(SU(2)\)
a nivel uno. Sus simetrías internas actúan en toda la teoría
de red, no sólo en el álgebra de peso uno.

En dos bloques de seis dentro de los 19 sitios, las fases del
operador izquierdo \(V=b/6\) tienen los seis exponentes
\(0,1,2,-3,-2,-1\). Una base de Fourier en cada bloque
convierte la matriz diagonal en un ciclo de seis, con
la misma orientación en ambos. Se puede ajustar la
fase global del cambio de base para que el conjugante
esté en \(SU(19)\), sin modificar su conjugación.
En \(P,Q\), la razón de las dos fases es \(-1\); una
rotación de cada \(SU(2)\) convierte la parte lineal
sobre el Cartan en un intercambio. No se cambia el
par \(R\) ni los siete sitios restantes. Los factores
centrales y el levantamiento en los sectores de red
son los que trae la conjugación de la simetría original;
**no** se sustituye el operador por el levantamiento
estándar de una permutación inventada. Dos levantamientos
de la misma acción lineal sobre la red pueden diferir
por un carácter. La conjugación en el álgebra mejorada
fija ese carácter aunque no lo despleguemos en cada sector.

Ahora la parte lineal izquierda \(U\) es dos ciclos
de seis y dos intercambios, y preserva \(L\).
Son productos de reflexiones en raíces de \(L\), que
actúan trivialmente sobre su discriminante. El
giro derecho \(\theta\) conserva el pegado por
la misma razón. En la descripción original, \(U=1\)
y \(\theta\) no tiene vector fijo; al promediar
cualquier subespacio nulo invariante, su proyección
izquierda habría de ser un vector nulo puramente
izquierdo, luego cero. Quedaría un vector puramente
derecho y también nulo, forzosamente cero. La
posibilidad de usar otra Cartan cambia esa conclusión.

## 2. La gráfica nula y el camino exacto de módulos

Escribimos un vector derecho como \((x,y,z)\) con
\(x\in A_2\otimes\mathbb Q\) en tres coordenadas
de suma cero, \(y\in\mathbb Q^3\) y \(z\in\mathbb Q\)
en el bloque \(D_4\). Elegimos el Coxeter de \(A_2\)
como ciclo a la derecha de tres coordenadas. El giro
del otro bloque manda
\((y_1,y_2,y_3,z)\mapsto(-y_3,y_1,y_2,-z)\).
En cada uno de los dos ciclos izquierdos de seis
ponemos el mismo vector
\[
             \frac12\big[(x,x)+(y,-y)\big].
\]
En cada par \(P,Q\) ponemos \((z,-z)/2\);
los demás sitios, incluido \(R\), reciben cero.
Esto define \(f(x,y,z)\) en \(L\otimes\mathbb Q\).
Todos los bloques suman cero y sus sumas por
pares son cero. El ciclo izquierdo lleva \((x,x)\)
al ciclo de \(x\) repetido y \((y,-y)\) al ciclo
firmado de \(y\). Los intercambios llevan \(z\) a
\(-z\). Las dos partes de los bloques de seis son
ortogonales y la repetición compensa el \(1/2\):
\(f\) preserva la norma y \(Uf=f\theta\).

La gráfica racional \(I_\mathbb Q=\{(f(r),r)\}\)
es totalmente isotrópica en firma \((22,6)\).
Su intersección \(I\) con la red pegada \(\Gamma\)
es primitiva y tiene rango seis. En el punto
mejorado se toma el boost simultáneo en las seis
parejas \((f(e_i),e_i)\), con el signo que contrae
esa gráfica. Conmuta con \((U,\theta)\), por lo
que los operadores bilineales de corrientes que
lo generan se conservan bajo el **operador**
original conjugado: los caracteres de red actúan
trivialmente en las corrientes de Cartan. La
deformación abeliana es exacta; se deja fijo el
levantamiento sobre la red de estados, y sólo se
mueve la descomposición positiva/negativa de
esa misma red. Véase
[Groot Nibbelink y Vaudrevange](https://arxiv.org/abs/1703.05323)
para las deformaciones Narain invariantes.

Al crecer el boost, toda la red de rango seis
\(I\) se contrae en energía como una red de
momentos de seis radios grandes del **padre**.
Los generadores no tienen que sobrevivir uno
por uno al proyector para que exista la cúspide
de módulos del orbifold: para órbitas de longitud
seis, el operador de orden seis admite una
combinación invariante en cada órbita. Las
direcciones con estabilizador propio pueden
recibir fases. No se identifican aquí un cociente
geométrico con todos sus desplazamientos,
las torres de materia torcida ni la fase
heredada en una base geométrica de calibre.

## 3. Calibre de la cúspide y calibre en un radio genérico

Para identificar la cúspide, construimos el pegado
integral. Con \(F_1=P-Q,F_2=Q-R\) escritos como
indicadores de pares, tres clases de \(F^*/F\)
son \((2F_1+F_2)/3,F_1/2,F_2/2\). Se emparejan
con las clases derechas
\[
 (2,-1,-1)/3\ \text{en }A_2^*,\qquad
 (1,0,0,0),\quad (1,1,1,1)/2\ \text{en }D_4^* .
\]
Sus normas y productos dan el pegado par: los
productos de las dos clases binarias suman cero
módulo uno con sus compañeros, y las clases de
orden tres y dos son ortogonales módulo uno.
Para cada clase de \(F\) se toma una preimagen
entera en \(N(A_{24})\) con esa proyección, y se
resta la componente en \(F\) antes de pegar el lado
derecho. El código construye así \(\Gamma\) y
verifica su determinante unitario.

En \(I^\perp\) se tiene \(r=f^{\mathsf T}p\)
en el subespacio derecho; el mapa
\((p,r)\mapsto p-f(r)\) elimina exactamente
\(I\). Una base entera del cociente de rango
dieciséis se obtiene por formas normales. Su Gram
es par y unimodular. Enumeramos los vectores de
norma dos mediante descomposición \(LDL^{\mathsf T}\)
con cotas racionales, sin corte de punto flotante;
son 480 y su grafo de productos escalares no cero
es conexo. Por tanto
\[
                           I^\perp/I \simeq D_{16}^{+},
\]
para la gráfica \(f\). Pero el mapa \(f_-\) que sustituye
sólo \(x\) por \(-x\) también es una isometría equivariante
en **la misma** \(\Gamma\). En ese caso el cociente
tiene 480 raíces en dos componentes de 240 y es
\(E_8\oplus E_8\). Equivalentemente, cambiar ese
signo en la gráfica transporta el cálculo al
pegado con la clase de orden tres invertida.
Las seis elecciones de ordenación de las clases
binarias dejan inalterada esta pareja de resultados;
se comprueban por separado en código. Son dos tipos
de extremo para la **misma** teoría en el punto
mejorado, no dos supuestos sobre qué otra red elegir.
Clasifican las redes de calibre de las cúspides del
padre, no el grupo físico del orbifold en ellas.

Las dos gráficas usan el mismo subespacio izquierdo
\(f(\mathbb Q^6)\) y por ello dejan las mismas raíces
puras a radio genérico. A un valor genérico del boost, una raíz puramente
izquierda debe venir de \(r=0\) y ser ortogonal
a \(f\); un vector con \(r\ne0\) sólo puede ser
puramente izquierdo en un radio aislado, si lo
es. De las raíces originales quedan 56:
\(A_6\) en los siete sitios fuera de los ciclos,
seis \(A_1\) entre posiciones correspondientes
de los dos ciclos, y \(A_1\) en \(R\).
Al proyectar, los seis \(A_1\) se permutan
cíclicamente y dan su diagonal \(SU(2)\) de
nivel seis. La conjugación usa el mismo ciclo
y fases en los dos bloques; cualquier fase
de ida y vuelta de la órbita también debe ser
uno por el orden seis del operador. En los siete
sitios quedan dos fases iguales, las de los
dos ceros, y el resto distintas: sobrevive otro
\(SU(2)\) de nivel uno. El par \(R\) no conserva
sus raíces de fase \(-1\). Las corrientes de
Cartan fijas son diez; restadas las dos de los
\(SU(2)\), quedan ocho abelianas. En la
inserción de calibre usada en este modelo el
resultado genérico es
\[
                          SU(2)_6\times SU(2)_1\times U(1)^8
\]
a nivel de álgebras. No se identifica como el
grupo observado. En particular, el color
\(SU(3)\) del punto especial no se conserva
en **este rumbo**. La pregunta siguiente es si
existe otro plano invariante que sí lo conserve,
o qué queda de la quiralidad física en éste.
Nada de lo anterior deduce \(D=4\) de los primos.

## 4. La capa primitiva no recibe energía de momento al hacer el boost

Hay una afirmación de espectro que sí se puede seguir sin
reclasificar todas las cargas. En el sector de un giro
primitivo \(g^{\pm1}\), el giro derecho \(\theta^{\pm1}\) no
tiene direcciones fijas. Tampoco \(U^{\pm1}\) las tiene sobre
\(f(\mathbb Q^6)\). Por tanto el boost actúa sólo en
direcciones torcidas de esas patas: no cambia los pesos
de los osciladores ni la métrica de los momentos del
retículo fijo, que está fuera del bloque del boost.
En la descripción estándar de Narain, el cambio tampoco
toca las fases de red (incluida la traslación), ni la acción
espinorial derecha. Los niveles y la representación del
proyector en los dos sectores primitivos se transportan.

Así, las **64** patas de la helicidad calculada en el
[índice original de \(g^{-1}\)](MIXED-SIX-A24-PROJECTED-INDEX.md)
no adquieren masa por el solo cambio de radios. Esto
no dice que sigan organizadas en los mismos tripletes:
los grupos de calibre que las clasificaban han cambiado.
Además hay un control **neto** para ese conjunto antes de FI.
Numeramos como el código desde cero: los sitios 12 y 15
quedan fuera de los dos ciclos y de los pares. La corriente
del vector \(e_{15}-e_{12}\) es fija y ortogonal al boost.
Es una carga que existe tanto en la Cartan original como
en la nueva. En todo el sector \(g^k\) el momento izquierdo
está en \(L^*+kV\); las dos coordenadas fuera de pares
tienen el mismo residuo de Niemeier \(j/5\). Entonces
\[
  p_{15}-p_{12} \equiv k(b_{15}-b_{12})/6 = k/6 \pmod 1.
\]
El cambio de Cartan interno y el boost conservan esta
corriente, así que las seis clases de sector siguen
separadas por esa carga. En particular \(g^{-1}\)
no puede recibir un compañero de helicidad opuesta y
la **misma** carga de otro sector, incluido su conjugado
CPT. Dentro de \(g^{-1}\) los 64 estados sin masa siguen
teniendo la única helicidad original. Dan por tanto 64
contribuciones no emparejadas en ese sector del espectro
con las cargas del punto orbifold, pre-FI.

Esto no da el índice completo de todos los sectores
ni dice que la dirección abeliana usada permanezca
sin romper tras cancelar el término de Fayet–Iliopoulos.
La dirección de control tiene traza no nula en el
punto mejorado, por lo que conservarla en un vacío
físico no se sigue de conservar sus corrientes de
mundohoja. Las potencias segunda y tercera tienen
direcciones fijas dentro de la parte deformada.
Falta revisar sus momentos y las posibles ramas de
vacío, así como un Yukawa físico marcado.

**Comprobación reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_cusp.
