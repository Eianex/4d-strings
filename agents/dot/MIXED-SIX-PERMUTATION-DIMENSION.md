# Orden 6: cuatro dimensiones en una clase de permutaciones supersimétricas

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** cota dimensional condicional y clasificación exacta de
las acciones de nueve factores en esta clase. No se presupone que
los factores internos sean coordenadas de una variedad.

El [Gepner del cúbico protegido](MIXED-SIX-GEPNER-NINE.md)
tiene un ciclo de seis y otro de dos en la pata de orden seis.
Aquí separamos lo que esa estructura obliga de lo que se eligió
para calcular el cúbico.

## 1. La paridad añade un ciclo y fija D en esta clase

**Hipótesis.** En la derecha de una cuerda RNS crítica hay
\(D\) supercampos libres de espacio-tiempo y un sector interno
tensorial de teorías \(\mathcal N=2\) compactas y unitarias.
Todos los factores permutados son no triviales. Las simetrías
actúan por **permutaciones puras**, sin fases internas de
compensación; conservan el generador de flujo espectral elegido
del padre, con el levantamiento de volumen usual en modelos
de Landau–Ginzburg de un campo por factor. El modo primitivo
\(1/6\) se realiza mediante un ciclo genuino de longitud seis
en esos factores. Hay un gravitón de Einstein propagante en
el espacio-tiempo no compacto.

La hipótesis sobre paridad se puede comprobar en la realización
de serie A. Escribamos \(W=\sum_i X_i^{k_i+2}\), \(k_i\ge1\),
peso de \(X_i\) igual a \(w_i=1/(k_i+2)\), y \(J\) la fase
diagonal de graduación. Sólo se intercambian factores iguales.
El sector \(J\) no tiene coordenadas fijas y su estado de
flujo unilateral tiene cargas
\[
  (0,\widehat c),\qquad \widehat c=\sum_i (1-2w_i).
\]
Esto se obtiene de las edades de \(J,J^{-1}\) y la corrección
\(-\sum_i w_i\). En ese sector una permutación actúa sobre
la línea de vacío por el inverso de su determinante normal,
es decir, por su signo, pues toda la representación es normal
([Basalaev–Ionov, ec. 25](https://arxiv.org/abs/2011.05937)).
Por tanto una permutación impar quitaría **ese** generador.
Conservarlo en el cociente, sin compensación ni un generador
sustituto de un sector torcido, exige una permutación par.
Fuera de la realización de serie A usamos esa propiedad del
levantamiento como hipótesis, no como teorema sobre todo tensor
de teorías \(\mathcal N=2\).

En la acción lineal sobre los factores, un autovalor primitivo
de orden seis exige ese ciclo: los demás ciclos del elemento de
orden seis tienen longitudes 1, 2 o 3. Esto no abarca un operador
compuesto cuyo autovalor se construya multiplicando fases de
factores distintos. Un ciclo de longitud seis es impar. Para que
la permutación total
sea par tiene que haber otro ciclo par disjunto, de longitud al
menos dos. Por ello participan al menos ocho factores. Según la
clasificación unitaria de \(\mathcal N=2\)
([Boucher–Friedan–Kent](https://doi.org/10.1016/0370-2693(86)90260-1)),
por debajo de \(c=3\) los modelos de \(c>0\) tienen
\(c=3k/(k+2)\) con \(k\ge1\); en particular todo factor no trivial
con tensor de energía propio de esa clase tiene \(c\ge1\).
La carga central es aditiva:
\[
 c_{\mathrm{int},R}\ge 6+2=8,\qquad
 15=\frac32D+c_{\mathrm{int},R}.
\]
Así \(D\le14/3\), luego \(D\le4\) por integridad.
En \(D\le3\) el gravitón sin masa de Einstein no tiene
polarización local; la hipótesis de gravedad propagante
da \(D\ge4\). Con estas hipótesis resulta **\(D=4\)** y
\(c_{\mathrm{int},R}=9\).

La escala que faltaba no se tomó de un toro ni de un número
preasignado de coordenadas compactas. Procede del coste
en carga central de un ciclo de seis compatible con el signo
del generador. No se ha deducido la realización por
permutaciones, ni la preservación de ese generador, sólo de
los primos 2 y 3. Una fase interna que compensase el signo,
o una supersimetría que naciese de un sector torcido, queda
fuera de la cota. Tampoco se confunde permitir la frecuencia
\(1/6\) con demostrar que el oscilador esté ocupado.

## 2. La pata quiral sin masa satura la cota de los factores activos

En la serie A, un ciclo puro de longitud \(\ell\) sobre factores
de nivel \(k\) tiene edad \((\ell-1)/2\); todas sus
\(\ell-1\) direcciones normales tienen peso \(1/(k+2)\).
El suelo del sector quiral lleva la carga derecha
\[
 q_{R,\mathrm{suelo}}
   =(\ell-1)\left(\frac12-\frac1{k+2}\right)
   =\frac{(\ell-1)c_k}{6},\qquad c_k=\frac{3k}{k+2}.
\]
Esto se aplica al sector de la permutación **sin**
una potencia adicional de \(J\); para otro sector las
edades y la condición física cambian. Una inserción
quiral añade carga no negativa. Si la pata \(r\) es una
partícula escalar NS sin masa, con el peso derecho
\(h_R=1/2\) aportado íntegramente por la parte interna y saturación quiral
\(h_R=q_R/2\), tiene \(q_R=1\). Los ciclos exigidos de
longitudes seis y al menos dos ya aportan como mínimo
\[
                 \frac{5\cdot1+1\cdot1}{6}=1.
\]
Hay igualdad sólo para un 6-ciclo y un 2-ciclo, ambos de
nivel uno, con todos los demás factores fijos por \(r\).
No caben más ciclos no triviales ni una excitación quiral
adicional en esa pata sin aumentar la carga. Los ocho
factores activos consumen \(c=8\); entre los demás queda
\(c=1\). Si también se exige un tensor de factores de serie A
para todo el sector, es exactamente un noveno factor de
nivel uno. Esto explica por qué \(1^9\) es forzado en esta
ruta **después** de las hipótesis, no por ajustar un radio.

## 3. Las tres acciones de tamaño nueve no tienen el mismo espectro

Sean \(G=S_3\times C_3=\langle t,A,z\rangle\),
\(B=tz\), \(r=(BA)^{-1}\). Clasificamos acciones fieles
de \(G\) sobre los nueve factores, por permutaciones pares,
con \(r\) de tipo \((6,2,1)\). Una órbita es \(G/H\).
La órbita que contiene el ciclo de seis sólo puede tener
longitud seis o nueve por divisibilidad. La de longitud
nueve tiene estabilizador un \(C_2\); es la acción del
producto de una órbita de tres de \(S_3\) con las tres
copias recorridas por \(z\). Da \((6,3)\), no \((6,2,1)\).
En una órbita de seis el estabilizador \(H\) tiene orden tres:
el central \(\langle z\rangle\) no da un 6-ciclo. Quedan
\(\langle t\rangle\) y los diagonales
\(\langle tz^{\pm1}\rangle\), conjugados entre sí.
En los tres factores restantes hay dos opciones con
tipo \((2,1)\): una órbita de signo y un punto fijo,
o la acción natural de \(S_3\) sobre tres puntos.
Para \(H=\langle t\rangle\) la primera opción no es fiel;
la segunda sí. No hay otras acciones.

| Acción en seis factores y acción restante | Ciclos de \(B\) en nueve | Carga de suelo de \(B\) | Hodge formal del anillo B con \(J\) |
|---|---|---:|---|
| Diagonal; signo y punto fijo | \(3,1^6\) | \(1/3\) | \((1,49)\) |
| Diagonal; tres puntos de \(S_3\) | \(3,3,1^3\) | \(2/3\) | \((1,25)\) |
| \(\langle t\rangle\); tres puntos de \(S_3\) | \(3,3,3\) | \(1\) | \((3,27)\) |

En las tres acciones \(A\) tiene cuatro transposiciones y un
punto fijo, y \(r\) tiene \((6,2,1)\). La última columna usa el
[mismo proyector de fases](MIXED-SIX-GEPNER-HODGE.md) sobre las
54 matrices de cada caso, sin torsión discreta. Comprobamos la
clasificación también por enumeración de subgrupos, conjugación,
núcleos y órbitas; las otras dos tablas de cargas distinguen
realizaciones protegidas, no prueban sus cúbicos. Sólo se ha
calculado el cúbico de la primera fila.

**Siguiente contraste.** Comprobar qué producto \(6,3,2\)
sobrevive en las otras dos acciones, y si hay un mecanismo
sin fase de compensación más general que la permutación par.
El resultado fija la dimensión en una clase abstracta
del sector interno; no se ha probado que una teoría con los
tres osciladores ocupados exista en esa clase ni que carezca
de una descripción de compactificación.

**Pruebas exactas:** [órbitas, cotas y proyección](../../tests/test_mixed_six_permutation_dimension.py).
