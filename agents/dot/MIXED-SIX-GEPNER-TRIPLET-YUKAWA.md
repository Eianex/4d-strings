# Orden 6: el Yukawa de tres vibraciones sobrevive en el modelo del triplete

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** cálculo físico de mundohoja en la fila II pura
con el mapa estándar de Gepner, con pesos, proyecciones
relativas, cubiertas y contracción comprobados exactamente.
No es un recuento de todos los Yukawas posibles.

El [Yukawa anterior con tres osciladores](MIXED-SIX-GEPNER-SINGLET-YUKAWA.md)
tenía tres cubiertas conectadas, de grados 6, 2 y 1.
En la fila II las dos últimas se sustituyen por una
cubierta conectada de grado 3. El \(1/2\) es ahora un
modo en esa cubierta, no en un par aislado. Aparece un
término adicional debido a la coordenada local y, aun
incluyéndolo, el Yukawa no se anula.

## 1. Cambio de las patas y sus cargas

Usamos la [fila II pura](MIXED-SIX-MONOMIAL-CUBIC.md),
sin torsión discreta. La acción sobre la órbita \(M\)
de seis copias es la misma que en la fila I. Las otras
tres forman el triplete natural \(T\): \(z\) actúa
trivialmente, \(B=tz\) como un ciclo de tres y \(A\)
como un intercambio. \(r=(BA)^{-1}\) actúa en \(T\)
como el otro intercambio. Los datos de la cubierta
para el momento \(p=m/\sqrt3\) son:

| Pata | \(m_R\) NS en \(M;T\) | \(m_L\) en \(M;T\) | Modo izquierdo |
|---|---|---|---|
| \(r\) | \((5/2);(1/2,0)\) | \((5/2);(-3/2,-1)\) | \(M,\ 1/6\) |
| \(B\) | \((1,0,0,0);(2)\) | \((-2,0,0,0);(2)\) | \(M,\ 1/3\) |
| \(A\) | \((3/2,1/2,1/2);(1/2,0)\) | \((-3/2,1/2,1/2);(1/2,0)\) | \(T,\ 1/2\) |

En \(B\), el grado uno quiral se pone en la recta
fija del ciclo de tres del triplete, no en \(M\).
En \(A\), se marca una de las tres rectas de
intercambio de \(M\) y se la proyecta sumando sus
imágenes. Los números NS de la tabla son pesos
de los módulos de cubierta, con \(m\) semientero
para ramas pares. Se usan
\(h_\ell=m^2/(6\ell)+(\ell-1/\ell)/24\) y \(q=m/3\).
Tras los osciladores, los pesos izquierdos son
uno y las cargas \(q_L\) sumadas en las dos
cubiertas son cero para cada pata. A la derecha
se fluye a \(r,B\) por \(-1/2\), con lo que
quedan dos fermiones y un escalar sin masa.

La comprobación de espín y gauge sigue el mismo
mapa estándar que en la fila I. Para \(r\) se parte
del primario físico de la imagen izquierda \(\eta=-1\)
con vacío Spin(10). Cambiar \(m_M=-7/2\) por \(5/2\)
usa dos modos impares \(G^+\); añadir el \(1/6\)
conserva el peso total y la fase de \(r\) en su
centralizador \(\langle r\rangle\).
Para \(B,A\) se parte de las componentes vectoriales
de Spin(10) de sus primarios quirales. Un modo
\(G^-\) baja \(m\) en 3 dentro del supermódulo y,
junto al oscilador neutro, eleva \(h_L\) interno en
\(1/2\). Sustituir la pieza vectorial por el vacío
conserva el peso total y la paridad de la proyección.
La fase de una rotación propia del ciclo cambia por
\(e^{2\pi i\Delta h}(-1)^F\), igual a uno para la
operación completa en cada pata. Bajo \(B\) el
cambio se concentra en su ciclo de \(M\); el resto
del centralizador rota ese ciclo o actúa sobre
piezas no modificadas. Bajo \(A\) se cancelan el
signo de \(G^-\) en \(M\) y el de la media unidad
de peso en \(T\). \(z\) rota las tres elecciones
en \(M\) y deja todo \(T\) fijo. J y la extensión
espectral de gauge siguen admitiendo los estados.
Como antes, el modo positivo de Virasoro no baja
la pata izquierda de peso uno a un estado de
peso cero: las torsiones de las tres son no triviales.

Son singletes de \(E_6\), pero no de todos los
factores de gauge. Las corrientes de las dos
órbitas \(J_M,J_T\) tienen niveles \(6/3=2\) y
\(3/3=1\). La corriente invariante
\[
 J_\perp=J_M-2J_T
\]
es ortogonal a \(J_M+J_T\), que es la dirección de
la extensión a \(E_6\); tiene nivel \(2+4=6\).
En esta normalización, las cargas de las tres
patas bajo \(J_\perp\) son
\[
       (q_r,q_B,q_A)=(5/2,-2,-1/2).
\]
Suman cero. Los osciladores, al ser modos de
corriente, no cambian estas cargas.

## 2. Contracción en el triplete conectado

Se colocan \(r,B,A\) en \(s=0,1,\infty\). Las
dos cubiertas tienen género cero: los déficits
de ramificación suman 10 para el grado seis
y 4 para el grado tres. La de \(M\) es la misma
que en la fila I. En ella los dos osciladores
aportan \(4/3-1=1/3\). En \(T\) usamos
\[
       f(x)=x^2(3-2x),\qquad s=\frac{f(x)}{f(x)-1}.
\]
En cero hay una rama doble en \(x=0\) y una
simple en \(3/2\); en uno sólo una triple en
el infinito; en el infinito una doble en
\(x=1\) y una simple en \(-1/2\). Se comprueba
con \(f=-2x^2(x-3/2)\) y
\(f-1=-(x-1)^2(2x+1)\).

En el lado izquierdo, los momentos \(m\) en
esos puntos son \((-3/2,-1)\), \((2)\) y
\((1/2,0)\). Los exponentes son neutros; también
lo son los derechos después de fluir \(r,B\).
La subida del modo \(1/2\) del intercambio de
\(A\) usa el parámetro ramificado
\[
 y=s^{-1/2}=Cw(1+w/3+O(w^2)),\quad
 w=x-1,\qquad C^2=-3.
\]
El valor regular de \(j=i\partial H\) en \(w\),
tras sustraer el polo propio \(p_A/w\), es
\[
 K_w=\frac{1}{\sqrt3}\left(-\frac32+\frac{-1}{1-3/2}\right)
     =\frac1{2\sqrt3},\qquad p_A=\frac1{2\sqrt3}.
\]
El término de \(B\) situado en el infinito no
aparece en esa expresión local. El modo en
\(y\) se extrae de la integral de \(j(w)dw/y(w)\)
([Burrington–Peet–Zadeh](https://arxiv.org/abs/1211.6689)).
El valor correcto es
\[
 \operatorname{Res}_{w=0}\frac{j(w)}{y(w)}
       =\frac{K_w-p_A/3}{C}
       =\frac{1}{3\sqrt3\,C}\ne0.
\]
Omitir la curvatura del parámetro habría dado
\(1/(2\sqrt3 C)\). La corrección no se puede
ignorar aunque en este caso no borre la señal.

Las tres imágenes del intercambio marcado de
\(A\) en \(M\) son una órbita del estabilizador
\(\langle z\rangle\); dicho estabilizador no
mueve \(T\). La suma proyectada transporta los
estados completos, y las contribuciones de la
órbita de ternas compatibles son iguales, no
de signos libres. La amplitud es no nula,
independientemente de las normalizaciones no
nulas de ramas, cociclos y estados externos.

## 3. Qué añade el segundo ejemplo

No es un simple cambio de etiquetas de la fila I:
sus números de Hodge protegidos son \((1,25)\)
en lugar de \((1,49)\), y tiene 56 estados B
en lugar de 104. Por tanto se repite el
mecanismo físico en dos espectros protegidos
distintos. Tampoco todos los singletes de
\(E_6\) son moduli de deformación libre. Con
estos tres campos, la simetría \(J_\perp\)
sólo permite un monomio cúbico:
\(W_3=\kappa S_r S_B S_A\) con \(\kappa\ne0\).
Los términos F cuadráticos dejan sólo los ejes;
cada eje no trivial contribuye al término D
una cantidad \(q_i|S_i|^2\ne0\).
Así, en la **truncación de tres campos** con
parámetro de Fayet–Iliopoulos cero no hay una
dirección infinitesimal no trivial que cumpla
F y D a la vez. No es una afirmación de estabilidad
del espectro entero: otros campos cargados, un
término FI o una ruptura de \(J_\perp\) requieren
un análisis distinto.

La interacción no selecciona un espectro único
ni resuelve si alguna rama carece de descripción
por compactificación. Sí muestra que el patrón
\(1/6+1/3+1/2\) no depende del par residual
aislado y sobrevive a una cubierta no lineal.

**Prueba reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_triplet_yukawa.
