# Al menos un intercambio sobrevive con las tres vibraciones ligeras

> **Revisión:** El contraste de sabores calculado aquí se conserva. La contracción de la creación izquierda de A deja un cociente físico de módulos de 1/3, no uno. En una pareja aislada, por desigualdad triangular cada uno de los dos sabores da un residuo no nulo. [Detalle](MIXED-SIX-A24-PHI6-ELLIPTIC-MARKED-SIGN.md).

**14 de diciembre de 2026 UTC. Estado:** argumento de factorización
a nivel de árbol, con el signo relativo entre las dos fuentes
comprobado exactamente en la red. Una deformación arbitrariamente
pequeña del punto elíptico conserva el giro de orden seis, las
tres patas originales sin masa y un polo físico no nulo para por lo
menos una de las dos fuentes mesónicas. El cálculo no identifica
cuál de ellas, no aísla el polo en el punto exactamente elíptico
y no determina el acoplamiento local ni el vacío reajustado.

## 1. Comparar dos fuentes sin fijar una fase absoluta

Las dos fuentes \(m_-,m_+\) de
[MARKED-MESONS](MIXED-SIX-A24-PHI6-ELLIPTIC-MARKED-MESONS.md)
tienen el mismo momento total. Si sus constituyentes
en posiciones \(0,1\) son \((a,b)\) y \((a',b')\),
respectivamente, el cambio es
\[
 b'=b+\Delta,\quad a'=a-\Delta,\quad F\Delta=\Delta .
\]
\(F\) es el plano fijo del giro. Los cuatro estados son los
vacíos torcidos sin oscilador adicional al mismo peso.
El cambio no toca ni el momento de signo, ni la
polarización derecha, ni el nivel del puente. No hay que
desplazar \(A\), \(S_6\) ni los vértices intermedios.

Con un boost en \((a_0,b_0)\), las dos parejas que distingue
el signo de \(ij\) se separan físicamente, pero dentro de una
pareja no se pueden separar el puente de suelo \(g\) y el
excitado \(o\): sus momentos difieren por \(2j q_Q\),
donde \(q_Q\) es el momento de signo de la pata original
y sigue puramente izquierdo. Véase
[Q-LIGHT-RESIDUE](MIXED-SIX-A24-PHI6-ELLIPTIC-Q-LIGHT-RESIDUE.md).
En una pareja escribimos \(R_{g,\pm},R_{o,\pm}\) para los
productos de las dos subamplitudes con propagador normalizado
(cada órbita ya proyectada). El término cruzado invariante
bajo refases del puente es
\[
 C_\pm=R_{g,\pm}\overline{R_{o,\pm}}/|R_{g,\pm}|^2 .
\]
Los denominadores son no nulos por los cálculos anteriores,
y \(|C_\pm|=1\) por
[EXACT-MAGNITUDES](MIXED-SIX-A24-PHI6-ELLIPTIC-EXACT-MAGNITUDES.md).
Lo que hace falta aquí no es la fase de \(C_-\) en una
convención quiral, sino el cociente \(C_+/C_-\).

## 2. La única fase que cambia al trasladar \(\Delta\)

En el doble geométrico, el producto cruzado pone el puente
de suelo en una copia y el excitado en su espejo. El
devanado fijo del cuello es \(W=2j q_Q\) en la segunda
mitad y \(-W\) en la primera. No es el doble diagonal
que daba los módulos. Se trabaja con las dos posiciones
reales ordenadas de cada mitad y con el mismo estado
intermedio cosido a su dual. En \(1,2,3\) ponemos los
vértices en el orden \((Q',S_6,A)\); con \(s=g^{-1}\) los
elementos constructores satisfacen
\(t_Q+s^2 t_{S_6}+s^3 t_A=0\). Podemos tomar
\[
 t_{S_6}=0,\quad P_2\ell_A=j q_Q,\quad
 t_A=(1-s^3)\ell_A,\quad t_Q=-s^3t_A,
\]
con \(\ell_A\in\Gamma\) y \(P_2\) el proyector de signo.
En la primera mitad, \(t_4=-s^{-2}t_Q\) es el elemento
inverso y se puede tomar \(t_1=0,\ t_2=-s t_4\).
Por saturación existe \(\ell_b\in\Gamma\) con
\((1-s)\ell_b=t_2\). Ninguno de estos elementos tiene
devanado en \(F\).

Al pasar de \(m_-\) a \(m_+\), el factor de todos los bloques
móviles es el mismo antes de evaluar su fase. En particular,
se conservan el tensor B, los centros reflejados, el momento
y devanado del puente, la inserción de corriente en el plano
\(X\) y las cartas de los vértices. La diferencia se puede
aislar localmente en el bosón libre de \(F\). Una forma de
verlo es tomar la cubierta finita de la red dada por los
dos sumandos puros \(F\) y \(F^\perp\). En esa cubierta
el término cruzado del tensor B es integral
(\(B\equiv H/2\) módulo enteros y \(H(F,F^\perp)=0\)),
y puede quitarse por calibre. Las torsiones actúan como
identidad en \(F\), y toda inserción tiene devanado cero
allí. Las contracciones ordinarias de los exponentes de
\(F\) son iguales para el doble diagonal y el cruzado:
en cada cálculo se usa el mismo \(m_\pm\) y el mismo
momento intermedio en \(F\). En el cociente normalizado
también se cancelan las fases o normas elegidas para
los campos externos.

Lo que queda al unir las hojas de la cubierta es la
traslación de cada representante. En coordenadas de
devanado, un cambio \(\ell\) de representante multiplica
la onda fija por su carácter de traslación. En el doble
el momento canónico es \(H\overline p-Bw\), con
\(\overline p\) el promedio de los dos momentos. Al
cambiar ambos momentos externos por \(+\Delta\), el
cambio de fase es exactamente \(\exp(2\pi i H(\Delta,\ell))\).
El término de \(B\), el desplazamiento del giro y las
fases de calibre tienen los mismos representantes antes
y después de cambiar el sabor; ninguno cambia esa
diferencia de momentos. Un cambio global de orientación
conjuga la fase y no altera el signo que sigue.
Se fija el primer centro en cero, así que sólo el
segundo constituyente aporta \(H(\Delta,\ell_b)\).
Esto compara el *mismo* correlador cruzado en dos sabores,
no usa un signo elegido para una suma theta quiral
ni necesita evaluar sus términos.

La prueba exacta da \(2\Delta\in\Gamma,\ \Delta\notin\Gamma\),
\(H(\Delta,\ell_b)=1/2\bmod 1\) en ambas orientaciones de
\(W\), y \(H(\Delta,\ell)=0\bmod1\) para todo cambio
homogéneo de período de la primera mitad. La última
igualdad se verifica en la base integral de períodos y
en la red fija pura que mide la ambigüedad del
levantamiento. En el doble diagonal se toma \(\ell_b=0\)
y sólo están los cambios homogéneos. Luego
\[
 C_+=-C_- .
\]
La demostración usa la matriz completa de la red; un
censo de cargas reducidas no detectaría esta media vuelta.

## 3. Qué sobrevive y qué no se deduce

El término de signo y el factor derecho de cambio de
cuadro son comunes dentro de cada pareja (el momento
derecho coincide). La proyección de ciclo no cambia el
cociente: los dos representantes de cada órbita se
suman al coser los vértices físicos. Por tanto el
resultado se aplica a los cocientes de residuos físicos,
y no sólo a una parte de un correlador bosónico:
\[
 \frac{|R_{g,+}+R_{o,+}|^2}{|R_{g,+}|^2}
 +\frac{|R_{g,-}+R_{o,-}|^2}{|R_{g,-}|^2}=4.
\]
En particular, por lo menos uno de los dos residuos tiene
módulo no menor que \(\sqrt2\) veces el de su contribución
de suelo. No se pueden cancelar los dos a la vez. Vale
para cada pareja que se aísle con el boost pequeño que
conserva \(Q\); las otras dos patas no tienen momento
en ese bloque y siguen ligeras. El acoplamiento cúbico
perturbativo original, distinto de cero en el punto
elíptico, sigue distinto de cero por continuidad cerca
del punto. No hace falta usar la variante donde una
pata original gana masa.

En el punto elíptico exacto, las dos parejas coinciden
otra vez y podrían interferir entre sí; no se ha
calculado esa suma. Un polo pesado tampoco determina
por sí solo el superpotencial local, la respuesta a
valores esperados mesónicos, ni si se preservan las
tres vibraciones en el nuevo vacío cuántico.

Reproducir el signo de red con
`tests/test_mixed_six_a24_phi6_elliptic_flavor_interference.py`.
