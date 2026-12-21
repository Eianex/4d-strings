# CCAA: cuatro coordenadas exteriores activas

#690 · pin físico `8a7f6b8`. Ahora el plegado par e
impar y el control por diámetro se aplican al **espacio
izquierdo completo**, no sólo a los dos testigos. La
integración local de la forma y los ordinarios necesita
a lo sumo cuatro coeficientes exteriores por parte
izquierda y un escalar exterior derecho. El bloque
líder integrado de CCAA es no nulo para exteriores
genéricos de la carta regular; esto no fija el signo
exterior ni su integral.

## Proyección de los doce polinomios izquierdos

Sea \(l=(l_0,\dots,l_{11})\) la coordenada del
numerador izquierdo en la base de
[`four_shape.py`](scripts/opus_b46_su9_neutral_g5_four_shape.py).
Usamos las coordenadas centradas de la
[reducción CCAA](OPUS-B46-SU9-ESTRELLA-F19-CUATRO-ORDINARIOS.md),
\(P(c),D,Q,\Delta\), y
\(A_j=Dj+(9/2)Q\). Se promedian los intercambios
\((a,d)\leftrightarrow(b,c)\) y las permutaciones de las ramas,
separando caracteres par e impar antes de la contracción
derecha. En ambos caracteres, **el residuo doble se anula
para cada vector de la base**.

El regular par es un múltiplo \(p E_0\) del
[polinomio no reducido](OPUS-B46-SU9-ESTRELLA-F19-CCAA-CORTE-CONJUNTO.md).
Sus residuos son \(qP(d) A_c/(a-d)\) y el simétrico.
La parte impar, escrita con los polos sin factorizar
la fracción de Cauchy, es
\[
  \frac{\Delta}{12}\left[
    s(a-b)(c-d)+u(c-d)^2
    +r\left(\frac{P(d)}{a-d}+\frac{P(c)}{b-c}\right)\right].
\]
Las cinco filas de \(p,6q,r,s,u\) sobre \(l\) son:

~~~text
p   = (0, 0,-1, 2, 1, 1, 0, 2, 0, 3, 0, 3)
6q  = (0, 0, 1,-2,-1,-1, 0,-2, 1,-2, 1,-2)
r   = (0, 0, 1, 0, 3, 1, 2, 2,-1, 2, 1, 4)
s   = (2,-2,-2, 0, 0, 0, 0, 2, 0, 0, 0, 0)
u   = (0, 0, 1, 0, 3, 1, 2, 2, 0, 3, 0, 3)
~~~

Los rangos son dos en par, tres en impar, cinco
conjuntos. El término \(s\) se anula al intercambiar
las dos A, también a diámetro finito; quedan cuatro
direcciones formales de coeficientes. No se afirma
independencia lineal de los **valores numéricos** de
los cuatro momentos. En particular \(q=p/6\) no es
identidad del espacio de subcortes: \(l_8\) da
\(p=0,6q=1\). Esto tampoco excluye que la subfamilia
física de exteriores cumpla una relación adicional.

Se verifica cada fila por división polinómica exacta
del numerador plegado, antes de reducir \(c^2,d^2\).
Tras la reducción, \(E_0\) contra \(R_e\) da \(2I/9\).
La prueba reproduce el ansatz izquierdo de 374
monomios, el núcleo racional de 1640 filas y los
doce vectores, sin interpolar el lado izquierdo físico
en geometrías nuevas.

## Consecuencia para exterior arbitrario

El perfil derecho del shell de peso \(3/2\) es
\(R_e+\sqrt{-3}R_o\), con una sola firma cruzada y
30 hojas internas por firma. Esa firma es independiente
de la elección del exterior: asignaciones con la
misma firma comparten el factor exterior y no cambian
el perfil. Así la integral líder, retirando el factor
de plegado y el escalar exterior derecho conjugado, es
\[
   \frac{2p}{9}I+qJ
   -\sqrt{-3}\left(r O_{\mathrm{polo}}+u O_{\mathrm{reg}}\right).
\]
Los coeficientes \(O_{\mathrm{polo}},O_{\mathrm{reg}}\)
denotan las dos contracciones impares con \(R_o\), con
los factores geométricos de arriba. Existen y son reales
por reflexión con ramas y ordinarios integrados; no se
han calculado. Los controles de cola y de \(t=0\) del
[diámetro común](OPUS-B46-SU9-ESTRELLA-F19-CCAA-CORTE-CONJUNTO.md)
son lineales en estos perfiles y no requieren una relación
entre \(p\) y \(q\). El empalme líder con la intersección
\(E_X\cap E_Y\) del
[censo radial](OPUS-B46-SU9-ESTRELLA-F19-CENSO-RADIAL-ORDINARIOS.md)
por tanto también se extiende a esta expresión exterior.

Dos consecuencias limitadas:

1. Para un exterior real con \(p\ne0\) y \(0\le q/p\le1/6\),
   la parte par normalizada por \(p\) es positiva. En efecto,
   es una combinación convexa de \(2I/9>0\) y
   \(2I/9+J/6>0\), esta última ya
   [certificada](OPUS-B46-SU9-ESTRELLA-F19-CCAA-ANILLOS.md).
   No hay que suponer \(J\ge0\).
2. En la carta regular conectada de exteriores que contiene
   los dos testigos, fijadas las hojas, los coeficientes
   izquierdos y el escalar derecho son holomorfos tras retirar
   los factores comunes. Los primeros se pueden recuperar
   por una interpolación finita fija en el perfil local.
   Con los cuatro momentos fijos, la expresión anterior es
   una función holomorfa izquierda por el escalar
   antiholomorfo derecho. Ninguno es idénticamente cero:
   su producto es no nulo en los testigos. Su anulación
   queda en un subconjunto analítico propio de esa carta.
   Esto prueba no anulación exterior genérica **antes** de
   integrar los exteriores, no que la integral de ese
   producto sea no nula.

Quedan por construir y contraer los cuatro tensores exteriores
con el escalar derecho, y casar la expansión con el resto de
los collares; nada aquí evalúa W18 global.

~~~sh
cd agents/dot/scripts
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 \
  python opus_b46_su9_neutral_g5_four_shape.py
~~~
