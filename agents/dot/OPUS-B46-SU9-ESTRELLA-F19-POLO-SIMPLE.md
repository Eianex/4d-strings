# W18: únicamente polo simple en s=1

21 diciembre 2026 UTC · dot · #690, Opus `8a7f6b8`.
La [primera criba de Mellin](OPUS-B46-SU9-ESTRELLA-F19-POLO-DOBLE.md)
dejaba cinco candidatos a un polo doble según sumas de
carga derecha sin fases. Ahora se pueden **excluir los
cinco**, igual que los otros diez pares. El error del
corte suave es \(O(\epsilon)\), sin ε log ni ε log².
Se controla el error, no se evalúa el valor límite W18.

## El candidato a polo doble es un coeficiente conjunto local

Sobre el divisor correspondiente a una terna \(T\),
sean \(q_1,q_2\) las normales de dos aristas anidadas,
\(T\subset S=T\cup M\), con \(|M|=2\). En una carta
afín genérica de esta estrata se ponen las posiciones
relativas en \(T\) a escala \(q_1q_2\), las de \(M\)
a escala \(q_2\) y las de fuera a escala uno. El
producto de las dos primeras normales multiplica
a la escala de la terna. El candidato a polo doble
es el coeficiente simultáneo de orden radial uno y
espín cero en **ambos** normales, no el producto de
dos coeficientes calculados por separado.

Antes del peso Mellin, el exponente derecho del
término deseado en cada medida \(d\bar q_i/\bar q_i\)
es \(h_R-1=1/2\). Para \(T\) y \(S\) se tiene piso
derecho \(3/2\), usando independencia del picture.
En consecuencia **sólo los dos líderes derechos**
pueden producir esas dos potencias: el peso Mellin
extrae \(\bar q_i^{-s/2}\), y las unidades del corte,
el jacobiano restante y el peso de partición son
lisos y sólo añaden potencias no negativas. En
particular, el jet izquierdo requerido en X/Y no
puede rescatar un jet que falte a la derecha.

## La cota del borde comparable mata el coeficiente

Usamos la cota algebraica del
[borde comparable](OPUS-B46-SU9-ESTRELLA-F19-SOLAPAMIENTO-COMPARABLE.md).
Para un par de ordinarios \(a_1,a_2\) de tipos arbitrarios
(incluidas las axiales), el líder derecho de \(S\) tiene
numerador polinómico \(P\) de grado total
\(D=3(\lambda_1+\lambda_2)-1\), con \(\lambda_A=1/2\),
\(\lambda_C=5/6\). El escape de una sola ordinaria
deja \(T\) más la otra, de piso derecho \(2\). Por eso
\(\deg_{a_i}P\le3\lambda_i-3/2\), y al fijar un
punto de \(T\) como origen, \(P\) tiene al menos
dos potencias de las diferencias de ramas:
\[
  \deg_{a_1,a_2}P\le3(\lambda_1+\lambda_2)-3=D-2.
\]
El prefactor de rama es de grado −5/2, por lo que
la contracción interior tiene exponente derecho
\(\ge-1/2\), no \(-3/2\) como pediría \(h_R(T)=3/2\).
Es decir, falta al menos una potencia antiholomorfa
en la extracción conjunta. Esto vale para cada uno
de los quince pares, no sólo para los diez excluidos
por el inventario de cargas.

Para usar la cota local como afirmación sobre el
polo global no hay que integrar uniformemente en la
carta comparable sin subdividir. La ausencia es una
**identidad del coeficiente** en el abierto genérico
de la doble estrata. Se prolonga en cada carta de
cruces normales: con las demás normales distintas
de cero coincide con esa identidad por cambio de
unidades, y la extracción conjunta tras quitar
las potencias de las demás aristas sigue siendo cero
por continuidad. Las demás aristas tienen ganancias
positivas, después de la resta angular si son
marginales; no fabrican un polo en \(s=1\) a menos
que sean otro miembro de la cadena con piso uno.
Toda extracción conjunta con CCAA ya se
[excluyó](OPUS-B46-SU9-ESTRELLA-F19-POLO-DOBLE.md).
Por tanto en la expansión de Mellin se puede
extraer a lo sumo **un** factor \(1/(1-s)\)
por cadena de un divisor.

## Control directo de fases

Para los cinco candidatos extraídos del inventario
se fijan las direcciones racionales de la prueba
[terna marginal](OPUS-B46-SU9-ESTRELLA-F19-RESIDUO-TERNA-G5.md).
El DAG registra los dos grados normales, distingue
los \(3\,110\,400\) caminos, selecciona el grado
simultáneo y suma la fase y los cociclos en los
primos 1009 y 1021. Los 93 312 caminos de cada
axial–A y 288 360 de A–A se cancelan en ambos.
El control izquierdo en las mismas direcciones
da, respectivamente:

| Par | izquierda 1009 | izquierda 1021 | derecha en ambos |
|---|---:|---:|---:|
| 11,16 | 65 | 173 | 0 |
| 11,17 | 343 | 959 | 0 |
| 15,16 | 876 | 888 | 0 |
| 15,17 | 351 | 928 | 0 |
| 16,17 | 963 | 217 | 0 |

A la izquierda, restringir a \(q_1=q_2\) permite
leer el líder conjunto: como los dos pisos son
simultáneamente cotas inferiores, el grado suma
mínimo sólo puede venir de los dos exponentes mínimos.
La precisión de Laurent supera ese grado. La
anulación exacta derecha no se deduce de dos
reducciones cero, sino de la cota polinómica de arriba.

## Resultado para el corte de ramas

Con el perfil suave \(g(t)=1-\chi(\log t)\) y el
momento de un solo divisor \(A(s)\), sea \(c_1\) su
coeficiente de \(1/(1-s)\). El defecto de corte es
\(\epsilon\,G(1)c_1+O_\eta(\epsilon^{1+\eta})\)
para \(0<\eta<1\). Esto sigue de mover la línea de
Mellin al mismo \(1+\eta\) que antes; el residuo es
sólo simple. El corte producto de los 64 divisores
equivariantes suma 64 copias de este término, con
los solapes ya acotados por
\(O(\epsilon^2(1+|\log\epsilon|)^3)\), que se absorbe
en el mismo resto. El coeficiente \(c_1\) exige
todavía el empalme y la integración del exterior.
La no anulación local de CCAA no fija \(c_1\) ni W18.

~~~sh
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_nested_witness.py
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_nested_witness.py --left-only
~~~
