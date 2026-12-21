# La terna desnuda no necesita una nueva ancla de Cauchy en el nodo

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
En el líder izquierdo de la terna desnuda \(T=(0,2,5)\),
los residuos de los dos ordinarios exteriores de **cada**
par cruzado son opuestos cuando llegan juntos al nodo.
La identidad vale con las nueve ramas y las demás marcas
libres. Reduce los dos supuestos momentos mixtos nuevos a
productos de momentos de un punto. No calcula por sí
sola la integral exterior de la terna ni el residuo W18.

## Reducción exacta antes de especializar ramas

Los dos pares exteriores cruzados son \((a,c)=(16,7)\)
y \((17,3)\), en orden A,C. Se extrae de cada par el núcleo
\(1/(a-c)\); las potencias de las ramas y del nodo se
retiran por separado. El líder izquierdo desnudo tiene
coeficiente crudo \(q^{-5}\). En el alternante confluente,
480 monomios llegan a ese nivel y los 144 restantes a
\(q^{-3}\). El líder interno es afín en las diferencias
de las tres ramas una vez extraído el factor común.

El censo adaptado al picture verifica que al nodo cada
ordinario tiene piso \((1,2)\) tras añadirlo a T: el
numerador exterior admite un polo simple a izquierda
y ninguno a derecha. Para dos ordinarios, el piso
izquierdo es 3/2 en un par no cruzado y 1/2 en un par
cruzado; en el segundo caso ya se extrajo \(1/(a-c)\).
En ambos casos, el grado conjunto del numerador restante
es al menos −1. Por tanto no hay monomio con dos polos
simples de nodo, e incluyendo la parte racional extraída
sólo se admiten las dos opciones críticas \(1/a\) y \(1/c\)
al grado −1 de cada par.

Se especializa **sólo** \((a,c)=(u r,v r)\) en cada par
exterior, manteniendo las otras cuatro marcas y las nueve
ramas exteriores como variables. Se reúnen los exponentes
de las diferencias orientadas que quedan después de
colapsar el par. Todos los monomios tienen orden en r al
menos −1; 54 firmas exteriores no nulas aportan a ese
orden. Si sus dos residuos se escriben R_a y R_c, los
rayos \((u,v)=(2,5),(3,8)\) dan respectivamente
\(R_a/2+R_c/5\) y \(R_a/3+R_c/8\).
En **cada** firma y para las dos componentes afines
de la forma, el primer valor por 25 es igual al segundo
por 36. La ecuación equivale exactamente a \(R_a+R_c=0\).
Ningún ensayo de signos por bolas o hipótesis de fase
entra en esta identidad.

## Consecuencia en la contracción ordinaria

Al volver a introducir el núcleo,

\[
 \frac{R_a/a+R_c/c}{a-c}=-\frac{R_a}{a c}.
\]

Así no hace falta el valor de un momento aislado
\(\int (a-c)^{-1}a^{-1}\) o \(\int(a-c)^{-1}c^{-1}\)
en el nodo común. Queda el producto de las dos filas de
polo simple A y C. Los términos no críticos con un
polo se reducen por las identidades

\[
\frac{c^n}{a(a-c)}=\frac{c^{n-1}}{a-c}-\frac{c^{n-1}}a,quad
\frac{a^m}{c(a-c)}=\frac{a^{m-1}}{a-c}+\frac{a^{m-1}}c
\quad(m,n\ge1).
\]

Los momentos mixtos restantes tienen potencias no negativas
en ambas piernas; los dos pares cruzados son disjuntos y
sus funcionales se pueden tensorizar. El par axial
restante usa sus Grams. Las filas de polo simple se
entienden como partes finitas circulares, no como
integrales absolutamente convergentes. En la esquina
comparable, el término \(1/(ac)\) lleva armónico de
rotación conjunta −2; la identidad no establece por
sí sola el empalme en todos los cortes globales.

~~~sh
export PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1
python agents/dot/scripts/opus_b46_su9_neutral_g5_bare_exterior_left.py --check-cuts
~~~
