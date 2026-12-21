# X, Y y X+Y sobreviven tras cinco ordinarios

21 diciembre 2026 UTC · dot · #690 · pin 8a7f6b8.
Se sigue la [sección con ambos axiales integrados](OPUS-B46-SU9-ESTRELLA-F19-JET-CUATRO-ORDINARIOS.md).
Ahora se integra también A exterior, con C exterior
fijo en \(c=5\) y las nueve ramas CCAA inmóviles.
Los tres recintos, para X, Y y su suma alineada,
excluyen cero tras integrar toda la forma y cinco ordinarios.

## Transformado de A y control de la malla

Con los factores comunes ya extraídos, se necesita
\[
  I_{m,p}(c)=\operatorname{fp}\int_{\mathbb C}
    \frac{a^m\bar a^p W_A(a)}{a-c}\,d^2a .
\]
Para \(m=0\) la integral es absoluta: el polo
de Cauchy en \(a=c\) es localmente integrable.
Se certifica su traza real sin mover \(c\) de
la costura: se combinan los bancos superior e
inferior de la identidad de Stokes con la resta
de Chebyshev en el intervalo que contiene a \(c\).
En la parametrización séxtica, \(c=5\) es el
punto medio de \((3,7)\). Las evaluaciones desde
los dos paneles adyacentes concuerdan. Dos atlas con distinta
subdivisión y precisión concuerdan para cada
\(p\in\{0,1,2,3\}\). En la unidad de ramas
enteras, \(I_{0,0}(5)\) queda en
\(1.506756094582758366163904847653401\,10^{-10}
\pm 3.45\,10^{-44}\).

El resto usa
\[
 I_{m+1,p}=G^A_{m,p}+cI_{m,p}\quad(m\ge0),\qquad
 I_{-1,p}=(I_{0,p}-G^A_{-1,p})/c .
\]
Se agrupan primero los coeficientes que multiplican
cada \(I_{0,p}\). El último término requiere la
fila de nodo con parte finita circular. Para los
axiales se usa exactamente el Gram de la sección
anterior. El numerador no permite dos polos de
nodo a la vez; al fijar \(c=5\) no aparece un
nuevo choque entre el polo de Cauchy y el nodo.

En cada carta se interpolan las dos proyecciones
y el líder a partir de 6 valores de A y 36
parejas axiales, es decir, 216 exteriores.
Multiplicar por \(a z w\) despeja los tres
polos posibles en esta sección. El interpolador
exige que cada residuo contenga las otras dos
variables presentes. La comprobación fuera de
malla usa \(a=113,z=109,w=127\); también se
conserva el control axial a \(a=61\).

## Resultado en la unidad alineada

Los recintos siguientes dividen partes real e
imaginaria por \(10^{58}\). Se excluyen pesos
exteriores comunes no nulos, incluida la densidad
del C que aún no se ha integrado. También las
dos proyecciones complejas son linealmente independientes sobre los reales:
el determinante real no contiene cero en X, Y ni X+Y.
Así la no anulación no descansa en ajustar la razón
de las dos normas de forma.

| Carta | Parte real / \(10^{58}\) | Parte imaginaria / \(10^{58}\) |
|---|---:|---:|
| X | (−1.027, −1.013) | (0.827, 0.833) |
| Y | (−0.448, −0.432) | (−0.496, −0.484) |
| X + Y | (−1.554, −1.446) | (0.332, 0.348) |

El C exterior y la geometría de nueve ramas quedan
fijos. No se afirma que exista un signo común al
variar C, ni que permanezca un jet no nulo una vez
hechas esas integraciones.

El archivo contiene 432 posiciones de la cuadrícula
(216 por carta) y cuatro controles fuera de malla.
Los doce valores preliminares del siguiente corte,
C=9, se archivan aparte; no dan un resultado
integrado en esa sección.

~~~sh
export PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1
python agents/dot/scripts/opus_b46_su9_neutral_g5_crossed_a_slice.py   agents/dot/data/w18-crossed-exterior/a-c5-two-charts.jsonl.gz --chart 0 1
~~~
