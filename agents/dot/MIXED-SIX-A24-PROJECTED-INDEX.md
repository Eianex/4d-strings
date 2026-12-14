# Orden 6: la capa A24 de color pasa la proyección y el control de anomalías

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** proyección modular del espectro fermiónico
con carga, exacta en un cuerpo ciclotómico, y control
polinómico de anomalías en los 22 Cartan. No se obtiene
el Modelo Estándar, una amplitud \(6,3,2\), ni un vacío
estabilizado.

La [capa de A24](MIXED-SIX-A24-COLOUR-SHELL.md) se
contrastó con la [pregunta sobre color de Astra](https://github.com/Eianex/4d-strings/issues/111).
La proyección conserva los 64 pesos del sector
generador, todos con una sola helicidad. De ellos,
48 llevan pesos bajo tres factores \(SU(3)\).
El modelo es quiral bajo sus cargas **completas**;
tras sumar las potencias y el sector no torcido,
el índice que sólo usa el \(SU(3)\) resulta cero
en cada factor. Son afirmaciones distintas.

## 1. Traza modular exacta, con espín y clases del pegado

En el marco de desplazamiento puro izquierdo,
\(V=b/6\) con \(b^2=84\), el bloque
\(Z(1,g)\) (aquí 1 denota la identidad no torcida)
tiene numerador izquierdo
\(\sum_{p\in L}q^{p^2/2}e^{2\pi i V\cdot p}\)
y denominador \(\eta(\tau)^{22}\). \(L\) tiene
discriminante 12. Se usan las 12 clases de
\(A_2(2)^*/A_2(2)\), con forma cuadrática de
signo invertido, para la transformada de Fourier
de \(S\), y la norma cuadrática para \(T\).
En el lado derecho el numerador fermiónico
es la diferencia de clases vectorial y
espinorial de \(D_4^*\), con desplazamiento
\(v=(0,1,2,-3)/6\), helicidad primero.
Los tres bosones complejos torcidos dan la
combinación \(\eta(\tau)^2/(\eta(2\tau)
\eta(6\tau))\); el denominador fermiónico es
\(\eta(\tau)^4\). Se usa el procedimiento
modular de
[Narain–Sarmadi–Vafa](https://doi.org/10.1016/0550-3213(87)90228-8),
y como control metodológico la
[reconstrucción de trazas de los otros modelos](https://github.com/Eianex/4d-strings/blob/d6e6e96399910ba7020892bb75535b81a84d391a/src/strings4d/z6ii_anomaly.py).

La transformada de Fourier cambia las
características tanto del momento como de
la inserción. Conservamos ambos rótulos;
en la representación usada para \(S^{-1}\)
pasan \((x,y)\mapsto(-y,x)\), mientras que
\(T^j\) lleva \((x,y)\mapsto(x,y+jx)\).
El multiplicador de \(\eta\) es el de
Dedekind; al transformar \(\ell\tau\),
\(\ell=1,2,6\), se descompone la matriz
en una unimodular y una triangular, sin
desechar el salto de raíz ni la fase de
la proporción de las ramas. Las sumas
de Gauss, las potencias de las raíces
de la unidad y las normalizaciones
\(\sqrt2,\sqrt3\) se evalúan exactamente
en \(\mathbb Q(e^{2\pi i/144})\).
En las trazas Ramond sólo hacen falta los
términos líderes: el peso derecho sin masa
se satura en los fundamentos de giro,
sin momento derecho ni osciladores;
en la izquierda, \(p^2=2\) es la única
opción en los sectores torcidos.

Se evalúan los bloques primitivos de
holonomía espacial \(g^{-k}\) e inserción
\(g^y\): para \(k=1\), los seis \(y\);
para 2, \(y=1,3,5\); para 3,
\(y=1,2,4,5\). Los bloques restantes
con inserción en el subgrupo generado
por la torsión espacial se fijan en la
capa de masa por traslación de mundohoja
y la degeneración del fundamental. En
particular, en la traza R el \(T\) de
un estado con \(h_L-1=h_R-1/2=0\)
no da fase relativa. Las multiplicidades
al promediar el centralizador son
enteras no negativas **antes** de hacer
cualquier diferencia de helicidades.

## 2. Resultado proyectado y quiralidad

Asignamos \((- ,+)\) a las dos helicidades
en el convenio del bosón H exterior.
La tabla cuenta pesos cartesianos, no
representaciones completas; en un peso
con dos helicidades se cuenta una de cada.

| Sector | sólo − | sólo + | ambas | total de estados |
|---|---:|---:|---:|---:|
| no torcido, sólo raíces cargadas | 120 | 120 | 108 | 456 |
| \(g^{-1}\) | 64 | 0 | 0 | 64 |
| \(g^{-2}\) | 62 | 70 | 0 | 132 |
| \(g^3\) | 24 | 24 | 24 | 96 |

Los sectores \(g,g^2\) son los CPT de sus
inversos. Si se toma la helicidad \(+\)
como la de Weyl que se cuenta, hay 472
pesos de Cartan cargados en total; los
neutros no se usan en esta cifra. En el
no torcido se enumeran las raíces de
\(L\); la proyección exige que
\(p\cdot V-r\cdot v\) sea entero.
Como controles reproducibles de la
fase, sea \(m=6p\cdot V\), entero en
las capas mostradas. En \(g^{-2}\) se
obtiene sólo \(+\) para \(m\) impar
y sólo \(-\) para \(m\) par.
En \(g^3\) se obtiene
\((n_-,n_+)=(\mathbf1_{m\bmod3\ne1},
\mathbf1_{m\bmod3\ne2})\).

En \(g\) sobreviven las cuatro copias de
triplete del bloque 2, las cuatro y cuatro
del bloque 3 y las cuatro de antitriplete
del bloque 4, además de los singletes del
álgebra semisimple. No son pares
vectoriales bajo todo el grupo: ningún
momento opuesto puede venir de un sector
distinto de \(g^5\), por el orden seis
de \(V\bmod L^*\), y en \(g^5\)
todos tienen la helicidad CPT **opuesta**.
Esta afirmación es más fuerte que una
asimetría de pesos en una capa sin
proyectar, pero no identifica el color
observado ni implica que un \(SU(3)\)
aislado tenga una anomalía quiral.
El índice de fundamentales menos
antifundamentales, con las multiplicidades
de los otros factores incluidas, es
cero en cada uno de los cinco \(SU(3)\)
y en el \(SU(4)\).

## 3. Prueba exacta de Green–Schwarz y alcance

Para una dirección de Cartan \(X\) se
computa el índice lineal
\(L_1(X)=\operatorname{Tr}_{+}(p\cdot X)\)
y el cúbico \(T_3(X)=\operatorname{Tr}_{+}(p\cdot X)^3\).
Se conserva la carga completa. Para los
sectores CPT distintos se usa una copia
de la diferencia de helicidades; para el
no torcido y \(g^3\), media diferencia.
El índice lineal no nulo es
\[
 L_1(X)=8(2S_1+S_2-S_4-2S_5),\qquad
 S_j=\sum_{i:\ b_i\bmod6=j,\ i\ {\rm sin\ par}}X_i .
\]
Es constante dentro de cada bloque gauge.
Al proyectar el espacio de 25 coordenadas
a norma euclídea sobre \(L\otimes\mathbb R\),
se verifica coeficiente a coeficiente
\[
               T_3(X)=\frac14 L_1(X)\|X\|^2 .
\]
La prueba usa cargas \(60p\) y pesos de
helicidad doblados, por lo que calcula
las \(25^3=15625\) entradas del tensor
simétrico con enteros, **sin tolerancia
ni conversión de fases a decimales**.
La forma universal es el control
heterótico de Green–Schwarz: los
índices puramente no abelianos se
anulan y el residuo abeliano factoriza.
No prueba por sí sola el valor de un
término de Fayet–Iliopoulos ni su
cancelación en un vacío.

El resultado separa este testigo del
caso A8³ en que la materia quiral
retenida era singlete de color.
Queda por estudiar la ruptura de gauge,
un vacío supersimétrico y los cúbicos
físicos; en particular, aquí no se ha
calculado ningún acoplamiento con osciladores
\(1/6,1/3,1/2\).

**Reproducción:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_projected_index.
