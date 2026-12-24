# La otra cara mixta y la suma parcial de siete soportes

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
La segunda cara no cruzada \(T\cup\{7,17\}\), con
\(T=(0,2,5)\), es no nula tras integrar ordinarios y forma.
En las mismas nueve ramas del testigo y la misma proyección
que en [CA(3,16)](OPUS-B46-SU9-ESTRELLA-F19-CA-SEIS-SOPORTES.md),
esta cara tiene **signo positivo**, aunque CA(3,16) resta.
La suma de los siete con coeficientes +1 excluye cero.
No se determinan los pesos de empalme, la integral de
ramas exteriores ni el residuo W18 completo.

## Cambio de base, no igualdad de los dos bloques

Para definir las dos bases interiores de la segunda cara,
se usa en los polinomios del primer CA la sustitución

    (x,y,a,b) ↦ (x−y,−y,a−y,b−y).

Es el intercambio de las ramas 0 y 5 de la terna,
incluida la traslación de ambos ordinarios. No permuta
las ramas exteriores del testigo ni presupone que los
coeficientes de las dos caras sean iguales. El censo
adaptado verifica 73 cortes y comprueba por reducción
exacta que estas bases generan los espacios permitidos.
En la suma plegada, la sustitución sólo reordena las
seis permutaciones internas: la misma matriz simbólica
da las dos normas de CA en el collar racional. El
argumento de las colas del primer CA se transporta
por ese relabelado a las colisiones conjugadas.

En el derecho se obtienen 163 296 hojas del líder
y, antes de especializar las ramas, un solo grupo
de firma exterior exacta. Su vector en estas bases,
en Q(√−3), es

    (1+√−3, 5−√−3, −1−√−3, −4+2√−3) / 7996018508417728512.

Esto no es el vector del primer CA en sus bases: se
intercambian las entradas de índices 1 y 3. Las
identidades \(r_2=-r_0\) y \(r_1+r_2+r_3=0\) se
conservan. Se comprueba exactamente un testigo
con el motor GMP directo en cuatro formas.

## Seis ordinarios y fase

Los ordinarios exteriores son ahora \((C_3,C_{11},C_{15},A_{16})\).
Los dos pisos de nodo (1,2), para \(C_3\) y \(A_{16}\),
dejan un polo simple quiral izquierdo en cada uno;
no hay producto de ambos. El alternante izquierdo
produce 216 patrones en el nivel \(q^{-8}\).
La reconstrucción usa 1120+4 valores izquierdos y
784+4 derechos; a izquierda también se verifican
dos formas y exteriores fuera de malla con la
serie directa del alternante. El mismo cálculo de
Grams da

    V0 ≈ (−0.410957135974 + 5.23927090976 i) × 10^35,
    V1 ≈ ( 3.34856851019  − 2.47566200602 i) × 10^35,
    Im(conj(V0)*V1) ∈ (−1.6528,−1.6525) × 10^71.

El libro mayor de esta cara da un factor de rama
positivo \(+1.69862658895561\ldots\,10^{-50}\);
es **el opuesto** al del primer CA en el testigo.
Catorce controles, dos por soporte, verifican la
restauración puntual de fase y unidad de rama de toda
la comparación. En unidades de |prefactor CCAA| el
segundo CA aporta \((8.6,9.2)10^{90}\) en la proyección
que elimina el término impar de CCAA. El primer CA
aporta \((-1.9,-1.8)10^{91}\). Juntos corrigen el
subtotal hacia abajo, pero no lo anulan:

\[
  X+Y+AA+CC+\mathrm{CA}_{3,16}+\mathrm{CA}_{7,17}
      > 2.88\,10^{92}
\]

en esa proyección, antes del término positivo de
CCAA y del factor normal común.

## Norma de la terna desnuda para una continuación separada

Como preparación, el Gram de forma de la terna desnuda
lleva un escalar \(J_{\rm rat}=\int_D \sqrt{S(t)}
|t(1-t)|^{-5/3}\,d^2t\), con \(S(t)=1+|t|^2+|1-t|^2\).
En collar de diámetro se reemplaza \(\sqrt{S(t)}\) por
\(S(t)\) y se obtiene \(J_{\rm diam}\). El cálculo
con bolas y error de Gauss da

    12.73781644053 < J_rat < 12.73781644054,
    17.50266630491 < J_diam < 17.50266630492.

Se usa \(r=r_{\max}u^3\), que elimina la singularidad
radial explícita. En la segunda carta angular se
escribe \(\theta=\pi/2-\pi v^3/6\) y se extrae
analíticamente la potencia de v de la raíz cúbica
de \(2\sin(\pi v^3/6)\) mediante sinc. Se verifica
el recinto con la carta independiente de potencia
6. Cada caja se integra con 14 nodos de Gauss por
dirección y una cota por elipse compleja. No se
omite una tapa ni se extrapola a \(r=0\).
Esto sólo aporta la norma de forma; no se añade
la terna desnuda a la suma de siete.

~~~sh
export PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1
base=agents/dot/scripts/opus_b46_su9_neutral_g5_
python "${base}mixed_ca_exterior.py" --partner --check-cuts --check-left --check-shell
python "${base}mixed_ca_exterior.py" --partner
python "${base}common_units.py" --verify-cross --verify-trio --verify-ca-partner --control-units
python "${base}bare_shape_norm.py"
~~~
