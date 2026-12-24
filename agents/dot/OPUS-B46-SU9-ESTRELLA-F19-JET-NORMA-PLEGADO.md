# X/Y: el jet de norma no requiere un séptimo momento de forma

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
Antes de integrar la forma, el
[jet físico](OPUS-B46-SU9-ESTRELLA-F19-JET-FORMA-MOVIL.md)
tiene seis coordenadas polinómicas y una corrección
no holomorfa \(\kappa\) de la norma. Después del
plegado, para el valor **integrado** se puede
reemplazar \(\kappa\) por el centro geométrico.
La parte de norma queda expresada sólo con dos
normas de Gram positivas, sin un momento de
Cauchy nuevo. No se elimina el jet físico ni
se toma otra norma en el corte.

## Dos sumas de seis términos

Usamos la carta anclada en F₀ y las convenciones
\(\lambda_{\rm int}=x\) en X, \(y-x\) en Y, con
ramas \(0,x,y\). Se retiran los escalares
exteriores izquierdo y derecho (y la constante
del perfil derecho). Sea \(b_i\) la terna normalizada,
\(V=(b_1-b_0)(b_2-b_0)(b_1-b_2)\) y
\(P_e(c)=D(c-o)+9Q/2\) el perfil par. Al mover
las ramas por \((i,j,k)\), la traslación del
momento de norma da \(\kappa-b_i\).
Restaurar las diferencias antes de plegar
deja las dos expresiones izquierdas
\[
 X_{ijk}=(\kappa-b_i)(b_j-b_i)(c-b_k),\qquad
 Y_{ijk}=(\kappa-b_i)(b_k-b_j)(c-b_i).
\]
Los grados combinados quitan exactamente el
factor de escala de forma y ordinarios. No se
reemplaza el ancla \(b_i\) de Y por una de las
dos ramas de su diferencia. Ambas cartas usan
la misma unidad de norma racional.

La suma sin signo y la suma con el signo de la
permutación son las siguientes identidades
polinómicas:
\[
\begin{array}{c|cc}
 & \displaystyle\sum & \displaystyle\sum\operatorname{sgn}\\ \hline
 X & 2P_e(c)& V\\
 Y & 0 & -2V .
\end{array}
\]
En X, por ejemplo, emparejar \(i,j\) en la
suma sin signo deja
\((b_j-b_i)^2(c-b_k)\). En la suma alternante
los términos con \(\kappa\) se van por
\(\sum_{\rm cyc}(b_j-b_i)=
\sum_{\rm cyc}(b_j-b_i)b_k=0\). La identidad
cúbica restante es
\(\sum_{\rm cyc}(b_j-b_i)b_k^2=-V\).
Las dos sumas de Y usan las mismas
identidades con el ancla y el vértice lejano
en el mismo índice. El [verificador](scripts/opus_b46_su9_neutral_g5_norm_jet_fold.py)
las coteja en el anillo polinómico.

En particular las dos sumas son independientes
del valor de \(\kappa\). Se puede fijar
\(\kappa=o=(x+y)/3\) en **esta contracción
plegada**. La dirección que añade a \(U\)
el término \((a-c)\lambda_{\rm int}o\)
pertenece ya a la base de seis vectores:
en X es (6−5+4−3)/3, en Y −5/3,
usando los números de la tabla anterior.
El séptimo coeficiente sigue siendo necesario
para comparar las densidades *antes* del
plegado en la carta anclada. La prueba por
rango siete anterior sigue siendo válida;
su imagen efectiva tiene un espacio
lineal de dimensión a lo sumo seis.

## Dos momentos positivos y el exterior ordinario

Sea \(W=|t(1-t)|^{-5/3}/\sqrt S\) en \(\mathcal D\).
Definamos
\[
 \mathcal A=\int_{\mathcal D} W G_A\|P_e\|_C^2\,d^2t,\qquad
 \mathcal B=\int_{\mathcal D} W G_A|V|^2 H_{00}\,d^2t.
\]
Ambos son estrictamente positivos. La primera
norma está acotada al degenerar dos ramas
porque \(P_e(c)=O(|c|+|t|)\) en el disco del
choque; para la segunda,
\(|V|^2H_{00}=O(|t|^{2/3})\). El factor \(G_A\)
sólo añade un logaritmo integrable. La parte
derecha impar era \((3/2)\sqrt{-3}\,V\); se
conjuga al contratar. Por tanto, salvo los
escalares exteriores y el factor real común,
la corrección de norma integrada en la forma
es
\[
 \mathcal N_X=2\mathcal A-\tfrac32\sqrt{-3}\,\mathcal B,
 \qquad
 \mathcal N_Y=3\sqrt{-3}\,\mathcal B .
\]
Ninguna de las dos se anula. Los signos
imaginarios se refieren a esta convención de
\(V\), ancla y escalar derecho, no a una
fase física elegida de las dos cartas.

Además, en las nueve posiciones de rama del
[testigo G4](OPUS-B46-SU9-ESTRELLA-F19-SEIS-MARGINAL-G4.md),
el propio coeficiente exterior de cada marginal
sigue siendo no nulo al integrar los otros
cuatro ordinarios: la contracción certificada
en una forma fija da recintos no nulos para X
y para Y por separado. El
[perfil líder de rango uno](OPUS-B46-SU9-ESTRELLA-F19-CANAL-DERECHO-TERNA.md)
separa el factor exterior de la forma antes
de las integraciones; los factores de
normalización omitidos en G4 no son cero.
Esto permite inferir no anulación de aquel
escalar, sin usar la cifra G4 como valor
numérico de este jet. En esas posiciones
\(e_j=-1/v_j\) es real negativo para cada
rama, luego el multiplicador \(\lambda_{\rm n}=B/(2E)\)
es también no nulo. Así la **componente debida
a la norma**, por separado en X y en Y, no se
anula tras los seis ordinarios y la forma a
esas ramas exteriores fijas. Todavía puede
cancelarla el jet dinámico; ni la suma de
X/Y ni el residuo lineal total quedan
determinados por este argumento.

~~~sh
python agents/dot/scripts/opus_b46_su9_neutral_g5_norm_jet_fold.py
~~~
