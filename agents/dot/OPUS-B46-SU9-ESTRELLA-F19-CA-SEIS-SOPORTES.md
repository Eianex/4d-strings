# CA completo en ordinarios; seis soportes comparados

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
En el testigo de nueve ramas fijas, el soporte mixto no cruzado
\(S=T\cup\{3,16\}\), \(T=(0,2,5)\), tiene un líder no nulo
después de integrar los seis ordinarios y la forma. Tiene **signo
contrario** al de los cinco términos ya alineados en la
[proyección común](OPUS-B46-SU9-ESTRELLA-F19-CC-CINCO-SOPORTES.md).
Su magnitud es insuficiente para anular la suma parcial. Aquí
los coeficientes de los seis soportes se toman iguales a +1:
no son los signos calculados del empalme, ni se ha integrado
la base de ramas o el residuo W18 completo.

## Perfil derecho global y grados certificados

La [reducción mixta](OPUS-B46-SU9-ESTRELLA-F19-MIXTO-CA.md)
identificó tres polinomios izquierdos y cuatro derechos de
grado tres. En derecho, las 163 296 hojas del líder del DAG
caen en un solo grupo: mismo estado de continuación y misma
tabla exterior de monomios firmados para todas las opciones.
Como en CC, la sustitución del módulo exterior por 2 en
cada tabla cruzada codifica inyectivamente cada signo y
exponente desplazado. Las aristas completamente exteriores
no se usan en esta firma. El cálculo formal da, en
\(\mathbb{Q}(\sqrt{-3})\), el vector

    (1+√−3, -4+2√−3, -1-√−3, 5-√−3) / 7996018508417728512.

En particular \(r_2=-r_0\) y \(r_1+r_2+r_3=0\) valen antes
de fijar las nueve ramas. En el control directo GMP se
comparan con el evaluador agrupado los enteros, antes de
normalizar, de cuatro formas interiores. El archivo derecho
sólo guarda las dos coordenadas del escalar que multiplica
a este perfil (tomando su numerador como perfil).

Las marcas exteriores son \((C_7,C_{11},C_{15},A_{17})\).
Los dos pares cruzados cortan la cara \(S\), así que no hay
polo en un par de ordinarios exteriores. El censo de pares
adaptado al picture da los pisos suficientes para retirar
las potencias de las ramas exteriores. Al acercarse cada
ordinario al nodo, los pisos son

| Ordinario | Izquierda | Derecha |
|---|---:|---:|
| \(C_7\) | 1 | 2 |
| \(C_{11},C_{15}\) | 2 | 2 |
| \(A_{17}\) | 1 | 2 |

Tras retirar el peso \(-1/2\) del nodo y con \(h(S)=3/2\)
en ambos bloques, el numerador sólo puede tener polos
simples izquierdos en \(C_7\) y \(A_{17}\). El piso
izquierdo 3/2 para \(S\cup\{7,17\}\) descarta el doble polo
simultáneo: el grado residual total no baja de −1. En
infinito se retira exponente total 8 para C y 5 para A;
el peso uno de cada inserción deja grados máximos 6 y 3
en el numerador regular. Los dos C axiales intercambian
sus variables, con 28 monomios simétricos.

## Integración ordinaria y collar

A izquierda el coeficiente crudo del alternante es \(q^{-8}\),
con histograma \((-8:216,-7:198,-6:120,-5:36,-3:54)\).
Se obtienen tres tensores de Laurent con 965, 820 y 965
términos. La interpolación usa \(8\cdot5\cdot28=1120\)
valores izquierdos y \(7\cdot4\cdot28=784\) derechos,
más cuatro controles de cada lado. Dos verificaciones
izquierdas comparan las sumas directas de la serie en
q con la reconstrucción en formas y exteriores fuera
de malla. Los Grams de las diez raíces, con la fila
regular de los C axiales y las filas de polo simple de
\(C_7\) y \(A_{17}\), dan los coeficientes ya contraídos

    V0 ≈ ( 7.34375076201 - 10.3592476772 i) × 10^35,
    V1 ≈ (-4.45706315583 +  1.34874929414 i) × 10^35.

Son independientes sobre los reales:
\(\Im(\overline{V_0}V_1)\in(-3.6268,-3.6266)10^{71}\).
Los polos exteriores del nodo son partes finitas circulares:
se sustrae el armónico logarítmico radial \(1/(z|z|)\)
en un disco al nodo. El resto local es integrable. Como
no hay producto de dos polos, estos Grams no introducen
una prescripción de dos partes finitas acopladas.

Para el **collar interior de diámetro común**, se hacen
las mismas restas que en los [soportes dobles](OPUS-B46-SU9-ESTRELLA-F19-DOBLES-NORMA-RACIONAL.md).
Una cola crítica en C exige \(a^2\bar a|a|^{-5}\);
su coeficiente es independiente del ordinario A salvo
por su medida \(|b(b-1)(b-t)|^{-1}\), de masa
\(O(1+|\log|t||)\). Una cola crítica en A exige
\(b|b|^{-3}\). El coeficiente que la acompaña cerca de
\(a=t=0\) tiene numerador \(O((|a|+|t|)^2)\):
en izquierda aparece \(t-a\) y cada polinomio derecho
se anula en \(a=t=0\). Con medida
\(|a(a-1)(a-t)|^{-5/3}\), el disco \(|a|\lesssim|t|\)
aporta \(O(|t|^{2/3})\) al reescalar; entre ese disco
y radio fijo queda un mayorante integrable uniforme.
Al infinito, los dos coeficientes acompañantes decaen
como \(|z|^{-3}\). No hay dos colas críticas en el
mismo monomio, por el grado ordinario izquierdo total
\(\le2\). Al sustituir discos de radio R por diámetro
R, para ordinario acompañante \(|z|\le R/2\) la banda
suprimida tiene ancho a lo sumo \(1+|z|\); su integral
armónica es \(O((1+|z|)/R)\). Si \(|z|>R/2\), la
masa acompañante es \(O(R^{-1})\) y el armónico sólo
se integra entre radios comparables. Tras ponderar
la forma, el error \(O((1+\log R+|\log|t||)/R)\)
tiende a cero. No se usa convergencia absoluta antes
de sustraer las colas. El factor de la norma racional
\(1/\sqrt{1+|t|^2+|1-t|^2}\) se aplica a la densidad
ya plegada y es el mismo que para las normas cruzadas.

## Dos normas conocidas y comparación física

La proyección plegada original da \(V_0 I_0+V_1 I_1\),
donde \(I_0\) integra \(K_0\) y \(I_1\) integra \(K_1-K_2\).
Las identidades polinómicas que verifica el certificado
son, con las dos normas cruzadas \(A,B\),

\[
 I_0=\frac23 A+\frac12 B,\qquad
 I_1=\frac43 A-B .
\]

Aquí \(A\) integra \(G\) por el cuadrado de la forma de
C \(-t(1+t)/2+(1-t+t^2)z\), y \(B\) integra
\(G H_{00}|t(1-t)|^2\), ambos con el peso de forma
racional. No se necesitan integrales numéricas de forma
nuevas. Se usan los recintos ya certificados
\(A\in[7082,7284]\) y \(B\in[1815.95,1816.59]\).
El libro mayor de fase de CA coincide **en valor en
el testigo** con el de X/Y, verificado por dos controles
de normalización que no fijan los ordinarios ni la
forma interna. En unidades de \(|\mathrm{prefactor\ CCAA}|\)
el factor de CA es aproximadamente \(-2.344624946\cdot10^9\).
Al proyectar como en CC, CA cae estrictamente en

\[
 (-1.9,-1.8)\,10^{91},\qquad
 X+Y+AA+CC+CA>2.80\,10^{92}
\]

en esa proyección, antes de añadir CCAA, que aporta otro
término positivo. El signo negativo de CA no autoriza
a descartarlo ni a inferir el signo de los demás
soportes. El próximo paso es la otra cara mixta no
cruzada o el empalme en una esquina comparable.

~~~sh
export PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1
base=agents/dot/scripts/opus_b46_su9_neutral_g5_
python "${base}mixed_ca_exterior.py" --check-cuts --check-left --check-shell
python "${base}mixed_ca_exterior.py"
python "${base}common_units.py" --verify-cross --verify-trio --verify-ca --control-units
~~~
