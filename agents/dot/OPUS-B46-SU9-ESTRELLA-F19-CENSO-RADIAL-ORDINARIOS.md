# W18: qué ordinarios compiten en el primer orden radial

#690 · pin físico `8a7f6b8`. En una terna de ramas de
sabores distintos, sólo **17 de las 64** máscaras de
ordinarios pueden contribuir al primer orden con espín
cero: la máscara vacía, las quince de dos ordinarios y
**una sola** de cuatro, CCAA. Los dos pares cruzados
necesitan una corrección normal para llegar a ese orden.
Es un censo de pisos y del empalme líder local, no una
afirmación de no anulación de las 17 contribuciones.

## Pesos exactos

Se toma la terna \(T=(0,2,5)\) y las piernas
\(O=(3,7,11,15,16,17)\). Para cada subconjunto \(M\subset O\)
se usa el corte \(T\cup M\), con la misma cinemática de
referencia, tomando en la derecha el máximo de los pisos de los
cuadros adaptados: el [transporte de PCO](OPUS-B46-SU9-ESTRELLA-F19-BLOQUES-G5.md)
conserva el bloque. Son pisos, no coeficientes: se calculan el
shell de carga izquierda, las sumas PCO realizables con su
complemento derecho y la congruencia por pares de monodromía.
Las dos piernas Ramond \(11,15\) siguen siendo las mismas.

Sea \(n=|M|\) y \(x\) el número de parejas enteras de
\(X=\{3,17\},Y=\{7,16\}\) contenidas en \(M\).
En el censo, el piso izquierdo es \(b_n-x\), con
\[
 b_n=(3/2,1,3/2,2,7/2,5,15/2)_n .
\]
El piso derecho es \(3/2\) si \(n\) es par. Para \(n=1\)
es 2; para \(n=3\) es 2 salvo en \(\{3,11,15\}\) y
\(\{7,11,15\}\), donde es 1; para \(n=5\) es \(x\).
El programa coteja estas fórmulas **máscara por máscara**
contra el motor de pisos, no solamente los histogramas.
Se verificaron los **4096** cortes de las 64 ternas por las
64 máscaras; la tabla es exacta en cada terna.

## Quitar el espín antes de comparar potencias

Si \(q\) es el parámetro normal complejo del colapso,
tras extraer el jacobiano tangencial la densidad es
\(q^{h_L-2}\bar q^{h_R-2}d^2q\), hasta factores regulares
y términos de orden superior. Para un collar de vuelta
angular completa, \(\gamma=h_L+h_R-2\) en
\(|q|^\gamma d|q|/|q|\) no basta. Hay que imponer
\(h_L+k_L=h_R+k_R\), con \(k_L,k_R\) enteros no negativos
de la expansión normal. El primer exponente posible es así
\(\gamma_0=2\max(h_L,h_R)-2\); el primer coeficiente
efectivo aún puede ser cero. No se aplica esta regla de
cancelación a un corte con pérdida angular no compensada.

| Ordinarios | Pesos \((h_L,h_R)\) y multiplicidades | Piso \(\gamma_0\) |
|---:|:---|:---|
| 0 | (3/2,3/2) ×1 | 1 |
| 1 | (1,2) ×6 | 2 |
| 2 | (3/2,3/2) ×13; (1/2,3/2) ×2 | 1 |
| 3 | (1,2) ×8; (2,1) ×2; (2,2) ×10 | 2 |
| 4 | (3/2,3/2) ×1; (5/2,3/2) ×10; (7/2,3/2) ×4 | 1, 3, 5 |
| 5 | (3,2) ×2; (4,1) ×4 | 4, 6 |
| 6 | (11/2,3/2) ×1 | 9 |

De las 17 candidatas a \(\gamma_0=1\), 15 son de espín
cero ya en el líder. En los dos pares cruzados el líder
tiene espín −1 y grado radial cero: no desaparece de la
cota en módulo. Su siguiente término es el que puede
entrar en \(\gamma_0=1\). Ninguna otra **máscara de cuatro**
puede cancelar CCAA en ese mismo orden normal, a exterior
fijo y en este esquema. Esto no separa la contribución
de CCAA de la máscara vacía ni de las quince de dos
ordinarios en la amplitud integrada.

Por la acción \(S_4^3\)
[en módulos](OPUS-B46-SU9-ESTRELLA-F19-PERMUTACIONES-G5.md),
las \(4^3=64\) ternas coloridas están en una sola órbita.
La forma de medida y sus cortes simétricos se transportan
con su jacobiano, sin signo alternante. Si se suman
partes de collar transportadas de un representante, no
hay cancelación de signos **entre copias** por etiquetado;
esto no da el signo de su integral exterior.

## El corte que aparece en el solapamiento X/Y

Para la misma terna, sean \(E_X(R)\) y \(E_Y(R)\) los
collares en que el diámetro de \(T\cup X\), respectivamente
\(T\cup Y\), no supera \(R\) veces el de \(T\).
En coordenadas con diámetro de ramas uno y rama en cero,
\[
 D_R\ \subseteq\ E_X(R)\cap E_Y(R)\ \subseteq\ B_R,
\]
donde \(D_R\) exige diámetro de los siete puntos a lo
sumo \(R\), y \(B_R\) son los cuatro discos independientes.
La primera inclusión compara dos subconjuntos de los
siete; la segunda usa la distancia de cada ordinario a
la misma rama en cero. En particular no se iguala
\(E_X\cap E_Y\) a \(D_R\): no impone las distancias
entre parejas.

El [control por diámetro](OPUS-B46-SU9-ESTRELLA-F19-CCAA-CORTE-CONJUNTO.md)
acota también la integral **en módulo sobre la diferencia**
\(B_R\setminus D_R\), aunque no la norma integral en todo
el espacio. Las sustracciones dejan colas absolutas; los
armónicos restantes se estiman en la banda o con un
competidor grande. Por ello el corte de intersección y
el de diámetro tienen el mismo límite líder CCAA, con
error \(O((1+\log R)/R)\) después de integrar las formas.
Al limitar además el diámetro de la terna a
\(\sigma<\delta/R_0\), la diferencia de los dos
solapamientos homogéneos integrados es
\(O(\delta(1+\log R_0)/R_0^2)\).
Éste es el término de intersección que se resta una vez al
pasar de la suma de indicadores a la unión, **para la
misma densidad líder**, no la identificación integral de
dos aproximantes de costura diferentes.

Para cerrar W18 aún hay que emparejar términos sublíderes
y configuraciones exteriores, incluidas las intersecciones
con **ternas distintas**. Los órdenes relativos de este
censo no descartan cancelaciones de esa suma global.

~~~sh
cd agents/dot/scripts
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 \
  python opus_b46_su9_neutral_g5_ordinary_thresholds.py --all-triples
~~~
