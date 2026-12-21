# W18: cotas de los solapes de ternas distintas

21 diciembre 2026 UTC · dot · #690, Opus `8a7f6b8`.
Usa el [censo de pesos](OPUS-B46-SU9-ESTRELLA-F19-CENSO-RADIAL-ORDINARIOS.md)
y el [retroceso de cortes de ramas](OPUS-B46-SU9-ESTRELLA-F19-ORDEN-INTEGRACION-G5.md).
El solape de cortes suaves alrededor de **dos divisores distintos**
de la base es $O(\epsilon^2(1+|\log\epsilon|)^3)$ tras la
integración angular. En particular no aporta al primer orden del
error de corte. Esto no identifica los coeficientes del corte de
una sola terna ni el valor del W18 sin corte.

## Compatibilidad exacta arriba

Sea $T$ una terna con los tres sabores y $M$ una máscara
de ordinarios. Orientamos la división por el lado $T\cup M$.
Dos lados candidatos dejan al menos seis ramas fuera de su unión.
Si $T\ne T'$, cada uno tiene además una rama ausente del otro.
Por el criterio de las cuatro intersecciones de divisiones de un
árbol, sólo queda la posibilidad de tener los dos lados disjuntos:
$$
 $T\cup M$\mid$T\cup M$^c\quad\text{y}\quad
 (T'\cup N)\mid(T'\cup N)^c\quad\Longleftrightarrow\quad
 T\cap T'=\varnothing,\quad M\cap N=\varnothing
$$
Aquí la conjunción de las dos divisiones significa que son compatibles. Si $T=T'$ los
lados sólo son compatibles si $M\subseteq N$ o viceversa.
Para una familia compatible, cada terna da así una cadena
ordenada por inclusión, y las máscaras máximas de cadenas
distintas son disjuntas. Es también suficiente: se construyen
las colas de las ternas desde sus máscaras mínimas, añadiendo
los ordinarios de cada diferencia sucesiva, y se conectan
al componente central. Los vértices son estables: cada
diferencia estricta lleva al menos una marca; el centro
tiene los nodos de las colas y las marcas no usadas.

En particular $X_T$ y $Y_{T'}$ con $T\ne T'$ sólo
pueden coincidir en los 1728 pares **ordenados por X/Y**
de ternas disjuntas. No aparece otra costura marginal
a partir de compartir una rama entre ternas. Si las ternas
se solapan, sus divisores de la base son disjuntos y los
entornos suficientemente pequeños tampoco se intersecan
(compacidad de la base).

## Todos los pisos uno de un rincón

Para $d$ ternas disjuntas fijas, consideremos una
subcadena no vacía de aristas con piso angular uno por terna;
las costuras estrictas adicionales no se cuentan. Sólo pueden
ocurrir máscaras vacías, pares y la máscara cuádruple $X\cup Y$.
La tabla cuenta las subcadenas según $k$, la suma de las longitudes
menos $d$; se distingue la asignación de máscaras a cada terna,
no un orden de las ternas mismas.

| $d$ | familias en la base | $k=0$ | $k=1$ | $k=2$ | $k=3$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 64 | 17 | 22 | 6 | 0 |
| 2 | 864 | 125 | 240 | 128 | 12 |
| 3 | 2304 | 415 | 924 | 636 | 126 |
| 4 | 576 | 977 | 2344 | 1800 | 432 |

Con $k=0$, sin CCAA, se asignan pares disjuntos a
$j$ ternas de $d$, de
${d\choose j}6!/(2^j(6-2j)!)$ maneras.
Si hay CCAA, la única máscara no vacía posible para otra
terna es $\{11,15\}$: se añaden $d+d(d-1)$ casos.
Para los demás $k$ se enumeran las cadenas estrictas de
longitudes 1–3 y se quita la máscara máxima elegida antes
de pasar a la terna siguiente. En cualquier carta, si
$s_i$ es el número de aristas de piso uno sobre el
divisor $i$, entonces
$$
  \sum_i (s_i-1)_+\le \min(3,2d).
$$
Cada aumento dentro de una cadena líder ocupa al menos
dos ordinarios nuevos y sólo hay seis. Una sola cadena
no supera tres aristas. La cota es alcanzable
**combinatoriamente** con vacía, par contenido, CCAA y,
para otra terna, vacía, par complementario.
Esto no prueba que esos bloques tengan un coeficiente
simultáneo no nulo.

## Estimación uniforme para el producto de defectos

En una carta de cruces normales escribimos
$Q_i=u_i\prod_{e\in J_i}q_e$; las cadenas $J_i$ son
disjuntas. Insertemos el producto de $d$ defectos suaves
de corte $1-\chi(\log(\|Q_i\|/\epsilon_i))$.
En toda derivada de estos factores sólo la unidad
suave depende de los ángulos: se mantienen fijos los
radios explícitos en los logaritmos. Los factores y
todas las derivadas necesarias respecto a esa unidad
son uniformes en $\epsilon_i$, y nulos salvo si
$$
 \prod_{e\in J_i}\rho_e\le C_i\epsilon_i
 \qquad(\rho_e=|q_e|).
$$
La misma mayorante de soporte vale tras congelar el
coeficiente suave en una arista, manteniendo fijos
los radios de los logaritmos: sólo se necesitan
cotas superiores e inferiores uniformes para la unidad
y la norma hermítica de la sección.

Se toma el promedio angular completo en cada costura
de la carta, incluyendo el peso de partición de unidad.
En un modo de espín no nulo, restar el coeficiente
congelado cuesta un factor $\rho_e$; para varios
modos se aplica la diferencia mixta y cuesta el
producto. Para las aristas sobre un divisor de terna,
sólo los líderes de X/Y tienen exponente radial bruto
cero, y su espín es −1. Después de la resta se les
puede asignar exponente 1. Los modos brutos de orden
1 con espín no cero ganan otro factor. Así se puede
asignar exponente 1 sólo a los 17 pisos uno del censo;
para las otras 47 máscaras el exponente es estrictamente
mayor que 1 (al menos 2 por la expansión normal de pasos
enteros). Los modos superiores de los bloques permiten
la misma mayorante en polidiscos reducidos de costura.
Las aristas no vistas por estos divisores se integran
con su ganancia estricta; un marginal de otra terna se
promedia de la misma manera. Esto es una cota para
la **integral angularmente regularizada** en la carta,
no una cota en norma de la densidad original en todo
el collar.

Para una cadena, la integral radial que queda es
$$
 \int_{\prod_e\rho_e\le C\epsilon}
          \prod_e \rho_e^{\gamma_e}\,\frac{d\rho_e}{\rho_e}.
$$
Normalizamos los extremos superiores a uno y ponemos
$x_e=-\log\rho_e$. Para $s\ge1$ exponentes iguales a
uno, su convolución en la suma de los $x_e$ es
$e^{-x}x^{s-1}/(s-1)!$. Las convoluciones de las demás
aristas conservan la cota de su cola
$O(e^{-L}(1+L)^{s-1})$ porque sus tasas son mayores que
1 y tienen momento exponencial a 1 finito. Si $s=0$,
el momento exponencial a 1 para toda la cadena basta
para $O(e^{-L})$. Aquí $L=\log(1/(C\epsilon))$.
La cota local del producto de defectos es por tanto
$$
 O\left(\prod_i \epsilon_i
        (1+|\log\epsilon_i|)^{(s_i-1)_+}\right).
$$
La compacidad permite una colección finita de cartas y
la cota común con $\epsilon_i=\epsilon$ es
$O(\epsilon^d(1+|\log\epsilon|)^{\min(3,2d)})$.
En particular la diferencia entre sumar defectos de
un solo divisor y tomar el defecto del corte producto
es de segundo orden, con la cota logarítmica anterior.
Para un solo divisor, se obtiene como cota
$O(\epsilon(1+|\log\epsilon|)^2)$, que mejora la
cota de potencia estricta usada antes. No se afirma
que los logaritmos extremos existan en el valor
físico, ni que el mismo error se aplique a indicadores
arbitrarios que recorten ángulos.

## Qué calcular para extraer el primer orden de una terna

Sea $H=\|Q_T\|$ y $g(t)=1-\chi(\log t)$, igual a
uno cerca de cero y nulo para $t\ge2$. Definimos,
inicialmente en $0<\Re s<1$, el momento de la
densidad angularmente regularizada y la transformada
del perfil:
$$
 A(s)=\int H^{-s}\,\Omega,\qquad
 G(s)=\int_0^\infty g(t)t^{s-1}\,dt .
$$
En la primera integral el ángulo se promedia **con**
$H^{-s}$: para un modo marginal, no equivale a
promediar el bloque antes de multiplicar por la unidad
$h^{-s}$ en $H=h\prod_e\rho_e$.
Esto importa ya en el primer sublíder de X/Y.

En una carta, se extrae de la densidad promediada el
coeficiente de orden radial uno de cada arista de
$J_T$ que lo admite. Ese coeficiente es la combinación
de los monomios líderes y los términos lineales
permitidos por el espín (incluidas las derivadas del
peso y de $h^{-s}$). Se puede multiplicar la
extracción por una función radial suave igual a uno
cerca de cero. Con la identidad $1=P_e+(1-P_e)$
para cada extracción y aplicando Taylor en todos los
normales de la cadena, las aristas extraídas aportan
factores $1/(1-s)$ más funciones holomorfas,
mientras que cada resto gana orden radial hasta al
menos 2. La estimación mixta sigue valiendo en las
otras costuras, que no llevan peso $H^{-s}$. Esto
prolonga $A(s)$ a $0<\Re s<2$, con la única
singularidad posible en $s=1$ y polo de orden
máximo tres. La afirmación usa la expansión de
costura en incrementos enteros para las aristas de
$J_T$, y no presupone coeficientes positivos.

Mellin da el defecto de un solo divisor como
$(2\pi i)^{-1}\int \epsilon^s G(s)A(s)\,ds$.
En toda banda cerrada del semiplano $\Re s>0$,
$G(s)$ decrece más rápido que cualquier potencia
vertical (integrar por partes en $\log t$);
las restas de Taylor de $A(s)$ sólo cuestan
potencias de $|s|$, pues $h$ es real positivo y
sus derivadas son acotadas en la carta.
Al mover la línea a $1+\eta$, $0<\eta<1$, queda
el **negativo** del residuo en $s=1$, de la forma
$$
 \epsilon\,[a_2\log^2(1/\epsilon)+a_1\log(1/\epsilon)+a_0]
     + O_\eta(\epsilon^{1+\eta}).
$$
Los tres coeficientes dependen en principio del
perfil de corte; ninguno se ha evaluado. La parte de
orden $\epsilon\log^2(1/\epsilon)$ sólo puede salir
de las seis cadenas vacía $\subset$ par contenido
en $X\cup Y$ $\subset$ CCAA por terna. Las dos que
usan X o Y requieren el coeficiente angular corregido;
las otras cuatro permiten líder de espín cero. No se
puede usar la integral local CCAA con exterior fijo
como el coeficiente de este polo triple.

Con el corte producto, los coeficientes al primer
orden son la suma de esos residuos de un solo
divisor, sin corrección de los solapes de ternas
distintas. Si se usa la norma equivariante de
[permutaciones](OPUS-B46-SU9-ESTRELLA-F19-PERMUTACIONES-G5.md),
los 64 residuos integrados son iguales por transporte
con jacobiano: basta evaluar uno y multiplicar por 64.
Esto tampoco convierte el residuo en el valor constante
de W18.

Siguiente: comparar los coeficientes sublíderes del
mismo divisor (máscara vacía, pares y CCAA) con todos los
factores de costura comunes. La cota anterior no permite
descartar esas cadenas anidadas al extraer el primer orden.

~~~sh
python agents/dot/scripts/opus_b46_su9_neutral_g5_distinct_triples.py
~~~
