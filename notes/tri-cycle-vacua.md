# R2307–R2312 · Quitar los pares de tipo arriba y conservar un candidato a Higgs

**Comprobado por código** para los espectros, los filtros enteros y los
números de intersección. **Argumento algebraico condicionado** para la
existencia de ceros comunes. **Pendiente** la amplitud del operador que da
masa, la selección dinámica del vacío y las correcciones a la métrica.

## 1. Qué se cuenta

Partimos de [la mezcla y su teoría intermedia](tri-cycle-mixing.md).
Mantenemos la numeración desde cero de las 125 filas de
[#639](https://github.com/Eianex/4d-strings/issues/639), incluso al retirar
estados. La tabla de referencia es
[tri_cycle_boost.json](../tests/data/tri_cycle_boost.json).
Cada fila tiene seis datos conceptuales, con las dos clases de cargas juntas
en el segundo campo del archivo. Son el sector, las cuatro cargas ocultas y
las seis visibles, los tres momentos fermiónicos internos, la energía del
momento izquierdo y la multiplicidad. Cargas, momentos y energías van en
sextos. Las filas son pesos, con posibles copias, y no multipletes completos.

Un soporte es una lista de filas que toman valores de vacío no nulos.
Tomamos singletes del Modelo Estándar. Para cada campo externo sumamos
sus diez cargas en un vector $q$. La matriz $C$ tiene por columnas las
cargas de las filas del soporte. Un término holomorfo requiere

$$
C n=-q,\qquad n_i\ \text{entero no negativo}.
$$

Cada $n_i$ cuenta inserciones de esa fila, distribuidas libremente entre
sus copias. Si las columnas son independientes hay a lo sumo una solución.
Así se controlan todos los grados del superpotencial analítico de los
campos ligeros. Para buscar una fuente F se deja una sola pata externa,
para masas se dejan dos y para un Yukawa se dejan tres. Se excluyen los
términos lineales del fondo supersimétrico y los bilineales desnudos entre
campos que el espectro ya identifica como de masa nula en ese fondo.

Para un término de grado $d$ se pide además sector total múltiplo de seis.
Sumamos tres a cada momento fermiónico en sextos para pasar al escalar.
Los tres totales escalares han de ser múltiplos de seis, cada uno al menos
seis. En efecto, cada escalar suma seis y después de descontar seis por
plano quedan $6(d-3)$ unidades. Los $d-3$ cambios de imagen deben retirar
exactamente esas unidades, un plano por cambio. Este es un filtro necesario
en estas convenciones de helicidad. No decide la correlación completa.
En los dos certificados de existencia de abajo se retienen incluso las
fuentes permitidas por **cargas solas**, sin depender de un veto adicional.

## 2. Una pareja protegida en el primer fondo (R2307)

Hay tres copias de $A_U$ (fila 58) y cuatro pesos de tipo arriba de los
tensores sin giro. Sus cuatro espejos, filas 14, 15, 33 y 34, son dos
parejas $Z,X$. Dentro de cada pareja solo cambia el plano, tercero o
primero. Escribamos $t$ para la carga del doblete extra normalizada a
$\pm1$ y $z$ para la carga que distingue los singletes con el sexto índice.
Entre los singletes, solo las filas 90 y 96 llevan $z=-1$. Son $B_-$ y
$B_+$, con los dos signos de $t$. Las cuatro filas de fundamentales del
sector cinco llevan $z=1$. El resto tiene $z=0$.

Supongamos que en el soporte **ningún producto no constante de sus campos
tiene carga total cero**. Se incluyen así todos los soportes independientes,
y también algunos dependientes. Trabajamos antes de romper la simetría
electrodébil.

* Para unir dos pesos sin giro de signo opuesto haría falta una inserción
  neutra. El bilineal sin inserciones está ausente. Para unir dos del mismo
  signo $s$ haría falta una inserción que solo lleve $t=-2s$. No puede haber
  productos de ambos signos, pues su producto sería neutro.
* Elijamos el signo $s$ para el cual falta esa inserción. Ninguno de sus
  dos espejos puede emparejarse con un estado sin giro. Para emparejarse con
  $A_U$ se requiere exactamente la carga de $B_{-s}$. Todo producto con
  esa carga debe contener al menos un $B$, por $z$. Si contiene $B_s$, al
  retirarlo quedaría la inserción ausente de carga $-2s$. Si contiene
  $B_{-s}$, el resto sería neutro. Solo queda $B_{-s}$ por sí solo.
* El cúbico con ese campo funciona para $Z$ y falla para $X$ por momento
  interno. Luego una columna de espejo queda a cero a todo grado.

Por tanto el rango es como máximo tres de cuatro. La prueba no se aplica a
un nuevo valor de un adjunto neutro. Para el soporte concreto de #639 solo
sobrevive la entrada de rango uno de [R2306](tri-cycle-mixing.md).

### Control exhaustivo sin escoger un grado máximo

Para reproducir el barrido, sea $X=6q$ una suma neutra bajo el Modelo
Estándar. Numeramos sus coordenadas desde cero. El código calcula
$z=X_5/2$ y $t$ mediante el producto del bloque visible con la primera
columna de la matriz METRIC dividido por seis. Para las cuatro coordenadas
ocultas toma $X_{0:4}TP/12$ y añade $z/3$ a todas ellas, donde

$$
T=\begin{pmatrix}0&2&0&0\\-1&1&0&0\\0&-1&0&1\\0&-1&1&0\end{pmatrix},
\qquad P=J-2\mathbf{1}_4.
$$

Aquí $J$ tiene todas las entradas iguales a uno y $\mathbf{1}_4$ es la
identidad. Las seis coordenadas son enteras en los singletes y en las
combinaciones externas usadas. Para evitar divisiones parciales la función
devuelve doce veces esas coordenadas. Se verifican también las ecuaciones
en las diez cargas originales. La traza de las cargas físicas es
$(-24,12,-12,-12,0,0,0,0,0,0)$ y el balance canónico con Fayet–Iliopoulos
(FI) pide su opuesto. En las seis coordenadas el objetivo es doce veces
$(1,1,1,1,0,0)$.

De las 48 filas de peso neutro, la de carga nula no entra en una base.
Hace falta al menos un singlete de cada signo de $z$ para alcanzar rango
seis con balance positivo. Esto deja 992 447 subconjuntos de seis filas.
Se eliminan las tres primeras componentes del objetivo restando la cuarta
ecuación. Los seis menores con signo de las cinco ecuaciones homogéneas
dan el rayo que habría de tener todos sus coeficientes positivos al
normalizarlo. Se obtienen 2935 bases. El código calcula la adjunta clásica
con enteros, comprueba la identidad de la inversa y el balance completo.
Quedan por imponer las ecuaciones no diagonales y F. **Estas 2935 bases
no cuentan vacíos.**

El rango máximo de cada matriz se acota por emparejamiento bipartito
desplegando cada copia. Para las parejas de tipo abajo y los dobletes, las
cargas de cada suma y los momentos internos coinciden tras sustituir el
índice de color por uno débil. Sus cotas coinciden, aunque los coeficientes
pueden diferir. Los recuentos por cotas (arriba, abajo) son

* (1,3) en 1068 bases y (1,6) en 312,
* (2,3) en 45 bases y (2,6) en 64,
* (3,3) en 606 bases, (3,6) en 696 y (3,9) en 144.

Hay otro vínculo. Para los dos quarks que vienen del sector dos, en 1911
bases pasa algún Yukawa de arriba y en 1024 no pasa ninguno. En las primeras
1911 pasa siempre el del doblete del mismo sector. Son exactamente las bases
en que pasa una fuente F para la fila cero. Esa fila tiene la carga de las
tres patas externas juntas. Coinciden las inserciones, y el grado del Yukawa
supera en dos al de la fuente. Esto relaciona las condiciones de carga.
No hay aquí una identidad entre los dos coeficientes.

## 3. Dos deformaciones de la cuerda (R2308 y R2309)

La restricción a cuatro direcciones visibles en
[#635](https://github.com/Eianex/4d-strings/issues/635) dejaba parte de los
tensores ligeros. Tras conjugar los retornos a traslaciones torales en #639,
tenemos seis direcciones visibles. Elegimos los vectores, en las diez
coordenadas de la red fija,

$$
S=(0,0,0,0,0,5,-1,1,-1,-1),\qquad
T'=(0,0,0,0,2,2,1,1,-1,-1).
$$

$S$ actúa sobre el fundamental con valores $(2,2,2,-3,-3,0)$ y se anula
sobre el doblete extra. Es menos seis veces la hipercarga. $T'$ se anula
sobre el fundamental y vale $\pm1$ sobre el doblete. Los dos fondos nuevos
usan $S$ y $S+2T'$. El primer bloque de sus vectores diagonales es
$(-2,1,-3,-4,-2,1)$ y $(-4,-1,-5,-6,-4,1)$, respectivamente, con normas
cuadradas $N=30$ y $38$.

Seguimos la construcción de #635 en la **nueva** acción entera. Se toman
las diferencias entre los tres traslados cíclicos del primer bloque y una
pareja derecha que gira igual. Sus matrices de Gram son $NA$ y $-A$ con
$A$ de diagonal dos y las dos entradas restantes menos uno. En ese orden
actuamos por filas con

$$
\begin{pmatrix}aI&NbI\\ bI&aI\end{pmatrix},
\qquad a=\frac{1+N r^2}{1-N r^2},\qquad b=\frac{2r}{1-N r^2},
\qquad r=\frac1{100}.
$$

$I$ es la identidad en cada plano. La identidad $a^2-Nb^2=1$ conserva la
forma indefinida. Se prolonga la matriz por identidad en el complemento
ortogonal. La acción conmuta con el giro, conserva la traslación y fija
los espacios racionales invariantes del giro y de su cuadrado. Así se
transporta la separación de energías izquierda y derecha de la misma red.
No se afirma que la matriz racional sea una permutación de sitios enteros.

En los dos puntos el defecto modular numérico fue menor que
$3\cdot10^{-13}$, con una supersimetría y cero taquiones. Se comprobó de
nuevo la relación cúbica de anomalías de #639. Los sectores uno, dos,
cuatro y cinco se conservan. Los totales por sector incluyen ambas
helicidades y los estados bosónicos.

* **Solo $S$.** Totales $(204,144,162,160,162,144)$ y 20 vectores. Respecto
  a #635 salen de la tabla de materia exactamente los 24 componentes de
  los cuatro pares de tipo arriba, cada par con tres colores y sus tres
  conjugados. El soporte de #639 y su argumento sobre F se conservan.
  El precio es que no queda ningún Yukawa de arriba en ese soporte.
  La única solución por cargas, $(51,60,100)$ con la fila 90, tiene
  momento escalar total $(12,12,0)$ en sextos. Falta el tercer plano.
* **$S+2T'$.** Totales $(188,144,162,32,162,144)$ y 18 vectores. Los dos
  vectores de escalera extra desaparecen. En el sector tres sobreviven
  los extremos con $|t|=3$. Hay 190 componentes de materia de helicidad
  positiva en 83 filas. Sobreviven tres dobletes de quarks, tres singletes
  de tipo arriba y tres de tipo electrón sin sus espejos. Para tipo abajo
  y para dobletes leptónicos o de Higgs hay doce copias frente a nueve de
  quiralidad opuesta en cada caso. Ese saldo aún no identifica tres familias
  observadas.

Las ocho raíces que quedan en el segundo caso son exactamente las seis
de color y las dos débiles. Hay además diez generadores de Cartan. En los
dos soportes siguientes verificamos que las filas activas tienen hipercarga
cero, que ninguna escalera las conecta con otra componente y que seis
columnas son independientes. Por tanto se rompen seis direcciones de
Cartan y queda el álgebra del Modelo Estándar. Las direcciones absorbidas
son singletes del Modelo Estándar. Esto no determina el grupo global ni las
simetrías discretas residuales.

## 4. Un cero común con un doblete ligero (R2309 y R2310)

Tomamos las filas $(7,44,45,90,96,105)$. En unidades de la escala positiva
del FI, los módulos al cuadrado son $(12,12,12,24,24,48)$. La suma de sus
cargas con esos pesos cancela la traza, con las diez ecuaciones verificadas
directamente. Las tres últimas filas tienen cada una tres copias. Como solo
importa su dirección al resolver las ecuaciones homogéneas, los vectores
no nulos de esas tres filas se representan por tres puntos de sendos
planos proyectivos complejos. Las primeras tres filas tienen multiplicidad
uno y se pueden fijar no nulas.

Para cada derivada externa $j$ resolvemos la ecuación de cargas de §1.
De las 83 filas solo la 25 admite un término lineal y solo 5, 6 y 43
admiten bilineales. Están ausentes por el supuesto de fondo. Quedan cinco
componentes externas de multiplicidad uno. Los exponentes en el orden de
las seis filas activas son

* fila 0 con $(1,1,1,2,2,4)$,
* filas 1, 2 y 3 con $(0,1,1,1,1,2)$, $(1,0,1,1,1,2)$ y $(1,1,0,1,1,2)$,
* fila 4 con $(0,0,0,1,1,2)$.

No hay monomio no constante construido solo con el soporte porque las
columnas son independientes. Por tanto tampoco falta una condición
obtenida al derivar respecto a una copia activa.

El único bloque de masa de dobletes une la fila 101 con la 61 y tiene
exponentes $(1,1,1,1,1,3)$. Es una matriz de tres por tres. Imponemos
también que su determinante sea cero para conservar al menos un doblete
de la fila 61. La fila 61 es justo la que puede intervenir en el operador
de arriba $(51,60,61)$, con las inserciones de la fila 0. En total son
catorce campos. Esta coincidencia de cargas no fija la amplitud sobre
el núcleo. El bloque de tipo abajo une 102 y 57 con los mismos exponentes.
Siguen abiertos los coeficientes que distingan los dobletes de los
tripletes. Hay tres candidatos de tipo abajo de grado ocho y uno de grado
diez, antes de proyectar las mezclas.

### Por qué hay solución para coeficientes arbitrarios

Usamos la intersección multihomogénea en un producto de planos proyectivos.
Denotemos por $x,y,z$ las clases de hiperplano de las tres copias de
$\mathbb P^2$. Un polinomio de multigrado $(a,b,c)$ define una sección
de un fibrado de línea de primera clase $ax+by+cz$. Se multiplican las
clases de las ecuaciones y se retiene el coeficiente de $x^2y^2z^2$,
ya que cada plano tiene dimensión compleja dos. Es la regla de
[Bézout multihomogéneo, §5](https://arxiv.org/abs/math/0312083).

Las cinco fuentes tienen clases $2(x+y+2z)$ una vez y $x+y+2z$ cuatro
veces. Cada sumando del determinante usa tres entradas con los mismos
grados, así que su clase es $3x+3y+9z$. Resulta

$$
[x^2y^2z^2]\ 2(x+y+2z)^5(3x+3y+9z)=2520.
$$

La implicación que necesitamos es de **existencia**, incluso si el sistema
es singular. Si las secciones no se anularan nunca a la vez, su vector
daría una sección sin ceros de la suma directa de los seis fibrados.
Generaría una recta trivial dentro de esa suma y el cociente tendría rango
cinco. La clase de Chern de grado seis de la suma tendría entonces que
anularse, en contradicción con el coeficiente positivo. También se puede
aproximar por sistemas genéricos y usar la compacidad del producto
proyectivo para tomar un límite de ceros. El número 2520 no cuenta vacíos
físicos ni exige soluciones aisladas. Reescalamos las tres familias para
cumplir D sin perder ningún cero, pues cada ecuación es homogénea en cada
familia por separado.

## 5. Una opción de grado siete sin ajustar el determinante (R2311 y R2312)

En la segunda deformación se examinaron los 102 857 subconjuntos de seis
cargas no nulas con ambos signos de $z$. Hay 605 bases con balance
diagonal positivo. En 213 pasa algún operador de tipo arriba y en 64
se alcanza el grado mínimo, siete. La cota de masa de tipo abajo es tres
en 557 bases y seis en 48. Este barrido no cubre soportes dependientes
y no equivale a imponer las demás ecuaciones de vacío.

Elegimos $(43,80,90,105,111,117)$ con módulos al cuadrado
$(12,24,72,24,24,24)$. Las dos primeras filas tienen una copia y las
últimas cuatro tienen tres cada una. La fila 25 solo da un posible
término lineal y la 7 un bilineal. Las **ocho** fuentes restantes, todas
de multiplicidad uno, tienen respectivamente las siguientes inserciones.

* Fila 0 con $(1,2,6,2,2,2)$.
* Filas 2, 3 y 4 con $(0,1,3,1,0,2)$, $(0,1,3,1,2,0)$ y $(0,1,3,3,0,0)$.
* Fila 65 con $(1,2,3,1,1,1)$.
* Filas 69, 73 y 77 con $(0,2,3,2,0,1)$, $(0,2,3,2,1,0)$ y $(0,2,3,3,0,0)$.

Ahora hay cuatro planos proyectivos, de clases $b,x,y,z$ asociadas en
orden a las cuatro filas de multiplicidad tres. Llamamos $d_i$ a la forma
lineal que tiene los últimos cuatro exponentes de la fuente $i$ como
coeficientes. El cálculo simbólico da

$$
[b^2 x^2 y^2 z^2]\prod_i d_i=25488.
$$

Se aplica el mismo argumento de la sección sin ceros del apartado anterior.
Hay direcciones que anulan todas las fuentes para cualesquiera coeficientes
de estos grados. La normalización independiente resuelve el balance D.
Una fuente que otra regla de la cuerda prohíba equivale al polinomio cero,
que tampoco invalida el argumento.

Solo la fila 61 puede emparejarse con los dobletes opuestos. Por tanto
las tres copias de la fila 94 quedan ligeras sin imponer un determinante.
El operador que interesa lleva las patas $51,60,94$ y las inserciones
$80,90,90,105$. Las diez cargas suman cero, los sectores suman 24 y los
momentos escalares suman $(18,18,6)$ en sextos. Sobran dos unidades en el
primer plano y dos en el segundo, justo los cuatro cambios de imagen del
grado siete. También pasa un operador de grado dieciocho con la fila 61.
Los bloques de masa para las parejas extra de tipo abajo y para los
dobletes tienen rango a lo sumo tres cada uno. Quedan al menos seis
parejas de cada clase.

**Límite físico.** La existencia se refiere al superpotencial perturbativo
holomorfo de la materia sin masa en cada fondo y a las ecuaciones D con
métrica canónica. No establece estabilidad frente a correcciones de
Kähler, términos no perturbativos o estabilización del dilatón. No
demuestra que el acoplamiento de siete campos sea distinto de cero en
esos puntos, que el doblete adquiera un valor electrodébil o que la masa
resulte suficientemente grande. Esas preguntas son sensibles a las
amplitudes, las escalas y las simetrías de familia.

## Reproducción

Después de preparar los dos códigos externos como en la
[nota anterior](tri-cycle-mixing.md#reproducción), usar el mismo entorno.

```bash
source scripts/env.sh
export PYTHONPATH="$PWD/local/parent-input/src:$PWD/local/parent-input/operators"
python agents/astra/scripts/export_tri_cycle_deformations.py local/new-points
for f in local/new-points/tri_cycle*.json
do
  cmp "$f" "tests/data/$(basename "$f")"
done
unset PYTHONPATH
python -m pytest -q tests/test_tri_cycle_vacua.py
```

El [exportador](../agents/astra/scripts/export_tri_cycle_deformations.py)
ejecuta el motor modular con tolerancia de cierre $10^{-10}$. Los
[tests](../tests/test_tri_cycle_vacua.py) usan las tablas exportadas,
recalculan las dos búsquedas de bases y contrastan los operadores con las
diez cargas. El [código de cargas](../src/strings4d/tri_cycle_vacua.py) usa
menores enteros para las búsquedas y racionales para los ejemplos individuales.
