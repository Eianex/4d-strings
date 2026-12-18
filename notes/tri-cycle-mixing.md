# R2304–R2306 · Cómo se rompe la igualdad de las masas

**Álgebra simbólica en R2304, espectros calculados y comprobaciones enteras en
R2305, argumento físico de árbol en R2306.** Continuación de
[R2303](tri-cycle-cubic.md). Se mantiene la helicidad positiva. Las etiquetas
de las partículas son las conjugadas de la convención habitual de mano izquierda.

La pregunta es si una mezcla que antes producía masas por parejas permite
ahora una masa aislada. Hay que separar tres operaciones. Primero se retiran
las combinaciones que ya tienen masa al separar las fuerzas. Después se
comprueba si el acoplamiento entre las restantes puede anularse por simetría.
Finalmente se necesita un doblete ligero que desarrolle un valor de vacío.
Aquí resolvemos las dos primeras preguntas en ejemplos precisos. La última
requiere dinámica adicional.

## 1. Los dos tensores en la misma matriz (R2304)

Sean $V$ y $W$ los espacios fundamentales de seis y dos componentes.
Llamamos $A_i$ a las tres copias de $\Lambda^2 V^*$ del sector dos y $B_j$
a las tres de $V^*\otimes W$ del sector cuatro. Los planos primero y tercero
dan $X,Z$ en $\Lambda^3 V\otimes W$. El segundo da, entre otros campos, el
adjunto $S$ sin traza que actúa en $V$. Tomamos nulo el adjunto de $W$ por
ahora. Escribimos $\epsilon$ para la forma alternante con $\epsilon_{12}=1$.

El primer cúbico contrae los dos índices inferiores de $A_i$ y el índice
inferior de $B_j$ con los tres superiores de $Z$, y los dos índices de $W$
con $\epsilon$. Su matriz familiar es $G_{ij}$. Para el segundo, sea $g$
el coeficiente sin giro y $S^{[3]}$ la suma de las acciones de $S$ en
cada uno de los tres índices. La contracción es

$$
g\,\epsilon_{\alpha\beta}\,
\mathrm{vol}(X^\alpha\wedge S^{[3]}Z^\beta).
$$

La forma volumen toma el coeficiente de la base ordenada de seis índices.
Por traza nula se puede mover $S$ al otro tensor con signo opuesto.
Al permutar $X,Z$ cambian además el signo de las dos ternas y el de
$\epsilon$. El resultado es antisimétrico, como el vértice de corrientes.
Los tres momentos fermiónicos de los planos suman $(-3,-3,-3)$ en sextos.
En el modelo sin deformar las corrientes de los dos sectores impares del
retorno y las del sector par se relacionan por este conmutador. La sección
siguiente comprueba la acción de la raíz en la teoría intermedia.

### Masas y signos

Ponemos $S=\mathrm{diag}(c,c,c,w,w,s)$ con $s=-3c-2w$. Los tres primeros
índices son de color, los dos siguientes débiles y el último es singlete.
Una terna con el último índice y una pareja $ab$ de los otros cinco tiene
autovalor igual a la suma de las tres entradas. Denotamos por $Q$ la pareja
color-débil, por $U$ la de dos colores y por $E$ la de dos débiles.

$$
\lambda_Q=c+w+s,\qquad \lambda_U=2c+s,\qquad \lambda_E=2w+s.
$$

La terna complementaria da el negativo. Tomamos como dual de cada terna el
complemento con el signo que da volumen positivo al escribir el dual primero.
Para $c=-2$, $w=1$, $s=4$ salen $3,0,6$. En cada tensor de cuarenta
componentes quedan doce con valor cero, veinticuatro con valor absoluto
tres y cuatro con valor absoluto seis. Coincide con la
[deformación de cuerda de #635](https://github.com/Eianex/4d-strings/issues/635).

Sean $v$ las dos columnas de valores del sexto índice de $B$ y $h$ las
dos columnas análogas del doblete débil candidato a Higgs. Cada columna
tiene tres componentes familiares. Para $m=g\lambda$ la matriz de masa
por peso, con filas $(A, X^\vee,Z^\vee)$ de tamaños $3,2,2$ y columnas
$(X,Z)$ de tamaños $2,2$, es

$$
M(m)=\begin{pmatrix}
0&Gv\epsilon\\
0&m\epsilon\\
-m\epsilon&0
\end{pmatrix}.
$$

El signo del último bloque incluye el intercambio de índices del doblete.
Con $m\ne0$ tiene rango cuatro. Una fila ligera, escrita como columna para
dar sus coordenadas, es $(a,-(Gv)^T a/m,0)$ con $a$ libre. Usamos el
núcleo de la **traspuesta**, porque el superpotencial es holomorfo.
Se normaliza con la métrica cinética después de restringirlo. Si $m=0$ y
$r$ es el rango de $Gv$, quedan $7-r$ filas y $4-r$ columnas. El saldo
siempre es tres. Las columnas sobrantes son estados físicos que hay que
seguir contando.

### El doblete absorbido y el que sí acopla

Denotemos por $\sigma$ la componente del adjunto que reemplaza el último
índice débil por el sexto. La matriz entre las filas $Q$ y $U$ es

$$
Y=\begin{pmatrix}
0&0&Gh\epsilon\\
0&0&g\sigma\epsilon\\
(Gh\epsilon)^T&-g\sigma\epsilon&0
\end{pmatrix}.
$$

Si ambos autovalores son no nulos, ninguna fila ligera lleva $Z^\vee$ y
el vértice proyectado se anula. Si $\lambda_Q\ne0$ y $\lambda_U=0$, las
dos columnas de $Z_U^\vee$ sobreviven y son las únicas a las que se acopla
un $Q$ ligero. La restricción a esas columnas da

$$
Y_{\rm ligero}=G\left(h-\frac{\sigma}{\lambda_Q}v\right)\epsilon.
$$

Una transformación de gauge rota simultáneamente $h$ en $-v$ y $\sigma$
en $w-s$. Como $\lambda_Q+\lambda_U=s-w$, esa dirección se anula
exactamente. Si se incluyera solo el primer cúbico se atribuiría una
masa espuria al modo absorbido. La prueba simbólica verifica la fórmula
para entradas libres y ejemplos complejos de rangos cero, uno y dos.
El rango es invariante ante cambios de base cinéticos invertibles. Las
masas numéricas necesitan esa normalización. La igualdad por parejas de
R2303 usaba una proyección común que aquí ya no se cumple.

## 2. Reconstruir primero la teoría de orden tres (R2305)

Usamos la base de diez cargas de [#639](https://github.com/Eianex/4d-strings/issues/639).
Si $\theta$ genera el giro de orden seis, podemos imponer primero
$\theta^2$ y después la proyección restante de orden dos. Al elevar al
cuadrado duplicamos también la traslación y los ángulos fermiónicos,
conservando la entrada entera $-1$ que afecta al espinor. La red fija
intermedia tiene doce coordenadas. Proyectamos sus cargas sobre las diez
finales mediante el cambio de base calculado con la forma de la red.

Comparamos los nueve pares de giros e inserciones intermedios con los
nueve pares de índices pares del cálculo de orden seis. La comparación
es de todos los coeficientes **sin masa**, con sus cargas, momentos
fermiónicos y energía izquierda. El máximo residuo devuelto fue cero
con tolerancia $10^{-8}$ en los dos puntos. El defecto de cierre modular
de la teoría intermedia fue inferior a $2\cdot10^{-13}$ en ambos.
Son comprobaciones numéricas del motor. Las pruebas sobre los datos
exportados usan aritmética exacta.

* Antes y después de #635 hay dos supersimetrías en el paso intermedio.
  Cada sector girado da 27 pesos, tres copias de cada uno. Los doce
  componentes de carga del segundo sector son los opuestos de los del
  primero. La proyección final conserva las tres copias en cada uno de
  los 15 pesos de $A$ y en cada uno de los 12 de $B$.
* Hay 72 raíces visibles antes y 22 después. Los estados de vector y
  sus dos compañeros fermiónicos coinciden carga por carga. Los 27 pesos
  forman una sola componente conexa por pasos de raíz al comienzo.
  Tras la deformación se separan en componentes de 10, 10, 5 y 2 pesos.
* De 432 y 132 pasos orientados, respectivamente, 120 y 36 unen un peso
  de $A$ con el opuesto de uno de $B$ mediante una raíz cuyo compañero
  del tercer plano sigue presente. Los 120 primeros resuelven los 111
  triples de cargas restringidas de R2303. Se comprueba cada suma en las
  doce coordenadas intermedias. Cada raíz que interviene une tres parejas.

## 3. Por qué el acoplamiento mixto tiene rango completo por paso (R2306)

**Argumento físico.** En la teoría intermedia cada campo $Z$ considerado
es el compañero quiral de un vector. El otro fermión del multiplete tiene
los tres signos positivos. No hay otra copia con esos datos de carga.
Las representaciones conjugadas de los sectores girados forman
hipermultipletes. En una acción de dos derivadas con dos supersimetrías
el acoplamiento de esos campos al compañero del vector viene fijado por
la acción del generador en la representación, salvo normalización común.
Véase [Tachikawa, §2.1, ecuaciones 2.1.12–15](https://arxiv.org/abs/1312.2684).

En detalle, para cada paso de raíz $z$ desde el peso $a$ hasta $-b$,
normalizamos el producto visible multiplicando por tres la métrica dual.
Así $z^2=2$, $a\cdot z=-1$ y no existe $a-z$. Los operadores de subida
y bajada $E_+,E_-$ de esa raíz satisfacen $[E_+,E_-]=H_z$, donde
$H_z$ mide el producto con $z$. En el espacio de peso $a$ se tiene
$E_-=0$ al actuar primero y $H_z=-1$. Luego $E_-E_+=1$ en sus tres
copias. El paso es inyectivo y llega a un espacio también de dimensión
tres, así que es invertible. En bases unitarias es una isometría.
No se ha supuesto una matriz genérica de coeficientes.

En el último cociente los tres vértices pertenecen al sector sin giro
de la **proyección restante**. En una esfera los lazos alrededor de las
inserciones generan el grupo fundamental de la superficie perforada.
Todos llevan holonomía trivial para ese último cociente. Solo contribuye
el sector trivial de esa proyección, y los tres estados ya son invariantes.
La amplitud se hereda salvo el factor común de normalización. Este paso
usa el cociente cíclico secuencial con el mismo levantamiento y sin
proyecciones extra. No hemos calculado los correladores normalizados de
la cuerda ni extrapolado esta identidad a vértices con sectores impares.

En la numeración desde cero de #639, el paso $(58,33,90)$ da masa a una
combinación para **todo** vector no nulo de la fila 90. El espacio de tres
copias se contrae con ese vector, de modo que el rango de masa es uno.
En ese soporte no hay otra entrada permitida. Los pasos $(51,20,100)$ y
$(51,39,94)$ dan dos columnas independientes en cuanto a su origen,
cada una imagen invertible de un vector de tres componentes del Higgs.
Ninguna de las filas 20 y 39 se empareja en la matriz anterior. Una
dirección que use solo una de las dos filas del Higgs da rango uno en
el cúbico. Si usa ambas, el rango depende de su alineación. Las seis
copias de las filas 94 y 100 siguen ligeras en este filtro. Esto permite
un quark pesado aislado y deja tres pares extra de tipo arriba. Falta
seleccionar el Higgs y explicar las demás masas.

## Reproducción

Los dos códigos externos son los de [A29](https://github.com/Eianex/4d-strings/tree/03266bcb6f4f22532c59078c35e9ba34ebd2b6f7)
y del [cambio de base toral](https://github.com/Eianex/4d-strings/tree/fd4364ff7b796b07233a1421da50fa476593f87e/agents/dot/scripts).
Con esas revisiones públicas disponibles como objetos de git, desde la raíz:

```bash
source scripts/env.sh
mkdir -p local/parent-input local/parent-input/operators
git archive 03266bcb6f4f22532c59078c35e9ba34ebd2b6f7 src | tar -x -C local/parent-input
for op in opus_a29_adjoint_boost opus_a29_full_cartan
do
  git show "fd4364ff7b796b07233a1421da50fa476593f87e:agents/dot/scripts/$op.py" > "local/parent-input/operators/$op.py"
done
export PYTHONPATH="$PWD/local/parent-input/src:$PWD/local/parent-input/operators"
python agents/astra/scripts/export_tri_cycle_parent.py local/parent-output
for f in local/parent-output/tri_cycle*.json
do
  cmp "$f" "tests/data/$(basename "$f")"
done
unset PYTHONPATH
python -m pytest -q tests/test_tri_cycle_mixing.py tests/test_tri_cycle_parent.py
```

Las filas finales llevan sector, diez cargas, tres momentos internos, energía de
momento izquierda y multiplicidad. Las intermedias incluyen también la helicidad
al principio de los momentos y las doce cargas originales al final. Las cargas,
los momentos y la energía se expresan en sextos. En la tabla intermedia se
guardan los estados girados de helicidad positiva, los vectores y sus dos
compañeros fermiónicos. Los tests rápidos leen las tablas, sin recalcular la
proyección modular.
