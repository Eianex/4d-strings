# R2329 · Dos combinaciones distintas para la interacción y su variación

**Resultado simbólico y numérico bajo una hipótesis de cubierta.** Partimos
de [R2328](tri-cycle-higgs.md). Suponemos que el flujo de ciclo se suma
sobre las tres clases de la red de raíces E₆ en su dual, sin características
adicionales, con la derivada covariante usual. Esta es una prueba de ese
modelo reducido. Queda por derivar la suma física a partir del pegado,
el desplazamiento y los cociclos. El bloque sin corriente que usamos para
comparar es solo izquierdo. La derecha ya prohíbe las tres etiquetas
iguales sin inserción.

## El argumento de la suma

En la cubierta de tres hojas, el momento de una pata es tres veces su
proyección sobre un bloque. La forma de la diagonal suma las tres copias.
De ahí que la norma de cubierta se obtenga multiplicando por tres la
norma proyectada en las seis coordenadas visibles. Los momentos de 101,
61 y 105 suman cero. La diferencia entre 101 y 105 es una raíz β, pues
son dos pesos del mismo fundamental, y comprobamos que su norma cuadrada
es dos. La dirección mixta de R2309 tiene producto −3 con β. Por simetría
bajo las reflexiones en raíces ortogonales a β, que generan el sistema
de rango cinco A₅ y conservan cada clase, la primera suma vectorial
solo puede apuntar en la dirección de β.

Escribimos ω para la raíz cúbica de la unidad con parte imaginaria positiva.
En el toro de periodos 1 y ω, la rotación por ω fija cero y los puntos
opuestos t y −t, con $t=(2+ω)/3$, pues $(1-ω)t=1$. Colocamos allí 61,
101 y 105 respectivamente. La suma de posiciones ponderada por los
momentos es entonces $tβ$.

## La rotación determina los cocientes

Para una clase c, un periodo complejo τ y posición z, definimos

$$
F_c(τ,z)=\sum_{p\in E_6+c}
\exp[πiτp^2+2πiz(p\cdot β)],\quad
M_c=\left(\frac{\partial_z}{2πi}
+2\frac{\operatorname{Im}z}{\operatorname{Im}τ}\right)F_c .
$$

El segundo término compensa el cambio de representante de z bajo
traslación por τ. En t vale 2/3. La reflexión en β hace par a F y la
inversión de p intercambia las clases opuestas. Por tanto las dos clases
no triviales son iguales en ambas sumas.

Tomemos $τ=ω$ y $u=1+ω$. Trasladar τ una unidad multiplica las clases
no triviales por $\exp(πi\,4/3)=ω^2$. Al invertir u con signo negativo
se recupera ω. Por suma de Poisson, la transformada de la gaussiana
en seis dimensiones aporta $(-iu)^3\exp(2πiz^2/u)$, el covolumen aporta
$1/\sqrt3$ y las fases de las clases no triviales suman $ω+ω^2=-1$.
Así, agrupando las dos clases iguales en una coordenada, se obtiene

$$
F(ω,z/u)=\frac{(-iu)^3 e^{2πiz^2/u}}{\sqrt3}
\begin{pmatrix}1&2ω^2\\1&-ω^2\end{pmatrix} F(ω,z).
$$

En t se tiene $t/u=1-t$ y $t^2/u=1/3$. El prefactor vale $1/(1-ω)$.
Llamemos K a la matriz completa con ese prefactor. La periodicidad y
la paridad dan $K F=F$. Al derivar, la izquierda cambia por $-1/u=ω$.
El término de la exponencial queda absorbido en M porque $2t=2(u+1)/3$.
Así $K M=ω M$. Resolviendo las dos ecuaciones,

$$
F_1=F_2=-ω^2 F_0/2,\qquad M_1=M_2=ω^2 M_0 .
$$

En particular, con pesos externos $(1,ω,ω)$ la suma escalar se anula y
la de corriente da $3M_0$. Con pesos generales $a,b,c$ la corriente
se anula si $a+ω^2(b+c)=0$ o si se anula su componente trivial.
Si los tres pesos tienen módulo uno, normalizamos a uno el primero.
Los otros dos deben sumar $-ω$. Dos vectores unitarios con esa suma
son necesariamente 1 y $ω^2$, en cualquier orden. Hay dos cancelaciones
entre los 36 pares de fases sextas y ambas usan solo fases cúbicas.
En particular, pesos iguales entre los dos sectores inversos no pueden
cancelar la corriente si los tres pesos tienen igual magnitud.

## Comprobación independiente

Usamos la subred ortogonal A₅ y A₁. Su determinante es 6 por 2, cuatro
veces el de E₆. El pegado de índice dos añade la clase (3,1), de norma
cuadrada 3/2 + 1/2 = 2. Para la clase k y paridad h se toman el resto
$r=(2k+3h)\bmod 6$ y seis enteros de suma r. Al restar r/6 a cada uno
se obtiene el vector de A₅ dual. La coordenada restante es $nβ/2$ con
n de paridad h. El código suma por convolución. Con cortes absolutos 5
y 8 en los siete enteros, se obtiene $F_0$ cercano a 1,268560358116 y
$M_0$ cercano a 0,617788254289. Los cocientes concuerdan con la identidad
con tolerancia absoluta de una billonésima. Es un control numérico, sin
cota rigurosa de la cola. Las magnitudes dependen de la normalización.

## R2330 · Qué fija el pegado antes de sumar las fases

**Álgebra entera exacta.** Trabajamos en el marco ampliado de R2318.
Usamos la convención del tetracódigo del
[generador de la red](https://github.com/Eianex/4d-strings/blob/ea5e49f/src/strings4d/front_a29.py).
En los tres primeros bloques tomamos como etiqueta tres veces la primera
coordenada de raíz, módulo tres. Los generadores del código son
$(1,0,1,2)$ y $(0,1,1,1)$. Al invertir el tercer bloque para que la acción
sea una permutación cíclica pura, las cuatro clases son por tanto

$$
(a,b,-a-b,b-a).
$$

La última clase se refiere al bloque antes de proyectar el plano espacial.
Invertir el generador del cuarto factor invierte su signo. No usamos la
primera coordenada de ese bloque ya proyectado para leerla.

El [exportador](../agents/astra/scripts/export_tri_cycle_enhanced.py)
guarda las coordenadas de la base en sextos. La prueba reconstruye la
forma completa y la acción cíclica. Sea F la matriz que devuelve las diez
cargas fijas y los siete momentos derechos en sextos. La última terna de
momentos suma cero. Para cada pata del sector k restamos k veces el
desplazamiento completo de R2318 y resolvemos $yF=q$ en enteros mediante
la forma de Smith. F tiene rango 16. Sobre los doce generadores del núcleo
entero K, la diferencia b menos a siempre se anula módulo tres.

En el orden de las etiquetas derechas $(-2,0,2),(0,2,-2),(2,-2,0)$,
las clases cuartas de 101, 61 y 105 son las mismas, respectivamente
0, 2 y 1. La pata 49 da cero. Por tanto, en cada terna diagonal la
diferencia de los levantamientos de 101 y 105 tiene clases iguales
en las tres hojas orientadas. El desplazamiento común del sector cinco
se cancela en esa diferencia.

**Libertad de ciclo.** Llamemos R a la rotación de las hojas. En el
orden 101, 61, 105, las tres potencias son dos módulo tres. La suma
rotada de los levantamientos, incluida la pata 49, es

$$
L=y_{101}+y_{61}R^2+y_{105}R+y_{49}.
$$

Su promedio bajo R es entero en los tres casos. La prueba verifica
que, al reponer doce desplazamientos, el promedio compensa exactamente
el cambio de imagen y la corriente derecha elegidos. Sustituimos L por
su promedio sumando a la primera pata la diferencia, que pertenece a K.
A partir de ahí cualquier fila t de K puede sumarse a la primera pata
restando tR a la segunda, pues $R^3=1$. La diferencia entre la primera y
la tercera cambia en t. En la primera hoja las etiquetas de Dynkin de K
tienen forma de Hermite identidad de tamaño seis. Recorren por tanto
toda la red dual de E₆, sin perder ninguna de las tres clases.

Este resultado describe el soporte de la suma aditiva. No identifica
el peso de cada levantamiento, la identificación por traslaciones comunes
ni una posible característica adicional en la amplitud.

**Consecuencia condicional de R2329.** Para pesos cúbicos normalizados
en la clase cero, escribimos la fase de la clase k como
$ω^{A k^2+B k}$. Los nueve pares de coeficientes módulo tres cubren todas
las elecciones. Sumando los exponentes de corriente 0, 2 y 2, la suma
se anula si aparecen los tres restos distintos. Solo ocurre con A igual
a uno y B igual a uno o dos. Un carácter lineal por sí solo no basta.
Falta calcular la segunda diferencia de las fases físicas y comprobar
primero que dependan solo de la clase.

## R2331 · Qué decide realmente la rotación de las tres hojas

**Álgebra simbólica exacta en el modelo reducido de R2329.** Suponemos
que el peso externo de las tres clases se transforma como una sola fila
hasta una fase bajo el giro de las hojas. Más abajo imponemos además que
sus tres entradas tengan igual módulo y sean no nulas. No se ha deducido
ninguna de esas dos hipótesis de los operadores de la cuerda.

Hay que deshacer la agrupación de clases inversas de R2329. En particular,
que las dos sumas internas sean iguales no obliga a que sus pesos externos
sean iguales. Con índices i y j desde cero hasta dos, la matriz completa
de la transformación modular allí usada es

$$
K_{ij}=\frac{ω^{-ij+2j^2}}{1-ω}.
$$

El exponente de Fourier usa el producto de dos generadores del dual
módulo enteros, 4/3 equivalente a 1/3. El segundo término procede de la
traslación del periodo. El mapa de la coordenada por K multiplica por
$1/(1+ω)$, una sexta de vuelta en sentido horario. La rotación de hojas
usa dos pasos. La orientación inversa da las mismas rectas propias.
Esto emplea la geometría del toro hexagonal de
[R5019](https://github.com/Eianex/4d-strings/blob/050a636/lean/FourDStrings/HexagonalTorus.lean)
sin identificar automáticamente sus puntos fijos con partículas.

Escribamos m como columna y d como fila. En estas coordenadas

$$
m=(1,ω^2,ω^2)^t,\quad d=(1,ω,ω),\quad
K^2=I+(ω^2-1)\frac{m d}{3}.
$$

El producto dm vale tres. La identidad se comprueba entrada a entrada
reduciendo los polinomios por $1+ω+ω^2=0$. Para una fila externa l, la
contracción lm mide la respuesta en unidades de la componente trivial.
La igualdad anterior da todas las posibilidades si l vuelve a sí misma
salvo una fase.

* Si lm es cero, la rotación deja l fija y la respuesta desaparece.
* Si lm no es cero, l es proporcional a d. Con primera entrada uno,
  la respuesta es tres y la suma escalar se anula.

Esto vale sin exigir módulos iguales. Con módulos iguales normalizados a
uno, R2329 reduce el primer caso a $(1,1,ω^2)$ y $(1,ω^2,1)$. Por tanto
hay exactamente tres perfiles, incluso admitiendo ángulos continuos.
En la parametrización de R2330 los tres tienen coeficiente cuadrático
uno. Solo el término lineal distingue la respuesta triple de las dos
cancelaciones. Un carácter lineal puro no satisface la hipótesis de
covariancia de fila única.

**Por qué no se puede escoger aún el tercer perfil.** La dirección
impar $(0,1,-1)^t$ tiene valor propio menos uno para K y más uno para
su cuadrado. Descartarla antes de imponer la rotación puede eliminar
indebidamente las dos soluciones con cancelación. La inversión de clases
es el cubo de K y permuta esas dos soluciones. Si la fila externa
también fuera invariante bajo esa inversión y tuviera módulos iguales,
solo quedaría d. La igualdad de las sumas internas no demuestra tal
invariancia. Hay que transportar los operadores externos, incluidos
sus cociclos, cuando se intercambian las patas 101 y 105. La conclusión
tampoco cubre mezclas de varios bloques externos.

## R2332 · Intercambiar las dos cargas no invierte las clases

**Cálculo entero y racional sobre la red ampliada.** Las patas 101 y 105
son las dos copias que conviene intercambiar al invertir la coordenada
de la cubierta. Su diferencia en una hoja es la raíz
$β=(0,0,0,0,-1,-1)$ en la base de raíces simples empleada en R2330.
Reflejamos cada uno de los tres bloques en esa raíz. Para un momento x
la reflexión resta $(x\cdot β)β$, pues el cuadrado de la raíz vale dos.
La reflexión es la misma con el signo opuesto de la tercera hoja.

En la base integral de 28 coordenadas, si G es la forma de la red y l
la columna de productos con la raíz de una hoja, la matriz que actúa
sobre filas es $I-l l^t G^{-1}$. El producto de las tres matrices es una
involución integral. Preserva G, conmuta con el giro, fija el desplazamiento
y deja intactos el cuarto bloque y los momentos derechos. Intercambia los
momentos proyectados de 101 y 105 y fija los de 61 y 49.

Para toda fila de la red, el cambio en cada hoja tiene coordenadas
enteras de raíz. Así, la reflexión de cargas preserva cada clase del
dual módulo raíces. No equivale al intercambio de las clases inversas
de R2331. Ese segundo intercambio requeriría controlar también la acción
sobre los ciclos y sus fases.

Por último, descomponemos la dirección mixta de R2309 en su semisuma y
semidiferencia con la reflejada. Son ortogonales. Por hoja, la componente
que cambia de signo es $-3β/2$, de norma cuadrada 9/2. La que se conserva
tiene norma cuadrada 67/2. Juntas recuperan 38. Por tanto el intercambio
es una simetría de los datos de red en el punto ampliado y mueve la
dirección concreta de la perturbación. No permite imponer por sí solo
que las dos fases externas sean iguales.

## R2333 · La inversión sobre los levantamientos enteros

**Álgebra exacta en la fibra de R2330.** R2332 intercambiaba las cargas
sin desplazar los puntos de inserción. Ahora trenzamos también las tres
patas torcidas. El resultado invierte la clase de ciclo. El cálculo
distingue esta permutación de las fases de los operadores.

Escribamos R para la rotación de hojas de R2330 y W para la reflexión
de R2332. Los tres giros son $r=R^2$, con inverso R. En la convención
de filas el producto de dos levantamientos es
$(x,r)(y,r)=(x+yr,r^2)$. El intercambio de Hurwitz que conserva el
producto lleva las dos traslaciones a $y,y+(x-y)R$. Aplicamos los
intercambios de posiciones 12, 23 y 12 y después W. La acción es

$$
(x,y,z)\longmapsto
\left(z,\ z+(y-z)R,\ z+(y-z)R+(x-y)R^2\right)W .
$$

La posición central lleva la pata 61. Los extremos llevan 101 y 105.
Los desplazamientos fijos de los extremos son iguales y los fijos de la
pata central siguen en su posición. Podemos calcular con las traslaciones
enteras sin sumar esos desplazamientos. Tomamos para 49 su promedio
bajo R, que en este caso es entero, y absorbemos la diferencia en x.

Para cada una de las tres etiquetas derechas verificamos que el giro
compuesto restaura las cargas y el cierre y que su cuadrado es la
identidad. Se comprueba un origen y una base de variaciones de la fibra.
En efecto, si K es el núcleo de R2330, toda variación cerrada se escribe

$$
(t,-tR,0)+(0,s,-sR),\qquad t,s\in K .
$$

La primera y la última coordenadas determinan t y s, y el cierre fija
la central. Las diferencias entre patas tienen la cuarta clase cero.
Por tanto sus tres clases orientadas son iguales y R actúa trivialmente
sobre ellas. W tampoco cambia las clases. La diferencia entre los nuevos
extremos es así congruente a $z-x$, como se comprueba sobre la fibra
completa. Esto demuestra la inversión de la etiqueta, sin calcular aún
la fase de transporte del estado.

### Una condición que distingue los tres perfiles

**Resultado condicionado al espacio de tres bloques de R2331.** Supongamos
que la inversión actúa ahí mediante una permutación con fases. Tras
normalizar la clase cero, una involución así envía el estado de clase uno
al de clase dos con fase λ y el de clase dos al de clase uno con la inversa.
Para conservar la fila externa $(1,b,c)$ debe cumplirse $λ=b/c$. Los tres
perfiles de R2331 requieren respectivamente 1, ω y su conjugada. Por tanto
la inversión entera por sí sola permite los tres.

Si además la inversión y el giro de las hojas conmutan sobre estos mismos
bloques, solo queda la primera opción. El giro tiene una única dirección
propia de multiplicidad uno, m. Una inversión que conmuta debe preservar
esa dirección, y la primera componente fija la escala. Como las otras dos
componentes de m coinciden y no se anulan, esto exige λ igual a uno.
Incluso la conmutación salvo fase bastaría, pues multiplicar el giro por
una fase debe conservar su único valor propio de multiplicidad dos.

Esta última condición **no está demostrada para la cuerda**. El trenzado
puede transportar los estados externos a otro espacio de bloques, o
introducir una fase dependiente del momento y no solo de la clase. Lo que
queda por medir es el conmutador de los dos transportes en los operadores,
manteniendo los cociclos y la elección de hoja.

## R2334 · El signo de la red permite que los transportes conmuten

**Cálculo simbólico en el punto ampliado.** Trabajamos con filas enteras
de la red Γ de R2330, la forma G, la rotación R y la reflexión W de
R2332. Aquí R tiene orden tres después de conjugar las corrientes
derechas. No es la matriz de orden seis usada directamente en R2313.

### Cambios de representante

La forma de Hermite da la igualdad exacta del núcleo móvil de R2330 con
$K=Γ(1-R)$. Por tanto, en K el cambio de representante siempre es una
diferencia de rotación. Para T igual a R o a su cuadrado, la inversa de
$1-T$ en el espacio móvil es $(2+T)/3$. La matriz de emparejamientos

$$
K(2+T)G K^t/3
$$

tiene entradas enteras, usando ahora K para una base de filas. La
exponencial del emparejamiento en vueltas, en la convención de
[R2313](tri-cycle-family.md), es uno para dos cambios móviles. Esto
no controla el emparejamiento con una carga externa trasladada.

### Una elección explícita de signos

Para el producto de dos operadores de red usamos el signo de exponente
$xEy^t$ módulo dos. La matriz inicial lleva la parte triangular inferior
estricta de G y media diagonal. Sumamos sus transformadas por las tres
potencias de R. El número impar de sumandos conserva el conmutador
$E+E^t=G$ y la diagonal $xEx^t=xGx^t/2$ módulo dos. La nueva matriz es
invariante por R, por lo que la rotación actúa sin signo adicional.

Para la reflexión buscamos un signo de exponente $q(x)=xQx^t$. La
compatibilidad con el producto requiere

$$
Q+Q^t=WEW^t-E \pmod 2 .
$$

Tomamos primero la parte triangular superior estricta del miembro derecho.
El defecto $q(xW)+q(x)$ es lineal, pues su polarización se anula. Para
cancelarlo se resuelve el sistema binario de matriz $1+W$ con ese defecto
en los vectores de base. La solución se añade a la diagonal de Q. Por
último se suman otra vez las tres transformadas por R. Como W conmuta con
R y el segundo miembro es invariante, se conserva la ecuación y la
involución. El código comprueba diagonal y polarización de los defectos
de cuadrado y conmutación, lo que cubre todas las filas.

El intercambio de Hurwitz usa productos e inversas. Por ello un
automorfismo simultáneo en las tres patas conmuta con el intercambio.
En la extensión por signos construida aquí R conmuta también con W, y
por tanto con la operación compuesta de R2333. No se necesita un signo
de conmutador en este nivel.

**Límite.** Exhibir una elevación compatible no identifica la que actúa
en los operadores que enlazan sectores torcidos. Quedan las fases de las
cargas trasladadas y la identificación de los bloques externos tras el
transporte. No concluimos que la masa sea distinta de cero.

## R2335 · El emparejamiento externo necesita dos hojas

**Cálculo entero en el marco ampliado.** Usamos el emparejamiento de
R2334 con un cambio móvil t y una pata externa y. Definimos el exponente
en tercios de vuelta por

$$
c_y(t)=t(2+R)G y^t\pmod 3 .
$$

La orientación opuesta, con R al cuadrado, cambia el signo. La pata y
es el levantamiento entero de R2330 después de restar su desplazamiento.
La parte fija del desplazamiento y la parte derecha son ortogonales al
núcleo móvil. Cambiar y por otro levantamiento no afecta al resultado
por la integralidad de R2334. El cálculo concierne a este emparejamiento,
sin suponer que sea la fase total de los operadores torcidos.

### La suma y las diferencias

Llamamos x, y, z a las patas 101, 61, 105, respectivamente. Para cada
terna diagonal los tres exponentes suman cero sobre un cambio común.
Por separado, sus diferencias sucesivas son idénticas:

$$
c_x(t)-c_y(t)=c_y(t)-c_z(t)=L(t),\qquad
L(t)=(p(t)-p(tR))\cdot β\pmod 3 .
$$

Aquí p extrae la primera hoja en coordenadas de raíz y β es la raíz de
R2332. La prueba evalúa estas igualdades en una base entera del núcleo,
en ambas orientaciones y en las tres etiquetas externas. Cada carácter
es invariante al rotar t. Para la variación cerrada de R2333
$(t,s-tR,-sR)$ se obtiene por tanto $L(t)+L(s)=L(t+sR)$.
El argumento es precisamente la variación de la diferencia de extremos.

La proyección a las dos hojas orientadas, en coordenadas de pesos,
tiene determinante de módulo tres. Las dos clases coinciden, lo que
ya impone índice tres. Se alcanzan así todas las parejas de pesos de
igual clase. En particular existe un cambio con momento cero en la
primera hoja y la quinta raíz simple en la segunda. Su exponente vale
uno. Ni la clase ni el momento completo de la primera hoja determinan
por sí solos este factor. No se debe multiplicar la suma de R2329 por
una fase arbitraria antes de identificar los ciclos con los argumentos
de esa suma.

### El giro y la inversión

Para una terna cerrada sea $D=x-z$. La suma de sus tres hojas orientadas
es β. Aunque D no es móvil, $DR-D$ sí lo es. El exponente correspondiente es

$$
L(DR-D) = p(D[3R-(1+R+R^2)])\cdot β
          = -β^2 = 1\pmod 3 .
$$

En el primer paso usamos $(R-1)(1-R)=3R-(1+R+R^2)$. El término con tres
desaparece porque los pesos tienen producto entero con una raíz.
Para la inversión, al sustituir el cierre en la fórmula de R2333, D pasa
exactamente a $-DW$. La reflexión W invierte β, de modo que
$L(-DW-D)=0$. Ambos resultados son independientes del representante,
pues para cambios móviles se cumple $L(tR)=L(-tW)=L(t)$.
Así el giro aporta un mismo tercio de vuelta y la inversión ninguno en
esta convención. Este factor no crea por sí solo un desfase entre los dos
órdenes. Queda derivar cómo se combina con los periodos de la cubierta
y los factores de transporte de los operadores externos.

## R2336 · Qué cambia al mover el último punto un periodo

**Simbólico, condicionado a la identificación de ciclos.** En el plano
que cubre el toro elegimos para x, y, z las aplicaciones que multiplican
por ω y suman respectivamente 1, 0 y −ω. Su producto en ese orden tiene
traslación nula porque $1-ω^3=0$. El cociente $xy^{-1}$ traslada por 1
y su conjugado por y traslada por ω. Sus centros originales son t, 0 y
$-ωt=1-t$. El último representa el mismo punto que −t de R2329.

Sea D la variación de x menos la de z. El cierre de R2333 exige que la
variación de y menos la de z sea $-DR$. Por tanto los periodos en la red
son $D(1+R)$ y $D(1+R)R^2=-DR$, pues las filas se giran por la derecha.
Llamemos p y q a los pesos de la primera hoja de D y DR. Los dos periodos
proyectados son $a=p+q$ y $b=-q$. Evaluamos la forma de periodos a, b
en $s+uω$ por linealidad real como $sa+ub$. En vueltas, su valor sobre
el argumento simétrico de R2329 satisface

$$
\frac{(2a+b)\cdot β}{3}+\frac{(p-q)\cdot β}{3}=p\cdot β .
$$

La derecha es entera. Así el carácter evaluado es inverso al de R2335
en toda la fibra móvil. La comprobación usa doce generadores enteros
y las dos variaciones independientes del cierre.

Pasar de −t a 1−t añade el producto de a con la carga de cubierta de
105. En coordenadas de raíces esta carga es
$(1,-3,-1,-3,1,2)/6$. Al restar el desplazamiento del sector cinco
multiplicado por las tres hojas queda un vector de raíces. La corrección
tiene orden seis. Se realiza con a y b iguales al primer peso fundamental,
que da una sexta parte de vuelta. Si ambos son la primera raíz simple,
da media vuelta incluso en la clase trivial. Ambas parejas existen por
la condición de igual clase de R2335. El doble de la carga tiene producto
entero con toda raíz, de modo que tras dos vueltas la corrección sí es
constante en cada clase.

Esto compara caracteres de periodos. La serie quiral de R2329 usa una
polarización y todavía hay que derivar el transporte de los operadores.
Multiplicar directamente las dos fases y declarar cancelada una
contribución física daría por hecho ese paso.

## R2337 · El desplazamiento ya genera el lado dual del signo

**Simbólico en la cubierta reducida.** Sea L la red de raíces, c la
carga de 105 de R2336 y H la parte de L cuyo producto con c es entero.
La primera raíz simple e tiene producto 1/2 con c. Una base de H se
obtiene duplicando e y sumando e a las demás raíces con producto
semientero. El índice es dos, luego el determinante pasa de tres a
$3·2^2=12$. El test reconstruye c a partir de los datos de la terna.

En el dual de H módulo H hay doce clases. La conjetura inicial de un
ciclo de doce falla porque $c^2=5/6$ y $6c$ pertenece a L y tiene
producto cinco con c. Los representantes son $jc+ie$, con j de cero
a cinco e i de cero a uno. La prueba comprueba que son distintos.
Los j pares dan el dual de L módulo H. Cada clase antigua corresponde
a dos valores de i, con fases opuestas al insertar c.

Para el intercambio de ciclos por suma de Poisson, el núcleo finito
es la exponencial de menos una vuelta por el producto de los dos
representantes, dividida por la raíz de doce. Para el cambio de periodo
por una unidad se usa media norma cuadrada en vueltas. Omitiendo los
factores comunes de la gaussiana, las cantidades respectivas módulo uno son

$$
(jc+ie)·(kc+be)=5jk/6+(ik+jb)/2,\qquad
(jc+ie)^2/2=5j^2/12+ij/2.
$$

Al restar las dos filas para i cero y uno queda el factor
$1-(-1)^k$. Solo sobreviven los k impares. Para j par los dos valores
de b reciben el mismo coeficiente. Cambiar después el periodo por una
unidad invierte su signo relativo, como indica el segundo término de la
media norma. La prueba verifica todos los productos y normas.

Sea s el desplazamiento de una unidad de sector proyectado en la primera
hoja y multiplicado por tres. Se verifica que $s+c$ y $5s-c$ pertenecen
a H. Por tanto los k impares son precisamente el dual de L trasladado
por el desplazamiento del sector cinco, incluso con la identificación
de signos fijada. La raíz β también pertenece a H. El modelo ya aporta
la característica dual necesaria. Esto no determina los coeficientes
del pegado ni el transporte físico de los operadores.

## R2338 · Las dos direcciones nuevas de la corriente

**Simbólico en la cubierta reducida.** Conservamos el orden de índices
$(j,i)$ de R2337. Sea ζ la raíz de la unidad de ángulo positivo de
treinta grados. El operador de R2329 sobre las doce clases tiene entrada
de fila $(k,b)$ y columna $(j,i)$

$$
K_{kb,ji}=\frac{ζ^{5j^2+6ij-2(5jk+3ik+3jb)}}{2(1-ω)} .
$$

El exponente viene de la media norma menos el producto de R2337, en
doceavos de vuelta. El factor dos adicional en el denominador viene
de duplicar el volumen de la celda. La raíz β pertenece a H, luego su
reflexión preserva cada clase del dual y trasladar por β no añade fase.
Por reflexión e inversión coinciden j y su opuesto, también para la
derivada covariante evaluada en t. Quedan ocho coordenadas.

Para cada j sumamos o restamos las dos entradas de signo. Las sumas
pares recuperan el bloque anterior de dimensión dos. Los otros tres
bloques de dimensión dos se permutan en este orden bajo K:

1. Diferencias pares.
2. Sumas impares.
3. Diferencias impares.

La prueba reduce las entradas módulo $ζ^4-ζ^2+1$, comprueba las
tres aplicaciones invertibles y que el cubo es identidad. Por tanto
para cada raíz cúbica de la unidad basta escoger dos coordenadas en
el primer bloque del ciclo. Las otras cuatro quedan determinadas.
El bloque antiguo tiene traza $1+ω$ y aporta una dirección para cada
uno de esos dos valores propios. En total quedan tres direcciones
para el escalar y tres para la corriente. Son dimensiones permitidas
por la rotación, no multiplicidades de partículas ni parámetros libres
de la teoría completa.

**Comprobación numérica independiente.** Para el momento p se acota
la norma cuadrada de $p+β/3$, completando el cuadrado en la parte
real del exponente. Se enumeran las seis clases trasladadas, separando
el signo dentro de cada una. La descomposición triangular de la forma
de la red permite cortes enteros exactos después de multiplicar las
coordenadas por seis y la forma por 120. Las exponenciales se evalúan
en doble precisión. Con cortes 15 y 18 las doce parejas coinciden
dentro de 0,000000000001, reproducen las sumas originales al agrupar
y satisfacen ambas ecuaciones propias. La diferencia de corrientes
para j cero vale aproximadamente 0,92287476329. Es una prueba de
estabilidad, sin cota rigurosa de la cola. Aún falta determinar qué
combinación selecciona el pegado de los operadores.

## R2339 · Una dirección espectadora fija las proporciones escalares

**Simbólico bajo las hipótesis de R2338.** En la base de raíces de E₆
tomamos las filas 101100, 000011, 010100, 001000, 000110 y 111110.
Cada dígito es un coeficiente. Su determinante tiene módulo dos y todas
tienen producto entero con c, así que generan H. La matriz de productos
es la de una cadena A₅ y una raíz A₁ ortogonal. La segunda fila es −β.
A diferencia de la descomposición usada para sumar en R2329, aquí β
está en la cadena de cinco. La sexta dirección no recibe argumento
ni derivada.

La carga c está en el espacio de la cadena y tiene orden seis módulo H.
La raíz e de R2337 equivale a tres veces c más media raíz espectadora.
Así la clase $(j,i)$ se separa en la clase $j+3i$ módulo seis de la
cadena y la clase i de la espectadora. Esto da una factorización exacta
de la suma gaussiana y de la corriente.

### El cociente espectador

Sean X e Y las sumas de la dirección aislada para múltiplos enteros y
semienteros de su raíz. En el punto ω de R2329, cambiar el periodo por
una unidad da fases 1 e i (aquí i es la unidad imaginaria). El intercambio
de ciclos da la matriz de suma y diferencia dividida por la raíz de dos,
con prefactor $(-iu)^{1/2}$ y $u=1+ω$. La rama continua desde el eje
imaginario positivo da $d=\sqrt2\exp(iπ/12)$. Por tanto

$$
dX=X+iY,\qquad dY=X-iY,\qquad
Y=rX,\quad r=(\sqrt3-1)(1-i)/2.
$$

Para cada una de las dos inserciones absorbemos X en cuatro coordenadas
de la cadena, identificando clases opuestas. La fila $(j,b)$ toma la
coordenada de $j+3b$ módulo seis, multiplicada por $r^b$. El test
comprueba que K preserva esta imagen, que su restricción tiene cubo
identidad y traza ω. Las multiplicidades de $1,ω,ω^2$ suman cuatro.
Como $1+ω+ω^2=0$, la traza obliga a que sean uno, dos y uno.

### Consecuencia para la interacción

En el orden de clases de cadena cero, uno, dos y tres, el perfil
escalar es proporcional a

$$
(1, (\sqrt3-2+i)/4, (1+i\sqrt3)/4, ir).
$$

Esto explica por qué la parte real de la tercera coordenada era la
cuarta parte de la primera en R2338. Para la corriente quedan dos
direcciones. La suma y la diferencia de las dos filas con j cero son
independientes sobre ese espacio, como comprueba un menor no nulo
del proyector. Los dos valores numéricos de R2338 bastan por tanto para
reconstruir todas las corrientes reducidas. Falta derivar qué combinación
de esas dos cantidades seleccionan los operadores físicos.

## R2340 · Cuándo desaparecen las cancelaciones del cálculo sin transporte

**Simbólico en la cubierta reducida.** Sean A y B la suma y la
diferencia de las corrientes de las dos primeras filas de R2339, en
ese orden. Numeramos las tres clases originales por j de cero a dos,
con representante $2jc$. Los tres perfiles de R2331 tienen coeficientes
$ω^{j^2+pj}$ para p de cero a dos, en un orden que intercambia los dos
últimos perfiles respecto a la lista de la prueba de R2331.

Consideramos un desplazamiento de momento por m veces la carga c de
105 y después una inserción de n veces esa carga como fase. Es la
acción finita sobre las sumas de la cubierta, quitando el factor común
de la traslación. En efecto, completar el cuadrado para el cambio de
argumento por $mτc+nc$ sustituye el momento x por $x+mc$. La corrección
covariante de la corriente añade $m c·β$ al usar el argumento trasladado,
justo lo necesario para medir el momento nuevo. Invertir el orden de las
dos operaciones solo cambia una fase común.

Cada clase j tiene dos filas distinguidas por el bit b. Tras el cambio
se usa la fila $(2j+m,b)$ módulo seis en la primera coordenada. Como
$c^2=5/6$ y $e·c=1/2$, el exponente en vueltas es

$$
(j^2+pj)/3+n(10j+3b+5m)/6.
$$

Basta tomar m y n de cero a cinco. Llamamos alineado al caso en que
$p-m-n$ es múltiplo de tres. La prueba compara las 108 filas como
funcionales sobre todo el plano de corriente de R2339, admitiendo una
fase común de orden divisor de doce. Se obtienen cuatro posibilidades.

- Ambos enteros pares y perfil alineado, $3A$ en nueve casos.
- Ambos pares y perfil desalineado, cero en dieciocho casos.
- Algún entero impar y perfil alineado, $\sqrt3 A$ en veintisiete casos.
- Algún entero impar y perfil desalineado, $(3B-\sqrt3 A)/2$ en
  cincuenta y cuatro casos.

**Control numérico.** Los cortes 15 y 18 de R2338 reproducen los módulos
1,853364763, cero, 1,070040645 y 0,849291823 con tolerancia absoluta
de una milmillonésima. Solo el segundo grupo se anula para cualquier
valor de las dos corrientes. En particular, mover 105 un periodo real
elimina los ceros forzados si mantenemos fijos los coeficientes externos.
La amplitud física debe incluir también el transporte de esos coeficientes.
Los 108 casos son elecciones de cálculo, no vacíos distintos ni una
distribución de probabilidades.

## R2341 · El signo que falta y la dirección espectadora

**Resultado simbólico sobre los doce bloques antes de la reflexión.**
Para la carga c de 105, X traslada la etiqueta por c y Z multiplica
por la fase de su producto con c. Escribamos ξ para la exponencial de
una sexta parte de vuelta. En la base de R2337,

$$
X|j,b⟩=|j+1,b⟩,\qquad Z|j,b⟩=ξ^{5j+3b}|j,b⟩ .
$$

Así $ZX=ξ^5 XZ$. Para un factor externo que cancele este conmutador
escalar, las matrices inversas traspuestas realizan la fase recíproca.
Tomando determinantes en dimensión N se exige $ξ^N=1$. Seis es el
mínimo y se alcanza dualizando el bloque con b cero. Una terna sola
no basta. Los cuadrados de X y Z tienen conmutador cúbico, pero los
cubos anticonmutan. Las tres etiquetas de R2330 por sí solas no
justifican omitir ese signo. La identificación con las traslaciones
de familia de R2313 sigue siendo una hipótesis.

El mínimo abstracto y el espacio necesario para conservar una fila
inicial son distintos. Para cada perfil de R2340, las seis potencias
de Z producen seis vectores ortogonales porque en su soporte aparecen
las seis fases una vez cada una. Al trasladar primero por tres veces c
se obtienen otros seis con soporte disjunto. La órbita genera así los
doce bloques. El test comprueba los productos hermíticos exactos.

### Una corrección posible sin cambiar el argumento de la corriente

Sea d la mitad de la raíz aislada de R2339. Su norma al cuadrado es
un medio y es ortogonal tanto a c como a β. En el cociente, d equivale
a $3c+e$, donde e es la primera raíz simple. Sumamos opcionalmente d
a la carga del desplazamiento y a la del reloj. Para opciones a y h
iguales a cero o uno el exponente del conmutador en sextos es
$5+3ah$ módulo seis. Solo añadir d a ambos elimina el signo de orden dos.

En ese caso $c+d$ tiene orden tres en el cociente. El desplazamiento
envía $(j,b)$ a $(j+4,1-b)$ y el reloj da $ξ^{5j}$. Por eso conservan
los tres pares de igual signo con j par. Numerando los pares por l,
el primero envía l a l más dos y el segundo da $ω^{2l}$ con $ω=ξ^2$.
En esta base de tres componentes el conmutador es ω. La acción dual lo
compensa. En particular, aplicar m desplazamientos y luego n relojes
cambia el perfil p de R2340 a $p-m-n$ módulo tres salvo fase global.
Con la corrección, incluso los pasos impares permanecen en la familia
de perfiles originales.

**Límite físico.** Esta unicidad solo vale entre las cuatro opciones
indicadas. La carga medida de 105 sigue siendo c. Añadir d cambia el
transporte y no es una elección de fase global. De hecho d tiene producto un
medio con e. R2330 comprueba que toda diferencia de levantamientos
al mismo desplazamiento proyecta sobre un peso, de producto entero
con e. Por tanto ningún cambio de representante de 105 puede aportar
d como momento en esa hoja. Queda examinar la posibilidad de una
fase compensadora en el factor complementario. La cuenta no demuestra
una interacción física ni exige seis familias.

## R2342 · El signo visto desde las otras dos hojas

**Álgebra exacta de las cargas.** Sea s la raíz aislada de R2339 y
sean $s_0,s_1,s_2$ sus tres copias orientadas. El test las reconstruye
como filas de la red completa usando la inversa de su métrica. Son
enteras, ortogonales dos a dos y cada una tiene norma cuadrada dos.
Para una fila x denotamos por $a_i$ su producto con $s_i$.

En el núcleo móvil K de R2330, la suma de los tres enteros es cero.
También lo es para la diferencia D de los extremos de cada terna cerrada.
En efecto, la suma de las tres hojas de D es β y β es perpendicular a s.
El signo del primer bloque es entonces

$$
(-1)^{a_0}=(-1)^{a_1-a_2}=\exp(2πi\,x·v_0),
\qquad v_0=(s_1-s_2)/2.
$$

La igualdad de la izquierda se comprueba sobre las tres ternas y una
base entera de K. Para el argumento de R2336, el cubo de la fase de
105 aísla este signo porque seis veces c y s difieren en el doble de
una raíz o combinación de raíces. La igualdad entre hojas usa el cierre.
En particular $v_0$ tiene proyección nula en la primera hoja y en las
etiquetas externas. La inversión de R2333 envía D a su opuesto reflejado
en β, así que los tres signos se conservan. El giro los permuta.

### Cuatro clases y una condición para cancelar el signo

Las dos primeras paridades toman las cuatro combinaciones sobre K.
Sea $K_0$ el subgrupo en que ambas son pares. Las tres medias diferencias
cíclicas $v_i$ pertenecen al dual de $K_0$, pues la paridad de la tercera
hoja también se anula. Sus dobles pertenecen a $K_0$. Ninguna media
diferencia es entera y las tres suman cero. Por tanto, junto con cero,
dan un subgrupo de cuatro clases en el dual módulo $K_0$.

Sus normas cuadradas son uno y el producto entre dos distintas es
menos un medio. En ese subgrupo, trasladar una etiqueta por una clase
y multiplicar por la fase de otra da un signo menos al cambiar el orden
si y solo si las dos clases son distintas. Al combinar formalmente
ese par con R2341, el exponente pasa de cinco sextos a ocho sextos,
equivalentes a un tercio de vuelta. El test comprueba el conmutador
en la base producto y la permutación cíclica de las operaciones.
Elegir la misma clase para los dos ciclos deja el problema intacto.

**Límite físico.** La fase existe en la red original. La traslación se
ha construido en un cociente ampliado y no preserva por sí sola la
red entera. Además la paridad complementaria ya está correlacionada
con la primera hoja. Tratar esos factores como independientes podría
contar dos veces el mismo signo. Falta derivar qué clases transmite
el pegado físico de los dos ciclos y con qué fases.

## R2343 · Qué sobrevive al pegado entero

**Simbólico sobre la red móvil.** R2342 construía un signo en las
otras dos hojas. Para saber si puede aportar un factor independiente
hay que restituir las cuatro clases de paridad de la red original K.
Usamos la suma uniforme de esas clases. Un operador físico que las
pondere de otro modo requiere un cálculo adicional.

### El estabilizador de la suma

La matriz de productos de K tiene determinante 729, que es impar.
La subred de paridades nulas K₀ tiene índice cuatro. Su determinante
es por tanto dieciséis veces 729. Elegimos dos filas de K cuyas
paridades en las dos primeras hojas son respectivamente (1,0) y
(0,1). Sus clases generan el subgrupo de pegado U. Completamos con
las dos primeras medias diferencias de R2342, que generan V.
En esta base el doble del producto módulo dos es

$$
\begin{pmatrix}0&I\\ I&J\end{pmatrix},
\qquad J=\begin{pmatrix}0&1\\1&0\end{pmatrix},
$$

donde I es la identidad de dos filas. El determinante es impar, así
que las cuatro clases independientes de orden dos agotan la parte
binaria del discriminante de K₀. En particular U es su propio
ortogonal dentro de esa parte.

Una traslación preserva el soporte de la suma sobre U solo si pertenece
a U. Una fase es constante en ese soporte solo si su etiqueta es
ortogonal a U. De las 256 parejas de traslación y fase quedan dieciséis,
las de U por U. Ninguna lleva la anticonmutación de R2342. El test
comprueba las 256 directamente sobre las cuatro componentes.

### La corrección conjunta deja una clase de orden tres

Escribimos $s_i$ para las tres raíces aisladas, con índices cíclicos,
y $S=s_0+s_1+s_2$. La media raíz de una hoja cambia las etiquetas
fijas. Al quitar su proyección diagonal queda $w_i=s_i/2-S/6$.
La corrección de las otras hojas es $v_i=(s_{i+1}-s_{i+2})/2$.
En las nueve parejas posibles solo las de igual índice tienen producto
entero con todo K. Para ellas,

$$
q_i=w_i+v_i=S/3-s_{i+2}.
$$

Así la fase conjunta es trivial en K. En cambio trasladar por esa
misma cantidad cambia el conjunto de momentos. Los tres representantes
difieren en elementos de K y ninguno pertenece a K. Su triple sí
pertenece a K₀. Sus productos mutuos valen un tercio módulo uno,
incluido el producto de cada uno consigo mismo. Queda una clase
no nula de orden tres en el dual de K módulo K.

Esto excluye usar las otras hojas como un segundo signo libre sobre
la suma uniforme. Tampoco basta la cancelación de fases para garantizar
que la traslación preserve el sector. Falta comprobar si los sectores
externos de la interacción suministran la clase opuesta en el pegado
de la red completa. El orden tres no cuenta familias físicas.

## R2344 · Qué carga fija puede acompañar a la traslación

**Simbólico sobre los levantamientos de R2330.** Escribimos T para
la suma de la identidad, el giro y su cuadrado. La parte fija de una
fila x es $xT/3$. La traslación móvil de R2343 vale $S/3-s_i$, por
lo que necesita la clase fija de $-S/3$ para dar una fila entera.
Cualquier otra solución fija difiere de esta por una fila fija entera.

### Una obstrucción para todas las combinaciones de las patas

El producto de S con cualquier fila fija entera es múltiplo de tres,
pues sus productos con las tres raíces son enteros iguales. Pero el
producto de S con $-S/3$ vale −2. En cambio es cero para las tres
copias de cada una de las patas 101, 61 y 105, para la pata 49 y
para el desplazamiento h. Esta diferencia módulo tres descarta incluso
combinaciones enteras arbitrarias y persiste al reponer los desplazamientos.

### Qué cambia al conservar solo el signo

En la primera hoja sea s la raíz aislada de R2339. Sustituirla por
$v=s+2r$, con r en la red de raíces, conserva el signo sobre todos los
pesos. Exigimos además que v sea perpendicular a β. Esto relaja la
condición de ser la propia raíz aislada. Para cada v, la suma de sus
tres copias es $S_v$. Comparamos $-S_v$ módulo tres con los numeradores
$xT$ de las patas sin desplazamiento. Tres de ellos generan 27 clases
distintas y contienen a todos los demás.

En norma cuadrada hasta seis hay una sola pareja de soluciones opuestas,
con representante $(1,3,3,5,3,2)$ en coordenadas de raíces. La búsqueda
es exhaustiva en ese intervalo porque el cuadrado de cada coordenada
está acotado por seis veces la entrada diagonal correspondiente de la
inversa de la matriz de productos. Es la desigualdad de Cauchy y Schwarz
aplicada al peso dual. La norma cuadrada de v es seis.

Para el signo elegido, la fila móvil $S_v/3-v_0$, donde el subíndice
indica la primera hoja, se completa con la proyección fija de la primera
copia de 61. Es la única coincidencia individual entre las diez filas
en el orden de R2330. Al reponer el desplazamiento del sector dos se
obtiene una fila de la red trasladada por $2h$, fuera de la red sin
trasladar. El numerador $6h$ no pertenece a las 27 clases anteriores.
La pertenencia al sector trasladado es compatible con la etiqueta de
61. No establece por sí sola el cierre de la interacción.

**Límite.** La diferencia $(v-s)/2$ es una raíz o combinación entera
de raíces de paridad impar respecto a s. Así que el signo se conserva
pero cambia la clase refinada. No se puede transferir la fórmula de
transporte de R2341 sin comprobar el nuevo representante y el cierre
simultáneo de los dos ciclos.

## R2345 · Una dirección compatible y dos acciones distintas

**Simbólico, en el marco de hojas de R2344.** Sea D la matriz cuyas
filas suman las tres imágenes de cada raíz simple. Para completar la
copia x de 61 con el vector entero w se exige que $w^tD+xT$ se anule
módulo tres. La columna 23 (contando desde uno) de D es nula módulo
tres. En esa columna las tres filas xT dan respectivamente 0, 1 y 2.
La exclusión de las dos últimas vale sin cota de norma, incluso antes
de exigir paridad. Se mantienen separados los desplazamientos de sector.

### Recuperar el transporte de R2341

Sea c la carga de 105 y C la matriz de productos. Exigimos además
ortogonalidad a c y a la raíz de intercambio β. Al imponer la primera
condición mediante el vector entero 2Cc, solo queda el residuo
(0,0,1,2,2,0) módulo tres entre las soluciones para la primera copia.
La paridad de la raíz aislada lo eleva a (3,3,1,5,5,0) módulo seis.
Las dos ortogonalidades equivalen juntas a igualar las dos primeras
coordenadas y hacer la cuarta igual a la suma de las dos últimas.
Las cotas de R2344 con norma cuadrada máxima 42 dan seis soluciones,
todas de norma cuadrada 42. Una es (3,3,1,−1,−1,0).

En las doce clases de R2337, el paso $c+w/2$ aumenta j en cuatro
módulo seis. Para el mínimo de R2344 conserva el bit y el reloj
da 2j sextos de vuelta. Para las seis soluciones nuevas invierte el
bit y da 5j sextos, exactamente como en R2341. Ambos pares de operadores
tienen el mismo conmutador de un tercio de vuelta. Sobre los pares
simétricos con j par las acciones coinciden. El conmutador solo no
distingue las extensiones a los doce bloques.

### Cierre y límite de la interpretación

Sea R el giro y m la parte móvil de R2344 para w. Para cada i igual
a uno o dos tomamos como pata central $xT/3+mR^i$. Su diferencia δ
con x es entera y de proyección fija cero. Restar $δR^2$ a la primera
pata de la terna cerrada de R2333 conserva la suma de cierre y todas
las proyecciones fijas. Esta compensación es lineal. La diferencia
entre las dos elecciones tiene carácter relativo trivial en R2335.
Esto verifica representantes cerrados, sin identificar aún el transporte
de los vértices físicos con esos cambios de representante.

La condición de compatibilidad en la base de cargas define el proyector
diagonal (1,0,0). Al pasar a la base de Fourier se convierte en la matriz
con todas las entradas iguales a un tercio. El rango uno se conserva
al transformar también el operador. La etiqueta «primera» depende de
la base. No se ha calculado el rango de la matriz de masas ni se ha
demostrado que la suma de amplitudes de esa dirección sea distinta de cero.

## R2346 · Qué signos sobreviven al cambio de convención

**Álgebra exacta de red.** Corregimos la atribución del diario anterior.
El cierre es R2333 y el cociclo bilineal es R2334. Para la primera
etiqueta de 61, escribimos y para la pata central ya multiplicada por
el giro al cuadrado. Las dos primeras patas del producto son A−y e y,
con suma A fija. El tercer factor depende de A y de la última pata,
así que se cancela en el cociente. Contamos las tres imágenes, incluida
la de referencia, de los seis vectores de R2345.

A igual orientación, dos vectores difieren en seis veces una fila
entera. Al aplicar la proyección móvil, con denominador tres, sus
imágenes difieren en una fila par. Luego cualquier signo bilineal
sobre filas módulo dos coincide para los seis. El carácter de R2335
también coincide en las 18 imágenes, por ortogonalidad a β.

En el origen entero del test, el exponente del signo es
$(A-y)Ey^t$ con E de R2334. Los dos exponentes relativos respecto a
la imagen de referencia son (1,0). Reasignemos al operador de fila x
el signo de exponente $x_i x_j$ sumado sobre los tres giros de x.
Su polarización añade a E una forma simétrica de diagonal nula
invariante por el giro. Con los pares de coordenadas (2,1) y (7,2),
numeradas desde uno, las cuatro combinaciones dan los cuatro patrones.
Son cambios de base de los operadores, que requieren cambiar también
los factores externos. El conmutador para las 18 parejas sigue siendo
−1. Por separado, trasladar todas las y por las dos primeras filas de
la identidad menos el giro, compensando en la primera pata, también
realiza los cuatro patrones. Esto último cambia los levantamientos.

## R2347 · Una órbita de seis ternas cerradas por orientación

**Simbólico.** Ordenamos lexicográficamente los seis vectores. Restar
al primero el segundo, tercero o cuarto y dividir por seis da tres
raíces de norma cuadrada dos. Las dos primeras tienen producto uno,
la tercera es ortogonal a ambas. Reflejamos en cada raíz a la vez en
las tres hojas. Las matrices enteras preservan la métrica, conmutan con
el giro y fijan las proyecciones externas y el desplazamiento. Actúan
por (12)(45), (13)(46) y (14)(25)(36). Son las permutaciones de un
triángulo en ambas caras y el intercambio de caras de un prisma recto.
Las aristas tienen longitud cuadrada 72 en la métrica de raíces.

Para que la acción respete también el cierre hace falta fijar la última
pata z. Sus seis productos con las raíces de las dos primeras hojas
pueden anularse sumando una diferencia de giro. La matriz de esos seis
productos sobre las diferencias tiene seis divisores de Smith iguales
a uno. En la tercera hoja se anulan entonces por la proyección fija.
El test construye z y comprueba la permutación simultánea de la pata
central y de la primera, obtenida por cierre, en las tres orientaciones.

Esto relaciona seis levantamientos sin identificarlos como seis estados
físicos independientes. Falta levantar las reflexiones a los operadores
torcidos y calcular la acción del estabilizador sobre el vértice.

## R2348 · Las tres reflexiones admiten signos simultáneos

**Simbólico sobre la red entera de R2334.** Fijamos el cociclo bilineal
E, el giro R de orden tres sin signo adicional y las tres reflexiones de
R2347. Para cada reflexión A, el exponente del signo de una fila x es

$$
q_A(x)=xQ_Ax^t+x\ell_A\pmod 2 .
$$

La matriz Q de partida de cada reflexión satisface
$Q_A+Q_A^t=AEA^t-E$ módulo dos. La diferencia entre dos soluciones
es aditiva y queda parametrizada por los 28 bits de la columna ℓ.
Así se cubren todos los signos binarios en esta convención.

Para una palabra de reflexiones sumamos cada exponente evaluado en la
fila ya transformada por los pasos anteriores. Imponemos los tres
cuadrados, el cubo del producto de las dos primeras, los cuadrados de
los dos productos con la tercera y la conmutación de cada una con R.
En cada relación la acción sobre filas es la identidad y la polarización
de la suma es cero. Basta igualar a cero la diagonal, incluido el término
lineal. La reducción módulo dos da rango 56 en 84 incógnitas sin
contradicción. Quedan 28 elecciones binarias independientes.

### La reflexión que fija el primer vértice

Aplicamos la primera reflexión, luego la segunda y otra vez la primera.
Esta palabra fija por separado las tres filas del producto cerrado y
su suma. Los exponentes sobre los tres factores tienen rango afín tres
y el de la suma es su suma módulo dos. El resultado coincide en las tres
orientaciones. Para cada generador, incluso cuando permuta los vértices,
el producto de signos coincide con el signo de la suma en las 18 ternas.
Se comprueba como identidad afín en los caracteres, antes de elegirlos.

Pedir signo positivo sobre la suma para los tres generadores aumenta el
rango a 58. En el estabilizador quedan los cuatro patrones con un número
par de signos negativos. Cambiar la base mediante un carácter binario
invariante por R da tres direcciones de cambio en los levantamientos y
ninguna cambia esos signos del estabilizador. Para enumerar los caracteres
basta aplicar la suma de las tres potencias del giro, que sobre los
invariantes multiplica por tres, igual a uno módulo dos.

Incluso exigir signo positivo en cada factor de las 18 ternas para los
tres generadores es compatible. El rango sube a 62. El test recupera
una solución poniendo a cero las variables libres y comprueba todas las
ecuaciones originales. Esta elección adicional no está impuesta por la
red. El cálculo deja abiertos el levantamiento del giro físico completo
y los factores de los operadores torcidos. No determina una amplitud.

## R2349 · El generador de la tabla y los signos del prisma

**Álgebra exacta en la red exportada.** El plan anterior trasladaba
el orden doce de R2243 al cálculo del prisma. La tabla de R2315
ya incorpora el cambio de marco de `toral_orb`. Parte de la acción
izquierda se expresa ahora mediante el desplazamiento h. Usamos la
matriz A de la tabla antes de la conjugación derecha adicional y
mantenemos el giro R de las tres hojas de R2334.

A tiene orden seis. La diagonal de su cubo multiplicado por la métrica
es par. Para comprobar el orden directamente, con el cociclo E de R2334
tomamos la parte triangular superior estricta de $AEA^t-E$ módulo dos.
Ajustamos un carácter lineal para anular la forma cuadrática en la base
fija de A y sumamos sobre las tres imágenes por R. Esta base tiene rango
diez tanto sobre los racionales como módulo dos. La polarización se
anula sobre el subespacio fijo y el promedio conserva la condición de
signo positivo. La suma de la forma sobre las seis potencias de A tiene
diagonal y polarización nulas módulo dos. El signo acumulado es por
tanto positivo en toda la red. Además, seis veces h es integral y h
queda fijo por A y por las tres reflexiones.

Para una reflexión M igualamos los signos de aplicar M y A en ambos
órdenes. Si Q y P son sus matrices cuadráticas respectivas, la diferencia
sin el carácter libre es

$$
Q+MPM^t-P-AQA^t .
$$

Su polarización es nula. Su diagonal aporta el término independiente
y el carácter libre se evalúa sobre la identidad menos A. El resultado
es independiente de la elección de levantamiento estándar de A que
conmute con R. En efecto, dos elecciones difieren por un carácter
invariante por R que se anula en los fijos de A. La suma T de las
tres potencias de R actúa como la identidad sobre ese carácter módulo
dos, y se verifica $(M-1)T(A-1)=0$.

Los rangos de R2348 pasan de 56, 58 y 62 a 68, 70 y 74 en las mismas
84 incógnitas. Quedan 16, 14 y 10 parámetros binarios respectivamente.
En el segundo caso siguen disponibles los cuatro patrones pares del
estabilizador. En el tercero sigue habiendo elecciones positivas en
las 18 ternas. El orden seis obtenido aquí es el de la acción sobre
la red en este marco. No cambia el cálculo de R2243 en el original
ni fija el transporte de los operadores torcidos.

## R2350 · Qué simetría conserva la deformación mixta

**Simbólico sobre R2309 y R2347.** En la base fija de la tabla tomamos
la dirección (0,0,0,0,4,9,1,3,−3,−3) usada en la exportación de la
deformación. Proyectamos sobre el primer bloque para obtener f. Sus
tres imágenes suman la dirección original. El plano izquierdo que
se mezcla con el derecho tiene filas $f-fA$ y $fA-fA^2$. Su matriz
de productos es 38 veces la matriz de diagonal dos y entradas cruzadas
menos uno.

Los doce movimientos del prisma dejan quietas las coordenadas derechas.
En el cambio de R2309 cada vector de la base derecha adquiere una
componente no nula en su pareja izquierda para parámetro no nulo
y regular. Por eso conmutar con ese cambio exige fijar las dos filas
izquierdas por separado. También basta, por ortogonalidad. De los doce
movimientos quedan la identidad y la reflexión que fija el primer
vértice de R2348. Esta fija también el cuarto e intercambia segundo
con tercero y quinto con sexto.

Control independiente del reparto para las filas centrales elegidas
en R2347. Si L contiene las dos filas y G es la métrica, el producto
de una fila y con el plano es $p=yGL^t$. La norma cuadrada proyectada
es $p(LGL^t)^{-1}p^t$. Multiplicada por 57 da los cuadrados de
32, 2, 2, 8, 22 y 22 en las tres orientaciones. Son solapamientos de
representantes de red. No son masas, intensidades ni multiplicidades
de familias. El proyector $GL^t(LGL^t)^{-1}L$ da además una cota más fuerte.
Solo esos mismos dos movimientos conservan el plano izquierdo incluso
como conjunto. Ninguna rotación puramente derecha puede recuperar
los otros diez manteniendo su acción izquierda y exigiendo conmutación
con la misma deformación. No se clasifica aquí el grupo completo de
simetrías de la teoría ni se suma sobre todos los representantes.

## R2351 · La raíz espectadora distingue qué signos se extienden

**Simbólico sobre las filas enteras de R2350.** Sea S la reflexión
que sobrevive y A el generador de R2349. Como origen elegimos una
solución del sistema de rango 74, con signo positivo sobre cada factor.
Se obtiene anulando las variables libres y evaluando la palabra que
representa S. Comprobamos de nuevo el cuadrado, la conmutación y los
54 signos de esta solución.

Cualquier otro levantamiento binario de S para el mismo cociclo difiere
por un carácter, con exponente $xv$ sobre la fila x. Para que S al
cuadrado dé la identidad y conmute con el mismo levantamiento de A,
la columna v debe satisfacer, módulo dos,

$$
(1-S)v=0,\qquad (1-A)v=0.
$$

El signo menos equivale al más módulo dos. La conmutación con el giro
de hojas no añade ninguna ecuación independiente. Quedan nueve parámetros
binarios. Restringir los levantamientos simultáneos de las tres reflexiones
da un subespacio de dimensión ocho. Si normalizamos a positivo el signo
sobre la suma de las tres filas, las dimensiones son ocho y siete.

### Una prueba necesaria y suficiente

Sea p la tercera raíz de R2347 en la primera hoja. Es exactamente la
opuesta de la raíz aislada de R2339. Las filas p, pA y pA² son ortogonales,
de norma cuadrada dos. A las permuta cíclicamente, el desplazamiento
tiene producto cero con ellas y S las fija una a una. En la convención
del test, el levantamiento de A las permuta sin signos y el origen
elegido para S tiene signo positivo sobre las tres.

En la imagen de las restricciones siempre se cumple $pv=0$. En el
sistema de S sola esta condición tiene rango uno adicional. Por igualdad
de dimensiones, **el signo positivo en p equivale a poder extender
el levantamiento al prisma** bajo las condiciones anteriores. Las otras
dos filas dan el mismo criterio por conmutación. Como S fija p, cambiar
la fase de ese estado de base no cambia su signo bajo S.

### Lo que las ternas pueden medir

Las 54 evaluaciones de caracteres sobre los tres factores de las 18
ternas tienen rango tres en ambos espacios, o dos con la normalización.
Los perfiles son idénticos en todas las ternas para cada elección. En
particular, las dos ternas fijas tienen el mismo signo total y en cada
pareja el producto de los signos de ida y vuelta es positivo. Fijar
todos esos valores todavía deja libre el signo de p en el sistema
residual, comprobado añadiendo su fila a las 54 evaluaciones.

La extensión se refiere al punto simétrico. No restituye las operaciones
que dejan de conservar la deformación. Falta averiguar si las dos
opciones se distinguen en un operador físico del punto deformado y
si el transporte desde el punto simétrico impone continuidad.

## R2352 · El detector de raíz se aparta del sector de corrientes ligeras

**Álgebra exacta para los momentos de la red.** En el primer bloque
generamos las 72 raíces por reflexiones simples. Para que una fila
detecte por sí sola el bit de extensión exigimos que anule todas las
variaciones heredadas del prisma y que sea independiente de las
ecuaciones de la reflexión aislada. Antes de normalizar el signo total
solo pasan p y su opuesta. Por la permutación cíclica esto cubre también
los dos bloques siguientes. No es una búsqueda en todos los sectores.

En el orden de R2351 los productos de las tres filas con las dos bases
izquierdas de R2350 son (4,0), (−4,4) y (0,−4). Aunque suman cero, cada
proyección tiene norma cuadrada 16/57. El generador permuta los tres
estados sin signos ni fases de desplazamiento, así que en el espacio de
momentos su suma normalizada por la raíz de tres es invariante.

Sea t el parámetro de la mezcla de R2309 en la componente conectada a
cero, con $38t^2<1$. El coeficiente de mezcla es $2t/(1-38t^2)$.
Multiplicando su cuadrado por 38 y por la norma proyectada, y dividiendo
por dos para pasar de norma a peso, obtenemos en cada lado el incremento

$$
\Delta h = \frac{64t^2}{3(1-38t^2)^2}.
$$

La igualdad de los incrementos conserva la diferencia de pesos.
Una suma de tres estados propios de igual peso conserva ese peso.
Sumar primero los tres momentos y elevar al cuadrado habría dado cero
incorrectamente. Las filas de pesos iniciales (1,0) dejan por ello
de ser corrientes puramente izquierdas para t distinto de cero. Esto
no da la masa de una familia ni determina una amplitud de sectores
torcidos.

## R2353 · La reflexión conserva un par de traslaciones de familia

**Simbólico sobre la red de R2313.** Sean A el giro exportado y S la
reflexión de R2350. Tomamos las doce filas de caracteres de R2313 y
multiplicamos a la derecha por $(1+S)(1+A^3)$. Las nuevas filas son
fijas por S y por el cubo de A. Módulo tres tienen rango once. Junto
con las diez filas de la red fija alcanzan rango doce. Elegimos dos
cuyo emparejamiento en el sector dos vale uno. Sigue siendo no degenerado
en los sectores uno, cuatro y cinco.

**Interpretación condicionada.** En una carga fija con tres copias,
supongamos que los operadores de traslación actúan como en R2313 y que
la reflexión se realiza en el sector torcido, con cuadrado escalar.
Si los operadores se conservan salvo fases, cada fase tiene cubo uno
porque el cubo de la traslación es escalar. También tiene cuadrado uno
por la reflexión. Por tanto ambas son uno. Una matriz que conmuta con
el reloj es diagonal y, al conmutar con el desplazamiento cíclico,
sus tres entradas son iguales. Esta reflexión no selecciona una copia
en ese espacio. El argumento requiere preservar la carga, y no determina
la fase común. Tampoco convierte en simetría todo filtro de R2345.

## R2354 · El intercambio que queda es un cambio de color

**Álgebra exacta sobre las diez cargas.** La reflexión intercambia las
dos últimas coordenadas sin modificar las otras ocho. Es precisamente
la reflexión en la diferencia entre el segundo y el tercer peso de
color de R2320. La raíz tiene longitud cuadrada dos tercios y aparece
en la tabla de vectores sin masa. Reconstruir las tres reflexiones de
hoja con la tercera raíz simple del primer bloque reproduce la matriz
entera de 28 dimensiones de R2350.

Las filas 101, 61, 105 y 49 quedan fijas, al igual que los singletes
del soporte de R2324 y los dobletes 94, 119 y 100. En cambio, en el
operador de siete campos de R2313 los pares de pesos (51,60) y (52,59)
se intercambian y (53,58) queda fijo. Cada par, con 105, 94, 90 dos
veces y 80, suma cero en las diez cargas. Una segunda reflexión de
color, ajena al prisma residual, completa las seis permutaciones de
los colores y conecta esos tres pares. Todas conservan la deformación
mixta. No se han encontrado tres familias nuevas por este recuento.

El núcleo entero común de las dos reflexiones se calcula por Smith.
Dentro de él resolvemos la invariancia por A módulo tres. Las diez
filas obtenidas alcanzan rango doce al añadir las direcciones fijas
de A. Su emparejamiento del sector dos sigue teniendo rango dos.
Así se puede escoger el mismo par de traslaciones para los tres colores.

## R2355 · La extensión a color no decide el signo espectador

**Simbólico sobre los operadores de red antes de imponer los sectores
torcidos.** La segunda reflexión B mantiene la parte lineal A pero
no el desplazamiento h. Sea v la raíz de la primera hoja usada en B.
El producto de h con v vale menos un tercio. Sobre el toro de fases,
completamos B mediante una traslación $y=-v(A+2A^2)/3$. Con filas y
acción por la derecha se verifica

$$
y(1-A)+hB-h=v,\qquad y(1+B)=0,\qquad
y(1+SB+(SB)^2)=0.
$$

La primera diferencia es integral y por tanto invisible en las fases
de filas enteras. Las otras dos identidades preservan el cuadrado y
la relación de las dos reflexiones. Este ajuste es de orden divisor
de tres. No se presupone que una fila integral actúe trivialmente en
un módulo torcido.

Por separado resolvemos los signos de ambas reflexiones, manteniendo
el cociclo, el giro de hojas y el levantamiento de A de R2349.
Los dos cuadrados, las conmutaciones y el cubo del producto dan rango
46 en 56 incógnitas binarias. Las soluciones proyectan con rango nueve
sobre la primera reflexión y cumplen sus ecuaciones intrínsecas de
R2351. Como ese espacio tiene dimensión nueve, todas las posibilidades
se extienden, incluidas las dos elecciones sobre la raíz espectadora.
Esto prueba compatibilidad con las relaciones discretas, sin imponer
todavía el representante de color generado por las corrientes continuas.

## R2356 · Una condición adicional distingue el signo espectador

**Simbólico bajo una condición explícita.** Exigimos a los dos
generadores de color que actúen con signo positivo sobre las filas
enteras ortogonales a todas sus raíces de hoja. Esta condición modela
una acción puramente de color en esos estados. No se deduce solo de
las relaciones discretas de R2355.

El núcleo común tiene rango 22. En él las polarizaciones de los signos
se anulan, así que basta imponer la condición en una base entera. La
corrección afín de R2355 también es ortogonal al núcleo. El rango del
sistema binario sube de 46 a 54. Quedan dos parámetros, uno visible
en la primera reflexión. La raíz espectadora está en el núcleo común.
Su signo necesariamente positivo permite extender la primera reflexión
al prisma en el sentido de R2351.

En las 18 ternas elegidas los exponentes de la primera reflexión son
siempre (1,0,1), con producto positivo. Esta afirmación se refiere a
filas enteras. Hay una comprobación decisiva de por qué no se deben
leer esos signos directamente en el Higgs. Las sumas de imágenes por
las tres hojas de cada una de esas filas cambian bajo la segunda
reflexión. Al reponer tres veces el desplazamiento del sector
correspondiente (cinco, dos y cinco), cada suma queda fija por ambas.
Falta transportar las fases de los operadores torcidos para decidir
el signo de los campos, además de conservar sus cargas.

## R2357–58 · Representantes construidos con las raíces de color

**Álgebra exacta sobre la red entera.** Sean G la métrica, E el cociclo
bilineal elegido en R2355, x una fila entera y r, s las dos raíces simples
de una hoja. Su producto es −1. Escribimos x·r para xGrᵀ. A la reflexión
x ↦ x − (x·r)r le asignamos el exponente binario

    qᵣ(x) = (x·r)(xErᵀ) + x·s    módulo 2.

El signo es negativo para exponente impar. La polarización del primer
término compensa el cambio de E. Al aplicar dos veces la reflexión, ese
término aporta x·r módulo dos porque rErᵀ es impar. El segundo término
aporta lo mismo por el producto −1, de modo que el cuadrado es trivial.
La fórmula vale cero en el complemento común. Componiendo en las tres
hojas comprobamos ambas involuciones, el producto de orden tres y la
compatibilidad con las dos acciones de marco. Se recuperan el signo
positivo espectador y el patrón de R2356. La traslación de orden tres
de R2355 se mantiene aparte.

Quedan cuatro elecciones binarias en R2356. Para cada raíz simple
sumamos sus tres imágenes y multiplicamos la columna resultante por G.
Llamemos d a esa columna. Cambiar la base por el signo de exponente xd
conserva ambos marcos. Para una reflexión M cambia el exponente en
x(1−M)d. Para la propia raíz se obtiene el doble de d, invisible módulo
dos. Para la otra se obtiene la columna de la otra raíz con signo menos,
no nula módulo dos. Las dos conjugaciones actúan así independientemente
y agotan las cuatro elecciones. Hay una sola clase bajo estos cambios
de base. Esto no construye operadores sobre los estados torcidos.

## R2359 · Prueba independiente sobre los estados sin masa

**Comprobado por código con enteros.** Una carga de Cartan nula también
puede ser el centro de un multiplete. Para distinguirlo de un singlete
sumamos por separado las seis raíces de color a cada vector de diez
cargas de las filas 101, 61, 105, 49, 94, 90, 80, 119, 100, 65, 72 y 76.
Ninguna de las 72 imágenes aparece en el espectro mixto, incluso
ignorando el sector y los osciladores. En cambio, cada fila de las ternas
51–53 y 58–60 alcanza exactamente las otras dos de su terna.

Suponiendo completo el espectro sin masa y conservadas las corrientes
de color, sus modos cero conservan la masa. Todos los operadores escalera
aniquilan por tanto las doce filas, incluidas sus multiplicidades. Las
dos cargas de Cartan se anulan también. Una transformación puramente de
color actúa trivialmente en ellas. Esto permite el invariante de color
del par conjugado y deja libre su coeficiente. Una operación que además
actúe sobre las familias o el vacío requiere un análisis independiente.

## R2360 · El alineamiento distingue las dos reglas de familia

**Resultado condicional, álgebra exacta.** En el punto ampliado usamos
el soporte de momentos de R2318. Suponemos la identificación de sus
etiquetas con la base de reloj y desplazamiento de R2314. Admitimos
coeficientes independientes por órbita y el carácter trivial del reloj.
No transportamos el resultado al punto deformado.

Las etiquetas q,u,c,h,v,w corresponden a Q,U,C,H,V,V. Las últimas dos
se toman sin orden. Los 54 componentes cumplen q+u+c−h−v−w múltiplo de
tres. Cada órbita de desplazamiento tiene un solo representante con q
cero, dejando 18 coeficientes. Fijada la diferencia u−q módulo tres,
cada órbita alimenta tres posiciones de la matriz, una por fila i,
con entradas proporcionales a

    C[c+i] H[h+i] V[v+i] V[w+i]

usando índices cíclicos. El carácter de desplazamiento multiplica cada
columna de la tabla de órbitas por una fase no nula. Para C=(1,2,3),
H=(2,3,1), V=(3,1,2) el rango es tres para cada diferencia. Al estar
las tres diagonales cíclicas disjuntas, el espacio generado tiene
dimensión nueve. Los menores no nulos dan el mismo resultado genérico.

Si C y V se concentran ambos en la etiqueta cero, solo quedan (q,u,h)
iguales a (1,2,0) y (2,1,0). El rango de **cada matriz** queda limitado
a dos, incluso para H arbitrario, y es cero si H[0] se anula. Por
ciclicidad vale para cualquier eje común. Precisamente el ejemplo de
R2314 que generaba todas las matrices con C y V sobre el primer eje
pierde esa propiedad al añadir R2318. Un acoplamiento distinto o una
deformación puede levantar el cero. Falta derivar la identificación de
bases, los coeficientes y las direcciones físicas.

## R2361 · Cómo se levanta el cero en el punto ampliado

**Simbólico bajo las hipótesis de R2360.** Normalizamos los dos campos
a C=(1,x,y), V=(1,z,t). Los cuatro parámetros son desviaciones complejas.
El carácter de desplazamiento da a las tres filas fases cuyo producto es
uno. Cada conclusión sobre el determinante vale para los tres caracteres.

Si x=z=0, el bloque de filas y columnas 0 y 2 es nulo. Si y=t=0, lo
mismo ocurre con 0 y 1. Dos filas solo pueden ocupar una columna.
Esto vale con H arbitrario y a cualquier amplitud de esas desviaciones
dentro del operador estudiado. Por tanto cada monomio del determinante
necesita un factor de (x,z) y otro de (y,t). No hay término lineal.

El término cuadrático es bilineal entre esos dos pares. En el orden
indicado, con H=(1,2,3) y coeficientes iguales al ordinal de cada
representante en la enumeración de canales empezando por uno, su matriz
tiene filas (4350,11700) y (6504,23058). Su determinante no nulo prueba
que la forma es genéricamente no degenerada. No excluye direcciones
de cancelación. Los números son un testigo algebraico sin unidades.

Con H=(1,0,0), asignamos peso dos a x,y y uno a z,t. Sumando el coste
mínimo de las entradas de cada permutación en el determinante, el mínimo
global es cuatro. El mismo testigo de coeficientes da términos no nulos
xy, xt², yz² y z²t². Así, con C fijo sobre el eje, al variar solo V la
primera contribución genérica es de cuarto orden. Al variar solo C con
V fijo es de segundo orden.

Si en el origen hay dos valores singulares no nulos, el tercero es el
módulo del determinante dividido por el producto de los otros dos. Por
continuidad, hereda el orden indicado con normalización regular. No es
una predicción para las masas físicas. Otros operadores, las direcciones
del vacío o una correlación de coeficientes pueden cambiarlo.

## R2385 · Seis ramificaciones con las cargas del operador axial

**Simbólico.** Usamos el marco ampliado de R2330 y la rotación pura R
de las tres hojas. Ordenamos las filas 51, 60, 105, 94, 90, 90. Los
exponentes de R son a = (2,2,2,1,1,1). Tomamos una etiqueta común
en las tres primeras y la opuesta en las tres últimas. Para la fila 80
usamos el promedio de su levantamiento sobre las tres hojas, que es
entero y conserva la carga. No variamos esta séptima fila.

Cada levantamiento y se transporta por R elevado a la suma de exponentes
anteriores. Para las tres elecciones de etiqueta la suma transportada,
incluida 80, tiene promedio entero. Tras devolver los 24 desplazamientos
queda únicamente el vector derecho (0,−6,0,6,0,0,0) en sextos. Restar
a la primera fila la parte móvil de la suma cierra exactamente el producto
sobre el compensador fijo sin alterar ninguna carga externa.

Sea K el núcleo entero de las cargas, de rango doce. Las diferencias
transportadas suman cero y cada una recorre K. Cambiar el origen por x
añade a cada fila x(1−Rᵃ) antes del transporte. La suma telescópica
desaparece. La primera diferencia así obtenida recorre K por Hermite
y su núcleo es el espacio fijo, que no cambia ninguna otra fila.
Fijamos por tanto la primera diferencia a cero y la sexta por cierre.
Quedan cuatro copias libres de K, de rango total 48. Cada par de pesos
de hoja tiene índice tres por R2335. En total el índice es 3⁴ = 81.
Es un índice entre redes de diferencias, no un número de estados físicos.

## R2386 · Qué cambia al rodear otra inserción

**Simbólico en el mismo problema integral.** Reducimos K módulo K(1−R).
Smith deja seis coordenadas ternarias por copia. Para una fila x escribimos
w(x) = x(1−R) en ese cociente. Es independiente del levantamiento.
Intercambiar (x,a) con (y,b) deja primero (y,b) y después
((x+y(Rᵃ−1))R⁻ᵇ,a), por conservación del producto ordenado.
La fila x gana b w(x) − a w(y) al reducir la diferencia, porque R actúa
trivialmente en el cociente. El segundo intercambio cambia y en la
cantidad opuesta. Para pares no contiguos se transporta el par y se
deshace el transporte. Las diferencias solo se permutan en el cociente,
por lo que los términos del transporte se cancelan.

Calculamos los quince generadores de trenzas puras. Para volver a fijar
la primera fila se resta a cada incremento el primero multiplicado por
2a, pues dos es su propio inverso módulo tres. Sobre las 24 coordenadas
libres, las traslaciones tienen rango nueve para cada etiqueta.
El carácter de R2335, que evalúa la diferencia de hojas contra la raíz
β módulo tres, desciende al cociente y la imagen en las cuatro copias
tiene rango cuatro. Cada órbita reducida recorre las 81 combinaciones
del carácter con la misma multiplicidad, 3⁵ = 243. Una suma uniforme
anularía todo carácter no trivial por la suma de las tres raíces cúbicas
de la unidad. Falta calcular la transformación de los pesos de período
y de los cociclos antes de aplicar esa cancelación a R2383.

## R2387 · Un recorrido que cambia la fase puede deformar el peso

**Simbólico.** Usamos el doble intercambio de R2386. En cada coordenada
móvil R satisface 1+R+R²=0. Para los dos exponentes a,b el cambio tiene
imagen en los pares (t,−R⁻ᵃt), porque conserva el producto. En esa
imagen la acción es multiplicación por R elevado a −a−b. El cambio
alcanza todo el plano racional ya variando solo la primera pata.

Esto sobrevive al cierre y al cociente. Una tercera pata compensa el
producto inicial y una cuarta, sin cambio, impide que una variación
local no nula sea conjugación común. Para patas separadas conjugamos
por el transporte que las aproxima. Si los exponentes coinciden,
la acción tiene orden tres. Si son opuestos, es I+N con N no nulo
y N²=0. Tras n vueltas resulta I+nN. Ninguna forma positiva definida
fija puede ser invariante porque el cuadrado de la longitud de un
vector con Nv distinto de cero crece cuadráticamente. Este argumento
se aplica a la parte lineal incluso con un desplazamiento afín.

Los seis pares iguales generan rango tres en las fases reducidas,
los nueve opuestos generan rango cuatro por sí solos. Por tanto
recorrer todas las fases es compatible con deformar la forma positiva.
El orden finito tampoco prueba que se conserve la métrica elegida.

## R2388 · Simetrías a períodos polarizados fijos

**Argumento condicional con parte simbólica.** Tomamos la curva lisa de
tres hojas de R2384, con ramificación total en las seis marcas de 0 a 5.
Su género es cuatro por Riemann–Hurwitz (−6+12=6=2g−2).
Consideramos solo acciones sobre ciclos integrales que conservan la
polarización principal y la estructura compleja, conmutan con el giro
de hojas y actúan igual en cada dirección interna. Se presupone la
identificación compatible de la acción en las diferencias móviles
con la de esos ciclos, o su dual. No suponemos que todas las simetrías
del correlador sean de esta clase.

Por [Torelli fuerte, teorema 2.4.7](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/books/avtheory.pdf#page=29),
una acción así sobre la jacobiana que fija el origen viene de un
automorfismo de la curva salvo signo. La fidelidad de la acción de la
curva implica que ese automorfismo conmuta con R. Desciende, pues,
a la esfera y conserva los exponentes locales. R2384 deja solo la
identidad en la base, ya que la reflexión invierte los exponentes.
Sobre la identidad solo quedan las tres rotaciones de hojas.

En las diferencias reducidas de R2386 toda trenza pura actúa linealmente
como la identidad. El signo negativo actuaría como menos la identidad
en característica tres y queda excluido. Tampoco aparece una traslación
libre adicional en el problema de levantamientos. Sobre los racionales
se pueden promediar todas las filas por separado. Estas filas fijas
cierran sobre el mismo compensador, y cada intercambio simplemente
las permuta. Toda trenza pura fija por tanto ese origen racional,
aunque no pertenezca a la fibra entera. La acción lineal determina
la afín. Esto no controla fases de cociclos.

El giro global de las filas es admisible como cambio de hoja. Su
diferencia en las seis fases de R2335 es (0,0,1,1,2,2) para cada
etiqueta, comprobado con los levantamientos enteros. Al fijar la
primera y eliminar la última queda (0,1,1,2). El inverso genera la
misma recta. El grupo de hojas divide las 81 etiquetas de fase en
27 ternas. Para la imagen de trenzas puras a períodos fijos esto da
una cota de tres por órbita, sin exigir que el giro se realice por
una trenza concreta. Un carácter lineal de coeficientes (p,q,r,s)
es constante en una terna si q+r+2s es múltiplo de tres. Los demás
se cancelan solo al sumarlos con pesos iguales en la terna. Falta
incluir las formas de las corrientes y las fases de los vértices.

## R2389 · Identificación entera por caminos levantados

**Argumento celular y comprobación entera.** Tomamos seis lazos basados
en un punto común de la esfera recortada. Su producto bordea la cara
complementaria. Al levantar hay tres vértices, dieciocho aristas,
tres caras del producto y seis discos que cierran las ramificaciones.
El disco de cada lazo recorre sus tres aristas. Así una cocadena
cerrada asigna a cada lazo una terna entera de suma cero. Las tres
caras restantes imponen la suma transportada de R2385. Cambiar el
potencial de los vértices suma (1−Rᵃ)x en convención columna. Esta
operación recorre todo el plano entero de suma cero en el primer
lazo, con núcleo constante. Fijado ese lazo a cero, los cuatro
siguientes son libres y el último está determinado. Smith verifica
que las dos columnas de potencial y las ocho de la sección forman
una base saturada de las diez soluciones. Al quitar los potenciales
obtenemos la primera cohomología integral de la curva.

Para relacionarlo con K, usamos los enteros generados por una raíz
cúbica primitiva, que actúa por R. El anillo es euclídeo por la norma
cuadrada compleja. Redondeando las dos coordenadas del cociente en
esa base, el error cuadrado es como máximo 3/4. Tanto K como el plano
de suma cero son módulos sin torsión (multiplicar por el conjugado
reduce a un entero no nulo). Son libres de rangos seis y uno,
respectivamente, por sus rangos enteros doce y dos. Cualquier base
así elegida identifica las diferencias con seis copias del cálculo
celular. La libertad de origen coincide porque en ambos cálculos
el cambio en el primer lazo parametriza todos los cambios, y en los
otros se obtiene por la misma razón (1−Rᵃ)/(1−R²).

La integral de una cocadena sobre un camino concatenado suma la
primera terna y la segunda permutada por el recorrido inicial.
Invertir el camino invierte también el transporte y cambia el signo.
Por tanto el cambio de lazos a y, y⁻¹xy reproduce precisamente
R2386. Esto identifica la acción sobre diferencias, sin fijar una
base ortonormal de cargas. El índice 81 de R2385 se refería a pesos
de hoja independientes, no a una falta de ciclos enteros. Sigue
pendiente identificar qué pesos y cociclos usa el correlador físico.

## R2390 · Girar los momentos manteniendo fijas las corrientes

**Álgebra exacta, aplicación condicional al término de dos momentos.**
Usamos ω cúbica primitiva, G la métrica, R el giro puro y J la corriente
de R2374. Las dos formas η adquieren ω al cambiar de hoja, por lo que su
producto adquiere ω². Un cambio pasivo de base se compensa con la fase
inversa de los coeficientes. No se debe sumar tres veces una misma
expresión por haberla escrito en tres bases.

En cambio, a base fija, cambiamos cada momento móvil p por pR. La
columna GJᵀ es propia de R con valor ω², comprobado en las 28 coordenadas.
Por tanto cada contracción pGJᵀ adquiere ω². Dos contracciones adquieren
ω⁴ = ω. Esto vale para cualquier combinación lineal fija de los ciclos
en cada inserción. No incluye posibles términos independientes de los
momentos. Si el resto del sumando cambia por ω elevado a e en cada paso,
la suma relativa es 1 + ω^(1+e) + ω^(2+2e). Solo e = 2 módulo tres da
tres. Los otros dos valores dan cero. No contamos además el cambio pasivo.

## R2391 · El emparejamiento local da precisamente dos tercios

**Simbólico para el carácter de R2335.** Para la fila entera y con
exponente a igual a uno o dos evaluamos el cambio t = y(R−1) en

    c(t) = t(2+Rᵃ)Gyᵀ módulo tres.

La fila 80 es fija. El desplazamiento fijo no se acopla a t. Se usa
la orientación positiva de R2335, sin introducir una fase ajustable.
Si m es la parte móvil de y, el entero antes de reducir vale −3mGmᵀ/a.
En efecto, para a=1 el producto (R−1)(2+R) es −3 en la parte móvil.
Para a=2 es 3R y el producto de mR con m es menos la mitad de la norma
cuadrada, por 1+R+R²=0 y ortogonalidad.

Cambiar y por otra fila del mismo levantamiento añade un elemento de K.
El cambio en el segundo argumento es invisible por R2334. El cambio
del primero pertenece a K(R−1), sobre el que el carácter se anula
por comprobación en una base entera. Un cambio simultáneo de origen
añade a las diferencias x(1−Rᵃ). La suma de las seis columnas que
multiplican x es cero módulo tres, verificado sin restringir x.
Equivalentemente es tres veces G aplicado a la suma de las partes
móviles transpuestas, entera por el cierre de R2385. El transporte por
potencias de R no altera la reducción de diferencias.

En el orden de R2385 obtenemos (0,1,1,1,1,1) para la primera etiqueta
y (2,0,0,2,2,2) para cada una de las otras dos. Las sumas son 5 y 8,
ambas con resto dos. El mismo incremento vale en cada paso de la terna
por invariancia de G. Por ello el carácter local compensa el producto
de corrientes de R2390. Si las demás contribuciones son invariantes,
la suma sin normalizar triplica el término inicial, que podría ser cero.

**Límite físico.** La elección de signos de R2334 es invariante ante R.
Esto no deduce la acción sobre los operadores torcidos. Invertir solo
el signo del emparejamiento anularía la suma, mientras invertir todo el
recorrido conjuga ambos factores y conserva la compensación. Falta
obtener la orientación relativa y las fases adicionales del correlador.
No se infiere una masa ni un factor tres en una amplitud normalizada.

## R2392 · Las cuatro fases no determinan el emparejamiento

**Simbólico.** Para cada uno de los quince recorridos de R2386 sumamos
c en los dos incrementos. Se puede usar la fórmula de patas contiguas
porque el transporte de ida y vuelta deja los incrementos invariantes
módulo K(R−1) tras restaurar el orden. Ya el doble intercambio de 51
con 60 tiene incremento cero en las cuatro fases y dos en la nueva.
Frente al camino constante es un contraejemplo en las tres etiquetas.

Al añadir esta columna, el rango de las traslaciones completas sigue
siendo nueve y el de las cuatro fases sube a cinco. Cada una de las 81
combinaciones se reparte en tres valores igualmente frecuentes del
emparejamiento, con 3⁴ = 81 residuos por valor dentro de una órbita.
La igualdad de recuentos en estos recorridos no implica igualdad de
pesos a períodos fijos, como muestra R2387.

## R2393 · Del giro de coordenada a la fase de estado

**Cálculo exacto con hipótesis de rotación local.** Usamos el marco
ampliado de R2318 y el levantamiento de R2334. Medimos fases en vueltas.
Para una fila entera y llamamos P a su promedio en tres hojas y b a
P²/2, con la métrica izquierda menos derecha. El giro puro R actúa
solo en la izquierda. Los seis pares de direcciones móviles aportan al
vacío 6 × (1/3) × (2/3) / 2 = 2/3. Para el sector k, de resto a no nulo
módulo tres, una vuelta positiva de la coordenada base actúa por Rᵃ.
En la coordenada cúbica local el giro R da a inverso tercios de vuelta.
Como a es su propio inverso módulo tres, el carácter de estado s que
satisface k s = b + 2/3 módulo uno y 3s entero es

    s = a (b + 2/3) módulo uno.

Es la convención de espín conforme positivo a la izquierda. Estamos
separando el giro puro de la traslación. La fila 80 tiene k=3, promedio
entero de peso b=2 y carácter cero en el levantamiento fijo elegido.
También son fijos el compensador entero promediado de R2385 y el
desplazamiento total de 24 unidades. No asignamos a esos objetos una
nueva fase de vacío.

La fila completa tiene norma par. Así, la fórmula de R2391 para la
parte móvil implica c = −3ab módulo tres. Para el coeficiente dual
de estado el exponente es −3s = c − 2a módulo tres. Los desfases son
(2,2,2,1,1,1,0) en las siete patas. Suman nueve tercios, invisibles
en conjunto. Las fases de estado suman un tercio para cada etiqueta.
El coeficiente dual suma dos tercios, tal como pedía R2390.

## R2394 · Comprobación con las cargas desplazadas

**Aritmética exacta en la convención de la traza.** Llamamos h al
desplazamiento toral completo, v al giro de fermiones (1,2,−3)/6 y
r a la etiqueta derecha exportada en sextos. h² vale 1/18 y v² vale
7/18. El momento desplazado Q = P + k h tiene peso firmado Q²/2
igual a 1/9 en sectores 2 y 4, 1/36 en 5 y 3/4 en 3. No se puede
sustituir b por ese peso conservando sin cambios el resto del cálculo.

En la traza de [front_a3](../src/strings4d/front_a3.py) la característica
temporal de los fermiones lleva menos v antes de conjugar. Por eso
la fase de inserción tiene más r·v. Cada r + k v es semientero en
las tres entradas. Al escribir el cambio de espín cuadrático en
función de las cargas finales, la fase por unidad de desplazamiento es

    t = Q·h + r·v − k(h²−v²)/2.

En efecto, la diferencia entre el espín final (Q²−r²)/2 y el inicial
(P²−(r+kv)²)/2 es k t. La polarización simétrica fija aquí la elección
de t, sin dividir una congruencia por k. Se verifica s+t entero en
cada fila y en las tres etiquetas, incluida 80. La suma de t da dos
tercios módulo uno. Es una comprobación de la descomposición del
proyector con las cargas exportadas. No se multiplica de nuevo por
esta fase en R2391. No determina por sí sola el levantamiento de
todos los operadores de interacción.

## R2395 · La condición izquierda ya está en la derecha

**Simbólico para las inserciones separadas de R2367.** Las dos raíces
del primer plano suman (0,1,0,−1), que cancela el resto derecho de
R2385. No llevan carácter del giro puro de hojas. En el segundo plano
cada raíz positiva tiene producto un tercio módulo uno con el
desplazamiento (1,0,−1)/3. Por el signo derecho aporta menos un tercio.
La corriente izquierda de R2374 aporta más un tercio, y la conjugada
invierte ambos signos.

Con p inserciones positivas y m negativas, la neutralidad izquierda de
los estados pide que 1+p−m sea múltiplo de tres. La conservación derecha
de R2367 exige que 2+m−p sea múltiplo de tres. Las dos expresiones suman
tres. Por tanto el giro izquierdo no añade ninguna exclusión en esta
familia de términos, a cualquier orden. En particular p=2, m=0 pasa.
La condición completa de momento derecho es más fuerte. Siguen siendo
posibles cancelaciones como la de paridad de R2367, términos de
contacto y ceros de la suma sobre ciclos.

## R2396 · Reflexiones que fijan las cargas una por una

**Álgebra exacta en las tres hojas.** Las cargas proyectadas en una
hoja tienen rango cuatro. Entre las 72 raíces solo son ortogonales a
todas las cargas las dos siguientes y sus opuestas, en coordenadas
de raíces simples de R2330:

    r = (0,0,0,1,1,0),    t = (1,1,1,2,1,1).

Son perpendiculares. Aplicamos cada reflexión simultáneamente en las
tres hojas. Ambas preservan la red completa y las siete cargas. Solo
la de r conserva literalmente el desplazamiento. Para t la diferencia
del desplazamiento emparejada con la red tiene denominador tres.
La parte derecha no cambia. Esto no excluye representantes decorados
por fases para t ni clasifica las simetrías que permutan las patas.

La dirección de R2374 en una hoja es d = (−4,−1,−5,−6,−4,1).
Su producto con t es cero y con r es −5. Por tanto su parte impar
es −5r/2 y su parte par es el resto. Sus normas cuadradas reales en
una hoja son 25/2 y 51/2 respectivamente. No son las normas bilineales
de las corrientes complejas de R2374. La media del producto tensorial
de dos copias de d bajo la reflexión es la suma de los cuadrados
tensoriales de ambas partes, de rango dos. Desaparecen los dos cruces.

## R2397 · Por qué la reflexión de r puede actuar sin signo externo

**Comprobación de espectro y argumento de simetría.** La raíz de una
hoja es entera de norma cuadrada dos y ortogonal al desplazamiento.
Sus tres imágenes tienen una suma de corrientes invariante en el
levantamiento de R2334. Con las raíces negativas y la corriente neutra
generan el álgebra diagonal de espín. La raíz proyectada tiene norma
cuadrada 2/3 y cambia las diez etiquetas en sextos por
(0,0,0,0,6,−6,0,−6,−6,0).

El modo cero de cada escalera conserva sector, peso y espín derecho.
Ninguna de las siete filas tiene vecino en ninguno de los dos sentidos
en el espectro exportado. Para las seis primeras se ve además por
energía. El peso izquierdo 1/3 ya agota el presupuesto y sumar la
raíz perpendicular lo aumentaría en 1/3. Para 80 el peso ya es uno.
En consecuencia, en la realización diagonal indicada, ambas escaleras
matan cada estado externo y la reflexión generada por ellas actúa
trivialmente en los siete. La identidad de simetría elimina el cruce
par-impar del correlador completo en el punto ampliado. No fija las
dos funciones restantes ni obliga a que tengan el mismo signo.
