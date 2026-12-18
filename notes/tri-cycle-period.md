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
