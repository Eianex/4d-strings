# Rango del canal de órdenes seis, tres y dos en orbifolds tipo II de Narain

Estado: `formal` para la obstrucción de rango a partir del conmutador, la
clasificación de ángulos y las cotas enteras. `numerical` para el ejemplo de red
y el toro. `heuristic` para la aplicación física a los correladores.
Convenciones de [CONVENTIONS.md](../docs/CONVENTIONS.md).

## Resultado y alcance

En cuatro dimensiones, tomamos una cuerda tipo II en un orbifold cíclico de
una teoría toroidal de Narain con giro lineal de orden seis. El giro preserva
al menos un espinor en cada quiralidad. Consideramos una pata NS–NS de $g^2$
y dos patas RR de $g,g^3$, obtenidas por medio flujo de primarios de carga
unitaria. En el sector interno se fija una convención quiral común, invirtiendo
el signo de la corriente derecha si se usa el espejo. Esta es la comparación
con el [residuo de rango diez](rr-cubic-amplitude.md). El giro $g^5$ con $g^4,g^3$
se obtiene cambiando el generador. El resultado vale para el rango del
aplanamiento completo en la pata NS.

**`heuristic` (resultado físico).** El rango diez queda excluido incluso
para giros asimétricos. Si $g^2$ rota los tres planos en ambos lados,
una pareja de simetrías con conmutador cúbico obliga a que el rango
sea múltiplo de tres. En los demás casos hay a lo sumo nueve estados
NS–NS del tipo requerido. El resultado amplía la prueba geométrica
de tres bloques. [Prueba geométrica anterior](narain-cubic-blocks.md).

## Cuándo los dos giros tienen los tres planos activos

Sea $a_i\in\{0,\ldots,5\}$ el ángulo en sextos en un lado. Es
supersimétrico si $\sum a_i=0\pmod 6$, en la orientación dada por
el espinor elegido. En el sector $g^k$, sea $t_i=(ka_i\bmod 6)/6$.
Un primario quiral puede tener carga $t_i$ en un plano activo, y
carga 0 o 1 en un plano fijo. En efecto, el peso bosónico mínimo
es $t_i(1-t_i)/2$, el peso fermiónico de carga $r=t_i+n$ es $r^2/2$,
y la diferencia $h-r/2$ es $n(2t_i+n-1)/2$. Los osciladores
adicionales y los momentos en los planos fijos elevan el peso
sin reducir esa diferencia. Se deducen dos condiciones necesarias.
La edad $\sum_i t_i$ en cada pata es a lo sumo uno. En cada plano
la suma de las tres cargas antes del medio flujo debe ser uno
para que el medio flujo de las dos patas RR las neutralice. Por
tanto la suma de las tres fracciones $t_i$ en ese plano es a lo
sumo uno. [Selección de cargas y vértices](mixed-order-type-ii.md).

**`formal`.** Las posibilidades son las siguientes, salvo permutar
planos. Lean enumera los ángulos en `allowed_angle_classification`
y cuenta los planos activos en `order_three_plane_counts`.
[Pruebas](../lean/FourDStrings/NarainProjectiveRank.lean).

| Ángulos de g en sextos | Planos que rota g² |
|---|---:|
| 0, 0, 0 | 0 |
| 0, 2, 4 | 2 |
| 0, 3, 3 | 0 |
| 1, 1, 4 | 3 |
| 1, 2, 3 | 2 |

**`heuristic` (cota de multiplicidad).** Para $t=g^2$, sea $s$ el número
total de planos activos en las dos quiralidades y $I_2=\Gamma^t$ el
retículo fijo. El número $d$ de vacíos torcidos del retículo a un
momento permitido cumple $d^2|A_{I_2}|=\det'(1-t)=3^s$. Los
primarios quirales sin masa tienen momento fijo cero, si está
permitido por el levantamiento. Si $t$ es no trivial en ambos lados,
cada lado aporta a lo sumo una elección de fermiones. Salvo para
dos giros $(1,1,4)$, se tiene $s\le 5$ y $d\le9$. Si un lado es
trivial puede aportar tres fermiones de carga unitaria, pero entonces
$s\le3$ y $d\le3$. La proyección reduce o conserva esas cotas.
Lean verifica la inferencia aritmética en `order_three_ns_bound`.
[Narain–Sarmadi–Vafa, DOI 10.1016/0550-3213(87)90228-8](https://doi.org/10.1016/0550-3213(87)90228-8).

## Simetría de traslaciones sin elegir un espacio geométrico

**`literature` y derivación reticular.** Para el giro $t=g^k$, sea
$M=\Gamma\cap(\operatorname{Fix}t)^\perp$. El retículo de Narain es par y
unimodular, con emparejamiento izquierdo menos derecho. La proyección
de $\Gamma$ en $M\otimes\mathbb Q$ es $M^*$ porque $M$ es primitivo.
El cociclo de los operadores de momento en el sector $t$ tiene
forma alternante
$$b_t(x,y)=\langle x,(1-t)^{-1}y\rangle\pmod{\mathbb Z},$$
con inverso tomado en el espacio móvil. La identidad
$(1-t)^{-1}+(1-t^{-1})^{-1}=1$ da
$b_t(x,x)=x^2/2=0\pmod{\mathbb Z}$. Su radical es
$(1-t)M^*=(1-t)\Gamma$. La representación de los operadores de
momento sobre un vacío de momento fijo tiene dimensión
$\sqrt{|M/(1-t)\Gamma|}$.
[Horiguchi–Sakamoto–Tabuse, arXiv:hep-th/9202084](https://arxiv.org/abs/hep-th/9202084).

**`heuristic` (acción sobre el orbifold).** Los caracteres del padre
$C_v$ fijan los osciladores y actúan sobre los vértices de momento
$p$ mediante $e^{2\pi i\langle v,p\rangle}$. Si $(1-g)v\in\Gamma$
conmutan con $g$. En el sector $t$ inducen en la representación móvil
el operador cero de $-(1-t)v$, salvo fase escalar. Esto se sigue al
conjugar un operador de momento de $M$ y comparar el cociclo con el
carácter. El signo común no altera el conmutador entre dos caracteres.
Si $v,w$ son fijos módulo $\Gamma$, su conmutador tiene exponente
$$B_k(v,w)=\langle(1-g^k)v,w\rangle\equiv
k\langle(1-g)v,w\rangle\pmod{\mathbb Z}.$$
En la última igualdad, $g^{-j}w$ es congruente con $w$ en cada término de
$1-g^k=(1-g)\sum_{j=0}^{k-1}g^j$. Esta es la misma identidad que
`dot` comprobó para las fibras del modelo heterótico inclinado.
[Análisis de dot](../agents/dot/MIXED-SIX-TRANSLATIONS.md).

Los caracteres admiten levantamientos como simetrías del orbifold cíclico.
En la descripción por defectos, conjugar el álgebra de gauging
$\bigoplus_k D_{g^k}$ por $C_v$ conserva cada sumando. El cambio en la
multiplicación es un 2-cociclo de $C_6$, que se elimina reescalando
los sumandos porque $H^2(C_6,U(1))=0$. Así el levantamiento actúa
sobre las fibras proyectadas y preserva el correlador. La elección
de fases del levantamiento no afecta al conmutador dentro de una
fibra. Los caracteres también fijan las corrientes de los fermiones
y el medio flujo supersimétrico usado aquí.
[Brunner–Carqueville–Plencner, arXiv:1404.7497](https://arxiv.org/abs/1404.7497) ·
[Angius–Giaccari–Volpato, §4.3](https://arxiv.org/abs/2402.08719).

**`formal` (consecuencia para el rango).** Con dos giros $(1,1,4)$,
$g$ carece de fijos y $|\Gamma/(1-g)\Gamma|=9$. La forma alternante
es perfecta en ese cociente, por lo que su grupo es
$(\mathbb Z/3)^2$ y tiene un par de caracteres de conmutador
$\omega=e^{2\pi i/3}$. El mismo par tiene conmutador
$\omega^2$ en $g^2$ y uno en $g^3$. Más generalmente, si cada lado
tiene giro I o II, la parte de orden potencia de tres tiene orden
nueve y sigue siendo perfecta. El aplanamiento entrelaza la acción
en la pata $g^2$ y la dual de la acción en el producto de las otras
dos patas. Su imagen conserva la relación $XY=\omega^2 YX$.
Tomar determinantes en la imagen de dimensión $r$ da
$(\omega^2)^r=1$, luego $3\mid r$. Lean verifica este paso en
`cubic_commutator_dvd_finrank`.
[Prueba](../lean/FourDStrings/NarainProjectiveRank.lean).

## Ejemplo asimétrico con espectros quirales distintos

**`numerical` exacto para la red.** En el punto de $A_2$ con matriz
$A=\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)$,
se pega la misma clase de discriminante a izquierda y derecha.
Una base de la red par unimodular tiene Gram
$\left(\begin{smallmatrix}A&I\\I&0\end{smallmatrix}\right)$.
La rotación $60^\circ$ de las raíces tiene matriz
$R=\left(\begin{smallmatrix}1&-1\\1&0\end{smallmatrix}\right)$.
Tomamos tres planos con acciones $(R,R)$, $(R,-I)$ y $(R^4,R^2)$
en las raíces izquierdas y derechas. Las dos acciones de cada
par inducen el mismo automorfismo en el discriminante de $A_2$.
El giro orden seis actúa integralmente y $p\cdot g^3p$ es par.
Su polinomio característico total es $\Phi_6^3\Phi_3^2\Phi_2^2$.
Una acción geométrica toroidal tiene polinomio cuadrado sobre la
red de Narain, dado el par de acciones sobre momento y enrollamiento.
Así este giro carece de un conjugado geométrico por dualidad T de Narain.
La forma normal de Smith da $(6,6)$, $(3,3,3,3)$ y $(2)^8$
para las partes de torsión de los tres cocientes. Las degeneraciones
sin proyectar son $6,9,16$. El cálculo del conmutador en la base
integral da rango dos módulo tres y las fases opuestas en las fibras de $g$ y $g^2$.
[Pruebas de red](../tests/test_asymmetric_six_torus.py).

**`numerical` para el toro.** Para describir las fases del plano
$(R,-I)$ usamos el determinante quiral
$$D(x,y;\tau)=
e^{\pi i(xy+x)}\frac{\eta(\tau)}
 {\theta[1/2+x,1/2+y](0;\tau)}.$$
En un par primitivo de holonomías, el bloque del plano es
$2D(a/6,b/6)\overline{D(a/2,b/2)}$. Cuando ambos son múltiplos de
tres con alguna holonomía no trivial, el coeficiente es $-4$.
Las constantes normalizan el coeficiente del vacío en las trazas
$(0,1)$ y $(0,3)$. El determinante transforma como
$D(x,y;-1/\tau)=iD(y,-x;\tau)$ y
$D(x,y;\tau+1)=e^{-\pi i/6}D(x,x+y;\tau)$. Si ambos son pares y el par es no trivial, la
derecha es un bloque de los tres caracteres $\chi_j$ de $A_2$.
Para $a=0$ el multiplicador de $D(a/6,b/6)$ es
$-\sqrt3\,\bar\chi_0$. Para $a=2,4$ es
$$-i\left(\bar\chi_0+\omega^{-n}(\bar\chi_1+\bar\chi_2)\right),
\qquad n=(b/2)(a/2)^{-1}\pmod 3,$$
con signo opuesto en $(a,b)=(4,2)$. El signo se obtiene al reducir
el representante tras $T$ y cancelar la fase periódica del fermión.
Con holonomías triviales se usa $\sum_j|\chi_j|^2$. Para los otros
dos planos los bloques son los de una rotación de $A_2$.

En el toro completo los vectores fermiónicos son
$(0,1,1,-2)/6$ y $(0,1,-3,2)/6$. Las trazas de espín usan el bloque
vector menos espinor con fuentes genéricas, que evita la cancelación
supersimétrica a fuentes nulas. Las 36 trazas satisfacen $S,T$ a
63 cifras de trabajo, con tolerancia absoluta $10^{-45}$, para dos
valores de $\tau$. [Pruebas de modularidad](../tests/test_asymmetric_six_torus.py).

**`numerical` para la proyección.** Se extrae el coeficiente sin
masa de carga $(1,1)$ con el momento fermiónico fijado. Las
trazas de $g^b$ en las tres patas son

| Pata | Traza sin masa | Multiplicidad proyectada |
|---|---|---:|
| $g$ | 6 para todo b | 6 |
| $g^2$ | 9 para b par y 3 para b impar | 6 |
| $g^3$ | 16 si b es múltiplo de 3 y $-2\omega^b$ en otro caso | 6 |

La extracción a $\operatorname{Im}\tau=50$ verifica estos
coeficientes con error absoluto inferior a $10^{-20}$. La
simetría alcanza este canal y restringe su rango a 0, 3 o 6.
Queda por evaluar el correlador asimétrico para decidir cuál
de los tres valores se alcanza. [Pruebas de espectro](../tests/test_asymmetric_six_torus.py).
