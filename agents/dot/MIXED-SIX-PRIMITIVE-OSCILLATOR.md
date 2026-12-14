# En Leech, el modo 1/6 existe pero no realiza la pata quiral

**Estado: censo exacto, prueba geométrica para deformaciones de
Narain con el mismo levantamiento y argumento de Ward para
un componente de esfera.** Mismo Leech inclinado de clase
1728 que en el [canal quiral calculado](MIXED-SIX-ROOTLESS-YUKAWA.md).
No es un no-go para otros orbifolds, ni para deformaciones de
campos torcidos fuera de la familia toroidal.

## En los ocho cosets quirales, la pata de orden seis es de momento

Llamo $g$ al giro de orden seis, $\Gamma$ al retículo de
Narain e $I=\Gamma^g$ a la red fija completa. Si $h$
es el carácter de desplazamiento, los momentos de la
pata de orden seis están en $I^*+h$, donde $I^*$ es el
retículo dual. El estado con momento cero sólo está
presente si $h\in I^*$, es decir, si la clase de $h$
módulo $I^*$ es cero. Se usa la cuantización de momento
torcido de [Narain, Sarmadi y Vafa, DOI 10.1016/0550-3213(87)90228-8](https://doi.org/10.1016/0550-3213(87)90228-8).
Para llegar a masa cero a la izquierda se exige
$$
  p_L^2/2 + N_L = 1/6,
$$
con $p_L$ el momento izquierdo y $N_L$ la energía de
oscilador. El modo más bajo aporta $N_L=1/6$, de modo que
una pata que lo use directamente requiere $p_L=0$.
El sector derecho ya satura su presupuesto con las
polarizaciones internas sin masa estudiadas.

La enumeración racional del cascarón $p_L^2\le1/3$
encuentra exactamente 27 momentos de norma cuadrada
$1/3$ en cada una de las ocho clases no triviales de
$h$. No encuentra momentos más cortos ni el origen.
Por tanto **todas** esas patas de orden seis sin masa
usan momento, con $N_L=0$: $(1/3)/2=1/6$.
Esto distingue el salto de energía del vacío y la
manera física de llenarlo. Un oscilador de $1/6$
existe en el álgebra torcida, pero no es la pata
quiral que entra en el Yukawa de Leech.

No basta mover los radios para convertirla en
oscilador. Para cualquier descomposición de Narain
en un subespacio positivo izquierdo $V_L$ y uno
negativo derecho $V_R$, si el giro se conserva
entonces proyectar sobre $V_L,V_R$ conmuta con $g$.
La parte fija real $I_\mathbb R$ tiene firma $(6,0)$:
la proyección derecha de un vector fijo, de existir,
estaría en $I_\mathbb R$ y tendría norma negativa.
Así que es cero. La norma izquierda de todo momento
fijo es siempre su norma de Narain, sin cambiar al
mover esos parámetros. Mantener el mismo carácter
conserva también el coset de momentos. Esto vale
en las trayectorias equivariantes hacia los
[límites de radio grande](MIXED-SIX-CUSP.md) antes
del límite, sin declarar qué ocurre en una frontera
singular ni en la rama del escalar torcido neutro.

## En el coset trivial sí aparecen los modos sin masa a momento cero

Al tomar $h=0$, el cascarón de orden seis contiene el
origen y 18 cargas de norma cuadrada $1/3$. Las 18 se
emparejan como $p,-p$. En el origen se puede excitar el
modo $1/6$: hay dos polarizaciones de esa frecuencia
y tres vacíos por momento, así que hay $2\cdot3=6$
estados neutros por polarización derecha. Para la
proyección cíclica se usa que en el sector $g$ la
acción de $g$ sobre un estado de nivel emparejado es
la fase de espín de hoja de mundo, aquí uno.

También se conservan candidatos oscilatorios neutros
en los otros sectores. En $g^2$, los osciladores
izquierdos de frecuencia $1/3$ vienen de los bloques de
orden 3 y 6: para cada carácter de $g^2$ hay dos
polarizaciones de cada uno, con fases bajo $g$ que
difieren en un signo. Para cada uno de los tres
vacíos, el nivel emparejado hace que $g^2$ valga 1
en el producto. Las dos opciones de signo dan
exactamente dos osciladores proyectados por vacío,
o seis para cada polarización derecha admitida.
En $g^3$, con la polarización NS del canal mixto,
los dos vacíos tienen fases $-1$ y $\zeta_6^5$;
se cancelan con cuatro osciladores de autovalor
$-1$ y dos de autovalor $\zeta_6$, respectivamente.
Aquí $\zeta_6=\exp(2\pi i/6)$.

Este control no reproduce la quiralidad cargada en
el punto de red sin raíces. El cascarón de orden
seis es simétrico; el sector de orden tres sólo
tiene el origen entre momentos fijos por todo $g$,
y las órbitas no fijas emparejan helicidades como
en la [prueba de anomalías](MIXED-SIX-ANOMALY.md).
En $g^3$ las 18 cargas fijas de norma uno dan
trazas de inserción con fases $(1/6,5/6)$ en vueltas,
ambas con parte real $1/2$. La proyección
$(2+4\Re\operatorname{Tr}g)/6$ deja las dos
helicidades por igual. Esta afirmación sobre todo
el espectro cargado no se extiende a puntos
con raíces nuevas sin examinarlos.

## El componente de Ward que funcionaba con momento se apaga

Incluso con los tres estados neutros sin masa, no se
puede reciclar el acoplamiento anterior. En su
componente $g=-1$, la pata de orden dos tiene un
medio oscilador. La pata de orden seis ahora usa un
oscilador $1/6$, que está en el bloque de orden seis
y no siente ese modo. La de orden tres tiene
momento cero y su oscilador $1/3$ tampoco está
en el bloque $g=-1$, que $g^2$ deja fijo.
Por el [conmutador de Ward](MIXED-SIX-WARD.md),
al desplazar el medio modo por la inserción central
queda $\langle a,p_{2,-}\rangle=0$. Ese componente
del cúbico se anula aun si su correlador de vacíos
sin ese oscilador no se anula.

Esto no excluye el otro par de osciladores
proyectados de orden dos, de autovalor $\zeta_6$.
Evaluar su suma completa exigiría un correlador
diferente. Con los tres momentos nulos, la parte
gaussiana de media cero tiene tres inserciones
lineales y se anula por paridad; no se puede descartar
por ese argumento una contribución de soluciones
clásicas con períodos, ni asignarle una fase.

**En consecuencia:** una condición que exija a la
vez la pata literal de oscilador primitivo sin momento
y el espectro quiral conocido no se cumple en este
modelo con carácter fijo. El acoplamiento no nulo
ya demostrado es de otro tipo: dos patas usan
momento y la neutra usa un oscilador. Su existencia
no estaba condicionada a una pata primitiva de
momento cero.

[Pruebas exactas](../../tests/test_mixed_six_primitive_oscillator.py).
