# Una inserción en el toro mide el transporte que la traza vacía no ve

**Estado.** Cociclos y soportes comprobados exactamente. Se
evalúa el factor de modos cero en el canal de corrimiento,
en una base de vértices especificada. Falta casar el
intercambio de ciclos con los operadores torcidos compactos
y de gauge. No se asigna todavía una fase al acoplamiento.

## La misma convención a ambos lados de la cubierta

Sean $\Gamma$ el retículo de Leech, $\Gamma_0$ el de
cubierta y $C$ su intersección. En cada base integral
con Gram $G$ tomo el cociclo de signo
$\epsilon(p,q)=(-1)^{p L q^t}$, donde $L$ es la parte
estrictamente inferior de $G$ más media diagonal. Su
conmutador es $(-1)^{(p,q)}$ y su signo diagonal
depende sólo de $p^2/2$. Al restringir ambos cociclos
a $C$, la diferencia es alternante módulo dos: por tanto
la parte superior de esa diferencia da una cochain
cuadrática que identifica los vértices de $C$.

Para un giro $g$ la diferencia $gLg^t-L$ admite la
misma construcción. Para levantar el giro hay que
añadir un carácter a esa cochain. En la cubierta
elegí el que anula la fase sobre el fijo; en el factor
compacto obtenemos el giro geométrico puro, con
$\epsilon((m,w),(m',w'))=(-1)^{w\cdot m'}$.
En la base impuse a la vez fase trivial en el fijo
de base y la identificación de los vértices comunes.
Hermite y Smith permiten resolver ambas condiciones
por un carácter racional. El diagnóstico verifica que
los levantamientos coinciden en $C$ y tienen orden
seis. Esto fija una comparación **de vértices del
retículo**, no de bases de vacíos torcidos.

## La inserción que conserva la traza

Escribo $T=g^3$ y tomo un representante $s$ de una
de las tres traslaciones rotadas que vimos en el
[levantamiento conjunto](MIXED-SIX-ROOTLESS-JOINT-LIFT.md).
Defino $x=s(1-T)\in C$. En el sector espacial
corrimiento $s+\Gamma_0$, sin una inserción
la traza de $T$ no tiene estos estados diagonales.
En cambio $V_x\widehat T$ vuelve al momento inicial
si y sólo si $p(1-T)=x$, es decir, si
$p=s+f$ con $f\in I_0=\Gamma_0^T$.
El corrimiento temporal $3h$ queda incluido en
$\widehat T$ en las fórmulas que siguen.

En una convención de cociclo común, el factor de
modo cero es $A(p)=\eta_T(p)\epsilon(x,pT)$.
Se fija su valor en $s$ usando el vértice de base y
se convierte $V_x$ a la convención de la cubierta.
Sobre todo el soporte, la covariancia de $\widehat T$
multiplica $\eta_T(s+f)/\eta_T(s)$ por el cociente
$\epsilon(sT,f)/\epsilon(s,f)$ además del carácter
$e^{2\pi i(3h,f)}$. La inserción aporta
$\epsilon(x,f)$ y los cociclos cancelan por
$x+sT=s$. Esta relación sobre la cubierta también
se obtiene con la conjugación por el operador de
$f$, pues $(x,f)=0$. De este modo
$$A(s+f)=A(s)e^{2\pi i(3h,f)}.$$
Los tres valores de $\arg(A(s))/(2\pi)$ en las
bases del diagnóstico son $(5/24,1/8,1/12)$.
Son valores en una **convención de vértices** y
para representantes distintos; no son las tres
fases físicas de las sillas. El script comprueba
la identidad en la intersección, la ciclicidad de
la traza al cambiar $x$ por $-x$ y que $3h$ es
dual a $I_0$.

En la transformada de Poisson del sector fijo,
la suma tiene el carácter anterior y corrimiento
$s_+$ en el vector gaussiano. La fase de cada
modo dual $m$ es $e^{2\pi i(m-3h,s_+)}$ con la
convención de Fourier usual. El término de momento
físico cero corresponde a $m=3h$ y **no se pierde**
por cancelación en esta suma. El factor oscilatorio
del canal de corrimiento es independiente de $f$:
para un oscilador de número $N$, un vértice normal
ordenado tiene traza
$(1-z)^{-1}\exp(\alpha\beta z/(1-z))$ con
$z=\pm q^n$ y contracción $\alpha\beta$ real;
es positivo para $\tau$ imaginario. Queda el
factor de marco del vértice al permutar los ciclos,
y la comparación del operador $V_x$ con las bases
localizadas del canal reflejado. Como referencia
metodológica en redes holomorfas:
[Ampagouni, funciones de un punto con reflexión](https://doi.org/10.3842/SIGMA.2026.048).

## Independencia frente a cambios de sección

Comprobé también que todas las formas antisimétricas
**integrales** invariantes por el giro restringen a
múltiplos de tres sobre el par primitivo. El máximo
común divisor se obtiene saturando el núcleo de
$\theta H\theta^t-H$, no buscando ejemplos.
Si se cambia así la sección de bobinados, el
factor de $B$ de la silla cambia por $(-1)^{jQ}$.
Esto no cambia ningún término de la clase par, y
absorbe un solo signo en las clases impares. No
demuestra la constancia de otros cociclos dentro de
la etiqueta ni determina ese signo físico.

[Diagnóstico](check-mixed-six-rootless-cover.py) ·
[Cociclos](../../src/strings4d/mixed_six_phase.py) ·
[Pruebas](../../tests/test_mixed_six_phase.py).

## El intercambio modular fija un signo de marco

**Deducción de la CFT libre**, comparada directamente con
sumas de modos. Escribo $\ell=x_L^2$ para el peso oscilatorio
izquierdo de una inserción y trato el factor derecho con la
variable conjugada. En el canal temporal reflejado, el
oscilador de frecuencia $n$ añade
$\exp(\ell q^n/[n(1+q^n)])$ a la traza sin vértice.
Sobre el soporte $p=s+f$, el momento móvil es $x/2$ y
aporta $q^{\ell/8}$. Su producto es exactamente
$$
q^{\ell/8}\exp\!\left(\ell\sum_{n\ge1}
\frac{q^n}{n(1+q^n)}\right)
=\left[\frac{\eta(2\tau)^2}{\eta(\tau)}\right]^\ell.
$$
En el canal espacial reflejado los modos son
$r\in\mathbb Z_{\ge0}+1/2$. La traza con el vértice
normal ordenado en estos modos añade
$\exp(-\ell\sum_r q^r/[r(1-q^r)])$, que es
$[\eta(\tau/2)^2/\eta(\tau)]^\ell$.
Al intercambiar ciclos, el primer cociente se convierte
en el segundo, multiplicado por $(-i\tau)^{1/2}/2$.
El factor $2^{-\ell}$ es precisamente la conversión
de orden normal del vértice reflejado: la diferencia
entre las contracciones regularizadas entera y
semientera en el punto coincidente es $\log4$.

Por tanto, al retirar el factor modular del marco de
un vértice primario, queda
$\exp[-i\pi(h_x-\bar h_x)/2]$, con
$(h_x,\bar h_x)=(x_L^2,x_R^2)/2$.
Los tres representantes tienen $h_x-\bar h_x=2\bmod4$,
así que el signo es **menos** en todos los casos,
también con la orientación conjugada. Los exponentes
del factor de modos cero corregido por ese marco son
$(17/24,5/8,7/12)$. La multiplicidad modular de la
fibra es $2^6/\sqrt4=32$: doce bosones cambian de
borde y el fijo de Poisson tiene determinante cuatro.
Estos números son para la traza con inserción y sus
vértices, no para el correlador de tres patas.

## No hay anomalía cíclica adicional del par

Sea $d$ el carácter de cubierta de $s$ y $T=g^3$,
incluido el carácter de $3h$. En la cubierta conmutan
en el álgebra no torcida, pues $s(1-T)\in\Gamma_0$.
Ambos tienen orden dos. Un carácter en la parte
móvil de $s$ se elimina al conjugar $dT$ por otro
carácter; queda sólo $s_+=(s+sT)/2$ como corrimiento
fijo adicional. Para todo $y\in I_0^*$,
$$
(y+3h+s_+)^2-(y+3h)^2
=2(y,s_+)+(3h+s_+)^2-(3h)^2\in\mathbb Z.
$$
La primera parte es entera porque $2s_+\in I_0$;
la segunda se comprueba por aritmética exacta.
Los osciladores de $dT$ y de $T$ no cambian.
Por tanto **el doble del espín cambia por un entero**.
Para $d$ solo también es entero en todo el soporte,
pues $2s\in\Gamma_0$ y $s^2\in2\mathbb Z$.

En el lenguaje usual de anomalías de simetrías
bosónicas, $H^3(C_2^2,U(1))=H^4(B C_2^2,\mathbb Z)$
tiene tres generadores $a^2,ab,b^2$ y se distingue
por las restricciones a las dos rectas y a su
diagonal. Los tipos cíclicos recién comparados dicen
que la anomalía de la parte de Narain en este par
se obtiene de la de $T$ solo, sin componente mixta.
Este enunciado no presupone que la parte de Narain
por sí sola sea un orbifold sin anomalía. Los
fermiones derechos no sienten $d$. No se deduce de
esto la consistencia de todos los sectores del grupo
de cubierta ni una elección de torsión discreta
del par [por separado](MIXED-SIX-ROOTLESS-JOINT-LIFT.md).

**Paso pendiente.** Convertir la traza normalizada
en un elemento de matriz en una etiqueta geométrica
y en la línea de Cartan que conserva momento. La
traza prueba qué factor debe obtenerse al cerrar el
operador de transporte con $V_x$; falta abrirlo y
compararlo con la silla de la esfera.
