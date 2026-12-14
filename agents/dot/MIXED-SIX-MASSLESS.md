# No queda una pata de orden tres sin masa con este gauge realzado

**Estado:** censo exacto por norma, más las condiciones de masa
de los vértices heteróticos. Resultado para los ocho
corrimientos quirales del modelo inclinado, en la polarización
con $D_4^2\oplus E_8$ puramente izquierdo. No se aplica al
punto Leech sin raíces ni al coset trivial.

En el [acoplamiento interno proyectado](MIXED-SIX-PROJECTED.md)
la pata de orden tres adquiere masa. Busqué si se podía
reemplazar por **otra** que fuera sin masa, o ajustar el radio
sin romper la separación de gauge. La obstrucción resulta ser
del sector entero, no sólo de los estados que transportamos.

## Presupuesto de norma en el sector $g^2$

El giro compacto en $g^2$ tiene fracciones $(1/3,2/3,0)$.
Su vacío bosónico izquierdo aporta $2/9$ al peso.
La [enumeración derecha](MIXED-SIX-CHIRAL-FILTER.md)
ya satura el peso permitido para un estado sin masa,
tanto en NS como en R, así que exige momento compacto
derecho $p_R=0$. En el lado izquierdo, para el corrimiento
de Cartan $2V$, la ecuación es

$$
 q^2 + p_{L,c}^2 + 2N_L = 14/9 ,
$$

con $q$ el momento puramente gauge y $N_L$ los
osciladores adicionales. Se usa la normalización de
raíces cuadradas dos; para las condiciones de masa
heteróticas véase [Ramos-Sánchez, arXiv:0812.3560](https://arxiv.org/abs/0812.3560).
Al buscar $q$ no impuse enrollamiento cero de entrada:
la proyección de $I_2^*$ al gauge está en $K^*$ para
$K=D_4^2\oplus E_8$, y se recorren sus **cuatro**
clases módulo $E=E_8^2$. Son las cuatro clases
del [carácter de Wilson](MIXED-SIX-MODULES.md).

Usé una enumeración exacta de las dos bolas desplazadas
de rango ocho, hasta norma $14/9$, y sumé sus normas
exactas. Para cada uno de los ocho corrimientos quirales:

| Clase de $q-2V$ en $K^*/E$ | Con $q^2<14/9$ | Con $q^2=14/9$ |
|---|---:|---:|
| Trivial | 0 | 27 |
| Cada una de las otras tres | 0 | 18 |

Esto incluye todas las posibilidades de gauge, incluso
si las tres clases no triviales necesitan enrollamiento.
No hay norma inferior que deje hueco para excitaciones
izquierdas ni para un momento compacto izquierdo.

## Los 81 candidatos por coset tampoco se quedan sin masa

En el borde de la bola se necesita $p_{L,c}=p_R=0$.
En ese caso todo el componente compacto se anula y
por tanto sólo quedan candidatos de clase trivial.
Pero $q-2V$ tiene que emparejar integralmente con
**todo** el fijo integral $I_2$; su proyección de gauge
es $K^*$, no sólo $E$. En otras palabras, la prueba
correcta en momento compacto cero es $q-2V\in K$.
Equivalentemente, como ya está en $E$, se puede
emparejar con los representantes Wilson de $K^*/E$
y pedir que todos los exponentes sean enteros.

Ninguno de los 27 pesos pasa esa prueba en ninguno
de los ocho cosets. El descarte ocurre **antes** de
la proyección temporal por el giro. Cambiar sólo el
radio, o la forma compacta compatible con esa misma
sección de gauge pura, no elimina la condición: ya
se forzó que ambos momentos compactos sean cero.
En particular, no se puede sustituir la pata masiva
en ese cálculo por otra sin masa dentro de esa
polarización. No es una afirmación acerca de otras
secciones de gauge ni de los estados en Leech.

Próximo paso: buscar el acoplamiento en la trayectoria
que conserva sin masa las patas originales, sin
suponer separación entera del gauge. Hará falta
un correlador dependiente de los módulos o un
control directo del coeficiente en Leech.

[Enumeración exacta](../../src/strings4d/mixed_six_e8_cartan.py) ·
[control](../../tests/test_mixed_six_massless.py) ·
[comprobación en los ocho cosets](check-mixed-six-wilson.py).
