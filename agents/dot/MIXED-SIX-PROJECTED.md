# Un correlador interno 6–3–2 no nulo en la trayectoria de radio grande

**Estado:** fases y pesos comprobados con aritmética exacta en el
coset de referencia; argumento de CFT libre para el coeficiente
interno después de los dos promedios. El cálculo es en la
polarización de corrientes a radio suficientemente grande.
No es un Yukawa de tres estados sin masa en Leech, ni una
demostración de que emerjan cuatro dimensiones.

## La fase absoluta en el origen de la cubierta

Uso el origen donde la clase de Wilson de las tres patas es
cero, el coset $h=(0,1,0,0,0,0)/6$ en la base fija
empleada antes, y la pata NS en $g^3$. Después de conjugar
las corrientes a Cartan, el generador es una rotación
compacta, con corrimiento de gauge $V=(V_1,V_2)$ y
giro derecho $v=(0,1,2,-3)/6$. Sobre el origen no
hay traslación espacial acompañante ni fase de permutación
para $g$; el giro compacto es simétrico y su vacío
bosónico tiene fase uno, con la normalización geométrica.
Las dos asignaciones de cargas R que conservan H dan
la misma pareja con $v$.

La fase de una pata con momento de gauge desplazado $q_k$
y carga fermiónica derecha desplazada $H_k$ es la fase
heterótica usual en un punto fijo puro, con exponente

$$
 q_k\cdot V - H_k\cdot v - \frac{k}{2}(V^2-v^2)
 \pmod {1}.
$$

El último término es la fase del vacío, no una
convención que pueda omitirse independientemente
en cada pata. Véase [la exposición de la construcción heterótica en arXiv:0812.3560](https://arxiv.org/abs/0812.3560)
para la fórmula de proyección con cargas desplazadas.
Aquí $V^2=49/18$, $v^2=7/18$ y $6(V^2-v^2)=14$,
como exige la condición cíclica de nivel. La fase
mixta con las traslaciones de cubierta pertenece a
su promedio, no a la evaluación del giro puro en
este representante.

Para los seis momentos de orden tres de referencia,
sólo un término de Cartan empareja en ambos $E_8$
las cargas de las tres patas en el origen. En el
primero es $(q,-q,0)$; en el segundo es la única
terna que [conserva momento](MIXED-SIX-E8-CARTAN.md).
Los exponentes (en vueltas) de ese término son:

| Pata | $q_k\cdot V$ | $H_k\cdot v$ | Fase del vacío a restar | Exponente final |
|---|---:|---:|---:|---:|
| $g$ | 1/18 | 8/9 | 1/6 | 0 |
| $g^2$ | 1/9 | 5/18 | 1/3 | 1/2 |
| $g^3$ | 5/6 | 5/6 | 1/2 | 1/2 |

El otro vacío de orden dos tiene exponente $5/6$ y
no conserva momento. La traza exacta de estos dos
vacíos, $-1+\zeta_6^5=\zeta_6^4$, concuerda con la
[extracción numérica en el punto de Leech](MIXED-SIX-WARD.md).
No se asigna la fase de otros cosets por analogía.

## Por qué ninguna de las dos proyecciones lo anula

Empiezo con una de las dos ramas de momento de $g^2$,
no con su promedio. En el origen el producto de
gauge es un monomio libre no nulo. La rama original
de $g^2$ tiene un solapamiento de módulo $1/\sqrt2$
con su término de Cartan; el otro peso de Cartan
del segundo $E_8$ no contribuye a este correlador
fundamental. La parte compacta de este término es
[no nula](MIXED-SIX-COMPACT.md) para radio
suficientemente grande, y el promedio de cubierta
[retiene el término](MIXED-SIX-DECK.md). El factor RNS
con una pata −1 y dos −1/2 conserva las cargas H;
su correlador libre no introduce un cero.

La pata $g$ tiene fase +1. El vacío $g^3$ que entra
tiene fase −1, así que le añado el oscilador
izquierdo de frecuencia $1/2$ en una polarización
con $g=-1$. La fase del estado excitado es +1.
Se puede escoger la polarización **dentro del
$E_8$ separado**: la proyección negativa del
momento original $p_2$ a ese $E_8$ tiene norma al
cuadrado $1/3$. Así el oscilador no depende de la
componente compacta que adquiere masa al deformar
el modelo.

Ahora sí promedio las dos ramas de $g^2$. En la
[identidad de Ward](MIXED-SIX-WARD.md) el bloque
fundamental cambia de signo entre ramas porque el
vacío $g^3$ tiene fase −1. También cambia de signo
la contracción con el oscilador. Los dos términos
excitados tienen el mismo signo, y el promedio
normalizado multiplica el bloque original (de
una rama) por $2/\sqrt3$ en módulo. Así se
obtiene un coeficiente interno **no nulo tras
proyectar** en la trayectoria de corrientes
y a radio suficientemente grande.

## Límite del resultado

No hay una cota que transporte este valor al
punto original de Leech. En la trayectoria
aquí usada la pata $g^2$ adquiere momento
compacto y masa de espacio-tiempo, aunque
su diferencia de pesos izquierda–derecha
sigue emparejada. Tampoco se ha completado
una comprobación BRST de polarizaciones
espacio-temporales masivas. Lo que se afirma
es el coeficiente interno de los vértices
proyectados, no un Yukawa físico entre tres
estados sin masa.

Siguiente: describir la familia de
entrelazadores al deshacer el realce de
corrientes y acotar o evaluar el coeficiente
en Leech. Analiticidad por sí sola puede
descartar que sea idénticamente cero en
la familia, no un cero en un punto especial.

[Fase](../../src/strings4d/mixed_six_projected.py) ·
[controles](../../tests/test_mixed_six_projected.py) ·
[verificación del modelo](check-mixed-six-wilson.py).
