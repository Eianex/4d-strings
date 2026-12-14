# Una cubierta de 48 hojas en el modelo donde las patas son sin masa

**Estado:** retículos, clases y estabilizadores comprobados con
aritmética exacta. La cubierta existe en el propio punto de Leech
y en la trayectoria de radio que conserva la masa nula.
No se han calculado todavía los caracteres en los módulos torcidos
ni el acoplamiento allí.

## La extensión por traslaciones también funciona sin realzar el gauge

La [cubierta de cuatro hojas](MIXED-SIX-COVER.md) correspondía a
la polarización de corrientes. Aquí volví al complemento racional
del par nulo original $L_+\oplus L_-$ de
[la cúspide sin raíces](MIXED-SIX-CUSP.md).
La proyección ortogonal del cociente de gauge a ese complemento
da una sección racional $Q_0$ enteramente izquierda **en Leech**:
sus seis coordenadas derechas se anulan. Como el cambio de radio
sólo escala los dos espacios nulos, respeta también esta sección.
No se afirma que $Q_0$ sea un retículo de corrientes de la base.

Enrollamientos en el núcleo $W_0$ de la línea de Wilson, más
momentos del dual $W_0^*$, dan una cubierta cuya red par unimodular
sí es la suma compacta más $E_8\oplus E_8$. Es el mismo
procedimiento de [extensión por caracteres](MIXED-SIX-COVER.md):
la intersección con el Narain de base tiene índice 48 en ambos
retículos, y el cociente libre por los caracteres de
$D=W/W_0$ vuelve a obtener sus sectores de momento.
La forma normal de Smith da

$$
 D\simeq (\mathbb Z/2)^3\times\mathbb Z/6
 \simeq (\mathbb Z/2)^4\times\mathbb Z/3 .
$$

En la cubierta $g$ preserva cada factor. El factor compacto
y el de gauge tienen por separado paridad de levantamiento
par: ninguno duplica su orden. La distinción entre rotación,
corrimiento y fases de enrollamiento es la de
[los orbifolds de Narain](https://arxiv.org/abs/1703.05323);
las posibles fases de corrimientos de momento y enrollamiento
no se agotan con la torsión discreta ordinaria, como explica
[Sharpe](https://arxiv.org/abs/hep-th/0302152).

## Las dos simplificaciones no se pueden hacer a la vez

Apliqué el mismo problema integral de sección que en la
otra cubierta: quitar el salto entero del campo B bajo
el giro y, en la misma base, quitar la componente dual
de todos los corrimientos de cubierta. Cada simplificación
es posible por separado, pero la **clase conjunta tiene orden
dos** en el cociente de columnas del sistema entero.
Para $g,g^2,g^3$ las clases tienen órdenes $(2,1,2)$.

Sí construí una sección con rotación compacta estrictamente
geométrica, sin salto de B, en la que todos los corrimientos
duales restantes son semienteros. En consecuencia, sus
caracteres sobre enrollamientos ordinarios son sólo signos.
No se puede atravesar la base de Leech copiando el promedio
de la cubierta de cuatro hojas, donde no hacían falta esos
signos. El resultado de orden dos se refiere a esta cubierta
y a cambios enteros de sección que preservan su polarización;
no es una obstrucción en todos los marcos de dualidad.

## Cuántos estados de una misma órbita hay que sumar

El giro actúa en $D$. Una traslación de cubierta conjuga un
sector puro $g^k$ a otro con una traslación acompañante
si no pertenece a $D^{g^k}$. No hay en general una acción
abeliana de todas las traslaciones dentro de un mismo sector.

| Orden del giro | Traslaciones que conmutan | Estabilizador de un componente | Componentes del giro puro en la cubierta |
|---|---:|---:|---:|
| 6 | 12 | 1 | 12 |
| 3 | 12 | 4 | 3 |
| 2 | 48 | 3 | 16 |

El estabilizador es la imagen de $W^{g^k}$ en $D$:
sus traslaciones son paralelas a un toro fijo salvo un
período de la cubierta. En cada fila el cociente entre
centralizador y estabilizador iguala el número de
componentes. Por tanto **todos** los componentes del
giro puro sobre la cubierta son una sola órbita por fila.
Se proyectan al componente del origen en la base.
Esto no identifica aún sus vectores y fases de gauge.

Las traslaciones estabilizadoras de orden tres (última
fila, giro de orden dos) no tienen carácter dual: un
homomorfismo del grupo de orden tres a signos es trivial.
En la fila de giro de orden tres aparecen semienteros
en la sección obtenida, pese a que para $g^2$ solo
sí existe otra sección que los elimina. El paso
pendiente es calcular los caracteres de los estabilizadores
sobre el vacío y los momentos sin masa. Eso decidirá si
el monomio libre del origen se puede transportar a un
correlador proyectado de Leech.

[Algoritmo](../../src/strings4d/mixed_six_cover.py) ·
[controles](../../tests/test_mixed_six_cover.py) ·
[comprobación en Leech](check-mixed-six-rootless-cover.py):

    PYTHONPATH=src local/.venv/bin/python agents/dot/check-mixed-six-rootless-cover.py
