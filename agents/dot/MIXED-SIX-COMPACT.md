# Bloque compacto localizado del canal 6–3–2

**Estado:** períodos comprobados con aritmética exacta en el retículo;
argumento de CFT gaussiana para el bloque geométrico sin osciladores
compactos. No se identifica todavía este bloque con una amplitud física
proyectada del heterótico de Leech.

## Todos los mapas clásicos se ven en una misma cubierta

Tomo las tres patas localizadas en un mismo punto fijo $x_0$, como en
[el cálculo de Wilson](MIXED-SIX-WILSON.md), y lo uso como origen. La
cubierta cíclica de la esfera con ramificación $6,3,2$ es
$y^2=x^3+1$, con coordenada en la esfera $x^3$. El generador de deck
$(x,y)\mapsto(\omega^2 x,-y)$ tiene derivada $\zeta=e^{2\pi i/6}$
en el punto sobre infinito. Al uniformizar con ese punto como origen,
la cubierta es $\mathbb C/\mathbb Z[\zeta]$, tras reescalar
los períodos. Denoto por $W$ el retículo físico de enrollamiento
y por $\theta$ su giro, en convención de filas.

Para una inserción de momento puro no hay monodromía de enrollamiento
en su plano. La parte de silla con las condiciones de giro, antes
del factor gaussiano de la inserción, es armónica y de energía
finita. En la cubierta se extiende por los puntos de ramificación;
un mapa armónico de un toro plano a otro es afín en los
recubridores universales (la parte periódica armónica es constante).
Por equivariancia, su parte lineal $M$ entrelaza la rotación
$\zeta$ con $\theta$. Así sólo tiene imagen en el plano primitivo
de orden seis, y se fija por $w=M(1)$: $M(\zeta)=w\theta$.
Los otros dos planos no aportan sumas independientes de enrollamientos.

Los puntos ramificados de órdenes tres y dos pueden tomarse en
$1/(1-\zeta^2)$ y $1/(1-\zeta^3)$ respectivamente. Generan, por
sus órbitas de deck, todos los puntos de su tipo. Su monodromía
trasladada es $w$ en cada caso, por lo que conservar las etiquetas
de $x_0$ exige que $w$ tenga clase cero en ambos cocientes de
traslación. En el retículo del cusp **todos** los períodos de
$P=W\cap\ker(\theta^2-\theta+1)$ satisfacen esas dos condiciones.
Una base integral es $w_*,w_*\theta$, con
$w_*=(0,0,6,5,-19,-23)$ en la base de
[la comprobación](check-mixed-six-cusp-glue.py).
En un retículo geométrico separado las condiciones no son vacías:
en el control factorizado dejan un subretículo de índice 12.
Así no es correcto sustituir la red pegada por ese control al
sumar las sillas.

## El bloque localizado no se anula a radio grande

En el plano de los tres giros, el bloque gaussiano de tres
campos de torsión tiene un determinante fluctuante no nulo:
no hay modo constante y el laplaciano con monodromías unitarias
es positivo. Se entiende normalizado por las renormalizaciones
locales usuales de campos de torsión. En el plano con giros
$(1/3,2/3,0)$ queda el producto de dos campos conjugados y la
identidad. En el de $(1/2,0,1/2)$ quedan dos campos conjugados
y un vértice de momento puro. Con los giros en 0 e infinito,
y el momento en 1, el propagador impar de la doble cubierta es

$$
 G(z,z')=-\frac{\alpha'}2
 \log\left|\frac{\sqrt z-\sqrt{z'}}{\sqrt z+\sqrt{z'}}\right|^2 .
$$

Restando el propagador plano en el mismo punto da
$G_{\rm reg}(1,1)=\frac{\alpha'}2\log 16$. Para
$\langle X(z)X(z')\rangle\sim-\frac{\alpha'}2\log|z-z'|^2$,
la inserción aporta $e^{ip\cdot x_0}4^{-\alpha'|p|^2/2}$,
no cero. Es el mismo factor para todos los períodos, pues éstos
sólo afectan el plano primitivo. La métrica invariante en
este plano es hexagonal; la acción real de $(a,b)$ es
$s(a^2+ab+b^2)$, donde $s$ es la acción mínima no nula y crece
como el cuadrado del radio a forma fija. El término constante
tiene acción cero y multiplicidad uno para las etiquetas fijadas.

En el **bloque geométrico**, cualquier fase unitaria de sillas,
incluida la debida al campo B, admite una cota por el valor
absoluto. Tras sacar el determinante común, la suma no constante
tiene módulo a lo sumo

$$
\sum_{(a,b)\ne(0,0)} e^{-s(a^2+ab+b^2)}
\le \left(\frac{1+e^{-s/2}}{1-e^{-s/2}}\right)^2-1 .
$$

Usé $a^2+ab+b^2\ge(a^2+b^2)/2$ y $n^2\ge n$ para $n\ge0$.
Para $s\ge4$ la cota es menor que $0.73$: **las sillas con
enrollamiento no pueden cancelar la constante para estas etiquetas**.
Esto no requiere conocer las fases relativas de los instantones
compactos. Sigue sin excluir una cancelación *entre* etiquetas
o en el cambio a los vértices Narain proyectados; en particular,
no identifica sus fases a partir del conteo de estados. Tampoco
prueba el límite a radio finito ni devuelve sin masa a las
patas que la deformación volvió masivas.

Próximo paso: verificar la acción del levantamiento sobre las
tres familias de estados localizados y la identificación con los
módulos Narain antes de aplicar esta cota al coeficiente físico.

Fuentes de la construcción de correladores con torsión:
[Hamidi–Vafa](https://doi.org/10.1016/0550-3213(87)90006-X),
[Dixon–Friedan–Martinec–Shenker](https://doi.org/10.1016/0550-3213(87)90676-6).
[Implementación](../../src/strings4d/mixed_six_compact.py) ·
[Pruebas](../../tests/test_mixed_six_compact.py).
