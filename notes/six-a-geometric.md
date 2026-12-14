# Orbifold geométrico 6A, modularidad y helicidades

Estado: `formal` para el nivel y la selección discreta, `numerical` para las
trazas y `heuristic` para las conclusiones de física bajo el modelo especificado.
Convenciones de [CONVENTIONS.md](../docs/CONVENTIONS.md). En el cálculo del
bosón compacto se fija $\alpha'=1$.

## Comparación con la rama de Opus 5.5 High

**`formal` en la rama citada.** Si un ciclo de longitud $d$ se describe en su
cuerda cubierta, su energía de cilindro por quiralidad es $-1/(24d)$.
La forma $1^2 2^2 3^2 6^2$ en 24 hebras da una energía total $-1/6$ y dos
modos al primer nivel. La rama verifica aritméticamente la regla de los
divisores y que esta forma cumple la equivalencia de nivel en la hipótesis
holomorfa. La interpretación de esas dos excitaciones como vector externo
queda condicionada a la elección de las direcciones no compactas.
[Nota de Opus en 80dff2e](https://github.com/Eianex/4d-strings/blob/80dff2e/notes/permutation-twist-mechanism.md).

**`heuristic` (modelo).** Se elige el cierre simétrico bosónico
$\mathbb R^{1,3}\times T^{22}/\langle g\rangle$ con $B=0$. En gauge de cono de
luz las dos hebras de longitud uno son externas. Cada bloque de $d$
coordenadas compactas es un producto de $d$ círculos del mismo radio, y $g$
actúa por un ciclo. Los tamaños de los bloques son $(2,2,3,3,6,6)$.
El orbifold cartesiano sin esta elección tendría ocho direcciones
transversales fijas, una por ciclo incluyendo las dos externas. En esta
compactificación quedan seis direcciones fijas compactas y dos no compactas.
La separación de coordenadas es una entrada geométrica del modelo.
La suma de tamaños y el número de ciclos aparecen en `fixed_dimensions`.

## Trazas del toro

**`literature`.** Un par de permutaciones conmutantes $g^a,g^b$ define toros de
recubrimiento. Hay un toro por órbita común y su contribución es la
partición completa del bosón semilla, incluidos el momento y el enrollamiento
internos. [Bantay, arXiv:hep-th/9910079](https://arxiv.org/abs/hep-th/9910079)
y [arXiv:hep-th/9808023](https://arxiv.org/abs/hep-th/9808023).

**`heuristic` (deducción exacta bajo la fórmula de recubrimiento).** Para un
ciclo de longitud $d$, su estabilizador es
$$\Gamma_{d;a,b}=\{(m,n)\in\mathbb Z^2:am+bn\equiv0\pmod d\}.$$
Hay $u=\gcd(d,a,b)$ órbitas iguales. Una base es $(p,0),(r,s)$ con
$p=d/\gcd(d,a)$, $s=\gcd(d,a)/u$ y $r$ la solución única módulo $p$
de $ar+bs\equiv0\pmod d$. Cada toro tiene módulo $(r+s\tau)/p$.
Al transformar simultáneamente holonomías y base, se conserva la red:
$$
\begin{aligned}
S:&\quad(\tau,a,b)\mapsto(-1/\tau,b,-a),\qquad(m,n)\mapsto(-n,m),\\
T:&\quad(\tau,a,b)\mapsto(\tau+1,a,a+b),\qquad(m,n)\mapsto(m+n,n).
\end{aligned}
$$
En la primera línea la red de períodos adquiere la escala compleja común
$\tau$. El bosón no quiral semilla tiene partición invariante al cambiar la
base del toro. La contribución transversal externa por unidad de volumen,
$1/(\operatorname{Im}\tau\,|\eta(\tau)|^4)$, también es invariante.
Por tanto las 36 trazas se permutan sin fases y su media por $1/6$
es modularmente invariante. La construcción usa el levantamiento geométrico.

**`numerical`.** El test de redes verifica ambas inclusiones por generadores
enteros en las 36 holonomías para $d=2,3,6$. El test del bosón compacto
comprueba las dos transformaciones en las 36 trazas para dos radios, a
63 cifras de trabajo, con error relativo inferior a $10^{-49}$. El cálculo
incluye las sumas gaussianas de momento y enrollamiento, el producto de
Dedekind y la contribución externa. Los cortes de cada producto se fijan
por la caída exponencial por debajo de $10^{-58}$.
[Verificador](../tests/test_six_a_geometric.py).

## Estados de masa cero en el sector primitivo

**`heuristic` (cuantización del modelo geométrico).** Un ciclo compacto
tiene un único estado de vacío a momento y enrollamiento nulos. En el
recubrimiento de los círculos, el cociente
$\mathbb Z^d/(1-g)\mathbb Z^d\simeq\mathbb Z$ solo distingue la suma de los
enteros de borde, que es el enrollamiento total. La parte de momento cero
es una función constante en el círculo diagonal. El producto de los seis
ciclos conserva un único vacío con esas cargas.
[Cuerda larga en DMVV, arXiv:hep-th/9608096, §2](https://arxiv.org/abs/hep-th/9608096).

**`formal` (aritmética del espectro dado).** Por el corrimiento de un ciclo,
$h_{\mathrm{int}}=\sum_d(d-d^{-1})/24=5/6$ a izquierda y a derecha.
Cada lado debe subir $1/6$ para obtener peso uno. Un modo externo aporta
al menos uno, así que queda excluido. Solo los dos ciclos de longitud seis
tienen un modo de energía $1/6$. La traslación de una hebra en el
recubrimiento da fases inversas $\zeta$ y $\zeta^{-1}$ al primer creador de
izquierda y derecha. El vacío geométrico a cargas nulas tiene fase uno.
La proyección usa el generador común $g$, así que sobreviven los cuatro
pares incluidos los de ciclos diferentes. La evaluación está en
`compact_weight`, `massless_external_vacuum` y `lowest_closed_projection`.

**`heuristic` (identificación de helicidad).** Los cuatro pares internos
tienen helicidad externa **cero**. Sus osciladores pertenecen a los círculos
compactos y la rotación transversal actúa solo en las dos coordenadas
externas. Los modos positivos de Virasoro sobre estos estados internos los
bajarían por debajo de $5/6$, de modo que sirven como primarios internos
de peso $(1,1)$ multiplicados por una onda plana externa nula. El gravitón
usual con helicidades $\pm2$ está en el sector no torcido, con un oscilador
externo a cada lado. El sector inverso $g^{-1}$ contiene el conteo conjugado.
Los radios especiales pueden aportar más estados con cargas internas. El
argumento de helicidad se conserva porque sumar un modo externo excede el
peso uno.

## Relación con el residuo cúbico

**`formal` (selección por holonomía).** Tres sectores primitivos tienen
cargas impares $1$ o $5$ módulo seis y su suma jamás es cero, aun si se
mezclan orientaciones. Los vértices de masa cero de estos tres sectores
no tienen un correlador de esfera entre sí en esta geometría. Lo comprueba
`three_primitive_holonomies`. Un triple como $(g,g,g^4)$ satisface la prueba de
holonomía y merece un cálculo de sus acoplamientos.

**`heuristic` (alcance).** Esta alternativa bosónica verifica el mecanismo
de las energías recíprocas para la forma 6A y conserva taquiones. La
construcción con cuatro coordenadas externas requiere 22 bosones compactos.
El residuo NS–NS/RR/RR se verificó en la teoría tipo IIB de cúbicas, que
aporta un criterio físico diferente y cuyas fases RR requieren fermiones.
[Amplitud](rr-cubic-amplitude.md).
