# Un solo radio grande mientras las tres patas marcadas siguen sin masa

**14 de diciembre de 2026 UTC. Estado:** cálculo exacto de red y
argumento finito en la familia de Narain que conserva el giro afín
y el Cartan elíptico indicado. En esta familia hay dos parámetros
continuos compatibles con las tres patas marcadas, pero sólo
puede abrirse **un** radio independiente de momento gravitatorio.
Hay un ejemplo explícito que lo abre. No es una selección de cuatro
dimensiones ni un resultado sobre la estabilización del vacío.

## 1. Qué se mantiene fijo

Trabajamos en el Cartan elíptico A24, con el giro de orden seis
construido con 2 y 3. Conservamos su acción lineal y su levantamiento
afín sobre la misma red \(\Gamma\), y seguimos las mismas tres
patas \(P,Q,A\) de grados internos \(1/6,1/3,1/2\), sin identificar
patas distintas por cruces de niveles. Los giros de cada plano
y las energías de oscilador no cambian. Para esas patas el
peso derecho llega inicialmente a la capa sin masa; añadir
momento derecho positivo sólo puede subirlo. Por ello seguir
sin masa equivale a que los momentos marcados sigan
ortogonales al plano derecho, de signo negativo en la forma
de Narain \(H\). El punto de partida geométrico es la
[descripción de Narain mediante planos definidos](https://arxiv.org/abs/hep-th/9401139).

En el espacio real de la red, descomponemos el giro según sus
polinomios irreducibles. La parte fija es puramente izquierda.
El plano de orden primitivo seis es puramente derecho.
Sólo pueden moverse las dos partes de signo mixto:

| Parte del giro | Firma izquierda, derecha | Parámetros antes de imponer las masas |
| --- | --- | ---: |
| Reflexión, \(g=-1\) | \((2,2)\) real | 4 |
| Orden tres | \((1,1)\) compleja | 2 |

Las firmas de la segunda fila equivalen a \((2,2)\) reales.
El giro induce una estructura compleja en esa parte, por lo
que el plano derecho que lo conserva debe ser una recta compleja.
El cálculo exacto del espacio de mapas entre izquierda y derecha
que conmutan con el giro da dimensión seis, y el mapa que mide
los nuevos momentos derechos de las tres patas tiene rangos
individuales \(0,2,2\), de rango conjunto cuatro.

## 2. La condición finita, no sólo el cálculo tangente

\(P\) tiene momento enteramente en la parte fija y no impone
otra restricción. La parte de \(A\) en orden tres es un vector
izquierdo no nulo; él y su giro generan la recta compleja positiva.
Exigir ortogonalidad a \(A\) fija por completo la recta compleja
negativa. No basta sólo con comprobar una derivada en el origen:
cualquier recta negativa invariante ortogonal a ese vector es
también ortogonal a todo su plano girado.

En el bloque de reflexión, el momento de \(Q\) es \(a_1/6\),
con la base \((a_0,a_1,b_0,b_1)\) de
[los estados intermedios](MIXED-SIX-A24-PHI6-ELLIPTIC-INTERMEDIATES.md).
El plano negativo debe por tanto vivir dentro de
\[
  W=a_1^\perp\cap\text{bloque de reflexión}
    =\langle a_0,b_0,b_1\rangle_{\mathbb R},\qquad
  H|_W=\operatorname{diag}(6,-4,-6).
\]
Cualquier plano negativo de dimensión dos en \(W\) satisface
las tres restricciones. Su ortogonal en \(W\) es una recta
positiva. Estas rectas forman un plano hiperbólico real
de dimensión dos, antes de identificaciones discretas.
Intuitivamente, los dos parámetros permiten cambiar la
intensidad y la dirección de **una** mezcla de una coordenada
izquierda con dos candidatas derechas. No cuentan dos radios
independientes.

## 3. Una cota uniforme en todo el plano

Sea \(E_\rho(p)=\|p_L\|^2+\|p_R\|^2\) la norma euclidiana
determinada por un punto \(\rho\) del plano de parámetros.
En \(W^\perp\) esta norma no cambia. El proyector ortogonal
de Narain sobre \(W\) es racional. Al proyectar una base
entera de \(\Gamma\) sobre \(W^\perp\), la forma cuadrática
euclidiana fija toma valores en \((1/12)\mathbb Z\).
El test obtiene ese denominador al incluir el factor dos
de las entradas cruzadas. Por positividad, una proyección
congelada no nula cuesta al menos \(1/12\) en \(E_\rho\),
en cualquier punto de la familia.

Un modo de momento del gravitón lleva los mismos osciladores
exteriores que el gravitón sin momento y tiene \(H(p,p)=0\).
Su incremento de masa satisface
\[
  \alpha'M^2/4=\|p_R\|^2/2=E_\rho(p)/4.
\]
Por debajo de \(\alpha'M^2/4<1/48\), su carga vive necesariamente
en \(W\). Para dos cargas en esa banda, Cauchy–Schwarz da
\(|H(p,p')|\le\sqrt{E_\rho(p)E_\rho(p')}<1/12\). Como el
emparejamiento de la red es entero, vale cero. En firma
\((1,2)\), dos vectores nulos ortogonales son proporcionales:
descompuestos en un componente positivo y dos negativos,
la ortogonalidad satura Cauchy–Schwarz en el plano negativo.
Toda la banda de cargas gravitatorias suficientemente ligeras
genera por tanto como máximo una recta de momentos en cada
punto, incluso si se cambian las cargas a lo largo de un camino.
La proyección orbifold sólo puede reducir ese conjunto.

La cota se alcanza: \(d=(a_0-b_1)/3\) es un momento nulo
integral, con \(gd=-d\). El boost del
[radio ya construido](MIXED-SIX-A24-PHI6-ELLIPTIC-RADIUS-WARD.md)
lo escala como \(1/R\) y deja quietas las tres patas.
El [control de proyección gravitatoria](MIXED-SIX-A24-PHI6-ELLIPTIC-RADIUS.md)
proporciona una subtorre invariante de múltiplos de la
recta nula. Esto establece **al menos uno y a lo sumo uno**
en esta familia, no que la familia elija \(R\) infinito,
ni que el límite permita abrir una segunda dirección grande.

El resultado complementa la [prueba de rigidez de Opus](https://github.com/Eianex/4d-strings/pull/210):
aquí tratamos una familia **no rígida** y el subespacio que
conserva tres patas concretas. El recuento no abarca cambios
de Cartan, otros moduli de corrientes a puntos de realce,
campos torcidos ni correcciones cuánticas. Tampoco fija los
coeficientes locales del Yukawa con el sector oculto.

Reproducción: pytest tests/test_mixed_six_a24_phi6_elliptic_light_radii.py -q.
