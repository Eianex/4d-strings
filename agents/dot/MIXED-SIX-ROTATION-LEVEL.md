# La rotación adicional pasa la prueba de nivel incluso al combinarse con el giro

**Resultado.** La [rotación que conserva los seis pares sin masa](MIXED-SIX-GLUED-ROTATION.md)
no sólo conmuta con el giro desplazado en el toro padre:
sus productos con él pasan la prueba cíclica de niveles
en las ocho clases quirales. Al combinar dos elementos de
orden tres aparece además un presupuesto distinto: el
vacío izquierdo ocupa la unidad entera, sin dejar
$1/3$ para momento ni oscilador. Hay candidatos nuevos
antes de proyectar, no una derivación de un espectro final.

**Estado.** Aritmética exacta de fases y períodos, más la
interpretación de la red torcida por transformación S.
Se prueba la condición cíclica y se identifica qué detecta
de la anomalía de grupo ordinaria. No se han calculado
todas las trazas con dos inserciones independientes ni
se ha construido un nuevo cociente.

## 1. La condición que no bastaba comprobar en el toro original

Llamo $g$ al giro desplazado de orden seis, y $t$ a la
rotación adicional de orden tres. La parte derecha de
$t$ es trivial y la de $g$ tiene orden seis, de modo
que sus acciones son independientes. Considero cada
$A=g^a t^b$ no trivial y su orden $N$. El período de
interés es $T^N$: al dar $N$ pasos de Dehn en el toro
torcido espacialmente por $A$, las condiciones de
contorno regresan a su valor inicial. Los estados de
ese sector deben adquirir fase uno. Para el marco de
orbifolds asimétricos véase
[Narain, Sarmadi y Vafa, DOI 10.1016/0550-3213(87)90228-8](https://doi.org/10.1016/0550-3213(87)90228-8).

En una base integral de la red fija $L_A$, la fase
del levantamiento de $A$ sobre un vértice fija un
carácter. Llamo $\eta$ a sus valores en vueltas sobre
la base. Para calcularlo se componen las fases de
$g$ y $t$ **mientras se transforma el momento en cada
paso**. Si $Q$ es la matriz de productos de la base
dual de $L_A$, la transformación S de la suma de
momentos lleva al coset $n+\eta$ en esa base, con
$n$ entero. El signo opuesto de $\eta$ da el mismo
conjunto de normas por inversión del momento.
El exponente de período izquierdo y de momento, módulo
uno, es
$$
N\left(\rho_L+\tfrac12(n+\eta)Q(n+\eta)^{\mathsf T}\right),
$$
con $\rho_L$ el peso de vacío de los bosones izquierdos.
Se ha omitido el intercepto izquierdo $-1$ porque $N$
es entero. El signo en $Q$ ya incluye la parte derecha
del **momento**. Las contribuciones de **osciladores**
tienen pasos en múltiplos de $1/N$.

Para la parte derecha se mantienen las clases vectorial
y espinorial de $D_4$ de
[la prueba anterior del giro](MIXED-SIX-MODULAR.md).
El giro fermiónico es
$\nu=a(0,1,2,-3)/6$. Como $N\nu$ es una raíz o suma de
raíces de $D_4$, su producto con cualquier peso
permitido es entero. Los pesos iniciales satisfacen
$q^2/2=1/2\bmod 1$, lo que cancela el intercepto total
derecho. Queda comprobar
$N(\rho_R+\nu^2/2)\in\mathbb Z$; también se comprueba
exactamente para todos los productos. Así la prueba
no depende de escoger un peso de Ramond particular.

Para el polinomio en $n$, basta evaluar el término
constante, la primera diferencia en cada coordenada
y las segundas diferencias, que son los elementos de
$NQ$. Si todos son enteros, se puede escribir el
polinomio como suma con coeficientes enteros de
$1,n_i,n_i(n_i-1)/2,n_in_j$. Esto comprueba todo el
coset afín, no sólo el momento de norma menor.

## 2. Ciento treinta y seis pruebas exactas y un presupuesto nuevo

Se han verificado los 17 elementos no triviales para
cada uno de los ocho pares de rotación y desplazamiento,
136 casos en total. En todos se anulan los residuos
del período cíclico. Estos son algunos de los
resultados, agrupando productos con el mismo peso:

| Giro | Peso izquierdo $\rho_L$ | Presupuesto $1-\rho_L$ |
|---|---:|---:|
| $t$, $t^2$, $g^2$, $g^4$ | $2/3$ | $1/3$ |
| $g$, $g^5$ y sus productos con $t$ o $t^2$ | $5/6$ | $1/6$ |
| $g^3$ | $1/2$ | $1/2$ |
| $g^3t$, $g^3t^2$ | $5/6$ | $1/6$ |
| $g^2t$, $g^2t^2$, $g^4t$, $g^4t^2$ | $1$ | $0$ |

En los cuatro productos de la última fila se mueven
dieciocho bosones izquierdos en nueve pares complejos
de orden tres. Cada par aporta $1/9$ al peso de
vacío: $9/9=1$. El carácter fijo es trivial y por
tanto el coset sí permite el momento cero. El estado
sin masa en Ramond sólo puede usar ese momento y no
añadir osciladores de la izquierda: el lado derecho
ya satura la condición de masa en su vacío, de modo
que $p_R=0$ y el presupuesto izquierdo impone
también $p_L=0$. El determinante de la red fija es
$3^5$ y el de $1-A$ en el espacio móvil es $3^{11}$
(once pares complejos, contando ambos lados). El
[prefactor de Poisson del sector torcido](MIXED-SIX-MODULAR.md)
es por tanto $\sqrt{3^{11}/3^5}=27$. Es la multiplicidad
interna por momento **antes** de la proyección y de
contar polarizaciones a la derecha. La proyección
conjunta podría eliminar candidatos. No se afirma
que haya 27 partículas nuevas en el espectro físico.

## 3. Qué dice esto de una anomalía mixta

En la descripción ordinaria por cohomología de grupo,
una anomalía de una acción de grupo finito se
representa por una clase de $H^3(H,U(1))$. Para el
vínculo entre pesos torcidos, período y restricción
cíclica véase [Johnson-Freyd, arXiv:1707.08388](https://arxiv.org/abs/1707.08388).
Aquí $H=C_6\times C_3$. Para este grupo la prueba cíclica
sí detecta la parte mixta **de esa clase**, no sólo
las anomalías de los dos generadores por separado.

En efecto, $H^3(H,U(1))\simeq H^4(BH,\mathbb Z)$
y el producto de los dos espacios clasificantes da
tres componentes, generadas por $u^2,uv,v^2$ con
órdenes $6,3,3$. Aquí $u,v$ son las clases de grado
dos asociadas a los caracteres generadores. No hay
contribución de Tor al grado cuatro, porque los
grados positivos de los dos grupos cíclicos son pares.
Las restricciones a $g$ y a $t$ detectan los coeficientes
de $u^2$ y $v^2$. En el subgrupo de orden tres
generado por $g^2t$, ambos caracteres se restringen
al mismo carácter primitivo, por lo que su período
detecta el coeficiente de $uv$ una vez anulados los
otros dos. Los tres períodos salen triviales, así que
no queda una obstrucción en esa clase ordinaria bajo
esta interpretación. Esta observación no sustituye
la reconstrucción de las trazas cruzadas ni el control
de las fases fermiónicas de una proyección conjunta.

La rotación parece una simetría adicional compatible
con los períodos de la cuerda. No convierte el patrón
original de presupuestos en una regla de *todos* los
nuevos sectores. El siguiente paso es calcular la
acción en las fibras torcidas del cociente original,
y separar lo que protege el Yukawa de lo que sólo
autoriza considerar un cociente mayor.

**Reproducción:** véase
[test_mixed_six_rotation_level.py](../../tests/test_mixed_six_rotation_level.py).
Los residuos se comprueban con aritmética racional.
