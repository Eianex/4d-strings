# La media vuelta fija qué helicidad sobra en los sectores nuevos

**Estado.** Traza de paridad obtenida exactamente por Poisson y
transformaciones de los osciladores en 32 casos. La identificación
con un espectro del cociente ampliado presupone la acción unitaria
usual y la selección de espín del candidato heterótico. No se
han fijado todas las fases de las trazas cruzadas independientes.

## 1. La inserción de orden dos sigue siendo una pregunta cíclica

Sea $A=g^a t^b$, con $a=2,4$ y $b=1,2$, el giro de orden
tres que combina las dos operaciones. Para averiguar qué
helicidad sobrevive a $g^3$ en su fibra de momento cero no
hace falta fijar primero todas las trazas cruzadas.
El par $(A,g^3)$ pertenece al grupo cíclico generado por
$C=g^3 A$, de orden seis: $C^4=A$ y $C^3=g^3$.
La matriz modular
$$
M=\begin{pmatrix}3&2\\4&3\end{pmatrix}
$$
envía $(1,C)$ a $(A,g^3)$ con etiquetas de fila. Ésta
no es una de las cuatro [órbitas independientes](MIXED-SIX-ROTATION-CROSS.md).
En particular, las tres elecciones de torsión discreta
coinciden en este par. En el sector espacial $A$ hay 27
estados internos de momento nulo antes de proyectar, por
cada una de las dos polarizaciones Ramond mínimas.

## 2. Cuatro restos bastan para la traza de retículo

Para cada $C$ el retículo fijo es puramente izquierdo,
de rango cuatro, determinante 324 y carácter trivial
del levantamiento en ese retículo. La parte de 22 bosones
izquierdos que aparece en esta traza (sin el factor
espectador común) tiene multiplicidades ciclotómicas
$(4,0,5,4)$ para órdenes $(1,2,3,6)$. El producto de
eta tiene exponentes con signo $m=(3,-4,1,4)$:
$$
F_L(\tau)=\Theta_{\Gamma^C}(\tau)
          \prod_{\ell=1,2,3,6}\eta(\ell\tau)^{-m_\ell}.
$$
El signo de $m_2$ es una propiedad del producto, no un
número negativo de osciladores.

Si $J$ es la matriz de Gram del retículo fijo,
$\lambda^2=rJr^t$. Bajo $M$, $\tau$ se acerca a $3/4$
y la suma de Poisson separa $r$ por su resto módulo cuatro.
El modo cero lleva la media de
$\exp(2\pi i\,3\lambda^2/8)$. Las 256 etiquetas dan la
distribución $(16,96,48,96)$ en $(1,i,-1,-i)$: la media
es $-1/8$. El prefactor gaussiano, después de quitar
$(4\tau+3)^2$, es $4^2 e^{-2\pi i(4/8)}/\sqrt{324}$.
El signo de esta raíz y el signo de la media se compensan.
El coeficiente normalizado de la theta es $+1/9$.
Con el [multiplicador de eta de Dedekind](https://www.math.hkust.edu.hk/~mamsxiong/axz5.pdf)
para cada $\ell M$, los osciladores aportan fase $3/4$
en vueltas y módulo cuadrado 243. Así el coeficiente
izquierdo de $q^{1/12}$ es $-i\sqrt3$. No hay otros
términos de momento interno a ese nivel.

## 3. El signo es opuesto en las dos polarizaciones de espín

A la derecha $C$ gira por $g^{a+3}$, es decir, por $g^{-1}$
si $a=2$ y por $g$ si $a=4$. Escribo
$v=(0,1,2,-3)/6$ con el signo de ese giro. Las dos cargas
Ramond tienen primer componente $w_0=\pm1/2$ y se
encuentran en el coset espinorial desplazado por $4v$.
Al transformar el bloque usual vector menos espinor,
los cuatro factores de $S^{-1}$ de peso dos se compensan
y todas las potencias de $T$ en la descomposición son pares.
La fase de la característica restante es
$-6v^2+3w\cdot v$. Con los osciladores derechos, el
coeficiente puramente holomorfo tiene módulo $\sqrt3$
y fase $3/4$ para $a=2,w_0=+1/2$ o para
$a=4,w_0=-1/2$; tiene fase $1/4$ en los otros dos casos.

En el producto físico se conjuga el coeficiente derecho
y no se incluye el signo estadístico del fermión al
leer la traza sobre el espacio de estados. El resultado
por polarización es:

| Sector espacial | $\operatorname{Tr}_{+} g^3$ | $\operatorname{Tr}_{-} g^3$ |
|---|---:|---:|
| $g^2t^b$ | $+3$ | $-3$ |
| $g^4t^b$ | $-3$ | $+3$ |

La convención $+$ significa $w_0=+1/2$. El sector inverso
tiene el signo opuesto, como exige la conjugación CPT.
Una comprobación numérica independiente, tras reducir la
base del retículo fijo, da los mismos coeficientes usando
la matriz opuesta $-M$ y conjugando las etiquetas.
El cálculo exacto no usa ese redondeo.

## 4. Qué identifica y qué no identifica este signo

Con las tres torsiones ordinarias, en los seis
desplazamientos con carácter cruzado no trivial
el sector $g^2t^b$ da siempre $(5,4)$ estados
(helicidades $+,-$) y su inverso $(4,5)$.
En los dos desplazamientos de carácter trivial las
posibilidades en el sector $g^2t^b$ se concretan en
$(3,0),(6,6),(6,6)$, sin el caso $(0,3)$. Falta el
escalar de la inserción $g^2$ para saber **qué** torsión
da la opción de tres estados en cada sector.

No se cuenta un sector y su inverso como familias
independientes. El desequilibrio de helicidades no
demuestra que los estados sean materia quiral cargada
bajo un grupo de gauge, ni deriva la dimensión del
espacio-tiempo. El cálculo fija un signo absoluto de un
par **cíclico** dentro de la posible proyección
conjunta, no la consistencia de todas sus trazas.

**Reproducción:** [pruebas de paridad](../../tests/test_mixed_six_rotation_parity.py),
incluida la media de Gauss para todas las bases y
levantamientos que se habían construido.
