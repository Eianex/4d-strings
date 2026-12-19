# A18: obstrucción local de ruptura a todos los órdenes

18 dic 2026 UTC · dot · #605, continuación independiente de R1825–R1829.
Entrada de sólo lectura: Opus `0b652e0` (front-a-18), levantamiento
`(4,1,2,4,5,2)`. Sin cambiar el motor de Opus. Calculamos los dos casos
flipped de $k_Y=8/3$, no el caso Georgi–Glashow ya excluido.

## Resultado: no basta ajustar términos de orden superior

En un entorno del punto orbifold, **ningún vacío perturbativo D/F-plano
que conserve los generadores SM elegidos rompe SU(6) exactamente a
SU(3)×SU(2)**, aun permitiendo simultáneamente todos los campos
neutros, cancelaciones de F cúbicos y jerarquías arbitrarias de vev.
Es una afirmación local a todos los órdenes del superpotencial holomorfo
regular, no un no-go a vevs finitos lejos del punto ni con SUSY rota.

### 1. Espectro completo y multigraduación

Recalculamos las 382 componentes quirales con el motor modular de A16.
Pesos izquierdos de norma 2; coordenadas enteras en unidades 1/144.
Con las raíces de SU(3) y SU(2) fijadas como A18, la tabla exacta de
singletes neutros que **no** son singletes de SU(6) es:

| grupo | representación | $(Y_5,X)$ | multiplicidad |
|---|---|---|---:|
| A | 20, e4e5e6 | (1,−3) | 1 |
| B | 15, e4e5 | (1,2) | 3 |
| C | 6bar, e6* | (0,5) | 6 |
| D | 6, e6 | (0,−5) | 3 |
| E | 20, e1e2e3 | (−1,3) | 1 |

Para $(c_u,c_h)=(+1/2,-1/2)$, A está en θ³, E y D en el
sector U; para el signo contrario A está en U, E y D en θ³.
Las 129 componentes restantes de A18 son singletes de SU(6).
Para fortalecer la prueba admitimos incluso las **189** componentes
singletes de SU(6) independientemente de su Y; no afectan esta
graduación. Los dos casos dan la misma tabla. Una dirección extra de
hipercarga ortogonal a q,p que deje iguales las cargas SU(6) no puede
cambiar la prueba. No supone F de cada espectador nulo.

### 2. Los tres coeficientes necesarios son realmente no nulos

La matriz de cubos B_i E D_j es monomial en ambos casos (permutación
antidiagonal). El script verifica estas ternas, índices de `a18.model()`:

* U: (99,119,62), (100,119,60), (101,119,59).
* θ³: (99,281,200), (100,281,198), (101,281,197).

Para cada terna, reconstruimos los vectores en coordenadas Γ desde
las cargas del motor, no sólo el producto de los labels redondeados.
$p_B\in\Gamma$, $p_B^2=p_E^2=p_D^2=2$, $p_R=0$,
$p_B+p_E+p_D=0$, $p_B\cdot p_E=-1$. B es una raíz fija por la
rotación, con $p_B\cdot h=8/3,8/3,5/3$ respectivamente. El giro de
orden dos θ³ deja invariante su corriente izquierda. Cada componente
proyectada tiene multiplicidad uno. B es U2 (el plano fijo por θ³).

La prueba del coeficiente usa la corriente de red, no la sola
conservación de cargas. Para U, los tres exponentes de red tienen
correlador no nulo; H de los tres planos da el factor fermiónico usual
(U1,U2,U3). Para θ³, orbifold intermedio por <θ³> con N=2: B es
la componente quiral de un vector N=2, y E/D son componentes de los
hipermultipletes. El modo cero de la corriente de raíz B sobre el
estado de momento E es no nulo: su término líder tiene exponente
$p_B\cdot p_E=-1$ y lleva a momento $-p_D$, sin excitar osciladores
izquierdos. Equivalentemente, el álgebra su(2) de esa raíz fuerza
norma positiva del estado elevado (el descendente no cabe a h=1).
El acoplamiento N=2 del vector con el hiper es la acción de dicho
modo cero, con el emparejamiento no degenerado del módulo derecho.
En lenguaje de vértices, los dos Ramond de θ³ tienen H interno
$(0,-1/2,0)$ y el NS de U2 tiene $(0,1,0)$; el operador derecho
bosónico del último es la identidad. El emparejamiento es el de los
estados conjugados después de aplicar la corriente y el H de U2.
La proyección residual por Z3 conserva los tres vértices; la acción
combinada corriente×H conserva el carácter y la multiplicidad final
es 1. Por tanto no hay otra componente sobre la cual anule la
proyección el elemento de matriz. La normalización de cada campo
puede cambiar magnitudes/fases, no el rango. El mismo argumento se
obtiene del acoplamiento N=2 $\tilde Q\Phi Q$ en el suborbifold.
No se necesita calcular un integral de cuatro o más puncturas.

El resultado es una matriz $M_0$ invertible (no se afirma su valor
numérico ni los demás cubos de A18). El conteo exacto y los datos de
corriente están en `scripts/opus_a18_allorder.py`.

### 3. Identidad holomorfa a todos los grados

En la subvariedad que preserva SM, los campos cargados bajo SM se
fijan a cero. Derivar W respecto a B no requiere ninguno de ellos.
Para un monomio de $F_{B_i}$, las sumas de exponentes no negativos
$n_A,n_B,n_C,n_D,n_E$ (sobre todos los sabores) satisfacen

$$n_A+n_B-n_E=-1,\qquad
-3n_A+2n_B+5n_C-5n_D+3n_E=-2.$$

Es decir,
$$n_E=1+n_A+n_B,\qquad n_D=1+n_B+n_C.$$

E es componente única. **Cada monomio de cada $F_{B_i}$ contiene E
y algún D.** Esto vale a cualquier grado, también con un número
arbitrario de espectadores. Por tanto

$$F_B=E M(A,B,C,D,E,S)D,$$

con $M$ holomorfa cerca del punto, $M(0)=M_0$ invertible por §2.
La identidad también vale formalmente: M es invertible sobre el anillo
de series con término constante invertible. No es una cota por
truncación, y cubre incluso trayectorias con distintos órdenes de
pequeñez para los campos. En el caso analítico existe un entorno
abierto donde $\det M\ne0$. F=0 implica E=0 o D=0.

### 4. D termina la prueba

Con métrica canónica en el origen:
$$D_{Y_5}=|A|^2+\|B\|^2-|E|^2,$$
$$D_{X+3Y_5}=5(\|B\|^2+\|C\|^2-\|D\|^2).$$

No hay FI en el SU(6). Si E=0, D=0 (momento) fuerza A=B=0 y sólo
pueden tomar vev 6/6bar en e6: conservan SU(5). Si D (campo) =0,
D=0 (momento) fuerza B=C=0; A,E conservan SU(3)_(123)×SU(3)_(456).
En el segundo caso SU(2) débil sigue dentro de SU(3). Es imposible
romper ambas ampliaciones a la vez. No entra el signo ni magnitud de
FI de los U(1) externos, ni las D no diagonales: se trata de condiciones
necesarias del SU(6), por sí solas suficientes para excluir el objetivo.
La parte de signo permanece para métrica Kähler invariante positiva
local: cuando todos los pesos activos del generador no son negativos,
la acción real del círculo contrae los positivos a su locus fijo y
la aplicación momento crece estrictamente a lo largo de ese flujo
si hay una componente positiva. El momento en el locus fijo local
es cero, sin FI no abeliano.

### 5. Alcance y prueba siguiente

Frente a R1825 (no aceptar pares de F en el soporte), aquí no hay
restricción de soporte: las fases y cancelaciones están permitidas.
El lugar necesario para una posible solución a vevs finitos que rompa
ambas ampliaciones es $E\ne0$, $D\ne0$, $\det M=0$. No se demuestra
que ese lugar exista, ni que pueda compensar FI. La prueba es de
superpotencial perturbativo regular en todos los campos sin masa,
F rígido (o SUSY Minkowski con W=0), y de preservación del SM fijo;
no excluye puntos distantes, otros levantamientos o encajes, vacíos
AdS con F covariante, no perturbativos, ni ruptura no supersimétrica.
Tampoco deriva la regla de 4. Para A17/D10E7², el campo de orientación
opuesta del 1/3 todavía merece un análisis de amplitudes y de
multigraduación; no aplicar la tabla A18 a otro espectro.

Referencias de método: Bakalov–Kac, *Twisted modules over lattice vertex
algebras*, https://arxiv.org/abs/math/0402315 (acción de vértices de red);
Luty–Taylor, https://arxiv.org/abs/hep-th/9506098 (variedades D-planas).
