# Orden 6: la fila I admite una descripción toroidal ordinaria

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** dualidad T explícita del padre a lo largo de
la rama lisa de Hesse, con acción geométrica de todo el
grupo y comprobación de los levantamientos canónicos de
espín de la inserción heterótica estándar. Hay una
trayectoria de gran volumen. No se asigna a cada
vértice del Yukawa una función de onda del cociente.

El [transporte de masas](MIXED-SIX-GEPNER-QUANTUM-TRANSPORT.md)
no decidía si las dimensiones internas eran meramente
un recurso algebraico. En este caso sí podemos volver
a una geometría de seis dimensiones internas. La clave
es aplicar la misma dualidad T en los tres toros del
padre, **antes** de hacer el cociente por la simetría
cuántica y el intercambio. Así se transforma el grupo
que se va a cocientar, no se lo elimina.

## 1. Cambio de red y de grupo

En las [coordenadas de Narain](MIXED-SIX-GEPNER-QUANTUM-NARAIN.md),
ponemos \(T:(m_1,m_2,n_1,n_2)\mapsto(n_1,m_2,m_1,n_2)\).
Entonces
\[
  \tau'=-\bar\rho,\qquad \rho'=-\bar\tau,\qquad
  p_L'=p_L,\qquad p_R'=\bar p_R .
\]
Es una isometría entera, con el mismo denominador
\(\sqrt{2\,\Im\tau\,\Im\rho}\) antes y después.
La matriz de orden tres \(M\), correspondiente al
generador cuántico inverso en la convención anterior,
se transforma en
\[
 TMT^{-1}=
 \begin{pmatrix}W^{-{\mathsf T}}&0\\0&W\end{pmatrix},
 \qquad W=\begin{pmatrix}0&1\\-1&-1\end{pmatrix}.
\]
En la nueva base de períodos \((1,\tau')\), con
\(\tau'=1/2+i\sqrt3/2\), \(W\) es multiplicación
por \(-\tau'=\omega^2\). Por tanto el generador
cuántico original es una rotación por \(\omega\)
en este marco. Ya no intercambia momento y
enrollamiento: \(W\) transforma el enrollamiento
y \(W^{-{\mathsf T}}\) el momento cotangente.
Es la versión explícita, para estas redes y
convenciones, de la relación entre giros simétricos
y asimétricos bajo dualidad T
([Blumenhagen y colaboradores](https://arxiv.org/abs/hep-th/0003024)).

Usamos \(T\) en los tres factores. Conmuta con el
intercambio de los dos primeros (isomorfos), y
también con \(-{\bf1}\) en el tercero.
A partir del grupo \(\widehat L\rtimes A\) de
[el doble cociente](MIXED-SIX-GEPNER-HESSE-PARENT.md),
queda el cociente lineal
\[
  \frac{E_\omega^3}{G},\qquad
  G=\{\operatorname{diag}(\omega^{q_1},\omega^{q_2},
       \omega^{q_3}):\textstyle\sum_i q_i=0\}\rtimes
         \langle(z_1,z_2,z_3)\mapsto(z_2,z_1,-z_3)\rangle .
\]
Aquí \(z_i\) son coordenadas de los toros, no el
generador central. El grupo es \(C_3\times S_3\)
y deja fija la forma holomorfa. La corrección
por un posible carácter de red en el levantamiento
se elimina con la misma conjugación en los dos
factores intercambiados. En el tercero se ajustan
a la vez el giro y la inversión por el argumento
de \((1-M)^2=-3M\) del
[análisis anterior](MIXED-SIX-GEPNER-QUANTUM-TRANSPORT.md).
Así no se ha supuesto que un desplazamiento
afín sea irrelevante: se ha conjugado el
levantamiento sobre los operadores de momento.

En particular, \(\tau'\) es fija, y al variar Hesse
cambian los módulos de Kähler \(\rho'_1=\rho'_2\);
el tercero se mantiene fijo en ese camino.
En la descripción geométrica se pueden aumentar
las tres áreas, con las dos primeras iguales,
sin romper \(G\). La trayectoria llega a un
régimen de gran volumen de un orbifold toroidal
ordinario (no exige resolver los puntos fijos).
No es una afirmación de volumen invariante en
las otras variantes monomiales o asimétricas.

## 2. Espín y ausencia de un recociente distinto

En el toro padre, se conjugan las tres componentes
complejas de los fermiones **derechos** al conjugar
sus derivadas bosónicas. Esto preserva la
supercorriente. La acción que resulta sobre los
fermiones es la misma \(G\subset SU(3)\) que en
el cociente geométrico. Para fijar el levantamiento
de \(A\), se compara la media unidad de flujo
espectral en cada lado, antes del cociente final.
En los nueve factores, \(A\) hace cuatro
intercambios. En el representante de media unidad
de flujo puramente izquierdo o derecho, los
representantes enteros de esa quiralidad son
impares en cada factor (al restar el origen
de Ramond \(3/2\) a su momento \(1/2\)).
El signo graduado es \((-1)^4=+1\).
El sector de fase que da el flujo global es
un múltiplo de \(J\), por lo que también es
trivial la acción de \(\widehat L\).
Así se elige el levantamiento \(SU(3)\) que
fija ese espinor, y no el que adjunta
paridad fermiónica a \(A\).

Para controlar la T en fondos no triviales,
tomamos holonomías espacial y temporal
conmutantes. Sus tres ángulos complejos comunes
se pueden elegir como \(\alpha_j,\beta_j\) con
sumas cero, lo que fija la rama \(SU(3)\).
El momento de un fermión derecho es
\(k_j+s_R/2+\alpha_j\), donde \(s_R\) es el
bit espacial de espín. La conjugación manda
\[
 (k_j,\alpha_j,\beta_j)\longmapsto
          (-k_j-s_R,-\alpha_j,-\beta_j).
\]
Preserva el peso y el producto con el ángulo
temporal. La inserción de paridad con bit
\(t_R\) aporta el signo \((-1)^{3s_Rt_R}\).
Es independiente de las holonomías y no depende
de cancelar una suma de vacío supersimétrica.
La reflexión de una dirección transversal no
compacta, con su fermión derecho, aporta
\((-1)^{s_Rt_R}\), que cancela el anterior como fase
total multiplicativa. La carga derecha de
la proyección de Gepner se invierte, así que
se preserva la condición impar y el medio
flujo se intercambia con el inverso. La
inserción de calibre izquierda no cambia.
Esto reproduce los bloques de espín de la
compactificación heterótica estándar con las
helicidades reflejadas.

Una posible discrepancia que multiplicase los
bloques por un mero contratermino topológico
tampoco queda escondida. Para la torsión
discreta ordinaria \(H^2(G,U(1))=0\): los
caracteres cúbicos par e impar bajo \(A\)
tienen un conmutador de orden tres que tendría
que ser igual a su inverso; por tanto es uno.
El conmutador de \(A\) con el generador cúbico
par también es uno (orden dos y tres), y
una redefinición por raíz cúbica ajusta la
conjugación del generador impar a su inverso.
Así todo levantamiento proyectivo se reescribe
con las relaciones ordinarias
([Vafa](https://doi.org/10.1016/0550-3213(86)90379-2)).

En espín, el posible signo mixto se detecta
ya con \(A\) temporal y espín espacial
Ramond. Más explícitamente, con dos espines
\(\sigma_L,\sigma_R\) se toma el segundo
como el primero más un fondo relativo de
orden dos. Para contraterminos invertibles
de estos fondos, la filtración de bordismo en
grado dos sólo tiene contribuciones de
\(H_2(-,\mathbb Z)\), \(H_1(-,\mathbb Z_2)\) y
\(\Omega_2^{\rm spin}(\mathrm{pt})\).
En \(G\times C_2\) éstos dan a lo sumo
\(2^4\) posibilidades: en homología integral
queda sólo el cruzamiento entre el signo de
\(A\) y el fondo relativo. Los cuatro signos
independientes se pueden tomar como Arf en
cada lado y
\(\operatorname{Arf}(\sigma_i+a)-
\operatorname{Arf}(\sigma_i)\) para cada lado,
con \(a\) el carácter de \(A\).
Se detectan todos en los toros con fondo
trivial o \(A\) temporal. La comparación
anterior y la elección del espinor fijan esos
signos: los Arf se cancelan al incluir la
reflexión exterior y no queda signo mixto.
Véanse [Kapustin y colaboradores](https://arxiv.org/abs/1406.7329)
y [Karch, Tong y Turner](https://arxiv.org/abs/1902.05550).
Esto controla la diferencia de normalización
de gauging aparte del factor de Euler ya
explicitado en el doble cociente. La prueba
usa el orbifold canónico; no calcula de forma
separada las funciones de tres puntos.

## 3. Alcance para las patas físicas

Los rótulos transformados del Yukawa son
\(q_r A,q_B,q_A A\), con \(q_B=(1,0,2)\) y
\(q_r,q_A\) de parte positiva \((2,2,2)\).
Una elección compatible es
\(q_r=(1,0,2)\), \(q_A=(2,2,2)\).
El producto es uno. En los dos primeros toros,
el intercambio se trata primero con una
cubierta doble de la esfera, de género cero.
Las tres inserciones no triviales restantes
en esa cubierta tienen giro cúbico de la
misma clase; la cubierta cíclica de grado
tres tiene género uno. En el tercer toro,
las ramificaciones \(6,3,6\) dan una cubierta
cíclica de género dos. Por ello la amplitud
no se obtiene reemplazando las tres patas
por el residuo constante de un punto fijo.
La suma de sectores clásicos y los vértices
marcados aún se deben comparar.

**Conclusión para el mandato.** Esta fila I
con interacción de primos 2 y 3 admite
una descripción convencional, con un límite
interno de gran volumen. No es evidencia
independiente de una cuerda intrínsecamente
cuatridimensional, aunque sí da una
interacción física y un patrón verificable.
No se generaliza esta conclusión a las
otras realizaciones de orden seis.

**Prueba reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_geometric_dual.
