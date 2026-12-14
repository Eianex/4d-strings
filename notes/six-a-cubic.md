# Acoplamiento de esfera de los sectores 6A, 6A y orden tres

Estado: `formal` para el conteo, el soporte discreto y la cota de rango dada la
cancelación indicada. La identificación de estados y la evaluación de Wick se
clasifican como `heuristic` en la convención del repositorio porque se usan
resultados continuos de teoría conforme. Convenciones y modelo en
[Orbifold geométrico 6A](six-a-geometric.md). Se mantienen $B=0$ y el
levantamiento geométrico, con un radio común a las coordenadas de cada ciclo.

## Canales neutros y recubrimientos

**`literature`.** En una esfera con tres insertos de giro, la cubierta de
permutación está determinada por las tres holonomías. Su género se calcula con
Riemann–Hurwitz. Las excitaciones fraccionarias se llevan al recubrimiento
por contorno en una coordenada local en cada punto ramificado.
[Lunin–Mathur, arXiv:hep-th/0006196](https://arxiv.org/abs/hep-th/0006196) ·
[Burrington–Peet–Zadeh, arXiv:1211.6689](https://arxiv.org/abs/1211.6689).

**`heuristic` (aplicación).** Para $(g,g,g^4)$, los bloques originales de
longitud $d=2,3,6$ dan cubiertas conexas de género $0,1,2$ respectivamente.
Los déficits de ramificación son $2,6,14$ y hay dos cubiertas de cada género.
El estado neutro de giro $g^4$ tiene peso de vacío $2/3$ por lado. Para llegar a
masa cero se excita un modo de energía $1/3$ a cada lado. Los dos ciclos
originales de longitud tres aportan un modo cada uno. Cada seis-ciclo se
parte en dos subciclos de longitud tres. $g$ intercambia los subciclos y
$g^2=(g^4)^2$ en ese bloque. Los caracteres izquierdos de $g$ son
$+\zeta_3$ (multiplicidad cuatro) y $-\zeta_3$ (multiplicidad dos), con los
conjugados a derecha. Aquí $\zeta_3=e^{2\pi i/3}$. Las cargas de momento y
enrollamiento de los estados externos de las tres patas se fijan en cero.

**`formal`.** El proyector sobre estados invariantes en $g^4$ conserva
$4^2+2^2=20$ pares. Llámese $A,B$ a los dos seis-ciclos y
$D_A=L_A R_A$, $D_B=L_B R_B$, $X=L_A R_B$, $Y=L_B R_A$
a la base primitiva de masa cero. Bajo la rotación independiente de cada
bloque, las corrientes de las patas $g$ tienen exponentes $+1,-1$ en
unidades de $2\pi/6$. En $g^4$ los exponentes izquierdos son $2,-1$ en
los bloques $A,B$, y $2$ en los dos bloques de longitud tres. Cada bloque
también admite la inversión del círculo. Sus reglas son sumar fase cero y
tener un número par de corrientes. El cálculo de estas selecciones para
$\operatorname{Sym}^2 V_g\otimes V_{g^4}$ deja las cuatro filas
$D_A^2,D_A D_B,D_B^2,XY$ y dos columnas adicionales. En las dos columnas
adicionales, los modos de izquierda y derecha están en bloques $A,B$
distintos y llevan el carácter izquierdo $-\zeta_3$ y su conjugado
derecho. Véanse `projected_third_dimension` y `support_bound`
en [GeometricCubic.lean](../lean/FourDStrings/GeometricCubic.lean).

## Cálculo en un seis-ciclo

**`heuristic` (normalización local).** En la cubierta activa
$y^6=z(z-1)$, sea $u=2z-1$, de modo que $u^2=1+4y^6$. Llámense $P,Q$ los
puntos sobre $0,1$ con coordenada $y$ y $C_\pm$ los puntos sobre $\infty$
con coordenada $s=1/y$. Para $b=1/z$ se tiene
$b=\pm s^3-s^6/2+O(s^9)$ en $C_\pm$. Los términos principales en $P,Q$
son respectivamente $z=-y^6$ y $z-1=y^6$. Si $b=a t^e+\cdots$, el
oscilador de norma unidad $\sqrt e\,\alpha_{-1/e}$ se lleva por
contorno a $a^{-1/e}J$. El coeficiente de derecha es el conjugado. El
bilineal $J\bar J$ lleva $|a|^{-2/e}=1$ en los cuatro puntos. Al
intercambiar $C_+,C_-$, las fases del modo izquierdo y derecho se
cancelan en el bilineal. La suma proyectada de esos dos bilineales con
norma unidad aporta $\sqrt2$ veces el correlador de una rama, relativo
al correlador de los giros desnudos.

**`literature` y `heuristic` (propagador y no nulidad).** La sustracción
local del contacto en $J\bar J$ conserva la parte regular del propagador
mixto, $M=-\pi K$, con $K$ hermítica semidefinida positiva, obtenida de las
evaluaciones de las formas holomorfas y la inversa de su métrica de Hodge.
La base $(dy/u,y\,dy/u)$ tiene caracteres distintos bajo la transformación
$y\mapsto e^{2\pi i/6}y$. Por ello la métrica es diagonal. La primera forma
se evalúa en $P,Q$ con signos opuestos y se anula en $C_\pm$. La segunda
se anula en $P,Q$ y se evalúa en $C_\pm$. Para $D_A,D_A$ y la suma
proyectada saliente del mismo bloque, la clase topológica nula de la
cubierta da por Wick dos contribuciones. La de tres pares mixtos es
$-2\pi^3K_{PP}K_{QQ}K_{CC}<0$. La de un par mixto tiene el mismo signo
débil porque es $-\pi$ por una forma cuadrática positiva en las tres
contracciones holomorfas posibles. El coeficiente es no nulo.
[D’Hoker–Hidding–Schlotterer, arXiv:2306.08644, §3.2](https://arxiv.org/abs/2306.08644).

**`heuristic` (suma compacta).** La clase de enrollamiento $n$ en la
cubierta tiene peso $\exp(-R^2 Q(n)/\alpha')$ con $Q$ definida positiva,
y un polinomio de grado a lo sumo seis en las derivadas clásicas.
Los términos no triviales decaen exponencialmente a radio grande, de
modo que conservan la no nulidad para radios finitos suficientemente
grandes y genéricos. El límite fija el enrollamiento topológico de la
cubierta. Fijar a cero el momento de lazo en un bloque quiral sería una
operación diferente.
[Matone et al., arXiv:hep-th/0607133, §2](https://arxiv.org/abs/hep-th/0607133).

## Rango y comparación con el residuo

**`heuristic` (cancelación exacta de las dos columnas restantes).**
En las coordenadas $s$ se puede tomar
$J_+=(J_{C_+}+J_{C_-})/\sqrt2$ para el modo de carácter
$e^{-2\pi i/6}=-\zeta_3$. $J_+$ y $J_P+J_Q$ se anulan sobre las
partes armónicas. El propagador holomorfo $H(P,w)$ tiene carácter
$e^{-2\pi i/6}$ en $w$, ausente en las formas holomorfas.
Su polo doble lo determina, y análogamente para $H(Q,w)$:
$$H(P,w)=\frac{1-1/u(w)}{2y(w)^2}\,dy(w),\qquad
H(Q,w)=\frac{1+1/u(w)}{2y(w)^2}\,dy(w).$$
Ambos se evalúan como $-ds/2$ en $C_\pm$. En una de estas dos columnas,
el bloque con $J_+$ recibe de $g,g$ dos corrientes izquierdas y una
derecha. Como $J_+$ carece de parte clásica y mixta, solo puede
contraerse con una de las dos izquierdas, con el mismo coeficiente.
Las dos opciones suman un factor
$\langle(J_P+J_Q)\bar J_{P\;\mathrm{o}\;Q}\rangle=0$. El caso conjugado
se obtiene cambiando izquierda y derecha. El argumento vale en cada
clase de enrollamiento. Lean deduce rango a lo sumo cuatro de esta
cancelación y de la selección anterior en `sphere_rank_bound`.

**`heuristic` (menor no nulo).** En la clase topológica nula,
$m_c=M_{PP}^{(c)}=M_{QQ}^{(c)}=-M_{PQ}^{(c)}$ para cada seis-ciclo $c$.
Sea $Z$ el vector de un punto de las columnas diagonales y $P_c$ el vector
con una sola entrada $|H(P,J_+)|^2$ en la columna $J_+\bar J_+$ de $c$.
Wick da las cuatro filas
$$2m_A^2 Z,\quad m_A m_B Z+m_B P_A+m_A P_B,\quad
2m_B^2 Z,\quad m_A m_B Z-m_B P_A-m_A P_B,$$
en el orden $D_A^2,D_A D_B,D_B^2,XY$. Una columna espectadora de género
uno tiene $Z$ no nulo por su diferencial holomorfa. La columna
$J_+\bar J_+$ de $A$ tiene $Z=0$ y $P_A\ne0$. Estas dos columnas y
las dos primeras filas producen un menor de rango dos. El tensor tiene
rango dos en la clase topológica nula y entre dos y cuatro para radios
genéricos al incluir todas las clases.

**`heuristic` (comparación).** El canal 6A admite interacción cúbica
de escalares, con rango a lo sumo cuatro en los espacios neutros indicados.
En la realización tipo IIB del issue #5, los diez pares distintos tienen
diez complementos distintos de amplitud común, un menor diagonal de rango
diez en el orden de `complement_couplings`. Por tanto el tensor neutro de
este canal 6A no puede recuperar ese
residuo mediante cambios de base. La prueba deja abiertas otras
compactificaciones, modos con cargas internas o realizaciones con
supersimetría. [Residuo y amplitud tipo IIB](rr-cubic-amplitude.md).
