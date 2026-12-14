# Cuatro clases de períodos, dos vacíos de gauge

**Estado.** Aritmética exacta de la cubierta sin realce para el
coset de referencia y cota numérica con resto analítico. Los
factores de módulo son una deducción en la CFT libre con el
levantamiento estándar factorizado. Falta cerrar sus fases
relativas al descender a Leech; no se afirma un Yukawa en ese punto.

## La pata de orden tres no cambia de etiqueta

Fijo el punto de orden seis en la cubierta, y denoto por
$P$ la red hexagonal de períodos primitivos. En el cociente
de etiquetas de orden tres, ambos generadores de $P$ tienen
imagen cero. En el de orden dos dan dos generadores
independientes y duplicarlos da cero. Por tanto el período
sólo cambia la etiqueta de orden dos, con núcleo $2P$.
Las seis sillas más cortas constituyen una sola órbita
bajo el giro y visitan dos veces cada clase no trivial.

La comprobación usa los representantes de las 48 traslaciones
de la cubierta, no sólo los del centralizador de orden 12.
Para el giro de orden dos cada etiqueta admite tres
representantes; para la acción de gauge que sigue, los tres
dan la misma clase proyectiva.

## El Wilson transporta como una matriz de Pauli

Sea $E=E_8\oplus E_8$ el gauge de la cubierta, $b$ su giro, y
$M$ el subretículo móvil de $b^3$. Sólo un factor tiene
espacio móvil; $M$ es $D_4$ y la acción allí es $-1$.
Para un representante de cubierta con Wilson $v$, el
carácter sobre un operador de gauge con momento $y$ es
$e^{2\pi i(v,y)}$. Como $v(1-b^3)\in M$, en el
vacío torcido induce, salvo fase, el operador de clase
$[v(1-b^3)]$ en $M/2M^*$. Se deduce emparejándolo
con el operador de $y\in M$ mediante el
[conmutador del retículo torcido](MIXED-SIX-TRANSLATIONS.md)
([Lepowsky](https://doi.org/10.1073/pnas.82.24.8295)).

La restricción de este mapa a las cuatro etiquetas que
visita $P$ es una biyección con $(\mathbb Z/2)^2$.
En los dos vacíos neutros las tres clases no triviales
dan matrices unitarias equivalentes, salvo fase, a las
tres de Pauli. El giro las cicla. Por tanto, en una
línea propia normalizada $u$ del giro, los tres módulos
$|\langle u,T_i u\rangle|$ coinciden: son $1/\sqrt3$,
ya que la suma de sus cuadrados vale uno para un estado
puro de dimensión dos. Esto fija el módulo del transporte,
no su fase ni el signo que aporta la coordenada dual.

## El funcional local en los dos E₈

Volví a hacer el censo en la **polarización sin realce**.
Para los seis momentos, el E₈ de giro de orden tres
tiene dos planos Coxeter $A_2$ de raíces móviles.
En su Cartan desplazado, las normas de las patas son
$(2/3,2/3,0)$ y las cargas antiguas dejan un único
estado en cada pata; los momentos son opuestos más el
vacío. En el E₈ de orden seis, de tipo $D_4+A_2$,
las normas son $(13/18,8/9,1/2)$. Las cargas dejan
$(1,2,2)$ estados y sólo un monomio conserva momento.
En particular el funcional sobre los dos vacíos de
orden dos selecciona la línea propia de exponente
$5/6$ en la convención de Cartan. En el levantamiento
estándar, la [traza de Leech](MIXED-SIX-WARD.md) y
la [comparación de exponentes](MIXED-SIX-E8-CARTAN.md)
identifican dicha línea con la de fase física $-1$
antes de excitar el oscilador. El momento de la pata
de orden tres tiene un solapamiento de módulo
$1/\sqrt2$ con el único estado de Cartan que acopla.

Para el correlador de cubierta con esa identificación,
el término de período cero es no nulo para un encuentro
local. Proyectar el oscilador y las dos ramas del momento
da el factor de Ward, no una resta. Para completar el
descenso aún hay que fijar un levantamiento conjunto:
los caracteres de gauge y de traslación dual deben actuar
en los mismos operadores torcidos. Bajo esa identificación,
los 12 encuentros de período cero están ligados por una
simetría diagonal, que los hace iguales en el tensor
normalizado, no 12 fases independientes. El mismo
argumento de covariancia del tensor proyectado hace
coherente la órbita de seis períodos mínimos.

## Una prueba reducida a la fase de una silla

En Leech la acción es $sQ$ con $s=\pi\sqrt3/6$ y
$Q=a^2+ab+b^2$. Normalizando por un término de período
cero, los módulos de las otras sillas son sus pesos
geométricos por 1 en $2P$ y por $1/\sqrt3$ en el
complemento, siempre que se realice el descenso de
arriba. El peso de las seis mínimas resulta $1,39871456$.
Excluidas esas seis y el cero, las sumas gaussianas
pares e impares están acotadas por $0,159597$ y
$0,417774$. Fuera de la caja $|a|,|b|\le5$ se usa
$Q\ge (a^2+b^2)/2$ y una serie geométrica; el
resto omitido es menor que $1,467\times10^{-6}$.

Así, una vez comprobadas las identificaciones de fase,
la cola con sus módulos de gauge pesa menos de $0,401$.
A radio de Leech el argumento triangular no decide si
la fase de la silla mínima es exactamente opuesta al
cero: en ese caso el margen falla por unos $0,0021$.
Basta verificar que se aparta de esa oposición más
de dos grados. Alternativamente, resolver la fase
de una o dos órbitas siguientes dará un criterio más
fino sin promediar infinitas sillas. En la misma
trayectoria donde las tres patas siguen sin masa,
si la acción mínima sube al menos a 2, la cota con
todos los períodos no nulos baja de $1/2$: en ese
régimen basta cerrar la coherencia del término cero.

[Comprobación de etiquetas, Wilson y Cartan](check-mixed-six-rootless-cover.py) ·
[Cotas y pruebas](../../tests/test_mixed_six_compact.py).

## Si sólo queda una fase por etiqueta, las dos magnitudes son idénticas

**Deducción simbólica condicional.** En la base de bobinados
equivariante del diagnóstico, emparejar la sección nula
física opuesta con la sección integral de la cubierta
y restringir a $P$ da $B_{12}=9/2\pmod 6$ (el signo
cambia al invertir la orientación). Si la acción topológica
de cada silla es la del campo $B$ constante sobre el toro,
dividida por el grado seis de la cubierta, su factor es
$(-i)^Q$ en esta orientación. No se ha demostrado todavía
que el resto del levantamiento sea constante dentro de
cada clase módulo $2P$.

**Si** es constante, la covariancia del tensor proyectado
hace iguales las tres fases residuales de las clases no
triviales, pues el giro las permuta y conserva el campo
$B$. Se puede sumar entonces la serie completa sin
truncarla. Defino $\Theta(\tau)=\sum_{a,b}e^{2\pi i\tau Q(a,b)}$
y tomo $\tau=-1/4+i\sqrt3/12$. La parte par es
$E=\Theta(4\tau)>0$; la otra es
$O=\Theta(\tau)-E$. Por Poisson en la red $A_2$,
con Gram $G=\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)$,
$G^{-1}$ es $G/3$ tras cambiar de signo una coordenada.
Por tanto $\Theta(-1/(3\tau))=(-i\sqrt3\tau)\Theta(\tau)$.
Como $-1/(3\tau)=4\tau+2$, se obtiene exactamente
$O=-i\sqrt3 E$. El factor de Pauli $1/\sqrt3$ iguala
los dos módulos, **no sólo aproximadamente**. La suma
normalizada sería $E(1-i\lambda)$, con $\lambda$ la fase
residual común; sólo se anula si $\lambda=-i$.
La orientación inversa conjuga la fórmula.

Esta coincidencia impide usar el tamaño de las sillas
para descartar la cancelación en ese régimen. La prueba
pendiente es comprobar la constancia por etiqueta con
el levantamiento conjunto y medir esa única fase residual.

## Si hay cancelación en Leech, el cero de la suma reducida es doble

**Deducción simbólica para la suma reducida**, bajo las
mismas hipótesis de fases. Mantengo el campo $B$ y uso
$t=\operatorname{Im}\tau$ como módulo radial. Escribo
$E(t)=\Theta(4\tau)$ y $F(t)=i(\Theta(\tau)-E(t))$,
ambas reales en $\tau=-1/4+it$. Con $\lambda=-i$ la
suma se reduce a $E(t)-F(t)/\sqrt3$. Denoto por
$t_0=\sqrt3/12$ el punto de Leech.

Al derivar una vez la identidad
$\Theta(-1/(3\tau))=(-i\sqrt3\tau)\Theta(\tau)$
y usar $-1/(3\tau_0)=4\tau_0+2$, las partes real e
imaginaria dan
$$E'(t_0)=-2\sqrt3\, E(t_0),\qquad F'(t_0)=-6E(t_0).$$
Al derivar de nuevo se obtiene
$E''(t_0)+F''(t_0)/\sqrt3=48E(t_0)$.
Por tanto se anulan el valor y la primera derivada de la
suma, pero la segunda es $2E''(t_0)-48E(t_0)>0$:
sólo los seis períodos pares con $Q=4$ ya dan
$E''(t_0)\ge (8\pi)^2 6e^{-8\pi t_0}>99$, mientras
$E(t_0)<1,160$ por la cota anterior. Lo comprobé además
sumando la serie y sus derivadas con 55 cifras.

Si la fase residual fuese $-i$ y se mantuviese al variar
el radio, la cancelación en esta suma sería aislada y
el acoplamiento reducido arrancaría cuadráticamente.
Una pendiente no nula a radio de Leech en un cálculo
alternativo con cancelación indicaría que su fase cambia
con el radio o que la reducción a una fase no procede.
No se ha determinado qué fase realiza el modelo.
