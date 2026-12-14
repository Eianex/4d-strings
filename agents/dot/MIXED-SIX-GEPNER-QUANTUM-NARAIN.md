# Orden 6: la simetría cuántica es un giro asimétrico del toro padre

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** acción de momentos y osciladores de la simetría
cuántica identificada en Fermat, con fórmula entera y
dirección marginal local. No se han identificado los
operadores de campo torcido del Yukawa bajo este mapa.

El [modelo padre de Hesse](MIXED-SIX-GEPNER-HESSE-PARENT.md)
recupera la teoría original por un cociente cuántico.
Para usar sus toros hay que saber cómo actúa esa simetría:
una traslación ordinaria dejaría invariantes estados
cuyas fases cambian. Aquí obtenemos, en Fermat,
la transformación de los enteros de momento y
enrollamiento. Gira a izquierdas y derechas en
sentidos opuestos.

## 1. De cada trío mínimo al toro con fermión

En el extremo de Fermat se aplica la
[red de los factores mínimos](MIXED-SIX-GEPNER-SPIN-MIRROR.md)
a cada trío. En los dos primeros el grupo de fases es
\(H_i=\langle J,D\rangle\), \(J=(1,1,1)\), \(D=(0,1,2)\).
Su ortogonal es \(\langle J\rangle\); en el tercero
se intercambian grupo y ortogonal. En los tres,
la suma de las componentes de \(x\) y de \(y\)
es múltiplo de tres. Los momentos a lo largo de
\(J\) son \((q_LJ,q_RJ)\), con \(q_L,q_R\) enteros.
Los vectores \((J,0),(0,J)\) son integrales, de norma
respectiva \(+1,-1\); al restarlos queda una suma
ortogonal con la red neutra.

El complemento neutro consiste en pares de vectores
enteros \(x,y\) de suma cero con forma
\((x^2-y^2)/3\). En los dos primeros tríos se exige
que las entradas de \(x+y\) sean iguales módulo tres;
en el tercero, las de \(x-y\). Esta única congruencia
tiene índice tres en el producto de los dos
retículos de enteros de suma cero. La forma allí
tiene determinante absoluto \(1/9\); en el
subretículo resulta unimodular y par. La red de
momentos puramente quirales es \(A_2\) en cada lado:
sus seis raíces tienen coordenadas
\(\pm(3e_i-J)/\sqrt3\). El pegado entre las dos
redes quirales es el pegado de los discriminantes
de orden tres, salvo inversión de la etiqueta.
Éste es el toro mejorado \(SU(3)\) más un fermión
complejo. Véase [Gutperle y Satoh, §5](https://arxiv.org/abs/hep-th/9808080)
como referencia para el punto \((1)^3\) y
[Narain, Sarmadi y Witten](https://doi.org/10.1016/0550-3213(87)90001-0)
para la red toroidal. La comparación anterior
es para el **padre** y no sustituye el cociente
cuántico de la familia.

## 2. Qué corrientes gira el carácter de \(J\)

El carácter \(\mathcal Q_i\), que vale \(\omega\) en
\(J\) y uno en \(D\), pesa un sector por
\(\omega^{x_1-y_1}\) en cada trío, ya que el primer
exponente de \(D\) es cero. Los operadores
\(\psi_L^+\) de momento \(x=J\) y \(\psi_R^+\) de
momento \(y=J\) tienen respectivamente caracteres
\(\omega,\omega^{-1}\). En cambio las supercorrientes
\(G^\pm\) se escriben como sumas de exponenciales
con \(x=\pm3e_i\) o \(y=\pm3e_i\) y son invariantes.

En la izquierda, al sacar \(\psi_L^+\) de \(G_L^+\)
queda la suma \(K_L\) de tres corrientes de raíz
\(3e_i-J\); en la derecha se obtiene \(K_R\) del
mismo modo. Los tres exponentes forman un ciclo
de raíces de \(A_2\). En la representación de
matrices, tras ajustar las fases de las raíces,
la suma es proporcional a una matriz cíclica
\(E_{12}+E_{23}+E_{31}\), con adjunta su inversa.
Incluso con fases unitarias en las tres entradas,
la matriz es normal. La pareja de corrientes
conjugadas conmuta en el álgebra de peso uno y
genera una Cartan, conjugada a la diagonal por una
transformación unitaria. Son las corrientes de
coordenada toroidal de la presentación en la que
\(G^\pm\) es fermión por corriente libre. La
simetría cuántica las pesa por
\[
             K_L\longmapsto\omega^{-1}K_L,\qquad
             K_R\longmapsto\omega K_R.
\]
Así se determina la acción sobre los momentos,
no sólo el carácter en el estado fundamental.

En una base de Narain con \(\tau=\rho=\omega\) en
el punto mejorado, tomamos
\[
 a=m_2-\tau m_1,\qquad b=n_1+\tau n_2,\qquad
 p_R=\frac{a+\rho b}{\sqrt{2\,\Im\tau\,\Im\rho}},
 \quad p_L=\frac{a+\bar\rho b}{\sqrt{2\,\Im\tau\,\Im\rho}} .
\]
La transformación entera es
\[
 (m_1,m_2,n_1,n_2)\mapsto
 (n_2,-n_1,m_2-n_1,-m_1-n_2),\qquad
                            (a,b)\mapsto(-b,a-b).
\]
Preserva \(m_1n_1+m_2n_2\), tiene orden tres y,
en \(\rho=\omega\), multiplica \(p_R\) por \(\omega\)
y \(p_L\) por \(\omega^{-1}\), para cualquier \(\tau\).
Es la matriz \(M\) sobre los estados para
\(\mathcal Q_i^{-1}\): si al conjugar una corriente
por \(\mathcal Q_i\) ésta adquiere fase \(\omega\),
su valor propio en el estado \(\mathcal Q_i|p\rangle\)
adquiere \(\omega^{-1}\). En consecuencia
\(\mathcal Q_i\) actúa sobre los momentos por
\(M^{-1}\), y ambas elecciones generan el mismo
grupo de orden tres. Con la convención modular
\(\rho\mapsto-1/(\rho+1)\), la transformación de
\(a+\rho b\) es \(-(a+\rho b)/(\rho+1)\);
el signo selecciona el representante de orden tres
en vez del de orden seis. La
[construcción asimétrica de Blumenhagen y colaboradores](https://arxiv.org/abs/hep-th/0003024)
ofrece un control independiente de la interpretación
de una rotación de Kähler frente a una espacial.

La acción lineal no equivale a elegir todas las
fases de operadores torcidos. Dos levantamientos a
los exponenciales no torcidos que inducen la misma
acción de red sólo difieren en un carácter de la
red. Para un factor aislado se puede eliminar esa
diferencia por conjugación: \(1-M\) tiene determinante
9 y por ello induce un mapa sobreyectivo en el toro
de caracteres. Para el grupo conjunto
\(\widehat L\rtimes A\) no usamos esta observación como
prueba de la identificación de sus entrelazadores
torcidos ni de las fases simultáneas de todos los
generadores.

## 3. Qué deja fijo la deformación

El monomio Hesse en un trío es el producto de sus
tres quirales de momento \(+1\), es decir
\(x=y=J\). En la descripción libre es
\(\psi_L^+\psi_R^+\), y su superdescendiente
marginal es \(K_L K_R\) (más el conjugado).
Es invariante bajo el giro cuántico. Los otros dos
productos mixtos, \(K_LK_R^\dagger\) y su conjugado,
tienen caracteres no triviales. Las deformaciones
de corriente abeliana integran en el espacio de
Narain. En este marco, el generador permanece fijo
al variar \(\tau\) y fija \(\rho=\omega\); en
particular, **localmente** la deformación Hesse
del padre cambia la estructura compleja, no la
cámara de Kähler. Esta identificación local no
presupone una relación métrica entre el punto LG
y la cámara geométrica obtenida por variar el FI.

En un factor con giro cúbico no trivial, el suelo
NS interno tiene contribución de peso
\[
 \tfrac12\cdot\tfrac13\cdot\tfrac23
       +\tfrac12\bigl(\tfrac13\bigr)^2
       =\tfrac16
\]
en cada lado, sumando bosón complejo torcido y
fermión. Es un peso de vacío antes de proyectar,
no el oscilador físico \(1/6\) de la pata original.
Este dato y la acción entera proporcionan un modo
de buscar el transporte de las tres patas en el
orbifold toroidal. Todavía no prueban continuidad
del Yukawa, ni una teoría intrínsecamente 4D.

**Prueba reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_quantum_narain.
