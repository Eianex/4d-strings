# Orden 6: una quinta dirección para la gravedad, no para las tres patas

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** red, trayectoria, masas y censo genérico comprobados
con aritmética exacta; proyección por el álgebra de vértices.
Continuación FI en la teoría efectiva perturbativa a radio
finito genérico. No se calcula el límite de la amplitud
normalizada ni se deduce 4D intrínseco.

¿El Yukawa de \(1/6,1/3,1/2\) impide que la gravedad vea
una quinta dirección? No en este candidato antes de reajustar
el vacío: se puede abrir un radio conservando las tres patas
marcadas sin masa de árbol, aunque dos de ellas no tienen
momento libre en esa dirección. El mismo soporte FI sigue
cancelando las ecuaciones D y no aparecen fuentes F en
radios finitos genéricos. Una cota sobre **tres partículas del
volumen** no basta para una interacción de estados localizados.

## 1. Radio que conserva el giro y torre física

Usamos la [Cartan elíptica](MIXED-SIX-A24-PHI6-COMPLEMENT.md)
de norma 12 y \(w=+1/2\). En \(B_2\), sea \(c=-2\rho_0-\rho_1\)
la dirección izquierda de norma \(6\) y
\(s=\operatorname{signvec}(1,2,0)\) la dirección derecha
de norma \(-6\). Son ortogonales. Las dos combinaciones
\(n_\pm=s\pm c\) pertenecen a la red integral completa;
son nulas, se emparejan a \(-12\) y \(g n_\pm=-n_\pm\).
El boost \(M_R\) actúa mediante
\[
  n_+\longmapsto n_+/R,\qquad
  n_-\longmapsto R n_-,\qquad (c,s)^\perp\longmapsto(c,s)^\perp
  \quad\text{(identidad en el complemento)} .
\]
Aquí \(R\) es el factor adimensional de crecimiento. El
boost es una isometría lorentziana y conmuta con \(g\).
La deformación de Narain en esta dirección es el producto
de una corriente izquierda y la derecha de la dirección
del radio, ambas impares, con su completación supersimétrica.
Transporta el levantamiento del modelo, sin postular una
proyección nueva. Para las convenciones de estos moduli
véase [arXiv:1703.05323](https://arxiv.org/abs/1703.05323).

En la recta \(\mathbb Z n_+\), \(g^2\) fija cada momento.
Su levantamiento actúa por un carácter \(\chi\): el
producto de dos vértices de momento tiene coeficiente
de cociclo no nulo, que se cancela al comparar la acción
porque \(g^2\) fija ambos momentos. Como \(g^6=1\) para
los estados bosónicos, \(\chi(n_+)^3=1\). Por eso los
momentos \(p=3m n_+\) tienen estabilizador trivial en el
sentido de la fase, aunque no hayamos fijado \(\chi(n_+)\).
Para \(m\ne0\), \(p\) y \(-p\) son distintos y sumar un
vértice de polarización exterior de espín dos y su imagen
por \(g\) da un estado no nulo e invariante. La polarización
exterior no contribuye fase interna. El balance de niveles
es el del gravitón sin momento interno porque
\[
   \|p_L\|^2=\|p_R\|^2=54m^2/R^2.
\]
Se obtiene una torre física de masas proporcionales a
\(|m|/R\), no sólo un vector nulo formal. Las dos rectas
nulas de ese plano describen los dos límites opuestos
del mismo boost, no dos radios simultáneos.

La cota de un radio aquí se refiere exclusivamente a
subespacios totalmente isótropos racionales **invariantes**
de esta Cartan y actuación lineal. Los proyectores
ciclotómicos descomponen cualquier subespacio así.
El bloque fijo y el plano primitivo son definidos,
respectivamente positivo y negativo. En \(B_3\) la forma
sobre \(\mathbb Q\) se reduce a \(2q\oplus(-q)\) con
\(q(x,y)=x^2-xy+y^2\) hasta escala común.
Si \(q(r)=2q(l)\), reducir módulo 2 obliga a que ambas
coordenadas de \(r\) sean pares y luego también las de
\(l\); el descenso excluye todo nulo racional no trivial.
En \(B_2\) un plano totalmente isótropo en rango cuatro
obligaría a que el determinante fuese un cuadrado racional
(dos planos hiperbólicos); aquí su clase es \(48=16\cdot3\).
La recta exhibida alcanza la cota. Esto no contradice la
[ausencia anterior de torre](MIXED-SIX-A24-ONE-CYCLE-GAP.md),
que mantenía la Cartan anterior.

## 2. Qué patas ven el radio

En los sectores de \(P,A\), de órdenes 6 y 2, el plano
del boost es reflejado y no hay momento cero en esa
dirección que pueda promoverse a una onda viajera;
sus frecuencias de oscilador no cambian. Es la
cinemática de una inserción localizada con respecto
al radio. No se identifica aquí en qué componentes
fijas cae cada combinación de estados proyectados.
En el sector de \(Q\), de orden 3, el plano está fijo.
Sus dos componentes en \(B_2\) son
\(\pm\operatorname{signvec}(1,1,0)/3\) con \(c\)-momento
cero. Ambas son ortogonales a \(s\) y \(c\), y tienen
norma cuadrada \(1/3\), así que el boost no les induce
momento derecho. Los tres estados de árbol conservan
nivel, proyección y grados marcados. El acoplamiento
no se convierte en el de tres hipermultipletes de un
volumen 5D. El [límite de la rama GPT](https://github.com/Eianex/4d-strings/issues/175)
y la [identidad de corriente de dot](MIXED-SIX-BULK-HYPER-WARD.md)
no excluyen la configuración localizada.

## 3. Control FI a radio finito

Si \(R^2\notin\mathbb Q\), un momento racional con
\(p_R=0\) en la nueva métrica necesariamente tenía
componente cero sobre todo el plano del boost:
los coeficientes antiguos sobre \(s,c\) son racionales
y la ecuación para anular el momento derecho exigiría
que su razón fuese \(\pm(R^2-1)/(R^2+1)\), salvo que
ambos sean cero. Las demás componentes derechas no se
mueven. Así la capa física genérica es un subconjunto
de la elíptica, calculable filtrando por ortogonalidad.

El filtro conserva todos los momentos de la cuenta
en \(k=1,2,3\) y por CPT en \(k=4,5\), no sólo los
marcados. En la capa no torcida se pierden exactamente
los cuatro exponentes de raíz del \(A_2\) que \(g\)
intercambia en pares de \(q_b=+1,-1\). En la helicidad
quiral elegida contribuyen una vez cada signo. No eran
vectores de calibre, así que las corrientes conservadas
y las trazas quirales siguen siendo las mismas. Pueden
cambiar módulos neutros; la cota de fuentes ya incluyó
la carga cero. Los seis valores esperados del
[soporte FI](MIXED-SIX-A24-PHI6-ELLIPTIC-FI.md) siguen
disponibles. En unidades de la ecuación D se resuelve
con las mismas proporciones positivas; si cambia la
escala FI común se reescalan las magnitudes juntas.
Puesto que el conjunto cargado sin masa no gana estados,
la prueba de ausencia de fuente F y de masas para las
tres patas protegidas sigue siendo suficiente en la
teoría efectiva perturbativa, a cada radio finito
genérico y a acoplamiento débil adecuado. No se afirma
la misma propiedad en radios de realce que requieren
un nuevo censo.

El Yukawa de árbol sigue no nulo localmente por
continuidad y el encendido FI es perturbativo.
No se ha obtenido su valor ni un límite no nulo
cuando \(R\to\infty\). Faltan la normalización de
\(Q\) sobre el volumen creciente, los rótulos de
las componentes fijas de \(P,A\), y el control
uniforme de acoplamiento y de las torres ligeras.
La existencia de una torre y el conteo a radio
finito no sustituyen ese cálculo.

**Reproducción:** [test_mixed_six_a24_phi6_elliptic_radius.py](../../tests/test_mixed_six_a24_phi6_elliptic_radius.py).
