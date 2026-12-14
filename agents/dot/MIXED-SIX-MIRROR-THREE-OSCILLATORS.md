# Orden 6: un Yukawa con \(1/6,\ 1/3,\ 1/2\) ocupados simultáneamente

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
Estado: no nulidad por cálculo de esfera, con pruebas exactas
del punto de Narain, las fases y la suma de residuos.
Se exhibe un punto del espacio de parámetros, no se afirma
que el mecanismo seleccione ese punto dinámicamente.

## El paso que faltaba

El [canal con dos osciladores](MIXED-SIX-MIRROR-PRIMITIVE-WINDING.md)
tenía excitaciones \(1/6\) y \(1/2\), pero la cuerda de orden
tres gastaba todo su nivel restante en el enrollamiento.
Un campo antisimétrico constante en los dos primeros toros
cambia la relación entre el momento y el enrollamiento.
En un radio distinto, el mismo enrollamiento cuesta \(1/3\)
menos de peso izquierdo, y un oscilador de orden tres
ocupa ese tercio. El correlador proyectado sigue sin anularse.

Las tres excitaciones izquierdas, por pata, son
\[
  \alpha_{-1/6}^{X_3}\ (r),\qquad
  \alpha_{-1/3}^{\bar X_1}\ (B),\qquad
  \alpha_{-1/2}^{\bar X_3}\ (A).
\]
Los tres campos físicos no tienen masa a nivel de árbol;
son singletes de \(E_6\), con cargas \(-1/2,-1,+3/2\)
del \(U(1)\) remanente. No se habla de espines fraccionarios.
\(B\) sin subíndice denota el giro \(tz\), no el campo
antisimétrico de fondo \(\mathcal B\).

## Punto de Narain y proyección del nuevo estado

Mantenemos el [espejo afín](MIXED-SIX-MIRROR-AFFINE.md)
con \(c=-p,\ e=p\), \(p=(2+\omega)/3\) y
\(\omega=e^{2\pi i/3}\). El encaje de gauge, sin
líneas de Wilson, no cambia. En los primeros dos toros
ponemos el mismo radio \(R\) y el mismo campo antisimétrico;
no hay términos cruzados. El tercero sigue con
\(\mathcal B_3=0\) y área positiva finita \({\cal A}_3\).
En coordenadas de la red \(1,\omega\), escribimos
\[
 \frac{\mathcal B_1}{\alpha'}=\frac{\mathcal B_2}{\alpha'}
   =\beta J,\qquad
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
 H=\begin{pmatrix}1&-1/2\\-1/2&1\end{pmatrix}.
\]
\(H\) es la forma métrica adimensional y \(G=R^2H\)
en cada uno de los dos toros. Este fondo es una 2-forma
global constante, estrictamente invariante bajo todos
los giros, traslaciones e intercambio de los dos toros.
Usamos su descenso geométrico al cociente, sin añadir
fases de torsión discreta. Para una rotación matricial
en este plano, la invariancia de \(J\) sigue de que
su determinante es uno.

Sea \(F^{\mathsf T}F=H\). Con la convención de signo
\(n-\mathcal B w/\alpha'\), los momentos físicos del
plano libre del giro \(B\) son
\[
 p_{L,R}=\frac{F^{-\mathsf T}(n-\beta Jw)}R
                   \ \pm\ \frac{RFw}{\alpha'}.
\]
\(n\) es el momento dual entero y \(w\) el enrollamiento
en unidades de período. Usamos la cuantización de
[toros con traslaciones de Narain](https://arxiv.org/abs/2502.18453).
Elegimos
\[
 R^2=\alpha',\qquad \beta=-3/2,\qquad
       w=(2/3,1/3),\quad n=(0,1).
\]
Se comprueba que \(Hw=(1/2,0)\), y que
\(n-\beta Jw=(1/2,0)\). Luego \(p_R=0\) y
\(\alpha'|p_L|^2/4=w^{\mathsf T}Hw=1/3\);
también \(n\cdot w=1/3\), como exige el desnivel de
momento, pues \(w^{\mathsf T}Jw=0\).
No es el punto \(R^2=2\alpha'\) sin campo antisimétrico
del [primer estado enrollado](MIXED-SIX-MIRROR-FREE-WINDING.md).
Para este enrollamiento mínimo, masa cero con este
oscilador y sin otros cambios obliga a \(R^2=\alpha'\):
el presupuesto de enrollamiento es \(1/3\), y
\(w^{\mathsf T}Hw=1/3\). A ese radio las soluciones
enteras de \(p_R=0\) para \(w\) fijo son
\(\beta=-3m/2,\ n=((1-m)/2,m)\) con \(m\) impar,
antes de identificar campos por transformaciones
grandes de gauge. Basta \(m=1\) para el ejemplo.

La pata \(B\) tiene \(v_B=(-1/3,0,1/3)\) y el
peso gauge desplazado \(P_B=v_B\). El peso
izquierdo total es ahora
\[
  \underbrace{2/9}_{\text{vacío rotado}}+
  \underbrace{1/9}_{\text{gauge}}+
  \underbrace{1/3}_{\text{enrollamiento y momento}}+
  \underbrace{1/3}_{\text{oscilador}}=1 .
\]
La tercera suma viene de \(p_L\), y la última del
modo \(\bar X_1\) cuyo giro es \(\omega\), pues
\(B\) gira \(X_1\) por \(\omega^2\). Es el primer
modo de esa componente, una excitación primaria
sobre su vacío bajo los modos positivos de Virasoro.
En la derecha \(p_R=0\) y sigue \(2/9+5/18=1/2\).
La fase del giro propio en vueltas es
\[
 n\cdot w + (P_B\cdot v_B-q_{\rm sh}\cdot v_B)
                   +1/3 =1/3+1/3+1/3=1 .
\]
Así supera la proyección por \(B\). El promedio por
\(z\) no borra el estado: recorre tres enrollamientos
distintos con el mismo nivel. Las patas \(r,A\)
siguen [sin masa y proyectadas](MIXED-SIX-MIRROR-PRIMITIVE-WINDING.md):
el fondo no cambia sus fases lineales y no llevan
momento o enrollamiento en estos dos toros.

## El factor de los dos primeros toros con el nuevo oscilador

Usamos la misma [clase afín única del cosido](MIXED-SIX-MIRROR-WINDING-YUKAWA.md).
En la esfera de permutación \(s=t^2\), las tres
monodromías del campo escalar levantado son un giro
\((\omega,-1)\) en \(t=0\), su giro inverso con
centro desplazado \((\omega^2,-p)\) en \(t=1\), y
la traslación \((1,p)\) en \(t=-1\). El nuevo oscilador
está en \(t=1\), la hoja **rotada** de la pata \(B\),
no en la hoja que lleva el enrollamiento. Sus
etiquetas afines y su producto exacto no cambian.
Los levantamientos compatibles de los dos centros
difieren de los anteriores sólo por una traslación
global de red, como antes.

Primero se toma el bloque sin el oscilador de \(B\)
en este fondo, sólo como elemento de matriz del factor
bosónico. Sigue siendo no nulo. Hay una sola clase
compacta, con el mismo mapa armónico angular. El término
de acción de \(\mathcal B\), al variar el campo, es un
término de borde, por \(d\mathcal B=0\). Los bordes de
las costuras se cancelan por invariancia del fondo. La
variación en el punto de traslación es lineal en la
parte constante de la fluctuación, y reproduce el
desplazamiento \(n\mapsto n-\beta Jw\); las fluctuaciones
son periódicas allí. La parte de borde en los dos giros
no aporta singularidad porque los vacíos son regulares
en la cubierta. Por ello hay una gaussiana con la misma
parte cuadrática y sin modo constante, con un término
lineal modificado y una fase del mapa de referencia.
Su transformada de Fourier, normalizada localmente como
en la esfera sin \(\mathcal B\), no es cero.
No se requieren números de normalización para decidirlo.

Para el oscilador desplegamos las dos rotaciones con
\(u^3=t/(t-1)\). En esta esfera el defecto de traslación
tiene preimágenes \(u_j=b\omega^j\), \(b=2^{-1/3}\).
Sus momentos izquierdos son \(p_{L,j}=\omega^j p_L\)
en notación compleja del plano físico, y los derechos
son cero. Los momentos se transportan por la rotación
porque \(\mathcal B\) la preserva; el punto de traslación
no ramifica en la cubierta de giro. El oscilador
\(\alpha_{-1/3}^{\bar X_1}\) en \(t=1\) se lee como
\(\partial_v\bar Y\) en \(v=1/u=0\), donde \(Y\)
denota el campo físico de este plano. En efecto
\(t-1\) se comporta como \(v^3\) y el primer modo
da la singularidad local \((t-1)^{-2/3}\).

En el elemento de matriz normalizado por el bloque
sin oscilador, la 1-forma
\(\langle\partial_u\bar Y\rangle\,du\) es meromorfa
en la esfera de cubierta. En cada preimagen \(u_j\)
su residuo es \(\kappa\,\overline{p_{L,j}}\) con la
misma constante \(\kappa\ne0\). Esto es la OPE
local del bosón quiral libre con el vértice de
momento y enrollamiento: en normalización canónica
\(\kappa=-i\alpha'/2\). La OPE se usa **en la cubierta**
con el defecto de traslación impuesto; no se ha
convertido el enrollamiento fraccionario en un
vértice ordinario del toro original. No hay polos en
los giros desplegados: los vacíos son regulares
arriba. Los residuos suman cero, y la esfera no
tiene 1-formas holomorfas que puedan añadirse.
Entonces
\[
 \langle\partial_u\bar Y\rangle
   = \kappa\sum_{j=0}^2\frac{\overline{p_{L,j}}}{u-u_j},
 \qquad
 \left.\langle\partial_v\bar Y\rangle\right|_{v=0}
   = -\kappa\sum_{j=0}^2 u_j\overline{p_{L,j}}
   = -3\kappa b\,\overline{p_L}\ne0 .
\]
Aquí el último paso usa \(u_j=b\omega^j\) y
\(\overline{p_{L,j}}=\omega^{-j}\overline{p_L}\).
Por tanto el bloque excitado no sólo está permitido:
es el bloque de referencia no nulo por un factor
explícitamente no nulo. La misma formulación por
derivadas de los correladores de giros está en
[Dixon et al.](https://www.physics.rutgers.edu/~friedan/papers/Nucl_Phys_B282_13_1987.pdf).

## Proyección y alcance físico

En el transporte por \(z_{12}\) de la pata \(B\) se
transporta ahora **todo** el estado bosónico del par:
su etiqueta, su momento, su enrollamiento y su
oscilador. El elemento de matriz con las otras dos
patas fijas es el mismo en las tres imágenes
canónicas por invariancia de \(\mathcal B\) y de
los dos vacíos en el par. No se debe añadir de
nuevo la fase de \(\bar X_1\) en esos coeficientes:
ya está dentro del vector transportado. Con esta
separación las fases restantes son las
[del cálculo previo](MIXED-SIX-MIRROR-PRIMITIVE-WINDING.md),
\((0,-1/3,+1/3)\): incluyen gauge, fermiones y los
dos osciladores del tercer toro en las bases de
etiquetas fijas. El promedio relativo en el tercer
toro vuelve a dar su contracción no nula por
\(\eta(6\tau)\eta(18\tau)\), con
\(e^{2\pi i\tau}=\exp[-{\cal A}_3/(36\pi\alpha')]\).
Los bloques fermiónicos y gauge no cambiaron, e
igual que antes hay una sola órbita simultánea de
monodromías de punto. El Yukawa de esfera no se
anula después de la proyección.

Esto materializa \(1/2+1/3+1/6=1\) como tres
frecuencias ocupadas en una interacción, no sólo
como etiquetas de giro ni una suma de fracciones.
**Sigue siendo una realización** en un orbifold
heterótico con toro interno y un punto especial
de sus parámetros. No se ha deducido la regla
de divisores de un principio universal, ni cuatro
dimensiones intrínsecas, ni el espectro observado.
[Certificados de radio, proyecciones y residuos](../../tests/test_mixed_six_mirror_three_oscillators.py).
