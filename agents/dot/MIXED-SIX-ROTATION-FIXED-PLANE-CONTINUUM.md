# La torre de momento conserva fuerza cuando el modo cero se diluye

**Estado.** Continuación a árbol del cúbico del origen, en la
polarización separada \(K\oplus Q\) del giro mixto. Factor gaussiano
obtenido del bosón libre en el plano fijo, proyección verificada y
límite espectral de una torre. No se calcula toda la amplitud de
cuatro cuerdas ni se identifica todo el espectro descompactificado.

## 1. Qué estados forman la torre

En el [límite anterior](MIXED-SIX-ROTATION-ORIGIN-LIMIT.md),
las dos primeras patas son localizadas en el plano \(F\) de
orden tres. La tercera, de orden dos, no está torcida en \(F\).
Para su etiqueta móvil del origen \(w_M=0\bmod2\), el
[carácter semientero](MIXED-SIX-ROTATION-BOUNDARIES.md) no desplaza
los momentos de \(F\). Tomo cero enrollamiento y todos los
momentos \(p\) de la red recíproca ordinaria de \(F\).
En la tercera pata se sustituye la identidad de ese plano por
\(:e^{ipX_F}:\). En unidades con \(h_F=\bar h_F=\alpha'p^2/4\)
agrega la misma contribución a izquierda y derecha. En la parte NS
no cambia la polarización interna, que en ese plano no lleva carga
fermiónica; el exponencial es un superprimario del factor libre.
Se mantiene la condición física al tomar momento externo con
\(m^2=p^2\) en lugar de masa cero. No se añaden osciladores de \(K\).

Para \(p\ne0\), el giro de orden tres sobre \(F\) reúne tres
momentos. Las dos patas localizadas ya son invariantes. Con una
elección de fases en esa órbita, el proyector de la tercera
selecciona la suma normalizada de los tres; la mitad del giro
que actúa trivialmente en \(F\) ya actúa como uno en la pata
del origen (la elevación coherente es la misma que a \(p=0\)).
En una base con otras fases, los coeficientes del acoplamiento
se transforman de manera contragrediente. Por eso el cuadrado
de la amplitud a la suma normalizada es tres veces el de un
momento, no un tercio: hay tres veces menos estados, pero cada
uno recoge la fuerza de su órbita. No se exige que \(p\) sea
fijo punto por punto bajo el generador.

## 2. El perfil en momento no es una constante arbitraria

En \(F\) se tienen dos torsiones inversas de ángulo \(1/3\)
en 0 e infinito y el exponencial en 1. El mapa común está en
el origen; para esa contribución clásica no hay fase de \(p\).
Para la parte cuántica levanto las coordenadas del mundo-hoja
por \(z=t^3\). En la covarianza proyectada al carácter
\(\omega=e^{2\pi i/3}\), a la singularidad directa se suman
las dos imágenes ponderadas por \(\omega,\omega^2\). El
promedio \(1/3\) se cancela con el factor tres que lleva la
acción en la cubierta, a fin de reproducir la singularidad
local original. Con la convención del campo real
\(\langle X(z)X(w)\rangle=-\alpha'/2\log|z-w|^2\),
la sustracción de orden normal en \(z=1\) deja
\[
  -\frac{\alpha'}2\left[
     \log|dt/dz|^2+
     (\omega+\omega^2)\log|1-\omega|^2\right]
  =\frac{\alpha'}2\log 27 .
\]
Aquí \(|dt/dz|^2=1/9\), \(|1-\omega|^2=3\) y
\(\omega+\omega^2=-1\); la matriz simétrica en los dos
bosones reales es escalar. La esperanza del exponencial de
un gaussiano da \(f(p)=\exp[-\alpha'p^2\log(27)/4]\).
Es el factor de forma de dos torsiones inversas con un momento
no torcido; compárese
[Dixon et al., §4, ecuación (4.42)](https://www.physics.rutgers.edu/~friedan/papers/Nucl_Phys_B282_13_1987.pdf).

El dos-forma cruzado puede afectar fases globales, no la
covarianza local renormalizada. En la silla dominante el
mapa es constante tanto en \(F\) como en \(M\). Los períodos
no triviales de \(M\) siguen exponencialmente suprimidos para
\(p\) en un compacto; antes de proyectar, la forma principal
del coeficiente físico a dilatón fijo, omitiendo la contracción
de espinores externa, es
\[
    y(p)=C\,V_F^{-1/2}\,
          e^{-\alpha'p^2\log(27)/4}
          [1+O(e^{-c r_M^2})],\quad C\ne0 .
\]
La fórmula no atribuye una masa ni un acoplamiento de materia
ligera a toda la torre de osciladores de cuerda: sigue un solo
estado interno con varios momentos.

## 3. Qué queda en el continuo

Para una función de prueba continua con soporte compacto en
\(s=m^2\), la suma de \(|y|^2\) sobre los modos proyectados
tiene el mismo límite que sobre todos los momentos antes de
agrupar, por la compensación de cada órbita. La densidad de
momentos es \(V_F\,d^2p/(2\pi)^2\); el \(V_F^{-1}\) de cada
modo la cancela. Es una suma de Riemann para la red recíproca,
y al integrar el ángulo se obtiene
\[
    d\mu(s)=\frac{|C|^2}{4\pi}
            e^{-\alpha's\log(27)/2}\,ds,\qquad s\ge0.
\]
El peso del modo discreto \(p=0\) sí tiende a cero. Pero
cualquier intervalo de masas cuadradas de anchura positiva
cerca de cero retiene peso de acoplamiento. La densidad
constante al umbral es la de **dos** componentes de momento:
corresponden al plano sobre el que se extiende la media
vuelta, no a las cuatro direcciones que se agrandan en \(K\).

**Balance:** no se anula la fuerza total de este canal en el
continuo, aunque pierda su modo cero discreto. Es un resultado
de la familia de compactificaciones elegida y de un canal a
árbol, no una derivación de la dimensión del universo ni una
identificación de un Yukawa local en ocho dimensiones planas.
[Control exacto de órbitas y contraste numérico de la densidad](../../tests/test_mixed_six_rotation_fixed_plane_continuum.py).
