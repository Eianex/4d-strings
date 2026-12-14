# Orden 6: enrollamiento sin masa en el sector libre de orden tres

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
Estado: cota espectral y solución exacta del nivel de masa en
el orbifold heterótico toroidal, con proyección del centralizador.
Hipótesis: encaje estándar sin líneas de Wilson ni torsión discreta,
métrica producto y fondo antisimétrico nulo. No se calcula un Yukawa.

## Por qué un giro libre no equivale a un sector vacío

En la [familia afín](MIXED-SIX-MIRROR-AFFINE.md), con desplazamiento
transversal \(c\ne0\), la clase \(B=tz\) que necesita el canal mixto
no tiene lugar fijo. Eso excluye sus estados localizados geométricos,
pero la cuerda cerrada puede enrollarse mientras cruza el desplazamiento.
Aquí encontramos que su enrollamiento impone una brecha con radio
grande, pero no a todo radio: en este rayo de la métrica hay **un único
radio** donde la clase puede aportar estados sin masa, y un ejemplo
de esos estados supera la proyección. No es un estado localizado
del recuento de Hodge, ni se ha probado que se acople a las otras patas.

## Masa de una cuerda en el plano libre

Sea \(\omega=e^{2\pi i/3}\), \(\pi_E=1-\omega\),
\(p=1/\pi_E=(2+\omega)/3\) en el toro de Eisenstein. El giro \(B\)
tiene parte lineal \(\operatorname{diag}(\omega^2,1,\omega)\)
y la traslación de la coordenada libre, la **segunda**, es \(-c\).
Elegimos \(c=-p\); el otro signo sólo invierte enrollamiento y
momento. El otro desplazamiento, \(e\), sólo mueve las posiciones
de los centros rotados y no modifica las ecuaciones aquí. Se
corrige también la coordenada fija/libre en las notas anteriores;
los recuentos no cambian porque ambas coordenadas constantes eran
iguales en el cálculo de las tres inserciones.

Tomamos períodos \(2\pi R\) a 120 grados en el segundo toro,
con el mismo \(R\) en el primero para preservar el intercambio.
En base \(1,\omega\), la métrica adimensional es
\(H=\left(\begin{smallmatrix}1&-1/2\\-1/2&1\end{smallmatrix}\right)\).
Sea \(F\) un marco euclídeo tal que \(F^{\mathsf T}F=H\);
\(\alpha'\) fija la tensión \(1/(2\pi\alpha')\). En ese plano, sin
líneas de Wilson ni fondo antisimétrico, las contribuciones son
\[
 w\in (2/3,1/3)+\mathbb Z^2,\quad n\in\mathbb Z^2,\qquad
 k=\frac{F^{-\mathsf T}n}{R},\quad W=\frac{RFw}{\alpha'},
 \qquad p_L=k+W,\ p_R=k-W .
\]
\(w\) es el enrollamiento en las dos direcciones de período y \(n\)
el momento cuántico dual antes de proyectar por \(B\); la proyección
por las traslaciones de red sólo exige que \(n\) sea entero.
Las dos direcciones complejas rotadas no tienen momento continuo en
este sector. Sus posiciones torcidas son discretas y no añaden
energía clásica en ausencia de Wilson. La distancia mínima de
\(w\) al origen en la métrica \(H\) es \(1/\sqrt3\).

Para comparar las masas izquierda y derecha usamos la forma de
[Nilles et al., *The Orbifolder*, §2](https://arxiv.org/abs/1110.5229)
con la contribución \( \alpha' p_{L,R}^2/4 \) del plano libre.
En el sector derecho, la rotación es \(v=(0,-1/3,0,1/3)\)
(dirección de luz seguida de las tres internas), con energía
bosónica \(\delta c=2/9\). El menor peso fermiónico con la proyección
GSO usual es \((q+v)^2/2=5/18\): en NS, \(q\) tiene coordenadas
enteras con suma impar y se puede tomar \((0,1,0,0)\);
en R, dos componentes pueden tener módulo \(1/6\) y las otras
dos no bajan de \(1/2\), el mismo peso. Juntos suman \(1/2\),
que cancela el intercepto derecho. Los osciladores añaden peso
no negativo. Por tanto
\[
 M^2\ge |k-W|^2 ,
\]
y un estado sin masa tiene \(p_R=0\).

El encaje estándar usa la **misma** acción de \(SU(3)\) en el
primer \(E_8\) que en el tangente, no un levantamiento diferente
para los elementos del grupo. Para \(B\), conjugado en el Cartan
del subgrupo \(SU(3)\), equivale a \(V=\alpha/3\), donde
\(\alpha\) es una raíz de norma cuadrada 2. El segundo \(E_8\)
no se gira. Esta elección es el encaje estándar geométrico
tratado por [Fischer et al.](https://arxiv.org/abs/1304.7742).
Para \(P\) en la red gauge, el peso mínimo de \(P+V\) es
\(V^2/2=1/9\), alcanzado sólo por \(P=0\):
si \(P\ne0\), \(|P+V|\ge\sqrt2-\sqrt2/3>|V|\).
Por paridad e integralidad de la red, los demás pesos difieren
de \(1/9\) en tercios enteros. También los osciladores izquierdos
añaden tercios enteros no negativos. Así, con \(\ell\in\mathbb Z_{\ge0}\),
\[
 \frac{\alpha' M^2}{4}
 =\frac{\alpha' |k+W|^2}{4}-\frac23+\frac{\ell}{3}.
\]

Si \(\rho=|W|\), resulta la cota
\[
 M^2\ \ge\
 \left[\max\left(0,\frac{R}{\sqrt3\,\alpha'}-
                        \frac{2\sqrt3}{3R}\right)\right]^2.
\]
En efecto, para \(\rho^2\le2/(3\alpha')\) basta \(M^2\ge0\).
Para \(\rho^2>2/(3\alpha')\), descomponemos \(k=u\,W/\rho+k_\perp\);
el mínimo de
\(\max((u-\rho)^2,(u+\rho)^2-8/(3\alpha'))+|k_\perp|^2\)
está en \(u=2/(3\alpha'\rho)\), \(k_\perp=0\), donde coinciden
las dos cotas. El resultado crece con \(\rho\) y se sustituye
\(\rho\ge R/(\sqrt3\alpha')\). Es una cota para todo estado,
no un uso de Casimir de enrollamiento en un solo lado,
donde el momento podría cancelarlo.

## El único radio sin masa en el rayo elegido

Las dos ecuaciones de masa nula equivalen a
\[
 n=\frac{R^2}{\alpha'}Hw,\qquad
 \frac{R^2}{\alpha'}w^{\mathsf T}Hw=\frac{2-\ell}{3}.
\]
Como \(w\ne0\) y \(R>0\), sólo \(\ell=0,1\) son posibles.
Escribamos \((u,v_*)=2Hw\), que es integral en esta clase
de enrollamiento, y \(m=3w^{\mathsf T}Hw=u^2+uv_*+v_*^2>0\).
Entonces
\[
 \frac{R^2}{\alpha'}=\frac{2-\ell}{m},\qquad
 n=\frac{2-\ell}{2m}(u,v_*).
\]
Si \(\ell=0\), \(m\) divide a ambos enteros \(u,v_*\); la definición
de \(m\) fuerza \(m=1\). Si \(\ell=1\), \(2m\) divide a ambos,
lo que implicaría \(m\ge4m^2\), imposible. Por tanto
\(R^2=2\alpha'\) es la única posibilidad. Hay tres vectores de
enrollamiento mínimo en la clase elegida: son una sola órbita
bajo \(z\), que rota el plano libre por un tercio de vuelta.

Un representante tiene \(w=(2/3,1/3),\ n=(1,0),\ P=0\),
el \(q\) NS de arriba, y ningún oscilador adicional. A \(R^2=2\alpha'\)
resulta \(p_R=0\), \(\alpha'|p_L|^2/4=2/3\), y masas cero
en ambos lados. Para la proyección por \(B\), el momento suma
\(n\cdot w=2/3\bmod 1\). La fase interna en unidades de una
vuelta es \((P+V)\cdot V-(q+v)\cdot v=1/3\);
la fase de vacío \((V^2-v^2)/2\) se anula y el estado de
osciladores es el fondo (convenciones de proyección en
[Fischer, *Heterotic Orbifolds*](https://inspirehep.net/files/b7fac5d2abd015120296f7d6a258cd4f)).
Así la fase total es la identidad,
consistente con el nivel igual en ambos lados.
Un centro de las coordenadas rotadas se elige con fase propia
trivial bajo su elemento generador (sin torsión discreta).
El centralizador de \(B\) en el grupo de punto es
\(\langle B,z\rangle\cong C_3^2\). En el subsector \(B\)-invariante,
\(z\) actúa con orden tres y permuta tres enrollamientos distintos.
La suma de la órbita completa, con sus fases de transporte,
es invariante y no se anula porque los enrollamientos son ortogonales.
Ésta es la proyección usual del estado de una clase de conjugación;
para la clase conjugada se transporta por \(A\). No deducimos
multiplicidades ni cargas del espectro completo.

**Alcance.** La brecha y el radio único son del rayo factorizado
sin fondo antisimétrico ni Wilson, en el encaje estándar indicado.
El estado es de enrollamiento, no una unidad de componente fija.
Su aparición no comprueba un cúbico físico, un oscilador fraccionario
concreto, ni cuatro dimensiones intrínsecas. La prueba siguiente
sería verificar la conservación afín y los vértices de las otras
dos patas a ese radio.
[Certificados de pesos, proyección y radio](../../tests/test_mixed_six_mirror_free_winding.py).
