# Orden 6: un Yukawa heterótico no nulo con una pata enrollada

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
Estado: cálculo de esfera por cosido gaussiano de un canal
físico, con pruebas exactas de la parte afín. Se demuestra
no nulidad, no un valor canónicamente normalizado.

## Resultado y alcance

En el espejo afín con \(c=-p,\ e=p\), métrica producto,
\(R^2=2\alpha'\) en los primeros dos toros, área finita
positiva \({\cal A}_3\) en el tercero, encaje estándar
y sin Wilson, campo antisimétrico ni torsión discreta,
el canal no conmutante 6–3–2 tiene un Yukawa no nulo:
\[
  \mathbf{27}_{1/2}\;\mathbf{1}_{-1}\;
  \overline{\mathbf{27}}_{1/2}.
\]
Las dos patas de materia son localizadas, y la de
orden 3 es un singlete sin masa de enrollamiento.
La misma elección de clases con \(e=0\) se anula
por interferencia. No se ha usado un oscilador
\(1/6\) explícito en esta terna ni se demuestra
un origen intrínseco de cuatro dimensiones.

Usamos los [vértices proyectados y bloques fermiónicos](MIXED-SIX-MIRROR-WINDING-SEWING.md)
y el [cálculo de fases y del tercer toro](MIXED-SIX-MIRROR-WINDING-PROJECTION.md).
Aquí se cierra el factor bosónico \(D_{12}\) de los dos
primeros toros: el enrollamiento es fraccionario en el toro
original y nunca se lo sustituye por un vértice ordinario
sin defecto. Los dos métodos relevantes son el
[cosido de permutaciones de Lunin–Mathur](https://arxiv.org/abs/hep-th/0006196)
y la [integral gaussiana con monodromías de Dixon et al.](https://www.physics.rutgers.edu/~friedan/papers/Nucl_Phys_B282_13_1987.pdf).

## El problema compacto en una sola coordenada

Ponemos \(r=0,B=1,A=\infty\) en la esfera de inserciones.
Los dos primeros campos se intercambian en \(r,A\); la
cubierta de permutación es \(s=t^2\), donde \(s\) es la
coordenada de la esfera original. En la cubierta hay una
sola coordenada de toro \(X\in E=\mathbb C/\Lambda\),
\(\Lambda=\mathbb Z[\omega]\),
\(\omega=e^{2\pi i/3}\), \(p=(1-\omega)^{-1}=(2+\omega)/3\).
En \(A\) no hay inserción bosónica en esa cubierta: el
intercambio al cuadrado es la identidad, y la pata es el
vacío de momento y enrollamiento cero de la diagonal.
Indicamos aquí sólo el par de toros; \(e\) no entra en él.

En la hoja de \(X_1\) la vuelta doble alrededor de \(r\)
actúa por \(r^2\). En \(B\) la hoja de \(X_1\) rota, y la
de \(X_2\) traslada. Como \(A\) sólo intercambia estas
coordenadas sin rotación ni traslación adicional, usamos su
costura para identificar la hoja de \(X_2\) con \(X_1\).
Los tres levantamientos al plano universal del toro,
con el orden de lazos compatible, son
\[
  \mathsf R=(\omega,-1)\ (t=0),\qquad
  \mathsf S=(\omega^2,-p)\ (t=1),\qquad
  \mathsf T=(1,p)\ (t=-1).
\]
Un par \((L,v)\) denota \(X\mapsto LX+v\). En concreto,
\((\omega-1)p=-1\) sale de aplicar \(r\) dos veces a \(X_1\).
Como \(\omega p=p-1\), el producto
\(\mathsf R\mathsf S\mathsf T=1\) es **exacto**. Los centros
de \(\mathsf R,\mathsf S\) son \(-p\) y \(-p/(1-\omega^2)\).
En \(t=-1\) se impone el enrollamiento \(p\) y el estado
de momento entero \(n=(1,0)\), no una tercera rotación.

### Hay una sola clase compacta, no una suma oscilante

Los dos centros físicos están especificados módulo \(\Lambda\),
por lo que podemos cambiar los centros levantados por
\(\ell_R,\ell_S\in\Lambda\). El enrollamiento de la inserción
\(\mathsf T\), en cambio, está fijado como **vector**, no sólo
por su clase módulo \(\Lambda\). El producto de los
levantamientos cambia en \((1-\omega)(\ell_R-\ell_S)\).
Así que son compatibles sólo si \(\ell_R=\ell_S\), un
cambio global de levantamiento del mapa al plano.

Esto basta para agotar las clases: en la esfera con las
tres perforaciones todo lazo es palabra en los lazos locales
con su única relación de producto. Una vez fijadas sus
acciones afines en el levantamiento, la diferencia entre
dos campos es una sección real con monodromía lineal, no
otro mapa que se pueda enrollar. En particular, el cociente
compacto no introduce una suma adicional de períodos. Un
desplazamiento global de levantamiento tampoco cambia la
fase del momento, pues \(n\cdot\Lambda\) es entero en
coordenadas duales. Esto es más fuerte que comprobar
sólo la regla del producto en el toro.

### Una configuración armónica con los tres rótulos

Para desplegar las dos rotaciones, tomamos
\(u^3=t/(t-1)\). La nueva esfera ramifica en \(t=0,1\);
las tres preimágenes de la traslación son
\(u_j=2^{-1/3}\omega^j\), \(j=0,1,2\). Sus enrollamientos
son \(w_j=\omega^j p\), que suman cero como vectores en
el plano. Cerca de \(u=0\) usamos las ramas de logaritmo
que se anulan allí y escribimos
\[
  X_{\rm cl}(u)=-p+
     \frac{1}{2\pi}\sum_{j=0}^2
       w_j\,\operatorname{Im}\log(1-u/u_j).
\]
Es armónico fuera de los tres puntos. El giro de la
cubierta \(u\mapsto\omega u\) multiplica \(X_{\rm cl}+p\)
por \(\omega\) en la rama cercana al origen y reproduce
\(\mathsf R\). La vuelta en \(u_0\) produce el salto \(p\).
Al infinito, los términos que dependen del ángulo común
se cancelan porque \(\sum w_j=0\). Por la semirrecta real,
esquivando \(u_0\) por debajo, los tres ángulos límite son
\((\pi,\pi/3,-\pi/3)\). El valor límite vale
\[
 -p+\frac12 p+\frac16(\omega-\omega^2)p
   =-p+p^2=-\frac{p}{1-\omega^2}.
\]
Es precisamente el centro de \(\mathsf S\) en la rama
correspondiente. No hay singularidad adicional en \(A\).
La configuración sólo tiene la divergencia local esperada
en el vértice de enrollamiento, no una divergencia de
períodos o de los centros rotados.

## El elemento de matriz gaussiano no puede anularse

En la vecindad de \(t=-1\) la derivada de la monodromía es
la identidad. En una circunferencia de radio pequeño,
el estado de enrollamiento \(p\), momento \(n\) y sin
osciladores adicionales es: imponer el salto \(p\) y
ponderar la parte periódica constante por su onda plana
\(e^{2\pi i n\cdot X_{\rm reg}}\). Aquí \(X_{\rm reg}\) es
el promedio de las dos coordenadas reales de red tras
restar el enrollamiento angular en un corte fijo. Esto
sigue de cuantizar el bosón en el cilindro en el sector
de traslación, donde los osciladores tienen modos enteros
y el momento conjugado a la parte constante es \(n\).
Un cociclo de vértice fija una fase de módulo uno en este
corte; no añade otra suma de clases.

Al restar \(X_{\rm cl}\) se integra una fluctuación real
con monodromía lineal homogénea, con la misma condición de
vacío en los dos puntos de giro. No hay modo constante:
una constante tendría que ser fija por \(\omega\) como
vector real. El término cruzado de la acción se anula al
integrar por partes en el límite de discos pequeños:
en el defecto, la parte singular de \(X_{\rm cl}\) es
angular y no tiene derivada normal radial; en los giros
la configuración es regular en la cubierta. A radio de
regulación positivo, la integral de la onda plana de
momento multiplicada por la medida gaussiana es, salvo
su determinante, la transformada de Fourier de una
gaussiana. En forma esquemática,
\[
 D_{12}
 = J\,\exp\!\left[
   -S_{\rm ren}(X_{\rm cl})
   +2\pi i n\cdot X_{{\rm cl},{\rm reg}}
   -2\pi^2 n^{\mathsf T}G_{\rm ren}n
   \right].
\]
\(G_{\rm ren}\) es la covarianza regularizada de los
promedios de red y \(J\ne0\) recoge el determinante de los
vacíos, las coordenadas de la cubierta y el cociclo.
No se necesita conocer estos valores para la no nulidad.
Al retirar la regulación, el logaritmo del enrollamiento
se resta con la normalización del estado de enrollamiento
en el cilindro, y el de \(G\) se resta por la normalización
de la onda de momento. Localmente son los logaritmos
ordinarios del bosón sin rotación, pues allí la fluctuación
es periódica. Las diferencias restantes son finitas:
\(X_{\rm cl}\) tiene sólo los saltos locales exhibidos,
el Green de un operador elíptico sin modo cero tiene una
parte regular en el punto de traslación, y los vacíos
rotados se normalizan por sus correladores de dos puntos.
No se ha tomado ningún límite de gran radio para el par
de toros.

El cálculo contiene una sola clase compacta para este
representante. Luego no hay un segundo término con fase
opuesta que pueda anular el exponencial. Introducir luego
el promedio de centralizador no cambia esta conclusión
sobre \(D_{12}\): el transporte por \(z_{12}\) fue
[separado de la proyección del tercer toro](MIXED-SIX-MIRROR-WINDING-PROJECTION.md).

## El correlador proyectado

Las tres clases ordenadas de punto tienen seis ternas
con producto uno, que forman **una** órbita de
conjugación simultánea, con centralizador común
\(\langle z\rangle\). En un orbifold sin torsión estas
ternas son reetiquetados del mismo correlador de los
vértices proyectados, no seis fases independientes.
En el sector de representante fijo, la proyección de
los lugares de \(B,A\) aporta justamente la serie del
tercer toro ya calculada con sus fases de centralizador.
Las partes \(E_6\), gauge fermiónica y derecha son las
[no nulas del cosido](MIXED-SIX-MIRROR-WINDING-SEWING.md);
pueden escogerse dos espinores externos con contracción
no nula para extraer el coeficiente de Yukawa.

Con \(x=\exp[-{\cal A}_3/(36\pi\alpha')]\), la dependencia
de ese factor de área es
\(x\prod_{m\ge1}(1-x^{6m})(1-x^{18m})\), no nula a área
finita. Así el correlador de esfera para \(e=p\) no se
anula. Para \(e=0\), los tres términos iguales del tercer
toro llevan fases \(1,\omega,\omega^2\) y el mismo
cosido no evita la cancelación.

**Siguiente límite.** El estado de orden seis usado aquí
satura el nivel sin oscilador explícito. El resultado
prueba una interacción física entre los sectores de
órdenes 6, 3 y 2, no que sea producida precisamente por
la excitación \(1/6\), ni que las cuatro dimensiones
exteriores se deduzcan sin el toro interno.
[Certificados de producto afín y centros](../../tests/test_mixed_six_mirror_winding_yukawa.py).
