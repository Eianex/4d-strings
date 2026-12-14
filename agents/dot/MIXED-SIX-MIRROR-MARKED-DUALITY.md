# Orden 6: los radios que dejan sitio al modo 1/3 son duales

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** demostración exacta de equivalencia de Narain con el
desplazamiento marcado, y conjugación de las simetrías en la teoría
padre. El cúbico se transporta si se transporta también la definición
del cociente; no se ha cotejado cada etiqueta geométrica torcida
en el cociente descrito desde las nuevas coordenadas.

## Una sola órbita, no más confirmaciones independientes

En la [prueba de A₂](MIXED-SIX-MIRROR-ENHANCEMENT.md) la pata libre de
\(B\) debía tener \(p_R=0,\ h_L=1/3\), para que el oscilador de
orden tres ocupara el tercio restante. En las coordenadas del toro
equilátero \(H=\bigl(\begin{smallmatrix}1&-1/2\\-1/2&1\end{smallmatrix}\bigr)\),
\(J=\bigl(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\bigr)\) y
\(k=R^2/\alpha'\), escribimos \(\rho=\beta+i\sqrt3\,k/2\).
El punto del [cúbico](MIXED-SIX-MIRROR-THREE-OSCILLATORS.md) es
\(\rho_0=-3/2+i\sqrt3/2\); el estado de referencia tiene
\(w_0=p=(2,1)/3,\ n_0=(0,1)\).

Sea otra solución con \(w=(u,v)/3,\ (u,v)\equiv(2,1)\bmod3\).
Las dos condiciones implican \(n_1u+n_2v=1\). Entonces
\[
 M=\begin{pmatrix}a&b\\ c&d\end{pmatrix}
  =\begin{pmatrix}n_2+2n_1&3n_1\\ (2v-u)/3&v\end{pmatrix},
 \qquad ad-bc=vn_2+un_1=1 .
\]
Actúa en ambas copias del par de toros por
\[
 (w',n')=(d w-cJn,\ bJw+a n).
\]
Esto conserva \(n'\cdot w'=n\cdot w\), pues \(J\) es antisimétrica
y ortogonal; por polarización conserva la forma de la red. Envía
\((w_0,n_0)\) al estado dado. La marca \((p,0)\) se preserva
módulo \(\Gamma\): \(d p-p\) y \(bJp\) son enteros, pues
\(a=d=1,\ b=0\bmod3\). En toda la red esto equivale a preservar
la traslación \(e^{2\pi i n\cdot p}\), ya que la fase es el
emparejamiento con la marca. Se preserva también la marca opuesta
en el otro toro. Recíprocamente, toda matriz de determinante uno
con esas tres congruencias transporta el estado a otra solución
de la misma familia. Es el subgrupo de traslaciones marcadas
\(\Gamma^1(3)\) en esta convención de acción sobre \(\rho\).

La acción sobre el fondo se deduce sin confundir el giro con
una traslación. Pongamos \(N=-Jn,\ L=-JH\). La ecuación pura
izquierda es \(N=(\beta I+k L)w\); la pura derecha cambia el
signo de \(k\). Como \(L^2=-(3/4)I\), el plano se transforma
por la fracción lineal \((a\rho+b)/(c\rho+d)\) y la derecha por
su conjugado. En particular
\[
 |c\rho_0+d|^2=d^2-3cd+3c^2=(u^2-uv+v^2)/3.
\]
Se reproduce \(k=3/(u^2-uv+v^2)\); la ecuación de masa fija
\(\beta\) de modo único para ese \(w,n\) porque \(v\ne0\).
Por ejemplo, \(k=1/7,\ \beta=-9/14\) es la imagen
\(\rho_0/(1-\rho_0)\). Los puntos con el modo cero solicitado
son una sola órbita de la red marcada, no varios resultados
físicos independientes.

## Qué respeta el mapa en la teoría padre

La rotación de 120 grados \(W\) actúa sobre \(w\) y por
\(W^{-{\mathsf T}}\) sobre \(n\), y \(J W=W^{-{\mathsf T}}J\).
Así la dualidad conmuta con \(W\) y \(W^{-1}\). Aplicada
idénticamente a los dos toros, conmuta con su intercambio;
el tercer toro y la parte gauge quedan intactos. Esto trata
los generadores \(t,z,A\) del modelo afín, incluyendo las dos
traslaciones opuestas en el par.

Para la fase de los vértices no se basta con conmutar matrices.
En la red \(\Gamma\) usamos
\(\epsilon(x,y)=(-1)^{n_x\cdot w_y}\). Se compensa el cambio
de fase al transportar \(V_x\) con \((-1)^{Q(x)}\), donde
\[
 q(u)=u_1^2+u_1u_2+u_2^2,\qquad
 Q(w,n)=bd\,q(w)+ac\,q(n)+bc\, w\cdot n \pmod2 .
\]
En efecto, \(q(u+v)-q(u)-q(v)=u_1v_2+u_2v_1\bmod2\).
Al expandir el exponente de \(\epsilon(Mx,My)/\epsilon(x,y)\),
los términos puros tienen coeficientes \(bd,ac\), y los cruzados
tienen igual coeficiente \(bc\) porque \(ad-1=bc\). Es exactamente
la polarización de \(Q\). Como \(q\) es invariante módulo dos
para \(W\) y \(W^{-{\mathsf T}}\), la fase es compatible con los
giros; en el par la suma de las dos copias es invariante por
intercambio. La comprobación de paridad se agota en seis matrices
y 256 parejas de cargas por matriz. Esta \(Q\) se usa en la
red ordinaria: **no** se evalúa sin más en una carga torcida
fraccionaria.

Para los osciladores de la teoría padre, en las bases
ortonormales de cada plano las dos transformaciones se obtienen
de \(d I+c(\beta I\pm k L)\) dividiendo por \(|c\rho+d|\).
Son rotaciones, no reflexiones: \(L\) es antisimétrica para \(H\)
y el determinante del numerador es \(|c\rho+d|^2>0\).
Al rotar los fermiones derechos igual que los bosones derechos,
se preserva la supercorriente. La rotación derecha del par
admite un camino desde la identidad que rota ambas copias
del mismo modo y conmuta con las matrices de \(t,z,A\).
Para sus levantamientos al grupo espín, el conmutador es
un signo continuo a lo largo del camino; en la identidad es
\(+1\). Así el mapa preserva la proyección GSO y el levantamiento
espinorial elegido en la teoría padre. La parte gauge del
encaje estándar de \(t,z,A\) actúa en un factor separado
(sin Wilson), sobre el que el mapa es la identidad.

## Qué implica, y qué no, para el Yukawa

Una equivalencia de teorías padre permite **transportar** el
cociente: se transportan los bordes torcidos, las proyecciones
y sus reglas de unión por la misma equivalencia. Con esta
definición del cociente de destino, conserva correladores y
lleva el cúbico no nulo a otro no nulo. Conmuta con las
monodromías lineales y preserva los niveles de modos, de modo
que preserva 1/6, 1/3 y 1/2 como frecuencias de las patas
transportadas. El espectro alrededor de la traslación sigue
teniendo la marca de \(B\). Eso no identifica todavía la
imagen de un vértice retorcido con una sola etiqueta de
punto fijo en las nuevas coordenadas. Tampoco se ha probado
aquí que cualquier elección independiente de fases del cociente
geométrico equivalga a la elección transportada. La prueba
clásica del cociente afín en un punto sigue siendo la
[prueba de esfera original](MIXED-SIX-MIRROR-THREE-OSCILLATORS.md).

Como control adicional, conservando ambas álgebras completas
\(SU(3)_1\) a \(c=2\) no aparece otro espectro independiente
por volver a emparejar sus tres módulos. Si \(M_{ij}\) es
una matriz de multiplicidades modular con \(M_{00}=1\),
\(T\) separa el vacío (peso cero) de los dos pesos de \(1/3\);
la primera fila y columna de \(S\) exigen que el bloque
restante tenga sumas de fila y de columna uno. Sólo caben
la identidad y el intercambio. Ambas matrices conmutan con
la \(S\) explícita y corresponden al pegado anterior y su
conjugado derecho. Esto clasifica los emparejamientos, no
toda la teoría de defectos ni todas las extensiones acopladas.

**Siguiente contraste.** Alterar los datos quirales o acoplar
un sector nuevo, en vez de contar radios duales como más
candidatos. La prueba no establece una teoría de cuatro
dimensiones intrínsecas.

**Pruebas exactas:** [matrices y levantamiento](../../tests/test_mixed_six_mirror_marked_duality.py).
**Referencias de contexto:** [espacios de Narain con orbifold](https://arxiv.org/abs/1703.05323);
[clasificación modular afín de Gannon](https://arxiv.org/abs/hep-th/9404185).
