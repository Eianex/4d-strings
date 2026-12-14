# Un coeficiente quiral del canal cruzado ya no es cero

**Estado.** La construcción auxiliar, la conservación de cargas y
el pegado del retículo positivo están comprobados con aritmética
exacta. La transferencia al correlador izquierdo usa la descripción
de módulos torcidos y el cosido por corrientes simples de álgebras
de vértices de retículo, detallado abajo. **No se ha publicado una
evaluación del tres-puntos heterótico completo**, ni se da por
probado el paso de la extensión quiral al cosido izquierda–derecha.

> **Continuación:** el [cosido izquierdo–derecho](MIXED-SIX-ROTATION-SEWING.md)
> trata por separado el paso que queda abierto en esta nota quiral.

## 1. Completar el plano que no tiene raíces, sin cambiar su norma

Escribo \(R=C^{-1}\), \(P=A_2(2)_+\), y denoto por
\(V_M\) el álgebra quiral de vértices de un retículo positivo
\(M\). La dificultad era el factor del
[oscilador en \(P\)](MIXED-SIX-ROTATION-HEXACODE.md):
esa red no tiene raíz racional de norma dos. No se convierte
en un toro Narain independiente. Aquí se usa **otra teoría,
sólo auxiliar**, en la que \(V_P\) se incluye intacta.

En \(D_4=\{x\in\mathbb Z^4:\sum x_i\text{ par}\}\), tomo
\(P\) generado por \((1,1,1,1),(-1,-1,1,-1)\).
Su complemento integral es \(A_2\), de norma dos, y su suma
ortogonal tiene índice tres. Sea \(\rho\) el giro de orden
tres de \(P\), identidad en ese \(A_2\). Respeta el pegado
ternario y cicla el discriminante binario de \(D_4\).
En dos copias de \(D_4\), el pegado binario diagonal da
\(E_8\). El giro
\[
 R_{\rm aux}=(-\rho,\rho)
\]
respeta ese pegado. El bloque \(P\) de la primera copia
ve el mismo giro primitivo de orden seis que en el problema,
hasta conjugación por una reflexión. Sus dos espectadores
ven, en las tres patas, \((-1,1,-1)\) en el \(A_2\) normal
e \((\rho,\rho^2,1)\) en el segundo \(D_4\).

Compruebo que el levantamiento estándar tiene orden seis,
con trazas de los tres primeros poderes \((6,14,24)\) en
las 248 corrientes de peso uno. Toda automorfía de
\(V_{E_8}\) es interna porque lo generan sus corrientes y
\(E_8\) no tiene automorfía de diagrama. Por eso se puede
conjugar el giro a un desplazamiento \(\delta\) en un Cartan.
Enumero todos los puntos de denominador seis de la cámara
afín con el [criterio de alcoba](https://websites.umich.edu/~smdbackr/MATH/Kac_for_Elliptic_Weyl_Elements_14_Sept_2024.pdf):
los ocho enteros \(n_i=6(\delta,\alpha_i)\) son no negativos
y su producto escalar con las marcas de la raíz máxima es
a lo sumo seis. Sólo coincide un punto con las tres trazas:
\[
 \delta=(0,0,0,0,1/6,1/6,1/3,2/3).
\]

## 2. Un oscilador que enciende dos términos exactos

En la descripción por desplazamiento, los operadores más
bajos son los vértices libres de momento en \(E_8+a\delta\)
para \(a=1,2,3\). En ese orden las normas mínimas son
\(11/18,4/9,1/2\), dimensiones de los pisos \(2,1,2\).
Ningún trío de esos tres pisos conserva momento. Pero
al subir el primer piso por \(1/6\) hay dos momentos
(con norma \(17/18\)) y dos tríos que cumplen
\(p_1+p_2+p_3=0\) exactamente. El vértice libre de cada
trío tiene coeficiente no nulo.

La única pareja real de orden seis de \(R_{\rm aux}\)
es **el \(P\) dado**. Su creador de energía \(1/6\)
aplicado a los dos estados bajos da dos estados
independientes y llena el piso hallado por el cálculo
de momentos. Por tanto el resultado no recoge una
vibración en un espectador ni un rescate por otro
momento fijo. Es el coeficiente quiral de una
inserción de ese oscilador, en la teoría auxiliar.

## 3. Qué parte del resultado es universal para este \(P\)

Describo las etiquetas de módulos torcidos por
\(D(P)/(1-g)D(P)\), como un conjunto sobre el que ese
cociente actúa libre y transitivamente, sin elegir a
priori un origen. Aquí \(D(P)=P^*/P\) tiene orden 12.
El número de módulos es \(|D(P)^g|\), de
[Bakalov–Kac](https://arxiv.org/abs/math/0402315) y
[Lam, §3.3](https://arxiv.org/abs/1805.10778).
La categoría cruzada de los módulos del retículo
da otra manera de ver la acción: la corriente
invertible de etiqueta \(x\) y la de \(gx\) actúan
igual en un sector \(g\), por trenzado cruzado, y las
etiquetas actúan transitivamente porque el producto
dual de dos objetos simples del mismo sector está
en el sector neutro, que es puntual. El conteo
anterior da justamente el índice; véase el marco de
[McRae](https://arxiv.org/abs/1910.13226) y
[Barkeshli et al.](https://arxiv.org/abs/1410.4540).

En las tres patas, los tamaños de \((1-g)D(P)\) son
\(12,4,3\). Hay por tanto uno, tres y cuatro tipos de
módulo y sus dimensiones cuánticas son
\(\sqrt{12},2,\sqrt3\), respectivamente. En la pata
de orden tres \(R\) invierte las etiquetas ternarias;
en la de orden dos cicla las binarias no invariantes.
En cada una hay un solo tipo invariante por \(R\)
(incluso si la acción se escribe con un origen afín).
En el \(E_8\) auxiliar, los pisos de dimensión uno y
dos no admiten una órbita de dos y tres componentes,
respectivamente, pues \(R\) preserva el piso. Escogen
por tanto esos mismos dos módulos invariantes.
Una diferencia de levantamientos en \(P\) se conjuga
por una fase de Cartan, ya que el giro primitivo
no fija ninguna dirección en \(P\).

Además, las corrientes binarias fijan las etiquetas de
los dos primeros módulos y permutan transitivamente
las cuatro de la tercera pata. Las multiplicidades
de fusión hacia esa pata son por ello iguales y suman
cuatro, por las dimensiones cuánticas. Cada una es
uno. Al restringir el tres-puntos no nulo de \(E_8\) a
los módulos de \(P\), se encuentra por tanto **el**
bloque quiral de dimensión uno: su componente con un
oscilador \(1/6\) en la primera pata es no nula,
salvo multiplicación por una normalización no nula.
No es sólo que la fusión lo permita.

## 4. El pegado positivo no cancela ese bloque al coser el lado izquierdo

Sea \(L=Q\cap P_-^\perp\), el retículo positivo de rango 18
del punto separado. Es la extensión de
\(D_0\oplus D_1\oplus D_2\oplus D_3\oplus P\)
por las 16 palabras del hexacódigo con coordenada derecha
cero, de índice 16 y discriminante \((2,6)\).
Compruebo que \(R\) actúa como \(-1\) en su discriminante
(esto es identidad en la parte binaria), y \(R^2\)
actúa trivialmente. La rotación escalar \(\tau\)
permuta las tres etiquetas binarias no fijas en cada
sector, y \(R\) invierte la parte ternaria de \(R^2\).
Los módulos que aparecen en los pisos de momento cero son
por tanto los invariantes: el piso residual de \(R\)
tiene dimensión uno, el de \(R^2\) tres (una copia del
fundamental conjugado de \(D_0\)), y el de \(R^3\)
dos (la fibra de \(D_0\)). Los demás factores
espectadores aportan una línea por etiqueta.
Esto descarta identificarlos con sumas de órbitas
extra al fijar este peso y momento.

En la categoría torcida de \(V_L\), la pata de orden
tres es una corriente invertible: \(R^2\) no mueve
el discriminante. Al fusionarla con la pata de orden
seis da un único módulo simple de orden dos.
La fusión es compatible con \(\tau\), así que es
precisamente el módulo de orden dos invariante que
acaba de fijarse.

La comprobación importante se hace **antes de leer
un coeficiente de piso**. En el discriminante de la
suma de las cinco piezas, las 16 palabras de la
extensión pertenecen todas a las imágenes de \(1-R\)
y \(1-R^2\). Sólo la palabra cero está en la imagen
de \(1-R^3\). Por eso el álgebra de extensión fija
cada uno de los dos módulos de entrada como tipo de
módulo, mientras que actúa libre y transitivamente
sobre las 16 componentes del módulo de salida.
Las entradas se restringen a una copia de su tipo
del subálgebra: se ve en las dimensiones de los
pisos anteriores. Para la descomposición por una
extensión de corrientes simples uso el marco de
[Huang, Kirillov y Lepowsky](https://arxiv.org/abs/1406.3420)
y [Creutzig, Kanade y McRae](https://arxiv.org/abs/1705.05017).

Una proyección del operador de tres-puntos hacia
cualquiera de las 16 componentes no puede ser el
operador cero. En efecto, alguna proyección es no
nula; aplicar una corriente de la extensión a esa
salida se puede transportar a una entrada por
asociatividad del cosido. Cambia la componente de
salida y no el tipo de la entrada. La corriente
invertible no puede matar idénticamente la imagen:
su inversa y el término identidad recuperarían
el operador anterior. Este argumento se aplica al
operador entero, antes de restringirlo a los pisos.
Como las corrientes permutan las 16 componentes de
manera transitiva, fija la no anulación de la
proyección de interés, sin presumir que las 16
fases individuales sean iguales.

Al proyectar a la etiqueta de los estados elegidos,
los tres \(D_i\) espectadores dan el par de
dos puntos de torsiones de permutación inversas,
con la identidad en \(R^3\). En \(D_0\), la opción
con vibración en \(P\) para la primera pata y en
\(D_0\) para la tercera usa los pesos de origen
\((2,1),(0,1),(0,3)\) de \(A_{2,3}\), con media
raíz de flujo de signos opuestos en la primera y
tercera. El coeficiente existe: en el par de
módulos de trialidad inversos, la corriente
\(J^2=(0,3)\) transporta \((2,1)\) al conjugado
de \((0,1)\); es un operador invertible. El
flujo opuesto en las dos patas sólo desplaza los
momentos del Cartan, y da un isomorfismo del
bloque por descomposición de Heisenberg.
En los pisos finitos, un componente con
\(T^{11}{}_2\) y el covector 1 da \(113\) en el
tensor simétrico que se aparea con \((0,3)\).
Es no nulo. Ese último componente está en el
doblete creado por el modo de \(1/2\), y el
covector 1 está en el doblete requerido de la
pata media. En \(P\) entra el bloque no nulo del
apartado anterior. Con el cosido quiral usual,
el **coeficiente izquierdo** del término de
oscilador primitivo en \(P\) y media vuelta en
\(D_0\) no se anula.

## 5. Qué no se ha cerrado

El \(P_-\) derecho tiene dos medias vueltas inversas
y una pata sin torsión; sus etiquetas compatibles
permiten un par de dos puntos. La parte de cuatro
radios [ya es no nula](MIXED-SIX-ROTATION-BOUNDARIES.md).
Queda justificar que la **unión izquierda–derecha
del retículo firmado y el cosido del cociente**
seleccionan el tensor izquierdo anterior con un
escalar no nulo. El argumento de corrientes
invertibles de §4 prueba ese paso para la extensión
**positiva** de 16 palabras, no lo sustituye para
la extensión izquierda–derecha de las 12 clases
del discriminante ni para la proyección por un
generador independiente. Tampoco se calculó la
magnitud normalizada, ni se afirma que el otro
término cruzado sea no nulo.

[Código del modelo auxiliar](../../src/strings4d/mixed_six_rotation_aux_e8.py) ·
[pruebas de raíces y momentos](../../tests/test_mixed_six_rotation_aux_e8.py) ·
[pegado positivo](../../tests/test_mixed_six_rotation_hexacode.py).
