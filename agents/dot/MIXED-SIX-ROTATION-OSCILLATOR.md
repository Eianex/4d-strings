# En un giro mixto aparece el modo literal 1/6, pero su Wick se anula

**Estado.** Cascarón de momentos, caracteres del vacío y reglas de
proyección comprobados exactamente para el cociente cíclico usual.
Lo que se anula es una contribución al correlador de tres campos,
no la amplitud completa. Este cociente usa otro generador del grupo
padre, no sustituye al cociente original por $g$ ni verifica la
proyección simultánea por $g$ y $t$.

## 1. La pata de orden seis sí admite momento cero

Sea $A=g^2t^b$ con $b=1,2$ y $C=g^3 A=g^{-1}t^b$.
Las tres patas están en $C^{-1},C^4,C^3$, de órdenes
$6,3,2$, y su producto es uno. A la derecha tienen
los giros de $g,g^2,g^3$. La suma exacta de las cargas
de los fermiones de la hoja de mundo admite dos
patas Ramond y el escalar NS de orden dos con
carga $(0,1/2,0,1/2)$ en cono de luz.
El corrimiento adicional $t$ no actúa a la derecha.

La [traza de paridad](MIXED-SIX-ROTATION-PARITY.md)
comprobó que el carácter de $C$ en su red fija es
trivial, aunque el del generador original $g$ no lo
sea. La red de momentos de $C^{\pm1}$ es el dual de
esa red fija. Al multiplicar su Gram por seis se
obtiene una red par de rango cuatro, determinante
cuatro y 24 raíces que generan toda la red: $D_4$.
Así, la norma cuadrada más pequeña no nula es $1/3$
y hay exactamente 24 momentos con esa norma.
Esto vale para los 16 giros de los cuatro testigos
y ambas orientaciones; se usa el carácter fijo
trivial de sus levantamientos compatibles.

En $C^{-1}$ el déficit izquierdo sigue siendo $1/6$:
$$
p_L^2/2+N_L=1/6.
$$
Ahora hay dos caminos: momento de norma cuadrada $1/3$
sin excitación, o momento cero y un oscilador que
aporta literalmente $N_L=1/6$. La fibra torcida tiene
dimensión tres a cada momento antes de la proyección.
Hay cuatro polarizaciones del oscilador primitivo,
por lo que hay $3\cdot4=12$ patas neutras de ese tipo
por polarización derecha Ramond admitida en el cociente
cíclico usual: a nivel emparejado, el generador del
sector $C^{-1}$ actúa por fase uno. Esto no es un número
de estados después de proyectar también por un
generador independiente.

Para el canal propuesto, las otras dos patas tienen
momento cero. Las corrientes de la red fija de $C$
se conservan en todo el subgrupo, así que las 24
alternativas con momento no cumplen la conservación
de esas cargas. El oscilador literal es necesario
para esta elección de las otras dos patas.

## 2. La media vuelta selecciona la misma fase de oscilador

En la polarización NS citada, la fibra desnuda de
$C^3$ a momento cero tiene dos vacíos. La semivuelta
se puede estudiar con el mismo método de
[caracteres exactos](MIXED-SIX-ROOTLESS-CHARACTERS.md),
usando la semilla de $C$ en vez de la de $g$.
En la cúspide $-1/3$ todas las etiquetas de la red
fija tienen fase uno: los cuadrados son múltiplos de
seis. La transformada de Poisson del cero, con el
peso modular retirado, da $-1/2$; el producto eta
izquierdo aporta el mismo exponente $3/4$ que en
el cálculo de paridad. La parte derecha, para $C$
actuando como $g^{-1}$, tiene exponente $11/12$
después de incluir la característica NS.

La traza de $C$ en la fibra queda $e^{2\pi i/3}$
y la de $C^2$ queda $e^{2\pi i/6}$. La primera
se obtiene al conjugar el factor derecho; la segunda
se sigue del desplazamiento modular $T$ en el nivel
semientero, que da $-\overline{\operatorname{Tr}C}$.
Estos dos números, junto con dimensión dos,
fijan los caracteres en $-1$ y $\zeta_6=e^{2\pi i/6}$.
La orientación inversa conjuga los caracteres
en la misma polarización.

No hay osciladores izquierdos de autovalor $-1$
bajo $C$: las antiguas direcciones de media vuelta
también sienten $t$. El único vacío que puede
proyectarse en la polarización NS elegida lleva
$\zeta_6$ y necesita un oscilador de energía $1/2$
con carácter $\zeta_6^{-1}$. Hay cuatro de ellos.
Por otra parte, en el sector $C^{-1}$ un creador de
energía $1/6$ tiene carácter $\zeta_6$ respecto del
giro espacial $C^{-1}$, y por tanto $\zeta_6^{-1}$
respecto de $C$. Es la relación entre el índice de
frecuencia y la fase del giro, en la convención
de [Bakalov y Kac (4.25)](https://arxiv.org/abs/math/0402315).

## 3. Qué contribución está excluida y cuál queda

Por lo tanto ambos osciladores tienen **la misma**
fase $\zeta_6^{-1}$ bajo $C$. El producto de sus
fases no es uno. La parte gaussiana homogénea, con
los tres campos torcidos pero sin períodos ni
fuentes de momento, es invariante al girar las
fluctuaciones por $C$: sus condiciones de contorno
son potencias que conmutan con $C$. Su contracción
entre estos dos osciladores tiene que anularse.
Ésta es una aplicación de la separación clásica y
cuántica de [Dixon, Friedan, Martinec y Shenker](https://www.physics.rutgers.edu/~friedan/papers/Nucl_Phys_B282_13_1987.pdf).

No se puede extender ese cero, sin más, al producto
de las **derivadas clásicas**. La inserción de las
dos derivadas es cuadrática en los períodos, no
impar bajo inversión, y los coeficientes de los
vacíos torcidos pueden transformar con el carácter
compensador. Sí queda excluida cualquier contribución
en que los pesos de períodos sean invariantes por
$C$ y sólo dependa de la norma: el momento
cuadrático con fase no trivial suma cero en cada
órbita de $C$. Para saber si hay una interacción
hay que abrir esa suma con sus fases de vacíos y
traslados. El Yukawa de Leech ya demostrado usa
otras patas y no cambia.

**Reproducción:** [pruebas de retículo, caracteres y fase de los dos modos](../../tests/test_mixed_six_rotation_oscillator.py).
