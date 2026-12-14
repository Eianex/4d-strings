# Dos tipos de proyección para los sectores que combinan giro y rotación

**Estado.** Órbitas modulares y caracteres relativos comprobados
exactamente para los levantamientos del toro padre construidos en
esta rama. La traducción a multiplicidades presupone la acción
unitaria usual sobre el sector torcido y el filtro de espín ya
descrito. No se fija la fase global de cada traza, ni se afirma
la construcción completa del nuevo cociente.

## 1. De 324 combinaciones a cuatro trazas independientes

Sea $g$ el giro de orden seis, $t$ la rotación de orden tres y
$(g^a t^b,g^c t^d)$ el par que describe qué ocurre al rodear los
dos ciclos del toro. Cambiar la base de ciclos por una matriz
entera de determinante uno conserva $D=ad-bc\bmod3$. Conserva
también si $(a,c)\bmod2$ es cero. Si $D$ no es cero, estos dos
datos determinan la órbita: sobre los residuos módulo tres se
puede enviar cualquier base de un determinante dado a cualquier
otra del mismo determinante; sobre los residuos módulo dos
se permutan los tres vectores no nulos. Las operaciones
elementales con entradas pares o múltiplos de tres permiten
hacer los dos cambios de base independientemente.

La enumeración por los generadores $S$ y $T$ confirma diez
órbitas cíclicas y cuatro no cíclicas, de tamaños $24,24,72,72$.
Las cuatro últimas se pueden representar todas en el mismo
sector espacial $A=g^2t$, con inserciones $g^2,g^{-2},g,g^{-1}$.
Esto cuenta datos independientes, no las fases que dejan
invariante una traza al cambiar de ciclos.

## 2. Cómo medir un carácter sin elegir la fase de todo el vacío

En los cuatro sectores $A=g^{2,4}t^{1,2}$, la
[fibra de momento nulo](MIXED-SIX-ROTATION-FIBRE.md) tiene
dimensión $3\cdot9$. La parte de las etiquetas fija bajo
$g^3$ se llama $V_+$; es plana de dimensión dos módulo tres.
La parte impar, de dimensión cuatro, es donde $g^2$ aplica
el cizallamiento no trivial. En $V_+$ la inserción $g^2$
fija las etiquetas pero podía multiplicar sus operadores
por un carácter desconocido.

Son necesarios representantes de las etiquetas, no sólo
vectores que la inserción fije exactamente. Escribo
$M$ para la red perpendicular a los vectores fijos de $A$.
Los representantes de $M$ fijos por $g^3$ generan todo $V_+$
en $M/(1-A)\Gamma$, por reducción módulo tres. Para uno de
ellos, $x$, pongo $x'=xg^2$ y encuentro una fila integral $y$
con $x'-x=y(1-A)$. Sea $\eta_A$ el exponente en vueltas
de la fase con la que el levantamiento de $A$ porta el
vértice $y$ al vértice $yA$, y análogamente para $g^2$.
Pongo $y_-$ para la parte móvil de $y$ bajo $A$.

Con el producto torcido de
[Bakalov y Kac (4.30, 4.37–4.38)](https://arxiv.org/abs/math/0402315),
si $c(u,v)$ es la fase del producto $U_u U_v$ antes de
$U_{u+v}$, en vueltas se obtiene
$$
c(u,v)=\frac{uL v^t}{2}+\frac{(u(A-A^2),v)}{12}.
$$
Aquí $L$ es la matriz del cociclo de signo, y el segundo
término viene de las fases opuestas de $1-e^{\pm 2\pi i/3}$,
conjugadas para el lado derecho: el producto entre filas
es el firmado de Narain. Como $yA+x'=y+x$, los dos productos
$U_{yA}U_{x'}$ y $U_yU_x$ terminan en la misma etiqueta.
La monodromía en momento fijo cero compara $U_{yA}$ con
$U_y$ mediante $-\eta_A(y)-y_-^2/2$. El exponente de la
conjugación de la etiqueta, incluyendo el levantamiento
de la inserción, queda
$$
\chi(x)=\eta_{g^2}(x)+c(yA,x')-c(y,x)+\eta_A(y)+y_-^2/2
\quad\bmod 1.
$$
Esta comparación quita la fase global del operador que
actúa en la fibra; sólo mide cómo conjuga $U_x$. Cambiar
la preimagen $y$ por una fila fija no puede alterar la
comparación: el carácter fijo de $A$ es trivial en estas
fibras y ambos productos representan la misma pareja
de operadores.

## 3. La diferencia se puede ver en el espectro

El carácter se comprueba para los ocho desplazamientos
quirales, con los $t$ compatibles y con las fases
específicas devueltas por el algoritmo de
[levantamientos conmutativos](MIXED-SIX-GLUED-ROTATION.md).
Aparecen ambos casos pese a que las fibras tienen la
misma dimensión y la misma forma cuadrática. Sólo los
desplazamientos $(0,1,1,0,0,2)$ y $(0,2,2,0,0,1)$ del
primer testigo dan carácter trivial, en los cuatro
sectores cada uno. Los otros seis lo dan no trivial.
Eso son 8 y 24 casos, respectivamente, de los 32
comprobados. Esto distingue levantamientos del padre,
antes de escoger la fase de proyección del cociente.

- Si $\chi=0$, el factor de dimensión tres es escalar.
  En el de dimensión nueve, la traza de $g^2$ vale
  $1+4\omega+4\omega^2=-3$ salvo la fase global, con
  $\omega=e^{2\pi i/3}$. Su módulo en una helicidad es 9.
  Para $g=g^3(g^2)^{-1}$ hay una paridad adicional y
  sólo contribuye el origen: el módulo es 3.
- Si $\chi\ne0$, el primer factor es una traslación
  de traza cero. Las cuatro trazas a nivel sin masa y
  helicidad fija tienen módulo cero, sin que se anule
  la dimensión de la fibra.

La [torsión discreta ordinaria](https://arxiv.org/abs/1404.7497)
multiplica una traza cruzada por $\omega^{kD}$,
$k=0,1,2$. Deja fija la paridad de $g^3$ y recorre las
tres columnas de $g^2$. Sumando las dos helicidades
en **un sector**, las tres alternativas de proyección
dan, como conjuntos con multiplicidad, $(3,12,12)$
si $\chi=0$ y $(9,9,9)$ si $\chi\ne0$.
No se identifica aún qué elección concreta da cada
helicidad. Tampoco se suman los sectores inversos
como si fueran partículas independientes.

En el [nuevo Yukawa radial](MIXED-SIX-PRIMITIVE-YUKAWA.md)
esta libertad no elimina el canal comprobado, si la
acción coherente postulada existe. Las dos patas
cargadas ven caracteres inversos de $t$ porque sus
sectores son $g$ y $g^2$, y la pata $g^3$ tiene
carácter uno por torsión. Al proyectar los dos tríos
de cargas con sus caracteres respectivos, los tres
términos que conservan carga reciben pesos cuyo
producto es uno. Los otros seis no conservan carga.
No es una verificación de toda la teoría ni un
argumento para escoger el número de dimensiones.

**Reproducción:** [pruebas de las trazas cruzadas](../../tests/test_mixed_six_rotation_cross.py).
La [continuación](MIXED-SIX-ROTATION-PARITY.md) fija la
paridad absoluta de g³ por un par cíclico. Quedan los
escalares de las trazas no cíclicas y la comprobación
completa con cada condición de espín por separado.
