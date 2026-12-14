# Cuatro es la cota del acoplamiento de tres campos de materia en este canal toroidal

**Estado.** Regla de carga con comprobación racional exacta,
más una identificación física de representaciones supersimétricas.
Dos controles de retículo de Leech pasan las pruebas indicadas
del levantamiento y del toro; no se ha calculado su cúbico.
Resultado condicionado a una cuerda heterótica toroidal
supersimétrica, a la forma izquierda 6A y a un Yukawa NS/R/R
de tres campos sin masa en los sectores $g,g^2,g^3$.
No cuenta dimensiones en una CFT no toroidal ni excluye
dimensiones inferiores.

## La condición nueva: las tres patas son materia

Si sólo se exige que el giro global tenga orden seis, el
lado derecho puede tener orden $m=1,2,3$ o $6$.
El lado izquierdo puede aportar el orden que falta.
Esta posibilidad importa en un modelo heterótico y no se
excluye por el solo balance de masa.

Con cuatro o cinco direcciones internas derechas, el
estabilizador de un espinor es $SU(2)$: en el vector gira
dos planos con ángulos opuestos y, si son cinco direcciones,
deja una recta adicional fija. Con tres o menos direcciones
internas el estabilizador es trivial. Véase [Meinrenken,
cap. 3, §7.6](https://bleyer.org/dw/lib/exe/fetch.php?media=ga%3Aclif_mein.pdf)
y el [argumento de GPT](../../notes/mixed-order-dimension.md),
que en el lado derecho no depende de la red izquierda.

Para $m=2,3,6$, escribo el giro en los dos planos activos
como $(1/m,-1/m)$. Defino $\Delta=r_a-r_b$, diferencia
de las dos cargas $H$ derechas de un estado.
Si $f=k/m\bmod1\ne0$, el presupuesto de peso sin masa
obliga a $\Delta=2f-1$, en NS y en R. En la tabla se dan
los valores necesarios en $k=1,2,3$:

| Orden del giro derecho | $g$ | $g^2$ | $g^3$ |
|---|---:|---:|---:|
| 6 | $-2/3$ | $-1/3$ | $0$ |
| 3 | $-1/3$ | $+1/3$ | giro trivial |
| 2 | $0$ | giro trivial | $0$ |

En la esfera de un NS y dos R, las imágenes canónicas
ya saturan la carga de superfantasma; no se necesita insertar
un operador que cambie las cargas $H$. La conservación
de $H$ exige $\sum\Delta=0$. Por eso el giro derecho
fiel queda descartado. En los dos casos restantes
las patas giradas ya suman cero: la pata con giro derecho
trivial debe tener $\Delta=0$.

En esa pata no hay corrimiento físico de las clases $H$.
El NS sin masa es un peso vectorial $\pm e_i$; con
$\Delta=0$ sólo se permiten las cuatro polarizaciones
espectadoras. En 5D son las tres polarizaciones de un
vector y su escalar compañero; en 6D las cuatro del
vector. En R, $\Delta=0$ obliga a que los dos signos de
espín en el espacio activo sean iguales: son los pesos
invariantes del lado activo y se emparejan por las
supercargas preservadas con esas mismas polarizaciones NS.
Las otras polarizaciones NS vienen de los planos activos y
acompañan a los fermiones de signo activo opuesto. La
proyección no puede conservar el escalar espectador pero
eliminar su vector: el giro actúa igual sobre las cuatro
componentes espectadoras y no rota el espacio-tiempo.
Véase la distinción de multipletes en 5D en
[Intriligator, Morrison y Seiberg](https://arxiv.org/abs/hep-th/9702198).

Si el giro derecho es la identidad, todos los NS sin masa
de los sectores torcidos llevan el vector derecho completo.
La acción afín sobre momentos no distingue esas
polarizaciones. Las energías izquierdas $-1/6,-1/3,-1/2$
no permiten añadir un oscilador externo entero; por
tanto ese vector derecho y sus escalares internos son
de gauge, no de un multiplete gravitatorio con oscilador
externo a la izquierda.

Así, por encima de cuatro dimensiones o bien falta
conservación de carga, o al menos **una pata pertenece a
un multiplete vectorial**. Esto no descarta un acoplamiento
con gauge en 5D o 6D. En [el canal de Leech en 4D](MIXED-SIX-ROOTLESS-CHARACTERS.md)
las tres patas tienen giro derecho no trivial y no hay tal
socio vectorial del escalar. La cota es para reproducir ese
**tipo de interacción de materia**, no para reproducir una
suma de frecuencias o construir el grupo cíclico sin más.

## Controles de Leech en cinco y seis dimensiones

Tomé dentro de la parte fija de la red de Leech un espacio
externo racional de rango $D-2$. Sean $F$ su retículo
saturado y $L=\Lambda\cap F^\perp$. Busco el retículo
heterótico de firma $(26-D,10-D)$ pegando $L$ con una
red derecha negativa $M$, mediante identificación de
$A_F$ con $A_M$ **con la misma forma cuadrática**.
La forma de $A_L$ ya es la opuesta a la de $A_F$,
por [el pegado primitivo unimodular de Nikulin, §1.4 y §1.6](https://doi.org/10.1070/IM1980v014n01ABEH001060).
El giro izquierdo fija $F$, luego el derecho debe
actuar trivialmente sobre $A_M$.

**5D, giro derecho de orden tres.** Hay un $F$ primitivo
de Gram
$$
\begin{pmatrix}4&2&1\\2&4&2\\1&2&4\end{pmatrix},
\qquad \det F=36.
$$
Se pega con $M=-(A_2\oplus A_2\oplus\langle4\rangle)$.
El giro hace un Coxeter de orden tres en un $A_2$, su
inverso en el otro y deja libre la recta. La matriz racional
del código lleva una base dual de $F$ a $M^*$; conserva
la forma discriminante y la red unida tiene determinante
$-1$. Esto muestra que la opción de un giro derecho más
corto no se puede descartar sólo por la red de Leech.

**6D, todo giro derecho supersimétrico no trivial queda
excluido en este pegado.** Ahora $F$ tiene rango cuatro.
Si la acción derecha es de orden $m=2,3,6$, no tiene
recta fija y su polinomio mínimo es $\Phi_m$.
Como actúa trivialmente sobre $A_M$, el exponente
de $A_F$ divide a $\Phi_m(1)=2,3,1$, respectivamente.
Por otro lado, la red de Leech tiene norma mínima 4 y
la [cota de Hermite en rango cuatro de Korkine y Zolotareff](https://doi.org/10.1007/BF01442912)
da $\gamma_4=\sqrt2$; por tanto $\det F\ge64$ (determinante
de Gram, no covolumen). Los órdenes dos y seis permiten como
máximo $16$ y $1$. El orden tres sólo permite $81$.
En ese último caso todos los factores de Smith serían 3,
luego la Gram dividida por 3 sería par, unimodular y de
firma positiva 4, imposible por la congruencia de la firma
módulo ocho. No se usaron hipótesis sobre un desplazamiento
que no cambie el giro lineal.

El **giro derecho trivial** sí admite un control en 6D:
se tomó $F=\langle4\rangle^4$ dentro de la red fija y
$M=-\langle4\rangle^4$. La identificación discriminante
usa la matriz de multiplicar por el cuaternión
$2+i+j+k$, con norma al cuadrado 7 e invertible módulo 4.
Con la métrica negativa, $-7\equiv1\bmod8$ conserva la
forma cuadrática. El giro total todavía tiene orden seis,
por su lado izquierdo.

En ambos controles sin corrimiento se comprueban paridad
del levantamiento, los períodos de las semillas
$T,U_n$ y del estabilizador extra de la cúspide primitiva
en [el certificado del toro](MIXED-SIX-MODULAR.md).
Para esa cúspide el grupo discriminante fijo por $g$
es $(\mathbb Z/6)^4$; el radical de $3q$ es la parte
de orden tres y su exponente es entero. Su Fourier queda
soportada en $3A$, tal como exige el chequeo de ese período.
El prefactor de Poisson por momento en $k=1,2,3$
es $3,3,1$ para 5D y $1,1,1$ para 6D. Son controles
de red y de un lazo, no se ha demostrado el espectro
proyectado completo ni un acoplamiento no nulo.

[Código de los controles](../../src/strings4d/mixed_six_dimension_controls.py) ·
[Comprobaciones exactas, incluida la tabla $H$](../../tests/test_mixed_six_dimension_controls.py).
