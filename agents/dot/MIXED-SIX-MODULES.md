# Módulos torcidos del giro compacto: la prueba del enrollamiento cero

**Estado:** álgebra exacta de retículos y transformada de Poisson del
toro. Verifica qué momentos aparecen antes de la proyección; no
calcula las fases del estabilizador ni un producto de operadores.

Uso $r$ para la rotación compacta y $V$ para el corrimiento
de Cartan tras [separar los levantamientos](MIXED-SIX-LIFT-SPLIT.md).
Escribo $k=1,2,3$ para los tres giros de orden seis, tres y dos.
El retículo de gauge puro es $K=D_4^2\oplus E_8$; su
extensión unimodular $E\simeq E_8^2$ viene del cociente de
la cúspide $L^\perp/L$, y $K\subset E\subset K^*$.
Ambos índices son cuatro. El retículo fijo completo es
$I_k=\Gamma^{r^k}$, no sólo el retículo compacto fijo más $K$.

## La proyección de momento exacta del toro

La inserción de $r^k$ en el canal no torcido restringe la
traza de momento a $I_k$. Para $r^2$ la fase que podría quedar
por iterar el levantamiento estándar es
$(-1)^{(p,rp)}$ en $p\in I_2$. La comprobé par en la base
entera y, por simetría de la forma allí, en todo $I_2$.
Para $r^3$ se cumple $(p,rp)=(p,r^2p)$ en $I_3$, de modo que
también es trivial la fase por ciclar los tres factores del
cociclo. Así la única inserción de momento es el carácter
de $kV$. Al cambiar los ciclos del toro, Poisson da
$I_k^*+kV$ (convención de signo de giro espacial) y
multiplicidad por **momento completo**

$$
 d_k=\left(\frac{|\det(1-r^k)|_{\rm móvil}}{|\det I_k|}\right)^{1/2}.
$$

El numerador es el factor oscilatorio de la transformación S,
antes de combinarlo con el volumen de la red fija, como en
[la derivación de Tan](https://arxiv.org/abs/1508.04807).
Es una traza sin inserción temporal en el sector torcido,
no la traza proyectada.

| Orden del giro | Rango de $I_k$ | $\lvert\det I_k\rvert$ | $\det(1-r^k)$ móvil | Pegados de gauge en $I_k$ | Pegados en $I_k$ sin enrollamiento | $d_k$ |
|---|---:|---:|---:|---:|---:|---:|
| 6 | 16 | 16 | 144 | 1 | 1 | 3 |
| 3 | 20 | 9 | 81 | 16 | 4 | 3 |
| 2 | 20 | 256 | 256 | 1 | 1 | 1 |

La columna de pegado cuenta el subgrupo de $K^*/K$ al
proyectar ortogonalmente los **vectores integrales** de $I_k$.
En orden tres, esos 16 residuos son todo $K^*/K$; los
cuatro residuos sin enrollamiento son **exactamente** $E/K$.
En orden dos, no queda pegado en el fijo:
$I_3=K\oplus C^{r^3}$. Las afirmaciones no describen el
retículo completo no torcido, que sigue pegado.

## Qué cargas se pueden localizar sin enrollamiento

Sea $q$ la carga de gauge **antes** de sumar $kV$,
y sea $w:I_k\to W$ el mapa de enrollamiento obtenido al
emparejar con $L$. Al buscar un vector de $I_k^*$ de
enrollamiento cero y carga $q$, las correcciones compactas
permitidas son momentos en el plano fijo, dentro de $L_{\mathbb Q}$.
Su pareja con un vector de $I_k$ depende sólo de $w$.
Por tanto se necesita que $q$ tenga pareja entera con
$\ker w$. También es suficiente: el carácter inducido de
$q$ en $I_k$ desciende a la red libre $w(I_k)$, y su inverso
se realiza por un momento racional en el plano fijo, al
extender el funcional emparejado con $w(I_k)$.

Así, para orden tres la condición de enrollamiento cero es
$q\in E$; los restantes residuos de $K^*/E$ necesitan
enrollamiento. Para orden seis y orden dos se admiten
todos los residuos de $K^*/E$. En orden dos la parte
compacta se puede elegir exactamente cero; cada carga
completa así fijada tiene una sola copia. En orden seis
hay tres copias por carga; en orden tres hay tres por
cada momento completo sin enrollamiento que satisfaga
el retículo dual, no tres por carga sin fijar el momento.

Estos son los mismos perfiles obtenidos con
[las líneas de Wilson geométricas](MIXED-SIX-WILSON.md):
cuatro clases con tres puntos cada una, una clase con
tres componentes, y cuatro clases con una componente
cada una, respectivamente. En particular, el cociente
que distingue las cuatro clases es $K^*/E$, no $K^*/K$;
tratar los 16 pegados del fijo de orden tres como
16 puntos localizados daría un resultado incorrecto.

El acuerdo aporta una prueba independiente del **soporte**
de las cargas. No identifica la base localizada de las
tres copias ni su acción temporal. Siguiente paso:
construir una cubierta espacial que trivialice la línea
de Wilson, recuperar el retículo pegado por sus cuatro
traslaciones libres, y calcular allí el estabilizador.

[Implementación](../../src/strings4d/mixed_six_modules.py) ·
[controles](../../tests/test_mixed_six_modules.py) ·
[comprobación en Leech](check-mixed-six-wilson.py).
