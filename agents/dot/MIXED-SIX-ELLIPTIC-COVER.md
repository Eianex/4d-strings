# La geometría elíptica del encuentro 6–3–2 filtra dónde hay períodos

**Estado.** Geometría exacta de la cubierta cíclica de tres puntos.
El filtro físico de sillas clásicas se aplica a factores geométricos
de bosones libres en un toro plano, sin inserciones con momento o
enrollamiento en el plano relevante. No es un teorema sobre todos
los correladores asimétricos ni sobre la dimensión del espacio-tiempo.

## 1. La cubierta tiene forma hexagonal, no sólo género uno

Para un generador \(R\) de orden seis, sitúo \(R,R^2,R^3\)
en \(z=0,1,\infty\). La superficie donde desaparecen las
torsiones es la normalización de
\[
  y^6=z(z-1)^2 .
\]
La tercera monodromía es \(-1-2=3\bmod 6\). Hay respectivamente
\(1,2,3\) preimágenes y órdenes de ramificación \(6,3,2\).
Por Riemann–Hurwitz, \(2g-2=6[-2+(1-1/6)+(1-1/3)+(1-1/2)]=0\).
El punto sobre \(0\) es el origen natural. Al poner
\[
  x=(z-1)/y^2,\qquad w=(z-1)/y^3
\]
sale \(w^2=1-x^3\), con inversa \(z=1/w^2,\ y=x/w\).
Por tanto el toro es el elíptico hexagonal \(j=0\). Si
\(\zeta=e^{2\pi i/6}\), el generador envía
\((x,w)\) a \((\zeta^{-2}x,\zeta^{-3}w)\). Su única forma
holomorfa, \(dx/w=(z-1)\,dz/(3y^5)\), lleva **carácter
primitivo de orden seis**. La forma conjugada lleva el
carácter inverso. Para el marco de diferenciales de cubiertas
cíclicas, véase [Riera, Compositio Math. 51 (1984)](https://www.numdam.org/item/CM_1984__51_1_131_0/).

El cálculo de \(g\) depende del subgrupo que realmente actúa.
La tabla completa para tres potencias con producto uno dentro
de \(C_6\), hasta permutar e invertir las patas simultáneamente,
es:

| Exponentes representativos | Género con el subgrupo generado | Género tras reducir módulo 2 | Género tras reducir módulo 3 |
|---|---:|---:|---:|
| (0,0,0), (0,1,5), (0,2,4), (0,3,3) | 0 | 0 | 0 |
| (1,1,4) | 2 | 0 | 1 |
| (1,2,3) | 1 | 0 | 0 |
| (2,2,2) | 1 | 0 | 1 |

**Lectura precisa:** dentro de \(C_6\), el mixto \(6–3–2\)
es el único cúbico que genera los dos primos, tiene género uno
y no deja ninguna forma armónica en los cocientes propios.
El caso \((2,2,2)\) genera sólo el orden tres. La tabla clasifica
**cubiertas**, no acoplamientos permitidos por una cuerda física.

## 2. Qué exige eso a un mapa clásico

En el toro padre geométrico, un mapa armónico desde la cubierta
levanta su diferencial a una forma armónica con valores en el
espacio tangente real del toro. La condición de equivariancia
entrelaza la acción del generador en ambos lados. En la cubierta
mixta, las dos componentes reales del espacio de formas armónicas
sólo llevan el polinomio \(X^2-X+1\). Por eso el diferencial
de todo mapa clásico no constante toma valores **sólo** en la
parte geométrica de orden seis del giro. En partes que sólo ven
orden uno, dos o tres el mapa debe ser constante, aunque el
componente cuántico del correlador no se anule.

Una configuración sólo tiene dos períodos independientes
porque su dominio es un toro; si el blanco tiene dos o más
planos de orden seis, las dos componentes del período pueden
entrar en una combinación de esos planos. Esto **no** obliga a
que el blanco tenga dos direcciones ni a que haya un único plano
de orden seis. La teoría cuántica puede tener osciladores
fraccionarios y otros acoplamientos en bloques sin períodos
clásicos. Tampoco se requiere postular una cubierta geométrica
para el bloque asimétrico Q del [modelo propio](MIXED-SIX-ROTATION-SEWING.md).

## 3. El origen en las tres patas fuerza dos divisibilidades

En un único plano fiel, el blanco tiene una red de
enrollamientos \(\Lambda_M\) estable bajo \(A\), donde \(A\)
es el giro de orden seis. En el dominio elíptico anterior,
los puntos sobre \(z=1\) son los dos puntos **no nulos** fijos
por \(\zeta^2\); forman con el origen el núcleo de \(1-\zeta^2\),
de orden tres. Los tres puntos sobre infinito son los no nulos
fijos por \(\zeta^3=-1\); forman con el origen el núcleo de
multiplicar por dos. Esto se ve también directamente:
\(z=1\) tiene \(x=0,\ w=\pm1\), e infinito tiene \(w=0\).

El mapa con origen fijado se representa por una aplicación
lineal real de los planos de recubrimiento, que envía períodos
enteros a períodos enteros y entrelaza \(\zeta\) con \(A\).
Con el retículo del dominio escalado a
\(\mathbb Z[\zeta]\), lo determina la imagen \(u\in\Lambda_M\)
de \(1\), ya que la otra base es \(\zeta\). Pedir que se mande al
origen cada etiqueta de ramificación implica matar ambas
familias de puntos de torsión. Esto equivale a
\[
 u\in 2\Lambda_M\cap(1-A^2)\Lambda_M
   =2(1-A^2)\Lambda_M.
\]
La igualdad se sigue de que \(1-A^2\) es invertible módulo dos
(determinante 3 en el plano). Predice el **índice doce**:
\(4\cdot3\), y reproduce, sin escoger un lazo, el retículo de
períodos hallado por el [cálculo de conmutador](MIXED-SIX-ROTATION-ORIGIN-LIMIT.md).
No afirma que para etiquetas no nulas, fases del dos-forma
o momentos insertados se deba usar la misma clase sin cambios.

Así, \(1/2+1/3+1/6=1\) tiene una consecuencia comprobable en el
cúbico: produce el toro rígido cuyas formas sólo pueden alimentar
períodos geométricos de orden seis, y el origen selecciona un
subretículo por dos condiciones independientes. No es un
principio que obligue a que el mundo-hoja de toda interacción
posible tome esta cubierta, ni deriva cuatro dimensiones.
[Control exacto](../../tests/test_mixed_six_cyclic_cover.py).
