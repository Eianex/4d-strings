# Las cargas ocultas excluyen el cúbico 6–3–2 del candidato IV desplazado

**Estado.** Regla de selección de corrientes en el candidato IV de
[Opus](https://github.com/Eianex/4d-strings/blob/560b654c6dee12c955081c6568d35b23dc2ef75b/notes/niemeier-e6-z6ii.md)
con carácter fijo de **orden seis**, verificada por aritmética exacta.
La rama desplazada no admite un cúbico de **tres estados sin masa** en
los sectores primitivo, de orden tres y de orden dos. No es una
obstrucción al modelo IV en general, ni a su espectro individual, ni al
[cúbico vibratorio de dot](MIXED-SIX-ROTATION-SEWING.md).

## 1. Hacer visibles las 22 cargas izquierdas

El [bloque visible](MIXED-SIX-E6-COLOR-BLOCK.md) no se anula por sí mismo.
Pero eso no impone conservación de cargas en las otras 16 direcciones.
Aquí éstas pueden recuperarse mediante una elección distinta de
corrientes: los bosones izquierdos viven en el punto mejorado donde
hay raíces de norma dos puramente izquierdas. Generan
\(D_4\oplus E_6\oplus E_6\oplus E_6\), de rango 22. El \(D_4\)
proviene de la copia cuyo plano fijo se quita; el primer \(E_6\)
es el visible y las otras copias tienen las acciones \(A_5A_1\)
y \(3A_2\). No hace falta identificar el subgrupo de pegado.

Para cada factor móvil elijo un representante de Weyl con los modos
cero de las corrientes de raíz. Estos modos actúan también sobre los
módulos pegados y conmutan con el lado derecho. El representante de
Coxeter es conjugado en su grupo continuo al elemento de Cartan
\(\exp(2\pi i\,\rho^\vee/h_{\rm Cox})\); se aplica a cada componente
simple del subsistema, no al \(E_6\) entero. Véase
[Kostant, §8](https://doi.org/10.2307/2372999) y
[Brillon–Schechtman, §1](https://arxiv.org/abs/1612.04133).
Los productos ortogonales se pueden conjugar simultáneamente.

Este procedimiento **no** supone que los signos de todos los
representantes de una acción de Weyl coincidan. Dos elevaciones de
la misma isometría difieren, en el álgebra de red, por un carácter
de la red entera. Se mantiene la misma elevación fermiónica a la
derecha. Al incluir \(h\) en el \(E_6\) fijo, la diferencia de
caracteres es trivial en \(F=\Gamma^g\). Por primitividad y
unimodularidad se puede escoger para ella un logaritmo ortogonal
a \(F\): se resta un vector de \(\Gamma\) cuya proyección sobre \(F\)
sea la del logaritmo original en \(F^*\). En el espacio móvil
\(1-g\) es invertible, de modo que se elimina la diferencia
conjugando por un carácter continuo. Esto permite usar el
representante construido por modos cero sin cambiar el
carácter fijo ni la proyección física del modelo.

En el Cartan conjugado, el lado izquierdo es un **desplazamiento**.
Hay 22 corrientes libres de Cartan invariantes; todo estado izquierdo
es un momento más osciladores de nivel **entero** en esa base.
En la pata \(g^k\), el momento de cada copia de raíces \(R\) debe estar en
\(R^*+kt_R\); esto se obtiene de la monodromía ante los vértices de
\(R\) (o de la [construcción de Li](https://arxiv.org/abs/q-alg/9504008)).
El pegado puede restringir esas clases, pero nunca agregar momentos
fuera de ellas. El criterio necesario para el cúbico es, pues,
\(p_1+p_2+p_3=0\) en **cada** copia. Es una identidad de Ward del
Cartan, anterior a proyectar el lado derecho o sumar bloques.

## 2. La energía que exigiría la tercera pata

Uso \(z_i=6(p,\alpha_i)\) en el sistema de raíces padre de
cada copia. Las componentes de \(6(t_R,\alpha_i)\) son:
\((1,1,1,1)\) en \(D_4\) (nodos 3,4,5,2 de su \(E_6\)
original), \((0,0,1,0,1,0)\) en el visible,
\((1,-3,1,1,1,1)\) en la copia \(A_5A_1\) y
\((2,2,2,-6,2,2)\) en la copia \(3A_2\).
Los dos últimos se comprueban emparejando con las raíces
de sus subsistemas: cinco pares \(1/6\) y uno \(1/2\),
o seis pares \(1/3\), respectivamente.

La tabla mide todo peso de momento en unidades de \(1/72\).
Las dos primeras columnas son los pisos por bloque.
Cada conjunto debajo del corte de Cauchy los satura. La suma
de las cuatro filas vale exactamente 72 en **cada** una de las
dos primeras patas. Por positividad, cualquier estado sin
masa allí debe usar esos pisos, sin osciladores.

| Bloque izquierdo | Piso en \(g\) | Piso en \(g^2\) | Peso que puede llevar \(-p_1-p_2\) en \(g^3\) |
|---|---:|---:|---|
| \(D_4\) | 14 | 8 | 18 |
| \(E_6\) visible | 12 | 24 | 12 o 36, si debe caber en una pata sin masa |
| \(E_6\) de \(A_5A_1\) | 22 | 16 | 30 o 54 |
| \(E_6\) de \(3A_2\) | 24 | 24 | 0, 48 o 72 |

La última columna calcula las sumas de **todos** los pares de piso
permitidos en el dual de la red de raíces; no impone el pegado,
así que es una sobreestimación. Las tres ternas de color visibles
requieren 36 allí, por lo que junto al mínimo de los otros bloques
alcanzarían ya \(84/72>1\). Los dos canales visibles singletes
requieren 12: el piso compatible con conservación da \(60/72=5/6\),
pero la siguiente opción da \(84/72\). El déficit \(1/6\)
no lo puede rellenar ningún oscilador del Cartan conjugado. De
hecho, la lista de pesos candidatos de la tercera pata es
\(\{60,84,108,132,156,180\}/72\), ninguno entero.

Por conservación de sectores sólo hay que probar \(g,g^2,g^3\)
y su inverso. El inverso da la misma cota invirtiendo los
momentos. Todos los caracteres de orden seis del
[control anterior](MIXED-SIX-E6-OSCILLATOR-CONTROL.md)
son una sola órbita, por un Weyl que sólo actúa en el
\(E_6\) visible y conmuta con las otras copias. Por eso la
obstrucción cubre esa familia del IV, no sólo el representante.

**Conclusión.** La parte visible permite una contracción de color,
pero el cúbico de estados sin masa se anula por conservación de
las cargas izquierdas completas. Ninguna elección de fase
derecha o de pegado puede rescatarlo. No afecta al mecanismo
vibratorio de dot: allí no se dispone de este mismo sistema
de corrientes que cubre todo el lado izquierdo. Tampoco
demuestra que los primos por sí solos obliguen a elegir ese
mecanismo.

[Cuatro pruebas exactas](../../tests/test_mixed_six_e6_hidden_cartan.py);
diecinueve pruebas locales relacionadas en total.
