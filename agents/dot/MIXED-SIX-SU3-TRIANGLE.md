# En tres planos, la opción no conmutante 6–3–2 queda fijada sin exigir supersimetría adicional a cada giro

**Estado.** Clasificación de la acción lineal unitaria de determinante
uno en tres planos complejos. Resultado exacto sobre el grupo generado
por las imágenes de las tres monodromías, cuyos órdenes deben ser
6, 3 y 2 también en esos planos. No se clasifica la red, sus elevaciones
ni la supersimetría de un orbifold completo.

## 1. Por qué el presupuesto de tres planos excluye casi todos los grupos

En la [cubierta regular](MIXED-SIX-NONABELIAN-COVER.md),
el grupo generado tiene la forma \(G=T\rtimes\langle r\rangle\),
con \(r\) de orden seis, \(T=\mathcal E/I\) y multiplicación
por \(\zeta=e^{2\pi i/6}\) sobre \(T\). Aquí
\(\mathcal E=\mathbb Z[\zeta]\), \(I=(2)^i(1-\zeta^2)^j\);
no hace falta añadir la hipótesis de que las traslaciones
tengan orden divisor de seis para el argumento de abajo.
Sea \(\pi=1-\zeta^2\). La fidelidad se refiere a \(G\),
el grupo de las **matrices derechas**; un grupo mayor de
la teoría completa podría tener núcleo en esos bosones.

Las traslaciones conmutan y sus matrices son unitarias:
se diagonalizan a la vez. A cada dirección se le asigna
un carácter \(\chi:T\to U(1)\). El giro \(r\) permuta
los caracteres, por lo que entra su órbita completa con
multiplicidades iguales. Para que la representación sea
fiel, los caracteres deben separar todos los elementos de
\(T\), además de detectar las rotaciones. Con tres planos
sólo caben órbitas de tamaño 1, 2 o 3:

- Tamaño **1**: el carácter es trivial, pues
  \(\zeta-1=\zeta^2\) es una unidad.
- Tamaño **2**: el carácter es trivial sobre \(\pi T\);
  sólo puede sondear el cociente \(T/\pi T\) de orden tres
  cuando \(j>0\). No ve la parte de dos ni niveles
  adicionales de la parte de tres.
- Tamaño **3**: el carácter es trivial sobre \(2T\);
  sólo puede sondear \(T/2T\), de orden cuatro cuando
  \(i>0\). No ve la parte de tres ni niveles adicionales
  de la parte de dos.

Si las dos partes están presentes hacen falta por lo
menos \(2+3\) direcciones. Si sólo hay una y su potencia
es mayor que uno, ninguno de los caracteres que caben
distingue su subgrupo \(\pi T\) o \(2T\), respectivamente.
Quedan \(T=0,C_3,C_2^2\). El último se descarta al imponer
determinante uno y no sólo unitariedad: sus tres pesos
no nulos deben formar una única órbita de longitud tres.
\(r^3\) estabiliza las tres rectas y actúa con el mismo
signo sobre ellas, porque conmuta con \(r\). Su
determinante es el cubo de ese signo, así que debe ser
\(+1\) en cada recta. Eso dejaría \(r\) de orden a lo sumo
tres. **Sólo quedan \(C_6\) y \(S_3\times C_3\).**
Para una clasificación general, distinta de esta
prueba por las monodromías, véase
[Ludl](https://arxiv.org/abs/1101.2308).

## 2. Qué ángulos fuerza la opción no conmutante

Se fija la orientación \(rba=1\), con \(a\) de orden dos
y \(b\) de orden tres. Para \(T=C_3\), las tres rectas
tienen los caracteres \(\chi,\chi^{-1},1\), con \(\chi\)
no trivial. En las dos primeras, \(r\) intercambia
los pesos, y \(r^2\) es escalar de fase \(\omega^c\),
\(\omega=\zeta^2\). Sus dos autovalores son \(\pm\zeta^c\).
La tercera recta lleva el inverso de su determinante,
\(-\omega^{-c}\). El caso \(c=0\) no es fiel (entonces
\(r^2=1\)); \(c=1,2\) se conjugan complejamente.

Se escribe \(a=t r^3\) con \(t\ne0\), pues si \(t=0\) las
tres monodromías no generarían \(T\). En las dos rectas
de peso no trivial \(a\) intercambia las rectas y tiene
espectro \((1,-1)\), y en la tercera vale \(-1\) por el
determinante. \(b=r^{-1}a\) actúa como una traslación no
trivial seguida de \(r^2\). En las dos primeras rectas
tiene autovalores \(\omega^{c+1},\omega^{c-1}\); en la
tercera, \(\omega^c\). Por tanto, salvo conjugación,
los espectros completos en potencias de \(\zeta\) son:

| Pata | Exponentes |
|---|---|
| orden seis | (1,1,4) |
| orden tres | (0,2,4) |
| orden dos | (0,3,3) |

Así, en la rama que **no conmuta**, los giros primos tienen
necesariamente, cada uno, un plano fijo. Eso era una hipótesis
en la [comparación anterior](MIXED-SIX-PRIME-PLANE.md).
Para la elevación usual de estas matrices a espinores internos,
cada giro primo puede conservar ocho supercargas y la acción
conjunta sólo cuatro: la representación de tres planos no
tiene dirección común fija, pero queda el espinor universal.
Es un conteo de la parte lineal del toro padre; no se han
excluido proyecciones adicionales o supercargas torcidas.

En la rama que **conmuta**, diagonalizar \(r\) da en cambio
los tres espectros \((0,1,5),(1,2,3),(1,1,4)\), hasta
conjugación. En el último, \(r^2\) no deja una recta fija:
los dos primos no tienen que preservar por separado ocho
supercargas. El [candidato central](MIXED-SIX-E6-CENTRAL-THREE.md)
ya tiene ese giro y un cúbico físico. Por eso el espectro
primitivo (1,1,4) por sí solo no distingue si se está
en la rama conmutante o en la no conmutante.

**Límite:** se ha derivado una restricción sobre los giros
a partir del cierre del 6–3–2 y de la acción fiel de
determinante uno **ya** en tres planos. No se deriva que
las cuerdas deban tener esos tres planos ni que el
cúbico cuántico del espejo exista. Sin esa entrada, la
cubierta no impone por sí sola el número de dimensiones
del espacio-tiempo.
[Control exacto de caracteres y espectros](../../tests/test_mixed_six_su3_triangle.py).
