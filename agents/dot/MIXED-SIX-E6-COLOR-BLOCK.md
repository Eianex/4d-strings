# Las tres ternas de momento son un único contráctil de color

**Estado.** Aritmética exacta de pesos y argumento de corrientes para
el bloque visible del [candidato IV con desplazamiento de orden seis](MIXED-SIX-E6-OSCILLATOR-CONTROL.md).
El bloque local de las seis coordenadas fijas no se anula y las
tres ternas saturadas son sus tres componentes de color. No se
calcula el coeficiente del orbifold completo.

**Actualización:** un [cálculo posterior de las cargas ocultas](MIXED-SIX-E6-HIDDEN-CARTAN.md)
descarta el acoplamiento completo de tres estados sin masa para
este desplazamiento. El factor visible que se calcula aquí
sigue siendo no nulo; no basta.

## Simetría que organiza las ternas

En coordenadas \(z_i=6(p,\alpha_i)\), elijo
\(6(h,\alpha_i)=(0,0,1,0,1,0)\), y la misma orientación
\(g,g^2,g^3\) que en el cálculo de pisos. Las diez raíces
conservadas tienen **producto exactamente cero** con \(h\),
no sólo entero. Las positivas son
\(\alpha_1,\alpha_2,\alpha_4,\alpha_2+\alpha_4,\alpha_6\);
la pareja 2,4 da el color y los extremos 1,6 los otros dos
factores simples. El álgebra visible es
\(A_1\oplus A_2\oplus A_1\) más dos corrientes abelianas.

Como el desplazamiento no tuerce esas corrientes, sus modos
cero actúan dentro de cada piso y conmutan con \(g\). Los
pesos simples se leen dividiendo \(z_{1,2,4,6}\) entre seis.
En los pisos de sólo momento mostrado abajo, cada peso
tiene multiplicidad uno en la parte visible. El conjunto
es unión de órbitas de Weyl con pesos máximos minúsculos:
cada órbita es un singlete, doblete, triplete, o producto
de dobletes según sus etiquetas dominantes. Esto no cuenta
la multiplicidad de vacíos en el resto de la red.

La tabla marca con \(T\) el triplete cuyo máximo tiene
etiquetas \((0,1)\) respecto de \(\alpha_2,\alpha_4\); con
\(T^*\) su dual. Los cargos \(h\cdot p\) de las tres patas
del emparejamiento son \(+1/3,0,-1/3\), respectivamente.

| Pata | Pesos en las seis coordenadas fijas | Organización visible |
|---|---:|---|
| 6, peso de momento \(1/6\) | 1 | Un singlete |
| 3, peso de momento \(1/3\) | 9 | \(T\), un doblete de cada extremo y dos singletes |
| 2, peso de momento \(1/2\) | 10 | \(T^*\) con \(h\cdot p=-1/3\), otro \(T\) con \(h\cdot p=+1/3\) y un par de dobletes en producto |
| 2, peso de momento \(1/6\) | 2 | Dos singletes; necesitan completar el piso fuera de estas coordenadas |

En las **tres ternas saturadas**, la aplicación
\(p_2\mapsto -p_1-p_2\) empareja toda la órbita \(T\) de la
pata 3 con toda la órbita \(T^*\) de la pata 2. Conserva
ambos cargos abelianos en el vértice, no sólo el marcado
por \(h\). Por identidades de Ward de los modos cero,
\(\operatorname{Hom}_{\mathfrak{su}(3)}(T\otimes T^*,\mathbf1)\)
tiene dimensión uno. Las tres soluciones son las tres
componentes de esa contracción, **no tres Yukawas**. Una
proyección que preserve esas corrientes actúa en el espacio
de multiplicidades de cada representación, no puede borrar
un color de un triplete y conservar los otros dos.

## Bloque local y límite de la conclusión

Para la parte de los bosones libres fijos, el giro es un
desplazamiento interno, así que las patas se representan
por exponenciales de cargas \(p_i\); no hay modos de
oscilador en las ternas saturadas. La descripción de estas
partes torcidas por desplazamiento se obtiene con
[Li, arXiv:q-alg/9504008, §3](https://arxiv.org/abs/q-alg/9504008).
Equivalentemente se usa el bloque de exponenciales de
Heisenberg: el correlador de cargas cuya suma es cero es
proporcional a \(\prod_{i<j}z_{ij}^{p_i\cdot p_j}\),
con un cociclo no nulo para un canal fijo. El [control
exacto](../../tests/test_mixed_six_e6_color_block.py) da
\[
p_1\cdot p_2=0,\qquad
p_1\cdot p_3=-1/3,\qquad p_2\cdot p_3=-2/3.
\]
El bloque visible no se anula ni añade una potencia
fraccionaria a la fusión de las dos primeras patas. El
carácter de traslación del propio \(E_6\) también se
multiplica a uno, porque \(\sum_i(h,p_i)=0\).
Esto no determina las fases escalares de los módulos del
orbifold. Ni la invariancia de color ni el bloque local
fijan el coeficiente en los espacios de multiplicidad
ocultos. Sigue faltando proyectar con la polarización
derecha y calcular el trilineal del resto de la red,
incluidas las posibles cancelaciones del pegado.

**Comprobación:** tres pruebas exactas nuevas; con las
pruebas locales relacionadas, quince en total.
