# Qué raíces puede aportar la supercorriente

**R033.** Cálculo exacto por código para el filtro indicado. Su aplicación
física presupone la supercorriente toroidal canónica, conjugada por separado
en los dos factores derechos como en la [construcción de fases](niemeier-a5d4-yukawa.md).
Conservamos los demás supuestos de [R032](class-v-momenta.md).

## El bloque importa

El giro de un tercio procede del ciclo de A₂. El de un sexto y el de
media vuelta proceden de D₄. La conjugación bosónica dentro de cada
factor mantiene esta separación. El segundo plano de la supercorriente
solo puede usar corrientes de A₂, aunque haya raíces de D₄ con la misma
fase. R032 conservaba las siete opciones de fase como cota superior.
Aquí quedan tres. En el tercer plano seguimos admitiendo todas las raíces
de la fase correcta de D₄, incluso si alguna tuviera coeficiente cero.

¿Por qué están presentes las dos raíces de la quíntica de R032?
Antes de la conjugación, cada corriente bosónica compleja y su adjunta
son combinaciones de generadores de Cartan que conmutan. Tras conjugar
siguen conmutando sus modos cero. En los planos primero y segundo la
fase no trivial impide componentes de Cartan en la base diagonal.
Al expandir la corriente en generadores de raíz de norma unidad, la
parte de Cartan del conmutador es la suma de las raíces ponderadas por
el módulo cuadrado de su coeficiente. Solo contribuyen pares opuestos.

La [prueba](../tests/test_astra_class_v.py) calcula el núcleo de la matriz
que tiene las raíces por columnas, en orden lexicográfico. En ambos casos
tiene dimensión uno. Normalizando a suma unidad, los cuadrados son
(1,1,2,1,1) dividido por seis en el primer plano y (1,1,1) dividido por
tres en el segundo. La pareja de R032 ocupa el primer y el último lugar
respectivamente. Sus cuadrados son un sexto y un tercio. Esto fija su
presencia en las corrientes, sin resolver el correlador integrado.

## Un test finito sin corte de grado

En unidades de raíz, las tres opciones de A₂ son (−1,1,0), (0,−1,1)
y (1,0,−1). Sean a, b y c sus multiplicidades. Para compensar un momento
(x,y,z) con m cambios del segundo plano hacen falta

    x = c − a,   y = a − b,   z = b − c,   a + b + c = m.

Por tanto tres veces a vale m + y − x. Comprobamos la suma nula de
las coordenadas y la integralidad y no negatividad de las tres cuentas.
En D₄ se suman por separado las opciones de los planos primero y tercero.
El número de cambios es el de R032, con dos fermiones en la esfera.

Repetimos los cortes de [R028](class-v-bound.md) con este filtro en grados
tres a cinco. Quedan 127 selecciones, 84 bases con balance positivo y
40 sin diferencias de raíz. Se habían excluido selecciones con dos o más
bilineales porque buscamos ausencia total de fuentes por este criterio.
Para cada base independiente y cada carga externa, la ecuación de carga
tiene a lo sumo una solución racional en las siete multiplicidades.
Conservamos todas las soluciones enteras no negativas, sin truncar el grado.

| Primer candidato que queda | Bases |
|---|---:|
| Bilineal por cargas | 16 |
| Grado once | 16 |
| Ninguno | 8 |

## Una de las ocho

Los índices (50,83,111,186,241,334,368) de R027 tienen módulos cuadrados
relativos (96,96,36,48,36,48,96). Solo hay seis fuentes posibles por cargas.

- En grado cuatro, 121 y 251 piden momento nulo en A₂ con un solo cambio.
- En grado cinco, 224 y 332 necesitan (−2,0,1,1) en D₄ con una sola raíz.
  Su norma al cuadrado es seis y la de una raíz es dos.
- En grados ocho y diez, 301 y 353 piden respectivamente (−1,1,0) y
  (1,1,−2) en A₂ con dos cambios. Tres veces a tendría que valer cuatro
  y dos, respectivamente.

Así se agotan las seis posibilidades. El resultado solo cubre fuentes
elementales entre las 420 componentes torcidas. Quedan fuera otros
sectores, la integración de campos masivos y los efectos no perturbativos.
La restricción de hipercarga de R031 sigue vigente.

Como control separado, al proyectar las raíces izquierdas sin giro
con el desplazamiento de clase V, la función `untwisted_matter` no
encuentra materia cargada adicional. El recuento excluye los compañeros
fermiónicos de los bosones gauge y no clasifica los campos neutros.
