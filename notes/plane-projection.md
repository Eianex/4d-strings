# R2302 · Qué fuerzas ven las familias al permutar los planos

**Cálculo exacto y argumento de representaciones.** Para el giro de Weyl
por bloques de [R1501 y R1507](https://github.com/Eianex/4d-strings/blob/6f73940/notes/front-a-7.md),
el álgebra de un levantamiento y sus familias singletes ya figuraban en
[R1803](https://github.com/Eianex/4d-strings/blob/6f73940/notes/front-b-36.md).
La pregunta de R2206 motiva extender el control a los ocho signos quirales
y calcular el ángulo de los planos. No se presupone que los intercambios
de Leech actúen sobre los operadores de esta otra teoría.

## Cálculo local

Tomamos los seis bloques D₄ de la red de Niemeier, cuyas únicas raíces
son las de los bloques individuales. En el marco de desplazamiento de
R1501 se mantienen 22 corrientes de Cartan. En los primeros cuatro bloques
el plano fijo tiene coordenadas (x,y,y,y). Uno se reserva para el
espacio-tiempo. Los otros tres llevan los triángulos de cargas.
Los desplazamientos están escritos en sextos. En cada bloque de carga
el desplazamiento base es (0,2,0,−2) y se suma (a,b,b,b).

El plano entero tiene base (2,0,0,0) y (−1,1,1,1). Para que una traslación
sea dual deben ser enteros a/3 y (−a+3b)/6. Se generan así (3,1) y
(0,2) en las coordenadas (a,b). Partimos de (±2,0), un vértice por
orientación. Las diferencias entre vértices del mismo triángulo son
traslaciones duales. Cada signo da seis residuos distintos módulo seis.
Incluir todos cubre incluso combinaciones que pudiera prohibir el pegado.

Probamos las 24 raíces con dos entradas ±1. Sobreviven las de producto
escalar divisible por seis con el desplazamiento escrito en sextos.
En los doce casos quedan dos raíces u,v de cuadrado dos y producto −1,
su suma y las tres opuestas. Dan un A₂ por bloque. Los bloques restantes
con desplazamiento (3,2,1,0) no retienen raíces. En el bloque reservado
tampoco sobrevive ninguna perpendicular al plano. Así, en este marco y
sin vectores torcidos adicionales, el álgebra es su(3)³ más 16 corrientes
abelianas, con 22 + 18 = 40 generadores. No se determina el cociente
global del grupo.

## Por qué las tres fuerzas dejan intactas las familias

Sobre la base u,v la matriz de productos escalares tras proyectar al plano
fijo es exactamente dos tercios de la original. Esto vale para cualquier
combinación lineal, no solo para las seis raíces. El tercio restante del
cuadrado de la longitud está en direcciones ortogonales. Por ello, cada
raíz de cuadrado dos proyecta a un vector de cuadrado 4/3.

En el primer sector suponemos la clase triangular en cada bloque y el
límite de cuadrado 1/3 para la carga total de un estado sin masa. Cada
plano cuesta como mínimo 1/9, de modo que solo caben sus tres vértices.
En sextos son (2,0), (−1,1), (−1,−1), o sus opuestos. La diferencia entre
dos estados tiene cuadrado a lo sumo 3 × 1/3 = 1. Ninguna raíz proyectada
cabe en esa diferencia. Como los generadores de raíz sin torcer preservan
el sector y el nivel, anulan cada estado. Sus conmutadores también.
El resultado incluye las multiplicidades degeneradas y no depende de
cancelaciones en el índice. No excluye materia cargada en otros sectores.

Pruebas en `tests/test_plane_projection.py`. Las hipótesis corresponden
al modelo por bloques. El otro giro con trialidad entre componentes de
R1980 y la pista de doce puntos de R2127 quedan fuera.
