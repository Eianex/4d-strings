# F14: resolver los Cartans degenerados antes de invertir la Hessiana

22-XII-2026 · #819. Continúa [F hasta t¹²](OPUS-E6-4-W13.md)
y [W7 físico de fila100](OPUS-E6-4-W7-F100.md). **No se ha
demostrado F14 plana ni una obstrucción no nula a F14.**
Se reducen seis filas a un par ligado por Ward y se
prueba por qué su reparación tardía más obvia no sirve.
Es indispensable descomponer los cinco componentes
neutros de los renglones 2 y 79: no son escalares únicos.

## Censo en el jet ya reparado

Las nuevas partes 74/70 a potencia10 no tienen entradas
de Hessiana peso3, ni 91/92/97/98 a potencia11 de peso2.
La enumeración independiente de carga exacta, giro,
H y PC en t¹³ con los once jets reproduce los diez
W14 que ya se veían en el fondo anterior, filas
9,13,14,45,49,65. No aparece otra fuente que dependa
de las seis reparaciones recién añadidas. La versión
acelerada del censo descompone la matriz de carga de
los 19 VEV originales, con grado total, en 11 columnas
pivote y ocho variables libres; se enumeran únicamente
los exponentes libres no negativos y se verifican
exactamente congruencias y partes pivote enteras y
no negativas. El censo de t¹³ coincide monomio por
monomio con el MITM anterior.

## Cuatro filas resueltas

- Fila9: (9,0,1,7,33,38,42,42,51,51,54,80,84,106).
  Las tres θ¹ tienen la misma proyección A₂ pura izquierda
  de W13; los cuatro U0,U1,U42,U42 son las mismas raíces
  fijas, las otras piernas proyección cero. Tomar las
  tres θ¹ como las tres piernas sin PC fuerza los siete
  U2 al mismo PC derecho. Los pasos H son (1,7,3).
  La identidad de cuatro corrientes de W13 se aplica
  sin cambio y anula el W14 por suma de amplitudes
  a momento externo genérico. Incluso sin ese veto,
  22 tiene un W3 físico aislado a fila9.
- Fila65: su W14 es el W11 de fila65 vetado en F11,
  multiplicado por el singlete U0U1U42. Los dos E
  son campos idénticos, el tensor familiar T simétrico
  y el epsilon de grupo1 antisimétrico. Cero de gauge.
- Filas13,14: dos nuevos jets de 8,12 a t¹² con W3
  (13,8,38),(14,8,37),(14,12,33); cada uno tiene
  exactamente una órbita ± de productos de raíces
  con suma cero, por lo que su coeficiente no se anula.
  La primera columna llega a 13 y14, la segunda sólo a14,
  con lo que se cancelan ambas (y no hay fugas a t¹³).
  No se necesita evaluar sus W14.

Una única raíz de Ward lleva 46→45 y 50→49, ambos
productos −1/2. Queda una fuente independiente en el
par45/49: tres W14 por fila, no probados aún cero
ni no nulos.

## Por qué no basta añadir el jet 16 a t⁸

La Hessiana de fondo de peso ≤5 de la columna16 tiene
sólo tres entradas: dos W7 físicos de las filas45/49
(derivada de T333 del análisis F9, no nula) y un W3
cruzado (79,16,91) que usa la corrección δ91 a t⁵.
Ese W3 es físicamente no nulo en su tensor gauge:
el único invariante de (anti3,anti6), (3,anti3)
y el adjunto familiar se fija por el cúbico físico
(91,100,38). δ91 es no nula, por el cálculo físico
del W7 f100. El renglón 79 es un conjunto de cinco
singletes SM de peso Cartan cero en varios adjuntos,
no un único campo. Sólo la parte Cartan de SU3
familiar recibe esa fuente. También el renglón2
de sector0 tiene dos componentes del Cartan familiar.

Para ver la dirección exacta, escribimos U2 como
U_i,ab simétrico en dos antiíndices familiares
y el multiplete de 91,96,104 (θ³) y 18,19 (U1)
como T^i_c. La contracción del primer SU3 fija i.
En el familiar anti6⊗anti3 = anti10 + 8, multiplicidad
uno del adjunto; el tensor es V^c_d =
epsilon^(abc) U_ad T_b, de traza cero.
El acoplamiento del sector U1 es no nulo por
(13,8,38), el del sector θ³ por (91,100,38).

Los pares relevantes tienen componentes:

| Par | U familiar | T familiar | Dirección diagonal |
|---|---|---|---|
| 16,91 | 23 | 1 | (0,+1,−1) |
| 33,96 o 33,19 | 13 | 2 | (−1,0,+1) |
| 10,18 o 10,104 | 12 | 3 | (+1,−1,0) |

Primer factor: los pesos de U y T son opuestos en
todos estos pares, por lo que el invariante anterior
es el único. Las dos últimas direcciones son
linealmente independientes entre sí, y la primera
no es proporcional a la segunda. Los VEV 18,33,104
son no nulos.

En el fondo F14 no hay fuentes en 2 ni 79. Se buscan
sólo una nueva parte de 16 a t⁸ y correcciones
arbitrarias a t¹² (éstas sólo entran vía W3 a t¹³).
Las únicas entradas de Hessiana de peso1 en 2 son
(2,10,18) y (2,19,33), los únicos tensores de
Cartan de esa fila. Resolver F2 en sus **dos**
componentes obliga δ10=δ19=0. En 79 los nuevos
cúbicos son (79,10,104) y (79,96,33).
Tras δ10=0, δ96 sólo cambia la dirección (−1,0,+1)
y no puede cancelar la fuente de δ16 δ91 en
(0,+1,−1). Es necesario δ16=0 en este esquema.

Así, si la fuente de45/49 resulta no nula, **no**
se resuelve con 16 a t⁸ + correcciones a t¹².
Si resulta nula no hace falta ese jet. El argumento
no excluye otras reparaciones de potencias intermedias:
79 también tiene entradas de peso4 con columnas55/59
y de peso5 con 66/63. Deben analizarse sus tensores
gauge completos y las restricciones a órdenes
menores, o determinar las tres amplitudes W14
de una fila. No se asigna un número genérico a
ninguna de ellas.

Código `opus_e6_monodromy4_F14.py /tmp/e6-m4.pkl --screen`
reproduce la criba affine, los cúbicos, las direcciones
de Cartan y las entradas de Hessiana. F formal t¹²
sigue siendo el último orden demostrado.
