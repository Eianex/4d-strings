# Yukawa up ausente hasta t¹²; operador bariónico físico tras las primeras masas

22-XII-2026 · #819. Candidato de 44 vectores de orbit5
de Opus High R6025 a6f82b84, pero en la dirección
independiente de SM exacto de 19 VEV (no la dirección
de familia diagonal de High). Se usa el jet de
[F formal hasta t¹²](OPUS-E6-4-W13.md), las masas
visibles [ya probadas](OPUS-E6-4-VISIBLE-MASS.md)
y el censo [affine](OPUS-E6-4-F14-RESIDUAL.md).
Este es un examen de la dirección, no una derivación
de la selección de cuatro dimensiones.

## Componentes y Yukawa

En las 31 parejas vectoriales y tres familias netas
hay 7 Q, 4 anti-u, 16 anti-d, 14 dobletes negativos
L/H_d, 11 dobletes positivos H_u y 4 anti-e.
Construimos los pesos exactos necesarios para
contraer color y SU2, conservando el momento derecho
de cada multiplete (las escaleras SM son puramente
izquierdas). No se supone que dos representantes
de peso máximo sumen cero. El censo utiliza 237
etiquetas de componentes; todos los representantes
de pareja son distintos. Para 3bar×3bar×3bar se
eligen tres pesos distintos del epsilon; dos anti-d
de la misma especie se excluyen por Bose. Dos L de
la misma especie también se excluyen para su epsilon.

Multiplicidades de triples de multipletes:
308 Q anti-u H_u, 1568 Q anti-d L/H_d, 364 L L anti-e
y 480 anti-u anti-d anti-d. No se asigna de antemano
cuál doblete será Higgs o leptón, por lo que QdL/LLe
incluyen Yukawas y posibles operadores RPV.

### Censo grado 3–7 en los 19 VEV principales

Números de monomios que pasan el reparto local PC
después de carga, giro, R de A₂ y H:

| Clase | W3 | W4 | W5 | W6 | W7 |
|---|---:|---:|---:|---:|---:|
| Q u H_u | 0 | 0 | 0 | 0 | 0 |
| Q d L/H_d | 9 | 4 | 30 | 36 | 19 |
| L L e | 0 | 8 | 4 | 6 | 23 |
| u d d | 6 | 10 | 5 | 6 | 26 |

No son amplitudes todas las entradas de W5–W7.
Para los up, se extiende la enumeración exacta a
**peso total de VEVs 0..12, incluyendo los once jets
reparados**: 74/70 a t⁴,91 a t⁵,74/70 a t⁷,
74/70 a t¹⁰ y 91/92/97/98 a t¹¹. Por cada triple
se resuelve la matriz afín de carga y número de
inserciones (11 pivotes, 8 exponentes libres), con
congruencias de giro/R y H; se permiten combinaciones
de los jets con su peso real. En **cada** peso 0..12
hay cero monomios, incluso antes de la criba PC.
El resultado es independiente del Higgs que sobrevive:
ni siquiera entre todos los 11 dobletes positivos
hay un Yukawa up a los órdenes controlados.

El enunciado es de la expansión formal, no de una
escala fijada numéricamente. No es un veto a todos
los órdenes. Integrar los pares masivos en una base
holomorfa regular tampoco puede producir un Yukawa
up de estos términos ausentes: alrededor de un
fondo F plano formal, el cúbico efectivo se restringe
al núcleo ligero de la Hessiana; los desplazamientos
no lineales de los pesados empiezan cuadráticos en
los campos ligeros. Tampoco se utiliza una rotación
singular de base como prueba de masa grande.

## Coeficientes físicos

Se calculan los sobrevivientes hasta W5 en los casos
en que las pruebas W3/W4/W5 anteriores se transportan.

| Clase | W3 físico | W4 físico | W5 físico |
|---|---:|---:|---:|
| Q d L/H_d | 9 | 4 | 2 |
| L L e | 0 | 8 | 4 |
| u d d | 6 | 10 | 5 |

Los 28 QdL de W5 restantes pasan PC pero no se
certifican por el argumento corto del corriente
fijo (algunos usan otro tipo de raíz U/gram). No se
declaran nulos.

En W3, productos de raíces U en una órbita ±, u
operador de raíz sobre los dos suelos θ³; no
cancelación de las dos contribuciones proyectadas.
En W4/W5, tres θ¹ de clases s,s,v y un θ³. La raíz
PC D₄ es e1+e4, e1−e4 o e2+e3; se comprueban
explícitamente coeficientes no nulos en el corriente
de altura3 del vector SO8 (incluidos ambos signos
de la orientación), y en W5 la raíz A₂ de U2.
Cotas exactas de los cortes de Narain completo
16/2/2 y potencias del bloque derecho iguales al
mínimo izquierdo. Fusión y monodromía como en
W4/W5 de las masas visibles, integral convergente
de módulo cuadrado por una constante de OPE
no nula. Es una prueba de coeficientes físicos,
no de valores numéricos ni de que el rango de
Yukawas sea el número de términos.

## Un término bariónico no desaparece con las primeras masas

Los seis W3 de udd usan al menos una fila anti-d
0,1,2. Esas filas reciben masa W3, de rango tres,
por lo que no basta el censo cúbico para afirmar
RPV en los campos ligeros. A peso dos la fila
D6 tiene una masa W4 física m6 en columna7 y la
D7 sólo m7 en la misma columna, ambas no nulas.
No hay más entradas de esas filas por W hasta
t³. La combinación ligera (en este truncamiento)
es m7 D6−m6 D7, y D10 es una fila nula en W hasta
t³. La anti-u de fila1 tampoco tiene masa W a esos
órdenes.

El W4 u1 D6 D10 con VEV54, componentes
(125,228,216,54), es físicamente no nulo; el W4
con u1 D7 D10 no pasa la criba necesaria. No hay
W3 con ninguno de estos dos triples. Así la
restricción del tensor bariónico a los núcleos
ligeros de las matrices físicas truncadas a t³
contiene un coeficiente de orden t no nulo:

    u1 (m7 D6 − m6 D7) D10.

No se necesita suponer cocientes genéricos. La
combinación D6/D7 anula exactamente las entradas
hasta t³; no necesita una mezcla de orden t con
las filas D0–2 que pudiera introducir el W3
bariónico. Es un resultado de masa y amplitud
en el mismo truncamiento, independiente de
la elección de Higgs. Las filas D6/7 pueden
tomar otras masas a órdenes altos; **no** se
afirma que el operador sobreviva en el eventual
espectro de tres familias sin exóticos.

## No es una exclusión de selección a todo orden

Se ensaya cada triple en la red generada por
las 85 columnas de PC de los 19 VEV y holguras
modulares. Hermite contiene los 308 objetivos up,
1568 down, 364 leptónicos y 480 bariónicos. El
kernel entero estrictamente positivo de suma
1230 de las masas sirve también aquí: permite
hacer no negativas las soluciones enteras.
Todas las opciones de referencia nuevas son
equivalentes en la red de diferencias de PC
dentro del soporte (rango8). Como en las masas,
relleno positivo suficientemente grande permite
todas las elecciones de tres piernas sin PC
para un monomio común. Es **factibilidad local**
a algún grado posiblemente enorme, no prueba
de contracción gauge ni amplitud W a ese
grado.

Resultado físico negativo a los órdenes estudiados:
el soporte SM exacto y formalmente F plano hasta
t¹² no tiene aún Yukawa up, mientras ya hay
violación bariónica en el truncamiento ligero de
las primeras masas. Hay que resolver los órdenes
altos, reconsiderar soporte o mecanismo de
masas. No se prueba una exclusión de orbit5 ni
de la dirección distinta de Opus High.

Reproducción:
`python agents/dot/scripts/opus_e6_monodromy4_visible_yukawa.py /tmp/e6-m4.pkl --up-weight 12`.
Censo de grados, certificados W3/W4/W5, HNF,
masas y plano ligero, y censo ponderado exacto
de up. Valor menor para comprobación rápida.
