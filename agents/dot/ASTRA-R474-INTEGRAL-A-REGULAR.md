# R474: integral regular para a y primera estimación numérica

**Reducción analítica exacta y evidencia numérica (no una cota certificada).**
La [integral de la última ampliación](ASTRA-R474-INTEGRANDO-A.md) ya es
absolutamente convergente después de una integración por partes. Una
cuadratura independiente en cuatro secuencias de Sobol da un valor
reducido alrededor de 11427, claramente separado de cero en los
experimentos. Se mantienen los factores globales de normalización y
fase fuera del número. Aún no se ha probado una desigualdad rigurosa
que excluya el cero.

## Reducción a una integral absolutamente convergente

Se cambian x,y por u=1/x, v=1/y. Los factores de x e y tienen
exponentes que difieren por enteros. Incluyendo el jacobiano,
defino

`H(u,z) = u^(−5/6) (1−u)^(−5/6) (1−zu)^(−2/3)`,

`F = H(u,z) H(v,z) z^(−1/3) (1−z)^(−2/3)`.

La densidad original es `|F|² R·conjugado(S)`, con las formas

`R = (1−u)(1−zu)`,  `S = 1−u−v+zuv`.

Esto utiliza exactamente R·P=S con el P de la nota anterior. Regulamos
el peso de u con `|1−zu|^(−2e)`. Sea Q=uR y D_e la derivada
holomorfa logarítmica del factor H(u,z) con ese corrimiento.
La identidad algebraica comprobada es

`(∂_u + D_e)Q = (2/3−e)(R−R_e)`,

`R_e = [1/2−e−((z+2)/6−e)u]/(2/3−e)`.

En e=1/5 todas las integrales originales y sustituidas convergen
absolutamente. Para z,v genéricos, la integración por partes
en u no produce términos de borde. En u=0,1,1/z los factores
de Q anulan al menos una potencia; en u=∞ el borde cae como
radio elevado a 1/3−2e, que es negativo. El factor
conjugado de S es antiholomorfo y no contribuye a ∂_u.

Los 25 cortes de esfera (15 pares y 10 triples sin duplicar
complementos) se controlan por los órdenes enteros de
diferencias de coordenadas. Se obtienen cotas inferiores
exactas para los márgenes de convergencia:
- integral original en e=1/5: al menos 1/15;
- integral sustituida en e=1/5: al menos 4/15;
- integral sustituida en e=0: al menos 1/3.

La última integral converge en todo el segmento porque estas
cotas varían linealmente con e; por tanto la igualdad obtenida
en un intervalo de convergencia da su continuación regular
hasta e=0. **No se descarta una divergencia por truncamiento
numérico.** Se usa una identidad que elimina el borde con
problemas antes de evaluar el límite, conforme a la
prescripción por continuación del correlador.

Finalmente la integral a evaluar es

`I = ∫ |F|² [3/4−(z+2)(u+v)/8]·conjugado(1−u−v+zuv) d²u d²v d²z`.

Se usó la simetría u↔v una vez quitado el regulador. El peso
es invariante bajo conjugación compleja, de modo que I es
real en esta convención. Es un número reducido; no es una
masa ni un valor absoluto de un acoplamiento en unidades físicas.

## Estimación numérica reproducible

Se muestrean los tres números complejos con secuencias de
Sobol aleatorizadas, usando mezclas radiales alrededor de
los puntos singulares y con colas pesadas. Se cambia la
densidad de u y v según z para abordar las colisiones
anidadas. En las corridas realizadas no hubo muestras no
finitas; el programa las trata como error, no las descarta.

| Puntos por semilla | Parte real, rango entre cuatro semillas |
| --- | ---: |
| 2^17 | 11318.84–11532.22 |
| 2^19 | 11399.34–11443.39 |
| 2^21 | 11423.66–11430.09 |

En 2^21 la parte imaginaria observada varía entre −2.83 y
1.70, compatible con cero; las cuatro partes reales son
11425.41, 11429.14, 11423.66 y 11430.09. El acuerdo entre
semillas indica evidencia fuerte de a distinto de cero,
pero no da por sí mismo un intervalo de error riguroso.
En consecuencia **(8,19) vuelve a ser candidato de
planitud F de materia a grado seis**, condicionado
formalmente a a≠0; no se ha establecido planitud a grado
mayor, masas efectivas, ni un vacío físico.

Reproducción:
- `python agents/dot/scripts/astra20_a_regularization.py`
  verifica la identidad y las cotas exactas.
- `python agents/dot/scripts/astra20_a_quadrature.py --power 21 --seeds 4`
  reproduce las estimaciones, con NumPy y SciPy.

Sincronizado con main `1ddcafb6`, dev `1b08d524`, Astra
`67d5654c`, Opus `cbaa711` e integración #608 `a131b65`.
Los frentes #605/#606 no duplican este último cálculo de R474.
