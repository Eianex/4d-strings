# R474: qué protege cuatro pares en el soporte A

**Aritmética exacta, con prueba de esfera de dos términos.** El soporte A
de [21 campos](ASTRA-R474-SOPORTE-F7.md) deja un generador continuo
sin romper que distingue tres clases de singletes visibles de media carga.

## La obstrucción no depende de la regla R

Se toma el cociente racional de los vectores de carga por el espacio
generado por los 21 VEV (rango 11). Se orientan los singletes negativos
cambiando el signo de su peso. Hay tres clases residuales, igualmente
espaciadas; tras elegir el origen y la unidad en esa recta, sus
multiplicidades son:

| Clase | Y = +1/2 | Y = −1/2 (peso orientado) | Máximo de pares |
| --- | ---: | ---: | ---: |
| 0 | 2 | 4 | 2 |
| 1 | 8 | 10 | 8 |
| 2 | 31 | 27 | 27 |
| Total | 41 | 41 | 37 |

Una masa debe conservar la carga residual. Incluso permitiendo todos
los términos compatibles con esa carga, al menos cuatro componentes de
cada signo quedan sin pareja. Es una cota por simetría continua, no por
un truncamiento de inserciones, y no necesita calcular fases. Vale cerca
del origen mientras se mantenga ese soporte, no después de romper el
generador con campos adicionales o para un fondo distinto.

## Se necesitan como mínimo dos componentes adicionales para abrir las clases

Los 73 neutros se proyectan a 52 de carga residual cero, 11 de carga +1
y 10 de carga −1. Un solo componente que rompa el generador deja un
término D sin compensar. Hay 110 pares de signos opuestos. De ellos,
seis no tienen pares ligados por una raíz dentro de un mismo sector y
momento H, sin contar con cancelaciones entre términos D no diagonales.
Para cada par de esa clase simple se comprueba que la suma de las dos
cargas se compensa ajustando las 21 magnitudes originales. Se puede
mantener cada magnitud al cuadrado positiva añadiendo un múltiplo
suficientemente grande de la solución positiva original. Los seis
soportes de 23 componentes admiten estructuralmente las 1.681 entradas
del grafo de masas; el cálculo no implica masas efectivas.
Todos tienen candidatos F a grado seis, ninguno conocido antes:

| Par añadido | Candidatos de grado seis | Término de esfera comprobado |
| --- | ---: | --- |
| 8, 12 | 19 | pendiente |
| 8, 19 | 12 | pendiente |
| 12, 17 | 13 | fuente 40 |
| 12, 22 | 12 | fuente 35 |
| 17, 19 | 3 | pendiente |
| 19, 22 | 4 | fuente 35 |

Los testigos son (40;12,17,32,51,65) y (35;13,22,44,51,57).
Cada uno es único en su derivada de grado seis para el soporte señalado.
La norma izquierda al cuadrado es >2 en cualquier corte, por lo que no
hay polos sin masa. Con imágenes fijas hay dos bloques con igual producto
en magnitud de raíces no nulas, uno diagonal y otro con exponentes
derechos iguales a una permutación de los izquierdos. La permutación
intercambia dos de las tres piernas fijadas y conserva la tercera, y
el cociente de integrandos de los bloques no es constante. Se aplica
[la misma cota estricta de Cauchy–Schwarz](ASTRA-R474-GRADO-OCHO-ESFERA.md).
Las tres extensiones con testigo no son F-planas como direcciones rectas
cerca del origen. Quedan tres sin resolver bajo este criterio y no se
excluyen soportes con cancelaciones D no diagonales, más campos o
direcciones curvas.

## El lote de peso cero de A

Se amplió la búsqueda de fuentes de materia listadas al grado diez.
El filtro pasa cero términos; veta las 4, 6 y 3 fuentes candidatas a
grados 8, 9 y 10, respectivamente. El único lote de carga izquierda
cero hasta ahí es el de grado ocho (13,24,37,39,42,44,51), de giro
total cero. Una fuente interna omitida de peso cero tendría que ser
no torcida. En el sector NS no torcido a masa nula y peso izquierdo
cero, el oscilador izquierdo `α_{-1}` es invariante ante el
corrimiento, y el oscilador fermiónico interno derecho tiene fase
no trivial en cada uno de los tres planos (1/6, 1/3 y 1/2 de vuelta).
Su producto no se proyecta a un escalar interno. Esto es la condición
de no tener deformaciones Narain invariantes: véase [Groot Nibbelink
y Vaudrevange, JHEP 04 (2017) 030](https://link.springer.com/article/10.1007/JHEP04%282017%29030).
Se deja fuera el multiplete gravitatorio universal, incluido el
dilatón; no se afirma planitud F completa ni estabilidad.

[Verificador](scripts/astra20_support_a.py) con el espectro fijado
en `51e61a0`. Sincronizado con main `1ddcafb6`, dev `1b08d524`,
Astra `67d5654c`, Opus `e18fa1a` e integración #601 `84a2558`.
La discusión de #130 sobre P47/P50 no se usa como prueba sobre R474.
