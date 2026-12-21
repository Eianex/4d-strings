# R084 · Primer sondeo con una teoría interna interactiva

Registro R084. Continúa la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código con aritmética exacta en
`tests/test_plane_order.py::test_gepner_probe`.

## Planteamiento

[R081](transverse-selection.md) usa campos libres: 8 − d bosones internos y
otros tantos fermiones. Una teoría interna interactiva con supersimetría N = 2
los sustituye por su carga central. La anomalía del cono de luz pide
c = 3(8 − d)/2, la carga de 8 − d bosones (1 cada uno) más 8 − d fermiones
(1/2 cada uno). El intercepto con gravitino pide un flujo espectral entero,
y para ello c debe ser múltiplo de tres. Los dos valores son
c = 3, 6, 9 y 12 para d = 6, 4, 2 y 0, es decir D = 8, 6, 4 y 2.

El ejemplo más simple son los productos de Gepner de modelos minimales N = 2,
cada uno de nivel k ≥ 1 y carga central c(k) = 3k/(k + 2). Por ejemplo
c(1) = 1, c(4) = 2 y c(1) + c(4) = 3. Gepner, Nucl. Phys. B296 (1988) 757.

## Resultado

| D | c | productos | con niveles distintos |
|---|---:|---:|---:|
| 8 | 3 | 3: (1,1,1), (2,2), (1,4) | 1: (1,4) |
| 6 | 6 | 17 | 6 |
| 4 | 9 | 168 | 72 |
| 2 | 12 | 3683 | 2320 |

Las 168 combinaciones con c = 9 reproducen el recuento de la literatura
(Lütken y Ross, Phys. Lett. B213 (1988) 152; cito de memoria y no he
verificado el volumen ni la página), lo que sirve de control.

**Lectura.** Con una parte interna interactiva, la anomalía y el intercepto ya
no excluyen ni siquiera D = 8. Con campos libres, un único plano no puede
llevar una rotación supersimétrica, y esa obstrucción de R081 no tiene análogo
aquí. Los tres productos con c = 3 son, según la literatura, puntos de un toro,
es decir, de nuevo campos libres. Esto es un argumento físico y no se
comprueba aquí. Como análogo de «un plano por orden» probamos que cada factor
tenga su propio Z_(k+2), con todos los niveles distintos. Tampoco selecciona
D = 4: sobrevive en las cuatro dimensiones. En D = 8 queda (1,4), con
simetrías de órdenes 3 y 6.

## Límites

Es solo un recuento de cargas centrales. No construimos las proyecciones GSO,
la parte izquierda ni el espectro. El análogo de «un plano por orden» elegido
es uno entre varios posibles. Faltan los órbifolds de Gepner y los giros
asimétricos.
