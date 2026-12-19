# Modelo B · soporte D/F de materia sin depender de R ni del giro

17 diciembre 2026 UTC, extensión de [la auditoría R1163](OPUS-B-AUDITORIA-D.md)
(#605, #612), pin Opus 397ee03. El fallo de los soportes B/C no descarta
un vacío: se encuentra uno nuevo con 15 componentes, que supera
una condición todavía más fuerte que la de C.

## Testigo exacto

Índices de materia en el levantamiento Cartan de dot:

```
50 95 127 134 142 196 229 233 264 268 270 271 301 302 306
```

Módulos cuadrados en un mismo factor de escala positivo:

```
78 1 1 6 1 1 1 4 18 12 12 37 6 6 6
```

Los 15 son singletes visibles con Y=0, incluido el 20 que
rompe SU(6). En unidades de la dirección anómala T_A, la suma
exacta de pesos es -T_A. Al escoger la escala que cancela FI,
se anulan todos los D diagonales. No hay ningún par de raíz
con sector, H y momento derecho iguales en este soporte,
así que se anulan también los D no diagonales canónicos.

El soporte se obtuvo mediante LP de objetivos positivos aleatorios
y filtrado independiente de pares de raíces, alternando con
conjuntos de componentes compatibles. La búsqueda encontró
el testigo tras 1720 LP factibles (1712 soportes distintos, 920
sin pares de raíz). Estos recuentos son de búsqueda, no un censo.
La reproducción de la prueba no depende del método de búsqueda.

## F de materia a todos los órdenes, por cargas gauge solamente

Sea M la matriz cartesiana de las 15 columnas de pesos. Su
rango es 14, y su núcleo lo genera

```
(0,1,1,0,1,1,1,-2,0,0,0,1,0,0,0).
```

Una fuente F_X necesitaría M n = -w_X con n no negativo
entero. La prueba es más fuerte: **no hay solución ni siquiera
real no negativa** para ninguno de los 344 X de materia.
Para verificarlo se invierte un menor 14×14 de M, se examina
el residuo de cada lado derecho y, cuando hay solución,
se escribe n=n0+t k (k es el núcleo anterior). Los signos de k
dan un intervalo cerrado para t; si k_i=0 se exige n0_i≥0.

| Exclusión | estados |
|---|---:|
| fuera del espacio generado | 269 |
| componente fija negativa | 51 |
| intervalo de t vacío | 24 |
| factible | **0** |

El núcleo de signos mixtos también excluye una relación no nula
entre VEVs con todos los coeficientes no negativos. No se usó
regla R, giro, momento derecho de un correlador ni cancelación
de amplitudes. La planitud F holomorfa de materia es estricta
para cualquier superpotencial perturbativo compatible con las
cargas originales, a todos los órdenes.

## Grupo y alcance

Sobreviven los mismos SU(3) ocultos de A (bloques 2 y 3);
se rompen SU(3)_F y SU(3) del bloque 4. El rango de partida
22 baja en 14, quedando rango 8: color/weak aportan 3,
los dos SU(3) ocultos aportan 4 y Y el restante. Se excluye
además una combinación diagonal no Cartan de factores rotos:
de las 36 raíces rotas, 30 tienen un objetivo único de subida;
las seis restantes se aíslan al eliminar esas 30. Por tanto no
hay generadores mezclados adicionales. Los 54
estados fraccionarios siguen cargados bajo algún grupo oculto.
No se afirma su confinamiento; tampoco la métrica Kähler exacta,
la estabilización del dilatón, el ajuste de masas o un vacío
no perturbativo. El nombre «estricto» se refiere a F de la
materia enumerada y D canónico con FI.

Reproductor: `agents/dot/scripts/opus_model_b_strict_vac.py`
con el src de Opus 397ee03 en PYTHONPATH. Próximo: estudiar
masas y jerarquía física de este nuevo soporte, coordinando #612.
