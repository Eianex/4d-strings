# R474: las dos últimas derivadas comparten un polinomio

**Resultado algebraico exacto; coeficientes de cuerda pendientes.**
En la ampliación (8,19), las derivadas 10 y 62 de las
[sexticas restantes](ASTRA-R474-PARES-FINALES.md) no son dos
ecuaciones independientes para las fases. En una base común de
multipletes, después de quitar prefactores no nulos, ambas
exigen la misma ecuación:
`a(φ₃₁φ₅₄ + φ₃₂φ₅₃) + b φ₃₄φ₅₁ = 0`.
No se ha calculado a ni b.

## Contracciones

Antes de romper las simetrías con los VEV, la órbita exacta de pesos
y sus multiplicidades identifican cuatro especies relevantes bajo
SU(3) oculto y SU(6) oculto:

| Especie | Representación | Componentes relevantes |
| --- | --- | --- |
| A | fundamental × covector | 8, 10, 12, 13 |
| B | fundamental × covector | 57, 62, 65 |
| U | singlete × tercera potencia exterior | 31, 32, 33, 34 |
| T | singlete × tercera potencia exterior | 49, 51, 53, 54, 55 |

En SU(3) sólo hay la contracción antisimétrica de las dos A y
una B. Para las fuentes 10 y 62 se intercambian los índices
SU(3) 2 y 3 de A y B sin cambiar los datos SU(6). En particular
las derivadas son, salvo convenciones de fase, +φ₈φ₆₅φ₅₁ y
−φ₈φ₁₃φ₅₁ multiplicando el mismo polinomio.

En SU(6), por el [teorema fundamental de invariantes](https://arxiv.org/abs/1609.03501),
basta emparejar los tres covectores con tres de las nueve
ranuras de U,T,T y contraer las seis restantes con el tensor
de volumen. Se simetrizan las dos T y se antisimetrizan los
dos covectores A. El espacio de coeficientes restringido a
las tres columnas es exactamente de rango dos: los dos
primeros siempre coinciden, pero el tercero es independiente.
El coeficiente no nulo ya obtenido para las fuentes 33, 49 y
55 prueba otra combinación de tensores, linealmente
independiente de a y b. No permite inferir que a sea no nulo.

## Una familia D-plana que permite cancelación, condicionalmente

Se dan dos vectores racionales de magnitudes al cuadrado,
comprobados con todos los pesos del soporte. Su segmento,
parametrizado por 0 < t ≤ 1, deja los 23 campos no nulos.
Los términos D de raíces también se anulan para cualquier
fase: no hay pesos del soporte enlazados por una raíz en un
mismo bloque de sector y momento H. En todo el segmento
`|φ₃₁φ₅₄| = |φ₃₂φ₅₃| = 1` y
`|φ₃₄φ₅₁| = √(t(59+14t)/4)`, en las unidades del testigo.

Si a ≠ 0, se elige t bastante pequeño para que el tercer
término no supere en módulo la suma de los otros dos. Sus
fases se pueden ajustar de forma independiente mediante las
fases de los campos 31, 32 y 34. Así hay cancelación
simultánea en ambas derivadas, para cualquier b/a finito.
Si a = 0 y b ≠ 0, no hay cancelación con todos los campos
del soporte no nulos. Si ambos valen cero no queda condición
sextica de materia listada. No hay lotes de carga izquierda
cero en los grados tres a seis examinados. Esta disyuntiva
no prueba planitud a grado mayor, masas ni un vacío físico.

[Verificador](scripts/astra20_remaining_invariants.py), espectro
fijado en `51e61a0`. Sincronizado con main `1ddcafb6`,
dev `1b08d524`, Astra `67d5654c`, Opus `bd20457` e
integración #603 `8c0620c`. Las fuentes de R474 son independientes
del cálculo P47 de #130.
