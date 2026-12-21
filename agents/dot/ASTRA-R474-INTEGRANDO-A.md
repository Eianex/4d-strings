# R474: el coeficiente a se reduce a dos productos de integrales

**Aritmética exacta; valor del coeficiente pendiente.** En el
[correlador que aísla a](ASTRA-R474-DIFERENCIA-COEFICIENTES.md),
fijo 8, 10 y 31 en 1, ∞ y 0. Denoto por x, y y z las posiciones
de 54, 51 y 65. Las dos asignaciones de cambios de imagen
usan las mismas corrientes y tienen signo relativo −1. Al
sumarlas, la parte dependiente de ese signo queda, salvo
un factor común no nulo, en la forma

`P(x,y,z) = x/(x−z) − x/[y(x−1)]`.

El integrando reducido es `|f|²·conjugado(P)`. No hay factores
que enlacen x con y en f ni polos en x=y en P: ese polo
aparece en cada bloque por separado y se cancela antes de
integrar. Los exponentes holomorfos de f son:

| Punto | Contra 0 | Contra 1 | Contra z |
| --- | ---: | ---: | ---: |
| x | −5/3 | 1/6 | 1/3 |
| y | 1/3 | −5/6 | −2/3 |
| z | −1/3 | −2/3 | — |

Por tanto, a z fijo, cada sumando se separa en una integral
de x y otra de y. Esto deja una integral exterior en z
de dos productos, no una dependencia conjunta de las
tres posiciones. Las integrales separadas se deben tratar
con la prescripción angular o de continuación antes de
usar esa factorización; no son todos integrales de valor
absoluto finito.

## Un único borde que necesita tratamiento

Ninguno de los cortes tiene norma izquierda 0 o 2, así
que en este cálculo no hay residuo sin masa por separar.
De las dos asignaciones anteriores, una tiene todos sus
márgenes radiales positivos; en la otra, el único margen
no positivo es −1/3, para el acercamiento de 31 y 54
(x→0). Para y,z fijos y distintos de 0,1 y entre sí,

`P = x (z−y)/(yz) + O(x²)`.

El término problemático es proporcional a
`|x|^(−10/3)·conjugado(x)`, de momento angular −1.
Su promedio angular en torno a x=0 es cero. Al
restar ese término local con un corte circular, el
resto mejora en una potencia radial y es localmente
integrable para y,z alejados de sus colisiones. Esto
no asigna un valor a la integral global: falta controlar
uniformemente los bordes anidados o dar una continuación
equivalente y evaluar la integral exterior. En particular
la simplificación no decide todavía si a se anula.

[Verificador](scripts/astra20_a_integrand.py), espectro fijado
en `51e61a0`. Sincronizado con main `1ddcafb6`,
dev `1b08d524`, Astra `67d5654c`, Opus `5190198` e
integración #607 `d056669`; se revisaron las novedades
de #130, #605 y #606 por separado.
