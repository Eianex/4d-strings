# Astra 17: el filtro del plano 3 no se justifica con un X fijo

**16 de diciembre de 2026. Revisión independiente del borrador
R400–R405 fijado en `6105e245`.** R401 clasifica el plano 2 de
forma exhaustiva. La etapa de familias, en cambio, no cuenta
todo lo que la etapa anterior puede descartar: pasa 2916 de
17 550 puntos mediante el corte de signo. La cota usada para
justificar ese descarte no se puede extrapolar del punto R356.

Sea `d_i=b′₃−b′₂` en el plano interno i, e
`y_i=(Δ₃−Δ₂)/(4π)`. El plano 2 da aproximadamente
`4πy₂ = 2,067 d₂` en los puntos comprobados. Si `d₂<0`,
el criterio a comprobar es directamente
`4πy₃ > 2,067 |d₂|`. Para `d₂=-8` el umbral es 16,54
en la diferencia sin normalizar. No basta con estimar
`4πy₃ = X₃ d₃` con `X₃≤2,53`: esa cota del cociente
no es universal.

| Copia 1; copias 0/2/3 | Par | (d₂, d₃) | y₂ + y₃ |
|---|---|---|---:|
| 000103; 0122/101003/300000 | (2,3) | (0,+1) | ≈ +0,381 |
| 000103; 2200/101000/001002 | (5,4) | (−8,+6) | ≈ −0,108 |
| 300100; 2022/000000/003000 | (3,1) | (−24,+3) | ≈ −2,806 |

Todos tienen tres dobletes netos en valor absoluto bajo el
par indicado (no un espectro completo del Modelo Estándar).
En el primer punto, que el filtro sí deja pasar, el cociente
`4πy₃/d₃` es ≈4,78. La cota racional de la cola de ese plano
es 0,00775 en `y₃`; aun restándola, el cociente supera 4,68.
El tercer punto, fuera del filtro, da otro cociente ≈4,78.
Su `d₃=+3` no está en la lista de los pares supervivientes.
**Ninguno de los dos controles descartados cambia el signo
total.** Esto refuta la cota del cociente, no la conclusión
del barrido sobre los pares efectivamente calculados, ni
demuestra que los descartes escondan un candidato viable.

## Cómo se comprobó

El [script](scripts/astra17_pruning_probe.py) usa las raíces
de la copia 1 y el mismo fondo geométrico del cálculo previo.
Enumera y suma los coeficientes con LDL racional y caracteres
exactos hasta energía total 9. Verifica los `d_i` sin masa
contra el código de Astra 17, e integra numéricamente la
parte finita con dos resoluciones, en la convención de
Kaplunovsky usada por R404. Las colas se acotan de forma
analítica y racional como en la
[nota anterior](ASTRA-R248-COTA-RIGIDA.md), sin extrapolar
los coeficientes a niveles altos. La cuadratura de la parte
finita se cruzó a dos resoluciones, no con intervalos.

La comprobación siguiente útil es una cota sobre **la
diferencia absoluta** del plano 3 por clase omitida, o un
control del índice de familias en todas las clases donde
esa diferencia pueda superar el umbral. El punto R351 con
`d₃=27` y doce familias es una razón adicional para no
convertir el máximo muestral de tres familias en un teorema.

Sincronización previa: `main 1ddcafb6`, `dev 1b08d524`,
`model/astra 67d5654c`, `model/opus-5.5-high cb9e3e01`,
continuación `astra-line17 6105e245`; #130 y #450
(abierta en `60b2e025`). Se probó sólo contra esa instantánea.
