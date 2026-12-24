# R474: un ajuste a un lazo con masas del MSSM separadas

**16 de diciembre de 2026. Ejemplo numérico y certificado de
una cota sobre la masa del multiplete más ligero.**
Para el punto con `k_Y=2` de R474 que tiene umbrales completos
en la tabla, hay un ajuste simultáneo de los tres acoplamientos
medidos si se permite que diferentes multipletes del MSSM
entren a escalas distintas. Es un ajuste de evolución a un
lazo con masas elegidas libremente, no una derivación de esas
masas ni un vacío físico comprobado.

Fondo: copia 1 `000100`, copias 0/2/3 `0120/020000/000000`,
par `(4,2)`. Se mantienen los umbrales de R474:
`(Δ_Y, Δ₂, Δ₃)=(-2,14383;43,60550;48,42922)`, con
`δ=Δ/(4π)` y normalización de hipercarga de R402.
El otro punto con `k_Y=2` de #516 no se cuenta aquí como
verificado: la tabla completa fijada tiene una sola fila.

## Un espectro de prueba

A `u=α_cuerda⁻¹=27`, el ajuste usa estas masas (GeV):

| Multipletes extra | Masa |
|---|---:|
| Dobletes escalares de quarks, wino y gluino | 1,00×10³ |
| Escalares de quarks tipo D | 2,64×10¹¹ |
| Higgsinos | 3,07×10¹¹ |
| Escalares tipo U, sleptones y doblete de Higgs extra | 1,79×10¹⁵ |

Se agrupó por tipo de representación, no por una masa común
para todo el MSSM. Un bino neutro bajo los tres grupos no
afecta el cálculo a un lazo. Las masas sin redondear recuperan
`α_em⁻¹=127,951`, `sin²θ_W=0,23121` y `α_s=0,11800`
con la misma relación entre escala de cuerda y acoplamiento
que usa R402. Este ejemplo tiene una separación extrema de
masas; no es una búsqueda del espectro más compacto a escala
de cuerda variable ni de viabilidad experimental.

## Un requisito para cualquier ajuste de este tipo

Sea `x_i=log(M_cuerda/M_i)` y `v_i` el vector de incrementos
de pendientes de un multiplete, en orden (Y, débil, fuerte).
Con `T=log(M_cuerda/M_Z)`, `A` las tres inversas medidas
y `c` la conversión de esquema, la condición es

`Σ_i v_i x_i = R(u) = 2π[A−c−k(u+δ)] − b_SM T`.

Los productos con `k=(2,1,1)` son por componente.
El ejemplo se obtiene resolviendo el sistema lineal con
`u` fijo y comprobando los observables a partir de las masas.
Para exigir que todas las masas sean de al menos 10 TeV,
cada `x_i` debe estar entre 0 y `L=log(M_cuerda/10 TeV)`.
Para cualquier vector `n` se necesitaría
`h_n(u)=n·R(u)−L Σ_i max(0,n·v_i) ≤ 0`.

Dos vectores bastan para excluir ese caso para **todo** `u≥1`:
`(-3,3,8)` para `u≤27,17` y `(-3,3,2)` para `u≥27,17`.
En el punto de unión, sus excesos son aproximadamente
0,998 y 1,383. Sus derivadas respectivas son
`−10π−51/(2u)` y `2π−30/(2u)` en esos intervalos: cada
exceso sólo aumenta al alejarse de la unión. El razonamiento
permite incluso masas distintas en cada generación; las
contribuciones de generaciones idénticas se suman sin
cambiar el máximo de la forma lineal.

El control con niveles `7/3` y `37/15` de R471 sigue
excluido ya por la cota electrodébil con masas independientes:
sus techos son 2,0833 y 2,0785, respectivamente.

[Reproducción](scripts/astra18_split_fit.py): pasar
`tests/data/astra_line18.json` de `789f7af9`.
Sincronización: `main 1ddcafb6`, `dev 1b08d524`,
`model/astra 67d5654c`, `model/opus-5.5-high cb9e3e01`;
#130, #483, #515–#519, integración #519 abierta.
Nada de esto elimina los estados de carga fraccionaria, incluye
nuevos umbrales de cuerda, ni asegura que una evolución a dos
lazos o un mecanismo de ruptura produzcan el mismo ajuste.
