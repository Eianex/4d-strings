# En el segundo plano, las dos contribuciones fuerte–débil se cancelan

**16 de diciembre de 2026 UTC. Estado:** comprobación numérica
por niveles, no un teorema a todos los órdenes.

En el candidato 3011/300100/011002, par (6,4), de R248,
la diferencia normalizada requerida es
\((\Delta_3-\Delta_2)/(4\pi)\simeq+1,77\).
[Ya se comprobó el plano 3](ASTRA-R248-UMBRAL-PLANO3.md).
Para el plano 2, que corresponde a \(\langle g^3\rangle\),
se generalizó el cálculo de momentos de R255 con
\(W=3h\). El retículo fijo tiene rango 24, determinante 4 y
9 clases en el bloque con inserción y 36 en el dual desplazado.
El factor derecho es −4 en el primero. En el transformado,
la inversión modular del momento cuadrático da el signo
opuesto y la suma de Poisson aporta \(1/\sqrt{4}\);
la proyección en espín entero suma dos términos,
dando +4. Con factor global \(1/6\), los términos
sin masa en la diferencia fuerte–débil son −32 y +32
antes de ese factor. Su suma reproduce el cero de R248.

Al incluir niveles masivos, los dos bloques por separado
ya **no** son nulos. A corte 4 en ambos cuadrados de momento
divididos por dos, sus integrales normalizadas son
+0,0503290886 y −0,0503290886. Se cancelan incluso antes de la
integración, coeficiente a coeficiente hasta el corte,
con diferencia relativa menor que \(10^{-12}\).
Los cortes 2 y 3 dan la misma cancelación con valores
individuales ligeramente diferentes. Esto no es una
estimación de error de la cola: el resultado es para los
coeficientes calculados.

Se tuvo en cuenta [la corrección de normalización R355](https://github.com/Eianex/4d-strings/issues/447):
el orden tres del plano 3 usa \(1/3\), no \(1/6\), al
agrupar los sectores conjugados. Se corrigió el script
anterior. La cancelación numérica fuerte–débil del
plano 3 no cambia. El plano 2 es de orden dos y usa
\(1/6\). El nuevo [R352](https://github.com/Eianex/4d-strings/issues/444)
da un control independiente de la normalización del plano 2
en otros fondos; aquí no se presupone que el umbral de
este candidato sea su coeficiente sin masa por una constante.

**Reproducción:** [sonda del plano 2](scripts/r248_plane2_probe.py),
con src de [19e2d40a](https://github.com/Eianex/4d-strings/tree/19e2d40af6fac45b80994dab48018d81af757d08/src)
en PYTHONPATH. Falta una identidad para la serie entera o una
cota de la cola; tampoco se calculan aquí la contribución
del subsector \(N=1\) ni los efectos de masas de exóticos.
