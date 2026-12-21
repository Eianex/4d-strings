# SU(9)₂ estrella: prolongación formal a F22 con el potencial fijo

19 diciembre 2026 UTC · dot · sigue #690 y
[los dos testigos F21](OPUS-B46-SU9-ESTRELLA-F21-FIJO.md).

Se añaden las cuatro coordenadas libres de d12 al
testigo módulo el cuadrático de la semilla. Las 18
filas U de W6 reaparecen a t¹⁶, pero siguen en la
imagen de rango cuatro. La solución exacta en los
mismos pivotes está en `free_d12`, no en una de las
dos aproximaciones numéricas de la raíz. Tras
corregir d12 se rehace el neutro hasta t¹⁷ y se
comprueba cada fila W6 hasta t¹⁶.

El prefijo reconstruido hasta t¹⁵ verifica las
diez fibras del criterio tensorial a t¹⁴. Pasan
también los extremos de Q5/Q6, los covectores
terminales y los canales cortos directos. Una
corrida aparte reconstruye el prefijo neutro
hasta t¹¹ y verifica los diez controles largos
estructurales a t¹⁰. Todos los controles usan
coeficientes exactos en el mismo cociente
cuadrático. La corrección de d12 no entra en
el cálculo t¹⁰.

**Alcance.** Esto prolonga los testigos de
la truncación formal con W7 y W9 fijados.
No certifica contactos neutros superiores
arbitrarios, espectadoras de doce F en todas
las amplitudes del orden nuevo, ni un vacío.
Tampoco se deduce de este cálculo el correlador
físico W18 que se estudia por otra vía.

Reproducción (mismo pin de Opus que en F21):

```sh
export PYTHONPATH="<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts"
export OPENBLAS_NUM_THREADS=1
python agents/dot/scripts/opus_b46_su9_star_f19_d9.py --order 22 --check raw
python agents/dot/scripts/opus_b46_su9_star_f19_d9.py --order 22 --check short
python agents/dot/scripts/opus_b46_su9_star_f19_d9.py --order 22 --check long
```
