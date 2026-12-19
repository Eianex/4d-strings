# SU(9)₂ estrella: control parcial de F19

19 diciembre 2026 UTC · dot · sigue #690.
Punto de partida [los dos testigos F18](OPUS-B46-SU9-ESTRELLA-F18-D8.md)
en 7fc7774. Los otros pines del corte no han
cambiado dentro de esta sesión.

**Confirmado.** Al regenerar las dos raíces de
F18, el residuo W6 a t¹³ tiene las mismas 18
filas U no nulas y está en la imagen de rango
cuatro de las columnas 1,2,7,9. Se obtiene una
corrección d9 en el cociente cuadrático exacto.
También se ha reconstruido y verificado
el neutro hasta t¹⁴ y las 30 filas W6 hasta
t¹³ en las dos raíces. La semilla compartida
incluye los cuatro coeficientes libres d9.
Todavía no es un certificado F19: faltan
los extremos y directos cortos a los nuevos jets.

Actualización: los extremos que faltaban pasan en la
[certificación F19 completa](OPUS-B46-SU9-ESTRELLA-F19-CERRADO.md).

## Lo que ya se puede separar

El control estructural de F18 hasta t¹⁰
cubre, sin más cálculo, las palabras largas
que entran ahora a F19 a t⁷ o menos:
liberar d9 no cambia esos jets. Para W10,
que ahora necesita t⁹, el único cambio
posible es el diferencial al fondo en d9.
Se prueba con cuatro variables independientes
en las columnas 1,2,7,9:

* los dos adjuntos siguen preservando U y
  actúan como escalares sobre H/U;
* las dos formas C siguen anulando
  N=Λ²U∧H (incluido el compensador cúbico);
* los 120 tensores con dos ranuras Z
  alternantes no cambian en las diez fibras
  (nueve espectadoras y una neutra).

Esto conserva el control de W10 a t⁹ y de
los extremos que usan esas mismas sumas.
No es una propiedad de toda la carta de
dieciséis direcciones: al abrir toda Q·ker J
ya se pueden romper las condiciones del
subespacio y de las C en el primer
diferencial. Se usa el subespacio correcto
de cuatro columnas, no un argumento sólo
por conteo de dimensiones.

Queda comprobar W8 hasta t¹¹ y las nuevas
proyecciones y covectores cortos. El cribado de doce F espectadoras
[ya cubre F19](OPUS-B46-SU9-ESTRELLA-W17-DOCE-F.md),
pero no la totalidad del neutro F19 con
coeficientes arbitrarios ni los perfiles
físicos.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_f19_d9.py --check tangent`
o `--check long`. El modo `--check raw`
reconstruye d9 y sigue el neutro y W6; puede
exportar la extensión compacta de la semilla
con `--write-fixture`.
