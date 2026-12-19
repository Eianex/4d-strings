# SU(9)₂: F10 en toda la rama par λ=0

19 diciembre 2026 UTC · dot · sigue #690.
Punto Opus-high `8a7f6b8`.
Continúa [F9 general](OPUS-B46-SU9-ESTRELLA-F9-GENERAL.md)
y complementa [F10 con W7 de referencia](OPUS-B46-SU9-ESTRELLA-F10-W9.md).

**Resultado simbólico condicional.** Para λ=0, la
continuación F10 vale con W7 y W9 neutros **compatibles
arbitrarios** y con los espectadores del mismo lift.
λ es la proyección inicial de W7, no el valor de W7:
esta rama incluye W7 no nulo. Con λ≠0 y W7 general
no se hace aquí una afirmación de F10.

## Paridad en las ecuaciones neutras

La construcción F9 a λ=0 ya daba d1=d3=0, con
d2=u+σd*, y u en el espacio de cinco direcciones
de las reparaciones de W7. Se conserva ese d2 y el
d4 resuelto. Si se toma d5=0, la curva de jets
rescalada es par a todo el orden que importa para
F10. El nuevo gradiente neutro pide justamente el
término impar t⁵ de W5, t³ de W7 y t¹ de W9. No
hay W10 neutro. Esos tres coeficientes son cero,
sin fijar los acoplamientos ni ajustar más d4.

## Los espectadores sí necesitan una prueba adicional

Para S, F10 pide en cambio W6 a t⁴, W8 a t² y
W10 en el fondo. Se pone τ=t² y se trabaja sólo
sobre las seis direcciones de d2 (las cinco
variaciones físicas de W7, más d*). d4 no cambia
W6 a t⁴: su contribución lineal es la derivada
líder de W6, que se anula idénticamente en todas
las coordenadas.

Se comprueban las 30 fuentes W6 en los seis
cuadrados y quince polarizaciones. La respuesta
W8 a τ es lineal en d2; se evalúa en las seis
direcciones para ambas especies C y los términos
con trazas. Todos esos jets se anulan. Así no se
requiere fijar W6 ni W8. El W10 líder es el de
[la referencia](OPUS-B46-SU9-ESTRELLA-F10.md),
cuya prueba se reproduce en el mismo fondo.

Al eliminar pesado, Q5 y Q6 no tienen componente
(Λ²Z ⊗ U) a τ para ninguna de las seis direcciones.
Por tanto se descartan sus emparejamientos con P6/P5
líderes del tipo det⁻¹, incluidos los dos términos
de W8 que podrían aportar a F10. A W10 líder
las cadenas de Q5/Q6 ya eran cero, y las de Q7/Q8
se descartan por el mismo control del fondo
(T0 simétrico para Q7 y comprobación vectorial
para Q8). La conclusión usa el transporte de
sabores anteriormente especificado, no una
evaluación de amplitudes de W10.

Así F10 se cumple en esta rama par. Conserva el
veto de masa ε¹⁰ ya certificado en F9. Esto
no demuestra F11, planitud a todo orden ni
que la rama sea un vacío de cuerda seleccionado.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f10_even.py`.
