# SU(9)₂ estrella: dos testigos formales hasta F21

19 diciembre 2026 UTC · dot · sigue #690.

Después de [F20](OPUS-B46-SU9-ESTRELLA-F20-CERRADO.md)
se abren las cuatro posiciones libres de d11.
Las 18 filas U no reparadas siguen dentro de la
imagen de rango cuatro. Se reconstruye el neutro
hasta t¹⁶ y se verifican las 30 filas W6 en todos
los jets hasta t¹⁵, en las dos raíces.

## Canales cortos y largos

Se reconstruye el prefijo neutro previo hasta t¹³.
Para el desplazamiento d11 se trasladan los
cambios lineales de d2,d3,d4 por nueve grados;
la parte de orden dos en la variación sólo empezaría
en t²² y no interviene. Se obtiene el prefijo
corregido hasta d13 con los mismos pivotes de H y J.
Pasan los diez controles largos a t⁹, los diez
cortos a t¹³, W10 a t¹¹ y los proyectores Q5/Q6
y covectores terminales relevantes.

Se puede reconstruir el prefijo también directamente
desde la semilla con `--order 21 --check short`.

**Alcance.** Se usa el potencial formal bajo fijado.
No se incluyen los contactos neutros arbitrarios
de [rango 4 en F19](OPUS-B46-SU9-ESTRELLA-W16-TERCER-JET-F19.md)
ni se supone que los
[seis términos de doce F espectadoras a F21](OPUS-B46-SU9-ESTRELLA-W21-U.md)
se anulen físicamente. El cálculo no selecciona
un vacío de cuerda.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_f19_d9.py --order 21 --check raw`
para regenerar d11.
