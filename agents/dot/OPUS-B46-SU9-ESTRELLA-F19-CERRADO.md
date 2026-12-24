# SU(9)₂ estrella: dos testigos formales hasta F19

19 diciembre 2026 UTC · dot · sigue #690.
El [punto de control 03a1c4f](OPUS-B46-SU9-ESTRELLA-F19-DIAGNOSTICO.md)
ya contiene el neutro verificado hasta t¹⁴ y
las 30 filas W6 hasta t¹³ en las dos raíces.
Faltaba comprobar que el d9 corregido no
introducía una fuente espectadora corta.

## Control exacto de las palabras y los extremos

Se rehizo el prefijo neutro hasta t¹² a partir
de la semilla con d9. A t¹¹, las matrices A y B
preservan U, son escalares en H/U y los dos
covectores C anulan N=Λ²U∧H. Los 120 tensores
con dos ranuras alternantes en dos ranuras Z se anulan a
ese jet en la familia neutra y las nueve
espectadoras. Por multilinealidad eso cubre
las palabras directas de W8, W10 y superiores,
incluyendo sus jets más bajos. En una arista
interna el tensor X/C alterna las entradas:
un producto exterior mixto con dos entradas
en U preserva N y lo mismo vale para la inversa
cúbica. No hace falta truncar arbitrariamente
el número de palabras.

Se prueban además los dos covectores terminales
cortos, la proyección Q5 y las 30 Q6 en los jets
requeridos. Los términos espectadores de doce F
quedan descartados por el
[cribado de W17/W19](OPUS-B46-SU9-ESTRELLA-W17-DOCE-F.md),
ya extendido separadamente
[hasta F20](OPUS-B46-SU9-ESTRELLA-W20-DOCE-F.md).

**Alcance:** dos soluciones F19 en el potencial
formal fijado, con el lift factorizado. La prueba
que permitía coeficientes neutros W16/W18 de
doce F arbitrarios se hizo hasta F18. Su nuevo
jet neutro no se supone inocuo en esta extensión;
[un contacto W18 aislado deja de hecho un residuo](OPUS-B46-SU9-ESTRELLA-W18-RESPUESTA-F19.md)
si se añade sin variar el prefijo. Los coeficientes altos no verificados permanecen
como en el potencial formal anterior. Tampoco
se calculan las normalizaciones integradas
W5/W7/W9, el Kähler ni un vacío físico.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_f19_d9.py --check short` para
la comprobación nueva o `--check all` para
revalidar también el neutro y W6 de la
semilla. `--check raw` regenera d9.
