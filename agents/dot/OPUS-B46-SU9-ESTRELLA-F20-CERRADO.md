# SU(9)₂ estrella: dos testigos formales hasta F20

19 diciembre 2026 UTC · dot · sigue #690 y
[la comprobación F19](OPUS-B46-SU9-ESTRELLA-F19-CERRADO.md).

En las dos raíces de la semilla, el paso F19→F20
sólo requiere cuatro coordenadas libres en d10.
Las 18 filas W6 U que se desajustan en t¹⁴
están en la misma imagen exacta de rango cuatro
de la respuesta a d2. Después de corregir d10
se rehace el neutro hasta t¹⁵ y se comprueban
las 30 filas W6 en todos los jets hasta t¹⁴.

Los controles cortos se vuelven a ejecutar en
el prefijo reconstruido hasta t¹³: W8 a t¹²,
W10 a t¹⁰ y los proyectores Q5/Q6 y covectores
terminales. Los controles largos sólo necesitan
jets hasta t⁸, se revalidan en las diez fibras y
no dependen de d10. Se mantiene
la [ausencia de fuentes de doce F espectadoras
hasta F20](OPUS-B46-SU9-ESTRELLA-W20-DOCE-F.md)
y de términos de 21 F a ese orden.

**Alcance.** Esto cierra F20 en el potencial
formal fijado, con el lift factorizado. No
establece F20 para coeficientes neutros altos
arbitrarios: la libertad W16/W18 neutra sólo se
certificó hasta F18. Tampoco resuelve F21: en
[seis canales t/k](OPUS-B46-SU9-ESTRELLA-W21-U.md)
ya existen contactos formales de doce F que
no se anulan. No se afirma que sus coeficientes
físicos sean no nulos, ni se afirma un vacío.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_f19_d9.py --order 20 --check short`
o `--order 20 --check all` para revalidar también
el neutro y W6. `--order 20 --check long` comprueba
los canales largos y `--order 20 --check raw` regenera d10.
