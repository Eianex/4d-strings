# SU(9)₂ estrella: liberar d7 y la primera fuente de doce F

19 diciembre 2026 UTC · dot · sigue #690.
Punto de partida d493d51 y
[cribado W17](OPUS-B46-SU9-ESTRELLA-W17-DOCE-F.md),
publicado en 6790c0b. Pin físico de Opus 8a7f6b8.

Las dos raíces cuadráticas de la sección de la cónica
F14 se mantienen. El residuo bruto W6 a t¹¹ tiene
18 filas U no nulas y pertenece a la misma imagen
de rango cuatro que a t⁹ y t¹⁰. Se abre d7 en
las columnas 1, 2, 7 y 9 de Q·ker J (desde cero);
se repara el neutro en el cociente cuadrático hasta
t¹² y se verifican t⁰…t¹¹ de las 30 filas W6 por
separado. Se conserva W7 de referencia y el W9
neutro antes elegido. Los otros W neutros altos
del modelo formal se mantienen a cero; el contacto
directo neutro W16 compatible con la simetría no
altera esos órdenes, por el argumento del cribado.

El programa no presupone una igualdad entre
amplitudes W6. Usa sólo las cuatro columnas
necesarias del operador probado anteriormente,
y vuelve a calcular todas las filas finales en
aritmética exacta: el resultado no depende sólo
de trasladar un rango de t⁶ a t¹¹.

## Tres F: verificación de palabras largas sin enumerarlas

En el marco constante H=U⊕Z, con U generado por
las direcciones x,K y Z=ker(y) dentro de P, se
comprueba en el cociente cuadrático hasta t⁵ que
A y B preservan U e inducen sendos escalares en
H/U. Por tanto **toda palabra** hace lo mismo. La
parte complementaria a `N=Λ²U∧H` de una cuña
triple necesita dos proyecciones en Z. Para cada
fibra, cada par de piernas y cada coordenada
de la tercera pierna (no restringida a U), se
comprueba que el tensor sumado de los sabores
se anula al antisimetrizar en esas dos Z.
Así cualquier palabra en cada pierna devuelve una
cuña en N; las dos C anulan N. Son 120 controles
de tensores, en lugar de 11800 repartos de
palabras por fibra. Se comprueba también la
proyección neutra. El argumento permite que
Z vaya parcialmente a U, como sucede
en la solución, y no postula un GL(2) no roto.

Los mapas internos y covectores terminales
largos se contrastan por separado, con la base
filtrada de rangos [3,7,9,9,9,5], 11800
asignaciones, hasta quinto jet. Para generar esa
base se puede recortar cada grado antes de
multiplicar por el siguiente defecto: multiplicar
por A+B o por el polinomio mínimo anulado al
fondo es lineal en el cociente truncado y
conserva el resultado. La selección final se
hace del grado más alto al más bajo.

## Resultado y alcance

En las nueve fibras pasan W8 a noveno jet, W10
a séptimo y los extremos cortos. El argumento
de palabras largas cubre W12 a quinto jet y
los órdenes menores requeridos para W14/W16.
Las cadenas de tres F pasan los controles de
ambos extremos y de mapas internos. El
[cribado de doce F](OPUS-B46-SU9-ESTRELLA-W17-DOCE-F.md)
elimina el sector nuevo de W17 en el lift
factorizado y también sus posibles fuentes
espectadoras hasta F19 en este testigo.

**Hay dos testigos F17 en el modelo formal indicado.**
No se afirma que se realicen W5/W7/W9 físicos,
que el potencial sea convergente, que F18 o F19
completos se hayan resuelto, ni que se haya
seleccionado un vacío. Tras el cribado de doce F,
el próximo paso formal es abrir d8 y comprobar
el neutro y los canales de tres F en F18.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_f17_d7.py`.
`--check raw` termina tras neutral, W6 y las
hojas; `--check short`, `maps` y `long` eligen
un bloque. `--check enumerate` reemplaza la
prueba estructural de directos largos por el
barrido explícito de palabras.
