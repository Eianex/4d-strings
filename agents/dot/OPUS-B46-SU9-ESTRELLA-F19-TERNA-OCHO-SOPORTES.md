# Terna desnuda integrada: subtotal de ocho soportes

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
Se integra la terna desnuda \(T=(0,2,5)\) sobre sus seis
ordinarios exteriores y toda la forma interna. Tiene signo
**negativo** en la proyección común del testigo (nueve ramas
fijas), pero no anula el subtotal de ocho soportes con
coeficientes +1. Esto no asigna coeficientes o signos del
empalme, integra la base de ramas ni prueba que W18 global
sea no nulo.

## Dos núcleos disjuntos, con momentos conocidos

Fuera de T las dos parejas de Cauchy son
\((A_{16},C_7)\) y \((A_{17},C_3)\). En ambas se usa
\(1/(a-c)\); las otras dos C son axiales. Los 94 cortes
adaptados verifican los grados exteriores y la ausencia
de doble polo izquierdo. Tras incluir el denominador
de Cauchy de cada pareja, los grados máximos del
**numerador** izquierdo son 4 en A y 7 en C de esas
parejas; el polo en el nodo añade grado mínimo −1.
Las C axiales tienen grado máximo 6 y mínimo −1.
A derecha los numeradores tienen grados máximos
3 en A y 6 en C, sin polo en el nodo.

El [certificado de residuos opuestos](OPUS-B46-SU9-ESTRELLA-F19-TERNA-RESIDUOS-OPUESTOS.md)
permite sustituir exactamente el término pareado
\((1/a-1/c)/(a-c)\) por \(-1/(ac)\). Se verificó
también la identidad coeficiente a coeficiente en
el tensor interpolado. Para el resto se usa la
recurrencia de la diagonal del banco Cauchy. Con
las partes finitas circulares de A y C prescritas
por separado, los dos núcleos son disjuntos y la
integración se reduce a dos copias del mismo Gram
mixto y un Gram axial simétrico. Esto no sustituye
la prueba del empalme entre collares no comparables.

A izquierda la reconstrucción exacta tiene
\(6\cdot9\cdot6\cdot9\cdot36=104976\) valores
regulares y tres pruebas exteriores adicionales.
A derecha se comprueban termwise los intercambios
\(A_{16}\leftrightarrow A_{17}\) y
\(C_{11}\leftrightarrow C_{15}\). Se muestrean
\(10\cdot49\cdot28=13720\) valores regulares
y tres pruebas adicionales, separando las dos
orientaciones de \(C_3,C_7\). Así su simetría,
verificada después coeficiente a coeficiente,
no era una hipótesis de la reconstrucción. Las
676 296 hojas del líder derecho se agrupan en
nueve firmas exteriores exactas. El shell agrupado
se contrasta con GMP directo para tres formas en
dos exteriores.

El tensor de forma tiene matriz
\(J_{\rm rat}\begin{pmatrix}2&1\\1&2\end{pmatrix}\), con
\(J_{\rm rat}\in(12.73781644053,12.73781644054)\).
La contracción por bolas agrupa exactamente todas
las contribuciones de cada ancla mixta antes de
evaluarla. La expansión bilineal alrededor de los
puntos medios comunes reúne el término lineal
en los errores de ancla; el resto es cuadrático
en esos errores. La dirección común de proyección
se aplica **después** de contraer la fibra. Así la
incertidumbre de esa única dirección no escinde
artificialmente las cancelaciones del tensor en
miles de operaciones independientes.

## Fases de rama y suma parcial

El factor exterior de T es positivo en el testigo,
\(+3.98264227379606\ldots\,10^{-41}\), verificado por
dos normalizaciones directas. En las mismas unidades
que la comparación de [siete soportes](OPUS-B46-SU9-ESTRELLA-F19-CA-PAREJA-SIETE-SOPORTES.md),
la aportación de T en \(\Re(\overline U_o\,\cdot)\)
queda estrictamente dentro de \((-1.79,-1.77)10^{92}\).
La parte X+Y+AA+CC+CA(3,16)+CA(7,17)+T queda
por encima de \(1.09\cdot10^{92}\) en esa proyección,
**antes** de añadir CCAA, que aporta otro término
positivo. La reducción y la proyección no dicen
que el resto de los soportes tenga este signo.

El libro mayor permite separar fase y módulo para
ramas exteriores libres. Si \(v_j\) es la diferencia
de la rama externa j al nodo, la razón de módulos
X/CCAA es
\[
  \Lambda=|v_1|^{5/3}\prod_{j\ne1}|v_j|^{2/3},
\]
donde la etiqueta 1 es la rama 37 del testigo.
CA(3,16) tiene el mismo factor de rama que X, y
CA(7,17) el opuesto, como identidades de libro mayor.
AA y T tienen módulo \(\Lambda^2\) respecto a CCAA.
Las razones CC/CCAA y T/AA de los factores de
rama son la misma unidad de fase
\(\prod_j(v_j/|v_j|)^{-2}\). Esto explica su igualdad
en valor en el testigo real, aunque no coinciden sus
exponentes de fase. Son comparaciones de factores
de rama, no de las contracciones ordinarias cuando
se deforma la base.

## Intercambio axial al umbral

El intercambio \(11\leftrightarrow15\) conserva el
alternante izquierdo como suma racional formal
y el shell derecho al nivel de cada tabla sin
colapsar. Las matrices de base son invariantes y
la paridad adicional de orientación de la fase
\(L-R\) es 6, par. Así, en esta cinemática de umbral,
cambiar esos dos nombres no cambia el bloque físico
usado en la reducción. Para seguir comparando
los líderes de T en el mismo regulador, los nueve
pares restantes se reducen a cinco representantes:

    CC: (3,11), (7,11), (11,15)
    CA: (11,16), (11,17).

No se asignan por esta simetría pesos a los collares
del empalme global.

## Reproducción

Los tres archivos racionales pueden regenerarse por
tramos; el manifiesto `agents/dot/data/w18-bare-exterior-manifest.json`
registra tamaños y sumas de verificación para las
mallas usadas. Se conserva el orden de los marcados
para distinguir corridas parciales del certificado.

~~~sh
export PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1
base=agents/dot/scripts/opus_b46_su9_neutral_g5_
dir=<directorio-de-mallas>
python "${base}bare_exterior_left.py" --check-cuts
python "${base}bare_exterior_grid.py" shell
python "${base}bare_exterior_grid.py" left --directory "$dir"
python "${base}bare_exterior_grid.py" asc --directory "$dir"
python "${base}bare_exterior_grid.py" desc --directory "$dir"
python "${base}bare_exterior_contract.py" --directory "$dir"
python "${base}common_units.py" --verify-cross --verify-trio --control-units --bare-directory "$dir"
python "${base}axial_exchange.py"
~~~
