# SU(9)₂ estrella: rango exacto del sector neutro W18 en F19

19 diciembre 2026 UTC · dot · sigue #690.
Punto de partida dot e6f08a0; Opus 8a7f6b8 (rama
08a8e51), Opus-b 92e481b, main d21cc47, dev ed1d7d3,
Astra 4ee6ebe (R2348, PR #723). Se revisaron #130,
#605, #606 y #690.

**Resultado.** En el lift factorizado y con el prefijo
del testigo fijado, el mapa de contactos neutros
`C⁴ F¹² adj²` al conúcleo F19 tiene **rango exactamente
3**, en ambas raíces. No es rango de amplitudes de
cuerda; no se conocen sus coeficientes integrados.
Los árboles de este mismo grado y sector no aportan,
como muestra [la prueba complementaria](OPUS-B46-SU9-ESTRELLA-W18-ARBOLES-F19.md).
Si se excluye el reparto de adjuntos entre ternas
distintas, el rango baja a **2**. La dependencia
en q se anula en todo el mapa, no sólo en los ejemplos.

## Tres representantes independientes

A las dos columnas con `(0,3,6)^4`, ambas vestidas con
A_s² en una pierna y con C_s⁴ o C_s²C_t², se añade:

| Factor | Especie C | Sabores F | Adjunto sobre la pierna marcada |
| --- | --- | --- | --- |
| 1 | C_s | (2,3,7) | B_t sobre 3 |
| 2 | C_t | (2,4,5) | A_s sobre 4 |
| 3 | C_t | (0,4,7) | ninguno |
| 4 | C_t | (0,6,7) | ninguno |

Se toma la suma impar transportada de cada representante.
Las tres columnas transferidas no dependen de q. Las
filas 0,1,9 de la base reproducible forman un menor
no nulo (las filas se cuentan desde cero). El
tercer caso pasa el cribado de 15 PCO en piernas
distintas (6,3,6). Sus 16 puntos ramificados dan una
cubierta afín doble de género 7. El programa
recalcula las dos columnas publicadas y el menor para
las tres, no supone que los ejemplos sean físicamente
independientes.

## Agotamiento de todas las contracciones

El balance SU(9) permite reducir pares de epsilones a
deltas. Los adjuntos pueden ir dos en una pierna, en
dos piernas de la misma terna, en dos ternas distintas,
o en una traza cuadrática. Las trazas lineales se
anulan. En el caso de la traza, el valor y gradiente
líder de su contacto W16 desnudo son cero por Cartan y
signo, así que sólo importa el primer jet de ese
gradiente, multiplicado por el valor de la traza al
fondo. Se permiten las dos paridades de C_t para esa
comprobación, un inventario más amplio que imponer
una traza concreta.

Las cuatro especies de factores (sin adjunto, uno,
dos en la misma pierna, dos en piernas distintas)
tienen 168, 1296, 2592 y 2754 etiquetas. Las dos
piernas desnudas son distintas, pero el sabor de
una pierna vestida sí puede repetirse. En un gradiente
de primer jet como máximo dos factores pueden no
tener valor de orden cero: uno se deriva y otro
consume el único jet. Se comprueba el soporte en las
seis imágenes antes de descartar cualquier par.

Por pares de cargas y a través de las cuatro
colocaciones resultan 13 676 688, 6 903 792,
5 659 776 y 809 802 etiquetas par–par, con
repeticiones. Se conserva el giro par conjunto de C_t
y A_s, sin imponer restricciones de OPE más fuertes.

Cada factor aporta sus valores t⁰,t¹ y sus dos
gradientes marcados. El segundo gradiente marcado
incluye B g₀ de la
[transferencia F18→F19](OPUS-B46-SU9-ESTRELLA-W18-ARBOLES-F19.md).
Se aplica el anulador exacto de las tres columnas a los
gradientes de cada factor. Después se emparejan los
datos de los pares para evaluar toda la suma impar.

## Certificado de rango superior

Los pares se reemplazan por bases modulares **dentro
de cada cubo de carga**. El emparejamiento es bilineal:
se conservan todas las seis ranuras de la órbita en
cada fila de la base. Comparar únicamente sus pivotes
no elimina ningún producto del espacio de filas. Se
comprueban los dos coeficientes en q y las dos raíces
de √−3 en cada primo, en un ensayo adicional se demuestra que el coeficiente
de q no proyectado es cero para todos los contactos.
También se repite la prueba con el anulador de las dos
primeras columnas y sin las dos ternas vestidas.

Se limpian dos denominadores comunes. Para un par de
coeficientes (a,b) en la base 1,√−3 se usa
`|a|+2|b|`, una norma submultiplicativa. El límite
`96·B_grad·B_val³` cuenta seis imágenes y las cuatro
variaciones de gradiente propio más doce mixtas por
imagen. Da 364 bits. Los 14 primos separadores tienen
un producto de 373 bits, superior al doble de esa
cota. El anulador es exactamente cero, no sólo en un
cribado aleatorio. Con el menor anterior, el rango
es tres.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_w18_contact_rank.py` (opcionalmente
`--workers 4` en Linux). El cribado local usa
`opus_b46_su9_star_w17.py --higher-examples`.
