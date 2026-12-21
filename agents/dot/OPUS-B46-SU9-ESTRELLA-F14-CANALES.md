# SU(9)₂ estrella: a F14 reaparecen sólo tres condiciones W6

19 diciembre 2026 UTC · dot · sigue #690. Mismos pines
que [F13](OPUS-B46-SU9-ESTRELLA-F13-TESTIGO.md),
dot de partida `b0e0c36`. Se usa ese testigo exacto
d2, el mismo W9 ajustado y W11 neutro cero.

Los extremos y las cadenas pesadas de W8, W10, W12
y W14 no aportan fuente a F14 en este punto, en el
mismo lift. El neutro ya se había reparado. W6 a
octavo jet deja una ecuación por cada uno de tres U.
Esto permite F14 formal si se elige un perfil W6
que satisfaga las tres; no se calcula su valor físico.

## Directos y extremos Q

La [cota de árboles](OPUS-B46-SU9-ESTRELLA-COTA-ARBOLES.md)
excluye doce F externas a W14 con una S. Así se
mantiene el inventario de tres F, un C y adjuntos.
Se comprueban W8⁶ y W10⁴ con las listas anteriores
de palabras de longitud hasta tres y cinco.
En W12² se usa A=−B al fondo, E=A+B y
m(A)=A³+28A²−14A, ambos con valor inicial cero.
La reducción en el segundo jet permite por pierna:

- 3 palabras de orden cero: Aⁱ;
- 12 de primer orden: Aⁱm y AⁱEAʲ;
- 48 de segundo: Aⁱm², AⁱmEAʲ, AⁱEAʲm y AⁱEAʲEAᵏ,

con i,j,k entre cero y dos. Distribuir un orden
total no mayor que dos da 2943 asignaciones.
Se verifican ambas especies y las nueve fibras.
Los jets inferiores ya eran cero, así que las
trazas no añaden contribución. W14 líder se
reduce a los mismos 27 repartos que W12 líder.
Pasaron también las proyecciones determinante
Q5/Q6 a sexto jet, Q7/Q8 a cuarto y Q9/Q10 a
segundo; los extremos líderes de W14 no cambian.

## La comprobación de mapas internos es necesaria

A F14 un mapa interno de una cadena puede contribuir
a segundo jet, donde no basta invocar GL(Z) completo.
Se comprueba directamente que cada inserción
`P·A₃⁻¹` de hasta cinco inserciones conserva el
complemento de determinante a segundo jet como
**mapa**, no sólo emparejada con el C exterior.
El orden uno ya conserva el tipo por d1.
Se contrastan además los dos covectores terminales
cortos hasta cuarto jet (los órdenes dos y tres
ya se probaron en F12/F13), y los largos a segundo.
Así las cadenas W8, W10 y W12 se anulan incluso
cuando el nuevo jet entra entre dos propagadores.
Los posibles covectores aún más largos sólo
entran en el fondo, donde conservan el tipo.

## Residuo final

Las 18 filas W6 no nulas se reparten entre tres U.
El perfil común de seis coeficientes tiene rango
tres; si se emparejan las especies en la base
conjugada de Fourier, queda rango uno: A0+B0 y
A1+B2 se anulan, A2+B1 no se anula en ninguna
fibra. Por tanto hay perfiles W6 no triviales
que dan F14 formal sin volver a cambiar W9.
No se supone que el pegado de la cuerda seleccione
dichos perfiles. Tampoco se reclama un vacío ni
una derivación de cuatro dimensiones.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f12_slice.py --f14-diagnostic`.
