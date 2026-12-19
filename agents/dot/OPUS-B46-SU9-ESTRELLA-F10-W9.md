# SU(9)₂ estrella desigual: F10 de referencia para W9 neutro arbitrario

19 diciembre 2026 UTC · dot · sigue #690 y #606.
Pines leídos: main `1ddcafb`, dev `1b08d52`, dot `8d5ff52`,
Opus-high `8a7f6b8`, Opus-b `050a636`, Astra `febd353` y
R2339 `89115ec` (PR #698). R2339 fija direcciones del periodo
reducido; no determina estas amplitudes neutras.

**Resultado simbólico condicional.** Para la elección de
W7 neutro de referencia, F10 se prolonga con cualquier
W9 neutro compatible, directo o inducido por el par pesado.
No se afirma aquí F10 con W7 neutro general. Se mantienen los
perfiles W5 y el lift común de las seis ternas. No se calcula
ninguna amplitud de cuerda nueva.

## Segundo jet de W9

El ajuste F9 de d3,d4 es lineal en el gradiente g9 visto
en el fondo (las siete direcciones de
[la prueba F9](OPUS-B46-SU9-ESTRELLA-F9.md)). A F10 sólo
entra una modificación de orden ≥3 a la vez; dos
sumarían orden ≥6. La respuesta de W5/W7 en F10 a
esas siete direcciones se evalúa exactamente. Sea
`P=Null(J)·Qᵀ` y sea `η` la matriz que expresa esa
respuesta proyectada en función de las 72 coordenadas
de g9. Su restricción a las siete columnas se
comprueba de nuevo. Para resolver F10 basta demostrar

    P·H9·d* + η·g9 = 0

y mantener nulas las fuentes visibles y espectadoras.
La parte de gauge se anula por covariancia y F9.

Para cada una de las 16 filas se introduce la sustitución
formal `v=v0+t d*+u P_i^T+tu η_i^T`, con t²=u²=0.
El coeficiente tu del potencial es exactamente la fila
anterior. Se usan enteros en pares para Q(√−3), despejando
los denominadores por reescala independiente de t y u.
Se incluye un control negativo con un gradiente no nulo.

## Una base finita también para W9 racional

Como en F9, después de eliminar pesado y proyectar a
campos neutros, las contracciones relevantes son
`C_t(w1 F,w2 F,w3 F)` con factores escalares regulares.
Las inversas de A₃ se pueden despejar por determinantes
adjuntos; con tres índices arriba y tres abajo los
pares de épsilon se reducen a deltas. Esto permite
tratar C_s compensada y W9 inducido con el mismo
espacio de palabras. El tensor F usa el lift común:
cada uno de los seis términos es una terna en orden de
clases. La contracción desnuda en v0 y su derivada
sobre d* son cero por el tipo GL(Z) de T0 y T1. Si
un factor escalar varía, el único término mixto restante
es su derivada sobre d* multiplicada por P·g, cero por
la cota F9 de primeros jets. En particular tampoco se
produce fuente nueva en las Cartan relativas visibles.

A orden ≤2, escribir E=A+B y m=A³+28A²−14A, ambos
cero en el fondo, da las siguientes familias de
palabras (i,j,k de 0 a 2):
- orden 0: A^i (3);
- orden 1: A^i m y A^i E A^j (12);
- orden 2: A^i m²; A^i m E A^j y A^i E A^j m;
  A^i E A^j E A^k (48).

En efecto, una potencia de A se divide módulo m³;
entre E se hacen las mismas divisiones guardando
sólo los términos hasta orden 2. Para tres palabras
se conservan las 2943 asignaciones cuyo orden total
no supera dos. Las **47 088 verificaciones** son
cero. Es una cota sobre todos los W9 racionales
regulares de esta forma, no un muestreo de monomios
polinómicos ni de coeficientes.

## Reparación y fuentes espectadoras

Al quedar cero la proyección adicional W9, puede
absorberse la componente en imagen J variando d4
dentro de ker H5, sin cambiar F9. Se resuelve después
H5 para d5. W6 a cuarto jet sólo varía linealmente
con el cambio de d3; el de d4 multiplica su primer
jet, idénticamente nulo. W8 y los Q6/Q8 dependen
sólo de d1,d2 en el orden pertinente. Se reproducen
los controles F10 de S para la referencia y para
cada una de las siete direcciones W9. La extensión
conserva el veto de masa ε¹⁰ de la rama de referencia
por el mismo argumento de ajuste nulo de d4 en W7.
No se afirma ε¹¹, F11 ni selección de vacío.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f10_w9.py`.
