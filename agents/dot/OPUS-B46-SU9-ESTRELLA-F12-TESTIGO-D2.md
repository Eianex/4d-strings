# SU(9)₂ estrella: un d2 elimina por separado las fuentes F12

19 diciembre 2026 UTC · dot · sigue #690. Mismos pines
que el [inventario F12](OPUS-B46-SU9-ESTRELLA-F12-CANALES.md);
dot de partida `07016fa`. Conservamos d1=d*, W7
de referencia y los dos términos W9 ya ajustados.

**Resultado formal.** Otro d2 dentro de la familia
de 16 parámetros hace que F12 cierre sin imponer
las tres condiciones W6 de la referencia. Los
operadores espectadores del lift se anulan por
separado, también tras eliminar pesados. No es
una afirmación sobre qué W9 realiza la cuerda.

## Testigo exacto

En d2=d2_ref+(Q·ker J)x, el sexto jet W6 en la
carta canónica es afín en x. La parte de respuesta
tiene rango cuatro y la aumentada también.
Si se añaden las proyecciones determinante de
Q5⁴ y Q6⁴, que también son afines, los rangos
pasan a siete y siete. En ambos sistemas se
encontró el mismo testigo de cuatro coordenadas:
índices **1, 2, 7 y 9** (contando desde cero)
en la base del certificado. Los valores exactos
de Q(√−3) están en `OFFSETS` del script. Se vuelve
a resolver en ese punto los grados tres a siete
del sector neutro, sin deducir F12 neutro a partir
del cálculo espectador. La combinación W9 es la
misma que a F11.

Se verifican de nuevo como igualdades exactas
los 30 operadores W6 hasta el sexto jet,
W8⁴, W10² y W12 líder. Todos son cero.
Los órdenes inferiores se conservan por el
certificado de F11 para la carta d2. Las
proyecciones determinante de Q5/Q6, Q7/Q8
y Q9/Q10 pasan los mismos cortes de grado
que en la referencia.

## El paso pesado que no se podía copiar

En este d2 no se puede invocar sin más la prueba
GL(Z) de segundo jet de la referencia: la condición
completa sobre adjuntos, covector y tensores no
pasa. En lugar de imponerla, se comprueba la
condición realmente necesaria. Para ambos C y las
87 cadenas de hasta tres inserciones pertinentes
(incluidas trazas por cadenas bajas), se contrasta
el covector `P·A₃⁻¹` sobre el complemento de tipo
determinante, en los jets cero, uno y dos. **Todas
las contracciones son cero**. Se incluyen ambas
especies aun cuando el giro de un vértice concreto
sólo permita una. Esto cubre las cadenas W8 a cuarto
jet y W10 a segundo jet. Los P de orden tres o
cuatro en W8 no aportan, porque Q5 y Q6 son
vectores cero a jets cero y uno. Las cadenas
W12 líderes sólo ven el fondo, que no cambió.

Así no se necesita ajustar los coeficientes
espectadores W6/W8/W10/W12 dentro del lift probado.
El sector neutro W11 compatible puede variarse
por el mismo desplazamiento de índices que en
la [referencia](OPUS-B46-SU9-ESTRELLA-F11-W9-AJUSTADO.md#primer-diagnóstico-de-f12):
el cruce adicional con d2 en Q·ker J es el
de las siete columnas ya probado a F10. Ese
ajuste no reabre los jets espectadores F12.
No se afirma F13, planitud a todo orden ni
selección de un vacío.

## No es un punto aislado: nueve parámetros libres

Al incluir las condiciones de `P·A₃⁻¹` a segundo jet y
las proyecciones Q7²/Q8², la matriz afín **no aumenta
de rango**: sigue siendo siete, también aumentada.
Las ecuaciones W8⁴ y W10² directas son identidades en
la carta original de 16 parámetros. Q9⁰, Q10⁰ y W12
líder no ven d2. Se parametriza por tanto el espacio
afín de 9 dimensiones y se vuelve a resolver el
gradiente neutro de grado siete **en todos** sus
parámetros conjuntos. En este recorte, las imágenes
de J y H5 se comprueban exactamente (8078 sumandos
en los residuos). No se impone el perfil W6 de la
referencia, ni se afirma una carta conjunta con d3.
El testigo anterior pertenece a esa familia.

Reproducción de la familia:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f12_slice.py`.

## Nota inicial para F13

En el testigo de cuatro coordenadas, con W11 y W13
neutros a cero, se repara también el grado ocho
neutro. Reaparecen 18 filas W6 a séptimo jet.
En la carta F12 de nueve parámetros, ese nuevo
residuo W6 es afín y tiene rango cuatro y aumentada
cuatro. Existe por tanto un recorte de cinco
dimensiones que anula **W6 sola** a F13; todavía
no se infiere F13 neutro ni la anulación de las
otras fuentes en todo ese recorte.

Reproducción del testigo:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f12_witness.py`.
