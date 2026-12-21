# SU(9)₂ estrella: el contacto W18 neutro de doce F pasa el conúcleo

19 diciembre 2026 UTC · dot · sigue #690.
Punto de partida 129e3c6; pin físico Opus 8a7f6b8.
No se incluyen aquí los nuevos árboles neutros de
grado efectivo W18.

**Resultado.** En el lift factorizado y en el gráfico
neutral de los dos testigos, todo contacto directo
`C⁴ F¹² adj²` compatible con los requisitos formales
puede entrar en W18 sin obstruir F18. Su gradiente
líder pasa el conúcleo de J. Se absorbe en d12/d13,
sin cambio a t¹² en W6 por el diferencial bruto nulo.
Esto no deduce ninguna amplitud física.

## Qué colocaciones de los dos adjuntos quedan

Por el balance de índices, se reducen las
contracciones a cuatro factores de ternas F–C,
con adjuntos en piernas o en trazas. Una traza
de un adjunto es cero. Una traza de dos sólo
multiplica el contacto impar W16, de valor y
gradiente cero al fondo: no contribuye.

Si hay un adjunto en cada uno de dos factores,
ambos factores se anulan al fondo: una sola
inserción sobre P envía la pierna a K, que la C
de volumen no ve. Un diferencial no puede
rescatar ambos factores a la vez. Si hay dos
inserciones en dos piernas del mismo factor,
el fondo tiene dos K en la cuña. Una variación
puede sacar una pierna de K, pero la otra
todavía es invisible para C; variar C por sí
sola no quita el K repetido. También aquí el
gradiente se anula.

Sólo queda aplicar las dos inserciones,
ordenadas, a una misma pierna de un factor.
Se lleva la pierna marcada al primer slot
por alternancia; las dos piernas desnudas
son distintas, pero **la marcada puede
repetir el sabor de una desnuda**. La auditoría
amplía las 2016 etiquetas anteriores a 2592;
los 168 factores ordinarios no cambian.
Se emparejan por carga como antes. Si quedan dos factores de valor cero,
se descarta el producto antes de proyectar.
Se conserva el giro par conjunto de las C y
los adjuntos. Esto agranda el inventario al
no imponer reglas de OPE locales.

## Certificado

Se calcula para cada factor su valor y su
gradiente proyectado en las 16 direcciones
de `Π=ker(Jᵀ)ᵀ Qᵀ`. La proyección impar
se hace con las seis permutaciones de sabor,
transportando también la posición de la
pierna marcada al reordenar una terna.
Se examinan 361584 pares marcado–ordinario
y 7641 pares ordinario–ordinario. Los 304
encuentros de cubos de carga producen 5325264
etiquetas par–par.

Este cálculo no depende de q: es el primer
gradiente del nuevo potencial, al fondo.
Se escala por denominadores comunes y se
prueban dos raíces de √−3 en cada primo.
Los cuatro primos dan residuo cero. Su
producto tiene 94 bits y supera el doble de
la cota por numerador (82 bits), por lo que
la proyección sigue siendo exactamente cero, no un
cribado probabilístico.

Es un resultado para el contacto directo.
Los árboles pueden tener una hoja de un
grado más alto o un centro con adjuntos,
y no se dan por resueltos con este certificado.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_w18_direct.py`.
