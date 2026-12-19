# SU(9)₂ estrella: liberar d5 elimina el residuo W6 de F15

19 diciembre 2026 UTC · dot · sigue #690. Pines:
main d21cc47, dev ed1d7d3, dot f854e3a,
Opus-high 08a8e51 (físico 8a7f6b8), Opus-b 92e481b,
Astra b489b33 (R2345, #717/#718, otro bloque).

El [no-go anterior](OPUS-B46-SU9-ESTRELLA-F14-CONICA.md)
es válido en el gráfico que fijaba los jets libres
superiores a d2. No es una obstrucción al modelo.
Se deja d1–d4 tal como estaban y se libera d5 en
N=Q·ker J. Se conserva W7 de referencia, el W9
neutro ya fijado y W11=W13=W15 neutros cero.

## W6: un traslado exacto del operador lineal

Para una perturbación de la trayectoria, las
ecuaciones neutras linealizadas son un operador
lineal en series formales. Multiplicar la
perturbación por t³ desplaza sus ecuaciones y sus
reparaciones en tres órdenes. En el gráfico de
d2, W6 no cambia hasta quinto jet y el sexto es
afín, con matriz homogénea D de rango cuatro sobre
Q(√−3). La primera respuesta a un d5 libre en el
noveno jet es por ello D. Los cambios cuadráticos
de la perturbación d5 entran a partir de t¹⁰ y no
intervienen aquí. La comparación directa de las
dos matrices también da igualdad exacta.

La proyección del residuo previo a coker(D) es
cero en el anillo de la cónica de F14. El código
elige las columnas 1, 2, 7 y 9 (índices desde cero),
resuelve D·δd5 = −residuo y vuelve a expandir los
jets: las 30 fuentes W6 se anulan de manera
independiente hasta t⁹, en toda esa cónica.
No se ha cambiado el perfil W6. En sus dos puntos
cuadráticos de la sección u3=0 también se repara
el neutro hasta el décimo jet.

## Segundo desplazamiento: d6 a F16

En ambas raíces de la sección anterior, el
residuo W6 a t¹⁰ también pertenece a im(D).
Se libera d6 en las mismas cuatro coordenadas,
se recalcula el potencial neutro hasta t¹¹ y
se vuelven a anular las 30 fuentes W6. En esta
extensión se fija además a cero W16 neutro.

## Certificación en ambas raíces

A F15 se comprueban W8⁷, W10⁵, W12³ y W14¹;
a F16, W8⁸, W10⁶, W12⁴ y W14².
También se comprueban las proyecciones Q5/Q6,
Q7/Q8 y Q9/Q10, los covectores terminales
cortos y largos y los mapas internos de las
cadenas en el tipo complementario. Al subir
con d5 se preservan además los jets 6 de
W8 y Q5/Q6 de F14; al subir con d6,
se preservan sus jets 7 de F15.

Sea E=A+B y m=A³+28A²−14A, ambos de orden
positivo. Reducir cada bloque de A módulo m
genera las palabras en términos de tres
potencias iniciales y defectos m o E Aⁱ.
En el cociente cuadrático se recorta una base
filtrada tomando primero el mayor orden, lo
que mantiene el espacio de cada nivel. Los
rangos de los bloques son 3/7/9/5 en t³ y
3/7/9/9/5 en t⁴: 2512 y 5941 asignaciones de
las tres piernas, respectivamente. Pasan las
nueve fibras y ambos C. Los vértices largos
a los jets inferiores quedan cubiertos por
esa misma reducción; la cota todavía excluye
doce F con una S a estos órdenes.

## Primer umbral de doce F

Para s=0 o 1, la igualdad D=16+s de la
[cota de árboles](OPUS-B46-SU9-ESTRELLA-COTA-ARBOLES.md)
con 12 F exige un único vértice alto, con c=4.
Si contiene 3h F, entonces v+h=5. Cada vértice
bajo contiene exactamente tres F, un C y un
adjunto, más S si le toca. No lleva X; por tanto
todos los X están en el centro y cada vértice
bajo es una hoja. El único árbol posible en el
umbral es una estrella con 4−h hojas.

En el fondo, las dos fuentes neutras Q5 y las
30 fuentes espectadoras Q6 se anulan como
vectores completos, no sólo después de proyectar.
Toda estrella con hojas queda así anulada al
orden de fondo, en el lift y potencial usados.
La parte nueva no arbórea es el contacto directo
S C⁴ F¹² a W17. Si además existe el lift R físico
completo de [la nota S3](OPUS-B46-SU9-ESTRELLA-S3-TODO-ORDEN.md),
también se anula su valor de fondo: W es impar,
el fondo es fijo y ninguna de las nueve S tiene
componente signo. No se utiliza esta hipótesis
más fuerte para la cota de árboles ni para los
jets certificados anteriores. En una rama que
sale del punto simétrico, el primer jet de ese
contacto es una cuestión distinta.

Ninguna de estas comprobaciones fija amplitudes
integradas de cuerda, verifica términos D ni
selecciona un vacío físico.

Reproducción:

    PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f15_d5.py

--raw-only termina en la cónica de W6. --fixture
reconstruye los jets exactos de las dos raíces
a partir de d2 y las coordenadas libres, sin
tener que volver a encontrar la cónica.
--next abre d6. --full comprueba los canales
espectadores y las hojas del umbral.
