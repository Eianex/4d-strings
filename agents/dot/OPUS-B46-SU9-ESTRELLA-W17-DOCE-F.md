# SU(9)₂ estrella: el primer contacto espectador de doce F

19 diciembre 2026 UTC · dot · sigue #690. Pines:
main d21cc47, dev ed1d7d3, dot d493d51,
Opus-high 08a8e51 (físico 8a7f6b8), Opus-b 92e481b
y handoff 0f40b28. Astra cf3e898 (R2346–47,
#719–721, otro bloque); se revisaron #130, #605 y #606.

## Cartan: tres fuentes U descartadas sin pedir coincidencia de fases

El primer término directo con doce fundamentales y una
fuente S es `S C^4 F^12` en W17. Aquí C cuenta las dos
especies anti84 y no hay adjuntos. Con doce F y cuatro C,
cualquier invariante SU9 se puede expresar contrayendo
los doce índices fundamentales contra los doce
antifundamentales: si aparece una pareja de epsilones,
se reduce a deltas. Para cada componente Cartan hacen
falta las mismas multiplicidades de índices en ambos
lados; ninguna C alternante lleva un índice repetido.

Los [núcleos de carga](OPUS-B46-SU9-ESTRELLA-NUEVE.md)
permiten construir cada multiset de doce sabores desde
una base reducida más ternas neutras. Cada terna
neutra aporta un F sobre cada una de las tres rectas P.
El certificado enumera también las bases reducidas
de tamaño seis de la fibra U: no basta añadir tres
ternas neutras a su base monocromática mínima.

| S | multisets por fibra | ocupación de P (hasta permutación) |
| --- | ---: | --- |
| 2, 5, 8 (U) | 85 | (6,3,3) |
| 12, 15, 18, 21, 23, 26 (t/k) | 105 | (4,4,4) |

Puesto que cada índice aparece como mucho cuatro veces
en `C^4`, **cada** contracción directa para U es cero al
fondo, y hacen falta al menos dos movimientos de F
para dejar la recta con seis. Esto da orden ≥2 sobre
cualquier trayectoria por el fondo, independientemente
de la relación entre amplitudes.

En el testigo de la rama asimétrica, d1 mueve los F
transversales sólo hacia K; un cambio de recta dentro de
P empieza en t². Para completar cada una de las dos
rectas deficitarias, hay que introducir un F desde
fuera de esa recta (coste ≥2) o quitar una de sus
apariciones en C (coste ≥1). Este último cambio exige
un índice K en esa C y por tanto otro F de índice K,
que cuesta ≥1. Contar ese coste por cada aparición
de K no reutiliza un mismo campo. Así, en este testigo
cualquier contacto U directo es **O(t⁴)**, no sólo
O(t²). La conclusión concierne al contacto, no
a sus familias con adjuntos o con propagadores.

## Seis fuentes t/k: qué cancela el lift S3

Para t/k, (4,4,4) permite un polinomio gauge no nulo
por separado: se reparten los cuatro F de cada recta
en cuatro grupos, uno de cada recta por grupo, y se
evalúa una C en cada grupo. La asimetría de las
amplitudes no puede sustituirse por un veto de Cartan.
La parte restringida a los F en sus rectas y las dos
C sobre el volumen de P se organiza, para cada t/k,
en tres órbitas de tamaño 3 y dieciséis de tamaño 6.
Es una cuenta de sabores antes del cribado de cuerda.

En el [lift proyectado estándar factorizado](OPUS-B46-SU9-LIFT-SABOR-EXPLICITO.md),
la acción S3 compensada deja fijas cada S t/k y las
componentes de volumen de las dos C. W transforma por
signo. Así una órbita de longitud 3 tiene estabilizador
impar y su coeficiente restringido es cero; una de
longitud 6 puede contribuir con un perfil alternante.
Incluso en el segundo caso, el valor al fondo se anula
sin fijar el módulo de ninguna amplitud.

También se anula su primera derivada, **aunque la
trayectoria rompa S3**. Una sola variación fuera de
las rectas cambia un peso Cartan y no puede contribuir.
En las coordenadas dentro de las rectas, las nueve F
son tres copias de la permutación sobre tres letras;
las dos C de volumen son fijas. Esa representación
contiene cinco triviales y tres dobletes, pero ningún
signo. No hay un diferencial covariante impar. La
anulación es del contacto sumado en el lift, no de
cada término individual ni una igualdad de integrales.

## Árboles con una S

La [cota de árboles](OPUS-B46-SU9-ESTRELLA-COTA-ARBOLES.md)
y su [caso de igualdad](OPUS-B46-SU9-ESTRELLA-F15-D5.md)
reducen cualquier término no directo de doce F al
umbral W17 a una estrella con al menos una hoja
Q5 o Q6. Sobre el testigo, los dos Q5 y los treinta
Q6 completos son O(t²), comprobado sin proyección.
La inversa de la masa cúbica es regular en variables
reescaladas. Por tanto **todos** estos árboles son
O(t²) después de factorizar su grado efectivo 17.
Esto no requiere la covariancia del centro del árbol.

## Reconstrucción de momentos: el contacto no es un veto OPE

Para cada S t/k, 210 de las 525 etiquetas
multiset/especie satisfacen el giro. Las 210 pasan
H, suma de momento derecho y un emparejamiento
de los 14 PCO con piernas escalares distintas.
Para U, 255 de 425 pasan giro y H, pero ninguna
tiene componente Cartan de fondo. Son cribados
exactos del espectro de Opus: los seis t/k no se
pueden descartar por el mismo argumento de U.
No se calcula ninguna suma de residuos de PCO,
bloque de cubierta o amplitud integrada.

## Primer árbol a examinar en F19

Al segundo jet del efectivo W17 sólo puede
contribuir la estrella de **una** hoja. Su centro
tiene nueve F, cuatro C y un X, más S si S está
en el centro. Con centro neutro o S t/k, las
ocupaciones F son (3,3,3). Al fondo el único X
posible es X(P), con sus tres índices en P. Con
S_U en el centro serían (5,2,2), y el extremo
X fundamental no puede corregir el exceso de
cinco contra cuatro C. Así U sólo puede provenir
de una hoja Q6 acoplada a un centro neutro.

Se reconstruyeron las opciones de PCO de los
centros. Los 110 centros neutros que pasan giro,
y los 135 de cada S t/k que pasan giro, pasan
también el cribado de momento y de colocación
local de PCO. El símbolo aquí es un candidato
a vértice, no un coeficiente de cuerda.
En las dos raíces, las 32 hojas comprobadas
tienen componente no nula a t² tras aplicar el
propagador líder y seleccionar X(P). Se rompe
así el argumento de anulación hoja por hoja,
aunque todavía puede haber cancelación de la
suma física. Sólo se necesita un valor agregado
del centro neutro y uno por cada t/k en esa
componente líder, junto a los perfiles de las
hojas. No hay que evaluar miles de componentes
independientes del tensor pesado.

## Paridad del grado efectivo

En el cribado exacto, la suma del primer exponente
orbifold de S y de los sabores F es par en todas las
bases reducidas; añadir una terna neutra no la cambia.
C y ambos adjuntos son impares para ese carácter;
X es par. En un árbol con e aristas, cada par interno
X–C aporta un impar. Si a cuenta los adjuntos externos,
se requiere n_C+a=e mod 2. El grado efectivo es
D=s+n_F+n_C+a−e: se han descontado las dos piernas
y la inversa cúbica por arista. Así D=s+n_F mod 2.
Con doce F y una S no existe un término de grado
efectivo W18 nuevo. Esta paridad no veta el segundo
jet de W17, que entra a F19.

## Segundo jet del contacto t/k y control neutro W16

El contacto directo neutro `C^4 F^12` también tiene
(4,4,4): los doce sabores son cuatro ternas neutras.
El argumento de Cartan y signo elimina su gradiente
al fondo. Para el contacto neutro y los seis
contactos t/k de la sección anterior, el Hessiano
aplicado a d1 es también cero con el lift S3
proyectado. La parte de d1 que cambia
la C de volumen es trivial; sólo podría acoplarse a
una dirección de signo de peso Cartan cero y no
hay ninguna. Las partes no diagonales de d1 con
índices F/C siempre llevan K. El único apareamiento
Cartan opuesto disponible es F de sabor f en K
con C que omite ASS[f] e incluye K. En la base
orientada de formas, estos nueve pares por especie
transforman exactamente como la permutación de
los nueve sabores, sin carácter signo. La parte
de d1 en adjuntos no entra en el contacto directo.
Esto hace que los contactos t/k sean O(t³) en el
testigo, y permite el contacto *directo* neutro sin
modificar el gradiente de los órdenes F16 y F17.
No se extiende aquí a los potenciales efectivos
W16 neutros con propagadores.

Reproducción: `PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`. Ejecutar
`opus_b46_su9_star_w17.py --algebra-only` para el
monoide y el recuento S3; `--leaves` comprueba los
32 extremos con la semilla cuadrática. Sin argumentos
se reconstruyen los estados y se criban los momentos.
