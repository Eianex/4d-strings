# SU(9)₂ estrella desigual: diagnóstico F11 en la referencia

19 diciembre 2026 UTC · dot · sigue #690/#606. Lecturas:
main `1ddcafb`, dev `1b08d52`, dot `f3bea84`, Opus-high
`8a7f6b8`, Opus-b `050a636`, Astra `c81558b`, integración
`b56de33`, R2340 `70e1104` (PR #700). R2340 muestra ceros
del cálculo de corrientes con perfiles externos fijos; no
calcula los coeficientes W6 de esta rama. No se repite R2340.

**Alcance.** Se mantienen los perfiles y el lift común de los
resultados F9/F10. Fijamos W7 a la referencia no par y
W9 neutro cero. Las comprobaciones son sobre contracciones
del potencial formal, no sobre amplitudes integradas.

## Parte neutra

Con `v=v0+Σ d_j t^j`, F11 neutro es el coeficiente sexto
de `∇W5+t²∇W7+t⁴∇W9+t⁶∇W11`. En la referencia se
corrige d5 en `ker H5` y luego se resuelve H5 para d6.
Las 72 ecuaciones se sustituyen de nuevo hasta el sexto
coeficiente. El W11 neutro puede ser arbitrario en este
paso: su contribución usa sólo el gradiente de fondo.
Por paridad y balance visible las alternativas no
triviales tienen 3 o ≥12 F; 12 F exigirían ≥16 piernas
externas incluso antes de sumar adjuntos. Con los grados
de vértice neutro, W11 admite a lo sumo tres propagadores:
no llega a 16 piernas. El bloque de tres F usa la misma
reducción a palabras, covectores e inversas regulares
de F9. Los 351 jets de referencia dan rango 7 y su
proyección no amplía la imagen de J. Su corrección de d5
no entra en el quinto jet de W6: la derivada de fondo de
esas fuentes es idénticamente nula.

## Fuente espectadora W6

F11 mira el quinto jet de W6. En la trayectoria
de referencia no se anula operador a operador: 18 de
las 30 filas son no nulas, todas U monocromáticas.
Las dos especies no dan valores opuestos por pierna.
En cada fibra, los tres perfiles de Fourier son no
nulos en cada especie por separado. Si se emparejan
formalmente los perfiles conjugados de A y B con el
mismo coeficiente, se cancelan los modos A0+B0 y
A1+B2, pero no A2+B1. La proyección física no tiene
por qué escoger ese emparejamiento: no se fija
ningún valor de un acoplamiento W6.

Para estudiar reparaciones sin mover d1 ni d2, sea
`N=Q·ker J`, de dimensión 16. Tras fijar la gauge
tangente de d3, conservar F8 exige δd3 en el núcleo de
H5, y conservar F9 proyectada exige δd3 en N. La gauge
a orden tres sólo arrastra d4 y los siguientes; no
mueve d1/d2. Una reescala de sabores del núcleo de
las ternas actúa con el mismo peso en todos los sumandos
de cada fibra, por lo que tampoco puede cambiar el
primer coeficiente espectador no nulo.
Para cada columna de N se resuelve
`H5·δd4 = −L(d1)·δd3`. Se añade a d4 todo
`ker H5` (Q más gauge). En el orden estudiado la
respuesta W6 es afín en esos cambios: dos cambios
de orden ≥3 darían orden ≥6. La prueba permite
cambios aun si rompieran alguna ecuación ulterior;
por eso sólo usa ecuaciones necesarias de F8/F9.

El mapa de respuesta tiene **rango cero**, incluso en
este espacio ampliado; la matriz aumentada con el
residuo tiene rango uno. Así estas reparaciones dejan
intacta cada fuente W6 del quinto jet. Por ejemplo la
primera fila U, especie A, primera pierna, da
`49122440/79507 + (38135420/238521)√−3`. Esto no
impide que una variación cambie W8, ni que términos
con coeficientes concretos se cancelen entre órdenes
del potencial original a este mismo orden en t.

La comprobación separa los operadores: una
amplitud física puede satisfacer la combinación lineal,
aunque no desaparezca cada fila. No se deduce un
no-go físico, ni se descartan variaciones de d1/d2,
otros W7/W9, o la rama par λ=0.

## Controles de orden superior

En la trayectoria de referencia se comprueba por
separado el tercer jet directo de W8 (783 palabras por
especie), el primero directo de W10 (9207 por especie)
y las proyecciones determinante de Q6 (tercero) y Q8
espectador (primero).
Las trazas sólo multiplican jets de orden igual o menor;
los inferiores ya se comprobaron a F10. Las
contracciones pesadas son cadenas como en F10:
Q5 hasta orden tres no tiene tipo determinante en la
referencia, Q7 al primer jet tampoco, y los primeros
jets de los propagadores y de P5/P6 no cambian el
tipo relevante (d1 compatible con GL(Z)). Los W4 con
al menos dos S no dan una fuente lineal. La paridad
excluye una fuente S directa W11. Estos controles
localizan el residuo de referencia en W6, no calculan
la proyección de coeficientes que elige la cuerda.

## Subfamilia que sí llega a F11

Si la parte neutra W7 es cero y la proyección inicial
de W9 sobre el cokernel H5 se anula, puede posponerse
la primera corrección hasta t³. Se toma d1=d2=d5=0
y d3=σd*. W9 puede ser no nulo: su gradiente recorre
seis direcciones compatibles y se absorbe en
`H5·d4=−g9`. d4 no entra en el sexto jet neutro,
ni por W5 (el primer cruce sería t⁷), ni por W9
(la primera variación sería t⁸). Para cualquier gradiente g11
compatible, su proyección sobre el cokernel H5
es c veces la de g0; se elige σ²=c, sin restringir
la fase de los coeficientes. El término cuadrático
W5 proyecta a −σ²g0 y el resto se absorbe en d6.
Las fuentes W6 hasta el quinto jet son cero por
ausencia de derivada inicial: dos correcciones
ya son de orden seis. W8 mira sólo el primer jet en
d*, previamente vetado directo y en Q5/Q6. W10 mira
el jet de orden uno, trivial en esta subfamilia.
Se conservan los controles de orden inferior.
Esto no es la rama par λ=0 con W7/W9 generales.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f11_reference.py`.
