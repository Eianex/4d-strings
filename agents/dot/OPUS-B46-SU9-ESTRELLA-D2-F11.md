# SU(9)₂ estrella: la libertad de d2 no borra el residuo W6

19 diciembre 2026 UTC · dot · sigue #690. Pines:
main `d21cc47`, dev `ed1d7d3` (#659 integrado), dot
`ffba6e0`, Opus-high `08a8e51` (sólo CI respecto al pin
físico `8a7f6b8`), Opus-b `92e481b`, Astra `6718da3`,
R2341 `b56fe8b` (#710 integrado). R2341 no fija coeficientes
de estos operadores W6. No se repite su cálculo de transporte.

**Resultado simbólico condicional.** A d1=d* y W7 de
referencia, con W9 neutro cero, variar d2 conjuntamente en
las 16 direcciones demostradas a F9 no cambia ninguna de
las 30 filas W6 del quinto jet. Las 18 filas U no nulas
persisten. La familia entera se prolonga a F10 con W9
neutro arbitrario. La persistencia W6 en este primer
resultado se afirma para W9 neutro cero. Esto diagnostica las contracciones por separado,
no una obstrucción de amplitudes físicas ni el potencial
completo F11. No se descartan otras elecciones de d1, W7
o W9 ni otras direcciones del proyecto.

## Cálculo polinómico, no muestreo

Se trabaja en Q(√−3)[x₁,…,x₁₆][t] truncado en t. La
perturbación d2−d2_ref es Q·ker J·x. Se resuelve primero
H5 para d3 a grado tres; a grado cuatro se usa J para la
corrección nula de d3 y H5 para d4. A grado cinco se
repite el paso para ajustar d4 y resolver d5. Las dos imágenes se
verifican por sustitución en los 72 componentes, con
coeficientes polinómicos exactos. El producto trunca
en t antes de multiplicar coeficientes; no trunca
por grado de los parámetros x ni se sustituye ningún x
por un valor particular.

En el gráfico canónico se extraen los 30 coeficientes W6
hasta t⁵. Todos los de grado <5 son cero. El vector de
t⁵ tiene 18 constantes no nulas y **ningún monomio que
contenga parámetros**, incluyendo cruces. Como control
superior de los directos a F10, también se anulan W8² y
las proyecciones determinante Q5², Q6² y Q8⁰. El término
líder directo W10 sólo mira el fondo. Los árboles pesados
de F10 se anulan por las mismas proyecciones y ceros
iniciales del [caso de referencia](OPUS-B46-SU9-ESTRELLA-F10.md).
A grado siguiente comprobamos también el tercer jet W8 y
las proyecciones Q5³, Q6³ y Q8¹ en el gráfico canónico.
Son cero; eso no promete que se anulen fuera del gráfico.

## W9 arbitrario a F10

La respuesta F9 de d3,d4 al primer jet de W9 es afín y
no depende de d2: el operador de corrección sólo usa d1.
En F10, respecto a la prueba con d2 fijo, el único cruce
nuevo en la proyección neutra es el de d2−d2_ref con el
cambio de d3 inducido por W9. La tercera derivada del
cúbico normal calcula ese cruce. Las siete columnas de
gradientes W9 se comprueban contra los 16 parámetros y
las 16 proyecciones: todas dan cero. El segundo jet
propio de W9 depende de d1, que no cambió, así que se
conserva el certificado a d2 fijo. Los espectadores F10
no adquieren un nuevo cruce: W6 a cuarto jet sólo ve
el cambio de d3 multiplicado por d1, y W8/Q5/Q6 a
segundo jet ni siquiera ven d3.

## Por qué las reparaciones restantes no cambian W6

A d2 fijo, la libertad restante de d3 preservando F9
es N+G y el cambio inducido de d4 satisface
`H5·δd4 = −B(d1,δd3)`, más una solución homogénea.
Esa ecuación no depende de d2. En la referencia la
respuesta W6 a quinto jet a ese conjunto se verificó
[nula](OPUS-B46-SU9-ESTRELLA-F11-DIAGNOSTICO.md).
Al añadir v∈N a d2, la única diferencia de esa
respuesta es Hess(W6)(v,δd3). Se comprobaron
simbólicamente todos esos términos: **cero monomios
cuadráticos que toquen N** al restringir a N+G.
Esto incluye variaciones conjuntas y cruzadas con
las 20 direcciones de G. Cambios en d5 no contribuyen
porque la derivada de fondo de W6 ya era cero.
Así el residuo no se elimina cambiando d2 dentro de
esta familia ni usando las siguientes reparaciones.

Queda comprobar qué combinación de coeficientes
W6 selecciona el transporte físico. La cancelación
de algunas parejas de Fourier del diagnóstico
anterior sigue siendo posible; los ceros de los jets
no la autorizan ni la descartan. No se identifica
un vacío ni se deriva el número de dimensiones.

**Continuación.** El
[ajuste directo de W9](OPUS-B46-SU9-ESTRELLA-F11-W9-AJUSTADO.md)
sí cancela W6 y satisface F11 en esta familia. No
contradice el resultado anterior, que fija W9 neutro cero.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f10_d2.py`.
