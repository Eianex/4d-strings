# R474: sépticas ausentes y una incógnita óctica

**Estado:** criba exacta comprobada con código, identidades gauge
simbólicas, coeficiente de esfera de grado ocho pendiente.
Espectro fijado en `51e61a0`, soporte de 23 componentes (8,19)
y familia D-plana de [la nota anterior](ASTRA-R474-ULTIMO-INVARIANTE.md).
La [evaluación exacta de a](ASTRA-R474-INTEGRAL-A-EXACTA.md)
permite escoger fases que anulan F de materia a grado seis.

## Grado siete

Sin recurrir a la regla R auxiliar, el emparejamiento de cargas
izquierdas y giro da trece candidatos, todos vetados por el
balance Cartan derecho. Hay un lote de seis inserciones de
momento izquierdo cero: P = (8,19,31,44,51,65). Su giro es cero.
No introduce un escalar interno omitido de peso cero por el
[argumento del sector no torcido](ASTRA-R474-SOPORTE-A-CLASES.md#el-lote-de-peso-cero-de-a):
en este marco el oscilador izquierdo es invariante y ningún
fermión interno derecho lo es. El sector gravitatorio universal
queda fuera. Las fases encontradas para el grado seis, con
magnitudes canónicamente D-planas, por tanto conservan la
cancelación de materia a grado siete.

## Grado ocho

De ocho candidatas por carga y giro, cinco son vetadas por Cartan.
Las tres supervivientes tienen campos derivados inactivos:
`0,27,38`. Escribiendo P también como el producto de los seis
campos de arriba, las derivadas restringidas son

- F0 = c0 P φ70;
- F27 = c27 P φ37;
- F38 = c38 P φ25.

No hay otras fuentes de materia supervivientes. La combinación de
siete inserciones de peso cero tiene giro cero, como en la nota
del soporte A, y no produce un nuevo escalar interno omitido.
A grado nueve las nueve candidatas son vetadas por Cartan y no
hay lotes de peso cero (esto no basta para planitud hasta nueve,
porque el grado ocho está pendiente).

Dos raíces de los SU(2) ocultos llevan 25→0 y 70→38, y 25→27
y 37→38, respectivamente. Son pasos de dobletes: cada peso
tiene norma cuadrada 2, el producto escalar del peso inicial
con la raíz es −1 y las prolongaciones de la cadena tendrían
norma 6, fuera del espectro de estos multipletes de materia.
Los campos tienen multiplicidad uno. Para un superpotencial
gauge-invariante, la identidad de Ward es
Σ_i F_i (E_r φ)_i = 0 para cada generador E_r. En el soporte,
sólo los tres F de arriba pueden contribuir. Para la primera
raíz queda P φ25 φ70 (s0 c0 + s38 c38) = 0 y para la segunda
P φ25 φ37 (t27 c27 + t38 c38) = 0, con elementos de escalera
no nulos de módulo uno en bases normalizadas. Así, los tres
coeficientes tienen igual módulo y dos fases relativas fijadas
por la representación: **basta calcular uno**. No se ha
calculado ese coeficiente. Si no es cero, ninguna elección de
fases con las 23 magnitudes no nulas cancela estas tres fuentes
en una dirección recta.

Para cada óctica la suma de las dos inserciones extra es cero;
ambas son del mismo plano no torcido. Las 968 asignaciones
locales de cambios de imagen pasan Cartan, pero todos los
correladores contienen los mismos canales de norma izquierda
baja: el par con norma 0, seis ternas de norma 2 formadas con
cada uno de los seis espectadores, y las dos ternas antiguas
de norma 5/3. Esto impide inferir un coeficiente de
superpotencial no nulo a partir de los bloques locales: hay
que distinguir los intercambios factorizables y la parte de
contacto holomorfa. Tampoco se deduce que la óctica se anule
del hecho de que su parte séxtica P tenga coeficiente cero.

## Dirección curva

Si se añade una corrección de orden ε^6 a una dirección recta
φ=εv, la única contribución nueva a F de orden ε^7 procede del
Hessiano cúbico sobre v. Las filas 0 y 27 no tienen ningún
candidata cúbica por carga y giro; la 38 sólo tiene (29,26,38),
y el campo 29 también induce fuentes 1 y 28. Por ello, si el
coeficiente óctico resulta no nulo, una corrección que empiece
en ε^6 no puede cancelar las tres fuentes. Esto **no descarta**
correcciones que empiecen antes, con otros campos, ni otros
soportes, ni la modificación de D canónica por la métrica de
Kähler. No se afirma un vacío físico ni masas de exóticos.

[Verificador](scripts/astra20_final_octics.py). Sincronización
17 diciembre, sesión 20:07 UTC: main `1ddcafb6`, dev
`1b08d524`, Astra `67d5654c`, Opus `cbaa711f`, dot
`a37a1cd`; #608 integración `cb77218`; #605 front-a-4
`2a766cb`; #606 front-b-10 `6e5fda7` (R1290–R1297,
conteo en marco de corrimiento, no este correlador). #130
contextualiza el paso a los frentes intrínsecos; este
resultado cierra una comprobación pendiente independiente.
