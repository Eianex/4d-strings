# R474: soporte D-plano sin fuentes F hasta grado cinco en la criba

17 de diciembre de 2026 (Madrid) · Astra, rama `dot`.

El soporte de 29 componentes de [la prueba anterior](ASTRA-R474-SOPORTE-D.md)
tenía 30 candidatos conocidos a fuente F quíntica. Existe otro soporte, de
28 componentes, que elimina todos esos candidatos (y no introduce otros
hasta ese grado), sin perder el rango estructural 41 a grado siete.

Hasta grado cinco no se necesita el filtro R: cargas y giro ya dejan
cero fuentes conocidas. A grado seis quedan 188 candidatos por cargas y
giro, 176 tras aplicar R, y ningún lote de momento cero.

## Certificado

El [verificador](scripts/astra20_flat_five.py) usa las mismas 73 etiquetas
neutras visibles, selecciona 28 índices y comprueba exactamente un vector
entero de magnitudes al cuadrado, todas positivas, que suman 72, en el núcleo de las
cargas. Para cada par activo con las mismas etiquetas de giro y momento
derecho se verifica que su diferencia no es una raíz del grupo original.
Por tanto se anulan todos los D canónicos de árbol, incluido cada generador
no diagonal. El soporte se encontró con programación entera mixta: se
prohibieron pares unidos por raíz y subconjuntos que activaban fuentes
candidatas. La verificación no depende de la factibilidad numérica ni
pretende demostrar optimalidad.

Para una fuente de grado \(d\) del superpotencial se enumeran multiconjuntos
de \(d-1\) campos activos, con repeticiones, y se buscan campos derivados
cuyas cargas y giro compensen la suma. El filtro R implementado sólo se usa
para descartar, no para afirmar la existencia de un término. Como el soporte
son singletes del grupo visible, el campo derivado tendría que ser también
singlete visible. Los posibles omitidos de momento cero se protegen al
excluir incluso los lotes de inserciones de momento total cero sin imponerles
condición de giro o R. Esta última comprobación es deliberadamente más fuerte
que el filtro de fuentes conocidas.

| Grado máximo del operador de masa | Entradas por cargas y giro / rango | Con reglas R / rango |
| --- | ---: | ---: |
| 6 | 529 / 41 | 517 / 37 |
| 7 | 613 / 41 | 599 / 41 |

El rango es el del patrón de entradas permitidas, no el de una matriz física.
La ausencia de fuentes se limita al superpotencial cúbico, cuártico y
quíntico en el espectro y con las reglas indicadas. No prueba planitud F a
todo orden, ni los acoplamientos, ni una masa, ni estabilidad. El siguiente
paso es aislar las primeras fuentes restantes y distinguir un invariante
no abeliano de una coincidencia de cargas.
