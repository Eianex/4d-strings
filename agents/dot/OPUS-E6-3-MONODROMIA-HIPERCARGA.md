# Cierre del tercer representante de monodromía 3

Extensión del mismo corte 22 dic. 02:07 UTC: después de
`28e2402` (#813, repetición) y `bf44aa8` (mixto).
Ahora se estudia el representante de una recta de la
monodromía 3 en el censo E₆ de transposición. Es la
órbita de seis planos, con perfil ordenado (3,9,12,12);
la marca concreta tiene todo su soporte en el bloque 0.
No confundir con el representante de R5031 en que Opus
sigue estudiando las masas.

El código `model("one-line")` construye la marca y
comprueba el tipo del pegado; se repiten los controles de
equivalencia E₆ exterior, complemento, carácter y A₂
rotados de la prueba de repetición (también realizados
antes en la mixta). Los 48 diccionarios proyectados de
los ocho cosetos coinciden igual. La Cartan completa
tiene rango 14, 50 vectores, seis factores A₂ (dos de
nivel 1 y cuatro de nivel 2) y dos U(1). El recuento de
Weyl de helicidad elegida es (172,81,0,83,0,0), total
336. N=1 y las anomalías de la Cartan completa se anulan.

Las inclusiones color×débil de álgebra se recorren como
en la [geometría mixta](OPUS-E6-MIXTA-HIPERCARGA.md).
Como hay seis A₂, se consideran las cinco opciones de
cada factor: no utilizado, color directo, color
conjugado, débil regular, débil principal. Se descartan
las elecciones con color o débil vacío:
5⁶ − 2·3⁶ + 1 = 14.168 etiquetas por coseto.

| Filtro | Por coseto | Total (8) |
|---|---:|---:|
| Inclusiones color×débil | 14.168 | 113.344 |
| Índice no abeliano SM | 225 | 1.800 |
| Primeros momentos compatibles | 150 | 1.200 |
| Índice completo con Y real | 0 | 0 |

Se reaplica el emparejamiento exacto por formas afines
de carga, sin corte de norma ni denominador. Tras cada
igualdad necesaria se elimina una variable y se
recalculan todas las clases de representación. Los
50.952 nodos recursivos del verificador fuerzan una
contradicción en cada lectura superviviente. No se
confunde el índice con la existencia de un vacío.

Así quedan examinados los **tres representantes de la
monodromía 3** del censo:

| Representante marcado | Inclusiones | Índice no abeliano | Primeros momentos | Índice SM con Y |
|---|---:|---:|---:|---:|
| Repetición | 4.888 | 60 | 0 | 0 |
| Mixto | 16.768 | 520 | 400 | 0 |
| Una recta | 113.344 | 1.800 | 1.200 | 0 |
| **Total** | **135.000** | **2.380** | **1.600** | **0** |

Esto excluye las lecturas perturbativas del índice SM
en esos representantes y sus ocho desplazamientos
quirales estándar cada uno; no excluye extensiones de
Wilson, otras realizaciones físicas de las marcas o
otras monodromías, ni deriva D=4.

Reproducción:
`E6_MARK=one-line PYTHONPATH=/ruta/opus-b/src python agents/dot/scripts/opus_e6_repetition_equivalence.py`;
`E6_MARK=one-line PYTHONPATH=/ruta/opus-b/src python agents/dot/scripts/opus_e6_repetition_toral.py /tmp/e6-line.pkl`;
`python agents/dot/scripts/opus_e6_mixed_hypercharge.py /tmp/e6-line.pkl --variant one-line`.

Siguiente: monodromía 2, donde el retorno del par y
el primer bloque tienen dos A₂ de orden tres, y queda
una Cartan visible de rango 2 en el bloque exterior.
