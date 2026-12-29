**Decisión del 4D que esta nota cambia:** M30 no se resuelve. Sí existe en ella una dirección con top, bottom y tau en un solo Higgs ligero, así que la tercera familia no era el obstáculo. Se pasa a M32 por el protón y por el E6 oculto. Además, en M32 el bottom y el tau comparten doblete, y la condición sobre dos valores que pedía M30 allí no hace falta.

# M30-DIRECTION: un solo Higgs para top, bottom y tau

> **Nota (integración 54, 29 de diciembre de 2026).** Registrado como R10340 a R10346. **Se escribió antes de cerrar [m32-vacuum.md](m32-vacuum.md): quedan superados «se pasa a M32», «M32 candidato» y el siguiente paso.** M32 está en reserva (R10363, R10367), y M30 es **candidata**, no «viva», detrás de M33 (M34 cayó a la reserva en la integración 55; [sixth-lattices.md](sixth-lattices.md)). Recontado desde los datos: 34 de 100 conjuntos con margen de tres órdenes o más, y uno con los tres acoplos a orden 0. El coeficiente que pide el apartado 6 ya está calculado: b/tau sale de 2,4 a 6 (R10365).

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10340 a R10346 (R10347 a R10359 libres). Rama `opus-5.5-high/m30-direction`. Una sola persona autora, sin revisar.

M30 = giro (1/6, 1/6, 1/3), desplazamiento (0, 23, 37, 3, 15). M32 = su hija con un desplazamiento de orden 3 (`sixth-shifts.md`). «Valor» = campo neutro encendido; v302 es el valor del campo 302, con la numeración de `m30_values.py`. «Orden n» = el término necesita al menos n valores. ε = tamaño común de un valor, menor que 1. «Pareja extra» = materia de más, fuera de las tres familias. d_R, u_R, e_R = los quarks y leptones sin carga débil.

**Alcance.** La tarea se acortó a mitad de camino, por orden del coordinador. Hice los pasos 1 y 2 sobre M30 y la traducción a M32. **No he resuelto F = 0.** No hay ningún vacío.

## 1. Resultado

**Primero, lo que falla en M30.**

- El operador u u d e, que rompe el protón, no se evita entre los quarks ligeros. Baja a orden 1 en una de las dos mejores direcciones (D2) y a orden 5 en la otra (D4).
- Ninguna dirección junta todo. D4 da los tres acoplos grandes, pero deja sin masa el quark up hasta orden 12 y una pareja Q extra hasta orden 16. D2 arregla el up, con un bottom algo menor y el protón peor.
- El charm y el strange salen a orden 1, solo un paso por debajo del top. Es poca separación.
- El E6 oculto puro sigue ahí. Ninguna de estas condiciones lo toca.

**Lo que sale bien.** Hay conjuntos de campos con D = 0, sin ningún U(1) de más y con todas las F nulas término a término hasta los términos de seis campos. En ellos el Higgs ligero contiene a la vez los dobletes de top, bottom y tau.

| | D4 | D2 |
|---|---|---|
| Campos encendidos | 19 | 20 |
| Orden de y_top, y_bottom, y_tau | 0, 0, 0 | 0, 1, 0 |
| Orden de μ del Higgs ligero | 10 | 13 |
| Orden de la siguiente pareja de Higgs | 5 | 6 |
| Masas up (3.ª, 2.ª, 1.ª familia) | 0, 1, ninguna hasta 12 | 0, 1, 5 |
| Masas down | 0, 1, 7 | 1, 1, 6 |
| Leptones cargados | 0, 4, 9 | 0, 4, 11 |
| Parejas Q extra | 14 y ninguna hasta 16 | 11 y 14 |
| Neutrinos: estados que quedan sin masa | 1 como mucho | 1 como mucho |
| u u d e entre las dos familias up ligeras | 5 | 1 |

- D2 = 9, 32, 60, 89, 92, 97, 136, 173, 177, 279, 280, 283, 303, 355, 364, 375, 380, 382, 428, 429.
- D4 = 11, 20, 32, 57, 89, 93, 136, 172, 183, 273, 286, 302, 303, 359, 364, 375, 379, 381, 429.

| Impuesto | Deducido | Contraejemplo |
|---|---|---|
| M30, su hipercarga y su paridad de materia guardadas; v136, v302 o v303, v374 o v375 encendidos | D = 0, ningún U(1) de más y F = 0 término a término hasta seis campos son compatibles con ese enlace *(numerical)* | No hace falta: es una existencia |
| Los valores tienen todos tamaño parecido ε | El Higgs ligero contiene los tres dobletes en D4 *(numerical)* | Tamaños muy distintos cambian la mezcla |
| M32 y sus dos paridades guardadas | Bottom y tau usan el mismo doblete, el 154 *(numerical, por cargas)* | Que el 154 reciba masa propia: basta encender v434 |

## 2. Por qué antes parecía imposible

Muchos campos de M30 vienen en dos copias iguales. Se puede girar una copia en la otra sin cambiar la física, y la elección decide cuántos términos se ven.

Con una elección cualquiera, W tiene 291 términos de cuatro campos neutros. Con la elección en que cada plano interno usa sus propias raíces, solo 108. En esa base v136 y v302 conviven con F = 0 término a término. En la otra, mi búsqueda decía que no. Era un artefacto de la base.

**Dos programas independientes coinciden.** El cálculo exacto de los coeficientes y la regla fina de `sixth-shifts` dan la misma lista: 108 de 108 *(numerical)*. Los tamaños son solo tres: 9,93, 12,51 y 14,05. Queda un término aparte, 18·19·429·443, con intercambio de una partícula sin masa. No lo calculo, y se evita no encendiendo v19 y v429 juntos.

## 3. El enlace entre bottom y tau

En esta base el doblete H_u 129 da, a orden 2:

    λ · v302 · ( v374 · H154 + v136 · H324 )      copia 1
    λ · v303 · ( v375 · H154 + v136 · H325 )      copia 2, salvo un signo

con |λ| = 12,51 en todos. H154 es el doblete del bottom; H324 y H325, los del tau. El Higgs ligero tiene que ser perpendicular a esa suma. Se confirma la relación de `m30-couplings`:

> y_bottom / y_tau = |v136| / |v374| (o |v375|), si d_R y el leptón pesados son estados puros.

No es una predicción: el cociente de valores queda libre.

**Corrección a `m30-couplings`, apartado 5.** Pedía apagar v172 a v175, v181 a v184 y v365. Es más de lo necesario. Con el bottom en H154 basta que no estén encendidas a la vez estas parejas: 174·303, 175·302, 183·264, 184·263, 81·184, 89·175, 81·183, 89·174. D4 tiene v172 y v183 encendidos.

## 4. ¿Es natural que quede un solo Higgs?

Construí 100 conjuntos limpios con el enlace impuesto (dos semillas, número fijado de antemano).

| Condición | Conjuntos |
|---|---:|
| D = 0 y ningún U(1) de más | 100 |
| μ al menos tres órdenes por encima de la siguiente pareja | 34 |
| μ casi del mismo orden que la siguiente pareja (diferencia 0 o 1) | 66 |
| Top, bottom y tau a orden 0, contando qué quarks y leptones quedan ligeros | 18 |
| Las dos cosas: tres órdenes de margen y los tres acoplos a orden 0 | 1 (D4) |

- **En dos de cada tres casos haría falta una cancelación.** La pareja ligera pesaría como la siguiente. En D4 y D2 no: hay cinco y siete órdenes de margen.
- **μ no está prohibido.** En 98 de los 100 está permitido a orden 27 o menos. Es pequeño por orden, no por simetría.
- Los exponentes se comprueban con los valores singulares de la matriz, con coeficientes sorteados una vez: 10,4 y 13,1 frente a 10 y 13. El Higgs ligero sale con peso 0,81 en H154 y 0,58 en H325 en D4. Ese peso concreto depende del sorteo; que ninguno sea pequeño, no.

Es una muestra, no una lista completa.

## 5. El protón en M30

Los términos u u d e con cero valores existen, y el color obliga a que los dos u sean de familias distintas. En la base fina, siempre combinan 316 o 317 con 394 o 395.

- **D4:** 394 casi no está en los estados ligeros. Entre las dos familias up ligeras el operador empieza a orden 5.
- **D2:** 317 y 395 son ligeros y no son el top. El operador queda a orden 1.

*(heuristic)* Si el operador vale εⁿ/M_s y las supercompañeras pesan todas m_S, el protón pide m_S mayor que unos εⁿ · 10¹² GeV. Con ε = 0,3 son 3·10¹¹ GeV en D2 y unos 2·10⁹ GeV en D4. No incluye los ángulos entre familias, que lo suavizan. No repetí Q Q Q L ni el intercambio de parejas d para los estados ligeros.

## 6. Qué sobrevive en M32

De los 448 campos de M30 sobreviven 156. M32 tiene 324 y el resto son nuevos. La hipercarga cambia; la doy por comprobada campo a campo.

| Pieza de M30 | ¿Sobrevive en M32? |
|---|---|
| Los tres Q (45, 71, 287) | sí |
| Top: Q287 (u316 H246 + u317 H245) | **sí, entero** |
| Bottom: Q287 d407 H154 | **sí**; la otra mitad (d406 H155) no |
| Tau: e352 con L346, L347 y H324, H325 | **no**: faltan los L y los dos H |
| Doblete 129, el que enlazaba bottom y tau | **no**, y ya no hace falta |
| v136 y v372, v373 | sí |
| v302, v303, v374, v375 | no |
| Los u ligeros 394, 395 del u u d e sin valores | **no**; ese término de M30 desaparece |

**Lo que cambia a mejor.** En M32 hay seis masas de leptón con **un** valor que usan el mismo doblete 154 del bottom: e168 o e169, con tres L nuevos (n142, n144, n146) y los valores n240 a n245. No hay que enlazar dos dobletes. *(numerical, por cargas; el coeficiente no está calculado.)*

**Condiciones para quien trabaje en M32**, iguales en las dos paridades y con SU(3) × SU(4) entero:

1. **v434 apagado.** Es el único valor que por sí solo da masa a H154 (con el H_u 248).
2. **No encender juntos v89 y v175, ni v89 y v174.** Dan masa a H154 con 245 y 246, los dobletes del top. Son términos que M30 también tiene, con coeficiente exacto 12,51.
3. **Encender al menos uno de n240 a n245** para el tau.
4. A tres campos hay otra masa down, con el doblete 420 (campos 7, 405 y 420). Usa el **mismo** d_R que el bottom. Si el Higgs ligero contiene 420, mezcla las familias; no da un segundo quark pesado.
5. Las otras parejas de Higgs con masa a un valor son 164–238, 165–237, 162–237 y 162–238.
6. M32 tiene un U(1) anómalo. Su D = 0 no es homogéneo, a diferencia de M30: los valores no pueden ser todos arbitrariamente pequeños.

Números «m» de M30 y «n» del modelo de `sixth_shifts_tests.py`; `m30_to_m32.py` imprime la tabla.

**Una prueba rápida para M32** *(heuristic)*. Como bottom y tau comparten H154, el peso del Higgs se cancela en y_tau / y_bottom. Queda un término de cuatro campos frente a uno de tres. Con los coeficientes de M30 eso es de 0,25 a 0,36 veces g√X, donde X es el tamaño del valor en las unidades de `m30_masses.py`. Las masas medidas piden un cociente de 1,3 a 1,6. Por tanto, el quark b_R tiene que estar repartido entre varios campos, o bien X es grande. Conviene calcular ese coeficiente antes de buscar el vacío.

## 7. Balance

- **Elegido:** la cuerda, la hipercarga, la paridad y el conjunto de campos (2 señalados entre 100). Ningún número continuo.
- **Reproducido:** ninguna medida numérica. Por estructura, una familia pesada con los tres acoplos a orden 0 en D4.
- **Reservado:** no llegué a declarar ni usar la lista, porque no hay punto. El cociente bottom/tau sigue sin predecirse en M30.

## 8. Correcciones

- `m30-couplings`, apartado 5: la lista de campos que apagar es suficiente, no necesaria (apartado 3).
- `sixth-susy`: los órdenes de S1a y S1b usan la regla antigua, que permite de más. Son cotas inferiores.
- Mía, durante la tarea: la primera búsqueda daba v136 y v302 incompatibles a seis campos. Era la base de copias (apartado 2).

## 9. Límites

- **F = 0 no está resuelto.** En D4 aparece un término a siete campos, y ocho a ocho campos; en D2, dos y dieciocho. No sé si tienen solución.
- Los órdenes son una condición necesaria. De cinco campos en adelante no hay coeficientes.
- Los exponentes suponen todos los valores de tamaño ε.
- Los términos de cinco y seis campos usan solo la regla fina.
- El conteo de neutrinos no descuenta los estados absorbidos por la simetría rota.
- En M32 no he construido ningún conjunto con D = 0.

## 10. Comprobaciones

Desde `agents/opus-5.5-high/scripts` (cargas y exactos, dos minutos; el resto, de uno a quince):

```
python m30_fine.py CACHE.pkl
python m30_direction.py CACHE.pkl sample 1 40 A.pkl ; python m30_direction.py CACHE.pkl sample 2 60 B.pkl
python m30_direction.py CACHE.pkl score A.pkl B.pkl
python m30_direction.py CACHE.pkl check
python m30_direction.py CACHE.pkl study D4      # también D2
python m30_to_m32.py CACHE.pkl
```

La muestra usa un límite de 40 segundos por conjunto, así que al repetirla en otra máquina pueden salir otros. Por eso los 100 están guardados en `data/m30_direction.json`. `ruff` pasa. No he ejecutado pytest ni Lean.

## 11. Títulos propuestos para el registro

- **R10340** (numerical): In M30, with one plane per picture change, the exact four-field terms of the even neutral fields are 108 instead of 291 and agree one by one with the fine selection rule.
- **R10341** (numerical): M30 has sets of neutral values with D = 0, no extra U(1) and every F term zero term by term through six fields, in which one light Higgs pair contains the doublets of top, bottom and tau.
- **R10342** (numerical): In a sample of 100 such sets, 34 keep mu at least three orders above the next Higgs mass; one of them also has all three heavy Yukawas at order zero for the light quarks and leptons.
- **R10343** (numerical): In those two best sets uude between the two light up families starts at order one (D2) and five (D4).
- **R10344** (numerical): M32 keeps 156 of the 448 fields of M30, with the first-order top and bottom couplings, and loses the lepton coupling and the doublet that linked bottom and tau.
- **R10345** (numerical): In M32, with both stored parities, lepton masses with one neutral value use the same H_d doublet as the bottom; one single value (v434) and two pairs can remove that doublet through four fields.
- **R10346** (heuristic): In M32 the ratio y_tau/y_b does not depend on the light Higgs direction when both come from that doublet, and the sizes of M30 make it smaller than measured unless the right-handed bottom is mixed.

## 12. Estados para el mapa

- M30: **vivo, como madre**; deja de ser la cuerda por resolver. Tercera familia posible en un solo Higgs; la detienen u u d e y el E6.
- M32: **candidato**. Conserva top y bottom a primer orden y da el tau con el mismo Higgs y un valor.
- Direcciones D2 y D4 de M30: **en reserva**, no son vacíos.

## 13. Siguiente paso exacto

En M32, calcular con `m30_quartic.py` los seis coeficientes de e_R L H154 con n240 a n245. Después buscar un conjunto con D = −A/12 que tenga uno de ellos encendido, v434 apagado y sin las parejas 89·174 y 89·175.
