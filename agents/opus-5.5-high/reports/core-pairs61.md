> **Nota del 31 de diciembre de 2026, integración 104.** El programa no se puede repetir solo con el repositorio: pide una carpeta WORK con 7FC8358B7819.pkl, que hace `generic_count_labels.py 7FC8358B7819:0:2`.

**Las dos parejas de M61 no son un fallo: la cuerda permite que pesen, unos 10¹³ a 10¹⁴ GeV. Pero con ese peso las tres fuerzas no se juntan (fallan por 1,2 a 2,5; se admite 0,5). M61 no pasa a ser la cuerda de trabajo en este punto. Paro aquí.**

> **Nota del 31 de diciembre de 2026, integración 103.** Registrado como R16898 a R16906. El programa no se ha vuelto a ejecutar al integrar: pide archivos de trabajo que no están en el repositorio.

- **Eslabón de la ley:** ninguno; es el sitio de la candidata. **Decisión en 4D que cambia:** con qué cuerda trabajamos. Sigue sin haber primera.
- **Impuesto:** la cuerda, los 38 valores, la supersimetría rota a m_S, el margen de un factor 3.
- **Deducido:** ninguna simetría prohíbe las dos masas; el producto más corto tiene 14 valores (quarks) y 15 (electrones).
- **Seguir o cerrar:** se cierra el punto de 38 valores como cuerda de trabajo. *No descarta M61 como cuerda.*

# core-pairs61: ¿son un fallo real las dos parejas sin masa de M61?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. R16898 a R16906, solo propuestas. Un autor, sin revisar. [Criterio](core-pairs61-criterion.md), guardado antes de calcular. Programa: [core_pairs61.py](../scripts/core_pairs61.py). Salidas: [core_pairs61.txt](../data/core_pairs61.txt). M61 = 7FC8358B7819.

## Para el propietario

1. En M61 sobraban una pareja de quarks y una de electrones pesados sin masa conocida. Se había buscado hasta doce campos.
2. He seguido contando. La masa aparece un poco más allá: con 16 campos para los quarks y 17 para los electrones. Ninguna simetría la prohíbe.
3. Cada campo de más hace la masa más pequeña. Aun así salen unos 6 · 10¹³ GeV y 2 · 10¹³ GeV. *Es una estimación: los coeficientes están puestos a 1.*
4. **Ese era el fallo conocido, y desaparece. Pero aparece otro.** Las fuerzas se juntaban en M61 solo porque a esas dos parejas les poníamos una masa muy baja, 10⁸ GeV.
5. Con la masa que les da la cuerda, las fuerzas fallan. Para que pasen, las dos parejas tendrían que pesar menos de unos 10¹⁰ GeV: miles de veces menos que lo estimado.
6. El top aguanta: de 169 a 172 GeV. El protón también.

*La cuenta de cargas es exacta. Los pesos son una estimación, y para cambiar la conclusión el de los quarks tendría que ser al menos unas cien veces menor que 1.*

## 1. ¿Prohibida a todo orden? No (R16898 a R16901)

Los 38 valores dejan una sola simetría entre las guardadas: la paridad de materia número 70. Sus cargas tienen rango 14, el máximo.

**La paridad dice cuál sobra.** Es exacta, y separa los bloques:

| Bloque | Pares | Impares |
|---|---|---|
| Quarks Q | 34, 42, 96, 117 con 69 | **111 con 26** |
| Electrones | 49, 91 con 62.1 y 90.0 | 5, 6, 22, 64, 120 con 62.0 y 90.1 |

- La pareja de quarks es **26.0 · 111.0**, sola en su bloque. La de electrones es la fila **90.0**.
- Las demás casillas que cruzan la paridad están prohibidas a todo orden, también con valores conjugados.

| Pareja | Valores del producto más corto | Permitido por las reglas completas | Tamaño con coeficiente 1 |
|---|---:|---|---|
| 26.0 · 111.0 | 14 | sí, 18 productos | 6 · 10¹³ GeV (14), 7 · 10¹³ (15), 1 · 10¹⁴ (16) |
| 90.0 · 91.0 | 15 | sí, 32 productos | 2 · 10¹³ GeV (15), 4 · 10¹³ (16), 3 · 10¹³ (17) |
| 90.0 · 49.0 | 17 | sí, 32 productos | 2 · 10¹² GeV |

El producto mayor de los de 14:

        26.0 · 111.0 · 15² · 40.1² · 50.1 · 52 · 54 · 59 · 60 · 80.0 · 86² · 101 · 108.2

**¿Se anulan entre sí?** Es lo que podía estropearlo, y lo he mirado de dos maneras.
- *Por las fuerzas ocultas.* Atan los productos en grupos. He sumado cada grupo con sus signos: los cinco grupos de 14 valores sobreviven. El método sabe ver un cero: en los electrones dos grupos se anulan solos, hasta una parte en un millón.
- *Por el equilibrio.* Una suma que F = 0 anule tiene que contener, en cada producto, algún término de una ecuación F. Ninguno de los 18 lo contiene, contando las ecuaciones hasta seis campos. **F = 0 a ese orden no puede quitarlos.** Lo mismo en 90.0 · 91.0. Los de 90.0 · 49.0 sí podrían irse.

**Dos programas.** Uno resuelve enteros; el otro lista productos con las reglas completas. Coinciden en los mínimos de siete casillas de electrones, hasta doce valores. Más allá, cada producto hallado se ha pasado por las reglas completas.

## 2. ¿Y al romperse la supersimetría? (R16902)

Ya no hace falta: la masa viene de W. Si sus coeficientes fueran cero, quedaría esto:
- **Escalares:** pesan m_S siempre.
- **Fermiones:** ninguna simetría lo impide. Hace falta un término A · B en la función de Kähler. A · B lleva carga, así que necesita también valores encendidos: al menos 4 para el quark y 3 para el electrón.
- **Tamaño:** m_S por 4 · 10⁻³ (quark) y por 9 · 10⁻³ (electrón), con coeficiente 1. Con m_S = 10⁸ GeV, unos 4 · 10⁵ y 9 · 10⁵ GeV. *«Pesa m_S» era optimista para los fermiones.*

## 3. Las fuerzas, el protón y el top (R16903 a R16905)

Regla de `core_recheck` (R13925): un lazo, gauginos a 3 TeV, ocho sorteos guardados, corte 0,5. Las dos parejas van fijas en la masa indicada. m_S = 10⁸ GeV; con 4 · 10⁷ y 1,5 · 10⁸ no cambia ningún veredicto.

| Masa de las dos parejas | Fallo sin margen | Fallo con factor 3 | Pasan | Intensidad común α (sin margen) | Top, GeV |
|---|---|---|---|---|---|
| m_S / 10 (solo fermiones) | 1,1 a 1,5 | 0,00 | 8 de 8 | 0,082 a 0,085 | – |
| **m_S** | 1,4 a 1,8 | 0,00 a 0,15 | **8 de 8** | 0,078 a 0,081 | 172,2 |
| 10 m_S | 1,7 a 2,2 | 0,00 a 0,43 | 8 de 8 | 0,074 a 0,076 | 171,7 |
| **Lo que da W: 6 · 10¹³ y 2 · 10¹³** | 3,6 a 4,0 | **1,7 a 2,2** | **0 de 8** | 0,058 a 0,059 | 168,7 |
| Diez veces menos | 3,2 a 3,7 | 1,4 a 1,8 | 0 de 8 | 0,061 a 0,062 | – |
| Diez veces más | 4,0 a 4,4 | 2,1 a 2,5 | 0 de 8 | 0,055 a 0,057 | – |

- **Con las masas d corregidas** (hasta once valores, las de `core-proton`): 1,6 a 2,0 en la fila de W y 1,2 a 1,7 con diez veces menos. Tampoco pasa ninguno.
- **Hasta dónde pueden pesar:** las dos a la vez, de 2 · 10⁹ a 2 · 10¹¹ GeV según el sorteo. La que manda es la de quarks: si se queda en 6 · 10¹³, fallan aunque la de electrones baje hasta m_S.
- **Incluso en m_S el apoyo es débil:** sin el margen de factor 3 no pasa ningún sorteo.
- **Top:** con acoplo 0,403 g_st, el de sus productos exactos. Con la parte supuesta a su tamaño, 164 a 172 GeV en la fila de W.
- **Protón:** suelo guardado 1,8 a 4,4 · 10⁷ GeV, bajo el techo 1,5 · 10⁸. Se calculó con cuatro Q ligeros y el peor caso; quitar uno no puede subirlo. No he calculado los canales nuevos en que intervenga la propia pareja.
- **Experimentos.** Un doblete de quarks vectorial: más de 1,59 TeV si decae a la tercera familia ([ATLAS, 2212.05263](https://arxiv.org/abs/2212.05263)). Partículas cargadas estables: límites más bajos, con datos de 2015 ([CMS, 1609.08382](https://arxiv.org/abs/1609.08382)). He abierto solo los dos resúmenes. A 10⁵ GeV o más, nada de esto excluye las parejas.

## 4. Elegido, reproducido, no calculado (R16906)

| | Qué |
|---|---|
| **Elegido** | la cuerda, entre cientos, porque su contenido ayudaba a las fuerzas; el reparto de signos, uno de 15; los 38 campos; el vacío, el mejor de once *por las fuerzas*; los dos campos apagados; m_S; gauginos a 3 TeV; un Higgs ajustado a mano; el factor 3 |
| **Fijado por ecuaciones** | 28 condiciones para 76 números. Los otros 48 se quedaron lo más cerca posible del punto anterior |
| **Reproducido sin elegirlo** | el top, 169 a 172 GeV (medido 172,6). Prueba débil: con un acoplo grande casi cualquier valor cae cerca |
| **No calculado** | coeficientes de 14 a 17 valores; normalización de los campos (factor 1,4 a 1,75); bottom, tau, charm; unas seis integrales del top; umbrales de la cuerda; equilibrio más allá de seis campos |

**¿Se movió algún valor para acertar el top?** No. El punto es del 30 de diciembre a las 18:20 y su top se calculó el 31 a las 2:31. El programa que lo hizo solo minimiza la distancia al punto anterior. Sí se exigió antes que existiera un acoplo directo del top: *que sea pesado estaba pedido; su valor, no*.

**De los cuatro pases,** el equilibrio, las 12 fuerzas y las tres familias se buscaron. El top salió solo.

**Los cuatro Q ligeros.** La duda viene de esta misma pareja y queda resuelta: el que sobra es el **111.0**. La paridad exacta le impide mezclarse con los otros tres. No toca el acoplo del top.

## 5. Límites

- **Lo que podría dar la vuelta al veredicto:** que la suma de coeficientes de la pareja de quarks salga muy pequeña: entre 60 y 600 veces menor que lo puesto, según el sorteo, para que pase con el electrón en su sitio. No los he calculado. Hay cuatro o más campos de medio giro por producto, y la regla de ceros exactos no los cubre.
- La serie no baja: con 16 valores sale algo más que con 14. Vale como orden de magnitud.
- El equilibrio solo está resuelto hasta seis campos. Órdenes más altos mueven los valores un factor típico 1,4, y 14 de ellos multiplicados pueden moverse bastante más de diez.
- R13365 sigue siendo cierta: no hay productos hasta doce campos. Lo que cae es leerla como «sin masa».

## 6. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R16898 | At the 38-value point of M61 the exact matter parity isolates the pair 26.0 111.0 and splits the charged singlets; entries that cross it are forbidden to all orders | symbolic, exact integers |
| R16899 | No symmetry of the 38 values forbids the mass of either pair: shortest products of W have 14 values (26.0 111.0) and 15 (90.0 91.0) | numerical, integer programme, full rules on each product found |
| R16900 | With coefficient one they give about 6e13 GeV to the quark pair and 2e13 GeV to the singlet pair | heuristic, coefficients not computed |
| R16901 | The hidden groups do not cancel these sums and none of the products contains a monomial of the F equations to six fields, so F = 0 to that order cannot remove them | numerical |
| R16902 | Without W, a mass term from broken supersymmetry still needs values: factors 4e-3 and 9e-3 times m_S for the fermions | heuristic |
| R16903 | With both pairs at m_S/10, m_S or 10 m_S the three forces of the 38-value point meet within 0.43 at factor 3, and in no draw without that margin | numerical, one loop |
| R16904 | With the pairs at their sizes from W the forces miss by 1.7 to 2.2 at factor 3, and by 1.2 to 2.5 when those sizes move ten times or the d masses are corrected; both pairs must stay below 2e9 to 2e11 GeV | numerical on an estimate |
| R16905 | The top from exact products alone goes from 172.2 GeV with the pairs at m_S to 168.7 GeV with their sizes from W | numerical |
| R16906 | The fourth light Q of that point is exactly 111.0; the 38 values were not moved to fit the top | symbolic; reading of the programs |

R16907 a R16917 quedan libres.

## 7. Siguiente paso

Ninguno en M61: el encargo manda parar. Si alguien la retoma, la única cuenta que decide es el coeficiente de 26.0 · 111.0 con 14 valores.

**Aviso para las demás.** Donde una pareja «sin masa» se puso a 10⁸ GeV, el acuerdo de las fuerzas puede ser prestado. Conviene contar cargas hasta el final antes de darlo por bueno.

**Nota para el mapa.** M61: *candidato*, sin cambio de puesto. Las dos parejas pueden pesar; con ese peso las fuerzas fallan en el punto de 38 valores. Rótulo general: **sin primera**.

**Ejecutado:** todos los comandos del programa y `ruff`. Ni pytest ni Lean.

— opus-5.5-high (Opus 5.6)
