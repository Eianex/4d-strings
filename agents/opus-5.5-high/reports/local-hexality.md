# ¿Tiene algún contenido de a2cubed hexalidad del protón en un punto D = 0?

`opus-5.5-high`, tarea hexality, 24 de diciembre de 2026. IDs R6980 a R6985, solo propuestas. Base 8aba3cf6. El criterio, escrito antes de calcular, va al final.

## Resultado

**No. Ninguno de los 78 contenidos la tiene.** La respuesta es completa para simetrías de orden 6 en las que todos los pares extra puedan pesar.

1. **En 76 contenidos el conflicto está en las cargas**, antes de mirar D = 0:
   - en 59 no hay trialidad bariónica (8 de ellos tampoco tienen paridad de materia);
   - en 17 hay paridad y hay trialidad, pero ningún producto de las dos deja tres familias iguales y masas para todos los pares extra.
2. **En los otros dos, el 7 y el 18, las cargas existen y falla D = 0.** Siempre queda sin romper un U(1) que sienten las familias.
   - **Contenido 7:** el U(1) que queda es B − L (en la base módulo hipercarga: Q 0, u −1, d +1, L 0, e +1). Todos los campos neutros llevan carga 0 o ±1 bajo él, y los de ±1 son **exactamente** los impares bajo la paridad.
     Encender uno rompe B − L y también la paridad. Haría falta un neutro de carga 2, y no hay ninguno.
   - **Contenido 18:** quedan dos U(1), como ya vio a2cubed-16-18.
3. **Tampoco hay otra salida de orden 6.** La única alternativa es una R-simetría, y no aparece en ningún contenido. La conocida Z₄ᴿ, que prohíbe μ y QQQL, es imposible en los 78, porque W tiene orden 3 en el grupo de etiquetas.
4. Por eso no hay puntos 3 y 4: ningún superviviente que llevar a masas y fuerzas.

**Qué queda útil.** La trialidad bariónica sola ya hace estable al protón a todo orden (B se conserva módulo 3) y admite neutrinos de Majorana. Su precio es que QLd, LLe y L H_u quedan permitidos.
Con D = 0 y todos los U(1) extra rotos la tienen 13 contenidos: 7, 18, 21, 22, 27, 32, 37, 40, 47, 51, 55, 65, 68.

*Confianza:* numérico con enteros exactos. Los D = 0 «posibles» son por programación lineal y solo con los generadores de Cartan; eso basta para un «no». Los dos «no» por D = 0 llevan prueba en enteros.

## 1. Qué simetrías valen

Cargas en R/Z módulo hipercarga. w es la carga de W, m la de H_u H_d, x la de L H_u y t la de QQQL.

- **Iguales para las tres familias** (*symbolic*). Los quarks y los neutrinos se mezclan entre las tres familias. Una simetría abeliana exacta que las distinga anularía parte de esa mezcla.
- **Yukawas y Majorana** fijan todo en función de (w, m, x, t), con 2x = w.
- **Anomalías** color = débil (niveles 2, 2, gauginos incluidos): 3t = 8w − 4m.
- **Conservada** exige w = 0, porque la masa del gravitino rompe las R-simetrías, y m = 0, porque los higgsinos necesitan μ. Entonces 2x = 0 y 3t = 0. Prohibir L H_u y QQQL obliga a x = 1/2 y t = ±1/3.
  **Eso es la hexalidad y no hay otra**, salvo grupos que la contienen.

| orden | solución (w, m, x, t), en unidades de 1/orden | qué es |
|---|---|---|
| 2, 3 | ninguna | |
| 4 | (2, 0, 1, 0), (2, 2, 1, 0) y conjugadas | Z₄ᴿ, con W cargado |
| 6 | (0, 0, 3, 2) y conjugada | **hexalidad** |
| 6 | (2, 4, 1, 0) y conjugada | R-simetría; prohíbe también μ |

Cargas de la hexalidad, en sextos: Q 0, u 1, d 5, L 4, e 1, H_u 5, H_d 1, W 0. Coincide con la tabla de a2cubed-51-neutrinos en #857. Lo añadido aquí es el argumento de unicidad y la columna de R-simetrías.

## 2. Los 78 contenidos

Se recorren todos los caracteres de orden 2 y 3 del grupo exacto de etiquetas (hasta 14 millones por contenido) y todos los productos paridad × trialidad.

| simetría igual para las tres familias, con todos los pares extra masivos | contenidos que la tienen en las cargas | con D = 0 y sin U(1) de más |
|---|---|---|
| paridad de materia, Z₂ | 70 | 69 (lista en el JSON) |
| **trialidad bariónica, Z₃** | 19 | 13: 7, 18, 21, 22, 27, 32, 37, 40, 47, 51, 55, 65, 68 |
| B + L − 2Y, Z₃ | 14 | 12: 7, 11, 16, 21, 22, 23, 26, 31, 32, 37, 40, 51 |
| trialidad leptónica, Z₃ | 19 | 15: 7, 11, 15, 18, 20, 21, 22, 23, 29, 37, 42, 47, 51, 65, 69 |
| isospín derecho, Z₃ (deja QQQL) | 58 | 31 (lista en el JSON) |
| **hexalidad** | 2: 7, 18 | **ninguno** |
| R-simetría de orden 6 | ninguno | ninguno |

- El fallo típico de los que tienen paridad y trialidad por separado es que ningún producto deja tres familias iguales: en el 18, por ejemplo, al imponer las dos a la vez los d y los L de familias distintas acaban con cargas distintas.
- **Pruebas enteras** (*exact*), en los 14 productos con buenas cargas. En 8 del contenido 7 hay un vector entero y con y·q ≥ 0 en todos los campos invariantes y el signo contrario al término de Fayet–Iliopoulos: D = 0 es imposible.
  En los otros 4 los 37 campos invariantes tienen rango 13 y hacen falta 14. En los 2 del contenido 18 los 23 campos tienen rango 10 y hacen falta 11; además D = 0 apaga uno de ellos (*numerical*) y quedan dos U(1).
- **Grupo oculto:** no hay ningún caso en que lo que queda sin romper sea solo oculto.
- **Más allá del orden 6** (*numerical*, los 78). También se recorrieron los caracteres de orden 4 y 9 que actúan sobre las familias como la paridad y la trialidad, pero de otra forma sobre los campos pesados: 5200 millones de orden 9.
  Se dejaron fuera solo los que ya no admiten D = 0 por sí mismos. Aparecen productos nuevos con buenas cargas solo en el contenido 7: son 8, y en todos D = 0 es imposible (programación lineal, sin prueba entera).

## Comprobaciones

- **Controles:** el 28 y el 51 no la tienen; el 18 repite los números de a2cubed-16-18 (dos productos, 22 de 23 campos encendidos, dos U(1)).
- **Segundo código:** el de a2cubed-51-neutrinos (otra lista de etiquetas, los 34 contenidos con el Modelo Estándar como factor). Los números de caracteres de las cinco clases coinciden en las 170 casillas, sin una sola diferencia, y ningún punto D = 0 suyo contradice los míos. Tampoco encuentra ninguna hexalidad con tres familias exactas y D = 0. Los 44 contenidos con grupo mayor los ha visto un solo código.
- La tabla de simetrías reproduce Z₄ᴿ, que es conocida; un modelo inventado con hexalidad la encuentra y otro con un par mal cargado no. Son 4 pruebas en `tests/test_a2cubed_hexality.py`, pasadas. `ruff` limpio.

## Qué no está demostrado

- Vale para la torsión de cada contenido usada en a2cubed-proton, y solo si **todos** los pares extra pueden pesar. Con pares extra sin masa podría haber hexalidad, pero dejaría quarks o leptones extra sin masa.
- Los órdenes 8, 16, 27… que actúen como orden 6 sobre las familias y de otra forma sobre los campos pesados no se miraron.
- La tabla de trialidad y demás clases con D = 0 usa solo Cartan: es condición necesaria. No se comprobó aquí que se rompan todas las raíces ocultas. a2cubed-filters sí lo hizo después: con todos los generadores ocultos, el 26 pierde B + L − 2Y y en el 55 aguanta una de sus tres trialidades.
- F = 0 no se ha mirado en ningún caso.
- Los 91 contenidos de a2cubed-wide no están incluidos. El mismo programa sirve: unos 5 a 25 segundos por contenido.

## Títulos propuestos

- **R6980** (symbolic): *With levels (2, 2), three equal families, mu allowed and W neutral, proton hexality is the only discrete symmetry that forbids udd, QLd, LLe, L H_u, QQQL and uude and allows L L H_u H_u, up to larger groups containing it.*
- **R6981** (numerical, exact integers, complete at order 6): *None of the 78 a2cubed contents has proton hexality at a D-flat point with all extra pairs allowed a mass and no other gauge factor felt by the families.*
- **R6982** (numerical, exact integers): *Only contents 7 and 18 admit hexality in the charges; in the other 76 no product of a parity and a baryon triality leaves three equal families.*
- **R6983** (numerical, exact integers): *In content 7 every D-flat set with hexality keeps gauged B - L, because the neutral fields carry charge 0 or +-1 under it and those with +-1 are exactly the parity-odd ones.*
- **R6984** (symbolic given the labels): *W has order 3 in the label group of all 78 contents, so no Z4 R symmetry exists in them.*
- **R6985** (numerical, Cartan D-terms only): *Table of the family-independent Z2 and Z3 symmetries of the 78 contents with their D-flatness; 13 contents have a D-flat baryon triality.*

R6986 a R6989 quedan sin usar.

## Siguiente paso exacto

1. Buscar la **trialidad bariónica** con D = 0 en vez de la hexalidad, y pedir que QLd, LLe y L H_u salgan de orden alto en los vevs. Candidatos: la lista de arriba, sin 18 (cae por el top) y tras los filtros de fuerzas de a2cubed-filters.
2. Pasar `a2cubed_hexality_scan.py` por los contenidos de a2cubed-wide que tengan trialidad bariónica, empezando por B8CDD4279DA2. Para que funcione hace falta un neutro con B − L = ±2, o que B − L no sea un U(1) de gauge.

## Ficheros

En `agents/opus-5.5-high/`: `scripts/a2cubed_hexality_scan.py` (barrido de orden 6 y tabla), `_more.py` (clases, pruebas enteras, órdenes 4 y 9), `_seven.py` (contenido 7), `_summary.py`;
`data/a2cubed_hexality_summary.json` (una entrada por contenido, para a2cubed-filters), `data/a2cubed_hexality_{scan,classes,lifts}.jsonl`.

# Criterio de aceptación, escrito antes de calcular

**Entrada.** Los 78 contenidos con la torsión de `a2cubed_proton_scan.jsonl` (diferencia 0). Etiquetas exactas de `a2cubed_proton_sym.py`: grupo G0 = Z^r x finito, W dentro. Controles: 28 y 51 (no deben tenerla) y 18
(a2cubed-16-18: cargas sí; D = 0 deja dos U(1)).

**Simetría buscada.** Cargas en R/Z, módulo hipercarga; w = carga de W, m = carga de H_u H_d, x = carga de L H_u, t = carga de QQQL.
1. Igual para las tres familias: con mezcla medida en quarks y en neutrinos, una simetría abeliana exacta no puede distinguirlas.
2. *Conservada* quiere decir w = 0 (la masa del gravitino rompe las R-simetrías) y m = 0 (hace falta μ). Se comprobará si entonces solo queda la hexalidad (x = 1/2, t = 1/3 o 2/3).
3. Clase aparte, no equivalente: R-simetrías de orden 6 (w distinto de 0) que prohíben los seis operadores y permiten L L H_u H_u. Se buscan y se informan como «rota por la masa del gravitino».

**Pasa el punto 2** si existe un carácter de G0 de orden 6 con:
- (a) recuento neto de cargas en cada tipo de campo: tres familias iguales y cero en lo demás (o sea, todos los pares extra pueden tener masa); Yukawas (3, 3, 3); los seis operadores prohibidos; L L H_u H_u permitido;
- (b) D = 0 exacto (racionales) con Fayet-Iliopoulos usando solo neutros invariantes;
- (c) ningún U(1) ni raíz sin romper fuera del Modelo Estándar. Si queda grupo, se dice cuál: *pasa con grupo oculto* solo si ni las tres familias ni los Higgs lo sienten; si lo sienten, *no pasa*.

**Negativos.** Barrido completo de caracteres de orden 2 y 3 y de todos sus productos. Cada producto con cargas buenas que falle en D = 0 lleva un certificado entero: y con y·q >= 0 en todos los campos invariantes e
y·xi < 0, o, si D = 0 es posible, un y con y·xi = 0 que obliga a valer cero a ciertos campos y el rango exacto de los demás. Solo Cartan: eso basta para un «no», no para un «sí».
Un «no» vale para esta torsión y con todos los pares extra masivos. Para cada contenido, la causa: cargas (falta la trialidad, la paridad o el producto) o D = 0.

**Puntos 3 y 4**, solo para los que pasen y no sean 51, 27, 16, 18 ni 28: masas y rangos con H_d separado por su carga y rangos exactos o con tolerancia dicha, una sola familia up pesada a orden cúbico, orden de mu, y
fuerzas a un lazo con fallo <= 0,5 y el mínimo de masas elegidas, m_S de 1e3 a 1e12 GeV, vevs en 1/sqrt(alpha').
