> **Corrección ([build-lightn](build-lightn.md), 31 de diciembre de 2026).** El N más ligero de M65 pesa de 10⁻⁶ a 2 × 10⁻² en unidades de la cuerda, no de 3 × 10⁻³ a 4 × 10⁻²: faltaba quitar bien los campos comidos (R17805). Las raíces de la segunda copia estaban mal escritas; repetido, R17809 se mantiene, pero los conjuntos guardados de M65 sí dejan reglas de orden 4. La conclusión no cambia.

**Qué se ha construido:** la cuenta de si M1 y M65 pueden romper un poco la paridad de materia. *Ninguna de las dos puede, en los puntos guardados.* Todos sus neutrinos derechos pesan demasiado.
**Qué predicción o elección cambia:** la próxima cuerda necesita *un neutrino derecho ligero*, de masa como la de las supercompañeras o menor, que toque al leptón y al Higgs con un acoplo de 10⁻⁴ o menos. Y corrige la regla de `build-excess`: no hace falta u d d a 10⁻⁹, porque basta una mezcla diminuta entre leptón y Higgs.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio, «grieta pequeña = neutrino derecho ligero», la ventana de L H_u para este freno y la búsqueda completa de reglas de orden dos y tres en M65. Conocido: que L H_u da masa a los neutrinos y que la paridad de leptones de orden dos tiene anomalía.
**Elegido y calculado:** *elegidos*, m y los factores de orden uno. *Calculados*, cargas, productos y masas de N (coeficientes sorteados). *Números medidos reproducidos: ninguno.*

# build-crack: una grieta pequeña en la paridad de materia, en M1 y en M65

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17804 a R17817, solo propuestas. Un autor, un programa, sin lector. Programa: [build_crack.py](../scripts/build_crack.py). Salida: [build_crack.txt](../data/build_crack.txt). Viene de [build-excess](build-excess.md).

## 0. Una página

**Paso 1. La pregunta.** Con la paridad de materia exacta, el gaugino más ligero no se desintegra y sobra materia. Hay que agrietarla un poco. ¿Quién puede hacerlo dentro de la cuerda?

**Paso 2. El único candidato.** Tiene que encenderse un campo neutro que sea *impar* bajo la paridad. Esos campos son los neutrinos derechos, N.

**Paso 3. Por qué uno pesado no sirve.** La ecuación de un N de masa M es M × N + (términos con tres N o más) = 0. Si N es muy pequeño, solo queda M × N = 0, y N vale cero. Para que otro término lo compense hace falta

  N² ≥ M ÷ (masa de la cuerda).

O sea: *una grieta pequeña pide un neutrino derecho ligero*.

**Paso 4. Los nuestros son pesados.**

| | Neutros impares | El más ligero | Grieta mínima |
|---|---:|---:|---:|
| M1 | 66: 2 absorbidos, 64 pesados | 10¹⁴ GeV | 0,01 |
| M65 | 69: 10 absorbidos, 59 pesados | 1,5 × 10¹⁵ GeV | 0,05 |

**Paso 5. Y una grieta así es enorme.** El mismo N que abre u d d abre antes L H_u, la mezcla del leptón con el Higgs. En las dos cuerdas ese producto no necesita ningún otro campo. El neutrino medido pide que esa mezcla, en unidades de la cuerda, no pase de 10⁻¹⁵ (con m = 10⁷ GeV). *Falla por diez potencias de diez o más.*

**Paso 6. ¿Y una regla que prohíba L H_u y deje u d d?** Sería contar leptones de dos en dos o de tres en tres. En M65 he probado todas las simetrías de carga de esos órdenes, 65 536 y 43 millones. *Ninguna lo hace.* En los puntos guardados de M1 no queda ninguna.

**Paso 7. La buena noticia.** Esa mezcla con el Higgs *también* desintegra al gaugino. Con que valga más de 10⁻¹³ de la masa del Higgsino, basta. El neutrino deja llegar hasta 10⁻⁴. Es una ventana de nueve potencias de diez, mucho más cómoda que la de u d d.

**Paso 8. Encaja con la masa del neutrino.** Un N de masa m = 10⁷ GeV con acoplo 10⁻⁴ da un neutrino de unos 0,02 eV. Los medidos piden 0,05. *Es un tamaño, no una predicción:* el acoplo se elige.

**La regla corregida:**

> *La próxima cuerda debe dejar un neutrino derecho con masa de m o menos, con acoplo a L H_u de 10⁻⁴ o menos (para m = 10⁷ GeV), y una fuerza oculta que frene el dilatón sin tamaños sueltos. La dirección u d d debe seguir frenada solo por (u d d)².*

Vale si los factores de orden uno son de orden uno y si algo de la supersimetría rota empuja a ese N fuera de cero. Eso último no está calculado.

*Confianza: paso 3, a mano. Paso 4, contado, con masas sorteadas en tamaño. Paso 6, búsqueda completa en M65. Pasos 5, 7 y 8, estimaciones.*

## A. Las ventanas, escritas antes de mirar M1 y M65

Cotas de `build-excess` (sección D), con dos nuevas a mano. m es el gravitino y también la masa de los escalares. *(heuristic)*

| m (GeV) | u d d, mínimo (gauginos fuera antes de los núcleos) | u d d, máximo (no borrar el exceso) | (u d d) × (Q L d), máximo por el protón | L H_u ÷ M_s, máximo por el neutrino |
|---|---:|---:|---:|---:|
| 10⁶ | 2 × 10⁻⁹ | 1,5 × 10⁻⁵ | 2,5 × 10⁻¹⁹ | 8 × 10⁻¹⁷ |
| 10⁷ | 7 × 10⁻¹⁰ | 5 × 10⁻⁵ | 2,5 × 10⁻¹⁷ | 2 × 10⁻¹⁵ |
| 10⁸ | 2 × 10⁻¹⁰ | 1,5 × 10⁻⁴ | 2,5 × 10⁻¹⁵ | 8 × 10⁻¹⁴ |
| 10⁹ | 7 × 10⁻¹¹ | 5 × 10⁻⁴ | 2,5 × 10⁻¹³ | 2 × 10⁻¹² |

- **Máximo de u d d:** 0,01 λ² T menor que la expansión cuando T = m.
- **L H_u:** no es un acoplo, es una masa μ'. Mezcla el Higgs con el leptón y da al neutrino unos M_Z² cos²β (μ'/μ)² / M_gaugino. Pido menos de 0,05 eV, con μ = 1,5 m, cos²β = 0,5 y M_gaugino = 0,05 m.
- **Neutrón–antineutrón:** con m de 10⁶ GeV o más, no limita.
- **Pasa** una cuerda si un mismo valor impar da u d d dentro de su ventana y Q L d, L L e y L H_u por debajo de las suyas, y (u d d)² es lo primero que frena esa dirección. Factores de orden uno puestos a 1. Margen: un factor 10 en cada acoplo.
- **Falla** si no hay ningún campo impar que pueda tomar un valor pequeño, o si L H_u queda más de 10 veces por encima.

**Corrección, hecha después.** La columna del mínimo de u d d sobra. Suponía que solo u d d podía desintegrar al gaugino. L H_u también lo hace, y con muchísimo menos (sección B). El resto de la tabla no cambia.

## B. La ventana de L H_u (R17806, R17807)

La mezcla ξ = μ'/μ da al gaugino la vía χ → leptón + Higgs: Γ ≈ g'² ξ² M_χ/(32π), con M_χ = 0,03 m.

| m (GeV) | ξ mínimo (núcleos) | ξ máximo (neutrino) | acoplo máximo de un N de masa m |
|---|---:|---:|---:|
| 10⁶ | 4 × 10⁻¹³ | 2 × 10⁻⁵ | 6 × 10⁻⁵ |
| 10⁷ | 10⁻¹³ | 8 × 10⁻⁵ | 2 × 10⁻⁴ |
| 10⁸ | 4 × 10⁻¹⁴ | 2 × 10⁻⁴ | 6 × 10⁻⁴ |
| 10⁹ | 10⁻¹⁴ | 8 × 10⁻⁴ | 2 × 10⁻³ |

- *Heuristic.* Si N toma un valor cercano a m, μ' = y m, y las dos últimas columnas son la misma condición. En ese caso el protón está a salvo: λ″ sería de unos 10⁻¹¹ y λ′ de 10⁻⁹ o menos.
- Si N toma un valor mayor, como √(m M_s), el acoplo máximo baja en la misma proporción: con m = 10⁷, a unos 10⁻⁹.
- Un acoplo de 10⁻⁴ son unos 9 valores de 0,37.

**Si se insiste en u d d a 10⁻⁹.** El N que lo da tendría que tocar L H_u menos que u d d. Cociente máximo: 4 × 10⁻⁸, 3 × 10⁻⁶, 4 × 10⁻⁴ y 0,03 para m de 10⁶ a 10⁹ GeV. En las dos cuerdas el producto L H_u N es *más corto* que u d d N.

## C. Las reglas posibles (R17808, R17809)

**A mano, sin cuerda.** Una regla exacta tiene que cuadrar con la fuerza débil y el color a la vez (condición de Ibáñez y Ross, de memoria; no he abierto el artículo). Con tres familias:

| Regla | Suma débil | Suma de color | ¿Cuadra? | Permite u d d | Permite L H_u |
|---|---:|---:|---|---|---|
| Materia, de 2 en 2 | 12 | 12 | sí | no | no |
| Leptones, de 2 en 2 | 3 | 0 | **no** | sí | no |
| Bariones, de 2 en 2 | 9 | 12 | **no** | no | sí |
| Leptones, de 3 en 3 | 3 | 0 | sí | sí | no |
| Bariones, de 3 en 3 | múltiplo de 3 | múltiplo de 3 | sí | no | sí |

*La única que sirve es la de leptones de tres en tres.* Prohibiría además las masas N N: el neutrino sería de Dirac y pediría acoplos de 10⁻¹².

**En M65, búsqueda completa** (*numerical*; exacta para esta clase). Simetrías de carga de orden 2 y 3, triviales en nuestras fuerzas y con la misma carga en las tres familias netas:

| | Probadas | Encontradas |
|---|---:|---:|
| Materia, de 2 en 2 (control) | 65 536 | 1 792 |
| Leptones o bariones, de 2 en 2 | 65 536 | 0 |
| Leptones o bariones, de 3 en 3 | 43 046 721 | 0 |

- Completa R17647, que solo miraba el orden dos con SU(4).
- *No incluye* reglas que distingan familias, ni las que también giran W.

**En M1:** en P1 y P2 queda un grupo de dos elementos, la paridad. Con el campo 60 apagado queda además una regla de tres, pero no trata igual a los tres leptones, y ese punto ya estaba descartado por los quarks. *No he buscado en la cuerda M1 entera.*

## D. Los productos (R17810, R17811)

Número de valores *pares* que acompañan a cada producto con un N:

| Producto | M1 (P1 y P2) | M65 (conjunto de 70) |
|---|---:|---:|
| L H_u N | **0** (7 casos) | **0** (11 de los 69 N) |
| u d d N | 1 (campo 112.0) | 2 |
| Q L d N, L L e N | no contados | 2 y 2 |
| (u d d)² directo | 0 (5 casos) | ninguno con 0; el siguiente posible lleva 3 |

- *Por cargas y reglas de los planos.* No he comprobado que los coeficientes no sean cero, ni he proyectado sobre los quarks ligeros. En M65 los números 0 y 2 salen de la regla de tres en tres.
- **La dirección u d d sí es plana** hasta (u d d)². Un producto impar solo la frena con un N, y al ser N pesado eso vuelve a dar (u d d)². También u u d e la deja libre: pide dos u distintas.
- **Coeficiente por el N pesado:** C₆ = k² M_s/(2 M_N), entre 1 y unos 100. Vale para la historia en que el dilatón empieza con poca energía y m ronda 3 × 10⁶ a 3 × 10⁷ GeV. *Heuristic.*

## E. Los N pesados (R17804, R17805, R17812)

- **M1:** 64 con masa y dos absorbidos, el más ligero de 10¹⁴ GeV (R13048 y `core-fair1`). Es del punto A; en P1 y P2 la cuenta de campos es la misma, 66, pero no he rehecho las masas.
- **M65:** los 69 tienen producto de masa; 50 con un valor y los demás con cuatro. En los tres vacíos de `build-m65two`, el más ligero que no se absorbe pesa de 3 × 10⁻³ a 4 × 10⁻² de la cuerda, en ocho sorteos. *Numerical, solo tamaño.*
- **D = 0 y F = 0.** Con N = 0 se cumplen. Con N pequeño, F es lineal en N y su matriz no tiene ceros: *está apagado por sí mismo, no es un número libre*. La supersimetría rota tampoco lo enciende, porque m es mucho menor que M_N y la paridad prohíbe un empujón lineal.
- **Salida no mirada:** otro punto de las direcciones planas donde una de esas masas se anule. Costaría elegir un número por la masa y otro por el acoplo.

## F. El freno (R17813)

- **M1, en P1 y P2: no tiene.** Solo quedan nuestras doce fuerzas, ninguna oculta. Nada empuja el dilatón. Es la misma condición que tumbó el punto guardado de M64.
- **M65:** lo frena una SU(2), pero quedan 22 direcciones planas reales hasta ocho campos. Los productos de nueve las tocan. *No se sabe cuántas quedarán sueltas.*

## G. La tabla final

| Condición | M1 (P1, P2) | M65 (tres vacíos) |
|---|---|---|
| Dirección u d d frenada primero por (u d d)² | sí, por cargas | sí, por cargas |
| Grieta pequeña en la paridad | **no**: N de 10¹⁴ GeV | **no**: N de 10¹⁵ GeV |
| Freno sin tamaños sueltos | **no**: no hay fuerza oculta | sin decidir: 22 direcciones |

**¿Cuál sigue?** Ninguna pasa. *Si hay que seguir con una, M65*: tiene freno, y sus direcciones planas podrían llevar a un punto con un N ligero. M1 pierde dos condiciones.

## H. Límites

- Todo es de los puntos guardados. No he buscado vacíos.
- Los de M65 no son definitivos: faltan los productos de nueve campos.
- La cota del neutrino supone que L H_u no se alinea con el Higgs. Si se alineara, aflojaría.
- Qué valor toma un N ligero depende de su masa al romperse la supersimetría. No está calculado.
- He supuesto grieta por un campo N. Una fuerza oculta no puede romper una paridad que es parte de las cargas.
- No rompo a sabiendas ninguna de las 32 frases; no las he repasado.

**Error propio corregido:** la primera cuenta de u d d en M65 daba cero, porque puse el mismo color a los tres quarks. La primera búsqueda en M1 usaba mal las coordenadas; la paré y no uso nada de ella.

**Ejecutado:** `windows`, `m65` (44 s), `m1 P1` y `m1 P2`, y `ruff`. Ni pytest ni Lean. `m65` necesita `build_m65two.py` y sus datos, en la rama `build-planefam`.

## I. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17804 | A matter parity broken by a small value N needs an odd neutral field of mass M_N below N^2 M_s; if all odd neutral fields are heavy the small value is off by itself | symbolic, order-one couplings |
| R17805 | In the three good vacua of M65 with hidden SU(2) the lightest uneaten odd neutral field weighs 3e-3 to 4e-2 string units, so the least crack is about 0.05 | numerical, drawn coefficients |
| R17806 | L Hu alone removes the gauginos of the brake: mu'/mu from 1e-13 is enough and the neutrino masses allow up to 8e-5 at m = 1e7 GeV; u d d at 1e-9 is not needed | heuristic; corrects R17800 and R17803 |
| R17807 | A right-handed neutrino of mass m with coupling 1e-4 at m = 1e7 GeV gives both a light neutrino of the measured order and, with a value near m, the crack | heuristic, coupling chosen |
| R17808 | Of the rules by two or three equal on the families that allow u d d and forbid L Hu, only lepton number modulo three has equal weak and colour sums | symbolic, elementary; known kind of condition |
| R17809 | M65 has no charge symmetry of order two or three that acts as lepton or baryon number on the three net families; 1792 act as matter parity | numerical, complete list |
| R17810 | With one odd field, L Hu N needs no even value in M1 (P1, P2) or M65, while u d d N needs one and two | by charges and plane rules |
| R17811 | In M1 and M65 the flat direction u d d is stopped first by (u d d)^2, directly at six fields in M1 or through a heavy N | by charges; coefficients not checked |
| R17812 | M1 cannot have a small crack at its stored points: its 64 odd neutral fields weigh 1e14 GeV or more | numerical (R13048), physical argument |
| R17813 | M1 at P1 and P2 keeps no hidden force, so nothing found holds its dilaton | from the stored count; physical argument |
| R17814 | Rule: one right-handed neutrino at or below the superpartner mass, coupled to L Hu by 1e-4 or less, plus a brake without loose sizes | judgement |

R17815 a R17819 y R17830 a R17839 quedan libres.

**Mapa.** M1: *en reserva*; en P1 y P2 no tiene freno ni grieta. M65: *abierta*; le falta un neutrino derecho ligero.

## J. Siguiente paso

Uno: **en los contenidos de dos copias con fuerza oculta ya guardados, contar por cargas los neutros impares que quedan sin masa hasta nueve valores, y cuántos valores lleva su L H_u N.** Se busca exactamente uno o dos sin masa y nueve valores o más en el acoplo. Son cuentas, sin resolver vacíos.
