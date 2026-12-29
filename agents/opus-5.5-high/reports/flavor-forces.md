**Decisión del 4D que esta nota cambia:** si los datos de los quarks y el encuentro de las tres fuerzas pueden vivir en UNA cuerda de esta clase, y sobre cuál se sigue construyendo. Respuesta: los quarks caben enteros en c5; las fuerzas y el protón no caben en ese mismo punto. Falta un ingrediente concreto (quarks Q espejo) y conviene buscarlo antes de seguir ajustando.

# Una cuerda admite todos los datos de los quarks en un vacío exacto, pero ahí mismo las fuerzas fallan y el protón queda sin protección

> **Nota (integración 49, 29 de diciembre de 2026).** Registrado como R9930 a R9938. Repetidas las 6 pruebas dirigidas y las fuerzas del punto (`flavor_forces_point.py`): mismos números. **Aviso:** la prueba de las cargas ±1/2 atadas no se ha pasado a las cuerdas con k_Y = 8/3 (M20, b 17, c 49).

Tarea `flavor-forces`, `opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R9930 a R9949, solo propuestas. Un autor, sin revisar. Continúa [relations-16.md](relations-16.md). Nombres: M25 es A5⁴D4 c 45; c28 es A5⁴D4 c 28; c5, a58, b55, a66 y b38 son de A7²D5²; a17 es A5⁴D4 a 17.

| Impuesto | Deducido | Contraejemplo que lo tumbaría, y si se buscó |
|---|---|---|
| D = 4, giro derecho (1/3, 1/3, 1/3), punto E6, tres familias, supersimetría a baja energía | En a17 **los nueve signos pendientes son físicos** (512 clases), y el ajuste de Astra sobrevive en las cinco clases probadas además de la suya | Una clase donde el ajuste se pierda. Probadas 5 de 511: ninguna |
| SU(4) oculto sin romper que confina las cargas ±1/2 | En M25, y en a58 y b55 con k_Y = 11/3, **las fuerzas fallan por 10,6 en 1/α** | En a58 y b55, un vacío que rompa ese SU(4): no estudiado |
| c5, k_Y = 14/3; F = 0 y D = 0 hasta cuatro campos; diez números pedidos | **Las seis masas de quarks, los tres ángulos y la fase salen juntos** en un vacío exacto (suma de cuadrados de F y D menor que 10⁻⁵⁰) | — |
| Lo mismo, con la constante del top encendida | A lo sumo **cinco** de las seis parejas extra de d pueden aligerarse; las fuerzas piden las seis, o cinco casi en la escala débil | Un vacío con los otros cinco tipos de campo neutro encendidos. Buscado poco: no lo hallé |
| Una pareja d ligera en c5 | Se acopla a u y e con tamaño 0,6 g y **ninguna simetría prohíbe la otra mitad**: haría falta un producto de constantes menor que 10⁻¹⁹ a 10⁷ GeV | Que el tensor de sabor de los términos de siete campos se anule. No calculado |

# Resultado

**Ninguna cuerda de esta clase reúne hoy las dos cosas.** La mejor es c5.

1. **Quarks: sí.** Un solo vacío de c5 da las tres constantes de tipo up, las tres de tipo down, los tres ángulos y la fase. *Numérico, con 50 dígitos en el vacío y doble precisión en las constantes.* Son **diez números pedidos y diez obtenidos**: un ajuste, no una predicción. Aquí el signo de cada término se puede quitar redefiniendo campos, así que no queda la duda de a17.
2. **Fuerzas: no en ese punto.** Con el acoplo del ajuste (1/α = 3) faltan 7,6 unidades de 1/α; se tolera 0,3. La causa no es solo el color. Las 39 parejas de leptones extra pesan entre 1/50 y 1 veces la escala de la cuerda, y eso gasta más hipercarga de la que hay.
3. **Protón: no.** Lo que las fuerzas necesitan ligero es justo lo que lo desintegra.

La línea debería seguir con c5 como banco de pruebas de los quarks y **no** gastar más en ajustarle las fuerzas.

## 1. Los símbolos

- *Campo neutro*: no siente el Modelo Estándar y puede encenderse. v es su valor, en unidades 1/√α'. NPa, N0c, N1b… son nombres: la segunda letra dice plano (P) o punto fijo (0, 1, 2).
- *F = 0, D = 0*: condiciones de vacío supersimétrico.
- g: acoplo de la cuerda; 1/α = 4π/g². M_s = 5,27·10¹⁷ g GeV.
- *Pareja d*: un quark extra con la carga del d y su compañero. Pueden pesar poco o mucho.
- τ = ln(M_s/m)/2π: lo que aporta al reparto de las fuerzas una pareja de masa m. Cero si pesa como la cuerda.
- *Constante*: el acoplo de un quark con el Higgs, dividido por g.

## 2. Comprobación de a17 (paso 1)

*Numérico; [flavor_forces_a17.py](../scripts/flavor_forces_a17.py).* Todo se rehace desde los valores neutros.

| pregunta | resultado |
|---|---|
| familias ligeras y Higgs (cuatro puntos de Astra) | 3 u, 3 d; un H_u; H_d dentro de los cuatro dobletes ligeros. Residuo menor que 5·10⁻¹⁵ |
| constantes, ángulos y J | coinciden con R2437 y R2438 en todas las cifras dadas |
| masas de las demás parejas (unidades del cálculo) | la u más ligera 1,2·10⁻⁵; la d, de 6·10⁻⁴ a 1,4·10⁻³; el doblete, de 5·10⁻⁵ a 5·10⁻⁴ |
| signos | 36 términos, 37 campos, rango 27: **9 signos físicos**. Los 12 del potencial neutro se quitan |
| otras clases de signos | 5 sorteadas, distintas entre sí y de la original: **el ajuste sobrevive en las 5** |

Para cambiar de clase giré cada coeficiente de +1 a −1 por el círculo complejo, manteniendo los nueve números pedidos en cada paso. Ninguna clase cambia los rangos ni el up sin masa. Los signos importan para el valor de cada campo, no para que haya ajuste. Son calculables en principio (salen de la regla de signos de la red); no lo he hecho. No he mirado los seis campos: es tarea de Astra.

## 3. Qué cuerdas pueden (paso 2)

*Numérico: recuento con las cargas; todos los campos neutros a favor.* Rango con uno o dos valores neutros.

| cuerda | k_Y | up | down | leptones | fuerzas |
|---|---|---|---|---|---|
| M25 | 11/3 | solo ε: m_c = m_t, m_u = 0 | 3 | sí | **no**, faltan 10,6 |
| a58 = b55 | 11/3 | 3 | 3 | sí | **no**, faltan 10,6 (con SU(4) entero) |
| c28 | 11/3 | 3 | 2: m_d = 0 | sí | hasta 1/α = 5,7, con d por debajo de 2,7·10⁵ GeV (R9895) |
| **c5** (A1) | 14/3 | **3** | **3** | **sí** | hasta 1/α = 4,2, con d por debajo de 3·10⁹ GeV |
| a66 = b38 | 14/3 | ninguno | — | ninguno | hasta 1/α = 4,2, con d por debajo de 1,2·10¹³ GeV |

**Por qué caen M25, a58 y b55.** Los programas anteriores dejaban libres las masas de las cargas ±1/2. No lo son. En estas cuerdas los seis dobletes sin hipercarga y doce parejas de carga ±1/2 llenan el 4 y el 4̄ del mismo SU(4) que confina. Cualquier masa entre ellos rompe el Modelo Estándar. Solo comparten la escala de confinamiento, y ahí la ayuda de unos (+6) se cancela con el coste de los otros (−6). *Numérico, a un lazo; tampoco se arregla con error 2 y supercompañeros a 3 TeV.*

**Otra condición que faltaba: el peso medio.** Decir «las fuerzas pueden juntarse» suponía todas las demás parejas en M_s. Masa media mínima, en M_s, con las d y los tripletes débiles libres:

| cuerda | parejas de leptones extra | 1/α = 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| c28 | 12 | 0,26 | 0,34 | 0,44 | 0,59 |
| a66 = b38 | 39 | 0,47 | 0,58 | 0,74 | 0,94 |
| c5 | 42 | 0,52 | 0,63 | 0,77 | 0,95 |

## 4. El ajuste de c5 (paso 2)

**Regla del Higgs.** H_d es la dirección sin masa dentro de los dobletes LPa. H_u es una dirección sin masa de los dobletes H. Los leptones son las tres copias de L1a, sin masa a cuatro campos.

**Orden real de los hechos.** Hice ajustes de prueba antes de escribir la regla y la lista reservada en un commit (b57b289a). La regla no cambió después, pero no es una declaración previa limpia.

| cantidad, en unidades de g | pedida | obtenida |
|---|---|---|
| top, charm, up | 0,24; 0,00072; 1,2·10⁻⁶ | iguales |
| bottom, strange, down | 0,00288; 5,47·10⁻⁵; 2,74·10⁻⁶ | iguales |
| us, cb, ub, fase | 0,225; 0,044; 0,0037; 1,2 | iguales; J = 3,3233·10⁻⁵ |

El punto está en [flavor_forces_points.json](../data/flavor_forces_points.json). El verificador ([flavor_forces_look.py](../scripts/flavor_forces_look.py)) lee solo los valores neutros y la dirección de H_u.

- Las referencias son las de trabajo de Astra, sin evolución de energías.
- H_u: quedan **dos** parejas de dobletes ligeras. Elegir una es un número complejo más.
- El coeficiente de los términos de cuatro campos, 2,235 g, es derivación propia sin revisar. Mueve el tamaño de los valores, no los rangos.

## 5. Las fuerzas en el mismo punto

*Numérico, a un lazo; [flavor_forces_point.py](../scripts/flavor_forces_point.py).* Lo que falta en 1/α, más allá de 0,3, dejando libres las d, los tripletes débiles y lo que no tiene masa a este orden:

| 1/α | punto del ajuste | ajuste con cinco d ligeras |
|---:|---:|---:|
| 1 | 0,0 | 0,4 |
| 1,5 | 0,6 | 2,2 |
| 2 | 2,9 | 3,8 |
| 3 (el del ajuste) | **7,6** | **7,6** |

El 0,0 no es un éxito: pide las seis d a 10⁷ GeV y ahí pesan como la cuerda. Además g = 3,5 está fuera de control y la constante del top crecería con g.

**¿Pueden aligerarse las d sin perder los quarks?** Cinco sí. D = 0 da 2|N2d|² = |N0c|² − |N0d|². Subiendo N0d, N2d baja a cero y con él tres parejas. Otras dos bajan alineando N1b y N2e. Lo hice con los diez números de los quarks fijos en cada paso, hasta 10⁻³ y 10⁻⁴ en las unidades del cálculo.

**La sexta no.** Con los diez tipos de campo encendidos, D = 0 obliga a |N1b|² ≥ |N0c|²/2 y |N2e|² ≥ 3|N0c|²/2, y |N2d|² no pasa de |N0c|²/2. Si las tres parejas dt0a perdieran la masa, N1b y N2e serían paralelos en el SU(3) oculto, y la D de ese grupo pediría |N2d|² ≥ 2|N0c|². Contradicción. N0c es el valor que da masa al top. *Argumento exacto sobre desigualdades numéricas; la búsqueda directa lo confirma.*

**Un lastre más.** N2d da masa también a seis parejas de carga ±1/2. Si pesan tan poco como las d, el mejor caso falla por 0,6 a 1/α = 1 y por 2,4 a 1/α = 3, incluso con todo lo demás en M_s. Se salvaría si términos de once campos o más les dieran masa.

## 6. El protón en el mismo punto

*Tensores exactos con tres y cuatro campos ([flavor_forces_proton.py](../scripts/flavor_forces_proton.py)); el resto, recuento de cargas y clases.*

| acoplo | valores neutros que pide | en el punto |
|---|---:|---|
| u e con d extra | **0** | hasta **0,6 g** en las cinco ligeras |
| u d d | 4 (NPa² N0a N2e) | todos encendidos por fuerza si hay top |
| Q Q con d extra | 6 | cero con tres y cuatro campos; permitido con nueve |
| Q d L1a | 13 | cero con tres y cuatro campos; permitido con dieciséis |

- *Estimación (heurística):* con τ > 2,4·10³⁴ años, valor habitual que no he vuelto a consultar, el producto de los dos acoplos debe ser menor que (M/3·10¹⁶ GeV)². Son 10⁻¹⁴ a 3·10⁹ GeV y 10⁻¹⁹ a 10⁷ GeV.
- Contar valores neutros no protege: cada uno cuesta un factor de orden 1 (K·v entre 0,5 y 1,5, *heurístico*), no 10⁻².
- El caso A1 + A3 + A3 de c5 sí tenía número bariónico exacto (R9893). Al encender los campos que dan masa a los quarks, se pierde.

## 7. Cuentas honestas

| | cuántas | cuáles |
|---|---:|---|
| Elegidos | 10 | las constantes y ángulos de los quarks |
| | 2 | la dirección de H_u (un complejo) |
| | sin contar | muchas direcciones planas libres (104 reales, con las fases de gauge incluidas) |
| Reproducidos sin pedirlos | **0** | |

| reservado | resultado |
|---|---|
| masa del up | **falla.** En el primer ajuste, sin pedirla, salió 0,097 g. Después la pedí, y cuenta como elegida |
| masas de los leptones | rango 3, bien; **tamaños mal**: 0,167, 0,107 y 0,006 frente a un bottom de 0,003 |
| fuerzas | **fallan** por 7,6 |
| materia extra | sin masa a este orden: 3 parejas e, 1 u, 1 de dobletes, 6 de carga ±1/2 |
| protón | **sin protección** |

## 8. La razón común y el ingrediente que falta

Todas estas cuerdas tienen k_Y de 11/3 a 14/3 y solo un ayudante, los dobletes sin hipercarga. El color solo puede arreglarse con parejas d muy ligeras. Esas parejas gastan hipercarga, comparten términos con los leptones y desintegran el protón. No es mala suerte del ajuste: es el mismo déficit visto tres veces.

**Ingrediente: quarks Q espejo** (Q y su compañero, con la suma en tres familias). Ayudan a la vez al color y a la fuerza débil, gastan poca hipercarga y no median la desintegración como las d. *Numérico a un lazo, supercompañeros a 3 TeV:* tres parejas a 10¹¹ GeV suben el límite de las d de 3·10⁹ a **5·10¹³ GeV**, con 1/α hasta 8 si k_Y = 11/3 y hasta 20 si k_Y = 5/3. Relajan la exigencia sobre el protón en ocho órdenes; no la quitan.

Ninguna de las 563 hipercargas de la lista de asym-planes-2 tiene un Q espejo. No es un cierre de la clase: es lo que hay que pedir a la siguiente búsqueda.

## 9. Límites

- F y D solo hasta cuatro campos. Las masas a seis u ocho campos se han contado, no calculado.
- Fuerzas a un lazo, sin umbrales de la cuerda. Masas y normalización de los campos sin correcciones.
- El confinamiento de SU(2) usa la descripción habitual con tres sabores.
- c28 no se ajustó: a este orden el down no tiene masa y sus d deben pesar menos de 2,7·10⁵ GeV.
- El caso favorable a 1/α ≈ 1 no es fiable.

## 10. Correcciones

- **R9551 y R9895, en M25:** las fuerzas no se juntan. Aquellos programas daban masas libres a las cargas ±1/2.
- **Lo mismo para a58 y b55 con k_Y = 11/3**, mientras el SU(4) que confina quede entero.
- **R9551 y R9895, en las demás:** «pueden juntarse» supone las otras parejas casi en M_s. La tabla del peso medio dice cuánto.

## 11. IDs propuestos

| ID | estado | título |
|---|---|---|
| R9930 | symbolic | *A5^4 D4 a 17: exactly nine of the 36 relative signs are physical; the twelve of the neutral superpotential are removable* |
| R9931 | numerical | *Independent check of R2437 and R2438 from the neutral values, and continuation of the quark fit to five other sign classes* |
| R9932 | numerical | *A5^4 D4 c 45 and A7^2 D5^2 a 58, b 55 (k_Y = 11/3, SU(4) unbroken): half charges tied to the confinement scale make the one-loop forces miss by 10.6 in 1/alpha* |
| R9933 | numerical | *Ranks of the quark and lepton couplings with at most two neutral values in the seven strings whose forces could meet* |
| R9934 | numerical | *A7^2 D5^2 c 5 (k_Y = 14/3): one vacuum with F = D = 0 (four fields) that carries six quark couplings, three angles and the phase; ten numbers chosen* |
| R9935 | numerical | *The same vacuum misses the one-loop meeting of the forces by 7.6 in 1/alpha; with the top on at most five of the six extra d pairs become light* |
| R9936 | numerical | *Least mean mass of the remaining extra pairs for the forces to meet: 0.26 to 0.95 of the string scale* |
| R9937 | numerical | *In c 5 the light d pairs couple to u e with 0.6 g and no symmetry forbids u d d or Q Q ~d once the quarks are massive* |
| R9938 | heuristic | *Three mirror pairs of Q near 10^11 GeV raise the bound on the d pairs to 5 10^13 GeV and allow weaker coupling* |

R9939 a R9949 libres.

## 12. Mapa

- M25: *abierto* → **descartado** (las fuerzas, por sus cargas ±1/2).
- a58 y b55 con k_Y = 11/3: **descartado** con SU(4) entero; el SU(4) roto, *en reserva*.
- c5 (A1): **banco de pruebas de los quarks**; fuerzas y protón, fallan en el punto ajustado.
- c28, a66, b38: *en reserva*.
- a17: ajuste de Astra **comprobado**; los signos no lo amenazan.

## 13. Siguiente paso exacto

Buscar, con la misma máquina de planos y giros de órdenes 2 y 3, cuerdas con tres familias netas de Q y al menos una pareja Q espejo. Antes de cualquier ajuste, exigir tres cosas: k_Y ≤ 11/3, pocas parejas de leptones extra y las d sin acoplo u e. Con una candidata, repetir el recuento de la sección 3 y después el ajuste de la 4.

## 14. Qué se ejecutó

`python -m pytest -c /dev/null --rootdir . flavor_forces_test.py` (6 pruebas, pasan) y `ruff check agents/opus-5.5-high`. Datos: `flavor_forces_*.json`. Guiones: `flavor_forces_*.py`.
