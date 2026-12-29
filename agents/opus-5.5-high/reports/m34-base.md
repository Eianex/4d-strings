**Decisión del 4D que esta nota cambia:** M34 **no** pasa a ser la base; queda en reserva. Fallan las fuerzas en cuanto las parejas extra pesan lo que manda la cuerda. Pero su punto débil no era el protón: M34 lleva escondida una simetría B + L que lo protege, y esa propiedad conviene pedírsela a la próxima cuerda.

# M34-BASE: ¿sirve M34 como base?

> **Nota (integración 56, 29 de diciembre de 2026).** La relación entre protón y neutrinos sale de las cargas y vale en general, no solo aquí (R10440 a R10444, [b-plus-l.md](b-plus-l.md)); los tamaños siguen siendo estimados. La vía u d d L H_u es obligada (R10442).

> **Nota (integración 55, 29 de diciembre de 2026).** Registrado como R10420 a R10429. Repetidos `m34_engine.py`, `m34_quartic.py`, `m34_bl.py`, `m34_colour.py`, `m34_forces.py` y `m34_light.py`: mismos números, y los tres ficheros de datos iguales byte a byte. **Dos precisiones.** El enlace entre protón y neutrinos se ha encontrado en M34; no es una ley, y cuánto se extiende es lo que mira `b-plus-l`. **Corregido al integrar (R10430): no es «todo operador que destruye el protón».** B + L frena los que cambian B y L a la vez y en el mismo sentido, como u u d e y Q Q Q L. No ve los que los cambian en sentidos opuestos: u d d L H_u tiene B + L = 0 y las reglas lo permiten desde tres valores con B + L exacta (`m34_bminusl.py`). Lleva un Higgs de más, así que es muchísimo más débil (unas 10⁻¹⁶ veces, *heuristic*). «No hay solución con los seis apagados» lo dice un programa entero en coma flotante: es *numerical*, sin certificado. Lo que el apartado 9 corrige de M32 no toca a M30, que no tiene U(1) anómalo (traza 8·10⁻¹³, comprobado al integrar).

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R10420 a R10439. Rama `opus-5.5-high/m34-base`. Una sola persona autora, sin revisar. M34 = giro supersimétrico 1/6 sobre N(A5⁴D4) − A2, V = (34, 3, 419, 254, 12), k_Y = 31/15.

**Palabras.** «Valor» = campo neutro encendido; v198 es el del campo 198 (numeración propia, `m34_engine.py`). X = 4π²α′|v|², tamaño de un valor en unidades de la cuerda. «Orden n» = el término pide n valores. «Pareja extra» = materia de más, fuera de las tres familias. B y L = número bariónico y leptónico. m_S = masa común de las supercompañeras. x = 1/α en la escala de la cuerda.

## 1. Resultado

**Primero, lo que falla.**

1. **Las fuerzas (paso 4).** El m_S ≤ 7·10¹⁰ GeV de `sixth-lattices` suponía libres las masas de todas las parejas. No lo son:
   - D = 0 y F = 0 obligan a encender al menos un valor que da masa de escala de cuerda a una pareja con color.
   - Otras nueve parejas solo pesan cuando se rompe B + L, y esa rotura no puede ser grande.
   - Con eso el máximo baja a **1,3·10⁹ GeV** si B + L se rompe a 10¹² GeV, y eso dejando libre todo lo demás. Con las masas que dan los órdenes el fallo es de **9 a 23 unidades en 1/α** para m_S ≥ 10⁹ GeV. Se tolera 0,5.
2. **El Higgs ligero arrastra una pareja d.** μ y la masa de la pareja d (192, 94) son el mismo término salvo un factor, el valor 115. No hay Higgs ligero sin esa pareja ligera.
3. **μ sigue siendo grande:** orden 7 u 8, unos 10¹¹ a 4·10¹³ GeV.
4. **Un solo punto no lo tiene todo.** Con F controlada hasta cuatro campos no caben a la vez el Higgs ligero y masa de pocos valores para todas las parejas.

**Lo que sale bien, y es nuevo.**

5. **El protón está protegido por una simetría.** De los 46 valores neutros posibles, 44 respetan B + L. Solo la rompen dos, el 85 (carga −2) y el 198 (carga +2). Con los dos apagados, B + L es exacta y **todos** los operadores que destruyen el protón están prohibidos a todo orden. Los términos u u d e y Q Q Q L necesitan justo uno de esos dos valores.
6. **La misma rotura da masa a los neutrinos.** v198 es la masa de Majorana de los neutrinos derechos, con un término de tres campos: M_R = g·v198.
7. Hay conjuntos de 18 valores con D = 0, sin fuerzas de más salvo B + L, con top a tres campos y una jerarquía natural de masas.

He parado tras el paso 4. **F = 0 no está resuelto** y no hay vacío. No he sorteado ningún coeficiente.

| Enunciado | Tipo | Estado |
|---|---|---|
| Cuerda, hipercarga, paridad de materia, SU(5) × SU(2)² oculto entero | IMPUESTO | – |
| Conjuntos encendidos (A y X) y Higgs ligero 49 – 165 | IMPUESTO (elegidos) | – |
| Espectro 328 de 328 campos; términos de tres campos 254 de 254 | DEDUCIDO | *numerical*, dos programas |
| B + L exacta sin v85 y v198, sin anomalías | DEDUCIDO | *numerical*, por cargas, a todo orden |
| 3 dobletes (1,2)₀ y 6 parejas de carga ±1/2 sin masa mientras B + L sea exacta | DEDUCIDO | *numerical* |
| μ(49, 165) contiene 115 × masa de (192, 94), término a término | DEDUCIDO | *numerical*, hasta 8 valores |
| Un valor con color de X ≥ 0,25 como mínimo | DEDUCIDO, si ningún término F de tres campos queda solo | *numerical* |
| Las fuerzas no se juntan con las masas de los órdenes | DEDUCIDO | *numerical* con tamaños *heuristic* |
| Ventana de v198 por protón y neutrinos | DEDUCIDO con supuestos | *heuristic* |
| **Contraejemplo** a «M34 cae por uude»: con v198 pequeño no cae | | *numerical* (cargas) |

## 2. La tabla de M34

Dos conjuntos. **A** tiene el mayor orden de μ que he encontrado; **X**, la mejor tercera familia.

- A = 23, 87, 102, 105, 114, 115, 133, 160, 180, 242, 253, 260, 269, 271, 278, 314, 323, 324.
- X = 23, 42, 56, 87, 105, 114, 115, 133, 160, 180, 183, 204, 242, 253, 260, 271, 278, 323.

| | A | X |
|---|---|---|
| D = 0; U(1) de más | sí; solo B + L | sí; solo B + L |
| Orden de μ; de las otras dos parejas de Higgs | 8; 4 y 5 | 7; 4 y 4 |
| Orden de y_top | 0 | 0 |
| Masas up (3.ª, 2.ª, 1.ª) | 0, 3, 9 | 0, 3, 3 |
| Masas down | 1, 11, 11 | 1, 5, 11 |
| Leptones cargados | 3, 3, 13 | 3, 3, 11 |
| ¿Top y bottom en el mismo Q? | **no** (V_tb casi cero) | sí |
| Parejas d impares (4) | 1, 1, 2, 4 | 1, 2, 4, 5 |
| Parejas d pares: (67, 119) y (192, 94) | 1 y **7** | 1 y **6** |
| Parejas con color de hipercarga 1/6 (2) | 1, 1 | 6, 6 |
| Parejas e (2) | 7, 10 | 1, 1 |
| Ecuaciones F que empiezan con 2, 3, 4 valores | 0, 1, 2 | 1, 3, 0 |
| u u d e entre quarks ligeros | v198 × orden 2 | v198 × orden 4 |
| Q Q Q L | v85 × más de 6 | v85 × orden 6 |
| Intercambio de (192, 94) | permitido, siempre con un v85 o v198 | igual |
| Neutrinos con masa de Majorana permitida | 3 | 3 |
| Masas de Dirac de los neutrinos | 2, 6, 11 | 2, 3, 11 |
| Fallo de las fuerzas en 1/α, m_S = 10⁹ GeV | 13 a 23 | 9 a 15 |
| Lo mismo con m_S = 3 TeV | 10 a 24 | 6 a 13 |

Las parejas de hipercarga 1/6 quedan contadas: son dos, y su única masa a tres campos la da el valor 314.

**Tres comentarios de sabor.**

- Q, u, L y e impares son exactamente las tres familias, sin parejas espejo. Solo d_R se mezcla con materia extra.
- Bottom y tau salen de términos más altos que el top. Es la jerarquía correcta sin ajustar nada, al revés que en M30 y M32, donde el bottom salía con acoplo g.
- El cociente bottom/tau no sale solo. El bottom pide un valor y el tau tres, así que el bottom tiende a salir demasiado pesado. No está calculado.

## 3. Paso 0: segunda cuenta y acoplos

Motor propio de `m30-couplings` llevado a esta red. De `sixth-lattices` leo solo la definición: coordenadas, pegado, V, hipercarga y paridad. Coinciden 328 de 328 campos y 254 de 254 términos.

- **Cada acoplo de tres campos vale g**, salvo el signo: todas las partículas son ondas puras, como en M30. Los signos cumplen 624 identidades gauge sin fallo. El top es Q0 (u30 H49 + u47 H32); por tanto y_top = g por el peso del 49 en el Higgs ligero.
- **Cuatro campos:** la regla de selección y el coeficiente exacto dan la misma lista: 23 de 23 entre campos neutros, 2 de 2 en μ y 15 de 15 en las parejas d. Solo hay tres tamaños: 9,93, 12,51 y 14,05. Otros diez productos tienen intercambio de una partícula sin masa y no los calculo.
- De cinco campos en adelante la regla es necesaria; no hay coeficiente.

## 4. B + L, protón y neutrinos: una sola rotura

**Qué pasa.** Las cargas del 85 y del 198 son −2 y +2 en B + L. Todos los demás valores pares tienen cero. Un operador que destruye el protón cambia B y L en una unidad cada uno, así que tiene que llevar uno de los dos.

**No se puede dejar exacta.** Sería una fuerza sin masa de más. D = 0 pide |v85| = |v198| = v. El valor de v es libre: es una dirección plana de D.

**El precio.** B + L no tiene anomalía en M34. Pero las tres familias sí la tienen, y la compensa la materia extra. La que la compensa no puede pesar mientras B + L sea exacta: tres parejas (1,2)₀ y seis parejas de carga eléctrica ±1/2. Su masa es como mucho del orden de g·v. La cuenta cuadra: los dobletes de las familias suman 3·(3·⅓ + 1) = 6, y los seis dobletes extra de carga −1 suman −6.

**Ventana de v** *(heuristic, con valores de tamaño efectivo 0,25)*:

- *Protón.* Manda el intercambio de la pareja (192, 94), que es ligera por culpa de μ. Con m_S = 10⁹ GeV pide v ≲ 4·10¹³ GeV en A y 1,6·10¹⁴ en X.
- *Neutrinos.* Con acoplo de Dirac de orden 2 (≈ 0,06), una masa de 0,05 eV pide g·v ≈ 2·10¹² GeV. Cabe en la ventana.

**La relación.** El protón decae con amplitud ∝ v y los neutrinos pesan ∝ 1/v. En el producto v desaparece:

> (amplitud del protón) × (masa del neutrino) = κ·y_ν²·v_H² / (g·M_s²).

Es una relación de estructura entre protón y neutrinos. **No es un número todavía:** κ e y_ν tienen coeficientes de cinco campos o más sin calcular.

## 5. Por qué el Higgs ligero trae una pareja d ligera

Las cargas de H_u + H_d + 115 son iguales a las de la pareja (192, 94). Mirado término a término hasta ocho valores, los 518 términos de μ(49, 165) que llevan el 115 son 115 por los 518 términos de esa masa. Los otros 538 no lo llevan.

El 115 hace falta: sin él, o pesan las dos parejas de Higgs del top o ninguna. Así que hacer ligero el Higgs hace ligera esta pareja con color. Y una pareja ligera acelera el protón, lo que obliga a bajar v, y con v bajan las nueve parejas del apartado 4. **Higgs, protón y fuerzas quedan atados en cadena.** Una cancelación entre términos escaparía, pero sería un ajuste.

## 6. Las fuerzas, con las masas de verdad

**Lo que piden.** Para m_S = 10⁹ GeV, las ocho parejas con color deben pesar de media 5·10⁹ a 2·10¹¹ GeV. Las 24 parejas de carga ±1/2 que respetan B + L, en cambio, más de 4·10¹⁵ GeV.

**Lo que da la cuerda es lo contrario.** Seis valores dan masa a tres campos a parejas con color: 130, 133, 134, 314, 323 y 324. Si se apagan los seis, D = 0 tiene solución, pero F = 0 no. El mayor de los seis tiene X ≥ 0,25, es decir, una masa de casi 10¹⁷ GeV. Contando términos de hasta cuatro valores, son al menos dos las parejas pesadas.

Mayor m_S con las fuerzas juntas, dejando libre todo lo demás:

| B + L rota a (GeV) | 0 parejas con color pesadas | 1 (obligada) | 2 (con X = 0,03) |
|---|---|---|---|
| 10¹⁰ | 2,7·10⁹ | 5·10⁸ | 1·10⁸ |
| 10¹² | 6·10⁹ | **1,3·10⁹** | 3·10⁸ |
| 10¹⁴ | 1,6·10¹⁰ | 4·10⁹ | 6·10⁸ |
| 10¹⁶ | 3·10¹⁰ | 9·10⁹ | 2·10⁹ |

Con todo libre salía 7·10¹⁰. Los conjuntos A y X no llegan a esa cota: sus fallos están en la tabla del apartado 2, con tamaños de 0,1 a 0,3 por valor y hasta un factor 10 en cada masa. **Es lo mismo que mató a M30 y M14.**

**Qué lo quitaría:**

- una cuerda en la que las parejas con color sean las de orden alto, y las de carga ±1/2 las de orden bajo;
- que la anomalía de B + L la compense materia con color, que ayudaría a las fuerzas en vez de estorbar;
- menos parejas de carga ±1/2 (aquí hay 30);
- umbrales de la cuerda de más de 9 unidades en 1/α. No los he calculado y no los espero.

m_S de pocos TeV relaja la cota, pero el protón pediría entonces un v unas 10⁵ a 10⁶ veces menor. No lo he seguido.

## 7. Parte oculta (paso 5, *heuristic*)

- **Con dos grupos no se fija el acoplo.** Quedan SU(5) y dos SU(2). Harían falta T ≥ 3·(5 − 2) = 9 en el SU(5), y tiene 3: tres parejas 5 + 5̄. Pesan a orden 1, 5 y 5 en A, y 1, 1 y 6 en X.
- **Con SU(5) y una constante en W, sí cabe por tamaño.** `dilaton-target` da un gravitino de unos 10¹² GeV en x = 13,3. Escalado con e^(−2πx/5) a x = 13,5 a 16, lo que piden aquí las fuerzas en la cota optimista, da de 9·10¹¹ a 4·10¹⁰ GeV. La constante no está calculada, y las fuerzas no se juntan.

## 8. Cuentas

- **Elegidos:** la cuerda, la hipercarga, la paridad, los conjuntos A y X, y v.
- **Reproducidos:** ninguna medida. Tres familias y un solo quark pesado vienen de haber elegido la cuerda.
- **Reservados** (nunca usados para elegir): fuerzas, **fallan**; y_bottom/y_tau, m_c/m_t, mezcla, uude y rango de neutrinos con coeficientes congelados, **sin comprobar**, porque no hay punto. No hubo sorteo.

## 9. Correcciones

- **`sixth-lattices`, R10286 y fila «mayor m_S» de M34.** 7·10¹⁰ GeV vale solo con masas libres. Con D = 0, F = 0 y B + L rota a 10¹² GeV es 1,3·10⁹ como mucho.
- **«Sin U(1) de más» en M34:** cierto solo si v85 y v198 están encendidos. Ese es el precio exacto.
- **«uude con un solo valor» en M34:** cierto, pero ese valor es siempre el 198, y puede ser pequeño.
- **`m32-vacuum` (R10364, R10365).** M32 también tiene un U(1) anómalo, y su D = 0 pide ΣX p = −A/12. Sus puntos se sacaron con ΣX p = 0 (`points` de `m30_light.py`), así que **no** cumplen D = 0. Los tres conjuntos sí admiten la condición buena; las masas y el bottom/tau de esos puntos hay que repetirlos. El veredicto de M32 no cambia: se apoya en las fuerzas y en B−L.
- **Mía:** al principio pedí masa a la pareja (192, 94) y Higgs ligero a la vez, y no salía nada. Era el enlace del apartado 5.

## 10. Límites

- «F = 0» quiere decir aquí que ningún término queda solo: cada uno tiene otro del mismo grado o menor con el que cancelarse. Que la cancelación exista no está comprobado. Un término de tres campos podría cancelarse con uno de cuatro si los valores son grandes; eso no lo cubro.
- A y X salen de un programa entero, no de una lista completa. X se limita a 4 en la búsqueda y a 6 en las cotas.
- D = 0 se comprueba en el toro; las demás condiciones, evitando dos componentes unidas por una raíz.
- Más allá de cuatro campos, los órdenes son condición necesaria. Los órdenes de las parejas de carga ±1/2 y (1,2)₀ llegan hasta 8; a las que quedan fuera les doy 10.
- Fuerzas a un lazo, sin umbrales, con una sola m_S.
- No he mirado otras paridades de las 16 ni el Higgs ligero en 291 o 326.

## 11. Órdenes

Desde `agents/opus-5.5-high/scripts` con `PYTHONPATH=../../../src:.`; en total, unos seis minutos. El primer programa que lo necesita guarda una copia en `/tmp/m34-base`.

```
python m34_engine.py      # espectro, signos, comparación
python m34_quartic.py     # cuatro campos: exacto contra regla
python m34_orders.py      # órdenes con todo encendido
python m34_bl.py          # B + L y anomalías
python m34_sets.py        # conjuntos A y X, enlace mu - pareja d
python m34_light.py       # protón, neutrinos, masas de A y X
python m34_exotics.py 23,87,...     # masas de las parejas exóticas
python m34_colour.py      # valores con color obligados, mayor m_S
python m34_forces.py      # fuerzas con las masas de los órdenes
```

`ruff check agents/opus-5.5-high` pasa. No he ejecutado pytest ni Lean. Datos: `data/m34_bl.json`, `m34_colour.json`, `m34_forces.json`.

## 12. Títulos propuestos

- **R10420** (numerical): An independent engine reproduces the 328 massless fields and the 254 cubic terms of M34; its exact four-field coefficients agree with the fine selection rule in the neutral, mu and d-pair terms.
- **R10421** (numerical): In M34 all even neutral values but two (charges -2 and +2) preserve an anomaly-free gauged B + L, so every baryon-number-violating term carries at least one of the two at every order.
- **R10422** (numerical): While B + L is unbroken three (1,2)_0 pairs and six pairs of electric charge 1/2 of M34 are massless; they cancel the B + L anomalies of the three families.
- **R10423** (numerical): In M34 the value that breaks B + L gives the right-handed neutrinos a cubic Majorana mass g v and is the only single value in front of uude.
- **R10424** (numerical): In M34 the mu monomials of the pair (49, 165) that contain value 115 are, through eight values, exactly 115 times the monomials of the mass of the d pair (192, 94).
- **R10425** (numerical): M34 has sets of 18 values with D = 0, no extra U(1) but B + L and no F term alone through four fields, with one Higgs pair at order 7 or 8 and the others at 4 or 5; no such set gives all extra pairs a mass of up to four values.
- **R10426** (numerical): In M34 D = 0 and cubic F = 0 force a coloured extra pair to a cubic mass with X at least 0.25.
- **R10427** (numerical): With that pair heavy and B + L broken at 1e12 GeV the forces of M34 meet only for m_S up to 1.3e9 GeV, every other mass free (one loop, no thresholds).
- **R10428** (heuristic): With pair masses from their orders the forces of M34 miss by 9 to 23 units of 1/alpha for m_S of 1e9 GeV or more in the two sets of the report.
- **R10429** (heuristic): In M34 the proton amplitude times the seesaw neutrino mass does not depend on the scale of B + L breaking.

R10430 a R10439 quedan libres.

## 13. Mapa

- **M34: en reserva.** Fuerzas: las masas que da la cuerda no dejan que se junten.
- **B + L gauge rota por un solo par de valores: abierto.** Protege el protón y da masa a los neutrinos a la vez.

## 14. Siguiente paso

1. Pasar a M33 la prueba de `m34_colour.py`: ¿D = F = 0 obliga a que pese alguna pareja con color? Es la que decide, y tarda minutos.
2. En las listas de `sixth-lattices`, buscar cuerdas con un U(1) de tipo B + L que solo rompan un par de valores. Quedarse con las que compensan la anomalía con materia de color.
3. Repetir los puntos de M32 con ΣX p = −A/12 solo si alguien vuelve a usarlos.
