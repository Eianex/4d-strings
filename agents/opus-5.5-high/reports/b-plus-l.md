**Decisión del 4D que esta nota cambia:** ninguna cuerda guardada pasa a resolverse por tener protón protegido y fuerzas que se junten: **no hay ninguna con las dos cosas**. La próxima construcción debe pedir que la materia que compensa B + L lleve color, y aquí se dice exactamente cuál.

# B-PLUS-L: una simetría para el protón y los neutrinos

> **Nota (integración 56, 29 de diciembre de 2026).** Registrado como R10440 a R10448. **Precisiones.** (1) La anomalía pide materia de más con carga **débil** y quiral bajo X; que lleve **color** no lo pide la anomalía, sino las fuerzas (R10440, R10448). (2) De las 696 cuerdas de entrada, 111 paran antes de probar una paridad: 67 sin D = 0 con los grupos que confinan enteros y 44 con cargas que no se pueden confinar. Se examinaron 585. La tabla guardada cuenta 477; las otras 219 no dieron nada en una pasada anterior. (3) Las listas de entrada no están en el repositorio. Repetida la parte algebraica (`b_plus_l_rule.py`) y, a mano, la cuenta de k_Y = 1: con la pareja de Higgs ligera, débil e hipercarga dan lo mismo; las familias solas darían 5/3.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R10440 a R10459. Rama `opus-5.5-high/b-plus-l`. Una sola persona autora, sin revisar.

**Palabras.** B y L = número bariónico y leptónico. X = carga de una fuerza U(1) de más, que respeta el Modelo Estándar. «Valor» = campo neutro encendido; v = tamaño del que rompe X. QQQL y uude = los dos términos que suelen destruir el protón. «Pareja extra» = materia de más, fuera de las tres familias. «Quiral bajo X» = que no puede pesar mientras X sea exacta. m_S = masa común de las supercompañeras. d̃ = compañera de una pareja d extra. M34 = V (34,3,419,254,12) sobre N(A5⁴D4) − A2, k_Y = 31/15.

## 1. Resultado

**Primero, lo que falla.**

1. **Ninguna de las 696 cuerdas miradas tiene las dos cosas.** M34 es la única con el protón protegido, v libre y todas las parejas extra con masa posible. Y ya cayó por las fuerzas (`m34-base`).
2. **Prohibir QQQL no basta.** En casi todas las cuerdas con un buen X, una pareja d extra lleva QQQL por la puerta de atrás: X da carga a su masa, la masa es proporcional a v, y el intercambio va como 1/v. Cuanto menor es v, peor. De 56 cuerdas con candidato, en 47 esa puerta queda abierta.
3. **Las seis que evitan los dos problemas dejan parejas de carga fraccionaria sin masa,** con todas las paridades miradas. Con ellas ligeras las fuerzas no se juntan.

**Lo que sale bien.**

4. **La relación es general.** Si un mismo valor da masa a los neutrinos derechos y acompaña al término del protón, entonces (vida del protón) ÷ (masa del neutrino)² no depende de v. Es estructura, **todavía no un número**: quedan coeficientes sin calcular.
5. **Hay ventana.** En M34, 0,05 eV pide v ≈ 2·10¹² GeV, y el protón, con m_S = 10⁹ GeV, permite hasta 5·10¹³.
6. **El precio está fijado por la anomalía.** Proteger QQQL obliga a tener materia extra quiral bajo X. Puede llevar color, y entonces ayuda a las fuerzas: el m_S máximo sube entre 20 y 300 veces para v = 10¹² GeV.

| Enunciado | Tipo | Estado |
|---|---|---|
| Tres familias, Yukawas neutros bajo X, una pareja de Higgs, N = 1 | IMPUESTO | – |
| Paridad de materia, top a tres campos, fuerzas que se junten con masas libres a m_S ≥ 10⁹ GeV | IMPUESTO (filtro de entrada) | – |
| Proteger QQQL ⇒ anomalía débil 3·X(QQQL)/2 ⇒ parejas extra quirales | DEDUCIDO | *symbolic* |
| uude y masa de Majorana con el mismo valor ⇒ u d d L H_u es neutro | DEDUCIDO | *symbolic* |
| τ·(0,05 eV/m_ν)² no depende de v | DEDUCIDO, si m_ν sale del balancín y el protón de un solo v | *symbolic*; los números, *heuristic* |
| Intercambio de una pareja d: seguro si su masa tiene carga +X(QQQL) | DEDUCIDO | *symbolic* |
| Solo M34 cumple protección + v libre + masas | DEDUCIDO en la lista mirada | *numerical*, por cargas |
| **Contraejemplo** a «si QQQL y uude están prohibidos, el protón dura»: M37, prohibidos a todo orden, con el intercambio abierto | | *numerical* |

## 2. La relación (paso 1)

**Las cuentas.** Con los Yukawas neutros solo quedan tres números: p = X(QQQL), h = X(H_u H_d), y x = X(L H_u). De ahí sale todo:

- X(uude) = −p − 2h.
- X(udd) = −p + x − 2h, y X(QLd) = X(LLe) = x − h.
- X(u d d L H_u) = −p + 2x − 2h.
- La masa de Majorana necesita un valor de carga 2x.

**En M34:** a = 1 y b = 1. M_R = g·v, y el coeficiente del protón es ∝ v/M_s². Así

- m_ν ∝ 1/v;
- vida del protón ∝ 1/v²;
- **vida ÷ m_ν² = constante.** Sube con M_s⁴ m_S² y baja con y_ν⁴ y con el cuadrado del coeficiente.

**La ventana** *(heuristic: valores de tamaño 0,25, g = 0,8, Dirac de orden 2, uno por lazo)*. Con v = 1,9·10¹² GeV el neutrino pesa 0,05 eV, y el protón vive:

| Vía | m_S = 10⁵ GeV | m_S = 10⁹ GeV | v máximo a 10⁹ |
|---|---|---|---|
| Directa, conjunto A de `m34-base` | 7·10³⁴ años | 7·10⁴² | 3·10¹⁶ GeV |
| Directa, conjunto X | 2·10³⁷ | 2·10⁴⁵ | más de 10¹⁷ |
| Intercambio de la pareja (192, 94), A | 1·10²⁹ | **1·10³⁷** | 5·10¹³ |
| Lo mismo, X | 2·10³⁰ | 2·10³⁸ | 2·10¹⁴ |

El límite usado es 2,4·10³⁴ años. Con m_S = 10⁵ GeV manda el intercambio y **no** hay ventana. Con m_S ≥ 10⁹ GeV, sí.

**Qué cargas dan el enlace.** Hay dos clases, según con qué término va el valor de Majorana:

1. **Con uude** (2x = p + 2h, como B + L). Entonces u d d L H_u es neutro **siempre**. Es la vía que encontró la integración 55 en M34 (R10430): no es un accidente, es parte de la relación. Va sin v, pero lleva un Higgs de más, unas 10⁻¹⁶ veces menos amplitud. Pone un techo a la vida del protón, muy por encima de lo medible.
2. **Con QQQL** (2x = −p, como 3B − L cuando h = 0). Esa vía queda también prohibida, con carga −2p. La relación es la misma.

**La anomalía.** Es lo que hace caro proteger el protón. Para N familias:

- débil: N·p/2; color: −N·h/2; hipercarga: −N·p/2 − 4N·h/3;
- las de X³ y gravedad se anulan solas si hay N neutrinos derechos (comprobado con h_u = h_d = 0).

Si p ≠ 0 falta algo que lleve carga débil. Tres salidas:

- **μ neutro (h = 0).** Las parejas extra deben sumar −3 en débil, 0 en color y +3 en hipercarga (unidades p/2). M34 lo hace con tres (1,2)₀ y seis parejas de carga ±1/2.
- **μ con carga h = −p.** Bastan tres parejas d y dos de Higgs de carga −p: es la materia de E6. Las dan completas las familias 27, y no separan las fuerzas. Pero esas parejas d son las del punto 2 del apartado 1: abren el intercambio si QQd̃ es neutro.
- **Sin parejas quirales, con Green–Schwarz.** Pide k_Y = 1. Con k_Y = 5/3 o mayor **no vale**: siempre hacen falta parejas quirales.

**Parejas d.** X(QQd̃) + X(QLd) = p + (carga de su masa). Si la masa tiene carga +p, el intercambio lleva al menos un v. Si tiene carga −p y QQd̃ es neutro, va como 1/v.

**Lo que se conoce.** Compensar la anomalía de B y L con materia pesada es una idea publicada: Fileviez Pérez y Wise (arXiv:1002.1754) lo hacen con una generación nueva, y arXiv:1106.0343 con una familia vectorial, balancín y protón estable. Chao, Guo y Zhang (arXiv:1604.01771) estudian B + L gauge. La hexalidad del protón (hep-ph/0512163) y su origen en un U(1) de sabor anómalo (0708.0989) atacan el mismo problema por otra vía. He abierto las cinco. No digo que la relación sea nueva.

## 3. La búsqueda (paso 2)

**Lista.** 581 cuerdas de `sixth-lattices` y 115 hijas de `sixth-shifts`, ya filtradas: top a tres campos y fuerzas que se juntan a m_S ≥ 10⁹ GeV con masas libres. En cada una, hasta 400 paridades de materia y los X rotos por dos o tres clases de valores.

| Condición | Cuerdas |
|---|---|
| Con un X que carga QQQL y uude, Yukawas neutros | 56 |
| … y D = 0 **no** obliga a encender los valores que rompen X | 20 |
| … o todas las parejas extra pueden pesar | 6 |
| … o intercambio de parejas d también protegido | 9 |
| … o materia quiral con color | 45 |
| v libre e intercambio protegido | 7 |
| Lo mismo y con materia quiral de color | **0** |
| Lo mismo (v libre e intercambio) y todas las parejas con masa | **1: M34** |

La segunda fila es la comprobación que pidió `m33-base`. **M33 confirma ese informe por otra vía:** tiene un X tipo B + L, pero D = 0 lo rompe a tamaño de cuerda.

**Las otras con nombre.** M35, M36 y M38: ningún X que cargue los dos términos y lo rompan dos o tres clases de valores. M37 = V (17,0,33,25,24,3) sobre N(D4⁶) − A2: QQQL y uude prohibidos a todo orden, pero el intercambio va como 1/v y D = 0 deja solo un término F de tres campos. En M30 y en M32 no he pasado la búsqueda con su paridad guardada: M32 no llega a 10⁹ GeV y entre las hijas solo hay dos con candidato, con v no libre o parejas sin masa.

## 4. Color, fuerzas, top (paso 3)

Dos pruebas mías (color, fuerzas) y las dos de `m33-base`: el top sobrevive a D = 0 y F cúbico, y las parejas ±1/2 caben. Las redes son N(D4⁶) − A2 salvo la de M34.

| | M34 | V (18,12,72,15,52,3) | V (18,15,22,32,110,3) | V (18,1,2,23,42,2) |
|---|---|---|---|---|
| k_Y | 31/15 | 5/3 | 5/3 | 5/3 |
| QQQL y uude directos | llevan v | QQQL sí; uude no en algunas copias | llevan v | llevan v |
| Potencia de v en el intercambio | **+1** | **−1** | +1 | +1 |
| Quirales bajo X | 3 (1,2)₀ + 6 (±1/2) | 3 d + 2 Higgs | 3 (1,2)₀ + 6 (±1/2) | parejas (±1/2) y (1,2)₀ |
| Parejas con color obligadas a pesar | 1 | 0 | 0 | 2 |
| Parejas sin masa nunca | 0 | 0 | 8 (±1/2) y 5 (1,2)₀ | 24 y 4 |
| log₁₀ m_S máximo, v = 10¹² GeV | 9,0 | 9,4 | no se juntan | no se juntan |
| Masa media de las ±1/2 a 10⁹ GeV: piden / como mucho | 5·10¹⁵ / 5·10¹⁵ | 3·10¹⁶ / 4·10¹⁶ | 1·10¹⁷ / 2·10¹⁴ | 1·10¹⁶ / 1·10¹² |
| Lo mismo a 10¹⁰ GeV | 6·10¹⁶ / 5·10¹⁵ | 1·10¹⁷ / 4·10¹⁶ | falla | falla |
| Top a tres campos tras D = 0 | sí | sí | sí | sí |
| Quarks pesados up / down a tres campos | 1 / 1 | **2** / 3 | 1 / 0 | 1 / 1 |
| Grupo oculto | SU(5) × SU(2)⁴ | SU(3) × SU(2)⁷ | SU(4) × SU(2)⁷ | SU(4)² × SU(2)² |

El m_S = 10⁹·⁰ de M34 sale con un programa distinto y cuadra con el 1,3·10⁹ de `m34-base`. La fila «como mucho» es una cota generosa: todos los valores encendidos y las parejas sin término de tres campos con masa de dos valores.

Las otras cuatro con protección (V (17,1,18,89,97,0), (18,23,78,3,88,1), (18,2,76,113,106,1) y (30,1,37,23,12,3)) dejan de 18 a 28 parejas fraccionarias sin masa. En la primera y la última, además, D = 0 deja solo un término F y mi prueba del top no lo salva.

## 5. Orden y primer obstáculo (paso 4)

**Ninguna pasa a resolverse.** Si hubiera que volver a una:

1. **M34.** Protón protegido. Obstáculo: las fuerzas.
2. **V (18,12,72,15,52,3).** Fuerzas al borde de 10⁹ GeV, todo pesa. Obstáculo: el protón, por el intercambio de una pareja d. Después, dos quarks up pesados.
3. **V (18,15,22,32,110,3).** Protón protegido y un solo quark pesado. Obstáculo: 13 parejas fraccionarias sin masa.

**Qué debe pedir la próxima construcción.** Hay 113 conjuntos mínimos de hasta diez parejas que compensan la anomalía con μ neutro. Pongo cada uno en lugar del de M34 y dejo lo demás igual, con una pareja de color pesada. Mayor log₁₀ m_S para v = 10¹² GeV:

| Materia quiral bajo X (carga de su masa) | k_Y = 5/3 | 31/15 | 7/3 |
|---|---|---|---|
| **una Q (−p), una u (+p), una d (+p)** | **11,9** | **11,4** | **10,7** |
| una Q (−p), dos d (+p), una e (+p) | 11,9 | 11,4 | 10,7 |
| una Q (−p), dos u (+p), una e (−p) | 10,8 | 9,8 | 9,4 |
| la de M34 | 10,6 | 8,9 | 8,4 |
| solo leptones: tres L (−p), tres e (+p) | 6,8 | no | no |

11,9 es casi el tope de la búsqueda (12). La primera es la más corta y sus parejas d y u llevan el signo seguro. La lista de deseos, en orden:

- k_Y = 5/3 y pocas parejas de carga ±1/2, todas con masa sin romper X;
- B + L (o 3B − L) rota por un solo par de valores ±, con D = 0 que no los obligue;
- materia quiral bajo X: una pareja Q, una u y una d;
- μ neutro, y ninguna pareja d de carga −p con QQd̃ neutro.

## 6. Cuentas

- **Elegidos:** las listas, k_Y, las paridades, el X de cada cuerda y v. En la ventana, además, el tamaño 0,25 de cada valor y los órdenes de los conjuntos A y X.
- **Reproducidos:** ninguna medida. 0,05 eV se usa para fijar v, no se predice.
- **Reservados:** la vida del protón una vez fijado v (compatible con el límite a m_S ≥ 10⁹ GeV, con coeficientes de orden uno). No hay sorteo de coeficientes.

## 7. Correcciones

- **`m34-base`, R10421 y R10429.** Donde dice «todo término que viola B», léase QQQL y uude. Con u d d L H_u la vida no crece sin límite al bajar v. Ya está en R10430; aquí se ve que es obligado.
- **`forces-filter`, M37.** «Protón prohibido» vale para los términos directos. El intercambio de una pareja d está abierto.
- **Mías, durante el trabajo.** Primero tomé por buena la prohibición directa. Después, una versión del intercambio daba M34 como no protegida, por tratar cada pareja por separado y no la matriz entera. Y la prueba de las ±1/2 salió con el signo cambiado en la primera pasada. Las tres están corregidas y los números de arriba son los nuevos.

## 8. Límites

- La búsqueda usa solo cargas bajo X, no la regla de selección completa. Un término «abierto» puede tener coeficiente cero.
- Hasta 400 paridades por cuerda (semilla 0). Completas solo en M33 a M38 y en las seis protegidas. No busco X rotos por cuatro o más clases de valores.
- No he mirado las 43 cuerdas A2³: su formato es otro y no salía barato. Tampoco las que ya fallaban con masas libres.
- «F = 0» es solo que ningún término de tres campos quede solo. No hay ningún vacío resuelto.
- Fuerzas a un lazo, sin umbrales de la cuerda y con una sola m_S. Un grupo SU(2) oculto podría confinar algunas ±1/2 sin masa; no lo cuento.
- Que haya una sola pareja Q de carga −p no abre otra vía para el protón: no comprobado.
- Los conjuntos quirales son aritmética de anomalías, no espectros de cuerda.

## 9. Órdenes

Desde `agents/opus-5.5-high/scripts` con `PYTHONPATH=../../../src:.`. Entradas: las listas de cuerdas de `sixth-lattices` y `sixth-shifts` filtradas por `forces-filter`, que **no** están en el repositorio enteras; copiadas de su carpeta temporal.

```
python b_plus_l_rule.py OUT.json                       # identidades, conjuntos, ventana; 4 min
python b_plus_l_search.py OUT.json LISTA.json          # búsqueda por cargas
python b_plus_l_colour.py OUT.json BUSQUEDA.json table # tabla de candidatos
python b_plus_l_colour.py OUT.json BUSQUEDA.json hits  # color y fuerzas
python b_plus_l_checks.py OUT.json BUSQUEDA.json       # top, ±1/2, u d d L Hu; 1 min
```

`ruff check agents/opus-5.5-high` pasa. No he ejecutado pytest ni Lean. Datos: `data/b_plus_l_rule.json`, `b_plus_l_table.json`, `b_plus_l_colour.json`, `b_plus_l_checks.json`.

## 10. Títulos propuestos

- **R10440** (symbolic): With neutral Yukawa couplings a U(1) commuting with the Standard Model has weak anomaly N X(QQQL)/2 and colour anomaly -N X(mu)/2 from N families, so guarding QQQL needs extra pairs chiral under it or a Green-Schwarz part.
- **R10441** (symbolic): With three families, one light Higgs pair and no chiral extra pairs, a universal Green-Schwarz part cancels the mixed anomalies of a U(1) that charges QQQL only for k_Y = 1.
- **R10442** (symbolic): If one value makes both uude and the right-handed neutrino mass term neutral, then u d d L Hu is neutral; if it does so with QQQL instead, u d d L Hu has charge -2 X(QQQL) - 2 X(mu).
- **R10443** (heuristic): When one small value v gives the Majorana mass and one power of v the proton amplitude, the proton lifetime divided by the squared neutrino mass does not depend on v; M34 has a window at m_S = 1e9 GeV and none at 1e5 GeV.
- **R10444** (symbolic): Exchange of an extra d pair satisfies X(QQ~d) + X(QLd) = X(QQQL) + X(mass); pairs with mass charge +X(QQQL) keep the amplitude proportional to the breaking value.
- **R10445** (numerical): Of 696 stored supersymmetric order-6 strings with forces that meet for free masses, 56 have a U(1) guarding direct QQQL and uude broken by two or three kinds of values; M34 is the only one found with that breaking free under D = 0, guarded d exchange and possible masses for all extra pairs.
- **R10446** (numerical): Six more strings guard the proton, exchange included, but keep pairs of fractional charge massless for every matter parity examined.
- **R10447** (numerical): V (18,12,72,15,52,3) on N(D4^6)-A2 has no coloured pair forced to the string scale and forces that can meet up to m_S about 2.5e9 GeV for breaking at 1e12 GeV, but d exchange grows as the inverse of the breaking value.
- **R10448** (numerical): Replacing the chiral pairs of M34 by one Q, one u and one d pair raises the largest m_S allowed by one-loop unification by a factor of about 20 to 300 at v = 1e12 GeV, for k_Y from 5/3 to 7/3.

R10449 a R10459 quedan libres.

## 11. Mapa

- **M34: en reserva.** Única con protón protegido y todo con masa posible; fallan las fuerzas.
- **V (18,12,72,15,52,3): en reserva.** Fuerzas al borde; protón abierto por intercambio.
- **V (18,15,22,32,110,3): en reserva.** Protón protegido; parejas fraccionarias sin masa.
- **M37: aviso.** El protón está abierto por intercambio. Estado, el que decida `colour-24`.
- **B + L gauge con materia quiral de color: abierto.** Es lo que hay que construir.

## 12. Siguiente paso

Buscar cuerdas nuevas con k_Y = 5/3 y una pareja Q extra, y pasarles, en este orden y antes que nada más: `b_plus_l_search.py` (v libre, sin parejas sin masa), el intercambio de parejas d (`b_plus_l_colour.py … table`) y la prueba de las ±1/2. Las tres son por cargas y tardan segundos por cuerda.
