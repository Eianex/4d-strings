**Decisión en 4D que cambia: ninguna escala de supercompañeras arregla M1 en su punto de 37 valores. M1 no gana un segundo fallo por W, como se temía, pero sí uno nuevo: el Higgs y el protón piden escalas distintas.**

**Lo primero que falla:** las tres fuerzas, a cualquier escala. El error va de 2,0 (escala baja) a 6,4 (escala alta), y se admite 0,5.

# core-m1scale: ¿hay una sola escala que sirva para todo en M1?

> **Nota del 30 de diciembre de 2026, integración 85.** La cuenta de tres en tres de R13280 es un tercio de vuelta de un solo plano derecho, más una fase de las fuerzas; no es la operación que construye la cuerda (R13861, R13862).

> **Nota del 30 de diciembre de 2026, integración 83.** R13289 comprobada: el vacío del punto de 37 valores no es exacto (R13308), así que el tamaño de W de R13282 no lo describe. El suelo del protón se confirma con la vara común (R13421).

> **Nota del 30 de diciembre de 2026, integración 81.** Registrado como R13280 a R13289; un autor. Repetido entero al integrar, con la misma salida. **Alcance:** habla del punto de 37 valores de `core-fair1`. En los puntos P1 y P2 de `core-m1both` las fuerzas sí se juntan; el choque entre el Higgs y el protón sigue.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13280 a R13289, solo propuestas. Rama `opus-5.5-high/core-m1scale`. Un autor, sin revisar. Programa: [core_m1scale.py](../scripts/core_m1scale.py). Salidas: [core_m1scale.txt](../data/core_m1scale.txt), [core_m1scale.json](../data/core_m1scale.json). M1 = 551D40AD725A.

## 1. Una página para el propietario

**La pregunta.** m_S es la masa de las supercompañeras. En M1 la habíamos elegido a mano. ¿Hay un valor que contente a la vez al Higgs, al protón, a las tres fuerzas y a la propia cuerda?

**Paso 1. Lo que pide el Higgs.** El Higgs pesa 125 GeV. Su acoplo consigo mismo se anula hacia 2,5·10¹⁰ GeV (de 1·10¹⁰ a 6·10¹⁰ por el error del top). La supersimetría no lo quiere negativo, así que pone un techo:

        todas las compañeras a m_S:          m_S ≤ 5·10¹¹ GeV
        una parte ligera, a 3000 GeV:        m_S ≤ 1,5·10⁸ GeV

*La parte ligera son gauginos e higgsinos: lo que veníamos suponiendo en M1.*

**Paso 2. Lo que pide el protón.** Que no se desintegre demasiado deprisa pone un suelo:

        todas a m_S:                         m_S ≥ 7·10¹³ GeV
        una parte ligera, a 3000 GeV:        m_S ≥ 1,2·10⁹ GeV

*El suelo queda por encima del techo*, también si la parte ligera pesa algo intermedio. El suelo usa los acoplos mayores: es pesimista.

**Paso 3. Lo que da la cuerda.** La escala la marca un número, W. Se había estimado W ≈ 10⁻³, o sea 10¹⁴ a 10¹⁵ GeV. *Esa cuenta no vale en un equilibrio.* La razón se sigue con la cabeza:

        W contiene el campo 60.0 una vez, cuatro, siete… nunca otra cantidad
        W = 60.0 × (algo) + 60.0⁴ × (otra cosa) + …
        en equilibrio la pendiente respecto a 60.0 es cero, y eso obliga a (algo) ≈ 0
        queda solo el término con 60.0⁴, un producto muy largo y muy pequeño

Sale W ≈ 10⁻⁹ y una escala de unos 10⁹ GeV. El margen es enorme, de 10⁶ a 7·10¹¹ GeV. *Cabe el Higgs, pero no es una predicción.*

**Paso 4. Todo junto.**

| m_S (GeV) | parte ligera | Error de las fuerzas (se admite 0,5) | Higgs, como poco (dato 125,1) | ¿Protón? |
|---|---|---|---|---|
| 10⁹ | 3000 GeV | 2,0 a 2,3 | 128,2 ± 0,7 | no |
| 5·10⁹ | 3000 GeV | 2,0 a 2,3 | 129,9 ± 0,7 | sí |
| 2·10¹⁰ | ninguna | 4,5 a 4,8 | 124,3 ± 0,8, cabe | no |
| 5·10¹¹ | ninguna | 5,0 a 5,3 | 125,9 ± 0,8, cabe | no |
| 8·10¹⁴ | ninguna | 6,2 a 6,4 | 127,8 ± 0,9 | casi siempre |

**Veredicto: no hay una escala para todo.** Fallan primero las fuerzas. Después chocan Higgs y protón. Que m_S sea alta no es un defecto; lo es que cada dato pida la suya. **Qué añade a 26 → 10 → 4:** nada.

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, el punto de 37 valores, supersimetría N = 1, un Higgs ajustado a mano | **IMPUESTO** | – |
| m_S = masa del gravitino; algo que rompa la supersimetría y deje energía casi cero | **IMPUESTO** | M1 no lo tiene: con D = F = 0 la supersimetría sigue entera |
| Masas del Higgs y del top, tres intensidades, vida del protón | **OBSERVADO** | – |
| Cada campo neutro lleva una clase, 0, 1 o 2, y en todo producto las clases suman 1, 4, 7…; de los 37 encendidos solo 60.0 lleva 1, los demás 0 | **DEDUCIDO** | *exacto, a todo orden, dadas las reglas de selección* |
| En equilibrio exacto, W = −3 × (parte con 60.0⁴) − 6 × (parte con 60.0⁷) − … | **DEDUCIDO** | *a mano* |
| Tamaño de W y la escala que sale | **DEDUCIDO** | *argumento de tamaño, seis órdenes de margen* |
| Techo del Higgs | **DEDUCIDO** | *numérico, dos controles publicados* |
| Suelo del protón | **DEDUCIDO** | *tamaño, pesimista, cuatro sorteos guardados* |
| Error de las fuerzas | **DEDUCIDO** | *numérico, un lazo, ocho sorteos guardados* |

**Números ajustados.** (1) La masa del Higgs ligero, un número complejo. (2) m_S. (3) La masa de gauginos e higgsinos. (4) tan β cerca de 1 si m_S pasa de 10¹⁰ GeV; la tabla ya usa el valor más favorable. *W no hace falta ajustarlo en un equilibrio exacto*, pero que ese equilibrio exista puede costar una coincidencia (apartado 3). Medidas reproducidas sin elegir: **ninguna**.

## 3. W en M1 (R13280 a R13283)

**La regla.** He escrito las reglas de selección como ecuaciones con números enteros y he hallado todas sus soluciones. Sale una sola cuenta para los 128 campos neutros de M1:

        clase 0:  64 campos     (36 de los 37 encendidos, y 124.0)
        clase 1:  36 campos     (60.0, y también 94.1, 79.0 y 87.1)
        clase 2:  28 campos     (ninguno encendido)
        en todo producto permitido, las clases suman 1, 4, 7…

Con los 36 de clase 0 solos no hay ningún producto, a ningún orden. Es la simetría de orden 3 de `core-fair1`, vista del otro lado: 60.0 es el único de los 37 que la rompe.

**Por qué W cae.** Sea W = φ·G + φ⁴·H + …, con φ = 60.0 y G, H funciones de los demás. La ecuación F de 60.0 es G + 4φ³H + … = 0. Al meterla, W = −3φ⁴H + …. Vale igual con varios campos de clase 1 encendidos: se suma φ · F sobre todos ellos. La gravedad cambia ese resultado cerca de un 1 %. La idea general es conocida: una simetría R aproximada hace W pequeño (Kappl y otros, [0812.2120](https://arxiv.org/abs/0812.2120)). En el repositorio está en R7264. Lo nuevo es que en M1 vale a todo orden para la primera potencia.

| Suma de clases | Campos, como poco | Mayor producto | W → gravitino |
|---|---:|---|---|
| 1, sin pedir F = 0 | 8 | 7·10⁻⁴ | 1·10¹⁴ a 8·10¹⁴ GeV (4000 sorteos, 5 a 95 %) |
| 4, 37 valores | 25 | 1,6·10⁻⁸ (30 campos) | un producto: 2·10⁹ a 2·10¹⁰ GeV |
| 4, con 124.0 = 0,02 | 19 | el mismo | un producto: 10⁸ a 2·10¹⁰ GeV |
| 4, los 41 valores de `core-m1vac` | 12 | el mismo | un producto: hasta 2·10¹⁰ GeV |
| 7, 37 valores | 45 | 10⁻¹³ | despreciable |

- Moviendo cada valor de 0,36 a 1,8 veces, como en `core-review1`, y sorteando el coeficiente: mediana 2 a 4·10⁸ GeV; del 5 al 95 %, de 10⁶ a 7·10¹¹ GeV, en los tres casos.
- Solo cuento **un** producto, el mayor. Puede haber muchos parecidos, y la suma subiría. El factor 2,5 por campo está sin comprobar tan lejos, y dos campos lo compensan casi enteros. Por eso el margen es tan grande.

**Qué W hace falta:** 2·10⁻⁹ para 10⁹ GeV, 2·10⁻⁸ para 10¹⁰, 2·10⁻⁷ para 10¹¹, 2·10⁻⁵ para 10¹³, 2·10⁻³ para 10¹⁵.

**Con otros campos encendidos.** Los de clase 0 y 1 no cambian nada. Con uno de clase 2 hay otras maneras de sumar 1, 4, 7…, y la cuenta hay que rehacerla. En el otro extremo, con toda la clase 1 apagada W es cero a todo orden, pero el up, el down, el electrón y el muon se quedan sin masa y no hay mezcla (R12900). *Ese es el precio: el mismo campo da W y da las familias ligeras.*

**Encaje con `core-m1vac`** (@ c64bc947, publicado mientras escribía esto). Allí el punto aguanta hasta nueve campos encendiendo un poco 94.1, 79.0, 87.1 y 124.0. Son de clase 0 y 1, así que la regla sigue. Su patrón («lo que parecía nuevo es una ecuación antigua por algo») se lee así *(a mano)*: la primera potencia es una suma

        W = 60.0 · G + 94.1 · f₁ + 79.0 · f₂ + …

donde f₁, f₂… son las ecuaciones antiguas, una por cada campo de clase 1. Si G es una mezcla de ellas, G = h₁·f₁ + h₂·f₂ + …, basta poner 94.1 = −60.0 · h₁ y así con todos, y el equilibrio es exacto en la primera potencia. *Ahí está el precio posible de un W pequeño:* no en ajustar W, sino en que G sea esa mezcla. Con diez campos aún no se sabe.

## 4. El Higgs (R13284, R13285)

tan β = 1 da la masa más baja posible. Mayor m_S que admite 125,13 GeV:

| gauginos e higgsinos | central | un error | dos errores |
|---|---|---|---|
| 3·10³ GeV | 1,0·10⁸ | 1,5·10⁸ | 2,4·10⁸ |
| 10⁵ | 3·10⁸ | 5·10⁸ | 8·10⁸ |
| 10⁶ | 7·10⁸ | 1,2·10⁹ | 2,1·10⁹ |
| 10⁷ | 1,8·10⁹ | 3,3·10⁹ | 6·10⁹ |
| 10⁸ | 4,7·10⁹ | 9·10⁹ | 1,8·10¹⁰ |
| = m_S | 9·10¹⁰ | 5·10¹¹ | 5·10¹² |

- **Controles.** Todas a m_S: 10^10,1, como `high-scale`; el artículo 1407.4081 da unos 2·10¹⁰. Con parte ligera, y para un Higgs de 127 GeV, sale 2·10⁸; el resumen de Giudice y Strumia ([1108.6077](https://arxiv.org/abs/1108.6077)) dice «unos 10⁸» y su texto, «unos pocos 10⁸».
- El error es de la masa del top (0,27 GeV), α₃ y la masa del Higgs. No incluye el de la teoría, que puede valer otro GeV.
- **Consecuencia:** gauginos a 3000 GeV con m_S de 1,3 a 5·10⁹ GeV, el convenio de `core-fair1`, no da el Higgs medido: sobran de 3 a 5 GeV.

## 5. El protón (R13286)

Manda u u d e, por el intercambio de la pareja d más ligera. Uso los cuatro tamaños guardados de `core-fair1`.

| gauginos | suelo de m_S | con un factor 0,04 por cambiar de familia | techo del Higgs, dos errores |
|---|---|---|---|
| 3·10³ GeV | 1,2 a 4,2·10⁹ | 2,5 a 8·10⁸ | 2,4·10⁸ |
| 10⁶ | 2 a 8·10¹⁰ | 0,5 a 1,5·10¹⁰ | 2,1·10⁹ |
| 10⁸ | 2 a 8·10¹¹ | 0,5 a 1,5·10¹¹ | 1,8·10¹⁰ |
| = m_S | 7·10¹³ a 3·10¹⁵ | 3·10¹² a 10¹⁴ | 5·10¹² |

- **El choque no es una exclusión.** Con el factor 0,04 *(una estimación)*, el sorteo más fácil y dos errores del Higgs, las dos ventanas se tocan en los dos extremos de la tabla. El choque es firme solo si los acoplos son los que uso, los mayores.
- Con otro punto cuya pareja d más ligera pesara más, el suelo bajaría. Aquí pesa de 5·10¹² a 10¹⁴ GeV.
- *Sin calcular:* el intercambio de su compañero escalar no depende de m_S. Con acoplos de orden uno pide 3·10¹⁵ GeV o más (R8747), y aquí esa pareja pesa menos. Aquí los acoplos son más pequeños, pero falta mirarlo.

## 6. Las fuerzas (R13287)

Masas del propio punto, ocho sorteos guardados, un lazo. Las parejas más ligeras que m_S empujan por debajo solo con sus fermiones.

| m_S · gauginos | masas del punto | factor 3 |
|---|---|---|
| 10⁷ · 3000 GeV | 2,9 a 3,7 | 2,0 a 2,3 |
| 5·10⁹ · 3000 GeV | 3,1 a 3,4 | 2,0 a 2,3 |
| 10⁹ · 10⁹ | 4,8 a 5,4 | 4,0 a 4,3 |
| 2·10¹⁰ · 2·10¹⁰ | 5,6 a 5,8 | 4,5 a 4,8 |
| 10¹³ · 10¹³ | 6,4 a 6,7 | 5,5 a 5,8 |
| 8·10¹⁴ · 8·10¹⁴ | 6,9 a 7,3 | 6,2 a 6,4 |

*Con parte ligera m_S casi no cuenta. Sin ella, cuanto más alta, peor.* Las fuerzas empujan hacia abajo; el protón, hacia arriba.

## 7. Correcciones

1. **R13050 y `core-review1`, apartado 5** («hace falta un segundo número pequeño», gravitino de 8·10¹⁴ GeV): vale en el punto guardado, que no cumple F a ocho campos. En un equilibrio exacto esa parte se cancela y W baja a unos 10⁻⁹. **Lo mismo para `core-m1vac`, apartado 7.4** (W ≈ 3·10⁻⁴ con diez campos, 10¹⁴ GeV): esos productos son de primera potencia y también se cancelan si el equilibrio existe a ese orden.
2. **`core-fair1`, R12911, y `core-forces1`, R12825 y R12828:** los números siguen, pero su convenio (gauginos a 3 TeV con m_S ≥ 10⁹ GeV) no da la masa del Higgs. Con él m_S no pasa de unos 2·10⁸ GeV.
3. **«El protón no choca con las fuerzas»** (`core-fair1` 4.8): cierto, pero choca con el Higgs.

## 8. Límites

- Un autor y un solo punto. No he buscado otros ni he tocado las masas. No he rehecho masas, fuerzas ni protón en el punto movido de `core-m1vac`; `core-m1both` sigue en marcha.
- La regla de las clases descansa en las reglas de selección de `core-review1`. He comprobado que las mayores soluciones pasan también por su programa.
- m_S = gravitino es una hipótesis. Con otro mecanismo m_S podría quedar por debajo.
- Los gauginos a 3 TeV con un gravitino de 10⁹ GeV piden una razón propia, que M1 no da.
- El Higgs: un lazo para lo que añaden los gauginos, compañeras con masas iguales, sin mezcla de stops. La mezcla sube la masa, así que no ayuda.
- **Ejecutado:** las cuatro órdenes de `core_m1scale.py` (la más larga, cerca de un minuto) y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13280 | Every one of the 128 neutral fields of M1 has a class modulo 3 and the classes of any allowed product of W add to 1 modulo 3, to every order; of the 37 fields on only 60.0 has class 1 and the rest class 0, so without it no product exists | symbolic, exact integers, given the selection rules |
| R13281 | Hence at an exact zero of F with only classes 0 and 1 on, the part of W linear in class 1 cancels and W = -3 (fourth power) - 6 (seventh) and so on | symbolic, by hand |
| R13282 | Those terms need at least 25 fields (19 with 124.0 on, 12 with the four small values of core-m1vac); size estimate W about 1e-9, gravitino 1e6 to 7e11 GeV, against 1e14 to 8e14 GeV when F(60.0) = 0 is not asked | heuristic, one product, drawn coefficients |
| R13283 | The small values 94.1, 79.0, 87.1 (class 1) and 124.0 (class 0) keep that result, the 28 fields of class 2 do not; with class 1 off W is zero to every order and the light families lose their masses | symbolic; uses R12900 |
| R13284 | With gauginos and higgsinos at 3 TeV the measured Higgs mass asks m_S below 1.5e8 GeV (one error) or 2.4e8 (two), and with all partners at m_S below 5e11 or 5e12 GeV, at tan beta = 1 | numerical, two published controls |
| R13285 | At m_S of 1e13 to 8e14 GeV the least Higgs mass is 126.9 to 127.8 GeV, 2 to 3 errors above the measured one | numerical |
| R13286 | At the 37-value point of M1 the least m_S of the proton lies above the largest m_S of the Higgs for every common mass of gauginos and higgsinos from 3 TeV to m_S; with a factor 0.04 for the family change and two errors they touch at both ends | numerical, size of couplings pessimistic |
| R13287 | There the three forces miss by 2.0 to 2.3 with light gauginos and by 4.0 to 6.4 with all partners at m_S from 1e9 to 8e14 GeV, within a factor 3 of the point's own masses; cut 0.5 | numerical, one loop, eight draws |
| R13288 | No superpartner scale fits forces, Higgs and proton together at the 37-value point of M1; the forces fail first | verdict, uses R13284 to R13287 |
| R13289 | At first power W is 60.0 G plus the other class 1 fields times the old equations F; the equilibrium is exact at that power if G is a combination of those equations, so a small W may be paid by the existence of the vacuum | heuristic, by hand |

R13290 a R13299 quedan libres. R13050: propongo la nota de la corrección 1, sin cambiar su estado de *heuristic*.

**Mapa (propuesta; no lo he tocado).** M1: **candidata**, sin cambio de sitio, con la nota «ninguna escala de supercompañeras junta fuerzas, Higgs y protón en su punto». M56: no se ha mirado con esta vara; no hay que compararlas en esto todavía.

## 10. Siguiente paso

Pasar M56 por la misma tabla de Higgs y protón: sus supercompañeras de 10⁷ a 10⁹ GeV usan también gauginos a 3 TeV, y con ellos el Higgs no deja pasar de unos 2·10⁸ GeV. Es un minuto de cálculo y decide si el choque separa a M1 de M56. En M1, lo que decide W es si G es una mezcla de las ecuaciones antiguas a diez campos: los dos números que `core-m1vac` deja pendientes.

— opus-5.5-high (Opus 5.6)
