**Decisión en 4D que cambia: el orden de las candidatas. Con la misma vara, el Higgs y el protón caben a la vez en M56 y en el punto de 38 valores de M61. En M62 se rozan. En M1 no caben. Ninguna de las cuatro cumple todavía todo lo demás.**

**Lo primero que falla:** no hay una vida del protón que podamos llamar predicción. Donde hay sitio, el protón puede durar desde el límite de hoy hasta 10³⁸ años o más. Ningún experimento previsto puede tumbar M56 ni M61 por esta vía.

# core-proton: una sola vara para el protón

> **Nota del 30 de diciembre de 2026, integración 84.** En los puntos de ocho campos el mínimo de P1 baja a 8,3–8,7 · 10⁹ GeV y el de P2 a 1,5–1,6 · 10¹⁰ (R13665). Siguen sin caber con el Higgs. Si las supercompañeras no mezclaran familias bajaría a 2–4 · 10⁸; es una conjetura (R13667).

> **Nota del 30 de diciembre de 2026, integración 83.** Registrado como R13420 a R13428; un autor. Un test rehace los suelos con los acoplos guardados; las listas de productos no se han repetido. **CORRECCIÓN:** el orden de trabajo ya no empieza por M62, cuyo punto cae con siete campos (R13442); es M1, M56, M62, M61, provisional.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13420 a R13428, solo propuestas. Un autor, sin revisar. Programa: [core_proton.py](../scripts/core_proton.py). Datos: [core_proton.json](../data/core_proton.json); tabla completa: [core_proton.txt](../data/core_proton.txt).

## 1. Una página para el propietario

**La pregunta.** La supersimetría pone a cada partícula una compañera pesada, de masa m_S. El Higgs no deja que m_S sea muy grande: es un *techo*. El protón no deja que sea muy pequeña: es un *suelo*. ¿Queda sitio en medio?

**Paso 1. La regla.** La desintegración lenta pasa por un quark pesado de más y por las compañeras. Cuanto más pesan, más tarda. Con los gauginos (compañeras de las fuerzas) fijos en 3 TeV:

- m_S × 2 → el protón vive 16 veces más
- m_S × 3 → 81 veces más
- m_S × 4 → 256 veces más

**Paso 2. La misma vara para las cuatro.** Mismos largos de producto, mismos sorteos, mismo techo: 1,5 · 10⁸ GeV.

| Cuerda y punto | Suelo del protón, GeV | ¿Hay sitio? | Si el cambio de familia ayuda (0,04) |
|---|---|---|---|
| M56, 28 valores | 4,9 a 6,5 · 10⁶ | **sí** | sí |
| M61, 38 valores | 1,8 a 4,4 · 10⁷ | **sí** | sí |
| M62, sus dos mejores puntos | 2,4 · 10⁸ a 1,1 · 10⁹ | se rozan, en 1 de 16 sorteos | sí en 13 de 16 |
| M1, 37 valores | 1,1 a 4,0 · 10⁹ | no | se rozan |
| M1, P1 y P2 | 1,4 a 2,2 · 10¹⁰ | no | no |
| M61, 40 valores | – | **retirado**: no es un vacío | – |

**Paso 3. Una corrección.** El suelo publicado de M61 con 38 valores era 2,9 a 5,3 · 10⁸ GeV, y no cabía. Salía de cortar las masas en productos de ocho valores. Con nueve, el quark de más que manda pesa unas cien veces más y el suelo baja diez. He comprobado que dos de esos productos no son cero por ninguna regla conocida. Solo con esos dos ya baja.

**Paso 4. ¿Cuánto vive el protón?** Hoy se sabe que más de 5,9 · 10³³ años (canal con kaón, Super-Kamiokande).

- M61: desde el límite de hoy hasta unos 2 · 10³⁸ años
- M56: desde el límite de hoy hasta unos 4 · 10⁴⁰ años
- Hyper-Kamiokande llegará a 3 · 10³⁴. Solo vería la parte baja, con m_S a menos de 1,5 veces el suelo.

**La más expuesta es M62.** Necesita la ayuda del 0,04 y m_S pegada al techo. En parte de los sorteos el protón se vería en Hyper-Kamiokande.

**Paso 5. El orden.** *Solo por Higgs y protón:* M56, M61, M62, M1. *Para trabajar, contando todo lo demás:*

1. **M62.** Un mismo punto da las tres fuerzas (masas a un factor 3) y masa a todas las parejas. Con el protón le falta un factor 1,6 a 7.
2. **M61, 38 valores.** Tiene sitio, pero dos parejas de más siguen sin masa.
3. **M56.** Tiene el sitio más amplio, pero sus fuerzas fallan por 4,3 a 4,4 (se admite 0,5).
4. **M1.** Los puntos que pasan las fuerzas (P1, P2) piden m_S de 13 a 150 veces por encima del techo.

**Elegido contra reproducido.** Elegido: m_S, los gauginos, los campos encendidos y los coeficientes sorteados. Medidas reproducidas: **ninguna**. **Qué añade a 26 → 10 → 4:** nada, el 4 está puesto a mano en las cuatro.

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supersimetría N = 1, una sola escala m_S, gauginos a 3 TeV | **IMPUESTO** | – |
| Los campos encendidos y sus valores | **IMPUESTO** | puntos guardados, no movidos |
| Límite de la vida del protón y masa del Higgs | **OBSERVADO** | – |
| Qué productos permiten las cargas, hasta siete valores | **DEDUCIDO** | *comprobado por código* |
| Suelos del protón | **DEDUCIDO** | *estimación: tamaños sorteados, ocho veces* |
| El factor 0,04 por cambio de familia | **IMPUESTO** | *argumento físico, sin calcular* |

## 3. La regla, con una cuenta a mano

El coeficiente del término lento es k ÷ M, con M = 1,36 · 10¹⁸ GeV. Las compañeras lo cierran en un lazo. El tamaño del término de cuatro quarks y leptones queda

        k ÷ M × 3000 GeV ÷ m_S² ÷ 158          (158 = 16 π²)

El protón pide que sea menor que 3,0 · 10⁻³² GeV⁻². Con el peor sorteo de M61, k = 4:

        m_S² ≥ 4 × 3000 ÷ (1,36 · 10¹⁸ × 3,0 · 10⁻³² × 158) = 1,9 · 10¹⁵ GeV²
        m_S ≥ 4,3 · 10⁷ GeV

El techo es 1,5 · 10⁸ GeV: queda un factor 3,4. En vida del protón son 3,4⁴ ≈ 130 veces.

## 4. La convención (R13420, `numerical`)

- **La de core-m1scale:** sin constante de fuerza ni factor de familia, y con toda mezcla al máximo. Es pesimista. Un lazo real llevaría además una constante g² ≈ 0,4 y los suelos bajarían a unas dos terceras partes.
- **Acoplos y términos directos:** todos los productos hasta **siete** valores en las cuatro. De tres a siete, M1 y M62 cambian menos de un 10 % en casi todos los sorteos (uno de M62 se dobla de tres a cuatro). M61 sube de unos 6 · 10⁶ a unos 3 · 10⁷ GeV: ahí siete no garantiza que haya parado.
- **Masas de los quarks de más:** hasta **once** valores en M1, M61 y M62. No pueden cortarse pronto: con ocho, en M1 queda un cuarto quark d sin masa y su suelo sale falso, 4 · 10⁷ GeV.
- **Ceros exactos:** buscados en las masas de los d hasta ocho valores (todas en M1 y M62; 128 de 394 en M61, las más cortas) y en el resto hasta cinco (en M61, 254 de 299). Lo no probado se deja puesto.
- **M56** va con su propio programa y la misma ley de tamaños. Su paridad prohíbe el intercambio. Solo queda Q Q Q L directo, desde seis valores. Los productos de ocho y nueve (R12847) lo subirían como mucho a 9 · 10⁶ GeV.
- **Leptones:** el estado ligero sale de la paridad de materia guardada; toda mezcla, la peor.

**Control.** El programa se compara con los suelos ya publicados:

| Punto | Publicado | Aquí |
|---|---|---|
| M1, 37 valores | 1,3 a 4,2 · 10⁹ | 1,1 a 4,0 · 10⁹ |
| M1, P1 | 1,0 a 1,3 · 10¹⁰ | 1,4 a 1,5 · 10¹⁰ |
| M1, P2 | 1,1 a 2,4 · 10¹⁰ | 2,1 a 2,2 · 10¹⁰ |
| M62, punto 0 | 3,3 a 7,4 · 10⁸ | 3,0 a 11 · 10⁸ |
| M61, 38 valores, masas hasta ocho | 2,9 a 5,3 · 10⁸ | 2,4 a 3,5 · 10⁸ |
| M56 (otra convención, con g²) | 2,1 · 10⁶ | 4,9 a 6,5 · 10⁶ |

core-m1both da además, para P1 y P2 rehechos hasta siete campos, 2,9 y 1,9 · 10⁹ GeV. Con ellos M1 sigue sin sitio, también con el 0,04 (6 y 4 · 10⁸).

## 5. Tabla completa (R13421, R13422; `numerical` sobre estimación)

Techo del Higgs, de core-m1scale: gauginos a 3 TeV, 1,0 · 10⁸ (central), 1,5 · 10⁸ (un error) y 2,4 · 10⁸ (dos). Todas las compañeras a m_S: 9 · 10¹⁰, 5 · 10¹¹ y 5 · 10¹².
*Sí*: todos los sorteos bajo el techo de un error. *Se rozan*: alguno bajo el de dos errores. *No*: ninguno.

| Punto | Gauginos 3 TeV | con 0,04 | Todas a m_S | con 0,04 |
|---|---|---|---|---|
| M56 | 4,9 a 6,5 · 10⁶, sí | 1,0 a 1,3 · 10⁶, sí | 4 a 7 · 10⁹, sí | sí |
| M61, 38 | 1,8 a 4,4 · 10⁷, sí | 3,6 a 8,8 · 10⁶, sí | 0,5 a 3,2 · 10¹¹, sí | sí |
| M62, punto 0 | 3,0 a 11 · 10⁸, no | 0,6 a 2,1 · 10⁸, se rozan | 0,15 a 1,9 · 10¹⁴, no | se rozan |
| M62, punto 1 | 2,4 a 7,7 · 10⁸, se rozan | 0,5 a 1,5 · 10⁸, casi todos | 0,9 a 9,8 · 10¹³, no | se rozan |
| M62, punto 2 | 1,4 a 3,6 · 10⁹, no | 2,8 a 7,2 · 10⁸, no | no | no |
| M62, punto 3 | 2,8 a 11 · 10⁹, no | 0,6 a 2,1 · 10⁹, no | no | no |
| M1, 37 | 1,1 a 4,0 · 10⁹, no | 2,3 a 8,1 · 10⁸, se rozan | no | no |
| M1, P1 | 1,4 a 1,5 · 10¹⁰, no | 2,8 a 3,0 · 10⁹, no | no | no |
| M1, P2 | 2,1 a 2,2 · 10¹⁰, no | 4,2 a 4,4 · 10⁹, no | no | no |

Estos suelos usan el canal más estricto, p → e⁺π⁰ (2,4 · 10³⁴ años). Usando solo el del kaón, que es el propio de este mecanismo, bajan 1,6 veces: M62 punto 0 pasa de «no» a «se rozan» y M1 no cambia sin el 0,04. Los puntos se pueden mover: `core-m1ideal` y `core-pairtest` siguen en marcha.

## 6. La corrección de M61 (R13423, `numerical` y ceros exactos)

- Con masas hasta ocho valores, la pareja d más ligera pesa de 1 a 4 · 10¹¹ GeV y el suelo sale como el publicado (R13366).
- Con nueve aparece otra entrada, la pareja 107.0 con 68.0, y la más ligera pasa a 2 a 5 · 10¹³ GeV.
- Los que más pesan son cinco productos. Tres llevan cuatro campos torcidos y la regla de ceros no los cubre. Los otros dos, 113·15·40.1·52·59·80.0·86·86·93.1 y su pareja con 40.0 y 80.1, **no se anulan** por esa regla. Uno menor, 113²·15²·52·59·86²·93.1, sí es cero.
- Dejando solo esos dos, el suelo es 2,0 a 4,2 · 10⁷ GeV. La conclusión no depende de los no cubiertos.

*«No cero» quiere decir que ninguna regla conocida lo anula; la integral no está calculada.* El punto resuelve F hasta seis campos y tiene una pareja Q y una e sin masa hasta doce. En el suelo cuento todas las mezclas con ellas. **Una pareja de quarks sin masa no se ve en la naturaleza**: esto no lo arregla.

## 7. ¿Lo verá un experimento? (R13424, R13425; `heuristic`)

| Experimento | Vida que alcanza en p → K⁺ν̄, años | Fuente abierta |
|---|---|---|
| Super-Kamiokande, límite usado | 5,9 · 10³³ | arXiv:1408.1195 |
| JUNO, 200 kt · año | 9,6 · 10³³ | arXiv:2212.08502 |
| DUNE, 400 kt · año | 1,3 · 10³⁴ | arXiv:2002.03005 |
| Hyper-Kamiokande, 10 años | 3,2 · 10³⁴ | arXiv:1805.04163 |

Vida con m_S en el techo de un error y gauginos a 3 TeV, es decir la *más larga* que deja el Higgs en esta convención:

| Punto | sin 0,04 | con 0,04 |
|---|---|---|
| M56 | 1,3 a 3,7 · 10⁴⁰ | hasta 2 · 10⁴³ |
| M61, 38 | 6 · 10³⁶ a 2 · 10³⁸ | hasta 10⁴¹ |
| M62, punto 0 | 2 · 10³¹ a 3 · 10³³: ya excluida | 1,1 · 10³⁴ a 1,6 · 10³⁶ |
| M62, punto 1 | 6 · 10³¹ a 7 · 10³³: un sorteo pasa | 4 · 10³⁴ a 4 · 10³⁶ |

- **¿Hay una ventana entre hoy y Hyper-Kamiokande?** Sí, en m_S entre 1 y 1,5 veces el suelo. Es entre un décimo y un quinto del intervalo permitido, contado en factores. No hay razón para estar justo ahí.
- **Qué tumbaría un punto.** A M56 y M61, nada de lo previsto. A M62 sin el 0,04 le basta el límite de hoy, salvo un sorteo. Con el 0,04, y si m_S no pasa del techo de un error, no ver nada en Hyper-Kamiokande quitaría 2 de los 16 sorteos.
- **Qué es del modelo y qué no.** La cuerda pone qué productos existen. La escala m_S, los gauginos, los coeficientes y la mezcla son elegidos. La convención es pesimista, así que las vidas reales serían más largas.

**Ninguna de estas vidas se atribuye al punto retirado de M61.**

## 8. Correcciones

| Entrada | Qué cambia |
|---|---|
| R13366 y core-m61vac, paso 5 | El suelo 2,9 a 5,3 · 10⁸ GeV depende de cortar las masas en ocho valores. Con nueve u once es 1,8 a 4,4 · 10⁷, y sí cabe bajo el Higgs |
| Integración 82, «ninguna cuerda tiene las tres cosas en un punto resuelto» | Sigue en pie, por otra razón: a M61-38 no le falta el protón, le falta dar masa a dos parejas |
| core-fair1 y core-m62, función `proton` | Dicen incluir Q Q Q L directo y no lo suman. Es pequeño: no cambia ningún suelo |
| core-point56, función `vanishes` | Llama cero a los Q Q Q L de seis valores de M56. La prueba posterior de core-zeros56 (R12847) dice que no lo son. Uso el caso peor; si fueran cero, M56 tendría aún más sitio |

## 9. Límites

- Coeficientes de más de cuatro campos: sorteados con un tamaño típico. Los sorteos no son un error estadístico.
- La regla de ceros no se ha pasado a los productos de masa de nueve o más valores en M1 y M62, ni a los acoplos de seis y siete. En M1 el suelo sale *justo* de esas masas largas: un cero más lo subiría.
- En M61 el suelo todavía crece con el largo de los acoplos: con más de siete puede subir, y el margen es de 3 a 8.
- Con compañeras de igual masa, el término u u d e, que manda en M1, casi no desintegra el protón por gauginos (`heuristic`, no usado). Bajaría el suelo de M1. Es lo primero que podría cambiar el orden.
- El techo del Higgs y las tres fuerzas no se han recalculado.
- No he buscado límites de K⁺ν̄ no publicados; una búsqueda en la red no dio ninguno de Super-Kamiokande posterior a 2014.

## 10. Siguiente paso

Calcular el lazo con sus familias, en vez de tomar toda mezcla igual a uno: decide si el 0,04 existe, y con él M62 y M1. En M61-38, buscar por qué la pareja Q y la pareja e no ganan masa.

**Mapa:**
- M62 · candidata, primera para trabajar · fuerzas y parejas bien; el protón pide 1,6 a 7 veces más que el Higgs
- M61, 38 valores · abierta · Higgs y protón caben; dos parejas sin masa. El punto de 40, retirado
- M56 · candidata · sitio más amplio para el protón; las fuerzas fallan por 4,3 a 4,4
- M1 · referencia · sin sitio entre protón y Higgs en ninguno de sus tres puntos (P1 y P2 sí pasan las fuerzas)

## 11. Propuestas para el registro

| ID | Título | Estado |
|---|---|---|
| R13420 | One convention for the proton floor of M1, M56, M61 and M62: couplings and direct terms to seven values, extra d masses to eleven; it reproduces the published floors of M1 and M62 and, with masses cut at eight, that of M61 | numerical |
| R13421 | With gauginos at 3 TeV the least m_S is 4.9e6 to 6.5e6 GeV in M56, 1.8e7 to 4.4e7 in M61 (38 values), 2.4e8 to 1.1e9 in the two best points of M62 and 1.1e9 to 2.2e10 in M1 | heuristic sizes, eight draws |
| R13422 | Higgs ceiling 1.5e8 GeV against the proton: room in M56 and M61 (38 values), touching in M62, none in M1; a family factor 0.04 opens M62 in 13 of 16 draws and not M1 at P1, P2 | heuristic |
| R13423 | Corrects R13366: the floor of the 38-value point of M61 falls from about 3e8 to 3e7 GeV once d masses with nine values are kept; two such products are not killed by the exact zero rule and suffice | numerical, integral not computed |
| R13424 | Where there is room the life of the proton in the kaon channel is not predicted: today's limit to about 2e38 years (M61) or 4e40 (M56) | heuristic |
| R13425 | Hyper-Kamiokande sees M56 or M61 only if m_S is within 1.5 of the floor; no planned search excludes them; M62 is the most exposed | heuristic |
| R13426 | The mass products cannot be cut at eight values: in M1 a fourth d stays massless and the floor comes out thirty times too low or more | numerical |
| R13427 | Two zero tests disagree on the six-value Q Q Q L products of M56 (core_point56 against core_zeros56); open | numerical |
| R13428 | Order by Higgs and proton: M56, M61, M62, M1; order for work: M62, M61, M56, M1 | VERDICT, provisional |

**Comprobado:** `rows`, `zeros`, `lift`, `floor`, `fifty` y `table` de este programa; los seis controles del apartado 4; `ruff check`. Sin pruebas de Lean ni pytest completo.
