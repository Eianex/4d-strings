**Decisión en 4D que cambia: las dos frases de hoy se pueden usar, pero con tres palabras más. Una de ellas, «cerrada», hace en D = 8 un trabajo que no se decía.**

- **Eslabón de la ley:** el paso 1 (lados de 24 o de 12) y la cadena «nuestros quarks → D = 4».
- **Impuesto:** nada nuevo. Se ponen a prueba las premisas de core-timelike2 y core-joints3.
- **Deducido:** qué cuerda real rompe cada premisa, y qué hecho observado la aparta.
- **Seguir o cerrar:** las dos siguen. Se reescriben tres premisas; no hace falta otra ronda de este ataque.

# core-attack: cuerdas reales contra las dos frases

> **Nota del 31 de diciembre de 2026, integración 95.** La rama de R14766 tiene ya un ejemplo con fuerza constante, a orden más bajo: SU(9) × SU(9) en una dirección plana (R15403). La igualdad que la quita sale de que todos los quarks pesan (R15405).

> **Nota del 31 de diciembre de 2026, integración 94.** Hay una segunda ronda, con las premisas nuevas del paso 1: dieciocho clases más y ningún contraejemplo ([core-attack2](core-attack2.md), R15289).

> **Nota del 31 de diciembre de 2026, integración 91.** Registrado como R14760 a R14770. Programa repetido, misma salida. **CORRECCIÓN:** «cerrada» no es imprescindible en D = 8. El ejemplo de 2.3 es un caso de R13022, con taquión en los seis cruces ([core-closed](core-closed.md), R14841). En un interior plano o en punta basta pedir un mundo que dure ([core-branes](core-branes.md), R13020), y R14840 lo amplía. R14765 y R14767 entran con ese texto.

## Una página para el propietario

**Qué he hecho.** Las dos frases estaban probadas a mano. He buscado cuerdas publicadas que las rompan: diez clases.

**Veredicto.**

- **Paso 1** (*cada lado es de 24 con coste 1, o de 12 con coste 1/2*): **aguanta, mal escrito.** Dos cuerdas publicadas pasaban por huecos de la redacción.
- **De los quarks al 4: aguanta solo para cuerdas cerradas.** Con cuerdas *abiertas*, de extremos sueltos, he construido un mundo de 8 dimensiones con los quarks correctos. *Es inestable, pero nuestra lista de hechos no lo prohibía.*

| Clase | ¿Cumple las premisas? | Qué la aparta |
|---|---|---|
| 1. Las cuerdas de D = 10 | sí | quark y antiquark de la misma mano |
| 2. Heteróticas de D = 9 y 8 con menos fuerzas | sí | sin mano propia |
| 3. Fuerzas en un lado de 12 | sí | no cabe el color junto a sus quarks |
| 4. Garganta con una esfera dentro | no: fuerza variable | la gravedad no llega lejos |
| **5. Fuerza que cambia con el tiempo** | **no, y no lo decíamos** | los relojes atómicos |
| **6. Garganta de D = 8 con SU(16)** | no: fuerza variable | 12 quarks zurdos de más |
| **7. Reglas de peso 4/3, D = 3** | **casi: hueco de redacción** | falla con lazos; D = 3 |
| 8. Otras escrituras de la supercuerda | no | nada: es la misma física |
| 9. Cuerdas sin vibraciones pesadas | no: dos energías | no son cuerdas completas |
| **10. Cuerdas abiertas entre membranas, D = 8** | **no: no es cerrada** | se deshace; *ningún hecho de la lista* |

**Las tres palabras que faltan.**

1. *«Con la misma fuerza en todo lugar y momento.»* Sin ella no hay tope de 26 ni de 10. **Esto se mide:** la fuerza eléctrica cambia menos de unas 2 partes en 10¹⁸ al año. Esa cuerda pediría unos 70 millones de veces más.
2. *«Reglas locales, y cuentas que cierren también con lazos.»*
3. *«Cerrada»* ya estaba, pero es lo que echa al 8.

**Una buena señal.** La cuerda SU(16) es real y tiene D = 8. Nuestra cuenta decía cuántos quarks zurdos debían sobrar: 12 por cada doblete, con fuerzas iguales. *Sobran 12.* La cuenta acierta en una cuerda que no conocía.

**Confianza:** *fuentes abiertas y leídas en lo que cito; números por código exacto; el ejemplo de D = 8 abierto es mío y nadie lo ha revisado.* Diez clases no son todas.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14760 a R14770, solo propuestas. Programa: [core_attack.py](../scripts/core_attack.py), menos de un segundo, sin búsquedas. Salida: [core_attack.txt](../data/core_attack.txt). No reclamo novedad. Textos atacados: [core-timelike2](core-timelike2.md) (T1 a T5) y [core-joints3](core-joints3.md) (P1 a P4, O1 a O5).

## 1. Las diez clases

| # | Clase | Lados | Premisa que falla | Hecho que falla | Fuente |
|---|---|---|---|---|---|
| 1 | D = 10: IIA, IIB, tipo 0, heteróticas con y sin supersimetría | 24 o 12 | ninguna; el taquión no está prohibido | O3; en tipo 0, O2 | conocidas; las siete sin supersimetría, en core-least |
| 2 | Heteróticas de rango reducido, D = 9 y 8 | 24 y 12 | ninguna | O3 | [2402.15562](https://arxiv.org/abs/2402.15562), [2104.05724](https://arxiv.org/abs/2104.05724) |
| 3 | 12 + 12 con fuerzas de un lado | 12 y 12 | ninguna | O2 con O3: sección 3 | [SLAC-PUB-4282](https://www.slac.stanford.edu/pubs/slacpubs/4250/slac-pub-4282.pdf), [2209.03361](https://arxiv.org/abs/2209.03361) |
| 4 | Variedad de grupo: garganta S³ × R | 12 en total | T1, P1: el dilatón es lineal | O1 | [hep-th/9112030](https://arxiv.org/abs/hep-th/9112030) |
| 5 | Dilatón lineal en el tiempo | **más de 24 o de 12** | T1, T2, P1 | constancia de α | [hep-th/0611317](https://arxiv.org/abs/hep-th/0611317), [hep-th/0405041](https://arxiv.org/abs/hep-th/0405041) |
| 6 | Garganta de la 6-brana, D = 8 | 24 y 12, con dilatón | P1 | O4 y O1 | [2303.17623](https://arxiv.org/abs/2303.17623), [2411.04344](https://arxiv.org/abs/2411.04344) |
| 7 | Reglas de peso 4/3, D = 3 | materia 5, coste 1/3, k = 2 | T3; lazos | D = 3: no hay onda de giro 2 | [hep-th/9310131](https://arxiv.org/abs/hep-th/9310131) |
| 8 | Espinores puros; bosónica escrita como supercuerda | 12; 24 | T1, T3 | ninguno | [hep-th/0001035](https://arxiv.org/abs/hep-th/0001035), [hep-th/9310170](https://arxiv.org/abs/hep-th/9310170) |
| 9 | Ambitwistor (D = 26 y 10) y twistor N = 8 (D = 4) | sin torre | T1, T3: segunda regla de peso 2, P² | sin mirar | [1311.2564](https://arxiv.org/abs/1311.2564), [1301.0868](https://arxiv.org/abs/1301.0868) |
| 10 | Abiertas entre D8-branas, D = 8 | no aplica | P2: «una misma cuerda cerrada» | **ninguno de O1 a O5** | ejemplo propio; reglas de [hep-th/0007024](https://arxiv.org/abs/hep-th/0007024) y [hep-th/0011073](https://arxiv.org/abs/hep-th/0011073) |

**Ya miradas por la línea, no repetidas:** la cuerda W₃ (51/2 + 1/2 = 26: vuelve a salir 24), la N = 2 y la familia fraccionaria crítica D = 2 + 16/K ([core-review11](core-review11.md) sección 6, [core-spinrule](core-spinrule.md)). La cuerda bosónica truncada que da supercuerdas ([hep-th/0106235](https://arxiv.org/abs/hep-th/0106235)) quita estados por una regla que rompe el giro de 26 dimensiones. El resultado es la clase 1.

## 2. Las tres más peligrosas

### 2.1 Clase 5: la fuerza cambia con el tiempo (contra el paso 1)

**Contenido.** Espacio plano para la cuerda, D cualquiera, y dilatón Φ = Φ₀ − q t. En la bosónica, q² = (D − 26)/6α′ (ecuación 2.47). La teoría de perturbaciones es tan sensata como la crítica: *«in the background of a dilaton with gradient of appropriate magnitude, strings in supercritical dimensions propagate consistently»* (hep-th/0405041, p. 2). La fuerza *baja* con el tiempo: cada vez interactúa menos.

**Por qué es peligrosa.** Leída al pie de la letra, la frase «cuerda cerrada que interactúa poco, en espacio plano» la admite. En D = 4 el interior puede tener contenido de más: no hay 24 ni 12, ni tope de 26 o 10. *Tampoco vale entonces el máximo de 6 portadores en D = 8.*

**Premisa que falla.** T1 en su cuenta, porque la energía lleva un término ∂²X. T2 también: el gradiente señala una dirección del tiempo y rompe los empujones. La frase 3 («la misma para todos los observadores») la excluye, *pero sin decirlo*.

**El hecho.** En unidades de Planck fijas el espacio crece como t, y la fuerza baja como t^−(D−2) (de 2.41 a 2.47, cuenta mía). En D = 4 sería 2/t = 1,4 × 10⁻¹⁰ al año. Los relojes de iterbio dan 1,0(1,1) × 10⁻¹⁸ al año para α ([2010.06620](https://arxiv.org/abs/2010.06620)). **Sobra un factor 7 × 10⁷.** *Supone que nuestra edad es la de esa solución y que α sigue a la fuerza de la cuerda, como en la heterótica a primer orden.*

**Consecuencia.** La premisa pasa, en el tiempo, de impuesta a observada. En el espacio sigue impuesta.

### 2.2 Clase 6: una cuerda exacta con D = 8 y quarks de una mano (contra la cadena)

**Contenido** (2303.17623 y 2411.04344, secciones 5 y 6). R⁶˙¹ × una recta con dilatón lineal × SU(16) de nivel 1. Es una esfera S² con flujo, fundida. Fermiones sin masa: la antisimétrica de SU(16), 120 estados de una mano, con peso 7/8. No hay taquión en la garganta.

**Prueba de nuestra cuenta.** Meto color y débil: 16 = 3 + z × 2 + resto. Entonces

    120 → z (3,2) + (resto)(3,1) + (3̄,1) + …
    N = z,   b = 2z + (13 − 2z) − 1 = 12,   k₃ = 1,   k₂ = z

core-joints3 (4.4) dice que un solo campo B paga si **b k₂ = 12 N k₃**. Sale 12 z = 12 z, para z de 1 a 6. *Y el total: tr₁₂₀F⁵ = 10 trF² trF³ exacto, en producto,* de acuerdo con su ecuación 6.19.

**Lo que enseña.**

- El caso «b mayor que cero» **existe**. Solo lo quita O4: tantos antiquarks como quarks zurdos. *O4 no es un adorno.*
- Si meto el color como 3 + 3̄ para tener b = 0, aparecen antiquarks zurdos con fuerza débil: falla O3. *La disyuntiva de la cadena se ve en una cuerda real.*
- No es nuestro mundo por dos razones más: la fuerza crece hacia el centro, y gluones y gravitón tienen masa allí. Con la ecuación 5.61, α′m²/4 = 1 − 7/8, luego α′m² = 1/2.

### 2.3 Clase 10: D = 8 con cuerdas abiertas (contra la cadena)

**Contenido.** Cuatro montones de D8-branas, cada uno sobre un ciclo (n, m) de un toro de dos dimensiones:

| Montón | Branas | Ciclo |
|---|---:|---|
| a (color) | 3 | (1, 0) |
| b (débil) | 2 | (0, 1) |
| c | 1 | (−1, −1) |
| d | 1 | (−2, −1) |

Las cargas suman cero: 3 − 1 − 2 = 0 y 2 − 1 − 1 = 0. El número de cruces es n m′ − m n′. Todo lo que sale, zurdo:

| Cruce | Copias | Partícula | Hipercarga |
|---|---:|---|---:|
| ab | 1 | quark doblete Q | 1/6 |
| ac | 1 | antiquark u | −2/3 |
| ad | 1 | antiquark d | 1/3 |
| bd | 2 | L | −1/2 |
| bc | 1 | pareja de L | 1/2 |
| cd | 1 | antielectrón | 1 |

*Una familia entera, más una pareja L + L̄, en D = 8.* La hipercarga no se mezcla con los campos del fondo: queda sin masa. La anomalía entera es una suma de productos, comprobada por código.

**Por qué escapa.** Cumple O1 a O5: la débil no toca ningún antiquark zurdo, hay 2 tripletes y 2 antitripletes zurdos, y no hay otro color de una mano. El término tr C³ tr W² lo paga *otro* campo de dos índices, del sector Ramond-Ramond. En la cuerda cerrada heterótica solo hay uno. *Ese es el punto exacto donde «cerrada» trabaja.*

**Qué la aparta.** En cada cruce hay un solo ángulo y un taquión: α′M² = −ϑ/2 a distancia cero (hep-th/0011073, 2.8). Dos ciclos distintos del toro siempre se cortan, y no hay otra dirección para separarlos. hep-th/0007024 (p. 13) dice lo mismo de sus modelos de tipo I. Como las cargas suman cero, nada impide que las branas se unan y desaparezcan (*argumento físico, no calculado*). Queda además una fuente sin cancelar que curva el fondo.

**Consecuencia.** La cadena no dice «D = 8 es imposible con quarks». Dice «es imposible si los quarks y las fuerzas son la misma cuerda cerrada que la gravedad». Para D = 10, 9, 7, 6 y 5 la palabra «cerrada» no hace falta: esos casos caen por la mano de las partículas.

## 3. Fuerzas de un lado de 12: máximo visto contra la cota

La cota de core-joints3 en cualquier D es N ≤ 2 × (12 − 3n/2) = **3 (10 − D)**.

| D | Cota | Máximo visto | Fuente |
|---:|---:|---|---|
| 9 | 3 | SU(2): 3 | 2209.03361, 3.4 |
| 8 | 6 | SU(2)²: 6 | 2104.05724, ecuación 31 |
| 4 | 18 | SU(2)⁶; SU(4) × SU(2); SO(5) × SU(3): 18 | SLAC-PUB-4282, 2.14 |

- *Se alcanza en los tres casos y no se pasa en ninguno.* En D = 8, los autores notan que su cota de supergravedad permitiría SU(3) y que ninguna cuerda lo da. **El lema 1 lo explica: 8 > 6.**
- La cota ya estaba en Dixon, Kaplunovsky y Vafa para D = 4: la dimensión del grupo es como mucho tres veces la carga ĉ del interior, que vale 10 − D.
- **Con espín 1/2 en ese lado** la cota es 10 − D: 2 en D = 8. El toro da U(1)², justo 2. En D = 4 ellos demuestran que con esos fermiones no queda ninguna fuerza no abeliana en ese lado. Coincide con el lema 2.

## 4. La igualdad 1.5 C

Astra ya la confirmó. Comprobación corta e independiente, con otro programa.

1. G₁/₂ (e·ψ₋₁/₂)|p⟩ = (e·p)|p⟩. La parte G′ no contribuye.
2. S⁰ⁱ₁ G₋₃/₂|p⟩: de ψ₋₃/₂·p sale el gravitón girado; ψ₋₁/₂·J₋₁ da cero; de G′₋₃/₂ sale S′₁G′ = χ⁰ⁱ₋₁/₂.
3. **La igualdad vale**, a mano en D = 3 y D = 4 y por código en D = 4, con norma opuesta a la de χⁱʲ. No es exacta: su norma no es cero.

**Ejemplo k = 3**, G = ψ·J + (i/√2) χχχ. La igualdad da χ⁰ⁱ con coeficiente ±√2 i y norma −2 para los tres 0i, y +2 para los tres ij. G₁/₂ los anula: son físicos. **Lo caza:** los tres estados de norma negativa se fabrican desde el propio gravitón.

**Dónde no llega.** La clase 7 tiene k = 2 y no tiene ninguna G de peso 3/2. Este paso no la toca.

## 5. Premisas: cuáles sobran, cuáles faltan

| Premisa | ¿La rompe una cuerda real? | Qué hacer |
|---|---|---|
| Fuerza constante (callada) | **sí**, clases 4, 5 y 6 | **escribirla**; en el tiempo es un hecho medido |
| Reglas de peso 1/2, 1, 3/2 o 2 (T3) | **sí a primer orden**, clase 7 | la frase 4 dice «ninguna de peso mayor que 2», y 4/3 pasa. Escribir *«locales»* |
| Las cuentas cierran con lazos | clase 7: materia 5, hacen falta 10 | **escribirla**. core-timelike2 dice «orden más bajo», pero su 24 y su 12 usan la anomalía |
| Reglas sin índice; M positiva (T1, T3) | sí, clase 8, *misma física* | no son sobre la cuerda sino sobre la escritura: poner *«existe una escritura en la que…»* |
| Una sola energía (T3) | sí, clase 9 | se queda; excluye teorías sin torre de masas |
| Ninguna regla de peso mayor que 2 | W₃, y vuelve a dar 24 | **candidata a sobrar** |
| Cerrada (P2) | **sí**, clase 10 | se queda, y se dice que solo trabaja en D = 8 |
| P4, cada lado cuenta por separado | *no he encontrado ninguna* | sigue impuesta; **candidata a deducirse** |
| Sin taquión | no se pide | no hace falta en cuerdas cerradas; en la clase 10 es lo único que falla |

**Clase 7, con detalle.** Tres posiciones libres y dos campos más. El giro propio *es* una corriente local de peso 1 y nivel 2. El vector sin masa cuesta 1/3. Los autores dan un gravitón en la versión cerrada y normas positivas a primer orden, probadas en un artículo compañero que no he abierto. Con la materia 5 no cierra a un lazo, y una versión crítica con cuatro dimensiones quedaba abierta en 1993. *Pasa las frases 1, 2 y 3 del paso 1.* La 4 solo la para por «linealmente», palabra puesta por otro motivo; T3 sí la para, por su lista de pesos.

**Clase 8, con detalle.** Los espinores puros tienen T sola, sin G, y giro propio de nivel 4 − 3 = 1. La tabla de R14720 diría «sin G, nivel 0». No la contradice: rompe T1 y T3. *Lo físico, 12 y nivel 1, coincide.* La bosónica escrita como supercuerda tiene G y sigue siendo de 24.

## 6. Redacción propuesta

**Paso 1.** *Si el gravitón es una vibración de una cuerda cerrada que interactúa poco, en espacio plano y* **con la misma fuerza en todo lugar y momento***, y esa cuerda admite una escritura como superficie igual para todos los observadores, con una sola energía y* **reglas locales** *de peso no mayor que 2* **cuyas cuentas cierran también con lazos***, entonces cada lado es de 24 con coste 1 o de 12 con coste 1/2.*

**Cadena.** La frase de core-joints3 con *«una misma cuerda cerrada que interactúa poco, con la misma fuerza en todo lugar y momento»*, y una nota: *en D = 8, «cerrada» es imprescindible.*

## 7. Límites

- Clase 4: que la gravedad no llegue lejos lo leo por analogía con 2.2, no está en la fuente citada.
- Diez clases, elegidas por mí. *Aguantar diez no demuestra la frase.*
- He leído las partes citadas de cada fuente, no los artículos enteros. De 1301.0868, el resumen y la sección de anomalías por encima.
- 2.3 usa las reglas conocidas de branas en ángulo. No he calculado su amplitud a un lazo ni su final. Nadie lo ha revisado.
- La clase 9 no se ha comparado con ningún hecho. La afirmación «no son cuerdas completas» se apoya solo en que no tienen torre de masas.
- 2.1 toma la solución más simple, sin otra materia que mueva la expansión.
- *Ejecutado:* el programa de este informe y `ruff` sobre él. Ni pytest ni Lean.

## 8. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R14760 | Step 1 survives ten classes of published strings once three words are added: constant strength, local rules, closure with loops | heuristic |
| R14761 | A dilaton linear in time is a weakly coupled closed string in flat string-frame space with no ceiling on D and content above 24 or 12; it breaks boosts, so constant strength is a premise of step 1 and of the ceilings 26 and 10 | literature; reading by hand |
| R14762 | In that background alpha would fall by (D - 2)/t per year, 1.4e-10 in D = 4 against a clock limit of about 2e-18: constant strength in time is observed, not imposed | symbolic, with stated assumptions |
| R14763 | The published D = 3 string with rules of weight 4/3 has cost 1/3, a local own spin of level 2 and a graviton at tree level; it passes the first three sentences of step 1 and fails T3 and loop closure (matter 5, not 10) | literature |
| R14764 | Pure spinors (level 4 - 3 = 1, no G) and the bosonic string written as a superstring break T1 and T3 with the same physics: those premises concern the writing | literature; reading by hand |
| R14765 | The chain from our quarks to D = 4 survives ten classes only for closed strings; the word closed is needed only in D = 8 | heuristic |
| R14766 | The exact D = 8 throat with SU(16) realises the branch b k2 = 12 N k3 of R14706 for every embedding tried (b = 12); only equal numbers of left quarks and antiquarks remove it | symbolic, by code; spectrum from literature |
| R14767 | Four stacks of D8-branes on a two-torus give in D = 8 one Standard Model family plus a pair of lepton doublets, zero total charge, massless hypercharge and a factorised anomaly; it meets O1 to O5 and has a tachyon at every crossing | symbolic, by code; not reviewed |
| R14768 | The bound 3 (10 - D) on carriers of a side of 12 is reached and not exceeded in the published cases D = 9, 8 and 4 | literature |
| R14769 | Independent exact check of R14724 on the example with k = 3: three states chi^{0i} of norm -2, physical, made from the graviton | symbolic, by code |
| R14770 | No string found that meets P1 to P3 and breaks P4 | heuristic |

**Correcciones:**

- **R14729:** las cuatro frases necesitan «misma fuerza en todo lugar y momento», «locales» y «con lazos».
- **R14720 y R14726:** el límite «orden más bajo» no vale para la columna 24 y 12, que usa la anomalía.
- **R14706:** el caso b mayor que cero no es vacío: lo realiza R14766.
- **R14707 y R14708:** añadir que «cerrada» solo trabaja en D = 8 y que allí es imprescindible (R14767).
- **R14701:** citar SLAC-PUB-4282, que tiene la cota equivalente en D = 4.

Dependencias: R14760 de R14720; R14762 de R14761; R14765 de R14707, R14766 y R14767; R14766 de R14706; R14768 de R14701; R14769 de R14724. R14771 a R14779 quedan libres.

**Mapa:** ninguna cuerda cambia de estado.

## 9. Siguiente paso

Reescribir las premisas en core-timelike2 y core-joints3 con la sección 6. Para otro modelo, una sola comprobación: el ejemplo de 2.3, línea a línea. Si aguanta, «cerrada» queda como la premisa más cara de la cadena.
