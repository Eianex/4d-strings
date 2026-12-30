**Decisión en 4D que cambia: sí podemos decir que un experimento puede tumbar la ley, pero con la frase corregida. La prueba no separa cuerdas cerradas de abiertas. Y «energías separadas» sale, con tres hipótesis escritas.**

> **Nota del 30 de diciembre de 2026, integración 80.** Registrado como R13220 a R13227; lector hostil de la misma línea y modelo, casi todo a mano: no es una revisión de fuera. Repetido al integrar, con la misma salida. La identidad de la norma se ha comprobado con otro programa y otro operador (J·J sobre el vacío, SU(2) a niveles 1, 2, 3 y 5). R13140, R13141, R13180, R13181, R13187 y R13188 llevan ya la corrección. A la frase de la primera página se le añade «y quarks», como pide la hipótesis (b).

# core-review3: el lector hostil de la prueba de la gravedad

> **Nota del 31 de diciembre de 2026, integración 90.** **CORRECCIÓN a R13223** (R14641): hace falta decir «vibraciones»; con las fuerzas en instantones pequeños, una cuerda cerrada de acoplo pequeño escapa.

> **Nota del 30 de diciembre de 2026, integración 81.** **PRECISIÓN** (`core-weakall`, R13240 y R13247): encontrar esa dimensión tumbaría que la cuerda sea floja *por dentro*. La frase de las 4 dimensiones seguiría en pie.

## Una página para el propietario

**La frase que se puede contar:**

> Si nuestras fuerzas son vibraciones de una cuerda cerrada que interactúa poco a toda distancia, no puede haber una dimensión escondida de micras, ni siquiera una que solo sienta la gravedad. Encontrarla tumbaría la ley. No encontrarla no la confirma.

**Por qué, paso a paso.**

1. En una dimensión escondida, cada partícula tiene copias pesadas. El gravitón también.
2. En esta cuerda, el gravitón y el gluon se hacen con la misma pieza derecha. Solo cambia la izquierda.
3. Si cojo una copia del gravitón y le cambio la pieza izquierda, sale una copia del gluon. *Siempre existe.*
4. Pesa lo mismo a primer orden. Las correcciones la mueven en torno a un 10 o un 20 %, no un billón de veces.
5. Copias del gluon tan ligeras se habrían visto. *Luego tampoco están las del gravitón.*

**Hay una segunda razón, que no usa copias.** Si las fuerzas llenan una dimensión enorme, para verlas como las vemos tendrían que ser fortísimas dentro. Eso ya no es «poco». Por esa vía, el tope de una dimensión es de unos 10⁻³¹ metros.

**Qué hay medido hoy.**

| Quién mira | Resultado |
|---|---|
| Balanza de torsión, Washington, 2020 | una dimensión circular mide menos de 30 micras de radio |
| Supernova de 1987 | si son dos iguales, menos de unas 0,3 micras; para una sola casi no dice nada |
| LHC | un gluon pesado de un modelo concreto, excluido entre 0,5 y 5,5 TeV |

La idea de la «dimensión oscura» pone una de alrededor de una micra. *Está a unas treinta veces de lo ya mirado.* Hay propuestas para acercarse más. Si es verdad, nuestra ley es falsa.

**Lo que NO se puede decir.**

- *«Separa la cuerda cerrada de la abierta».* **Falso.** Hay cuerdas cerradas que, al hacerse fuertes, abren una dimensión solo para la gravedad. Lo que se prueba son las dos palabras juntas: «cerrada» y «poco».
- *«Cada copia pesa exactamente lo mismo».* Solo a primer orden.
- *«Es una predicción nuestra».* No. Antoniadis y otros lo escribieron hace más de veinte años.

**«Energías separadas».** Aguanta. Si los peldaños del interior no estuvieran separados, dos gluones que chocan producirían una cantidad infinita de copias. Eso no es «poco».

**Lo primero que falla.** La palabra «poco a toda distancia» lo sostiene todo. Es impuesta, y sin ella no queda ni la prueba ni los peldaños.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13220 a R13227, solo propuestas. Rama `opus-5.5-high/core-review3`. Revisa R13180 y R13181 (`core-tests` @ 1aff758d), R13187 y R13141 (`core-hyp` @ 11106e12). Los puntos 1 y 5 los deduje antes de abrir los informes. Programa: [core_review3.py](../scripts/core_review3.py), menos de un segundo; salida en [core_review3.txt](../data/core_review3.txt). Ni cuerdas nuevas ni barridos. Física conocida; no reclamo novedad.

## 1. Veredictos

| Punto | Veredicto |
|---|---|
| 1. Toda copia del gravitón trae una del gluon y otra del fotón | **se sostiene con hipótesis** (sección 2) |
| 2. «La misma masa» | **se sostiene a nivel árbol**; con un lazo, 10 a 20 % en un ejemplo |
| 3. Una dimensión solo para la gravedad tumbaría la ley | **se sostiene con hipótesis**; el límite es 30 µm de radio, no 38,6 |
| 4. La prueba separa cerrada de abierta | **cae** |
| 5. Energías separadas (R13141) | **se sostiene con hipótesis**; el paso 1 necesitaba prueba |
| 6. Fuerza nueva, cero o más de 9 · 10⁻¹¹ (R13187) | **se sostiene con hipótesis**; faltaba una |

## 2. La copia del gluon (punto 1)

**Símbolos.** J: la corriente del color, peso 1 a la izquierda y 0 a la derecha. k > 0: su nivel. O: un operador del interior con el mismo peso h en los dos lados. Copia del gravitón: ∂X^μ ψ^ν O, con M² = 4h/α′.

**La prueba** (*simbólica, a mano; la identidad del paso 2, comprobada con fracciones exactas en tres casos de SU(2)*).

1. Cambio ∂X^μ por J₋₁. La derecha, ψ^ν O, queda igual. Por eso la supersimetría de superficie y la proyección de ese lado no molestan: *si dejan pasar una, dejan pasar la otra*.
2. |J₋₁O|² = k |O|² + |J₁O|² ≥ k |O|² > 0. **No hace falta que O sea primario.** El boceto lo suponía sin decirlo.
3. Que O sea neutro sirve para otra cosa: L₁J₋₁O = J₀O = 0. Así el estado es un vector de verdad y no la parte longitudinal de una copia de más espín.
4. Si h < 1 no hay más condiciones, porque J₁O tendría peso negativo. Si h ≥ 1, ya a la masa de la cuerda, el estado con la misma masa e índice de color sigue existiendo. Lo que no aseguro ahí es que sea un vector suelto.

**Ataques.**

| Ataque | Resultado |
|---|---|
| O de enrollado o de oscilador | incluido: solo se usa h igual en los dos lados |
| O de un sector girado | incluido: J es invariante y ahí sigue teniendo modos enteros |
| Proyección del orbifold | J y O invariantes, luego J O también |
| Fuerza rota | sale del enunciado. El fotón y los gluones no están rotos; las copias del W y del Z se desplazan por la masa del Higgs |
| Fuerza del lado derecho | en la heterótica no puede llevar quarks con mano sin masa (*conocido*, Dixon, Kaplunovsky y Vafa; no abierto aquí) |
| Tipo II, corriente con compañero λ | \|λO\|² = k\|O\|² − \|λ₁/₂O\|²: seguro solo si h < 1/2. De todos modos nuestro quark no cabe ahí (R11000) |
| Fuerzas de Ramond y Ramond | ningún estado perturbativo lleva su carga: quedan fuera si *los quarks también* son estados de la cuerda |

**Hipótesis.** (a) El mundo es el producto «nuestro espacio × interior», con normas positivas. (b) Fuerzas *y quarks* son estados perturbativos de la cuerda cerrada. (c) Nivel árbol.

**Un paso más: ¿se verían esas copias?** Sí, y por la misma razón que la del gravitón.

- Para un quark q, primario de color, la identidad de Ward da ⟨q̄ (J^a O) q⟩ = T^a ⟨q̄ O q⟩. *El mismo número* dice cuánto siente el quark la copia del gravitón y la del gluon.
- Si la balanza nota la escalera a través de los quarks, el acelerador puede fabricar las copias del gluon *de una en una*, con la intensidad del color. No hace falta fiarlo a la producción en parejas.
- Dos gluones no producen una sola copia ligera: ⟨J J O⟩ = 0.

**Corrección a `core-tests`, sección 3, paso 4: «al revés también vale» es falso.** Un octeto pesado puede venir de otro sitio. *Ejemplo:* dos copias del color unidas en la diagonal. La combinación J₁ − J₂ es impar y puede ir con un O impar; ese O solo, sin ella, está proyectado. Hay copia del gluon sin copia del gravitón. La prueba no usa la vuelta.

## 3. ¿La misma masa? (punto 2)

- **Interior muy curvo, sin geometría o del tamaño de la cuerda:** nada cambia. La prueba no usa geometría.
- **Interior que cambia la escala de nuestro espacio** (Randall y Sundrum): no es un producto y queda fuera. A primer orden en curvatura, una cuerda cerrada débil sin fuentes no lo permite. Lo deduje por separado para D = 4, con interior compacto, y coincide con R13149: div(e^{4A−2Φ} ∇A) = 0, luego A es constante.
- **Un lazo.** Uso las fórmulas de [Cheng, Matchev y Schmaltz](https://arxiv.org/abs/hep-ph/0204342) para un segmento en cinco dimensiones. *Orden de magnitud, no nuestra cuerda.* Suponen que los términos de los bordes se anulan en el corte, y no incluyen lazos del gravitón.

| Caso | Subida de la masa del primer gluon pesado |
|---|---:|
| copia a unos TeV, α = 0,09, corte 20/R | 22 % |
| en la ventana de la ley, 1/α = 25, corte 48/R | 13 % |

Crece como α × logaritmo. *Escribid «la misma masa a primer orden; los lazos la mueven un 10 o 20 %».* Para esconder una escalera de 30 µm (0,0066 eV) por encima de 3 TeV haría falta un factor 5 · 10¹⁴. Ningún lazo flojo hace eso.

## 4. El experimento (punto 3)

He abierto la fuente completa, no solo el resumen, de los artículos marcados con ●.

| Dato | Límite | Fuente |
|---|---|---|
| Yukawa con la intensidad de la gravedad | alcance < 38,6 µm | ● [2002.11761](https://arxiv.org/abs/2002.11761) |
| **La mayor dimensión circular** | **radio < 30 µm** | ● el mismo artículo |
| Supernova, dos dimensiones iguales | primera copia > 0,6 eV, radio < 0,33 µm | ● [2510.18975](https://arxiv.org/abs/2510.18975) |
| Estrellas de neutrones viejas, una dimensión | radio < 1,5 km: *inútil* | ● el mismo |
| Gluon pesado de Randall y Sundrum | excluido de 0,5 a 5,5 TeV | [2603.23454](https://arxiv.org/abs/2603.23454), resumen |

**Corrección a R13181.** Compara un *radio* de 7 · 10⁻²⁰ m con 38,6 µm, que es un *alcance* con intensidad 1. El número que toca es 30 µm.

**¿Quién busca ahora por debajo?**

- El grupo de Washington dice en ese artículo que mejora su aislamiento de vibraciones.
- [2406.13020](https://arxiv.org/abs/2406.13020) *propone* osciladores diminutos a 25 µm de separación. Es un proyecto, no una medida.
- [2412.13167](https://arxiv.org/abs/2412.13167) ● ya mide con esferas de luz atrapada, pero llega a 10⁶ o 10⁷ veces la gravedad. *Todavía no toca esta prueba.*
- La micra de la dimensión oscura ([2205.12293](https://arxiv.org/abs/2205.12293) ●) sigue sin explorar para una sola dimensión. Mejorar la balanza diez veces entraría en parte de esa zona, según 2510.18975.

**Qué descubrimiento la tumba.** Una *escalera*: primera corrección de 8/3 de la gravedad y luego 1/r³. Una sola desviación puede ser el dilatón, y no basta.

**No depende de los gluones.** Con «poco a toda distancia», R12542 y R13183 ya prohíben *cualquier* dimensión con primer peldaño por debajo de unos 2 · 10¹⁵ GeV, la sientan o no los gluones. Treinta micras son 3 · 10²⁶ veces más. De ahí salen dos cosas:

1. Un gluon pesado de dimensión escondida en el LHC también tumbaría la ley.
2. Las copias solo hacen falta si alguien ablanda «poco» y pide únicamente que sean flojas *nuestras* fuerzas. *Pero justo entonces la expansión en lazos deja de estar controlada dentro*, y el argumento de las copias pierde parte de su base. La versión segura es la de las dos palabras enteras.

## 5. Cerrada contra abierta (punto 4): cae

| Contraejemplo | ¿Hay hojas con cuerdas abiertas? | ¿Dimensión solo para la gravedad? | ¿Qué palabra rompe? |
|---|---|---|---|
| E8 × E8 fuerte, [Hořava y Witten](https://arxiv.org/abs/hep-th/9510209) | no en su forma heterótica | sí, la undécima | «poco» |
| Heterótica con cuatro direcciones grandes, a unos TeV | su *dual* sí | sí: dos de milímetros en la descripción dual, [hep-th/0102202](https://arxiv.org/abs/hep-th/0102202) ● | «poco» |
| Tipo II cerrada con un punto singular, [hep-th/9902055](https://arxiv.org/abs/hep-th/9902055) ● | no; la fuerza son hojas enrolladas | la fuerza vive en el punto, así que puede haberla (*idea*; el artículo no la necesita) | «poco»: ahí falla la expansión, dicen Seiberg y Witten |

**Lo que sí se sostiene:** la prueba separa «fuerzas y quarks son estados de una cuerda cerrada, débil en todas partes» de *todo lo demás*. En lo demás están las cuerdas abiertas, pero no solo ellas. Una cuerda abierta permite esa dimensión; no la exige.

*Luego no es la prueba de la primera palabra impuesta.* Es la prueba de las dos a la vez, y no dice cuál falló.

## 6. Energías separadas (punto 5)

**La copia J₋₁O, sola, no lo demuestra.** A nivel árbol, un continuo de copias del gravitón junto a un continuo de copias del gluon no contradice nada. Tampoco vale «continuo, luego el gluon no es normalizable». *Contraejemplo geométrico:* un espacio de volumen finito con una punta infinita tiene un modo constante normalizable **y** un continuo encima. Hace falta «poco», y R13141 lo usa bien.

**Prueba limpia.**

1. *Que la fuerza se sienta da un vacío de norma finita.* Sea |V⟩ el gluon, normalizable y de peso (1,0). Por unitariedad V(z) es holomorfo. Su producto V(z)V(0) tiene un término K/z², con K de peso 0, que conmuta con todo: un número. Si K = 0, entonces V₋₁ y V₁ se anulan, y también V₀ = [L₁, V₋₁]: nadie llevaría carga. Como la fuerza se siente, K ≠ 0 y V₁|V⟩ = K|0⟩. *El vacío es normalizable.* Supongo que la amplitud árbol de cuatro gluones es finita. `core-hyp` daba este paso por hecho.
2. *La producción es universal.* La identidad de Ward fija ⟨J J (J O)(J O′)⟩ a partir de ⟨O O′⟩. Dos gluones hacen una pareja de copias con la misma amplitud esté O donde esté.
3. *No se cancela.* Es una suma de probabilidades. En un continuo ⟨O_p O_q⟩ = δ(p − q), y al cuadrado aparece δ(0): la longitud infinita del tubo.
4. *Por unitariedad*, la corrección de un lazo es infinita. Contradice «poco». ∎

**Los contraejemplos temidos.**

| Caso | Qué pasa |
|---|---|
| Dilatón lineal, tubo entero | J existe y J₋₁O también, pero el vacío no es normalizable: la fuerza tiene intensidad cero |
| Tubo pegado a un interior compacto | la fuerza se siente, pero la intensidad crece tubo adentro: cae «poco» |
| Randall y Sundrum | no es un producto (sección 3) |

[Seiberg y Witten](https://arxiv.org/abs/hep-th/9903224) ● ya ligan ese continuo con el fallo de la teoría de perturbaciones, y dicen que bajar el acoplo no lo evita.

**Hipótesis que hay que escribir siempre:** producto «espacio × interior»; una fuerza de largo alcance con el gluon normalizable; primera corrección finita *a toda energía hasta la de la cuerda*.

*Aviso.* El color está confinado y nadie ve un gluon a gran distancia. **Se arregla:** el vacío normalizable se saca con el fotón, que sí se ve lejos. Es el mismo vacío para todas las fuerzas. Luego los pasos 2 a 4 se hacen con el color.

## 7. Fuerza nueva muy débil (punto 6): solo hipótesis

La cuenta es correcta: A · vol² ÷ 2²² = 8,8 · 10⁻¹¹ con A = 1/25 y vol² = 1/108. Añadir vectores cortos es lícito si se eligen sin meter a la materia en su espacio. Necesita:

1. Cargas izquierdas en una red fija, sin tamaños que las muevan.
2. Rango 22 y vectores de |p|² ≤ 2 que llenen la red.
3. La celda de M56, vol² ≥ 1/108. *No la he recalculado.*
4. Todo lo que rompe tiene |p|² ≤ 2. Un condensado de varios campos ya no: con uno solo de |p|² = 8, el suelo baja a 2 · 10⁻¹¹.
5. **Faltaba:** si hay una fuerza anómala, el axión universal también rompe, a lo largo del vector de anomalía t, que puede ser largo. Con |t|² = 1000, el suelo es 2 · 10⁻¹³. *Con supersimetría y D = 0 no añade nada*, porque t ya es combinación de los campos encendidos. Sin ella, hay que contarlo.
6. Fuerza sin masa, o rota solo por algo diminuto, y materia con proyección no nula.
7. Nivel árbol: una mezcla pequeña con el fotón por lazos queda fuera.
8. La conclusión sobre B − L no peligra por 4 ni 5: el satélite deja 9,6 · 10⁻⁵², muy por debajo.
9. Sí cae si falla 1.

## 8. ¿Quién lo dijo antes?

- **Antoniadis**, [hep-ph/0512182](https://arxiv.org/abs/hep-ph/0512182) ●: en la heterótica perturbativa «gravedad y fuerzas tienen el mismo origen», y M_P = M_s/g. Las dimensiones que sienten las fuerzas quedan del tamaño de la cuerda; las que solo siente la gravedad, libres, en cuerdas abiertas con hojas.
- **Antoniadis**, [hep-th/0102202](https://arxiv.org/abs/hep-th/0102202) ●: una dirección grande hace fuerte a la heterótica; ahí están los duales con dimensiones de milímetros.
- **Antoniadis, Arkani-Hamed, Dimopoulos y Dvali**, [hep-ph/9804398](https://arxiv.org/abs/hep-ph/9804398) (resumen): la dimensión solo para la gravedad, con cuerdas abiertas.
- **Montero, Vafa y Valenzuela**, 2205.12293 ●: con la materia en toda la dimensión oscura el acoplo sale demasiado pequeño; por eso la localizan y proponen teoría F. *Es nuestra frase, dicha por el otro lado.*

No he encontrado escrita la frase exacta «J₋₁O existe para cada copia». *No la presento como nueva:* es un paso estándar.

## 9. Correcciones y límites

- **R13180:** añadir «y los quarks», «a nivel árbol», y quitar «al revés también vale».
- **R13181:** 30 µm de radio; refuta la *conjunción*. Con «poco a toda distancia» sobra el dato del LHC.
- **R13141:** añadir la prueba del vacío normalizable y las tres hipótesis.
- **R13187:** añadir la hipótesis de la fuerza anómala.
- **Al encargo, punto 4:** la prueba no separa cerrada de abierta.
- *Lo que no he hecho:* no hay cálculo de un lazo en una cuerda nuestra. El 10 a 20 % viene de un modelo de campos. La prueba de la sección 6 es a mano. La masa de copias por encima de la de la cuerda no está estudiada. El límite del grupo HUST lo he visto solo citado y no lo uso.
- **Ejecutado:** `core_review3.py` entero y `ruff` sobre él. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13220 | Review of R13180: J_-1 O has norm k\|O\|^2 + \|J_1 O\|^2 for any inner operator, primary or not, in any sector; every graviton copy has a gluon and a photon copy when forces and quarks are perturbative closed-string states on a product of our space and the interior; the converse is false | symbolic, by hand, tree level; norm identity checked exactly for SU(2) |
| R13221 | The coupling of a quark to a gluon copy is its colour matrix times its coupling to the graviton copy, so copies felt by quarks through gravity can be made singly at colliders | symbolic, Ward identity, tree level |
| R13222 | Equal masses hold at tree level only: in a five-dimensional segment one loop raises the first gluon copy by about 13 to 22 per cent | numerical, formulas of hep-ph/0204342; field-theory model, not our string |
| R13223 | A ladder in gravity at micrometres refutes 'closed and weak at every distance' taken together; the limit today is a radius of 30 micrometres for the largest circular direction; seeing nothing confirms nothing | verdict, 2002.11761, 2510.18975; amends R13181 |
| R13224 | The test does not separate closed from open strings: strongly coupled heterotic strings have directions felt by gravity alone | literature, hep-th/9510209 (abstract), hep-th/0102202 |
| R13225 | Review of R13141: separate inner energies follow from the product form, a normalisable long-range force and a finite first correction; a felt force makes the inner vacuum normalisable; the copies J_-1 O alone do not exclude a continuum | symbolic, by hand |
| R13226 | With 'weak at every distance' any inner direction with a first rung below about 2e15 GeV is excluded whether or not gluons feel it, so a Kaluza-Klein gluon would refute the law too | verdict, uses R12542, R13183 |
| R13227 | Review of R13187: the floor 9e-11 also needs that no long anomaly vector breaks a charge; with D = 0 and supersymmetry it adds nothing, otherwise the floor falls as 1/\|t\|^2 | symbolic, by hand |

R13228 a R13239 quedan libres.

**Mapa.** Ley, paso 3: *vivo*, con una prueba experimental en marcha contra «cerrada y poco» juntas. Ninguna cuerda cambia de estado.

## 11. Siguiente paso

Corregir R13180, R13181, R13141 y R13187 al integrar, y usar solo la frase de la primera página. Después, *una* pregunta: ¿se puede deducir «poco a toda distancia» de algo observado, o al menos partirla? Ahora sostiene la prueba, los peldaños y el tope de tamaño.
