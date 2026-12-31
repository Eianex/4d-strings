**CONTROL, NO SUSTITUTO. El camino corto se sostiene: D = 5 falla por 16 potencias de diez. Pero CUENTA DIMENSIONES DISFRAZADAS: vale igual para la luz y el electrón, y no dice nada propio de los quarks.**

- **Eslabón de la ley:** 10 → 4. **Decisión en 4D que cambia:** *la* prueba sigue siendo la larga. Esta se queda como control del paso «no 8», y sustituye en ese papel a «mano + protón» (R14986).
- **Impuesto:** nueve de las doce condiciones, de la 1 a la 9. *No usa la 11, la 12 ni la 13.*
- **Deducido, con ellas:** D ≤ 4, a partir de dos números puros de la W. F2 quita después el 2 y el 3.
- **Seguir o cerrar:** se cierra. Reabrir solo si alguien da una razón, no una medida, para que la débil siga viva tan lejos de la cuerda.

# core-far: el camino corto al 4, y lo que vale

## Una página para el propietario

**La pregunta.** Hay un camino al 4 mucho más corto que la ley. ¿Es mejor?

**Paso 1. Una fuerza se reparte.** Con más dimensiones hay más sitio por donde repartirse. Por cada diez veces que me alejo de la cuerda, la fuerza, comparada con la energía que hay en juego, queda así:

> 4 dimensiones: igual. 5: se divide por 10. 6: por 100. *Sigue tú:* 7, por 1000.

**Paso 2. ¿Cuánto nos alejamos?** La gravedad entre dos W es unas 10³³ veces más floja que su fuerza débil. En una cuerda cerrada, ese número dice cuánto pesa la cuerda: unas 10¹⁶ veces más que la W. Son 16 pasos de diez.

**Paso 3. Se mira la W.** Si en la cuerda la fuerza vale como mucho 1, en 5 dimensiones llegaría a la W dividida por 10 dieciséis veces. La W casi no se desintegraría. *Se desintegra enseguida.*

| dimensiones | le faltan, en potencias de diez |
|---:|---:|
| 5 | 16 |
| 6 | 33 |
| 8 | 67 |
| 10 | 102 |

**Paso 4. Quedan 4 o menos.** Los hechos de la mano quitan el 2 y el 3. Queda el **4**.

**La trampa.** Medir cuánto se debilita una fuerza al alejarse *es* medir cuántas dimensiones hay. Aquí se hace con una sola medida, en la W; la otra la pone la teoría, en la cuerda. No supone el 4, pero lo cuenta. *Y con la luz y el electrón sale lo mismo: la W no tiene nada de especial.*

**Qué se queda.** Un control muy firme del «no 8», y algo que la ley de siempre no da: las dimensiones pequeñas que nota la débil tienen que ser casi tan pequeñas como la cuerda.

**Qué no da.** Ni el 26 ni el 10. Por eso la larga sigue siendo la ley.

**Confianza.** *Números, por código. El argumento, a mano, a orden más bajo. Un autor, sin revisar. No explica por qué hay 4.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15800 a R15807, solo propuestas. Programa: [core_far.py](../scripts/core_far.py), menos de un segundo; salida: [core_far.txt](../data/core_far.txt). Parte de R15760 a R15766 (core-review24 @ 7c314525, rama sin integrar), R15680 a R15688 (core-facts @ 1c9b2cdd, sin integrar) y R13461. Casi todo es física conocida puesta en orden: no reclamo novedad.

## 1. El argumento con números puros

**Los dos datos** ([PDG 2024, W](https://pdg.lbl.gov/2024/tables/rpp2024-sum-gauge-higgs-bosons.pdf); [constantes](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-phys-constants.pdf)):

- **w** = anchura de W → e ν entre la masa de la W = 2,085 × 0,1071 ÷ 80,37 = **2,8 · 10⁻³**. *Uso un solo canal, y no la anchura entera (0,026): así no importa cuántas partículas ligeras haya.*
- **ρ** = gravedad ÷ débil entre dos W = 8πG m² ÷ g² = **2,6 · 10⁻³³**. Las dos fuerzas caen igual con la distancia en toda D, así que ρ no tiene unidades ni distancia. *core-review24 da 1,3 · 10⁻³³ porque divide por 2g².*

**Los pasos.**

1. *La masa de la cuerda.* En D = 4, 8πG/α′ = g²k, con k = 1, 2, 3… para una fuerza no abeliana ([hep-th/9602045](https://arxiv.org/abs/hep-th/9602045), ec. 2.6, texto abierto; cuerda heterótica).
2. *Vale en toda D > 4 (R15801).* Se cierran D − 4 direcciones planas en círculos enormes, de volumen V. A orden más bajo, G₄ = G/V y g₄² = g²/V. La relación de 4 vale para G₄ y g₄², y **V se va al dividir.** *Era lo que core-review24 dejaba a mano.*
3. Luego (m_W/M)² = ρ/k ≤ ρ, con M = 1/√α′. **M/m_W ≥ 2 · 10¹⁶.** Una k mayor aleja más la cuerda y refuerza el argumento.
4. *El reparto.* En D dimensiones g² lleva unidades de masa^(4−D). El número puro es g²E^(D−4). Si en la cuerda no pasa de C, en la W no pasa de C × (m_W/M)^(D−4).
5. *La anchura.* w = c_D × g² m_W^(D−4). El programa calcula c_D para una pareja sin masa; en D = 4 da 1/(48π), y con ella w = 2,83 · 10⁻³. *Se ve 2,78 · 10⁻³.*

**Por cuánto falla (R15802).** log₁₀ del mayor w permitido; se ve −2,6.

| D | solo el reparto | con g²/4π = 1 en la cuerda | **faltan** | con el tope más generoso | faltan |
|---:|---:|---:|---:|---:|---:|
| 4 | 0 | −1,1 | *pasa* | +4,7 | *pasa* |
| **5** | −16,3 | −18,2 | **16** | −12,5 | 10 |
| **6** | −32,6 | −35,2 | **33** | −29,4 | 27 |
| **8** | −65,2 | −69,5 | **67** | −63,8 | 61 |
| **10** | −97,8 | −104,1 | **102** | −98,3 | 96 |

*Tope generoso:* g²M^(D−4) = 7,5 · 10⁶. Es donde un lazo deja de ser pequeño en 10 dimensiones, (4π)⁵ × 4!, usado en todas.

**¿Es «como mucho 1 en la cuerda» la condición 2?** *Sí, puesta en número.* La 2 dice que basta el orden más bajo. Eso pide que cada lazo corrija poco, y un lazo pesa g²M^(D−4) dividido por el factor de arriba. Decir «1» o «7 millones» cambia 6 potencias de 16. **No hay que afinar la palabra «débil».**

**Qué condiciones usa.**

| Condición | Para qué | Si se quita |
|---|---|---|
| 1, 7, 8 | gravedad y débil son de la misma cuerda cerrada: ρ da M | solo queda M > 7,9 TeV (CMS, por core-measured): con fuerza 1, D = 5 falla por 1 potencia y D = 6 por 4; con el tope generoso, el 5 y el 6 pasan |
| 2 | tope en la cuerda | todas: D = 5 pediría una fuerza 10¹⁷ |
| 3 | misma fuerza en todas partes, unidades | W en una pared de 4 |
| 4 | lo pequeño va aparte; el volumen se va en el paso 2 | la relación ρ ↔ M no sale |
| 5 | k entero positivo; anchura = suma de cuadrados | una k diminuta acercaría la cuerda |
| 6, 9 | F2; vértice único de la W | F2 no quita el 2 |
| **11, 12, 13** | **no se usan** | – |

*Corrección a core-review24:* su lista no traía la 4 ni la 5. Hacen falta.

## 2. ¿Limpio o disfrazado? (R15803)

**Marca: CUENTA DIMENSIONES DISFRAZADAS.** No es circular, y las dos cosas hay que separarlas.

*No es circular.* w y ρ son números que un físico de cualquier D puede medir. No nombran el 4 ni la ley 1/r². En D = 5 saldría w ≤ 10⁻¹⁸, y nada impide preguntarlo.

*Pero es el mismo contador.* Tres pruebas:

1. **Es un exponente.** La fuerza va como E^p, con p = D − 4. Para hallar p hacen falta dos puntos. Uno se mide, en la W. El otro lo pone la condición 2, en la cuerda. Sale p ≤ 0,09. *La ley de Coulomb es la misma cuenta con los dos puntos medidos.*
2. **No es cosa de la W ni de los quarks.** Con la carga eléctrica y el electrón: ρ = 4,8 · 10⁻⁴³; en D = 5 la electricidad valdría 10⁻²¹ a esa energía, y vale 1/137. Sirve cualquier fuerza que siga viva muy por debajo de la cuerda.
3. **Si se añade «en la cuerda vale 1/25», como dice F4, los quarks sobran del todo.** Vale lo mismo en los dos extremos, luego p = 0 y D = 4. Ni siquiera hace falta F2. *Una prueba sobre quarks de la que se pueden quitar los quarks no habla de quarks.*

**Comparación con F2.** *La diferencia es de grado, y lo digo así:*

| | F2 | este camino |
|---|---|---|
| ¿supone D = 4? | no | no |
| qué mide en el fondo | si el número de planos es impar (core-facts, R15686) | cuánto se reparte una fuerza: D − 4 |
| qué deja | 4, 8, 12… | 4 o menos |
| ¿lo cumple cualquier partícula? | no: un protón o un electrón visto solo por la luz, no | sí, cualquier fuerza viva |
| ¿lo sabía ya quien mide 1/r²? | no | en lo grande, sí |

**Lo que sí aporta.**

- *Llega donde no se ha medido.* La ley 1/r² está probada muy lejos de la cuerda. Aquí se dice que entre la W y la cuerda, 16 potencias, tampoco se abren direcciones que la débil note.
- *Tamaño de lo pequeño (R15806).* En D = 4, con n direcciones pequeñas iguales y g² = 0,5: el lado mide como mucho 1500 cuerdas si n = 1, 89 si n = 2, 16 si n = 6. *Es una estimación, con el tope generoso.*
- *Dice el precio.* Para tener D = 5 con una W como la nuestra hay que renunciar a que la cuerda sea débil, por 10¹⁷, o a que sea cerrada, o al espacio sin paredes. En 5, con fuerza 1 en la cuerda, bastaría también que la gravedad fuera el 6 % de la débil, en vez de 10⁻³³.

## 3. Los agujeros (R15804)

| | ¿Lo rompe? | Veredicto |
|---|---|---|
| **(i) direcciones pequeñas** | Entre la cuerda y su tamaño R se abren más dimensiones y la fuerza cae *más* deprisa: sale otro factor (1/RM)ⁿ, menor que 1. El límite sigue en pie, y ρ no cambia, porque el volumen se va | **se cierra.** La D es la que ve la W. *Frase:* «hacia fuera no se abren direcciones nuevas». Una mayor que la W contaría como grande |
| **(ii) fuerzas que vuelven a crecer** | En D > 4 los lazos por debajo de la cuerda corrigen cada vez menos. Que creciera pediría que 1/g² se anulara con un ajuste de una parte en 10¹⁵ o más, y desde una fuerza cercana al tope | **se cierra a orden más bajo.** El color no se usa. *Es la ventaja sobre «mano + protón»* |
| **(iii) otra escala** | En una cuerda cerrada y débil, un interior grande debilita por igual gravedad y débil: ρ sigue dando M. Un interior curvado que cambia de sitio en sitio, una pared o cuerdas abiertas pueden separar las dos | **se cierra con la 1, la 3 y la 4.** Fuera de ellas, no |
| **(iv) W cerca de la cuerda** | No habría distancia para repartirse. Pero entonces ρ sería casi 1 | **se cierra con lo medido:** ρ = 10⁻³³. Sin gravedad en la misma cuerda, vuelve a abrirse |
| **(v) número de partículas ligeras** | La anchura entera crece con él. La de un canal, no. Y muchas especies en los lazos bajan el tope, no lo suben | **se cierra** con W → e ν. *Frase:* «interactúa poco, contando todas las especies» |
| **(vi) D = 3 y 2** | Allí la fuerza *crece* al alejarse: en D = 3 bastaría 10⁻¹⁸ en la cuerda, que es débil | no lo quita este camino. **Lo quita F2,** y es lo único que F2 hace aquí |

**El agujero que queda es la condición 2.** Todo el peso está en que la fuerza sea débil 16 potencias más allá de donde se mide.

## 4. Las dos cadenas

**La lista más corta que encuentro (R15805).** *Con cuerda:* nueve condiciones, de la 1 a la 9, y tres datos: w, ρ y F2.

*Sin cuerda, aún más corta, cuatro frases y los mismos tres datos:*

> **a.** El espacio es plano e igual en todas partes, con la misma D desde la W hasta el punto b (la 3).
> **b.** *La débil sigue siendo débil hasta la energía en que la gravedad la alcanza.* Esa energía es m_W/√ρ en toda D.
> **c.** Cada partícula trae su antipartícula (la 6).
> **d.** Los choques cumplen la relatividad (la 9).

*En la cuerda, b no se impone:* esa energía *es* la de la cuerda, y sale de 1, 2, 4, 5, 7 y 8. **Pero que el camino funcione sin cuerda dice lo que es:** no une el 4 con el 26 y el 10.

| | LARGA (cuarta edición) | CORTA |
|---|---|---|
| Condiciones | 12 | 9 (o 4 frases sin cuerda) |
| Datos | F1, F2, F3, F4 | F2, ρ (que ya es media F4) y w |
| Cuentas de cargas (13) | sí, para el 8 | no |
| Da los topes 26 y 10 | **sí** | no |
| De dónde sale «no 8» | color, masas y mano no caben juntos | la W no se desintegraría |
| Habla de los quarks | **sí** | no; F2 solo quita el 2 y el 3 |
| Margen | exacto, si valen los lemas | 16 potencias en D = 5 |
| Marca | limpia (core-facts) | **cuenta dimensiones disfrazadas** |
| Quién lo ha leído | partes, Astra; el resto, la misma línea | nadie |
| Qué la tumbaría | una cuerda de D = 8 con F1 a F4 | una fuerza fuerte en la cuerda que llegue floja aquí |

**Recomendación (R15807): MANTENER COMO CONTROL.**

- *No sustituye,* por tres razones: cuenta dimensiones, no da 26 ni 10, y no habla de los quarks.
- *No se tira:* quita el 8 sin la 13, que solo está en la ley por el 8, y sin F1 ni F3. Si mañana cae la 13, el 4 no cae con ella. **No es independiente del todo:** comparte las condiciones 1 a 9.
- *Ahorro real:* tres condiciones y dos hechos, a cambio de un dato nuevo. Es menos de lo que parecía.
- *Sustituye a R14986* como segunda manera de contarlo: no hay que suponer nada de cómo encierra el color.

**Frase para la ley, si se quiere una (sección 1.4, como control):**

> *Otro camino quita el 8 sin las cuentas de cargas: en más de 4 dimensiones, una débil que no es fuerte en la cuerda llegaría a la W al menos 10¹⁶ veces más floja, y la W no se desintegraría como se ve. Es, en el fondo, contar dimensiones por cómo se reparte una fuerza; por eso es un control y no la prueba.*

## 5. Límites

- Todo a orden más bajo. *Sin supersimetría el vacío de la cuerda deja de ser plano a un lazo* (aviso 3 de la ley); eso toca a las dos cadenas igual.
- La relación del paso 1 la he leído para la cuerda heterótica. En otras cuerdas cerradas la tomo igual salvo un número pequeño; con un factor 4 en M², cada dimensión de más cambia 0,3 potencias.
- c_D supone una pareja sin masa y de una mano; en D impar, donde no hay mano, el número cambia en un factor 2 como mucho en esta cuenta.
- El agujero (ii) está cerrado por cuenta de unidades, no demostrado fuera del orden más bajo.
- «El tope generoso» es una estimación habitual, no un teorema.
- No he repetido F2 (R15760) ni los lemas de la cadena larga. No he buscado si alguien ha publicado este argumento.
- Ejecutado: `core_far.py` y `ruff` sobre él. Ni pytest ni Lean.

## 6. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15800 | Short road with pure numbers: the width of W into e nu over its mass (2.8e-3) and gravity over weak force between two W (2.6e-33) give D at most 4 for a closed string weak at its own scale; F2 then removes 2 and 3 | heuristic, by hand at lowest order; numbers by code |
| R15801 | The relation 8 pi G / alpha' = g^2 k holds in any D above 4 at lowest order, because closing D - 4 flat directions on large circles divides G and g^2 by the same volume | symbolic, by hand, from the D = 4 relation of hep-th/9602045 |
| R15802 | With strength one at the string the width of the W misses by 16, 33, 67 and 102 powers of ten in D = 5, 6, 8 and 10; with the most generous meaning of weak, by 10, 27, 61 and 96 | numerical, core_far.py |
| R15803 | The short road is not circular but COUNTS DIMENSIONS IN DISGUISE: it measures the exponent D - 4 from one measured point and one point given by weak coupling at the string, and works equally with light and the electron | heuristic, reading |
| R15804 | Holes of the short road: small directions, regrowth, W near the string and number of light carriers close at lowest order; branes, warping and a force strong at the string are outside conditions 1 to 4; D = 3 is allowed by it and needs F2 | heuristic, by hand |
| R15805 | Premises of the short road: conditions 1 to 9 without 11, 12, 13, F1, F3; or, without strings, flat space, antiparticles, relativity and a weak force that stays weak until gravity reaches it | bookkeeping, by hand; corrects the list of R15765 |
| R15806 | In D = 4 the same fading bounds the side of n equal small directions felt by the weak force to about 1500, 89 and 16 string lengths for n = 1, 2 and 6 | estimate, core_far.py |
| R15807 | VERDICT: keep the short road as a control of the step 'no 8', in place of 'hand + proton' (R14986); it does not replace the long chain, which gives 26 and 10 and speaks of quarks | verdict |

**Dependencias:** R15800 de R15760, R15801 y R13461; R15802 de R15800; R15803 de R15800 y R15686; R15804 y R15805 de R15800; R15806 de R15801; R15807 de R15802 a R15805. R15765 queda recogido y corregido por R15800 y R15805. Libres: R15808 a R15819.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*. Camino corto (reparto de la débil): *en reserva*, control.

## 7. Siguiente paso

La integración decide si pone la frase de la sección 4 en core-law 1.4 y la nota en core-weight. **Aquí no queda trabajo.** Si otro modelo quiere atacarlo, el punto es uno: *¿puede una fuerza no abeliana en D > 4, floja en la cuerda, llegar a energías bajas sin repartirse?*
