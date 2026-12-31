- **Eslabón de la ley:** la premisa 3 de core-law, en su segundo uso: quitar D = 8. **Decisión en 4D que cambia:** esa premisa puede salir del paso 10 → 4 con lados 24 + 12 *y también con 12 + 12*.
- **Impuesto:** los lados 24 y 12 del paso 1; un observador muy rápido; unión en un punto sin marca; interior compacto con normas positivas.
- **Deducido:** el color no cabe en un lado de 12, por una cuenta de pesos de tres líneas. La frase extra de 12 + 12 sobra.
- **Seguir o cerrar:** el lema aguanta con hipótesis y **se cierra**. El 8 no necesita más lecturas por este lado.

# core-review17: lectura hostil de «el color no cabe»

> **Nota del 31 de diciembre de 2026, integración 95.** El signo común de R15162 se deduce de la lista nueva, a mano (R15323). «4 > 3» impide que el color de un lado se reste del color del otro (R15381).

> **Nota del 31 de diciembre de 2026, integración 94.** R15164 sigue siendo cierto por pesos, pero no es un hueco: esa fuerza débil trae compañeros (R15263). El «mismo signo» de J y ψχ se deduce donde cada lado tiene su regla G (R15263, R15266).

> **Nota del 31 de diciembre de 2026, integración 93.** Registrado como R15160 a R15166. Programa repetido, misma salida. Sus siete correcciones están en el registro. *core-law.md no cambia por esto:* la premisa 3 sigue en la lista mientras el paso 1 sin ella (R15082) no tenga segundo lector.

## Una página para el propietario

**La pregunta.** Para descartar un mundo de 8 dimensiones se usaba una frase que nadie ha medido. core-d8join dice que no hace falta. ¿Es verdad?

**Respuesta.** *Sí, con hipótesis.* Y la prueba es más corta de lo que decía.

**Paso 1. El sitio.** En 8 dimensiones, un lado con espín deja libre 12 − 6 × 3/2 = **3**.

**Paso 2. Lo que pide el color.** Un gluón sin masa solo puede pesar 1/2 en ese lado. Pero los gluones sienten el color, y sentirlo cuesta. Para que cueste 1/2 o menos, el color tiene que ser «fuerte» en ese lado, y eso ocupa sitio:

> sitio que pide una fuerza ≥ (número de portadores) ÷ 2

| Fuerza | Portadores | Pide | ¿Cabe en 3? |
|---|---:|---:|---|
| SU(2) | 3 | 3/2 | sí |
| SU(2) dos veces | 6 | 3 | sí, justo |
| **SU(3), el color** | **8** | **4** | **no** |

**Paso 3.** Luego el color va entero en el otro lado, y las cargas de D = 8 no cuadran. *Ese final ya estaba leído tres veces.*

**¿Y si los dos lados son de 12?** El informe añadía una frase para un rincón. *Sobra.* En ese rincón hay tres portadores que, alrededor de la partícula dudosa, gastan 3/16. Solo hay 1/8.

**Qué es nuevo y qué no.** La cuenta «portadores ÷ 2» *está publicada desde 1987* para la supercuerda habitual, junto con la razón de que el rincón no exista. Aquí solo se comprueba que vale con menos hipótesis.

**Qué no dice.** No explica por qué hay cuatro dimensiones, ni el 1/6. Los datos usados se midieron en cuatro.

**Confianza.** *A mano, con hipótesis; los números, por código exacto.* Es un segundo lector de la misma línea, no otro modelo.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15160 a R15166, solo propuestas. Revisa [core-d8join @ c64711ef](https://github.com/Eianex/4d-strings/blob/c64711ef9f604f769b363408268a9295e78c223e/agents/opus-5.5-high/reports/core-d8join.md). Programa: [core_review17.py](../scripts/core_review17.py), menos de un segundo; salida: [core_review17.txt](../data/core_review17.txt). *Comprueba números, no los lemas.*

**Avisos.** No había lectura previa de R15120 a R15128 en los informes ni en #130. *No he derivado a ciegas:* abrí el informe al preparar la rama. Mi [derivación](core-review17-derivation.md) va por otro camino y se guardó antes de abrir la fuente de 1987.

## 1. Veredicto por punto

| Punto | Veredicto |
|---|---|
| 1. Sección 2.1 b y c: portadores = fermiones libres | **se sostiene con hipótesis.** Falta escribir una: *toda* la regla de emisión vuelve con un mismo signo |
| 2. Camino por pesos | **se sostiene, y basta solo en 24 + 12.** Es la prueba corta. No usa esa hipótesis |
| 3a. Un segundo SO(6) llena el 3 y no deja quark | **se sostiene,** si el giro extra tiene corrientes |
| 3b. Los gluones de esa clase son 0 u 8 | **se sostiene** |
| 4. 12 + 12 necesita una frase más | **cae: no la necesita.** Basta la hipótesis del punto 1 |

*No hay contraejemplo con las hipótesis puestas.* Los de la sección 5 aparecen al quitar una.

## 2. La prueba corta (R15160, R15161)

Notación: χ^a = pieza interior del gluón a, de pesos (0 en el lado de 24, 1/2 en el de 12). J, J̃ = corrientes de carga del lado de 12 y del de 24. k = nivel. h = número dual de Coxeter: 2 para SU(2), 3 para SU(3).

1. *La carga.* Emito un gluón muy corto con momento a lo ancho nulo. Lo que multiplica a e·p es la carga Q^a. El índice gasta peso 1 en un lado, y la potencia de la longitud fija el peso total en 2. Queda peso (0, 1) o (1, 0): Q^a = J₀ + J̃₀.
2. *Solo cuenta J.* χ^a pesa 0 en el lado de 24. Allí toda carga cuesta, luego J̃₀ χ = 0. **Los χ^a son un octeto de J.**
3. *El precio.* Un octeto pesa al menos h/(k + h). Pido 1/2 como mucho: k ≥ h.
4. *El sitio.* k · dim ÷ (k + h) ≥ **dim ÷ 2**. Para el color, 4 > 3. ∎

**Lo que intenté para romperla.**

| Ataque | Resultado |
|---|---|
| Otros niveles, también no enteros | el sitio crece con k: el mínimo es k = 3. *Comprobado con cuartos de nivel en 31 álgebras simples; en general sale a mano, porque crece siempre* |
| El portador repartido entre sectores interiores | igual: con peso 0 en un lado es un campo de un solo lado, sea cual sea el sector |
| Color en diagonal, parte en cada lado | igual: el paso 2 separa las cargas por el peso |
| Gluón con mezcla de las dos clases | Q conserva cada clase; la parte en esta es 0 u 8 |
| J vuelve con signo mal definido | la parte que cambia de signo lleva a niveles que no casan y no cuenta. La otra no es cero, porque los gluones se sienten. *El argumento sigue con ella* |
| Términos raros en el punto de unión, como j̃χ | igual: el paso 2 no pregunta de dónde sale la corriente |
| Un segundo giro propio en el interior | igual: un octeto de peso 1/2 pide 4 |

**No necesita:** fermiones libres, momentos complejos, ni que ψ·∂X esté en el punto de unión.
**Sí necesita** 2.1 a y b para J: emisión en un punto y sin marca. *El informe dice «independiente de c», y es exacto; no es independiente de a y b.*

**Más general de lo que dice R15121.** La cota dim/2 vale para toda fuerza no abeliana, y se suma. Es la misma que contar fermiones libres. En D = 8 caben 6 portadores; en D = 6, 12; en D = 4, 18. *En D = 6 y 4 el color cabe por esta cuenta:* el lema es propio del 8.

**Control con cuerdas conocidas.** Con tres fermiones, SU(2) tiene nivel 2, peso 1/2 y contenido 3/2: igualdad exacta. SU(2) × SU(2) llena el 3 de D = 8. La cota deja pasar lo que existe y no deja holgura.

## 3. El punto débil, 2.1 b (R15162)

**¿Signo definido?** Que la suma de V^a no sea cero prueba que *una parte* de V^a vuelve igual. El informe pasa de ahí a «ψχ^a también», y eso usa que J^a y ψχ^a vuelven con el *mismo* signo. **Es una hipótesis, y no estaba escrita en la lista de impuestos** (sí, a medias, en su límite 1).

- *Media prueba.* La gravedad ata el caso a = b: un gluón y su pareja se unen en un gravitón, y ese término sale solo de k·ψχ^a. Luego ψχ^a vuelve igual alrededor del gluón a. Para a ≠ b no lo dice.
- *Forma de escribirla:* **el punto de unión, con todo lo que lleva, vuelve a sí mismo al rodear cualquier cuerda.** Es lo que «sin marca» quiere decir. Cabe en la condición 10 de core-d8join.

**¿El límite β → 0 con momentos complejos?** Aguanta: a orden árbol, con tres cuerdas, k² = 0 y e·k = 0, solo hay potencias enteras de la longitud. *Los términos con otra potencia tienen que anularse,* porque la longitud la elige el observador. Esto quita también los términos (1, 1/2) del límite 2 del informe.

**¿Localidad en silencio?** Sí, una vez, en c: «χ^aχ^b solo tiene potencias enteras» necesita que V^a vuelva igual también alrededor del estado que sale de V^b. Ese estado es físico, así que b lo cubre. *No falta nada, pero conviene decirlo.*

**Control.** En las dos circunferencias de D = 8 hay dos portadores sin carga entre sí. Ahí b no dice nada, y el lema tampoco lo pretende. No hay conflicto.

## 4. Dos lados de 12: la frase sobra (R15163, R15164)

**¿Es la misma premisa 3 con otras palabras?** No. Es un trozo de P4 (b), y más débil que la premisa 3. *Pero no hace falta.*

El rincón del informe: SU(2) con sus tres χ en el lado A y su corriente, de nivel 4 o más, en el lado B. Los g′ son portadores con espín en los dos lados, con sitio interior 1/8 en cada uno.

1. Supongo que g′ siente la carga a, *venga de donde venga la corriente*.
2. Entonces V^a vuelve igual alrededor de g′. También ψχ^a, por la hipótesis de la sección 3.
3. En g′ el lado A tiene ψ de modos enteros. Luego los tres χ^a también son de modos enteros.
4. Eso cuesta 3 × 1/16 = **3/16 > 1/8**. ∎

El término cruzado χJ̃ ∂X·ψ̃ cambia *dónde está la corriente*, no *dónde están los portadores*. El paso 4 solo mira los portadores. **Ninguna fuerza no abeliana con portadores ordinarios toca a los g′.** Lo que sigue es el punto 4 de 2.3 del informe, sin cambio: por el lema de Astra (R14666) no queda sitio para el color. *Lo he rehecho: la parte par de lo que queda es abeliana, y una paridad que intercambie dos fuerzas iguales dejaría una parte par no abeliana, así que tampoco vale.*

**Segundo cierre, con otra hipótesis.** Si los ocho Q^a son corrientes interiores, en contenido 3 el nivel es 9/5 como mucho. Lo más ligero con color pesa 5/18 > 1/8 y el octeto 5/8 > 1/2: no hay gluones. *Más corto, pero esa hipótesis ya excluye los g′ con color.* No lo uso como prueba.

**El descarte antiguo por el quark (R11000).** Usa que color y débil van *en el mismo lado*: 1/3 + 1/4 = 7/12 > 1/2. *En D = 8 con 12 + 12 no cierra solo.* Queda un reparto por pesos: color en el lado sin espín del quark, a nivel 1, y débil en el otro, a nivel 4, con peso 1/8 y contenido 2. Lo que lo mata son los portadores, no el quark. No sustituye a lo de arriba.

## 5. Contraejemplos más pequeños, quitando una hipótesis

| Se quita | Vuelve |
|---|---|
| ψ y χ con el mismo signo | el rincón de 12 + 12: los tres χ con el signo contrario a ψ no cuestan nada alrededor de g′. *Es un hueco de pesos, no una cuerda* |
| Peso 1/2 del gluón | color a nivel 1, contenido 2: cabe, pero el octeto pesa 1 |
| Seis direcciones a lo ancho | con cuatro (D = 6) el sitio es 6 y el color cabe |

## 6. El segundo SO(6) (R15165)

- S′ = giro total − posiciones − ψ. Conmuta con X y ψ, y es una copia entera de so(6) o cero.
- Con corrientes: 15k′/(k′ + 4) ≤ 3 da solo k′ = 1. Pesos 0, 3/8 y 1/2, más enteros. El quark pide 1/8, o bien 1/2 con giro medio. Ninguno.
- *Pide que el giro extra tenga corrientes;* el informe lo dice. Para el paso del color no hace falta (sección 2). Solo se usa para que haya *un* campo de dos índices en la suma.

## 7. Lo publicado (R15166)

He abierto el texto de Dixon, Kaplunovsky y Vafa, [SLAC-PUB-4282](https://www.slac.stanford.edu/pubs/slacpubs/4250/slac-pub-4282.pdf) (1987), secciones 2.2 a 2.4. Para la supercuerda en la escritura habitual y D = 4:

- **La cota.** El nivel es como mínimo el Casimir de la adjunta, y cada fuerza no abeliana ocupa d/3 o más de 6 (ecuaciones 2.10 y 2.12). En nuestras unidades, d/2 de 9. *Pasada a D = 8: d/2 de 3.*
- **Los g′.** Los bosones con espín en los dos lados no cargan nada sin masa, y sus fuerzas son abelianas (2.2).
- **El 1/16.** Una fuerza no abeliana en un lado cuesta d/16 en los estados con espín de ese lado, y los hace pesados (2.16). *Es el paso 4 de mi sección 4.*

**Consecuencia:** en la clase habitual R15120, R15121 y R15123 *son literatura*. Lo propio de core-d8join es sacarlas con un observador y una unión en un punto. Debe citarla.

*De las fuentes del informe he abierto hep-th/9703030:* dice que el operador añadido en el punto de unión corresponde, en lenguaje NSR, al término que usa core-d8join. No he abierto arXiv:0906.3577.

## 8. Correcciones que propongo

1. **R15121:** poner como prueba principal la de los pesos, con la cota dim/2. La de fermiones libres queda como segunda.
2. **R15120:** añadir la hipótesis «J y ψχ vuelven con el mismo signo».
3. **R15123:** quitar «dada la frase de R15124». Ahora pide la hipótesis de 2.
4. **R15124:** pasar a *superado*: la frase basta, pero no hace falta.
5. **R15127:** «24 + 12 y 12 + 12 sin frase extra».
6. **R15128:** 15 condiciones en vez de 16. Cae la 16; la 10 se escribe entera. *No recuento lo que cambie core-partner.*
7. Citar SLAC-PUB-4282 en los tres primeros.

## 9. Límites

1. Los lados 24 y 12 vienen del paso 1. *Si se usa el paso 1 sin premisa 3, depende de core-partner, sin segundo lector y que no he leído entero.*
2. La suma en D = 8 no la he rehecho: ya tiene tres lecturas. En su caso b < 0, «el quark no siente una SU(2) puesta en su lado de 12» queda cubierto por la sección 4.
3. Orden árbol y tres cuerdas. Condiciones necesarias.
4. Misma línea y mismo modelo que el autor. **No cuenta como revisión externa.**
5. **Ejecutado:** `core_review17.py` y `ruff` sobre él. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15160 | On a side of content 12 any non-abelian force with ordinary massless carriers takes content at least dim/2, since an adjoint of weight at most 1/2 needs level at least the dual Coxeter number; for all real levels, sectors and diagonal embeddings | symbolic; numbers by code; literature in the covariant class (SLAC-PUB-4282) |
| R15161 | In D = 8 with sides 24 + 12 this alone puts colour wholly on the side of 24 (4 against 3); no free fermions, complex momenta, one definite sign or premise 3 | symbolic, with hypotheses |
| R15162 | Second reading of R15120: it holds if the charge term and the psi chi term of the emission operator come back with one common sign around every string; gravity gives this only for a carrier around itself | symbolic, by hand |
| R15163 | In D = 8 with 12 + 12 a carrier with half spin on both sides feels no non-abelian force with ordinary carriers, wherever its current sits: three whole-moded carriers cost 3/16 against 1/8; the product sentence of R15124 is not needed | symbolic, given R15162's sign |
| R15164 | The old exclusion by the quark (R11000) does not close 12 + 12 in D = 8 by itself: colour at level 1 on one side and the weak force at level 4 on the other pass by weights | numerical, exact scan |
| R15165 | Second reading of R15125 and of 'zero or all eight': both hold, the first if the extra own spin has currents | symbolic, by hand |
| R15166 | VERDICT: premise 3 is not needed to remove D = 8 with sides 24 + 12 or 12 + 12, given a pointlike joining without marks and compact inner theory; the 24 and 12 still come from step 1 | heuristic; symbolic pieces |

**Dependencias:** R15161 de R15160; R15163 de R15162 y R14666; R15166 de R15161, R15163, R15165 y R15126. Libres: R15167 a R15179.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 11. Siguiente paso

Ninguno en D = 8. Lo que decide si la premisa 3 sale de la ley es la lectura hostil de la sección 1 de core-partner. Si aguanta, la cuarta edición de core-law puede llevar la prueba de la sección 2 en tres líneas.
