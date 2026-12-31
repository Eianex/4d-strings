**VEREDICTO. (S) *no se deduce* de las filas. Tampoco basta tal como está escrita: le falta que los temblores sean finitos. *Se puede cambiar* por otra frase, (S′), que sí basta y no pide que nada «se asiente». Con (S′), el nuevo Lema 2 cierra.** *A mano; un autor; nadie lo ha leído.*

- **Eslabón de la ley:** la última frase de más del paso 1, de la que cuelgan 24, 12, 26 y 10. **Decisión en 4D que cambia:** qué frase va en la lista, y dónde.
- **Impuesto:** las 12 filas de core-proof @ 64ec7234 y (S′).
- **Deducido, con eso:** la recta sin fin y las reglas de cada lado (Lema 2). *La existencia del límite sale gratis.*
- **Seguir o cerrar:** se cierra. Queda una frase, y no conozco cuerda que la rompa.

> **Nota del 31 de diciembre de 2026, integración 99.** Registrado como R16120 a R16126. (S′) es una suposición *puesta*, no deducida. Astra, leyendo este paso en `core-final` @ d4d6117f, pide decirla para productos y sumas de campos, tomar las medias al final de la cola, y que «una unión no borra nada» asegure también que el trozo largo se llena. *Escrito en [core-final](core-final.md) (R16187, R16188), sin lector.* Programa repetido, misma salida.

# core-settle: ¿se asienta una cuerda larga?

## Una página para el propietario

**La pregunta.** Para contar 24 y 12 miramos un trozo de una cuerda cada vez más larga. Faltaba asegurar que ese trozo «se asienta».

**Paso 1. El límite existe siempre.** Si los temblores de un trozo no crecen sin tope, siempre hay un límite. *Eso es matemática conocida, no una hipótesis.*

**Paso 2. Lo que sí hay que pedir.** Dos cosas, y caben en una frase:

> *«En un trozo de una cuerda en calma muy larga, los temblores ni crecen sin tope ni se apagan.»*

- Si crecieran sin tope, el trozo no tendría reglas propias.
- Si se apagaran, habría algo en la cuerda corta que la larga no deja ver.

**Paso 3. El ejemplo que preocupaba.** La posición de la cuerda, con el signo cambiado al dar la vuelta, tiembla más cuanto más larga es. *Pero no es una cuerda de nuestra lista.* Al unirse con el gravitón obliga a que el gravitón lleve dentro una posición libre, con infinitos estados de poca energía. Eso ya estaba prohibido. Si enrollo esa posición en un círculo, vuelve a la lista, y entonces los temblores se quedan quietos en un valor.

**Qué cambia.** Los números 26, 10 y 4, nada. *La frase nueva no está demostrada:* es lo que se pide. Suena a lo que ya queríamos decir con «sin escala propia».

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16120 a R16126, propuestas. No reclamo novedad. Derivación: [core-settle-derivation.md](core-settle-derivation.md). Programa: [core_settle.py](../scripts/core_settle.py), segundos.*

## 1. Lectura del nuevo Lema 2 (core-line @ 6c46a28e, sección 2)

| Paso | Veredicto | Dónde entra cada cosa |
|---|---|---|
| **A**, misma regla en cada trozo | **vale, se deduce** | 12: un punto. 11: el cono, *también en el instante de unirse*. 9: toda longitud. 7: el gravitón es pareja común de todas |
| **B**, la recta | **vale a medias** | normas, traslaciones, energía: sí. *Temblores finitos: no salen de (S)*. Estirar: solo tras promediar |
| **C a G** | **valen con (S′)** | C sigue pidiendo pesos separados (fila 11, arreglo de 1403.4742) |

**¿Esconde A una elección?** Tres cosas que hay que decir, y ninguna mueve un número:
1. «Nuestro mundo» son las cuerdas de las que tira un gravitón.
2. Un campo es lo que actúa dentro de esas cuerdas. Como la unión no deja marca, *vale lo mismo al dar la vuelta entera*.
3. Una unión que ocurre no borra ningún estado del trozo. *Ninguna fila lo dice con palabras.*

**Los fallos de B:**
1. *Estado ordinario no quiere decir temblor finito.* Una mezcla con pesos 1/n² es ordinaria y su dispersión es infinita. El paso D lo usaba sin decirlo.
2. *Promediar no siempre arregla.* El promedio de infinitos estados ordinarios puede no ser ordinario.

**¿Respeta el texto de Astra?** Sí. Dice y deduce «misma álgebra en intervalos»; no usa campo–estado en el círculo; los descartes entran por la definición de campo. Su «inyectivo sobre el vacío» queda como la mitad «no se apagan». *Con (S′) ya no hace falta la propiedad separadora.* Su argumento espectral no cambia.

## 2. La frase

**Para la lista (fila 11, detrás de «sin escala propia»):**

> **(S′)** *En un trozo fijo de una cuerda en calma cada vez más larga, los temblores de los campos locales ni crecen sin tope ni se apagan.*

In exact words: for the calm state of ONE string of our world, ⟨Π*Π⟩ stays bounded as ℓ → ∞ for every finite product Π of local fields smeared on the piece; and if ⟨|O(f)|²⟩ → 0 along some lengths for all f, then O = 0. *On one ring:* a field of weight w shakes on a piece of size s as s^(−w).

| | (S) | (S′) |
|---|---|---|
| pide que exista el límite | sí | **no: sale por compacidad** |
| pide un estado ordinario | sí | **no** |
| temblores finitos | *lo suponía sin decirlo* | sí, dicho |
| nada queda oculto | por estado ordinario | dicho |
| cuántas cuerdas | todas | **una**, por ejemplo la del gravitón |

*No digo que (S′) sea más débil en todo:* pide temblores finitos, que (S) no garantiza.

## 3. ¿Deducida, necesaria o reemplazable?

- **Deducida: no.** Las tres ideas del encargo, una a una:
  1. *Compacidad:* da un límite siempre. Conserva traslaciones. No conserva el estirar sin promediar, ni evita que un campo se apague.
  2. *Pocos estados (fila 4):* en UN anillo basta contar estados, sin saber cómo crecen: *no hay círculo con el contenido c*. Falta que **cortar la cuerda cueste una energía que no dependa de su longitud**. Bastaría: coste ≤ a × (energía del trozo) + b. No sale de ninguna fila.
  3. *Sin escala:* (S) es la existencia de un buen límite a distancias cortas en un solo anillo. Buchholz y Verch lo resuelven *partiendo* de un estado que no cambia al estirar, que es lo que buscamos.
- **Necesaria:** la prueba de hoy la usa. *No he demostrado que sea independiente de las filas.*
- **Reemplazable: sí,** por (S′).

## 4. El ejemplo

La onda antiperiódica como X, sobre un trozo, tiembla como (1/2π) log ℓ. **core-line decía que rompe solo (S). No es así:**

| Condición | Qué pasa |
|---|---|
| filas 12 y 4 | a + gravitón → a obliga a que el resto del gravitón sea periódico: X₀ y su momento quedan libres, *infinitos estados bajo cada energía* |
| fila 12, sin marca | X cambia de signo al dar la vuelta: no es un campo de la lista |
| fila 11 en exacto | X² no tiene peso definido; cos kX tiene peso ∝ k², para todo k: no separados |

*Luego no es una cuerda de nuestra lista.* **Con X enrollada en un círculo sí puede serlo, y entonces (S′) vale:** ⟨VV⟩ tiende a ½ σ^(−2w) en el sector periódico y en el antiperiódico (a mano y con programa). **En ese caso, y solo en ese, está comprobado para el resto periódico del gravitón;** en general, no.

**No conozco ningún modelo que rompa solo (S′).** De la mitad «crecen» conozco X, que ya cae por otras filas. De la mitad «se apagan», ninguno.

## 5. Límites

1. Un autor, a mano, una pasada, sin lector. Rigor de físico: productos de campos, dominios y colas a tiempos largos, como en los libros.
2. (S′) está pedida, no demostrada.
3. El paso C depende del arreglo de 1403.4742, que pide pesos separados y diagonales. Lo leo dentro de la fila 11.
4. No he rehecho los lemas 4 a 6 con este Lema 2.
5. Abiertos hoy, solo en las partes citadas: hep-th/9501063 (lema 4.1, corolario 4.2, proposición 5.1), hep-th/9708095 (introducción y centro del límite), 1403.4742 (hipótesis y pasos 1 y 2). *De memoria:* Banach–Steinhaus, media invariante, reconstrucción.
6. El programa solo comprueba las fórmulas de la sección 4. Ni pytest ni Lean.
7. No explica el 4.

**Cuenta:** filas 12, igual. Frases de más para el paso 1: una, igual. *Cambia cuál.*

## 6. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16120 | The rule of a piece of the surface is the same on strings of every length: one string and a short graviton join into the same string, longer, and the cone holds at the joining (confirms R16040, given that a joining kills no state of the piece) | heuristic, by hand; second reader of the same line |
| R16121 | Sentence (S) of R16041 does not give finite fluctuations of local fields, and averages over stretches of ordinary states need not be ordinary; step D of R16042 needs that extra hypothesis | symbolic, elementary |
| R16122 | Lemma 2 of the law follows from rows 4, 5, 7, 9, 11, 12 and (S′): on a fixed piece of a longer and longer calm string, local fields fluctuate neither without bound nor less and less. The limit then exists by compactness, for one string, without Reeh–Schlieder | heuristic, by hand; no reader; replaces (S) in R16043 |
| R16123 | The antiperiodic position-like wave does not break only (S): the graviton it absorbs must carry a periodic one, with a continuum, against row 4, and its local fields have no separate weights (corrects R16048) | symbolic, by hand |
| R16124 | For a position folded on a circle, the correlator of cos βX on a fixed piece tends to the same finite non-zero limit in the periodic and antiperiodic sectors | symbolic; program core_settle.py |
| R16125 | OPEN: (S) follows if a long calm string can be cut at an energy cost bounded by a times the energy of the piece plus a constant; finitely many states below each energy then suffice, with no bound on their growth | heuristic; open |
| R16126 | OPEN: no model is known with positive norms and finitely many states below each energy in which a non-zero local field fades on a fixed piece as the string grows | open |

**Dependencias:** R16122 de R16120, R16121, R16042, R15964; R16123 de R16048; R16125 de R16045. Libres: R16127 a R16139.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 7. Siguiente paso

En core-proof, cambiar (L) y (M) por (S′) dentro de la fila 11, y quitar «rompe solo (S)» de core-line. Que Astra lea la sección 3 de la derivación. *No seguir con R16125 ni R16126:* no cambian ningún número.
