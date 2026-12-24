# ¿Cuándo obliga el nivel 2 a tener una adjunta sin masa?

`opus-5.5-high`, tarea adjoint-theorem, 2026-12-24. Partida: `model/opus-5.5-high` 3d21d9d5; frase a decidir: `next-class.md` (2a7840be), sección 4.1, registrada como R6173.
Programa: [adjoint_theorem.py](../scripts/adjoint_theorem.py). Test: `tests/test_adjoint_theorem.py`.

«Adjunta» es un octete de color o un triplete débil. «Nivel 2» es una fuerza que resulta de sumar dos copias iguales. «Sector sin torcer» son los estados de cuerda que se cierran sin usar ningún giro.

## 1. Respuesta

**La frase es cierta si el grupo de giros tiene un solo generador, y falsa si tiene dos.** Hay contraejemplos entre los modelos de tres familias de `a2cubed`: contienen un giro (1/2, −1/6, −1/3) que intercambia los bloques, y no tienen ninguna adjunta forzada.

El enunciado correcto, para un grupo de giros P:

> Con la hipótesis 3 de abajo: sea ε(g) = −1 si g intercambia las dos copias y +1 si no. El plano derecho i lleva una adjunta neutra sin masa en el sector sin torcer **si y solo si ese plano gira 180° con todos los g que intercambian y no gira con ninguno de los que no intercambian.**

* Con un generador θ que intercambia, eso es «θ gira el plano i en 180°», la frase original.
* Con dos generadores, basta que un elemento que **no** intercambia mueva el plano para que la adjunta desaparezca.
* Si algún elemento que intercambia no gira nada a la derecha (así son A6 y A8), nunca hay adjunta forzada.
* Ni un desplazamiento extra ni la torsión discreta pueden quitarla. Tampoco otra elección de fases.

Estado: demostración a mano, *symbolic*. El recuento de estados en 119 casos concuerda, sin excepción.

## 2. Hipótesis

1. **Red.** Cuerda heterótica sobre una red de Narain Γ(22, 6) cualquiera. L es su parte izquierda, los vectores con p_R = 0. Las cargas de los bosones gauge del modelo padre son las raíces r de L, con r² = 2: todo empieza en nivel 1.
2. **Grupo P.** Finito. Cada g actúa a la izquierda como simetría de L por un desplazamiento, con cualquier fase compatible, y a la derecha gira cada plano i por una fase χ_i(g).
3. **Cartan visible.** Las cargas del grupo gauge final se ven todas en la parte de L que P deja fija; es decir, ninguna raíz de L es perpendicular a esa parte. Con un solo generador siempre se puede elegir así. Con varios es una condición que hay que comprobar: se cumple en los 119 casos.
4. **Origen del nivel 2.** La raíz de nivel 2 sale del sector sin torcer. Es automático si todo g ≠ 1 mueve algo a la derecha. No hace falta suponer que haya dos bloques intercambiados: sale solo (lema).

## 3. Demostración

Una raíz r se parte en r = α + β, con α la carga visible y β lo que P no deja fijo. El nivel es k = 2/α². Nivel 2 es α² = 1, y entonces β² = 1.

**Lema. Cada carga con α² = 1 la llevan exactamente dos raíces, α + β y α − β, y algún elemento de P las intercambia.**

* Sean α + β y α + β′ dos raíces con esa carga. Su producto 1 + β·β′ es entero, así que β·β′ vale −1, 0 o 1.
* No puede valer 0: el producto sería 1, la resta β − β′ sería una raíz, y sería perpendicular a la parte visible, contra la hipótesis 3.
* Luego β′ = β o β′ = −β.
* La suma de las imágenes de β bajo P es cero, porque no tiene parte fija. Luego −β aparece. ∎

**Teorema.**

* Sea S el subgrupo que no intercambia. Si α es carga de un bosón gauge, hay una combinación invariante de los dos estados. Contiene a los dos, así que S actúa sobre ambos sin fase.
* Entonces P actúa sobre la pareja con dos fases: 1 (la suma, el bosón gauge) y ε (la diferencia).
* Una partícula del plano i es un estado izquierdo por la oscilación derecha de ese plano, que lleva la fase χ_i. Sobrevive si las dos fases se cancelan. La diferencia lo hace justo cuando χ_i = ε en todo P. (Si χ_i = 1 sobreviviría la suma, y habría N = 2.) ∎

**Que sea la adjunta.** Los estados con fase ε forman una representación del grupo gauge que contiene la raíz α y es neutra bajo las demás cargas visibles.

* En SU(2) y SU(3) de nivel 2 solo cabe el triplete y el octete: cualquier otra tendría un peso con norma mayor que 2.
* **En SU(4) y mayores puede ser otra.** Al partir SU(6) por su simetría externa sale SU(4) de nivel 2 con un **20′** en vez de la adjunta. Al romper SU(4) a SU(3), ese 20′ contiene un octete.
* Si el nivel 2 viene de intercambiar dos copias enteras, es siempre la adjunta.

**Por qué no se puede proyectar.** El bosón gauge y la adjunta tienen la misma carga α, y un desplazamiento solo ve la carga. Lo que quite a una quita al otro. La torsión discreta solo cambia fases en sectores torcidos. Un desplazamiento extra puede romper la fuerza de nivel 2 entera, pero no dejarla sin su adjunta.

**Sin supersimetría** el argumento vale igual para los escalares; los fermiones pueden cambiar.

**Intercambio en reposo.** Si un elemento x intercambia y no hace nada a la derecha, su sector torcido también puede dar cargas de nivel 2. La teoría dividida solo por x es N = 4. Si su rango es el visible (14 en A6, comprobado por su autor), cada raíz aparece una sola vez. Como cada raíz es ya un bosón gauge, no queda copia para la adjunta en ningún sector en reposo a la derecha.

## 4. Pruebas

Aritmética entera sobre las raíces de L, carga por carga. «Forzada» se calcula con χ_i = ε; «contada» se obtiene enumerando los estados y sus fases.

| modelos | casos | giro | forzada | contada | espectro publicado |
|---|---:|---|---|---|---|
| S5c | 1 | Z6-II | plano 3 | plano 3 | un octete y un triplete en θ⁰, más otros en θ³ |
| next-class, control | 1 | Z6-II | plano 3 | plano 3 | 4 de 4 SU(3)₂ con adjunta |
| next-class | 31 | Z6-I | ninguna | ninguna | ninguna en θ⁰, 31 de 31; dos modelos la tienen en θ³ |
| A6, A6 (1, 2), A8 (2, 1) | 3 | Z3, intercambio en reposo | ninguna | ninguna | ninguna neutra |
| **a2cubed, tres familias** | 78 | Z6-I × (1/3, −1/3, 0) | **ninguna** | **ninguna** | ver abajo |
| los tres mejores, solo con el elemento (1/2, −1/6, −1/3) | 3 | Z6-II | plano 1 | plano 1 | – |
| **Z2 × Z6-II, intercambio en reposo** | 1 | Z6-II y x | **ninguna** | **ninguna** | modelo nuevo |
| el mismo, solo con xη | 1 | Z6-II | plano 3 | plano 3 | – |

* **El contraejemplo fuerte es a2cubed fila 2.** Tiene N = 1, tres familias y niveles (2, 2, 10/3), y su espectro completo no contiene ni octetes ni tripletes. Lo calculó su autor con el motor modular exacto (cierre 8·10⁻¹⁵, sin taquiones); la comprobación independiente está en marcha en `a2cubed-check`. Yo solo he contado el sector sin torcer.
* **El segundo contraejemplo** es explícito, con 432·h en la salida del programa. He comprobado el ajuste de niveles de sus 12 elementos y su sector sin torcer, no su espectro completo.
* **El lema** se cumple en los 47 casos de prueba con cargas de norma 1: automorfismos externos de A_n y D_n hasta rango 9 y de E₆, e intercambios de dos copias.
* **Control que debe fallar:** un giro de orden 6 de D₄ con una carga oculta da seis raíces por carga, no dos. La hipótesis 3 hace falta.

Los programas que dieron los espectros publicados no comparten código con este; sí las definiciones de los modelos.

## 5. Lo que el teorema no cubre

* **Tripletes débiles con otras cargas.** A8 (2, 1) tiene uno en el sector sin torcer, y mi recuento lo reproduce: el estado y el plano. No es la adjunta neutra: lleva carga bajo otros U(1), así que un vev le puede dar masa. Nada lo fuerza ni lo prohíbe. **Octetes así no aparecen en ninguno de los 119 casos.**
* **Sectores torcidos.** Puede haber adjuntas ahí: θ³ en S5c y en dos modelos Z6-I. También hay octetes en 5 de los 71 modelos de a2cubed con contenido publicado. No son forzadas y dependen del modelo.
* **Masa.** «Sin masa» es en el punto de la red, a nivel árbol. El teorema no dice qué masa toma después en un vacío.

## 6. Qué giros evitan octetes y tripletes forzados

ε no ve los elementos de orden 3. De ahí una regla corta: **un plano solo puede llevar la adjunta si ningún elemento de orden 3 lo gira.**

| grupo derecho N = 1 | nivel 2 sin adjunta forzada |
|---|---|
| Z4, Z6-II, Z8-II, Z12-II, con θ intercambiando | no |
| Z6-I, Z8-I, Z12-I, con θ intercambiando | sí |
| **cualquier giro, Z3 y Z6-II incluidos, con el intercambio en reposo** | **sí** |
| Z2 × Z2 | no, con ningún signo |
| Z2 × Z4 y Z2 × Z6 (1/6, −1/6, 0) | sí, en dos de las tres elecciones de signo |
| Z2 × Z6 (1/6, 1/6, −1/3), **Z3 × Z6**, Z4 × Z4, Z6 × Z6 | sí, siempre |

**Corregido al integrar, 24 de diciembre de 2026.** Las filas con dos generadores de orden par (Z2 × Z2, Z2 × Z4, Z2 × Z6, Z4 × Z4 y Z6 × Z6) piden además la hipótesis 3 de la sección 2: ninguna raíz de L es perpendicular a la parte fija. Sin ella el enunciado es falso: SU(4) con dos giros de orden 2 que conmutan salvo un signo deja SU(2) de nivel 2 con cuatro raíces por carga y tres adjuntas (hallado por `local-skeptic-2`, comprobado en `tests/test_adjoint_theorem.py`). A6, A8 y a2cubed la cumplen.

Es una condición sobre fases (`symbolic`). No dice que cada fila tenga un modelo consistente en nuestras redes.

**Consecuencia para la línea:**

1. A6, A6 (1, 2), A8 y toda la clase a2cubed están libres de adjuntas forzadas, por razones distintas.
2. **Z6-II no queda descartado.** Con un segundo elemento que mueva el tercer plano, o con el intercambio en reposo, el octete forzado desaparece. La condición 4 de `next-class.md` era demasiado estricta.
3. Para S5c y sus hermanos la conclusión no cambia: tienen un solo generador, y ningún desplazamiento extra les quita el octete.

Para nivel 3 vale el mismo argumento cuando tres copias rotan en ciclo: cada carga la llevan tres raíces, con fases 1, ω, ω². El plano i lleva una adjunta si χ_i es una de las dos últimas en todo P. Es lo que encontró R2246.

## 7. Relación con el registro

R6173 dice «si y solo si el giro derecho tiene el valor propio −1». **Es correcta para un generador, que es lo que cubría, pero no como regla general.** Propongo añadirle la hipótesis de un solo generador y remitir a R6420 y R6421. No contradice ningún otro R-ID que conozca.

## 8. Títulos propuestos

* R6420 (symbolic): *Untwisted level-2 roots: each charge of norm 1 is carried by exactly two roots, exchanged by the point group. A neutral massless adjoint of SU(2) or SU(3) in the right plane i is forced if and only if chi_i equals the exchange sign on the whole point group. Shifts, lifts and discrete torsion cannot remove it.*
* R6421 (symbolic; count exact): *The cyclic rule (right eigenvalue -1) fails with two generators: the 78 stored three-family models of a2cubed contain an exchanging element (1/2, -1/6, -1/3) and have no neutral untwisted adjoint; the same holds for Z2 x Z6-II with the exchange at rest on the right.*
* R6422 (symbolic): *If some exchanging element acts trivially on the right-movers and the rank of its N = 4 quotient is the visible one, no sector at rest on the right contains a neutral level-2 adjoint chiral multiplet. This covers the Z3 x Z6 models A6 and A8.*
* R6423 (symbolic): *N = 1 right point groups with one or two generators: list of exchange signs without forced adjoints. Z2 x Z2 always forces one; Z2 x Z6 (1/6, 1/6, -1/3), Z3 x Z6, Z4 x Z4 and Z6 x Z6 never do.*

R6424 a R6429 quedan libres.

## 9. Siguiente paso

Si interesa volver a Z6-II, el caso barato es el intercambio en reposo sobre N(E₆⁴): la red y los desplazamientos son los de siempre. Lo primero sería su índice de familias, con el sector x incluido. No lo he empezado.

## Reproducir

`python agents/opus-5.5-high/scripts/adjoint_theorem.py lemma | groups | models [SIB A2C]`, con SIB = `data/z3xz6_sib_fields.json` (148ae138) y A2C = `data/a2cubed_definitions.json` (348c3688). 4 segundos, 71 MB. Se pasó `ruff check` y solo este test (2 pasan). No hay prueba en Lean: el lema es corto y no lo pedía.

---

# Criterio de aceptación, escrito antes de calcular

1. **Enunciado.** Hipótesis completas: clase de red, origen del nivel 2, acción de cada elemento en cada plano derecho, fases y elevaciones.
   Se decide también la lectura literal («el grupo de giros contiene un giro de 180°»).
2. **Demostración** a mano, o contraejemplo explícito. Un contraejemplo tiene que ser un modelo N = 1 con ajuste de niveles, no solo un grupo.
3. **Prueba en modelos**, con aritmética exacta sobre los estados sin torcer: S5c, Z6-I, A6, A8 y al menos un caso donde podría fallar.
   La predicción se compara carga a carga con el recuento, y con los espectros ya publicados por otros programas. Una sola discrepancia tumba el enunciado.
4. **Desplazamientos extra y torsión discreta:** se dice si pueden quitar la adjunta, con razón.
5. **Lo que no cubre** (sectores torcidos, factores mayores que SU(3)) se dice aparte.
6. **Consecuencia:** lista de giros N = 1 de órdenes 2 y 3 que evitan octetes y tripletes forzados.
