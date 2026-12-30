# core-fourhours: ¿el reloj que separa materia y antimateria tiene tres horas o cuatro?

> **Nota del 30 de diciembre de 2026, integración 88.** Registrado como R14200 a R14212. Programa repetido, misma salida. Releído por `core-review8` (misma línea): se mantiene. **Hipótesis añadidas:** en 2.4, la clase 0 no tiene materia con mano sin masa; sin ella falta el caso x + (−x) + 0 = 0. En 4.3, 6V está en N₀: la operación no dobla su orden por fases (R14265). El reloj de especie con tres horas es, en los quarks, el propio color (R14266). El siguiente paso, los fermiones extra y las familias de tres en tres, lo contesta `core-protonthree`.

- **Eslabón de la ley:** paso 3. **Decisión en 4D que cambia:** las masas observadas no eligen el tercio, y tampoco lo excluyen. El tercio sigue siendo una opción elegida.
- **Impuesto:** cuerda cerrada, y que *toda* la materia, incluidos los contrarios de las piezas derechas, lleve la misma hora.
- **Deducido:** si la hora es común, tras las masas quedan 4 horas como mucho; de un reloj de 3 no queda nada. Si no es común, el 3 vuelve.
- **Seguir o cerrar:** **se cierra** como elección entre 3 y 4. Queda una predicción condicional sobre el neutrino.

## Para el propietario

**La regla.** Cada partícula lleva una hora. En cada choque o masa, las horas suman cero.

**El argumento, por pasos.** Toda la materia lleva la hora x.

1. **Masa del up:** x + x + Higgs = 0.
2. **Masa del down,** con el mismo Higgs al revés: x + x − Higgs = 0.
3. **Sumo las dos:** el Higgs se va. Queda x + x + x + x = 0.
4. **Con cuatro horas** funciona: 1 + 1 + 1 + 1 = 4, que vuelve a 0. **Con tres**, 4 es 1: no funciona.

**¿Y con dos Higgs?** Al principio el tres cabe: 1 + 1 + 1 = 3, que vuelve a 0, con los dos Higgs en la hora 1. Pero al encenderse los dos, sus horas suman 2, no 0. El reloj de tres se para entero. *Dos Higgs permiten que naciera; no que siga vivo hoy.*

**Dónde falla como prueba.** «La misma hora para todo» es una suposición. Hay otra manera de contar:

| | Quark izquierdo | Contrario del quark derecho | Higgs |
|---|---|---|---|
| Reloj de la **mano** | 1 | 1 | 2 |
| Reloj de la **especie** | 1 | −1 | 0 |

El segundo cuenta quarks menos antiquarks. Vale con tres horas, con cinco o con las que sean. Todas las masas lo respetan, con un solo Higgs.

**Lo que mide un experimento.** Si el reloj de cuatro es exacto:

- El neutrino no es su propia antipartícula, y cada familia tiene 15 + 1 = 16 piezas. La que falta es un neutrino que no siente ninguna de nuestras fuerzas.
- **Nunca** se verá la desintegración doble beta sin neutrinos. Hoy: más de 3,8 × 10²⁶ años. LEGEND-1000 quiere llegar a 1,3 × 10²⁸.
- **Si se ve,** el reloj de cuatro queda en dos: solo el signo. Pero *tampoco* gana el tres: ningún reloj exacto separaría entonces neutrino de antineutrino.

No verla no prueba el cuatro: el tres también puede prohibirla.

**El giro (1, 1, −2)/6 no trae el reloj de cuatro.** Tres veces ese giro son medias vueltas en **dos** planos; el tercero da una vuelta entera. El cuatro pide media vuelta en los **tres**. Lo que separa la materia en ese giro es su parte de tres.

**Para la ley.** 26 = 24 + 2 y 10 = 8 + 2 no cambian. 4 = 8 − 6 + 2 vale por los dos caminos. Los números 1/6, 1/72 y 1/144 son solo del camino del tercio: con medias vueltas no aparecen. No son falsos; ningún hecho observado los pide.

| **Impuesto** | **Observado** | **Deducido** | **Contraejemplo** |
|---|---|---|---|
| hora común a toda la materia | up, down y electrón con masa; quarks y neutrinos se mezclan | queda 1, 2 o 4 horas, nunca 3 | reloj de especie: tres horas y un Higgs |

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. Un autor, sin revisar. Programa: [core_fourhours.py](../scripts/core_fourhours.py) (4 segundos); salida: [core_fourhours.txt](../data/core_fourhours.txt).

## 1. Lo que ya estaba resuelto

1. **core-clocks (R14140-R14148, propuesto):** 4x = 0 con hora común; con un Higgs y clases no nulas, el primer reloj que cabe es el de cuatro. Rehecho aquí: mismas cuentas (0, 4, 24, 16 y 336).
2. **core-otherthree (R14100-R14108, propuesto):** con el tercio, toda materia con mano lleva resto de tres; en M56 se borra.
3. **core-halves (R12180, R12189, R12190):** el paso a 4 tiene dos caminos, un tercio o dos medias vueltas. Con medias vueltas nunca salen 1/72 ni 1/144.
4. **R11161 y su nota, R11825:** media vuelta en tres planos tiene orden cuatro sobre los espinores y separa las manos.
5. **R11163:** dos medias vueltas escapan de la regla por fases de cuarto.
6. **core-second2, core-classes:** leídos en su cabecera; no cambian lo de aquí.
7. **Conocido:** los fermiones llevan carga 1 módulo 4 bajo X = 5(B − L) − 4Y; es el centro de Spin(10). Con esa simetría, el número de fermiones debe ser múltiplo de 16 ([arXiv:1808.00009](https://arxiv.org/abs/1808.00009), §4.3 y tabla 2, leídas). Allí mismo se dice que la masa de Majorana la rompe y se sugiere una rotación de media vuelta interna. **Nada de esto es nuevo.**

## 2. Las hipótesis, una a una

Piezas zurdas: q, uᶜ, dᶜ, l, eᶜ y un doblete h. Masas: q + uᶜ + h = 0; q + dᶜ − h = 0; l + eᶜ − h = 0.

### 2.1 Un solo Higgs (R14200)

| Reloj | A: cada hora distinta de su contraria | B: A y Higgs ≠ 0 | C: B y todas iguales | B y sin choque con la fuerza débil | De esas, iguales |
|---|---|---|---|---|---|
| 3 | **4** | 0 | 0 | 0 | 0 |
| 4 | 8 | 4 | 2 | 2 | **2** |
| 5 | 40 | 24 | 0 | 4 | 0 |
| 6 | 32 | 16 | 0 | 8 | 0 |
| 8 | 136 | 100 | 2 | 22 | 2 |
| 3 × 3 | 400 | **336** | 0 | 336 | 0 |

- **A es lo que pide la mano.** Con A basta el tres.
- **B es de cuerda, no de observación:** con la izquierda sin girar, la clase 0 tiene cargas de fuerza. Un Higgs en ella sería compañero de un vector con sus mismas cargas. B elimina el tres suelto, pero no el 3 × 3. Y con giro derecho de un tercio hay al menos 27 clases, nunca un tres suelto (R14103).
- **C es la suposición del argumento.** Las dos soluciones de 8 son el reloj de 4 escrito dentro del de 8.
- **La fuerza débil** exige 3(3q + l) = 0 con tres familias (instantones). En el reloj de cuatro **solo sobreviven las uniformes**. Ahí la hora común se deduce de B y de esta condición. *Hipótesis: ningún otro doblete débil contribuye.*

### 2.2 ¿Misma hora en las tres familias? No es una suposición (R14201)

La fuerza débil une cada quark up con cada quark down: las nueve mezclas medidas son distintas de cero. Con un reloj exacto, todos los up comparten hora y todos los down también. Pasa igual con los leptones por la mezcla de neutrinos.

Tras las masas, un reloj exacto solo puede contar dos cosas: el número de quarks y el de leptones (más la carga eléctrica y el color, ya conocidos). El argumento del 4x elige una combinación: **B − L módulo 4**.

### 2.3 Dos Higgs (R14202)

Hu = Hd = −2x. Al encenderse los dos, una rotación de hipercarga compensa uno pero no el otro, salvo si Hu + Hd = 0. Quedan los elementos k con 4k = 0:

| Reloj inicial | 3 | 4 | 5 | 6 | 8 | 9 | 12 |
|---|---|---|---|---|---|---|---|
| Horas que quedan en la materia | 1 | 4 | 1 | 2 | 4 | 1 | 4 |

**Regla:** queda el máximo común divisor de 4 y n. *No depende de cuántos Higgs haya.* Es el enunciado limpio del argumento.

**¿Hasta qué energía puede vivir el tres uniforme?** El término Hu Hd suma 2 y está prohibido. (Hu Hd)² suma 4, que es 1, también. Dos salidas:

- *Solo dos Higgs:* aparece una simetría continua accidental y un axión ligero de escala electrodébil. Está excluido por laboratorio ([arXiv:2003.01100](https://arxiv.org/abs/2003.01100), pasaje leído). El primer término que lo evita, (Hu Hd)³, tiene dimensión 6: a la escala de la cuerda no basta; a pocos TeV quizá sí.
- *Con un campo neutro S de hora 1:* S Hu Hd suma 3 y vale. Es el NMSSM conocido, con su Z3. Si ese tres se rompe a la escala electrodébil deja paredes en el universo, incompatibles con lo observado salvo términos que lo rompan ([hep-ph/9506359](https://arxiv.org/abs/hep-ph/9506359), leído). Si S se enciende a la escala de la cuerda y antes de la expansión inicial, no hay problema.

Luego el tres uniforme pide romperse **por encima** de la escala electrodébil. M56 hace justo eso.

### 2.4 Lo que dice la cuerda del tercio (R14203)

Con 27 clases, un término de tres campos no sale de su línea (R11244). Sus horas son x, −x o 0 y suman 0: las tres son x.

1. Q, u y Hu comparten línea y hora.
2. Q, d y Hd también.
3. Luego Hu = Hd = x. **Ahí la hora común está deducida,** y Hd *no* es el contrario de Hu.
4. Un único Higgs ligero, mezcla de Hu y Hd†, pide encender un S de hora x.
5. Al encender las masas de esa familia, su cuenta de tres se borra entera. ∎

*Hipótesis:* las dos masas son directas, de tres campos. Explica en parte lo visto en M56, cuya línea C tiene las cinco piezas y los dos Higgs.

Con 243 clases no está cerrado. Los campos de materia tienen c = 1 y c se conserva de tres en tres (R12032). Entonces c(Hu) + c(Hd) = 2: tampoco ahí Hd es el contrario de Hu. Puede quedar *algún* otro resto; no lo he buscado.

## 3. Qué pide un reloj exacto

### 3.1 Número de fermiones (R14204)

| | Condición | Con tres familias de 15 |
|---|---|---|
| Cuatro horas, común | total múltiplo de 16 | 45 no vale: faltan 3, un neutrino por familia |
| Tres horas, común | total múltiplo de 9, y 4N múltiplo de 3 | 45 = 9 × 5 vale; pide **N múltiplo de 3** |

- **El cuatro explica 16 = 15 + 1, pero no el tres de las familias.** Cualquier N sirve.
- **El tres va con familias de tres en tres, pero no con 16 piezas:** 48 no es múltiplo de 9. *Es un acierto a favor del tres, condicionado:* sin fermiones extra con hora. En una cuerda los hay. Con E6 cada familia trae 27, y vale cualquier N.
- Los 3 que faltan pueden ser otros sectores que compensen, no solo neutrinos. No predice su masa.

Las condiciones: ecuación (4.10) y §4.3 de [arXiv:1808.00009](https://arxiv.org/abs/1808.00009); la del tres, también en [arXiv:1808.02881](https://arxiv.org/abs/1808.02881), ecuación (1.2).

### 3.2 Lo medible (R14205, R14206)

*Hipótesis de la columna del cuatro:* reloj uniforme, exacto hoy, abeliano, sin otra partícula ligera que lo cambie.

| Proceso | Cuatro horas (B − L módulo 4) | Tres horas de leptones | Hoy |
|---|---|---|---|
| Doble beta sin neutrinos, ΔL = 2 | prohibido | prohibido | > 3,8 × 10²⁶ años ([2406.11438](https://arxiv.org/abs/2406.11438)) |
| Neutrón ↔ antineutrón, ΔB = 2 | prohibido | permitido, salvo que B también se cuente | > 4,7 × 10⁸ s ([2012.02607](https://arxiv.org/abs/2012.02607)) |
| Protón → e⁺π⁰ | permitido | prohibido, salvo B − L | > 2,4 × 10³⁴ años ([2010.16098](https://arxiv.org/abs/2010.16098)) |
| Cuádruple beta, ΔL = 4 | permitido | prohibido | > 10²¹ años ([1705.08847](https://arxiv.org/abs/1705.08847)) |

- **Neutrino:** L L H H suma 2, prohibido. Dirac, con un acoplo de unas 10⁻¹² que *nada* explica aquí.
- **Majorana:** el valor que da la masa lleva hora 2. Parte el cuatro en dos y deja el signo de la materia, exacto.
- **Doble beta vista:** 2 × hora del neutrino = 0 para *todo* reloj exacto. Cae el cuatro, y también cualquier tres de leptones. Sobrevive un reloj solo de quarks.
- **Exceso de materia:** la leptogénesis con ΔL = 2 queda prohibida. No contradice lo observado: hay un mecanismo con neutrinos de Dirac y B − L conservado ([hep-ph/9907562](https://arxiv.org/abs/hep-ph/9907562), leído).
- **Lo único que separaría tres de cuatro de B − L:** el espín solo permite cambios pares. El cuatro admite un cambio de 4; el tres, de 6. La cuádruple beta es el proceso, y su vida esperada es larguísima ([1306.0580](https://arxiv.org/abs/1306.0580), leído). **No es medible pronto.**

*Es una predicción de la simetría, conocida, no de la ley 26 → 10 → 4.* La izquierda sin girar permite el reloj; no obliga a que siga exacto.

## 4. En qué cuerdas está

### 4.1 La hora que es la mano (R14207)

Pido un giro que dé **la misma** fase a los cuatro espinores de una mano, (+++), (+−−), (−+−) y (−−+). Las diferencias son sumas de dos ángulos: a + b, a + c y b + c deben ser enteros. Entonces 2a es entero, y los tres ángulos son 0 o los tres son 1/2. ∎

**Solo la media vuelta de los tres planos lee la mano directamente.** En sus estados sin girar, la hora común no se supone: es la mano. Con un solo tercio las fases son 0, 1/3, 1/3, 1/3: separa, pero no todas son iguales.

### 4.2 Cada giro (R14208)

| Giro | Fases de una mano | ¿Reloj de cuatro? |
|---|---|---|
| media vuelta, tres planos | 3/4 las cuatro | **sí**; rompe la supersimetría |
| (1, 1, −2)/4 | 0, 1/4, 1/4, 1/2 | sí, en la materia |
| dos medias vueltas de dos planos (NAHE) | solo signos sin girar; cuartos en las clases giradas | sí, por R12189 |
| tercio × media vuelta de tres planos | 3/4, 1/12, 1/12, 1/12 | sí, **los dos** |
| (1, 1, 1)/3 | 0, 1/3, 1/3, 1/3 | no |
| **(1, 1, −2)/6** | 0, 1/6, 1/6, 2/3 | **no** |

- **Con los dos relojes,** el de cuatro da 1 a los cuatro estados: dice «mano y fermión». El de tres da 0 a uno y 1 a los otros tres: separa un estado suelto de un trío. Para tener mano basta el cuatro.
- **Con supersimetría, ninguna potencia de un solo giro es la media vuelta de tres planos:** los ángulos suman un entero, y 1/2 + 1/2 + 1/2 no lo es. ∎ Comprobado hasta denominador 12.

### 4.3 El giro (1, 1, −2)/6, para Astra (R14209)

**Su cubo** es (1, 1, −2)/2. En los espinores vale 0, 1/2, 1/2, 0: orden **dos**, y las dos manos dan lo mismo. **Su cuadrado** es el tercio en los tres planos: 0, 1/3, 1/3, 1/3 en una mano y lo contrario en la otra.

**Las etiquetas izquierdas tampoco traen un cuatro.** *Hipótesis:* giro solo a la derecha, una operación, desplazamiento izquierdo V de orden seis.

1. Sea N₀ la red puramente izquierda antes del desplazamiento. Su número de clases divide a |det(1 − giro)| = 1 × 1 × 3 = 3. No tiene doses.
2. La red final es N = {p en N₀ con p·V entero}. En lo que toca al dos, N* = N₀ + λ/2, con λ en N₀.
3. λ está en N, porque λ·λ/2 es entero (N₀ es par). Y el doble de todo p de N₀ está en N.
4. Todo elemento de la parte de dos vuelve a cero en dos pasos. **No hay orden cuatro.** ∎

Coincide con las 1137 cuerdas de sexto de core-otherthree (órdenes 3 y 6) y con M56 (3, 6, 6). Las 129 cuerdas con materia de su lista `D6-4` dan orden 4 exacto.

**Un matiz.** Puede quedar un reloj de cuatro hecho con las *cargas* de fuera, como X módulo 4, si los valores encendidos lo respetan. No vendría del giro. En M56 solo queda una parte de orden dos.

### 4.4 Una consecuencia del reloj de la mano (R14210)

Si *todos* los fermiones llevan la hora de su mano, una pareja pesada necesita un valor neutro de hora 2, que parte el cuatro. Cuatro exacto significaría: **ningún fermión nuevo más pesado de lo que permite el Higgs**. *Límite:* solo lo pruebo en estados sin girar. Una clase girada puede traer la otra hora.

## 5. Qué le hace a la ley (R14211)

| Paso | Queda | Depende del camino |
|---|---|---|
| 24 + 2 | sí | – |
| 8 + 2 | sí | – |
| 8 − 6 + 2 | sí: hacen falta tres planos | tercio, media vuelta de tres, o dos medias vueltas |
| primera excitación 1/6 | solo con (1, 1, −2)/6 | con media vuelta, la energía es −1/8 + 3 × 1/8 = 1/4 |
| 1/72 + 1/144 | solo con el tercio y el sexto | con media vuelta salen 1/48 y 1/24 |
| 24 ÷ [(1 + 2) × (1 + 3)] | aritmética correcta | con cuatro horas, 24 ÷ [(1 + 2) × 2] = 4: es solo un techo |

La hora de cuatro ya contiene el signo del paso 2. Eso la hace más económica, no obligada. **El tercio necesita otra razón que la mano o las masas.** La coincidencia de §3.1 (familias de tres en tres) es condicional y no la doy como razón.

## 6. Veredicto

**Los dos se quedan.** La observación solo elige el cuatro si se supone una hora común y exacta hoy. Esa hora común es observable *indirectamente*: es B − L módulo 4. Hoy no hay dato que la confirme ni la excluya.

**Qué movería esto:**

- Doble beta sin neutrinos: cae el cuatro exacto. No sube el tres.
- Cuádruple beta sin la doble: apoya el cuatro.
- Un segundo Higgs: hace posible el origen del tres uniforme. No lo prueba.

## 7. Límites

- Un autor, sin revisar; pruebas a mano y listas exactas. Una familia y relojes abelianos.
- La condición débil de §2.1 supone que no hay más dobletes fermiónicos. No entro en compensación por campos de la cuerda (Green–Schwarz).
- Las 1137 y 129 cuerdas son salidas guardadas; no las he repetido.
- M1 gira la izquierda: §4.3 no se aplica.
- De los experimentos he leído solo los resúmenes. El valor de LEGEND-1000 es un objetivo ([2107.11462](https://arxiv.org/abs/2107.11462)).

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14200 | One Higgs: a clock of three hours is compatible with the up, down and electron masses if the Higgs has hour 0 (it counts species, not hand); with a non-zero Higgs hour none works for three, 4 for four, 336 for 3 x 3; adding the weak instanton condition leaves only the uniform solutions for four | symbolic, enumeration |
| R14201 | Observed quark and lepton mixing makes the hours equal in the three families, so an exact abelian clock today counts only B and L, besides electric charge and colour | symbolic, known |
| R14202 | A clock of n hours shared by all left-handed matter keeps gcd(4, n) hours once up and down quarks have mass, with one Higgs or two: three hours are lost, four are kept | symbolic, written proof |
| R14203 | With 27 classes, direct three-field up and down masses of one family force Q, u, d, Hu, Hd into one class x, so Hd is not the opposite of Hu, one light Higgs needs a singlet of class x, and the count of three of that family is erased by the masses | symbolic, rests on R11244 |
| R14204 | A shared exact clock of four needs 16 handed fermions per family up to multiples of 16 in all and any number of families; a shared clock of three needs a multiple of nine and, without extra fermions, families in multiples of three with 15 pieces each | literature conditions, applied |
| R14205 | CONDITIONAL PREDICTION: an exact shared clock of four (B - L modulo 4) forbids neutrinoless double beta decay and neutron-antineutron oscillation, allows p -> e pi0 and the quadruple decay, and makes the neutrino Dirac | symbolic, known, conditional |
| R14206 | Observing neutrinoless double beta decay would remove every exact abelian clock that tells neutrino from antineutrino, of three hours as well as of four; it would not favour the third | symbolic |
| R14207 | The only non-trivial turn with the same phase on the four right spinors of one hand is the half turn of the three planes | symbolic, written proof |
| R14208 | No power of a single supersymmetric turn is the half turn of the three planes; third and half turn of three planes together carry both clocks (3/4 on all, and 0,1,1,1 thirds) | symbolic |
| R14209 | The right-only turn (1,1,-2)/6 with a left shift of order six has no clock of four from the turn: its cube has order two on the spinors with equal phases for both hands, and the two-part of N*/N has exponent two; the hand is told by its order-three part | symbolic, written proof; 1137 stored strings and M56 agree |
| R14210 | If every fermion carries the hour of its hand, an exact clock of four allows no fermion mass without the Higgs | symbolic, only for unturned states |
| R14211 | 24 + 2, 8 + 2 and 8 - 6 + 2 do not depend on the choice; 1/6, 1/72 and 1/144 belong to the road of the third and no observed mass asks for them | symbolic, rests on R12180, R12190 |
| R14212 | Verdict: both clocks stay; observation chooses four only under the hypothesis of one shared hour, exact today | verdict |

R14213 a R14219 quedan libres. **Mapa:** ningún modelo cambia de estado.

## 9. Comprobaciones y siguiente paso

- Corrido: `core_fourhours.py` con sus cinco partes, y `ruff` sobre el archivo. Ni pytest ni Lean.
- **Siguiente paso, uno:** el tercio necesita una propiedad física que no sea la mano ni las masas. La única pista de aquí es «familias de tres en tres». Se decide a mano: ¿sigue pidiendo N múltiplo de 3 con los fermiones extra de una cuerda real, o los extra la vacían siempre, como hace E6?
