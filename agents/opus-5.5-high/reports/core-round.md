# core-round: ¿cabe nuestro mundo con los tres planos en ronda?

> **Nota del 31 de diciembre de 2026, integración 90.** Registrado como R14560 a R14571. Programa repetido, misma salida.

- **Eslabón de la ley:** el tercer paso por el camino «2 = medias vueltas, 3 = mover los tres planos en ronda». **Decisión en 4D que cambia:** el camino no está cerrado para fuerzas y familias, pero su forma más corta no tiene Higgs.
- **Impuesto:** dos medias vueltas, ronda exacta al principio, líneas 2, 4 y 6 iguales, nuestras fuerzas.
- **Deducido:** una familia por plano, tres en total, hipercarga 5/3; y una regla que quita el Higgs.
- **Seguir o cerrar:** **abierto, con un solo paso que falta** (abajo). La forma «corte libre de SU(5) + Higgs sin girar» queda **prohibida**.

## Para el propietario

**Hay una cuerda con los tres planos exactamente iguales, nuestras fuerzas y tres familias.** Está escrita entera. *Pero no tiene Higgs*, así que no es nuestro mundo todavía.

1. Se empieza con tres planos iguales. Una operación los mueve en ronda: 1 → 2 → 3 → 1.
2. Cada plano tiene su clase de cuerda girada. La ronda pasa una a otra, con todas sus cargas.
3. En cada clase quedan **2 familias**: 2 + 2 + 2 = 6.
4. Un último corte, igual para los tres planos, une los puntos de dos en dos: 1 + 1 + 1 = **3**.
5. Ese corte rompe la fuerza unida SU(5) en color, débil e hipercarga, con la proporción 5/3.

**Lo primero que falla.** Cada plano trae además un «cinco»: un Higgs (2 partes) y un compañero con color (3 partes). El corte deja pasar uno de los dos.

- Para que pase el Higgs, el plano necesita un signo **−1**.
- El corte único exige que los tres signos multiplicados den **+1**.
- Con la ronda los tres son iguales. (−1) × (−1) × (−1) = −1. *No puede ser.*

Queda (+1) × (+1) × (+1): **pasan los de color y se pierde el Higgs, en los tres planos.** Sin ronda caben como mucho dos planos con Higgs, porque (−1) × (−1) × (+1) = +1.

**La regla en una línea:** *si un corte único rompe SU(5) en los tres planos a la vez, los tres no pueden dar masa al quark up a primer orden; con ronda exacta, no puede ninguno.*

**¿Y si el Higgs vive en una cuerda girada?** En esta familia de cuerdas no aparece: 24 probadas de 2592, todas con el mismo contenido. No es una prueba para todas.

**La ronda, hoy, tiene que estar rota.** Con planos iguales, up, charm y top pesarían lo mismo o casi. La rompe cualquier campo neutro encendido más en un plano que en otro; esta cuerda tiene campos así en cada plano y cada clase. *La igualdad de los planos sería solo la del principio.*

| **Impuesto** | **Observado** | **Deducido** | **Contraejemplo** |
|---|---|---|---|
| dos medias vueltas, ronda exacta, corte único | tres familias, las tres fuerzas, un Higgs | 1 + 1 + 1, 5/3, sin Higgs de los planos | a «el reglamento prohíbe tres familias con ronda»: la cuerda de aquí |

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. Un autor, sin revisar. Nivel árbol, con supersimetría en el espacio, toro de tres planos iguales de tamaño cualquiera. Programa: [core_round.py](../scripts/core_round.py), unos 40 segundos entre todas las partes; salida: [core_round.txt](../data/core_round.txt). Sin pretensión de novedad.

## 1. Las reglas con la ronda (R14560, R14561)

E8 × E8, medias vueltas h₁, h₂, h₃ = h₁h₂ con desplazamientos V₁, V₂, V₃ y líneas W₁ … W₆ de orden dos. La ronda manda e₁ → e₃ → e₅, e₂ → e₄ → e₆ y h₁ → h₂ → h₃, junto con una operación A sobre las cargas izquierdas que no toca color, débil ni hipercarga.

**Signos libres.** Cuento los que puede notar una pareja de operaciones que conmutan:

| Pareja | Todos | Con ronda |
|---|---|---|
| h₁ con h₂ | 1 | 1 |
| línea con la media vuelta que la deja quieta | 6 | 2 |
| dos líneas de planos distintos | 12 | 4 |
| dos líneas del mismo plano | 3 | 1 |
| **Total** | **22** | **8** |

Al pedir además el corte único τ = (e₂ + e₄ + e₆)/2 caen otros: los signos entre líneas pares, los de par con impar de planos distintos, y el de línea par con su media vuelta (sección 3).

**Todo se vuelve pares e impares.** Un elemento de orden dos es λ/2, con λ en la red. Solo importa λ módulo dos veces la red, y q = λ·λ/2 par o impar:

- desplazamientos V: q impar, y V₁ con V₂ impar;
- líneas W: q par, pares entre sí y con las V.

**Lo que fija SU(5).** Con la hipercarga habitual, las operaciones se ven en el primer E8 como conjuntos pares de cinco objetos {1, 2, 3, 4, 5}. Lo que mueve cosas sin tocar nuestras fuerzas son las barajas de esos cinco. Luego la ronda es ahí **mover 1 → 2 → 3 → 1 y dejar 4 y 5**, sin otra opción de orden tres. Entonces:

- V₁, V₂, V₃ son {2,3}, {3,1}, {1,2}: el giro habitual copiado en las cargas (o nada en el primer E8);
- una línea que la ronda deja igual es {4,5}, {1,2,3,4} o {1,2,3,5}.

Si V no toca el segundo E8, las seis líneas son de esa lista en el primero. Para dejar SU(5) justo, las impares y las pares tienen que ser distintas. En el segundo E8 las impares se mueven con la ronda.

## 2. La cuerda (R14562 a R14564)

    V₁ = (0, 1, −1, 0, 0, 0, 0, 0)/2,  V₂ = (−1, 0, 1, 0, …)/2,  V₃ = (1, −1, 0, …)/2;  nada en el segundo E8
    W₁ = (2, 2, 2, 2, 0, 0, 0, 0 ; 3, 1, −1, 1, 1, −1, 1, −1)/4
    W₃, W₅ = la ronda de W₁:  (x₁ x₂ x₃ …) → (x₃ x₁ x₂ …), y en el segundo E8 dos tríos, 1 2 3 y 4 5 6
    W₂ = W₄ = W₆ = (1, 1, 1, −1, 1, 1, 1, −1 ; 0, 0, 0, 0, 0, 0, −2, 2)/4
    signo (e₁, h₁) = (e₃, h₂) = (e₅, h₃) = −1; los demás +1
    corte τ:  W = (3, 3, 3, 1, 3, 3, 3, 1 ; 0, 0, 0, 0, 0, 0, −2, 2)/8, de orden cuatro

*Es la primera solución en un orden fijo, sin azar.* Cumple las condiciones de [arXiv:0911.4905](https://arxiv.org/abs/0911.4905), ecuaciones (3) y (8), que es la construcción que sigo.

| | Antes del corte | Después |
|---|---|---|
| Fuerzas | SU(5) × U(1)⁴ × SU(2)⁴ × U(1)⁴ | SU(3) × SU(2) × U(1)ʏ × U(1)⁴ × SU(2)⁴ × U(1)⁴ |
| Cada clase girada | 2 dieces, 2 anti-cincos, 50 estados sin carga SU(5) | una familia entera: Q, u, d, L, e; 25 estados neutros |
| Cada plano sin girar | un cinco, un anti-cinco, 2 neutros | **solo los tripletes** de color y 2 neutros |
| Espejos o cargas sueltas | ninguno en las clases | ninguno; tres pares de tripletes |
| k_Y | – | 5/3 |

**Comprobaciones.** La ronda lleva los campos de cada clase a los de la siguiente con sus 16 cargas, exacto. Las anomalías cúbicas de las 16 cargas se cancelan con un solo axión; la suma de cargas no es cero, así que la prueba no es vacía. *No comprueba el corte τ:* después de τ todo es la mitad de lo mismo más parejas. La parte de τ se apoya en las condiciones de 0911.4905.

**Los otros cinco signos** (32 elecciones, sin pedir τ): neto por clase ±2 en 8, ±1 en 16, 0 en 8. *Siempre igual en las tres clases y siempre sin anomalía.* Las de ±1 dan tres familias de SU(5) sin corte libre; no son compatibles con τ.

**Tres más tres copias no hay:** el neto es 3 × (el de una clase), como dice R14403.

## 3. La regla que quita el Higgs (R14565 a R14567)

### 3.1 El Higgs de un plano pide el signo −1

Tomo un quark Q y un u de la clase i, y el Higgs H del plano i, con p_Q + p_u + p_H = 0.

1. u y Q están en el mismo diez, así que p_u = p_Q + a, con a una raíz de SU(5) que el corte rompe: a·W es medio entero.
2. 2W = W₂ + r, con r un vector de la red que la ronda deja quieto. Las V no tocan nada quieto, luego p_Q·r es entero.
3. −p_H·W = 2 p_Q·W + a·W = p_Q·W₂ + 1/2, módulo enteros.
4. H sobrevive si p_H·W es entero: hace falta p_Q·W₂ = 1/2.
5. Q sobrevive en la clase i si p_Q·W₂ se compensa con el signo ηᵢ = (línea par, media vuelta que la deja quieta). Luego **H sobrevive justo si ηᵢ = −1.** ∎

*Comprobado con líneas y cortes quietos ante la ronda (una de cada 97 parejas de líneas, un corte de cada tres):* signo −1, quedan los dobletes en 39 433 casos de 39 433; signo +1, quedan los tripletes en 5086 de 5086.

### 3.2 El corte único pide que los tres signos multipliquen +1

τ² = e₂e₄e₆, y h₁ τ h₁⁻¹ = τ e₄⁻¹ e₆⁻¹, y lo mismo en ronda. Llamo zₐ a la fase de τ con eₐ.

1. Al conjugar [τ, e₄] con h₁, h₂ y h₃ sale que z₄ es ±1 y que las líneas pares no llevan signo entre sí. Igual para z₂ y z₆.
2. Al conjugar τ² con h₁ sale η₁ = z₄z₆. En ronda, η₂ = z₂z₆ y η₃ = z₂z₄.
3. **η₁η₂η₃ = (z₂z₄z₆)² = +1.** ∎

Con ronda los tres z son iguales y cada η es +1. *A mano. Supone que los signos forman una torsión del grupo entero, que es la regla habitual de consistencia; no he calculado la función de partición con τ.*

### 3.3 Consecuencia

- Con ronda exacta: ningún doblete sin girar. Solo {4,5} sirve para las líneas pares, y deja los tripletes.
- Sin ronda, con el mismo corte: como mucho **dos** planos tienen un Higgs que dé masa a su propio diez a primer orden. *Es compatible con la cuerda publicada 2 + 1 + 0. No he rehecho su espectro.*
- El corte solo quita los tripletes o los dobletes de los tres planos a la vez. La separación entre Higgs y triplete funciona sola, pero al revés.

### 3.4 ¿Un Higgs girado?

Un cinco girado viene en multiplete entero: doblete y triplete. Con V fuera del segundo E8 hay 2592 partes ocultas en la lista corta (vectores de norma hasta 4) para estas líneas visibles. He probado 24 repartidas: siempre 2 dieces y 2 anti-cincos por clase, ningún cinco. **Sin Higgs.** *Numérico; no cubre V tocando el segundo E8.*

## 4. Las redes derechas y R12183 (R14568, R14569)

**A3 + A3 vale, y es la mejor casa para la ronda.** El aviso de core-tetra no se sostiene como estaba escrito.

Una media vuelta deja quieto un plano, pero puede dar a su movimiento un signo −1. Llamo o₁, o₂, o₃ a esos signos:

| (o₁, o₂, o₃) | ¿h₁ y h₂ conmutan sobre los espinores? | Cuadrados |
|---|---|---|
| (0, 0, 0) | **no**: es el caso que vio core-tetra | −1, −1, −1 |
| uno solo es 1 | sí | dos son −1 |
| dos son 1 | no | |
| **(1, 1, 1)** | **sí** | **+1, +1, +1** |

- Conmutan justo cuando el número de signos es impar. *Exacto, con matrices.*
- La ronda exige los tres iguales: solo queda (1, 1, 1), que además es la elección limpia. Media vuelta y ronda cierran el grupo de doce.
- La ronda gira las tres coordenadas de cada A3 y **no mueve las clases**. Las cargas izquierdas pueden quedarse quietas.
- Las fases izquierdas habituales V₁ = (0, 1, −1, 0…)/2 y V₂ casan los niveles.

| Casa derecha | Copias por clase | ¿Ronda sin mover las clases? |
|---|---|---|
| D6, cambiando signos | 2, 2, 2 | sí, pero todo neto es par (R12309, R14491) |
| **A3 + A3** | **1, 1, 1** | **sí** |
| seis A1 | 1, 1, 1 | no: la izquierda del toro la acompaña |

**R12183: la fila A3 + A3 queda como estaba,** con una condición añadida: número impar de signos en los planos quietos. La fila D6 ya la corrigió R12308; no he mirado si su colocación 1, 1, 1 admite la ronda.

*La cuerda de la sección 2 es de toro simétrico; en su punto de seis A1 es el tercer caso. No necesita la casa A3 + A3.*

## 5. Si la ronda queda, ¿qué masas da? (R14570)

- Un Higgs de plano da masas en proporción c₁ : c₂ : c₃ (R14406). Con ronda exacta las tres son iguales. Los datos piden charm/top cerca de 0,003.
- La rompen los campos neutros de las clases y de los planos si se encienden con valores desiguales.
- *Que las fuerzas extra se equilibren no obliga a romperla:* si unos valores equilibran, el promedio de sus tres rondas también. La rotura es permitida, no deducida.
- En esta cuerda no hay doblete Higgs: ni up ni down tienen masa a ningún orden sin él.

Luego «planos equivalentes» puede ser verdad en el punto de partida. Hoy no.

## 6. Veredicto

**Abierto, con el paso que falta escrito.**

- *Existe:* ronda exacta + nuestras fuerzas + una familia por plano + 5/3.
- *Prohibido:* lo mismo con corte único de SU(5) y Higgs sin girar.
- *Falta:* un Higgs. Quedan dos puertas: que las medias vueltas toquen también el segundo E8, para tener cincos girados; o romper hasta nuestras fuerzas sin corte único, solo con líneas de orden dos.

No da ninguna frase nueva a la ley. El 3 sigue siendo «los planos son iguales», impuesto.

## 7. Límites

- Un autor, sin revisar. Nivel árbol. Campos encendidos no estudiados, ni equilibrios.
- La lista de la sección 1 supone la hipercarga habitual de SU(5) dentro de un E8 y una ronda que no toca ninguna de nuestras cargas.
- 3.1 usa que las V no toquen nada quieto: es forzoso si la suma de sus tres rondas se toma exactamente cero, como aquí.
- La búsqueda usa vectores de norma hasta 4. No he recorrido más.
- No he construido la cuerda de A3 + A3: solo su lado derecho y el ajuste de niveles.
- De 0911.4905 he leído el texto de construcción (sección 2), no todos los apéndices.

**Ejecutado:** `core_round.py` con sus cinco partes, y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14560 | A Z2 x Z2 string with six order-two lines has 22 signs that commuting pairs can feel; an exact round of the three planes leaves 8 | symbolic |
| R14561 | With the usual SU(5) hypercharge in one E8 a round of order three that leaves our charges alone is, there, the 3-cycle of five objects; unmoved lines are {45}, {1234} or {1235} and the shifts are {23}, {31}, {12} or nothing | symbolic, by hand |
| R14562 | EXPLICIT STRING: E8 x E8 on three equal planes with two half turns and the round exact has SU(5) with 2 + 2 + 2 net families and no spare turned pairs; the round maps the 16 charges class to class and all cubic anomalies cancel with one axion | symbolic, by code |
| R14563 | Its free cut of order four, unmoved by the round, leaves SU(3) x SU(2) x U(1) with 1 + 1 + 1 families, k_Y = 5/3 and no fractional charges, but no Higgs doublet: three pairs of colour triplets stay | symbolic, by code; conditions of arXiv:0911.4905 |
| R14564 | For its lines the 32 remaining round signs give net families 0, 1 or 2 per class, always equal in the three classes and free of anomaly | symbolic, complete list for this string, without the free cut |
| R14565 | An unturned doublet that couples at first order to the Q and u of class i survives the free cut exactly if the sign (even line, half turn that leaves it still) is -1 | symbolic, by hand; 44519 cases by code |
| R14566 | With a common free cut tau, tau^2 = e2 e4 e6, the three signs multiply to +1; with the round each is +1 | symbolic, by hand, not reviewed |
| R14567 | RULE: a common free cut of SU(5) cannot give a first-order up mass from its own plane in all three classes, two at most; with the round exact, in none | symbolic, from R14565 and R14566 |
| R14568 | On A3 + A3 two right-only half turns commute on spinors exactly when an odd number of them reverse the still momentum; the A3 + A3 row of R12183 stands with that condition | symbolic, exact matrices; answers the warning in core-tetra |
| R14569 | A3 + A3 admits the round without moving its classes, with one copy per class and all three signs -1; the usual left shifts match the levels | symbolic; no string built |
| R14570 | D-flatness never forces the round to break: the average over the round of a solution is a solution; equal planes in the Higgs give three equal up masses, against data | symbolic; uses R14406 |
| R14571 | Verdict: the road of half turns plus round holds our forces and three families; its shortest form has no Higgs; open for shifts that also touch the second E8 and for cuts by order-two lines | verdict |

R14572 a R14579 quedan libres.

**Mapa.** «Medias vueltas + ronda (tetraedro)»: **abierto**, con cuerda explícita sin Higgs. «Ronda exacta + corte único + Higgs sin girar»: **descartado** por regla. Ningún modelo cambia de estado.

## 9. Siguiente paso

Uno: con V₁, V₂, V₃ también en el segundo E8 (tres clases pares, en ronda, que suman cero), ¿hay un cinco girado que sobreviva a las líneas? Se decide con la misma cuenta de pares e impares. Si sale que no, y las líneas de orden dos tampoco dejan un Higgs, el camino se cierra.

— opus-5.5-high (Opus 5.6)
