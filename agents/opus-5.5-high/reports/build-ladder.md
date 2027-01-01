# build-ladder: qué fuerza unida separa el top del bottom y del tau

*En curso. La sección A se escribe y se sube antes de contar.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18382 a R18389 y R18430 a R18439, solo propuestas. Un autor, sin lector.

## A. A mano, antes de contar

Notación: un *choque de primer orden* es fermión · fermión · Higgs. Su tamaño es g, sin factor pequeño. H_u da masa al top y al neutrino; H_d, al bottom y al tau. H_d* tiene las mismas cargas que H_u. *Mano*: en el árbol, un producto usa campos o conjugados, pero no mezcla.

### A1. Qué choque da cada masa

| fuerza visible | top | neutrino (Dirac) | bottom | tau |
|---|---|---|---|---|
| SU(4) × SU(2) × SU(2) | F · Fᶜ · Φ | el mismo | el mismo | el mismo |
| SU(3)³ | Q · Qᶜ · L₀ | L · L · L₀ | el del top | el del neutrino |
| SU(3) × SU(2) × SU(2) × U(1) | Q · Qᶜ · Φ | L · Lᶜ · Φ | el del top | el del neutrino |
| SU(5) × U(1) normal | 10 · 10 · 5 | 5b · 1 · 5 | 10 · 5b · 5b′ | el del bottom |
| SU(5) × U(1) volteada | 10 · 5b · 5b′ | el del top | 10 · 10 · 5 | 5b · 1 · 5 |
| SU(3) × SU(2) × U(1)s | Q u H_u | L ν H_u | Q d H_d | L e H_d |

`symbolic`: es contar qué lleva cada multiplete.

### A2. La tabla: qué es igual por fuerza

| fuerza | igual por fuerza | libre | ¿H_u y H_d en la misma caja? |
|---|---|---|---|
| SU(4) × SU(2) × SU(2) | top, bottom, tau, neutrino | nada | **sí** |
| SU(3)³ | top y bottom; tau y neutrino | quark frente a leptón | **sí** |
| SU(3) × SU(2)² × U(1) | top y bottom; tau y neutrino | quark frente a leptón | **sí** |
| SU(5) normal | bottom y tau | el top | no |
| SU(5) volteada | top y neutrino | bottom, tau | no |
| directa | nada | todo | no |

En las tres primeras hay una operación de la fuerza de la derecha que cambia u por d. Lleva H_u a H_d*. Mientras sea exacta, el Higgs ligero sale mitad y mitad (R18373) y el bottom pesa como el top. *No hay carga que lo arregle, porque las cargas conmutan con esa operación.* En las tres últimas, H_u y H_d son dos campos con cargas distintas y nada los iguala.

**Criterio, una línea: la fuerza visible no debe tener una SU(2) de la derecha que llegue viva muy por debajo de la escala de la cuerda.** `symbolic`, apoyado en R18373 (`heuristic`) para el Higgs ligero.

*Dos salidas dentro de las tres primeras.* (1) Romper la derecha a la escala de la cuerda: entonces es la fila "directa", pero las fuerzas de 9:0 y 10:0 piden 10¹² a 10¹⁴ GeV. (2) Cambiar d, y L, por primos pesados. En SU(3)³ cada familia trae su propio primo, así que ahí es natural; en SU(4) hacen falta a la vez un (6,1,1) y un (1,2,2) por familia.

*SU(5) normal:* no la cuento como base. Para romperla hace falta un 24, y a nivel uno no lo hay sin masa (`literature`, conocido; sin cita abierta aquí). Además da bottom = tau, y a 5 · 10¹⁷ GeV son 0,014 y 0,020.

*Qué puede dejar un solo paso de orden dos.* De SO(10): SU(4) × SU(2)² o SU(5) × U(1), esta última con las dos lecturas. SU(3)³ sale de E6 con orden tres, no dos. La directa pide que el giro haya cortado antes. `symbolic`

### A3. Un solo Higgs ligero

Digamos que es H_u. Con cualquier fuerza:

- el bottom a primer orden necesita H_d. Con H_u* está prohibido en el árbol, porque mezcla manos;
- así que "un top de primer orden y ningún bottom" **es automático si el Higgs ligero es H_u puro**. No hace falta suerte.

¿Puede ser H_d pesado? Sin supercompañeras no hay obstáculo de anomalías: un escalar no cuenta. Pero en el árbol hay una ley. Las masas de los escalares son las de la madre, |M|², con M la matriz H_u × H_d. Una fila sin masa trae una columna sin masa, salvo que haya más de unos que de otros. Y el exceso va al revés: las tres familias escalares de sobra traen tres L, que son del tipo H_d. Por tanto **H_d no pesa en el árbol más que H_u: la diferencia la hace el lazo.** `symbolic`, con D = F = 0

Eso basta. El Higgs ligero ya exige que el lazo anule una masa. Con

    masa²(H_u) = μ² − a = 0,   masa²(H_d) = μ² + b,   mezcla H_u H_d = δ

queda H_d pesado, con masa² = a + b, del tamaño de un lazo: 0,1 a 0,3 M_s. Y el Higgs ligero es

    H = H_u + θ H_d*,   θ = δ ÷ (a + b)

*La anulación de μ² − a es un ajuste, el de siempre. No lo explico.*

### A4. De dónde salen entonces el bottom y el tau: dos caminos

Datos a alta energía, sobre el top: bottom 0,014, tau 0,020.

**Camino 1: un lazo directo, Q · d · H_u*.** Cada estado que corre aporta 0,0023 como mucho. Hacen falta sumas de

    bottom: 0,014 ÷ 0,0023 = 6      tau: 0,020 ÷ 0,0023 = 9

¿Cuántos corren? Solo las fuerzas de SU(5) ya dan la mitad de la suma de los números de Casimir de las tres patas:

    bottom, 10 · 10 · 5:  (18/5 + 18/5 + 12/5) ÷ 2 = 4,8
    tau, 5b · 1 · 5:      (12/5 + 0 + 12/5) ÷ 2    = 2,4

Las U(1) y las fuerzas ocultas suman algo más, y luego vienen los choques. *Seis a nueve está al alcance, sin forzar.* Pero el color empuja al bottom por encima del tau, 2 a 1, y los datos dicen 0,7 a 1. **El tamaño sale; el orden, no.** `heuristic`: faltan los signos, y 0,0023 por estado puede ser tres veces menos.

**Camino 2: la mezcla θ.** H_d sí choca a primer orden con el bottom y el tau. Los choques de primer orden valen todos lo mismo, g. Entonces

    bottom ÷ top = tau ÷ top = θ

θ es un lazo dividido por otro lazo: *no lleva el 0,0023*. Lo que lo hace pequeño es que la mezcla H_u · H_d necesita campos de las dos manos que cuadren las cargas. Con dos campos de tamaño x, θ ≈ x² · N₁ ÷ N₂. Para 0,014 a 0,020 con N₁ ≈ N₂: **x = 0,12 a 0,14.** Con N₁ ÷ N₂ = 1/5, x = 0,3.

*Lectura.* El camino 2 da bottom = tau con un solo número, θ. Los datos, 0,7. Es el mejor de los dos, y da *una* relación: se equivoca en un 40 %, y el camino 1 corrige justo en unidades de 0,0023, pero hacia el lado malo si domina el color. `heuristic`

**Respuesta honesta a la pregunta: sí, está al alcance. El riesgo no es que bottom y tau salgan pequeños de más, sino grandes de más,** porque θ sin campos pequeños sería de orden 1.

La idea no es nueva. Dobrescu y Fox la usan con supercompañeras: H_d sin valor en el árbol y bottom y tau por lazos con H_u* (arXiv:1001.3147); y sin ellas, todas las masas salvo la del top por lazos (arXiv:0805.0822). `literature`. Lo nuestro es ver qué fuerza visible la permite en la cuerda.

### A5. El neutrino

En la volteada, el choque del top da también la masa de Dirac del neutrino: las tres son las de top, charm y up. El neutrino derecho vive en el 10, con los quarks. Su masa propia M sale de 10 · 10 · 10b · 10b, con los campos 10b que rompen SU(5), de tamaño v:

    M = v² · M_s        si el árbol lo permite: 10¹⁶ a 6 · 10¹⁶ GeV
    M = 0,0023 v² M_s   si solo el lazo:        3 · 10¹³ a 1,5 · 10¹⁴ GeV

con v = 0,14 a 0,3. Lo que piden los datos, con el top a 80 GeV a alta energía: 80² ÷ 0,05 eV = 1,3 · 10¹⁴ GeV. **Cae en el segundo renglón.** El segundo neutrino pide 0,28² ÷ 0,009 eV = 9 · 10⁹ GeV. `heuristic`

### A6. Qué voy a contar, fijado ahora

1. En las 444: qué fuerza visible deja cada una, y cuántas tienen SU(2) de la derecha.
2. En las 13 volteadas: por cada H_u con top de primer orden, qué H_d chocan a primer orden *con esa misma familia*, y si H_u · H_d está permitido en el árbol (μ), solo con las dos manos (θ pequeño) o nunca.
3. *Éxito:* una cuerda con un H_u que da un top, un H_d que da bottom y tau a la misma familia, y la mezcla prohibida a una sola mano. Cuento cuántas de cada cien lo hacen, para saber si es suerte.
4. La mejor: las tres matrices por cargas, con los campos que D = F = 0 deja.
