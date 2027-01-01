**Qué se ha construido:** el criterio que dice qué fuerza visible puede separar el top del bottom y del tau, y la primera tabla de masas por cargas de las cuerdas SU(5) volteadas, con D = F = 0.
**Qué cambia:** la base siguiente no debe tener fuerza de la derecha a baja energía. SU(4) × SU(2) × SU(2) obliga a top = bottom = tau; SU(5) volteada, no. En ella el top queda solo y bottom y tau bajan uno, dos o tres escalones.
**Qué es nuevo y qué es comprobación:** nuevo, el criterio, las 13 cuerdas contadas, el tamaño del bottom y del tau por lazos, y 26 cuerdas con candado y sin fuerza de la derecha que nadie había mirado. Comprobación: top y neutrino en el mismo choque. *No hay cuerda que lo cumpla todo.*

# build-topgap: qué fuerza unida separa el top del bottom y del tau

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18382 a R18389 y R18430 a R18439 (uso R18382 a R18389), solo propuestas. Un autor, sin lector. *La sección A se escribió y se subió antes de contar (e052721e) y no se ha tocado; sus correcciones están en el apartado 1.*

## Para el propietario

**Paso 1. El problema.** El top pesa 70 veces más que el bottom y 50 más que el tau, a alta energía. En las cuerdas que usábamos, las tres masas salen iguales. ¿Es culpa de la cuerda o de la fuerza unida?

**Paso 2. De quién es la culpa.** De la fuerza unida. En SU(4) × SU(2) × SU(2) hay una fuerza de la derecha que cambia u por d. Mientras esa fuerza viva, el Higgs no distingue entre los dos. *Ninguna carga lo arregla.*

**Paso 3. La alternativa.** En SU(5) volteada cada masa sale de un choque distinto:

| masa | choque |
|---|---|
| top y neutrino | 10 · 5b · Higgs de arriba |
| bottom | 10 · 10 · Higgs de abajo |
| tau | 5b · 1 · Higgs de abajo |

El Higgs ligero es el de arriba. Da masa al top directamente. El bottom y el tau solo la reciben por la parte pequeña de Higgs de abajo que lleva mezclada.

**Paso 4. La cuenta en las cuerdas que tenemos.** Cada campo encendido que hace falta multiplica la masa por x, un número menor que 1.

- El top: ningún campo. Masa 1.
- El bottom: uno, dos o tres campos, lo más a menudo dos. Masa x².
- El tau: uno, dos o tres, lo más a menudo uno.

Pasa en las diez cuerdas que tienen el top sin rebajar. *No es suerte: es la fuerza unida.* Cuántos escalones baja cada uno sí depende de la cuerda.

**Paso 5. ¿Salen los números?** Con dos escalones, el bottom pide x = 0,12 y el tau x = 0,14. *Es el mismo número.* Y es del tamaño que da otra cuenta, independiente: para que el Higgs salga ligero, su masa de árbol tiene que anular un lazo, y eso pide x entre 0,12 y 0,25. No es una predicción cerrada, pero las dos cosas encajan.

**Paso 6. ¿Y los lazos?** Se podía pensar que bottom y tau salen de un lazo directo. Cada partícula que corre aporta 0,0023, y hacen falta 6 para el bottom y 9 para el tau. En nuestras cuerdas, las sumas que salen en las masas de un lazo equivalen a unas 16 partículas, y la mitad de los casos cae entre 7 y 30. **Está al alcance.** Si acaso sobra.

**Paso 7. Lo que no sale.** La segunda y la primera familia. El strange y el charm siguen mal: en la cuerda con mejor charm, el strange pesa como el bottom. Y los neutrinos salen al menos 100 veces demasiado ligeros, porque sus parejas pesan demasiado.

**Paso 8. Recomendación.**

1. *Grupo:* SU(5) × U(1) volteada. De reserva, la fuerza directa SU(3) × SU(2) × U(1).
2. *Cuerda:* S2, de las trece. Es de las tres que no caen con un solo campo neutro, y su top queda solo.
3. *Punto más débil:* en S2 los quarks nuevos que piden las fuerzas pesan demasiado (ya lo decía build-onesix) y dos escalares con carga eléctrica salen negativos (build-choose). **El grupo vale; la cuerda S2, tal como está, no.**

---

## 1. Correcciones a la sección A, abiertas

- **A4, "bottom ÷ top = tau ÷ top = θ".** Supone que un mismo H_d choca a primer orden con el bottom y el tau de la familia del top. *No pasa nunca:* 0 de 56. Bottom y tau tienen escalones distintos. La relación bottom = tau no sobrevive como predicción. `numerical`
- **A3, "H_d no pesa en el árbol más que H_u".** Sigue valiendo para un H_u sin masa. Con todos los campos encendidos, H_u tiene masa de árbol con algún H_d, de un solo campo casi siempre. Es el μ de A3, y un lazo tiene que anularlo. `numerical`
- **A2, SU(3)³.** No aparece en la lista. Aparece SU(6) × SU(2), que no estaba en mi tabla: color, leptón y derecha van juntos en SU(6), así que se porta como SU(4) × SU(2) × SU(2). `numerical` la cuenta, `symbolic` la lectura
- **Un error de camino.** La primera cuenta decía que H_u* chocaba a primer orden con downs y leptones. Contaba como leptones a los compañeros del Higgs. Con las familias bien identificadas no hay ninguno.

## 2. Qué fuerza visible tienen nuestras cuerdas (`numerical`; orden `groups`)

Las 444 cuerdas con tres familias, sin taquión ni gravitino:

| color × débil | ¿raíz que cambia u por d? | con candado | sin candado |
|---|---|---:|---:|
| SU(4) × SU(2) × SU(2) | sí | 68 | 242 |
| SU(6) × SU(2) | sí, dentro de SU(6) | 70 | 12 |
| SU(4) × SU(2), con un SU(4) que no junta quark y leptón | **no** | 24 | 0 |
| SU(3) × SU(2) | **no** | 2 | 10 |
| SU(3) × SU(3) | **no** | 0 | 16 |

- 392 de 444 tienen fuerza de la derecha. **26 tienen candado y no la tienen.** build-sister las apartó porque pedía fuerza de la derecha. Visto lo de arriba, ese filtro iba al revés.
- Las 13 volteadas son aparte, de otra búsqueda.

**Las 26, en corto** (orden `direct`, 12 contenidos):

| cuerda | familias por sector (0 y 1) | H_u con top | D = 0 deja |
|---|---|---:|---|
| 12:0 | todas en el 1 | 6 | **solo nuestras fuerzas y SU(8)** |
| 13:0 | todas en el 1 | 6 | **solo nuestras fuerzas y SU(8)** |
| 10:4 | repartidas | 4 | solo nuestras fuerzas y SU(8) |
| 13:4, 13:10, 13:11 | repartidas | 1, 2, 2 | una o dos U(1) de más |
| 12:1, 13:3, 16:13 | 12 − 9 o 6 − 3 en d y L | 6 | fuerzas de más |
| 13:1, 13:2, 13:12 | | 0 | sin top |

En todas, cada H_u da un solo top y su conjugado nada a primer orden. *Defecto común:* tienen de 16 a 96 fermiones con ochos ocultos **y** fuerza débil. Si no reciben masa antes, SU(8) fuerte rompe la fuerza débil demasiado arriba. No he mirado si la reciben. Con familias repartidas entre sectores, los choques de un fermión de cada sector están prohibidos mientras no se encienda un escalar de la división: la matriz se parte en bloques.

## 3. Las trece volteadas: los primeros choques (`numerical`; órdenes `sectors`, `steps`)

- Las tres familias nacen **enteras en el sector 0** en las trece. Por eso sus masas de árbol son las de la cuerda madre, con una sola mano.
- H_u con un top de primer orden: 56 en total. Cada uno da exactamente un top, y el neutrino de ese top en el mismo choque, 56 de 56.
- H_u* da bottom o tau a primer orden: **0 de 56.** Es automático, por la regla de la mano. `symbolic`, comprobado

Para la familia del top, ¿qué choca a primer orden con *otro* Higgs, H_d?

| | H_u |
|---|---:|
| un mismo H_d da bottom y tau | 0 |
| uno da el bottom y otro el tau | 7 |
| solo bottom | 25 |
| solo tau | 20 |
| ninguno | 4 (todos en S2) |

## 4. Las escaleras, con D = F = 0 (`numerical`; orden `matrices`)

*Método.* Un programa entero elige el conjunto más grande de campos neutros con D = 0, con un 10 y un 10b que rompen SU(5), y sin ningún campo cuya F tenga un solo término (productos de tres). Luego cuento cuántos campos hace falta multiplicar en cada entrada de las matrices, incluidas las parejas pesadas, y de ahí sale el orden de cada masa ligera. *Nada se ajusta ni se sortea.* Mezclar H_u con otro Higgs cuesta los campos que cuadran las cargas, de cualquier mano.

En S6 no hay conjunto: no tiene 10b. En las otras doce queda solo SU(3) × SU(2) × U(1) y SU(8). Orden de cada familia, de la más pesada a la más ligera:

| cuerda | H_u | up | down | leptón |
|---|---|---|---|---|
| S0 | 15, 16, 40, 41 | 0, 1, 2 | 2, 3, 3 | 3, 4, 4 |
| S1 | 661, 669 | 0, 2, 2 | 3, 3, 3 | 2, 3, 4 |
| **S2** | 15, 16, 39, 40 | 0, 2, 2 | 2, 3, 3 | 2, 2, 3 |
| S3 | 749 | 0, 2, 2 | 1, 1, 2 | 2, 2, 3 |
| S4 | 7, 8, 39, 40 | 0, 1, 2 | 2, 2, 3 | 1, 1, 2 |
| **S5** | 436 | 0, 4, 4 | 2, 2, 2 | 2, 3, 4 |
| S7 | 409 | 0, 4, 4 | 2, 2, 5 | 1, 2, 4 |
| S8 | 628 | 0, 2, 3 | 3, 4, 5 | 1, 2, 2 |
| S9 | 10, 31 | 0, 1, 1 | 3, 3, 6 | 1, 2, 3 |
| S10 | 414, 415 | 0, 1, 1 | 1, 1, 2 | 1, 2, 2 |
| S11 | 651 | 1, 2, 2 | 1, 2, 2 | 1, 1, 3 |
| S12 | 475, 476 | 1, 1, 1 | 1, 2, 3 | 1, 2, 3 |

Una fila por cuerda; las demás están en los datos.

- **¿Suerte o automático?** 51 H_u en doce cuerdas. En 37 el top queda en orden 0. En las 37, bottom y tau bajan al menos un escalón: eso es automático. Los dos bajan dos o más en 14 de 37: eso es suerte, algo más de una de cada tres.
- En los otros 14 el top se mezcla con un 10 o un 5b pesado y pierde su ventaja.
- El bottom baja 1, 2 o 3 escalones en 7, 22 y 8 casos. El tau, en 22, 11 y 4.

**Con un solo x = 0,13**, elegido con el tau, sin coeficientes:

| sobre el top | dato | S5, H_u 436 | S2, H_u 15 |
|---|---:|---:|---:|
| bottom | 0,014 | 0,017 | 0,017 |
| tau | 0,020 | 0,017 | 0,017 |
| charm | 0,0035 | 0,0003 | 0,017 |
| muon | 0,0012 | 0,002 | 0,017 |
| strange | 0,0003 | 0,017 | 0,002 |
| up | 0,000006 | 0,0003 | 0,017 |
| down | 0,000014 | 0,017 | 0,002 |
| electrón | 0,000006 | 0,0003 | 0,002 |

`heuristic`: un campo es un x, y los coeficientes valen 1. *La tercera familia sale; la segunda a medias; la primera, no.* Como están encendidos todos los campos posibles, es el peor caso: apagar campos solo sube los órdenes. No lo he hecho, porque sería volver a ajustar.

**De dónde sale x, por otro lado.** El Higgs ligero pide que μ², de árbol, anule el lazo a. Con μ de un solo campo y a = 0,0021 · N, N de 7 a 30: x = 0,12 a 0,25. `heuristic`. El bottom pide 0,12 y el tau 0,14.

## 5. La cuenta honesta de los lazos (`numerical` los lazos, `heuristic` su uso)

Pregunta: sin H_d, ¿llegan varios lazos de estados a 0,014 y 0,020?

1. *Cuánto hace falta:* 6 estados para el bottom, 9 para el tau, a 0,0023 cada uno.
2. *Cuánto corre de verdad.* Las 184 masas exactas de un lazo de 9:0 y 10:0, divididas por la de un estado, 1 ÷ 48π², dan la suma con signo. Mediana 16 y 17. La mitad central, de 7 a 30.
3. *El factor incómodo.* Esa unidad lleva g². Con g² = 0,5, un estado aporta al bottom sobre el top 0,0008, no 0,0023. Entonces 16 estados dan 0,012, y de 7 a 30, de 0,005 a 0,022.

| | dato | lazo directo, 16 estados | intervalo |
|---|---:|---:|---:|
| bottom ÷ top | 0,014 | 0,012 | 0,005 a 0,022 |
| tau ÷ top | 0,020 | 0,012, o menos | 0,005 a 0,022 |

**Sí, está al alcance con los estados que hay.** Dos reservas. Uso las sumas de las masas de escalares como sustituto de las del choque Q · d · H_u*, que no he calculado. Y las fuerzas de color empujan al bottom por encima del tau, al revés que los datos.

Además, el lazo directo necesita que las cargas cuadren. En las trece cuerdas H_u* no cuadra a primer orden, así que lleva también algún x. *Por eso creo que manda la mezcla con H_d, y el lazo directo corrige.*

## 6. Los neutrinos (`numerical` los órdenes)

La misma regla de choques, con todos los fermiones neutros. En unidades de (masa del top)² ÷ M_s = 9 · 10⁻⁶ eV:

| | órdenes | el más pesado, con x = 0,13 | dato |
|---|---|---:|---:|
| S2, H_u 15 | −2, 0, 2 | 0,0005 eV | 0,05 eV |
| S5, H_u 436 | 0, 0, 2 | 0,00001 eV | 0,05 eV |

*Demasiado ligeros, por 100 o más.* El neutrino derecho pesa x² M_s, unos 10¹⁶ GeV, y hacen falta 10¹⁴. Es el primer renglón de A5. Para caer en el segundo, 10 · 10 · 10b · 10b tiene que estar prohibido en el árbol.

*Qué relación sobrevive:* top = neutrino de Dirac, y solo esa. El bottom queda libre del tau. La relación no se puede medir sin conocer la masa del derecho.

## 7. Límites

- Órdenes por cargas y por la regla de la mano; no he calculado coeficientes. Ceros accidentales no se ven.
- El coste de mezclar Higgs cuenta cargas, no la integral.
- F = 0 solo con productos de tres, y solo prohíbe las F de un término; no he resuelto los tamaños.
- Masas hasta cuatro campos.
- R18373, el Higgs mitad y mitad en SU(4) × SU(2)², sigue siendo `heuristic`, y el criterio se apoya en él.
- En S0, con los 76 campos de build-onesix, los dos pares de diez siguen sin masa y los órdenes de las ligeras no son fiables. Están en los datos.
- Todas las volteadas tienen una dirección plana en la que un escalar de la división cae (build-choose). Nada de aquí lo cambia.
- No he mirado ángulos de mezcla.

## 8. Registro propuesto

- **R18382** (`symbolic`, apoyado en R18373): con un solo Higgs ligero, una fuerza visible que gira u en d y vive hasta baja energía da bottom = top a esa energía. SU(5) volteada y la directa escapan.
- **R18383** (`numerical`): de 444 cuerdas, 392 tienen esa fuerza; 26 tienen candado y no la tienen; 12:0, 13:0 y 10:4 quedan en SU(3) × SU(2) × U(1) × SU(8) con D = 0.
- **R18384** (`numerical`): en las trece volteadas las tres familias nacen en el sector 0, y los 56 H_u con top dan un top, su neutrino y, como H_u*, nada.
- **R18385** (`numerical`): ningún H_d da a primer orden el bottom y el tau de la familia del top: 0 de 56.
- **R18386** (`numerical`): con el conjunto mayor de D = F = 0, en 37 de 51 casos el top queda en orden 0 y bottom y tau bajan uno o más; en 14, los dos bajan dos o más.
- **R18387** (`heuristic`): bottom y tau en orden dos piden x = 0,12 y 0,14; anular μ² con un lazo pide 0,12 a 0,25.
- **R18388** (`heuristic`, con masas `numerical`): un lazo directo con las sumas de estados de 9:0 y 10:0 da bottom ÷ top de 0,005 a 0,022.
- **R18389** (`numerical` los órdenes): en S2 y S5 el neutrino más pesado sale con 0,0005 eV o menos.

**Líneas para el mapa.** SU(5) volteada · viva como grupo · top solo, bottom y tau dos escalones abajo. SU(4) × SU(2) × SU(2) con un Higgs · cerrada para masas salvo cambio de sitio. 12:0 y 13:0 · abiertas, sin mirar · falta saber si los ochos débiles pesan.

## 9. Siguiente paso exacto

1. En 12:0 y 13:0: ¿reciben masa los ochos con fuerza débil, con los campos que D = F = 0 deja? Si sí, pasarles la prueba de caída de build-choose y la cuenta de fuerzas.
2. Para la cuerda nueva de build-quiet, sin escalares de la división: pedir desde el principio *que ningún paso deje una raíz que cambie u por d*. Es una condición sobre el paso, se comprueba antes de calcular nada.

Programa: [build_topgap.py](../scripts/build_topgap.py). Datos: [build_topgap.txt](../data/build_topgap.txt).

---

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
