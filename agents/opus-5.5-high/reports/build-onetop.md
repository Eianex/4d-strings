**Qué se ha construido:** una cuerda con el candado «plano i = familia i» y *dos copias* de nuestras fuerzas, que se funden en una. Tiene tres familias, cargas enteras y k_Y/k₂ = 5/3. En un punto con D = 0 y F = 0 a tres campos quedan solo SU(3) × SU(2) × U(1) y **un solo quark up pesado**.
**Qué elección cambia:** la regla «separar color y débil deja un top solo» ya vive en una cuerda cuyas fuerzas pueden encontrarse. Entra una cuerda nueva como *abierta*, la número 17 de esta lista. El candado a nivel 1, con 17/3, queda sustituido.
**Qué es nuevo y qué es comprobación:** nuevo aquí, el campo que funde las copias *gasta uno de los tres planos*: su Q y su u pesan, y el top solo puede salir de los otros dos planos con el Higgs del plano gastado. También la explicación del «uno» por cuenta de casillas. Conocido: que dos copias dan 5/3 con cargas enteras (R10823).

# build-onetop: un solo top porque el color y la débil se separan

> **CORRECCIÓN, 31 de diciembre de 2026 (integración 105).** Donde dice que el acoplo del top «hace falta alrededor de 0,5» no es correcto: con supercompañeras, √2 veces nuestra fuerza baja hasta 174 a 182 GeV (`build-17` @ d3c4505d). Ese informe aparta además la cuerda 17 (M64) como cuerda de trabajo; la regla del top sigue viva.

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17210 a R17216 y R17267, solo propuestas. Un autor, sin lector, nivel árbol, con supersimetría. Programa: [build_onetop.py](../scripts/build_onetop.py), que usa el de [build-planefam](build-planefam.md). Salida: [build_onetop.txt](../data/build_onetop.txt). Punto de la cuerda 17: [build_onetop_17.json](../data/build_onetop_17.json). Sin sorteos de modelos y sin ajustar masas.

## 1. La razón, por pasos

**Paso 1. Dos etiquetas.** Cada quark lleva una etiqueta de familia (0, 1, 2) y vive en un plano (0, 1, 2). El candado ata las dos: plano = etiqueta + corrimiento. Q, u y Higgs pueden tener corrimientos distintos.

**Paso 2. Tres parejas candidatas.** Enciendo un Higgs. Las sumas de cargas dejan tres parejas (Q, u) posibles.

**Paso 3. Dos prohibiciones.** Una masa pide las tres etiquetas distintas *y* los tres planos distintos. Cada prohibición tacha una pareja: aquella en que los tres coinciden.

- Si los corrimientos son iguales, las dos prohibiciones tachan *la misma* pareja: 3 − 1 = **2** masas iguales.
- Si son distintos, tachan parejas *distintas*: 3 − 1 − 1 = **1** masa.

**Paso 4. Por qué los corrimientos son distintos.** Una operación de orden tres que separa color y débil trata distinto a Q y a u (R17090). Eso es tener corrimientos distintos. *Separar las fuerzas y dejar un solo top son el mismo hecho.*

**Paso 5. ¿Hace falta el candado?** No el candado en sí, pero no bastan fases distintas.

| Situación | Masas con un Higgs |
|---|---|
| Una sola prohibición (solo planos o solo etiquetas), con cualquier fase | dos iguales |
| Dos prohibiciones, corrimientos iguales | dos iguales |
| **Dos prohibiciones, corrimientos distintos** | **una** |

**La regla (R17210).** *Hipótesis:* (1) cada familia lleva dos etiquetas de tres valores atadas entre sí; (2) el acoplo pide «los tres distintos» en cada una; (3) Q, u y Higgs van corridos de forma distinta. *Conclusión:* cada Higgs da masa a un solo up. Las etiquetas pueden ser plano y familia, como aquí, o dos SU(3) ocultas, como en la última fila de `build-triplet`. *Symbolic; las nueve elecciones de corrimientos, por código.*

**Es firme frente a mezclas (R17211).** *A mano.* Supongo que Q y u se mezclan con parejas pesadas, sea como sea. Añadir una sola casilla a una matriz sube su rango en uno como mucho. Luego un Higgs de una componente nunca da más de un up pesado a este orden. La mezcla puede debilitar el top; no puede dar masa al charm.

**Lo que la regla no protege.** Un Higgs repartido entre varios planos llena varias casillas. Eso lo arregla el paso siguiente.

## 2. Las dos copias

**Cómo se hace.** La copia 1 va en el primer E8, con el candado. La copia 2 va en el segundo E8 (lectura A) o en el E6 (lectura B). Nuestras fuerzas son la suma. Las cargas son enteras si la segunda operación separa color y débil *en sentidos opuestos* en las dos copias: 1/3 + 2/3 = 1.

**¿Hay un campo sin masa que las junte? Sí (R17212).** *Numerical.* Lista completa en esta clase: 9 candados, 143 colocaciones de la copia 2 en E8 y 45 en E6, y todos los desplazamientos del bloque restante. En cada sentido cierran 36 297 casos, con repeticiones.

| Tres familias netas, un sentido | Casos |
|---|---:|
| se pueden juntar color y débil | **270** |
| solo una de las dos fuerzas | 306 |
| ninguna | 72 |

- El sentido contrario da los mismos números.
- Los 270 son 25 contenidos distintos. Los 25 tienen tres familias limpias, *ninguna* carga suelta y niveles 2, 2 y 10/3.
- Todos salen del candado que deja SU(3)³. El que deja SU(6) nunca da tres familias completas.
- El número tres tampoco sale solo aquí: también hay 0, 4, 6, 8 y 12.
- Control: las sumas cúbicas de las 22 cargas se anulan en los 25, error menor de 10⁻¹³, salvo a lo sumo una U(1) anómala con la proporción debida.

**D = 0 y F = 0 (R17213).** Pido D = 0 para todo el grupo, ningún término de tres campos con dos encendidos, y que las parejas de más de Q y de u tengan masa.

| Resultado | Contenidos |
|---|---:|
| hay punto, y quedan solo nuestras fuerzas | **14** |
| a un espejo de Q o de u no le llega ningún término de tres campos | 9 |
| imposible en esta forma | 2 |

*Corrección hecha por el camino.* La primera versión solo miraba las cargas conmutantes y aceptaba fundir el color con trozos de dos campos distintos. Eso rompe nuestro color. La versión final exige las tres componentes de un mismo campo con el mismo valor.

## 3. ¿Sobreviven las fases a la fusión?

Sí, y aparece algo que no se había puesto (R17214).

1. El campo que junta las copias vive en una clase girada que deja quieto *un* plano. Lo llamo plano 1.
2. Por eso solo puede unirse a la materia del plano 1. Junta el Q y el u de ese plano con sus espejos, y pesan.
3. Quedan los Q y u de los planos 0 y 2. La tercera familia de Q y u nace en los puntos fijos.
4. El top pide tres planos distintos. Con los planos 0 y 2 para los quarks, el Higgs tiene que ser *el del plano 1*.

De las tres casillas de la regla queda una. **Ya no importa cómo se reparta el Higgs entre los planos: sale un solo up pesado.** *Numerical, reglas de selección, en la cuerda 17.*

En ninguno de los 14 contenidos hay más de un Higgs de plano que dé masa a un up ligero, y nunca da más de una.

| Contenidos con punto | ¿Sigue ligero el Higgs del top a este orden? |
|---|---|
| 11 (0 a 5, 17, 19, 22, 23, 24) | sí: **un up pesado** |
| 3 (18, 20, 21) | no: se queda sin top a primer orden |

*Detalle:* en 1, 3, 4 y 5 el punto hallado con top deja además una pareja de Q o de u sin masa a primer orden. En 0, 2, 17, 19, 22, 23 y 24 no queda ninguna.

## 4. La cuerda 17 (R17215)

Las cuerdas 17, 19 y 22 tienen los mismos números; cambia qué plano se gasta. Parecen la misma con los planos renombrados (*idea, no comprobada campo a campo*).

| | |
|---|---|
| Fuerzas antes de encender nada | SU(3)³ (copia 1) × SU(4)² × SU(3)² (copia 2 dentro) × U(1)⁶ |
| Netos | Q, u, d, L, e: tres de cada, y nada más |
| Parejas de más | 2 de Q, 2 de u, 15 de d, 16 de dobletes, 10 de e; un octeto y un triplete débil, *que son los que se comen los bosones pesados al fundir las copias* |
| Cargas sueltas | ninguna |
| k_Y/k₂ | 5/3 |
| Punto | 21 campos encendidos, error de D de 10⁻¹⁵, quedan solo nuestras fuerzas |

**Parejas que quedan sin masa a primer orden en ese punto:** ninguna de Q ni de u, 5 de d, 4 de e y 10 de dobletes (uno de ellos tiene que ser el Higgs). *Con órdenes más altos no está mirado.*

**Las masas en ese punto.** Con los dos Higgs en el plano gastado:

| Quark o leptón | Quién | Cuántos pesados |
|---|---|---|
| Up | Q del plano 2 con u del plano 0 | uno |
| Down | **el mismo Q** del plano 2 con d del plano 0 | uno |
| Leptón | e y L de los planos 0 y 2 | uno en este punto |

- **Top y bottom en el mismo doblete.** Sale solo, si los dos Higgs son del plano gastado.
- **Leptones.** La regla no los protege: L, e y su Higgs son todos sin color, y separar color y débil no los distingue. Con un Higgs de plano salen *dos iguales*. En este punto sale uno porque uno de los L pesa con un espejo. *Es una elección de campos encendidos, no una deducción.*

**Tamaño del top (R17216).** *Heuristic.* El acoplo de tres campos sin girar vale lo que la fuerza de la copia, g (R9680). Al fundir dos copias iguales, nuestra fuerza es g/√2. Luego

  acoplo del top = √2 × nuestra fuerza, en la escala de la cuerda.

Con 1/α = 24 da 1,0. Hace falta alrededor de 0,5. Es *demasiado* fuerte, y tiene que bajar con mezcla del Higgs, que es una elección. Con una sola copia sería 0,7. **Es una marca de las dos copias que se puede contrastar.**

## 5. ¿Actúa ya la regla en las cuerdas guardadas?

Con lo escrito en sus informes; sin espectros nuevos (R17267).

| Cuerda | De dónde sale su único up | ¿Es esta regla? |
|---|---|---|
| M60 (`core-third`) | término con un valor: Q de un plano y u, Higgs y valor de tres clases de puntos. Higgs y valor, cada uno en una copia, fijan el plano de Q y la copia de u | **la misma cuenta** (dos etiquetas, una casilla), otra causa: no viene de separar color y débil |
| M30 (`sixth-susy`) | Q de los puntos fijos; los otros dos Q, uno por plano igual, no tienen término | no: el tercero nace en otro sitio |
| M56 (`core-forces`) | término con un valor. Su madre M43 tiene dos iguales por simetría de copias y el desplazamiento la rompe | no comprobado: no he rehecho sus etiquetas de plano |
| M50 (`core-m50`) | una prohibición, la de los planos: (m, m, 0), y un cuarto Q llena el resto | **no**: le falta la segunda etiqueta |

M50 es el caso de una sola prohibición, y da lo que la regla dice. *No he encontrado ninguna en la que el top solo venga de separar las fuerzas.*

## 6. Veredicto

- **Vive.** La objeción de k_Y = 17/3 desaparece con dos copias, y la regla del top sale reforzada.
- **Criterio para elegir cuerda:** pedir dos etiquetas de tres atadas y un campo que funda las copias en una sola clase girada.
- **Impuesto:** las dos operaciones, el candado, las dos copias y los valores encendidos. **Observado y usado:** tres familias, cargas enteras. **Deducido:** un up pesado, qué plano y qué Higgs lo dan, ningún Q ni u de más.
- **Lo primero que puede fallar:** las 5 parejas de d, 4 de e y 9 de dobletes que siguen ligeras a primer orden. De sus masas depende que las fuerzas se junten, y no están calculadas. *Con k_Y/k₂ = 5/3 pueden; no digo que lo hagan.*

## 7. Límites

- Un autor y un programa. La cuerda 17 no se ha rehecho con otro motor.
- F = 0 solo a tres campos. Ni protón, ni cuarto orden, ni qué Higgs queda ligero al final.
- Los acoplos son reglas de selección. Los de campos girados son necesarios, no suficientes.
- «Imposible» quiere decir con campos encendidos de uno en uno, sin cancelaciones, y con cada valor al cuadrado entre 0,03 y 1 veces el mayor.
- «Lista completa» vale en la clase escrita: copias de nivel 1 con la hipercarga de costumbre, órdenes tres, giros solo a la derecha, red E8 × E8 × E6.
- 25 contenidos «distintos» lo son por números, no por equivalencia demostrada.
- Sin búsqueda bibliográfica: *nuevo* es nuevo en este repositorio.

**Ejecutado:** `rule`, `two`, `show` (25 contenidos), `point` en los 25 y `point` largo en 17 a 22; `ruff`. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17210 | One Higgs component gives a mass to exactly one up quark when each family carries two three-valued labels tied to each other, the coupling asks three different values of both, and Q, u and Higgs have different offsets; with equal offsets, or with only one such label, it gives two equal masses | symbolic; nine offset choices by code |
| R17211 | Any mixing with heavy pairs keeps this: a one-component Higgs adds one entry to the mass matrix, so its rank rises by at most one | symbolic, by hand |
| R17212 | With the lock in one E8 and a second copy of our forces in the other E8 or in the E6, separated in the opposite sense, 25 contents have three clean families, whole charges, levels (2, 2, 10/3) and massless fields that join both colour and weak force | numerical, complete in the class; cubic sums of 22 charges vanish |
| R17213 | In 14 of the 25 there is a point with D = 0 for the whole group and no cubic F, whole joins, only SU(3) x SU(2) x U(1) left and a first-order mass term for every mirror of Q and u; in 9 one mirror has no such term, 2 have none of this form | numerical |
| R17214 | The field that joins the copies lives in a class that leaves one plane still and marries the Q and u of that plane with their mirrors; the only first-order up mass left uses the other two planes and the Higgs of the spent plane, whatever the mixture of the Higgs | numerical in string 17, selection rules |
| R17215 | String 17: three families, two extra pairs of Q and of u, both heavy at first order, k_Y/k_2 = 5/3, a point with 21 fields on, one heavy up and one heavy down in the same Q doublet, and one heavy lepton by choice of the point | numerical |
| R17216 | With two equal copies joined the first-order top coupling is sqrt(2) times our gauge coupling at the string scale, before Higgs mixing | heuristic, uses R9680 |
| R17267 | Of M30, M50, M56 and M60 none is known to owe its single heavy up to the separation of colour and weak force; M60 has the same count with plane and copy labels, M50 has only one label and two equal masses | from stored reports; M56 not checked |

R17268 a R17276 quedan libres. **Mapa:** «cuerda 17, candado con dos copias», *abierta*: un top solo, k_Y/k₂ = 5/3; faltan F más allá de tres campos y las parejas de d, e y dobletes. «Candado a nivel 1», *apartado*, sustituido por la anterior. «Separar color y débil deja un top solo», *vivo* como criterio.

## 9. Siguiente paso

Uno: **en la cuerda 17, dar masa a las 5 parejas de d, 4 de e y 9 de dobletes con términos de cuatro a seis campos, y ver si F = 0 aguanta a ese orden.** Decide si es candidata a cuerda de trabajo: con esas masas se sabe si las fuerzas se juntan. Si alguna pareja de d no tiene término hasta seis campos, se aparta.
