# ¿Son correctos los espectros de los otros 85 contenidos «wide», y cuáles tienen un punto exacto con D = 0?

`opus-5.5-high`, tarea wide-check-all, 2026-12-24. IDs propuestos R7170 a R7175. El criterio, escrito antes de calcular (fe335d02), está al final sin cambios.

## Resultado

**Los 85 espectros se sostienen, estado a estado, y también los de los 25 modelos de `wide2.json` (@ 875d2707). No cae ningún modelo.** *Numerical, dos motores.*
Con los seis de `wide-check`, los 91 contenidos de la lista tienen ya un segundo motor. Hay tres correcciones a lo publicado:

1. **D = 0.** Los 85 puntos publicados (F3) cumplen la parte de Cartan. En 44 falla la D de alguna raíz oculta; en 41 no. Solo **cuatro** cumplen todo y dejan exactamente el Modelo Estándar: 42CA9A871CA8, 5AFAC9B1DAB2, 06BE47E2E969 y 666CD70FC01D.
   Doy un punto exacto de recambio para 80 de los otros 81. Queda uno: **B47E8F2CB63C, no encontrado** (no digo imposible). En wide-2 fallan 20 de 25, ninguno deja solo el Modelo Estándar, y hay recambio para los 25.
2. **Top cúbico.** `a2cubed_wide.json` cuenta acoplos con sectores, cargas y momento H. Falta el momento derecho. Al añadirlo, 17 de los 85 pierden acoplos y **11 se quedan sin ningún H_u de rango 1**, o sea, no pasan el filtro F4 de esa lista:
   * sin ningún acoplo Q uᶜ H_u cúbico: 07068F5DE5B3 (el primero de la lista), 451E83A4CD95, 05F57CD3F3CC, 06BE47E2E969, 1A39CD097949;
   * solo queda un H_u de rango 2 (dos familias pesadas): 055D28AF51EB, 208B85BDF2AB, 181AC387A340, 20DCB85575CD, 81DCB675AA77, E16B8B00F3E2.
   `a2cubed-filters-91`, con otro código, da el mismo número de H_u de rango 1 en los 85. Ninguno de los 11 está en sus listas (a) y (b), así que sus candidatos no cambian.
   En wide-2 lo pierden 77AC66683805 y 34D17760649D; en 0E4A9E438578 cambian los rangos.
3. **Número de H_u.** En 06F99C5C7279, 4A707EA1B078, 3C5A46A9C65D, 51F24FDA066A y 81E8F566CDFC el archivo cuenta uno de más: es un gaugino con las cargas de un H_u. No cambia ningún acoplo.

| | 85 de `a2cubed_wide` | 25 de `wide2` |
|---|---|---|
| espectro: estados que difieren | 0 en todos | 0 en todos |
| N = 1, sin taquión, tres familias, (2, 2, 10/3), cargas enteras a todo nivel, Green–Schwarz, Tr Y = 0 | todos | todos |
| grupo, rango y pares como se publicó | todos | grupo sí; los pares no se comparan (publica los de después de romper) |
| Modelo Estándar como factor aparte | 34 sí, 51 no | 6 sí, 19 no |
| punto publicado: Cartan / raíces ocultas / todo y solo el Modelo Estándar | 85 / 41 / 4 | 25 / 5 / 0 |
| punto exacto ahora | 84 | 25 |
| condiciones de la definición, a mano | todos | todos |

Una entrada por contenido en `data/wide_check_all.json`; los puntos, en `data/wide_check_all_points.json`. **BA989B046878:** se sostiene, el Modelo Estándar es un factor aparte, dos H_u de rango 1 en los sectores (0, 1) y (1, 1); su punto F3 falla en las raíces ocultas y tiene recambio de 46 vevs.

**Propuesta para `a2cubed_wide.json`** (no lo he tocado): llamar a «D-flat (F3), exact point» *«Cartan D = 0 only»*, y a «cubic top by charges» *«charges and H-momentum only; right momentum not imposed»*.

## Comparación

* Un lado es `a2cubed_check_engine.py`, el motor del autor, en el orden y la torsión publicados. Casi ningún contenido tenía lista de campos publicada: la genera `wide_check_all_fields.py`.
* El otro es `lr_check_engine.py`, que no comparte código con él. **Un cambio:** rechazaba los retículos donde ν intercambia dos E6 con el automorfismo del diagrama (casos 6 y 14, 11 contenidos). `wide_check_all_engine.py` cambia dos líneas para admitirlos.
* La prueba distingue: las torsiones que no coinciden difieren en 162 estados o más. En 4A707EA1B078 la coincidencia sale con el otro orden de los planos derechos; en los demás, con el primero.
* Control: contenido 28, 263 estados, 0 diferencias, un solo Q uᶜ H_u.

**La regla del momento derecho.** En los tres vértices de un acoplo cúbico no hay cambio de imagen, y el momento derecho total (en la base en que las rotaciones de orden 3 son traslaciones) tiene que sumar cero. La suma de cargas izquierdas solo asegura que caiga en la red de raíces.
En 07068F5DE5B3, por ejemplo, el único candidato deja una raíz sin cancelar. En los estados pares bajo ν hace falta además que la parte invertida pueda sumar cero. `symbolic` como regla, `numerical` en su uso. Un acoplo permitido puede aún tener coeficiente cero.

## D = 0

* Condición: Σ|v|² q = −Tr q, con el signo del repositorio, y D = 0 para cada raíz oculta. Los puntos F3 no servirían con el signo contrario, ninguno de los 110.
* **«Falla» es seguro en los 64 casos:** en alguna raíz, un término supera a la suma de los demás, así que ninguna elección de fases la cancela.
* **Recambios.** Paso 1 (una componente por multiplete): 79 de los 85 y los 25 de wide-2, exactos en fracciones. El paso 2 no sirvió en ninguno.
* **1DA63C5D8ADB:** los pasos fijados dan «no encontrado». **Añadí después un paso 4**, solo para los dos que quedaban: varias componentes del mismo multiplete, nunca dos unidas por una raíz. Da un punto de 56 vevs. D = 0 es exacto; que queden 12 generadores se ve por el rango de una matriz en coma flotante (0,008 contra 6e-17).
* **B47E8F2CB63C:** el programa lineal con todos los pesos no lo excluye. Un paso 5, también añadido, resuelve las D de todos los generadores a la vez con 101 componentes complejas: D = 0 existe, pero en 40 arranques quedan siempre al menos tres generadores ocultos de más. Eso sugiere que no se puede, y no lo prueba.
* **Contra `a2cubed-filters-91`:** los 29 contenidos en que esa tabla da D = 0 con todos los generadores para alguna simetría tienen aquí punto. No hay contradicción. Donde dice «no plano» habla de los vevs que respetan esa simetría; mis puntos no respetan ninguna.
* No son vacíos: no se miró F = 0.

## La entrada común, comprobada a mano

`wide_check_all_definition.py` solo usa enteros y fracciones y no importa ningún motor. Notación: θ = ν e(h·p) con ángulos derechos (1/6, 1/6, −1/3); φ = e(s·p) con (1/3, −1/3, 0); W = θ⁴, T = θ³; P·P′ es izquierda menos derecha; n, direcciones izquierdas que ν invierte.

* **Red.** Γ es par y autodual si L es par, tiene determinante 27 y sus clases las generan r₁, r₂, r₃ de norma 2/3 (mod 2), ortogonales mod 1: esa norma cancela la de los pesos de A₂. θ actúa en Γ si ν lleva r₁, r₂, r₃ a −r₁, −r₂, r₃, que es lo que hace la rotación derecha.
* **Orden.** W³ = 1 pide 12h ∈ L; φ³ = 1, 3s ∈ L. T² multiplica el estado P por e(6h·p + P·TP/2): tiene que ser entero en toda Γ. Es lineal en P módulo 1, así que basta una base.
* **Niveles.** El estado fundamental de Ramond tiene energía derecha cero, porque los ángulos suman cero. En el sector WⁱΦʲ queda L₀ = (q + 4ih + js)²/2 − 1, que ha de ser múltiplo de 1/3: 24h², 3s²/2 y 12 h·s enteros. En el sector T, L₀ = (q + 3h)²/2 + n/16 − 1, múltiplo de 1/2; con la condición de T² solo queda **9h² + n/8 entero**.
  Los elementos de orden 6 no añaden nada, porque el fallo posible se separa en su parte de orden 2 y su parte de orden 3 (argumento conocido, `heuristic` aquí; los motores además exigen la invariancia modular).
* **Cargas y grupo.** F ∈ L, νF = F, F·h y F·s enteros dan carga eléctrica entera a todo nivel. Contando las raíces de L que θ y φ dejan salen el rango y el número de raíces publicados.

**Pasan los 91 y los 25** (exacto). Control: de 2320 desplazamientos h cambiados al azar se rechazan 2315; los otros 5 cumplen todas las condiciones y pueden ser modelos válidos.

**Qué sigue siendo común:** la elección de la clase (parte derecha A₂³, ángulos, proyección de los fermiones, fase trivial de ν en los vectores que fija) y el marco (a, b, w, F) que dice cuál es el Modelo Estándar. El marco se comprueba en niveles e integridad, no en unicidad.

## Exacto, numérico y no comprobado

- **Exacto dado el espectro:** cargas, niveles, anomalías, D = 0 en los 104 recambios del paso 1 y en los cuatro puntos publicados buenos. **Exacto sin motor:** las condiciones de la definición.
- **Numérico:** el espectro, los acoplos y el grupo que queda en 1DA63C5D8ADB.
- **No se muestra:** F = 0, masas, fuerzas, protón, valor de los acoplos, otras torsiones, si hay contenidos repetidos, ni modelos que wide-2 publique después de 875d2707.
- **Cambio respecto al criterio.** Pedía que los acoplos cúbicos coincidieran con el JSON. En 17 no coinciden y en 5 no coincide el número de H_u. Los pongo como «se sostiene con corrección» y no como caída, porque el modelo es el mismo y lo que falla es una cuenta derivada. Los pasos 4 y 5 son posteriores.
- 5408EEF5DD3F paró el programa la primera vez: un singlete comparte carga con los pesos cero de un octete y un triplete. Corregido y repetido.

## Títulos propuestos

* R7170 (numerical): *Second-engine massless spectra of the other 85 contents of a2cubed-wide (published torsion): no state differs in charge or sector; all have N = 1, no tachyon, three net families and nothing else, levels (2, 2, 10/3), integral charges at every mass level and exact Green-Schwarz cancellation.*
* R7171 (exact arithmetic on a numerical spectrum): *Of the 85 published points "D-flat (F3)", all satisfy the Cartan part of D = 0, 44 violate a hidden root component and only four satisfy everything and leave only the Standard Model.*
* R7172 (exact arithmetic on a numerical spectrum; the group left by 1DA63C5D8ADB is numerical): *84 of the 85 contents have an exact point with D = 0 for every generator that leaves only SU(3) x SU(2) x U(1)_Y; none was found for B47E8F2CB63C.*
* R7173 (numerical, selection rules): *Right-momentum conservation removes published cubic Q u H_u couplings in 17 of the 85 contents; 11 are left without an H_u of cubic rank 1, five of them without any cubic coupling.*
* R7174 (symbolic): *The published definitions of the 91 contents and of 25 models of wide-2 satisfy, in exact arithmetic without an engine, the gluing, order and level-matching conditions of Z6 x Z3, and reproduce the published gauge group.*
* R7175 (numerical): *The 25 models of wide2.json (875d2707) have the published spectra in a second engine and exact D = 0 points; 77AC66683805 and 34D17760649D have no cubic Q u H_u.*

No contradice ningún R-ID registrado. Corrige el filtro F4 y la etiqueta F3 de `a2cubed-wide` (R6660 a R6666, propuestos) al integrarlos. Libres: R7176 a R7179.

## Siguiente paso

Poner la regla del momento derecho en el filtro F4 de wide-2 antes de su próxima lista. Decidir B47E8F2CB63C solo si alguien lo necesita: no está en las listas (a) ni (b).

## Uso

`wide_check.py` y `wide_check_flat.py` salen de `local-wide-check` @ b8e38125, y `lr_check_engine.py` de 546701dc, todos en PYTHONPATH. Por contenido: `wide_check_all_fields.py LISTA KEY CAMPOS.json [WIDE]`, luego `wide_check_all.py LISTA KEY CAMPOS.json OUT.jsonl` (variable WIDE = `a2cubed_wide.json`). Los que quedan sin punto: `wide_check_all_two.py`.
Entre 7 y 25 s por contenido, pico de 92 MB. `ruff` limpio; no pytest, Lean ni GitHub Actions.

---

# Criterio de aceptación, escrito antes de calcular

**Contenidos.** De los 91 que pasan los filtros de `data/a2cubed_wide.json`, los 85 que `wide-check` no miró. Además, los 25 modelos de `data/wide2.json` (`local-wide-2` @ 875d2707), contados aparte.
Orden: BA989B046878; los que están en las listas (a) y (b) de `a2cubed_filters_all_ranked.txt` (`a2cubed-filters-91`); el resto de los 85; los de wide-2. De cada uno, solo la torsión publicada.

0. **Control, primero.** El contenido 28 con `wide_check.py` sin cambios: 263 estados, 0 diferencias, un solo Q uᶜ H_u. Si no sale, no se sigue.
1. **Contra qué se compara.** Casi ninguno de los 85 tiene publicada la lista de campos. La saco con el programa del autor (`a2cubed_check_engine.py`, el motor con el que se hizo la lista), en su orden y torsión publicados.
   Mi lado es `lr_check_engine.py`, que no comparte código con él. Orden de planos 0 y las tres torsiones; el orden 1 solo si ninguna coincide.
   Se comprueba que las torsiones que no coinciden difieren, para saber que la prueba distingue.
2. **Espectro.** Pasa con 0 diferencias en el número de estados por carga (22 enteros) y sector, y si coinciden con el JSON grupo, rango, raíces de más, pares y acoplos cúbicos (número de H_u, sector, rango, entradas).
   Por sí solo: tres familias netas y nada más; k = (2, 2, 10/3); un gravitino por helicidad; ningún taquión con niveles ajustados; cargas enteras a todo nivel; Green–Schwarz exacta con c = 1/12 en todas las ternas; Tr Y = 0.
   Que el Modelo Estándar no sea un factor aparte es un dato, no un fallo. En wide-2 los pares publicados son los que quedan tras romper: ahí no se comparan los pares y se dice.
3. **Punto publicado (F3).** Con Tr q de mi espectro y el signo del repositorio (Σ|v|² q = −Tr q): parte de Cartan exacta en fracciones; D de todas las raíces ocultas; grupo que queda. Tres respuestas separadas.
4. **Punto de recambio, esfuerzo fijado aquí.** Solo si el publicado falla o deja más que SU(3) × SU(2) × U(1)_Y.
   * Paso 1: `Point.complete` de `wide_check_flat.py` sin cambios: 60 sorteos, semilla 0, una componente por multiplete.
   * Paso 2, si falla: 200 sorteos, semilla 1, y cada copia de un multiplete elige su componente.
   * Paso 3, si falla: programa lineal con todos los pesos de todos los singletes. Si el mayor soporte compatible con la parte de Cartan ya deja más que el Modelo Estándar, es **«imposible»** (vevs de singletes, dentro de este espectro). Si no, **«no encontrado»**.
   Cada punto hallado se comprueba en fracciones, con todos los generadores. No son vacíos: no se mira F = 0.
5. **La entrada común.** Las definiciones (retículo, código, ν, h, s) las leen los dos motores. Con un programa nuevo, solo con enteros y fracciones y sin importar ninguno de los dos, compruebo en todos los contenidos:
   retículo par de determinante 27 con la forma discriminante que pega con A₂³; ν automorfismo de orden 2 con la acción debida en las clases; h y s fijos por ν; φ³ = 1 y θ⁶ = 1, con la fase que aparece al elevar ν al cuadrado;
   ajuste de niveles N_g (L₀ − L̄₀) entero en los 17 sectores g = θᵃφᵇ. Las condiciones se deducen a mano en el informe. También el número de raíces del grupo, contado a mano desde L.
   Control: h cambiado al azar tiene que fallar. Se dirá qué sigue siendo común a todos.
6. **Veredicto por contenido:** «se sostiene», «se sostiene con corrección» (solo cambia el punto de D = 0) o «cae» (falla algo de 2 o de 5). Si cae, aviso en #857 y en el fichero de estado antes de seguir.

**Paradas.** Un proceso por contenido, menos de 120 MB con Unity abierto, corte propio a 180 MB; se guarda tras cada uno. **No se mira:** F = 0, protón, hexalidad, fuerzas, otras torsiones, nada nuevo del 28 ni de los seis ya hechos.
