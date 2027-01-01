# build-stopfall: ¿qué frena la caída de los neutros?

**Qué se ha construido:** la energía a un lazo a lo largo de una caída, no solo su pendiente. Con los estados ligeros en ocho grupos de siete cuerdas, y *entera, con todos los estados de la cuerda*, en cuatro cuerdas a lo largo de una dirección exacta.
**Qué cambia:** el freno no está en un lazo. Las que caen con fuerza (70, 15:2, N8) no paran antes de φ² = 0,4 M_s². Una cuerda ya no se elige esperando que pare sola: se le pide que no caiga, o que tenga un producto de árbol que la pare.
**Nuevo y comprobación:** nuevo, el signo correcto de B, la ley del relevo y la energía exacta. Comprobación: la pendiente exacta en el origen repite las masas exactas de build-noswap por otro camino.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18715 a R18724, solo propuestas. Un autor, sin lector. La parte A se subió antes de calcular y queda al final sin tocar; lo que falló de ella está en el apartado 6.

## Para el propietario, por pasos

**Paso 1. El problema.** En el origen la cuerda cae: unos campos neutros se encienden solos y crecen. Sabíamos con qué fuerza empieza. No sabíamos dónde para.

**Paso 2. Qué empuja.** Al crecer, el campo φ da masa a otras partículas: M² = κ g² φ². Cada una cambia la energía del vacío.

- Un *fermión* que gana masa empuja el campo hacia fuera.
- Un *bosón* que gana masa lo empuja hacia dentro.

**Paso 3. Cada empujón se cansa.** Cuando la masa de la partícula se acerca a la de la cuerda, deja de empujar. Las de κ grande se cansan primero. Por eso el freno, si existe, es un *relevo*: al principio mandan fermiones pesados y después quedan bosones ligeros.

**Paso 4. El tamaño del relevo.** Para parar antes de φ² = 0,13 M_s² con una caída normal, la suma de κ² tendría que dar unos −50 (fermiones con signo menos). Las cuerdas dan entre −8 y +11. *Falta un factor de seis o más.*

**Paso 5. Los casos.** La tabla dice cuánto queda del empujón inicial al crecer el campo.

| cuerda | empujón en el origen | en φ² = 0,13 | en φ² = 0,5 | ¿para? |
|---|---:|---:|---:|---|
| N8, primer grupo | −0,029 | −0,028 | −0,026 | no |
| N34, once campos | +0,001 | +0,001 | +0,0005 | no cae |
| 70 (ejemplo) | −0,046 | −0,046 | −0,045 | no |
| 15:2 | −0,075 | −0,071 | −0,063 | no |

Es la energía media por φ², en g² M_s². Por debajo del cero, cae.

**Paso 6. La prueba exacta.** En cuatro cuerdas hay una dirección que se puede calcular entera. He sumado *todos* los estados. El empujón inicial sale igual que con mis integrales de masas: −0,0108 contra −0,0109. Y las que empiezan cayendo siguen cayendo más allá de φ² = 5 M_s², donde la cuerda ya no se parece a lo que era.

**Paso 7. Una sorpresa en esa prueba.** En una dirección de la 42 el origen está quieto, pero es un hoyo pequeño: hacia φ² ≈ 0,4 M_s² la energía ya es menor que en el origen. *Ser estable en el origen no basta.*

**Paso 8. Qué hacemos con esto.** Buscar el freno en el árbol: un producto de cuatro de los campos que caen. Ese sí crece deprisa y puede parar cerca de 0,2 M_s².

## Fórmula de B, lista para usar (build-vac34)

Campos encendidos φ_a con pesos x_a = |φ_a|² ÷ φ², Σ x = 1, y D = F = 0. Cada estado gana M² = κ g² φ². Con t = g² φ² ÷ M_s²:

    V(φ) − V(0) = μ_ex g² M_s² φ² − (M_s⁴ ÷ 32π⁴) Σᵢ ± nᵢ [ J(π κᵢ t) − J(0) + π κᵢ t · π/3 ]

+ bosones, − fermiones; nᵢ, grados de libertad reales; μ_ex, la masa² media exacta en el origen en g² M_s². A orden φ⁴:

    V₄ = (g⁴ φ⁴ ÷ 64π²) Σᵢ ± nᵢ κᵢ² · ln(κᵢ t ÷ 0,84).

Las κ:

- **fermiones que quedan:** una pareja cuyas cargas suman las de φ_a (o las opuestas) recibe masa g|φ_a|. κ son los autovalores de A·A, con A la matriz de esas entradas √x_a. Dos grados por autovalor.
- **bosones ordinarios:** la misma cuenta con los *fermiones que faltan*: uno por escalar ordinario, uno por raíz que queda y uno por cada dirección de Cartan (entrada g p_a φ_a). Dos grados por autovalor.
- **impares:** κ = Σ_a K_a x_a, con el K de siempre. Dos grados por escalar complejo.

Control: STr κ ÷ 2, en unidades 1/48π², tiene que dar la masa² media de la regla. Programa: `build_stopfall.py line N34 CAMPOS`, o `vac N34 CAMPOS` con la numeración de build-vac24.

## 1. Resultado por cuerda

κ = M² ÷ g² φ², φ² = Σ |φ_a|², g² = 0,39 (1/α = 32). STr cuenta grados reales, bosones menos fermiones. `numerical`; estados ligeros, más la masa exacta del origen donde se dice.

| cuerda y grupo | μ regla | μ exacta | STr κ | bosones κ² | fermiones κ² | **STr κ²** | primer impar negativo en φ² |
|---|---:|---:|---:|---:|---:|---:|---:|
| **N8**, primer grupo, 10 campos | −0,0113 | −0,0292 | −10,7 | 5,6 | 8,7 | **−3,2** | 0,51 |
| **N34**, 11 campos de build-free70 | +0,0014 | – | +1,3 | 5,6 | 3,7 | **+1,9** | 0,07 |
| 70, 6 campos | −0,0357 | −0,0459 | −33,8 | 20,7 | 9,9 | +10,8 | **0,11** |
| 15:2, 4 campos | −0,0633 | −0,0746 | −60,0 | 11,4 | 19,0 | −7,6 | 0,07 |
| N24, neutro más bajo de la regla | −0,0106 | – | −10,0 | 7,3 | 7,3 | +0,1 | 0,004 |
| N24, 11 campos de build-vac24 | −0,0014 | – | −1,3 | 5,9 | 5,4 | +0,5 | 0,02 |
| 42, 4 campos | −0,0218 | −0,0300 | −20,7 | 10,3 | 9,0 | +1,3 | 0,44 |
| 100, 7 campos | −0,0080 | −0,0168 | −7,6 | 8,1 | 10,8 | −2,7 | 0,06 |

- **Control:** la masa² media sacada de STr κ coincide con la de la regla en los ocho casos.
- Tamaños de N34 y de los 11 de N24: los más iguales que cumplen D = 0. Con otros tamaños cambian μ y la última columna; build-free70 halló 0,89 para N34 con los suyos.
- Los signos de los acoplos no están calculados. Al azar, STr κ² cambia de −3,2 a −2,4 en N8 y de 0,1 a 0,7 en N24; en N34, 70 y 15:2, nada.
- **Última columna:** ahí se enciende otro campo y la dirección deja de valer. Es φ² = m₀² ÷ (|κ| g²), con m₀² el impar más bajo (exacto, salvo 15:2 por build-fallen y 100 por la malla sencilla) y el κ más negativo; si no son el mismo campo, es una cota por abajo.
- **En la 70** son dobletes débiles que sienten la fuerza que confina. *La caída de la 70 acabaría rompiendo la débil* en φ² ≈ 0,11. Otra razón para apartarla.
- **En la N8** hay margen: nada impar se enciende antes de 0,5.

**Condición de freno en φ\*², a orden φ⁴.** Con t\* = g² φ\*² ÷ M_s²:

    STr κ² ≈ − 32π² |μ| ÷ [ t* (ln(0,84 ÷ κ t*) − ½) ].

Para φ\*² = 0,13 (t\* = 0,05), κ = 0,2 y |μ| = 0,03 da −48. Para que −8 bastara, |μ| tendría que ser 0,005 o menos. `symbolic` la fórmula, `heuristic` su uso con un κ medio.

## 2. Por qué el signo no salva a nadie

El signo de STr κ² *cambia* de una cuerda a otra. Lo que no cambia es el tamaño. Un campo de tamaño φ reparte masa entre unos 100 a 560 grados de libertad, cada uno con κ entre 0,05 y 0,3. La suma de κ se acumula y da la caída; la de κ² queda pequeña, porque cada κ² es pequeño y bosones y fermiones van repartidos.

*En una frase:* **la caída viene de muchos estados ligeros, y los estados ligeros tardan en cansarse.**

**Qué contenido ayudaría:** que el grupo dé masa a pocos fermiones con κ cerca de 1 y a muchos bosones con κ pequeño. Como condición para elegir cuerda es débil. Es mejor pedir |μ| menor que 0,005.

La ley de los gemelos entra como dice A5: solo cuentan los múltiplos con traza de u distinta de cero. *No he comprobado la suma de caracteres por separado*; solo su consecuencia, la suma directa de estados.

## 3. La energía exacta en un módulo

**La dirección.** Tres campos del cajón 0 y del plano 3 cuyas raíces suman cero. Forman una SU(3) en la que la operación actúa como un ciclo de tres. Encenderlos por igual inclina la red entre el plano de esa SU(3) y el plano 3. Solo lo notan los 16 sectores de t³; los otros 128 no dependen de φ. Relación: t = g² φ² ÷ M_s² = 4 sh² η, con η la inclinación. `symbolic`

**Los controles.** El E6 derecho en los dos marcos da lo mismo con error 2·10⁻⁶ sobre 1. Malla más fina: cambia menos de 1,5 %. Pendiente en el origen contra las masas exactas: `numerical`

| dirección | V ÷ t exacta en t = 0,0036 | masa² media exacta | regla |
|---|---:|---:|---:|
| 87: 113, 117, 118 | +0,0459 | +0,048 | +0,0338 |
| 81: 161, 170, 177 | −0,0013 | −0,0002 | +0,0169 |
| 42: 121, 129, 132 | −0,0108 | −0,0109 | −0,0056 |
| 42: 86, 87, 92 | +0,0044 a +0,0049 | +0,0051 | 0 |

Dos cálculos sin una sola integral en común. Acuerdo dentro de 0,002, el error conocido de las masas.

**La curva,** V ÷ t en unidades M_s⁴. El intervalo es el cambio con la fase del campo:

| dirección | t = 0,04 | 0,16 | 0,67 | 2,3 | 5,5 |
|---|---:|---:|---:|---:|---:|
| 87 | +0,042 | +0,035 | +0,020 | +0,007 | +0,003 a +0,001 |
| 81 | −0,0035 | −0,0075 a −0,0081 | −0,012 a −0,018 | −0,006 a −0,030 | −0,003 a −0,027 |
| 42, primera | −0,0114 | −0,0121 | −0,012 a −0,013 | −0,007 a −0,012 | −0,003 a −0,009 |
| 42, segunda | +0,002 a +0,004 | −0,002 a +0,002 | −0,007 a 0 | −0,0085 a 0 | −0,004 a 0 |

- **Las que empiezan cayendo no paran** hasta t = 5,5 con las dos fases probadas.
- **La segunda de la 42** es un mínimo en el origen con una salida: en una fase la energía ya es menor que la del origen en t = 0,16, φ² ≈ 0,4.
- En esa misma fase toca fondo cerca de t ≈ 4, φ² ≈ 10 M_s². Es el único fondo hallado, y está a la escala de la cuerda. No he comprobado si allí aparece un taquión.
- La 100 y la 47 dan en su dirección los mismos números que la primera de la 42, con seis cifras. No he buscado por qué.

**Lo que añade la cuerda pesada.** Comparo la exacta con la fórmula de estados ligeros y μ exacta. El error en V ÷ t es:

| t | φ² | error máximo visto |
|---:|---:|---:|
| 0,04 | 0,10 | 0,002 |
| 0,16 | 0,42 | 0,005 |
| 0,67 | 1,7 | 0,010 |

El trozo pesado es del tamaño del ligero: *c no se puede despreciar para hallar el freno, pero es pequeño frente a caídas de 0,03 a 0,075.* Así que el «no para» de la 70, la 15:2 y la N8 es firme hasta φ² ≈ 0,4, suponiendo que su error es como el de estas direcciones. `heuristic` esa extensión

**Un término que faltaba en A7.** La energía depende de la fase de φ₁φ₂φ₃: hay un término φ³ a un lazo. Existe cuando tres campos encendidos tienen cargas que suman cero. En los grupos de la tabla 1 los productos posibles son de cuatro campos o más, y pesan menos.

## 4. Respuesta a las preguntas del encargo

| pregunta | respuesta |
|---|---|
| ¿es el orden completo? | no: faltan un φ⁴ de estados pesados, igual de grande, y un φ³ si tres campos encendidos se anulan |
| ¿qué signo frena por debajo de M_s? | STr κ² < 0, exceso de fermiones. Al revés que con campos grandes |
| ¿qué cancela la ley de los gemelos? | los múltiplos con traza de u igual a cero, a todo orden |
| ¿c se puede ignorar? | para decir «no para», sí con caídas grandes; para decir dónde para, no |
| ¿tamaño del freno? | φ² de orden M_s² ÷ g², salvo casi cancelación en el origen |
| ¿N8 y N34? | N8 cae sin freno hasta donde calculo. N34 no cae por esa dirección según la regla; su tamaño hay que elegirlo |

## 5. Impuesto, deducido, límites

- **Impuesto:** cuatro dimensiones, los giros, las redes, V y los grupos encendidos. 1/α = 32 es un número elegido; solo traduce t a φ².
- **Se rompe de las 32:** la supersimetría en el espacio-tiempo.
- Un lazo. Dos lazos pesan g² N ÷ 16π², unos 0,2 con N = 100. Podrían mover el freno, no crearlo a un tamaño diez veces menor. `heuristic`
- F y D iguales a cero a tercer orden. Los productos más largos no están en V.
- Los K de los impares son de cuarto orden; fuera de φ² ≈ 1 no valen.
- En N34 falta la masa exacta de los once campos. Con μ = 0,001 y error de la regla de 0,006, *el signo de su pendiente no está decidido*.
- El módulo exacto es una clase especial de dirección: un solo plano. No demuestra nada sobre los grupos de la tabla 1.

## 6. Lo que falló de la parte A

- **A9b:** aposté el mismo signo de STr κ² en todas. Cambia.
- **A9c:** los impares de la 70 tienen K *solo negativo*, no de los dos signos.
- **A9a:** acertó.
- **A7:** no mencionaba el término φ³.

## 7. Títulos propuestos para el registro

- **R18715** `symbolic`: por debajo de M_s, un exceso de fermiones en STr M⁴ sube la energía a orden φ⁴; el freno de un lazo pide STr κ² < 0.
- **R18716** `symbolic`: con los estados ligeros, cada fermión que gana masa empuja hacia fuera a todo φ y cada bosón hacia dentro; el freno es un relevo entre κ grandes y pequeños.
- **R18717** `symbolic`: en los cajones pares, STr f(M²) es la suma sobre multipletes de la madre con signo u; un múltiplo de la fuerza entera entra con su traza de u.
- **R18718** `numerical`: STr κ² en ocho grupos de siete cuerdas, entre −7,6 y +10,8; la traza de κ repite la regla.
- **R18719** `numerical`: N8 a lo largo de su primer grupo no para hasta φ² ≈ 0,4 M_s², y ningún impar se enciende antes de 0,5.
- **R18720** `numerical`: N34 a lo largo de once campos tiene pendiente +0,0014 por la regla, sin decidir.
- **R18721** `numerical`: la 70 enciende dobletes débiles impares en φ² ≈ 0,11 M_s² de su propia caída.
- **R18722** `symbolic`: tres campos del cajón 0 y plano 3 con raíces de suma cero son un módulo exacto, t = 4 sh² η, que solo notan los sectores de t³.
- **R18723** `numerical`: la energía exacta en ese módulo repite las masas exactas del origen dentro de 0,002 en cuatro direcciones, y las que caen siguen cayendo hasta t = 5,5.
- **R18724** `numerical`: una dirección de la 42 es estable en el origen y baja por debajo de él en φ² ≈ 0,4 M_s².

## 8. Siguiente paso exacto

Freno de árbol en la N8. Su primer grupo tiene diez campos. Listar los productos de cuatro y cinco de esos campos que permiten las cargas de los dos lados, y calcular el tamaño λ del menor. Un producto de cuatro da V ≈ λ² g⁴ φ⁶ ÷ M_s², que con μ = −0,03 pararía en φ² ≈ 0,16 M_s² ÷ λ. `heuristic` Si no hay ninguno de cuatro ni de cinco, la N8 no para donde se puede calcular.

**Líneas para el mapa:** «freno de un lazo: *descartado* para caídas de 0,03 o más»; «N8: *abierto*, cae sin freno de un lazo»; «N34: *candidato*, no cae por su dirección según la regla»; «70: *apartada*, además rompe la débil al caer».

**Archivos:** `scripts/build_stopfall.py`, `data/build_stopfall.txt`. Para las cuerdas N hace falta `build_vac24.py` (rama build-excess) y la lista de build-freeweak en `local/onetest/other`.

## A. A mano, antes de calcular

Un campo encendido de tamaño φ da a otros estados masa Mᵢ² = κᵢ g² φ². El número κᵢ sale de los productos de árbol. g es el acoplo y M_s² = 1/α′.

**A1. Lo que aporta cada estado.** La cuerda corta la integral en M_s: el tiempo propio τ₂ solo recorre la región fundamental F. Cada grado de libertad bosónico da

    v(M) = − (M_s⁴ ÷ 32π⁴) J(x),   x = π M² ÷ M_s²,   J(x) = ∫_F d²τ τ₂⁻³ e^(−x τ₂).

Un fermión da lo mismo con el signo cambiado. Desarrollando en x:

- orden φ²: + M² M_s² ÷ 96π². Es la regla de contar que ya usábamos (U = 1/48π² por escalar complejo). `symbolic`
- orden φ⁴: (M⁴ ÷ 64π²) · ln(M² ÷ 0,84 M_s²). Ahí está la c del encargo, para los estados ligeros: no es libre, la fija F. `symbolic`

**A2. El signo de B, al revés de lo que parece.** Por debajo de M_s el logaritmo es *negativo*. Por tanto un bosón baja la energía a orden φ⁴ y un fermión la sube. *Para frenar por debajo de M_s hace falta B < 0: exceso de fermiones en M⁴.* Un B > 0 solo frenaría por encima de M_s, donde la fórmula no vale.

**A3. Pero el orden φ⁴ engaña.** J decrece siempre y es convexa. Entonces, sumando todos los órdenes de los estados ligeros:

- cada fermión que gana masa empuja hacia fuera, *siempre*;
- cada bosón que gana masa empuja hacia dentro, *siempre*;
- el empujón es h(x) = ∫_F d²τ τ₂⁻² e^(−x τ₂), y se apaga cuando la masa del estado llega a M_s ÷ √π.

La fuerza a lo largo de la dirección es

    dV/dφ² = (g² M_s² ÷ 32π³) Σᵢ ± κᵢ h(π κᵢ g² φ² ÷ M_s²),   + bosones, − fermiones.

Si los fermiones que ganan masa no tienen bosones detrás, no hay freno nunca. **El freno es un relevo: los estados con κ grande se apagan antes; los de κ pequeño quedan mandando.**

- El origen cae si Σ ± κ < 0: ganan los fermiones.
- La caída se para si *los estados más ligeros de los que ganan masa son bosones*. En φ⁴ eso se ve como STr κ² < 0 con STr κ < 0: fermiones pocos y pesados contra bosones muchos y ligeros.

`symbolic`, suponiendo solo los estados sin masa del origen.

**A4. El tamaño.** El apagado ocurre en π κ g² φ² ≈ M_s². Con κ ≈ 1/2 y g² = 0,39 (1/α = 32) sale φ² ≈ 1,6 M_s². *Salvo casi cancelación de Σ ± κ en el origen, el freno de un lazo está en φ² de orden M_s² ÷ g², no en 0,03 ni en 0,13.* Con casi cancelación, a primer orden:

    φ²(freno) ≈ |STr κ| M_s² ÷ [ 3 g² |STr κ²| · (ln(0,84 ÷ κ g² φ²) − ½) ].

**A5. Qué cancela la ley de los gemelos.** La operación t se escribe t = (−1)^F · u, y u conmuta con la supercarga de la madre t². Cada supermultiplete de la madre tiene u = ±1. Con u = +1 sobreviven sus bosones; con u = −1, sus fermiones. Los campos encendidos tienen u = +1, así que las masas de árbol no mezclan los dos grupos. Entonces, para cualquier función f de la masa,

    STr_pares f(M²) = Σ_multipletes u · n · f(M²).

Los múltiplos de la fuerza de la madre que siguen enteros (los gemelos) tienen todos la misma masa. Cada uno entra con su *traza de u*:

| múltiplo de SU(5), con u = (+,+,+,−,−) | traza de u |
|---|---:|
| 5 | 3 − 2 = +1 |
| 10 | 3 + 1 − 6 = −2 |
| 24 | (+1)² − 1 = 0 |

*Esta es la regla de suma sin dirección:* B es una suma de caracteres de u. Los múltiplos con mitad y mitad no cuentan, a ningún orden. Lo que queda son singletes, múltiplos con traza y los cajones impares. `symbolic`

**A6. Los cajones impares.** No tienen madre. Sus escalares ganan κ = Σ K φ²/φ² total, con cualquier signo. Si κ < 0, empujan hacia fuera y acaban encendiéndose. Sus fermiones, si los hay, cuentan como fermiones.

**A7. ¿Es el orden completo?** Falta:

- los estados pesados de la cuerda: cambian m² en el origen (lo mide la diferencia entre masa exacta y regla) y añaden un φ⁴ sin logaritmo;
- las correcciones de árbol a M² de orden g⁴φ⁴ ÷ M_s². Entran igual que c. *Por eso c no se puede despreciar cuando κ g² φ² llega a M_s²*;
- que D y F se ajustan. El ajuste es δφ² ≈ |μ| M_s² y solo suma una constante cuando φ² es mayor;
- dos lazos: g² N ÷ 16π².

**A8. Un control exacto.** Hay direcciones que son módulos exactos: campos del cajón 0 *en un solo plano* con suma de cargas cero. En el plano 3 el giro es 4/12, así que solo los sectores con potencias de t³ notan φ. Ahí V(φ) se puede escribir entero, con todos los estados pesados: es un tercio del de la cuerda t³, con la red inclinada entre un plano izquierdo y el plano 3. Lo usaré para medir el error de A3.

**A9. Apuestas.** (a) En la 70, los fermiones mandan y no hay freno por debajo de φ² = 0,3 M_s². (b) Las cuentas de N24 y 15:2 salen del mismo signo. (c) Los impares de la 70 tienen K de los dos signos, y los negativos cambian de signo antes de cualquier freno.
