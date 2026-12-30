- **Eslabón de la ley:** paso 3 (la marca del tres) y la frase que elige D = 4. **Decisión en 4D que cambia:** la marca del tres vale también para la clase de M1, contada de otra manera; y la frase del 4 puede pedir menos.
- **Impuesto:** cuerda cerrada y débil, supercuerda a la derecha, red derecha racional, un tercio que gira los tres planos; para D = 8, solo tripletes de color y un único campo que paga.
- **Deducido:** cuenta impar del tres y masas en tercios exactos, con la izquierda girada o no; D = 8 fuera con una desigualdad en lugar de un equilibrio.
- **Seguir o cerrar:** los tres enunciados se mantienen con hipótesis. Se cierra la comprobación.

# core-review7: la marca del tres y la frase del 4, deducidas otra vez

> **Nota del 30 de diciembre de 2026, integración 89.** En M1 la hipótesis de R14165 se cumple; esa cuenta es cero en 11 de 31 quarks y leptones con mano (`core-m1mark`, R14360).

> **Nota del 30 de diciembre de 2026, integración 87.** Registrado como R14160 a R14169, con las correcciones de la sección 4 ya puestas en el registro. Programa repetido, misma salida. Es la misma línea y el mismo modelo, no una revisión de fuera.

## Una página para el propietario

| Enunciado | Veredicto | Paso más débil |
|---|---|---|
| 1. Un tercio en los tres planos deja 3 × (un cuadrado) clases | **se mantiene**; dos frases del informe se corrigen | red derecha racional |
| 2. Lo mismo si también gira la izquierda | **se mantiene con otra cuenta**; el número de clases, no | que no quede un tamaño libre |
| 3. La mano del quark elige D = 4 | **se mantiene**, y puede pedir menos | D = 8 sigue necesitando un dato |

**1. ¿Por qué sale un tres impar?** Un plano que gira un tercio es una red de triángulos.
1. Un plano aporta un 3.
2. Dos planos aportan 3 × 3 = 9, que ya es un cuadrado: el tres se esconde.
3. Tres planos aportan 3 × 3 × 3 = 3 × 9: queda *un tres suelto*.

Todo lo demás que se haga a la cuerda multiplica por cuadrados. Por eso el tres suelto no se quita.
**¿Y si se une una media vuelta, un cuarto o un octavo?** Si hay un tercio en los tres planos, nada cambia. Si el tercio deja un plano quieto, se cuentan los planos que giran *solo* por tercios: impar, queda el tres; par, no.
- (1, 2, 3)/6: gira por tercios solo el segundo. Queda el tres.
- (1, 1, 3)/6: ninguno. Hay un tercio dentro y no deja marca en la red.

**2. ¿Y si gira también la izquierda, como en M1?** Un signo a los dos lados junta clases: la 1 y la 2 pasan a ser una sola, más pesada.
- Contar clases falla. Ejemplo: de 3 clases salen 5.
- Contarlas *con su peso* no falla: 1 + 1 + 4 + 3 + 3 = 12 = 3 × 2².

Las masas en tercios también sobreviven. Con el giro de M1 queda además una cuenta de tres en tres: la del plano que la media vuelta no toca.

**3. ¿Qué pide el 8?** Por cada doblete de quarks zurdos cuentan los antiquarks zurdos:

| Antiquarks por doblete | En D = 8 |
|---|---|
| 2 (lo que se ve) | imposible |
| 3 o más | imposible |
| 1 | solo si el color es 12 veces más fuerte que la débil |
| 0 | solo si es 6 veces más fuerte |

No hace falta un equilibrio exacto. Basta con que **no haya más quarks zurdos que antiquarks zurdos**.
*Observado, en 4D:* dos antiquarks por doblete. *Contraejemplo sin ese dato:* un doblete y un antiquark cumplen todas las sumas de D = 8.

*Demostrado a mano, con un programa exacto. Es la misma línea y el mismo modelo: una segunda deducción, no una revisión de fuera. Nada de esto explica por qué hay 4 dimensiones ni por qué hay un tres.*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14160 a R14169, propuestos. Revisa `core-allways` (R14085 a R14087), `core-otherthree` @ 5eb4f7c7 (§2.1 y §6) y `core-review6` (R14040 a R14042). Nivel árbol.
Derivación propia, guardada antes de abrir las pruebas (commit 97681285): [core-review7-derivation.md](core-review7-derivation.md). Allí digo qué había visto: enunciados, títulos y cuatro líneas sueltas de `core-allways`.
Programa: [core_review7.py](../scripts/core_review7.py); salida: [core_review7.txt](../data/core_review7.txt).

## 1. El tercio solo a la derecha

**Coincide con R14085.** El núcleo es el mismo: la red derecha K es un módulo de rango 3 sobre los números a + bω, y det K = 3³ × d². Llegué a la red final por otro camino (dividir antes por las traslaciones), con el mismo resultado: |N\*/N| = |K\*/K| × cuadrado.

**Lo que añado.**

1. **Regla completa para un giro cíclico (R14160).** Paridad del exponente de 3 = número de planos cuyo ángulo tiene orden 3, 9…, sin otros primos. Razón: la parte de orden primo con 3 actúa sobre K\*/K como la identidad, y donde no deja nada quieto borra los treses. *A mano; ocho casos en el programa.*

| Giro | Planos solo de tercios | \|K\*/K\| | Exponente de 3 |
|---|---|---|---|
| (1, 1, 1)/3 | 3 | 3 o 27 | impar |
| (1, 1, 2)/6 | 1 | 3 en E6 | impar |
| (1, 4, 5)/12 | 1 | 3 en E6 | impar |
| (1, 2, 3)/6 | 1 | 12 en A5 + A1 y D4 + A2 | impar |
| (1, 1, 0)/3, parte girada | 2 | 9 | par |
| (1, 1, 3)/6 en D6 | 0 | 4 | par: ningún tres |

2. **«Con dos planos el exponente es par» necesita hipótesis.** Vale si el tercio va solo (D = 6). En D = 4, (1, 2, 3)/6 tiene un tercio que deja un plano quieto y el exponente es impar. `core-allways` §7 lo menciona; el título de R14085 no.
3. **Contraejemplo a «hay un tercio, luego hay marca»:** (1, 1, 3)/6 sobre D6, menos dos ciclos de tres. No conserva supersimetría. Su tercio cierra sin fase izquierda. Con una fase izquierda de orden 3 el exponente sube a 2: sigue par.
4. **Orden cuatro u ocho con un tercio.** Si el tercio gira los tres planos, la prueba usa solo ese tercio: vale con cualquier añadido, conmute o no. Un giro de orden ocho y un tercio que conmute con él solo podrían compartir la red si |K\*/K| divide a 6; quedaría E6, que no tiene giros de orden 24. *Ese caso no existe.*
5. **Masas: tercios exactos (R14161).** R14086 deja abierta «una fracción más fina». Con exponente impar no hace falta: K\*/K contiene un cíclico de orden 3^(2k+1), y 3^k veces su generador tiene energía u/3, con u no divisible por 3.

**No hay recíproco.** La cuerda sin girar en el punto E8 × E8 × E6 ya tiene 3 clases. La marca es una consecuencia del tercio, no una prueba de que lo haya.

**Corrección a §6.3 de `core-allways` y a R14087.**
- Pide que todo el grupo, «también a la izquierda», sea de doses. Sobra: basta la rotación *derecha*. Coincide con R14060.
- Dice que una línea de orden tres solo izquierda puede dar tercios un número par de veces. **Es falso** con doses a la derecha. Dividir por esa línea da otra red par autodual, con la misma propiedad: K\*/K sin treses. *Ejemplo:* E8 dividido por un tercio de sus fases vuelve a ser una red sin clases.
- Lo que sí puede meter treses por parejas es una fase izquierda *atada* a un tercio derecho.

**Efecto en `core-otherthree`.** Usa solo la parte correcta, un tercio en los tres planos: §2.1 se mantiene. R14100 a R14104 no los he rehecho.

## 2. La izquierda también girada

**Enunciado (R14162).** Si K, los vectores solo derechos, tiene rango seis y un tercio gira los tres planos:

> la suma de d² sobre las clases derechas es 3 × un cuadrado.

d es la dimensión cuántica: 1 para una clase simple, 2 para dos que se han juntado. Las clases izquierdas dan la misma suma.

**Prueba.**
1. (1 − w)Γ ya no es puramente derecho, pero K tiene rango seis por hipótesis y w lo conserva. El paso de los tres planos no cambia: |K\*/K| = 3 × cuadrado. *No importa que w mueva las clases.*
2. Antes de dividir, los operadores solo izquierdos tienen peso total |K\*/K|.
3. Quedarse con los invariantes de un grupo multiplica el peso por su orden al cuadrado. Añadir operadores izquierdos de un sector girado lo divide por un entero al cuadrado: ese sector no toca la derecha, luego no mueve las clases, y cada pieza tiene d = 1.
4. Queda 3 × (racional)², y es entero. ∎

*Usa dos resultados estándar de álgebras racionales: el peso de un cociente y la igualdad entre los dos lados. Los doy por conocidos; no he abierto una referencia.*

**El número de clases no vale: contraejemplo a mano (R14163).**

- Red: A2 + A2 + A2 + E8 + E8 a la izquierda, pegada a A2 + A2 + A2 a la derecha.
- Derecha: el giro de la ley, (1, 1, −2)/6.
- Izquierda: −1 en los mismos dos A2; en un E8, media raíz; en el otro, w/3 con w² = 6.
- Cierra. Media vuelta: 4/16 + 1/4 = 1/2 a la izquierda, 1/2 a la derecha. Tercio: 6/18 = 1/3 a la izquierda, múltiplo de 1/3.
- Con la fase de tercio hay 27 × 9 = 243 clases, y el signo deja quietas 27. Salen (243 + 27)/2 + 3 × 27 = **216** clases = 3 × 72, que no es 3 × cuadrado.
- Con peso: 4 × 243 = **972 = 3 × 18²**. ✓

*He comprobado el cierre y el recuento. No he sacado su espectro.*

**Masas en tercios: sobreviven (R14164).** Se toma una carga total cuya parte derecha esté en la clase de energía u/3. Se suma sobre el grupo. Si ninguna operación deja quieto ese momento, la suma no es cero. No usa la izquierda.

**La cuenta de tres en tres (R14165).** `core-otherthree` §6 la deja abierta para M1.
1. Con el giro (1, 1, −2)/6, la media vuelta invierte los planos 1 y 2 y deja quieto el 3.
2. Por la regla de R14160, el plano 3 lleva un número impar de treses, y la media vuelta no mueve esas clases.
3. Son clases simples. La fase entre ellas y cualquier otra se suma en cada choque: es una cuenta módulo 3, y las fuerzas llevan 0.

*Hipótesis:* las demás operaciones no mueven ni desplazan el plano 3 a la derecha. En M1, según sus fichas, la segunda operación B gira solo los planos 1 y 2, con fases solo a la izquierda. **Se aplica a M1 si las fichas son completas**; no he recalculado M1.

**No es general.** Si un signo invirtiera los tres planos, 1 y 2 serían la misma clase y no quedaría cuenta de tres. El peso seguiría siendo impar. Es el caso de las 5 clases.

**Lo que falta, exacto.** Que la materia con mano de M1 lleve resto 1 o 2, y no 0, en esa cuenta. R14101 da una carga de orden mayor que 2, pero no dice que sea esta. Paro aquí.

**Hipótesis de red racional.** Basta que las dos rotaciones no compartan ningún bloque racional. Con ángulos en medios, tercios, cuartos y sextos equivale a «ningún tamaño neutro libre», como en M1. Con quintos, octavos o doceavos no: 1/12 a la izquierda y 5/12 a la derecha son el mismo bloque.
**Contraejemplo sin ella:** el mismo tercio a los dos lados, con el toro de tamaño cualquiera. K = 0 y las clases son infinitas.

## 3. La frase de la mano, en D = 8

**Sumas a mano (R14166).** a = dobletes (3,2) netos; b = antiquarks (3̄,1) netos; T = 2a − b. C, W trazas de color y débil; p₁, gravedad.

        tr C³ × [ T (tr C² − p₁) ÷ 144 + a tr W² ÷ 12 ]

El único campo que paga lo hace en proporción p₁ − k₃ tr C² − k₂ tr W². Coincide con R14042 y con k₂ N₃ = 12 n_Q (R12522).

| Caso | Qué pasa |
|---|---|
| T = 0 | el pago es cero y queda a tr W²: a = 0 |
| T < 0, más antiquarks | pide k₂ negativo: imposible |
| T > 0, menos antiquarks | k₃ = 1, k₂ = 12a ÷ (2a − b) |

**¿Se puede quitar el equilibrio?** Del todo, no: (a, b) = (1, 1), con niveles 1 y 12, cumple todas las sumas, gravedad incluida. No conozco una cuerda así.

**¿Se puede sustituir por algo más débil? Sí, por una de estas dos:**
1. **b ≥ 2a.** No hay más quarks zurdos que antiquarks zurdos. Es una desigualdad; el equilibrio exacto es un caso.
2. **0 ≤ b y α₃ ÷ α₂ < 6 a la escala de la cuerda.** A nivel árbol α₃ ÷ α₂ = k₂ ÷ k₃, y con 0 ≤ b < 2a sale 6 o más. En nuestro mundo es cerca de 3,5 a la energía del Z y baja al subir.

La segunda usa fuerzas medidas en 4D y llevadas al mundo de 8. **La primera es la mejor.** Las dos son datos de 4D; ninguna se deduce en D = 8.

**Por qué en D = 4 sale solo.** Insertar tres fuerzas de color da peso 3 − (D − 2)/2. En D = 4 es 2, y una función de ese peso no tiene término constante: T = 0. En D = 8 es 0, y la constante es libre. Es el mismo argumento de R14041, visto sin el factor de peso 12.

**Redacción propuesta (la frase de la ley está congelada; no la cambio).** En la lista de hipótesis, donde dice «el color está equilibrado», puede decir:

> «no hay más quarks zurdos que antiquarks zurdos (en D = 4 la cuerda ya obliga a que haya los mismos)».

Sigue haciendo falta «con mano, solo quarks y antiquarks llevan color»: los sextetes no están cubiertos.

## 4. Correcciones propuestas al registro

| ID | Cambio |
|---|---|
| R14085 | «with two planes the exponent is even» → «with a third alone turning two planes». Añadir la hipótesis: red derecha racional tras dividir |
| R14086 | con exponente impar, tercios exactos; la fracción más fina sobra |
| R14087 | basta que la imagen *derecha* sea de doses; quitar «no odd line on the left» |
| `core-allways` §6.3 | nota: la última observación (línea de tres solo izquierda) es falsa |
| `core-otherthree` §6 | nota: la cuenta pesada, las masas en tercios y una cuenta módulo 3 pasan a la izquierda girada; falta que la materia la lleve |
| R13000, R14041, R14042 | nota: basta b ≥ 2a |

## 5. Títulos propuestos

| ID | Title | Status |
|---|---|---|
| R14160 | For a cyclic right turn with no fixed direction and a rational right side, the parity of the power of three in N*/N is the number of right planes whose angle has order a pure power of three; a third in all three planes gives an odd power whatever else is joined | symbolic, written proof |
| R14161 | An odd power of three gives states with alpha' M^2 / 4 exactly u/3 plus an integer, u prime to 3 | symbolic, written proof |
| R14162 | With the left side turned too, a rank-six purely right lattice and a third in the three right planes, the sum of squared quantum dimensions of the classes is three times a square | symbolic, written proof from two standard results |
| R14163 | COUNTEREXAMPLE: with the left side turned the plain number of classes need not be three times a square: 216 classes of total weight 972 = 3 x 18^2 for a right turn (1,1,-2)/6 on A2 + A2 + A2 | symbolic, level matching and count only |
| R14164 | Masses in exact thirds survive a turned left side | symbolic, written proof |
| R14165 | With right turn (1,1,-2)/6 a conserved count modulo three survives a turned left side, read from the plane the half turn leaves still, if no other operation moves or shifts that plane; that handed matter carries it is not shown | symbolic, conditional |
| R14166 | In D = 8 balanced colour can be weakened to 'no more left quarks than left antiquarks': otherwise k2/k3 = 12a/(2a - b) is at least 6 for 0 <= b < 2a | symbolic |
| R14167 | COUNTEREXAMPLE: (1,1,3)/6 on D6 contains a third that leaves one plane still and its right lattice has no class of order three | symbolic, exact matrices |
| R14168 | CORRECTION to R14087: only the right rotations must have order a power of two; left-only lines of order three bring no three | symbolic |
| R14169 | Verdict: R14085, its extension to a turned left side in weighted form, and the hand sentence hold with hypotheses; none explains the 4 or the three | verdict |

R14170 a R14179 quedan libres. **Mapa:** ley, sin cambio; M1, candidato, sin cambio.

## 6. Límites y comprobaciones

- Mismo modelo que los autores, y conocía los enunciados. Lo que se nos escape a los dos sigue escapando.
- No he recalculado las 1177 + 459 cuerdas guardadas ni nada de M1.
- El programa comprueba ocho giros sobre su red, los dos recuentos, el cierre del ejemplo y la suma de D = 8. Las pruebas generales son a mano.
- Un solo campo que paga en D = 8: tomado de la literatura y de R8340, no probado otra vez.
- Corrido: `core_review7.py` y `ruff` sobre él. Ni pytest ni Lean.

**Siguiente paso, uno:** leer en la lista guardada de los 272 campos de M1 el resto módulo 3 del plano 3, y ver si Q, u, d, L, e lo llevan distinto de cero. Es una tabla, sin acoplos nuevos.
