> **CORRECCIÓN, 31 de diciembre de 2026 (después de publicar).** El punto guardado de M68 *no es un vacío*. Lo avisó el sitio 2 (rama `build-planefam` @ 20d182e5), y lo he comprobado aparte: con los signos verdaderos del grupo oculto, una ecuación F vale 0,27 en vez de cero. Los cuatro campos que aquí llamo a, b, c y d son *todos* del tipo 6, y yo tomé c por un 6̄. La materia de la SU(6) oculta es 2 × 15 + 2 × 6 + 6 × 6̄.
>
> | Qué | IDs |
> |---|---|
> | **Cae** (usaba ese punto o ese signo) | R17626 (campo 39), R17627 (regla de los corchetes), R17628 (constante nula hasta 60), R17629 (tripletes) |
> | **Queda en parte** | R17646: que ningún estado de M68 es neutro, sí; los desplazamientos de −9 500 a +10 000, no. R17648 y R17649: solo para los dos puntos de M65 |
> | **Queda** | R17624, R17625, R17645 (Σ q \|F\|² = 0), R17647 (paridades, son cuentas de cargas), R17650, y R17630: los puntos de M65 salen de otro programa, `build_sisters.vacuum`, que apaga los términos F uno a uno y no usa esos signos |
>
> *No se sabe, con esta pasada, si M68 tiene constante o elevador.* Las secciones 1 (pasos 3 a 5), 3 y la tabla de la 5 no deben usarse. La regla corregida está en [build-const](build-const.md).

**Qué se ha construido:** la búsqueda del campo que sube la energía dentro de tres vacíos guardados, M68 y los dos puntos de M65. *No está en ninguno.* De paso, la cuenta de la constante de M68 rehecha *sobre* F = 0.
**Qué predicción o elección cambia:** (1) M68 no tiene freno: su constante no vale 4 × 10⁻¹², vale cero hasta donde se ha mirado, 60 valores; (2) la escala de las supercompañeras sigue siendo elegida; (3) a la próxima cuerda hay que pedirle un *grupo* de campos que suba la energía con sus cargas compensadas, porque uno solo descoloca los escalares miles de veces m².
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio, la cancelación exacta de los términos de orden 21, la regla de los corchetes que la detecta a mano, el desplazamiento por *todos* los U(1) rotos y las paridades que quedan. Conocido: que una simetría R común a todos los términos da W = 0 cuando F = 0 ([0812.2120](https://arxiv.org/abs/0812.2120), leído el resumen).
**Elegido y calculado:** elegidos, los puntos (ya guardados) y la ventana del gravitino. Calculados, los órdenes, los tamaños y las cargas. *No* calculados, los coeficientes de los acoplos.

# build-lift: ¿quién rompe la supersimetría dentro de la cuerda?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17624 a R17630 y R17645 a R17650, solo propuestas. Un autor, un programa, sin lector. Programa: [build_lift.py](../scripts/build_lift.py). Salida: [build_lift.txt](../data/build_lift.txt). Usa `build_quiet.py` y sus datos, de la rama `build-planefam` @ 35018a7b. Sigue a [build-brake](build-brake.md).

## 1. Una página para el propietario

**Paso 1. Qué buscamos.** El freno del dilatón deja un universo de energía negativa. Para subirla a cero hace falta un campo X empujado por un producto de otros campos encendidos. Lo llamo *el elevador*.

**Paso 2. Cuánto tiene que medir.** La constante del freno es un producto de unos 19 a 24 valores de 0,37. El empujón de X debe ser *un valor más largo*. Si es dos valores más corto, tira el freno. Si es dos más largo, no llega a cero.

**Paso 3. Parecía estar.** En M68 la constante tenía 21 valores. Y hay un campo apagado cuyo empujón tiene 22, con tamaño 1,0 × 10⁻¹² frente a los 1,6 × 10⁻¹² que harían falta. *Era justo lo que pedíamos.*

**Paso 4. Por qué no está.** Varios campos de M68 son parejas, como las dos caras de una moneda, unidas por un trozo de la fuerza oculta. Las propias ecuaciones del vacío obligan a esas parejas a alinearse. Y al alinearse, los términos de 21 y de 22 valores *suman cero*. Es como el producto vectorial de dos vectores paralelos.

| M68 | Contando términos sueltos | Con las parejas alineadas |
|---|---:|---:|
| Constante | 21 valores | ninguna hasta 60 |
| Empujón del campo 39 | 22 valores | 101 |
| Empujón del campo 40 | 13 valores | 92 |

**Paso 5. Consecuencia.** M68 no tiene constante útil. *Su dilatón no está frenado*, y no hay nada que subir. Es una corrección a `build-quiet`.

**Paso 6. M65 tampoco.** Uno de sus puntos guardados se deshace antes: un término de 9 valores lo empuja mucho más que la constante, de 27. En el otro, los empujones van de 11 a 38 valores y la constante tiene 42.

**Paso 7. Un problema más hondo.** En M68 ninguna partícula sin masa carece de carga. Si un solo campo cargado hace de elevador, arrastra a los squarks y sleptones: con el candidato de M68, entre −9 500 y +10 000 veces m², según la carga. Los que bajan se vuelven inestables. *La salida es que empujen varios campos a la vez y sus cargas se compensen.*

**Paso 8. La paridad.** Ni M68 ni la M65 mirada admiten paridad de bariones o de leptones. Solo la de materia, la que deja estable al gaugino.

**Veredicto: no hay elevador en los tres vacíos.** La escala de las supercompañeras sigue elegida a mano.

*Confianza: el paso 4, a mano y con el programa por dos caminos. El 6, contado por el programa. El 7, a mano, con una estimación de los tamaños.*

---

## 2. Las condiciones de un elevador (punto 1; R17624, R17625)

W ⊃ X · f, con f un producto de L valores. La constante W₀, de N valores.

1. **Tamaño.** F_X = √3 m M_P. En unidades de cuerda, f = 1,69 |W₀| M_s/M_P.

| Gravitino, 1/α = 23 | √F_X | \|W₀\|, valores de 0,37 | f, valores de 0,37 |
|---|---|---|---|
| 10⁶ GeV | 2 × 10¹² GeV | 5 × 10⁻¹¹, 23,9 | 2 × 10⁻¹¹, 24,9 |
| 10⁷ GeV | 6 × 10¹² GeV | 5 × 10⁻¹⁰, 21,6 | 2 × 10⁻¹⁰, 22,5 |
| 10⁸ GeV | 2 × 10¹³ GeV | 5 × 10⁻⁹, 19,3 | 2 × 10⁻⁹, 20,2 |

2. **Sin salida.** X no puede tener un término de masa mayor que f. Si lo tiene, X o su compañero se mueven un poco y F vuelve a cero. *Un término lineal no basta: hay que ser también una dirección sin masa.*
3. **Quién lo para.** Con K sencillo, X resbala. Su masa puede venir de una pareja pesada de masa M acoplada a X: masa de X ≈ λ² F_X/(4πM). Con λ = 1 y M = 10¹⁷ GeV son unas 3 veces m. *Heuristic.*
4. **Familias.** Un acoplo ξ|X|²|Q|² en K cambia la masa² de los escalares en −3ξ m². Si ξ no es igual para las tres familias, mezcla sabores. Con escalares a 10⁶ GeV o más ese efecto es pequeño, pero no lo he calculado aquí.
5. **Cargas.** No solo el U(1) anómalo: *todos* los rotos. Es el apartado 5.

**¿Es natural que f tenga un valor más?** No. Las tres simetrías R de orden tres hablan así:

- X·f tiene el peso R de W, como cualquier término permitido.
- La constante tiene que *romper* el peso común. Si todos los términos lo respetan, F = 0 obliga a W = 0.

Una longitud la fijan las cargas de X. La otra, el primer término que rompe el peso. *No hay relación entre ellas.* La ventana es estrecha: por abajo, la energía queda negativa; por arriba, el freno se rompe cuando f² pasa de unas 3 veces lo justo (R17620). En f es un factor 1,8, unos 0,6 valores de 0,37. **Es un ajuste más: acertar una longitud entre unas veinte.** Y después queda el de 97 cifras.

## 3. M68: la constante que se cancela (punto 2; R17626 a R17629)

**Primera cuenta, término a término.** De los 36 campos neutros pares, cinco están apagados. Tres (127, 258 y 348) tienen términos cortos, que el vacío ya equilibra. Quedan dos:

| Apagado | Término lineal | Tamaño | Masa más corta |
|---|---:|---:|---|
| 39 | 22 valores (el más corto, 19) | 1,0 × 10⁻¹² | 6 valores, con el 348 |
| 40 | 13 valores | 2 × 10⁻⁹ | 11 valores, con el 348 |

**Segunda cuenta, sobre F = 0.** La SU(6) oculta contiene una SU(2) que une ocho valores en cuatro parejas:

  a = (136, 137), b = (245, 246), c = (366, 365), d = (152, 153).

c es del tipo opuesto. Las ecuaciones de los campos 127 y 258 son b·c = 0 y a·c = 0. Con c encendido, a y b son *paralelos*. W no cambia con esa SU(2), así que solo puede depender de seis cantidades:

| Corchete | En el vacío |
|---|---|
| b·c, a·c, [a, b] | **cero** |
| d·c, [d, a], [d, b] | distintos de cero |

**La regla de los corchetes.** Un término solo sobrevive si cada a, b y c se empareja con una d. Es decir: *número de d = número de a + b + c.*

- Los trece términos de orden 21 que encuentra el programa llevan 0 a, 3 b, 2 c y 3 d. Hace falta 3 = 5. **Son cero, todos.** *Symbolic, con las tablas del programa.*
- Los de orden 12 y 13 con solo valores, también cero.

**Comprobación por otro camino.** Se gira el vacío hasta que a, b, c y d tengan una sola componente. Quedan 27 valores, y se cuenta de nuevo:

| | Resultado |
|---|---|
| Término más corto con solo valores | 36 valores, 10⁻³⁴ |
| Orden en que se rompe el peso común | **ninguno hasta 60** (demostrado por el programa) |
| Término lineal de 39 / de 40 | 101 valores / 92 valores |
| Los mismos, dejando que 127 y 258 se muevan lo que piden los términos de 12 valores | sigue sin romperse hasta 60 |

**Resultado: en este vacío W₀ = 0 hasta términos de 60 valores.** Además F = 0 se cumple mucho más lejos de lo que se había comprobado: hasta unos 35 valores.

**Los tripletes ocultos** salen peor de lo publicado. Tres de los cinco pesan 10⁻¹¹, 2 × 10⁻²¹ y 2 × 10⁻²⁴ de la escala de la cuerda, en vez de 4 × 10⁻⁴, 6 × 10⁻⁶ y 2 × 10⁻⁷. *Numerical, órdenes de magnitud.*

**Aviso para las demás cuentas.** «La constante nace en el orden N» hay que contarlo sobre F = 0. Donde la fuerza oculta esté rota y haya parejas de componentes encendidas, el número publicado puede ser falso. *No he revisado la constante de orden 12 de M67.*

## 4. M65: dos puntos guardados (R17630)

En ellos no hay parejas de componentes ocultas, así que contar términos vale.

| Punto | Primer término cerrado | La constante | Términos lineales de los apagados |
|---|---:|---:|---|
| SU(4) oculta | **9 valores** | 27 | de 11 a 44 |
| SU(3) oculta | 27 | 42 | de 11 a 38 |

- **SU(4).** El término de 9 valores es el primero de su clase: no tiene con quién compensarse. Da F de 8 valores, unas 10⁸ veces más que la constante. *El punto se mueve: no es un vacío más allá de siete campos,* que es hasta donde se había comprobado.
- **SU(3).** Los elevadores posibles tienen 11 valores y la constante 42. Demasiado fuertes, por más de diez órdenes. Dos de ellos tienen además una masa de 10 valores, y el F puede absorberse moviéndolos.
- **El más parecido** está en el punto SU(4): un campo con empujón de 29 valores y masa de 28, frente a la constante de 27. Son dos valores de más, y el punto ya no era un vacío.
- En los dos, la mayoría de los apagados tiene masa de uno a siete valores, y en el resto la masa es también más corta que el empujón: *no son elevadores limpios.*

*Numerical; mínimos demostrados por el programa.*

## 5. El elevador no puede ser un campo solo (R17645, R17646)

**La fórmula.** Si X lleva cargas q_X de los U(1) rotos, los bosones pesados transmiten un desplazamiento. Un escalar de cargas q recibe

  Δ(masa²) = 3 m² · q · G⁻¹ · q_X,  con G = Σ |φ|² q_φ q_φ (unidades de Planck).

- Es la fórmula del U(1) anómalo de `build-brake`, escrita para todos. *Symbolic, a mano, a primer orden.*
- **Corrección a `build-brake`:** pedir que X sea neutro solo bajo el U(1) anómalo no basta.
- En general se anula si Σ q |F|² = 0, sumando sobre todos los campos que llevan F.

**¿Hay campos sin ninguna carga?** En M68, no: la norma izquierda mínima de sus estados sin masa es 2, y un campo neutro la tendría 0. *Numerical.*

**Cuánto vale.** Con las cargas del campo 39 en el vacío de M68, en unidades de m²:

| | Q | u | d | L | e | Higgs del top |
|---|---:|---:|---:|---:|---:|---:|
| Mínimo | −3 200 | −6 600 | −9 500 | −6 100 | −7 300 | – |
| Máximo | 3 500 | 4 200 | 4 100 | 10 200 | 9 000 | – |
| El del top | 3 500 | 740 | – | – | – | −4 300 |

*Heuristic en el tamaño: usa los valores del punto, algunos muy pequeños, y solo las cargas diagonales.* El signo cambia dentro de cada tipo. Los escalares positivos pesarían hasta 100 m, los negativos son inestables. **Por eso no doy masas de supercompañeras ni Higgs para este punto: el elevador no existe, y si existiera solo, el vacío caería.**

## 6. La paridad (punto 4; R17647, R17648)

| | Materia | Bariones | Leptones |
|---|---:|---:|---:|
| M68, de 65 536 elementos de orden dos | 416 | **0** | **0** |
| M65 con SU(4) oculta, de 65 536 | 1 792 | **0** | **0** |

- Se pide que las tres familias netas estén en el lado correcto. No hace falta llegar al top: ya no queda ninguna.
- En los tres vacíos la parte finita de las cargas que se conserva tiene *exactamente dos elementos*. Tampoco hay una versión de orden tres.
- Con esa paridad el gaugino es estable, y `build-brake` da de 10² a 10⁷ veces demasiada materia. *Es un punto en contra de esta clase, no una exclusión:* un universo poco caliente la salva.

## 7. Lo que pide a la próxima cuerda (R17649, R17650)

1. **Contar la constante sobre F = 0.** Con parejas de componentes, usar la regla de los corchetes.
2. **Un grupo de dos o más campos que lleven el F**, con Σ q |F|² = 0 en cada U(1) que sientan nuestras partículas.
3. **Que el peso R se rompa entre 18 y 24 valores**, y que los términos lineales sin masa queden uno por encima.
4. **Una paridad que no sea la de materia**, si se quiere evitar el exceso de gauginos.

El punto 3 es el difícil. En M68 no hay constante, en M65 con SU(3) oculta sale de 42 valores, demasiado larga, y en M65 con SU(4) oculta la tapa un término de 9.

## 8. Límites

- Tres puntos guardados, los tres de la familia de M65. No es una prueba para la clase.
- Los tamaños usan coeficientes uno.
- La cancelación usa que la SU(2) oculta es exacta y que b·c = a·c = 0. En el punto se cumplen a 10⁻¹⁷.
- M68 tiene 22 direcciones libres. La cancelación vale en todas las que conserven c encendido; donde c se apague, no la he mirado.
- Solo elevadores elementales y productos de valores. Una fuerza oculta aparte que rompa la supersimetría por su cuenta queda fuera, con el límite de `build-brake` sobre su caída.
- La paridad de M65 se ha contado con la SU(4) oculta entera.

**Ejecutado:** todas las órdenes de `build_lift.py` y `ruff`. Ni pytest ni Lean. *Error propio corregido en marcha:* durante la primera cuenta di el campo 39 por bueno; la segunda lo tumbó.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17624 | A lifter for m_3/2 of 1e6 to 1e8 GeV needs a linear term of about 20 to 25 values of 0.37, one more than the constant, and must be a massless direction | heuristic, order one couplings |
| R17625 | The length of the lifting term and that of the constant are not related by the R symmetries: the first keeps the common weight, the second must break it | symbolic argument |
| R17626 | Term by term M68 has an off field (39) with a linear term of 22 values against the constant of 21; both vanish on F = 0 | symbolic with program tables |
| R17627 | Bracket rule: with b.c = a.c = 0 a term of M68 survives only if its number of d equals that of a, b and c together; the thirteen terms of order 21 found fail it | symbolic |
| R17628 | On F = 0 the common R weight of M68 is not broken by any term up to 60 values: no constant, so no brake; corrects R17567 | numerical, integer programs with proof |
| R17629 | On F = 0 three of the five hidden triplets of M68 weigh 1e-11 to 1e-24 of the string scale; corrects R17568 | numerical, order of magnitude |
| R17630 | The stored M65 points have no lifter: closed terms at 9 against a constant at 27 (hidden SU(4)), linear terms from 11 against 42 (hidden SU(3)) | numerical, proved minima |
| R17645 | A lifter with charges q_X shifts scalar masses² by 3 m² q G^-1 q_X through every broken U(1), zero only if the sum of q times F squared vanishes; corrects R17616 and R17623 | symbolic, leading order |
| R17646 | No massless state of M68 is neutral under all charges; with field 39 as lifter the shifts run from -9500 to +10000 m² with both signs in every kind | numerical, heuristic sizes |
| R17647 | No element of order two in M68 or in M65 with hidden SU(4) acts as baryon or lepton parity on the three net families | numerical, complete |
| R17648 | The three stored vacua keep a discrete charge group of exactly two elements | numerical, exact integers |
| R17649 | Three stored vacua have no lifter; the scale of the superpartners stays chosen | numerical |
| R17650 | Ask the next string for a group of fields that share F with compensated charges, and count its constant on F = 0 | judgement |

R17651 a R17658 quedan libres.

**Mapa:** M68, *apartada*, ahora también sin constante. M65, *en reserva*: su punto SU(4) no aguanta el orden 9. «Una fuerza y una constante», *vivo en papel*, sin cuerda que lo realice. «Elevador de un solo campo», *descartado* en M68.

## 10. Siguiente paso

Uno: **aplicar la regla de los corchetes a la constante de orden 12 de M67 y a las cuatro clases que filtra el sitio 2, antes de resolver nada más.** Es una cuenta de contenidos por parejas. Si la constante sobrevive en alguna, buscar en ella dos campos con cargas opuestas que compartan el F.
