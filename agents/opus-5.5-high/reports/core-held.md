**Decisión en 4D que cambia: la ley no gana una tercera frase. «Una cuerda cerrada débil solo puede sujetar su intensidad en 4 dimensiones» es falsa como está escrita. Queda un techo con condiciones, «4 como mucho», que es una selección y no una causa. Y ninguna de M1, M61, M62 y M56 tiene hoy las dos fuerzas ocultas que harían falta.**

# core-held: ¿solo en cuatro dimensiones se sujeta la intensidad?

> **Nota del 30 de diciembre de 2026, integración 84.** Registrado como R13580 a R13591; un autor. Repetido el programa, misma salida. Un test rehace la condición de equilibrio en cualquier D.

## Una página para el propietario

**El problema.** En una cuerda cerrada, la intensidad g de todas las fuerzas es un campo. En 4D, si nada lo sujeta, rueda.

**Paso 1. Con potencias.** La energía es una suma: un término sin lazos, uno con un lazo, uno con dos. Cada uno lleva g² más que el anterior. Dos vecinos solo se frenan si sus números son muy distintos, o si g es grande. *Vale igual en 3, 4, 5… 10 dimensiones.*

**Paso 2. Con fuerzas ocultas.** Una fuerza de color débil deja una energía diminuta, e^(−c/g²). Dos fuerzas parecidas tiran en contra y se frenan con g pequeña. Por dimensión, con fuerza 1/25:

| dimensiones | qué hace la fuerza al alejarse | energía que deja (cuerda = 1) | ¿dos se frenan con g pequeña? |
|---:|---|---|---|
| 2 | crece muy deprisa | 0,03 | no se puede ni preguntar: no hay gravedad con la que medir |
| 3 | crece deprisa | 0,0003 | no: las dos van con la misma potencia, g⁶ |
| **4** | **crece muy despacio** | **10⁻²⁵** | **sí** |
| 5 a 10 | se apaga | ninguna | no hay con qué |

**Por qué 4 aquí.** La cuerda barre 2 dimensiones (su largo y el tiempo). Su pareja magnética, la que siente 1/g², barre D − 4. *Sigue tú:* en 10 barre 6; en 6 barre 2; en 5 barre 1. En 4 barre 0: es un suceso en un punto, y cabe en un mundo sin fin.

**Paso 3. Lo que rompe la frase.** Hay otras formas de sujetar:

1. **En 7 dimensiones**, cerrando una esfera de 3 con mucho flujo. Es una cuerda cerrada, sin supercompañeras, y g sale tan pequeña como se quiera. *Publicado en 2016; rehecho aquí.*
2. **En 3 dimensiones**, también con flujo. Y además: *un mundo de 4 ya sujeto, con una dirección cerrada en círculo, es un mundo de 3 sujeto.*

   En los casos de flujo la energía es negativa y el mundo se curva a un tamaño parecido al de la esfera: en 7D, 3,5 veces su radio. No es un mundo mucho mayor que su interior. El círculo, en cambio, no tiene ese defecto.

**La frase que aguanta, con condiciones.** *Si la cuerda es débil, si su mundo es plano y conserva las supercompañeras hasta que actúa la fuerza oculta, y si su intensidad está sujeta, entonces tiene 4 dimensiones grandes o menos.*

- En 5 o más, con supercompañeras, g no rueda: está quieta en *cualquier* valor. Lo descarta la observación, no la lógica.
- Sin supercompañeras a la escala de la cuerda, los lazos ganan a la fuerza oculta por **10¹³ o más** (gravitino hasta 10¹⁰ GeV). La ventaja del 4 desaparece.

**¿Cabe con el 24?** Sí. Quitadas las nuestras quedan 18 sitios como mucho. Caben SU(8) y SU(9), que ocupan 15, y dan 1/25 con un gravitino de 10⁷ a 10⁹ GeV. Pero 1/25 no sale solo: hay que elegir las masas ocultas. Con dos fuerzas iguales en todo lo demás, g sale enorme.

**¿Nuestras cuerdas?** M1, M61 y M62: ninguna fuerza oculta en su punto. M56: una, SO(8). **Hacen falta dos.**

**Veredicto.** *La frase cae.* Lo que queda es un **techo**, «4 como mucho», y sirve para **seleccionar**. No es una causa: nada obliga a que g esté sujeta, y los mundos planos de 5 a 10 con supercompañeras ni siquiera ruedan.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13580 a R13591, solo propuestas. Un autor, sin revisar. Programa: [core_held.py](../scripts/core_held.py), 2 segundos, 7 comprobaciones; salida en [core_held.txt](../data/core_held.txt). No construye cuerdas.

## 1. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Cuerda cerrada débil con un solo lado con espín (heterótica); mundo plano o casi | IMPUESTO |
| Supersimetría entera hasta la escala de la fuerza oculta | IMPUESTO; palabra nueva, no está en la frase congelada |
| La intensidad no cambia y no se ve un campo ligero que lo haga | OBSERVADO, en 4D |
| Dos órdenes vecinos: g² = 2A / (D·B) y energía negativa, para todo D > 2 | DEDUCIDO; *simbólico* |
| Energía cero por potencias: dos números ajustados, los mismos en todo D | DEDUCIDO; *simbólico* |
| Energía e^(−c/g²) de una fuerza de color, solo en D = 4 | DEDUCIDO a un lazo; *conocido* |
| Dos fuerzas ocultas sujetan g en D = 4 | CONOCIDO desde 1990 más o menos, con masas ocultas elegidas |
| D = 7 con flujo, g pequeña | **CONTRAEJEMPLO**; *publicado, numérico* |
| D = 3: flujo, o un mundo 4D sujeto cerrado en círculo | **CONTRAEJEMPLO**; *publicado* |
| D = 5 a 10 con supersimetría: g quieta en cualquier valor | **CONTRAEJEMPLO** a «si no se sujeta, rueda» |

## 2. Las potencias (*simbólico*)

V_S es la energía en unidades de la cuerda. Con la gravedad fija, la energía es

    V  =  g^(2D/(D−2)) · V_S        exponente: 6 en D = 3; 4 en 4; 10/3 en 5; 3 en 6; 8/3 en 8; 5/2 en 10

    V_S  =  −A / g²  +  B  +  C g²  + …

- **Dos términos.** El freno está en g² = 2A/(D·B). Es un mínimo, y ahí V_S = −B(D − 2)/2, negativa. g es pequeña si A es pequeña, es decir, si el interior es *grande*. El encargo decía «solo a g de orden uno»: con flujos enteros grandes no es cierto.
- **Energía cero.** Pide A : B : C = g⁴ : −2g² : 1. El factor de D desaparece. A 1/α = 25, el primer término ha de ser 10⁻⁵ de lo natural y el segundo, 6 · 10⁻³. Son dos ajustes, iguales en 4 y en 10. *No está prohibido en ninguna dimensión.*

## 3. Las fuerzas ocultas

- **D > 4.** Una fuerza débil nunca se hace fuerte (R13521). El instantón de color, que en 4 es un punto, en D es un objeto de D − 4 dimensiones: en un mundo plano y sin fin su acción es infinita.
- **D = 3.** La escala es g²N. Dos fuerzas dan c₁g⁶ + c₂g⁶: una sola potencia. Para frenarse habría que ir a g²N de orden 4π, que ya no es débil para ese grupo. Con N cercano a 20 eso son valores de 1/α parecidos a 20: *aquí la exclusión es floja y depende de llamar débil a g²N, no a g².*
- **D = 2.** El factor 2D/(D − 2) es infinito. No se puede decir nada.
- **D = 4 con supersimetría.** El freno conocido tiene energía −3 × (gravitino)² × (Planck)². Para llevarla a cero hace falta una constante ajustada ([Kallosh y Linde](https://arxiv.org/abs/hep-th/0411011)) o una subida que no conocemos.

**Los lazos en D = 4, con 1/α = 25** (*orden de magnitud*):

| de dónde viene la rotura de supersimetría | lazos ÷ profundidad del freno |
|---|---|
| de la propia fuerza oculta, compañeras con la masa del gravitino | S / 7500; con S = 600, 0,08: **aguanta** |
| de la cuerda, gravitino que tocaría 10¹⁰ GeV | número de lazo permitido 3 · 10⁻¹⁵; el natural es 0,03 a 0,12: **no aguanta** |
| de la cuerda, 10⁸ GeV | permitido 3 · 10⁻¹⁹: **no aguanta** |

S es la suma de masas al cuadrado, con signo, en unidades del gravitino; 600 es un ejemplo, no un cálculo de ninguna cuerda.

## 4. Contraejemplos, uno a uno

| Intento | Dimensiones | ¿Rompe la frase? |
|---|---|---|
| Esfera S³ con flujo n y energía de un lazo, sin supersimetría | 7 | **Sí** |
| Esfera S⁷ con flujo y campos de color interiores | 3 | **Sí** |
| Heterótica supersimétrica con flujo | solo 3 | **Sí**, por abajo |
| Mundo 4D sujeto × círculo | 3 | **Sí**, y sin el defecto de la curvatura |
| Tipo II con planos orientados y flujos | 4 y 3 | Sí para «cuerda débil»; no es cerrada pura |
| Cinco-brana envuelta, e^(−1/g²) | necesita 6 cerradas: 4 o menos | No: da el mismo techo |
| Efectos e^(−1/g) | hasta 10 | No sujetan nada conocido, pero quitan la palabra «solo» a las exponenciales |
| g exactamente quieta | 5 a 10 | Sí para «si no, rueda» |

- **D = 7.** De [Mourad y Sagnotti](https://arxiv.org/abs/1612.08566), para la cuerda SO(16) × SO(16). He resuelto las dos ecuaciones: g = 0,12; 0,012; 0,0012 para n = 10²; 10⁴; 10⁶. Sale g²R²Λ = 1, como en su artículo. La longitud del mundo curvo me da √12 = 3,46 veces R, a mano y por programa. Su fórmula general da lo mismo; su límite final (1/4R²) daría 2. *Creo que es una errata; no cambia nada.*
- **¿Dura?** [Basile, Mourad y Sagnotti](https://arxiv.org/abs/1811.11448) encuentran un modo inestable, que se quita dividiendo la esfera por dos. No he mirado otras inestabilidades.
- **Con supersimetría**, [Beck, Gutowski y Papadopoulos](https://arxiv.org/abs/1505.01693) muestran que los mundos curvos de este tipo solo existen en D = 3. Para D > 3 lo dan sin más hipótesis, a dos órdenes. *Por eso en 5 o más, con supersimetría, no hay ni flujo ni fuerza que sujete g.*
- **Círculo.** [Arkani-Hamed y otros](https://arxiv.org/abs/hep-th/0703067): nuestro propio mundo, cerrado en unas 20 micras, tiene vacíos de 3 dimensiones con el radio sujeto. La longitud de ese mundo curvo es unas 10³⁰ veces la del círculo.
- **Tipo II.** [DeWolfe y otros](https://arxiv.org/abs/hep-th/0505160) en 4 y [Farakos y otros](https://arxiv.org/abs/2005.05246) en 3: g pequeña y mundo mucho mayor que el interior, *con potencias*. No conozco un caso así en 5 o más; no he buscado a fondo.
- **e^(−1/g).** [Silverstein](https://arxiv.org/abs/hep-th/9611195) los halla en heteróticas compactas; [Álvarez-García y otros](https://arxiv.org/abs/2407.20319) los defienden en 10 dimensiones. Con supersimetría en 5 o más no pueden dar energía a un mundo plano. Sin ella los tapan los lazos.
- **g quieta.** Un campo sin masa que cambia todas las fuerzas se notaría en 4D. Hay una salida conocida, que los lazos lo desacoplen ([Damour y Polyakov](https://arxiv.org/abs/hep-th/9401069)). Eso se mide en 4: para 5 a 10 no hay observación propia.

## 5. El enunciado que queda

> Hipótesis: (1) cuerda heterótica débil; (2) mundo plano sin fin a todos los órdenes en g, con supersimetría entera hasta la escala de la fuerza oculta; (3) interior sin tamaño comparable al del mundo; (4) g sujeta, con g y g²N pequeñas.
> Conclusión: D ≤ 4.

- **Por qué cae D ≥ 5.** Ahí la supersimetría mínima tiene 8 cargas, no 4. No hay función W que dé energía a g en un mundo plano. *Conocido; no he abierto una fuente que lo diga para todos los D.*
- **Por qué no baja a «= 4».** D = 3 entra por el círculo. Se quita con lo que ya usa la frase congelada: el quark distinto de su antiquark. Entonces esta frase no añade nada por abajo.
- **Qué aporta.** Un segundo motivo contra 5 a 10, independiente de la mano del quark, *a cambio de imponer la supersimetría*.
- **Cuerdas a las que se aplica.** M1, M56, M61 y M62 la tienen. M50 y 610, no.

## 6. El sitio que deja el 24 (*rango; sin construir ninguna cuerda*)

22 cargas menos 4 nuestras: 18. A nivel 1. P₁/P₂ es cuánto rebajan sus masas ocultas a la fuerza mayor.

| Pareja | sitio | 1/α con P₁/P₂ = 1; 3; 10 | para 1/25 | gravitino a 1/25 |
|---|---:|---|---:|---:|
| E7 y SO(22) | 18 | 0; 31; 66 | 2,4 | 3 · 10¹³ GeV |
| E6 y SU(13) | 18 | 0; 27; 57 | 2,7 | 2 · 10¹¹ |
| SU(11) y E6 | 16 | 0; 23; 48 | 3,3 | 5 · 10¹⁰ |
| SU(7) y SO(10) (cabe también en 12) | 11 | 0; 10; 21 | 17 | 2 · 10⁷ |
| SU(5) y SU(6) (cabe también en 12) | 9 | 0; 5; 11 | 190 | 2 · 10³ |

- **1/25 se alcanza**, y con números corrientes si las dos fuerzas son grandes y parecidas. Hay 30 parejas con gravitino de 10⁷ a 10⁹ GeV; la menor de las dos tiene C = 7 u 8.
- **No hay una mejor pareja sin elegir algo.** Con prefactores iguales sale 1/α menor que 3 en las 241.
- El 24 sí pone un tope: C de la fuerza menor no pasa de 18. Con gravitino de 10⁴ GeV o más, 1/α no pasa de unos 86.
- La mayor necesita materia pesada (R10300): índice 3 a 6 en la tabla. No sé si alguna cuerda junta eso con nuestras fuerzas.

**Lo ya sabido.** [De Carlos, Casas y Muñoz](https://arxiv.org/abs/hep-th/9204012): los grupos puros no dan un g realista; con materia oculta, sí. [Dine y Shirman](https://arxiv.org/abs/hep-th/9906246) son más duros: g pequeña pide fuerzas muy parecidas, un ajuste discreto, y *aun así ninguna aproximación de g pequeña está justificada*, porque las correcciones a la métrica no se controlan. Es la primera debilidad de nuestro «sí» en D = 4. No he encontrado escrita la comparación por dimensiones; *he hecho una sola búsqueda y no reclamo novedad.*

## 7. Nuestras cuerdas (*leído de datos guardados*)

| Cuerda | Fuerzas ocultas en su punto | ¿Dos? | Fuente |
|---|---|---|---|
| M1 | ninguna; quedan 12, las nuestras | no | `core_m1vac.txt` |
| M61, 38 valores | ninguna; 22 de 22 rotas | no | `core_m61vac.txt` |
| M62 | ninguna; quedan 12. Sin valores: SU(2)³ | no | `core-m62.md` |
| M56 | SO(8), y un U(1) que no se hace fuerte | no | `core_hidden.txt`, R12400 |

Encender campos para romper las fuerzas que sobran gasta también las ocultas. *Son dos peticiones que tiran en contra.* En M1, M61 y M62, g queda libre en su punto con todo lo que conocemos.

## 8. Primer fallo y límites

- **Primer fallo:** la palabra «solo». La rompe D = 7, y D = 3 por otra vía.
- El segundo es la supersimetría: sin ella el 4 no tiene ventaja.
- No excluyo sujeciones en 5 o más con energía cero y dos números ajustados, ni objetos pesados de 5D cuyo efecto vaya como e^(−c/g²).
- La energía de la fuerza es un lazo y factores de orden uno. En D = 3 la frontera es floja para grupos grandes.
- La tabla de rango usa la métrica más simple y no comprueba que exista ninguna red.
- De los artículos he abierto el texto y leído las partes citadas de Mourad-Sagnotti, Beck y otros, Dine-Shirman, Kallosh-Linde y Álvarez-García; de los demás, el resumen.
- **Ejecutado:** `core_held.py` (7 de 7) y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13580 | Verdict: "a weak closed string can hold its strength only in D = 4" is false as worded; with unbroken supersymmetry down to the hidden scale, a flat world and an interior much smaller than the world it becomes a ceiling, D at most 4: a selection, not a cause | verdict, uses R13581 to R13588 |
| R13581 | Two neighbouring orders in g hold the strength at g^2 = 2A/(D B) with negative energy for every D > 2; zero energy needs coefficients g^4 : -2 g^2 : 1, the same in every D | symbolic |
| R13582 | Rival gauge forces balance at small strength only in D = 4: none grow in D > 4, one common power g^6 in D = 3, no Einstein frame in D = 2 | symbolic at one loop, uses R13521; weak for large groups in D = 3 |
| R13583 | Counterexample D = 7: AdS7 x S3 of the SO(16) x SO(16) string holds g proportional to n^(-1/2); the AdS length is sqrt(12) times the sphere radius, so the world is not much larger than its interior | literature (1612.08566), numerical |
| R13584 | Supersymmetric heterotic flux worlds of AdS type exist only in D = 3 | literature (1505.01693), mild assumptions |
| R13585 | A held D = 4 world on a circle is a held D = 3 world, so the ceiling cannot be sharpened to equality by this route | literature (hep-th/0703067), elementary |
| R13586 | The magnetic partner of the string sweeps D - 4 dimensions, a point event only in D = 4; wrapped on six closed directions it exists for D at most 4 | literature and elementary |
| R13587 | Without supersymmetry at the string scale loops exceed the two-force balance at 1/alpha = 25 by 1e13 or more for a gravitino scale up to 1e10 GeV; if only the hidden force breaks it, they are S/7500 of the depth | numerical, order of magnitude |
| R13588 | In D = 5 to 10 with supersymmetry the strength is flat, neither held nor running; only observation excludes it | literature, heuristic |
| R13589 | Rank room 18 admits 241 level-one pairs; 30 reach 1/alpha = 25 with a gravitino of 1e7 to 1e9 GeV, equal prefactors never give 1/alpha above 3; the smaller group has C at most 18 | numerical, by rank only |
| R13590 | At their stored points M1, M61 and M62 keep no hidden non-abelian force and M56 keeps one, SO(8): none can balance two | numerical, stored data |
| R13591 | OPEN: a stored string with our forces and two hidden groups of C near 7 to 12 with heavy matter in the larger | open |

R13592 a R13599 quedan libres.

**Correcciones.** Al encargo: «las potencias solo se equilibran a g de orden uno» no vale con flujos. A `core-cause4` no hay ninguna; su primer fallo se confirma.

**Mapa.** «Débil y sujeta → 4»: *descartado* como frase; *abierto* como techo con supersimetría. M1, M56, M61, M62: sin cambio de estado; nota: ninguna sujeta su intensidad con fuerzas ocultas.

## 10. Siguiente paso

Dejar la ley como está, con sus dos palabras impuestas. Si se retoma la intensidad, una sola pregunta sobre datos guardados: *¿alguna de las cuerdas guardadas con tres familias tiene, sin encender nada, dos fuerzas ocultas con C de 7 o más?* Es un filtro de una columna, no una construcción.
