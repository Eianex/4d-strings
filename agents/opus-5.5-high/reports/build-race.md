**Qué se ha construido:** la carrera de dos fuerzas ocultas con la materia que de verdad llevan cinco cuerdas guardadas, hasta sacar el dilatón y el gravitino de sus propias masas ocultas. En una de ellas, L60, las dos fuerzas se equilibran: 1/α = 8,6 y gravitino de unos 5 × 10⁶ GeV, un tamaño buscado, no predicho.
**Qué elección cambia:** «dos fuerzas con b parecido» no sirve de filtro. El filtro es otro: **la fuerza oculta mayor tiene que llevar tanta o más materia por unidad de C que la menor**. Lo cumplen 4 de las 253 parejas guardadas. Y ninguna cuerda guardada queda elegida: L60 falla en nuestras fuerzas.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio, que el U(1) anómalo no puede ayudar a la carrera, que la carrera siempre empuja además un segundo tamaño, y la cuenta en cuerdas concretas. Conocidos: la carrera, que necesita materia oculta y que su energía es negativa.

# build-race: dos fuerzas ocultas para sujetar el dilatón

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17417 a R17425, solo propuestas. Un autor, un programa, sin lector. Programa: [build_race.py](../scripts/build_race.py). Salida: [build_race.txt](../data/build_race.txt). Puntos: [build_race.json](../data/build_race.json).

## 1. Una página para el propietario

**Paso 1. El problema.** El dilatón es el campo que decide la intensidad de todas las fuerzas. Una fuerza oculta que se hace fuerte lo empuja siempre hacia el mismo lado. Dos fuerzas pueden empujar una contra otra y dejarlo quieto.

**Paso 2. Cuánto pesa cada empujón.** Llamo C al tamaño de una fuerza: 3 para SU(3), 4 para SU(4), 6 para SO(8). Su empujón vale

  P × exp(−2π x / C),  con x = 1/α.

P es la rebaja que le hace su propia materia pesada. Vale 1 si no tiene materia. A igual P gana siempre la fuerza mayor.

**Paso 3. Lo que hay que pedir.** Para que se equilibren, la mayor tiene que salir rebajada. Ejemplos con supercompañeras de 10⁶ a 10⁹ GeV:

| Pareja | 1/α | Rebaja pedida | Si la rebaja cambia 3 veces, el gravitino cambia |
|---|---|---|---|
| SU(8) y SU(9) | 23,5 a 30 | 8 a 14 veces | **30 000 veces** |
| SU(6) y SU(9) | 20 a 25 | 1000 a 6000 veces | 30 veces |
| SU(3) y SU(4) | 10 a 12 | 190 a 530 veces | 90 veces |

Dos fuerzas *casi iguales* piden poca rebaja, pero entonces no predicen nada. Dos fuerzas *distintas* predicen mejor, pero piden mucha rebaja. No se puede tener lo mejor de las dos cosas.

**Paso 4. Quién puede dar la rebaja.** La materia oculta pesa porque hay campos encendidos. Esos campos llevan cargas. Resulta que las dos rebajas llevan *exactamente la misma carga*. Su cociente, que llamo N, no lleva ninguna. Dos consecuencias:

1. El único tamaño que la cuerda fija por sí sola, el del U(1) anómalo, no puede inclinar la balanza.
2. N es un tamaño suelto. La carrera sujeta el dilatón, pero empuja a N. *Hacen falta dos frenos, no uno.*

**Paso 5. ¿Lo tienen nuestras cuerdas?** Casi nunca, y por una razón simple: en ellas la fuerza mayor lleva *menos* materia, no más. En 242 de 253 parejas guardadas pasa eso o llevan la misma.

**Paso 6. La que sí.** L60 tiene SU(3) con materia 6 y SU(4) con materia 8: el mismo cociente, 6/3 = 8/4. Moviendo sus tamaños sueltos dentro de D = 0, las dos fuerzas se equilibran:

| L60, punto encontrado | |
|---|---|
| 1/α | 8,6 |
| Gravitino | 5 × 10⁶ GeV; busqué que bajara de 10⁷ |
| Dilatón | 1000 veces más: 5 × 10⁹ GeV; se pedían 20 meV |
| Compañeras de las fuerzas (gauginos) | unos 3 × 10⁴ GeV |

**Paso 7. Por qué aun así no es nuestro universo.** Nuestras tres fuerzas no se juntan en L60 con esas supercompañeras: fallan en 5 unidades de 1/α. Y los campos encendidos no cumplen todavía todas sus ecuaciones: 14 de ellas quedan con un solo término, que nadie compensa.

**Paso 8. Lo que sigue mal en cualquier carrera.** La energía del vacío sale negativa, y de un tamaño unas 10⁹⁷ veces la observada. No lo arreglo a mano.

**Veredicto: utilizable como criterio, no como solución.** *Confianza: paso 4, demostrado a mano y comprobado en cinco cuerdas. Pasos 3 y 6, estimación con factores de orden uno desconocidos.*

| | |
|---|---|
| **Elegido** | el gravitino buscado (10⁷ GeV como tope), 38 tamaños dentro de D = 0, los factores de orden uno puestos a 1 |
| **Calculado** | la carga de las dos rebajas; las masas ocultas a primer orden; x, gravitino y dilatón en ese punto |
| **Medido y reproducido** | ninguno |
| **Medido y contrastado** | las tres fuerzas: L60 falla |

## 2. La fórmula bien puesta y el mapa (R17417, R17418)

- Lo escrito en el encargo es correcto para fuerzas **sin materia ligera**: 24π²S/b con b = 3C y x = 4πS. La b que cuenta es la de la fuerza ya vacía. La materia pesada no entra en el exponente, entra en la constante: P = D^(1/C), D = producto de (masa/M_s)^T.
- Con K = −ln(S + S̄) el equilibrio exacto es el de [dilaton-target](dilaton-target.md); uso sus funciones. 18 contra 27 pide de 1000 a 6000; 24 contra 27, de 8 a 14. *Las dos estimaciones del encargo se confirman.*
- **Sensibilidad** (*symbolic* a primer orden): el gravitino va como (P₂/P₁)^(C₂/(C₂ − C₁)). Es el exponente grande de la tabla.
- **Cuántas parejas** caben por rango. El mapa general ya estaba en `core-large` (R13589); aquí cambia la ventana:

| Ventana, gravitino 10⁶ a 10⁹ GeV | Parejas | Con rebaja de 10 veces o menos |
|---|---:|---:|
| 1/α = x de 20 a 30, rango oculto hasta 18 | 61 | 5, todas con C₁ de 7 o más y C₂ = C₁ + 1 |
| Dos copias (1/α = 2x, x de 10 a 15), rango hasta 14 | 29 | 0 |

- Lista corta con una copia: SO(8) o SU(6) con SO(10), SU(7) con SO(10), SO(10) con SO(12) o E₆. Con dos copias: **SU(3) con SU(4)**, SU(4) con SU(5) o SO(8), SU(3) con SU(5). Las segundas son las que nuestras cuerdas pueden tener.
- El gaugino recibe del dilatón solo unos 0,006 gravitinos en L60 (*heuristic*, con una subida puesta a mano). «Supercompañeras a 10⁶ GeV» vale para los escalares; para tener también los gauginos ahí hace falta un gravitino cercano a 10⁸ GeV.

## 3. La carga de la rebaja (R17419, R17420)

**Enunciado.** Dos fuerzas ocultas del mismo nivel, enteras, con toda su materia pesada. Entonces N = D₂/D₁ es neutro bajo todos los U(1), también el anómalo.

*Demostración.* La masa de una pareja lleva menos la carga de la pareja. Luego D lleva menos la suma de T × carga, que es la anomalía mixta de esa fuerza. En estas cuerdas esa anomalía es la misma para todas las fuerzas de igual nivel, porque la cancela el mismo axión. Restar da cero. ∎

*Comprobado* con el espectro exacto en M38, M38b, M35, M39 y L60: la mayor carga de N es 4 × 10⁻¹⁴, y la de D₁ sola va de 2,4 a 3,1. La carga de D₁ es −A/12, la que pide D = 0, como R11983 en M56.

**Consecuencia 1.** Λ₁³ = (D₁ e^(−2πx))^(1/C₁) y Λ₂³ = (N D₁ e^(−2πx))^(1/C₂). Todo depende de dos números. El equilibrio Λ₁³ = Λ₂³ pide

  N = (Λ³)^(C₂ − C₁).

Con un gravitino de 10⁶ a 10⁹ GeV, Λ³ es muy pequeño. *Si las dos rebajas vienen del mismo campo anómalo, N = 1 y no hay jerarquía.* El artículo de [Binétruy y Dudas](https://arxiv.org/abs/hep-th/9607172) (resumen) ya usa la anomalía para restringir el sector oculto; el enunciado sobre N no lo he encontrado, pero no he hecho una búsqueda completa.

**Consecuencia 2.** Si N = producto de φᵢ^nᵢ es neutro, mover |φᵢ|² en proporción a nᵢ conserva D = 0. Y cambia N siempre, porque la derivada de ln N es la suma de nᵢ²/(2|φᵢ|²), que es positiva. Luego D = 0 nunca fija N.

**Consecuencia 3.** En el equilibrio del dilatón, la derivada de W respecto a ln N es Λ₂³, que no es cero. *La carrera no puede sujetar N; lo empuja.* Hace falta un término de W que no venga de la fuerza oculta y le dé a N mucha más masa que el gravitino. *Symbolic, sin gravedad; con ella la única parada pediría valores cercanos a la masa de Planck, estimado a mano.*

**El segundo escalar ligero del encargo es N.** Si nada lo sujeta, vuelve el problema del dilatón con otro nombre.

## 4. Por qué casi ninguna cuerda sirve (R17421)

Con masas parecidas, P₂/P₁ = m^(T₂/C₂ − T₁/C₁). Para que la mayor salga rebajada hace falta T₂/C₂ mayor que T₁/C₁.

| Lista guardada | Cuerdas | Parejas con C₁ ≥ 3 | La mayor lleva más materia | Más materia por unidad de C |
|---|---:|---:|---:|---:|
| hijas de M30 y M31 | 195 | 218 | 9 | 3 |
| supervivientes de tres redes | 77 | 35 | 2 | 0, y una igual: **L60** |

*Numerical, solo listas guardadas; no hay repaso de cuerdas nuevas.* Son listas ya cribadas por otras razones, no una muestra al azar. No tengo demostración de la regla.

## 5. Las cinco cuerdas (R17422, R17423)

**Cómo.** Todos los campos neutros pares permitidos, encendidos en el punto más parejo de D = 0. Cada masa oculta es su término mayor, con la regla fina de las cuerdas y coeficiente 1. D es el mejor emparejamiento. Después muevo los tamaños sueltos con programas lineales para rebajar la fuerza mayor, conservando D = 0.

| Cuerda | Fuerzas (materia T) | P₂/P₁ en el punto parejo | Lo más bajo que encuentro | Haría falta |
|---|---|---:|---:|---:|
| M38 | SU(4) (9), SO(8) (7) | 120 | 26 | cerca de 10⁻³ |
| M38b | SU(4) (9), SO(8) (7) | 165 | 72 | cerca de 10⁻³ |
| M39 | SU(4) (8), SU(5) (6) | 11 | 4 | cerca de 10⁻² |
| M35 | SU(3) (8), SU(5) (7) | 12 | 0,7 | cerca de 10⁻⁴ |
| **L60** | SU(3) (6), SU(4) (8) | 0,5 | **0,011: se equilibra** | 0,01 |

M38b es V (18,0,37,78,56,3). L60 es V (17,1,60,114,56,1) sobre N(D₄⁶) − A₂, k_Y 8/3, de `sixth-lattices`.

- Los tamaños al cuadrado van de 0,01 a 4, en las unidades de la ecuación D = 0.
- Que las cuatro primeras no lleguen es el resultado de un método de bajada, con un punto de partida y una paridad por cuerda. *No es una prueba de imposibilidad.*
- L60 se equilibra también con otros dos topes y caminos: x de 8,0 a 9,4. Los puntos finales están recalculados desde cero (`verify`).
- *Aviso:* el valor mayor encendido en L60 es 0,77 veces la unidad de la cuerda. No es pequeño, y los términos largos podrían contar más de lo que supongo.

**Las pruebas de L60:**

| Prueba | Resultado |
|---|---|
| Estable en S | sí; las dos masas son 1040 gravitinos |
| Energía | −3 (gravitino × M_P)², es decir −(5 × 10¹² GeV)⁴ |
| Factor desconocido de 3 | gravitino de 7 × 10⁴ a 6 × 10⁸ GeV; x de 10,7 a 6,5 |
| Fuerzas visibles, parejas extra libres | con 6 × 10⁶ GeV el fallo es 5 en x = 8,6; con 3 TeV, 3 |
| F = 0 cúbica | **no cumplida**: 20 ecuaciones activas, 14 con un solo término |

**Las demás, por grupos guardados:**

- **M56:** SO(8) con materia 3, y su SU(3) no queda entero con la paridad del protón (R11981). Sin cambio.
- **M64:** dos SU(4) iguales. Con el mismo C los dos empujones tienen el mismo exponente: no hay carrera ni con N. Además están atados a materia con nuestras cargas.
- **`build-e6cube`:** b = −18, −18, −18, −27 quiere decir que esas fuerzas se *debilitan* al bajar la energía. No son las 18 y 27 de la carrera.
- **M43 y sus hijas:** las siete con dos fuerzas de C ≥ 3 que he releído (37, 99, 126, 128, 156, 164, 172) dejan siempre sin masa parte de la materia de la menor.

## 6. Lo que queda mal, en órdenes

| Qué | Cuánto |
|---|---|
| Energía del vacío | negativa; tamaño 10⁹⁷ veces la observada en el punto de L60 |
| Supersimetría | sigue entera en el mínimo; algo distinto tiene que romperla y subir la energía |
| N | sin sujetar; empujado por la propia carrera |
| Tamaños libres por D = 0 | 23 a 33 en M35, M38, M38b y M39 |
| Axión universal | pesa como el dilatón: **no** puede servir para la fuerza fuerte (CP) |

## 7. El criterio

Para elegir la cuerda madre, en este orden y contando antes de buscar vacío:

1. Dos fuerzas ocultas enteras con C distinto, la menor de 3 a 4 si el color es la suma de dos copias, de 5 a 8 si no.
2. T₂/C₂ ≥ T₁/C₁, con toda esa materia capaz de pesar.
3. Esa materia, sin nuestras cargas (lección de M64 y R10389).
4. Un término de W, ajeno a las fuerzas ocultas, que fije N.

El filtro 2 no es un teorema: supone masas ocultas parecidas. En las cinco cuerdas acierta.

## 8. Límites

- Factores de orden uno puestos a 1. Mueven el gravitino de L60 unas 80 a 90 veces por cada factor 3.
- Un lazo, métrica de primer orden, sin umbrales de la cuerda. Los de M56 para SU(3) y SO(8) (−4,9 y −6,5) moverían P₂/P₁ menos de 2 veces.
- Los tamaños del punto de L60 se han elegido para dar menos de 10⁷ GeV. *El gravitino no es una predicción;* lo es que el equilibrio exista dentro de D = 0. Solo he impuesto la parte de D = 0 de las cargas, no la de los generadores ocultos rotos.
- Una sola paridad por cuerda, la guardada.
- De las 32 frases de la ley no rompo ninguna a sabiendas; no las he repasado.
- Una carpeta de trabajo compartida se borró por error durante la tarea (09:36 UTC). Mis resultados estaban en otra y no se perdió nada; los números de la sección 5 están además hechos de nuevo después.

**Ejecutado:** `map`, `tally`, `charge`, `masses`, `slide`, `check`, `verify` y `ruff`. Ni pytest ni Lean. *Errores propios corregidos:* (1) M35 y M39 salían sin masas ocultas, porque comparaba la paridad de componentes distintas de un mismo grupo; (2) M35 parecía equilibrarse en x = 6 a 8, pero con x = 6 los valores pasaban de la escala de la cuerda. Con los términos completos el equilibrio desaparece.

**Abierto por mí:** resúmenes de [hep-th/9204012](https://arxiv.org/abs/hep-th/9204012) (la carrera con materia oculta), [hep-th/9607172](https://arxiv.org/abs/hep-th/9607172) y [hep-ph/9803432](https://arxiv.org/abs/hep-ph/9803432). El artículo de Krasnikov no lo he abierto.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17417 | In a race of two level-one condensates m_3/2 scales as (P2/P1)^(C2/(C2 - C1)): near-equal groups need little reduction but a factor 3 moves m_3/2 by 1e3 to 1e5 | symbolic at leading order, numerical |
| R17418 | With m_3/2 of 1e6 to 1e9 GeV 61 pairs fit 1/alpha 20 to 30 and 29 fit the two-copy window 10 to 15; only 5 and 0 of them work with a reduction of ten or less | heuristic, by rank only |
| R17419 | For two whole hidden groups of equal level the ratio N of their mass determinants is neutral under every U(1), the anomalous one included; a single anomalous value cannot tilt the race | symbolic; numerical in five strings |
| R17420 | D = 0 never fixes N and a race that holds the dilaton pushes N: a second mass term is needed | symbolic, rigid limit |
| R17421 | In 253 stored pairs of hidden groups the larger one has more matter in 11 and more matter per unit of C in 3, with one tie | numerical, selected lists |
| R17422 | With leading hidden masses M35, M38, its twin and M39 are not found to balance anywhere along D = 0: lowest P2/P1 0.7, 26, 72 and 4 against 1e-2 to 1e-4 asked | numerical, one local search per string |
| R17423 | L60 = V (17,1,60,114,56,1), hidden SU(3) x SU(4), has a point with D = 0 (charges) where the race stops at 1/alpha 8.6 with m_3/2 near 5e6 GeV and a dilaton 1000 times heavier | numerical + heuristic; F = 0 not solved |
| R17424 | At that point of L60 the visible forces miss by about 5 in 1/alpha and 14 of 20 active cubic F equations have a single term | numerical, one loop |
| R17425 | A mother string should keep two hidden groups with C1 < C2, T2/C2 at least T1/C1, no visible charge on that matter, and a term that fixes N | judgement |

R17426 a R17436 quedan libres.

**Mapa.** L60: *en reserva*; la única guardada con carrera natural, falla en las fuerzas. M35: *en reserva*, sin cambio. M38 y M39: *apartadas*, sin cambio. «Dos fuerzas ocultas que sujetan el dilatón»: *abierto*, con criterio nuevo.

## 10. Siguiente paso exacto

Uno: **aplicar los puntos 1 a 3 del criterio a los 14 contenidos con vacío de `build-onetop`**, que son los de la regla del top con dos copias. Es contar C y T de grupos guardados, sin buscar vacío. Si ninguno pasa, la regla del top solo y la carrera no caben en la misma cuerda, y el dilatón de esa clase necesita otro freno.
