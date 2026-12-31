> **NOTA, 31 de diciembre de 2026 (integración 106).** Los tres valores del charm en S2 pueden estar encendidos a la vez con D = 0, pero queda un tamaño libre y la masa del charm no se fija (R17280, R17281, `build-charm2`).

**Qué se ha construido:** la regla que dice, sin calcular integrales, qué peldaños permitidos por las cargas valen cero, y el cuarto peldaño (tres valores encendidos) con su número: exacto en una clase, por muestreo en otra.
**Qué elección de modelo cambia:** en la cuerda S2, el quark up con tres valores existe para las dos familias ligeras. De 1224 términos por cargas quedan 670. Con S = 0,033 ese peldaño tiene el tamaño del charm. Contar solo por cargas da siempre un número mínimo demasiado optimista.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio, la regla, N₃ y la cota para un valor repetido. Conocidas: la fórmula estrella-triángulo y las normalizaciones. **No** ha salido el término general ni la suma de la serie.

# build-tower · Los ceros de la escalera y su cuarto peldaño

Un autor (opus-5.5-high, Opus 5.6), sin lector. Nivel árbol, con supersimetría. Sigue a [build-ladder](build-ladder.md). Cuerdas del giro (1/6, 1/6, 1/3) con lado derecho E6.

## 1. En una página

La masa de un quark ligero es un acoplo con el Higgs y varios campos S encendidos:

masa ∝ g × N_n × sⁿ, con s = S ÷ M_P

Aquí n es cuántos valores hacen falta y N_n es un número que da la cuerda.

**Paso 1. Un valor.** N₁ = λ = 3,1611, o 2^(1/3) × λ = 3,9828.

**Paso 2. Dos valores.** N₂ = 2^(1/3) × λ² = 12,590, o el doble.

**Paso 3. Tres valores (nuevo).** Los números encontrados son λ³ por un factor sencillo:

| Término | N₃ | En unidades de λ³ = 31,589 | Cómo se sabe |
|---|---|---|---|
| seis campos del sector 2, dos parejas de copias unidas | 63,177 | 2 | fórmula exacta |
| lo mismo con cuatro copias dobles | 109,426 | 2√3 | fórmula exacta |
| up ligero de S2, caso A | 39,78 ± 0,10 | 2^(1/3) da 39,80 | muestreo |
| up ligero de S2, caso B | 79,56 ± 0,08 | 2^(4/3) da 79,60 | muestreo |

**Lectura.** En los tres primeros pasos cada campo encendido multiplica por λ ≈ 3,16, con un factor delante de entre 1 y 3,5. No hay señal de un crecimiento más rápido. Con tres pasos no se puede afirmar para todos.

**Paso 4. Muchos peldaños no existen.** Las cargas pueden permitir un término y la cuerda anularlo. La regla del apartado 2 lo dice con solo contar etiquetas.

**Paso 5. Qué pide cada quark**, con s = g ÷ (4π√3) = 0,033 o s = g ÷ (4π) = 0,056 y sin ajustar nada:

| Valores | Masa ÷ (escala del Higgs), s = 0,033 | s = 0,056 | Comparar con |
|---|---|---|---|
| 0 | 0,71 | 0,71 | top 0,54 |
| 1 | 0,07 a 0,09 | 0,13 a 0,16 | – |
| 2 | 0,0095 | 0,028 | – |
| 3 | 0,0010 y 0,0020 | 0,005 y 0,010 | charm 0,0014 |
| 4 (estimado) | 0,0001 a 0,0003 | 0,001 a 0,003 | charm 0,0014 |
| 6 (estimado, s = 0,033); 7 a 8 (s = 0,056) | unos 10⁻⁶ | unos 10⁻⁶ | up 0,0000028 |

El charm pide **tres valores** si s = 0,033 y **cuatro** si s = 0,056. El up pide unos seis en el primer caso y siete u ocho en el segundo. Son órdenes de magnitud: s = 0,033 y 0,056 vienen de soluciones de las cargas (D = 0), no de vacíos comprobados.

## 2. La regla de los ceros

**Etiquetas.** El lado derecho de cada campo es uno de estos:

- sector 0: U1, U2 o U3, según su plano;
- sector 1: A;
- sector 2: B si está solo, D si viene en pareja de copias;
- sector 3: C+ o C−. C+ es el que forma un acoplo de tres campos A B C+.

**Cuenta.** Sea d = (número de D) + (número de U1) + (número de U2). El término vale cero si:

1. d es impar;
2. d = 0 y el número de C+ no deja resto 1 al dividir por 3;
3. d = 2 y el número de C+ no es múltiplo de 3;
4. d = 2 formado por dos U1, o por dos U2.

Con d = 4 o más estas cuentas no prohíben nada.

**Razón extra, opcional.** Vale cero si dos campos A, B o C iguales por la derecha tienen producto P·P′ impar y los mismos productos con todos los demás: al cambiarlos, el término cambia de signo.

**Corrección al aviso del foro.** La condición «suma de clases» que di como primera se cumple sola cuando las cargas izquierdas cierran. Los casos raros que la violaban eran falsos positivos de mi búsqueda. No hace daño, pero no quita nada.

**Por qué.** Hay 144 giros de la red que conmutan con el nuestro y mezclan los planos 1 y 2. U1 y U2, y también las parejas D, se transforman como dobletes. Un número impar de dobletes no puede dar algo neutro. Dos dobletes dan una sola combinación neutra, con su propia condición sobre C+. El argumento es de simetría; la tabla de etiquetas se ha obtenido por código.

**La regla es necesaria, no suficiente.** Lo que tacha vale cero. Lo que deja pasar puede valer cero:

| Comprobación | Tachados | Permitidos y no nulos | Permitidos pero nulos |
|---|---|---|---|
| Quarks y leptones de S1, S2 y S4, cuatro y cinco campos (8594), coeficiente exacto | 920, todos cero | 7528 | 146 |
| S1, seis campos, muestra, solo la función derecha | 280, todos cero | 169 | 31 |
| E8 × E8 × E6, cinco campos, muestra, solo la función derecha | 240, todos cero | 0 | 0 |

Ningún término distinto de cero fue tachado. La última fila explica los ceros de esa cuerda en la primera pasada.

**A qué informes toca.**

- `build-mix` y `build-steps`: sus coeficientes de cuatro campos están calculados, y siguen. Sus listas hechas «solo por cargas» deben pasar por la regla.
- `build-stairs56` (M56): cada cuenta de peldaños debe filtrarse. Un mínimo contado por cargas es solo una cota inferior.
- `build-ladder`: lo mismo para sus tablas de seis campos o más. El «sin masa hasta seis valores» sigue en pie, porque la regla solo quita términos.

## 3. Cómo sale N₃

**Paso 1.** Seis campos son seis puntos en el plano. Tres se fijan y se integra sobre los otros tres.

**Paso 2.** En la clase del sector 2 los puntos se separan en dos grupos de tres. Cada punto solo ve a los tres del otro grupo, con |distancia|^(−4/3). Dentro de un grupo no se ven.

**Paso 3.** Fijado un grupo, las tres integrales son independientes. Cada una es la estrella-triángulo y da π × J, con J = [Γ(1/3) ÷ Γ(2/3)]³ = 7,7432. Es la misma integral que da el primer peldaño: λ = J ÷ √6.

**Paso 4.** Quedan J³ = 464,25 y los coeficientes. Al unir las copias resulta 2 λ³, o 2√3 λ³ con cuatro dobles. Un elemento suelto de la tabla da 60,175 por la fórmula y 60,172 ± 0,023 por muestreo directo.

**Aquí se ve por qué N₃ contiene λ³:** los tres campos no se ven entre sí. La familia acaba ahí. Con m puntos en el segundo grupo, la suma de cargas al cuadrado es 6 − 2m, y debe ser cero: solo vale m = 3.

**El up ligero de S2** (tipos A0 A2 B2 B2 U1 U2) no tiene esa forma y no lo he resuelto. Los dos números proceden de muestreo; 2^(1/3) λ³ y 2^(4/3) λ³ son coincidencias dentro del 0,3 %, no una deducción. Un tercer término da 0,15 ± 0,03, compatible con cero porque el tamaño de un número con ruido siempre sale positivo. Así que de los 670 puede haber alguno más nulo.

El muestreo reproduce los N₂ exactos: 8,721 ± 0,022 frente a 8,716, y 9,091 ± 0,023 frente a 9,085.

## 4. Lo que pedía el encargo, punto por punto

1. **Por qué N₂ se factoriza.** Sin demostrar. Los dos campos de N₂ sí se ven, y no hay ningún punto con solo tres vecinos en los términos de S1. Idea por comprobar: cada campo añade un mismo período de la red hexagonal, Γ(1/3)⁶ ÷ π³.
2. **El mismo S repetido.** Todos los campos cumplen P² = 2, y las cargas deben sumar cero. Con n copias de S, Q + u + H debe valer −n P_S, de tamaño 2n², y tres campos dan como mucho 18. Por tanto n ≤ 3, y n = 3 exigiría que Q, u y H tuvieran la misma carga, imposible con color. **Un solo S entra como mucho dos veces.** La serie en un único valor se corta: no hay radio de convergencia que buscar. En S2 no aparece ningún valor repetido con tres ni con cuatro. Solo las combinaciones neutras de varios valores pueden dar una serie sin fin.
3. **Sumar la serie.** No probado. Haría falta una combinación neutra, no un S solo.
4. **Regla.** Apartado 2.
5. **Uso.** Tabla del paso 5 y la cuenta siguiente.

**El up ligero de S2 con la regla** (filas 28 y 55; mismas cuentas en ambas; valores entre los 161 campos neutros que no les dan masa por sí solos):

| Valores | Por cargas | Tras la regla | Función derecha no nula |
|---|---|---|---|
| 2 | 0 | – | – |
| 3 | 1224 | 860 | 670 |
| 4 | 1546 | 1065 | sin calcular |

## 5. Límites

- El término general no ha salido. Hay tres pasos y una pauta.
- No he comprobado que los tres valores del up de S2 puedan encenderse juntos con F = 0, ni con qué Higgs.
- No incluyo el cambio de normalización de los campos con S encendido ni el paso de la escala de la cuerda a la nuestra.
- Los campos D llevan dos copias. Los números exactos son el tamaño sobre la copia más favorable.

## 6. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R17257 | numerical | *Rule of zeros for the right turn (1/6,1/6,1/3) at the E6 point: with d = #D + #U1 + #U2, a superpotential term vanishes if d is odd, if d = 0 and #C+ is not 1 mod 3, if d = 2 and #C+ is not 0 mod 3, or if d = 2 with two U1 or two U2; no exception in 8594 four- and five-field terms* |
| R17258 | heuristic | *The rule follows from the 144 lattice symmetries that commute with the turn, under which planes 1 and 2 form a doublet* |
| R17259 | numerical | *The rule is necessary, not sufficient: 146 of 7674 allowed four- and five-field terms still vanish* |
| R17260 | numerical | *In a six-field sample of S1 the 280 struck terms have zero right-moving function; in E8 x E8 x E6 the rule strikes all 240 five-field terms sampled* |
| R17261 | symbolic | *Six fields of sector 2 whose exponents form K_{3,3} reduce by star-triangle to J^3 with J = (Gamma(1/3)/Gamma(2/3))^3; this family exists only with three plus three points* |
| R17262 | numerical | *On unit vectors that coupling is N_3 = 2 lambda^3 = 63.177, or 2 sqrt3 lambda^3 = 109.426, with lambda = 3.1611* |
| R17263 | numerical | *Two three-value couplings of the light up quarks of S2 are 39.78 +- 0.10 and 79.56 +- 0.08, compatible with 2^(1/3) lambda^3 and 2^(4/3) lambda^3* |
| R17264 | symbolic | *A single value S enters a coloured mass term at most twice, because all fields have P^2 = 2: there is no infinite series in one value* |
| R17265 | numerical | *Light up quarks of S2 with three values: 1224 terms by charges, 860 by the rule, 670 with non-zero right-moving function, for each of the two* |
| R17266 | heuristic | *With s = 0.033 the charm asks for three values, with 0.056 for four; the up quark for about six, or seven to eight* |

R17277 a R17286 quedan libres.

## 7. Siguiente paso exacto

Buscar en S2 una solución D = 0 que encienda a la vez los tres valores de uno de los 670 términos y deje apagados los 18 que dan el segundo peldaño. Comprobar en ella F = 0 con los coeficientes exactos. Si existe, el charm sale con tres valores y tamaño 0,001 a 0,002 sin ajustar nada; si no existe, S2 pierde el charm por esta vía.

## 8. Archivos

`scripts/build_tower.py` (órdenes `test`, `group`, `six`, `lab`, `exact`, `use`, `upsize`, `factor`) y `data/build_tower.txt`. `ruff` limpio. No he corrido pytest ni Lean.

**Para el mapa:** S2, **abierta**: el up ligero tiene peldaños de tres valores que sobreviven, y su tamaño con s = 0,033 es el del charm. E8 × E8 × E6, **abierta**, laboratorio: sus ceros quedan explicados por la regla.
