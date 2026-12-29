**Decisión en 4D que cambia: no se construye sobre M26, y tampoco queda elegida como base otra cuerda de la misma lista. Ninguna de las examinadas pasa a la vez top, tripletes y fuerzas. La mejor en materia y Higgs es la número 122, que queda en reserva; sus fuerzas fallan.**

# m26-vacuum: M26, su lista hermana y qué debe tener la siguiente cuerda

> **Nota (integración 49, 29 de diciembre de 2026).** Registrado como R9970 a R9978. La cuerda 122 se llama **M28**. Repetidos al integrar la regla (32 de 37), su control, el punto de la 122 con una semilla, las masas con ocho y las fuerzas con una: mismos números.

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R9970–R9989, solo propuestas. Rama `opus-5.5-high/m26-vacuum`. Un autor, sin revisar.

**Lo que falla, primero.** (1) El término que daba masa al top en M26 vale cero. Lo avisó Astra, lo confirmé por otra vía y tumba dos resultados míos. (2) En la cuerda 122 encontré un vacío con un solo par de Higgs ligero y ningún triplete ligero, pero sus campos de sobra pesan demasiado poco: las fuerzas se hacen infinitas antes de la escala de la cuerda. (3) Ese mismo vacío da un charm entre 0,05 y 0,7 veces el top, cuando hace falta alrededor de 0,003, y no tiene paridad de materia.

| Afirmación | Impuesto | Deducido | Contraejemplo que la tumbaría, y si se buscó |
|---|---|---|---|
| F1F2H3, F1F3H2, F2F3H1, G4F1S2 y G4F1N14 valen cero en M26; quedan 32 de 37 términos cúbicos | la red A2³ a la derecha, el giro (1, 1, −2)/3 | sí, por conservación del momento derecho | que la regla prohibiera un término conocido no nulo. Buscado en dos casos conocidos: no pasa |
| Las otras cuerdas SO(10) y SU(5) × SU(2) de tres familias conservan términos familia·familia·Higgs; la E6 no | la misma regla | sí, numérico, 25 espectros | un espectro sin ninguno. Solo el E6 |
| La cuerda 122 tiene un punto con F = D = 0, un par de Higgs ligero, ningún triplete ligero y tres familias | **qué campos se encienden, sus tamaños y un número ajustado (N4)** | F y D en forma cerrada; masas numéricas, 8 juegos de coeficientes | un triplete sin masa o dos pares ligeros. No sale; con el ajuste mal puesto el par desaparece |
| En ese punto las fuerzas exigen que los restos de los 45 pesen al menos ~1 % de la escala de la cuerda | supersimetría desde 3 TeV, un bucle | sí, numérico, 3 juegos | que los restos reciban masa antes. Buscado hasta 8 vevs: los primeros llegan con 8 y son 10⁻⁵–10⁻⁴ |
| Con tres 45 y dos direcciones de ruptura distintas quedan al menos dos 45 casi completos sin masa mientras W sea cuadrático en ellos | F = 0 | sí, álgebra lineal | términos con cuatro 45, o un empuje de los 16 encendidos. No los he sumado en M26 |
| Todo punto de estas cuerdas que rompa B−L con un 16 pierde la paridad de materia ordinaria | que solo hay 1, 10, 16 y 45 | sí, por cargas | una simetría discreta combinada que la sustituya. No buscada de forma sistemática |

«vev» = valor constante de un campo en el vacío. «F = 0» y «D = 0» son las condiciones de energía nula. T3R y B−L son las dos direcciones en que un 45 puede romper SO(10). Los tamaños de los vev van en unidades de la escala de la cuerda.

## 1. El top cúbico de M26 es cero

La cuerda guarda un momento a la derecha por cada plano. En esta red el tercio de vuelta equivale a un desplazamiento, así que cada campo lleva una etiqueta de momento exacta. En un término de tres campos no hay ningún otro ingrediente que aporte momento: las tres etiquetas tienen que sumar cero, no solo un vector de la red. En F1F2H3 y sus dos permutaciones suman una raíz, y el término se anula.

Los cinco ceros coinciden uno a uno con los de Astra (R2441, commit 61e8d351), que llegó por los bloques E6 y por el segundo plano. Control positivo: en un plano aislado las sumas de instantones dan |a + 2b| = 1,6 · 10⁻¹⁶ en el término prohibido y |a − b| = 1,461 en el permitido, justo en el radio de la red y no en otros. Segundo control: el giro (1, 1, 1)/3 de E6 devuelve el ε_ijk conocido.

**Caen R9915 y R9916** (masas a primer orden de M26). El espectro R9914 no cambia. Publicado en #857.

Con más campos la regla se relaja: cada campo extra añade un operador que aporta una raíz.

## 2. ¿Puede M26 recuperarse?

Astra propuso un Higgs en H4, H5, H7 con el soporte N16+, N5, N12, N14+, N8 y S1 (R2442). Da rango uno con tres ajustes y deja dos parejas de materia y tres tripletes. **No he calculado los cocientes N8/S1 en G2F6, G4F4 y H1H7**, la prueba que ella pedía. Su propuesta queda abierta, no refutada.

Lo que sí hice es buscar, por reglas de selección y con coeficientes genéricos, qué queda ligero en M26:

- Hay 12 conjuntos de campos (hasta 6 singletes cargados, términos con hasta 4 vevs) con un solo par de Higgs, ningún triplete y tres familias. Usan S1 a lo largo de B−L y S2 a lo largo de T3R, como pedía el encargo, o al revés.
- En todos ellos el Higgs ligero cae en H1 y H3. Ahí el top necesita uno o dos vevs más: sale 0,02–0,10 con vevs de 0,3 y 0,005 con vevs de 0,1. El charm sale entre 0,3 y 1 veces el top.
- El triplete más ligero pesa entre 10⁻⁵ y 10⁻³ con vevs de 0,3.
- El Higgs en H4 y H5 permite un top cúbico y un charm pequeño, pero dejó tres 10 y dos parejas de más, y no encontré F = 0.

**Qué le falta a M26:** el Higgs ligero y el top fuerte están en campos distintos. No es una prueba de imposibilidad.

## 3. Las cuerdas hermanas con la regla corregida

| espectro (nº de desplazamiento) | 16 | 10 | 45 | cúbicos antes → después | familia·familia·Higgs | qué queda |
|---|---|---|---|---|---|---|
| **M26** = 22 y 121 | 7 + 4 | 11 | 3 | 96 → 50 | 13 → 5 | sección 2 |
| **122** = 23 | 9 + 6 | 15 | 3 | 142 → 72 | 27 → 15 | un par de Higgs, sin tripletes; fallan las fuerzas |
| **207** = 9 | 8 + 5 | 17 | 1 | 96 → 50 | 15 → 5 | fuerzas bien; F ≠ 0 al sexto orden; top ~2 · 10⁻⁵ |
| 120 = 21 | 9 + 6 | 13 | 1 | 94 → 46 | 31 → 13 | 5 o más 10 ligeros con los cúbicos genéricos |
| 209 = 11 | 10 + 7 | 9 | 1 | 88 → 44 | 25 → 9 | los nueve 10 sin masa cúbica |
| 122b = 23b | 13 + 10 | 9 | 1 | 116 → 62 | 51 → 27 | los nueve 10 sin masa cúbica |
| E6 (nº 1) | 7 + 4 (27) | — | 1 (78) | 4 → 0 | 0 | sin términos cúbicos |
| SU(5) × SU(2) (12 espectros) | — | — | 3 en diez, 1 en dos | por ejemplo 171 → 89, 271 → 141 | sí | filtro hecho; **vacíos no estudiados** |

Las columnas de cúbicos cuentan términos por etiqueta. En M26 el conteo por nombres es 37 → 32.

**207.** El único conjunto con un par de Higgs, sin tripletes y tres familias cumple F = 0 hasta quinto orden de W. En el sexto lo rompe un solo término, N3N4N7²N12N15. Con vevs de 0,3 el top es ~2 · 10⁻⁵ y el triplete más ligero ~2 · 10⁻⁶. Otros conjuntos tienen un top de 0,2–0,4, pero con m_c = m_t y tres pares de Higgs.

## 4. La cuerda 122: un vacío explícito

SO(10) de nivel 3, U(1) sin anomalía, 9 + 6 familias, quince 10, tres 45. Tiene tres clases equivalentes en el tercer plano y la simetría que las permuta. Escribí sus 537 componentes con todos los términos cúbicos y los cuárticos que afectan a los campos encendidos. Hay un número libre por invariante.

**Encendido:** F1 = F2 y G1 en la dirección del neutrino derecho, los singletes n₁, n₂, n₃ y ν₁, ν₂, ν₃, N11, N4, S1 y S2. Con x el tamaño común,

    n = (1, −1, r) x,   F = (1, 1, 0) x,   ν = (√2, −√2, −r) x,   G1 = √2 x,   r² = 2√2

- **D = 0:** exacto en forma cerrada para SO(10) y los tres U(1).
- **F = 0:** todo término de los campos encendidos lleva un factor Σnᵢνᵢ o ΣFᵢνᵢ, y los dos suman cero. Quedan dos ecuaciones más: una fija N11 y otra una componente de S1. Numéricamente F < 10⁻¹⁷ y D < 2 · 10⁻¹⁶, con 36 direcciones rotas. Las reglas de selección mantienen esta forma en todo W hasta orden 8. **En orden 10 aparecen pendientes nuevas y no las he resuelto.** La extensión de 4 a 8 supone la simetría de las tres clases.
- **Un número ajustado:** N4 se elige para que un par de Higgs quede ligero. Términos de orden más alto mueven el valor, no el número de ajustes. La masa μ del Higgs es por tanto elegida, con la precisión fina habitual.

| resultado, coeficientes de O(1), semilla 0 | número |
|---|---|
| par de Higgs ligero (H_u, H_d) | 1 |
| tripletes de color sin masa | 0; el más ligero pesa 6,5 · 10⁻³ |
| familias | 3 |
| sobran sin masa | 3 parejas Q, 3 uᶜ, 3 eᶜ, 2 (3, 2, −5/6), 3 octetos, 3 tripletes débiles, 24 neutros |

Una de las parejas de Q, uᶜ y eᶜ viene de G2; el resto de los sobrantes con carga, de los 45.

**Masas a primer orden** (ocho juegos de coeficientes, valores sin correr a baja energía):

| observable reservado | sale | medido, en la escala alta | lectura |
|---|---|---|---|
| top | 0,6–1,5 | ~0,5 | tamaño correcto |
| charm/top | 0,05–0,7 | ~0,003 | **no se reproduce** |
| up, down y strange, electrón y muon | cero a primer orden | pequeños | compatible |
| b/tau | 0,006 a 4,4 | ~0,7 | sin predicción |
| mezclas | no calculadas | — | abierto |

## 5. Ruptura de B−L y protón

Los campos que rompen B−L son 16 con carga impar. La paridad de materia ordinaria, el centro de SO(10), se pierde. En la 122:

- En la aproximación usada udd = 0 y solo una combinación de L y H_d se acopla a Q dᶜ: el H_d mismo. LH es también cero salvo esa redefinición.
- Pero las reglas permiten 16·16·16 con **dos** vevs, por ejemplo F1F3F4 · F2N11. De ahí salen udd, QLd y LLe a la vez.
- QQQL y uude están permitidos con **un** vev: F1F2F3F4 · N11.

No calculé esos coeficientes. Si no se cancelan, el protón exige escalares muy pesados, lejos del TeV. Con supersimetría ligera el punto no sirve.

## 6. Fuerzas

Un bucle, cada estado pesado de la 122 con su masa y los sobrantes con una masa común m. Los sobrantes añaden (Δb₁, Δb₂, Δb₃) = (19, 21, 22).

| m / escala de la cuerda | 1/α al juntarse (semillas 0, 1 y 2) | lectura |
|---|---|---|
| 1 | 19,5–21,6 | se juntan bien, a (6–8) · 10¹⁶ GeV |
| 0,1 | 11,8–13,8 | bien |
| 0,01 | 4,1–6,0 | al límite |
| 0,003 | 0,1–1,9 | acoplo fuerte |
| 0,001 | negativo | infinito antes de llegar |

Para no dar masa a los sobrantes conspira la misma cancelación que da F = 0. Todos los términos S·S con menos de ocho vevs llevan un único factor ν y se anulan juntos. Los primeros distintos, S1S2(nν)⁴, valen 10⁻⁵–10⁻⁴ con estos vevs y además estropean F = 0. **Faltan al menos dos órdenes de magnitud.**

La razón es general. Si W es cuadrático en los 45 y los 16 encendidos no los empujan, F = 0 dice que su matriz de masas anula al vector de los vevs. Con dos direcciones de ruptura independientes hay dos vectores nulos, y quedan dos 45 casi enteros. Con un solo 45 quedan un octeto y un triplete débil. Estos últimos no molestan: con masas de 10⁻⁴ a 10⁻⁶ la unión sube a 2 · 10¹⁷–9 · 10¹⁷ GeV con 1/α ≈ 22–23, cerca de la escala de la cuerda, ~7 · 10¹⁷ GeV. Es una cuenta de un bucle sin umbrales y con esos restos solos, no un vacío de la 207.

## 7. Libro de cuentas de la 122

| elegido | reproducido (se pidió) | reservado (se miró después) |
|---|---|---|
| cuerda, desplazamientos y torsión; campos encendidos; x, S2 en T3R y en B−L, S1 en T3R (4 números); **N4 (1 ajuste fino)**; ocho juegos de coeficientes al azar | tres familias, un par de Higgs, ningún triplete ligero, grupo del Modelo Estándar | charm/top falla; b/tau sin predicción; μ elegida; operadores del protón permitidos; mezclas abiertas |

## 8. Correcciones

- **R9915 y R9916 (four-planes): retirar.** Usaban F1F2H3, F1F3H2 y F2F3H1.
- La frase de four-planes «solo t, b y tau reciben masa a primer orden» y la propuesta de tomar M26 como base caen con ellos.
- La lista de 37 términos de `four_planes_best.json` es una cota superior: valen 32.
- R9917 no lo he vuelto a comprobar con el filtro nuevo.

## 9. Límites

Coeficientes no calculados: son números al azar de O(1), uno por invariante. Términos cinéticos canónicos. Dilatón y tamaños sin estabilizar. Supersimetría sin romper. La simetría entre las tres clases se argumenta con el conmutador de la red y un control, no con una prueba independiente. Las búsquedas tienen tope de campos y de orden; no cierran la clase.

| modelo | estado | razón |
|---|---|---|
| M26 | apartado | top cúbico nulo; Higgs ligero y top fuerte en campos distintos; la salida R2442 de Astra sigue abierta |
| 122 | en reserva | un par de Higgs sin tripletes con un ajuste; fallan las fuerzas y el charm |
| 207 | en reserva | un solo 45 y fuerzas compatibles; F ≠ 0 al sexto orden y top minúsculo |
| 120, 209, 122b | abierto | demasiados 10 ligeros en lo mirado |
| E6 nº 1 | apartado | sin términos cúbicos |
| SU(5) × SU(2), 12 espectros | abierto | conservan términos cúbicos; vacíos sin estudiar |

## 10. Siguiente paso

Usar tres filtros baratos **antes** de abrir otra cuerda, en este orden: top cúbico con la regla exacta; restos de los 45 con masa mayor que el 1 % de la escala (un solo 45, o términos con tres 45 permitidos); dobletes y tripletes con F = 0. Los primeros candidatos ya están en la lista: los dos espectros SU(5) × SU(2) con **un solo 24**, el 219 y el 221 con torsión (24, 12), que conservan términos familia·familia·Higgs. Si caen, el siguiente lugar es el mismo ciclo de tres bloques E6 con otra red derecha, donde el tercio de vuelta no equivalga a un desplazamiento del mismo tipo. Si Astra quiere cerrar M26, lo que decide es el cociente N8/S1 en H1H7 frente a G2F6 y G4F4.

## 11. Títulos propuestos para el registro

| ID | estado | título |
|---|---|---|
| R9970 | symbolic | In M26 the cubic terms F1F2H3, F1F3H2, F2F3H1, G4F1S2 and G4F1N14 vanish by right-moving momentum; 32 of 37 candidates survive (agrees with R2441) |
| R9971 | numerical | With the same rule the 24 three-family SO(10) and SU(5) x SU(2) spectra of the Z3 x Z3 cycle keep cubic family-family-Higgs terms, and the E6 one keeps no cubic term |
| R9972 | numerical | Within at most six charged singlets and four vevs per term, the M26 supports with one light Higgs pair and no triplet have the light Higgs in H1 and H3, without a cubic top |
| R9973 | numerical | String 122 with cubic and leading quartic terms and generic coefficients has a point F = D = 0 with one light Higgs pair, no massless triplet and three families; one vev is tuned |
| R9974 | numerical | At that point the up quarks have rank two and the down quarks and leptons rank one at first order; charm/top is 0.05 to 0.7 in eight draws |
| R9975 | numerical | At that point the leftovers of the adjoints add (19, 21, 22) to the one-loop coefficients and need a mass above about one per cent of the string scale; their first allowed mass has eight vevs |
| R9976 | symbolic | If W is quadratic in the adjoints and the spinor vevs do not source them, F = 0 with two independent adjoint directions leaves at least two adjoints without mass |
| R9977 | numerical | String 207: the only support found with one Higgs pair and no triplet has F different from zero at sixth order |
| R9978 | numerical | At the point of string 122 the selection rules allow three matter fields with two vevs and four with one vev; ordinary matter parity is broken |

R9979–R9989 sin usar.

## 12. Ficheros

Programas en `agents/opus-5.5-high/scripts/`: `m26_labels.py` (regla), `m26_control.py` (control), `m26_sweep.py` (lista), `m26_orders.py`, `m26_supports.py`, `m26_vacuum.py` (búsquedas), `m26_s122.py` (vacío), `m26_yukawa.py` (masas), `m26_high.py` (órdenes altos), `m26_forces.py` (fuerzas). Datos: `agents/opus-5.5-high/data/m26_sweep.json`.
