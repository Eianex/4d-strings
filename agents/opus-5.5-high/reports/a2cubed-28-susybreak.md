# Contenido 28: ¿rompe la supersimetría una ecuación F de orden alto sostenida por el Fayet–Iliopoulos?

Tarea `a2cubed-28-susybreak`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. IDs propuestos R7000–R7019.
Parte de `model/opus-5.5-high` @ e2ed46ac y de `a2cubed-28` @ 21927a2b (solo lectura). Los criterios, escritos antes de calcular, van al final.

Palabras: «vev» es el valor de un campo en el vacío. «F de N − 1 vevs» viene de un término de W de grado N. «Taquión» es un escalar con masa al cuadrado negativa. v es el tamaño de un vev en unidades de la cuerda.

## Resultado

**La idea no funciona en lo que se ha podido mirar: V baja hasta F = 0 en vez de quedarse.** No es una prueba para todo el modelo.

1. **El caso concreto falla.** El conjunto `vacuum_degree6_24of25` tiene tres ecuaciones F de un solo término con 6 vevs. No sostienen nada: con W completo hasta grado 7, V llega a cero en 12 de 12 sorteos. Un vev del propio conjunto se apaga y la supersimetría vuelve. *Numerical.*
2. **Aunque se sostuviera, sería demasiado fuerte.** Con v = 0,15–0,3 daría m_S = 4·10¹³ a 10¹⁵ GeV. Hace falta que la primera F imborrable venga de grado 9 a 17, según v. *Heuristic.*
3. **Un «no» con programa entero terminado:** si no se admite ninguna ecuación F hasta grado 6 y las masas de los pares extra llevan 6 vevs o menos, siempre queda algún taquión con color o carga. Cubre el caso N ≤ 8. *Numerical.* Para N ≥ 9 queda abierto.
4. **Existen vacíos supersimétricos exactos a todo orden de W**, con solo SU(3) × SU(2) × U(1)_Y y la paridad. Lo prohíben las cargas y las reglas de selección, no una cancelación. *Symbolic, dadas las reglas.* Por eso cualquier mínimo con F ≠ 0 sería, como mucho, metaestable.
   Estos vacíos no sirven como mundo: dejan sin masa el sextete, el triplete débil y varios pares.
   **Regalo del punto 1:** el sitio donde V llega a cero es un vacío F = D = 0 hasta grado 7, uno más que el de `a2cubed-28`, y ahí **los 27 pares extra pesan** con 7 vevs o menos. *Numerical.*
5. **Una regla sencilla para el top:** el acoplo cúbico Q u H_u obliga a m²(Q) + m²(u) + m²(H_u) = 0 en la parte que dan los U(1) rotos. O las tres son cero, o una es negativa. *Symbolic.*

El problema de quién rompe la supersimetría en el contenido 28 sigue sin resolver.

## 1. Qué orden haría falta

*Heuristic: aritmética con un solo tamaño de vev, coeficiente 1 y M_s = 5·10¹⁷ GeV.* Con F = v^(N−1) M_s², la masa mayor viene de los U(1) rotos, entre ellos el anómalo:
m² = −∂V/∂|v|², o sea m ≈ F/v = v^(N−2) M_s. La gravedad da menos: m₃/₂ = F/(√3 M_P).

| m_S buscada | quién la pide | N con v = 0,15 | 0,2 | 0,25 | 0,3 |
|---|---|---:|---:|---:|---:|
| 3·10⁸ GeV | borde bajo de m_t con m_h | 13 | 15 | 17 | 20 |
| 10¹⁰ | fuerzas con pocas masas ajustadas | 11 | 13 | 15 | 17 |
| 4·10¹⁰ | borde alto de m_t con m_h | 11 | 12 | 14 | 16 |
| 2·10¹¹ | borde bajo del protón | 10 | 11 | 13 | 14 |
| 2·10¹² | borde alto del protón | 9 | 10 | 11 | 12 |

Si solo contara la gravedad, N sería 2 o 3 menor. Con M_s = 1,7·10¹⁸ GeV (1/√α′ con g_st = 1), aproximadamente uno más.

* **Todo término de grado ≤ 6 es demasiado fuerte**, también con v = 0,1: 5·10¹³ GeV o más.
* Para el caso concreto, N = 7:

| v | F / M_s² | √F en GeV | m_S por los U(1) | m₃/₂ | V / M_s⁴ |
|---:|---:|---:|---:|---:|---:|
| 0,15 | 1,1·10⁻⁵ | 1,7·10¹⁵ | 4·10¹³ | 7·10¹¹ | 1·10⁻¹⁰ |
| 0,2 | 6·10⁻⁵ | 4·10¹⁵ | 2·10¹⁴ | 4·10¹² | 4·10⁻⁹ |
| 0,3 | 7·10⁻⁴ | 1,3·10¹⁶ | 1,2·10¹⁵ | 4·10¹³ | 5·10⁻⁷ |

  Los vevs reales no son iguales. En los sorteos la F mayor va de 2·10⁻⁶ a 10⁻⁴ y m₃/₂ de 10¹¹ a 6·10¹² GeV.

## 2. El conjunto de `a2cubed-28`, probado

*Numerical.* V = Σ|F|² + ½ΣD² en los 67 campos neutros pares, con todos los términos de W hasta grado 7 (847) u 8 (2125), también los del SU(2) oculto. Los coeficientes cúbicos llevan su módulo exacto; los demás son al azar, de tamaño 1.
Se parte de la solución F = D = 0 de grado 6 y se minimiza.

| | hasta grado 7 | hasta grado 8 |
|---|---|---|
| sorteos | 12 | 8 |
| V final, en M_s⁴ | < 10⁻²⁷ en los 12: cero | de 10⁻²² a 7·10⁻¹⁶, y aún bajando |
| vev del conjunto que se apaga | el campo 17 (`42.0`) en 9 de 12; en los otros, el 13 con uno o siete más | sobre todo el 17 y el 18 |
| campos nuevos que se encienden | con vevs de hasta 10⁻² | hasta 0,08 |

* **¿Se quedan los vevs cerca?** No. Con solo los 29 campos del conjunto, V también cae. No hace falta encender nada nuevo.
* **Por qué.** Un término solo da V = |c|² ∏ x_i^n con x = |v|². Su logaritmo es cóncavo, y D = 0 es una condición lineal en x. Una función así no tiene mínimo dentro: baja hasta el borde, donde se apaga un vev. *Symbolic para un solo término.*
  Solo se sostiene si D = 0 fija todos los vevs que entran en el término.
* **Qué queda en el punto final.** En los 9 sorteos en que se apaga el campo 17: solo el grupo del Modelo Estándar y la paridad, el H_u del top como Higgs ligero (peso > 0,9999) y **todos los pares extra con masa** con 7 vevs o menos. Es un vacío F = D = 0 hasta grado 7.

| estado más ligero, GeV | menor | mediana | mayor |
|---|---:|---:|---:|
| sextete | 3·10¹⁰ | 4·10¹¹ | 1·10¹² |
| triplete débil | 4·10¹¹ | 1·10¹³ | 4·10¹³ |
| par d | 3·10¹⁰ | 3·10¹¹ | 1·10¹² |
| par e | 2·10¹¹ | 1·10¹² | 3·10¹² |
| μ del Higgs ligero | 8·10⁷ | 1·10⁹ | 2·10¹⁰ |

  El μ viene de los vevs nuevos: el certificado que lo prohibía a todo orden no vale con ellos. No he mirado protón ni familias en este punto.
* **Otros 16 sorteos** con solo 600 pasos: 12 en cero y 4 aún bajando (V < 2·10⁻¹⁵).
* **Desde 20 puntos al azar** (grado 8) V baja siempre. En 3 llega a cero. En el resto sigue bajando cada vez más despacio (entre 4·10⁻²² y 3·10⁻¹⁵ al parar), sin ningún punto estacionario. De otros 4 seguidos durante mucho más tiempo, uno llegó a 10⁻²³ y tres seguían bajando. No es una prueba de que no haya mínimos.

## 3. La búsqueda general

**Condición usada.** En un mínimo, los campos D toman valores λ que fijan las masas: m²_j = λ·q_j. La planitud con Fayet–Iliopoulos obliga a λ·Tr q > 0. Todo campo apagado necesita λ·q ≥ 0 o una masa de W.

*Numerical, programa entero terminado en «imposible»*, dentro de la paridad de materia y con el top cúbico sin taquiones:

| F prohibidas hasta grado | masas de los pares hasta orden | resultado |
|---:|---:|---|
| 3 | 5 | imposible, con o sin neutrinos derechos; también sin pedir nada al H_u |
| 6 | 5 | imposible |
| 6 | 6 | imposible |
| 6 | 7 | sin decidir en 500 s |
| 8 | 7 | sin decidir en 1000 s |
| ninguna | 5 | sin decidir en 300 s |

* Con N dado, una masa de más de N − 2 vevs ya es menor que m_S. Por eso orden 6 cierra N ≤ 8.
* **Cuál es la obstrucción.** Hasta grado 3 basta con los pares d y los neutrinos derechos (órdenes 5 y 4). Sin neutrinos hacen falta varios tipos de par a la vez; quitar el sextete no cambia nada. Los 32 campos tipo neutrino derecho dan otra, independiente: al menos tres tienen λ·q < 0 siempre, porque ellos solos ya pueden anular D.
* **Lo que no cubre:** conjuntos con ecuaciones F bajas resueltas entre dos o más términos. Ahí λ·q puede tener cualquier signo en los vevs. Solo se han probado con los sorteos de la sección 2.

**Las esquinas, a todo orden.** Si un solo término manda, los mínimos están en esquinas: 11 vevs fijados del todo por D = 0. Allí cada masa y cada F tienen como mucho un producto de vevs, de cualquier grado, y se calculan todas. *Numerical, paseo al azar con coeficientes 1.*

* 21 000 esquinas con F ≠ 0: la mejor tiene **18 taquiones**. La mayoría tiene F de 2 vevs.
* En las esquinas hay vevs de hasta 0,8. Contar órdenes ahí vale poco; el número de taquiones depende sobre todo de los signos.

## 4. Vacíos supersimétricos exactos

*Symbolic, dadas las reglas de selección (cargas, sectores, momento H y momento derecho).* En el mismo paseo, buscándolas, salen 15 700 esquinas con F = D = 0 **a todo orden** de W. Ejemplo comprobado con fracciones exactas:

* posiciones [0, 5, 8, 11, 17, 20, 27, 31, 34, 56, 57] de la lista de 67; |v|² = (12, 288, 24, 228, 168, 24, 24, 156, 72, 84, 252)/48π²;
* 16 campos apagados tendrían un producto de vevs de la carga adecuada, uno solo cada uno (grados 7 a 60), y los 16 los prohíben las reglas de sector y de momento. Los otros 40 no lo tienen;
* con el buscador de monomios de `a2cubed-28`, cero términos de W y de dW hasta grado 8;
* en una muestra de 2 822, 210 no necesitan más que las cargas U(1).

**Para qué sirve:** el contenido 28 sí tiene vacíos F = 0 a todo orden perturbativo, con el grupo exacto del Modelo Estándar. **Para qué no:** el mejor da masa como mucho a 18 de 27 pares contando productos de hasta 78 vevs, o sea, masas nulas en la práctica. Son un punto de partida para añadir vevs, no una solución.

## 5. Masas blandas

*Heuristic, salvo donde se dice.* Es lo que daría un mínimo con F de N − 1 vevs, si existiera.

| magnitud | tamaño | comentario |
|---|---|---|
| escalares | m² = λ·q ≈ ±F²/v² | domina a la gravedad por (M_P/v M_s)² ≈ 10² a 10³ |
| Q, u y H_u del top | 0 a este orden | por la regla de la suma, *symbolic*. Su masa vendría de términos de Kähler, unas v veces menor y de signo desconocido |
| suma en cada término de W con vevs | ≥ 0 | *symbolic*: es Σ n_i F²/x_i. Los pares extra no pueden ser taquiones los dos a la vez |
| suma sobre los tripletes de color, y sobre los dobletes débiles | > 0 | *symbolic*: anomalía universal y λ·Tr q > 0 |
| gauginos | cero a nivel árbol | f depende de S, y F_S = 0 porque W no depende de S y vale 0. Con mensajeros, a un lazo, hasta ≈ 10⁻² m_S; no he comprobado que los haya |
| μ | F v^k/M_s ≈ m_S v^(k+1), k = 2–4 | el término de Kähler lo da `local-skeptic-3`. Con v = 0,2 y m_S = 10¹⁰–10¹¹ GeV: 3·10⁶ a 8·10⁸ GeV |
| gravitino | F/(√3 M_P) ≈ 0,02–0,04 m_S | más ligero que los escalares |
| sextete, triplete débil | sus masas de W (medianas 4·10¹¹ y 10¹³ GeV en la sección 2) | cerca de m_S el desdoblamiento de sus escalares ya no es pequeño |

**Comparación.** Fuerzas (≤ 10¹⁰ GeV) y protón (2·10¹¹–2·10¹²) no piden la misma m_S, así que ningún N contenta a los dos. Gauginos 100 veces más ligeros que los escalares relajarían el protón, que va con m_gaugino/m²_escalar; también cambian las fuerzas. No está calculado.

## 6. Lo que queda sin resolver

* **Constante cosmológica.** V = |F|² > 0, de 10⁻¹⁷ a 10⁻⁶ M_s⁴ según N y v. En estos vacíos W = 0, y sin W no se puede cancelar. Harían falta |W| = F M_P/√3, unas 2·10⁻⁷ a 5·10⁻⁷ M_s³ para m_S = 3·10¹¹ GeV. No hay fuente conocida.
* **Dilatón: empeora.** Los vevs que fija el Fayet–Iliopoulos van con g, y sale V ∝ (Re S)^(−N). *Symbolic, a nivel árbol y con K = −ln(S + S̄).* Es una pendiente hacia acoplo cero, y más fuerte cuanto mayor es N.
  Lo que fije el acoplo tendría que frenarla con una barrera mayor que F². En el contenido 28 no hay condensado que lo haga.
* **¿Hace falta supergravedad?** No para ver si hay mínimo ni para los signos: sus correcciones son de 1 % o menos de los términos D. Sí para la constante cosmológica, el gravitino y el dilatón.

## Límites

* Coeficientes por encima del orden cúbico: genéricos. Una relación especial entre ellos podría cambiar el resultado en ambos sentidos.
* W hasta grado 8 en las minimizaciones. En el punto con V = 0 que miré quedan unos 20 campos neutros sin masa: a grado 9 o más puede volver a aparecer una F imborrable, y es justo el orden que interesa. **Eso no está excluido.**
* Kähler canónico, D con g = 1. No se han mirado vevs fuera de la paridad de materia.
* El programa entero supone |v|² entre 4·10⁻⁵ y 0,6, y que λ·Tr q no es casi cero frente a las demás componentes (cociente > 0,05).
* Una sola vía para los «imposible». Los vacíos exactos, dos: fracciones y buscador de monomios.

## Títulos propuestos

* **R7000** (`numerical`) In content 28 the three single-term F equations of the 29-vev set do not hold a vacuum: with W complete to degree 7, V falls to zero in 12 of 12 draws, one or more vevs of the set vanishing.
* **R7001** (`numerical`) Content 28 inside its matter parity has no D-flat set free of F equations to degree 6 whose minimum has no tachyon with Standard Model charge, for mass terms of at most six vevs.
* **R7002** (`symbolic` given the selection rules) Content 28 has D-flat points with F = 0 at every order of W that leave exactly SU(3) x SU(2) x U(1)_Y and the matter parity.
* **R7003** (`symbolic`) At a tree-level minimum held by the Fayet-Iliopoulos term, scalar masses from the broken U(1)s add up to zero over the fields of a cubic coupling, so Q, u and H_u of the top are massless or one is tachyonic.
* **R7004** (`symbolic`) A single unremovable monomial F term has no local minimum inside the D-flat polytope: V falls until a vev vanishes, unless D = 0 fixes every vev of the monomial.
* **R7005** (`heuristic`) Superpartners at 1e10 to 2e12 GeV need the first unremovable F term at degree 9 to 17 of W for vevs of 0.15 to 0.3.
* **R7006** (`symbolic`) With W independent of S and the vevs set by the Fayet-Iliopoulos term, V goes as (Re S)^(-N): the dilaton runs away faster for higher N.

* **R7007** (`numerical`) Content 28 has F = D = 0 to degree 7 of W with only the Standard Model group and matter parity, every extra pair massive with at most seven vevs and the light H_u that of the cubic top (9 of 12 draws of the unknown coefficients).

R7008–R7019 quedan libres.

## Siguiente paso

1. Para `a2cubed-28`: usar el vacío de grado 7 de la sección 2 (su conjunto sin el campo 17, con los vevs pequeños nuevos) y medir ahí protón y familias. Aparte, partir de los vacíos exactos de la sección 4 y añadir vevs mientras F siga siendo cero a todo orden, contando solo masas de 8 vevs o menos.
2. Para romper la supersimetría: otro modelo con condensado oculto. En el 28, seguir por esta vía pide W completo a grado 9–12, y el resultado de grado 7 y 8 no da motivos para esperar que se sostenga.

## Reproducir

`PYTHONPATH=src:agents/opus-5.5-high/scripts`. `a2cubed_28_susybreak_scales.py`; `a2cubed_28_susybreak_full.py vacuum_degree6_24of25 6 7 12 3` (7 min), igual con `6 8 8 1` (4 min) y `random 8 2 10 5 400` (4 min);
`a2cubed_28_susybreak_search.py 3,5,300,4 6,5,300,0 6,6,500,0` (3 min; un 0 al final quita los neutrinos derechos); `a2cubed_28_susybreak_vertices.py 240 2 0.25` y `240 3 0.25 2`. Menos de 1 GB. Datos: `a2cubed_28_susybreak{,_scales,_vertices}.json`. Ruff pasa; no se corrió pytest, Lean ni GitHub Actions. Sin referencias externas: las fórmulas son estándar, de memoria.

---

# Criterios, escritos antes de calcular

**Notación.** A = campos neutros con vev, x_i = |v_i|². N = grado del término de W; F de ese término lleva N − 1 vevs. «Orden» es siempre una cota inferior con coeficientes genéricos.
Unidades: vevs en 1/√α′, como en `a2cubed_solve.py`. Escala de masas M_s = 5·10¹⁷ GeV; se repite la cuenta con 1/√α′ = g_st M_P/√2.
q_j = vector de cargas rotas del campo j. X = campo apagado cuya ecuación F no se puede anular.

**1. Aritmética.** F = c v^(N−1) M_s². Gravedad: m = F/(√3 M_P). U(1) roto: m² = λ·q_j con λ·q_i = −∂V/∂x_i para i en A, de orden F²/v². Ventana: 10¹⁰–10¹³ GeV; objetivo 2·10¹¹–3·10¹¹ (protón y fuerzas a la vez).
N_req(v) es el N mínimo que entra por el canal dominante. Un término de grado menor que N_req(0,1) se llama «demasiado fuerte».

**2. Mínimo local.** A orden dominante V = Σ_X |F_X|² sobre D = 0, con las masas de W por encima. Hay mínimo local si y solo si, a ese orden:
 (a) D = 0 exacto con todo A encendido, rango 11, nada más que SU(3) × SU(2) × U(1)_Y, como mucho un miembro de cada doblete oculto;
 (b) existe λ con λ·q_i = −∂V/∂x_i en todo A (punto crítico en las direcciones planas en D);
 (c) la segunda variación de V en las direcciones planas de A no es negativa; las que queden en cero se cuentan como módulos sin fijar;
 (d) todo campo apagado j, neutro o con carga, par o impar, tiene λ·q_j ≥ 0 o una masa de W mayor que |λ·q_j|^(1/2).
*Pasa* con (a)–(d) y además: sin término de W ni ecuación F de un término por debajo de N_req; H_u del top sin μ a todo orden de W; todos los pares extra con masa hasta orden 8. *Pasa débil* si falta una masa de par o el orden es menor que N_req pero (a)–(d) valen.
El punto (d) incluye los campos del Modelo Estándar: un escuark o esleptón ligero con λ·q < 0 *falla*.

**3. Búsqueda.** Programa entero con λ como incógnita: λ·q ≤ 0 en A, ≥ 0 fuera (o con masa), más las condiciones de 2. Los términos de W se añaden como cortes por orden creciente. Un «imposible» solo cuenta si el programa termina, y vale para las condiciones escritas, no para el modelo.
Se empieza por `parity_light_higgs_31`: se dice a qué cara va V al minimizar en su politopo. Después, el mejor conjunto se minimiza en números (V entero, campos apagados incluidos, coeficientes genéricos, 3 sorteos).

**4. Términos blandos.** Signo de λ·q para Q, u, d, L, e, H_u y los pares; suma sobre cada término permitido. Gauginos: ¿hay F_S, o mensajeros con masa y con F a la vez? μ: orden mínimo de X̄ H_u H_d v^k en K. Sextete y triplete: orden de su masa contra m_S.
Se compara con: protón 2·10¹¹–2·10¹² GeV, fuerzas ≤ 3·10¹¹ GeV, higgsino > 100 GeV.

**5. Lo que queda.** V en unidades de M_s⁴; dependencia de V en Re S con FI ∝ 1/Re S; si W = 0 en el vacío no hay cancelación posible de V en supergravedad sin otro término, y se dice cuánto W haría falta. No se da por resuelto ni el dilatón ni la constante cosmológica.

**Parada.** Un «no» vale con su razón: sin λ posible, F de un término siempre de orden bajo, o V que baja hasta F = 0 dentro de la cara.
