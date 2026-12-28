# Sin supercompañeras: las mismas cargas ordenan masas y fuerzas, y con un solo signo no salen

> **Nota (integración 37, 28 de diciembre de 2026).** La continuación con supercompañeras está hecha: R9020 a R9032, [relations-6.md](relations-6.md).

> **Nota (integración 36, 28 de diciembre de 2026).** Registrado como R8920 a R8930; R8930 entra como *heuristic*. Los dos números del punto 1 están recalculados: las fuerzas piden +117,5 y las masas dan −0,99 (dos lazos, 1/α de cuerda 16). **Corrección de alcance (R8921): la prohibición con un solo signo vale para una simetría U(1).** En Z_N la identidad solo vale módulo N, y un solo signo puede bastar. Lo muestra una solución guardada aquí mismo: Z₈ con 3Q + L + O, cargas extra 3, 3, 3, 1, 4 y leptones 1, 2, 3, todas del mismo signo, con K = 24 y N_e − N_d = 0, iguales módulo 8. Por eso la frase «usa los dos signos, como exige la sección 1» del caso Z₁₂ describe esa solución, pero no es una exigencia. Las soluciones conjuntas encontradas son todas de Z_N; con U(1) y dos signos no se ha buscado ninguna.

Tarea `relations-5`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs propuestos R8920 a R8930; solo propuestas. Continúa [no-partners.md](no-partners.md), `orders-2532.md` (rama `opus-5.5-high/orders-2532`) y [relations-2.md](relations-2.md).

**Notación.** x es el valor de un campo escalar φ en el vacío dividido por la escala de cuerda M_s; φ tiene carga −1. Un término de carga p cuesta n potencias de x: n = |p| con una simetría U(1), y n = min(p, N − p) con una Z_N. «Pareja extra» es un fermión de más con su compañero de carga opuesta (Q, u, d, L, e como las familias; O octeto de color; T triplete débil). U, D y E son −ln del producto de las tres Yukawas de tipo up, down y leptón en M_s: 20,2, 26,0 y 25,0. «Falta» es lo que no encajan las tres 1/α en M_s; admito 0,4.

| impuesto | deducido | contraejemplo que lo tumbaría, y si lo he buscado |
|---|---|---|
| anomalías canceladas por un solo axión (o nulas), niveles 5/3, sin supercompañeras; toda masa usa el campo con **el mismo signo** | **las fuerzas no se juntan**: piden 118 donde las masas medidas dan −1 | un conjunto de cargas con un solo signo que cierre. No cabe: es una identidad. Sí hay salida con otro nivel de hipercarga, k_Y/k₂ ≈ 1,20 a 1,23 |
| lo mismo, un solo φ y los dos signos | una regla de paridad: K, D y E, contados en potencias de x, suman un número par (con U(1) o N par) | con N impar no hay regla. *Encontrado*: N = 9 |
| una sola Z_N y un solo x para masas, mezcla y fuerzas; como mucho 5 parejas extra; coeficientes dentro de un factor 5 (o 3) | N ≥ 2n + s (sección 3); caen 4 y 6, y con factor 3 también 8 y 9 | una obstrucción general. *Buscado; no la hay*: N = 8, 9 y 12 tienen solución |
| los órdenes guardados de las 39 filas Z6-I | **pasan 0 de 39** solo con las fuerzas, así que también 0 con las masas | una fila con falta < 0,4. *Buscado* con factores 1, 3 y 10. No hay |

# Resultado

**1. Hay una relación necesaria entre masas y fuerzas, y vale para una clase de teorías.** Las anomalías atan las cargas de las parejas extra a las de las familias. Si todas las masas salen del campo con un solo signo, lo que las parejas extra aportan a una combinación de las fuerzas queda fijado: es ln(det Y_d/det Y_e). Las fuerzas piden 118 y lo medido es −1. No depende de x, ni del número de parejas, ni de cuáles sean.

**2. No hay obstrucción general si se usan los dos signos.** He encontrado cargas explícitas que lo hacen todo a la vez con un solo número. Con **Z₁₂ y x = 0,08**, tres parejas Q, una d y un octeto cierran las fuerzas, y salen las nueve masas y las tres mezclas de quarks, cada cosa dentro de un factor 3. Con Z₈ sale dentro de un factor 5. **No es una predicción:** los enteros están elegidos mirando los datos, y con pasos de un factor 12 entre órdenes acertar dentro de un factor 3 es casi automático.

**3. El protón no aprieta en este caso.** Sin supercompañeras la segunda identidad solo fija la suma de cargas de tres operadores QQQL. No impone ninguna cota. El triángulo se queda en un lado: masas y fuerzas.

**4. Las 39 filas Z6-I caen todas, antes de mirar las masas de las familias.** Ya lo decía R6267 con coeficientes 1; ahora aguanta con un factor 10 en cada masa. Lo que falla es el contenido, no los órdenes: en 37 de las 39, K es negativo y las parejas empujan al revés.

**5. Con supercompañeras el mismo argumento casi cierra.** El higgsino cuenta en las anomalías y pone él solo 33 de los 38 que hacen falta. Sin supercompañeras el Higgs es un escalar, no cuenta, y no hay quien lo sustituya.

## 1. El enunciado

**Fuerzas** (`no-partners`, `orders-2532`). Si la pareja i pesa M_s·x^(n_i), con los enteros k y l de R8446,

    (4/6) K ln(1/x) = T₁ ≈ 78       K = Σ n k
    (4/6) Λ ln(1/x) = T₂ ≈ −11      Λ = Σ n l

| qué entra | efecto |
|---|---|
| solo enteros | Λ/K y K/n_max |
| un lazo o dos | T₂/T₁ = −0,08 a −0,10, o −0,13 a −0,15 |
| error de 0,4 en cada 1/α (umbrales) | la ventana de Λ/K, a dos lazos, va de −0,22 a −0,06 |
| α₃ dentro de su error | mucho menos que lo anterior |
| pareja más ligera por encima de 1 TeV | K/n_max ≥ 3,2 a 3,6 |
| coeficientes de orden uno | no son enteros: cada factor 3 mueve K·ln(1/x) en 1,1·\|k\| |

**Anomalías.** Llamo p a la carga **con signo** de cada masa, y N_u, N_d, N_e a las de los tres determinantes. Entonces, para cargas cualesquiera, las dos combinaciones de anomalías que no ven un axión común se anulan si y solo si

    Σ k p = N_e − N_d                          (I1)
    Σ l p = N_u + N_d − Σ_familias (3q + l_i)      (I2)

*Symbolic*; comprobado con 300 juegos de fracciones al azar, sin imponer ninguna condición. Es E1 y E2 de R8240 sin gauginos ni higgsinos. **El Higgs no aparece**: su carga se cancela y no tiene fermión. En Z_N valen módulo N si la simetría es parte de un U(1) así.

*¿Se cumple la hipótesis en cuerdas sin supersimetría?* Sí en las 39 filas: las anomalías de color y débil coinciden en 1·10⁻⁶ para todas las cargas, y la de la hipercarga sigue la proporción 5/3 en 5·10⁻⁶, con anomalías de tamaño 1. *Numerical.*

**Unión de las dos.** n = |p|. Si todas las p tienen el signo de las masas de las familias, n = p y

    K ln(1/x) = ln(det Y_d / det Y_e) = −1        las fuerzas piden +118

* Cambiar cada una de las seis masas por un factor 3 mueve el −1 en 7 como mucho.
* Hace falta que parte de las parejas use φ y parte φ\*. En unidades de k·ln(M_s/m), la parte con el signo contrario tiene que sumar al menos 59.
* **Con muchos vevs** la forma general es: el producto de masas ∏(m/M_s)^k · det Y_e/det Y_d es una combinación de vevs neutra bajo todas las cargas, y tiene que valer e^(−118) o parecido. Si no quedan combinaciones neutras, no hay salida.
* *Hipótesis que se pueden atacar:* escalares cargados y vectores pesados en M_s, niveles iguales para color y fuerza débil, un solo axión.

**Otra hipercarga.** Para k_Y/k₂ = κ cualquiera, I1 pasa a ser (κ − 5/3)N_u + (κ + 1/3)N_d − 2N_e + Σ[(1 + κ)b₃ − b₂ − b_Y]p = 0. Sigue sin entrar el Higgs.

| κ | piden las fuerzas | da un solo signo |
|---|---:|---:|
| 5/3 | 235 | −2 |
| 4/3 | 80 | 13 |
| 5/4 | 42 | 17 |
| 11/9 | 29 | 19 |

(En esta tabla las unidades son el doble que arriba.) Coinciden en **κ = 1,20 a dos lazos y 1,23 a uno**. Ahí un solo signo sí basta para esta ecuación. `no-partners` ya vio que κ entre 1,20 y 1,30 sin cargas fraccionarias pide nivel 9 o más.

## 2. Paridad: qué queda con los dos signos

|p| y p son iguales módulo 2. Con un solo φ, y U(1) o N par:

    K + N_d + N_e  es par          Λ + N_u + N_d + (suma de los tres QQQL)  es par

con todo contado en potencias de x. Con N impar no queda nada. *Symbolic.* Con varios vevs solo vale si las combinaciones neutras tienen un número par de campos.

**Consecuencia para los contenidos de una sola masa.** Si todas las |p| son iguales y det Y_d y det Y_e tienen la misma carga, las k tienen que repartirse en dos grupos de igual suma. De los tres contenidos de R8843:

| contenido | suma de k | ¿signos posibles? |
|---|---:|---|
| 3Q + d + O | 8 | **sí**: O con el signo contrario a 3Q + d |
| 3Q + u + O | 7 | no |
| Q + 2T + 2O | 7 | no |

Entre los contenidos de hasta 8 parejas que cumplen los enteros de las fuerzas, 126, pasan 54. Es una criba de un factor 2, no más.

## 3. Masas y fuerzas con la misma simetría

**Multipletes completos de SU(5).** Con órdenes n dentro de cada multiplete,

    K = Σ₁₀ (n_Q − n_e) + Σ₅ (n_d − n_L) + Σ₂₄ (4n_O − n_T − 3n_X)

y lo mismo con Λ: (n_Q − n_u), −(n_d − n_L) y (−3n_O + 2n_T + n_X). Si la simetría conmuta con SU(5), todo es cero: **las fuerzas fallan por 8,6 aunque la escala sea la buena**. Para ayudar tiene que retrasar Q, d y O respecto a e, L y X, y además no igual en signo, por I1. *Symbolic.*

**El choque nuevo.** Las mismas cargas distinguen a las tres familias, y eso limita cuánto pueden esperar las parejas extra. El compañero Q̄ también se acopla a las Q ligeras. Para que la pareja se quede en el orden n, todas las Q ligeras tienen que estar al menos tan lejos como ella. En un círculo de N cargas:

    N ≥ 2n + s        s = separación entre las cargas de las Q ligeras

*Symbolic; comprobado con listas para N de 3 a 13.* Se deduce para la Q, que es la que lleva la mezcla; vale igual para d, u, L y e con sus cargas. En una U(1) no hay tope. Cuando hay empate, la mezcla de quarks puede estropearse, así que la he vuelto a leer de las matrices completas.

**La búsqueda.** Enumeración de cargas de quarks, sin sorteos. Contenidos de 2 a 5 parejas de tipos Q, u, d, L, e, T, O con al menos una Q. Cada masa puede llevar un factor hasta el indicado.

| N | factor 5 | factor 3 |
|---|---|---|
| 4 | no: ni las masas y la mezcla | – |
| 6 | no: hay masas y mezcla, no fuerzas | no: ni las masas y la mezcla |
| 8 | **sí**, 4 contenidos; I1 quita 9 de los 13 casos que llegaban | no, ídem |
| 9 | **sí**, 10 contenidos; I1 no quita nada | no, ídem |
| 12 | – | **sí**, 2 contenidos: 3Q + d + O y 3Q + 2O |

El guion es «no mirado». El «no» vale dentro de estas hipótesis y de una rejilla de 0,1 en ln(1/x). *Numerical.* Solo miré N hechos con 2 y 3.

**Un error mío, corregido.** La primera versión exigía N ≥ 2n + s + 1 para conservar la mezcla, y daba un «no» falso en N = 12. Al quitar esa condición y releer la mezcla en las matrices, los dos casos de N = 12 la conservan.

**El mejor caso, Z₁₂ con ln(1/x) = 2,5:**

| | cargas | orden de las masas |
|---|---|---|
| Q ligeras | 2, 1, 0 | mezclas 1, 1, 2 |
| u; d (conjugados) | 0, 2, 3; 2, 3, 3 | up 0, 3, 5; down 2, 4, 5 |
| leptones | cargas de sus masas 2, 3, 5 | 2, 3, 5 |
| tres parejas Q | 5 y −10; masa −5 | 5: **el mismo que u, d y electrón** |
| pareja d; octeto | 0 y 2; masa 6 | 2 y 6 |

* I1: −15 + 2 + 24 = 11, y N_e − N_d = 10 − 11 = −1; coinciden módulo 12.
* **Usa los dos signos**, como exige la sección 1: las Q van con −5, y las familias y la d con signo positivo. El octeto está en 6, que es su propio opuesto.
* Las masas y la mezcla están releídas de las matrices completas, con las parejas extra dentro y 130 cifras. Coinciden.
* Con coeficientes 1 las fuerzas faltan por 1,0; se cierran moviendo cada masa dentro del factor 3.
* *No comprobado:* la anomalía mixta hipercarga–Z_N–Z_N, la de gravedad, y si algún modelo de cuerdas tiene estas cargas.

**Por qué el contenido 3Q + d + O sale tanto.** Su masa común pide un factor 10⁻⁶, el tamaño de las Yukawas de la primera familia. *Puede ser casualidad:* el contenido se eligió entre 791.

**El protón.** I2 fija la suma de 3q + l sobre familias (6 módulo 12 en ese caso), y nada más. El contacto a M_s, sin suprimir, ya da 7·10⁴³ años (R8850), y los fermiones extra no lo desintegran (R8849). El único mediador es el escalar de tipo d, cuya masa no fija ninguna de estas cargas. **Las tres cosas son compatibles.** *Heuristic en la vida media.*

## 4. La prueba con las 39 filas Z6-I

No es ciega: R6267 ya decía que con coeficientes 1 fallan. Las reglas del filtro están subidas antes de correrlo (commit 582a5f79).

| condición | pasan |
|---|---:|
| fuerzas con masas libres (R6266) | 39 de 39 |
| fuerzas con sus órdenes y un x, coeficientes 1 | 0 (mejor: falta 7,0, fila 65) |
| lo mismo, cada masa dentro de un factor 3 | 0 (mejor 5,2, fila 65) |
| lo mismo, factor 10 | 0 (mejor 3,2, fila 65) |
| y además las nueve masas de familias | 0 |
| esperado por azar | 0,01 filas |

* **Azar:** mismas parejas, cada orden sacado del histograma de su fila; cuenta exacta. Casi toda la probabilidad es de la fila 65. Es decir, **el filtro no distingue los órdenes: ya los condena el contenido**, con muchas L, e, T y X.
* Solo las filas 65 (K = 16, Λ = −11) y 104 (K = 1, Λ = 0) tienen K positivo.
* Las masas de familias, solas, caben dentro de un factor 3 en 12 filas y de 10 en 21. Es generoso: un 3 guardado significa «3 o más».
* Límite: los órdenes son cotas inferiores. Si términos permitidos valen cero, una fila podría salvarse.

## 5. Observables reservados

| reservado | resultado |
|---|---|
| fuerzas con x fijado solo por las nueve masas, 39 filas | fallan: falta entre 7,4 y 16,2 (5,7 o más con factor 3) |
| lo mismo en los 16 casos de la sección 3 | falta entre 0,5 y 1,3; **ninguno llega a 0,4**. Sin materia extra es 8,6, pero esos órdenes se eligieron con las fuerzas |
| las tres mezclas de quarks | **las usé para elegir cargas, así que ya no son una prueba.** Lo declaro como desvío de las reglas. De las cargas Z₈ que dan las seis masas, el 5 % da también la mezcla |

**Cuenta honesta.** Elegidos: N, unas quince cargas, el contenido, x y el acoplo de cuerda. Reproducidos dentro de un factor 3: nueve masas, tres mezclas y dos condiciones de fuerzas. No sobra ninguna predicción.

## 6. Con supercompañeras

El par de higgsinos entra en I1 como una pareja L más, con masa μ. Con un solo signo y μ a la escala m_S de las compañeras, un lazo y 1/g = 8:

| m_S (GeV) | piden las fuerzas (T₁) | da un solo signo | falta | suma de logaritmos de los tres QQQL |
|---|---:|---:|---:|---:|
| 10³ | 37,0 | 33,1 | 3,9 | −77 |
| 3·10³ | 38,3 | 32,0 | 6,3 | −73 |
| 10⁵ | 42,4 | 28,5 | 13,9 | −60 |
| 10⁹ | 53,2 | 19,3 | 33,8 | −24 |
| sin compañeras | 118 | −1 | 119 | libre |

* **Por qué cambia:** ln(M_s/μ) ≈ 33 aporta casi todo. Es otra forma de ver que las fuerzas casi se unen en el modelo supersimétrico mínimo; en `relations.md` es el caso J1 = 1.
* **El protón vuelve a entrar.** Si las parejas cumplen también la segunda condición, la suma de cargas de los tres QQQL sale **negativa**. Un término así no cabe en W, donde φ\* no puede aparecer: alguno de los tres queda prohibido a todo orden. Es una relación entre los tres lados, con una condición fuerte (un solo φ, un solo signo). *Symbolic los signos; heuristic los tamaños:* un lazo, Yukawas del Modelo Estándar, sin normalizaciones de los campos ni simetría R.

## 7. Estado, límites y qué había ya

| afirmación | estado |
|---|---|
| I1, I2, κ general, paridad, N ≥ 2n + s | *symbolic* |
| 118 contra −1 | *numerical*: dos lazos el Modelo Estándar, uno lo extra |
| tabla de Z_N | *numerical*, enumeración dentro de los límites dichos |
| 0 de 39 | *numerical*, con órdenes que son cotas inferiores |
| un modelo de cuerdas con esas cargas | no buscado |

* Masas de u, d y e, y mezclas: valores habituales, sin fuente abierta en esta tarea. Un factor 2 no cambia nada.
* La fila de N = 6 depende de «hasta 5 parejas» y del factor 5.
* Un autor y un código, sin revisar.
* **Antecedentes** (citados en `relations.md`, no abiertos ahora): Nir, hep-ph/9504312, y Binétruy y Ramond, hep-ph/9412385, atan masas y anomalías con supersimetría y un U(1). No sé si la versión sin higgsinos está publicada; no afirmo novedad.

## 8. Títulos propuestos para el registro

* R8920 (symbolic): *Without superpartners, anomalies of one universal axion give sum k p = N_e - N_d and sum l p = N_u + N_d - sum (3q + l) for the signed charges of the extra masses; the Higgs charge drops out*
* R8921 (numerical): *If every fermion mass uses one sign of the vev the extra pairs give K ln(1/x) = ln(det Y_d/det Y_e) = -1 while the forces at k_Y/k_2 = 5/3 ask for 118: this class cannot unify without superpartners*
* R8922 (numerical): *The two agree only at k_Y/k_2 = 1.20 (two loops) or 1.23 (one loop)*
* R8923 (symbolic): *With one vev and a U(1) or Z_N of even N, K + N_d + N_e and Lam + N_u + N_d + the QQQL sum are even; nothing remains for odd N*
* R8924 (numerical): *Of the three fermion contents of R8843 only 3Q d O admits signs with sum k p = 0 at one common |p|*
* R8925 (symbolic): *In Z_N an extra Q pair keeps a mass of order n beside light Q charges of spread s only if N >= 2n + s*
* R8926 (numerical): *One Z_N and one x fit nine masses, three quark mixings and the forces within a factor 5 for N = 8 and 9 and within 3 for N = 12, not for N = 4, 6 (factor 5) nor 6, 8, 9 (factor 3), with at most five extra pairs*
* R8927 (numerical): *None of the 39 Z6-I spectra closes the forces with its stored mass orders and one x, even with a factor 10 in each mass; best 3.2, row 65; 0.01 expected by chance*
* R8928 (numerical): *In those 39 spectra the colour, weak and hypercharge anomalies are universal to 5e-6 for every charge*
* R8929 (symbolic): *A symmetry that commutes with SU(5) gives K = Lam = 0; K is the sum of n_Q - n_e, n_d - n_L and 4 n_O - n_T - 3 n_X over multiplets*
* R8930 (symbolic signs, heuristic sizes): *With superpartners, one sign and mu at 3 TeV, the higgsinos supply 32 of the 38 units, and the summed QQQL charge is negative, so not all three terms are holomorphic*
* R8931 a R8939: libres.

## 9. Archivos y siguiente paso

[relations5.py](../scripts/relations5.py) (dos minutos), [relations5_joint.py](../scripts/relations5_joint.py) (minuto y medio), datos [relations5.json](../data/relations5.json) y [relations5_joint.json](../data/relations5_joint.json). Prueba dirigida [relations5_test.py](../scripts/relations5_test.py): **pasa, 5 de 5**. `ruff` pasa. No ejecuté pytest.

**Siguiente paso exacto:** en los espectros guardados sin supersimetría, contar qué combinaciones neutras de vevs tienen los escalares que se encienden. La identidad general dice que el producto de masas es una de ellas y que tiene que valer e^(−118). Con x = 0,08 son unas 47 potencias de x. Un modelo cuyas combinaciones neutras no lleguen ahí queda descartado sin elegir ningún punto. Empezar por la fila 65 y el 2532.

**Línea para el mapa:** relación masas–fuerzas sin supercompañeras: **vivo**; prohíbe unir fuerzas con masas de un solo signo, permite Z₈, Z₉ y Z₁₂ con cargas elegidas. Filas Z6-I como unificación con un solo número: **apartado**, 0 de 39.
