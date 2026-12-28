# ORIGIN 15: la cota de copias aguanta la revisión, pero no sobrevive sin «toda la energía izquierda es carga»

> **Nota (integración 39, 28 de diciembre de 2026).** Buscada la estructura «solo las Q son copias de los planos» ([origin-16.md](origin-16.md)): existe como espectro con k_Y = 17/3 y no con 5/3; las fuerzas fallan, y el charm con el Higgs que sale ligero solo no aparece hasta orden 7.

> **Nota (integración 38, 28 de diciembre de 2026).** Registrado como R9160 a R9174. R9161, R9163 y R9170 entran como *heuristic*, un escalón por debajo de lo propuesto, porque usan las hipótesis de localidad de R2413. Repetidas la prueba dirigida y, aparte, la aritmética de la cota y de las dos columnas de la tabla. Los únicos valores de N que admite la anomalía en D = 8 son 3.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9160 a R9179, solo propuestas. Continúa y corrige [origin-14.md](origin-14.md). La prueba corta de la sección 1 es de **Astra** (R2413 y R2414, `notes/astra-spin-budget.md` @ 05be6f35). Un autor, sin revisar. Teoría de perturbaciones, nivel árbol.

Notación: **H** es la hipótesis p² = 2, es decir, toda la energía izquierda de la partícula es carga. h_L es la energía izquierda que *no* es carga: p²/2 + h_L = 1.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| H y N copias de una mano con las mismas cargas, D par | **N (D − 2) ≤ 8**: 1, 1, 2, 4 en D = 10, 8, 6, 4 | una cuerda con más y con H | Es demostración, por dos caminos |
| H y supersimetría en D = 4, copias fuera del multiplete de fuerza | N ≤ 3 | cuatro así | Es demostración |
| En vez de H: el resto izquierdo, multiplicado por su conjugado, solo da la identidad | la misma cota, valga h_L lo que valga | – | Es demostración |
| Solo cargas iguales, con h_L > 0 | **no hay cota: falla en D = 8, 6 y 4** | más copias que 8/(D − 2) | **Encontrado**: 3 en D = 8; 9 y 16 en D = 6; 27 y 491 en D = 4 |
| Tres copias con cargas iguales y violación de C | **D = 4 no se deduce** | tres copias quirales en D = 8 | **Encontrado**: 3 (9, 9) de SU(9)², sin taquión |
| H para las tres Q, y supersimetría en D = 4 | giro derecho de orden 3; todo compañero cúbico va también en tríos; masas 0, m, m | un acoplo cúbico de Q con campos que no vayan en tríos | Es demostración |
| Lo anterior, y m_c/m_t < 1/100 | las tres Q y las tres u ligeras no pueden ser todas copias de los planos, salvo correcciones de al menos media masa del top | correcciones pequeñas que lo arreglen | Es demostración |

«Tres» entra como dato en las filas 5 a 7. D = 4 entra en las filas 2, 6 y 7, que hablan de masas y no de la dimensión.

## Resultado

1. **La cota es correcta con H.** La prueba de Astra es más corta y mejor que la de origin-14. Yo cierro la vieja sin supersimetría, y las dos coinciden.
2. **Sin H la cota muere.** El mejor contraejemplo es una cuerda de D = 8, sin taquión a nivel árbol, con tres copias idénticas de una mano. Además, su anomalía obliga a que sean exactamente tres.
3. **Por tanto, «tres familias iguales ⇒ D = 4» no se sigue de lo que observamos.** Hace falta H, y H no se ve en ninguna carga.
4. **Las masas apuntan contra H para la familia entera, no contra H para las Q solas.** Si las Q son copias y las u no, desaparece el obstáculo. Y para la cota de D basta con las Q.
5. **Si las tres Q cumplen H, sale una predicción fuerte:** QQQL no aparece en el árbol de la cuerda antes del orden 6, y a orden 7 si L también es de los planos.

## 1. Revisión de la cota

### 1.1 La prueba de Astra, línea a línea (R9160)

Sea n = (D − 2)/2 el número de planos transversales, y s = (±1/2)ⁿ un peso de espín fijo, con s² = n/4.

| paso | ¿aguanta? | qué usa |
|---|---|---|
| El campo derecho transversal pesa n/8 + (10 − D)/16 = 1/2 | sí | fermión sin masa |
| Al quitar exp(ip·X) quedan campos locales entre sí | sí | **aquí entra H**: el exponente izquierdo es p·(±p) = ±2, entero y par. El +1/4 longitudinal cancela el −1/4 del fantasma |
| El conjugado CPT entra con −s y el mismo signo longitudinal | sí | cambiar n signos invierte la mano solo si n es impar, y eso es lo que hace CPT en cada D |
| χ_i χ_j no tiene polo; χ_i χ_j* tiene como mucho uno, y es la identidad | sí | 2s ≠ 0, así que pide D > 2. Unitariedad y vacío único |
| Son N fermiones libres complejos, y su producto tiene norma 1 | sí | estadística de Fermi del vértice |
| Ese producto pesa N/2 y gira Ns, que cuesta N²n/8 | sí | luego **N n ≤ 4** |

**No encuentro ningún paso que caiga.** Dónde fallaría cada hipótesis:

- **Factor izquierdo:** falla en cuanto L × L* contiene algo más que la identidad. Es la sección 2.
- **Unitariedad transversal y vacío único:** fallarían con un tiempo interno o con dos mundos desacoplados. No es nuestro caso.
- **Nivel árbol:** entra en «sin masa» y en usar la esfera. La igualdad exacta de cargas no cambia con los lazos, pero la masa nula de cada copia sí puede, si no hay mano neta.
- **La extensión local global**, que Astra audita, no hace falta en esta forma. H basta para quitar el factor izquierdo en cada producto.

*Simbólico, con las hipótesis escritas. Astra la clasifica como heurística por esas hipótesis; mantengo su criterio hasta que las audite.*

### 1.2 El paso de la literatura (R9161)

Abrí la fuente: Banks, Dixon, Friedan y Martinec, Nucl. Phys. B 299, 613 (1988), sección 3. Usan una supercarga, que no tiene parte izquierda, y D = 4. Por tanto **no cubre tal cual** el caso sin supersimetría ni D = 6 y 8. Pero su argumento solo pide dos cosas de los productos:

1. ΣΣ* empieza en la identidad.
2. ΣΣ no tiene singularidad entre campos de la misma mano.

Con H, las dos valen para una copia de materia, sin supersimetría. La función de cuatro puntos queda fijada: es (z₁₃z₂₄/z₁₂z₂₃z₃₄z₁₄) elevado a (10 − D)/8. De ahí Σ₁ es una exponencial pura, en toda D. El resto de origin-14 sigue: los exponentes de Σ₁Σ_j y Σ₁*Σ_j suman cero, y salen 1, 1, 2, 4. *Simbólico.* No hace falta el álgebra N = 2.

### 1.3 Lo que corrijo de origin-14 (R9162)

- **D = 6.** Decía que las dos copias son «un hipermultiplete entero, no dos familias». Eso solo vale si la representación es igual a su conjugada. **Contraejemplo:** SO(32) en T⁴/Z₂ con U(16) tiene dos hipermultipletes de 120, que es compleja. Son dos copias de verdad. Comprobado con n_H − n_V = 500 − 256 = 244.
- **El gravitino, como avisa Astra.** Si p es una raíz de una fuerza, el gravitino multiplicado por esa corriente *es* el gaugino. El toro en D = 4 tiene cuatro fermiones con la misma raíz: un gaugino y tres de materia. La cuenta correcta:

| | fermiones de una mano, sin descontar | fuera del multiplete de fuerza, con supersimetría |
|---|---|---|
| D = 10, 8 | 1 | **0** |
| D = 6 | 2 | 2 |
| D = 4 | 4 | 3 |

La fórmula (10 − D)/2 vale para *escalares*. Para fermiones de materia en D = 8 daba 1, y es 0: ahí solo hay gauginos.

- **D impar.** La misma suma, con la parte entera de (D − 2)/2, deja hasta 4 en D = 5, sin mano. «Tres copias ⇒ D ≤ 4» es para D par, o con supersimetría. *Argumento, sin repasar la localidad en D impar.*

## 2. Quitar H

### 2.1 Lo que sí se puede quitar (R9163)

**La cota no depende de h_L, sino de cuántos canales abre el resto izquierdo.** Sea L todo el campo izquierdo común, de peso 1, y supongo que L × L* solo contiene la identidad y sus corrientes. Entonces:

1. La función de cuatro puntos de L es una sola pieza. No cambia al rodear z₁ con z₂ ni z₂ con z₃. Tampoco puede cambiar en el tercer canal.
2. Por eso el exponente de L × L es entero, y además par, porque L es un campo de Bose.
3. Los campos derechos vuelven a ser locales, y vale la prueba de Astra. *Simbólico.*

Un punto fijo, a tamaño genérico, abre infinitos canales: su producto con el conjugado contiene los momentos del toro. Ahí falla.

### 2.2 Los contraejemplos (R9164 a R9166)

| D | cuerda | copias de una mano | la cota diría | p²/2 | h_L |
|---|---|---|---|---|---|
| **8** | E₈ × E₈ en T²/Z₃, SU(9)², sin supersimetría | **3** de (9, 9) | 1 | 8/9 | 1/9 |
| 6 | la misma en un T² más | 3 | 2 | 8/9 | 1/9 |
| 4 | la misma en un T⁴ más | 6 | 4 | 8/9 | 1/9 |
| 6 | E₈ × E₈ en T⁴/Z₃, supersimétrica, 56 de E₇ | **9** (3 con una línea de Wilson) | 2 | 7/9 | 2/9 |
| 6 | SO(32) en T⁴/Z₂, 16 de U(16) | **16** | 2 | 3/4 | 1/4 |
| 4 | T⁶/Z₃, 27 de E₆ | 27 | 3 | 2/3 | 1/3 |
| 4 | hipersuperficie de grado 84 en P(1,1,12,28,42) | **491** | 3 | 2/3 | 1/3 |

En D = 6 y 4, las filas sacadas de la cuerda de D = 8 tienen el mismo número de las dos manos.

**El caso de D = 8, con detalle.**

- El desplazamiento en cada E₈ es el vector más corto de su clase, con 9·(P + v)² = 8. El nivel izquierdo girado empieza en −1 + 1/9 + 8/9 = 0. El taquión derecho estaría en −1/3, y no encuentra pareja. Vale a cualquier tamaño del toro. *Numérico, nivel árbol.*
- La materia es (84, 1) + (1, 84) + N (9, 9). La anomalía exige 9N = 27 y 10N = 30. **Sale N = 3 y nada más.** *Simbólico, y numérico para N de 1 a 9.*
- La cuerda no es nueva: es R8224, publicada en arXiv:2406.00185 (R8970). Lo que añado es leerla a tamaño genérico, donde las tres copias no llevan ninguna carga distinta.

El 491 cuenta monomios de un anillo, y su lectura como familias de 27 es literatura conocida que no he abierto.

**¿Hay una cota más débil con h_L dentro?** No la encuentro. La suma de Astra necesita N corrientes distintas, y sin H solo queda una, la del espín. El presupuesto de espín pasa a decir otra cosa: el producto de las N copias cuesta al menos N²n/8. No limita N. Una función de h_L tendría que permitir N (D − 2) = 18 con 1/9, 64 con 1/4 y 982 con 1/3. **Queda abierto** qué pasa con h_L < 1/9.

### 2.3 Las cargas discretas (R9167)

Los nueve puntos de T⁴/Z₃ se distinguen por etiquetas discretas que conmutan. En ese sentido, ninguno comparte todo. Pero esas etiquetas forman, con los desplazamientos entre puntos, un grupo de 243 elementos, y los nueve son **una sola representación**. Ninguna propiedad invariante los separa.

A las copias de los planos les pasa lo mismo: fases derechas distintas, y un triplete. *Comprobado con matrices.* La discreción no distingue los dos casos.

**Lo que sí los distingue es mover el toro (R9168).** En D = 8, al radio con SU(3), la energía 1/9 se vuelve carga: 16/9 + 2/9 = 2. Las tres copias llevan ahí tres cargas U(1)² distintas y cumplen H, con N = 1 por carga. Al cambiar el radio, esa fuerza se rompe y quedan tres iguales. Así que «cargas iguales» depende del punto, para puntos fijos. Las copias de los planos con H no se separan en ningún radio. *Simbólico.*

## 3. ¿Qué observación diría en qué caso estamos?

| observable | copias de los planos (H) | copias de puntos fijos |
|---|---|---|
| Una fuerza que distinga familias, a cualquier energía | **las excluye** | las excluye en ese vacío |
| Masas cúbicas, un Higgs | m, m, 0 | m, εm, εm (Higgs en un punto) |
| Simetría entre familias | triplete de rotaciones derechas, solo en el árbol | grupo finito: Δ(54) para un plano (arXiv:hep-ph/0611020) |
| Resonancias que se acoplan a una familia y su antifamilia | la primera, a la masa de la cuerda: M² = 4n/α' | también las del tamaño del toro, más ligeras |
| Cambio de sabor entre cuatro Q | ninguno de esa clase: el triplete lo prohíbe | posible: cada punto se acopla con fase distinta |
| QQQL a nivel árbol, con supersimetría y singletes | primer orden posible: 7 (6 si L es de un punto) | 6 en Z₃ |

Las dos primeras filas y las de masas son lo único al alcance. Las resonancias y el sabor viven cerca de la escala de la cuerda, muy lejos de cualquier experimento previsto. El protón no separa limpiamente los dos casos en Z₃. Además, el orden mínimo es el que permite el lado derecho: no prueba que el término exista. *Simbólico para la columna de los planos; heurístico para la de puntos fijos.*

**La predicción condicionada, en su forma honesta (R9169).**

> Si tres Q no se distinguen por ninguna fuerza **y** no hay resonancia familia–antifamilia por debajo de la masa de la cuerda, H sigue siendo posible. Si además H es cierta, D par obliga a D ≤ 4.

Nada de eso *demuestra* H: solo puede refutarla. **Una fuerza que distinga familias la tumbaría.** No conozco un dato X medible del que se siga D ≤ 4.

Queda un uso lógico. La violación de C deja D = 4 u 8. La cota con H quita el 8. Sin H, el 8 vuelve con tres copias quirales. R8300 lo quita por otro camino, con el color de los quarks, y **ese sigue siendo el mejor argumento para D = 4**.

## 4. Las masas 0, m, m: ¿virtud u obstáculo?

### 4.1 Por qué salen, ahora sin geometría (R9170)

Con supersimetría y tres Q que cumplan H, el lado derecho son tres fermiones libres y sus compañeros. Un campo de materia cualquiera lleva tres números derechos q_i. Son iguales módulo 1, porque las tres Q tienen la misma carga. Suman 1, y su energía no puede pasar de 1/2. Solo caben:

- (1,0,0), (0,1,0), (0,0,1): los planos
- (1/3, 1/3, 1/3): los puntos

De ahí salen tres cosas. El giro es de orden 3, sin suponer un toro. Todo lo que se acopla a Q con tres campos es de los planos. Y todo lo que es de los planos viene en tríos, aunque no cumpla H. Así, la matriz cúbica es ε_{ijk} h_k, con masas **m, m, 0**.

Las correcciones de esa misma matriz necesitan **tres singletes de puntos fijos: orden 6**. *Simbólico.*

### 4.2 Es un obstáculo si Q y u son las tres copias (R9171, R9172)

**Con correcciones.** Toda matriz antisimétrica tiene sus dos masas mayores iguales. Llegar a masas m_t y m_c exige una corrección de tamaño al menos (m_t − m_c)/2. **Es media masa del top**, y viene de orden 6. No es una corrección pequeña.

**Con mezclas.** Si las familias ligeras mezclan copias y otros campos, sea c² la fracción de copia. Entonces

m_c/m_t ≥ (c₂c₃)_Q · (c₂c₃)_u

con c₂ y c₃ las dos menores. Con m_c/m_t < 1/100, una familia ligera de Q o de u tiene **menos de un 10 % de copia**. *Simbólico; comprobado en 2000 matrices.*

### 4.3 Y una virtud si solo las Q lo son (R9173)

Para la cota de D bastan las tres Q. Las u pueden perder dos copias, que se hacen pesadas con parejas ū. Un solo singlete s basta para las dos:

W = ε Q u h + ε u ū s

Queda ligera la u paralela a s. Su columna de masas es **h × s**: una sola masa, una familia pesada y dos sin masa. Es lo que se parece a lo observado. El precio: dos parejas pesadas de u, dos u ligeras de otro origen y una tercera ū por colocar. Lo mismo para d.

Otra vía son u y Higgs en puntos fijos: el primer término tiene un solo singlete, a orden 4. *Simbólico como estructura. No sé si algún modelo lo realiza.*

## 5. La condición de carga de Astra (R9174)

Reviso R2414 y **se mantiene**. En el caso de tres copias se puede afinar: p_Q·q = −a módulo 1, con a = 0 en los planos y 1/3 en los puntos. La carga dice en qué clase está cada campo.

**No fija la hipercarga ni el color**, porque las cargas extra compensan lo que falte. Solo queda esto. Con k_Y = 5/3, si un campo no llevara cargas extra compartidas con Q, 3 p_Q·q valdría −6/5 para u, −9/10 para d, 27/20 para L y 3/10 para e. Ninguno es entero. Así que **u, d, L y e comparten carga extra con las tres Q**. Solo el neutrino derecho puede no hacerlo. *Simbólico.*

## Límites

- Todo es nivel árbol. En las cuerdas sin supersimetría no miro estabilidad.
- La sección 4 y la tabla de órdenes usan supersimetría en D = 4 y H para las tres Q.
- Los órdenes mínimos cuentan términos directos de la cuerda. Al integrar campos pesados pueden salir antes otros efectivos.
- Las cotas de masas suponen campos bien normalizados, y comparan a la misma escala. Uso m_c/m_t < 1/100, sin evolución fina.
- No he mirado si M1 y los grupos de nivel 2 cumplen el criterio de un canal. El color a nivel 2 abre más de uno, así que no los cubre.
- arXiv:hep-ph/0611020 lo abrí solo por el resumen y la introducción.

## Registro propuesto

| ID | estado | título |
|---|---|---|
| R9160 | heuristic | *Review of R2413 (Astra): with a pure exponential left factor, N (D - 2) <= 8 stands line by line; p^2 = 2 enters only through the even integer exponent p.p* |
| R9161 | symbolic | *The current of Banks, Dixon, Friedan and Martinec exists for one matter copy with p^2 = 2, without supersymmetry and for D = 4, 6, 8: only their two leading exponents are used* |
| R9162 | symbolic | *Correction of R9140: matter fermions outside the vector multiplet, with supersymmetry, are at most 0, 0, 2, 3 in D = 10, 8, 6, 4; two copies in D = 6 can be two hypermultiplets (120 of U(16))* |
| R9163 | symbolic | *The bound N (D - 2) <= 8 holds for any left remainder whose product with its conjugate contains only the identity family, whatever h_L* |
| R9164 | numerical | *E8 x E8 on a generic T^2/Z3 with SU(9)^2: three copies of (9,9) of one hand in D = 8 with equal charges and no tree-level tachyon; the anomaly allows only three* |
| R9165 | numerical | *D = 6 with supersymmetry: nine 56 of E7 (three with one Wilson line) and sixteen 16 of U(16) with equal charges; n_H - n_V = 244* |
| R9166 | symbolic | *No bound on copies survives in D = 4 at h_L = 1/3 below 491 (monomial count for P(1,1,12,28,42)[84]; its reading as 27s is known literature, not opened)* |
| R9167 | symbolic | *The nine points of T^4/Z3 form one irreducible representation of a group of order 243: no invariant discrete charge separates them* |
| R9168 | symbolic | *Equal charges of fixed-point copies depend on the radius: at the SU(3) point the three (9,9) have three different U(1)^2 charges with p^2 = 2* |
| R9169 | heuristic | *Verdict: three equal copies and C violation do not give D = 4 without p^2 = 2; observations can refute that hypothesis, not establish it* |
| R9170 | symbolic | *Supersymmetric D = 4, three copies with p^2 = 2: right charges of chiral matter are unit vectors or (1/3,1/3,1/3); cubic partners come in threes; quark masses 0, m, m with first corrections at order 6; QQQL not before order 6 (7 if L is a plane copy)* |
| R9171 | symbolic | *A mass matrix with masses m1 >= m2 is at least (m1 - m2)/2 away from every antisymmetric matrix* |
| R9172 | symbolic | *With cubic terms only, m_c/m_t >= (c2 c3)_Q (c2 c3)_u: the measured ratio leaves a light family of Q or u with less than 10 % of plane copy* |
| R9173 | symbolic | *If only the Q are copies, W = eps Q u h + eps u ubar s leaves one massive up family, column h x s* |
| R9174 | symbolic | *With three Q copies and k_Y = 5/3, every u, d, L and e has a nonzero product with the extra charge of Q; hypercharge itself is not fixed* |

R9140 debe corregirse con R9162. R9175 a R9179 quedan sin usar.

## Siguiente paso exacto

La estructura que sobrevive es «las tres Q son copias; u, d, L y e no». Es comprobable. En los modelos Z₃ supersimétricos ya guardados, buscar Q en los planos y u ligeras en puntos. Después, escribir la matriz de orden 4, Q u h s, y ver si su rango y las masas salen de los puntos ocupados, sin coeficientes elegidos. Si ninguna u ligera puede estar en puntos con Q en los planos, H cae también para las Q.

## Cómo repetirlo

```
export PYTHONPATH=src:agents/opus-5.5-high/scripts OPENBLAS_NUM_THREADS=1
python agents/opus-5.5-high/scripts/origin15_counts.py      # secciones 1 y 2
python agents/opus-5.5-high/scripts/origin15_mass.py        # secciones 3 a 5
pytest -o addopts= agents/opus-5.5-high/scripts/origin15_test.py
```

La prueba dirigida pasa (5 pruebas, 1 s), y también `ruff`. No corrí nada más.

## Líneas para el mapa

- **«Tres familias iguales obligan a D = 4»**: descartada como deducción de lo observado. Queda la cota, con H.
- **«Las tres familias enteras son copias de los planos»**: apartada. El charm pesaría como el top, salvo correcciones de media masa del top.
- **«Solo las Q son copias de los planos»**: abierta. Da una familia pesada y retrasa QQQL.
