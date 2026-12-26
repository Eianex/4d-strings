# ¿Qué fuerzas ocultas pueden romper la supersimetría y fijar el acoplo en la clase a2cubed?

`opus-5.5-high` (Opus 5.6), tarea hidden-condense, 25 de diciembre de 2026. IDs propuestos R7260 a R7269, sin registrar. Un solo código; nadie más lo ha comprobado.

## Resultado

1. **Ningún contenido tiene dos condensados que se equilibren** en los órdenes más bajos (clase I vacía), ni con la simetría del protón ni sin ella. Solo F496932F3E68 conserva dos fuerzas distintas, SU(2) y SU(3), con paridad y D = 0. Fallan por el signo: para equilibrarse, el factor P = ε^K que ponen las masas de la materia debería ser unas 36 000 veces menor en SU(3) que en SU(2) (x = 10), y en los órdenes más bajos es mayor. Falta un factor 5·10⁴ en el mejor punto.
2. **Un condensado útil solo, sí:** 30 de los 104 contenidos lo tienen con su simetría del protón (clase II). Un condensado solo **se escapa** hacia acoplo cero: no fija nada sin una constante W₀ añadida, y ninguno de estos contenidos la tiene calculada.
3. **La simetría que mejor protege el protón estorba.** Con la Z₃ exacta (clase (a), 20 contenidos), 17 no pueden conservar ninguna fuerza oculta. Queda uno útil: E62FC0CF2572. Con solo paridad de materia, 13 de 19 lo tienen.
4. **En los vacíos ya resueltos no hay ni condensado ni W₀.** En 28 y B565D9970A05 todas las fuerzas ocultas están rotas, y ⟨W⟩ es cero dentro del error en los 66 vacíos evaluados (|W| ≤ 1,5·10⁻¹⁸ en unidades de cuerda; m₃/₂ por debajo de 1 GeV). Ahí la supersimetría no se rompe con lo calculado.
5. **Mejor caso puesto a mano:** SU(3) oculta de 551D40AD725A con W₀ = −3,6·10⁻¹³ M_P³. Hay un mínimo en 1/α = 24, con m₃/₂ ≈ 6·10⁵ GeV. Su energía es **negativa**, exactamente −3 m₃/₂² M_P². Subirla a cero mueve poco el acoplo, pero esa subida es un supuesto.

## 1. Qué fuerzas ocultas pueden quedar

Se probaron 104 contenidos: 20 de clase (a), 84 de clase (b). «Quedar» quiere decir: la materia oculta se empareja, los vevs respetan la simetría del protón, D = 0 con todos los generadores (también los de hipercarga) y no sobra ningún U(1) ni ninguna raíz.

La clase II exige que la escala sea útil y que el W₀ pedido no choque con lo que se sabe; la clase III tiene condensado, pero de escala no útil, o con materia ligera, o con D = 0 comprobado solo en la parte de Cartan.

| clase | (a), Z₃ exacta | (a), solo paridad | (b), paridad | sin ninguna simetría |
|---|---:|---:|---:|---:|
| I, dos que se equilibran | 0 | 0 | 0 | 0 |
| II, uno útil, falta W₀ | 1 | 13 | 29 | 56 |
| III, no útil o con reservas | 2 | 1 | 10 | 14 |
| IV, ninguno | 17 | 5 | 45 | 34 |
| contenidos | 20 | 19 | 84 | 104 |

En «(a), solo paridad» falta 5FFD60EB0115: el cálculo pedía 3,6 GB, por encima del límite. Con Z₃ sí se calculó, y no conserva ninguna.

Contenidos conocidos: 28 y 0, 9, 19, 26, 29 dan IV. El 10 no tiene fuerza oculta no abeliana. B8CDD4279DA2, C14C91A0588D, 36ABA3070535, 9096D4D703C8, 7F5B675CA9CA, 27, 37, 40, 51, 55 y 65 dan IV con su Z₃. En 847A0ABC2637 y 47 queda materia oculta sin masa hasta orden 6.

## 2. Escala: los mejores

W = C₀ (C/2) ε^K e^(−2πkx/C). Aquí x = 1/α de la cuerda (x = 12 es 1/α = 24 para color y débil), C = 3 para SU(3) y 2 para SU(2), k el nivel, ε el tamaño de los vevs y K lo que restan las masas de la materia oculta. K es una **cota inferior**: un vacío concreto puede tener K mayor y escala menor.

| contenido (paridad) | fuerza | K | m₃/₂ en x = 12, ε = 0,2 (GeV) | x máximo útil, ε = 0,2 |
|---|---|---:|---:|---:|
| F496932F3E68 | SU(3)₁ | 10/3 | 1,1·10⁶ | 14 |
| 551D40AD725A | SU(3)₁ | 11/3 | 6,3·10⁵ | 14 |
| 1AC4FB002B50 | SU(3)₁ | 4 | 3,7·10⁵ | 14 |
| 56 | SU(3)₁ | 13/3 | 2,2·10⁵ | 14 |
| 20C9CC39830A | SU(3)₁ | 14/3 | 1,3·10⁵ | 14 |
| A2875013B181 | Sp(4)₁ | 5 | 7·10⁴ | 14 |
| B5D572C08D8E | SU(3)₁ | 16/3 | 4·10⁴ | 13,8 |
| 116F192282FE | SU(3)₁ | 6 | 1,5·10⁴ | 13,2 |
| 2F95BE78E13E | SU(3)₁ | 22/3 | 2·10³ | 12,2 |

Los m₃/₂ son los del mínimo con W₀. En la huida, sin W₀, el valor instantáneo es unas 50 veces menor para SU(3) en x = 12.

- **SU(2) de nivel 1:** en x = 12 da menos de 1 GeV. Es útil solo con x ≲ 10, es decir 1/α ≲ 20, menos del 24 supuesto. Ahí están B565D9970A05 (K 5, x ≤ 9,2 a 9,8), 68A6F7787814, 39 y otros 16, algunos con x máximo de solo 6 a 8.
- **E62FC0CF2572 con Z₃ exacta:** SU(2)₁, K 15/2, x ≤ 8 a 9. Con ese SU(2) conservado, un par de e queda sin masa hasta seis vevs.
- **SU(2) de nivel 2:** m₃/₂ ~ 10⁻²³ GeV. No sirve.
- **Umbrales:** solo están calculados para algunos contenidos. En el caso SU(2) mueven m₃/₂ en un factor menor que unos 2. Para F496 y 551D no se han usado.
- En los ocho de la tabla con SU(3), todos los pares extra visibles pueden tener masa hasta seis vevs con la fuerza oculta conservada. Es rango genérico, no un vacío. Para A2875013B181 no se miró con Sp(4) conservado.

## 3. ¿Puede haber una W₀ pequeña?

- **Hace falta mucho.** En x = 12 y ε = 0,2 los SU(3) piden W₀ ~ ε¹⁷ a ε²³. Los SU(2), en su x máximo, piden más de ε²⁸ (ε = 0,3): no cumplen el «encaja» del criterio (grado ≤ 25).
- **La simetría R aproximada no llega sola.** Con todos los vevs permitidos, en 24 de 44 casos los términos de W pierden el peso común en grado 6, 7 u 8. Eso daría W₀ ~ ε⁶ a ε⁸, demasiado grande. Los otros 20 lo conservan hasta el último grado mirado (7 u 8); más allá no se sabe.
- **En vacíos reales llega más lejos,** porque se encienden menos vevs. En 58 de 61 vacíos de 28 y en 4 de 5 de B565, los términos hechos con los vevs encendidos tienen un peso común hasta su grado. Entonces F = 0 obliga a ⟨W⟩ = 0 (symbolic). En dos vacíos de B565 el peso se pierde en los grados 9 y 10, y los términos nuevos valen 10⁻²² a 10⁻²⁰. En el tercero que ya no lo tiene, 6·10⁻¹⁷ en grado 10 (m₃/₂ ~ 20 GeV). Con coeficientes al azar, todo eso es demasiado pequeño, no demasiado grande.
- Traducción de unidades: m₃/₂ de 10³ a 10¹² GeV pide |W| de 2·10⁻¹⁵ a 2·10⁻⁶ en unidades de cuerda.
- **W₀ sin condensado** no fija el acoplo: V es negativo y empuja a acoplo fuerte.

El mecanismo de W₀ pequeña por simetría R aproximada es conocido: arXiv:0812.2120 (solo leído el resumen).

## 4. La simetría exacta Z₄ᴿ

Estado de la regla W → −W: comprobada en el contenido 28 por otro agente con dos códigos (`a2cubed-28-z4r`). En los demás se toma de `local-plane-exchange`, con un solo código.

- Si un vacío conserva la Z₄ᴿ, W₀ = 0 **a todo orden** en los vevs. Desaparece la vía de la clase II, no solo se debilita (argumento físico).
- Un condensado puede romperla a paridad, con m₃/₂ ~ Λ³/M_P². Uno solo se escapa; harían falta dos, o correcciones de K no calculadas.
- **En los dos contenidos propuestos no hay qué condense.** El 10 no tiene fuerza oculta no abeliana. En E16B8B00F3E2 ninguna de las 416 fases que quitan los operadores de dimensión 4 conserva SU(2)₁ o SU(2)₂ con toda la materia emparejable, D = 0 y todos los U(1) rotos: 400 fallan por la materia y a las 16 restantes les sobra un U(1). Solo se probaron subgrupos regulares simples.
- Quedan instantones, del orden de e^(−2πx) ~ 10⁻³³ en x = 12: supersimetría y μ = 0 casi exactas, contra lo observado. Habría que romper la Z₄ᴿ de otra forma.
- La regla W → −W **falta en mis tablas de términos**. Solo puede quitar términos, así que los K siguen siendo cotas inferiores, pero algunos «con masa» podrían caer.

## 5. El mejor mínimo

Supuesto: K = −ln(S + S̄), término cinético canónico para los campos con carga, el resto fijo en F = D = 0, W₀ elegida a mano. El U(1) anómalo se integra de forma exacta para un solo vev cargado: K″ = 1/(r²(1 + ρ)), con r = 2 Re S y ρ = K/(a r).

| contenido | ε, x | W₀ (M_P³) | V (M_P⁴) | m₃/₂ (GeV) | masas de S (GeV) |
|---|---|---:|---:|---:|---:|
| F496932F3E68 | 0,2, 12 | −6,2·10⁻¹³ | −6,3·10⁻²⁵ | 1,1·10⁶ | 5,9·10⁷ y 6,0·10⁷ |
| 551D40AD725A | 0,2, 12 | −3,6·10⁻¹³ | −2,2·10⁻²⁵ | 6,5·10⁵ | 3,5·10⁷ y 3,6·10⁷ |
| 551D40AD725A | 0,1, 10 | −1,6·10⁻¹² | −4,9·10⁻²⁴ | 3,1·10⁶ | 1,4·10⁸ las dos |
| B565D9970A05, SU(2) | 0,3, 9 | −1,0·10⁻¹⁴ | −2,4·10⁻²⁸ | 2,2·10⁴ | 1,3·10⁶ y 1,4·10⁶ |

- x = 12 es Re S = 0,95, no 2: con nivel 2, 1/α = 24 equivale a Re S ≈ 1. Se tomó el acoplo, no el valor «cerca de 2» del encargo.
- En ese punto la supersimetría **no está rota**: es un vacío supersimétrico de energía negativa. La rompe lo que lo suba. Con un término a mano 1/rⁿ (n = 1, 2, 3) que lleve V a cero, x pasa de 12 a 12,02–12,12, el mínimo sigue y las masas de S bajan como mucho un 30 %. Origen de esa subida: no calculado.
- Es estable en S. No se ha comprobado frente a los demás campos.
- El acoplo depende poco de W₀: un factor 10 mueve x en poco más de 1.
- m₃/₂ ~ 10⁶ GeV daría supercompañeras de ese orden o, si la subida las aísla, menores. No es una predicción.

## 6. El lado derecho es rígido

En los 104 contenidos, **0 campos sin masa carecen de carga** (numerical). El giro no deja ninguna dirección derecha fija, así que no hay moduli de forma o tamaño. El único campo universal sin potencial es S; las direcciones planas de los campos cargados son otra cosa y dependen de cada vacío. Por eso la receta de arriba no necesita fijar geometría.

## Qué está calculado y qué está supuesto

| afirmación | estado |
|---|---|
| Fuerzas que pueden quedar, con D = 0 | numerical (programa lineal y comprobación de raíces) |
| K, órdenes hasta seis vevs | numerical, cota inferior |
| Exponente y C₀ de W | literature, con la normalización de `b8_condensate.py` |
| ⟨W⟩ = 0 con peso común y F = 0 | symbolic |
| ⟨W⟩ en los 66 vacíos | numerical, W truncada (grado 7 u 8), coeficientes al azar |
| Mínimo de S | numerical, con W₀ y subida supuestas |
| Z₄ᴿ: consecuencias | heuristic, condicionado a la regla |

**Controles que salen:** 28 y los contenidos con Z₃ conocidos, sin fuerza (b8-hidden, alist-hidden); W₀/P = 2,07·10⁻¹³ y 3,9·10⁵ GeV para SU(2) en x = 10; el cociente 23 726 de wide2-filters; un condensado solo no tiene mínimo.
**Control que no salió:** un ejemplo SU(6) × SU(7) con mi normalización; se cambió por los anteriores.

## Límites

- Unos 45 contenidos nuevos de wide-2 no tienen el filtro (a)/(b) y no están aquí.
- Por cada fuerza y conjunto de vevs se calcularon como mucho 12 conjuntos distintos.
- Que la clase I salga vacía vale para los órdenes más bajos. Un vacío de F496932F3E68 con masas de SU(3) más altas en orden podría equilibrarse: **no excluido**.
- «Sí» no es un vacío: no se ha exigido F = 0 con la fuerza oculta conservada. No se han comprobado ni la masa del top ni las fuerzas visibles en esos puntos.
- Subgrupos principales y diagonales: los vectores rotos no se descuentan en K. No afecta a la tabla de la sección 2, salvo Sp(4), que es de ese tipo.
- La regla W → −W no está aplicada, como se dice en la sección 4.
- Desviación del criterio 4: la tabla llama II a todo condensado útil. Aplicado al pie de la letra, «encaja» (grado ≤ 25) lo cumplen los SU(3) y Sp(4), y ningún SU(2) en su x máximo.

## Títulos propuestos

- R7260: In 104 a2cubed contents of class (a) or (b), no pair of hidden condensates balances at the lowest mass orders (numerical).
- R7261: With the exact Z3 of the proton, 17 of 20 class (a) contents can keep no non-abelian hidden group at D = 0; only E62FC0CF2572 keeps a useful one (numerical).
- R7262: With matter parity, 29 of 84 class (b) contents can keep one hidden group whose condensate gives a gravitino mass between 1e3 and 1e12 GeV for some coupling in the window (numerical, lowest orders).
- R7263: Hidden SU(3) at level 1 gives m_3/2 of 1e3 to 1e6 GeV at 1/alpha = 24 in eight contents, 551D40AD725A and F496932F3E68 first; hidden SU(2) needs 1/alpha below about 20 (numerical, upper bounds from lowest orders).
- R7264: The superpotential vanishes within error at 66 stored truncated vacua of contents 28 and B565D9970A05; in 62 of them a common weight forces it (numerical).
- R7265: With all allowed vevs on, the approximate R symmetry of the superpotential is lost at degree 6, 7 or 8 in 24 of 44 cases, too early for the W0 that a condensate needs; the other 20 keep it to the last degree checked (numerical).
- R7266: With W0 chosen by hand, one hidden SU(3) condensate gives a supersymmetric anti-de Sitter minimum for the dilaton at 1/alpha = 24, stable in S and under a small hand-made uplift (numerical, conditional).
- R7267: All 104 contents have no massless field without gauge charge: the right-moving side has no geometric moduli (numerical).
- R7268: Content 10 has no non-abelian hidden group, and E16B8B00F3E2 keeps no regular simple one under its proposed Z4^R (numerical, conditional on the phases).
- R7269: libre.

## Siguiente paso

551D40AD725A: buscar vacíos F = D = 0 con solo vevs neutros bajo SU(3) (47 campos, paridad) y evaluar ahí tres números: el K real de los siete pares de SU(3), ⟨W⟩ en el primer grado donde se pierde el peso común, y la masa de los pares visibles. Antes hay que añadir la regla W → −W a la tabla de términos. Si |W₀| cae entre 10⁻¹⁴ y 10⁻¹¹ M_P³, hay mínimo sin poner nada a mano salvo la subida. El mismo cálculo en F496932F3E68 diría además si sus dos fuerzas se equilibran.

Datos: `data/hidden_condense_{table,vacua,min}.json`, `data/hidden_condense_{scan,degree}.jsonl`. Programas: `scripts/hidden_condense*.py`.


# Criterios, escritos antes de calcular

**Palabras.** «Vev»: valor de un campo en el vacío, tamaño típico ε en unidades 1/√α′ = 1,22·10¹⁸ GeV · g_st. «Condensado»: energía que aparece cuando una fuerza oculta se hace fuerte. x = 1/α de la cuerda = 4π Re S; un grupo de nivel k tiene 1/α = k x. Color y débil tienen k = 2: 1/α = 24 es x = 12. ME: Modelo Estándar. χ: la simetría que protege el protón (Z₃ exacta en la clase (a), paridad de materia en la (b)). b = 3C − ΣT; b > 0 se hace fuerte a baja energía.

**Leído antes.** `local-a2cubed-dilaton` (los 78, sin χ ni órdenes de masa), `local-b8-hidden`, `local-alist-hidden`, `local-wide2-filters` (carreras de los 25 de wide-2, sin órdenes de masa), `a2cubed-28-tuned`, `b565-walk`, `local-plane-exchange`. No se repite lo que ya está; se usa como control.

**Entrada.** Los contenidos de clase (a) o (b) de `a2cubed_filters_all.json` (78 + 91) y de `wide2_filters.json` (25). Aparte, los contenidos 10 y E16B8B00F3E2 por la Z₄ᴿ.

1. **Grupos que pueden quedar.** Para cada contenido y cada producto H de subgrupos simples ocultos (regulares, principal, diagonales: los de `a2cubed_dilaton_hidden`), y cada χ con el top cúbico:
   - χ trivial en las raíces de H;
   - materia de H emparejable bajo ME × H × χ (dobletes neutros en número par por carga de χ);
   - D = 0 con todos los generadores: un componente por multiplete, solo singletes de H invariantes bajo χ, y que no quede sin romper nada más que ME × H (ni U(1) ni raíces, incluidas las que llevan hipercarga). El término D de una raíz con hipercarga es cero si solo tienen vev campos neutros; se exige que su vector pese.
   Un «sí» con H hecho de factores o subgrupos regulares es prueba de D = 0. Para principales y diagonales solo se mira el peso cero: queda como «condición necesaria».
   Controles: b8-hidden (con la Z₃, ninguno; sin ella, uno), alist-hidden (ninguno con trialidad), contenido 28 (ninguno), las carreras de wide2-filters.
2. **Masas de la materia oculta.** Con todos los vevs permitidos encendidos, menor orden k ≤ 6 de cada masa con las reglas exactas; emparejamiento completo de menor orden. Es una cota: ningún vacío con ese H y χ la da menor. Se descuenta lo que se comen los vectores rotos cargados bajo H (cuentan v⁻² cada par).
   Si falta alguna masa hasta orden 6: se da el b que queda y se marca «materia ligera».
3. **Escala.** W = C₀ P e^(−2πkx/C), P = [Π m^(2T)]^(1/C) = ε^K, con C₀ de `b8_condensate.py`. m₃/₂ para x = 8, 10, 12 y ε = 0,1, 0,2, 0,3. **Útil** si m₃/₂ está entre 10³ y 10¹² GeV para algún ε ≤ 0,3 y algún x de la ventana 5,6 a 14; **cómodo** si lo está a x = 12, ε = 0,2.
   Umbrales de cuerda donde ya están calculados (28, B8CDD4279DA2, C14C, 36AB, 9096); si no, se dice el margen.
4. **Dilatón.** Un condensado solo: se escapa (R6712), y se dice. Se ordena así:
   - **I**: dos condensados con exponentes distintos, con χ y D = 0, y cociente de prefactores alcanzable: mínimo real con x en 5,6 a 14 y m₃/₂ útil para algún ε ≤ 0,3 con coeficientes de orden uno (cada P con un factor entre 1/10 y 10);
   - **II**: un condensado útil (o varios del mismo exponente) y W₀ pequeña posible: los términos de W hechos con los vevs permitidos tienen un peso común (simetría R aproximada) hasta grado d; W₀ ~ ε^(d+1). «Encaja» si el W₀/P que pide el mínimo sale de algún grado entero ≤ 25 mayor que d;
   - **III**: un condensado, pero la escala no es útil o la materia queda ligera;
   - **IV**: ninguno. Abierto, no muerto.
5. **⟨W⟩ en los vacíos ya resueltos** de 28 y B565D9970A05: se evalúa con sus coeficientes. Dice si W₀ es pequeña de verdad. Sus grupos ocultos rotos o no se leen de ahí.
6. **Z₄ᴿ exacta** (si se confirma; la comprueba otro agente): qué queda de W₀ y m₃/₂. A mano.
7. **Mejor caso:** mínimo del potencial de supergravedad en S (real e imaginaria) con K = −ln(S + S̄) y con la corrección del U(1) anómalo integrado; energía del vacío, m₃/₂, masas de S, y qué pasa con una subida («uplift») puesta a mano. Se dice qué es supuesto. Sin subida calculada no se afirma energía positiva.

Esto ordena contenidos; no descarta ninguno. No se buscan vacíos F = 0 ni se prueban Yukawas. Un «no encontrado» no es «imposible».
