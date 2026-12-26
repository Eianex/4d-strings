# Revisión adversaria del contenido 28: top, paridad, protón y fuerzas

Tarea `a2cubed-28-challenge`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Se revisa `a2cubed-28` @ 786e4070 y c548d863.

## Veredicto: se sostiene con correcciones, y la tensión no está resuelta

1. **Bien:** las reglas, los 217 cúbicos, y_t = 2^(1/6) g y la paridad de materia. Rehechos con código propio. *Numerical.*
2. **Mal: «basta con supercompañeras a 10¹⁰ GeV».** Falta un proceso. Siete de los nueve pares de triplete de color son pares bajo la paridad y se acoplan a QQ y a QL. Al intercambiarlos
   sale QQQL con coeficiente entre 1 y 10 en unidades de 1/M_s, no de 0,001 a 0,04. Con coeficientes 1, las supercompañeras deben pesar **de 2·10¹¹ a 2·10¹² GeV**. *Heuristic.*
3. **Ninguna simetría exacta lo arregla.** Con la paridad y Yukawas de rango 3, ningún carácter prohíbe QQQL. *Numerical, búsqueda completa en los órdenes 2, 3 y 4; de ahí 6, 8 y 9.*
4. **Fuerzas a un lazo:** hay encaje exacto con supercompañeras pesadas si el sextete y el triplete débil son ligeros. Pero si las masas respetan la tabla de órdenes con vevs ≤ 0,3, a
   m_S = 10¹¹ GeV hacen falta un sextete y un triplete débil de pocos TeV. Es posible, no plausible.
5. **Familias:** con un solo tamaño de vev, el quark up sale 200 veces pesado de más. La jerarquía ordena bien, los tamaños no. *Heuristic.*

**La condición más peligrosa** es el intercambio de los siete tripletes pares. Un vacío tiene que apagar a la vez sus acoplos a QQ o a QL; si no, el protón y las fuerzas piden cosas opuestas.

## 1. Reglas, top y paridad

**Reglas.** G, S y H salen de la conservación de los momentos y de la carga U(1) de la hoja de mundo: con todos los campos quirales, los cambios de imagen suben el momento H siempre con el mismo signo,
así que Σm = N − 3 es automático. La cuarta (raíces del plano derecho) y la N también están en mi código. Compartimos las cargas, y tomo del motor el momento derecho y la parte impar: eso no es una prueba ajena.

| tabla de órdenes hasta 4, 99 neutros | entradas miradas | diferencias |
|---|---:|---|
| E e, sextete, triplete débil, H L, Q u H | 261 | 0 |
| D d, Q d L, L L e, u d d | 475 | 34; las que miré vienen de componentes del sextete listadas como tripletes, o de dos campos iguales que se anulan |

**De dónde sale 2^(1/6).** Tres pasos:

* W = g_st C φ₁φ₂φ₃ con campos canónicos. Lo fija N = 4, donde W = √2 g f^{abc} Φ₁ᵃΦ₂ᵇΦ₃ᶜ da coeficiente g entre componentes. Es la misma normalización que da g al vértice de un vector.
* Dos campos torcidos por la involución (u y H_u) y uno sin torcer por ella (Q): C = √2 · 2^(−o²), con o la parte del momento que la involución invierte. Para Q, o² = 2/3 + 1/6 = 5/6. Luego C = 2^(−1/3).
* El nivel es 2, así que g_st = √2 g, y y_t = 2^(1/2 − 1/3) g = **2^(1/6) g = 1,12 g**.

La misma fórmula da 1/√2 para un vector de nivel 2 (o² = 1), como debe. En A6 el C es 1/√2 y por eso allí y_t = g. No hay factor de Kähler pendiente: los operadores tienen norma uno y no hay módulos de toro.
Estado: *symbolic* dada la lista de momentos. No incluye correcciones a un lazo ni la mezcla del H_u ligero con otros dobletes, que solo puede bajarlo.

**La paridad.** *Numerical.*

* 378 simetrías de orden 2 con D = 0, solo hipercarga y masas permitidas: el mismo número que el autor. Tres dan rango 3 y protegen el protón a dimensión cuatro; una sola prohíbe todo a la vez.
* Los 67 campos pares pueden estar todos encendidos con D = 0 y Fayet–Iliopoulos. También con una sola componente de cada doblete oculto (53 campos): ahí las D no diagonales son cero.
* Rompen las 11 cargas y dejan exactamente Z₂. **No queda vector neutro ligero, ni U(1), ni otra simetría**, tampoco en los dos conjuntos guardados por el autor. Un U(1) aproximado sigue siendo posible.
* W solo lleva carga bajo el factor Z₃ del grupo de simetrías. Por eso no puede haber una simetría R de orden 4 como la que protege el protón en otros modelos. *Symbolic dado el grupo.*
* Rango 3 hasta orden 5 con los 67 campos. **No en los conjuntos pequeños:** en `heavy27` la matriz up tiene rango 1 hasta orden 5 y la down también; en `weak25` el sextete no tiene masa hasta orden 5
  y las matrices de leptones y down están incompletas.

## 2. QQQL y uude

**Término directo.** Orden mínimo por familias, con los 67 campos (Q₅₅ es el doblete del top):

| QQQ | 36 36 55 | 36 36 82 | 36 55 55 | 36 55 82 | los demás |
|---|---:|---:|---:|---:|---|
| orden | 2 | 3 | 3 | 4 | más de 4 |

uude sale a orden 2 en las tres parejas de u distintas. Tres familias iguales dan cero por color.

**Intercambio de tripletes.** Es lo que faltaba.

* Bajo la paridad, 7 pares d son pares, como el triplete de un Higgs, y solo 2 son impares, como las familias. Los pares tienen acoplos QQD̄ (uno cúbico: Q₅₅Q₈₂D̄₂₄ en la numeración del autor) y QLd.
* Al integrarlos queda QQQL con coeficiente A·B/M. A, B y M llevan todos vevs, y se compensan: por eso apenas depende del tamaño del vev.

| coeficiente de QQQL en 1/M_s, 67 campos | v = 0,1 | v = 0,2 | v = 0,3 |
|---|---:|---:|---:|
| directo, sin top | 0,001 | 0,01 | 0,03 |
| por tripletes, dos de la primera familia y uno de la segunda | 1 | 1 | 1 |
| por tripletes, el mayor sin top | 10 | 6 | 4 |

Medianas de 200 sorteos de coeficientes; el intervalo del 68 % es un factor 3 arriba y abajo. En `heavy27` el valor es 0,3 a 3 para el mayor, pero u y c no tienen masa allí y «primera familia» no está definida.

**Qué hace falta** (función `bounds`, M_s = 5·10¹⁷ GeV):

| m_S (GeV) | 10³ | 10⁵ | 10⁷ | 10⁸ | 10⁹ | 10¹⁰ | 10¹¹ | 10¹² |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| coeficiente máximo de QQQL | 6·10⁻⁹ | 6·10⁻⁷ | 6·10⁻⁵ | 6·10⁻⁴ | 6·10⁻³ | 0,06 | 0,6 | 6 |
| orden necesario, v = 0,1 / 0,2 / 0,3 | 9/12/16 | 7/9/12 | 5/7/9 | 4/5/7 | 3/4/5 | 2/2/3 | 1/1/1 | 0 |

El orden que cuenta es el efectivo: orden de QQD̄ más orden de QLd menos orden de la masa. Hoy vale en torno a 0.

**Simetrías añadidas a la paridad.** Se piden D = 0, solo hipercarga y masas para todos los pares salvo un Higgs.

| orden | caracteres | vacíos planos con masas | con Yukawas de rango 3 | sin QQQL |
|---|---|---:|---:|---|
| 2 | todos | 41 | 17 | 0; quedan al menos 7 de 21 combinaciones |
| 3 | todos | 80 | 0 | 0 |
| 4 | todos | 0 | – | – |
| 6, 8, 9 | se siguen de 3 y 4 | – | 0 | – |

* **Razón para los órdenes 2 y 4.** Las anomalías de color y débil son iguales, porque los niveles lo son. Con masas para los pares extra, Σ(3q + l) = −4(h_u + h_d) sobre las tres familias. Módulo 2 y 4 eso es cero, así que
  una simetría igual para las tres familias permite QQQL. *Symbolic, solo para el caso universal; el resto es la búsqueda.*
* **Sin la paridad**: a orden 3 hay 52 casos de rango 3, y a orden 4 hay 8; todos con QQQL. El más cercano es una simetría R de orden 3 que prohíbe udd y QQQL a la vez, con matrices de rango (2, 3, 3): un quark
  up sin masa, el top fuera del orden cúbico y uude permitido. No pasa. Los órdenes 6, 8 y 9 sin la paridad no los he mirado.

## 3. La tensión

Un lazo con los umbrales publicados. A un lazo solo cuenta la suma de logaritmos de cada tipo, así que «una masa por copia» no da más libertad que «una masa por tipo». Lo que cambia es dónde se ponen los suelos.

| suelos (GeV) | m_S máxima con encaje exacto (GeV) |
|---|---:|
| color ≥ 10¹⁶, como en `local-a2cubed` | 8·10³ |
| los dos d impares libres; d pares y sextete ≥ 10¹⁶ | 6·10⁷ |
| **sextete libre**; todos los d ≥ 10¹⁶ | sin límite por debajo de M_s |

* **El suelo del sextete no hace falta.** No se acopla a leptones: solo no puede desintegrar el protón. *Physical argument.* Mi ventana con el suelo publicado llega a 8 TeV; los 4,8 TeV publicados son el extremo en el x central.
* **Mínimo de copias ligeras: dos**, el sextete y el triplete débil. A m_S = 10¹⁰ GeV, unos 4·10¹¹ y 3·10⁴ GeV; a 10¹¹, 2·10¹¹ y 4·10³ GeV. Todo lo demás, en M_s.
* **Pero la tabla de órdenes no deja todo lo demás en M_s.** Con cada copia en M_s v^k o por debajo:

  **Unidad vieja, sin rehacer (aviso del 24 de diciembre).** La tabla que sigue mide los vevs en M_s y no en 1/√α′, 2,31 veces mayor, y pone los escalares de los pares ligeros en la masa del fermión. Los topes de m_S de esta sección no valen: los de dos lazos con la unidad buena están en [local-units-rerun.md](local-units-rerun.md) (R6963).

| v | m_S | sextete | triplete débil | pares L | d pares |
|---|---:|---:|---:|---:|---:|
| 0,3 | 3·10³ | 10¹² | 10⁵ | 5·10¹⁶ | 2·10¹⁶ |
| 0,3 | 10⁹ | 3·10⁶ | 10³ | 4·10¹³ | 2·10¹⁶ |
| 0,3 | 10¹¹ | 4·10³ | 10³ | 7·10¹¹ | 3·10¹⁶ |
| 0,2 | 10⁶ | 4·10⁷ | 10³ | 10¹⁴ | 9·10¹⁵ |
| 0,2 | 10⁹ o más | no hay encaje | | | |

  Su sitio natural es 2·10¹⁶ (sextete, orden 3) y 2·10¹⁵ GeV (triplete débil, orden 5).
* **Con un solo v para todo**, sin ajustar ninguna masa, las fuerzas fallan por 4 en 1/α (mejor sorteo, 3,3). *Heuristic.*
* (Unidad vieja, sin rehacer.) El tope de m_S con v = 0,3 es 3·10¹¹ GeV. Toca el borde bajo de lo que pide el protón. Con v ≥ 0,5 habría sitio, pero ahí contar órdenes ya no significa nada.

## 4. Tamaños de las familias

Medianas con coeficientes 1 (entre 1/2 y 2), 67 campos, H_u del top impuesto a mano. Valores vistos: orden de magnitud a 10¹⁶ GeV, tan β = 10.

| | u | c | t | d | s | b | e | μ | τ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v = 0,1 | 7·10⁻⁴ | 0,016 | 1 | 8·10⁻⁴ | 0,007 | 0,017 | 5·10⁻⁵ | 2·10⁻⁴ | 0,007 |
| v = 0,3 | 0,017 | 0,14 | 1 | 0,018 | 0,06 | 0,13 | 0,004 | 0,015 | 0,05 |
| vistos | 3·10⁻⁶ | 1,4·10⁻³ | 0,5 | 6·10⁻⁵ | 1,2·10⁻³ | 0,06 | 2·10⁻⁵ | 4·10⁻³ | 0,07 |

**No cumple mi criterio** (los nueve dentro de un factor 10): a v = 0,1 fallan u (240), d (14), c (12), μ (18) y τ (10). Los pequeños valores de u y d piden vevs desiguales, que es lo normal en un punto D plano.
No es una exclusión. En el lado bueno, el top queda separado y el charm a orden 2.

Aviso sin calcular: con m_S ≥ 10¹¹ GeV el top medido pide un y_t en M_s menor que 1,12 g ≈ 0,8. Haría falta tan β cerca de 1 o que el H_u ligero sea mezcla. *Conjecture.*

## Límites

* Coeficientes por encima del orden cúbico: no calculados. Un coeficiente cero, o una cancelación entre tripletes, cambiaría el punto 2.
* No resolví F = 0 ni busqué vacíos. Los tamaños usan un vev común.
* La cota del protón es la función del repositorio, sin ángulos de mezcla ni masas de supercompañeras distintas.
* `heavy27` y `weak25` se miraron hasta orden 5.

## Registro

Propuestos:

* **R6740** (numerical): *Independent selection rules for content 28: 217 cubic terms, one cubic Q u H_u, and the order tables up to four vevs.*
* **R6741** (symbolic given the momenta): *y_t = 2^(1/6) g in content 28: canonical fields, C = sqrt2 2^(-5/6), level 2.*
* **R6742** (numerical): *The matter parity of content 28 is the only order-2 symmetry with rank-3 Yukawa matrices that forbids u d d, Q L d, L L e and L H_u; its 67 even neutral fields are D-flat and leave exactly Z2.*
* **R6743** (numerical): *No symmetry of order 2, 3, 4 (hence 6, 8, 9) kept with that parity forbids Q Q Q L with rank-3 Yukawa matrices and masses for all extra pairs.*
* **R6744** (heuristic): *Seven of the nine colour-triplet pairs are parity-even; their exchange gives Q Q Q L with coefficient of order 1 to 10 over M_s, which asks for superpartners near 1e11 to 1e12 GeV.*
* **R6745** (numerical, one loop): *Exact force fits of content 28 with superpartners above 1e9 GeV need a light sextet and weak triplet; with every mass at most M_s v^k and v = 0.3 they end at m_S = 3e11 GeV, and at v = 0.2 they stop before 1e9 GeV.*

R6746 a R6759 quedan sin usar.

## Siguiente paso

Añadir a la búsqueda de vacíos una condición sobre los tripletes: que la matriz A·M⁻¹·B entre los Q y L ligeros sea menor que la cota de la tabla de la sección 2. Es una prueba de rango y de órdenes, igual de barata que la de las masas. Si ningún
conjunto la cumple para m_S ≤ 10⁹ GeV, el contenido 28 queda en la esquina del sextete y el triplete débil a pocos TeV.

## Reproducir

`scripts/a2cubed_28_challenge_{rules,symmetries,flavour,sizes,forces}.py`; datos `a2cubed_28_momenta.json` y `a2cubed_28_challenge_{orders,sizes,forces}.json`. `symmetries.py 2,3,4` tarda 1 minuto; `symmetries.py 4 alone`, menos de 20;
`sizes.py SETS.json`, 2 (SETS = `a2cubed_28_sets.json` de `a2cubed-28` @ c548d863). Menos de 1 GB. Se usó ruff; no pytest, Lean ni GitHub Actions.

---

# Criterios, escritos antes de calcular

Se revisa `a2cubed-28` @ 786e4070. Dato común: solo `a2cubed_check_fields.json` (cargas, sectores, momento H). Todo lo demás, código propio.
«Orden n»: n vevs además de los campos nombrados. Los coeficientes de orden alto no se calculan: orden = cota inferior, rango = máximo.
g = acoplo de color y débil en M_s; g_st = √2 g.

**1a. Reglas.** Deduzco por mi cuenta G (15 cargas), S (sectores) y H (m_i ≥ 0 entero). La cuarta (momento derecho, módulo 3 por plano) quita términos; sin ella los
órdenes salen iguales o menores. *Cae* si algún Yukawa que él declara permitido viola G, S o H, o si la paridad no la respeta G.

**1b. y_t.** Normalización desde N = 4: W = √2 g f^{abc} Φ₁ᵃΦ₂ᵇΦ₃ᶜ con campos canónicos. Constante de tres puntos con campos torcidos por la involución: √2·2^(−longitud impar²).
*Se sostiene* si sale 2^(1/6) g sin ajustar nada, y la misma fórmula da el elemento de matriz de un vector de nivel 2 (1/√2). *Corrección* si difiere en un factor; *cae* si y_t < 0,3 g o es cero.

**1c. Paridad.** Rehago el carácter de orden 2 desde las cargas. *Se sostiene* si existe con: W par, 67 neutros pares, D = 0 con Fayet–Iliopoulos en esos campos (también la parte no diagonal del
SU(2) oculto: con conjunto sin dos cargas que difieran en una raíz), rango 11 de cargas rotas, tres familias impares, H par, y las tres matrices de Yukawa con rango genérico 3 con los campos
pares. Enumero todas las de orden 2: digo si es única. U(1) accidental: cualquier carga conservada por los términos permitidos hasta el orden mirado que no sea hipercarga; vector ligero: rango < 11.

**2. QQQL, uude.** Tabla de orden mínimo por sabor (i j k l) en los 67 pares, con términos QQQL y uude no nulos por simetría de color (tres Q iguales en la misma familia dan cero).
Cota: `bounds(m_S)` de `e6_siblings_proton.py`, más la supresión de sabor de Cabibbo como banda, no como salvación. *Simetría que salva*: carácter χ de orden 3, 4, 6, 8, 9 (W cargado o no), con la paridad,
cuyos neutros invariantes den D = 0 y rango 11, Yukawas de rango 3, el top cúbico, masas de los pares salvo un Higgs, y prohíba QQQL y uude entre los campos ligeros. Un «no» solo vale si se recorren todos
los caracteres de ese orden. Si no hay, digo qué se pierde.

**3. Tensión.** Un lazo, umbrales de `local-a2cubed-thresholds`, dos pasos: (i) una masa libre por copia; (ii) masa de cada copia ligada a la tabla de órdenes. A un lazo solo cuenta la suma de logaritmos por tipo, así que
(i) equivale a un programa lineal con límites [ligero, M_s] por copia. Límites de base: tripletes de color ≥ 10¹⁶ GeV, resto ≥ 1 TeV; después se relaja el de color según m_S y lo que la paridad prohíba.
*Hay salida* si existe encaje exacto con m_S ≥ 10⁹ GeV. Se da el número mínimo de copias ligeras y sus masas.

**4. Familias.** Con coeficientes 1 y vevs 0,1–0,3, valores singulares de las matrices por orden mínimo frente a los Yukawas medidos llevados a escala alta. *Plausible* si los nueve caen dentro de un factor 10 para algún vev
del intervalo. Solo heurístico.

**Veredicto.** *Se sostiene* si 1a–1c pasan y hay salida en 2 o 3. *Con correcciones* si algún número cambia sin anular el modelo. *Cae* si no hay paridad con D = 0, no hay top, o ninguna m_S cumple a la vez
protón y fuerzas aun con masas por copia y con la simetría mejor que haya.
