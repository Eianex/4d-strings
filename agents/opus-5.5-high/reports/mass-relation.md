**Decisión del 4D que esta nota cambia:** k_Y y la masa de los gauginos no se eligen por separado. Con k_Y = 5/3 (M43) los gauginos deben estar en unos pocos TeV. Con k_Y = 67/45 (M42), en torno a 10⁶ GeV, no a 3 TeV. **Se corrige el consejo de `colour-24` de bajar k_Y**: solo vale si todas las supercompañeras pesan lo mismo. Con gauginos a 3 TeV, M43 encaja y M42 no, salvo que μ se cancele o haya escalas libres.

# MASS-RELATION: una relación entre μ, las masas, el protón y las fuerzas

> **Nota (integración 57, 29 de diciembre de 2026).** Registrado como R10600 a R10607. Repetidos los cuatro programas: mismos datos. La suma de la sección 2 se ha rehecho a mano, en potencias de diez, para gauginos a 3 TeV, μ de 1 TeV y m_S = 10¹⁰ GeV: sale 1,671. **Añadido (R10640):** valores menos cargas independientes da 18 en M41 y M42, 64 en M43 y 26 en M44. Con tantas escalas libres la relación no obliga todavía a ninguna de ellas. **Precisión:** el acierto de α₃ con k_Y = 5/3 no se apunta como predicción: la unificación con supersimetría ya lo daba.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R10600 a R10619. Rama `opus-5.5-high/mass-relation`, desde `colour-24`. Una sola persona autora, sin revisar. No he resuelto vacíos ni recorrido listas.

**Palabras.** «Valor» = campo neutro encendido. «Pareja extra» = materia de más, con su compañera de carga opuesta. k_Y = peso de la hipercarga frente a las otras dos fuerzas. m_S = masa de squarks y sleptones; m_f = masa común de los gauginos. μ = masa de los higgsinos. x = 1/α en la escala de la cuerda; X = tamaño al cuadrado de un valor. QQQL y uude = los dos términos que pueden destruir el protón. «Cargas independientes» = ninguna combinación de los valores es neutra.

## 1. Resultado

**Primero, lo que limita.**

1. **Todo depende de una hipótesis que ningún conjunto guardado cumple.** En los conjuntos de `colour24_sets.json` siempre hay más valores que cargas. En `relations` tampoco la cumplía ninguno de 29 195. Los controles de la sección 2 usan subconjuntos que sí la cumplen, pero no son vacíos y pueden dejar U(1) sin romper.
2. **La hipótesis es exigente.** Con cargas independientes, cada ecuación F de un campo apagado tiene como mucho un término, y un término solo no se cancela. Así que F = 0 pide que no haya ninguno.
3. **μ no se predice.** Su incertidumbre es de más de tres potencias de diez arriba y abajo.
4. **La relación usa la μ que dan los valores, antes de cualquier cancelación.** En M42 la μ calculada es 10¹³–10¹⁴ GeV y hay que cancelarla. Leída así, la relación pide k_Y = 1,52–1,53 frente a 1,489: no excluye a M42.

**Lo que sale.**

5. **La relación de `colour-24` es correcta** y se escribe mejor como un cociente (sección 2).
6. **Con gauginos a 3 TeV, k_Y sale entre 1,60 y 1,70,** para cualquier m_S de 10⁴ a 10¹² GeV y cualquier μ permitida. El error es de unos ±0,03.
7. **Al revés, k_Y fija la masa de los gauginos** mucho mejor que μ: unos 3 TeV, factor 2, para k_Y = 5/3.
8. **La lista de relaciones entre términos es completa:** nueve tipos, más dos con las fuerzas y una con D = 0 (sección 4).
9. **QQQL × uude × μ² = cuatro Yukawas.** Aquí no entran k_Y, ni las parejas extra, ni las fuerzas. Una μ ligera obliga a que QQQL sea enorme o no exista.

| Enunciado | Tipo | Estado |
|---|---|---|
| Valores con cargas independientes; todos menores que 1 en su unidad | IMPUESTO | no se cumple en lo guardado |
| Un axión universal: anomalías iguales por nivel | DEDUCIDO de la cuerda | *numerical*, 24 cuerdas (`colour-24`) |
| Gauginos a una sola masa m_f; m_S; un par de Higgs ligero sin cancelar | IMPUESTO | – |
| 1 + k_Y = T_em / T₃ | DEDUCIDO | *symbolic*; comprobado en cuatro cuerdas |
| k_Y = 1,60–1,70 con m_f = 3 TeV | DEDUCIDO | *numerical* |
| Nueve tipos generan todas las relaciones | DEDUCIDO | *symbolic*, enteros exactos |
| Tamaños de QQQL y uude | DEDUCIDO | *numerical*; las cotas del protón, *heuristic* |
| **Contraejemplo** a «k_Y más bajo es mejor»: con m_f = 3 TeV, 67/45 pide μ > m_S | | *numerical* |

## 2. La relación, rehecha

**Paso 1.** Con cargas independientes hay una función lineal λ con λ(pᵢ) = ln|vᵢ|. Todo término permitido mide exp(−λ(carga de sus campos)).

**Paso 2.** Se suman las cargas de los campos con color. Aparecen los determinantes de las masas de los quarks, tres veces μ y las parejas extra. Lo mismo con la carga eléctrica, que es débil más hipercarga.

**Paso 3.** Las parejas extra también mueven las fuerzas, y con los mismos pesos. Se sustituyen por lo medido y desaparecen. Quedan dos números:

- T₃ = −ln(det Y_u · det Y_d) − 3 ln(1/μ) + P₃
- T_em = −(8/3) ln det Y_u − (2/3) ln det Y_d − 2 ln det Y_e − 6 ln(1/μ) + P_em

P₃ y P_em son las fuerzas de color y eléctrica llevadas de m_S a la cuerda, con la materia conocida. μ va en unidades de la cuerda.

**Paso 4.** Las anomalías iguales dan T₃ = 2πx + E y T_em = 2πx(1 + k_Y) + (1 + k_Y)E, con el mismo E. Por tanto

**1 + k_Y = T_em / T₃.**

**Una corrección al enunciado de `colour-24`:** la relación no usa D = 0. Bastan las cargas independientes y las anomalías iguales. D = 0 añade otra: **E = Σ X ln(1/v)**, sumada a todos los valores.

**La carrera de las masas.** Con μ y los Yukawas medidos en m_S, las correcciones de la materia ligera también se cancelan. Es la forma exacta de la función beta (hep-th/9707133). Por debajo de m_S uso dos lazos para las fuerzas y uno para los Yukawas.

**Controles** (`mass_relation_string.py`), con valores independientes que cumplen D = 0 sacados de conjuntos guardados:

| Cuerda | k_Y | Valores | Masas permitidas comprobadas | Error al recuperar k_Y |
|---|---|---|---|---|
| M37 | 5/3 | 11 | 5 | 5·10⁻⁷ |
| M38 | 5/3 | 7 | 4 | 3·10⁻⁷ |
| V (18,12,72,15,52,3) | 5/3 | 4 | 2 | 2·10⁻⁷ |
| M34 | 31/15 | 4 | 2 | 1·10⁻⁷ |

Prueba: se eligen al azar los campos ligeros, se da a cada pareja su masa, se corren las fuerzas a un lazo desde la cuerda y se lee k_Y desde abajo. El error viene del redondeo del k_Y guardado. Las masas son formales: comprueban la cuenta y los signos, no un espectro realista. En la hija de M31 con k_Y = 2 no obtuve ningún subconjunto.

**Comparación con `colour-24`.** Con los higgsinos a m_S obtengo μ entre 5 y 120 veces menor: 7·10⁻⁶ GeV en vez de 1·10⁻⁴ para 5/3, y 3 GeV en vez de 130 para 67/45, a 10⁹ GeV. Cambian los dos lazos, las masas de los quarks y las unidades. Además, si μ es menor que m_S, los higgsinos cuentan en las fuerzas desde μ. `colour-24` los dejaba en m_S.

## 3. k_Y, supercompañeras y μ

Región permitida: μ entre 94 GeV y m_S. El límite de charginos es el de DELPHI en las tablas del PDG 2024, > 94 GeV con diferencia de masa mayor de 3 GeV. Por encima de m_S no quedaría un Higgs ligero sin otra cancelación.

**k_Y pedido, con gauginos a 3 TeV:**

| m_S | μ = 94 GeV | μ = 10⁴ | μ = m_S |
|---|---|---|---|
| 10⁴ GeV | 1,620 | 1,601 | 1,601 |
| 10⁶ | 1,646 | 1,626 | 1,609 |
| 10⁸ | 1,666 | 1,645 | 1,613 |
| 10¹⁰ | 1,682 | 1,661 | 1,616 |
| 10¹² | 1,696 | 1,674 | 1,617 |

**Regla para leerla:** cada factor 10 en μ mueve k_Y solo entre 0,005 y 0,012. Por eso k_Y se predice bien y μ no. Error a una desviación: 0,015–0,03, y 0,025–0,045 con un factor 3 por término ligero. Incluye α₃, masas de quarks, x de 10 a 30, tan β de 1 a 10 y 0,15 por fuerza de umbral. Ese 0,15 es una estimación a partir de los 0,1 de diferencia que se calcularon en S5c.

**Masa de los gauginos que pide cada k_Y** (m_S de 10⁸ a 10¹¹ GeV):

| k_Y | Cuerdas | m_f pedida |
|---|---|---|
| 5/3 | M33, M36, M37, M38, **M43** | 0,3 a 6 TeV |
| 1,55 | – | 4·10⁴ a 3·10⁵ GeV |
| 67/45 | M41, **M42** | 5·10⁵ a 3·10⁶ GeV |
| 7/5 | M39, M40 | 2·10⁷ a 3·10⁸ GeV |
| 31/15 | M34 | ninguna |
| 3 | M30 | ninguna |

Con todo a la misma masa, k_Y baja con ella: 1,60 a 3 TeV, 1,50 a 10⁵, 1,41 a 10⁷, 1,32–1,35 a 10⁹ y 1,26–1,31 a 10¹¹ GeV.

**M42 con 3 TeV y m_S = 10⁹** pediría que un producto neutro de valores valiera unos 10⁻¹⁰, si μ no se cancela.

## 4. Todas las relaciones

Tomo los términos con campos conocidos: tres matrices de Yukawa, (L H_u)², μ, QQQL, uude y los cuatro más que violan B o L: udd, QLd, LLe y L H_u. Así he leído «los cuatro más lentos» del encargo. Son 130 términos y 16 cargas visibles, luego **114 relaciones independientes**. Las genera esta lista con coeficientes enteros:

| N.º | Relación | Dato que da |
|---|---|---|
| 1 | Y_ij Y_kl = Y_il Y_kj, en cada matriz | ninguno con solo las masas |
| 2 | up y down comparten Q | V_ub = V_us V_cb |
| 3 | neutrinos y leptones comparten L | mezclas y masas de neutrinos |
| 4 | QQQL · uude · μ² = Y_u Y_u Y_d Y_e | producto de los dos términos del protón |
| 5 | cambiar una familia en QQQL lo cambia como los Yukawas | se sigue de la 4 |
| 6 | (L H_u)ᵢ (L H_u)ⱼ = (L H_u)²ᵢⱼ | con paridad de materia, no aparece |
| 7 | QLd · μ = Y_d · L H_u | ídem |
| 8 | LLe · μ = Y_e · L H_u | ídem |
| 9 | udd · QQQL · μ² = Y_u Y_d Y_d · L H_u | ídem |
| F1 | (tres QQQL) = det Y_u det Y_d / μ⁴ × (débil frente a color) | tamaño de QQQL |
| F2 | 1 + k_Y = T_em / T₃ | k_Y, o la masa de los gauginos |
| F3 | E = Σ X ln(1/v), con D = 0 | x |

Las nueve primeras no usan anomalías ni fuerzas. **No hay más con parejas extra:** sus masas solo se ven a través de las tres fuerzas, y una de ellas se gasta en x.

**Qué queda libre.** La escala de masa de los neutrinos no sale de ninguna combinación que conserve la paridad de materia. No hay relación entre neutrinos, μ y fuerzas.

**Familias, frente a lo medido.** Son relaciones de orden de magnitud conocidas en modelos con cargas por familia; no son propias de nuestras cuerdas. Suponen que ninguna entrada falta.

| Cociente, debería ser 1 | Medido |
|---|---|
| V_us V_cb / V_ub | 2,5 |
| s₁₂ s₂₃ / s₁₃ de los neutrinos | 2,8 |
| (m₂/m₃) / s₂₃² | 0,3 |

Las tres están a un factor 3. De la 3 sale además un neutrino más ligero de 1 a 3 meV, con orden normal. Eso no está medido: es un dato **reservado**, con un factor 10 de error.

## 5. El protón

Tamaños en potencias de diez, en la unidad natural de la cuerda, con gauginos a 3 TeV y m_S = 10¹⁰ GeV. Tomo Q₁Q₁Q₂L y u₁u₃d₂e₃.

| μ | QQQL | uude | Cota de QQQL / uude | Una pareja d solo puede crear QQQL si pesa menos de |
|---|---|---|---|---|
| 94 GeV | 11,2 | 8,0 | 5,5 / 7,9 | 3·10⁶ GeV |
| 10⁴ | 8,9 | 6,2 | 5,5 / 7,9 | 6·10⁸ |
| 10⁶ | 6,7 | 4,4 | 5,5 / 6,8 | 1·10¹¹ |
| 10⁸ | 4,5 | 2,6 | 5,5 / 4,8 | 2·10¹³ |
| 10¹⁰ | 2,2 | 0,8 | 5,5 / 2,8 | 3·10¹⁵ |

**Cómo se lee.** Un producto de valores menores que 1 no puede dar un tamaño mayor que 1. Entonces QQQL está prohibido de forma directa. Solo puede venir del intercambio de algo ligero, y para una pareja d la última columna da su masa máxima. Con varios intermediarios hay que repetir la cuenta.

- **μ ≤ 10⁴ GeV y m_S = 10¹⁰:** ninguna pareja d que pese más que m_S puede crear QQQL por intercambio simple. El protón queda a salvo de esa vía.
- **μ ≈ 10⁶ GeV:** peligran las parejas d entre 10¹⁰ y 10¹¹ GeV.
- **μ ≥ 10⁷ GeV:** el tamaño ya cabe bajo la cota, aunque el término exista.
- **m_S ≤ 10⁸ GeV:** si QQQL existe, su tamaño pasa la cota para toda μ permitida. Hace falta que no exista.

QQQL × uude vale 10¹⁹ · (94 GeV/μ)² y cambia menos de un factor 10 con m_S y con k_Y. Las cotas usan 5,9·10³³ años para p → K ν (PDG 2024) y un coeficiente de dimensión seis reescalado de `low-ky-2`. Son *heuristic*, con un factor de unas pocas unidades.

## 6. Anchura de cada predicción

Con un factor 3 arriba o abajo en cada término de los ligeros:

| Predicción | Coeficientes exactos (1σ) | Factor 3 |
|---|---|---|
| k_Y, a μ = 94 GeV y m_S = 10¹⁰ | ±0,027 | ±0,035; con las parejas de M43, ±0,05 |
| Gauginos, k_Y = 5/3, μ = 1 TeV | 1,6 a 6,6 TeV | 1,3 a 7,8 TeV |
| Gauginos, k_Y = 67/45, μ = 1 TeV | 8·10⁵ a 4·10⁶ GeV | 6·10⁵ a 4·10⁶ |
| μ | tres potencias de diez o más | cuatro o más |
| QQQL × uude, a μ fija | – | una potencia de diez (estimado a mano) |

**Las parejas extra se cancelan en su tamaño, no en sus coeficientes.** `colour-24` no lo decía. Cuantas más parejas, más ancha la predicción. Los términos cúbicos son exactos y no ensanchan nada.

**Con más valores que cargas:**

1. **Una escala libre.** F1 y F2 dejan de ser números. Cada una cambia por una potencia del mismo producto neutro, así que sobrevive una combinación de las dos. Las potencias dependen de la cuerda.
2. **Dos escalas libres.** No sobrevive ninguna de las dos, en general.
3. **En ambos casos** las nueve primeras se mantienen solo si los términos que se comparan llevan los mismos productos neutros. F2 aguanta bastante: un producto neutro de 10⁻¹ con potencia uno mueve k_Y en 0,01–0,02.

## 7. Veredicto

**La relación más predictiva es F2.** Para k_Y = 5/3, gauginos a 3 TeV, μ = 1 TeV y m_S = 10¹⁰ GeV pide **α₃(M_Z) = 0,116 ± 0,003**. El valor usado es 0,1166 (Modelo Estándar completo, arXiv:2009.04851). Moviendo μ y m_S por toda la región va de 0,113 a 0,126.

**No es una predicción limpia.** m_f = 3 TeV está elegido, y la unificación con supersimetría ya acertaba con k_Y = 5/3. Lo nuevo es que el acierto no depende de las parejas extra ni, apenas, de m_S.

**Requisitos para la próxima cuerda:**

| Requisito | Por qué |
|---|---|
| k_Y = 5/3 con gauginos de 1 a 8 TeV, o 67/45 con gauginos de 10⁶ GeV | F2 |
| No abrir k_Y ≥ 2 con valores independientes | F2 no tiene solución, sea cual sea m_f |
| m_S ≥ 10⁹–10¹⁰ GeV, o QQQL prohibido de forma exacta | sección 5 |
| Comprobar la masa de las parejas d contra la última columna de la sección 5 | intercambio |
| Pocas parejas extra, y con masa de tres campos | sus coeficientes ensanchan F2 |
| Contar primero valores menos cargas: 0 o 1 | con 2 o más no hay relación |

**Por cuerdas:** M43 pasa F2 con gauginos ligeros. M42 la pasa con gauginos a 10⁶ GeV, que siguen cumpliendo m_S²/m_f ≥ 10¹² con m_S ≥ 10⁹. M39 y M40 piden m_f de 10⁷–10⁸ GeV. M30 no la pasa. Esto no descarta a ninguna, porque sus conjuntos conocidos tienen escalas libres.

## 8. Cuentas

| | |
|---|---|
| **Elegido** | m_f = 3 TeV, m_S, μ dentro de su región, tan β, x; k_Y sale de la cuerda, que también se elige |
| **Reproducido** | α₃ con k_Y = 5/3, con los elegidos de arriba; tres relaciones de familias, dentro de un factor 3 |
| **Reservado** | masa de los gauginos, 1 a 8 TeV si k_Y = 5/3; neutrino más ligero, 1 a 3 meV |

## 9. Correcciones

- **`colour-24`, R10461:** no hace falta D = 0. Añadir que las parejas solo se cancelan salvo sus coeficientes.
- **`colour-24`, R10462 y sección 5:** los números valen con higgsinos y gauginos a m_S. Si μ < m_S hay que bajarlos con μ, y si m_f = 3 TeV la conclusión «k_Y por debajo de 5/3» se invierte.
- **Error propio, corregido antes de guardar:** la primera versión resolvía μ por iteración y daba disparates cerca de k_Y = 13/9, donde μ deja de influir a un lazo. Ahora se calcula k_Y a μ dada.

## 10. Límites

- Gauginos a una sola masa. Si gluino y winos difieren, cambia el número.
- El umbral de la cuerda es una estimación, no un cálculo para M42 ni M43.
- El Yukawa del top corre a un lazo: a 10⁸ GeV sale un 5 % alto. Las fuerzas coinciden con la tabla publicada a 1 parte en mil.
- Las métricas de los campos en la cuerda se toman iguales a uno; van dentro del factor 3.
- La fuerza de Yukawa de los gauginos en m_f–m_S es aproximada.
- No he comprobado qué términos existen en M43: solo sus tamaños si existen.

Fuentes abiertas: arXiv:2009.04851 (tablas 2, 3 y 5), arXiv:2007.14792 (parámetros de oscilación), hep-th/9707133 (resumen), PDG 2024 (listas de supersimetría y del protón). Los elementos de la matriz CKM son valores redondeados de memoria, sin fuente abierta. Comprobado: `ruff` limpio y los cuatro programas. Sin pytest ni Lean.

Programas: `mass_relation.py`, `_string`, `_algebra`, `_numbers`. Datos: `data/mass_relation*.json`.

## 11. Registro propuesto

- **R10600** (*symbolic*): With values of independent charges and equal anomalies, 1 + k_Y equals the ratio of an electric and a colour sum made only of the measured forces, the three Yukawa determinants and mu; D = 0 is not needed
- **R10601** (*numerical*): R10600 read back k_Y in four strings with D = 0 value sets of independent charges, one loop, within 5e-7
- **R10602** (*numerical*): With gauginos at 3 TeV R10600 asks k_Y between 1.60 and 1.70 for every m_S from 1e4 to 1e12 GeV and mu from 94 GeV to m_S
- **R10603** (*numerical*): Common gaugino mass asked by R10600 for m_S from 1e8 to 1e11 GeV: 0.3-6 TeV at k_Y = 5/3, 5e5-3e6 GeV at 67/45, 2e7-3e8 GeV at 7/5, none at 31/15 and 3
- **R10604** (*symbolic*): Nine kinds of relations generate all 114 relations among the sizes of the 130 terms with Standard Model fields; none that keeps a matter parity fixes the neutrino scale
- **R10605** (*symbolic*): QQQL x uude x mu^2 = Yu Yu Yd Ye in sizes, independent of the forces and of the extra pairs
- **R10606** (*heuristic*): With independent charges and values below one, a light mu forbids direct QQQL, and a d pair can create it only below a mass that grows with mu
- **R10607** (*symbolic*): With D = 0 the common anomaly part equals the sum of X ln(1/v) over the values
- R10608 a R10619 quedan libres.

## 12. Estados y siguiente paso

M43: candidata, con gauginos ligeros. M42: candidata, con gauginos a 10⁶ GeV o μ cancelada. M39 y M40: apartadas, sin cambio. M30 y M34: en reserva, sin apoyo de esta relación.

**Siguiente paso exacto:** en el conjunto de M43 que salga de `m43-proton`, contar valores menos cargas. Si da 0 o 1, calcular T_em/T₃ con sus masas y comparar con 8/3. Si da más, buscar un subconjunto con D = 0 y 0 o 1 escalas libres antes de resolver nada.
