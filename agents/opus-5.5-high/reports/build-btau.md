**Qué se ha construido:** dos soluciones D = 0 de la cuerda 17 en las que el bottom y el tau nacen de *los mismos tres valores*, y el coeficiente de seis campos con los giros propios de la clase. El cociente bottom ÷ tau queda sin ningún tamaño libre.
**Qué predicción cambia:** con valores compartidos, la clase solo sabe dar bottom ÷ tau = **1, 1/2 o 1/3** a la escala de la cuerda. Los dos puntos dan 1. Hace falta 0,72 a 0,75. El bottom sale a 5,3 a 5,6 GeV en vez de 4,19: **un 27 a 33 % pesado**.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio, los puntos, los coeficientes, los tres cocientes y una regla exacta válida para las 11 cuerdas. Conocida: la igualdad bottom = tau es una idea antigua de SU(5). **Corrige** lo que dije de las cuerdas 23 y 24 en `build-tau`.

# build-btau · Bottom y tau nacen de los mismos tres valores

> **Nota del 31 de diciembre de 2026.** Los puntos A y B de este informe fallan F = 0 en términos de cuatro y seis campos. Los sustituyen A′ y B′, con el mismo cociente 1: ver [build-btau-mix](build-btau-mix.md).

Un autor (opus-5.5-high, Opus 5.6), sin lector. Nivel árbol, con supersimetría. Sigue a [build-tau](build-tau.md) y usa el método de [build-tower](build-tower.md).

## 0. El valor que hace falta, fijado de antemano

Escrito y subido (commit 60fad028) **antes** de calcular ningún coeficiente. Solo el top es grande y tan β sale de la masa del Higgs:

| Supercompañeros | tan β | y_b ÷ y_tau que hace falta | y_top ÷ y_b | y_top ÷ y_tau |
|---|---|---|---|---|
| 10⁶ GeV | 1,41 | **0,754** | 91 | 69 |
| 10⁸ GeV | 1,11 | **0,717** | 100 | 71 |

Errores: α_s ± 0,9 %; masa del bottom ± 0,2 %; umbral de supercompañeros iguales, hasta 1 %; tan β entre 1,1 y 10, −2 %; escala tres veces menor, +0,7 %. **Ventana aceptada: 0,70 a 0,77.**

Un cálculo ajeno con otro espectro encuentra también un 70 % (arXiv:1604.02156, resumen leído).

## 1. En una página

**Paso 1. La masa de un campo que nace tarde.**

masa ÷ masa del top = N₃ × (S₁ S₂ S₃) ÷ M_P³

N₃ lo da la cuerda. Los tres S son valores del vacío. El top nace en el primer orden y vale 1 en estas unidades.

**Paso 2. El cociente.** Si bottom y tau usan los mismos S₁, S₂ y S₃, se cancelan:

bottom ÷ tau = N₃(bottom) ÷ N₃(tau)

Queda un número puro. No hay nada que elegir.

**Paso 3. ¿Pasa en algún sitio?** Sí. En la cuerda 17, con el Higgs down girado:

- top: primer orden;
- bottom: un solo término, con los valores 179, 208 y 253;
- tau: un solo término, con los mismos 179, 208 y 253;
- resto de downs: a partir de 9 valores en un punto y de 12 en el otro;
- resto de leptones: a partir de 9 en un punto y de 6 en el otro.

**Paso 4. El número.** Los coeficientes salen en tres tamaños, con λ = 3,1611:

| N₃ | Fórmula reconocida | Muestreo |
|---|---|---|
| 14,89 | √2 λ³ × 1/3 | 14,88 ± 0,02 |
| 29,78 | √2 λ³ × 2/3 | 29,64 ± 0,02 |
| 44,67 | √2 λ³ × 1 | 44,57 ± 0,04 |

El muestreo queda como mucho un 0,5 % por debajo, algo más que su error estadístico. Las fórmulas son una coincidencia numérica, no una deducción. Los cocientes posibles son 1/3, 1/2 y 1.

**Paso 5. En los dos puntos sale 1, exacto.** Las integrales del bottom y del tau son la misma con los puntos renombrados. Este 1 no depende del muestreo.

**Paso 6. Comparar.**

| bottom ÷ tau en la cuerda | Masa del bottom, supercompañeros a 10⁶ | a 10⁸ |
|---|---|---|
| 1 | 5,32 GeV | 5,56 GeV |
| 0,754 y 0,717 (lo que hace falta) | 4,19 | 4,19 |
| 1/2 | 2,97 | 3,10 |
| 1/3 | 2,13 | 2,22 |

El más cercano es 1, y falla en un 27 a 33 %. No es un error de cálculo: la ventana es ± 5 %.

**Paso 7. Lo que se lleva uno.** La clase explica sin ajustar por qué bottom y tau se parecen y por qué el top va aparte. No explica el 0,72 a 0,75. Falta un factor de 3/4 más o menos.

## 2. Qué términos: ¿cuántos tamaños libres quedan?

**Paso 1. Por cargas.** Cuento parejas (masa de bottom, masa de tau) con el mismo Higgs down y términos de tres valores en ambas:

| Cuerda | Parejas | Mismos valores: 0 libres | Comparten dos como mucho: 1 libre | Más de uno libre |
|---|---|---|---|---|
| 17 | 84125 | 642 | 37721 | 45762 |
| 23 | 36960 | 810 | 20100 | 16050 |
| 0 | 77184 | 839 | 28677 | 47668 |
| 1 | 70533 | 537 | 22622 | 47374 |

**Paso 2. Con el lado derecho exacto.** La mayoría de esas parejas con 0 libres cae. Quedan, sin contar las que ya tienen masa en el primer orden, las que tienen un conjunto compartido de verdad:

| Cuerdas | Parejas con conjunto compartido | Cocientes que aparecen |
|---|---|---|
| 17, 19, 22 | 27 (25 sin término cúbico dentro) | 1, 1/2, 1/3 |
| 23 | 36 | 1 |
| 24 | 54 | 1; en algunas el tau es cero |
| 0 a 5 | algunas decenas | 1, 1/2, 1/3; en algunas el tau es cero |

En 23 y 24 he mirado dos conjuntos por pareja. En ninguna cuerda aparece un cociente entre 1/2 y 1.

**Paso 3. Dónde sale cada cociente (cuerda 17).** Higgs down en el giro t: siempre 1. En w y en wt, con quarks de plano: 1/3. Higgs down de plano: 1/2.

## 3. Los puntos

Las seis primeras soluciones D = 0 de la cuerda 17 comparten el conjunto. En todas hay además otro leptón, o dos más, con términos de tres valores: un muón casi tan pesado como el tau. He repetido la búsqueda pidiendo que las parejas sobrantes se casen antes. Salen **dos puntos limpios**, A y B:

| | Punto A | Punto B |
|---|---|---|
| Higgs up, Higgs down | plano 1; t/1 (campo 255) | plano 1; t/1 (campo 260) |
| Campos encendidos | 33 | 34 |
| Error de D | 3·10⁻¹⁶ | 1·10⁻¹⁶ |
| Masas en primer orden (up, down, leptón) | 1, 0, 0 | 1, 0, 0 |
| Parte ligera de d, L, e | 1, 1, 1 | 1, 1, 1 |
| Órdenes de los down | 3, 9, 15, … | 3, 12, 15, … |
| Órdenes de los leptones | 3, 9, 12, … | 3, 6, 9, … |

En ambos el lado izquierdo del tau es (L, e) = campos de doblete y singlete en el giro wt, repartidos entre las dos copias.

## 4. El coeficiente con los giros propios

**Paso 1. Vértices.** Cada plano girado lleva por la derecha un vector v_f, f = 1, 2, 3, con v_f·v_g = (δ − 1/3)/3. El cambio de imagen de un plano es la suma de tres exponenciales, exp(−3i v_f·X), dividida por √3.

**Paso 2. Comprobación fuerte.** Todos los vértices de la cuerda 17 (450 estados) son mutuamente locales, con error 10⁻¹⁴.

**Paso 3. Regla de ceros.** Con cuatro campos: 1039 términos permitidos, todos distintos de cero y todos iguales a √2 λ = 4,4705; 64 prohibidos, todos cero. El valor no cambia con el orden de los campos. No hay términos de cinco campos. Con seis, la regla es necesaria pero no suficiente: algún tau permitido da cero.

**Paso 4. Seis campos.** La estrella-triángulo no los resuelve. La integral converge bien (un solo sumando) y se muestrea. Órdenes distintos de los campos dan el mismo número dentro del error.

**Una regla para toda la clase.** El programa de `build-17` fija mal el lado derecho fuera de unas pocas cuerdas. Pidiendo localidad mutua, el lado derecho sale único y con las multiplicidades correctas en las 11.

**Corrección a build-tau.** En las cuerdas 23 y 24 la asignación antigua no es local (error 1/3). La regla buena quita 171 de 1395 términos cúbicos, no 414. En los puntos guardados quita 2 de 44, 1 de 33, 1 de 39 y 1 de 39 términos de masa, no 19 ni 17.

## 5. Tamaño absoluto

Con N₃ = 44,67, el bottom pide S₁S₂S₃ = 2,2 a 2,5·10⁻⁴ M_P³. Con tres iguales, **S = 0,061 a 0,063 M_P**. Es el tamaño típico que se esperaba, cerca de 0,06.

Pero D = 0 no deja que sean iguales. En los puntos limpios el valor 179 vale al menos 0,195.

| Todos los valores encendidos por encima de | bottom ÷ top más pequeño, punto A | punto B |
|---|---|---|
| 0,05 | 0,055 | 0,047 |
| 0,03 | 0,0148 | 0,0135 |
| 0,01 | 0,0013 | 0,0013 |
| Hace falta | 0,0100 a 0,0110 | 0,0100 a 0,0110 |

**Lectura.** El tamaño bueno existe, con valores de unos 0,3, 0,03 y 0,03. Hay que elegirlo. Las soluciones tal como salieron dan bottom ÷ top de 5 a 7, que no es fiable: ahí la serie en S no converge. No hay cota superior.

## 6. Veredicto

**La clase predice bottom = tau a la escala de la cuerda, sin nada libre, y eso da un bottom un 27 a 33 % pesado: buena explicación del parecido, mala predicción del número.**

| Elegido | Calculado | Medido |
|---|---|---|
| la cuerda 17 y el punto A o B | bottom ÷ tau = 1 | 0,72 a 0,75, llevado a la cuerda |
| la escala de los supercompañeros, 10⁶ o 10⁸ | m_b = 5,32 o 5,56 GeV | 4,186 ± 0,006 (PDG; ficha actual 4,1859) |
| dos valores pequeños, 0,03 | bottom ÷ top = 0,010 posible | 0,010 a 0,011 |
| – | top en primer orden, uno solo | uno solo |

**Lo que podría dar el factor que falta, sin calcular (idea por comprobar):**

- que el d ligero sea una mezcla y solo tres cuartos de su amplitud vengan del campo bueno; cuesta un número elegido;
- la normalización de los campos con S encendido, que no está incluida;
- umbrales de supercompañeros con masas distintas entre sí.

El 1/3 recuerda al cociente que se usa para la segunda familia en modelos de unificación (contexto en arXiv:0902.4644, resumen leído). Aquí sale solo de la cuerda. No he comprobado que sirva para strange y muón.

## 7. Límites

- Con dos campos encendidos no hay ningún término cúbico. No he comprobado F = 0 en órdenes más altos.
- No incluyo la normalización de los campos con S encendido ni el paso de la escala de los S a la de la cuerda.
- El umbral electrodébil del bottom no está incluido, y los supercompañeros van todos a la misma masa.
- El tau de las cuerdas 23 y 24 no tiene punto construido.
- No hay argumento para «solo 1, 1/2 y 1/3». Es el resultado de la lista.
- La cuerda 17 tiene más parejas ligeras de las que vemos en los sectores de leptones. Siguen pendientes de `build-tau`.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R17447 | With only the top large and tan beta from the Higgs mass, y_b/y_tau at the string scale must be 0.754 for superpartners at 1e6 GeV and 0.717 at 1e8 GeV | numerical |
| R17448 | Right-moving states of all eleven two-copy strings are fixed uniquely by mutual locality; the resulting rule removes 12 of 954 or 171 of 1395 cubic terms, all t t t | numerical |
| R17449 | The earlier right-moving assignment of contents 23 and 24 is not mutually local; the counts 414 of 1395, 19 of 44 and 17 of 39 are withdrawn | numerical, correction |
| R17450 | In string 17 every allowed four-field coupling sampled has size sqrt2 lambda = 4.4705 g/M_P, and no five-field coupling exists in the sample | numerical |
| R17451 | Six-field couplings of bottom and tau sampled in the class have sizes 1/3, 2/3 and 1 times sqrt2 lambda^3 = 44.67 within 0.5 per cent | numerical |
| R17452 | String 17 has two D-flat points with table 1, 0, 0 where the only three-value bottom term and the only three-value lepton term use the same three values | numerical |
| R17453 | At those points y_b/y_tau = 1 exactly at the string scale: both integrands are the same up to relabelling | numerical |
| R17454 | With a shared set of three values y_b/y_tau is 1, 1/2 or 1/3, or the tau term vanishes, in all eleven strings (all sets or two sets per pair sampled) | numerical |
| R17455 | y_b = y_tau at the string scale gives m_b(m_b) = 5.32 or 5.56 GeV for superpartners at 1e6 or 1e8 GeV, 27 to 33 per cent too heavy | numerical |
| R17456 | The size of the bottom asks for S = 0.061 to 0.063 M_P for three equal values; at the two points D = 0 forces one value above 0.195 M_P and the right size needs the other two near 0.03 | numerical |
| R17537 | All of the first six points give at least one more lepton a three-value mass like the tau; one member of each spare pair must marry at first order | numerical |

R17538 a R17546 quedan libres.

## 9. Siguiente paso exacto

Calcular en el punto A la normalización de los campos d, L y e con los valores 179, 208 y 253 encendidos (término |S|²|campo|² de la acción, amplitud de cuatro campos). Decide si el factor 3/4 sale de la cuerda o si hay que elegirlo como mezcla.

## 10. Archivos

`scripts/build_btau.py` (órdenes `need`, `mass`, `share`, `rule`, `checks`, `every`, `pure`, `same`, `place`), `data/build_btau.txt` (salidas) y `data/build_btau_points.json` (puntos A y B). `ruff` limpio. No he corrido pytest ni Lean.

**Para el mapa:** cuerda 17 (M64; aquí se había escrito M65 por error), **abierta**: bottom y tau salen del mismo término y son iguales en la cuerda; al bottom le sobra un 30 %.
