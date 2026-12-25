# C14C91A0588D con B + L − 2Y: números elegidos contra cantidades medidas

Tarea `c14c-chosen`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7630 a R7639 (solo propuestas). Un solo código. Los criterios, subidos antes de calcular (commit a2c5e73b), van al final sin cambios.

## Resultado, en corto

**Veredicto: abierto.** El contenido tiene vacíos certificados con el W exacto (cúbicos y cuárticos exactos, regla de ceros, sin la regla I) a grado 7, 8, 9 y 10, varios con los 18 generadores ocultos rotos. Pero **la entrada «8 de 13» del ranking no se sostiene**: se apoyaba en términos de masa por encima del orden consistente y en coeficientes bajos sorteados. A orden consistente, en los 859 ceros certificados (36 de grado 7 en dos sorteos base, 823 de grado 8 a 10) quedan **al menos cuatro pares extra sin masa** (al menos cinco en los que rompen los 18 generadores). Mejor punto de grado 10: **7 de 13 con 3 números elegidos** (los comunes), en el 100 % de 100 sorteos; con cinco masas de pares puestas a mano, **8 de 13 con 8 elegidos**. Ningún fallo es experimental ni matemático demostrado: todos son «del punto, no resuelto» (dependen del soporte que F = 0 deja encendido). No se encontró un vacío con todos los pares masivos; no se demostró que no exista, y la sección 3b dice con precisión qué soporte haría falta: 744 soportes sin ecuaciones de un solo término, con punto D-plano y con todos los pares masivos a valores genéricos existen; lo que falla es resolver F = 0 sobre ellos sin que se apaguen campos.

Lo que falla primero, dicho antes que lo demás:

1. **Las masas de los vacíos de grado 7 (R7222, R7532) dependían de términos más allá del orden consistente.** Con W de grado 7 las masas se leen con ≤ 5 vevs. Así leídas, en los 18 ceros exactos de grado 7 hay 5 a 8 pares sin masa, μ = 0 y neutrinos de Dirac de 10⁸–10⁹ eV. Con todos los términos de la tabla (hasta 8 vevs) todos los pares tienen masa, que es lo que se había informado.
2. **Los dos vacíos guardados de la clase «154» (semillas 12 y 14) no se reprodujeron** como ceros por mi vía (V = 5·10⁻²¹ y 6·10⁻¹³ tras Newton en 113 bits). Los tres de la clase «177» sí. La clase 154 no se siguió.
3. **Mi comprobador viejo dice NO** sobre todos los certificados nuevos: `b565_degree9_check.py check` pasa Q y ξ a doble precisión y el D relativo queda en 3·10⁻¹⁷, por encima de nada físico pero muy por encima del residuo real. `c14c_chosen.py check` (mpmath, lee todos los dígitos) dice SÍ en los 17 puntos guardados (D relativo ≤ 5·10⁻²⁷). No son dos comprobaciones independientes: es el mismo autor.
4. **μ ≈ 10⁻⁹ GeV** en el mejor punto: pasa el umbral escrito (μ ≤ m_S) pero es incompatible con un higgsino cargado no visto (cota de LEP ~100 GeV, de memoria, sin referencia abierta). Debe leerse como fallo aunque la tabla lo cuente como pasado.

## 1. Coeficientes exactos, W → −W, regla de ceros

- **Cúbicos y cuárticos** (`c14c_chosen_couplings.py quartic`, `data/c14c_chosen_quartic.json`): 174 cúbicos y 448 cuárticos entre los campos del contenido, 430 no nulos, ninguno con oscilador, ninguno sin valor. Controles: dispersión 1,6·10⁻⁸ (0 o 2 campos de torsión) y 7,4·10⁻⁸ (4), cruce 7,8·10⁻⁷, identidad gauge 1,4·10⁻¹⁶ (432 ecuaciones cúbicas) y 4,4·10⁻¹⁶ (1440 cuárticas); con un signo cambiado sube a 1,58–5,02. *Estado: numerical.*
- **En W de la clase 177**: los 9 cúbicos y 13 cuárticos son exactos, ninguno nulo; invariancia bajo las raíces ocultas que actúan: 0,0. *numerical.*
- **W → −W en la red** (`su3_551d_symmetry.py`, caso 13, 168 modelos; `data/c14c_chosen_symmetry.json`): ningún elemento con determinante −1 para C14C91A0588D. **No hay simetría W → −W.** *numerical.*
- **Regla de ceros** (`c14c_chosen.py zeros`, 1200 s): ceros de W por grado: 30 de 40 (grado 6), 66 de 80 (grado 7; 67 de 81 en la tabla completa), 0 de 134 (grado 8), 51 (grado 9), 11 (grado 10). W que queda, grados 3 a 10: 9, 13, 22, 10, 14, 134, 217, 1226 monomios con coeficiente; invariantes ocultos 5, 5, 10, 7, 7, 39, 76, 307. Control sobre los cuárticos exactos: la regla de imágenes no da ningún cero falso, pero encuentra 0 de los 12 ceros exactos con dos campos de torsión: es una cota inferior de ceros. *numerical; la regla es de un solo código.*

## 2. La regla I (corrección del coordinador)

Se quitó la regla I y los invariantes ocultos se construyen de verdad (`c14c_chosen.py complete`: tabla sin la regla I, proyección sobre los invariantes de las raíces que actúan).

- **Control, B565D9970A05 clase 18** (`c14c_chosen_control.py`): monomios de W con la regla I, grados 3 a 8: 21, 62, 10, 236, 706, 2584; sin ella: 21, 62, 10, 248, 732, 2752, **los mismos números del segundo código**. Un invariante más en cada uno de los grados 6, 7 y 8 (24→25, 43→44, 166→167; mis números absolutos son antes de la regla de ceros, los suyos después). Los seis monomios nuevos de grado 6 llevan la marca «I» de la regla vieja y forman un solo invariante con coeficientes ±1/√6. *numerical, coincide con el segundo código.*
- **C14C91A0588D clase 177, lo que perdían las tablas viejas**: en W, 4 monomios (1 de grado 7, 1 de grado 9, 2 de grado 10). El de grado 7 es cero por la regla de ceros y los otros tres no entran en ningún invariante: **W es el mismo**, con los mismos monomios con coeficiente y el mismo número de invariantes por grado (`data/c14c_chosen_complete_w.json`). En los tensores de masa y Yukawa sí faltaban filas: MQ 2, Md 13, Me 23, ML 20, yu 15, yd 18, ye 27, MN 852, yn 523 (1493 en total, 124 con patas ocultas neutras). *numerical.*
- **Vacíos de grado 7 llevados al W completo**: el sorteo 1 de la tabla vieja y de la completa coincide hasta grado 7, y los ceros se certificaron otra vez sobre la tabla completa con el mismo resultado. Todo lo de grado 8 a 10 de este informe está hecho con la tabla completa. *numerical.*
- **Cuasi-homogeneidad de W, reglas completas** (rangos exactos con sympy): vale hasta **grado 9** (rangos 14, 22, 24, 29, 30, 31 para grados ≤ 4 … ≤ 9, igual con y sin la columna de unos), tanto para los monomios con coeficiente como para todos los permitidos. **Falla a grado 10** (31 contra 32). Es más fuerte que «hasta grado 8»: W = 0 sobre F = 0 hasta grado 9, no a grado 10. *symbolic.*

## 3. Vacíos certificados

Criterio: V < 10⁻⁵⁰ en 113 bits y cada ecuación F y D por debajo de 10⁻⁹ relativo, D con todos los generadores ocultos y cargas enteras exactas.

| Qué | Puntos certificados | V | Campos encendidos | Generadores rotos |
|---|---|---|---|---|
| Grado 7, W todo sorteado (los guardados, clase 177) | 3 de 3 | 3·10⁻⁶⁰ a 1·10⁻⁶³ | 36, 38, 29 | 17 de 18 |
| Grado 7, W exacto, sorteo 1 | 18 de 18 arranques | 10⁻⁵⁹ a 10⁻⁷⁰ | 33 a 39 | 17 de 18; dos con 18 de 18 |
| Grado 8, W exacto | 15 (sorteo 1) + los de tres sorteos altos | hasta 4·10⁻⁶⁴ | hasta 38 | hasta 17 de 18 |
| Grado 9 | 9 (sorteo 1) + sorteos 1001 y 1002 | hasta 5·10⁻⁶⁴ | hasta 38 | |
| Grado 10 | 9 (sorteo 1) + 28 por subida + tres sorteos altos | hasta 6·10⁻⁷⁰ | 36 | 18 de 18 |

- Los puntos de grado 7 **no continúan sobre su propio soporte** a grado 8 (queda una ecuación de un solo término, V = 10⁻¹¹ en el punto). Los ceros de grado 8 a 10 salen de soportes podados (`greedy`) y de subidas (`climb`).
- Mejor punto de grado 10 (sorteo alto 1001, «climb degree 10 try 0 from seed 11, degree 7] start 4»): V = 6·10⁻⁷⁰, F relativo 1,5·10⁻³⁴, D relativo 2,5·10⁻³⁴, 36 campos, 18 de 18 generadores, mayor vev 0,271, menor 2,2·10⁻⁸.
- Guardados con nombres de campo en `data/c14c_chosen_cert_degree{7_random_seed11,7_random_seed13,7_random_seed15,7_exact,8,9,10_seed1,10_high1001,10_descent_high1001}.json.gz` y `..._degree10_window_high1001` (17 puntos); `c14c_chosen.py check` dice SÍ en todos.
- En **todos** los ceros de grado 8 a 10 están apagados (1,0), (3,0), (20,2), y (75,2) en más del 90 %. Con valores genéricos y solo esos apagados ningún par queda sin masa a orden 10: los pares sin masa vienen de los demás campos que F = 0 apaga en cada cero (36 de 46 encendidos). Los soportes con 0 pares sin masa en un punto D-plano existen (42 de 69 a grado 8, 105 de 110 a grado 10), pero al resolver F pierden campos (39 → 16–30) y dejan 10 a 16 pares sin masa. *numerical; «no encontrado», no «imposible».*

## 3b. Qué campos dan masa a los pares y por qué no quedan encendidos

Búsqueda dirigida, hecha después de ver que todos los ceros dejaban pares sin masa (`c14c_chosen.py keep` y `window`, grado 10, sorteo alto 1001).

- **Diagnóstico por rangos** (vevs genéricos sobre un soporte dado; masas a orden 10). Con los 46 campos encendidos ningún par queda sin masa. Sobre el soporte del mejor cero (10 campos apagados) quedan los mismos 5 que en el cero (1 d, 3 e, 1 L): es el soporte, no los valores. **Encender solo (75,2) da masa a los cinco.** (34,0) da masa a los 3 e, (47,2) al L, (20,2) al d. Los ceros más llenos (39 campos) apagan (1,0), (3,0), (20,2), (42,0), (42,1), (80,0) y uno de (74,0) o (75,2); encender uno cualquiera de esos siete bastaría. *numerical.*
- **Soportes que obligan a tener un campo encendido** (`keep`): 318 ceros certificados más. (75,2) se apaga en los 48 de su búsqueda y (20,2) en los 50 de la suya; (34,0) y (47,2) sí quedan encendidos (en 82 ceros los dos a la vez), pero entonces se apagan (42,0), (42,1) y (80,0). Mínimo: 5 pares sin masa.
- **Por qué (75,2) no entra gratis**: sobre el soporte del mejor cero, (75,2) aparece en W desde grado 8 (22 monomios de grado 8, 75 de grado 9, 174 de grado 10; el único cuártico y los cinco de grado 6 llevan además campos apagados). Al encenderlo, unas veinte ecuaciones F de campos encendidos que antes eran 0 = 0 pasan a tener solo términos con (75,2) (4 a 46 términos de grado 8 y 9 cada una), y la de (13,0) queda con un solo término. Son condiciones nuevas sobre los demás vevs, con coeficientes de grado 8–9 sorteados; no es una regla de selección exacta.
- **Ventana exhaustiva** (`window`): los 1024 soportes cuyos campos apagados son un subconjunto de {(1,0), (3,0), (20,2), (75,2), (13,0), (24,0), (56,0), (80,0), (81,0), (81,1)}. 35 tienen una ecuación de un solo término; 245 no tienen punto D-plano con todos sus campos encendidos y |v| ≤ 0,3 (programa lineal); **744 pasan las dos pruebas y en los 744 todos los pares tienen masa a valores genéricos**. Resolviendo F desde cada uno (hasta 4 arranques, 15 minutos en total, no llegó a todos): 347 ceros certificados; en todos el solucionador apaga más campos. En 123 queda (75,2) encendido, con **μ entre 10⁶ y 10¹⁰ GeV** (ya no diminuto), pero se apagan (42,0), (42,1) y (74,0): 17 de 18 generadores y **4 pares sin masa** como mínimo (10 ceros). Ejemplo guardado: «window degree 10 off [] try 1», 39 campos, V = 7·10⁻⁶⁴, menor vev 1,5·10⁻³, μ = 3·10⁶ GeV, y_t = 0,794, tau/bottom 1,41, up/top 5·10⁻⁷, charm/top 0,22, fuerzas 17,2, Dirac hasta 3·10⁹ eV; 7 de 13 por los umbrales, 6 de 13 contando el vector sin romper acoplado a quarks.
- **Desde el cero nuevo** (`keep` con (42,0), (42,1), (74,0), (75,2), (80,0) en tres combinaciones): 70 ceros certificados más. Uno solo conserva (42,0), (42,1) y (75,2) a la vez, y entonces apaga (81,0), (81,1), (41,2) y (58,1): 14 de 18, 6 pares sin masa, μ = 2·10³ GeV, pero pierde el top (peso 6·10⁻¹²). Ninguno conserva (74,0) y (75,2) con los pares masivos. Mínimo: 4.
- **Lectura**: el patrón es de ramas. F = 0 parece admitir (42,*) y (80,0) encendidos, o (34,0) y (47,2), o (75,2), pero no los tres grupos a la vez en lo buscado. No hay argumento exacto: es «del punto, no resuelto», ahora acotado a una pregunta concreta. *numerical; 859 ceros no son todos.*
- **Segundo sorteo base** (semilla 2): 18 de 18 arranques certificados a grado 7 (4 a 8 pares sin masa a orden consistente, dos con 18 de 18) y 2 ceros de grado 8 (9 sin masa). El resultado no es del sorteo 1.

## 4. El generador oculto sin romper

En 17 de los 18 ceros de grado 7 (y en los tres guardados) queda un generador sin romper; es el mismo en todos.

- **Qué es**: G = (una dirección U(1) del Cartan oculto) + 1,5 · T₃ de la SU(2) oculta. Un estado de peso SU(2) m y carga q bajo la U(1) tiene carga q + 1,5 m. Es ortogonal a la hipercarga, el término de Fayet-Iliopoulos a lo largo de él es 0 y la traza de q es 0. Grupo oculto: SU(3) × SU(3) × SU(2). *numerical (espacio nulo complejo de la matriz de generadores sobre el punto).*
- **Quién lleva su carga** (q normalizado al mayor = 1): todos los dobletes de quarks +0,1, todos los u +0,1, los d entre −0,8 y +0,2, los L entre −0,8 y +0,2, los Higgs −0,2 y +0,3, los e entre −0,4 y +0,6. **La materia ordinaria lleva carga.** Tr(Y q) = 2,2 con Tr Y² = 34,67 y Tr q² = 51,88.
- **¿Excluido?** En esos puntos sí: un vector sin masa acoplado a quarks y leptones con acoplo de tamaño gauge es una fuerza de largo alcance nueva (excluida por las búsquedas de quinta fuerza; cota de memoria, sin referencia abierta). 
- **¿Se puede romper?** Sí, y se hizo: los campos encendidos son neutros bajo G (los dobletes encendidos (4,4/5), (81,0/1), (91,0/1) están alineados); el doblete (42,0),(42,1), con q = 0,75, está apagado. Encenderlo rompe G. Hay puntos certificados con 18 de 18 generadores rotos a grado 7 (dos), 8, 9 y 10. **Es un fallo del punto, curable, no del contenido.** En los puntos con 14 de 18 quedan además dos U(1) de Cartan puras.

## 5. Las 13 cosas medidas

Mejor punto de grado 10 (18 de 18), 100 sorteos de los coeficientes no exactos, masas a orden consistente (≤ 8 vevs, Yukawas ≤ 7). `data/c14c_chosen_count_degree10.json`.

| Cosa | Resultado | Pasa | Naturaleza del fallo |
|---|---|---|---|
| 1 grupo, tres familias, sin vector ligero acoplado | 18 de 18 rotos | sí | |
| 2 cargas enteras | | sí | |
| 3 un par de Higgs, μ ≤ m_S | μ ≈ 1,4·10⁻⁹ GeV | sí (umbral escrito; ver aviso 4 de arriba) | |
| 4–5 fuerzas | fallo 16,4 (16,2–16,8) en 1/α | no | del punto (pares sin masa) |
| 6 protón, dimensión 5 | Z₃ exacta en el punto | sí | |
| 7 protón, dimensión 6 y 4 | Z₃ exacta | sí | |
| 8 pares extra con masa | sin masa: 1 d, 3 e, 1 L; otro e a 10⁷ GeV | no | del punto, no resuelto |
| 9 top | y_t = 0,794, peso 1,00 | sí | |
| 10 up y charm | charm/top 0,49, up/top 10⁻¹² | no | del punto |
| 11 bottom/top | 0,49 | sí | |
| 12 tau/bottom | 5·10⁻⁵ | no | del punto y del sorteo |
| 13 neutrinos | Dirac 7·10³ eV; 3 pares N extra sin masa | no | del punto, no resuelto |

**7 de 13 en el 100 % de los sorteos, con 3 números elegidos.** El punto de grado 7 con 18 de 18 (orden consistente 7; `c14c_chosen_count_degree7.json`) da también 7 de 13: pasa tau/bottom (1,41) y falla bottom/top (1,35), con 2 d y 3 e sin masa y Dirac de 2,6·10⁹ eV.

**Fuerzas con masas elegidas** (`data/c14c_chosen_forces_five_masses.json`). Lectura libre: con 1, 2, 3, 4 masas el fallo baja a unos 13, 9, 4,7 y 1,4; con **cinco** (cuatro pares e, tres de ellos los que el punto deja sin masa, puestos a ~10¹⁷·⁹ GeV, y un par d bajado de 10¹⁵·⁷ a ~10⁸·⁵ GeV; m_S = 1,6·10⁴ GeV) **pasa en los 100 sorteos** (fallo 0,04 / 0,20 / 0,36 en los percentiles 5 / 50 / 95). Eso da **8 de 13 con 8 elegidos**. Avisos: tres de esas masas se ponen donde el vacío calcula cero, sin que ningún vev del punto las dé; 10¹⁷·⁹ GeV es del tamaño de la mayor masa calculada (10¹⁷·⁶); y el par d y el par L sin masa siguen fallando la cosa 8. Lectura estricta (hasta diez veces la calculada): 16,1–16,4 con tres masas; no pasa. (La búsqueda de masas usa una rejilla más gruesa de m_S: ahí el fallo sin masas elegidas es 17,4–17,8 en vez de 16,4.) *numerical.*

**Descenso conjunto** (dos arranques, 420 s cada uno, grado 10, 6 sorteos): coste 138,0 → 133,2 (102 pasos) y 148,9 → 142,0 (70 pasos), cortados por tiempo; finales certificados (V = 2·10⁻⁶⁴). Los pares sin masa no cambian (5 y 6): el descenso se mueve por el conjunto plano con el soporte fijo y no puede darles masa. Mejora lo demás poco (up/top hasta 9·10⁻⁷ en uno, tau/bottom 1,41 en el otro). M no sube; las direcciones planas no se cuentan en N.

## 6. Neutrinos

- **Con la Z₃ exacta**: solo Dirac. El acoplo L H_u N existe sin vevs (1 término exacto) y con 1 vev (2). En los puntos la masa de Dirac aparece desde orden 4: 10⁹ eV en el punto de grado 7, 7·10³ a 3·10⁸ eV en los de grado 10. Mejor valor visto: 4 eV para el más ligero en un final de descenso, con los otros dos a 3·10⁸ eV. **No se encontró** un punto con y ≤ 2,9·10⁻¹². El término cúbico es de rango 1 y tres N ligeros pueden evitarlo, así que no hay argumento exacto de fallo: **del punto, no resuelto**, no experimental. Quedan además 3 pares N extra sin masa (8 direcciones N ligeras). *numerical.*
- **Rompiendo la Z₃ con un vev elegido** (cuenta de cargas *symbolic*, el resto *heuristic*). Cargas mod 3: Q 0, u +1, d −1, L −1, e 0, H_u −1, H_d +1, N −1. Prohibidos con la Z₃ exacta: N N, u d d, Q L d, L L e, L H_u, Q Q Q L, u u d e, L L H_u H_u. Un vev ε de un campo de tipo N abre N N (ε, por los 8 cúbicos N N N permitidos), Q L d y L H_u (ε), u d d (ε²), Q Q Q L, u u d e y Weinberg (ε²). Con y = 10⁻⁵–10⁻⁴ el balancín pide M_N = y²(174 GeV)²/m_ν ≈ 6·10⁴–6·10⁶ GeV, es decir ε ~ 10⁻¹³–10⁻¹¹ en unidades de cuerda. Entonces λ′·λ″ ~ ε³ ≤ 10⁻³³ y la dimensión 5 ~ ε² ≤ 10⁻²²: protón seguro por muchos órdenes. El bilineal L H_u ~ ε pide μ alto. **No se resolvió ningún vacío con ese vev**; contaría 1 elegido más y exige antes y ~ 10⁻⁵, que tampoco se tiene (en el mejor punto y ~ 4·10⁻⁸ con N extra sin masa).

## 7. Cuenta final y tabla

| Contenido | Punto | N elegidos | M reproducidas | Qué falla y de qué tipo |
|---|---|---|---|---|
| **C14C91A0588D** (B + L − 2Y), clase 177 | certificado a grado 10, 18 de 18 | 3 | **7 de 13** (100 % de los sorteos) | fuerzas, pares, up, tau/bottom, neutrinos: del punto, no resuelto; μ diminuto |
| mismo, cinco masas elegidas | mismo | 8 | **8 de 13** (100 %) | lo mismo menos fuerzas |
| 551D40AD725A, carácter 39 (copiado de `551d-chosen`) | certificado a grado 7; no sobrevive a grado 8 | 6 (28 con 22 direcciones planas) | 11 de 13 en el 39,5 % de 200 sorteos (10 de mediana) | neutrinos (Dirac 310 eV); sin W → −W |
| B565D9970A05 clase 18 (copiado de `b565-descent`, `chosen-review`) | certificado a grado 10 | 40 (42 con octete y W₃) | 6 de 12 en todos los sorteos, 7 en la mitad (6–8 con 42) | segundo código: 5 de 12 con la regla corregida, y sus puntos son ceros de un W incompleto |

Los números de las dos últimas filas no se recalcularon. C14C91A0588D es el único de los tres con el W completo (sin regla I) certificado a grado 10 y con masas a orden consistente; por eso su cuenta baja de 8 a 7 con 3 elegidos.

## Qué está calculado y qué supuesto

- *Calculado (numerical)*: coeficientes exactos y sus controles; regla de ceros; tabla sin regla I y control B565; ceros certificados y sus certificados; generador sin romper y cargas; cuentas de 100 sorteos; fuerzas con masas elegidas; dos descensos.
- *Calculado (symbolic)*: cuasi-homogeneidad hasta grado 9; cargas Z₃ de los operadores.
- *Heurístico*: la cura de los neutrinos por rotura de la Z₃; que el vector sin romper esté excluido (cota de memoria).
- *Supuesto*: coeficientes de grado ≥ 5 sorteados; Kähler canónico; supersimetría rota a mano con m_S; umbrales de cuerda heredados.

## Desviaciones de los criterios

- Clase 154: no reproducida, no seguida. Solo la clase 177.
- Continuación: un sorteo base (semilla 1) más tres sorteos altos por `climb` con 60 intentos, no seis arranques por sorteo y grado; el segundo sorteo base (semilla 2) solo a grado 7 y 8. Las búsquedas `keep` y `window` no estaban en los criterios: se añadieron al ver el resultado y solo a grado 10 con el sorteo alto 1001.
- Dos descensos de 7 minutos, cortados por tiempo; ninguno con masas elegidas en el coste.
- Masas elegidas: búsqueda completa hasta 3; de 4 a 7 por la lista reducida de `chosen_review_forces.subsets` en dos sorteos, y la de cinco repetida en 100.
- Regla de ceros: no completada para los tensores de grado 9–10 ni para los monomios nuevos de grado 9–10 de la tabla completa (segunda pasada de 150 s).
- `b565_degree9_check.py check` dice NO (doble precisión en D); vale `c14c_chosen.py check`.
- Cosa 3: se mantuvo el umbral escrito aunque μ ~ 10⁻⁹ GeV no es aceptable.

## Límites

- Un código, un autor; el comprobador es del mismo autor.
- W se hace invariante solo bajo las 2 raíces ocultas (de 7) que actúan dentro de los 46 campos invariantes; las raíces con carga Z₃ relacionan coeficientes de W y no se imponen. En las filas de tensores con patas ocultas cargadas (todo ye e yn, casi todo Me) no se impone invariancia oculta y, quitada la regla I, sus rangos son cotas superiores.
- Los ceros de regla son cota inferior; los coeficientes de grado ≥ 5 son sorteos.
- 859 ceros no agotan los soportes: «al menos cuatro pares sin masa» es lo visto, no un teorema. La ventana exhaustiva es exhaustiva en soportes de partida, no en soluciones (hasta 4 arranques, cortada a los 15 minutos).
- Una torsión; cuatro horas.

## Títulos propuestos para el registro (solo propuestas)

- R7630 — C14C91A0588D: exact cubic and quartic couplings (174 and 448), gauge identity to 4e-16, no W → −W symmetry on the lattice (numerical).
- R7631 — C14C91A0588D class 177: zero rule on W to degree 10; W left has 9, 13, 22, 10, 14, 134, 217, 1226 monomials at degrees 3 to 10 (numerical).
- R7632 — Dropping rule I leaves W of C14C91A0588D class 177 unchanged and adds 1493 rows to the mass and Yukawa tensors; B565D9970A05 class 18 control reproduces the second code (numerical).
- R7633 — W of C14C91A0588D class 177 is quasi-homogeneous to degree 9 and not at degree 10, with the complete rules (symbolic).
- R7634 — Certified zeros of the exact W of C14C91A0588D at degrees 7, 8, 9 and 10, with all 18 hidden generators broken at degrees 7 and 10 (numerical).
- R7635 — The generator left unbroken at 17 of 18 degree-7 zeros is a hidden U(1) plus 1.5 T3 of the hidden SU(2); quarks and leptons carry its charge; a vev of the doublet (42,0/1) breaks it (numerical).
- R7636 — At consistent order every certified zero of C14C91A0588D class 177 found (859) has at least four massless extra pairs, although 744 supports with all pairs massive pass the one-term and D-flatness tests; the masses of R7222 and R7532 used terms beyond consistent order (numerical; challenge to R7222, R7532).
- R7637 — C14C91A0588D best degree-10 point: 7 of 13 measured items with 3 chosen numbers; 8 of 13 with five chosen pair masses (numerical).
- R7638 — C14C91A0588D neutrinos: Dirac only with exact Z3, 7e3 eV at best; Z3 charges of the operators opened by an N-type vev and proton safety estimate (symbolic and heuristic).
- R7639 — The two stored degree-7 vacua of class 154 of C14C91A0588D are not reproduced as zeros (numerical).

## Siguiente paso exacto

Decidir si las tres ramas se excluyen. Tomar el soporte de 43 campos con solo (1,0), (3,0), (20,2) apagados (pasa la prueba de un solo término y la D-plana, 0 pares sin masa a valores genéricos) y contar, a grado 8, ecuaciones F independientes contra direcciones libres con (42,0), (42,1), (80,0), (34,0), (47,2), (74,0) y (75,2) todos encendidos: rango del jacobiano de F en un punto D-plano genérico (`chosen_551d_descent.rank`). Si el rango supera las direcciones libres, es una obstrucción de grados de libertad a ese grado y hay que ver si la cuasi-homogeneidad (que vale hasta grado 9) da la relación exacta; si no, resolver con continuación en el vev de (75,2) desde el cero guardado «window degree 10 off [] try 1», encendiendo (42,0) y (42,1) poco a poco, y repetir la cuenta ahí. Después, segundo código sobre los certificados de `data/c14c_chosen_cert_degree10_high1001.json.gz` y `..._window_high1001.json.gz`.

## Cómo repetirlo

Desde `agents/opus-5.5-high/scripts`, con `PYTHONPATH=../../../src:.`: `c14c_chosen_couplings.py quartic`; `a2cubed_alist_walk.py table ../data/a2cubed_alist_ceiling_6.jsonl 23 T.pkl 10 8 8`; `c14c_chosen.py complete`, `exact`, `zeros`, `apply`; `old`, `base`, `greedy`, `climb`, `keep`, `window`, `table`, `hidden`, `nu`, `count`, `descend`, `store`, `check` (uso en la cabecera del guion). Control: `c14c_chosen_control.py`. Las líneas «154» y «177» de los informes viejos son hoy las líneas 0 y 23 del fichero.

# Criterios, escritos y subidos antes de calcular

**Leído antes de escribirlos.** `reports/a2cubed-alist-walk.md` (R7220–R7228), `lr-protected.md` (R7240–R7246), `local-triality-bounds.md`, `vacua-recheck.md` (R7532), `chosen-review.md`, `551d-chosen.md` (rama 551d-chosen @ 4dedf6a1) y `b565-descent.md` (@ 759bc831); guiones `a2cubed_alist_walk.py`, `b565_top_rule_walk.py`, `b565_top_rule_true.py`, `b565_degree9_solve.py`, `chosen_551d_*.py`, `b565_descent_zeros.py`. No se ha lanzado ningún cálculo.

**Entrada.** C14C91A0588D, Z₃ de tipo B + L − 2Y, N neto +3, clase de 46 campos invariantes (líneas 154 y 177 de `a2cubed_alist_ceiling_6.jsonl`), una torsión. Unidad de los vevs 1/√α′ (`aw.MS`). Los cinco vacíos de grado 7 guardados en `a2cubed_alist_vacua.json` son ceros de un W con todos los coeficientes sorteados (módulo de los cúbicos exacto, fase libre).

**1. Coeficientes.** Exactos: los cúbicos y cuárticos que dé `higher_couplings` con la fase de `twist_phase` (programa de `chosen_551d_couplings.py`), con sus controles (dispersión, identidad gauge, un signo cambiado). Se dice cuántos de cuántos entran en W de la clase y cuántos quedan sin valor (estados con oscilador). Regla de ceros (`b565_descent_zeros.py`: regla de imágenes con 0 o 2 campos de torsión, sumas por nivel con 4) sobre los términos de grado ≥ 5 de W y de los tensores, con tope de 25 minutos; es cota inferior de los ceros. Todo lo demás, sorteado (módulo 0,5 a 1,5, fase libre, proyectado sobre los invariantes ocultos), y se dice. W → −W: se busca en la red un automorfismo que cambie el signo de W (`su3_551d_symmetry.py`); se informa sí o no, sin más consecuencia.

**2. Certificado.** Un punto solo se informa como vacío si, en 113 bits (`sharp` + `fine`), V < 10⁻⁵⁰ y cada ecuación F y D queda por debajo de 10⁻⁹ de la suma de los módulos de sus términos. D lleva todos los generadores ocultos neutros. Se guardan con nombres de campo en el formato de `b565_degree9_check.py check`, y `check` (mpmath, otro programa) debe decir SÍ. Masas a orden consistente con W (grado k: masas con ≤ k − 2 vevs, Yukawas con ≤ k − 3); una masa cuenta si pasa de 10⁻¹² y de 10 √V. «Reproducir los vacíos de grado 7»: primero los guardados con su W sorteado (se certifican tal cual); después, con los coeficientes exactos, se resuelve desde ellos; si el punto se mueve se dice cuánto y se certifica el nuevo.

**3. Generador oculto sin romper.** En cada punto certificado: espacio nulo de la matriz T·v con todos los generadores (Cartan y raíces) que actúan sobre los campos encendidos. Se identifica el generador (combinación de Cartan o raíz), y se dan sus cargas en TODO el espectro sin masa del modelo (no solo los invariantes): materia ligera del Modelo Estándar (tres familias, par de Higgs), pares extra, campos ocultos. Se da qué campos apagados lo romperían y si encenderlos es compatible con D = 0 y con las ecuaciones de un solo término.
- *Fallo experimental* solo si alguna partícula ligera del Modelo Estándar lleva carga bajo un vector que queda sin masa (fuerza de largo alcance nueva con acoplo de tamaño gauge) **y** hay un argumento exacto de que ningún vev de la clase lo rompe. Si solo lo llevan estados pesados u ocultos, no es un fallo: se dan las cotas que aplican (radiación extra ΔN_eff de un vector sin masa desacoplado; mezcla cinética Tr(Y·Q_h) sobre los estados con las dos cargas, a un lazo) con las cargas reales. Si un vev lo rompe, se da un punto certificado con él roto, o se dice «no encontrado».

**4. Continuación a grado 8, 9 y 10.** Con el mismo sorteo, grado a grado; al menos tres sorteos de los coeficientes nuevos y seis arranques por sorteo y grado (el punto; el punto con campos apagados encendidos a 10⁻⁵–10⁻³; puntos movidos por el conjunto plano; soportes podados sin ecuaciones de un solo término). Se permite que W se anule por cancelación entre monomios de un mismo invariante oculto (no se exige F = 0 término a término). «Sigue» si hay un cero certificado a grado 10 con todos los pares con masa, rangos (3,3,3) y el H_u del top (peso ≥ 0,9). Si no, se da el mayor grado con un punto así y, para grado 10, el mejor certificado y lo que pierde. Eso es «no encontrado», no «obstruido»; obstruido solo con una ecuación de un solo término (exacto) o una cota de programa entero que cubra todos los soportes.

**5. Las 13 cosas medidas** (lista de `chosen-review`, umbrales de `551d-chosen` sin cambios): 1 grupo y tres familias; 2 cargas enteras; 3 un solo par de Higgs ligero, μ ≤ m_S; 4 y 5 fuerzas, fallo ≤ 0,5 en 1/α (un lazo con el desplazamiento medio de dos lazos, umbrales de cuerda heredados); 6 protón de dimensión 5; 7 protón de dimensión 6 y 4; 8 todos los pares extra con masa (color > 2,5 TeV, sin color > 1 TeV); 9 y_t ≥ 0,4 con peso del H_u del top ≥ 0,9; 10 charm/top ≤ 0,03 y up/top entre 10⁻⁷ y 10⁻³; 11 bottom/top entre 10⁻³ y 0,6 (tan β libre hasta 60); 12 tau/bottom entre 0,1 y 10; 13 neutrino más pesado entre 0,03 y 0,5 eV y ningún otro neutro ligero mezclado por encima de 0,1.
- 6 y 7 pasan por simetría si la Z₃ queda exacta en el punto (ningún campo con carga encendido): se comprueba, no se supone. Si la Z₃ se rompe a propósito (punto 6 de abajo) se calculan.
- El vector oculto sin romper entra en la cosa 1: pasa si ninguna partícula ligera del Modelo Estándar lleva su carga.
- Al menos 100 sorteos de los coeficientes no exactos de los tensores por punto; M = mayor número de cosas que pasan a la vez en al menos el 5 % de los sorteos (y con el 50 %). Lo no calculado no cuenta como pasado.

**6. Neutrinos.** Con la Z₃ exacta solo hay masa de Dirac m = y·174 GeV; pasa si el mayor y de los tres N ligeros está entre 1,7·10⁻¹³ y 2,9·10⁻¹².
- (a) *Regla de selección u orden alto.* Para los N que quedan ligeros en cada punto certificado: orden mínimo (número de vevs encendidos) del acoplo L H_u N con los L y el H_u ligeros, por las reglas completas hasta 8 vevs. Con vevs de tamaño v, un acoplo de orden n vale ~ vⁿ. Se busca en el conjunto plano (el descenso lo lleva en el coste) y por soportes un punto con y ≤ 2,9·10⁻¹². Fallo *experimental* solo si hay un acoplo L H_u N cúbico (sin vevs) de rango tal que ningún conjunto de tres N ligeros lo evita en ningún soporte (argumento de rango exacto); si no, «del punto».
- (b) *Romper la Z₃ a escala alta con un vev elegido* (cuenta 1 en N). Cuenta de cargas exacta: qué operadores abre un vev de carga ±1 (N N, L L H_u H_u, L H_u, Q L d, L L e, u d d, Q Q Q L, u u d e) y con cuántas potencias. Con coeficientes de tamaño uno se da el intervalo del vev que deja el neutrino en 0,03–0,5 eV y el protón por debajo del límite (dimensión 4: producto λ′·λ″; dimensión 5: Q Q Q L y u u d e; dimensión 6 por tripletes). Es heurístico salvo la cuenta de cargas; se dice si se resolvió o no un vacío con ese vev encendido.

**7. Fuerzas.** Dos columnas: (a) con las masas calculadas; (b) con masas de pares elegidas (`chosen_review_forces`): el menor número de masas que deja el fallo ≤ 0,5, lectura libre (cualquier valor) y estricta (hasta diez veces la calculada), m_S libre entre 10³ y 10¹² GeV. Cada masa elegida suma 1 a N.

**8. Descenso conjunto.** Coste = suma, sobre las cosas 3 a 13 que fallen, de la distancia al umbral en décadas (en 1/α para las fuerzas), mediana de sorteos fijos; fuerzas con las masas calculadas en un descenso y con masas elegidas en otro si hay tiempo. Gradiente por diferencias sobre las direcciones planas no gauge, resolviendo otra vez en cada paso; no se acepta un paso que pierda el top, una masa o suba un vev por encima de 0,6. Al menos dos arranques. Cada final se certifica.

**9. Cuenta final.** N = 3 comunes (acoplo de la cuerda, m_S, ajuste electrodébil) + cada masa de par puesta a mano + μ si se cancela + cada dirección plana usada por el descenso (se dan las dos cuentas, con y sin ellas) + el vev que rompe la Z₃ si se usa + cada coeficiente no exacto fijado a un valor especial. Elecciones discretas aparte. M de 13 como en el punto 5. Tabla única con B565D9970A05 clase 18 y 551D40AD725A (sus números se copian de `b565-descent`, `chosen-review` y `551d-chosen`, sin recalcular).

**Naturaleza de cada fallo.** *Experimental*: falla en todo punto certificado y hay un argumento exacto de que no puede pasar. *Matemático*: inconsistencia (no es un cero, vevs > 0,6, ecuación de un solo término). *Del punto*: se mueve por el conjunto plano o depende del soporte. *Del sorteo*: cambia con los coeficientes no exactos. Sin argumento exacto: «del punto, no resuelto».

**Veredicto.** *Candidato*: un punto certificado a grado 10 pasa las 13 en ≥ 5 % de los sorteos. *Abierto*: hay punto certificado, falla algo y nada es experimental ni matemático. *Apartado*: solo por un fallo experimental o matemático demostrado. «No encontrado» no es «imposible».

**Límites conocidos de antemano.** Un código, un autor; coeficientes de grado ≥ 5 sorteados; Kähler canónico; supersimetría rota a mano con m_S; umbrales de cuerda heredados; una torsión; cuatro horas, un proceso, ≤ 2,5 GB.
