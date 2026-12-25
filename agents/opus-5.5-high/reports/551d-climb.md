# 551D40AD725A, carácter 39: subida certificada de grado 7 a 8, 9 y 10 con la regla exacta

Tarea `551d-climb`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7650 a R7659 (solo propuestas). Sin PR.
Los criterios del final se subieron antes de calcular (3b3f9581) y no se han tocado; las desviaciones están en §7.
Código: `scripts/climb_551d.py`, `scripts/climb_551d_nu.py`. Datos: `data/climb_551d_*`. Un proceso, `nice -n 10`, pico por debajo de 1 GB.

## Resultado

**Veredicto: abierto. El punto de grado 7 no sube: hay ceros certificados a grado 8, 9 y 10 (19, 15 y 11, todos con V < 1e-59),
pero ninguno conserva todas las parejas masivas (el mejor deja 3), y el mejor punto certificado de grado 10 pasa 6 de 13 con 5 números
elegidos, con las dos leyes. El "5 elegidos contra 11 reproducidos" sigue valiendo solo para W cortado en grado 7.** No hay ningún fallo
experimental ni matemático demostrado: nada se aparta. «No encontrado» no es «imposible».

Lo que se ha aprendido, de más firme a menos:

1. **Por qué se para en grado 8 (exacto).** Hasta grado 7 el soporte de 38 campos no tiene ningún monomio de W con todos sus campos
   encendidos: W y las ecuaciones F de los campos encendidos se anulan idénticamente y solo cuentan 13 ecuaciones de campos apagados. A
   grado 8 aparecen dos monomios enteramente encendidos, y de 6 monomios salen las 12 ecuaciones de un solo término.
2. **La obstrucción se quita cambiando 3 campos a grado 8, 2 a grado 9 y 1 a grado 10 (exacto, por enumeración).** Para que no haya
   ecuación de un término en los tres grados a la vez hacen falta 3 campos (4 conjuntos, ninguno con punto D-plano) o 4 (31 conjuntos,
   9 con punto D-plano; dos de ellos solo encienden campos y no apagan ninguno).
3. **Pero quitar las ecuaciones de un término no basta.** Los soportes que solo encienden campos tienen 59 ecuaciones F con algún
   término contra 42 campos: sobran 17 ecuaciones, y el resolutor no encuentra cero con todos encendidos (0 de 27 arranques; siempre
   lleva un campo a cero). Los que apagan campos tienen 10 a 16 ecuaciones contra 34 a 36 campos y sí dan ceros, pero pierden parejas.
4. **De 584 soportes limpios en grado 8, 9 y 10, 16 dan masa a todas las parejas en un punto D-plano antes de resolver F (14 con
   y_t ≥ 0,4); al resolver F ninguno la conserva.** Con el soporte fijo, en los 6 probados el ajuste lleva siempre un campo a cero.
5. **Neutrinos con la regla completa, 40 sorteos a 50 dígitos:** en el punto de grado 7 hay exactamente 2 N sin masa (no 3), un tercero
   ligero (2 a 4000 GeV) y un par de estados de 110 a 810 eV: la comprobación 13 falla en 40 de 40. Con los términos N N de 6 y de 7 vevs en ese mismo punto
   (tendencia: no es cero a ese orden) todos los N tienen masa, el par de eV desaparece y el neutrino más pesado queda en 5e-4 a 1,3e-2 eV:
   por debajo de 0,03 eV en 32 de 32 sorteos. Los términos de 7 vevs no lo mueven.

## 1. La obstrucción de grado 8 y cómo se quita

Tabla completa (`RULE_I=exact`): W con 16, 13, 10, 51, 107, 269, 608, 2780 monomios de grado 3 a 10, igual que `rule-i-audit` y que el
segundo código. Sobre el soporte de 38 campos del mejor punto de grado 7 (`data/climb_551d_obstruct.json`):

| grado de corte | monomios enteramente encendidos | ecuaciones F con término (campos encendidos + apagados) | de un solo término |
|---|---|---|---|
| 6 | 0 | 0 + 11 | 0 |
| 7 | 0 | 0 + 13 | 0 |
| 8 | 2 | 10 + 18 | **12** |
| 9 | 16 | 29 + 18 | 4 |
| 10 | 31 | 33 + 20 | 5 |

Las 12 de grado 8 salen de seis monomios:

- A = (3,0)(35,1)(48,0)(61,1)(64,0)(111,0)(113,0)(123,0), entero encendido: único término de (3,0), (61,1), (64,0), (111,0), (113,0), (123,0).
- B = (35,1)²(48,0)²(57,0)²(73,0)², entero encendido: único término de (57,0) y (73,0).
- Cuatro monomios lineales en un campo apagado: (2,0)(4,2)(31,1)(33,1)(54,0)(69,0)(80,0)(91,0) para (4,2); (4,1)(23,4)(48,0)(54,0)(56,0)(69,0)(70,1)(131,0)
  para (23,4); (31,1)(35,1)(48,0)(57,0)(69,0)(73,0)(92,2)(131,0) para (92,2); (4,1)(48,0)(54,0)(56,0)(69,0)(91,0)(115,2)(131,0) para (115,2).

(48,0) está en cinco de los seis y (35,1) en tres: por eso casi todos los arreglos apagan (48,0).

**Cambios mínimos de soporte** (búsqueda por profundización iterativa; es exacta porque toda solución tiene que tocar un campo del
término de la primera ecuación suelta, ese campo mismo, o encender uno apagado):

| sin ecuación de un término hasta grado | campos cambiados (mínimo) | conjuntos mínimos | con rango U(1) 14 y punto D-plano | ejemplos |
|---|---|---|---|---|
| 8 | 3 | 20 | 12 | apagar (2,0), (48,0) y encender (28,1); apagar (33,1), (48,0), (113,0); **encender (23,1), (58,0), (62,0) sin apagar nada** |
| 9 | 2 | 4 | 3 | encender (10,1), (124,0); encender (23,1), (62,0); apagar (33,1), (48,0) |
| 10 | 1 | 1 | 1 | encender (62,0) |
| 8, 9 y 10 a la vez | 3 | 4 | 0 | — |
| 8, 9 y 10 a la vez, 4 campos | 4 | 31 | 9 | encender (23,1), (58,0), (62,0), (101,1); encender (62,0), (101,0), (104,1), (124,0); apagar (33,1), (48,0), (59,2) y encender (28,1) |

Lista completa con la cuenta de cada uno: `data/climb_551d_obstruct.json` y `data/climb_551d_joint.json`.

**Ecuaciones contra direcciones.** Las ecuaciones F de los campos encendidos cumplen 16 identidades (los 16 generadores), y el grupo
complejo quita 16 direcciones: el balance es campos encendidos menos ecuaciones con término.

| soporte | campos | ecuaciones con término (grado 8 / 9 / 10) | balance | ceros hallados |
|---|---|---|---|---|
| el de grado 7, en grado 7 | 38 | 13 | +25 | sí (36 direcciones planas reales contando las de gauge; 22 sin ellas según `551d-chosen`) |
| + (23,1), (58,0), (62,0), (101,1) | 42 | 59 / 61 / 62 | −17 | 0 con todos encendidos |
| + (62,0), (101,0), (104,1), (124,0) | 42 | 55 / 60 / 60 | −13 | 0 con todos encendidos |
| − (33,1), (48,0), (59,2), + (28,1) | 36 | 14 / 15 / 16 | +22 | sí, tras apagar 3 más: 4 parejas sin masa |
| − (33,1), (48,0), (59,2), (113,0) | 34 | 12 / 15 / 16 | +22 | sí: 2 parejas sin masa, y_t = 0 |
| el del intento 128 (37 campos) | 37 | 14 / 37 / 43 | +23 / 0 / −6 | grado 8 sí; a grado 9 y 10 tiene 1 y 2 ecuaciones de un término |

Lectura: todos los ceros certificados que se conocen de este contenido son de soportes sin ningún monomio enteramente encendido
(o casi). Encender campos crea decenas de monomios enteros (41 a grado 8, 178 a grado 10) y el sistema queda sobredeterminado. Eso es
una cuenta, no una prueba: W no es genérico. Estado: la enumeración es exacta para coeficientes no nulos; «0 ceros» es numérico (27
arranques, 12 certificados, todos tras apagar campos: `on_sets`, grado 8).

**Los 60 + 34 ceros guardados con las tablas completas** (20 sorteos por ley, `data/climb_551d_stored.json`; los tensores ganan 1624 términos):

| grado | puntos | parejas sin masa (mediana), número de puntos | con todas masivas en ≥ 90 % de los sorteos |
|---|---|---|---|
| 8 | 60 | 0: 1, 1: 5, 2: 7, 3: 5, 4: 15, 5: 11, 6: 10, 7 o más: 6 | **0** (ley A y ley B) |
| 9 | 34 | 4: 4, 5: 5, 6: 8, 7: 4, 8: 5, 9 o más: 8 | 0 |

**El intento 128, entero.** 37 campos; respecto al punto de grado 7 apaga (57,0), (64,0), (69,0), (113,0) y enciende (0,0), (101,0),
(101,1); a 0,148 de él. Todas las parejas masivas en el 60 % de los sorteos de la ley A y el 55 % de la B (no en el 90 %: no cuenta por
el criterio): la pareja con color más ligera pesa 1,5·10⁶ GeV en la mediana y cruza el umbral de 1e-12. y_t = 0,891 con peso 1,
μ = 1,3·10⁷ GeV. Las 13: **6 de 13 en 200 de 200 sorteos de cada ley** (pasan 1, 2, 3, 8, 9, 12; fallan fuerzas, las dos del protón,
jerarquía up, bottom/top y neutrinos). Es cero certificado del W con que se halló (el guardado, `check` dice SÍ en `rule-i-audit`). Con
los coeficientes de grado 8 de la tabla completa, que son otro sorteo (269 monomios en vez de 263 desplazan los números aleatorios),
Newton desde ese punto deja V = 5e-68 pero residuo relativo de F igual a 1: **no está certificado en este W**. Y su soporte tiene una
ecuación de un término a grado 9 (la de (60,0)) y dos a grado 10: no sube tal cual. Nadie había probado a subir desde él; aquí entra como
arranque de la búsqueda de §2.

## 2. La subida

W: sorteo 1 hasta grado 6, alto 1002 en grado 7 (idéntico al del punto), y el mismo alto 1002 sobre la tabla completa en grados 8 a 10.

- **Desde el punto y los conjuntos de §1** (`on_sets`, grado 8): 27 arranques, 12 certificados, parejas sin masa 2, 4 o 7; ninguno con
  y_t ≥ 0,4 y peso del top > 0.
- **Búsqueda con las masas por delante** (`hunt`, `data/climb_551d_hunt10.jsonl`): 245 puntos de partida (el de grado 7, los 60 + 34
  guardados, los 150 de `chosen_551d_zeros`), 1500 intentos con campos encendidos al azar y poda hasta quedar sin ecuaciones de un
  término en grado 8, 9 y 10. 584 soportes distintos con rango 14 y punto D-plano; parejas sin masa en ese punto, antes de resolver F:
  0 en 16 soportes (14 con y_t ≥ 0,4), 1 en 36, 2 en 46, el resto más. Los 30 mejores, resueltos en grado 8, luego 9, luego 10:

| grado | ceros certificados (V máximo) | parejas sin masa: mínimo, reparto | el mejor |
|---|---|---|---|
| 8 | 19 (9e-60) | **3**; 3 en 9 puntos, 4 en 6, más en 4 | d y dos L sin masa, y_t = 0,891, peso del top 1, a 0,059 del punto de grado 7, μ = 1,2 GeV |
| 9 | 15 (4e-60) | **4**; 4 en 1, 5 en 1, 7 a 10 en 13 | d, L, W3, octeto; y_t = 0,45, peso del top 0 |
| 10 | 11 (3e-62) | **3**; 3 en 1, 5 en 1, 6 a 10 en 9 | L, W3, octeto; 31 campos, y_t = 0,45, peso del top 0, a 0,252 |

- **Con el soporte fijo** (`FIXED=1`, mínimos cuadrados solo en los campos del soporte, 8 arranques cada uno): en los 6 mejores soportes
  probados (todas las parejas masivas en el punto D-plano) no hay cero a grado 8; el ajuste lleva un campo por debajo de 1e-10 cada
  vez. Es decir, en estos soportes F = 0 pide apagar algo. No es una prueba (6 soportes, 8 arranques).
- «Sube a grado k» (cero certificado con todas las parejas masivas, y_t ≥ 0,4 y peso del top ≥ 0,5): **no a grado 8, ni 9, ni 10.**
  No hay argumento exacto de obstrucción más allá del soporte de 38 campos: es «no encontrado».

## 3. Neutrinos con la regla completa

`climb_551d_nu.py`: el punto se resuelve otra vez en 113 bits, los tensores N N y L H_u N se suman en 113 bits y el álgebra se hace con
mpmath a 50 dígitos. N = 66 estados neutros impares menos 6 direcciones comidas = 60. Estados ligeros = valores de Takagi de la matriz
(3 + N sin masa) × (3 + N sin masa) con el balancín sobre los N masivos.

| punto y orden | sorteos (A + B) | N sin masa | N masivo más ligero, GeV (5 %, mediana, 95 %) | tres estados más ligeros, eV (mediana) | estado ligero más pesado, eV | ¿pasa 13? |
|---|---|---|---|---|---|---|
| grado 7, consistente (N N ≤ 5 vevs, L H_u N ≤ 4) | 20 + 20 | **2 en 40 de 40** | A: 1,8 – 98 – 3700; B: 2,1 – 140 – 12 800 | 2e-57; 1e-8; 0,018 (A), 0,006 (B) | **par de 165 – 340 – 429 (A), 112 – 414 – 806 (B)** | 0 de 40 |
| grado 7, N N ≤ 6 vevs (tendencia) | 10 + 10 | 0 | A: 1800 – 19 000 – 150 000 | 7e-10; 3e-5; 1,4e-3 (A), 1,0e-3 (B) | 8e-4 a 4,8e-3 (A); 5e-4 a 3,1e-3 (B) | 0 de 20 |
| grado 7, N N ≤ 7 vevs (tendencia) | 6 + 6 | 0 | A: 2000 – 7400 – 28 000 | 4e-9; 6e-5; 1,5e-3 (A), 1,2e-3 (B) | 6e-4 a 3,2e-3 (A); 6e-4 a 1,3e-2 (B) | 0 de 12 |
| grado 8, intento 128, consistente (≤ 6 vevs) | 5 + 5 | 1 en 10 de 10 | 5e-4 a 0,03 | 9e-11; 2e-9; 1,6e-7 | 1,2e-3 a 3,8e-3 | 0 de 10 |
| grado 10, mejor certificado (N N ≤ 7 vevs: un orden corto) | 5 + 5 | 4 o 5 | 1e-7 a 8e4 | por debajo de 1e-13 | 7e10 o más (un doblete tipo L sin masa entra en la matriz) | 0 de 10 |

- **El estado de 160 a 430 eV sobrevive a orden consistente** (grado 7): es un par casi degenerado, el neutrino ligero que se acopla a
  uno de los dos N exactamente sin masa con Yukawa de unos 2e-9; el otro N sin masa no se acopla (1e-30 eV). Coincide con el segundo
  código (R7743: dos N sin masa, 160 a 430 eV). El «3 N sin masa, Dirac de 47 000 eV» que da ahora el primer código con las tablas
  completas es un artefacto de su umbral absoluto en doble precisión: el tercer N pesa entre 2 y 4000 GeV.
- **Con términos de 6 y de 7 vevs en el mismo punto** (no es cero a grado 8: tendencia): ningún N sin masa, ningún estado por encima de
  0,013 eV, tres neutrinos de Majorana con el más pesado en 5e-4 a 1,3e-2 eV. Confirma la tendencia del segundo código (3e-4 a 9e-3 eV)
  y añade que los términos de 7 vevs no la cambian. Falta un factor 3 a 60 para llegar a 0,03 eV, y la razón entre el segundo y el
  tercero (0,02 a 0,05 en la mediana) queda un factor 4 a 8 por debajo de la medida (0,17).
- En el único cero de grado 8 con las parejas casi todas masivas (intento 128) queda un N sin masa pero sin estado de eV: el más pesado
  de los ligeros está en 1 a 4 meV, otra vez un orden por debajo de la ventana.

Qué números son elegidos aquí: ninguno. Para entrar en la ventana habría que quitar el par de centenares de eV, y eso pide que los dos N
sin masa reciban masa (términos de 6 vevs) en un punto que sea cero a grado 8: no lo hay con todas las parejas masivas.

## 4. Las 13 comprobaciones

200 sorteos por ley (semillas 100 a 299). Ley A: módulos uniformes en 0,5 a 1,5. Ley B: log-uniformes en 1/3 a 3. Fuerzas con octeto y
W3 elegidos, sin y con los umbrales de cuerda del contenido (Δ/k = −6,657, −6,277, −6,820 para color, débil e hipercarga; R7746-R7753,
`local-551d-thresholds` @ 74d77e6b, recibidos durante la tarea). m_S hasta 1e12 GeV, como en los criterios (la rejilla no se ha ampliado).

| comprobación | grado 7, mejor punto (A / B) | grado 8, intento 128 (A / B) | **grado 10, mejor certificado (A / B)** | naturaleza del fallo a grado 10 |
|---|---|---|---|---|
| 1 grupo y tres familias | sí | sí | sí | — |
| 2 cargas enteras | sí | sí | sí | — |
| 3 μ ≤ m_S | 0,93 / 0,815 | 1 / 1 | 1 / 1 (μ = 1,4 TeV) | — |
| 4-5 fuerzas, sin umbrales | 1 / 1 (fallo 0,20 / 0,16) | 0 / 0 | 1 / 1 | — |
| 4-5 fuerzas, con umbrales | 1 / 1 (fallo 0,21 / 0,155) | 0 / 0,02 | 1 / 1 | — |
| 6 protón dimensión 5 | 1 / 0,995 | 0 / 0 | 1 / 1 | — |
| 7 protón dimensión 6 | 0,605 / 0,515 | 0 / 0 | 0 / 0 | del punto |
| 8 parejas extra masivas | 1 / 1 | 1 / 1 (todas por encima de 1e-12 solo en 0,585 / 0,55) | **0 / 0** (L, W3, octeto) | del punto (soporte) |
| 9 top | 1 / 1 (0,891) | 1 / 1 (0,891) | 1 / 1 (0,45; peso del H_u del cúbico 0) | — |
| 10 jerarquía up | 0,94 / 0,80 | 0 / 0 | 0 / 0 | del punto |
| 11 bottom/top | 1 / 1 | 0 / 0 | 0 / 0 | del punto |
| 12 tau/bottom | 0,675 / 0,62 | 1 / 1 | 0 / 0 | del punto |
| 13 neutrinos (50 dígitos) | 0 / 0 | 0 / 0 (5 + 5 sorteos) | 0 / 0 (5 + 5 sorteos) | del punto y del orden |
| **≥ 11 de 13** | **32,5 % / 16,5 %** | 0 | 0 | |
| M en ≥ 5 % y en ≥ 50 % de los sorteos | 11 y 10 / 11 y 10 | 6 y 6 | **6 y 6** | |
| 12 o 13 de 13 | nunca | nunca | nunca | |

- **Mejor punto certificado del grado más alto (10):** `hunt degree 10 of 10 | rank 13`, 31 campos, V = 1,7e-64 en 113 bits, F relativo
  1,7e-27, D relativo 4,7e-32, 16 de 16 generadores rotos, vev mayor 0,301. **N = 5 elegidos (acoplo de cuerdas, m_S, ajuste
  electrodébil, masa del octeto, masa del W3) contra M = 6 reproducidos, en 200 de 200 sorteos con la ley A y con la ley B.** No depende
  del sorteo de las masas: lo que falla es estructural del soporte (rangos).
- **Grado 7 con las tablas completas** (comparación; no es el grado más alto): 5 elegidos contra 11 en el 32,5 % (A) y el 16,5 % (B);
  `551d-chosen` daba 39,5 % y `rule-i-audit` 17 %, el segundo código 34 % y 20 %. Los umbrales de cuerda no cambian ninguna fracción
  (el fallo de las fuerzas pasa de 0,20 a 0,21 con la ley A).
- Ningún fallo es *experimental* (no hay argumento exacto de que no pueda pasar en el conjunto) ni *matemático* (los puntos son ceros
  certificados; vev mayor 0,30). La convergencia de la serie sigue sin demostrar (R7718).
- No se usó descenso por direcciones planas: 0 direcciones contadas. Elecciones discretas: sorteo de W de grado ≥ 5 (1, alto 1002), soporte.

## 5. Estado de cada afirmación (propuestas)

| ID | enunciado | estado |
|---|---|---|
| R7650 | 551D40AD725A character 39: up to degree 7 the 38-field support of the best point has no W monomial with every field on; the 12 single-term F equations of degree 8 come from six monomials, two of them fully on | numerical count, exact for non-zero coefficients |
| R7651 | The smallest change of support that removes every single-term equation is 3 fields at degree 8 (20 sets), 2 at degree 9 (4 sets), 1 at degree 10 (switch on (62,0)); for degrees 8, 9 and 10 together 3 fields (4 sets, none D-flat) or 4 (31 sets, 9 D-flat) | exact enumeration |
| R7652 | Supports that only switch fields on have 55 to 62 F equations with a term against 42 fields; no zero with all of them on was found (27 starts) | numerical; a count, not a proof |
| R7653 | Of the 60 + 34 stored zeros of degree 8 and 9, with the complete tensors only try 128 has every pair massive, in 55 to 60 % of the draws; it passes 6 of 13 and its support has a single-term equation at degree 9 | numerical, 20 and 200 draws per law |
| R7654 | Certified zeros of the complete W at degrees 8, 9 and 10 (19, 15, 11; V < 1e-59) from 584 supports clean at all three degrees; fewest massless pairs 3, 4, 3 | numerical, 113 bits |
| R7655 | 16 of the 584 supports give every pair a mass at a D-flat point before F is solved; none keeps them after solving, and with the support held fixed a field is driven to zero (6 of 6 tried) | numerical |
| R7656 | Neutral fermions of the best degree-7 point with the complete rules at 50 digits: exactly 2 massless N, a third at 2 to 4000 GeV, a pair of states at 110 to 810 eV; check 13 fails in 40 of 40 draws | numerical, 50 digits |
| R7657 | With N N terms of 6 and of 7 vevs at the degree-7 point every N is massive, no eV state is left and the heaviest light neutrino is 5e-4 to 1.3e-2 eV (32 of 32 draws below 0.03 eV); trend only, the point is not a zero at that order | numerical, trend |
| R7658 | Best certified degree-10 point: 5 chosen against 6 of 13 in 200 of 200 draws under both laws, with and without the string thresholds of the content | numerical |
| R7659 | Best degree-7 point with the complete tables and the string thresholds: 5 chosen against 11 of 13 in 32.5 % of draws (moduli 0.5 to 1.5) and 16.5 % (log-uniform 1/3 to 3) | numerical, 200 draws per law |

## 6. Límites

Un código (el primero), un autor. Un solo sorteo de W (1, alto 1002). Coeficientes de grado ≥ 5 sorteados, por monomio en los tensores
(sin las relaciones del grupo oculto entre entradas). Kähler canónico. La búsqueda de soportes es aleatoria y corta (1500 intentos, 30
resueltos); el resolutor apaga campos cuando una ecuación no cierra, y eso sesga hacia soportes pequeños. Las direcciones ligeras de L y
H_u entran en los neutrinos en doble precisión (suelo de unos 1e-5 eV en un acoplo que fuera exactamente cero). La tabla tiene N N hasta
7 vevs: a grado 10 los neutrinos quedan un orden por debajo del consistente.

## 7. Desviaciones de los criterios

1. **Otros sorteos de los grados > 7: no hechos** (se prometían al menos dos). Orden: `climb_551d.py hunt X.pkl OUT.jsonl 10 1500 30 2001`.
2. La tabla es KN = 7 (KN = 8 no terminó en 8 minutos). La tabla con los exactos se comparó con la de `rule-i-audit` solo en las cuentas de W.
3. Los neutrinos en 50 dígitos se hicieron con 20 sorteos por ley solo en el punto de grado 7; en los demás con 5 a 10 (10 s por sorteo).
   La columna 13 de §4 viene de esos sorteos; la cuenta conjunta de 200 usa la del primer código, que también da 0.
4. Las fuerzas se dan sin y con umbrales de cuerda (los criterios decían «sin»; llegaron durante la tarea).
5. Los ceros guardados de grado 8 y 9 no se resolvieron otra vez en el W de la tabla completa (otro sorteo de grado 8): se usan como
   arranques, y sus masas, que no dependen de W, se dan en sus puntos guardados.
6. Puntos guardados con nombres de campo: `data/climb_551d_cert_degree8.json.gz` (2 puntos, 3 parejas sin masa), `…_degree9.json.gz` (1) y
   `…_degree10.json.gz` (2, el mejor y el segundo). `b565_degree9_check.py check` dice SÍ en los cinco. El resto de los 45 ceros está en
   `data/climb_551d_hunt10.jsonl` (vevs en doble precisión, V medido en 113 bits).

## 8. Cómo repetirlo

```
cd agents/opus-5.5-high/scripts; export OPENBLAS_NUM_THREADS=1 PYTHONPATH=../../../src:.
python b565_walk.py table ../data/chosen_551d_class.json 0 T.pkl 10 8 7 6 7     # 4 min
python climb_551d.py exact T.pkl X.pkl
python climb_551d.py obstruct X.pkl obstruct.json 4                             # 3 s
python climb_551d.py joint X.pkl joint.json 5                                   # 20 s
python climb_551d.py stored X.pkl stored.json 20                                # 2 min
python climb_551d.py on_sets X.pkl on8.jsonl 8 joint.json 3                     # 30 s
python climb_551d.py hunt X.pkl hunt10.jsonl 10 1500 30                         # 3 min; FIXED=1 para el soporte fijo
python climb_551d.py checks X.pkl ../data/chosen_551d_cert_degree7_best.json.gz "joint descent" checks7.json 7 200
python climb_551d.py checks X.pkl hunt10.jsonl "hunt degree 10 of 10 high None | rank 13 " checks10.json 10 200
python climb_551d_nu.py nu X.pkl ../data/chosen_551d_cert_degree7_best.json.gz "joint descent" nu7.json 7 20      # 7 min
```
Comprobaciones hechas: estas órdenes y `ruff check` de los dos guiones (pasa). Ni pytest ni Lean.

## 9. Siguiente paso exacto

1. Repetir `hunt` con dos sorteos más de los grados altos y con 20 000 intentos, guardando los soportes con todas las parejas masivas
   en el punto D-plano, y resolverlos con un método que no apague campos: continuación en el coeficiente (W de grado 7 más t veces el
   resto, t de 0 a 1) desde un punto del conjunto plano de grado 7 de ese soporte.
2. Decidir de forma exacta, para cada uno de los 16 soportes buenos, si las ecuaciones de los campos apagados son compatibles: son
   binomios o trinomios en los vevs, y su compatibilidad es un problema lineal en los logaritmos cuando son binomios.
3. Los neutrinos solo merecen otra vuelta cuando haya un cero de grado 8 con todas las parejas masivas.

---

## Criterios fijados antes de calcular

**Leído antes de escribirlos.** `reports/551d-chosen.md`, `reports/local-551d-second.md` (con su anexo), `reports/rule-i-audit.md`,
los guiones `chosen_551d_descent.py`, `chosen_551d_solve.py`, `rule_i_audit_551d.py`, `b565_walk.py` (tabla y neutrinos). No se ha lanzado
ningún cálculo. Base: `origin/model/opus-5.5-high` @ 04e16d1d, `RULE_I=exact` (valor por defecto).

**Punto de partida.** «seed 1 start 1 | joint descent» de `data/chosen_551d_cert_degree7_best.json.gz` (38 campos, W cortado en grado 7,
sorteo 1, alto 1002) y los 60 + 34 ceros de `data/rule_i_audit_551d_cert_degree8.json.gz` y `…_degree9.json.gz`.

**Tablas.** `b565_walk.py table data/chosen_551d_class.json 0 T.pkl 10 8 7 6 KN` con la regla exacta y luego `b565_top_rule_walk.exact`
(cúbicos y cuárticos exactos). KN = 8 si cabe en 2,5 GB y 30 minutos; si no, 7 o 6, y se dice hasta qué grado quedan entonces a orden
consistente los neutrinos. Se compara con la tabla `complete` de `rule-i-audit` (mismos monomios de W: 16, 13, 10, 51, 107, 269, 608, 2780).
Si el sorteo de la tabla nueva no reproduce los coeficientes guardados (más monomios cambian el orden de los números aleatorios), los
coeficientes de W se toman del certificado y solo los monomios nuevos reciben un sorteo propio, y se dice.

**Certificado.** Como en `551d-chosen`: 113 bits (`sharp` y `fine`), V < 1e-50, cada ecuación F y D por debajo de 1e-9 de la suma de los
módulos de sus términos, los 16 generadores (14 U(1) y la raíz oculta guardada) rotos. Mayor vev ≤ 0,6. Lo que no lo cumpla se llama
«sin certificar» y no entra en ninguna cuenta. Además cada punto que se informe se guarda con nombres de campo y se pasa por `check`
(el del guion `b565_degree9_check.py`; si dice NO por pasar Q y ξ a doble precisión, se usa una lectura con todos los dígitos y se dice).

**Orden consistente.** A grado k: masas con ≤ k − 2 vevs, Yukawas con ≤ k − 3, cuatro campos con ≤ k − 4. Una masa de par cuenta si pasa
de 1e-12 (unidades de cuerda) y de 10 √V. «Con cancelación en grupos»: un par cuenta como masivo si el valor singular de la matriz completa
de su tipo pasa el umbral, aunque cada término suelto se cancele con otros; no se exige que un solo término dé la masa.

**1. La obstrucción de grado 8.** (a) Para cada una de las 12 ecuaciones de un solo término: el monomio y qué campos lo forman. (b) Por
enumeración exacta sobre la tabla completa: los cambios mínimos de soporte (número de campos apagados y/o encendidos respecto a los 38)
tras los cuales no queda ninguna ecuación F con un solo término hasta grado 8, y lo mismo hasta 9 y hasta 10. «Mínimo» = menor número de
campos cambiados; se dan todos los de ese tamaño si son ≤ 50, si no el número y una muestra. Si la enumeración completa no cabe (más de
10 minutos), se da el menor encontrado por búsqueda voraz con muchos arranques y se llama «menor encontrado», no «mínimo». (c) Para cada
soporte mínimo: ecuaciones F con algún término (por campo, complejas) contra direcciones (campos encendidos, complejos) menos los 16
generadores; si la matriz D admite punto plano con todo roto; rango genérico de las masas de pares a orden consistente en un punto D-plano
al azar (¿puede dar todas las masas?). Una cuenta de ecuaciones contra direcciones es una cuenta, no una prueba de existencia. (d) Los 60 + 34
ceros guardados: masas a orden consistente con las tablas completas (tensores incluidos), 20 sorteos por ley; «todas las parejas masivas»
si lo son en ≥ 90 % de los sorteos de las dos leyes. El intento 128 se mira entero: V a 113 bits, `check`, las 13 comprobaciones.

**2. Subida.** Mismo W (sorteo 1, alto 1002) a grado 8, luego 9, luego 10. Arranques por grado, al menos: el punto, el punto con campos
apagados encendidos, los soportes mínimos de 1(b) con punto D-plano cercano (≥ 20), y los ceros guardados del grado anterior o del mismo
grado. Además al menos dos sorteos más de los grados > 7 (altos distintos conservando los grados ≤ 7 del sorteo 1002) para ver si el
resultado depende del sorteo de los grados nuevos. «Sube a grado k» = existe un cero certificado a grado k con todas las parejas masivas a
orden consistente y y_t ≥ 0,4 con peso del top ≥ 0,5. Se da la distancia (mayor cambio de |vev|) al punto de grado 7 y cuántos campos cambian.
Si a un grado no aparece ninguno, se informa el mejor (menos parejas sin masa) y eso es «no encontrado», no «imposible». «Obstruido» solo
con un argumento exacto (ecuación de un término en todo soporte de una familia enumerada entera, o rango genérico insuficiente con masas
libres), y vale solo para la familia enumerada.

**3. Neutrinos.** En cada punto certificado que se informe, a su orden consistente (N N con ≤ k − 2 vevs, L H_u N con ≤ k − 3): matriz de
Majorana de los N impares menos las direcciones comidas por los vectores ocultos impares, en mpmath con 40 dígitos; un N «sin masa» si su
valor singular es < 1e-25 del mayor. Balancín (seesaw) con los N masivos; estado de Dirac con los N exactamente sin masa. Se dan: número
de N sin masa, el N más ligero, las tres masas ligeras, el estado de Dirac si lo hay (¿sobrevive el de 160–430 eV?). Pasa la comprobación
13 si el más pesado de los tres está entre 0,03 y 0,5 eV y no queda ningún estado neutro por encima de 0,5 eV que se mezcle con ellos.
20 sorteos por ley en 40 dígitos; el resto de los sorteos en doble precisión con umbral relativo 1e-13 del mayor, comprobado contra los 20.
«Números elegidos» para los neutrinos: cada coeficiente o vev que haya que fijar fuera de su ley o por descenso para entrar en la ventana.
También, como tendencia y marcado como tal, los términos de 6 y 7 vevs evaluados en el punto de grado 7 (no es cero a grado 8).

**4. Las 13 comprobaciones.** La lista y los umbrales de `551d-chosen` sin cambios (grupo y familias; cargas enteras; μ ≤ m_S; dos de
fuerzas con fallo ≤ 0,5 en 1/α; protón dimensión 5 y 6; parejas extra masivas; y_t ≥ 0,4; jerarquía up; bottom/top; tau/bottom entre 0,1 y
10; neutrinos), en el mejor punto certificado del grado más alto alcanzado («mejor» = más comprobaciones pasadas en la mediana, luego menor
coste de `chosen_551d_descent.cost`). 200 sorteos (semillas 100 a 299) con cada ley: **A** módulos uniformes en 0,5–1,5, **B** módulos
log-uniformes en 1/3–3; fase libre en las dos; cúbicos y cuárticos exactos. Se da, por ley: fracción por comprobación; fracción con ≥ 11,
≥ 12 y 13 de 13; M = mayor número que pasa a la vez en ≥ 5 % de los sorteos y en ≥ 50 %. La comprobación 13 se juzga con la cuenta de
neutrinos de §3 (umbral relativo), no con el umbral absoluto antiguo. Fuerzas: sin umbrales de cuerda (los calcula otro hilo), con las
masas del octeto y del W3 elegidas; se dice.
**N elegidos:** 3 comunes (acoplo de cuerdas, m_S, ajuste electrodébil) + cada masa de par puesta a mano + μ si se cancela + cada coeficiente
fijado fuera de su ley; aparte, sin sumar, las direcciones planas reales usadas si se hace descenso, y las elecciones discretas (sorteo de W
de grado ≥ 5, soporte). **Naturaleza de cada fallo:** *experimental* (falla en todo punto certificado alcanzado y hay argumento exacto de que
no puede pasar en el conjunto), *matemático* (no es cero, serie fuera de control con vevs > 0,6, ecuación de un término), *del punto* (se mueve
por el conjunto plano o cambia con el soporte), *del sorteo* (pasa en entre el 5 % y el 95 % de los sorteos de alguna de las dos leyes).
**Dependencia del sorteo:** además de las dos leyes, la cuenta en los otros sorteos de los grados altos si hay puntos certificados allí.

**Veredicto.** *Candidato*: un punto certificado del grado más alto alcanzado (≥ 8) pasa las 13 en ≥ 5 % de los sorteos de la ley A y de la B
(pide segundo código). *Abierto*: hay punto certificado, falla alguna y ningún fallo es experimental ni matemático. *Apartado*: solo con un
fallo experimental o matemático demostrado. Los números elegidos no apartan nada: solo se cuentan. «No encontrado» no es «imposible».

**Límites conocidos de antemano.** Un código (el primero), un autor; coeficientes de grado ≥ 5 sorteados; Kähler canónico; sin umbrales de
cuerda; supersimetría rota a mano con m_S; la convergencia de la serie no está demostrada (R7718). Un proceso, `nice -n 10`, ≤ 2,5 GB.
Presupuesto: cuatro horas; lo que no quepa se dice con la orden exacta.
