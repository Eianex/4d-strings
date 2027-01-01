# build-point20: un punto de D20 con fuerzas y familias a la vez

1. **Qué se ha construido.** Un punto de 10:0 (D20), que llamo P28: 28 escalares encendidos y dos que rompen SU(4). Cumple D = 0 y F = 0, deja solo nuestras fuerzas y SU(8), y tiene un solo quark pesado, V_tb = 1, el neutrino mayor en decenas de eV y el protón a salvo por el camino de SU(4).
2. **Qué cambia.** D20 de orden tres *no está cerrada*: P28 pasa donde build-nu20 no encontraba ninguno. No es todavía nuestro mundo. Las fuerzas fallan por 0,50 a 0,60, justo en el límite, y el strange y el down salen 250 a 1600 veces ligeros.
3. **Nuevo:** P28; que F = 0 mata a los puntos con mejores fuerzas de 10:0 y deja vivos los 20 de 11:0; que la anomalía ata el número de quarks nuevos. **Comprobación:** la anomalía igual en todas las fuerzas y la regla común de masas.

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026 y 1 de enero de 2027. IDs R18310 a R18329, solo propuestas. Un autor, sin lector. Salidas: `data/build_point20.txt`. Código: `scripts/build_point20.py`.

---

## Página para el propietario

**Paso 1. Qué buscamos.** En esta cuerda hay cientos de campos escalares, parecidos al Higgs. Unos se encienden (toman un valor fijo en el vacío) y otros no. Elegir cuáles es elegir qué partículas pesan y qué fuerzas quedan. Buscamos una elección en la que salgan bien las fuerzas *y* las familias.

**Paso 2. Una regla con tres valores.** Los campos encendidos dejan viva una carga que solo vale 0, 1 o 2. En cada choque las cargas suman 0, 3, 6… Así sabemos qué masas están permitidas sin calcular ningún tamaño.

**Paso 3. El Higgs tiene que llevar 0.** El quark up usa el Higgs, y el down usa su conjugado, que lleva la carga opuesta. Para que los dos reciban masa, la carga y su opuesta tienen que ser iguales. De 0, 1 y 2, solo el 0 cumple eso. *En P28 hay un solo campo que lo cumpla y dé masa al top.* No he tenido que elegirlo.

**Paso 4. Las fuerzas piden quarks nuevos.** Las tres fuerzas cambian con la energía y deben coincidir en un punto. Con solo las partículas que conocemos, aquí fallan siempre, y por casi lo mismo: 5. El aprobado está en 0,5. Con tres, cuatro o cinco quarks nuevos, primos pesados del down, el fallo puede bajar de 0,5.

**Paso 5. El vacío no puede costar energía.** Encender campos cuesta energía salvo que se cumplan dos condiciones, D = 0 y F = 0. La segunda no la miraba nadie; lo ha visto otra línea, build-pot20. Mi mejor punto de ayer no la cumplía: fuerzas con fallo 0,2 y nueve masas, pero no era un vacío. Lo he apartado.

**Paso 6. Lo que queda al exigir las dos.** De 92 conjuntos de 10:0 pasan 70. De 20 de 11:0 pasan los 20. El mejor en conjunto es P28. Comparo cada masa con la del top:

| partícula | sale en P28 | medido, llevado a esa energía |
|---|---|---|
| top | 1 | 1 |
| charm | 0,0004 | 0,0035 |
| up | 0,000004 | 0,000006 |
| bottom | 0,00006 | 0,014 |
| strange | 0,0000002 | 0,0003 |
| down | 0,00000005 | 0,00001 |
| tau | 0,0004 | 0,02 |
| muon | 0,0003 | 0,0012 |
| electrón | 0,0000004 | 0,000006 |

- *Bien:* un solo quark muy pesado; el up y el muon, cerca; el top va con el bottom, como en la naturaleza.
- *Mal:* los quarks tipo down salen demasiado ligeros, entre 250 y 1600 veces.
- *El bottom y el tau* suben a su sitio si el Higgs lleva una pizca de otro campo. Eso sería elegir un número, y no lo cuento como acierto.

**Paso 7. Por qué el strange y el down salen tan ligeros.** Los quarks nuevos y el down se parecen mucho: tienen la misma carga y el mismo color. En P28 se intercambian: el que queda ligero es el primo, que apenas toca el Higgs. *La página escrita a mano antes de calcular ya avisaba de este choque.*

**Paso 8. Qué viene ahora.** Buscar, entre los vacíos hermanos de P28, uno donde el ligero sea el down de verdad. Son pocos conjuntos y ya están en la lista.

---

## 1. Correcciones a la sección A, abiertas

La sección A se subió antes de filtrar y queda como estaba. Tres cosas de ella no eran exactas.

**A3, la suma.** Olvidé los dos campos (1,1,2;8̄), que sienten SU(2)_R y SU(8). La suma completa es:

    SU(4):    Σ q(F) + Σ q(Fᶜ) + Σ q(S6)
    SU(2)_L:  2 Σ q(F) + Σ q(H)
    SU(2)_R:  2 Σ q(Fᶜ) + Σ q(H) + Σ q(ochos)
    SU(8):    Σ q(ochos)
    las cuatro valen A, módulo 3

Con (a) queda **Σ q(F) = A, Σ q(S6) = A, Σ q(H sin pareja) = −A**. Lo de "la suma de las tres familias es 0" vale solo si A = 0. Lo que sí queda: con A = 0, n6 es 0, 3, 6…; con A distinta de 0, n6 no puede ser 0. `symbolic`. La igualdad de las cuatro sumas se ha comprobado en los 30 generadores de 10:0, 9:0 y 11:0. `numerical`

**A4(f), "(a) implica (f)".** Falso en tamaño. La carga no prohíbe la mezcla: la retrasa. Ver el apartado 6.

**Faltaba una condición entera.** La sección A no miraba F = 0. Lo ha visto build-pot20. Ver el apartado 4.

**A2, "nueve masas sin v".** La carga dice qué está permitido, no cuánto. En 11:0 hay puntos permitidos cuya tercera familia sale 10⁻⁸ por los lazos y las potencias de x. Aquí doy siempre los tamaños.

## 2. Parte 1: el punto de 48 campos

La matriz de u difiere de la de build-loop20 en cuatro entradas (65–410, 65–427, 98–427, 122–427). Son productos de dos campos que rompen y tres grandes, que su lista cortaba en dos. Con todos, a x = 0,6, el fallo es 0,73. build-loop20 lo acepta (de2a519e). `numerical`

**Regla común.** Árbol: campos de una sola mano, todos los productos hasta seis escalares; el compañero de una fuerza separada toma un conjugado, una vez. Un lazo: cualquier producto, por 0,0023. En las fuerzas, los escalares van con su masa de un lazo.

## 3. Parte 3: cuántos quedan

Son las 29524 reglas de orden tres de cada contenido (la mitad de 3¹⁰ − 1). Las cifras de (a), (b) y (c) son reglas; desde "con los que rompen", conjuntos de escalares.

| condición | 10:0 | 9:0 | 11:0 |
|---|---|---|---|
| todas | 29524 | 29524 | 29524 |
| (a) tres familias casadas, Higgs con carga 0 | 4279 | 4576 | 4333 |
| (b) top a primer orden con ese Higgs | 3280 | 4171 | 4279 |
| (c) D = 0 con algo encendido | 3258 | 4100 | 4244 |
| (c) rompe con espejo y solo quedan nuestras fuerzas | 1432 | 1962 | 2139 |
| (a) con los que rompen | 638 | 547 | 550 |
| (d) y (e), fallo menor que 0,5 en el primer cálculo | **0** | 9 | 20 combinaciones |

`numerical`

- **Azar.** Con cargas al azar para los mismos campos, (a) la cumplen 4442 reglas. Salen 4279, 4576 y 4333: **la condición (a) se cumple lo que toca por azar**. No es un acierto de D20.
- **La que más mata es (e).** Por número n6 de (6,1,1) que quedan ligeros, el mejor fallo del primer cálculo (x = 1, contando cada elección de los que rompen):

| n6 | 10:0 | 9:0 | 11:0 |
|---|---|---|---|
| 0 | 5,02 (2588 combinaciones) | 4,84 (2483) | 4,47 (2606) |
| 2 | 5,03 | 3,30 | 2,86 |
| 3 | 6,61 | **0,35** | no hay |
| 4 | 4,44 | 4,26 | **0,41** |
| 5 | 4,57 | 0,92 | no hay |

Con n6 = 0 casi todas las combinaciones dan el mismo número dentro de cada contenido. Queda el mismo contenido ligero y ningún campo elegido lo cambia. Con el espectro exacto sale 5,4 a 5,5 en los casos mirados (10:0 y 9:0, x = 0,6 y 1). **Las fuerzas exigen quarks nuevos, y la carga los cuenta.** `numerical` sobre dos pasos de una estimación a un lazo.

**El menor fallo con las nueve masas en sentido estricto:** 11:0, con fallo 0,06 a 0,24 a x = 0,6. Pero su tercera familia es inútil: up 10⁻⁸ a 10⁻⁷, down 10⁻⁹ a 10⁻⁸. En 9:0 es la familia de D9: 0,60 a x = 1 y 0,92 a 1,16 a x = 0,6.

**Condición más suave.** El filtro (b) pedía el top con cero escalares grandes. Como una potencia de x cuesta poco, repetí todas las reglas pidiendo dos familias sin v, la tercera con una v como mucho y cualquier top. Quedan 92, 58 y 60 reglas. De ahí salen todos los puntos de 10:0 que siguen.

**9:0** se queda como está: lo sigue build-nine.

## 4. F = 0 y D = 0 a la vez

Uso el potencial de build-pot20 (5a1266a6). Dentro de cada conjunto de escalares grandes busco, desde ocho comienzos al azar, puntos con D y F cero; me quedo con el que rompe más cargas. Hace falta romper 22 de 22 para que no sobre ninguna fuerza. Orden `ff`. `numerical`

| Conjunto | Encendidos | Con D = F = 0 | ¿Solo nuestras fuerzas y SU(8)? | Fallo de las fuerzas a x = 0,6 / 0,45 |
|---|---|---|---|---|
| 10:0, tipo N43 | 43 | 4 | **no**: rompe 16 de 22 | — |
| 10:0, tipo N46 | 46 | 30 | **no**: 21 de 22, sobra una U(1) | con 2 TeV de suelo, ninguna solución |
| 10:0, n6 = 3 | 40, 41, 43 | 22 a 27 | sí | 3,1 a 10 |
| 10:0 | 38 | 30 | sí | **0,48** / 0,58 |
| 10:0 | 40 | 38 | sí | 0,97 / 1,30 |
| 10:0 | 42 | 17 a 23 | **no**: 21 de 22 | — |
| 10:0 | 44 | 36 a 40 | sí | 0,69 a 0,87 / 0,81 a 0,99 |
| **10:0, P28** | 44 | **28** | **sí** | 0,60 / **0,50** |
| 11:0 | 32 | 28 | sí | 0,33 / 0,22 |
| 11:0 | 37 | 30 o 32 | sí | 0,19 / 0,27 |
| 11:0 | 46 | 41 | sí | **0,06 a 0,10** / 0,14 a 0,23 |

- **Recuento.** 10:0: 70 de 92 conjuntos tienen un punto limpio sin fuerzas de más. 11:0: 20 de 20. En cuatro de los de 11:0 (32 campos) no hay ningún producto de tres encendido.
- **F = 0 mata los mejores de 10:0.** Mi punto N46c, con 30 campos y fallo 0,21, tiene 6 productos de tres con los tres campos encendidos; N43c tiene 4. *No son vacíos.*
- **Lo que no asegura la búsqueda.** Ocho comienzos por conjunto. Que no aparezca un cero no demuestra que no lo haya.
- **11:0 no tiene masas de un lazo para sus escalares.** Las cifras de la tabla las toman como cero. Si tomo prestadas las de 9:0 o 10:0, el de 41 pasa a 0,51 a 0,72, el de 30 a 0,40 a 0,68 y el de 28 a 0,87 a 1,10. *El 0,06 no se puede presumir todavía.*

## 5. El punto P28 (10:0)

**Encendidos:** 13, 41, 57, 110, 460, 493, 569, 571, 572, 589, 593, 598, 600, 604, 609, 613, 626, 628, 633, 637, 639, 644, 663, 671, 675, 676, 679, 696. **Rompen:** 615 y 667. **Higgs:** 327.

- **D y F:** 10⁻¹⁷ en la búsqueda. Los valores φ² van de 0,6 % a 13 % de la suma. No queda ninguna U(1); 64 raíces, las 8 nuestras y las 56 de SU(8). `numerical`
- **Cargas.** F (0,0,2,2), su conjugada 2; Fᶜ (0,2,1,1,2), sus conjugadas 1 y 1; S6 (2,2,0,2,2,2,2); los que rompen, 1 y 1. De los 14 Higgs solo 327 y 562 llevan carga 0, y solo 327 da masa a los up por su mano. Cumple la condición de familias en su forma suave: dos familias sin v y la tercera con una v. *No* cumple (a) al pie de la letra.
- **Fuerzas.** x = 0,45: fallo 0,50, M_R = 3,2 · 10¹³ GeV. x = 0,6: 0,60 y 4 · 10¹³. *En el límite, no dentro.*
- **Quarks nuevos.** Cuatro tipo down entre 5 · 10⁵ y 2 · 10⁶ GeV a x = 0,6 (unos 10⁵ a x = 0,45), y un quinto hacia 10⁹. Ninguno al alcance de un acelerador. Viven menos de 10⁻¹⁴ s. `heuristic`
- **Masas** (x = 0,6, Higgs 327 solo, mediana de ocho tiradas, sobre el top): up 4e-4, 4e-6; down 6e-5, 2e-7, 5e-8; leptones 4e-4, 3e-4, 4e-7. Top 0,8. Tres de ocho dentro de un factor 10; la peor, 10^3,2. Con la parte de 562 del tamaño x³: bottom 0,05, tau 0,2. `numerical` con coeficientes al azar
- **Mezclas.** V_tb = 1,0 en las ocho tiradas. V_cs = 0,66 (0,1 a 0,9) y V_us = 0,75 (0,4 a 1): demasiado grandes. Los down que se mezclan son casi iguales entre sí.
- **Por qué fallan strange y down.** El d derecho ligero es S6 en un 100 % en dos de los tres. Es el choque 2 de A5: S6 · Fᶜ · v da masa al Fᶜ y deja ligero al S6. *Faltaba en mi filtro.*
- **(g) Neutrino mayor:** mediana 20 a 30 eV, entre 0,1 y 2000 según las tiradas y M_R; el segundo, hacia 1 eV. Con el código de build-nu20. Datos: 0,05 y 0,009 eV. Pasa el corte de 1000 eV; falla por unas 400 veces. `numerical`
- **(f) Protón:** por los vectores de SU(4), más de 10⁴⁶ años. Límite 5,9 · 10³³ (arXiv:1408.1195). Pasa. Los caminos por escalares con color no están contados. `heuristic`
- **¿Se sostiene solo?** No: la media de las masas de un lazo es +0,037. Por la regla de build-pot20, los campos se apagarían.

**La condición (g) en los otros puntos** (neutrino mayor, mediana):

| Punto | Fuerzas | Higgs | eV |
|---|---|---|---|
| **P28** | 0,50 / 0,60 | 327 | **20 a 30** |
| N46c, sin F = 0 | 0,21 | 327 / 246 | 5 / 0,5 |
| N43c, sin F = 0 | 0,18 | 327 | 2 · 10⁶ |
| 10:0, 30 campos limpios | 0,48 | 373 / 327 | 0,001 / 2 · 10⁷ |
| 11:0, 41 campos | 0,10 | 187 / 457 | 10⁴ / 2 · 10⁸ |
| 11:0, 28 campos | 0,33 | 457 / 164 | 2000 / 4 · 10⁴ |
| 11:0, 30 campos | 0,19 | 164 / 457 | 2 · 10⁵ |

*Corrige el alcance de R18228:* en orden tres de 10:0 sí hay puntos con fuerzas de 0,5 a 0,6, top y neutrino por debajo de 1000 eV. Su lista venía de un primer pase con productos cortados.

- El de 30 campos con el Higgs 373 tiene el neutrino ligero, pero pierde el segundo up (10⁻¹³) y el down.
- **11:0** junta las fuerzas mejor que nadie, pero el segundo up sale pesado (0,02 a 0,7), el down 200 o más veces ligero, y el neutrino no pasa. El protón sí: 10³⁶ a 10³⁸ años.

## 6. N46c: qué enseña, aunque no sea un vacío

30 escalares de 10:0, rompen 548 y 667, Higgs 327, x = 0,6, v = 5 · 10⁻⁶. Cargas F (1,1,1), Fᶜ (2,2,2), S6 (1,1,1), A = 0, n6 = 3: cumple (a) al pie de la letra.

- D = 0 en todas las direcciones, fallo 0,21 (el código de build-nu20 da 0,11 con suelo de 1 TeV), M_R = 2,5 · 10¹² GeV.
- Nueve masas a un factor 25 como mucho: up 3,5e-4, 6,5e-5; down 1,5e-3, 3,3e-4, 1,1e-4; leptones 1,5e-3, 3,3e-4, 1,4e-4. *Es el mejor dibujo de las nueve, y F lo tira.*
- V_tb = 0,1. Protón 10³⁰ a 10³³ años en la mayoría de las ocho tiradas: **excluido** en esta estimación. Tres quarks nuevos puestos en el suelo de 2 TeV, que es una condición y no una predicción. ATLAS excluye un B singlete por debajo de 1,22 TeV (arXiv:1808.02343).

**El protón y la regla de tres valores** (`symbolic`). Sea b la carga de los dos que rompen; los conjugados llevan −b.

    masa de S6:   S6 · S6 · v · v                 →  2 s + 2 b = 0, o sea b = −s
    la mezcla:    S6 · Fᶜ · (número impar de v)   →  s + f + m b = 0, con m impar

Un número impar puede dejar resto 0, 1 o 2 al dividir por 3. Por eso *la regla de orden tres nunca prohíbe la mezcla*; solo la retrasa. Un signo sí la prohíbe: F y Fᶜ impares; S6, H y los que rompen, pares. Deja pasar F · Fᶜ · H, S6 · S6 · v · v y Fᶜ · Fᶜ · v · v, y corta S6 · Fᶜ · v. También arreglaría el strange y el down de P28. *No he mirado si la cuerda tiene ese signo*, y los quarks nuevos tendrían que morir por otro lado.

## 7. Límites

1. Productos hasta seis escalares; el lazo es un factor fijo, 0,0023; los números de orden uno son al azar.
2. Fuerzas y masas con el mismo x para todos los encendidos. En un cero de D y F los valores son distintos: en P28, φ² cambia hasta 20 veces. *Falta contarlas con los valores de verdad.*
3. Elegido a mano: qué se enciende, x y el suelo de 2 TeV. Calculado: M_R y v, cargas, espectro, n6, matrices, y cuál es el Higgs sin carga. Que ese Higgs sea ligero no está deducido.
4. De cada conjunto he mirado un solo cero, el que rompe más y tiene más campos. Los otros (hasta ocho por conjunto) están sin mirar.
5. 11:0, sin masas de un lazo de los escalares.
6. El primer cálculo de las fuerzas es a x = 1 y sin escalones internos de SU(4). Solo ordena. Los mejores de 10:0 se eligieron con él.
7. 9:0 pasa a build-nine; aquí queda solo su recuento.
8. SU(8) entera. No he mirado Sp(8) con S en P28.
9. Frase de la lista que rompe: *supersimetría en el espacio-tiempo*.
10. No se ha ejecutado ninguna prueba general ni Lean. Comprobaciones: cargas rápidas contra la red exacta, 226 de 226 en 20 puntos; fuerzas de N46c con dos códigos.

## 8. Títulos propuestos para el registro

- **R18310** En D20, 9:0 y 11:0 las sumas de cargas de SU(4), SU(2)_L, SU(2)_R y SU(8) coinciden módulo 3 en los 30 generadores. `numerical`
- **R18311** Con regla de orden tres y un Higgs, nueve masas sin v piden q(H) = 0, y entonces Σ q(S6) = Σ q(F) = A. Con A = 0, los (6,1,1) sin pareja son 0, 3, 6… `symbolic`
- **R18312** La condición (a) la cumplen 4279, 4576 y 4333 reglas de 29524; al azar, 4442. `numerical`
- **R18313** Sin (6,1,1) ligeros, ninguna combinación que pasa (a) a (c) baja de 4,47 en las fuerzas. `numerical`
- **R18314** Con D = F = 0, 70 de 92 conjuntos de 10:0 y 20 de 20 de 11:0 dejan solo nuestras fuerzas y SU(8); los 8 de tipo N43, los 4 de 46 y los 8 de 42, no (más 2 de 40). `numerical`, búsqueda al azar
- **R18315** P28 de 10:0: 28 escalares, D = F = 0, fuerzas 0,50 a 0,60, un top, V_tb = 1, neutrino mayor de decenas de eV. `numerical`
- **R18316** En P28 el strange y el down salen 250 a 1600 veces ligeros porque su parte derecha es de (6,1,1). `numerical`
- **R18317** Un resto de orden tres que da masa a los (6,1,1) con dos v permite siempre su mezcla con Fᶜ; un signo la prohíbe. `symbolic`
- **R18318** 11:0 tiene puntos con D = F = 0 y 41 campos, con fallo 0,06 a 0,10 sin contar las masas de sus escalares, y 0,51 a 0,72 con las de sus gemelas. `numerical`
- **R18319** N46c (10:0) cumple D = 0, fallo 0,21 y nueve masas a un factor 25, pero F no es cero y el protón dura 10³⁰ a 10³³ años. `numerical` y `heuristic`
- R18228 debe llevar la nota de R18315. R18320 a R18329 quedan libres.

**Para el mapa.** 10:0, P28 · candidato · D = F = 0, fuerzas 0,50, V_tb = 1; fallan strange, down y el tamaño del neutrino. 10:0, N46c · apartado · F no es cero. 11:0, 41 campos · en reserva · las mejores fuerzas; segundo up y neutrino mal.

## 9. Siguiente paso exacto

P28 sale de los conjuntos de 44 campos (sumas 23350, 23353, 23355 y 23358). Cada uno tiene de 5 a 8 ceros de D y F, y solo he mirado uno. Para cada cero: contar, con las cargas, si los tres d ligeros son de Fᶜ; es una cuenta de segundos. A los que pasen, fuerzas y masas con los valores de verdad en lugar de un x común. Si ninguno pasa, buscar en 10:0 el signo del apartado 6. Aparte, las masas de un lazo de los escalares de 11:0, que deciden si su 0,06 es real.

---

## A. A mano: las condiciones como cargas

Notación. q es la carga de orden tres (0, 1 o 2) que dejan los campos encendidos; ellos llevan q = 0. F = (4,2,1) lleva Q y L. Fᶜ = (4̄,1,2) lleva u, d, e y ν. H = (1,2,2) es el Higgs. S6 = (6,1,1) lleva una pareja de quarks tipo d. Los que rompen SU(4) son del tipo (4,1,2), y cada uno cuesta v.

### A1. La regla común de las masas

- *Árbol:* solo campos, nunca conjugados, con todos los productos hasta seis escalares. Excepción: el compañero de una fuerza separada toma un conjugado, una vez.
- *Un lazo:* cualquier producto, con conjugados, multiplicado por 0,0023.
- Los escalares cuentan en las fuerzas con su masa de un lazo.
- **La carga q manda sobre los dos.** Un conjugado de un campo encendido también lleva q = 0. Lo que q prohíbe no lo da ningún lazo.

### A2. (a) Nueve masas sin pagar v

u y d están en el mismo Fᶜ; Q y L, en el mismo F. Con H y su conjugado:

    up:              q(F) + q(Fᶜ) + q(H) = 0
    down y leptones: q(F) + q(Fᶜ) − q(H) = 0

Restando, 2 q(H) = 0. Con orden tres eso obliga a **q(H) = 0**. Luego la condición exacta es:

1. el Higgs ligero no lleva carga;
2. las tres F ligeras y las tres Fᶜ ligeras tienen cargas opuestas dos a dos;
3. los tres d ligeros son de Fᶜ y no de S6.

*No hace falta que las tres F tengan la misma carga.* Si la tienen, las matrices son llenas. Si son 0, 1 y 2, cada familia va por su lado y no hay mezcla. Es el mismo argumento para todo grupo de orden impar. `symbolic`

**Con q(H) distinta de 0 no hay arreglo con un Higgs.** Los up o los down pagan v. Es lo que mata a P42. Mezclar H con el conjugado de otro H′ no ayuda: la mezcla lleva la misma carga que falta.

### A3. La regla de suma

La suma de cargas pesada con lo que cada fermión siente de una fuerza (la anomalía) tiene que ser la misma para todas las fuerzas, módulo 3. Lo exige el único campo que puede cancelarla en una cuerda así. Las parejas que se dan masa entre sí suman cero. Quedan las que no la encuentran:

    SU(4):   Σ q(F) + Σ q(Fᶜ) + Σ q(S6)
    SU(2)_L: 2 Σ q(F) + Σ q(H)
    SU(2)_R: 2 Σ q(Fᶜ) + Σ q(H)

más los campos raros, si los hay. Con (a), Σ q(Fᶜ) = − Σ q(F). Igualando las dos últimas, 4 Σ q(F) = 0: **la suma de las tres cargas de familia es 0 módulo 3**. Eso permite (0,0,0), (1,1,1), (2,2,2) y (0,1,2), y prohíbe (0,0,1). Y queda

    Σ q(S6) = Σ q(H sin pareja) = A módulo 3

Los S6 sin pareja llevan todos la misma carga, 1 o 2 (con 1 y 2 a la vez se casarían, y con 0 se casan solos). Llamo n6 a su número:

- si A = 0, **n6 es 0, 3, 6…**
- si A no es 0, n6 es 1, 2, 4, 5…: *no puede ser cero*.

`symbolic`, con la hipótesis de que la anomalía es universal. Se comprobará en las tres cuerdas. *Si se cumple, los tres quarks nuevos que salían en F20, F40 y D9 no son casualidad: son un tres módulo 3.*

### A4. Las demás

- **(b) Un top a primer orden.** Pide q(H) = 0 y además el choque Q · u · H de campos. No choca con (a).
- **(c) D = 0 y las fuerzas.** No es una carga: es una condición de geometría. Los que rompen van en pareja con cargas opuestas de SU(4), y deben llevar q = 0 si no queremos romper la regla. *Si llevan q distinta de 0, la regla queda solo por debajo de v.*
- **(d) Quarks nuevos.** Un S6 sin pareja lleva q distinta de 0. Su masa pide romper q: hacen falta los que rompen, y dos de ellos, por SU(4). Queda M · v² a nivel árbol, o 0,0023 · M · v² a un lazo. Con 2000 GeV de suelo:

      árbol:  M_R ≥ 3 · 10¹⁰ GeV
      lazo:   M_R ≥ 7 · 10¹¹ GeV, sin contar potencias de x

- **(e) Fuerzas.** Los S6 ligeros frenan SU(4) y no tocan SU(2)_L ni SU(2)_R. Su número lo fija en parte A. *Aquí está el choque posible:* (a) quiere pocos S6 cerca de d; las fuerzas pueden querer más.
- **(f) Protón.** Los vectores de SU(4) solo rompen bariones si el d ligero es de S6. **(a) implica (f)** para ese camino.

### A5. Qué choca

1. (a) con dos clases de Higgs: P42 queda excluido por la carga, no por mala suerte.
2. (a) con n6 distinto de 0: S6 · Fᶜ · v da masa a los d de Fᶜ y deja ligero el de S6. Con n6 = 3 y cargas favorables, *la parte 3 de (a) cae*. Hay que tener n6 = 0, o que la carga prohíba ese choque.
3. (e) decide si n6 = 0 basta. Es un número, no una carga.

### A6. Azar

Si las cargas fueran al azar, q(H) = 0 en una clase de Higgs es fácil (hay 14). Que tres F y tres Fᶜ casen por parejas pasa en 93 de 729 casos (13 %), con seis cargas independientes. La cuenta entera se hará con cargas al azar y los mismos números de campos.
