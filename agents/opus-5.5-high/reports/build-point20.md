# build-point20: un punto de D20 con fuerzas y familias a la vez

1. **Qué se ha construido.** Un conjunto de 30 escalares encendidos en D20 (10:0), más los dos que rompen SU(4), con tres cosas a la vez: fuerzas que se juntan con fallo 0,21, D = 0 en todas las direcciones y nueve masas con un Higgs. No cumple todo: el protón dura demasiado poco y el top no va con el bottom.
2. **Qué cambia.** D20 pasa de "fuerzas por un lado, familias por otro" a un punto concreto con las dos. Las fuerzas piden tres quarks nuevos de carga −1/3 a pocos TeV. Sin quarks nuevos ligeros, las 7677 combinaciones que pasan los filtros anteriores fallan por 4,5 o más.
3. **Nuevo:** el punto N46c, el número de quarks nuevos atado por la anomalía y el aviso de que un resto de orden tres no puede proteger al protón. **Comprobación:** la anomalía igual en todas las fuerzas, y la regla común de masas.

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026 y 1 de enero de 2027. IDs R18310 a R18329, solo propuestas. Un autor, sin lector. Salidas: `data/build_point20.txt`. Código: `scripts/build_point20.py`.

---

## Página para el propietario

**Paso 1. Qué buscamos.** En esta cuerda hay cientos de campos escalares, parecidos al Higgs. Unos se encienden (toman un valor fijo en el vacío) y otros no. Elegir cuáles es elegir qué partículas pesan y qué fuerzas quedan. Buscamos una elección en la que salgan bien las fuerzas *y* las tres familias.

**Paso 2. Una regla con tres valores.** Los campos encendidos dejan viva una carga que solo vale 0, 1 o 2. En cada choque las cargas suman 0, 3, 6… Así sabemos qué masas están permitidas sin calcular ningún tamaño.

**Paso 3. El Higgs tiene que llevar 0.** El quark up usa el Higgs, y el down usa su conjugado, que lleva la carga opuesta. Para que los dos reciban masa, la carga y su opuesta tienen que ser iguales. De 0, 1 y 2, solo el 0 cumple eso.

**Paso 4. Las fuerzas piden quarks nuevos.** Las tres fuerzas cambian de intensidad con la energía y deben coincidir en un punto. Si solo están las partículas que conocemos, aquí fallan siempre, y por casi lo mismo: 5. Con tres quarks nuevos, primos pesados del down, el fallo baja a 0,2. Ponemos el aprobado en 0,5.

**Paso 5. Por qué tres y no uno.** La suma de las cargas tiene que ser la misma para todas las fuerzas. En nuestro punto esa suma es 0. Cada quark nuevo lleva carga 1. Uno suma 1: no vale. Dos suman 2: no vale. Tres suman 3, que cuenta como 0: vale. *Nadie puso el tres a mano en este paso.*

**Paso 6. El mejor punto.** Comparo cada masa con la del top, a 2,5 · 10¹² GeV:

| partícula | sale | medido, llevado a esa energía |
|---|---|---|
| top | 1 | 1 |
| charm | 0,0003 | 0,0035 |
| up | 0,00007 | 0,000006 |
| bottom | 0,0015 | 0,014 |
| strange | 0,0004 | 0,0003 |
| down | 0,0001 | 0,00001 |
| tau | 0,0015 | 0,02 |
| muon | 0,0004 | 0,0012 |
| electrón | 0,0001 | 0,000006 |

Sale un quark muy pesado y ocho partículas ligeras. Es el dibujo correcto a grandes rasgos: ninguna masa se aparta más de unas 20 o 25 veces. Pero está demasiado apretado: las medianas salen cortas y las ligeras, largas.

**Paso 7. Qué falla.**

- *El protón.* Una parte de los quarks nuevos se mezcla con el down y el strange. Eso deja que el protón se rompa en unos 10³¹ años. Los experimentos dicen que dura más de 6 · 10³³.
- *El top y el bottom.* En la naturaleza van casi siempre juntos. Aquí el top va con el bottom solo un 10 % en amplitud.
- *El Higgs ligero.* He elegido cuál es; no lo he deducido.

**Paso 8. Qué viene ahora.** La regla de tres valores no puede impedir la mezcla que rompe el protón. Una regla con seis valores (la de tres y además un signo más o menos) sí puede. Ese es el siguiente punto a construir.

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

**A4(f), "(a) implica (f)".** Falso en tamaño. La carga no prohíbe la mezcla: la retrasa. Ver el apartado 5.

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

**Condición más suave.** El filtro (b) pedía el top con cero escalares grandes. Como una potencia de x cuesta poco, repetí todas las reglas pidiendo dos familias sin v, la tercera con una v como mucho y cualquier top. Quedan 92, 58 y 60 reglas. Ahí aparece la familia buena de 10:0.

## 4. Parte 4: el punto N46c

**Escalares grandes (30):** 12, 25, 27, 40, 53, 54, 96, 111, 468, 475, 486, 491, 494, 566, 572, 588, 591, 593, 599, 600, 604, 611, 621, 626, 637, 651, 670, 674, 677, 681. **Rompen:** 548 y 667. **Higgs:** 327.

**Cargas.** F (1,1,1), Fᶜ (2,2,2), Higgs 0, S6 (1,1,1), ochos 0, los dos que rompen 2 y 2. A = 0 y n6 = 3.

- **D = 0.** Se parte de 46 escalares; 20 parejas daban D fuera de la diagonal. Quedan 30 con D menor que 2 · 10⁻¹⁰ en *todas* las direcciones. No queda ningún U(1); quedan 64 raíces: las 8 nuestras y las 56 de SU(8). `numerical`
- **Fuerzas.** x = 0,6: fallo 0,21, M_R = 2,5 · 10¹² GeV. x = 0,5: 0,66 y 4 · 10¹². A x = 0,3 los parientes de 43 y 46 campos dan 1,3 a 2,5. El hermano N43c, de 31 campos, da 0,18 y 0,50. `numerical`, error del método de varias décimas.
- **Quarks nuevos.** Tres tipo down. Aquí están puestos en el suelo de 2000 GeV, que es una condición, no una predicción; con números de orden uno quedan entre 1 y 6 TeV. Viven 10⁻¹⁹ a 10⁻¹⁸ s y se rompen en un quark ligero y un Higgs, W o Z. El siguiente quark nuevo pesa 4 · 10¹⁶ GeV. ATLAS excluye un B singlete por debajo de 1,22 TeV (arXiv:1808.02343). `heuristic`

**Las nueve masas**, divididas por la del top, con v = 5 · 10⁻⁶ (la que dan las fuerzas a x = 0,6) y ocho tiradas de los números de orden uno:

| | mediana | margen | medido a M_R |
|---|---|---|---|
| up, 2.º y 3.º | 3,5e-4; 6,5e-5 | 7e-5 a 4e-4; 1e-5 a 2,5e-4 | 3,5e-3; 6e-6 |
| down | 1,5e-3; 3,3e-4; 1,1e-4 | 1e-3 a 2e-3; 1,5e-4 a 1,3e-3; 5e-6 a 2e-4 | 1,4e-2; 2,8e-4; 1,4e-5 |
| leptones | 1,5e-3; 3,3e-4; 1,4e-4 | 1e-3 a 2e-3; 2e-4 a 1,3e-3; 2e-5 a 2e-4 | 2e-2; 1,2e-3; 5,6e-6 |

`numerical` con coeficientes al azar; es un dibujo, no un ajuste.

- **Lo que sale.** Un solo quark pesado, del orden de la masa medida. Ocho fermiones ligeros sin pagar v en ninguno. De ocho cocientes, tres o cuatro quedan dentro de un factor 10, según la tirada; el peor se va por 20 a 25. El down y los leptones salen iguales en todos los puntos de la familia: lo decide el lazo, no x.
- **Lo que no.** La jerarquía es demasiado corta. V_tb = 0,1 (entre 0,02 y 0,2) y el medido es casi 1. b/τ = 0,97 a M_R, la relación de SU(4): abajo se desvía cerca del 41 %, como en build-fam20.
- **El top no es del todo de primer orden.** Con el Higgs 327 su choque lleva un escalar grande: cuesta una x. Rompe (b) al pie de la letra, y el top sale cerca de 1.
- **Con los otros tres Higgs** (246, 373, 384) el segundo up queda en 0,3 a 0,6: dos quarks pesados. Una parte del 1 % de ellos en el ligero ya sube el charm a 0,018. Con 0,2 % el charm caería cerca de lo medido, pero eso sería elegir un número.

## 5. El protón: qué falla y por qué orden tres no basta

El vector de SU(4) rompe el protón solo si el d ligero contiene algo de S6. En N46c contiene entre 1 y 34 %. Sale p → K ν en 10³⁰ a 10³³ años en la mayoría de tiradas (de ocho, la peor 2 · 10²⁸ y la mejor 3 · 10³³). El límite es 5,9 · 10³³ (arXiv:1408.1195). **(f) falla.** A x = 0,5 y en N43c mejora poco: pasa una tirada de ocho en cada uno, y N43c a x = 0,6 otra. `heuristic`, con la incertidumbre de la matriz hadrónica.

**Por qué no lo arregla otra elección con orden tres** (`symbolic`). Sea b la carga de los dos que rompen; los conjugados llevan −b.

    masa de S6:    S6 · S6 · v · v      →  2 s + 2 b = 0, o sea b = −s
    la mezcla:     S6 · Fᶜ · (número impar de v)  →  s + f + m b = 0, con m impar

Un número impar puede dejar resto 0, 1 o 2 al dividir por 3. Por eso siempre hay un m que vale. Lo mejor es f = −s: hace falta m = 3, tres v. *Es justo lo que tiene N46c*, y aun así la mezcla compite, porque la masa del quark nuevo también es diminuta.

**Un signo lo cierra.** Con F y Fᶜ impares, y S6, H y los que rompen pares:

- F · Fᶜ · H es par: las masas quedan;
- S6 · S6 · v · v es par: los quarks nuevos pesan;
- Fᶜ · Fᶜ · v · v es par: el neutrino pesado pesa;
- S6 · Fᶜ · v es impar: **la mezcla queda prohibida siempre**, y con ella este camino del protón.

Regla de tres valores y signo juntos: orden seis. No he mirado si D20 la tiene, ni si deja fuerzas y anomalía en su sitio. Además los quarks nuevos no podrían romperse por esa mezcla: habría que ver cómo mueren.

## 6. Límites

1. Productos hasta seis escalares; el lazo es un factor fijo, 0,0023; los números de orden uno son al azar.
2. **El Higgs 327 está elegido.** A nivel árbol tiene masa con 629, 640 y 692 (dos escalares grandes), así que solo no es ligero sin más. El cálculo que deja que el ligero salga solo (`fam light`) elige otras mezclas en las ocho tiradas.
3. Una parte del 1 % de los conjugados (562, 629, 640, 692) ya sube bottom y tau a 0,017, y también el strange y el muon a 0,008. La tabla depende de qué es el Higgs.
4. Elegido a mano: qué se enciende, x = 0,6, el suelo de 2 TeV. Calculado: M_R y v, cargas, espectro, n6, matrices.
5. No hay masas de un lazo de los escalares para 11:0: se tomaron cero.
6. El primer cálculo de las fuerzas es a x = 1, sin escalones internos de SU(4). Solo ordena. En el filtro suave se miraron uno o pocos representantes por tipo (42 tipos).
7. SU(8) queda entera. No se ha mirado que Sp(8) con S pequeño salga en este punto. Tampoco F = 0 de los campos ni la energía del vacío.
8. Frase de la lista que rompe: *supersimetría en el espacio-tiempo*. Las masas de los compañeros no están.
9. No se ha ejecutado ninguna prueba general ni Lean. Comprobaciones: cargas rápidas contra las de la red exacta, 226 de 226 en 20 puntos.

## 7. Títulos propuestos para el registro

- **R18310** En D20, 9:0 y 11:0 las sumas de cargas de SU(4), SU(2)_L, SU(2)_R y SU(8) coinciden módulo 3 en los 30 generadores. `numerical`
- **R18311** Con regla de orden tres y un Higgs, nueve masas piden q(H) = 0, y Σ q(S6) = Σ q(F) = A. Con A = 0, los (6,1,1) sin pareja son 0, 3, 6… `symbolic`
- **R18312** La condición (a) la cumplen 4279, 4576 y 4333 reglas de 29524; al azar, 4442. `numerical`
- **R18313** Sin (6,1,1) ligeros, ningún conjunto que pasa (a) a (c) baja de 4,47 en las fuerzas. `numerical`
- **R18314** El punto N46c de 10:0: 30 escalares, D = 0 en todas las direcciones, fuerzas 0,21 a x = 0,6, M_R = 2,5 · 10¹² GeV, tres quarks nuevos. `numerical`
- **R18315** Nueve masas de N46c con el Higgs 327: un quark pesado y ocho fermiones ligeros, a un factor 25 como mucho; V_tb 0,1. `numerical`, Higgs elegido
- **R18316** En N46c, p → K ν por SU(4) queda en 10³⁰ a 10³³ años en la mayoría de tiradas: excluido en esta estimación. `heuristic`
- **R18317** Un resto de orden tres que da masa a los (6,1,1) con dos v permite siempre su mezcla con Fᶜ con un número impar de v; un signo la prohíbe. `symbolic`
- **R18318** Los puntos estrictos de 11:0 juntan las fuerzas (0,06 a 0,24) con la tercera familia en 10⁻⁸. `numerical`
- R18319 a R18329 quedan libres.

**Para el mapa.** D20: "un punto con fuerzas, D = 0 y nueve masas; fallan protón y V_tb". Enlace nuevo: anomalía de la regla → número de quarks nuevos.

## 8. Siguiente paso exacto

Buscar en 10:0 las reglas de orden seis cuya parte de orden tres es la de N46c y cuyo signo deja F y Fᶜ impares, y S6, H y los que rompen pares. Es una cuenta finita: los signos posibles de la red, filtrados por esas cargas. Con los que queden, encendidos = los 46 campos de N46 que sean pares, y mirar tres cosas en orden: D = 0, fuerzas a x = 0,6 y qué Higgs queda ligero. Si no queda ninguno, D20 con quarks nuevos a pocos TeV pierde el protón por esta vía.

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
