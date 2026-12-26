# SU(3)⁷: los nueve conjuntos con top de singlete

Tarea `su3-7-nine`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R8020 a R8027 (solo propuestas). Sin PR. Un autor, nadie lo ha revisado.
Los criterios se subieron antes de calcular y están al final sin cambios. Lectura CNcNNW, como en `su3-7-condensate.md`.

## 1. Resultado

1. **Dos de los nueve conjuntos (1 y 2) son vacíos para casi cualquier valor de los coeficientes desconocidos.** Tienen D = 0, F = 0 y exactamente el grupo del Modelo Estándar. Solo se pide que unos pocos coeficientes no sean cero ni guarden
   una relación especial. Con esa condición la solución se corrige orden a orden sin límite.
2. **Dejan muchos menos extra que el vacío exacto.** Las parejas Q, u y las seis d reciben masa. Quedan sin masa, a todo orden y para cualquier coeficiente:

   | | parejas e | dobletes (uno sería el Higgs) | octetes | triplete débil |
   |---|---|---|---|---|
   | conjunto 1 | 2 | 3 | 2 | 1 |
   | conjunto 2 | 3 | 3 | 1 (el otro, sin masa al menos hasta grado 13) | 1 |
   | vacío exacto anterior | 6 | 15 | 2 | 1 (y además 1 Q, 1 u, 6 d) |

3. **El top falla en los dos.** Los tres H_u que quedan ligeros solo se acoplan a quarks que se vuelven pesados. **El top no tiene masa a ningún orden, para ningún coeficiente.** Se debe a la misma simetría discreta que protege μ = 0.
   El término de grado 4 existe, pero su H_u es pesado.
4. **Los otros siete.** El 3 exige una igualdad exacta entre tres coeficientes. Los conjuntos 4, 5, 6 y 7 exigen al menos 8, 18, 12 y 12 igualdades. El 8 y el 9 no se pueden decidir sin conocer todos los coeficientes.
5. **Fuerzas, a un lazo y sin umbrales:** con compañeros a 1 TeV no encajan, sea cual sea la masa de los demás extra. Pueden encajar con compañeros hacia 10⁶-10¹⁰ GeV (conjunto 1) o cerca de 10⁸ GeV (conjunto 2).

**Orden de preferencia.** Con el Higgs que el modelo deja ligero por sí solo, los conjuntos 1 y 2 no describen el top. El modelo sigue **en reserva**. Es un «no» para estos vacíos, no para el modelo entero: quedan los conjuntos 8 y 9 con vevs de orden uno,
y elegir a mano otro Higgs (sección 5).

## 2. Cuántas ecuaciones hay de verdad (R8020)

*Symbolic* la cuenta (retículo); *heuristic* lo que se concluye de ella. `su3_7_nine.py count`.

La invariancia gauge de W relaciona unas ecuaciones F con otras: cada generador roto con la misma carga discreta que W quita una. Comparo lo que queda con las direcciones D-planas, que son los números libres.

| conjunto | campos | ecuaciones F | relaciones exactas | quedan | direcciones D-planas | sobran o faltan |
|---|---|---|---|---|---|---|
| **1** | 14 | 5 | 1 | 4 | 6 | **+2** |
| **2** | 13 | 8 | 4 | 4 | 7 | **+3** |
| 3 | 12 | 12 | 7 | 5 | 6 | +1 |
| 4 | 15 | 14 | 1 | 13 | 5 | −8 |
| 5 | 30 | 28 | 0 | 28 | 10 | −18 |
| 6 | 27 | 28 | 3 | 25 | 13 | −12 |
| 7 | 36 | 28 | 0 | 28 | 16 | −12 |
| 8 | 36 | 36 | 20 | 16 | 16 | 0 |
| 9 | 64 | 64 | 20 | 44 | 44 | 0 |

* Donde faltan números libres, una solución con ese grupo pide al menos tantas igualdades entre coeficientes desconocidos. Se usa que en un punto D = 0 con solo U(1)_Y sin romper los invariantes permitidos toman cualquier valor (argumento de
  geometría de órbitas, no copiado de ninguna fuente ni formalizado). No es una prueba de «imposible»: nadie ha calculado esos coeficientes.
* **Conjuntos 8 y 9** (W permitido dentro del conjunto): tantas ecuaciones como incógnitas, es decir, puntos aislados con vevs de orden uno, donde cuentan todos los grados. En el 8, con vevs pequeños, el primer término de W es cuadrático en
  B2 y B3 y su cero natural es B2 = B3 = 0, que es el vacío exacto ya conocido. El 9 es «todos los campos encendidos»: contiene a los demás y no es un caso más.

## 3. Conjuntos 1, 2 y 3 (R8021, R8022, R8023)

Invariantes construidos con tensores (`su3_7_nine.py terms`, `su3_7_nine_w.py`). Escribo y₁ = B3·P2, y₂ = B2·P2, y₃ = B3·P1, y₄ = B2·P1 (una componente cada uno).

**La pregunta que quedaba:** el término B2 P1 D2 F2 **no** es cero en el conjunto 1. Pero no hace falta que lo sea. Los cuatro términos de grado 4 de esa ecuación suman a₁y₄ − a₂y₂ + a₃y₃ − a₄y₁, y se pueden cancelar entre sí. En cambio, F2³P2 sí es cero exacto.

**Conjuntos 1 y 2.** Las cuatro ecuaciones que quedan son lineales en los cuatro y a primer orden:

| ecuación | primer grado | forma |
|---|---|---|
| F de C | 3 (exacta) | y₁ y y₃ se compensan |
| F de F2 | 4 | combinación de los cuatro y |
| F de E2 | 10 | otra combinación (más B1 P1 F2F2P2 en el conjunto 2) |
| F de B1 | 11 | otra combinación (ídem) |

* Las de grado 8 y 9 que daba el retículo para E2 y B1 en el conjunto 1 son cero exacto por antisimetría: F2F2 va antisimétrico en un índice y simétrico en el otro.
* **Condición:** que la matriz 4×4 de esas combinaciones tenga determinante distinto de cero. Es «distinto de cero», no «un valor preciso». Si se cumple, los términos superiores solo mueven la solución.
* Sin saber nada de los términos de grado 10 y 11, F = 0 se cumple ya **hasta grado 9** con la condición a₁ ≠ 0. Lo primero que lo rompería es la ecuación de E2 en grado 10.
* Quedan **2 y 3 direcciones planas complejas**. No se ajusta ningún coeficiente.

**Ejemplo** (una elección fija de los coeficientes, semilla 1, W cortado en grado 13; no es una búsqueda). Conjunto 2: V = 3·10⁻¹²⁰ con las 14 condiciones reales independientes esperadas (6 de D, 8 de F).
@SET1@

**Conjunto 3.** Las F de una componente de B2 y otra de B3 son, a grado 5, el sistema 2×2 de la forma α B2² + β B2B3 + γ B3². Si 4αγ ≠ β², obliga a B2₂₀₂ = B3₂₀₂ = 0, y sin ellos no hay D = 0 con ese grupo (certificado de retículo a todo grado para los demás
términos). Queda **resuelto solo si 4αγ = β²** a primer orden. Eso vale para vevs pequeños; con vevs de orden uno no está decidido.

## 4. Qué queda sin masa (R8024) y el top (R8025)

*Symbolic*, sin coeficientes: `su3_7_nine_read.py classes`, `guaranteed`, `higgs`. En el vacío queda una simetría discreta; los campos se reparten en clases y cada clase solo se empareja con otra. Contar cuántos hay en cada lado, quitando
los Goldstone, da un número mínimo sin masa. Da más que la prueba usada en `su3-7-condensate` (un emparejamiento sin mirar los Goldstone).

* En el ejemplo, las matrices de masa hasta grado 13 dan justo ese mínimo (@CHECK@). En el conjunto 2 falta el segundo octete, permitido solo desde grado 14.
* Tamaño de las masas con vevs de 0,1 a 0,4 (ejemplo, unidades de cuerda, conjunto 2): Q 0,03; u 0,01; d de 0,08 a 4·10⁻⁴; e de 0,2 a 0,02; dobletes de 0,4 a 0,02 y cuatro muy ligeros, de 3·10⁻⁶ a 2·10⁻¹⁰.
* **μ = 0 a todo orden** para los tres pares de dobletes ligeros. No hay que elegirlo.
* **Top.** Los H_u ligeros se acoplan solo al D1 que se une con E3 y al D3 que se une con E1, los dos pesados. En el ejemplo, hasta grado 7, el acoplo proyectado es 10⁻⁴⁷. Antes de proyectar, el mayor es 0,29: existe, pero con otro Higgs.

## 5. ¿Y si se elige otro Higgs a mano?

El propietario admite números elegidos, así que doy el precio (condiciones complejas sobre las masas de dobletes; `higgs`):

| top que se quiere | grado (vevs) | condiciones, conjunto 1 (2 direcciones) | condiciones, conjunto 2 (3 direcciones) |
|---|---|---|---|
| D1F1 o F3D3 con B2, B3 | 4 (1) | 3 | 4 |
| D1D3 con C o D2 | 6 (3) | **1** | **1** |

* El top grande de grado 4, que era la razón de mirar estos nueve, pide más condiciones que direcciones planas en los dos. No sale para coeficientes genéricos.
* El de grado 6 cuesta una condición, que las direcciones planas pueden absorber en principio. Pero y_t ~ vev³: para 0,4 hacen falta vevs de unos 0,7, donde la serie ya no converge con garantías. No lo he calculado; es la única puerta abierta de los conjuntos 1 y 2.

## 6. Fuerzas y protón (R8026)

* **Sin coeficientes** (*heuristic*: un lazo, sin umbrales): los estados sin masa garantizados a la escala de los compañeros y todos los demás extra libres entre esa escala y la de la cuerda. Mejor desajuste en 1/α (se pide ≤ 0,5):

| compañeros (GeV) | 10³ | 10⁴ | 10⁶ | 10⁸ | 10¹⁰ | 10¹² |
|---|---|---|---|---|---|---|
| conjunto 1 | 6,8 | 3,2 | encaja | encaja | encaja | 1,1 |
| conjunto 2 | 8,0 | 5,3 | 0,6 | encaja | 0,9 | 2,3 |

  «Encaja» significa que no está excluido: hay muchas más masas libres que fuerzas.
* **Con las masas del ejemplo del conjunto 2** no encaja: 6,5 en el mejor caso (compañeros a 10⁹ GeV). Es un solo punto de sus direcciones planas.
* **Protón:** no está protegido. El retículo permite u d d y Q d L desde grado 4, y QQQL y u u d e desde grado 4 con quarks F1 y F3, que siguen ligeros. No he comprobado qué contracciones son cero. Con compañeros a 10⁸ GeV la exigencia es menor, pero no está calculada.

## 7. Segundo código (R8027)

`su3_7_nine_check.py` usa solo tablas 3×3×3 y los números guardados, sin cargas ni pesos. Conjunto 2: la mayor entrada de D es 4·10⁻⁵¹ (suma de cuadrados 5·10⁻¹⁰¹); quedan 12 generadores sin romper, con el menor valor no nulo 0,097, y los 12 son los del
Modelo Estándar. @CHK1@ F = 0 no se ha repetido con otro código.

## 8. Calculado, supuesto y límites

* **Recuento.** Conjunto 2: 0 números ajustados y 3 direcciones planas complejas, contra: grupo, tres familias, cargas enteras y μ. Fallan el top y todo lo que se mide respecto a él. Fuerzas no excluidas con compañeros pesados. Protón y neutrinos, sin decidir.
* **Supuesto:** las reglas 3 y 4 de `su3-7-vacuum` (deducidas a mano), que los términos de A, B, C y P más allá del cúbico se quitan por N = 2, y que «permitido» es genérico. Si hubiera más reglas ocultas que anularan términos de grado 10 y 11, cambiaría la condición de la
  sección 3, no el top nulo: ese solo usa lo que está prohibido.
* El SU(3) oculto con su adjunto P_Z sigue igual, y con él los efectos no perturbativos, que no se han incluido. Podrían dar masa a lo que aquí es cero.
* Algunos ceros de invariantes de grado ≥ 9 vienen de una muestra de 200 contracciones, no de todas. Los que sostienen el resultado (grado 8 y 9 de E2 y B1, F2³P2) están además probados a mano.
* Acoplos con términos cinéticos canónicos. No se han corrido pytest ni Lean, solo los programas citados y `ruff`.

## 9. Títulos propuestos para el registro

* **R8020** (symbolic count, heuristic conclusion): *SU(3)^7, the nine sets with a singlet top: open F conditions minus exact gauge relations against D-flat dimensions give +2, +3, +1, -8, -18, -12, -12, 0, 0; sets 4 to 7 need at least 8, 18, 12, 12 relations among unknown coefficients.*
* **R8021** (symbolic, heuristic to all orders): *Sets 1 and 2 are supersymmetric vacua with exactly the Standard Model group for generic values of the unknown coefficients: four conditions, linear in four vev products at leading order; two and three complex flat directions left.*
* **R8022** (numerical): *Example points on sets 1 and 2 with D = F = 0 for W up to degree 13, one fixed choice of coefficients, V < 1e-119.*
* **R8023** (symbolic): *Set 3 is a vacuum at small vevs only if the three degree-5 coefficients of B2^2, B2 B3, B3^2 with D2^2 E2 satisfy 4 alpha gamma = beta^2.*
* **R8024** (symbolic): *Pairs massless to every degree for any coefficients: set 1: 2 e, 3 doublets, 2 octets, 1 triplet; set 2: 3 e, 3 doublets, 1 octet, 1 triplet; the extra Q, u and all six d can get mass.*
* **R8025** (symbolic): *In sets 1 and 2 the doublets H_u that stay massless couple only to quarks that become heavy: the top Yukawa vanishes to every degree; the degree-4 top needs 3 and 4 tuned conditions, more than the flat directions.*
* **R8026** (heuristic): *One loop, all unprotected masses free: no unification with partners at 1 TeV; possible near 1e6 to 1e10 GeV (set 1) and near 1e8 GeV (set 2).*
* **R8027** (numerical): *Second code: D = 0 to 4e-51 and the unbroken algebra of the example of set 2 is exactly the Standard Model one.*

Nota propuesta para R8007: los nueve conjuntos «abiertos» quedan así: dos resueltos sin top, uno condicionado, cuatro sobredeterminados y dos sin decidir.

## 10. Siguiente paso exacto

Pregunta finita: en el conjunto 2, ¿se puede anular la masa de un par de dobletes de la clase H_u {C, D2, P3} (matriz 3×3) moviendo las tres direcciones planas con D = F = 0, y cuánto vale entonces el acoplo D1 D3 H_u de grado 6? Se responde con la W ya
construida, un juego de coeficientes. Si el top sale menor de 0,1 con vevs ≤ 0,5, los conjuntos 1 y 2 quedan cerrados. La alternativa de más alcance es la misma cuenta de clases (`guaranteed` y `higgs`) sobre los 47 conjuntos con el grupo correcto, que dice en minutos cuáles
podrían tener a la vez un Higgs ligero sin ajustar y un top.

Para repetir (carpeta de programas, `PYTHONPATH=../../../src:.`): `su3_7_nine.py count`, `terms 1 13`; `su3_7_nine_point.py 2 13 0.3` (varios minutos la primera vez); `su3_7_nine_mass.py 2`; `su3_7_nine_read.py guaranteed|classes|higgs|top|window|forces|ops 2`; `su3_7_nine_check.py 2`.

---

## Criterios (fijados antes de calcular)

Leído antes: `RULES.md`, `su3-7-condensate.md`, `su3-7-vacuum.md`, los programas `su3_7_*` y #857. Nada ejecutado.

1. **Ecuaciones que cuentan.** Para cada conjunto S de `data/su3_7_top_singlets.txt`: las ecuaciones F permitidas por el retículo, menos las que la invariancia gauge de W hace redundantes
   (un generador roto con la misma carga discreta da una relación exacta entre ellas). Se compara con el número de direcciones D-planas de S.
2. **Tres respuestas.**
   * *Resuelto para cualquier coeficiente*: hay un punto con todos los campos de S distintos de cero, D = 0 y grupo del Modelo Estándar, donde las ecuaciones se cumplen por W₃ exacto, por ser cero el invariante o por la relación gauge, y todo lo que
     queda se puede absorber (jacobiano de rango completo en ese punto) sean cuales sean los coeficientes desconocidos. Se dice si vale a todo orden o hasta un grado.
   * *Resuelto solo para algunos*: hace falta que un coeficiente desconocido (o una razón) sea cero, distinto de cero o tenga un valor. Se dice cuál. «Distinto de cero» se da aparte de «con un valor preciso».
   * *Imposible*: las ecuaciones exactas fuerzan a cero un campo que hace falta para el grupo o para D = 0. Requiere argumento o certificado, no una búsqueda numérica fallida.
   Si nada de eso se consigue, «sin decidir», con lo que falta.
3. **Coeficientes de grado 4.** Primero el invariante con tensores en S. Si no es cero, se intenta el coeficiente solo si basta una cuenta con campos libres; si no, se dice que es desconocido.
4. **Hasta qué grado.** Primer término permitido, con invariante distinto de cero cuando se pueda construir (grado ≤ 6), que no se puede absorber.
5. **Supervivientes.** Parejas extra: rango de cada matriz con los invariantes construidos y su orden; top; μ; fuerzas a un lazo con esas masas (fallo ≤ 0,5 en 1/α, como siempre); protón. Los números que dependen de coeficientes desconocidos no cuentan como
   reproducidos. Si hace falta un ejemplo, un solo juego de coeficientes, dicho como tal; sin campañas de sorteos.
6. **Segundo código** para el grupo y D = 0 del mejor: tensores escritos aparte, ≥ 34 cifras, V < 10⁻⁵⁰.
7. Si no sobrevive ninguno, este modelo queda cerrado por ahora, con las hipótesis dichas. Es un orden de preferencia, no una sentencia. Cuatro horas, un proceso.
