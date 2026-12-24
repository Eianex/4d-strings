# ¿Puede S5c dar un top pesado?

Tarea `s5c-top`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa [`six-couplings.md`](six-couplings.md) y [`top-s5c.md`](top-s5c.md).

## 1. Resultado

**El top no cierra S5c.** Hay puntos con F = D = 0 hasta orden 16 y y_t(M_s) entre 0,30 y 0,68. El 0,06 anterior venía de cómo se elegía la solución: el programa guardaba la de vevs más pequeños. La regla de parada no se cumple.

**Pero ningún toro ha pasado las cuatro pruebas a la vez.** El choque es ahora entre las fuerzas y la pareja top y charm.

1. **La cota de D = 0 no basta para cerrar.** Sin límite en los vevs, |s s′| no está acotado en ninguno de los 384 conjuntos. Con vevs de hasta 0,35, los 384 permiten y_t ≥ 0,3; con 0,20, ninguno si |I| = 78 y 96 si |I| = 110.
2. **Top.** Con los acoplos calculados, y_t llega a 0,3 en 4 de los 5 toros válidos de `six-couplings`, y a 0,68 en uno nuevo. Para 172,6 GeV hace falta entre 0,43 (tan β = 2) y 0,58 (tan β = 1,1).
3. **Charm.** El cociente charm/top depende solo del toro. En los toros ya resueltos va de 0,09 a 0,95, y se midió 0,003. Se puede anular con una condición más sobre el toro: he encontrado tres toros válidos así.
4. **Fuerzas.** Los toros con top y charm buenos fallan en 1/α₁ por 2,1 o más en el mejor rincón de la caja (límite: 2). El que pasa las fuerzas con el charm anulado da y_t = 0,288–0,290, por debajo de 0,3.
5. **Corrección a `six-couplings`.** Los toros 0, 6, 7 y 8 tienen un bosón W casi sin masa que aquella lista no miraba. El 0 era el mejor para las fuerzas. De los ocho toros fiables quedan cinco: 1, 3, 9, 11 y 13.
6. **Bosones de gauge ocultos: no hay.** Los 36 del punto racional son 14 de Cartan y 22 cargados.
7. **El nombre correcto de estos puntos es «F = D = 0 hasta orden 16»**, no «vacío». He comprobado la simetría R de la sesión hermana, y se cumple (§6).

**El control es justo.** Para y_t ≥ 0,3 hacen falta vevs de unos 0,25 a 0,35, con ε de 0,5 a 0,7. La corrección de Kähler por esos vevs no está calculada y puede ser del ±45 %.

## 2. Qué conjuntos hay y qué los distingue

He reproducido los pasos guardados del censo: 384 conjuntos, sin W por debajo de orden 18. **Los «48» no son una lista reducida de vacíos distintos.** Son los que piden una sola condición si los acoplos son genéricos (con los calculados piden dos).

* Cada uno de los 384 enciende el campo 40 y exactamente uno de 5, 6 y 20: 128 de cada clase.
* Los 48 son 6 grupos de 8. Dos a dos son imagen por el SU(3) de gauge. Quedan tres clases, y en cada una los 8 están contenidos en un conjunto de 18 vevs. **Basta resolver esos tres.** `six-couplings` solo miró uno de 15, de la clase 20.

**La matriz up tiene solo términos de orden 2** hasta orden 5: dos entradas, en filas y columnas distintas. Las dos llevan el mismo producto s s′. *Symbolic.* Por eso:

| s | entradas (Q, uᶜ) | en z = 0 |
|---|---|---|
| 5 | (132, 146) y (198, 157) | 78,7 y 0 |
| 6 | (128, 146) y (198, 155) | 78,6 y 0 |
| 20 | (128, 157) y (132, 155) | 78,6 y 78,6 |

* No hay sumas ni cancelaciones entre vevs. y_t = g_st³ |I(z)| α′|s s′| / 4π².
* **No hay mezcla con estados pesados que calcular:** Q y uᶜ no tienen espejos en este lugar del toro, y el H_u ligero no se mezcla hasta orden 27, según `top-s5c` y `s5c-decision`. No lo he vuelto a deducir.

## 3. La cota de D = 0

y_t con g_st = 1,42; máximo sobre los 384 conjuntos. Las tres clases dan lo mismo.

| vev máximo permitido | ε | máximo de α′\|s s′\| por conjunto | y_t con \|I\| = 78 | conjuntos con y_t ≥ 0,3: \|I\| = 78; 110 |
|---:|---:|---|---:|---:|
| 0,20 | 0,40 | 0,021–0,040 | 0,23 | 0; 96 |
| 0,25 | 0,50 | 0,044–0,060 | 0,34 | 144; 384 |
| 0,30 | 0,60 | 0,064–0,083 | 0,47 | 384; 384 |
| 0,35 | 0,70 | 0,087–0,110 | 0,62 | 384; 384 |

Es el máximo exacto del programa convexo, resuelto como una familia de programas lineales. |I| no está acotado por 110: en los toros recorridos llega a 193 cerca de estados ligeros.

## 4. Los puntos con F = D = 0

Vevs entre 0,01 y el límite de C1 y C2. La misma solución sale desde casi todos los arranques. y_t usa el g_st de las fuerzas en ese punto, con m_S = m₃/₂. Los intervalos recorren cuatro sorteos de las masas de los pares. «Fallo» es el de 1/α₁ con tripletes a m_S/3 y (3,2) a 3 m_S, el rincón más favorable; ahí 1/α₃ falla menos de 2 en todos los puntos de esta tabla.

| toro | s | \|z\| | estado más ligero | y_t(M_s) | charm/top | fallo en 1/α₁ | pasa |
|---|---:|---:|---:|---|---:|---|---|
| 1 | 20 | 1,36 | 0,70 | 0,36–0,38 | 0,95 | −1,4 a −1,2 | top, fuerzas |
| 3 | 6 | 1,40 | 0,70 | 0,307–0,308 | **0,092** | −2,4 a −2,1 | top, charm |
| 9 | 5 | 0,97 | 0,32 | 0,24–0,25 | 0,70 | −1,4 a −1,2 | fuerzas |
| 11 | 20 | 1,06 | 0,54 | **0,52–0,53** | 0,87 | −1,5 a −1,3 | top, fuerzas |
| 13 | 20 | 1,23 | 0,51 | 0,51–0,52 | 0,29 | −2,1 a −2,0 | top; fuerzas en 2 de 4 |
| nuevo, desde 13 | 20 | 1,16 | 0,73 | **0,51** | **0** | −2,6 a −2,5 | top, charm |
| nuevo, desde 3 | 6 | 1,42 | 0,71 | 0,288–0,290 | **0** | −1,9 a −1,7 | charm, fuerzas |
| nuevo, desde 3 | 20 | 1,47 | 0,74 | 0,36–0,37 | **0** | −3,8 a −3,5 | top, charm |

* **Pares.** Ninguno de los D–dᶜ y H_u–L queda por debajo de m_S (unos 3 a 8·10¹⁰ GeV). El más ligero pesa de 10¹³ a 10¹⁴ GeV. Esas masas usan coeficientes al azar.
* **Efecto de los vevs grandes.** Hacen pesar más a los pares, y eso mejora las fuerzas: en el toro 9, con masas iguales, de −2,9/−2,6 a −2,5/−2,2.
* **\|z\| ≈ 0,84.** Allí las fuerzas estaban más cerca, pero ese toro es el 0, que tiene el W sin masa.
* Los toros 2, 4, 10 y 12 no cumplen la regla de residuos (de 0,007 a 0,1) y no cuentan.

**Cómo crece y_t con los vevs** (g_st = 1,38):

| vev máximo | toro 3, s = 6 | toro 13, s = 20 | toro 11, s = 20 |
|---:|---:|---:|---:|
| 0,20 | 0,11 | 0,18 | 0,18 |
| 0,25 | 0,17 | 0,27 | 0,29 |
| 0,30 | 0,23 | 0,37 | 0,40 |
| 0,35 | 0,30 | 0,48 | 0,50 |

**Pasos 3b y 3c.** De los 8 intentos de anular el charm salieron 4 toros; uno, el del 0, tiene el W sin masa. Recorrer el último módulo dio tres puntos con y_t = 0,65–0,68, charm nulo y |z| de 1,13 a 1,21, pero con las fuerzas a −2,8/−2,3. En la otra rama las fuerzas mejoran hasta −1,5/−1,2, y y_t baja a 0,19. **En los 16 pasos no pasa ninguno las cuatro pruebas.** La función que bajaba premia también acercarse a estados ligeros, así que no es la mejor búsqueda posible.

**Precio.** Un charm pequeño pide tres condiciones sobre los cuatro módulos del toro. Es un ajuste, no una predicción.

## 5. El bosón W que faltaba

La lista de `six-couplings` solo miraba los estados que llevan un vev de su conjunto a otro. La mía mira los que llevan cualquier campo par a cualquier otro campo de la tabla.

| toros | estado | masa × √α′ |
|---|---|---:|
| 0, 7 y el nuevo desde 0 | 3–11 | 0,0002–0,001 |
| 6, 8 | 3–10 | 0,0002–0,0003 |

* La masa es del tamaño del error de las condiciones, así que tomo el estado por exactamente sin masa. *Numerical.*
* Explica por qué allí se cumple la segunda condición: un SU(2) de gauge iguala los dos cocientes de acoplos. También hace iguales las entradas up de las clases 5 y 20 en 0 y 7.
* No hace imposible un vacío, pero hay que incluir ese SU(2) y sus condiciones D. Aquí no está hecho.
* **Consecuencia:** de los tres toros que pasaban las fuerzas allí (0, 9 y 11) quedan 9 y 11, con partes de la caja del 0,1–5 % y del 0,04 % como mucho para aquellos vevs.

**Recuento de vectores (paso 4).** En el punto racional: 14 neutros y 22 cargados, y ningún vector de norma 2 en la parte N de la red. En los 14 toros no hay ningún estado sin carga por debajo de 1/√α′. No aparece el SU(2) oculto que tenía el modelo golay. *Numerical, con el contador hamiltoniano. La rama `model-3-0` aún no da este dato para S5c.*

## 6. La simetría R y qué son estos puntos

**Los pesos se cumplen.** Con peso 1/5 por campo par y 2/5 para 38, 39 y 40:

* Todo término de W con los 24 campos pares tiene peso 1 más un múltiplo de 3, a cualquier orden. Lo da un cálculo entero sobre la red de productos neutros: rango 16, máximo común divisor 15 en unidades de 1/5. *Symbolic.*
* Los de orden 4 y 5 tienen peso 1. Los de orden 18 en mis tres conjuntos, 58 en cada uno, tienen peso 4.

**La conclusión también, cerca de estos puntos.** Llamo W₁ y W₄ a las partes de peso 1 y 4. Por la simetría, Σ wᵢφᵢ∂ᵢW = W₁ + 4W₄. Si F = 0, el lado izquierdo es cero, así que W₁ = −4W₄. Pero W₁ y sus derivadas son cero en el punto, y un desplazamiento pequeño solo cambia W₁ a segundo orden. No hay solución cercana con W₄ ≠ 0. *Symbolic para W global; con supergravedad y métrica canónica solo cambia 4 por 4 + Σw|φ|².*

| pregunta | respuesta |
|---|---|
| ¿Es pequeño V? | Sí: solo viene de orden 17. V ≥ 16\|W₄\|²/Σw²\|φ\|². Con coeficientes de tamaño 1 y vevs de 0,35, W₄ ≈ 4·10⁻¹¹ y √F ≈ 5·10¹³ GeV. Equivale a una masa de gravitino de unos 10⁹ GeV, menor que la del condensado oculto (3–8·10¹⁰). Con vevs de 0,25 baja mil veces. *Heuristic.* |
| ¿Lo cambian los módulos z? | No. Son neutros y no entran en la identidad. |
| ¿Lo cambian los campos impares? | No a este orden: la paridad anula su F. La simetría se extiende a los 28 impares en los 240 términos hasta orden 5. Con vevs impares grandes sería otro vacío, sin paridad de materia. No lo he estudiado. |
| ¿Afecta a los 96 conjuntos con W = 0 a todo orden? | No por este argumento: con W₄ = 0 la identidad dice 0 = 0. No demuestra que sean vacíos. Sus ecuaciones F más allá de orden 9 siguen sin mirar. |

## 7. Estado

| afirmación | estado |
|---|---|
| matriz up sin más términos hasta orden 5; una sola clase de s por conjunto | symbolic |
| cota de D = 0 | numerical, programa convexo |
| y_t ≥ 0,3 con F = D = 0 hasta orden 16 | numerical, con métrica de Kähler igual a 1 |
| toros con charm nulo | numerical |
| W sin masa en 0, 6, 7 y 8 | numerical |
| fuerzas | numerical con masas de pares al azar; m₃/₂ heuristic |
| pesos de la simetría R | symbolic |
| ningún toro pasa las cuatro pruebas | numerical, solo para los puntos mirados |

**Límites**

* **Kähler.** `charm-s5c` estimó ±20 % para Σα′|v|² = 0,28. Aquí la suma llega a 0,6–0,7: si crece igual, ±45 %. Un y_t de 0,51 podría ser 0,28. No está calculado.
* Los máximos están pegados al límite de control por construcción. ε es una estimación, no el término siguiente calculado. En W no hay términos up de orden 3, 4 ni 5.
* He mirado los conjuntos de una condición y dos ramas de toros. Los otros 336 conjuntos solo tienen la cota.
* Mallas más finas cambian |I| un 1–2 % y mantienen las condiciones por debajo de 2,5·10⁻³. El toro 3 (0,307) puede caer por debajo de 0,3 con ese error.
* El mínimo de V, el dilatón y los módulos siguen sin fijar.
* **Masas blandas (paso 5): no hechas.** Ningún punto pasa todo, no son vacíos completos, y las lleva la sesión hermana.

## 8. Recomendación

**No apartar S5c por el top.** Lo que lo frena es la suma de tres cosas: las fuerzas y el charm no han pasado juntos, el charm es un ajuste, y no hay vacío supersimétrico más allá de orden 16.

Yo no seguiría buscando toros a ciegas. **Siguiente paso exacto:** calcular la corrección de Kähler de Q, uᶜ y H_u a orden |v|², para s y s′. Es un correlador de cuatro puntos de la misma CFT. Si baja y_t más de un 40 %, el top vuelve a ser un problema. Si no, repetir el recorrido del último módulo bajando solo el fallo de 1/α₁, con y_t ≥ 0,3 como condición.

## 9. Títulos propuestos

* **R6190** *S5c: through order 5 the up matrix has only two entries of order 2 with the same product s s', s = field 5, 6 or 20, and each of the 384 supports has exactly one of the three* (symbolic)
* **R6191** *S5c: D-flatness alone does not bound the top Yukawa; with vevs below 0.35/sqrt(alpha') every one of the 384 supports allows y_t(M_s) above 0.3, below 0.20 none does at |I| = 78* (numerical)
* **R6192** *S5c: points with F = D = 0 through order 16 and computed couplings of order 4 and 5 have y_t(M_s) up to 0.68 with vevs up to 0.35/sqrt(alpha') and Kahler metric 1; the earlier 0.06 came from selecting the smallest vevs* (numerical)
* **R6193** *S5c: one more condition on the plane-3 moduli sets the second up entry to zero with the top at 0.29-0.68; none of the points examined also has 1/alpha_1 within 2 units at m_S = m_3/2* (numerical)
* **R6194** *S5c: four of the fourteen tori of the order-5 study (0, 6, 7, 8) have a massless W boson that exchanges two neutral fields, and are not controlled* (numerical; corrige el resultado 2 de `six-couplings`)
* **R6195** *S5c: every superpotential term of the 24 even neutral fields has R weight 1 modulo 3; F = D = 0 points through order 16 with nonzero W of weight 4 have no supersymmetric vacuum nearby* (symbolic)
* **R6196** *S5c: the 36 massless vectors of the rational point are 14 Cartan and 22 charged ones; no vector is neutral under the Cartan charges beyond them* (numerical)

## 10. Reproducir

```bash
export PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics OPENBLAS_NUM_THREADS=1
S=agents/opus-5.5-high/scripts/e6_s5c_top.py
python $S bound --save; python $S vectors --save; python $S weights --save    # 3 min
python $S maxima TORUS.pkl --save               # 2 min
python $S serve TORUS.pkl --save                # 7 min
python $S tuned TORUS.pkl ORB5.pkl --save       # 40 min
python $S gauge TORUS.pkl ORB5.pkl --save       # 30 s
python $S walk TORUS.pkl ORB5.pkl --save        # 75 min
python $S check TORUS.pkl --save                # 5 min
```

Las cachés son las de `e6_six_couplings.py`. Datos: [`e6_s5c_top.json`](../data/e6_s5c_top.json). Script: [`e6_s5c_top.py`](../scripts/e6_s5c_top.py). Comprobado: `ruff check` y una ejecución de cada modo. No he ejecutado pytest ni hay test nuevo.

## 0. Reglas, fijadas antes de calcular

No se cambian después. y_t = g_st³ · |I(z)|/4π² · α′|s s′|, con I(0) = 78,29. Los campos s que dan el top son 5, 6 y 20; s′ es el 40. Los números de campo son los de `s5c-decision`.

**Región controlada.** Tiene que cumplirse todo:

* C1: g_st · vev menor que la masa del estado cargado más ligero del toro, para cada vev. Es el criterio de `six-couplings`.
* C2: ε = 1,41 · g_st · (vev mayor) < 0,7. ε es la estimación de «orden n+1 entre orden n»; 1,41 es el mayor coeficiente por vev de las amplitudes ya calculadas (`charm-s5c`).

**Paso 1, solo D = 0.** Para cada uno de los 384 conjuntos, el máximo de |s s′| con D = 0 y cada vev menor que V. V = 0,35 es el límite de C2 con g_st = 1,42. |I| = 110 es el mayor valor visto. Si el máximo de y_t queda por debajo de 0,3 en los 384, S5c queda cerrado y se para.

**Paso 2, F = D = 0** con los acoplos de orden 4 y 5 calculados, en los toros ya resueltos de `six-couplings`. Se hace máximo y_t dentro de C1 y C2, con g_st = 1,42. Una solución vale si el residuo de cada ecuación F, contando las que se dejan fuera, es menor que 5·10⁻³ de su término mayor, y D se cumple a 10⁻⁶.

**Paso 3, el mismo toro para todo.** Un punto sobrevive si a la vez:

| prueba | pasa si |
|---|---|
| top | y_t(M_s) ≥ 0,3, con el g_st que sale de las fuerzas en ese punto |
| charm | segunda entrada up ≤ 0,1 de la primera |
| pares | ninguno de los D–dᶜ o H_u–L por debajo de m_S, aparte del par de Higgs |
| fuerzas | con m_S = m₃/₂ y las masas sobrantes dentro de un factor 3, algún punto de la caja con fallo menor que 2 en 1/α₁ y en 1/α₃ |

**Paso 4.** Los bosones sin masa contados con la función de partición tienen que ser los 14 de Cartan más los cargados.

**Parada.** Si ningún conjunto llega a y_t = 0,3, se recomienda apartar S5c.

**Añadido después del paso 3** (24 de diciembre, antes de calcularlo; las reglas de arriba no cambian). En los ocho toros la prueba del charm y la de las fuerzas no se cumplen nunca a la vez. Los toros válidos forman una familia de dos números complejos. La segunda entrada up es una función de esos dos números, así que anularla es una condición más y deja una familia de un número complejo. Paso 3b: buscar esos toros, como mucho en 8 intentos desde los toros 0, 7, 13 y 3, y aplicarles las mismas cuatro pruebas con los mismos límites.

**Segundo añadido** (24 de diciembre, después del paso 3b y antes del 3c).

* *Corrección.* La lista de estados de `six-couplings` solo miraba intercambios entre dos vevs de su conjunto. Con todos los campos que pueden recibir un vev aparece un bosón W casi sin masa (3–11 o 3–10) en los toros 0, 6, 7 y 8, y en el que sale del 0 en el paso 3b. No cumplen C1 y no cuentan.
* *Paso 3c.* Quedan toros válidos con el charm anulado: uno pasa el top y falla las fuerzas, otro al revés por poco. La familia tiene aún un número complejo libre. La recorro desde esos dos puntos (13 con s = 20 y 3 con s = 6), con 8 pasos como mucho cada uno, bajando δ₁₂ − ln|I|. δ₁₂ es el umbral de la cuerda en 1/α₁ − 1/α₂. Las cuatro pruebas y los límites son los mismos, con C1 medido con la lista completa.
