# Z₃ × Z₆ con tres familias: acoplos, protón y vacíos

Tarea `z3xz6-yukawas`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Sigue a [`local-z3xz6.md`](local-z3xz6.md), [`local-z3xz6-check.md`](local-z3xz6-check.md) y
[`local-z3xz6-siblings.md`](local-z3xz6-siblings.md). Los modelos se nombran (torsión, elevación), igual que allí: A6 (0, 0) es «A fila 6» y A6 (1, 2) su vecino.

Palabras: «vev» es el valor de un campo en el vacío, en unidades de M_s. «Orden n» es un término con n vevs. «Par» es una pareja de campos que puede tomar masa. H₁…H₇ son las copias de H_u pares bajo la paridad.

## 1. Resultado

**Ningún modelo cumple todavía la regla 4 entera. No recomiendo ninguno como modelo terminado; para seguir, A6 (1, 2).**

1. **A6 (1, 2) tiene vacíos con F = D = W = 0 hasta grado 12 en los que todos los pares extra pueden pesar.** Paridad de materia exacta, solo queda la hipercarga, y queda un par de Higgs ligero hasta 11 vevs. Son V1 y V2 de la tabla. *Numerical.*
2. **Fallan por el top.** El H_u ligero es H₇, que solo toca a los quarks up con 3 vevs o más. Sale y_t entre 0,002 y 0,012 g_st, y hace falta de 0,3 a 0,6 con g_st cerca de 1 (`z3xz6-couplings`). El bottom y el tau salen grandes. *Numerical, coeficientes al azar.*
3. **Con el top correcto no he encontrado vacío.** En los programas enteros de la sección 5, pedir a la vez el top a orden 0 o 1, masa para todos los dᶜ y eᶜ extra, y F = 0 a orden dominante no tiene solución. *Numerical, con los límites dichos allí.*
4. **A6 (0, 0) queda detrás.** Su mejor vacío solo aguanta hasta grado 8. Ahí el top vale g justo y el charm cero, pero quedan pares sin masa.
5. **A8 (2, 1) cae por el charm.** Lo cerró otro agente (`a8-vacua`). Mi tabla independiente da el mismo patrón: a orden cúbico cada H_u da masa a dos familias up.
6. **No queda ningún módulo de toro.** Quedan el dilatón y, en V1 y V2, siete combinaciones de campos cargados sin masa hasta grado 12.

| regla | A6 (1, 2) | A6 (0, 0) | B10 |
|---|---|---|---|
| 1. certificados | sí | sí | **no**: FI |
| 2. Yukawas | sí: top a orden 0, una familia | sí: igual | – |
| 3. protón, con paridad | sí, tres paridades | sí, tres paridades | – |
| 4.1 F = W = 0, versión débil (≥ grado 12) | **sí** (V1, V2) | no: hasta 8 | – |
| 4.2 D = 0, solo Y | sí | sí | – |
| 4.3 un Higgs ligero, el resto pesa | **sí**, con ≤ 11 vevs (V1, V2) | no: quedan 7 | – |
| 4.4 top de orden ≤ 2 con ese Higgs | **no** en V1, V2 | sí en V5 | – |

A fila 35 (k_Y = 16/3) **no se ha mirado**: la hermana ya la descarta por las fuerzas.

## 2. Certificados

* **FI.** m² = +g² M_s² q Tr q/(48π²), así que Σ|v|² q = −Tr q/(48π²). El signo coincide con `fi-sign-p.md`. Con él B10 no tiene D = 0: repetí su certificado exacto. Sin más trabajo, fuera.
* **Fuerzas U(1).** Las cargas de los neutros tienen rango 10 de 11: solo Y sobrevive, y ninguna otra es obligada.
* **SU(2) oculto (nivel 1).** Comprobé el argumento de `local-z3xz6-dilaton` y lo comparto: con él entero sobran cuatro dobletes, de Y = −1/2, −1/2, +1 y 0, y la dinámica pide que un producto de dos no sea cero.
  Los seis productos llevan Y. **Tiene que romperlo el vacío, y lo rompen los cinco conjuntos de la tabla.**
* Sin romper tendría b = −1 en (0, 0) y 0 en (1, 2), con 14 y 12 dobletes. Al romperse, no queda sector oculto no abeliano.

**Una regla más estricta que la de la hermana.** Los cambios de imagen usan tres raíces de E₆ por plano, E_a + E_b + E_−a−b, y no nueve: el giro actúa por tres A₂ ortogonales. Las seis elecciones
posibles son una sola órbita del grupo de Weyl que queda, y no hay más elevaciones que las tres conocidas (`frames`). Sube algún orden. *Symbolic el argumento, numerical la comprobación.*

## 3. Acoplos con todos los neutros encendidos

| | A6 (0, 0) | A6 (1, 2) |
|---|---|---|
| Q uᶜ H_u, orden 0 | H₁: Q0 u0; H₆: Q2 u1 | H₁: Q0 u0; H₆: Q2 u2 |
| Q uᶜ H_u, orden 1 | H₂: Q0 u2; H₃: Q1 u1; H₄: Q0 u1 y Q1 u2 | H₂: Q0 u2; H₃: Q0 u1; H₄: Q2 u0; H₅: Q1 u2 |
| el resto | orden 3 o más | orden 3 o más |
| Q dᶜ L | 6 a orden 0, luego 3 | 6 a orden 0, 2 a orden 1, luego 3 |
| L L eᶜ (componentes) | 10 a orden 0, luego 3 | 10 a orden 0, 6 a orden 1, luego 3 |
| uᶜ dᶜ dᶜ (componentes) | 2 a orden 0, luego 3 | 2 a orden 0, 2 a orden 1, luego 3 |
| QQQL, orden mínimo | 2 | 2 |
| uᶜuᶜdᶜeᶜ, orden mínimo | 2 | 2 |
| masa de los D dᶜ extra | rango 4 de 4 a orden 1 | 4 de 4 a orden 1 |
| masa de los eᶜ extra | 5 de 5 a orden 4 | 6 de 6 a orden 2 |
| masa del triplete débil | orden 7 | orden 4 |

* **Una sola familia up tiene masa al orden del top**, si el Higgs ligero es sobre todo H₁ o H₆. En (0, 0), H₁ y H₆ son H68 y H164 de `z3xz6-couplings`, y cada uno da el valor g.
* **No hay gemelos** (`numerical`): D con dᶜ y H_u con L piden órdenes distintos, así que no hay una suma fija que convierta una tabla en la otra.

## 4. Protón

**Paridades.** De los 1 024 conjuntos pares posibles con caracteres de orden 2, 46 por modelo dejan D = 0, solo Y y masas permitidas. **Tres por modelo prohíben udd, QLd y LLe a la vez.** Las paridades 2 y 3 son imagen una de otra.

| | (0, 0): 1 | (0, 0): 2 y 3 | (1, 2): 1 | (1, 2): 2 y 3 |
|---|---:|---:|---:|---:|
| neutros pares | 33 | 27 | 35 | 29 |
| QQQL, orden mínimo | 5 | 2 | 3 | 2 |
| uᶜuᶜdᶜeᶜ, orden mínimo | 5 | 5 | 2 | 2 |
| eᶜ extra: rango máximo hasta 9 vevs | **4 de 5** | **3 de 5** | 6 de 6 (orden 4) | 6 de 6 (orden ≤ 8) |

* Son mínimos sobre todas las copias y con todos los pares encendidos; en un vacío concreto suben. La paridad exige apagar los neutros impares, y por eso el rango de eᶜ de (0, 0) baja: con la regla exacta y paridad, sus pares eᶜ no pesan todos hasta 9 vevs.
* **Dimensión 5** (`heuristic`): con vevs de 0,2 un orden 2 da 0,04. No molesta si las supercompañeras pesan 10⁹–10¹⁰ GeV o más. Con masas de TeV no basta ninguno de estos órdenes.
* Orden 3: hay 4 caracteres por modelo que prohíben udd; ninguno prohíbe QLd y LLe en ninguno de los dos modelos. Ninguno de los que prohíben udd carga W (no son de tipo R). **Órdenes 4, 6 y 9 no están mirados.**
* **Sin paridad** el producto udd × QLd tendría que llegar a orden total 16 o más. No he encontrado ningún conjunto así ni he probado que no lo haya: abierto.

## 5. Vacíos

Cada conjunto tiene D = 0, F = 0 y W = 0 hasta el grado dicho, comprobado con W invariante bajo el SU(2) oculto, acoplos cúbicos g_st/√2 y el resto con módulo 0,5–1,5 y fase al azar (tres sorteos, residuo < 10⁻¹²). Vevs entre 0,03 y 0,36.

| | V1 | V2 | V3 | V4 | V5 |
|---|---|---|---|---|---|
| modelo, paridad | (1, 2), 2 | (1, 2), 2 | (1, 2), 1 | (1, 2), 1 | (0, 0), 1 |
| campos con vev | 21 | 20 | 21 | 24 | 21 |
| F = 0 resuelto hasta grado | **12** | **12** | 8 | 8 | 8 |
| módulos cargados sin masa a ese grado | 7 | 7 | 10 | 11 | 11 |
| SU(2) oculto | roto | roto | roto | roto | roto |
| H_u ligero | H₇ (> 0,99) | H₇ (> 0,99) | H₃ 0,92–0,98; H₂ 0,16–0,26; H₄ 0,08–0,36 | H₇ (> 0,99) | **H₆ puro = H164; H68 = 0** |
| y_t / g_st | 0,003–0,012 | 0,002–0,004 | **0,25–0,35** | 0,004–0,013 | **0,707** (= g) |
| segunda / primera up | 0,1–0,2 | 0,4–0,6 | 0,0004–0,006 | 0,001 | 0 hasta 6 vevs |
| y_b, y_τ / g_st | 0,60–0,71; 0,57–0,70 | 0,70–0,71; 0,64–0,70 | 0,70; 0,46–0,64 | 0,71; 0,71 | 0,71; 0,71 |
| el par ligero pesa a orden | 11 | 11 | > 12 | 10 | 10 |
| D dᶜ, pesados con ≤ 12 vevs | 4 de 4 | 4 de 4 | **3 de 4** | 4 de 4 | 4 de 4 |
| E eᶜ | 6 de 6 | 6 de 6 | 6 de 6 | 6 de 6 | **3 de 5** |
| tripletes fraccionarios | 8 de 8 | 8 de 8 | 7 de 8 | 8 de 8 | **4 de 7** |
| dobletes fraccionarios | 5 de 5 | 5 de 5 | 3 de 5 | 5 de 5 | 6 de 7 |
| singletes de carga 1/2 | 22 de 22 | 22 de 22 | 22 de 22 | 22 de 22 | 23 de 23 |
| triplete débil | sí, orden 11 | sí, orden 11 | sí, orden 7 | sí, orden 11 | no |
| tripletes fraccionarios con masa cúbica | 3 | 3 | 3 | 2 | 3 |
| los demás tripletes, orden | 2, 6, 9, 11, 11 | 2, 6, 9, 11, 11 | 2, 2, 2, 8 | 2, 2, 7, 8, 10, 11 | 7; tres > 12 |

«Pesados» son rangos por emparejamiento: un máximo, con coeficientes genéricos.

**Lo que hay que leer con cuidado**

* **«Pesa» no quiere decir pesado.** En V1 la última masa de eᶜ llega con 10 vevs y las últimas fraccionarias con 11. Con vevs de 0,03–0,25 eso son 10⁻⁹ M_s o menos (`heuristic`). Otros dos pares de Higgs quedan en 10⁻⁷–10⁻⁸ M_s.
  Muchos campos cargados ligeros cambian las fuerzas: ese cálculo no está hecho con estos espectros.
* **El charm en V3** saldría con el cociente correcto en orden de magnitud. Es un sorteo, no una predicción, y V3 no llega a grado 9: el residuo sube a 10⁻³–10⁻².
* **Fuerzas** (información de `local-skeptic`): V5 deja 4 de los 7 tripletes sin masa cúbica, que es lo que (0, 0) necesita (≥ 3). En (1, 2) se pide eᶜ y singletes 1/2 cerca de M_s; **V1 y V2 no lo cumplen**, porque
  cuatro eᶜ esperan a 8 y 10 vevs.
* A grado 13 aparecen en V1 y V2 términos nuevos y F = 0 deja de resolverse (residuo 10⁻⁴–10⁻⁵, |W| ~ 10⁻¹⁶). A todo orden no se cumple con estos conjuntos.

### Los «no», y lo que valen

Programas enteros sobre todos los conjuntos posibles de neutros pares, con condiciones **necesarias**: D = 0; ninguna ecuación F con un solo término dominante (el compañero tiene a lo sumo un vev más); un bloque de ceros que deja un par de Higgs; masas por emparejamiento.
Entre paréntesis, cuántos vevs como mucho dan masa a los otros seis H_u. Sin ese límite el Higgs más ligero no es el que se pide.

| modelo, paridad | exigencia | W hasta | masas hasta | resultado |
|---|---|---:|---:|---|
| (0, 0), 2 y 3 (imagen) | un Higgs ligero | 8 | 8 vevs | imposible |
| (0, 0), 1 | todos los dᶜ y eᶜ pesan | 8 | 10 | imposible |
| (0, 0), 1 | H_u ligero = H₁, H₆, H₂, H₃ o H₄ | 9 | 9 (7) | imposible |
| (1, 2), 1 y 2 | todos los dᶜ y eᶜ pesan | 8 | 8 | imposible |
| (1, 2), 1 y 2 | lo mismo | 8 | **10** | **posible** (V4, V1) |
| (1, 2), 1 | H₁–H₆ ligero y todos los dᶜ pesan | 9 | 9 (5) | imposible |
| (1, 2), 2 | H₁–H₆ ligero, todos los dᶜ y eᶜ pesan | 10 | 10 (8) | imposible |
| (1, 2), 2 | H₁–H₆ ligero y W = 0 | 10 | 10 (5) | solo H₅; su mejor conjunto falla: dos ecuaciones F fijan la misma razón |

* En la última fila, **el siguiente conjunto con H₅ no se ha resuelto**: el programa llegó a su límite de tiempo y lo corté después con la máquina saturada. Es la puerta que queda abierta.
* Sin pedir W = 0 pasan también H₁, H₂ y H₄. Probé tres conjuntos numéricamente y F = 0 no se resolvió (residuo 0,02–0,16).
* «Imposible» no cubre: vevs de tamaño muy distinto, coeficientes de orden superior relacionados o nulos, más vevs de los dichos, ni vacíos sin paridad de orden 2.

## 6. Qué está supuesto

* Coeficientes genéricos por encima del orden cúbico. A orden cúbico son los de `z3xz6-couplings`, todos distintos de cero.
* F = 0 se resuelve orden a orden con supersimetría sin romper. No hay métrica de Kähler ni umbrales.
* Los valores de Yukawas y masas de la tabla usan sorteos independientes por componente: valen como orden de magnitud.
* Las paridades vienen de las reglas de selección. No he comprobado su anomalía discreta.

**Corrección.** Una versión parcial de este informe daba F = 0 hasta grado 12 para V3. Era falso: los términos de grado 9 a 12 no respetaban el SU(2) oculto. Con el W corregido V3 solo llega a grado 8. V1 y V2 no tienen dobletes ocultos completos encendidos y no cambian.

## 7. Orden y recomendación

1. **A6 (1, 2)**: única con F = 0 a grado 12 y sin pares obligados a quedar sin masa. Le falta el top.
2. **A6 (0, 0)**: el top sale solo, pero con paridad sus eᶜ y tripletes extra no pesan.
3. A8, B10: fuera.

**Regla fijada: ninguno.** Ningún conjunto pasa a la vez 4.3 y 4.4.

## 8. Títulos propuestos

* R6540 (numerical): *A6 (0,0) and (1,2) of Z3 x Z6: with all neutral fields on, exactly one up-type family couples at cubic order to each of two H_u copies; no fixed label shift relates the D d^c and H_u L tables.*
* R6541 (symbolic, checked numerically): *Picture changing in the Z3 x Z6 models uses three E6 roots per plane, not nine; the choice is unique up to the kept Weyl group.*
* R6542 (numerical): *A6 (0,0) and (1,2) each have three order-2 matter parities that forbid u d d, Q L d and L L e, with D = 0 and only hypercharge left; lowest QQQL orders 5, 2, 2 and 3, 2, 2.*
* R6543 (numerical): *A6 (1,2) has sets of 20 and 21 vevs with exact matter parity, F = D = W = 0 for generic coefficients through degree 12, one light Higgs pair below 11 vevs and mass terms of full rank for all extra pairs; the light H_u has no up coupling below order 3.*
* R6544 (numerical, bounded search): *A6 (1,2): no set of parity-even vevs meets the leading-order F conditions with a light H_u coupled to the top at order 0 or 1 and all extra d^c and e^c pairs massive (W to degree 9-10, extra masses to 9-10 vevs, the other H_u pairs to 5-8 vevs).*
* R6545 (numerical, bounded search): *A6 (0,0) with a matter parity: not all extra e^c pairs get mass up to 9 vevs; its best set found solves F = 0 through degree 8 only, with y_t = g and no charm mass up to 6 vevs.*

## 9. Siguiente paso

Terminar la última fila de la tabla: A6 (1, 2), segunda paridad, H₅ ligero y W = 0, añadiendo como cortes las parejas de ecuaciones F dependientes (`z3xz6_tops.py`, ya escrito). Si sale un conjunto, resolverlo con `z3xz6_solve.py exact` hasta grado 12.
Si no sale, probar caracteres de orden 4 y 6, que dejan otros neutros encendidos.

## Reproducir

    cd agents/opus-5.5-high/scripts; export PYTHONPATH=.:../../../src OPENBLAS_NUM_THREADS=1
    python z3xz6_yukawas.py frames | content | tables A6-1-2 4
    python z3xz6_vacua.py characters A6-1-2 2,3        # paridades y orden 3
    python z3xz6_inside.py A6-1-2 5                    # órdenes con y sin paridad
    python z3xz6_units.py A6-1-2 1 8 10 weak 500 "D d=4;E e=6"
    python z3xz6_tops.py A6-1-2 1 1,6,2,3,4,5 10 10 "" 100 5 R2
    python z3xz6_vacuum_sets.py                        # tabla de V1 a V5 y el fichero de datos

En los programas las paridades se numeran 0, 1, 2 (aquí 1, 2, 3) y H_u por su copia. Datos: [`z3xz6_yukawas.json`](../data/z3xz6_yukawas.json), con los números de campo de `z3xz6_check_fields.json` y `z3xz6_sib_fields.json`.
Pasa `ruff check`. No hay tests nuevos ni he corrido pytest.

---

## Reglas fijadas antes de calcular (24 de diciembre, primer commit)

Modelos: A fila 6 y B fila 10, k = (2, 2, 10/3), cada uno con sus 3 torsiones y 3 elevaciones (18 en total). A fila 35 (k_Y = 16/3) solo si el mismo programa la admite sin cambios.

«Orden n» es un término con n vevs además de los campos nombrados. Un orden es una cota inferior y un rango es un máximo, con coeficientes genéricos. «Neutro» es toda componente sin carga bajo SU(3) × SU(2) × U(1)_Y.

**Reglas de selección que uso.** (a) Suma de los sectores de θ y φ igual a cero; (b) carga izquierda completa (rango 14); (c) momento H: Σ r = (1,1,1) + n, con n_i ≥ 0 y Σ n_i = N − 3; (d) momento derecho E₆ de la descripción por desplazamientos, conservado salvo los cambios de imagen, cada uno con una raíz permitida por las fases de ∂X^i. No se usa nada que no pueda justificar. Control: los términos cúbicos tienen que ser invariantes bajo todo el grupo gauge, y la lista de campos tiene que reproducir el contenido ya comprobado.

**1. Certificados.** Un modelo sigue si a la vez
* D = 0 (con el U(1) anómalo y su signo) tiene solución con vevs neutros;
* los vevs de una solución así dejan Y como única fuerza U(1) y ningún grupo no abeliano cargado bajo Y. Un grupo oculto sin romper se anota, no elimina;
* se dice cuántos módulos de toro hay.

**2. Yukawas.** Tabla doblete a doblete con todos los neutros encendidos. Un modelo sigue si existe un H_u tal que
* el top sale a orden 0, 1 o 2 y, en ese orden, el rango de la matriz up con un solo monomio (o el conjunto de monomios que un vacío no pueda separar) es 1;
* el mismo Q tiene acoplo down con algún H_d, y ese H_d da masa a algún leptón cargado; los dos a orden mayor o igual que el del top.
Se anota si D y H_u, dᶜ y L, Q, uᶜ y eᶜ tienen etiquetas iguales salvo una suma fija («gemelos»). Con gemelos, el modelo no se elimina, pero baja al final de la lista.

**3. Protón.** B es uᶜdᶜdᶜ; L es QLdᶜ, LLeᶜ y L H_u. Un carácter discreto (orden 2^a 3^b, R incluidos), módulo hipercarga, **pasa** si
* los neutros pares bastan para D = 0 y para dejar solo Y;
* permite el top, una masa down y una de leptón;
* permite masa a todos los pares extra, o como mucho deja un par de Higgs;
* prohíbe B o prohíbe L entre los campos ligeros.
Sin carácter, un vacío todavía pasa si el producto B × L tiene orden total N ≥ el que piden los límites de protón para m_S = 10¹⁰ GeV y v = 0,2 (se calcula al llegar). QQQL y uᶜuᶜdᶜeᶜ se anotan.

**4. Vacíos.** A, conjunto de neutros con vev, **pasa** si
1. ningún monomio de W cabe en A ni es lineal en un campo fuera de A (F = W = 0) a todo orden; versión débil, aparte: hasta orden 12 o más, dicho;
   se admiten también conjuntos con términos lineales si las ecuaciones F tienen solución genérica; se cuentan aparte;
2. D = 0 con todo A encendido, y solo queda Y;
3. queda exactamente un par ligero H_u–L/H_d; todos los demás pares pesan, incluidos los de carga fraccionaria. Se dice a qué orden. Versión débil: solo los pares de carga entera;
4. top de orden ≤ 2 con el H_u ligero y una sola familia a ese orden; bottom y tau a orden mayor o igual, y ≤ 4;
5. protón según el punto 3.
Un «no» solo vale si la búsqueda recorre todos los casos; lo cortado por tiempo se llama «abierto».

**5. Sector oculto.** Grupo que deja el vacío, materia y b. Es información: no elimina.

**Orden de la lista.** Primero los que pasan 4 completo; luego los que pasan 1, 2 y 3; dentro, menor orden del top, una sola familia, menos pares de sobra. **Recomendación:** uno si pasa 1, 2, 3 y la versión débil de 4; ninguno en otro caso.
