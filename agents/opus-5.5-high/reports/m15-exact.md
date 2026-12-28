# M15 tiene un cero con la serie bajo control, pero lo sostienen productos de grado alto que siguen sorteados

> **Nota (integración 37, 28 de diciembre de 2026).** Los once productos pedidos ya están calculados y el cero aguanta moviéndose: ρ = 0,28 (R8945). De los 53 «sin método», 47 ya lo tienen (R8947). **Corrección:** los sorteos de los puntos B y D de `m15-window` se hicieron con g_st = 1,121, no 1,585; así su ρ guardado es 0,87 y 1,07.

> **Nota (integración 35, 28 de diciembre de 2026).** (1) Registrado como R8800 a R8809. R8801 entra como *numerical*, no *symbolic*: son enteros exactos que lista un programa, igual que R8707. (2) **Los puntos A a E de este informe son los de `relations-4`** (`relations4_full.json`). `m15-window` usa las mismas letras para otros puntos: R8804 no habla de sus B y D, que siguen sin resolverse con los coeficientes calculados. Lo que sí les toca es la sección 2 (ninguna W cortada a grado 9 o menos tiene un cero controlado) y su ρ, de 0,84 a 1,75.

Tarea `m15-exact`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs propuestos R8800 a R8809, sin revisar. Continúa [relations-4.md](relations-4.md) y [degree6-audit.md](degree6-audit.md). M15 = 3D9BBDB6B447.

**No es un vacío de la cuerda.** Es un cero de una W con 116 productos calculados y 1112 sorteados. Lo nuevo es que el cero deja de depender de cuánto valgan los sorteados.

| impuesto | deducido | qué lo tumbaría, y si se buscó |
|---|---|---|
| D = 4, supersimetría, los 51 campos neutros con vev, dilatón y tamaños internos fijos a mano | ninguna W cortada a grado 9 o menos tiene un cero controlado | un segundo término independiente de F₃₅ a grado 9 o menos. **Buscado** en la lista completa: no hay |
| reglas de selección conocidas; coeficientes de grado 3 a 7 calculados donde se pudo | con términos de grado 10 a 18 sí lo hay: ρ = 0,257 | una regla exacta que anule a la vez los productos que dominan. **Buscado en parte**: salió un cero exacto, se quitó y el punto aguantó |
| tamaño de los sorteados: (g_st·Λ)^(k−3), con g_st = 1,12 y Λ = 2,2353 | el cero sigue ahí con tamaños de 0,1 a 10 veces esa ley y fase libre, 20 de 20 | un sorteo que lo pierda. **Buscado** en 60 sorteos: ninguno |
| crecimiento de los coeficientes no mayor que esa ley | los términos no puestos mueven poco el punto | coeficientes que crezcan 4 veces más deprisa por campo. **No comprobado** |

# Resultado

**Lo que falla.**

* **Los cinco puntos guardados no son ceros.** Con los coeficientes calculados ninguno resuelve F = 0, y Newton no encuentra un cero cerca. En cuatro de los cinco, términos de grado 12 a 19 que la lista no incluía son mayores que los incluidos. En A, hasta 300 veces.
* **Los coeficientes que hacen falta no se han calculado.** En el cero nuevo dominan 29 productos calculados y 159 sorteados. De los sorteados, 106 tienen dos campos twist o menos, y once de ellos son de grado 7 u 8. Los otros 53 tienen cuatro o más, y para esos no tengo método.
* **El cero controlado es malo para la física.** Deja una pareja d a unos 7·10⁷ GeV. Las fuerzas fallan por unas 4 unidades de 1/α. No usé ninguna de las dos cosas para buscar el punto.

**Lo que sale.**

* **La pregunta «qué coeficientes deciden» tiene una respuesta corta: ninguno por sí solo.** Quité uno a uno (dividido por 1000) los 188 productos que pesan más de un 5 % en alguna ecuación. El cero sobrevive a los 188.
* **Hay un cero completo con la serie ordenada:** V = 1·10⁻¹⁴⁰, vev mayor 0,21, ρ = 0,257. En los puntos guardados ρ iba de 0,85 a 1,04.
* **Sus vevs están muy jerarquizados**, de 0,21 a 2·10⁻¹¹. Por eso un término de grado 14 con vevs grandes puede pesar lo mismo que uno de grado 3 con vevs pequeños.

| pregunta | respuesta | estado |
|---|---|---|
| ¿Qué se calculó? | en los 51 vevs, 172 términos de F de grado 5 a 7 | *symbolic* (forma cerrada) y *numerical* (integrales con error) |
| ¿Hay cero controlado a grado 9 o menos? | no | *symbolic*, lista completa |
| ¿Lo hay con más grados? | sí | *numerical*, con coeficientes sorteados |
| ¿Aguanta sin mover el punto? | residuo 0,02 al poner lo que faltaba | *numerical* |
| ¿Hay certificado de existencia? | no: solo cubre variaciones de una parte en 10⁵, y en otro punto | intento fallido |

## 1. Qué se calculó

La tabla de degree6-audit cubría 42 vevs. La extendí a los 51 y a grado 7 ([datos](../data/m15_exact_coefficients.json)).

* **Grado 5:** 6 productos exactos. Los otros 5 tienen cuatro campos twist y no se pueden calcular con lo que tenemos.
* **Grado 6:** todos menos 25.
* **Grado 7:** 69 integrales. Quedan 95 fuera, casi todas por tener cuatro o seis campos twist.
* **Control:** la simetría gauge oculta liga unos coeficientes con otros. Comprobé 189 de esas relaciones y no falla ninguna.

Los errores de las integrales salen de comparar bloques. A grado 7 los multipliqué por tres, porque la auditoría encontró uno demasiado pequeño. Los coeficientes compatibles con cero no los cuento como calculados al buscar el cero.

## 2. Por qué no basta con grado 9

**Un término que es otro multiplicado por vevs no ayuda.** Tomo F = a·x + b·x·y con y pequeño. Eso es a·x·(1 + algo pequeño), y no se anula nunca. Para anular una ecuación hacen falta dos términos que no sean múltiplo uno del otro. Los llamo independientes.

Conté los términos independientes de las 28 ecuaciones ([tabla](../data/m15_exact_table.json)):

| ecuación | primer término | segundo independiente |
|---|---|---|
| 35.0 | v12·v41·v74.1, grado 4 | **grado 10** |
| 70.0, 102.1 | grados 7 y 3 | grado 9 |
| 6.1, 56.0, 56.2 | grados 3, 7 y 7 | grado 8 |
| las otras 22 | grados 3 a 6 | grado 7 o menos, ya calculado |

F₃₅ solo tiene un término independiente hasta grado 9. Un cero de W cortada ahí exige que las correcciones sumen −1, es decir, que la serie no esté bajo control. **Eso explica por qué los puntos guardados salían siempre con ρ cerca de 1.** (*Symbolic.*)

**Tres ecuaciones sobran.** F de 12.1, 56.0 y 56.2 se siguen de las demás por la simetría gauge oculta. Por ejemplo, v6.2·F6.1 + v102.2·F102.1 + v114.2·F114.0 + v56.1·F56.0 + v81.2·F81.1 = 0, con los signos de cada componente. (*Symbolic*, comprobado con números.) Quedan 25 condiciones contra 35 incógnitas complejas: 10 direcciones libres.

## 3. Cuándo está la serie bajo control

El vev mayor no es la medida buena. Un cambio gauge complejo agranda unos vevs y achica otros sin tocar W. Lo que cuenta son los productos neutros de vevs. Defino ρ como el producto neutro más fuerte por campo, con g_st·Λ en cada vev. Un término con k campos más es menor al menos en ρᵏ.

| punto | ρ | lo que faltaba por encima de grado 11, frente a lo incluido |
|---|---:|---|
| A | 0,85 | hasta 300 veces |
| B | 0,91 | 1,9 veces |
| C | 1,04 | menor que 0,3 |
| D | 0,92 | 28 veces |
| E | 0,94 | 100 veces |
| **nuevo** | **0,257** | mueve los vevs un factor 1,05 |

Las veces de A a E suponen la ley de tamaños para lo que no se conoce. (*Numerical* con esa hipótesis.)

**¿El tamaño de los vevs se elige?** El global no. Lo fija la carga anómala, y a eso se ajusta el vev mayor. Lo que se elige es el lugar en las 10 direcciones libres, y de él depende ρ. Con g_st = 1,585, que es más realista, el mismo cero tiene ρ = 0,36.

## 4. El cero nuevo

**Cómo salió.** Partí de 20 arranques con W a grado 9 y 13 dieron un cero. Bajé ρ en cada uno. Luego añadí los términos dominantes de cualquier grado, encontrados con programación entera, y volví a bajar ρ. Seguí así los cuatro mejores. Uno bajó sin tope: ρ = 0,24, 0,09, 0,03, hasta 0,0009. Los otros tres se pararon entre 0,65 y 0,70 (dos de ellos los corrí solo con la versión que se corrige en la sección 7). En el que bajó, el número de términos nuevos por paso cae de 105 a 0.

Me quedo con el tramo ρ ≈ 0,26. Más abajo los vevs pequeños se hunden y aparecen parejas ligerísimas.

**Estabilidad al añadir términos, sin mover el punto.** Esta es la prueba que cuenta. Reajustado, el residuo es siempre cero.

| paso | residuo mayor sin mover el punto | factor que se mueve un vev al reajustar |
|---|---:|---:|
| 1 | 0,27 | 2,07 |
| 2 | 0,10 | 2,09 |
| 3 | 0,064 | 1,16 |
| 4 (final) | 0,019 | 1,05 |

En cada paso entran los términos de cualquier grado que faltaban y que moverían un vev más de un 10 %. La búsqueda se detiene en seis por ecuación. En el último paso, cuatro ecuaciones (11.0, 11.2, 77.1, 119.1) aún podían tener más.

**Ordenar por grado va mal aquí.** Cortando la W final a grado 12 y añadiendo solo el 13, sin mover el punto, el residuo es 0,86. De 16 a 17 baja a 0,05. Ordenando por tamaño, el corte en el 1 % deja un residuo de 0,02.

**Variar los sorteados.** Seguí el cero mientras cambiaban a la vez los 1112 productos sorteados:

| variación | sobreviven | cambio mayor de un vev | ρ |
|---|---:|---:|---:|
| 0,5 a 2 veces, sin fase | 20 de 20 | 3 | 0,25 a 0,29 |
| 0,5 a 2 veces, fase libre | 20 de 20 | 12 | 0,25 a 0,36 |
| 0,1 a 10 veces, fase libre | 20 de 20 | 24 | 0,22 a 0,35 |

En el mejor cero sin términos altos (ρ = 0,62) y con 0,5 a 2 veces y fase libre sobrevivían 3 de 8. Con 0,1 a 10 veces sobrevivían 8 de 8: es una muestra pequeña y allí no saco conclusión.

**Los que más mueven el punto.** 25 productos cambian algún vev más de un 50 % cuando su coeficiente cambia en un factor e. De ellos, 17 están calculados. Los ocho sorteados son el objetivo natural:

* 2.1·12·24·41·41·81·101·103·104, grado 9
* 54.1·2·24·26·41·48·86·103·104, grado 9
* 35.0·12·41·41·48·67·86·100·103·104, grado 10, cuatro twist
* 81.1·0.2·2·13·48·48·56·86·108, grado 9: **el que más mueve las masas** (la suma de logaritmos de las parejas d cambia 2,4 y la de los dobletes, 4,2)
* 32.0·0.2·26·41·48·67·100, grado 7, cuatro twist, y tres más de grado 10 a 15 (lista en los [datos](../data/m15_exact_zero.json))

Aquí solo cuento el efecto a través de los vevs.

**¿Puede alguno ser cero?** Pasé la regla cerrada a los dominantes que admite, hasta grado 11. Encontró un cero exacto, 114.3·0.2·2·12·13·42·48·48·59·69·103. Lo quité y el punto se movió un factor 1,05. Los que tienen cuatro twist no se pueden probar, y ocho resultaron demasiado lentos. Que la regla no vea un cero no demuestra que no lo haya.

## 5. Observables reservados

No intervinieron en la búsqueda. Son la única prueba, y falla.

* **Parejas pesadas** (en unidades de g_st·M_s, términos hasta grado 9): las d van de 0,05 a 1·10⁻¹⁰. La pareja e 4–75 queda en 5·10⁻¹⁵, unos 3 TeV.
* **Fuerzas**, con las condiciones de `m15-window`: la de los e pide compañeras hacia 10⁵ GeV. Con ese valor, la de los d falla por 26 en el logaritmo, unas 4 unidades de 1/α.
* **Protón:** no lo calculé. Una pareja d a 7·10⁷ GeV es peligrosa si se acopla a la materia ligera.

También puse en esta medida los puntos guardados de `m15-window`. Con su g_st = 1,585 tienen ρ entre 0,84 y 1,75, casi todos por encima de 1. Coincide con lo que ese informe ya advierte.

## 6. Elegido y reproducido

* **Elegido:** 159 productos sorteados que dominan, el lugar en 10 direcciones complejas y g_st.
* **Reproducido:** nada medido. El cero no predice ningún número.

## 7. Un error mío que conviene recordar

La primera versión de esta rama llevaba productos de grado 5 que la regla cerrada anula, como 0.3·12·37·41·108. Mi búsqueda de términos altos los volvía a meter porque solo miraba cargas. Lo corregí: hasta grado 9 solo se admite lo que está en la lista. La rama se rehizo entera y sigue bajando.

## 8. Qué separa esto de un vacío de la cuerda

1. **Los productos dominantes.** 159 sin calcular, 53 de ellos sin método.
2. **El crecimiento de los coeficientes a grado alto.** Supongo la ley (g_st·Λ)^(k−3). Con ρ = 0,26 hay margen de casi 4 por campo, menos lo que crezca el número de términos.
3. **Una prueba de existencia** que cubra los errores de los calculados y el rango de los demás.
4. **Dilatón, tamaños internos y ruptura de la supersimetría**, que aquí están puestos a mano.
5. **La física del punto**, que falla en fuerzas y tiene parejas demasiado ligeras.

## Registro propuesto

* R8800 *M15: calculated coefficients of W to degree 7 on 51 neutral fields; 189 hidden-symmetry identities hold* (numerical)
* R8801 *M15: F of 35.0 has a single independent term up to degree 9, so no zero of W cut at degree 9 or less is controlled* (symbolic)
* R8802 *M15: three of the 28 F equations follow from the others by the hidden gauge symmetry* (symbolic)
* R8803 *Growth of the W series is set by neutral products of vevs, not by the largest vev; a linear programme gives the rate rho* (symbolic)
* R8804 *M15: the five stored zeros of relations-4 do not survive the calculated coefficients; in four of them terms above degree 11 exceed the listed ones* (numerical, size law assumed)
* R8805 *M15: a complete zero with rho = 0.257 once leading terms of any degree are included, drawn coefficients* (numerical)
* R8806 *That zero survives 60 of 60 joint variations of all drawn coefficients and the removal of any single leading product* (numerical)
* R8807 *Adding the missing terms without moving the point leaves a residual of 0.019* (numerical)
* R8808 *At that zero 159 drawn products lead; 106 have at most two twist fields and 53 have no known method* (numerical)
* R8809 *At that zero the forces miss by about 4 units of 1/alpha and one d pair is near 7e7 GeV (held-out observables)* (numerical, masses to degree 9)

R8804 afecta a los puntos registrados de relations-4: conviene añadir allí esta limitación.

## Siguiente paso

Calcular los once productos dominantes de grado 7 y 8 con dos campos twist o menos, empezando por 32.0·24·41·101·102·103·104 y 77.1·0.2·2·13·48·86·89·108. Después, 81.1·0.2·2·13·48·48·56·86·108 y su compañero con 2·110, que son los que más mueven las masas. Por separado, bajar por las direcciones libres desde este cero con las fuerzas como condición y ver si ρ se mantiene por debajo de 0,5.

## Reproducir

Guiones: [m15_exact_branch.py](../scripts/m15_exact_branch.py) (`pool`, `down`, `complete`, `judge`, `store`), [m15_exact.py](../scripts/m15_exact.py), [m15_exact_zero.py](../scripts/m15_exact_zero.py), [m15_exact_box.py](../scripts/m15_exact_box.py), [m15_exact_table.py](../scripts/m15_exact_table.py). `store` necesita `m15_window.py`, de la rama de esa tarea. Semilla 1, arranque 19.

Prueba ejecutada: `python agents/opus-5.5-high/scripts/m15_exact_test.py`. Rehace V con 60 cifras solo con los datos guardados (8·10⁻¹⁰¹), comprueba las dos identidades y que cada término marcado como calculado esté en la tabla.
