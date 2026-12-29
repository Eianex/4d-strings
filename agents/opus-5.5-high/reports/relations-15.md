# El U(1) anómalo no ata las masas al protón: tras F y D quedan de 19 a 76 números libres. Pero en tres de ellas obliga a dos parejas de tripletes a pesar como la cuerda, y deja a cinco de las 13 sin vacío

> **Nota (integración 48, 29 de diciembre de 2026).** Registrado como R9860 a R9869. Repetidas las 16 pruebas dirigidas: pasan. R9866 entra como *numerical*. **Corregido (R9868, R9894):** la prueba C miraba campo a campo; en a 58 y b 55 con k_Y = 8/3 los tripletes obligados sí impiden juntar las fuerzas. La lista de 13 cuerdas estaba incompleta: son 16 (R9896).

Tarea `relations-15`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9860 a R9869, solo propuestas (R9870 a R9879 libres). Un autor, sin revisar. Dos declaraciones previas, commits 50376ab1 y 7c4c6c9a, copiadas al final. Continúa [relations-14.md](relations-14.md). Nombres cortos: c 28 es A5⁴D4 c 28; a 58 es A7²D5² a 58, y así las demás. c 45 es M25.

| Impuesto | Deducido | Contraejemplo que lo tumbaría, y si se buscó |
|---|---|---|
| Giro derecho (1/3, 1/3, 1/3), punto E6, D = 4, tres familias, fuerzas que pueden juntarse (13 cuerdas) | Las 13 tienen U(1) anómalo. **En cinco, D = 0 es imposible sin romper el Modelo Estándar** | Un campo neutro con la carga que falta. Mirados todos: ninguno |
| Lo mismo, F = 0 con todos los términos de 3 y 4 campos y D = 0 | En las ocho restantes, soluciones con **entre 19 y 76 números complejos libres** (en c 5, solo con una de sus dos hipercargas). Los observables son 16 | Un vacío aislado con tres familias. No hallado; **no excluido** |
| Solo D = 0, sea cual sea W | En c 28, a 58 y b 55 (k_Y = 8/3), dos parejas de tripletes d pesan **M ≥ (√3/2π) g/√α' ≈ 3,4·10¹⁷ g² GeV** en todo el conjunto | Un punto con D = 0 y ese campo (o los dos) apagado. Imposible, por programa lineal |
| Lo mismo | Ninguna cota **superior** para los campos que dan masa a tripletes. No hay relación con el protón | Un campo de ese tipo acotado por arriba. Buscado en todos: ninguno |
| Puntos hallados en las ocho cuerdas | La masa del triplete más ligero, el desajuste de las fuerzas y el Yukawa mayor **se mueven por separado** | Rango menor que el número de cantidades. Solo c 28 tiene una fija: la masa del triplete, en el valor mínimo |

**D = 4, el giro, las tres familias y el Higgs ligero están impuestos.**

# Resultado

**Veredicto: cerrado por cuenta a nivel árbol y hasta cuatro campos, en los vacíos hallados. No es una prueba para todo vacío.** Una relación entre masas, fuerzas y protón pediría menos números libres que observables. Hay más en todas las cuerdas con vacío, y además las tres cantidades clave se mueven por separado.

Dos hechos que no esperaba y sirven:

1. **Cinco de las 13 cuerdas no tienen vacío supersimétrico con el Modelo Estándar intacto.** Una carga y suma lo mismo de signo en todos los campos neutros, y el U(1) anómalo pide el signo contrario. Son A5⁴D4 a 9, b 10, b 13, c 34 y c 39. Una sexta, c 36, solo lo tiene si rompe las fuerzas ocultas que debían confinar las cargas ±1/2.
2. **El tamaño que fija el U(1) anómalo puede pasar directo a una masa.** En c 28 un solo campo aporta la carga que hace falta, y ese campo da masa a tripletes. La masa mínima sale de g y de las cargas, sin elegir nada. No depende de W ni del punto.

## 1. Los símbolos

- *Plano* y *punto*: estados sin girar y girados, cada uno en tres copias. Hay cuatro *sectores*: planos y puntos de clase 0, 1 y 2.
- *Campo neutro*: el que no siente el Modelo Estándar. Solo esos pueden encenderse. N es cuántos hay, sin contar copias.
- F = 0 y D = 0: condiciones para que el vacío sea supersimétrico. W es la función de la que salen las F.
- *Número libre*: dirección compleja en la que F y D siguen siendo cero, quitando las que deshace un giro de gauge.
- α': la constante de la cuerda. 1/√α' = g M_P/2, con M_P = 2,4·10¹⁸ GeV.

## 2. La cuenta, sobre papel

**Fórmula.** En un vacío v, llamo H a la matriz 3N × 3N de segundas derivadas de W. Las direcciones sin masa son

    d(v) = 3N − rango H(v) − (generadores de gauge rotos)

El número de libres es como mucho d(v). Es igual si el rango no cambia al moverse. *Symbolic.*

**El U(1) anómalo cuenta como un U(1) más.** Quita una dirección compleja: fija un tamaño y se come una fase. No quita más. *Symbolic.*

**Un vacío aislado** necesita rango H = 3N − (rotos), el máximo que deja la simetría de gauge. No hay razón general que lo prohíba. **No he encontrado una cota inferior útil que valga para todo soporte.**

**Familias que no necesitan coeficientes.** *Symbolic:*

- Con tres campos, W usa el tensor ε. Si las tres copias de cada sector son proporcionales, φ_(A,i) = x_A n_i, entonces F = 0 para cualquier x, porque ε se anula con dos vectores iguales.
- Con cuatro campos, W toma uno de cada sector. Si un sector está apagado, solo quedan tres ecuaciones sobre las direcciones n, sin las x ni los coeficientes.
- Libres: suma de los N encendidos, más 2 por sector encendido (o 3 en total en el segundo caso, con tres sectores encendidos), menos los generadores rotos.

**Términos.** Los de cuatro campos existen y no se anulan. Los de cinco no existen (R9541). Aquí hay una comprobación nueva: la invariancia bajo las fuerzas ocultas deja un solo número por grupo de términos y reproduce los tamaños 1, 1/2, 1 de R9543 con error cero en todos los acoplos usados. *Numérico.* Los signos relativos entre grupos no se calculan; elegí unos con semilla fija.

## 3. Las 13 cuerdas

*Numérico. «Familias» es la cota por papel. «Libres» es lo que mide el rango en vacíos resueltos con residuo menor que 10⁻¹¹.*

| cuerda, k_Y | D = 0 | familias, 3 campos | familias, 3 y 4 | libres, 3 y 4 campos |
|---|---|---:|---:|---|
| a 9 (14/3), b 10 (8/3 y 11/3), b 13 (11/3), c 34 (14/3), c 39 (11/3) | **no** | | | |
| c 28 (11/3) | sí | 22 | 8 | al menos 19, como mucho 25 |
| c 36 (11/3) | solo rompiendo el grupo que confina | 14 | 14 (*) | **76**, y 75 en otro punto |
| c 45 (11/3) | sí | 30 | 14 | **21**; hay puntos con 24, 26 y 34 sin confirmar |
| a 58, b 55 (8/3) | sí | 14 | — | **45 y 47** |
| a 58, b 55 (11/3) | sí | 32 | 19 | al menos 27 en los puntos típicos |
| a 66, b 38 (14/3) | sí | 12 | 5 | **62** |
| c 5 (14/3), confina A1 | sí | 12 | 6 | al menos 19 |
| c 5 (14/3), confina A1 + A3 + A3 | sí | 11 | 6 | **sin cerrar:** cota inferior 6 |

(*) c 36 no tiene términos de cuatro campos entre neutros.

- En **negrita**, el rango no cambió al andar tres pasos y volver a resolver. Donde pone «al menos», eso solo se cumple moviendo los campos ya encendidos. La semilla es fija y todos los arranques están guardados, 20 por fila.
- La cota de las familias es menor que la medida porque muchos campos tienen sus tres copias libres.
- a 58 y b 55 dan los mismos números, y también a 66 y b 38. Parecen la misma cuerda escrita de dos formas; no lo he demostrado.
- **«Que conserven tres familias».** Con uno y dos vevs, solo c 36 da masa a todas las parejas de u, d, e y dobletes. En c 45 quedan tres parejas e y, en el punto guardado, un solo par de Higgs. En las demás sobran parejas ligeras. Vevs más altos podrían darles masa.

**Los términos de seis campos**, por reglas de selección:

- a 66 y b 38: **no hay ninguno permitido** entre campos neutros. Las 62 direcciones siguen libres hasta seis campos. *Numérico, lista completa.*
- a 58 y b 55 (8/3): 38 términos. Levantan como mucho 17 direcciones a segundo orden; quedan 30.
- c 36 y c 45: podrían levantarlas todas. No decide.
- c 28 y c 5: ninguna a segundo orden en el punto guardado.

Es una cuenta *heurística*: usa coeficientes cualesquiera, y sumar esos términos también movería el punto.

## 4. Lo que fija el U(1) anómalo

**La condición.** Con p la carga de cada campo y A la suma de todas,

    Σ |v|² p = − A / (48 π² α')

Sale de ξ = g² Tr Q M_P²/(192 π²). No aparece g. La forma M_s² Tr Q/(192π²) está en [2302.10075](https://arxiv.org/abs/2302.10075), que solo he consultado en el extracto del buscador. La normalización tiene en la literatura una ambigüedad de √2, ya anotada en nuestro registro; movería las masas de abajo en 2^(1/4) o √2.

**Cotas exactas** (programas lineales, valen para todo W):

- La suma de |v|² nunca baja de un valor entre 0,076/α' y 1,14/α', según la cuerda. **No hay máximo en ninguna.**
- Ningún campo que dé masa cúbica a tripletes tiene máximo. Por eso no hay M_T ≤ algo.
- Sí hay **mínimos para campos concretos**, que no esperaba:

| cuerda | pareja obligada a pesar | |v|² mínimo |
|---|---|---|
| c 28 | dos de d | 3/(4π²α') = 0,0760/α' |
| a 58, b 55 (8/3) | dos de d: dos campos suman al menos 0,152/α', luego uno llega a 0,0760/α' | el mismo |
| a 58, b 55 (8/3) | al menos cuatro singletes de carga ±1/2 | 0,0760/α' |
| c 5 | dos de dobletes | 0,0760/α' |

**Por qué son dos parejas.** El bloque g ε_ijk v_k tiene dos valores iguales, g|v|. Añadir filas y columnas a una matriz no baja sus mayores valores. Así que las dos parejas más pesadas pesan al menos

    M ≥ g · (√3 / 2π) / √α' ≈ 3,4·10¹⁷ g² GeV

*Symbolic más programa lineal; supone términos cinéticos canónicos y que ningún término de orden alto cancela el bloque.*

En c 5 con A1 + A3 + A3 el campo tiene además máximo igual al mínimo: **esa |v| está clavada**. Es la única igualdad de este tipo que he visto, y es de dobletes extra, no de quarks.

## 5. ¿Sirve para una relación?

**Fuerzas (prueba C, una vez).** Pongo esas parejas en su masa mínima y repito la cuenta a un lazo de R9551. (Los tripletes de a 58 y b 55 no entraron: la prueba miraba campo a campo.) **Las ocho cuerdas siguen pudiendo juntar las fuerzas, con el mismo 1/α.** No excluye ninguna. Era lo esperado: con 1/α = 5 la masa mínima coincide con la escala de la cuerda, y sobran otras parejas.

**Protón.** El mínimo es para los dos tripletes **más pesados**. La desintegración la manda el más ligero, y ese no tiene cota. La comparación con el protón que declaré necesitaba una cota superior, que no existe, así que no la he hecho.

**Independencia.** Derivadas a lo largo de F = D = 0. Solo en c 36, a 58 y b 55 (8/3), a 66 y b 38 está comprobado que esas direcciones se pueden seguir; en las demás es a primer orden:

| cuerda | cantidades que se mueven | rango |
|---|---|---:|
| c 36, a 58 y b 55 (8/3) | dos combinaciones de fuerzas, triplete más ligero, y_t | 4 de 4 |
| a 66, b 38, c 5 (A1) | dos combinaciones, triplete, y_b | 4 de 4 |
| a 58 (11/3) | las cinco | 5 de 5 |
| c 45 | dos combinaciones, triplete, y_b | 4 de 4 |
| c 28 | dos combinaciones; la masa del triplete está fija en el mínimo de la sección 4 | 2 de 2 |

No cuento y_t en c 45 ni los Yukawas de c 28 porque valen cero en el punto. En b 55 (11/3) no hay tripletes con masa en el punto. En c 5 con A1 + A3 + A3 el punto guardado casi no enciende campos y no lo uso.

**Elegidos frente a reproducidos:** ninguno y ninguno. No se ha ajustado ningún dato.

## 6. Expectativas falladas

- Esperaba solución de D = 0 en casi todas. Fallan cinco de 13.
- Esperaba que el U(1) anómalo no acotara ningún campo concreto. Acota algunos por abajo.
- Esperaba entre 20 y 60 libres. Hay de 19 a 76.
- Esperaba que los de seis campos pudieran levantar casi todo. En a 66 y b 38 no hay ninguno.

## 7. Límites

- **Cuenta en vacíos hallados, no en todos.** Un vacío aislado en otro sitio no está excluido. En relations-14 ya había soportes de a 17 que pasaban la cuenta.
- Contar más números que observables no basta por sí solo. Por eso miro también el rango, pero solo para cinco cantidades. Las 13 de sabor no están todas: muchas masas valen cero a este orden.
- Los vevs suman |v|² cerca de 1 en unidades de la cuerda. Los términos de más campos **no son pequeños**.
- D = 0 está resuelto con todos los generadores ocultos. El criterio de las cinco cuerdas sin vacío usa campos elementales: un condensado de una fuerza oculta podría aportar la carga.
- Las cotas de masa son a nivel árbol. El dilatón, aparte, sigue suelto.
- Vacíos en doble precisión. En los puntos en negrita el menor valor no nulo es 1,2·10⁻⁵ del mayor, y los nulos quedan por debajo de 10⁻¹³.
- El programa de las matrices de masas se probó antes en puntos que no convergían; esos resultados se tiraron.

## 8. Títulos propuestos

| ID | estado | título |
|---|---|---|
| R9860 | numerical | *All 13 strings of the class whose forces can meet have an anomalous U(1); in five of them (A5^4 D4 a 9, b 10, b 13, c 34, c 39) no vacuum values of elementary Standard Model neutral fields give D = 0* |
| R9861 | numerical | *A5^4 D4 c 36 has D = 0 only if the hidden factors that confine the half charges are broken* |
| R9862 | symbolic | *In that class F = 0 with three and four fields has coefficient-free families: copies proportional inside each sector, and one sector off with three equations on the copy directions* |
| R9863 | numerical | *Flat directions after F (three and four fields) and D at solved vacua: 76 in c 36, 62 in a 66 and b 38, 45 and 47 in a 58 and b 55 (k_Y = 8/3), 21 in c 45, at least 19 in c 28 and at least 27 in a 58 and b 55 (k_Y = 11/3); 16 observables* |
| R9864 | numerical | *Hidden gauge invariance alone fixes the relative sizes 1, 1/2, 1 of the four-field couplings in these strings: independent check of R9543* |
| R9865 | numerical | *a 66 and b 38 have no neutral term of six fields allowed by the charges: their flat directions survive to that order* |
| R9866 | symbolic + numerical | *A5^4 D4 c 28: D = 0 alone forces two pairs of colour triplets to weigh at least (sqrt(3)/2 pi) g/sqrt(alpha'), about 3.4e17 g^2 GeV, for any superpotential without cancelling higher terms; the same in a 58 and b 55 (k_Y = 8/3), and for doublets in c 5* |
| R9867 | numerical | *In the eight strings with D = 0 no field with a three-field triplet mass is bounded from above: the anomalous U(1) gives no upper bound on triplet masses and no proton bound* |
| R9868 | numerical | *The forced heavy pairs do not change the largest 1/alpha at which the forces can meet at one loop* |
| R9869 | numerical | *At the stored vacua the two force combinations, the lightest triplet mass and the largest Yukawa coupling have full rank along the flat directions of c 36, a 58 and b 55 (k_Y = 8/3), a 66 and b 38: no tree-level equation among them there; to first order also in c 45, a 58 (k_Y = 11/3) and c 5* |

R9863 a R9869 dependen de R9551 y R9543; R9862, de R9541 y R9542; R9866 a R9868, de R9860.

## 9. Mapa

- «El U(1) anómalo y las F fijan una relación entre masas, fuerzas y protón»: **apartado**, por la cuenta en los vacíos hallados.
- A5⁴D4 a 9, b 10, b 13, c 34, c 39: **descartado** como vacío supersimétrico con campos elementales.
- A5⁴D4 c 36: **apartado**: su vacío deja sueltas las cargas ±1/2.
- A5⁴D4 c 28: **en reserva**: con a 58 y b 55 (8/3), tiene una masa mínima de triplete que sale de las cargas.
- M25 (c 45), a 58, b 55, a 66, b 38, c 5: **en reserva**, sin cambio.

## 10. Siguiente paso exacto

Dejar de buscar igualdades y buscar **obligaciones por carga**, como la de c 28, que no dependen de W. La pregunta: ¿en qué cuerdas el mismo campo que el U(1) anómalo obliga a encender da masa al triplete **que desintegra el protón**, y no a uno cualquiera? Es una lista finita: para cada cuerda, los campos con mínimo positivo y los acoplos Q Q Q L que pasan por cada triplete. Con las 276 cuerdas bastan programas lineales. Se puede hacer antes de mirar las fuerzas. Si aparece una, el protón quedaría protegido por la misma condición que hace consistente a la cuerda. El contraejemplo sería una dirección con D = 0 en la que ese triplete concreto se aligera.

## 11. Qué se ejecutó

En `scripts/`, con `PYTHONPATH=../../../src:.` y FORCES la salida de `asym_planes2_forces.py`:

```
python asym_planes_scan.py scan2.json 5.7 2                             # 5 min
python relations15_strings.py scan2.json FORCES.json s.json
python relations15_flat.py scan2.json FORCES.json flat.json             # familias, 20 s
python relations15_masses.py scan2.json FORCES.json masses.json
python relations15_vacuum.py scan2.json FORCES.json vac.json            # 4,5 min
python relations15_size.py scan2.json FORCES.json size.json
python relations15_forced.py scan2.json FORCES.json forced.json         # prueba C
python relations15_rank.py scan2.json FORCES.json vac.json rank.json
python relations15_six.py scan2.json vac.json six.json
python -m pytest -c /dev/null --rootdir . relations15_test.py           # 16 pruebas, pasan
```

Datos: [relations15.json](../data/relations15.json), [relations15_points.json](../data/relations15_points.json). `ruff check` pasa. No ejecuté la batería general ni Lean. FORCES es el archivo que quedó de asym-planes-2, no rehecho.

# Declaraciones previas, tal como se subieron

(La primera subida ponía «29 de diciembre»; era 28.)

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026 (hora de Madrid). IDs R9860 a R9879. Escrita antes de calcular ninguna dimensión, tamaño o cota. Solo se ha leído de datos anteriores: 13 cuerdas con 42 hipercargas pueden juntar las fuerzas a un lazo (R9551), y siete de ellas tienen D = 0 con los campos neutros permitidos.

## Declarado 1. Qué se cuenta

- **Números libres:** dimensión compleja del conjunto F = 0, D = 0 módulo grupo de gauge, en un vacío que conserva el Modelo Estándar. El dilatón va aparte (uno más).
- **Observables, 16:** nueve masas de quarks y leptones cargados, cuatro números de mezcla, dos condiciones de unión de las fuerzas y una vida del protón. Neutrinos y μ no cuentan.
- **Cerrado por cuenta:** en las 13 cuerdas (o en las que tengan D = 0) la cota inferior de números libres supera 16. Si queda por debajo en alguna, no está cerrado, y se dice. Contar más números que observables no demuestra por sí solo que falte una relación: se mira además el rango de los observables a lo largo de las direcciones.

## Declarado 2. Lo que espero

1. Las 13 tienen U(1) anómalo o ninguna solución; tamaño |v| entre 0,2 y 0,7 en unidades de 1/√α', el mismo para todo g.
2. Con términos cúbicos y D: entre 20 y 60 direcciones complejas. Cerrado por cuenta.
3. Los términos de cuatro campos existen y no se anulan; los de cinco no existen (R9541). Los de cuatro quitan parte de las direcciones, no todas.
4. Por reglas de selección, los de seis campos pueden levantar casi todas las que queden. Eso no decide.
5. El U(1) anómalo da una cota **inferior** al mayor vev. Cota superior solo para los campos que no entren en ningún producto neutro. Espero pocos o ninguno, y por tanto ninguna desigualdad útil para la masa de los tripletes.

## Declarado 3. Comparación con datos, solo si hay cota

Si en una cuerda todos los vevs que dan masa a los tripletes d, ~d con un término cúbico están acotados por el U(1) anómalo, la cota M_T ≤ g |v|max se compara **una vez** con:

- **fuerzas:** la misma cuenta a un lazo de R9551 (margen 0,3 en 1/α) añadiendo «ninguna pareja extra pesa más que la cota». Si deja de haber solución, la cuerda queda excluida.
- **protón:** masa eficaz del triplete mayor que 7,6·10¹⁶ GeV, la cota del SU(5) mínimo con supercompañeras cerca del TeV (hep-ph/0108104). Solo orientativa: los acoplos de aquí no son los de SU(5).

Contraejemplo que tumba la cota: una dirección D = 0 a lo largo de la cual esos vevs crecen sin límite. Se busca con un programa lineal exacto en cada campo.

## Segunda declaración, escrita después de ver una cota inesperada y antes de usarla

Lo que ya se ha visto: el programa lineal dice que en la cuerda c 28 el único campo que da masa a tripletes d con un término cúbico tiene |v|² ≥ 0,0760/α' en **todo** el conjunto D = 0. Yo esperaba que no hubiera cota para ningún campo concreto. No he mirado todavía si pasa lo mismo con las parejas que las fuerzas necesitan ligeras.

**Prueba C (una sola vez, las ocho cuerdas con D = 0).** Para cada campo neutro, el menor |v|² posible con D = 0. Si es mayor que cero y ese campo da masa a una pareja extra con un término cúbico, al menos dos parejas de ese tipo pesan M ≥ g|v|min, porque el bloque ε tiene dos valores iguales y añadir filas y columnas no los baja. Repito la cuenta a un lazo de R9551 (margen 0,3, supercompañeras en M_Z, 1/α de 40 a 1) poniendo esas parejas en M_s. Como M_s = 5,27·10¹⁷ g GeV y g|v|min puede ser algo menor, uso el umbral ln(M_s/M) que permita la cota, no cero.

- Una cuerda queda **excluida** si no hay solución para ningún 1/α de la lista.
- Se compara además el mayor 1/α posible con y sin la cota.
- Espero que ninguna quede excluida: las parejas d no entran en la combinación decisiva. Lo que puede excluir es que las obligadas a pesar sean las que ayudan, sobre todo (1,2) sin hipercarga.
- Contraejemplo que tumbaría la cota: un punto con D = 0 y ese campo apagado.
