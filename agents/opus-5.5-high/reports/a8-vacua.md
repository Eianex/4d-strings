# A8 (torsión 2, elevación 1): el charm sale al menos la mitad del top

> **Nota de integración, 24 de diciembre de 2026.** R6621 se ha partido en dos: la cota y_c ≥ y_t/2 de la matriz cúbica queda como *symbolic* (R6621) y lo que dicen los órdenes superiores, como *heuristic* (R6624). R6574 se registra ya sin los pares eᶜ de A8.

Tarea `a8-vacua`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Sigue a [`local-z3xz6-siblings.md`](local-z3xz6-siblings.md) con las pruebas de [`z3xz6-yukawas.md`](z3xz6-yukawas.md) y [`z3xz6-couplings.md`](z3xz6-couplings.md).

«Orden n» es un término con n vevs. Un vev v es el valor de un campo neutro en el vacío, en unidades de 1/√α′. g es el acoplo de color y débil en la escala de cuerda, g = g_st/√2.

## 1. Resultado

**A8 cae en el paso 2, en todos sus vacíos con vevs pequeños. Debe seguir A6.**

A orden cúbico los tres Q, los tres uᶜ y tres dobletes H_u se acoplan todos con todos los distintos, con la misma fuerza g. Entonces, sea cual sea el Higgs ligero, **y_charm ≥ y_top / 2** en la escala de cuerda. En la naturaleza la razón es de unos 1/270 (valor de memoria).
Las correcciones que podrían arreglarlo llegan a orden 3 y son demasiado pequeñas.

| paso | A8 | estado |
|---|---|---|
| 1. cúbicos | **pasa**: 522 términos permitidos, ninguno es cero, todos valen g o g_st; cero módulos de toro | numerical |
| 2. órdenes | **falla**: top y charm del mismo orden y casi el mismo tamaño | symbolic + numerical |
| 3. paridades | **pasa**: seis simetrías de orden 2 prohíben udd, QLd y LLe | numerical |
| 4 y 5. vacíos y números | **no hechos**, por la regla de parada. Que exista un vacío con F = D = 0 queda abierto, pero ninguno con vevs pequeños puede pasar el criterio del charm | – |

Además corrijo un resultado anterior: **dos pares eᶜ no reciben masa hasta orden 7**, no 4 (sección 5).

## 2. Los acoplos cúbicos

Mismo programa que en A6, con sus mismos controles: el de nivel da error 1·10⁻¹⁶ (12 vectores por 300 campos) y el de Clebsch–Gordan, 1·10⁻¹⁵. *Numerical, con la fórmula simbólica de `z3xz6-couplings`.*

| acoplo entre multipletes | número | valor |
|---|---:|---|
| Q uᶜ H_u (top) | 6 | g |
| Q dᶜ L | 2 | g |
| uᶜ dᶜ dᶜ | 2 | g |
| L L eᶜ | **0** | el tau empieza a orden 1 |
| masa de los dos tripletes débiles, con un solo singlete | 1 | g_st |

En total son 171 acoplos entre multipletes. y_t = g otra vez. No hay ningún campo quiral neutro: son números puros.

## 3. Por qué el charm sale tan pesado

Los seis acoplos del top son estos, en números de multiplete:

| H_u | acopla |
|---|---|
| 73 | Q151 uᶜ183 y Q241 uᶜ57 |
| 161 | Q151 uᶜ121 y Q226 uᶜ57 |
| 254 | Q241 uᶜ121 y Q226 uᶜ183 |

Tras cambiar nombres, el acoplo entre Q_i, uᶜ_j y H_k existe exactamente cuando i, j, k son los tres distintos. Si el Higgs ligero tiene componentes (c₀, c₁, c₂) en esos tres dobletes, la matriz de masas up es

    M = g ×  | 0    c₂   c₁ |
             | c₂   0    c₀ |
             | c₁   c₀   0  |

con una fase φ que no se puede quitar. Las masas al cuadrado x, en unidades de g²|c|² con |c|² = c₀² + c₁² + c₂², cumplen

    x (x − 1)² = e,    0 ≤ e ≤ 4/27.

* Si e = 0 (solo un doblete, por ejemplo), x = 1, 1, 0: top y charm **iguales** y up sin masa.
* El mejor caso es e = 4/27, con los tres dobletes a partes iguales: x = 4/3, 1/3, 1/3. Entonces y_c / y_t = **1/2**.

La cota vale para cualquier fase y dirección, y también con varios Higgs ligeros a la vez, porque sus vevs se suman en el mismo c. *Symbolic (sympy); 200 000 pruebas al azar con las seis fases libres dan un mínimo de 0,506.*

**¿Se puede escapar?**

1. **Mezcla con quarks pesados: no.** Hay exactamente tres Q y tres uᶜ, sin ningún conjugado. *Numerical, exacto.*
2. **Órdenes superiores: no con vevs pequeños.** Llegar a y_c/y_t = 0,05, el umbral fijado, pide una corrección de 0,49 g|c|. Con los 59 campos neutros encendidos, la primera es de orden 3. Con coeficientes uno y el menor término de
   Fayet–Iliopoulos posible (α′Σ|v|² = 0,18) una entrada de la matriz cambia como mucho en 0,02 g|c|. Con α′Σ|v|² = 1, donde el desarrollo ya no está controlado, llega a 0,27 g|c|. *Numerical los órdenes; heuristic los tamaños: no conozco los coeficientes y los máximos son locales.*
3. **Un Higgs hecho de los otros cuatro dobletes: no.** Su primer acoplo up es de orden 6 y daría y_t ≲ 1,5·10⁻⁴ g. Hace falta al menos 0,3 g. Llegar ahí con coeficientes uno pide α′Σ|v|² > 2. *Igual que el anterior.*
4. **La evolución con la energía empeora la razón.** Al bajar, el acoplo mayor se frena más y y_c/y_t crece. *Literature, un lazo; el bottom solo puede cambiar esto en un factor de orden uno.*
5. **Métrica de los campos.** Las correcciones son de orden α′|v|² ≈ 0,2 o menos. Pasar de 1/2 a 1/20 pediría un factor 10 entre familias. *Heuristic.*

Quedan fuera los vacíos con vevs grandes y los efectos de la rotura de supersimetría.

**D y H_u no tienen las mismas reglas.** De los 5 D y 7 H_u, como mucho dos pares comparten la misma diferencia de etiquetas. Tampoco dᶜ y L (3 de 8 y 10). El bottom y el tau no son problema: todas las Q tienen top cúbico, y dentro de las paridades 2 a 5 hay un H_d que da bottom y
tau a orden 1. *Numerical.*

## 4. Las paridades

Recorrí todos los caracteres de orden 2 y 3, también con W cargado. *Numerical, completo para esos órdenes.*

* **Orden 2:** 43 dejan solo hipercarga, son planos en D y permiten las masas por su fase. **Seis prohíben udd, QLd y LLe a la vez.** Los tres d ligeros tienen la misma paridad, y también los tres L y los tres e.
* **Orden 3:** 13 dejan solo hipercarga. Ninguno prohíbe udd ni los términos con L.
* Las seis van en tres parejas con las mismas tablas: (0, 1), (2, 4) y (3, 5). Parecen la misma simetría vista tras una rotación de un SU(2) oculto; no lo he demostrado.
* **QQQL** no aparece hasta orden 4 en las paridades 0 y 1, y sale a orden 3 en las otras. uᶜuᶜdᶜeᶜ sale a orden 2 en todas. No están prohibidos.

## 5. Masas de los pares, con la regla exacta

`local-z3xz6-siblings` usaba nueve raíces por plano en el cambio de imagen. `z3xz6-yukawas` mostró después que son tres. Con la regla exacta cambian los órdenes. *Numerical.* Orden al que se alcanza el rango completo:

| tipo | pares | todos los neutros | paridades 0, 1 | paridades 2, 4 | paridades 3, 5 |
|---|---:|---:|---:|---:|---:|
| dᶜ | 5 | 4 | 7 | 7 | 7 |
| **eᶜ** | 6 | **7** (4 de 6 hasta orden 6) | más de 7 | 7 | 7 |
| H_u, L | 7 | 2 | 4 | 4 | 4 |
| triplete de color fraccionario | 7 | 4 | más de 7 | 4 | 4 |
| doblete de Y = 0 | 6 | 4 | más de 7 | 4 | 4 |
| singlete de carga 1/2 | 21 | 4 | 7 | 4 | 4 |
| tripletes débiles | 2 | 1 | 1 | 1 | 1 |
| (3, 2) fraccionario | 1 | 1 | 1 | 1 | 1 |

* **Corrección a R6574 y al dato «eᶜ: 6 de 6 con cuatro vevs» de A8:** son 4 de 6. Los fraccionarios sí llegan a rango completo con cuatro.
* «Todos los neutros» se recorrió hasta orden 6; el 7 de eᶜ sale de las paridades 2 a 5, que son un subconjunto.
* Ninguna matriz está obstruida para siempre: una prueba con programas lineales, válida a todo orden, deja rango completo en todos los tipos y paridades.
* No he comprobado aquí si A6 (1, 2) necesita la misma corrección. Le toca a `z3xz6-yukawas`.

## 6. Comparación con A6

`z3xz6-yukawas` no ha publicado conclusiones. Su última versión (5b10c983) tiene programas de vacío y paridades, pero el informe sigue con las reglas solas. Comparo lo que ya está cerrado.

| | A6 (0, 0) y (1, 2) | A8 (2, 1) |
|---|---|---|
| cúbicos exactos, y_t = g, sin módulos | sí | sí |
| matriz up cúbica | dos acoplos, con Q, uᶜ y H_u distintos: masas g c₁ y g c₂ | seis: y_c ≥ y_t/2 |
| charm mucho menor que top | **posible**: basta c₂/c₁ de milésimas | **imposible** con vevs pequeños |
| paridad que prohíbe udd y QLd | sí, encontrada por `z3xz6-yukawas` (sin informe final) | sí, seis |
| tripletes débiles pesados | k = 7 y k = 4, según `siblings` | k = 1 |
| vacío con F = D = 0 y un Higgs ligero | en estudio | no buscado |

**Debe seguir A6.** La ventaja de A8, sus tripletes débiles, no compensa. No digo cuál de las dos A6: depende del vacío, y eso lo decide su agente.

Una lección para la búsqueda: `siblings` contaba «6 combinaciones de top» en A8 como dato favorable. **Más tops cúbicos no es mejor.** Lo bueno es una matriz up cúbica de rango 1, o de rango 2 con dobletes distintos.

## 7. Lo que no está mostrado

* Si A8 tiene un vacío con F = D = 0 y un Higgs ligero. No lo busqué.
* Los coeficientes de orden 3 o más. La exclusión supone que no son unas diez veces mayores que uno.
* A29 y A45 tienen la misma huella que A8. Lo natural es que caigan igual; no lo he comprobado.
* Las comprobaciones son mías, con programas compartidos con `z3xz6-couplings` y `z3xz6-yukawas`. Ningún otro agente lo ha revisado.

## 8. Títulos propuestos

* R6620 (numerical): *A8 (2, 1): all 522 cubic monomials allowed by the selection rules are non-zero and equal g_st or g_st/sqrt(2); y_t(M_s) = g; no torus modulus.*
* R6621 (symbolic for the cubic matrix; heuristic for the size of higher orders): *A8 (2, 1): the cubic up couplings are g |eps_ijk| Q_i u_j H_k up to phases, so y_c >= y_t / 2 at M_s for every light Higgs; the first corrections have order 3, and the four other H_u couple first at order 6.*
* R6622 (numerical): *A8 (2, 1): among all characters of order 2 and 3, six matter parities of order 2 forbid u d d, Q L d and L L e between light fields, are D-flat and leave only hypercharge.*
* R6623 (numerical, corrects R6574 for A8): *With the exact picture-changing rule the e pairs of A8 (2, 1) reach rank 4 of 6 up to order 6 and full rank at order 7; the fractional pairs have full rank at order 4.*

R6624–R6629 quedan libres.

## 9. Siguiente paso

1. Seguir solo con A6 (0, 0) y (1, 2).
2. Mirar la matriz up cúbica de A6 (1, 1), que tiene tres tops cúbicos, antes de gastar tiempo en ella: son segundos con `z3xz6_couplings.py`.
3. Añadir esa prueba al filtro de cualquier modelo nuevo, antes de los vacíos.

## Reproducir

    export PYTHONPATH=src:agents/opus-5.5-high/scripts OPENBLAS_NUM_THREADS=1
    python agents/opus-5.5-high/scripts/a8_couplings.py                        # 20 s
    python agents/opus-5.5-high/scripts/a8_up_matrix.py 7                      # 15 s
    python agents/opus-5.5-high/scripts/a8_masses.py 7                         # 40 s
    python agents/opus-5.5-high/scripts/a8_run.py z3xz6_vacua characters A8-2-1 2,3     # 2 minutos
    python agents/opus-5.5-high/scripts/a8_run.py z3xz6_inside main A8-2-1 4            # órdenes con cada paridad

Datos: [`a8_couplings.json`](../data/a8_couplings.json), [`a8_up_matrix.json`](../data/a8_up_matrix.json), [`a8_masses.json`](../data/a8_masses.json). `ruff check` pasa en los programas nuevos. No he ejecutado pytest.

---

# Reglas, escritas antes de calcular

Se copian las de `z3xz6-yukawas` (puntos 1 a 5 y reglas de selección a–d) y las de `z3xz6-couplings` (criterio 1 a 3), sin cambiar ningún umbral. Lo que el modelo obliga a adaptar:

1. **Un tipo fraccionario más.** A8 tiene un par con color y carga débil, (3, 2) con 6Y = 2. Tiene que pesar, como los demás fraccionarios.
2. **Dos tripletes débiles**, no uno. Pesan los dos: rango 2.
3. **Dos SU(2) ocultos** (niveles 1 y 2), no uno, y un singlete que es triplete del segundo. D = 0 y la invariancia se imponen para los dos grupos enteros, incluidas las partes no diagonales. Una condición que solo sea necesaria se dice.
4. **Dobletes H_u y L:** 7 y 10. «Un par ligero» es rango 6 con las tres L ligeras aparte.

**Orden y paradas.** 1, cúbicos y módulos. 2, tabla de órdenes. 3, caracteres discretos. 4, vacíos. 5, números. Se para en el primer fallo claro:
* paso 1: un cúbico permitido con coeficiente cero, o ningún top cúbico, es fallo;
* paso 2: sin bottom con el mismo Q, o sin tau, hasta orden 4, es fallo. Etiquetas iguales de D y H_u no eliminan: se anotan;
* paso 3: un carácter **pasa** si los neutros pares dan D = 0 y dejan solo hipercarga, todos los pares extra pueden pesar salvo como mucho uno de Higgs, permite top, bottom y tau, y prohíbe udd, o prohíbe QLd, LLe y L H_u, entre los campos ligeros. Se recorren todos los caracteres de orden 2 y 3, con W cargado o no; los de orden 4 y 9 solo si no hay ninguno, y si no caben se llaman «abierto». Si no pasa ninguno se anota y se sigue solo con el producto de órdenes de B y L;
* paso 4: pasa un conjunto con D = 0, F = W = 0, un solo par de Higgs ligero y fraccionarios y tripletes pesados. Versión fuerte: ningún término. Versión débil: ninguna ecuación F con un solo término dominante, solución genérica. Se dice hasta qué orden. Un «imposible» del programa entero solo cuenta si termina;
* paso 5: residuo relativo menor que 1e-8, y |v| ≤ 0,3 en unidades de 1/√α′ para llamar controlado al desarrollo.

m_t y charm/top salen de la composición del H_u ligero en los dobletes con top cúbico. El vacío **pasa** en este punto si el mayor valor singular up está entre 0,3 g y g y el segundo es menor que 0,05 veces el primero.

**Comparación con A6.** Gana el que pasa más pasos en este orden; a igualdad, el que tenga menos campos ligeros de sobra. Si ninguno pasa el 4, se dice cuál falla más tarde y por qué.
