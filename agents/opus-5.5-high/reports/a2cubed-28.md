# Contenido 28 de la clase A₂³: acoplos, órdenes y protón

Tarea `a2cubed-28`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Sigue a [`local-a2cubed.md`](local-a2cubed.md) y [`local-a2cubed-check.md`](local-a2cubed-check.md).

**En curso: resultados parciales.** Las reglas, escritas antes de calcular, van al final.

1. **Pasos 1 a 5: pasan.** *Numerical.* Queda el 6, los vacíos.
2. **Un solo top cúbico, y_t = 2^(1/6) g = 1,12 g.** Todo cúbico permitido (217 términos, 89 entre multipletes) es distinto de cero. Ningún módulo de toro.
3. **Hay una paridad de materia exacta**, la misma para las tres familias. Prohíbe udd, QLd, LLe y L H_u. Es la única de orden 2 con matrices de Yukawa de rango 3 que lo hace. Deja 67 de los 99 campos neutros, planos en D y sin otra fuerza que la hipercarga.
4. **No prohíbe QQQL ni uude**: los dos aparecen a orden 2 con los 67 campos encendidos. Basta con supercompañeras a 10¹⁰ GeV; con 2,5–5 TeV, no.
5. Con esa paridad todos los pares pueden pesar: d a orden 4, L 4, e 3, sextete 3, **triplete débil 5**, el último en llegar.
6. El SU(2) oculto tiene que romperse: un triplete de color, un L y dos eᶜ son dobletes suyos sin pareja. Confirmado; las 11 cargas rotas ya lo exigen.
7. **Vacíos, en curso.** Con la paridad y D = 0 hay un conjunto de 27 campos que da masa a **los 27 pares con 5 vevs o menos y deja ligero justo el H_u del top** (peso 1, sin término de masa hasta orden 5). Pero 15 de sus ecuaciones F tienen un solo término de orden 2: **no es un vacío**. Pidiendo que ninguna ecuación F tenga un solo término hasta grado 6 caben al menos 25 de 27;
   si caben 27 está abierto. Los dos están en [`a2cubed_28_sets.json`](../data/a2cubed_28_sets.json).
   **Corrección:** la versión anterior de este punto (conjunto de 29 campos) decía que el Higgs ligero contenía el H_u del top. Era falso: su peso es cero. La condición que puse era necesaria y no suficiente. También caen el conjunto «W = 0 con 24 pares» y el «imposible con 27», que usaban la misma condición.
8. El conjunto `light_higgs_20` de `a2cubed-flat` **no sirve**: contiene un término cúbico de W, sus ecuaciones F tienen un solo término y no deja ninguna simetría que proteja al protón.

---

# Reglas, escritas antes de calcular

«Orden n» es un término con n vevs además de los campos nombrados. Un orden es una cota inferior; un rango, un máximo; los coeficientes son genéricos. «Neutro» es toda componente sin carga bajo SU(3) × SU(2) × U(1)_Y. g es el acoplo de color y débil en M_s, g = g_st/√2.

**Modelo.** Contenido 28 con r₁, r₂, r₃ y torsión de `a2cubed_check_fields.json` (φ gira +1/3 el plano de r₁). Los campos se rehacen con el motor de `a2cubed-check`, guardando P_L entero, P_R y osciladores; han de coincidir con los 263 exportados, carga a carga.

**1. Reglas de selección.** (G) carga izquierda, rango 15; (S) sectores de θ y φ; (H) momento H, Σ r = (1,1,1) + m con m_i ≥ 0 y Σ m_i = N − 3; (P) parte par del momento derecho A₂³, conservada salvo m_i raíces permitidas de cada plano (tres por plano);
(N) sin campos torcidos por la involución, también la parte impar, con signo libre por imagen; con campos torcidos, la clase de punto fijo si hay más de uno. *Pasa* si a la vez:
* todo monomio cúbico permitido aparece en un invariante del grupo SU(3) × SU(2) × SU(2)₁ entero, y el coeficiente cumple el control de nivel (vector–campo–campo) y el de Clebsch–Gordan con error menor que 1e-6;
* el mismo programa, sin cambios, da los 470 términos de A6 (0, 0) con sus valores;
* la constante del campo de giro con parte izquierda y derecha pasa una prueba de cruce de cuatro puntos hecha aparte.
Módulos de toro: campos quirales sin ninguna carga. Se dice cuántos.

**2. Cúbicos.** *Pasa* si el Q uᶜ H_u es distinto de cero, y_t ≥ 0,3 g y la matriz up cúbica tiene rango 1 para cada H_u ligero, o rango mayor solo con dobletes distintos. Un permitido con coeficiente cero se anota y se explica; si es el del top, *falla*.

**3. Órdenes.** *Falla* si
* no hay bottom con el mismo Q que el top, o no hay tau, hasta orden 4;
* la matriz up, down o de leptones tiene rango menor que 3 a todo orden (programa lineal sobre las cargas más rangos por emparejamiento): una familia sin masa;
* charm y top salen al mismo orden con el mismo H_u.
Etiquetas comunes de D y H_u, o de dᶜ y L, se anotan y no eliminan.

**4. Protón.** Se recorren todos los caracteres de orden 2, 4, 8, 3, 9 y sus productos, W cargado o no, módulo hipercarga y módulo el grupo gauge no roto. Uno *pasa* si los neutros invariantes dan D = 0 (con Fayet–Iliopoulos, y con el SU(2) oculto) y dejan solo hipercarga; permite el top, el bottom y el tau; permite masa a todos los pares extra salvo como mucho uno de Higgs; y prohíbe udd, o prohíbe
QLd, LLe y L H_u, entre los campos ligeros. *Pasa fuerte* si además permite las matrices de Yukawa de rango 3. Los órdenes que no quepan se llaman «abierto».
Sin carácter, *pasa débil* si el producto B × L puede llegar a orden 17 (m_S = 10¹⁰ GeV, v = 0,2; cota 3·10⁻¹², R6217) en algún vacío: se mide el orden mínimo con todos los neutros y se dice qué hay que apagar. QQQL (orden 2 a esa escala) y uude se anotan.

**5. Sextete y triplete débil.** *Pasa* si los dos tienen un término de masa permitido hasta orden 8 (0,2⁸ M_s ≈ 10¹² GeV). Entre 9 y 12, «dudoso». Prohibido a todo orden, *falla*.

**6. Vacíos.** Solo si 1 a 5 pasan. Un conjunto A de neutros *pasa* si D = 0 con todo A encendido y queda solo hipercarga; ningún monomio de W ni de dW hasta el orden que se diga (versión fuerte), o ninguna ecuación F con un solo término dominante y solución genérica (versión débil); un solo par de Higgs ligero cuyo H_u contiene el cúbico con peso ≥ 0,3; los demás pares pesan; protón según 4. Después, solución numérica con residuo
relativo < 1e-8 y |v| ≤ 0,3 en unidades de 1/√α′. Un «imposible» del programa entero solo cuenta si termina.

**Parada.** Se para en el primer fallo claro. Un «no» solo vale si la búsqueda recorre todos los casos. El contenido 2 solo se mira si el mismo programa lo admite sin cambios.
