# Búsqueda sistemática Z₃ × Z₆ en los niveles (2, 2, 10/3)

Tarea `z3xz6-search`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. **En curso: de momento solo están las reglas.**

---

# Reglas, escritas antes de calcular

**Clase.** Las definiciones de `z3xz6_index.py`: N(E₆⁴), θ con desplazamiento h y giro derecho Z₃, φ con desplazamiento s de orden 3, casos A y B, **sin** desplazamiento extra δ. Fuera quedan: δ (la red del autor con desplazamiento extra), la red A₂³
(`a2cubed`), y los modelos en que Y toca raíces ocultas (`larger-groups`).

**Orden de los filtros, de barato a caro.** Se para en el primero que falle; lo no terminado se llama «sin decidir», nunca «falla».

1. **Estructura.** Clases (h, s) bajo el grupo de automorfismos de la red I que conmuta con la involución, −1, s → −s y s → s + 4h. Para cada clase, tres torsiones y tres elevaciones. Comprobaciones: el tamaño de las órbitas tiene que sumar el número total de parejas;
   las 93 parejas conocidas tienen que caer en clases de la lista; las equivalencias s → −s y s → s + 4h se prueban en modelos concretos comparando los nueve espectros. Si el número de clases no cabe en unas dos horas, se recorre una fracción fija (una de cada n, en el orden de la lista) y se da la fracción.
2. **Contenido.** N = 1. Un factor A₂ entero de nivel 2 y un factor A₁ entero de nivel 2. Alguna Y nula en todas las raíces, ortogonal a Tr q, con k_Y = 10/3 y contenido neto exactamente (3, 3, 3, 3, 3) y nada más. Cargas fraccionarias: se anotan, no eliminan.
   Primero la prueba de color, que no necesita Y. Todo sale del índice; los modelos que pasan se rehacen con `z3xz6_check_spectrum.py` (otro código).
3. **Fayet–Iliopoulos.** Σ|v|² q = −c Tr q, c > 0, con campos neutros: símplex exacto en fracciones, solución o vector de Farkas, para cada Y permitida. Pasa si queda solo hipercarga. Se anota también el signo contrario.
4. **Matriz up cúbica**, C[Q, u, H_u], con las reglas exactas.
   * Pasa si hay algún acoplo y existe una dirección del H_u ligero con **un solo** valor singular distinto de cero.
   * «Limpio» si esa dirección es un solo doblete y todas las direcciones tienen rango ≤ 1; «con mezcla» si otras direcciones dan rango 2.
   * Falla si toda dirección con top da también charm ≥ 0,05 top (como A8).
   * Bottom: el mismo Q del top tiene Q d L a algún orden ≤ 4, y la matriz down cúbica también admite una dirección de rango 1 (o es cero).
5. **Paridad.** Caracteres de orden 2 y 3 (con W cargado o no) que prohíben udd, o QLd y LLe, entre los campos ligeros; planos en D; dejan solo hipercarga. Mejor si prohíben los dos.
6. **Masas.** Rango completo de todos los pares extra menos uno de Higgs, regla exacta de cambio de imagen (tres raíces por plano), y a qué orden: con todos los neutros, y dentro de la mejor paridad. Hasta orden 7. Lo que pese más tarde se llama ligero.
7. **Fuerzas a un lazo.** Las reglas de `z3xz6_sib_forces.py` sin cambios: número de masas ajustadas.

**Clasificación**, en este orden: (a) número de filtros 3–6 superados; (b) paridad que prohíbe udd **y** QLd antes que solo uno; (c) matriz up limpia antes que con mezcla; (d) orden al que pesan todos los pares fraccionarios y tripletes débiles dentro de la paridad, menor mejor;
(e) sin cargas fraccionarias antes que con ellas; (f) menos masas ajustadas; (g) menos pares extra. «Mejor que A6» quiere decir por delante de A6 (0, 0) y (1, 2) en este orden, con los mismos programas.

**Primero** los 837 conocidos: de ellos solo pueden pasar el filtro 2 los que `siblings` ya leyó con k_Y = 10/3: A6 (0, 0) y (1, 2), A8 = A29 = A45 y B10. Se añade A6 (1, 1), k_Y = 13/3, como control, fuera de concurso.

**Final.** Los tres mejores, con el espectro completo por los dos programas. No se buscan vacíos. Tope: unas cuatro horas de un proceso, menos de 4 GB.
