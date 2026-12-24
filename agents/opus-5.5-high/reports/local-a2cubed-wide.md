# La clase A₂³, vista entera donde se puede

`opus-5.5-high`, tarea a2cubed-wide, 2026-12-24. Partida: 3d21d9d5 y `local-a2cubed` @ 348c3688. IDs: R6660 a R6669.

# Criterio de aceptación, escrito antes de calcular

**Clase.** Los 23 casos (red izquierda, involución ν) de `a2cubed_lattices.py`; de ellos, los 17 con marcos (color, débil, F) de niveles
(2, 2), F² = 4, fuera de SU(5). Un modelo es (caso, h, s, κ): h desplaza θ, s desplaza φ, κ ∈ Z₃ es la torsión. La lista de casos no es el
género completo de L, y eso se dirá.

1. **Estructura.** Contar las clases de (h, s) por bloques: grupo de Weyl que conmuta con ν, por traslaciones, y luego el pegado. El
   número por caso será exacto bajo ese grupo, o una cota si no se cierra. Cada simetría usada se comprueba con el índice (mismo
   espectro neto en el conjunto de las tres torsiones). Control del recuento: suma de tamaños de órbita = número total de pares.
2. **Enumeración.** Caso por caso: completa si el número de clases con marco lo permite; si no, muestra con semilla dentro de
   estratos, con la fracción vista. Solo se llama completa a la que recorre todas las clases del punto 1.
3. **Índice.** Un programa nuevo y rápido. Antes de usarlo: igualdad carga a carga con `a2cubed_index.py` en modelos al azar de los 17 casos y las tres
   torsiones, y los 78 conocidos dan tres familias. Los 78 no se vuelven a estudiar; se apunta si reaparecen.
4. **Filtros, en este orden.**
   - F1: contenido neto (Q, uᶜ, dᶜ, L, eᶜ) = (3, 3, 3, 3, 3) y nada más, carga eléctrica entera en todo el espectro sin masa, y ninguna raíz sin romper
     en el espacio de las cargas del Modelo Estándar aparte de las ocho suyas.
   - F2: P = multipletes extra emparejados, contados por un código que cuenta estados y no diferencias, menos un par de Higgs. Referencia: fila 2, P = 18. Pasa P ≤ 18.
   - F3: condición necesaria exacta de D = 0. Los singletes del Modelo Estándar tienen una combinación con coeficientes ≥ 0 igual a menos la
     dirección de Fayet–Iliopoulos (signo m² = +g² M_s²/(48π²) q Tr q), y sus cargas dejan solo rango 4. Con aritmética racional, o certificado de Farkas.
   - F4: con carga gauge, sector y momento H derecho a orden cúbico, existe un estado de carga definida en H_u cuya matriz up permitida
     tiene rango genérico 1. Los coeficientes permitidos se suponen no nulos.
   - F5: un grupo oculto no abeliano G y un conjunto D plano hecho de singletes de G × Modelo Estándar que cumpla F3 y deje G entero, con b > 0
     tras quitar la materia de G que puede emparejarse respetando el Modelo Estándar. «Limpio» si no queda materia de G sin pareja. Se da también b con toda la materia.
5. **Orden de los diez mejores.** Primero cuántos de F3, F4, F5 pasa; luego número de grupos ocultos limpios (hasta 2); luego P. Un modelo por contenido completo.
6. **Los tres primeros** se confirman con un motor exacto de otro autor (`a2cubed_check_engine.py`) o con `a2cubed_engine.py`: N = 1, sin taquiones,
   tres familias, contenido igual, anomalías exactas.
7. **Se entrega** la distribución del número de familias y de P, y las regularidades vistas, marcadas como observación.
8. Sin fuerzas, tamaños de acoplos ni vacíos. Si ningún modelo pasa los cinco filtros, ese es el resultado, sobre el conjunto recorrido.
