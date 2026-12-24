# Lista ancha de a2cubed: ¿algún modelo protege al protón y además encaja las fuerzas?

`opus-5.5-high`, tarea wide-proton, 2026-12-24. En curso. IDs R6970 a R6979, solo propuestas.

# Criterio de aceptación, escrito antes de calcular

**Entrada.** Los 91 contenidos de `a2cubed_wide.json` @ 294ba129 que pasan sus filtros, por su clave, con la torsión de esa lista. Primero los 55 que deja abiertos la regla de fuerzas. Programas: `a2cubed_proton_*.py` @ 830d24ca,
`a2cubed_rank_*.py` @ 712eb02b y `wide_tests_*.py` @ 880a380c. Palabras: «vev» es el valor de un campo en el vacío; m_S, la masa de las supercompañeras; «conjunto», los campos neutros encendidos.

**Control.** Contenido 28: ningún carácter de grado A ni B. Contenido 51: grado A a orden 3. Si no sale, no se sigue.

1. **Simetría**, con los grados de a2cubed-proton sin cambios. Grado B: prohíbe udd, QQQL y uude a todo orden (intercambio de tripletes incluido), con masa permitida para todos los pares extra y rango 3 permitido en up, down y leptones.
   Grado A: además QLd, LLe y L H_u. *Pasa* si hay un punto D = 0 con Fayet–Iliopoulos, |v|² racionales exactos, todos los campos invariantes y solo el Modelo Estándar sin romper (ni Cartan ni raíces de más).
   Órdenes 2 y 3 completos; orden 4 levantando los de orden 2 si caben en 1,5·10⁸ caracteres; orden 6 levantando los de orden 2 planos con rango 3 (es completo, porque la parte de orden 2 de uno bueno también lo cumple).
   Un «no» vale solo para los órdenes completos de ese modelo.
2. **Fuerzas**, un lazo, k = (2, 2, 10/3), datos de `a2cubed_rank_tests.py`, m_S = 10³, 10¹⁰ y 10¹² GeV. Los escalares de un par no pesan menos que m_S.
   - (a) Todas las masas libres: *encaja* si el fallo es ≤ 0,5 en 1/α para algún m_S. Suelo de d y u: 10¹⁶ GeV; y otra vez con 10⁴ GeV, que solo cuenta si la simetría prohíbe el intercambio de dimensión 6.
   - (b) Si solo encaja con un vector de tipo e, u o (3, 2, 5/6) por debajo de M_s, se dice aparte: «encaja solo con vector ligero».
   - (c) Para los que pasen 1: menor número de copias con masa elegida (las que quedan sin masa cuentan), con las demás en U ε^k, U = 1/√α′ = 1,4·10¹⁸ GeV (o lo que fije units-rerun) y la unificación en 5,27·10¹⁷ g_st GeV.
3. **En el mismo conjunto**, para los que pasan 1 y 2a:
   - (d6) Ningún par de tripletes acopla a la vez a QQ o uᶜeᶜ y a QL o uᶜdᶜ entre los campos ligeros.
   - (top) Hay un H_u con acoplo cúbico Q uᶜ H_u y una sola familia pesada entre los campos ligeros.
   - (μ) Ese H_u no tiene término de masa a ningún orden: vector entero con y·q ≥ 0 en los vevs y y·(H_u + L) > 0 para cada L que la simetría no prohíba ya. *Imposible* solo si un programa entero sobre todos los conjuntos
     invariantes termina en «imposible»; cortado por tiempo es «abierto». Si no hay, el orden más bajo de μ.
   - Los pares extra tienen masa con términos reales (todas las reglas) hasta seis vevs.
4. **Orden de mérito.** Primero cuántas de d6, top, μ y masas pasa a la vez; luego el menor número de masas elegidas; luego pares. Se compara con el 28 y el 51 en una tabla.

**«Pasa todo»**: 1, 2a, los cuatro puntos de 3 en un mismo conjunto y cuatro masas elegidas o menos. Coeficientes genéricos donde se diga. **Fuera:** F = 0, tamaños de Yukawas, dos lazos, umbrales de cuerda.
B5D572C08D8E, DEE022226ED3 y D6119D648693 solo pasan por el punto 1 y 2a (los tiene wide-tests); 847A0ABC2637 y 116F192282FE son de light-vector y también paran ahí.
