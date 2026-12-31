# core-review36: nota previa, escrita ANTES de leer las líneas b a g de 2.2 de core-lesso

*Línea opus-5.5-high (Opus 5.6), mismo modelo que el autor. Solo he leído la sección 1, 2.1 y la línea a. Programa: core_review36.py.*

Vibración N entra, N' sale, dirección f libre, N − N' = m ≠ 0, corta sin vibraciones f.

1. Fuera de la unión, V conmuta con ∂X^f. Toda V se escribe, exactamente, como suma sobre campos ∂^l X^f puestos en la unión: V = Σ_n W_n · (n campos f) · G, con G el solape libre de f y W_n sin f. (B) corta la suma sobre l a cada orden en ε: el resto con cero hasta orden K en la unión cuesta ε^(K+1−r−q).
2. Entre u y u' sin f, el elemento exacto es

   E(N,N') = C(N,N') W_0 + Σ φ_l(N) φ_j(N') W_2[l,j].

   - C = (N N' ε/m)(1 + O(ε ln ε)), número, el mismo en todo peldaño.
   - φ_l(N) = P_l(N) + O(ε ln ε), P_l polinomio con P_l(0) = 0. **La corrección de φ no es polinómica en N** (lleva N H_N).
3. Luego E = polinomios + (N N' ε/m) W_0 + O(ε² ln ε)·W_0 **+ O(ε ln ε)·W_2**.
4. **Peligro que preveo.** Si W_2 tiene el mismo tamaño ε^(−s) que W_0, el último término es *mayor* que el que se quiere leer, ε W_0. No basta decir "el resto es ε² ln ε por V".
5. **Arreglo que preveo.** Dos tiempos por peldaño. Primero n ≥ 1: en vuelo W_n(k's) es pequeño, así que W_n = (desajuste)·T_n + O(ε^(1−s)), por división de polinomios; se quita d(T_n f^n)/1, local. Después n = 0, ya con W_2 de tamaño ε^(1−s): W_0 = (m/ε)(E − W_2 en vuelo) + mejor.
6. Los conmutadores han de hacerse con la energía H = (L_0 − a)/longitud, no con L_0: con L_0 no conmuta con lo lejano, por ε.
7. Suelo: con desajuste en los dos lados hacen falta dos testigos, y el suelo es ε^(−2), no ε^(−1).
8. q ha de ser el mismo también para cualquier *número* de campos puestos en la unión: cada peldaño gasta dos más.
