# Contenido 5 de a2cubed: ¿alternativa real al 28?

`opus-5.5-high`, tarea a2cubed-5, 2026-12-24. En curso.

# Criterio de aceptación, escrito antes de calcular

**Entrada.** Campos del contenido 5 (fila 5, torsión 0, orden 0) con `a2cubed_rank_fields.py` @ 712eb02b, comparados con `data/a2cubed_rank_5.json`. Cargas enteras exactas.
Palabras: «vev» es el valor de un campo en el vacío; «conjunto» S es la lista de componentes neutras encendidas; h es un H_u con acoplo cúbico Q uᶜ h.

1. **H_u protegido.** *Pasa* si hay S con: (a) |v|² racionales exactos y positivos, Σ|v|²q = −Tr q en todo el Cartan, y D no diagonales nulas en los grupos ocultos; (b) solo SU(3) × SU(2) × U(1)_Y, contando
   raíces; (c) para cada L, un certificado exacto de que ningún producto h L v₁…v_k es neutro, a cualquier k: un vector entero (puede ser distinto para cada L, y puede usar el momento H) o una obstrucción de
   retículo; (d) cada par extra puede tener masa: rango completo por reglas, descontados los pares que se comen los vectores extra; (e) el top sigue siendo ligero con peso ≥ 0,3.
   *Falla* solo con un programa lineal o entero que recorra todos los S (todas las componentes, sin escoger una por multiplete) y termine en «imposible», con certificado comprobado en
   enteros si es lineal. Si el programa entero acaba por aritmética flotante, se dice. Si solo hay muestra, se llama muestra.
   Si con h exacto es imposible, se mira la versión con mezcla: n dobletes H_u que solo alcanzan n − 1 L.
2. **Fuerzas** (solo si 1 pasa). Un lazo, k = (2, 2, 10/3), datos de `a2cubed_rank_tests.py`. Masas naturales M_s ε^k con el k de cada copia; fallo ≤ 0,5 en 1/α para pasar. Después el menor número de copias sueltas
   ajustadas, con supercompañeras de 1 a 10 TeV y con 2·10¹¹ a 2·10¹² GeV; los escalares de un par no pesan menos que las supercompañeras.
3. **Protón** (solo si 1 pasa). Paridad de materia: carácter de orden 2 de las cargas, con S par. QQQL y uude directos por orden, y por tripletes, A M⁻¹ B, con coeficientes al azar. *Pasa* si la escala de
   supercompañeras que pide cabe con las fuerzas del punto 2.
4. **F = 0** (solo si 1 pasa). Ecuaciones F con un solo término hasta el grado que se alcance. *Pasa* si no hay ninguna y hay solución numérica hasta ese grado.

**Veredicto.** Alternativa real: pasa 1 y no queda peor que el 28 en 2 y 3. Si 1 falla sobre todos los S, el 5 se cierra y no se hace 2 a 4.
