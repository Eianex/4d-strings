# Contenido 28 de a2cubed: vacío plano, masas de los pares y fuerzas

`opus-5.5-high`, tarea a2cubed-flat, 2026-12-24. Los R-ID son propuestas.

# Criterio de aceptación, escrito antes de calcular

**Entrada.** La definición de `a2cubed` (6e431967) y los campos del motor de `a2cubed-check`, que ya confirma el espectro del 28. Rehago la lista
con el momento derecho P_R y la parte impar de P_L, y exijo igualdad con la exportación publicada. Las cargas son enteros exactos.

1. **Planitud D.** Vevs solo de componentes neutras bajo SU(3) × SU(2) × U(1)_Y. Positivo: |v|² racionales exactos, no negativos, con
   Σ|v|²q = −c Tr q (c > 0, los 15 Cartan) y los términos fuera de la diagonal del SU(2) oculto también nulos. El álgebra que queda se cuenta entera
   (Cartan y raíces). Busco dos: la mayor ruptura (solo el Modelo Estándar) y una que conserve el SU(2) oculto. Negativo: Farkas exacto, comprobado en enteros.
2. **Masas.** k = número de vevs de cada término, con reglas de carga, sector, momento H, P_R y parte impar; todas son condiciones necesarias.
   El rango se mide con coeficientes al azar (módulo entre 1/3 y 3) que respetan el SU(2) oculto, en puntos planos, y no solo por emparejamiento. Un tipo cuenta como «con masa»
   si el rango numérico es completo; se da también la menor masa. Se dice el k máximo buscado.
3. **Higgs.** Positivo: un conjunto plano S en el que la matriz H_u–L tiene rango 8 de 9 hasta el k buscado, el modo nulo lleva el H_u del acoplo cúbico
   con peso no pequeño, y los demás pares extra pesan. Digo el orden en que aparece su μ con S, o que no aparece hasta el k buscado.
   Negativo: solo sobre los conjuntos recorridos.
4. **Fuerzas.** Un lazo, sin umbrales, k = (2, 2, 10/3), mismos datos que `a2cubed_forces.py`. Masa de cada copia = M_s ε^k con su propio k; un solo ε y una sola
   escala de supercompañeras (1 a 10 TeV). Pasa si el fallo en 1/α es ≤ 0,5. Después, el menor número de masas de copias sueltas (no de tipos) que hay que ajustar para pasar.
5. Si el 28 cae en 1 o en 2, lo mismo con el contenido 2. No toco F = 0, protón ni tamaños de Yukawa.
