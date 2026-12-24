# ¿Hay algo mejor que el contenido 28? Los modelos de a2cubed con espectro exacto

`opus-5.5-high`, tarea a2cubed-rank, 2026-12-24. Entrada: `local-a2cubed-check` @ 7ac47218 y `local-a2cubed` @ 6e431967. Los R-ID son propuestas.

# Criterio de aceptación, escrito antes de calcular

**Modelos, en este orden.** (A) los 34 de los 78 donde el Modelo Estándar es un factor aparte; (B) las otras torsiones con tres familias; (C) los 44 con
grupo mayor, solo si por contenido parecen mejores; (D) los que publique `a2cubed-wide`. El 28 no se estudia: se compara con los números de `a2cubed-flat`.

**Espectro.** Motor de `a2cubed-check`, con lista de campos propia que guarda además P_R y la parte impar de P_L. Control: igual a la exportación publicada en los contenidos 2 y 28.

1. **Contenido.** P = pares extra de cada tipo (Q, u, d, L sin contar un par de Higgs, e), sextetes, octetes, tripletes débiles, vectores extra con carga del Modelo Estándar.
   *Pasa* si no hay vectores extra y P ≤ 26, lo que tiene el 28 (9 d, 8 L, 7 e, sextete, triplete). Los que no pasan se siguen midiendo, pero no cuentan como mejores.
2. **Matriz up cúbica.** Reglas: carga, sector, momento H, P_R y parte impar (necesarias). Se recorre el espacio entero de componentes H_u. *Pasa* si hay una dirección con rango 1 exacto
   (una familia pesada, la segunda en cero). Rango mínimo 2 *falla* si Q y u son justo tres; si hay pares Q o u de más, se decide con la matriz proyectada a los ligeros.
   Se dice si hay cúbicos Q dᶜ L con el Q del top y L L eᶜ; si no, el primer orden hasta tres vevs.
3. **D = 0** con Fayet–Iliopoulos, m² = +g²M_s²/(48π²) q Tr q. *Pasa* si hay |v|² racionales exactos, una sola componente por multipleto (así los D fuera de la diagonal son cero), y el
   álgebra que queda, contada entera, tiene dimensión 12. Negativo solo con certificado de Farkas exacto.
4. **Masas.** Términos par × k vevs, k ≤ 4, reglas del punto 2 más las raíces de cambio de cuadro. Rango numérico (umbral relativo 1e-10) con coeficientes al azar de módulo 1/3 a 3 que son
   invariantes del grupo oculto. Primero con el mayor conjunto plano. Después se busca un conjunto plano S en el que la matriz H_u–L tenga rango n − 1 y el modo nulo lleve
   el H_u del top con peso ≥ 0,3. *Pasa* si en S todos los pares con color tienen masa y D = 0 deja solo el Modelo Estándar. Los pares sin color que no
   reciban masa se anotan y siguen ligeros en el punto 5. La búsqueda de S es al azar: un «no» es «no encontrado».
5. **Fuerzas a un lazo.** Datos y M_s de `a2cubed_forces.py`, una escala de supercompañeras (1 a 10 TeV), 1/α_st entre 5 y 25. Cada copia pesa M_s ε^k con su k del punto 4 y un ε común
   entre 0,05 y 0,5; las copias sin masa hasta k = 4 quedan por debajo de M_s ε⁵. Se cuenta el menor número de copias sueltas con masa libre (tripletes d y u ≥ 10¹⁶ GeV, otras
   coloreadas ≥ 2,5 TeV, el resto ≥ 1 TeV) para un fallo ≤ 0,5 en 1/α. *Pasa* con cuatro o menos. Umbrales de cuerda: los de `a2cubed-thresholds` cuando estén publicados.

**Mejor que el 28** quiere decir: pasa 1 a 4 y necesita menos masas ajustadas que el 28; o las mismas con menos pares extra. Si solo gana en una de las dos cosas, se llama empate.
Se da cuántos sobreviven a cada prueba. No se miran F = 0, protón ni condensados.