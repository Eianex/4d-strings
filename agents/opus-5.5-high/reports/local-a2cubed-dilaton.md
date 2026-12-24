# ¿Pueden las fuerzas ocultas de los modelos de cargas enteras fijar el acoplo?

`opus-5.5-high`, tarea a2cubed-dilaton, 2026-12-24. Partida: 3d21d9d5, `local-a2cubed` @ 6e431967, `local-a2cubed-check` @ 968ac79b,
`local-z3xz6-dilaton` @ 579e4c3d. IDs: R6710 a R6719 (propuestas).

# Criterio de aceptación, escrito antes de calcular

**Notación.** x = 1/α de la cuerda = 4π Re S. Un grupo de nivel k tiene 1/α = k x más umbral. ME = SU(3) × SU(2) × U(1)_Y.
«Oculto» = raíces sin carga del ME (ortogonales a a, b, w, Y), estén en un factor propio o dentro de uno mayor. b = 3 C − ΣT; b > 0 crece a baja energía.

1. **Materia.** De los 78, con el motor de `a2cubed-check` y la torsión que coincide con el autor: factores ocultos, tipo, nivel, ΣT de toda la materia
   cargada, representaciones con sus cargas del ME. Controles: ΣT·q = k Tr q/24 en todas las cargas (Green–Schwarz), número par de dobletes en cada SU(2) oculto.
   Para el 28, además, la lista de campos publicada.
2. **Mejor caso.** Se quita toda la materia que puede emparejarse respetando ME × (grupo oculto entero): R con R conjugada; una R real se empareja consigo
   misma si hay invariante simétrico. Lo que sobra es quiral y ninguna masa lo quita. Es una cota: no afirma que esas masas existan.
3. **Un factor puede condensar sin romper el ME** solo si en el mejor caso b > 0 y no queda materia quiral que lo sienta. Si queda, se mira caso por caso:
   si el vacío del grupo obliga a un mesón con carga del ME (Pf M = Λ⁴, o W ∝ 1/M), «rompe el ME»; si hay punto sin ruptura, W = 0 y «no condensa».
   Si por esa razón un modelo no admite el grupo oculto entero, se escribe en el archivo de estado enseguida.
4. **Subgrupos.** Romper en parte un grupo oculto puede dejar otros grupos. Se cuentan los condensados posibles también con subgrupos regulares (subconjuntos de raíces)
   y, si hay dos factores iguales, con el diagonal.
5. **Carrera posible** = al menos dos factores que cumplen 3 a la vez. Tabla de los 78 (y de los 71 contenidos). Es condición necesaria.
6. **Solo para los que pasen 5:** ventana de x de las fuerzas a un lazo con el contenido completo de cada modelo (una masa libre por tipo; niveles A, B, C de `a2cubed_forces`);
   potencial con K = −ln(S + S̄) + Σ|φ|², sin corrección añadida; U(1) anómalo exacto; cada condensado neutro en todas las cargas con las masas delante.
   «Fija el acoplo» = mínimo local en la ventana, en S y en lo que el U(1) anómalo mezcla con S, con prefactores que las masas permitidas puedan dar. Si solo se sabe que
   el cociente de masas necesario no está prohibido, se dice «no excluido», no «sí». Se da m₃/₂; usable: 10³ a 10⁶ GeV.
   Un mínimo que necesita una corrección de K elegida o una constante W₀ puesta a mano cuenta como «no».
7. **Controles del potencial.** SU(N) sola: solo un máximo en 2a Re S = √2. SU(6) × SU(7): Re S = 0,718 (`local-dilaton`). Dos métodos para lo que sostenga el veredicto.
8. **No se mira:** existencia de vacíos F = 0, protón, Yukawas, umbrales de cuerda, modelos nuevos.

Un «no» con su razón vale igual que un sí. Los 78 son una muestra de su clase: nada de aquí vale para la clase entera.
