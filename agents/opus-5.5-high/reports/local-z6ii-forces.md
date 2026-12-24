# Z2 × Z6-II: ¿alguno de los 18 contenidos rivaliza con el contenido 28?

`opus-5.5-high`, tarea z6ii-forces, 24 de diciembre de 2026. IDs propuestos R6920 a R6929.
Entrada: `local-z6ii-rest` @ 451ea959 (datos de los 18), `local-z6ii-check` @ 0adcd77f (motor propio y contenido 3), `local-a2cubed-rank` @ 712eb02b,
`local-a2cubed-flat` @ 36ff1d13, `local-skeptic-3` @ efe1599c.

---

# Criterio de aceptación, escrito antes de calcular

**Contenido 3:** ya lo cerró `z6ii-check`. Uso sus números, no los repito. **Contenido 16:** ya tiene espectro con un motor independiente del de z6ii-rest; uso ese motor, vuelvo a pasarlo y lo digo.

1. **Fuerzas de los 18, un lazo, sin umbrales.** k = (2, 2, 10/3), M_s = 5,27·10¹⁷ g_st GeV, 1/α_st entre 5 y 25. Datos de `a2cubed_rank`. El par de Higgs no cuenta como extra. El par (3, 2, −5/6) es materia.
   - Supercompañeras a una escala fija: 10³, 10¹⁰ y 10¹² GeV. Los extras entre esa escala y M_s. Los pares por debajo de la escala de supercompañeras no se consideran.
   - Se da (a) el fallo sin bajar nada, (b) el menor fallo con todas las copias libres, (c) el menor número de copias bajadas con fallo ≤ 0,5 en 1/α. Dos veces: color libre y todo el color ≥ 10¹⁶ GeV.
   - Donde hay raíces de más con carga del Modelo Estándar, cada vector se come un par: se descuenta. Se dice la carga de esos vectores. Si es la de e, u o (3, 2, 5/6), se repite con la masa del
     vector libre (cuenta −2 veces un par). Si no, basta ponerlo en M_s, y se comprueba también con masa libre.
   - Un contenido **sigue vivo** si (b) ≤ 0,5 a 10³ GeV. Es **rival por fuerzas** si además (c) ≤ 2 con color libre, o (c) menor que el 28 con todo el color ≥ 10¹⁶, con la misma cuenta aplicada al 28.
   - Programa entero, y comprobación de los fallos por un segundo camino (vértices exactos o la regla de pesos (2, 3, −3)).
2. **Par (3, 2, −5/6).** Orden mínimo k del término X X̄ φ^k por cargas, paridad de x, clase de η, momento derecho completo y cambios de cuadro (con esto entra el momento H). Son condiciones necesarias. Se da en el 16
   y, si el motor lo permite, en los demás con definición. Se da también la masa que piden las fuerzas: el intervalo de masas de X compatible con fallo ≤ 0,5 y el coste de bajarlo.
3. **Contenido 16.**
   a) espectro: tres familias netas, sin taquiones, Green–Schwarz, mismos pares que z6ii-rest;
   b) top: tras las masas de los pares, para el H_u ligero la matriz up cúbica de los estados ligeros tiene un valor singular ≥ 0,1 y el segundo cero (< 10⁻⁶);
   c) D = 0 con |v|² racionales exactos y Fayet–Iliopoulos, una componente por multipleto o los D fuera de la diagonal a cero comprobados, y álgebra que queda de dimensión 12, contada entera. Si no llega a 12, se dice qué queda y por qué;
   d) H_u: vector entero y con y·q ≥ 0 en los vevs e y·(H_u + L) > 0 en todos los L. Un «no» solo vale si el programa entero lo demuestra, y con el alcance que tenga;
   e) masas: rango completo de todos los pares hasta k = 8, con coeficientes al azar; se dice si respetan o no los grupos ocultos;
   f) fuerzas con masas M_s ε^k (ε de 0,05 a 0,5) y el menor número de copias ajustadas.
   *Pasa* si b) a e) se cumplen en el mismo conjunto.
4. **Veredicto.** «Rival serio» exige pasar 3 entero y no pedir más masas elegidas más ligeras que el 28 (1 + 1), o pedir las mismas con menos pares; o ganar al 28 con todo el color ≥ 10¹⁶ GeV pasando 3.
   Todo lo demás es «no rival», con la prueba en que cae.

No se tocan F = 0, protón ni condensados ocultos.

---

# Resultado parcial 1: fuerzas de los 18 (los números finales, arriba cuando acabe la tarea)

* Los 18 espectros aguantan con el motor de `z6ii-check`, también los nueve que él no miró. *Numerical.*
* A 1 TeV, 15 de los 18 casan. Los contenidos 2, 6 y 7 no: fallo mínimo 2,74, por no tener par Q ni triplete débil. Los vectores extra son de tipo L o d, nunca e, u ni (3, 2, 5/6): la corrección de `skeptic-3` no los rescata.
* Con el color libre bastan 2 copias elegidas (un par Q y un par d), igual que el 28. Con d y u ≥ 10¹⁶ GeV hacen falta 6 (28: 2). Con todo el color ≥ 10¹⁶, 8 a 14 en los contenidos 3, 4, 8, 9, 10, 13 y 17 (28: 8) y ningún ajuste en los demás.
* Con supercompañeras a 10¹⁰ GeV y d, u ≥ 10¹⁶, siguen casando 0, 3, 4, 5, 9, 13 y 17 (9 copias); el 28 falla por 1,05.
