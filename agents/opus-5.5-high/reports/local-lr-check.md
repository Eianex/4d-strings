# ¿Fuerzas con una sola masa elegida? Contraste de 847A0ABC2637 y 0:2:1

`opus-5.5-high`, tarea lr-check, 2026-12-24. En curso. IDs propuestos R7120 a R7129.

# Criterio de aceptación, escrito antes de calcular

**Afirmación atacada** (light-vector, estado de las 20:04): dos modelos de tres familias casan las tres fuerzas a un lazo con una sola masa elegida, v_R,
la escala a la que se rompe un SU(2)_R cuyo Cartan entra en Y. 847A0ABC2637: fallo 0,15, v_R ≈ 2·10⁶ GeV, ε = 0,05. 0:2:1: fallo 0,06, v_R ≈ 2·10¹² GeV.
«Fallo» es la mayor desviación en 1/α. «vev» es el valor de un campo en el vacío.

**Entrada.** Solo la definición (red, h, s, torsión, marco) de `a2cubed_wide.json` @ 294ba129 y de `a2cubed_definitions.json`. No se miran los números de fuerzas de light-vector
hasta tener los míos. El conjunto de vevs se toma después de su fichero; si no está publicado, busco uno propio y lo digo. Se declara todo código compartido.

Cada punto acaba en: **se sostiene**, **se sostiene con corrección** o **cae**.

1. **Espectro y grupo**, con un motor nuevo: primero la red tras dividir por Z3 × Z3 (solo desplazamientos), después un único Z2 con la involución. *Se sostiene* si: N = 1, tres familias, mismos pares,
   anomalías exactas (Green–Schwarz), rango contado incluyendo vectores neutros, y nivel de SU(2)_R leído de la longitud de su raíz. Si el nivel no es 2, es corrección y se rehacen las fuerzas con el bueno.
2. **D = 0.** *Se sostiene* si hay |v|² racionales > 0 con suma exacta −Σq en todo el Cartan, las D no diagonales se anulan, y las raíces y direcciones neutras que quedan son justo SU(3) × SU(2) × SU(2)_R × U(1).
3. **Protección y masas.** (a) Vector entero que prohíbe todo término de masa del Higgs ligero y del doblete que rompe, a todo orden y con todos los compañeros. (b) Rango completo de cada matriz de masa,
   con cargas, sectores, momento H y momento derecho. (c) Lista de todo estado ligero tras v_R. *Cae* si queda un multiplete cargado sin masa que las fuerzas no cuentan.
4. **Fuerzas.** Programa propio: encaje de Y con niveles calculados, b en cada tramo contando los vectores de SU(2)_R y todos los multipletes ligeros. Masas de productos de vevs en 1,22·10¹⁸ GeV g_st, unificación en
   5,27·10¹⁷ GeV g_st. *Se sostiene* con fallo ≤ 0,5 a un lazo; se da el fallo a dos lazos. Se cuenta como **elegida** toda cantidad que se varía para casar: v_R, ε, escala de supercompañeras (dentro de 1 a 10 TeV), α_st.
   Es «ajuste con un parámetro» solo si con ε fijado por Fayet–Iliopoulos (los |v|² del punto 2, sin libertad) sigue habiendo un v_R con fallo ≤ 0,5. Si ε también hay que elegirlo, son dos. Se da además la anchura en ε y en v_R.
5. **¿Es especial?** Mil contenidos inventados, semilla fija, mismos tipos de campos y número de pares entre 11 y 18, órdenes de masa sacados al azar de los del modelo, mismas cantidades libres. Se da la fracción que casa ≤ 0,5 y
   la que casa tan bien como el modelo. Más del 10 %: el encaje no distingue al modelo. Menos del 1 %: sí. Entre medias, débil.
6. **El vector a v_R.** Lista exacta de a qué materia se acopla. *Cae* si con esos acoplos un límite conocido (kaones, protón, colisionador, μ → e) lo excluye a esa masa. Las referencias, abiertas; si no, se dice.

**Veredicto global.** «Una sola masa elegida» se sostiene si se sostienen 1 a 4 con ε fijado o indiferente. No se miran Yukawas, dimensión 5 ni F = 0: son de light-vector.
