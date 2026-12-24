# ¿Qué puede fijar el dilatón con las fuerzas ocultas que de verdad tienen nuestros modelos?

Tarea `dilaton`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de `model/opus-5.5-high` 56c6e5c1.
Identificadores propuestos: R6390 a R6399.

**Borrador: solo el criterio. Todavía no hay cálculo.**

## Criterio de aceptación (escrito y subido antes de calcular)

**Notación.** S es el dilatón, con 1/α de un grupo de nivel k igual a 4πk·Re S más el umbral. K = −ln(S + S̄) + Σ|φ|². W₀
es el superpotencial de los vevs; W_np, el de los condensados. X = e^(−8π²S) lleva carga bajo el U(1) anómalo.

**Lo que ya está hecho y no se repite.** Un solo condensado sin mínimo: R6047, R6092, R6117, R6139, R6155, R6159, R6168.
Carreras de condensados para el módulo T, no para S: R1375, R1376, R1461, R1477. Pendiente a un lazo: R6053, R6058,
R6066, R6072, R6150.

1. **Grupo oculto completo.** En cada modelo, vectores sin masa = 14 + cargados + neutros extra. Si hay neutros extra se
   identifican o se dice que no. Para cada factor: nivel, materia exacta, b con toda la materia, con la que ninguna
   masa permitida puede quitar, y sin materia. Las masas se marcan «calculada», «permitida» o «supuesta».
2. **Invariancia gauge.** Un término e^(−aS)φⁿ solo cuenta si es neutro bajo todos los U(1), con el desplazamiento de S. Se
   comprueba con las cargas exactas.
3. **Ventana.** 1/α visible en la cuerda entre 14 y 25. Se da aparte la ventana ancha, de 10 a 30.
4. **Un mecanismo pasa** en un modelo si, con los campos que ese modelo tiene, el potencial real completo (términos F de
   S y de todos los φ ligeros, y D) tiene un mínimo local en la ventana, con matriz de masas positiva salvo las
   direcciones gauge, y con acoplo oculto débil en la cuerda (1/α oculta > 3).
   Un punto con todas las F nulas y energía negativa se da como «fija el dilatón, pero no es un vacío acabado», aunque
   haya masas negativas permitidas en AdS, que se cuentan aparte.
5. **Rangos, fijados ahora.** Coeficientes desconocidos: módulo log-uniforme entre 0,1 y 10 en unidades de la cuerda, fase
   uniforme. Variante: además un factor ρⁿ⁻³ para el término de orden n, con ρ uniforme entre 1 y 2. Prefactor del
   condensado: 1/3 a 3 veces el holomorfo. Umbral oculto en 1/α: el valor calculado del repositorio ± 1; si no hay, 0 ± 3.
   Masas de materia oculta no calculadas: log-uniformes entre 10⁻⁶ y 1.
6. **Veredicto por fracción de sorteos en la ventana de 14 a 25:** ≥ 5 %, «sale sin ajustar»; entre 0,1 % y 5 %,
   «solo con ajuste»; menos, «no». La fracción depende del reparto elegido: se dirá.
7. **Escala.** Se da m₃/₂ y se compara con lo que piden las fuerzas en ese modelo. Si no coincide se dice, aunque el
   dilatón quede fijo.
8. **Dos métodos** para todo lo que sostenga el veredicto: ecuaciones D_I W = 0 frente a minimizar V desde puntos al azar;
   recuento de vectores en la red frente al motor o a los datos del repositorio.
9. **Sin supersimetría:** solo se lee el signo de la pendiente de lo ya calculado.

Un «ninguno de nuestros modelos puede, por esta razón» vale igual que un sí.
