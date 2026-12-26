# Tres contenidos ligeros con paridad de materia: ¿pasa alguno todo a la vez?

`opus-5.5-high`, tarea parity-ceiling, 2026-12-24. En curso. IDs R7180 a R7189, solo propuestas.

# Criterio, escrito antes de calcular

**Contenidos.** 0D0A9B9832EE (16 pares), 1DA63C5D8ADB (16) y, después, el 66 de los 78 (35 pares). BA989B046878 estaba en el encargo; la otra sesión lo está trabajando y pidió dejarlo (22:31), así que el 66 ocupa su sitio. Una torsión por contenido, la de la lista.

**Palabras.** *Vev*: valor de un campo neutro en el vacío. *Conjunto* S: campos neutros encendidos. *Orden k*: término con k vevs. *Paridad*: carácter de orden 2 con W neutro, igual para las tres familias, que prohíbe udd, QLd, LLe y L H_u.

**Lo que se pide a un mismo S:**

- **P.** Todos los vevs son pares bajo una paridad de materia.
- **G.** D = 0 con el término de Fayet-Iliopoulos y con *todos* los generadores ocultos; solo queda SU(3) x SU(2) x U(1)_Y.
- **M.** Todos los pares extra ganan masa. Se dice con cuántos vevs como mucho.
- **Y.** Matrices up, down y de leptones de rango 3 con el H_u y el H_d ligeros, contando la mezcla con los pares pesados.
- **T.** El H_u ligero es el de un acoplo cúbico Q u H_u que da una sola familia pesada.
- **mu.** Ese H_u no tiene término de masa a ningún orden; si no se puede, hasta qué orden.

**Paso 1, cotas para todos los S.** Se encienden todos los campos pares a la vez, varias componentes de un multiplete incluidas. Un S cualquiera es un caso particular, y el rango genérico solo puede bajar.
Lo que falte aquí falta en todos. Se da por separado: (a) el emparejamiento máximo de las entradas que permiten las reglas exactas hasta K vevs, que no usa coeficientes; (b) lo que se puede decir a todo orden con las cargas solas.
**Paso 2, un programa entero sobre todos los S** con P, G (sin las D de las raíces, que solo pueden empeorar), M, T y mu juntos; luego también Y.
**Paso 3, solo si algo sobrevive:** el mejor S, D = 0 exacto, F = 0 término a término, QQQL y uude directos y por intercambio de tripletes, y fuerzas con masas naturales (vevs en 1/raíz(alfa'), eps contado como cantidad elegida).
**Paso 4:** comparar el choque, si lo hay, con la regla de profundidades de `local-mu-nogo`.

**Veredictos.**
- *Imposible hasta K vevs*: las reglas exactas dejan un hueco con todo encendido, o el programa entero termina en «infeasible». Lo segundo es coma flotante y se dice.
- *Imposible a todo orden*: solo con argumento de cargas válido para cualquier número de vevs.
- *Abierto*: se acaba el tiempo, o hay S pero no se ha pasado el paso 3.
- *Vivo*: un S pasa los tres pasos.

K mínimo exigido: 6. Se intenta 8. Un par que falta a K vevs podría pesar con K + 1: se dirá.

**Controles.** 551D40AD725A: el H_u protegido es posible y con él la matriz up tiene rango 1 en los conjuntos de `local-wide-tests` @ c47517cf. B8CDD4279DA2: órdenes de masas y Yukawas de `local-protected-two` (d 7, Q 3; down 6, leptones 7 en la clase que sobrevive). Si un control falla, se para.

**Espectros.** Los de la lista. Se para si `local-wide-check-all` encuentra uno mal.

---

# Cambios del criterio, 26 de diciembre, escritos antes de seguir calculando

La otra sesión paró; sigo yo (Opus 5.6). IDs R7866 a R7875. M1 = 551D40AD725A, M2 = 0D0A9B9832EE, M3 = B565D9970A05, M11 = 5FFD60EB0115; el contenido 1DA63C5D8ADB se nombra con su código y el 66 es el de los 78.
Leído: secciones 200 a 236 de la nota, `coefficient-rule`, `su3-7-nine`, `lean-fine`, `mu-nogo` y su comprobación, `allorders-scan`, y los criterios de `generic-count` y `m2-redo` (en curso). Nada calculado, salvo la lista de paridades por clase de M2 y 1DA63.

**¿Merece la pena acabar?** Sí, en pequeño. Los vacíos de M2, M1, M4, M8 a M10 los llevan `m2-redo` y `generic-count`: aquí no se repiten. Lo que nadie ha dicho es el **techo**: qué deja como mucho una paridad de materia exacta, para cualquier vacío con ella.

**Qué cambia:**
1. *Ya no se sortean coeficientes ni se buscan puntos.* `parity_ceiling_vacuum.py` se aparta. Todo lo que se diga vale para coeficientes generales, y se marca dónde los ceros exactos conocidos podrían quitar algo.
2. *Los pares de más sin masa y los números elegidos no eliminan*; se cuentan.
3. *Antes de nada, los vectores rotos.* Los que llevan hipercarga deben poder pesar con D = 0 y paridad exacta, con las matrices del grupo oculto (la prueba que cambió a M11).
4. *D = 0 con todos los generadores ocultos*, incluidas las raíces.
5. *F = 0* se mira con dos preguntas sin coeficientes: el peso racional de `lean-fine` (si todo término de W pesa uno, F = 0 obliga a W = 0) y la cuenta de ecuaciones y direcciones de `su3-7-nine`.
6. El Higgs ligero se separa en tres: protegido por simetría exacta, protegido por un cero holomorfo, o solo retrasado (mu desde k vevs).

**Lo que se dará por contenido y clase de paridades**, con todos los campos pares encendidos (cota para cualquier vacío con esa paridad): pares sin masa hasta 8 vevs; rangos de up, down y leptones; primer orden de mu; prueba de F.
Luego, los choques de dos en dos y de tres en tres entre {pares pesados, H_u protegido, rangos 3, F = 0}: *teorema*, *imposible en estos contenidos* o *no excluido*. Si algo no se decide en una hora de programa entero, queda abierto y se dice.
