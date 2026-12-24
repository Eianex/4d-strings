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
