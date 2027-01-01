# build-onesix: un paso de orden seis, para que la regla de tres venga de la cuerda

*En curso. La sección A se escribe y se sube antes de calcular.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18355 a R18369, solo propuestas. Un autor, sin lector.

## A. A mano

Notación: V es el giro (orden 6, a la derecha), W el paso de orden dos con (−1)^F, T el de orden tres, k = 0, 1, 2 el sector de T, p el vector de cargas de la izquierda, I* la red de la madre.

### A1. (a) Las fases

2 y 3 no tienen factor común: un paso S de orden seis es lo mismo que W y T juntos. Las condiciones se separan:

- W: la de siempre, con (−1)^F. No cambia.
- T: 3T en la red de las raíces, **3T² par**, 6V·T y 2W·T enteros.

*(−1)^F no toca a T.* No hay condición cruzada. `symbolic`

### A2. (e) Qué es la carga del sector

Un estado del sector k tiene p en I* + kT (más lo que pongan V y W). En un choque la suma de p es 0. Entonces la suma de kT está en la red, y eso solo pasa si **la suma de k es 0, 3, 6…** La regla es exacta a cualquier orden.

Pero sale *solo de p*. El sector es una función de p que respeta las sumas, y toda función así se escribe k ÷ 3 = p·u, con u un vector fijo de la izquierda. Por tanto:

**La etiqueta del sector es un elemento de las U(1) que la cuerda ya tiene. No es una carga nueva.** `symbolic`

Hipótesis: T conmuta con V y es una traslación de la izquierda. ¿Y si T mueve también la derecha? La red derecha es E6 y el giro (1,1,2)/6 deja quietos 1 × 1 × 3 puntos: los tres del centro de E6. Ese centro está pegado al de la izquierda, así que mover la derecha equivale a mover la izquierda. *No escapa.* Solo escapa un T que baraje tres fuerzas iguales, que no es una traslación.

### A3. La consecuencia: ida y vuelta

Dividir por T y dividir después por u devuelve la cuerda de partida. Así que:

- una cuerda con una regla de tres *elegida*, u, con 3u² par, es la misma cosa que
- una cuerda con un paso de orden tres cuya etiqueta *es* esa regla.

**D20 con su regla ya es una cuerda con un paso de orden seis, vista desde otra red.** Lo que se elige no es la regla: es qué campos se encienden, que pueden romperla o no. Eso sigue siendo elección en las dos descripciones.

Lo que sí se gana es una condición: 3u² par es lo mismo que pedir que la regla no tenga anomalía. Espero que coincida con A = 0 de build-point20, o sea *quarks nuevos de tres en tres*. Lo comprobaré.

### A4. (b) Las familias

Sea n₀ + n₁ + n₂ el reparto de las familias de la cuerda sin T según su carga bajo T. Al dividir quedan n₀, más las que nazcan en los sectores 1 y 2.

- *T divide* (18 → 6, 9 → 3) si los sectores 1 y 2 no traen familias netas.
- *T no divide* si cada sector repone las que se van. Con 6 → W → 3 hace falta que el total siga en 6 antes de W. Es la ida y vuelta de A3: siempre hay cuerdas así.

Así que (b) no mata nada. La madre de D20, con seis, vale.

### A5. (c) Qué cargas tienen que llevar las familias

El Higgs ligero lleva 0 y F y Fᶜ son opuestas (build-point20).

*Con (0,1,2)*, cada F solo casa con un Fᶜ, y con el mismo para u y para d, porque H y su conjugado llevan 0. Las dos matrices son la misma permutación. **Ángulo de Cabibbo exactamente cero** mientras la regla viva.

¿Qué la rompe? Los campos que rompen la fuerza de la derecha, de tamaño v = M_R ÷ M_s. El ángulo sale de v²: con M_R entre 10¹² y 10¹⁴ GeV, de 10⁻¹¹ a 10⁻⁷. El medido es 0,22. *Falla por seis órdenes o más.* Si la rompe un campo grande, sale bien el ángulo, pero los quarks nuevos dejan de estar protegidos y las fuerzas pierden sus tres ligeros.

*Lo mismo para cualquier familia suelta:* si una lleva otra carga, sus ángulos salen de v². V_cb = 0,04 y V_ub = 0,004 lo impiden.

**Resultado: si la regla de tres protege los quarks nuevos, las tres familias llevan la misma carga**, (1,1,1) o (0,0,0), y Fᶜ la opuesta. La suma es 3f = 0 módulo 3: sin anomalía, sin pedirlo. `symbolic`, con el tamaño `heuristic`. Es lo que tiene N46c, sin haberlo buscado por esto.

*Lectura:* las tres familias nacen en el mismo sector del paso, no una en cada uno. La idea bonita de "tres sectores, tres familias" choca con el ángulo de Cabibbo.

### A6. (d) Los que rompen

S6 · S6 · B · B′ pide 2s + b + b′ = 0, con B y B′ una pareja con su espejo (no dos gemelos). Con s = 1, b + b′ = 1: los dos llevan 2, o uno 0 y otro 1.

### A7. Qué se decide, y qué haré

1. Comprobar A3 con números: dividir D20 por su propia regla, ver qué cuerda sale "sin el tres", y volver.
2. Comprobar que 3u² par equivale a A = 0 en todas las reglas.
3. Las cuerdas vecinas D20 ÷ T y 9:0 ÷ T no están en nuestras listas. Mirar un número fijo de ellas, contado: tres familias, sin taquión, y familias escalares de sobra.
4. Si no dan nada mejor, pasar a la otra puerta: SU(5) volteada en la madre de D20.
