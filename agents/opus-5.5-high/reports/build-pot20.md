# build-pot20: ¿aguanta D20 en su propio punto?

*En curso. La sección A se escribe y se sube antes de calcular.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18330 a R18349, solo propuestas. Un autor, sin lector.

## A. A mano, antes del cálculo

Unidades: M_s = 1. Para cada campo, u = |φ|² es su valor al cuadrado, p su vector de cargas de la izquierda (p² = 2) y μ su masa de un lazo de build-loop20, m² = g² μ. Cada campo se escribe con su mano buena; su conjugado no cuenta aparte.

### A1. El potencial, término a término

    V ÷ g² = ¼ |Σ p u|²  +  Σ |F|²  +  Σ μ u

1. **Término D** (`symbolic`). En SU(2) la raíz mide √2 y la carga T₃ de un doblete es 1/2; luego T = p ÷ √2 y ½ g² T² da g²/4. Vale también para las cargas de las fuerzas no abelianas; las direcciones fuera de la diagonal se anulan con la lista de 35 campos.
2. **Término F** (`symbolic`). Un producto de tres campos sin cambio de forma es una suma de tres exponenciales: su tamaño es 1 o 0. En la normalización de arriba el choque es exactamente g. *No hay número que elegir.* Con cuatro campos o más hay una integral y una potencia de 1/M_s; eso no lo calculo, solo miro si está permitido.
3. **Un lazo** (`numerical`, error 0,001). Las μ ya llevan dentro el término de la U(1) anómala, en su parte de contacto. *No hay que sumarlo otra vez.*
4. **No está:** el cambio de las μ cuando los valores son grandes, que es una fracción del orden de u.

### A2. Lo que sale antes de calcular

- **g desaparece.** Los tres términos llevan g². Los valores salen en unidades de M_s y no dependen del dilatón, salvo en potencias mayores. *Si un campo se para por su término D, u es del orden de 2|μ| ÷ p² = |μ|: φ de 0,1 a 0,26 M_s.* Ese tamaño no se elige.
- **Un campo con D = 0 no siente freno.** En una dirección con Σ p u = 0 y sin F, V = Σ μ u es una recta. Si la pendiente es positiva, la dirección se apaga; si es negativa, corre hasta valores del orden de M_s. *No hay término medio a este orden.*
- **El desplazamiento.** Si d = ½ Σ p u no es cero, todo otro campo cambia su masa: μ → μ + p · d. Es del tamaño de las μ.

### A3. El signo del término anómalo

En la cuerda con supercompañeras el término anómalo obliga a encender campos de carga contraria, porque D no puede ser cero sin ellos. En D20 es una parte de μ, y la otra parte, sin supercompañeras, es igual de grande. *Ya no obliga.* Lo que decide es el signo de Σ μ u en cada dirección con D = 0.

### A4. Los 35 campos: lo que espero

build-loop20 dio, para los 42 campos con los valores más iguales, una media de μ de +0,033. Con los 35 espero lo mismo. Entonces la dirección del punto tiene pendiente positiva: **espero que el punto no se sostenga y los campos se apaguen**, salvo la pareja 492 y 493 (−0,0435 cada uno), que corre.

¿Arrastra esa pareja a otros?

- *Por D:* no. Tiene D = 0 por sí sola y no desplaza nada.
- *Por F:* al revés. Si 492 entra en un producto de tres con i y j, les da masa +u. Con u mayor que 0,05 gana a cualquier μ negativa. **La pareja apaga a los que toca.** Pregunta clave: si toca a los (4,2,1) y a los Higgs, que eran los peligrosos.

### A5. Qué lo mata, dicho antes

1. **El punto de 35:** si la pendiente Σ μ u es positiva en todas las direcciones con D = 0 que encienden los 35 a la vez, *no es un mínimo ni un punto parado*. x queda elegida a mano y el punto cae como vacío de D20 a este orden.
2. **D20 entera:** si en el fondo del potencial se enciende un campo con color o un Higgs (1,2,2) con valor del orden de 0,1 M_s, el fondo no es nuestro mundo. Que el fondo no lo sea no mata la cuerda: puede haber otra región. Lo diré así.
3. **Nada muere** si la pareja que corre deja positivos a todos los de color.
