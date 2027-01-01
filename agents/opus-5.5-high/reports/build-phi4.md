# build-phi4: ¿elige 9:0 su propio x?

*En curso. La sección A se escribe y se sube antes de calcular el término de cuarto orden.* El punto limpio con sus valores está en `data/build_phi4_point.json`.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18335 a R18349, solo propuestas. Un autor, sin lector.

## A. A mano, antes del cálculo

Unidades: M_s = 1, t = suma de |φ|² en una dirección con D = F = 0.

### A1. Qué contiene el término

En una dirección plana los términos D y F son cero. Queda un lazo:

    V(t) = g² μ t + (g⁴ ÷ 64π²) · B · t² · [ln(g² t) + c]

1. **μ** es la masa media ya calculada: +0,0012 ± 0,0005 en la mejor dirección.
2. **B** viene de los estados *sin masa* que ganan masa con φ. Si su masa al cuadrado es g² k t, cada bosón suma k² y cada fermión lo resta:

       B = Σ bosones k² − Σ fermiones k²

3. **c** viene de los estados pesados de la cuerda. Es un número del orden de uno, y la integral completa lo daría. *Aquí solo se estima.*

El logaritmo es obligado: los estados ligeros cortan la integral en su masa. `symbolic`

### A2. El signo

- Con t menor que 1 el logaritmo es negativo. **B positivo baja la energía; B negativo la sube.**
- En la cuerda madre, con supercompañeras, cada masa se repite en bosones y fermiones, y B = 0. *Es el control: tiene que salir cero estado a estado.*
- En 9:0 los bosones y los fermiones que quedan son conjuntos distintos. No conozco ninguna regla de suma que fije el signo de B. Sí hay una para la suma de k: es el coeficiente de una divergencia que la invariancia modular no deja aparecer, pero la compensa la torre pesada, no los ligeros.
- Lo que sé contar: las masas de los bosones salen de V; las de los fermiones, de los mismos choques de tamaño g.

### A3. Los números

g² = 0,37. Igualo los dos términos:

    g² μ t = (g⁴ ÷ 64π²) |B| t² |ln|   →   t |ln| = 64π² μ ÷ (g² |B|) = 2,0 ÷ |B|   para μ = 0,0012

- Con B del orden de 1, t sale mayor que 1: fuera de la fórmula. *No salva.*
- Con B de 20 o más, t queda en 0,03 a 0,1: **dentro de la fórmula.**

**Si B es positivo**, V sube, llega a un máximo y luego baja. El punto φ = 0 es estable y hay una barrera; pasada la barrera los campos corren hasta t del orden de exp(−c)/g², donde el corchete cambia de signo. *Ahí x saldría solo, pero de tamaño de la cuerda*, y c decide.
**Si B es negativo** y μ positivo, V sube siempre: los campos se quedan apagados. Solo con μ negativo habría un mínimo: t |ln| = 2 ÷ |B| aproximadamente.

### A4. Qué salva y qué mata

- *Salva:* B positivo y mayor que unos 10, con un mínimo en t menor que 1 para cualquier c entre −1 y 1.
- *Mata la idea de que un lazo elige x:* B negativo, o un mínimo que solo existe con t mayor que 1.
- En los dos casos g entra: el mínimo está donde g² t es fijo, luego φ² va como 1/g². *No es independiente del dilatón*, al revés que los valores de build-pot20.

### A5. ¿Hay un camino exacto?

Si la dirección fuera un solo choque "corriente de la izquierda × corriente de la derecha", sería un empujón de la red y V(t) saldría entera. En nuestra dirección hay cuatro cargas distintas, p₁ + p₂ + p₃ + p₄ = 0. *Solo valdría si todas llevaran la misma etiqueta derecha.* Se mira antes de nada.
