# build-longweak: ¿son débiles los choques largos, y sale de ahí la constante pequeña?

*(resumen y página para el propietario: al terminar; la sección A se escribe y se sube antes de calcular)*

## A. A mano, antes de calcular

**La idea.** Los choques cortos fijan los valores y dan W = 0. El primer choque que rompe la regla tiene n campos y es débil. Entonces W₀ ≈ su fuerza × los valores ya fijados.

**A1. n! no gana** (`symbolic`). La fuerza lleva 1 ÷ n!, pero también un entero de la izquierda, ℓ, y los números r de la derecha. En un plano y un bloque los dos lados son iguales, y el coeficiente es r(n)² ÷ n!.

- La serie tiene un borde conocido, en u = 1. Una serie con borde finito tiene coeficientes que caen como una potencia, no como 1 ÷ n!.
- Luego r(n)² crece como n! × (número)ⁿ. Los enteros se comen el factorial.
- El término de n campos pesa uⁿ, con u el valor medido desde el centro hasta el borde. Es pequeño por u, no por n!.

El ejemplo del encargo, 2.235²⁰ ÷ 20! ≈ 4·10⁻¹², supone enteros de tamaño uno. No lo son.

**A2. Los cortos no fijan los valores** (`symbolic`). Este es el golpe a la idea, y vale para cualquier cuerda.

1. La regla W = 0 (r = r') dice: hay pesos q con peso total 1 para todos los choques cortos.
2. Multiplicar cada campo por e^(q·α) multiplica W corto por e^α. Si F = 0 y W = 0 en un punto, también en todos los de esa línea. *La regla que hace W = 0 deja siempre una dirección libre, α.*
3. Se añade un choque largo T de peso p. Sobre la línea, W(α) = T·e^(pα).
4. El equilibrio en α pide p·T = 0. Si p no es cero, T = 0 y W = 0.

**Con un solo choque que rompe la regla, a primer orden W es exactamente cero, no pequeño.** El término D no ayuda: elige un punto dentro de la familia, no la crea. La excepción es p = 0 para todos los pesos q posibles: un choque largo que sea cociente de choques cortos. Si los cortos son todos de tres campos, q = 1/3 sirve, p = n ÷ 3 y no hay excepción.

**A3. Con dos choques que rompen la regla** (`symbolic` para una dirección). Fuerzas A y B, n₁ < n₂ campos, x el tamaño común de los campos:

    W(x) = A·x^n₁ + B·x^n₂
    equilibrio:  x^(n₂ − n₁) = − n₁·A ÷ (n₂·B)
    W = A·x^n₁ · (1 − n₁/n₂)

Si las fuerzas caen como una potencia, A ÷ B ≈ R^(n₂ − n₁), con R el borde. Entonces x ≈ R·(n₁/n₂)^(1/(n₂−n₁)):

- n₁ = 6, n₂ = 9: x = 0.87 R, W = 0.15 × A·R⁶
- n₁ = 9, n₂ = 12: x = 0.91 R, W = 0.11 × A·R⁹
- n₁ = 18, n₂ = 21: x = 0.95 R, W = 0.057 × A·R¹⁸
- n muy grande: x → R, W → (3/n) × (1/e) × A·Rⁿ

Los campos se van al borde, donde el choque largo ya no es débil. **W baja como 1 ÷ n, no como xⁿ.** Para 10⁻⁸ harían falta unos 10⁷ campos.

**A4. Lo que haría falta para que la idea viviera.** Que otra cosa, que no sea un choque de la misma W, sujete α. Entonces W₀ ~ uⁿ: con u = 0.56, n ≈ 32 a 40; con u = 0.3, n ≈ 15 a 19; con u = 0.1, n = 8 a 10. Y ese agente sería el origen de la constante, no el número n.

**A5. El área libre tampoco, y corrige a build-w0.** Allí propuse W = −a·b ÷ c con fuerzas e^(−c_a T), e^(−c_b T), e^(−c_c T). Pero T es también un campo. Su equilibrio pide (c_a + c_b − c_c)·W = 0. O el exponente total es cero, y W no es pequeño por T, o W = 0. *Un área libre borra la constante que ella misma hace pequeña.* La nota del coordinador es el caso con S:

    D_S W = 0:  P' = −W ÷ (2as)        D_T W = 0:  A' = −W ÷ (2ct/3)
    W = A' + P'   ⇒   (1 + 2as)(1 + 2ct/3) = 1

Comprobada a mano: imposible con s, t, a, c positivos y W distinto de cero.

**A6. La cuenta de build-w0 se amplía:** a la tabla (choque, campo) se añade una columna por cada tamaño libre, T y S, con el exponente de cada choque.

**Qué se comprueba con números.** (1) El crecimiento de los coeficientes: *A1 falla* si r(n)² ÷ n! cae más deprisa que cualquier potencia hasta n = 18. (2) Los 32 vacíos: *A2 los explica* si F de tres campos y F de seis campos son cero por separado, de modo que toda la línea α es solución. *Falla* si en alguno se compensan. (3) A qué orden llega r' = r + 1 en M1 y en 53-4.
