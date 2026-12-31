# build-longweak: ¿son débiles los choques largos, y sale de ahí la constante pequeña?

**Construido:** el crecimiento exacto de las fuerzas largas de M65 hasta 30 campos y la condición para que un choque largo dé la constante del freno.
**Qué cambia:** la constante no sale de 1 ÷ n!. Puede salir de xⁿ, con x el valor de los campos medido desde el centro al borde, pero solo si *dos* choques largos de peso distinto se equilibran, o si los cortos ya sujetan los campos de peso cero. El área libre que propuse en build-w0 queda descartada como origen.
**Nuevo y comprobación:** nuevos, r(N) hasta 30, la cuenta de órdenes de M1 y la razón de 22 de los 32 ceros. Comprobaciones: la regla de "un solo choque no basta" ya estaba en build-const (R17652) y la nota del coordinador sobre S y T.

## Página para el propietario

**Paso 1. La idea.** El freno necesita un número pequeño, de 10⁻¹⁰ a 10⁻⁸. Un choque de muchas partículas a la vez lleva delante 1 ÷ n!. Para n = 20 eso es 4·10⁻¹⁹. ¿Y si el número pequeño es solo eso?

**Paso 2. No es eso.** Cada choque lleva también dos números enteros, uno por cada lado de la cuerda. Crecen igual de deprisa:

- 6 partículas sin girar: 2 × 2, entre 6!
- 9 partículas: 8 × 8, entre 9!
- 12 partículas: 152 × 152, entre 12!
- 15 partículas: 1240 × 1240, entre 15!

Medido en la unidad natural, el resultado es 1.6, después 0.9, después 4.2, después 1.8. No baja. *Los enteros se comen el factorial.*

**Paso 3. Lo que sí baja.** Cada partícula añade un factor x: el valor del campo comparado con el máximo que la teoría admite. Con x = 0.4:

- 6 partículas: 0.004
- 12 partículas: 0.00002
- 18 partículas: 0.00000007

Hacia 17 a 22 partículas se llega al número del freno.

**Paso 4. El obstáculo.** La regla que hace W = 0 deja siempre un movimiento libre: estirar los campos a la vez. Un único choque largo empuja ese movimiento sin nada que lo pare. Los campos se van a donde el choque vale cero, y el número pequeño desaparece.

**Paso 5. La salida.** Con dos choques largos, uno frena al otro. Los campos se paran donde los dos empujan igual. Si los dos tienen longitudes seguidas, por ejemplo 18 y 19, basta que el segundo sea unas dos veces más fuerte para que x sea 0.4 o 0.5. Entonces el número sale entre 3·10⁻¹⁰ y 2·10⁻⁸: justo el del freno. *(cuenta a mano; ninguna cuerda lo hace todavía)*

**Paso 6. Qué cuerda buscar.** Una en la que la regla se rompa hacia los 18 o 20 campos, y dos veces casi seguidas. M1, con todos sus campos permitidos encendidos, la rompe demasiado pronto: entre 5 y 11.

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

**A7. Corrección, escrita después de los números.** En A3 supuse que las dos fuerzas caen exactamente igual, y concluí "W baja como 1 ÷ n, no como xⁿ". Es demasiado fuerte. La fórmula de A3 vale para cualquier cociente:

    y = x ÷ R      y^(n₂ − n₁) = (n₁ ÷ n₂) × (A Rⁿ¹) ÷ (B Rⁿ²)      W = A Rⁿ¹ · yⁿ¹ · (1 − n₁/n₂)

Si la segunda suma es ρ veces mayor que la primera, y ≈ (1/ρ)^(1/(n₂−n₁)), y W sí lleva yⁿ¹. También corrige la frase de build-w0 "ninguna potencia xⁿ": W depende solo de las fuerzas, pero puede ser una potencia alta de un *cociente* de fuerzas.

## B. El crecimiento de las fuerzas (paso 2 del encargo)

`numerical`: la función sigma de build-allorders, con 60 cifras; los valores salen enteros con error 6·10⁻³⁹. Esa función está comprobada por cuenta directa hasta N = 12 y no demostrada más allá.

| n campos sin girar en un plano | r(n) | r² ÷ n! | r² ÷ n!, en unidades del borde (× 17.1946^(n/3)) | Λⁿ ÷ n! con entero 1 |
|---:|---:|---:|---:|---:|
| 6 | 2 | 5.6·10⁻³ | 1.64 | 0.17 |
| 9 | −8 | 1.8·10⁻⁴ | 0.90 | 3.8·10⁻³ |
| 12 | −152 | 4.8·10⁻⁵ | 4.22 | 3.2·10⁻⁵ |
| 15 | −1240 | 1.2·10⁻⁶ | 1.77 | 1.3·10⁻⁷ |
| 18 | 6848 | 7.3·10⁻⁹ | 0.19 | 3.0·10⁻¹⁰ |
| 21 | −621440 | 7.6·10⁻⁹ | 3.36 | 4.2·10⁻¹³ |
| 30 | −2.2·10¹⁰ | 1.9·10⁻¹² | 4.31 | 1.1·10⁻²² |

- **A1 se cumple.** En unidades del borde la fuerza queda entre 0.2 y 4.3 hasta n = 30, sin bajar. El borde u = 1 y este crecimiento son la misma información.
- *La mayor y la típica.* De los repartos de n entre los tres planos, cerca de la mitad da cero. El mayor r es siempre el de todos en un plano. La mediana de los demás crece: 2, 4, 6, 36, 152 para n = 6, 9, 12, 15, 18.
- *Más fuertes que un bloque.* Si cada campo está en un bloque distinto, el entero de la izquierda es n! y no queda nada de 1 ÷ n!. Con seis bloques ya pasa a n = 6 (720). Más allá, el número de bloques lo limita; no he contado todos los casos.
- *Con seis t o más.* No hay regla exacta. Queda la medida de build-allorders: con una U por plano, tamaño de 3 a 5 con errores grandes. La serie no puede caer como 1 ÷ n! en ninguna dirección que tenga borde. (`heuristic`)
- La literatura dice lo mismo de otras cuerdas de tercios: las fuerzas de orden alto son mayores que uno y crecen con el orden, y el número de choques también (J. Giedt, hep-ph/0007193, que cita a Cvetič y otros; abierta).

**Cuántos campos hacen falta** para que 0.0885 · uⁿ esté entre 10⁻¹⁰ y 10⁻⁸ (`symbolic`):

| valor ÷ borde | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.56 | 0.7 |
|---|---|---|---|---|---|---|---|
| n | 7 a 9 | 10 a 13 | 13 a 17 | 17 a 22 | 23 a 30 | 28 a 36 | 45 a 58 |

## C. ¿Vale el primer orden? (paso 3)

**Tres casos** (`symbolic`; el primero es R17652 de build-const, aquí con su consecuencia).

1. *Un solo choque de peso p ≠ 0.* W = 0 exacto. El primer orden no vale nunca.
2. *Dos choques de pesos distintos, seguidos en longitud.* W = fórmula de A7. Ejemplo con 18 y 19 campos: y = 0.4 da 3·10⁻¹⁰ y y = 0.5 da 2·10⁻⁸. Pide que la suma de los de 19 sea de 1.9 a 2.4 veces la de los de 18. Con longitudes que difieren en tres (el salto de tres t con U), el cociente tiene que ser de unas 7 a 14 veces.
3. *Un choque de peso cero.* Es la idea del coordinador en la forma en que sí funciona. Campos X de peso uno e Y de peso cero, W = X·f(Y) + …. Los cortos piden X = 0 y f(Y) = 0, y eso *sujeta* Y. El primer choque largo hecho solo de Y da W₀ = su valor en ese punto, y las correcciones son de segundo orden. Pide que haya al menos tantas ecuaciones f como campos Y, y que el cero de f caiga dentro de la zona fiable.

**Los 32 vacíos de M65 que permiten W y dan cero** (`numerical`). Mi explicación de A2 falla: en los 32, F de tres campos y F de seis campos no son cero por separado, se compensan (de 0.1 a 1.9 cada uno). La razón es otra. La cuenta de build-w0 se hacía con componentes sueltas. Con invariantes enteros (regla 2 de build-const):

- en 22 de los 32, las direcciones de los campos anulan los choques que rompían la regla, y la cuenta pasa a exigir W = 0;
- en 10 la cuenta con invariantes sigue permitiendo W, y da cero por una razón que no he encontrado;
- en los 26 con W distinto de cero, la cuenta con invariantes lo permite en los 26.

*La cuenta para la próxima madre se hace con invariantes, no con componentes.*

## D. A qué orden se rompe la regla (paso 4)

**M1 con su SU(3) oculta entera** (`symbolic` por cargas: programas enteros con las reglas de sectores, cargas, giros y momentos derechos; cada producto hallado se comprueba con la regla completa). Las 156 paridades que pasan son 39 conjuntos de campos distintos, de 36 a 56 campos. Aquí se encienden *todos* los campos permitidos.

| primer orden con r' = r + 1 | 5 | 6 | 7 | 8 | 9 | 11 |
|---|---:|---:|---:|---:|---:|---:|
| conjuntos | 4 | 10 | 7 | 15 | 2 | 1 |

- El siguiente choque, con un tercer peso, llega entre 5 y 16 campos. En 19 de los 39 conjuntos, al mismo orden que el primero.
- En ninguno el choque que rompe tiene peso cero.
- El caso más tardío es 11 y 12 (paridad 15); después, 9 y 16 (paridades 13 y 94).
- En 38 de 39 el orden está probado; en uno (paridad 17) un programa agotó el tiempo.
- Son *cotas inferiores*: con menos campos encendidos o con alineación, la regla dura más. Con 8 o 9 campos haría falta u ≈ 0.1.

**Clase 53-4** (datos de build-const, ya guardados; ninguna cuenta nueva). De 33 vacíos con choques hasta ocho campos, 15 no rompen la regla hasta 40. Los otros 18 la rompen entre 18 y 40. Primero y segundo peso:

| vacío (tipo) | 8 | 10 | 11 | 12 | 1 | 0 | 2 |
|---|---|---|---|---|---|---|---|
| primero, segundo | 18, 19 | 18, 19 | 18, 19 | 20, 22 | 21, 23 | 24, 24 | 25, 25 |
| tamaño del mayor | 10⁻¹⁶ | 3.5·10⁻¹⁰ | 10⁻¹⁵ | 6·10⁻¹⁸ | 10⁻¹⁵ | 4·10⁻¹⁶ | 10⁻²¹ |

Es exactamente la forma del caso 2: dos longitudes seguidas, hacia 18. Pero esos puntos se resolvieron *sin* los choques largos, y al añadir los de 9 a 20 build-const no encontró vacío. Sigue sin decidir. El 3.5·10⁻¹⁰ es el tamaño de un choque, no el valor de W.

## E. Áreas y dilatón (paso 5)

**La fórmula, comprobada con la fuente abierta.** hep-ph/0007193, ecuaciones 3.1 a 3.5: en un plano de tercios, las fuerzas son χ₀(T) si las tres partículas están en la misma esquina y χ₁(T) si están en tres distintas, con χᵢ = η⁻²(T) Σ e^(−πT|v|²). El vector más corto de χ₀ es cero y el de χ₁ es un peso de SU(3), |v|² = 2/3. El cociente es ~ 3·e^(−2πT/3). *El exponente que recordaba es correcto y faltaba el factor 3.* *Aviso sobre la fuente:* los componentes impresos de v en 3.3 dan 2/9, y su tabla usa ese valor: χ₁(1) = 0.973. Su propia ecuación 3.11 (T → 1/T) pide χ₁(1) = χ₀(1)·(√3 − 1)/2 = 0.627, y eso sale con 2/3 (`numerical`). Uso 2/3.

**Por qué no sirve un área libre, en dos líneas** (`symbolic`):

1. T es un campo. Con F = 0 en T, la suma de exponentes de cada choque por su valor debe ser cero; en W = −ab ÷ c eso es (c_a + c_b − c_c)·W = 0. El área borra la constante que hacía pequeña.
2. Con las energías cinéticas sencillas y una fuerza oculta sale (1 + 2as)(1 + 2ct/3) = 1, imposible con tamaños positivos. La nota del coordinador es correcta.

Hace falta que otra cosa sujete T, y la misma fuente argumenta que las cuerdas de este tipo tienden a |T| = 1, donde no hay supresión. **Retiro el origen 1 de la sección E de build-w0.** Queda abierto si T se puede fijar por una simetría, como en M65; entonces la fuerza es de tamaño uno.

## F. La regla para la próxima madre (paso 6)

*Los campos encendidos deben tener peso común con todos los choques cortos, contados con invariantes. La regla debe romperse por primera vez hacia 17 a 22 campos si los valores están en 0.4 del borde, y otra vez, con un peso distinto, uno o dos campos después. O bien el primer choque que rompe debe ser de peso cero.*

- **Con las masas de las parejas de más:** compatible. Piden choques cortos con pocos valores, y esos respetan la regla.
- **Con la anomalía de la parte 467:** aprieta, y ahora con una fórmula. El equilibrio del freno pide W₀ = P·e^(−as)·(1 + 2as), con P el producto de masas ocultas. Si P lleva 21 valores, P ~ u²¹ y W₀ ~ uⁿ, entonces

      n − 21 = [as − ln(1 + 2as)] ÷ ln(1/u)

  Con as = 21, el corchete vale 17.2: a u = 0.4 da n ≈ 40 y W₀ ~ 10⁻¹⁷, inútil. *La constante no puede rescatar a una cuerda cuyo P es pequeño.* Hacen falta las dos cosas: P cerca de uno, es decir pocos valores en las masas ocultas, y ruptura larga. (`heuristic`)

## Límites

- r(N) para N > 12 depende de una función ajustada y comprobada, no demostrada.
- La regla exacta cubre tres t con U en M65. Para otras madres, el crecimiento es un argumento.
- La cuenta de M1 no exige F = 0 ni mira alineaciones; no es un vacío. Solo dice cuándo deja de haber un peso común.
- El caso 2 toma una sola dirección libre. En una cuerda suele haber varias.
- Elegido a mano: 1/α = 14.5 en el factor 0.0885. Reproducido de nuestro mundo: nada nuevo.
- No se ha roto ninguna de las 32 frases. Sin pytest, Lean ni CI. `ruff` pasa.

## Títulos propuestos para el registro (sin tocarlo)

- R17958 · Las fuerzas de tres t con n campos sin girar en un plano, medidas en el borde, no bajan hasta n = 30: r(n)² crece como n!. `numerical`
- R17959 · r(18), r(21), r(24), r(27), r(30) = 6848, −621440, −8103296, 515196800, −22483912960. `numerical`, función no demostrada
- R17960 · Una regla W = 0 deja una dirección libre; un solo choque largo de peso no nulo da W = 0 exacto, no pequeño. `symbolic` (extiende R17652)
- R17961 · Dos choques de pesos distintos n₁ < n₂ dan W = A xⁿ¹ (1 − n₁/n₂). `symbolic`, una dirección
- R17962 · Un choque de peso cero sobre campos sujetos por los cortos da W₀ a primer orden. `symbolic`
- R17963 · 22 de los 32 ceros "permitidos" de M65 vienen de la alineación: la cuenta se hace con invariantes. `numerical`
- R17964 · M1 con su SU(3) entera y todos los campos pares encendidos: la regla se rompe entre 5 y 11 campos. `symbolic` por cargas
- R17965 · Un área libre no puede dar la constante: (c_a + c_b − c_c)·W = 0. `symbolic`
- R17966 · n − n_P = [as − ln(1 + 2as)] ÷ ln(1/u) entre el orden de la constante y el de las masas ocultas. `heuristic`

R17967 a R17969 y R18000 a R18009 quedan libres.

## Reproducir

`agents/opus-5.5-high/scripts/build_longweak.py` con `growth`, `size`, `orders`, `cone` y `m1`. Salidas en `data/build_longweak.txt` y `data/build_longweak_m1.json`. `m1` necesita `M1.pkl` de `allorders_labels.py`; `cone`, el entorno de build_w0.

## Paso siguiente

En 53-4, tipo 10: escribir W corto como X·f(Y) y contar campos Y y ecuaciones f. Si hay tantas ecuaciones como campos y el primer choque hecho solo de Y tiene de 17 a 22 campos, es el caso 3, y el vacío se puede buscar con los Y sujetos en vez de desde puntos al azar.
