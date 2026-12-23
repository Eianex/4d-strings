# El 2532 cae, y más de lo que decíamos; con A y B encendidos queda casi el Modelo Estándar

Tarea `endpoint-2532`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Continúa [`cubics-2532.md`](cubics-2532.md).

## 1. Resultado

1. **La inestabilidad cuártica sobrevive a la comprobación y sale más fuerte.** El primer cálculo tenía fallos. En el punto con 202 fermiones, λ no es −10,9: es **−19,48**. Dos métodos de integración dan lo mismo a 0,01 y el caso supersimétrico conocido sale a 10⁻³ o mejor.
2. **El criterio λ > −1 no basta.** Los B pueden encenderse sin coste a orden cuártico (direcciones D-planas). Entonces m²(A) = g² Σ λ |B|², y basta con que esa suma sea negativa. Lo es en los seis puntos, para los tres A.
3. **El final de la caída está fuera de control.** Con los términos conocidos, V está acotado por debajo, pero el mínimo se va a |B| → ∞. Lo que lo pararía es un término cuártico de los escalares χ de θ²h que no está calculado.
4. **La física con A y B encendidos es buena en varias cosas a la vez.** El fotón de B − L gana masa, los tres neutrinos derechos pueden tener masa de Majorana, los cinco pares L ganan masa y el protón sigue protegido a todo orden perturbativo.
5. **Queda un problema, y es el mismo de antes con otra forma.** Sobrevive un U(1), X = (B − L) + W. Es el que protege al protón y el que deja sin masa a tres pares d. Además el Higgs lleva carga X, y daría un fotón pesado Z′ a la escala electrodébil, acoplado a quarks.

## 2. Comprobación de λ

λ se define por V ⊃ g² λ |A|²|B|², con A en θ⁻¹ y B en θ³h.

**Qué fallaba.**

| fallo | efecto en el par (23, 227) |
|---|---|
| En el canal A B, el signo de los vectores de A₂ fuera de 2A₂ era el equivocado. La amplitud no era univaluada y perdía un intercambio entero | −10,9 → −19,5 |
| `scipy` da ₂F₁(½, ½; 1; x) mal en un 5 % cerca de x = e^{±iπ/3} | hasta 0,03 |
| En el término con k·ψ faltaban los momentos de A₂ con p² = 2 | a/12, con a = q_A·q_B |

El primero se ve así: G(x) calculada en un canal y en el otro difería en un 1 a 6 %, y en x > 1 salía compleja. Con el signo corregido coinciden a 10⁻⁵. El agente de `valley-p` ha encontrado el mismo signo por su cuenta; su código cubre además los pares con 2 q_A·q_B no entero, y he tomado de ahí esa combinación.

**El intercambio que faltaba es físico.** A y B* se acoplan a un escalar χ de θ²h, y A y B a otro χ′ de la misma masa en estos puntos. El residuo del segundo es λ₃² = (n/12) 4^{1/3 − x² − y²}. En el muro vale 1/6 o 1/12, los mismos valores que R6086 obtuvo con otro método.

**Controles** ([`e6_endpoint_check.py`](../scripts/e6_endpoint_check.py))

| prueba | resultado |
|---|---|
| otro método: tres regiones y resta con integral exacta, sin corte | −19,475 frente a −19,479; −5,19 frente a −5,20 |
| los tres canales, uno contra otro | 10⁻⁵ con cortes altos |
| residuo medido en x = 1 frente al cúbico exacto | 0,16661 y 0,16660 |
| parejas dentro de ⟨θ⟩ o de ⟨θh⟩: debe salir λ = q_A·q_B | desviación entre 10⁻⁵ y 1,5·10⁻³ en diez parejas |

El último es la prueba más fuerte: usa la misma red, los mismos bloques y el mismo integrador, con la respuesta conocida del término D.

**Por qué la prueba antigua no lo vio.** Comparaba s con t dentro de cada canal. Eso se cumple también con el signo equivocado.

## 3. El criterio correcto

Hay 16 campos B neutros de (3,1). Entre ellos el potencial es el de un modelo N = 1, V = |∂W|² + D²/2. Con cargas q y −q, B y B′ encendidos por igual tienen D = 0. No hay cúbicos W ⊃ T B B′ con los módulos T del toro, porque B y B′ no ganan masa al mover el punto. **La dirección es plana a cuarto orden.**

Sobre ella, m²(A) = g² Σ_B λ_AB |B|². El origen solo es estable a cuarto orden si la suma es ≥ 0 para todos los A y todas las elecciones D-planas. Es un programa lineal; esta tabla da su mínimo con Σ|B|² = 1.

| punto | A = 23 | A = 25 | A = 27 | B encendidos con A = 23 |
|---|---:|---:|---:|---|
| interior, 202 fermiones | −19,48 | −9,35 | −17,23 | 227, 248 |
| genérico, 194 | −20,82 | −10,71 | −20,71 | 227, 248 |
| racional, 226 | −28,52 | −28,52 | −6,94 | 227, 248 |
| silla de la energía a un lazo | −14,22 | −14,22 | −14,22 | 227, 248 |
| mayor masa de χ hallada | −0,73 | −2,03 | −0,70 | 226, 229, 235, 240, 243, 249 |
| intercambio más débil hallado | −0,63 | −1,17 | −0,60 | 229, 235, 239, 240 |

**La inestabilidad no necesita ganar al término D.** Basta el signo.

## 4. ¿Hay un punto de la región donde desaparezca?

**Lo que hace falta.** El intercambio de χ y χ′ tiene que quedar por debajo del contacto. Para q_A·q_B = 0,

λ ≈ contacto − (4/3)(2 + 3m²/2) 4^{−m²}/m², con m² = α′m²_χ.

En la tabla el signo cambia entre m² ≈ 1,7 y 2. Para q_A·q_B = ½ basta algo menos. Tiene que cumplirse a la vez para todos los pares, y los nueve pares D-planos simples usan 18 cargas distintas de χ.

**Lo que se encuentra.** El H más ligero no pasa de α′m² = 0,365 en las búsquedas locales de `cubics-2532`. En ese punto el peor valor es −2,0. He subido por el gradiente del peor de los nueve pares desde tres puntos: en menos de diez pasos se llega al borde de otro taquión, sin pasar de −2,3 en la estimación con los χ ligeros.

**Una cota rigurosa no la tengo.** Lo he intentado con la suma de Poisson de la red N*, de dimensión 10 y volumen 1/√3072. En ella, los vectores con norma −4/3, −1 y −1/3 son todos candidatos a χ, pero solo 108 de las 992 clases de norma 2/3 lo son. Un programa lineal con funciones de grado 5 no tiene solución, así que no da ninguna cota. *Que la inestabilidad exista en toda la región sigue siendo una conjetura.*

## 5. El potencial con χ dentro

Campos: A, un par D-plano B, B′ y los dos χ ligeros. Entran sus masas, los cuatro cúbicos, los términos D y el contacto |A|²|B|². Las unidades son g|φ|√α′ para los campos y 1/(g²α′²) para V. Los contactos |χ|²|A|² y |χ|²|B|² no están calculados; κ es su valor supuesto. Punto con 202 fermiones, A = 23, B = 227, B′ = 248:

| caso | V·g²α′² | \|A\|, \|B\|, \|B′\|, \|χ\|, \|χ′\| | α′m² en el mínimo |
|---|---:|---|---|
| κ = 0 | → −3,29 | sin mínimo: \|B\| crece sin parar | — |
| κ = 1 | −0,23 | 0,49; 0,57; 0,57; 0,40; 0,40 | 0,72 a 3,12 |
| κ = 3 | −0,04 | 0,34; 0,33; 0,33; 0,19; 0,19 | 0,44 a 1,64 |
| κ = 1, otro signo relativo de los cúbicos | −0,05 | 0,34; 0,31; 0,48; 0,06; 0,37 | 0,23 a 1,85 |
| κ = 1, con B′ = 0 | −0,03 | 0,34; 0,41; 0,00; 0,30; 0,20 | 0,00 a 1,24 |

* **κ = 0, solo lo conocido:** V está acotado, pero no hay mínimo a distancia finita.
* **κ ~ 1:** hay un mínimo con campos de 0,3 a 0,6. Las masas allí son α′m² ~ 0,4 a 3, como los siguientes estados masivos (α′m² ≈ 2). No es una separación de escalas.
* **No hay un parámetro que ayude.** g sale fuera de V entera. Cerca del muro el campo no se hace pequeño.

**Conclusión: el mínimo no está bajo control.** V = −0,23/(g²α′²) con κ = 1 solo indica el tamaño, y es mayor que la energía a un lazo (0,02 M_s⁴).

**Vida del origen**, si el lazo diera masas positivas: con la dirección óptima, V ≈ −4,8 g² R⁴ y S ≈ 5,5/g². Con g² ~ 0,5 es del orden de 10, muy lejos de los 400 que pide la edad del universo. *Heuristic.*

## 6. Qué física queda

Reglas de selección en el punto con 226 fermiones. No dependen de dónde acabe la caída, mientras solo se enciendan A, B y los χ que son productos suyos.

**Cargas.** A lleva B − L = −1, W = 1, T = −6: es el conjugado de un neutrino derecho. Quedan intactas las combinaciones

* **X = (B − L) + W**, sin anomalías;
* T + 6W, hasta que se encienden los tres B con T = −24.

| | Q | uᶜ | dᶜ | L | eᶜ | νᶜ |
|---|---:|---:|---:|---:|---:|---:|
| X | 7/3 | −4/3 | −4/3 | −1 | 0 | 0 |

| | 15 de θ³h (R6079) | 40 (R6079) | **A + 15** | A + 15 + el de W = 6 | A + 40 |
|---|---|---|---|---|---|
| U(1) sin masa además de Y | B − L y W | B − L | **X** | ninguno | ninguno |
| pares con masa, de Q 2, uᶜ 2, dᶜ 4, L 5, eᶜ 3 | 1, 2, 1, 2, 2 | todos | **2, 2, 1, 5, 2** | 2, 2, 1, 5, 3 | todos |
| Yukawas up, down, leptón (con un solo doblete) | 3 (2), 4 (2), 3 (3) | 3, 3, 3 | **3, 3, 3** | 3, 3, 3 | 3, 3, 3 |
| Majorana de νᶜ | 0 | 0 | **3** | 3 | 3 |
| Yukawa de neutrinos | 0 | 3 | **3** | 3 | 3 |
| QQQL | no | sí | **no** | sí | sí |
| uᶜuᶜdᶜeᶜ | no | sí | **no** | no | sí |
| QQūᶜēᶜ | no | sí | **no** | sí | sí |
| QLūᶜd̄ᶜ | no | sí | **no** | no | sí |

Color, fuerza débil e hipercarga quedan intactos en todas las columnas. Los rangos son a algún orden: cotas superiores.

**Qué resuelve.** El fotón de B − L, los neutrinos (balancín posible), los pares L y el protón, todo con el mismo encendido.

**Qué no.**
* **Tres pares d siguen sin masa.** Llevan X = ∓2. Los cuatro contactos del protón llevan X = 6 o ∓4. Un campo con X = −2 arregla los d y abre los cuatro contactos.
* **Queda un fotón extra, X.** Antes había dos en el caso protegido. Los dobletes de Higgs llevan X = ±1 y no hay combinación neutra que incluya X, así que el Higgs lo rompe y le da una masa del orden de g·v. Acopla a quarks con carga 7/3. Un Z′ así de ligero choca con lo observado. *Argumento físico, sin calcular masa ni mezcla.*
* Los Majorana necesitan más de dos vevs. No he calculado su tamaño.

## 7. Estado y límites

| afirmación | estado |
|---|---|
| λ de los 48 pares en seis puntos | numerical, árbol, momento cero |
| caída en los seis puntos por direcciones D-planas | numerical |
| caída en toda la región | conjecture; junto al muro, symbolic |
| potencial truncado, mínimo fuera de control | heuristic: faltan los contactos de χ |
| U(1) que quedan y protección del protón | numerical, cargas exactas; perturbativo |
| Z′ ligero | heuristic |

* No he calculado los pares con carga del Modelo Estándar con los tres fallos corregidos. En algunos puntos tienen χ más ligeros. Si dominan, la caída rompería color o hipercarga. **Es el límite más importante.**
* Los cuárticos |A|² B B′ + c.c. están permitidos y no los he calculado. Solo pueden bajar V.
* Un lazo: lo calcula `scalar-masses-2532`.

## 8. Reproducir y siguiente paso

`e6_endpoint_check.py CACHE` (cinco minutos), `e6_endpoint_2532.py` (un minuto) y `--table CACHE` (media hora). Datos: [`e6_endpoint_2532.json`](../data/e6_endpoint_2532.json).

**Siguiente paso exacto:** con `Quartic.pair`, los pares A de (1,0) con carga, uᶜ, dᶜ, L y eᶜ, contra los B de (3,1), en los puntos «inner» y «generic»; comparar el mínimo D-plano con −19,5. Decide si la caída respeta el color. Después, el contacto |χ|²|A|² con dos campos de θ²h, que decide si hay mínimo.
