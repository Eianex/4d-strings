# core-review42: el último paso, de 10 a 4, deducido otra vez

## 1. Mi deducción, escrita antes de abrir las pruebas

*Leído antes de escribir esto: de core-final @ 12efabba, la sección 0, la 1, los enunciados y los supuestos con nombre (también vi, al pasar, las filas de la tabla de usos). De PRIORITY.md, las partes 1 a 299, que resumen pruebas antiguas (la 299 nombra la idea de Olive). Mismo modelo que el autor: no es una lectura ciega de otro modelo.*

### 1.1 Lema 10 (el antipartícula)

Sea V el conjunto de vértices A → W x, con x de masa M; por (R) su adjunto es x W → A. E = lo que producen todos los V.

1. **Una cadena que hace x con patas de fuera.** A → W x′ → (con otra W que entra) A′ → W x. Se alarga cuanto se quiera. *No se anula:* con el momento de la línea de dentro real, (R) dice que el núcleo común de los adjuntos (sobre todas las k complejas, conjunto cerrado por conjugación) es lo ortogonal a la imagen de los V. Así que lo que sale de un eslabón nunca muere en todos los siguientes, y las imágenes de A″ llenan lo que V no mata: la última x recorre **todo E**.
2. **Dos zonas reales.** Llamo I a las patas de la cadena y J a las de su espejo; P es lo que pasa de I a J. Si I tiene al menos dos patas que entran y dos que salen, hay momentos reales con P hacia delante, y otros con P hacia atrás, *con las mismas patas entrando y saliendo.* Con una y una no: el signo de P queda fijado por las masas. *No se usa cruce de patas.*
3. **Un solo polo.** El lugar P² = −M² es, en complejo, una sola pieza (D ≥ 4; con tres patas sin masa en un vértice, D ≥ 5: ahí la cuádrica es de rango D − 2 ≥ 3; en D = 4 se parte en dos, las dos manos). Quitar otros polos no la rompe. El residuo es una función analítica en ella.
4. **Se lee dos veces.** Delante, residuo = Σₓ (I hace x)(J absorbe x). Detrás, el mismo residuo = Σ_Y (J hace Y)(I absorbe Y), con Y cuerdas de la lista, de energía positiva y masa M. El rango en (datos de I, datos de J) es el mismo, porque un menor que se anula en una zona real abierta se anula siempre; y es finito (fila 4). Luego hay tantas Y como dim E.
5. **Los giros.** Se lleva P a −P con el empuje complejo de ángulo iπ en el plano (tiempo, vuelo). Conmuta con Spin(D − 2), los giros alrededor del vuelo. "Sale de I" pasa a "entra en I": la representación pasa a su dual. **ρ_Y = ρ̄.** *(En reposo, el grupo entero Spin(D − 1) se conjuga además con una reflexión. Control: en D = 5 una partícula de Dirac (2, 1) tiene antipartícula (1, 2). Por eso el lema tiene que hablar del vuelo, no del reposo.)*
6. **Las cargas.** La función es invariante bajo SU(3) × SU(2) por la regla blanda (gluón o W blandos, ΣT = 0, con T de la frase de las cargas). Igual que el giro: **r_Y = r̄.**
7. **Los números.** Si r no es trivial, W o un gluón siente x por su propia T: toda x con esa carga está en E. Así n(ρ, r) ≤ n(ρ̄, r̄), y al revés. Iguales.
8. **Y siente a W.** El residuo tiene también el polo de dentro (P + k)² = −M_A²; en él aparece el vértice de Y, W y otra cuerda, a momentos complejos: por eso "en alguna orientación".

Filas: 2 con (T1), 4, 5 con (R), 9; y 8 con la frase de las cargas en 6 y 7.

### 1.2 Cuatro punto uno

Un cuark sin masa gira ±½ en cada plano: un espinor ρ de Spin(D − 2).
- D = 5, 7, 9: hay un solo espinor, ρ̄ = ρ.
- D = 6, 10: 2 y 4 planos. Conjugar cambia todos los signos, un número par: la misma mano, ρ̄ = ρ.
- D = 4, 8: 1 y 3 planos, un número impar: la otra mano.

Si ρ̄ = ρ, el lema da una antipartícula con color, que vuela igual, gira igual y tiene carga débil r̄, no trivial. F2 lo prohíbe. **Quedan 4 y 8.**

## 2. Las clases de δ₁, escritas antes de abrir 4.3

**El marco.** A una vuelta: δ₀(Γ₁ + S₁) + δ₁S₀ = 0, con S₁ local y δ₁S₀ = Σ_φ δ₁φ · E_φ (E_φ = ecuación de φ a primer orden). Miro solo gluones y W fuera. Lo que hay que pagar es una 8-forma: 4 derivadas y 4 campos, ocho unidades, cada una con un índice del tensor ε de ocho índices. No sobra ninguna.

**Regla.** S₀ de los bosones no lleva ε: a primer orden, cambiar el signo de X¹ y ψ¹ es una simetría de los bosones en 24 + 12. Luego ε está en δ₁φ, y E_φ no puede tener ningún par de índices contraído entre sí: gastaría dos unidades fuera de ε.

| Campo que cambia a una vuelta | E_φ sin par contraído | Por qué cae |
|---|---|---|
| gluón, W, otro vector con carga | término de masa, A_ν | sin masa: no hay |
| vector neutro | A_ν | igual |
| B (dos índices) | F_νρ de un U(1) suelto | tr F = 0 para SU(3), SU(2); rompe además δB = dλ |
| gravitón, otro h | simétrico, dos índices | ε los pide antisimétricos |
| dilatón, escalar neutro | V′(0), cero unidades | cero: el fondo es un vacío |
| escalar con carga | V′(0); o un desplazamiento constante | cero; el desplazamiento es un cambio de origen (Whitehead) |
| fermión, espín 3/2 | — | pide un fermión fuera |
| formas de 3 o más índices | — | no existen en 24 + 12: con masa cero hay como mucho un índice por lado |

Queda S₁: B ∧ X₆, con δ₀B. Escalar × X₈ es invariante: no paga.

**Las sumas.** Solo tres piezas: tr C³ tr C², tr C³ tr W², tr C³ p₁. B paga α tr C³ (k₃ tr C² + k₂ tr W² − p₁/2…), en proporción fija. Con F2, la segunda es N × (número no nulo), N ≥ 1. Con F3, tras romperse la débil, cada R ≠ R̄ aparece tantas veces como R̄: la primera y la tercera son cero. Entonces α = 0 y la segunda no se paga.

**Lo que F3 deja fuera.** Solo colores R = R̄ (octete, 27…): todas sus trazas impares son cero, también con carga débil. No abren nada.
