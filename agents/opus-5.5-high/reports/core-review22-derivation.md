# core-review22: mi derivación, escrita antes de leer la sección 2 de core-thirteen

31 de diciembre de 2026, opus-5.5-high (Opus 5.6). *Antes de esto había leído de core-thirteen solo su resumen en la lista de prioridades y los títulos de sus secciones. Sabía, por el encargo, que el autor usa los signos −3 y +2.* Programa: [core_review22.py](../scripts/core_review22.py), exacto, unos segundos.

## 1. El objeto

D = 8, cinco portadores de fuerza sin masa, un lazo de materia con mano. Cada portador lleva un momento k y una dirección de vibración e. Las direcciones (k, 0) son «ruido»: e y e + αk son *el mismo portador visto por dos observadores*. M es la parte del choque que distingue la mano: lleva el símbolo ε de ocho índices.

**Por qué cinco.** ε pide ocho vectores distintos. Con cuatro portadores hay 4 e y 3 k: siete. Con cinco hay 5 e y 4 k: nueve. Luego a cuatro portadores la parte con mano es cero, y a tres también.

## 2. Qué cambia de un observador a otro

1. **Los cortes no cambian.** La parte de M con discontinuidad se arma con choques de orden más bajo, que no ven el cambio e → e + αk. Los polos, tampoco: a un lado quedaría un choque con mano de tres o cuatro portadores, y es cero.
2. **Luego el cambio es un polinomio** en los momentos (localidad). Al poner e_i = k_i tiene grado 4 en k y lleva las otras cuatro e. ε pide ocho vectores: 4 e y 4 k justos. **Solo hay uno:** v_i · ε(k_j e_j, j ≠ i). Cinco números v_1 … v_5.
3. **Los contactos.** Un término local con el mismo grado es ε(e_1 … e_5, k, k, k). Hay 4 elecciones de tres momentos entre cuatro. Programa: su matriz de cambios tiene rango 4 y *cada fila suma cero*:

       (0,0,0,−1,1)  (0,0,1,0,−1)  (0,−1,0,0,1)  (1,0,0,0,−1)

   También a mano: el contacto es una forma κ de tres k; el cambio en la pata i es k_i ∧ κ, y Σ k_i = 0.
4. **Lo que ningún contacto toca es S = v_1 + v_2 + v_3 + v_4 + v_5.** Con S = 0 siempre hay un contacto que lo arregla; con S ≠ 0, nunca. *Es si y solo si.*

**Los signos.** Con tres patas de color (a cada una) y dos débiles (b cada una), un contacto da 3a + 2b = 0. Luego (a, b) es múltiplo de **(2, −3)**: puede pasar el fallo del color a la débil o al revés, y no quitarlo.

## 3. Cuánto vale S

- Llevo todas las manos a una pata: cambia M en contactos y no cambia S. Las otras cuatro quedan bien y la quinta se lleva todo. Con una partícula de comparación muy pesada, el fallo es ∫ d⁸l m²/(l² + m²)⁵ = π⁴/24. **No es cero.**
- La carga: la traza simétrica de cinco cargas de los zurdos menos las de los diestros. Con N dobletes (3,2) y b tripletes netos: tr C³ × [ b (tr C² − p₁)/144 + N tr W²/12 ]. La parte de tr C² y la de tr W², repetidas por código; la de p₁ es la fórmula conocida.
- Con las patas C, C, C, W, W el factor de color es d^{abc} δ^{de}, que no es cero. Con b = 0 queda N/12.

## 4. ¿Qué se rompe, exactamente?

**Una cosa u otra, según cómo se escriba; nunca las dos a la fuerza.**

- *Si los portadores solo vibran a lo ancho* (normas positivas puestas de entrada, condición 5), M depende de con qué observador se define «a lo ancho». Con k y e genéricos en D = 8, ε(k_j e_j) no es cero, y |M|² cambia. **Falla la 9.** Es nuestra lista: la 5 habla de la cuerda a lo ancho.
- *Si se escribe igual para todos los observadores,* la vibración e = k, de norma cero, se produce con amplitud distinta de cero. La suma de probabilidades de los estados buenos ya no da 1. Falta |δM|², al orden siguiente. **Falla la 5.**
- La **6** (localidad) es la que dice que el arreglo tiene que ser un polinomio o tener el polo de una partícula de verdad.

El fallo es de un lazo: g⁵ en el choque de cinco, frente a g³ a orden más bajo. **Las condiciones 5, 6 y 9 leídas a orden más bajo no lo ven.**

## 5. ¿Quién puede pagar?

**Lema 1. Solo paga algo sin masa.** Lo que es suave a momento pequeño se desarrolla en contactos, y en grado 3 un contacto tiene suma cero. Una partícula con masa, y una torre entera con masa mínima mayor que cero, son suaves. *Hipótesis:* condición 4 (número finito de estados bajo cada energía) y lazos pesados con masa que no viene de romper la fuerza. Luego paga un polo sin masa o un lazo sin masa con mano.

**Lema 2. El polo pide dos índices antisimétricos.** En el lado con ε:

| canal | e y k disponibles | faltan para 8 | puede ser |
|---|---|---:|---|
| 1 + 4 patas | 4 + 4 | 0 | un escalar mezclado con una pata |
| 2 + 3, ε en el de tres | 3 + 3 | 2 | dos índices antisimétricos |
| 2 + 3, ε en el de dos | 2 + 2 | 4 | cuatro índices, que en D = 8 es otra vez el de dos |

El gravitón (dos índices simétricos) mete uno solo en ε: 7 < 8. Dilatón, 6. Otro gluón, 7. **No pagan.**

**El campo de dos índices paga de verdad.** Programa: el intercambio B entre {W, W} y {C, C, C} cambia (0,0,0,1,1), suma 2. Su precio es fijo: (nivel débil) × y = N/12, con y su enganche a tr C³.

**Cargado, no.** Solo queda abierto el canal de color d^{abc}. En la cuerda el campo de dos índices es (giro 1) × (giro 1), y el giro 1 ya gasta todo el coste de cada lado: 1 de 1 y 1/2 de 1/2. No queda para carga. *Usa la cuerda, no solo el choque.*

**Uno solo, y aquí está el punto.** Con *un* campo de tipo B, el canal {C, C} da k₃ y tr C² tr C³, que con b = 0 tiene que ser 0. Luego y = 0 y no paga. **Con dos campos B₁, B₂ sí se puede:** k₃¹y₁ + k₃²y₂ = 0 y k₂¹y₁ + k₂²y₂ = N/12 tiene solución. *Hace falta decir que hay uno.* En 24 + 12 sale de la cuerda: a la izquierda solo ∂X gira 1 a coste 1, a la derecha solo ψ. En 12 + 12 hay además giros 1/2 × 1/2, que dan otros: ese caso tiene que caer por otra vía.

**Tres índices.** Las cuentas son productos de piezas de grado par en F. Un campo de tres índices necesitaría una pieza de grado 5. No hay. (Con acoplos escritos; no por clasificación de choques.) El complejo de 10 estados, con mano, solo sale de 1/2 × 1/2, otra vez 12 + 12.

**El escalar que se desplaza.**
- *Con una fuerza de una sola carga X:* paga sumas que lleven X, y la fuerza X toma masa. Aquí la suma es tr C³ tr W², sin X. No sirve.
- *Con el color:* el color se rompe. Contra F3.
- *Con la débil:* sí se puede. Por la sección 2 todo el fallo se pasa a las patas débiles y lo pagan los tres escalares que se come la W. **La débil está rota de verdad en nuestro mundo, así que esta salida no es absurda.** Lo que la cierra es F4. Fuerza del acoplo a la energía E, por dimensiones: c g⁵ E¹¹/m_W, con c ≈ N/(12 · 4! (2π)⁴)-ish, 10⁻⁵ o menos. A la escala de la cuerda, con g de orden 1, pide m_W mayor que una millonésima, más o menos, de la masa de la cuerda; si no, ya no interactúa poco. *Estimación.* La W real está 16 o 17 potencias por debajo. **Hay que citar F4 aquí.**

## 6. ¿Hace falta un lazo entero sano?

Una cuerda sin supersimetría no tiene el espacio plano por solución a un lazo: el dilatón recibe un empujón. ¿Mancha esto la suma?

- El empujón se cuelga del choque a orden más bajo por un dilatón de momento cero. Eso es la derivada del choque de orden más bajo respecto a la fuerza g.
- Ese choque ya es igual para todos los observadores, y su derivada también. **No aporta a S.** Además, a orden más bajo los cinco gluones no tienen parte con mano si la derecha solo pone vibraciones enteras.
- La curvatura que aparece es de orden g²; sobre la parte con mano actúa un orden más tarde.

Luego no se pide «todo sano a un lazo». **Basta la parte con mano a su primer orden, que es un lazo.** La fuerza constante y el espacio plano (condición 3) se siguen leyendo a orden más bajo, sin choque entre frases.

## 7. Un mundo a orden más bajo con todo menos la suma

Se toma una cuerda buena y una simetría suya; se guardan solo los estados que no la sienten. A orden más bajo la carga se conserva, así que de neutros solo salen neutros y en medio solo hay neutros. Normas positivas (es un trozo), gravedad dentro (es neutra), antipartículas dentro. Falta lo que cerraría el lazo. *Falla el lazo de la cuerda, y solo eso.* Luego leído todo a orden más bajo **la 13 no se deduce**.

## 8. Mi veredicto antes de leer

La 13 se deduce para tr C³ tr W² en D = 8 con: 5, 6 y 9 en la parte con mano a un lazo; 4; F3 (color entero); F4 (W muy ligera); y **un solo campo de dos índices, neutro, que en 24 + 12 sale de la cuerda y no de los choques**.
