# core-review29: derivación propia, escrita antes de leer las pruebas

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. **Lo que sabía al escribirla:** la sección 0 de core-proof @ 64ec7234, los *enunciados* de sus lemas, la lista de los 30 trozos de core-pieces @ 6c5acb03 sin veredictos ni razones, y los resúmenes 284, 289 y 290 del coordinador. Estos dicen *qué* doce trozos da por deducidos el autor. **No es, pues, ciega en el qué; sí en el cómo.** No he abierto las secciones 2 a 5 de core-pieces, ni las pruebas de core-proof, ni la sección 4 de core-review27.

Regla: *deducido* = sale de trozos que ya estaban y que no hay que ampliar. *Dicho en otro sitio* = otro trozo lo contiene con esas palabras, o hubo que alargarlo para que lo contuviera. Eso es mudanza, no ahorro.

## A. Los trozos

| # | Trozo | Mi respuesta | De cuáles |
|---:|---|---|---|
| 2 | lados no identificados | Deducido. Cambiar un lado por otro manda αₙ a ᾱₙ; un descarte así no conmuta con cada vibración | 14 |
| 4 | floja también por dentro | Una colisión de estados sin momento interior, a la energía de la cuerda: lazo / árbol = g₄² × (estados por debajo de esa energía) = g₄² × V = g_s². Si el primer término aproxima *hasta esa energía*, g_s es pequeña. Es una estimación. Pero el trabajo lo hacen las palabras «hasta la energía de la cuerda», impuestas y sin medir, y la frase de hoy dice literalmente «también por dentro»: *mudanza* | 3 |
| 5 | solo polos | Dos caminos. (i) De la unión en un punto: ∫dτ ⟨V(τ) V(0)⟩. A τ grande, niveles discretos dan polos. *Pero los polos del otro canal salen de que la suma diverge en τ → 0:* hace falta el desarrollo a distancias cortas con exponentes discretos, y que la suma converja en algún abierto. Además hay que decir que a ese orden no hay más que dos uniones. (ii) De la unitariedad a orden g²: la parte absorbente es Σ\|T₃\|²δ(s − M²), porque dos partículas en medio son g⁴. Hace falta la analiticidad de siempre. *Las dos piden una frase que no está en las filas* | 29, 15, 17 y una frase más |
| 9 | un tiempo | Deducido, por casos. Segundo tiempo a lo ancho: su vibración tiene norma negativa (17), o si se cambia crear por destruir, energía sin suelo (18). En el resto: igual, y su momento solo ya daría infinitos estados bajo cada energía (15). Las dos direcciones del cono: un plano con dos tiempos no tiene direcciones de luz reales, así que son un tiempo y un espacio. *Además «relativista» (21) ya significa un tiempo* | 17, 18, 15, 23 |
| 10 | una dirección de espacio | Deducido: el gravitón no pesa y es una partícula, E = \|p\| ≠ 0. Y «observador rápido» la pide | 19, 23 |
| 11 | sin paredes | Una pared está en un sitio: contra 8. *Pero en la fila 3 «sin paredes» era la explicación exacta de «igual en todas partes»: es la misma frase* | 8 |
| 12 | misma fuerza | Igual que 11 si 8 habla de todo. Además sale aparte de 21, si relatividad incluye las traslaciones: una fuerza que cambia de sitio en sitio no conserva el momento | 8, o 21 |
| 13 | X y un resto ajeno | Deducido para los estados: los αₙ actúan en toda cuerda (7, 14) con energía con suelo, luego el espacio es Fock ⊗ lo que sobra (Stone y von Neumann); H − H_X conmuta con cada αₙ y actúa en lo que sobra; que no dependa de p_⊥ lo da 21. *No dice nada del operador de la unión* | 7, 14, 17, 21 |
| 25 | longitud = p⁺ | Deducido: el centro de masas de una X libre con densidad μ y largo ℓ tiene energía p_⊥²/2μℓ, y la relatividad pide p_⊥²/2p⁺. Luego μℓ = p⁺. Que μ sea la misma en toda cuerda es «una sola superficie local», y al unirse los largos se suman | 7, 21, 22, 23, 29 |
| 24 | sin escala | Deducido tras 25: M² no depende de p⁺ (21), luego los niveles van como 1/ℓ para todo ℓ. Una masa en la superficie o un coste por largo lo romperían. *La forma local (el flujo del giro es la energía) pide además 22* | 21, 22, 25 |
| 26 | girar a lo ancho | Deducido: es parte de 21. *Como simetría de choques y espectro; no da que el generador sea local* | 21 |
| 28 | p⁺ pequeño | Deducido, estado a estado: el cociente q⁺/p⁺ cambia al elegir otro observador rápido, y la 21 fija el número. Si 29 dice «tres cuerdas» sin excepción, ya estaba dicho | 21, 29 |

**Orden de apoyos, el conjunto entero:** 14 → 2; 3 → 4; 8 → 11, 12; 21 → 26; (7, 14, 17, 21) → 13; (7, 21, 22, 23, 29) → 25 → 24; (21, 29) → 28; (15, 17, 18, 23) → 9; (19, 23) → 10. *Solo 24 se apoya en un trozo quitado, 25, y mi 25 no usa 24. Sin círculo.* Lo habría si alguien probara 25 con «sin escala» y luego 24 con «longitud = p⁺».

**Mi cuenta de antemano:** 9 deducidos (2, 9, 10, 12, 13, 24, 25, 26, 28); 2 mudanzas (4, 11); 1 no deducido sin una frase (5). 30 − 9 = 21.

## B. SU(3) en D = 8 con un lado de 12

- Seis direcciones a lo ancho y su giro propio de nivel 1: 6 + 3 = 9. Quedan 3.
- El gluón no pesa: cada mitad cuesta 1/2 entera. Gira como un vector de SO(6). Tres formas: (A) la mitad izquierda es el vector ψⁱ, y la derecha un estado del resto de peso 1/2; (B) al revés; (C) espinor por espinor, que también contiene un vector (4 × 4 = 6 + 10).
- El color actúa dentro de cada forma. El octete es irreducible: su parte en cada forma es cero o entera, de dimensión 8.
- Si hay parte en A: en la izquierda no sobra nada, luego el resto tiene 8 campos de pesos (0, 1/2). Con normas positivas y un vacío, son 8 fermiones libres, que ocupan 8 × 1/2 = 4 > 3. Fuera. Igual B.
- Solo C: una carga se lee con ∂X·e por un campo de pesos (0, 1), o al revés. Ese operador no cambia el espinor de un lado en vector. C cambia los dos: no da carga. Un gluón sí da carga (a otros gluones). Fuera.

**Con 12 + 12 no hay SU(3), y no he usado {G, G} = 2T.** Aviso: *contar corrientes no basta.* SU(3) de nivel 1 ocupa 2, y 2 cabe en 3. Lo que no cabe son los fermiones de peso 1/2. Si la prueba pasa de corriente a fermión, ahí necesita G; si parte del estado del gluón, no.

Usa: 5, 7 y 8 (gluones), 12, el nivel 1, y la lectura de cargas. No usa el signo de ψ, F2, F4 ni la 13; sí que F3 dice SU(3).

## C. El orden de los lemas 4 y 6

Para que no haya círculo, el 4 (orden ε⁰ y lo de debajo) no puede usar: el valor de c o de a, la forma de Qⁱ, que Σ = J, ni que el giro propio sea una corriente de peso 1. Puede usar torres completas (1), Lₙ del resto (2) y que el vértice sea un polinomio (3). El 6 puede usar el 4 entero. Lo que miraré: los campos de un solo lado de peso 1 sin modo cero, que no se ven a orden ε⁰ entre cuerdas de igual masa, pero sí a orden ε. *Si el 4 los quita con la ecuación de orden ε, y el 6 saca esa ecuación con el tirón N del 4, hay círculo.*

---

**Añadido después de leer las pruebas (lo de arriba no se ha tocado).** Tres cosas mías cambian: (1) en el 5, los polos en t no salen de la divergencia de la suma en s; para el observador rápido cada canal tiene su diagrama. Sigue faltando una frase. (2) En el 13, no hace falta la 21: basta que X libre incluya al centro de masas. (3) Mi cuenta de antemano era 21; con el reparto en repetidos, deducidos y mudados quedan 20, porque el 11 es una repetición de una frase que no se ha alargado. En B, el caso C se cierra mejor con pesos: 1/8 contra 1/3.
