# relations-16: declaración previa (borrador, sin resultados)

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026 (hora de Madrid). IDs R9890 a R9909. Escrita antes de resolver ningún programa lineal nuevo. Lo ya visto viene de relations-15 (13 cuerdas).

## Qué se calcula

Clase: 276 cuerdas (giro derecho (1/3, 1/3, 1/3), punto E6, tres familias) con sus 563 hipercargas exactas, k_Y ≤ 5,7, cargas en medios.

1. A = suma de cargas. D = 0 con campos neutros, con dos listas: todos, y solo los que no rompen el grupo que confina las cargas ±1/2.
2. **Obligado:** un conjunto S de campos está obligado si D = 0 no tiene solución con S apagado. Para cada clase de pareja con carga del Modelo Estándar, S = todos los neutros que le dan masa con tres campos. Tamaño: el menor valor posible del mayor |v|² de S.
3. **Prohibido en todo vacío:** un operador cuya carga no puede cancelarse con neutros que admitan D = 0. Lista: Q u H_u, Q d H_d, e L H_d, udd, QLd, LLe, QQQL, uude.
4. **Efecto peligroso obligado:** D = 0 solo con campos cargados; masas de quarks prohibidas; udd y QLd de orden uno entre estados que no pueden mezclarse; μ de todos los pares.

## La pregunta reservada

**¿Hay una cuerda en la que protón y fuerzas dejen una ventana finita para la masa del triplete, o ninguna, en todos sus vacíos?**

- **Cota inferior.** Solo cuenta si obliga a pesar a **todos** los tripletes d, no a dos de ellos. El protón (M > 7,6·10¹⁶ GeV) es orientativo: sus acoplos aquí no son los de SU(5).
- **Cota superior.** La cuenta a un lazo de R9551 (margen 0,3 en 1/α, 1/α de 40 a 1): la mayor masa del triplete más ligero que permite juntar las fuerzas.
- **Decide:** la existencia de solución del programa de las fuerzas con las parejas obligadas en su masa mínima o más. Sin solución para ningún 1/α: cuerda excluida. Un solo intento, con las 42 hipercargas que pueden juntar las fuerzas.
- **Espero:** ninguna excluida y ninguna ventana finita. Motivo: el tensor ε deja siempre sin masa una de cada tres copias, así que el triplete más ligero no debería tener cota inferior.
- **Lo refuta:** una cuerda en la que D = 0 obligue a pesar a todos los tripletes, o en la que las parejas obligadas quiten la unión de las fuerzas.

## La regla en papel que quiero probar

Por Green-Schwarz, la suma de cargas de los estados con color es A/12, como vector. Si todos los quarks y todas las parejas extra de color tienen masa, el producto de esas masas lleva n_i veces el campo i, con

    Σ n_i p_i = − A/12 − 3 q(H_u H_d)

D = 0 pide Σ |v_i|² p_i = − A/(48 π² α'). Es la misma dirección. De ahí espero:

- (a) si q(H_u H_d) = 0, los propios exponentes dan una solución de D = 0: |v_i|² = n_i/(4π²α');
- (b) un conjunto obligado S aparece en ese producto al menos 4π²α'·(menor suma de |v|² en S) veces, si H_u H_d es neutro bajo la carga que lo obliga. En c 28 serían 3;
- (c) en toda cuerda sin D = 0, algún quark o pareja con color queda sin masa a todo orden, o H_u H_d tiene la carga que falta.

Contraejemplo: una cuerda con los exponentes por debajo de (b), o sin D = 0 y con todas las masas de color permitidas y H_u H_d neutro. Se busca en las 563 hipercargas. Antecedente propio: R9131. La ambigüedad √2 en el tamaño del término anómalo no afecta a (a), (b) ni (c) salvo en el factor común.
