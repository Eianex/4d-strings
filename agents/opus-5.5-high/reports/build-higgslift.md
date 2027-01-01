# build-higgslift: ¿puede la caída pesar los Higgs que sobran?

*Entrega en curso. La sección A se sube antes de contar.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18707 a R18709 y R18725 a R18734, solo propuestas. Un autor, sin lector.

## A. A mano, antes de contar

Masas² en g² M_s². «U» es g² M_s² ÷ 48π² = 0,0021 g² M_s². «x» es Σφ² de lo encendido. Solo campos ordinarios, a cuarto orden en el árbol.

**A1. Lo que la caída hace a otro campo.** Encendemos neutros S con carga total cero y sin productos entre ellos. La energía tiene dos piezas: fuerzas y productos.

- Fuerzas: el campo H nota q_H · Σ q_S |S|². La suma es cero. No nota nada.
- Productos: cada producto S·H·H′ da |S|² (|H|² + |H′|²). Es un cuadrado: solo suma.

Por tanto K_H ≥ 0 siempre, y *K_H > 0 si y solo si hay un producto S·H·H′ con un S encendido*. `symbolic`

**A2. ¿Rompe ese producto la caída libre?** No. La condición sería S·H′ = 0 y S·H = 0. Con H y H′ apagados se cumple. El grupo sigue siendo plano. `symbolic`

**A3. ¿Empuja el producto hacia abajo a los dos en el origen?** No: hacia arriba. En la regla de signos, un producto entra por dos sitios: los escalares suman y las parejas de fermiones restan.

- En estas cuerdas el signo de la operación deja el escalar o el fermión de cada campo, no los dos. Si S, H y H′ existen como escalares, sus fermiones propios no están. El producto solo suma.
- A cada H le suma 2 U: uno por S y otro por el compañero de H′. Son +0,004.
- A S le suma 4 U, porque los dos dobletes tienen cuatro estados. Son +0,008.

Las masas² negativas que hemos visto van de −0,02 a −0,12. *El sesgo existe, en contra, y es pequeño.* No obliga a nada. `symbolic` dentro de la regla.

**A4. Veredicto a mano: no es forzoso.** Ningún principio de este orden prohíbe un S negativo con producto S·H·H′. Si no aparece, es por el contenido de cada cuerda.

**A5. Lo que sí es forzoso: una cota.** Los productos unen H_u con H_d. Con n_u Higgs de un tipo y n_d del otro, la matriz de masas tiene como mucho min(n_u, n_d) parejas. Luego

    Higgs sin levantar ≥ |n_u − n_d|

*Si n_u − n_d = ±1, uno no se puede levantar con ninguna caída neutra.* Es el candidato a Higgs ligero. Los escalares no están atados por las anomalías, así que la diferencia puede no ser cero. Con fuerza derecha, los Higgs son parejas (2,2), con H_u y H_d juntos: un par se une consigo mismo o con otro, y la cota es cero. `symbolic`

**A6. Cuánto hay que caer.** Si la parte de la caída que va a los S unidos a H es f, entonces K = f. Para levantarlo:

    x > |m²_H| ÷ f

Con |m²| = 0,10 y f = 1/4, x > 0,40. El cuarto orden vale hasta x ≈ 0,42. *Tener el producto no basta: hace falta que pese en la caída y que esta no pare antes.* `symbolic` / `heuristic` el 0,42.

**A7. La ley de los gemelos.** En orden doce, el escalar H y su gemelo, un fermión con color d, tienen los mismos números ocultos. El producto S·H·H′ es el mismo que S·d·d̃. Los neutros que levantan un Higgs levantan su pareja d. Y si un Higgs se queda, se queda también un triplete d. `symbolic`, de build-vac24.

**A8. Apuesta, escrita antes.** (1) Hay cuerdas con algún Higgs levantado. (2) Muy pocas, menos de 1 de cada 10, levantan *todos* los negativos que llevan color o fuerza débil. (3) El número será como el del azar, con una ligera desventaja por A3.

**Qué decidirá.** Una cuerda pasa si, con el mejor grupo neutro, todo campo ordinario negativo con color o fuerza débil tiene K > 0. Pasa con fuerza si además el x necesario es menor que 0,42. Se admite un solo Higgs sin levantar, y se dice.
