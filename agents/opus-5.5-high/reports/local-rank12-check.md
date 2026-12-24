# Comprobación independiente de la lectura 0 de rank12-order2

Tarea `rank12-check`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de model/opus-5.5-high 3d21d9d5.
Identificadores propuestos: R6830 a R6839.

## Criterio de aceptación (escrito y subido antes de calcular)

De `local-rank12-order2` (e192596a) se toman solo los datos del modelo: la red de Narain Γ (28 vectores, partes izquierda y derecha), el giro θ,
el desplazamiento h y la inmersión (raíces de las dos mitades de color y débil, y F). Se comprueba que esos datos son lo que dicen ser
(Γ par, unimodular, (22, 6); θ isometría que respeta izquierda y derecha). Todo lo demás sale de código propio.

1. **Espectro.** Z[k,n] sale de Z[0,n] con S y T en los seis sectores, clase a clase. Vale si todos los caminos que cierran dan los mismos
   coeficientes, si estropear h² los hace discrepar, si las multiplicidades son enteras no negativas, hay un gravitino por helicidad, ningún
   estado de masa al cuadrado negativa, bosones igual a fermiones carga a carga, rango 18 sin bosones de gauge neutros de más, y el tensor
   cúbico completo (18 x 18 x 18) es el de Green-Schwarz.
2. **Inmersión.** Vale si Y anula por separado cada raíz de cada mitad, los niveles son (2, 2, 10/3), el contenido neto es 3 (Q, u, d, L, e) y
   nada más, F está en I y F.h es entero (carga entera en todos los niveles de masa y sectores).
3. **Rotura.** Vale si hay un vev explícito de singletes con las D de todos los generadores nulas, Fayet-Iliopoulos y su signo incluidos, con
   álgebra sin romper de dimensión 12 y con la derivada de las D de rango máximo (así hay una solución exacta al lado).
4. **Extras.** Se cuentan antes de la rotura y después de quitar los multipletes que se comen los generadores rotos.
5. **Arriba.** Se listan los términos Q u^c H_u que permiten las 18 cargas, los sectores y el momento H. Es condición necesaria, no suficiente.

Cada punto se declara: aguanta, se rompe o no decidido. No se miran F = 0, valores de los Yukawas ni fuerzas.
