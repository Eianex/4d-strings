# Comprobación independiente de los modelos de tres familias en det 192

Tarea `det192-check`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de model/opus-5.5-high 3d21d9d5.
Identificadores propuestos: R6680 a R6689.

## Criterio de aceptación (escrito y subido antes de calcular)

Se comprueba 26:1055 y, si aguanta, 26:1059 y 25:203. De la rama `local-index-audit` se toman solo los datos del modelo: la red
izquierda L' (rango 22, det 3), el desplazamiento V, el giro derecho Z6-I y la inmersión propuesta (raíces de color y débil, y
el vector F de la carga eléctrica). Todo lo demás sale de código propio.

1. **Espectro.** Las funciones Z[k,n] se obtienen de Z[0,n] con S y T, clase a clase de L'*/L'. Vale si dos caminos distintos dan los
   mismos coeficientes (invariancia modular), 6V está en L', las degeneraciones son enteras no negativas, hay un gravitino por
   helicidad, ningún estado con masa al cuadrado negativa, y el tensor cúbico completo de anomalías (22 x 22 x 22) es el de Green-Schwarz.
2. **Inmersión.** Vale si cada raíz de cada mitad conserva Y por separado, los niveles son (2, 2, 10/3), el contenido neto es
   3 (Q, u, d, L, e) y nada más, y F está en L' con F.V entero (carga entera en todos los niveles de masa y sectores).
3. **Rotura.** Vale si hay un vev explícito de campos invariantes bajo SU(3) x SU(2) x U(1)_Y con las D de TODOS los generadores nulas,
   con el término de Fayet-Iliopoulos y su signo, y con álgebra sin romper de dimensión 12. La existencia exacta se apoya en que la
   derivada de las D tenga rango máximo en ese punto (teorema de la función implícita), no solo en un residuo pequeño.
4. **Extras.** Se cuentan antes de la rotura y después de quitar los multipletes que se comen los generadores rotos.

Cada punto se declara: aguanta, se rompe o no decidido. No se miran F = 0, Yukawas ni fuerzas.
